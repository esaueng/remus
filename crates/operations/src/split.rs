// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Split a solid into two halves along a cutting plane.
//!
//! The two halves are a *decomposition* of the input: every face of the body
//! either lands whole on one side or is trimmed into two pieces, and the only
//! new geometry is the cut cap that closes each half. [`split`] is written to
//! preserve that, so a face the plane never touches is carried through
//! verbatim — exact surface, curved edges, orientation, and every one of its
//! inner wires — rather than rebuilt from a list of corner positions.
//!
//! The cap is minted fresh, but it is not featureless: where the plane crosses
//! a bore, the cap gains that bore's cross-section as a hole, sharing the very
//! edge the bore wall was trimmed back to.
//!
//! Where the plane meets the body in a way this trimmer has no construction
//! for — a curved edge, a non-planar face, an inner wire that would become a
//! notch — [`split`] falls back to the two exact half-space booleans: the
//! body intersected with a box on each side of the plane, sized from the
//! body's bounding box and oriented to the plane. That
//! route is exact-only too, keeps the analytic surfaces, records the same
//! construction-derived evolution, and passes the same validity and
//! volume-sum gates. What neither route can build is refused by name with
//! [`OperationsError::Unsupported`], never approximated.
//!
//! A sealed cavity is a shell of its own, which the trimmer does not cut. A
//! cavity the plane is proven to miss is copied whole into the half on its
//! side. One the plane meets, or is not proven to miss, also goes to the
//! half-space booleans, which open it onto the section as a pocket of each
//! half.
//!
//! A face is placed by the extent of its surface, not only its boundary
//! curves. Its boundary curves are bounded in closed form for lines and
//! circles; beyond them, a face can only reach further along the plane's
//! normal at an interior critical point of its carrier, where the surface
//! normal is parallel to the plane's. Those points are solved exactly for
//! spheres (two poles along the normal) and tori (four Gauss-map points, or
//! the top and bottom rings when the normal lies along the axis), and kept
//! when the face's own trim holds them. Planes have none, and a cylinder's or
//! cone's critical rulings carry one distance from end to end, so their ends
//! on the boundary already reach it. A NURBS face is bounded by its Bezier
//! control nets, and is proven to cross only by a point of it that lies
//! within its trim beyond the plane. So a plane through the bulge of a sphere
//! or torus, clear of every edge, crosses the body; a plane that touches it at
//! one point, or misses it, does not.
//!
//! The closing check backs this up: the halves are a decomposition of the
//! body, so their volumes must add back up to it, and a face on the wrong side
//! of the cap shows up as material counted twice or not at all.

use remus_check::classify::BodyShells;
use remus_math::compact_sort::CollectBTreeSet;
use std::collections::{BTreeMap, BTreeSet};

use remus_math::compact_sort::CompactSort;
use remus_math::curves::Circle3D;
use remus_math::nurbs::decompose::{BezierPatch, surface_to_bezier_patches};
use remus_math::nurbs::knot_ops::{surface_knot_insert_u, surface_knot_insert_v};
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::compound::{Compound, CompoundId};
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::ShellId;
use remus_topology::solid::SolidId;
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire, WireId};

use crate::OperationsError;
use crate::boolean::{FaceSpec, assemble_solid_mixed_with_history};
use crate::boundary_evolution::CollectEntityMap;
use crate::dot_normal_point;
use crate::evolution::EvolutionMap;

/// Operation name carried by [`OperationsError::Unsupported`] refusals.
const OP: &str = "split";

/// Deflection for the closing volume checks. `solid_volume` integrates
/// analytic surfaces in closed form, so this only bounds the fallback paths.
const VOLUME_DEFLECTION: f64 = 0.01;

/// Samples used to outline a curved cap loop for the containment test.
const LOOP_SAMPLES: usize = 32;

/// Samples used to bound a curve with no closed-form extremes.
const RANGE_SAMPLES: usize = 128;

/// How nearly parallel a rim circle's axis must be to the cutting plane's
/// normal before the section through that rim is accepted as a circle.
const AXIS_PARALLEL_COSINE: f64 = 1.0 - 1e-9;

/// Most Bezier patches a NURBS face's crossing search examines.
const NURBS_PATCH_BUDGET: usize = 256;

/// Deepest a NURBS face's crossing search quarters one Bezier patch.
const NURBS_MAX_DEPTH: usize = 8;

/// Most witness points a NURBS face's crossing search tests against the
/// face's trim.
const NURBS_TRIM_TESTS: usize = 32;

/// Best witnesses a NURBS face's crossing search keeps per side, to polish
/// when the patch search alone proves nothing.
const NURBS_POLISH_SEEDS: usize = 4;

/// Most ascent steps one polished witness takes.
const NURBS_POLISH_STEPS: usize = 32;

/// Relative slack on the volume-sum identity. The halves reuse the input's own
/// surfaces and `solid_volume` is exact on them, so the only difference is
/// accumulated floating-point rounding. Never widened to admit a case: a split
/// whose halves do not add up is wrong.
const VOLUME_SUM_RELATIVE_SLACK: f64 = 1e-9;

fn unsupported(reason: impl Into<String>) -> OperationsError {
    OperationsError::Unsupported {
        operation: OP,
        reason: reason.into(),
    }
}

/// Result of splitting a solid: two halves.
#[derive(Debug)]
pub struct SplitResult {
    /// The half on the positive side of the cutting plane (same side as normal).
    pub positive: SolidId,
    /// The half on the negative side of the cutting plane.
    pub negative: SolidId,
}

/// Which half of the cut a piece of the body belongs to.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Side {
    Pos,
    Neg,
}

impl Side {
    const fn name(self) -> &'static str {
        match self {
            Self::Pos => "positive",
            Self::Neg => "negative",
        }
    }
}

/// How the cutting plane meets one edge of the body.
#[derive(Clone, Copy)]
enum EdgeCut {
    /// The edge lies wholly on one side. Touching the plane at a point is
    /// allowed; straddling it is not.
    Whole(Side),
    /// A straight edge the plane crosses once, already split in two.
    Crossed {
        /// The point of the edge on the cutting plane.
        vertex: VertexId,
        /// The piece on the positive side, oriented like the source edge.
        pos: EdgeId,
        /// The piece on the negative side, oriented like the source edge.
        neg: EdgeId,
    },
}

/// The boundary the cut opened in one face, and the edge that closed it again.
///
/// The same curve bounds the trimmed face and the cap, so the two must share
/// one edge: that is what makes the cap's hole the bore's own rim rather than
/// a second circle lying on top of it.
#[derive(Clone, Copy)]
struct Connector {
    edge: EdgeId,
    /// The STORED wire sense the trimmed face uses for `edge`. The cap must
    /// traverse the edge opposite to the trimmed face's EFFECTIVE sense
    /// (stored XOR `face_reversed`), which is what pairs them across it.
    forward: bool,
    /// A closed rim (a bore's cross-section) rather than a straight chord.
    ring: bool,
    /// Whether the trimmed face is stored reversed. A reversed face (a bore
    /// wall) flips every stored sense's effective direction, so the cap's
    /// opposing sense must fold this in — negating `forward` alone pairs
    /// correctly only against non-reversed faces.
    face_reversed: bool,
}

/// One half under construction: the faces it takes whole or trimmed, and the
/// cut curves its cap has to close.
struct Half {
    side: Side,
    faces: Vec<FaceId>,
    /// Input-face arena index each `faces` entry derives from, in step.
    sources: Vec<usize>,
    connectors: Vec<Connector>,
}

/// Construction-derived face evolution of a split, one map per half.
///
/// Carried faces and trimmed faces are `modified` from their source; each
/// half's cap is synthesised by the operation and reported `unresolved`
/// with no candidates, following the boolean faithful path's convention.
#[derive(Debug)]
pub struct SplitEvolution {
    /// Evolution of the positive half's faces.
    pub positive: EvolutionMap,
    /// Evolution of the negative half's faces.
    pub negative: EvolutionMap,
}

/// Split a solid into two halves along a plane.
///
/// The cutting plane is defined by a point and a normal. The `positive` half
/// contains the geometry on the side the normal points toward; the `negative`
/// half contains the rest.
///
/// # Algorithm
///
/// 1. Every edge of the shell is classified against the plane and, where the
///    plane crosses it, split in two at the crossing point — once, so both
///    adjacent faces reuse the same pieces.
/// 2. A face wholly on one side is carried through verbatim, keeping its
///    surface, its curved edges, its orientation and all of its inner wires.
/// 3. A face the plane trims keeps the whole edges on its side, the split
///    pieces of the edges it crosses, and the inner wires that stay with it;
///    the gap left in its boundary is closed with the curve the plane cut
///    across it — a chord for a planar face, a rim circle for a bore wall.
/// 4. Those same cut curves, traversed the other way round, are assembled into
///    the cap that closes each half. A rim circle enclosed by the section
///    becomes a hole in the cap.
/// 5. Both halves are validated, required to enclose positive volume, and
///    required to add back up to the input.
///
/// When steps 1–4 have no exact construction for the cut (the plane crosses
/// a curved edge, a non-planar face other than square to a cylinder's axis,
/// or one of a face's inner wires; contains an edge while crossing the
/// interior; or cuts a face into more than one piece), the halves come from
/// the exact half-space booleans instead and pass the same step-5 gates. A
/// half may then hold more than one disjoint piece, as a boolean result can.
///
/// Steps 1–4 cut the outer shell. A cavity shell the plane is proven to miss
/// is copied into the half on its side before step 5; one the plane meets, or
/// is not proven to miss, takes the half-space booleans too.
///
/// # Errors
///
/// Returns [`OperationsError::InvalidInput`] if `plane_normal` is zero-length
/// or the plane leaves the body entirely on one side.
///
/// Returns [`OperationsError::Unsupported`] when the plane does not cross
/// the solid's interior but contains an edge of it (it only touches the body
/// along an edge or face), or when neither the trimmer nor the exact
/// half-space booleans can build the halves — the reason then names the
/// trimmer's refusal and the boolean's.
pub fn split(
    topo: &mut Topology,
    solid: SolidId,
    plane_point: Point3,
    plane_normal: Vec3,
) -> Result<SplitResult, OperationsError> {
    Ok(split_with_evolution(topo, solid, plane_point, plane_normal)?.0)
}

/// Split a solid into volumetric cells using a first-class sheet body.
///
/// This is distinct from [`split`]: the tool is an existing sheet shell, its
/// faces participate in the GFA arrangement without acquiring a volumetric
/// meaning, and the result is a compound because a cellular split can contain
/// more than two regions. The currently qualified exact subset is a connected,
/// single-face cylindrical sheet and therefore returns two cells in stable
/// inside-then-outside order.
///
/// # Errors
///
/// Refuses non-sheet roots and sheet geometries outside the qualified subset.
/// Every result cell must validate, enclose positive volume, and the cell
/// volumes must sum to the input volume. Any failure rolls the entire operation
/// back.
pub fn split_by_sheet(
    topo: &mut Topology,
    solid: SolidId,
    sheet: remus_topology::shell::ShellId,
) -> Result<CompoundId, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let input_volume = crate::measure::solid_volume(topo, solid, VOLUME_DEFLECTION)?;
        let regions = remus_algo::gfa::split_by_sheet(topo, solid, sheet)?;
        if regions.len() < 2 {
            return Err(unsupported(format!(
                "sheet arrangement produced {} region(s); at least two are required",
                regions.len()
            )));
        }

        let mut sum = 0.0;
        for (index, &region) in regions.iter().enumerate() {
            let report = crate::validate::validate_solid(topo, region)?;
            if !report.is_valid() {
                let detail: Vec<&str> = report
                    .issues
                    .iter()
                    .filter(|issue| issue.severity == crate::validate::Severity::Error)
                    .map(|issue| issue.description.as_str())
                    .collect();
                return Err(unsupported(format!(
                    "sheet-split region {index} failed validation ({})",
                    detail.join("; ")
                )));
            }
            let volume = crate::measure::solid_volume(topo, region, VOLUME_DEFLECTION)?;
            if !volume.is_finite() || volume <= 0.0 {
                return Err(unsupported(format!(
                    "sheet-split region {index} encloses no volume ({volume})"
                )));
            }
            sum += volume;
        }

        let slack = (input_volume.abs() * VOLUME_SUM_RELATIVE_SLACK).max(Tolerance::new().linear);
        if (sum - input_volume).abs() > slack {
            return Err(unsupported(format!(
                "sheet-split regions enclose {sum} but the body encloses {input_volume}; \
                 the split did not conserve the model"
            )));
        }

        Ok(topo.add_compound(Compound::new(regions)))
    })
}

/// [`split`] with construction-derived face evolution for both halves.
///
/// The mapping is recorded while the halves are built — which source face
/// each carried or trimmed face came from — never recovered geometrically
/// after the fact. The half-space boolean route keeps that promise: it takes
/// the GFA's construction-derived face origins, and refuses rather than fall
/// back to a geometric match.
///
/// # Errors
///
/// Exactly [`split`]'s errors.
pub fn split_with_evolution(
    topo: &mut Topology,
    solid: SolidId,
    plane_point: Point3,
    plane_normal: Vec3,
) -> Result<(SplitResult, SplitEvolution), OperationsError> {
    // Trimming mints connector faces and each half assembles (allocating
    // wires/faces/shells/solids) BEFORE the per-half gates and the
    // volume-sum veto run, so a late refusal would leave half-built
    // topology behind without this wrapper.
    remus_topology::transaction::run_transacted(topo, |topo| {
        split_with_evolution_impl(topo, solid, plane_point, plane_normal, Route::WithFallback)
    })
}

/// [`split_with_evolution`] restricted to the native topology trimmer: no
/// half-space boolean fallback. For callers that run their own exact cut when
/// the trimmer refuses, and so must see that refusal rather than a boolean
/// result whose cap provenance they would then have to re-derive.
///
/// # Errors
///
/// [`split`]'s errors, with every configuration the trimmer cannot build
/// refused as [`OperationsError::Unsupported`].
pub(crate) fn split_planar_with_evolution(
    topo: &mut Topology,
    solid: SolidId,
    plane_point: Point3,
    plane_normal: Vec3,
) -> Result<(SplitResult, SplitEvolution), OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        split_with_evolution_impl(topo, solid, plane_point, plane_normal, Route::PlanarOnly)
    })
}

/// Whether a split may fall back to the exact half-space booleans.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Route {
    WithFallback,
    PlanarOnly,
}

/// [`split_with_evolution`] without the transaction wrapper.
///
/// Only the wrapped entry points are safe to call on live topology.
fn split_with_evolution_impl(
    topo: &mut Topology,
    solid: SolidId,
    plane_point: Point3,
    plane_normal: Vec3,
    route: Route,
) -> Result<(SplitResult, SplitEvolution), OperationsError> {
    let tol = Tolerance::new();
    let normal = plane_normal.normalize()?;
    let d = dot_normal_point(normal, plane_point);

    let (cavity_shells, outer_shell) = {
        let data = topo.solid(solid)?;
        (data.inner_shells().to_vec(), data.outer_shell())
    };
    let all_faces: Vec<FaceId> = topo.shell(outer_shell)?.faces().to_vec();

    // Scale-relative slack for "is this point on the plane", following the
    // crate's own `approx_eq` convention. Never loosened to admit a case.
    let eps = tol.linear.max(model_span(topo, &all_faces)? * tol.relative);

    let mut contact = plane_contact(topo, &all_faces, normal, d, eps)?;
    let body = BodyShells::of_solid(solid);
    // The edges alone leave a side unreached: a curved face may still bow
    // across the plane between edges clear of it (a sphere's bulge between
    // its equator arcs, a torus between its seams).
    for &fid in &all_faces {
        let want = Reach {
            above: contact.hi <= eps,
            below: contact.lo >= -eps,
        };
        if !want.above && !want.below {
            break;
        }
        let (lo, hi) = face_interior_reach(topo, &body, fid, normal, d, eps, want)?;
        contact.lo = contact.lo.min(lo);
        contact.hi = contact.hi.max(hi);
    }
    if contact.lo >= -eps || contact.hi <= eps {
        // No part of the body reaches across the plane: it misses the body,
        // or only touches it.
        return Err(match contact.contained {
            Some(edge) => unsupported(format!(
                "the cutting plane does not cross the solid's interior; it only \
                 touches the body and contains edge {} of the solid, so there \
                 is nothing to split",
                edge.index()
            )),
            None => OperationsError::InvalidInput {
                reason: "cutting plane does not split the solid (entirely on one side)".into(),
            },
        });
    }

    // The trimmer cuts the outer shell only. A cavity proven clear of the
    // plane travels whole with the half on its side; one the plane meets (or
    // may meet) leaves the cut to the half-space booleans, which open it onto
    // the section.
    let planar = match cavity_sides(topo, &cavity_shells, normal, d, eps)? {
        Some(cavities) => remus_topology::transaction::run_transacted(topo, |topo| {
            planar_split(topo, solid, &all_faces, &cavities, normal, d, eps, tol)
        }),
        None => Err(unsupported(
            "the cutting plane meets a cavity shell, or is not proven clear of it; \
             the trimmer cuts only the outer shell",
        )),
    };
    match planar {
        Err(OperationsError::Unsupported { reason, .. }) if route == Route::WithFallback => {
            // The trimmer has no exact construction for this cut (a curved
            // edge, a non-planar face, a hole turned notch, ...). The two
            // half-space booleans build the same halves exactly.
            remus_topology::transaction::run_transacted(topo, |topo| {
                half_space_split(topo, solid, normal, d, tol)
            })
            .map_err(|fallback| {
                if let OperationsError::EmptyResult { reason } = &fallback {
                    // The exact boolean found no material on one side: the
                    // plane does not split the body. A face's interior can be
                    // read as crossing only where its sampled trim test
                    // misplaces a point beside its boundary; this is where
                    // such a misreading comes back to the miss it was.
                    log::debug!("split: a half-space half is empty ({reason})");
                    return OperationsError::InvalidInput {
                        reason: "cutting plane does not split the solid (entirely on one side)"
                            .into(),
                    };
                }
                unsupported(format!(
                    "{reason}; the exact half-space boolean fallback also refused \
                     ({fallback})"
                ))
            })
        }
        other => other,
    }
}

/// The side of the plane each cavity shell lies on, or `None` when one of
/// them is not proven clear of it.
///
/// A cavity is on a side only when the whole range it is proven to lie
/// within ([`crate::measure::cavity_plane_range`]) is further than `eps` from the
/// plane. A range the plane passes through proves nothing about a curved
/// cavity inside it, and an unbounded one never clears.
fn cavity_sides(
    topo: &Topology,
    cavities: &[ShellId],
    normal: Vec3,
    d: f64,
    eps: f64,
) -> Result<Option<Vec<(ShellId, Side)>>, OperationsError> {
    let mut sides = Vec::with_capacity(cavities.len());
    for &cavity in cavities {
        let (lo, hi) = crate::measure::cavity_plane_range(topo, cavity, normal, d)?;
        let side = if lo > eps {
            Side::Pos
        } else if hi < -eps {
            Side::Neg
        } else {
            // Also where the range is unbounded or not a number.
            return Ok(None);
        };
        sides.push((cavity, side));
    }
    Ok(Some(sides))
}

/// How the body meets the cutting plane: the signed-distance extent over its
/// edges (widened by any face proven to reach further), and the first edge the
/// plane contains.
struct PlaneContact {
    lo: f64,
    hi: f64,
    contained: Option<EdgeId>,
}

fn plane_contact(
    topo: &Topology,
    all_faces: &[FaceId],
    normal: Vec3,
    d: f64,
    eps: f64,
) -> Result<PlaneContact, OperationsError> {
    let mut seen: BTreeSet<usize> = BTreeSet::new();
    let mut contact = PlaneContact {
        lo: f64::INFINITY,
        hi: f64::NEG_INFINITY,
        contained: None,
    };
    for &fid in all_faces {
        for eid in face_edges(topo, fid)? {
            if !seen.insert(eid.index()) {
                continue;
            }
            let (lo, hi) = edge_range(topo, eid, normal, d)?;
            contact.lo = contact.lo.min(lo);
            contact.hi = contact.hi.max(hi);
            if contact.contained.is_none() && lo >= -eps && hi <= eps {
                contact.contained = Some(eid);
            }
        }
    }
    Ok(contact)
}

/// Which sides of the plane a face still has to be proven to reach.
#[derive(Clone, Copy)]
struct Reach {
    /// Strictly above (`> eps` along the normal).
    above: bool,
    /// Strictly below (`< -eps`).
    below: bool,
}

/// The signed distances `(lo, hi)` a face is proven to reach in its interior,
/// beyond its edges, on the sides `want` asks for; infinite where nothing was
/// proven.
///
/// A linear function over a face attains its extremes on the face's boundary
/// or at an interior critical point of its carrier, where the surface normal
/// is parallel to the plane's. Only the second needs looking at here:
///
/// * a plane has none (or is parallel, and constant);
/// * on a cylinder or cone the critical set is whole rulings, on which the
///   distance is constant; a ruling's piece of a bounded face ends on the
///   face's boundary at that same distance, so the edges reach it already.
///   A cone's apex is singular, so it is tried as a point;
/// * a sphere's are its two poles along the normal, `center ± r·n`;
/// * a torus's are the four points whose normal is `±n`, or — with the
///   normal along its axis — its top and bottom rings. A ring's piece of a
///   face that does not hold the whole ring ends on the face's boundary at
///   the ring's distance, so one point of each ring decides it;
/// * a NURBS face is searched patch by patch ([`nurbs_interior_reach`]).
///
/// A critical point counts only where the face's own trim holds it
/// ([`remus_check::classify::surface_point_in_face`]); a point the trim test
/// cannot decide proves nothing.
fn face_interior_reach(
    topo: &Topology,
    body: &BodyShells,
    fid: FaceId,
    normal: Vec3,
    d: f64,
    eps: f64,
    want: Reach,
) -> Result<(f64, f64), OperationsError> {
    let at = |p: Point3| dot_normal_point(normal, p) - d;
    let candidates: Vec<Point3> = match topo.face(fid)?.surface() {
        FaceSurface::Plane { .. } | FaceSurface::Cylinder(_) => Vec::new(),
        FaceSurface::Cone(cone) => vec![cone.apex()],
        FaceSurface::Sphere(sphere) => {
            let offset = normal * sphere.radius();
            vec![sphere.center() + offset, sphere.center() - offset]
        }
        FaceSurface::Torus(torus) => {
            use remus_geometry::bounds::surface::torus_direction_criticals;
            if let (Some(mut up), Some(down)) = (
                torus_direction_criticals(torus, normal),
                torus_direction_criticals(torus, -normal),
            ) {
                up.extend(down);
                up
            } else {
                // The normal lies along the axis, to within the helper's
                // cutoff: the critical sets are (nearly) the top and bottom
                // rings. Their points of furthest reach lie where the
                // normal's radial part points, which on a large torus can
                // still add `R·|w|` past the tolerance, so read the rings
                // there, both ways round.
                // Read the radial part in the torus's own frame, so the
                // probes stay on the surface whatever rounding is left in
                // the normal's axial part.
                let axis = torus.z_axis();
                let (wx, wy) = (normal.dot(torus.x_axis()), normal.dot(torus.y_axis()));
                let len = wx.hypot(wy);
                let radial = if len > 0.0 && len.is_finite() {
                    torus.x_axis() * (wx / len) + torus.y_axis() * (wy / len)
                } else {
                    torus.x_axis()
                };
                let out = radial * torus.major_radius();
                let lift = axis * torus.minor_radius();
                let c = torus.center();
                vec![
                    c + out + lift,
                    c + out - lift,
                    c - out + lift,
                    c - out - lift,
                ]
            }
        }
        FaceSurface::Nurbs(surface) => {
            return Ok(nurbs_interior_reach(
                FaceTrim::new(topo, body, fid, NURBS_TRIM_TESTS),
                surface,
                normal,
                d,
                eps,
                want,
            ));
        }
    };

    let mut trim = FaceTrim::new(topo, body, fid, candidates.len());
    let mut reach = (f64::INFINITY, f64::NEG_INFINITY);
    for p in candidates {
        let x = at(p);
        let wanted = (want.above && x > eps) || (want.below && x < -eps);
        if wanted && trim.contains(p) {
            reach = (reach.0.min(x), reach.1.max(x));
        }
    }
    Ok(reach)
}

/// Trim membership of carrier points of one face of `body`, its trim read once on first
/// use and at most `tests` points tested. A point the trim test cannot decide,
/// or one past the budget, is not counted.
struct FaceTrim<'a> {
    topo: &'a Topology,
    body: &'a BodyShells,
    fid: FaceId,
    prepared: Prepared<'a>,
    tests: usize,
}

/// A face's trim, read on first use.
enum Prepared<'a> {
    Unread,
    Read(Box<remus_check::classify::PreparedFaceTrim<'a>>),
    /// The trim could not be read: no point of the face is counted.
    Unreadable,
}

impl<'a> FaceTrim<'a> {
    const fn new(topo: &'a Topology, body: &'a BodyShells, fid: FaceId, tests: usize) -> Self {
        Self {
            topo,
            body,
            fid,
            prepared: Prepared::Unread,
            tests,
        }
    }

    fn contains(&mut self, p: Point3) -> bool {
        if self.tests == 0 {
            return false;
        }
        self.tests -= 1;
        if matches!(self.prepared, Prepared::Unread) {
            self.prepared = match remus_check::classify::PreparedFaceTrim::of_body(
                self.topo, self.body, self.fid,
            ) {
                Ok(trim) => Prepared::Read(Box::new(trim)),
                Err(_) => Prepared::Unreadable,
            };
        }
        match &self.prepared {
            Prepared::Read(trim) => matches!(trim.contains(p), Ok(true)),
            Prepared::Unread | Prepared::Unreadable => false,
        }
    }
}

/// A Bezier patch queued for [`nurbs_interior_reach`], ordered by how far its
/// control net reaches past the plane on a wanted side, furthest first.
struct QueuedPatch {
    beyond: f64,
    depth: usize,
    patch: BezierPatch,
}

impl PartialEq for QueuedPatch {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl Eq for QueuedPatch {}

impl PartialOrd for QueuedPatch {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for QueuedPatch {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        // Deeper patches second on ties, so the order is deterministic.
        self.beyond
            .total_cmp(&other.beyond)
            .then_with(|| other.depth.cmp(&self.depth))
    }
}

/// [`face_interior_reach`] for a NURBS face: a bounded search over its Bezier
/// patches.
///
/// With positive weights a patch lies in the hull of its control net, so a
/// patch whose net stays on the near side of `±eps` cannot reach across and
/// is dropped. A patch whose net does reach across offers its corners (which
/// lie on the surface) and its centre as witnesses; a witness beyond the plane
/// that the face's trim holds proves the crossing. Otherwise the patch is
/// quartered, up to [`NURBS_MAX_DEPTH`] levels. Patches are searched furthest
/// past the plane first, up to [`NURBS_PATCH_BUDGET`] patches and
/// [`NURBS_TRIM_TESTS`] trim tests. A search that runs out proves nothing —
/// the face is then placed by its edges, as before, and the closing volume
/// check still stands. (A carrier that reaches past the plane only outside
/// its face's trim is the case that runs out.)
fn nurbs_interior_reach(
    mut trim: FaceTrim<'_>,
    surface: &NurbsSurface,
    normal: Vec3,
    d: f64,
    eps: f64,
    want: Reach,
) -> (f64, f64) {
    let at = |p: Point3| dot_normal_point(normal, p) - d;
    let mut reach = (f64::INFINITY, f64::NEG_INFINITY);
    if surface
        .weights()
        .iter()
        .flatten()
        .any(|w| !w.is_finite() || *w <= 0.0)
    {
        return reach;
    }
    let Ok(patches) = surface_to_bezier_patches(surface) else {
        return reach;
    };
    // How far a patch's net reaches past the plane on a side still wanted;
    // `None` when it cannot reach across at all.
    let beyond = |patch: &BezierPatch, above: bool, below: bool| -> Option<f64> {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for &p in patch.surface.control_points().iter().flatten() {
            let x = at(p);
            lo = lo.min(x);
            hi = hi.max(x);
        }
        let up = if above && hi > eps { hi - eps } else { 0.0 };
        let down = if below && lo < -eps { -eps - lo } else { 0.0 };
        let reach = up.max(down);
        (reach > 0.0).then_some(reach)
    };

    let mut queue = std::collections::BinaryHeap::new();
    for patch in patches {
        if let Some(beyond) = beyond(&patch, want.above, want.below) {
            queue.push(QueuedPatch {
                beyond,
                depth: 0,
                patch,
            });
        }
    }
    let mut tested: BTreeSet<[u64; 3]> = BTreeSet::new();
    let mut budget = NURBS_PATCH_BUDGET;
    // The furthest witnesses seen on each side, `(reach past the plane, u, v)`,
    // for the polish below.
    let mut seeds_above: Vec<(f64, f64, f64)> = Vec::new();
    let mut seeds_below: Vec<(f64, f64, f64)> = Vec::new();
    let keep = |seeds: &mut Vec<(f64, f64, f64)>, seed: (f64, f64, f64)| {
        seeds.push(seed);
        seeds.compact_sort_by(|a, b| b.0.total_cmp(&a.0));
        seeds.truncate(NURBS_POLISH_SEEDS);
    };
    while let Some(QueuedPatch { depth, patch, .. }) = queue.pop() {
        let above = want.above && reach.1 <= eps;
        let below = want.below && reach.0 >= -eps;
        if (!above && !below) || budget == 0 || trim.tests == 0 {
            break;
        }
        budget -= 1;

        let net = patch.surface.control_points();
        // Patch knots are the source surface's own parameters.
        let (u0, u1) = patch.surface.domain_u();
        let (v0, v1) = patch.surface.domain_v();
        let (um, vm) = (f64::midpoint(u0, u1), f64::midpoint(v0, v1));
        let mut witnesses: Vec<(Point3, f64, f64)> = Vec::with_capacity(5);
        witnesses.push((patch.surface.evaluate(um, vm), um, vm));
        if let (Some(first), Some(last)) = (net.first(), net.last()) {
            let corners = [
                (first.first(), u0, v0),
                (first.last(), u0, v1),
                (last.first(), u1, v0),
                (last.last(), u1, v1),
            ];
            for (p, u, v) in corners {
                if let Some(&p) = p {
                    witnesses.push((p, u, v));
                }
            }
        }
        for (p, u, v) in witnesses {
            let x = at(p);
            if above {
                keep(&mut seeds_above, (x, u, v));
            }
            if below {
                keep(&mut seeds_below, (-x, u, v));
            }
            if !((above && x > eps) || (below && x < -eps)) {
                continue;
            }
            // Neighbouring patches share their corners: test each point once.
            if tested.insert([p.x().to_bits(), p.y().to_bits(), p.z().to_bits()])
                && trim.contains(p)
            {
                reach = (reach.0.min(x), reach.1.max(x));
            }
        }

        if depth < NURBS_MAX_DEPTH
            && let Some(quarters) = quarter_patch(&patch.surface)
        {
            for quarter in quarters {
                if let Some(beyond) = beyond(&quarter, above, below) {
                    queue.push(QueuedPatch {
                        beyond,
                        depth: depth + 1,
                        patch: quarter,
                    });
                }
            }
        }
    }

    // A peak narrower than the deepest patches can sit between every grid
    // witness. Climb from the furthest witnesses seen to the surface's own
    // extreme along the normal, and offer that point instead.
    trim.tests += NURBS_POLISH_SEEDS;
    for (sign, seeds) in [(1.0, seeds_above), (-1.0, seeds_below)] {
        for (_, u, v) in seeds {
            let side_wanted = if sign > 0.0 {
                want.above && reach.1 <= eps
            } else {
                want.below && reach.0 >= -eps
            };
            if !side_wanted {
                break;
            }
            let p = climb(surface, normal, sign, u, v);
            let x = at(p);
            if sign * x > eps
                && tested.insert([p.x().to_bits(), p.y().to_bits(), p.z().to_bits()])
                && trim.contains(p)
            {
                reach = (reach.0.min(x), reach.1.max(x));
            }
        }
    }
    reach
}

/// Climb a NURBS surface from `(u, v)` toward a local maximum of
/// `sign · normal · S(u, v)`, within its domain: Newton steps where the
/// Hessian is negative definite, gradient steps otherwise, each accepted only
/// if it climbs. Returns the point reached.
fn climb(surface: &NurbsSurface, normal: Vec3, sign: f64, u: f64, v: f64) -> Point3 {
    let (u0, u1) = surface.domain_u();
    let (v0, v1) = surface.domain_v();
    let span = (u1 - u0).hypot(v1 - v0);
    let height =
        |u: f64, v: f64| sign * normal.dot(surface.evaluate(u, v) - Point3::new(0.0, 0.0, 0.0));
    let (mut u, mut v) = (u.clamp(u0, u1), v.clamp(v0, v1));
    let mut best = height(u, v);
    for _ in 0..NURBS_POLISH_STEPS {
        let ders = surface.derivatives(u, v, 2);
        let at = |k: usize, l: usize| {
            ders.get(k)
                .and_then(|row| row.get(l))
                .map_or(0.0, |d| sign * normal.dot(*d))
        };
        let (gu, gv) = (at(1, 0), at(0, 1));
        let (huu, huv, hvv) = (at(2, 0), at(1, 1), at(0, 2));
        let det = huu.mul_add(hvv, -(huv * huv));
        let (mut du, mut dv) = if huu < 0.0 && det > 0.0 {
            // Newton: solve H·d = −g.
            ((huv * gv - hvv * gu) / det, (huv * gu - huu * gv) / det)
        } else {
            let g = gu.hypot(gv);
            if g == 0.0 || !g.is_finite() {
                break;
            }
            (gu / g * span * 0.1, gv / g * span * 0.1)
        };
        if !du.is_finite() || !dv.is_finite() {
            break;
        }
        let mut climbed = false;
        for _ in 0..30 {
            let (nu, nv) = ((u + du).clamp(u0, u1), (v + dv).clamp(v0, v1));
            let h = height(nu, nv);
            if h > best {
                (u, v, best) = (nu, nv, h);
                climbed = true;
                break;
            }
            du *= 0.5;
            dv *= 0.5;
        }
        if !climbed {
            break;
        }
    }
    surface.evaluate(u, v)
}

/// Split a single-span Bezier patch at its parameter midpoints into four.
fn quarter_patch(surface: &NurbsSurface) -> Option<Vec<BezierPatch>> {
    let (u0, u1) = surface.domain_u();
    let (v0, v1) = surface.domain_v();
    let split = surface_knot_insert_u(surface, f64::midpoint(u0, u1), surface.degree_u()).ok()?;
    let split = surface_knot_insert_v(&split, f64::midpoint(v0, v1), split.degree_v()).ok()?;
    let quarters = surface_to_bezier_patches(&split).ok()?;
    (quarters.len() == 4).then_some(quarters)
}

/// A `2 * span` cube standing on the plane through `foot`, on the side
/// `outward` points to, and its face on the plane.
fn half_space_tool(
    topo: &mut Topology,
    foot: Point3,
    outward: Vec3,
    span: f64,
) -> Result<(SolidId, FaceId), OperationsError> {
    use remus_math::mat::Mat4;
    use remus_topology::explorer::solid_faces;

    // Right-handed: u x v = outward, so the box's local +z is `outward`.
    let (u, v) = plane_basis(outward);
    let corner = foot - (u + v) * span;
    let tool = crate::primitives::make_box(topo, 2.0 * span, 2.0 * span, 2.0 * span)?;
    crate::transform::transform_solid(
        topo,
        tool,
        &Mat4([
            [u.x(), v.x(), outward.x(), corner.x()],
            [u.y(), v.y(), outward.y(), corner.y()],
            [u.z(), v.z(), outward.z(), corner.z()],
            [0.0, 0.0, 0.0, 1.0],
        ]),
    )?;
    let cap = solid_faces(topo, tool)?
        .into_iter()
        .find(|&f| {
            topo.face(f).is_ok_and(|face| {
                face.effective_plane_normal()
                    .is_some_and(|n| n.dot(outward) < -AXIS_PARALLEL_COSINE)
            })
        })
        .ok_or_else(|| unsupported("the half-space tool has no face on the cutting plane"))?;
    Ok((tool, cap))
}

/// Split by the two exact half-space booleans: each half is the body
/// intersected with a box on its own side of the plane.
///
/// The boxes are sized from the body's conservative bounding box and oriented
/// to the plane, so only their faces on the plane can meet the body. The
/// booleans are exact-only and construction-tracked: an input face carried or
/// trimmed into a half is `modified` from its source, and the box's face on
/// the plane (the cap) is `unresolved` with no candidates, exactly as in the
/// trimmer. Both halves pass the trimmer's own gates — valid, positive
/// volume, and volumes that add back up to the body.
fn half_space_split(
    topo: &mut Topology,
    solid: SolidId,
    normal: Vec3,
    d: f64,
    tol: Tolerance,
) -> Result<(SplitResult, SplitEvolution), OperationsError> {
    use remus_topology::explorer::solid_faces;

    let bounds = crate::measure::conservative_solid_bounding_box(topo, solid)?;
    let center = bounds.min + (bounds.max - bounds.min) * 0.5;
    let radius = (bounds.max - bounds.min).length() * 0.5;
    // Every body point lies within `radius` of `center`, and the plane meets
    // the body, so `center` lies within `radius` of the plane. With each box's
    // sides `2 * radius` out from the foot of `center` on the plane and its
    // far face `4 * radius` from the plane, every face but the cap sits
    // strictly outside the body's box.
    let span = 2.0 * radius;
    if !span.is_finite() || span <= tol.linear {
        return Err(unsupported(
            "the body has no finite extent to size a half-space from",
        ));
    }
    let foot = center - normal * (dot_normal_point(normal, center) - d);
    let inputs: BTreeSet<usize> = solid_faces(topo, solid)?
        .into_iter()
        .map(remus_topology::arena::Id::index)
        .collect_btree_set();

    // Both halves are tried before any refusal is returned: an empty half
    // means the plane does not split the body, whichever half refused first.
    let mut built = Vec::with_capacity(2);
    let mut refusal = None;
    for (side, outward) in [(Side::Pos, normal), (Side::Neg, -normal)] {
        match half_space_half(topo, solid, &inputs, foot, outward, span, side) {
            Ok(half) => built.push(half),
            Err(empty @ OperationsError::EmptyResult { .. }) => return Err(empty),
            Err(error) => {
                refusal.get_or_insert(error);
            }
        }
    }
    if let Some(error) = refusal {
        return Err(error);
    }
    conserve(topo, solid, built, tol)
}

/// One half of [`half_space_split`]: the body intersected with the box on
/// `side` of the plane, gated, with its construction-derived face evolution.
/// A half with none of the body is [`OperationsError::EmptyResult`].
#[allow(clippy::too_many_arguments)]
fn half_space_half(
    topo: &mut Topology,
    solid: SolidId,
    inputs: &BTreeSet<usize>,
    foot: Point3,
    outward: Vec3,
    span: f64,
    side: Side,
) -> Result<(SolidId, f64, EvolutionMap), OperationsError> {
    use crate::boolean::BooleanOp;
    use remus_topology::explorer::solid_faces;

    // Each half is an intersection with its own side's box: the same
    // construction for both halves, so neither depends on the other's
    // boolean succeeding first.
    let (tool, cap) = half_space_tool(topo, foot, outward, span)?;
    let (half, history) =
        crate::boolean::boolean_with_evolution(topo, BooleanOp::Intersect, solid, tool)?;
    // The tool was scaffolding: retire it so the session does not keep an
    // orphan cube. Entities the half shares with it stay live. Best
    // effort — a retirement refused over an unrelated session problem
    // only leaves the orphan behind, as the other boolean tools do.
    if let Err(error) = topo.delete_solid(tool) {
        log::debug!("split: half-space tool left in the arena: {error}");
    }
    // An intersection with no common material is the empty-solid
    // sentinel: the plane leaves the body on the other side.
    if solid_faces(topo, half)?.is_empty() {
        return Err(OperationsError::EmptyResult {
            reason: format!("the {} half-space holds none of the body", side.name()),
        });
    }
    if !history.origin.is_exact() || !history.generated.is_empty() {
        return Err(unsupported(format!(
            "the half-space boolean for the {} half has no construction-derived \
             face history",
            side.name()
        )));
    }
    let mut evo = EvolutionMap::exact();
    // Source order, so the map is built deterministically.
    let sources: BTreeMap<usize, &Vec<usize>> = history
        .modified
        .iter()
        .map(|(&src, out)| (src, out))
        .collect_entity_map();
    for (src, outputs) in sources {
        for &out in outputs {
            if src == cap.index() {
                // The cap: synthesised by the operation, as in the trimmer.
                evo.add_unresolved(out, Vec::new());
            } else if inputs.contains(&src) {
                evo.add_modified(src, out);
            } else {
                return Err(unsupported(format!(
                    "a side of the half-space tool entered the {} half",
                    side.name()
                )));
            }
        }
    }
    for (&out, candidates) in &history.unresolved {
        evo.add_unresolved(out, candidates.clone());
    }
    let volume = gate(topo, half, side)?;
    Ok((half, volume, evo))
}

/// Require the halves to add back up to the body, and hand them back.
///
/// The halves are a decomposition of the input, so this identity is exact up
/// to rounding. It is the strongest single check available here: it catches
/// a filled hole, a dropped face and an inside-out cap alike.
fn conserve(
    topo: &Topology,
    solid: SolidId,
    mut built: Vec<(SolidId, f64, EvolutionMap)>,
    tol: Tolerance,
) -> Result<(SplitResult, SplitEvolution), OperationsError> {
    #[cfg(test)]
    if let Some(error) = conserve_failpoint::fire(topo, &built) {
        return Err(error);
    }

    let input_volume = crate::measure::solid_volume(topo, solid, VOLUME_DEFLECTION)?;
    let sum: f64 = built.iter().map(|(_, v, _)| v).sum();
    let slack = (input_volume.abs() * VOLUME_SUM_RELATIVE_SLACK).max(tol.linear);
    if (sum - input_volume).abs() > slack {
        return Err(unsupported(format!(
            "the two halves enclose {sum} but the body encloses {input_volume}; \
             the split did not conserve the model"
        )));
    }

    if built.len() != 2 {
        return Err(unsupported("split did not produce two halves"));
    }
    let (neg_solid, _, neg_evo) = built.pop().ok_or_else(|| unsupported("missing half"))?;
    let (pos_solid, _, pos_evo) = built.pop().ok_or_else(|| unsupported("missing half"))?;
    Ok((
        SplitResult {
            positive: pos_solid,
            negative: neg_solid,
        },
        SplitEvolution {
            positive: pos_evo,
            negative: neg_evo,
        },
    ))
}

/// Test-only failpoint at the start of [`conserve`]: both halves are already
/// assembled, gated and live in the arena when it fires, on the trimmer's
/// route and on the half-space fallback's alike, so a rollback test reaches
/// the latest allocation a split makes. Inert unless a test holds an
/// [`conserve_failpoint::Armed`] guard on its own thread.
#[cfg(test)]
mod conserve_failpoint {
    use std::cell::RefCell;

    use remus_topology::Topology;
    use remus_topology::solid::SolidId;

    use crate::OperationsError;
    use crate::evolution::EvolutionMap;

    /// One record per firing: the halves built so far and the arena's live
    /// solid count when the refusal was raised.
    pub(super) type Firing = (Vec<SolidId>, usize);

    thread_local! {
        static ARMED: RefCell<Option<Vec<Firing>>> = const { RefCell::new(None) };
    }

    /// Arms the failpoint on this thread until dropped.
    pub(super) struct Armed {
        _not_send: std::marker::PhantomData<*const ()>,
    }

    impl Armed {
        pub(super) fn arm() -> Self {
            ARMED.with(|armed| *armed.borrow_mut() = Some(Vec::new()));
            Self {
                _not_send: std::marker::PhantomData,
            }
        }

        pub(super) fn firings(self) -> Vec<Firing> {
            let recorded = ARMED.take().unwrap_or_default();
            drop(self);
            recorded
        }
    }

    impl Drop for Armed {
        fn drop(&mut self) {
            ARMED.with(|armed| *armed.borrow_mut() = None);
        }
    }

    pub(super) fn fire(
        topo: &Topology,
        built: &[(SolidId, f64, EvolutionMap)],
    ) -> Option<OperationsError> {
        ARMED.with(|armed| {
            let mut armed = armed.borrow_mut();
            let firings = armed.as_mut()?;
            if let Some((previous, _)) = firings.last() {
                assert!(
                    previous.iter().all(|&half| topo.solid(half).is_err()),
                    "the fallback must not see the trimmer's discarded halves"
                );
            }
            assert!(built.iter().all(|(half, _, _)| topo.solid(*half).is_ok()));
            firings.push((
                built.iter().map(|(half, _, _)| *half).collect(),
                topo.num_solids(),
            ));
            Some(super::unsupported(
                "test failpoint: refused after both halves were built",
            ))
        })
    }
}

/// The native topology trimmer: carry, trim and cap the outer shell's faces,
/// and copy each cavity shell into the half on its side of the plane.
#[allow(clippy::too_many_arguments)]
fn planar_split(
    topo: &mut Topology,
    solid: SolidId,
    all_faces: &[FaceId],
    cavities: &[(ShellId, Side)],
    normal: Vec3,
    d: f64,
    eps: f64,
    tol: Tolerance,
) -> Result<(SplitResult, SplitEvolution), OperationsError> {
    let cuts = classify_edges(topo, all_faces, normal, d, eps, tol)?;

    let mut positive = Half {
        side: Side::Pos,
        faces: Vec::new(),
        sources: Vec::new(),
        connectors: Vec::new(),
    };
    let mut negative = Half {
        side: Side::Neg,
        faces: Vec::new(),
        sources: Vec::new(),
        connectors: Vec::new(),
    };
    let mut straddled = 0usize;

    let body = BodyShells::of_solid(solid);
    for &fid in all_faces {
        match face_side(topo, &body, fid, &cuts, normal, d, eps)? {
            // Untouched: surface, curved edges, orientation and every inner
            // wire travel through as topology rather than as positions.
            Some(Side::Pos) => {
                positive.faces.push(fid);
                positive.sources.push(fid.index());
            }
            Some(Side::Neg) => {
                negative.faces.push(fid);
                negative.sources.push(fid.index());
            }
            None => {
                straddled += 1;
                for half in [&mut positive, &mut negative] {
                    let (face, connector) = trim_face(topo, fid, half.side, &cuts, normal, d, eps)?;
                    half.faces.push(face);
                    half.sources.push(fid.index());
                    half.connectors.push(connector);
                }
            }
        }
    }

    if straddled == 0 {
        return Err(OperationsError::InvalidInput {
            reason: "cutting plane does not split the solid (entirely on one side)".into(),
        });
    }

    let mut built = Vec::with_capacity(2);
    for half in [positive, negative] {
        let cap = build_cap(topo, &half.connectors, half.side, normal, d, eps)?;
        let sources = half.sources;
        let specs: Vec<FaceSpec> = half
            .faces
            .into_iter()
            .chain(std::iter::once(cap))
            .map(|face| FaceSpec::Existing { face, outer: None })
            .collect();
        let assembly = assemble_solid_mixed_with_history(topo, &specs, tol)?;
        let assembled = assembly.solid;
        let mut evo = EvolutionMap::exact();
        for (i, out) in assembly.faces_by_spec.iter().enumerate() {
            let Some(out) = out else { continue };
            match sources.get(i) {
                Some(&src) => evo.add_modified(src, out.index()),
                // The cap: synthesised by the operation, not derived from
                // any one input face.
                None => evo.add_unresolved(out.index(), Vec::new()),
            }
        }
        // Before the gate, so the half is validated and measured with its
        // cavities and the two volumes add back up to the body's.
        for &(cavity, side) in cavities {
            if side == half.side {
                for (src, out) in crate::copy::carry_cavity_shell(topo, cavity, assembled)? {
                    evo.add_modified(src, out.index());
                }
            }
        }
        let volume = gate(topo, assembled, half.side)?;
        built.push((assembled, volume, evo));
    }
    conserve(topo, solid, built, tol)
}

/// Require a half to be a valid solid enclosing positive volume, and return
/// that volume.
fn gate(topo: &Topology, half: SolidId, side: Side) -> Result<f64, OperationsError> {
    let report = crate::validate::validate_solid(topo, half)?;
    if !report.is_valid() {
        let detail: Vec<&str> = report
            .issues
            .iter()
            .filter(|i| i.severity == crate::validate::Severity::Error)
            .map(|i| i.description.as_str())
            .collect();
        return Err(unsupported(format!(
            "the {} half failed validation ({})",
            side.name(),
            detail.join("; ")
        )));
    }
    // A shell can pass the structural checks and still be turned inside out.
    let volume = crate::measure::solid_volume(topo, half, VOLUME_DEFLECTION)?;
    if !volume.is_finite() || volume <= 0.0 {
        return Err(unsupported(format!(
            "the {} half encloses no volume ({volume})",
            side.name()
        )));
    }
    Ok(volume)
}

/// Bounding-box diagonal over every vertex the shell references.
fn model_span(topo: &Topology, all_faces: &[FaceId]) -> Result<f64, OperationsError> {
    let mut bounds: Option<(Point3, Point3)> = None;
    for &fid in all_faces {
        for eid in face_edges(topo, fid)? {
            let edge = topo.edge(eid)?;
            for vid in [edge.start(), edge.end()] {
                let p = topo.vertex(vid)?.point();
                bounds = Some(match bounds {
                    None => (p, p),
                    Some((lo, hi)) => (
                        Point3::new(lo.x().min(p.x()), lo.y().min(p.y()), lo.z().min(p.z())),
                        Point3::new(hi.x().max(p.x()), hi.y().max(p.y()), hi.z().max(p.z())),
                    ),
                });
            }
        }
    }
    Ok(bounds.map_or(0.0, |(lo, hi)| (hi - lo).length()))
}

/// Every edge referenced by `fid`, outer wire first.
fn face_edges(topo: &Topology, fid: FaceId) -> Result<Vec<EdgeId>, OperationsError> {
    let face = topo.face(fid)?;
    let mut ids = Vec::new();
    for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oe in topo.wire(wid)?.edges() {
            ids.push(oe.edge());
        }
    }
    Ok(ids)
}

/// Classify every edge of the shell against the plane, splitting the ones it
/// crosses. Splitting here rather than per-face is what keeps the two faces
/// meeting along a cut edge still meeting along it afterwards.
fn classify_edges(
    topo: &mut Topology,
    all_faces: &[FaceId],
    normal: Vec3,
    d: f64,
    eps: f64,
    tol: Tolerance,
) -> Result<BTreeMap<usize, EdgeCut>, OperationsError> {
    let mut seen: BTreeSet<usize> = BTreeSet::new();
    let mut order: Vec<EdgeId> = Vec::new();
    for &fid in all_faces {
        for eid in face_edges(topo, fid)? {
            if seen.insert(eid.index()) {
                order.push(eid);
            }
        }
    }

    let mut cuts: BTreeMap<usize, EdgeCut> = BTreeMap::new();
    for eid in order {
        let (lo, hi) = edge_range(topo, eid, normal, d)?;
        let cut = if lo >= -eps && hi <= eps {
            // The plane contains this edge. Its two faces would each want it,
            // and only one of them can have it.
            return Err(unsupported(format!(
                "the cutting plane contains edge {} of the solid; splitting along \
                 an existing edge has no unambiguous answer",
                eid.index()
            )));
        } else if lo >= -eps {
            EdgeCut::Whole(Side::Pos)
        } else if hi <= eps {
            EdgeCut::Whole(Side::Neg)
        } else {
            split_edge(topo, eid, normal, d, tol)?
        };
        cuts.insert(eid.index(), cut);
    }
    Ok(cuts)
}

/// The range of signed distance to the cutting plane over the whole of `eid`'s
/// curve — not just its endpoints, which say nothing about an arc that bulges
/// across the plane between them.
fn edge_range(
    topo: &Topology,
    eid: EdgeId,
    normal: Vec3,
    d: f64,
) -> Result<(f64, f64), OperationsError> {
    let edge = topo.edge(eid)?;
    let start = topo.vertex(edge.start())?.point();
    let end = topo.vertex(edge.end())?.point();
    let at = |p: Point3| dot_normal_point(normal, p) - d;

    Ok(match edge.curve() {
        EdgeCurve::Line => (at(start).min(at(end)), at(start).max(at(end))),
        EdgeCurve::Circle(circle) => {
            let (t0, t1) = crate::authoritative_edge_domain(edge, "split edge-range query")?;
            circle_range(circle, normal, d, t0, t1)
        }
        curve => {
            // No closed form to hand: sample the trimmed span densely. A
            // curved edge the plane crosses is refused anyway, so this only
            // has to decide which side an edge clear of the plane is on.
            let (t0, t1) = crate::authoritative_edge_domain(edge, "split edge-range sampling")?;
            let mut lo = f64::INFINITY;
            let mut hi = f64::NEG_INFINITY;
            for i in 0..=RANGE_SAMPLES {
                let t = (t1 - t0).mul_add(i as f64 / RANGE_SAMPLES as f64, t0);
                let x = at(curve.evaluate_with_endpoints(t, start, end));
                lo = lo.min(x);
                hi = hi.max(x);
            }
            (lo, hi)
        }
    })
}

/// Exact signed-distance range of a circular arc: the distance along the arc
/// is `base + amp * cos(t - phase)`, so the extremes are at whichever critical
/// angles fall inside the span, plus its endpoints.
fn circle_range(circle: &Circle3D, normal: Vec3, d: f64, t0: f64, t1: f64) -> (f64, f64) {
    let center = circle.center();
    let base = dot_normal_point(normal, center) - d;
    let radius = circle.radius();
    let u = (circle.evaluate(0.0) - center) * (1.0 / radius);
    let v = (circle.evaluate(std::f64::consts::FRAC_PI_2) - center) * (1.0 / radius);
    let (a, b) = (radius * normal.dot(u), radius * normal.dot(v));
    let amp = a.hypot(b);
    let phase = b.atan2(a);

    let (span_lo, span_hi) = (t0.min(t1), t0.max(t1));
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    let mut consider = |t: f64| {
        let x = amp.mul_add((t - phase).cos(), base);
        lo = lo.min(x);
        hi = hi.max(x);
    };
    consider(span_lo);
    consider(span_hi);
    // The critical angles repeat every pi; step over the ones that could land
    // inside the span (an arc never exceeds a full turn).
    for k in -2..=4 {
        let critical = f64::from(k).mul_add(std::f64::consts::PI, phase);
        if critical >= span_lo && critical <= span_hi {
            consider(critical);
        }
    }
    (lo, hi)
}

/// Split a straight edge at the plane, minting the crossing vertex and the two
/// pieces once. Anything curved is refused: a chord across a trimmed arc is
/// not the same edge, and using one would quietly turn a bore into a facet.
fn split_edge(
    topo: &mut Topology,
    eid: EdgeId,
    normal: Vec3,
    d: f64,
    tol: Tolerance,
) -> Result<EdgeCut, OperationsError> {
    let (start, end, is_line) = {
        let edge = topo.edge(eid)?;
        (
            edge.start(),
            edge.end(),
            matches!(edge.curve(), EdgeCurve::Line),
        )
    };
    if !is_line {
        return Err(unsupported(format!(
            "the cutting plane crosses curved edge {}; trimming a curve to the \
             plane is not implemented here, and a chord across it would not be \
             the same edge",
            eid.index()
        )));
    }

    let p0 = topo.vertex(start)?.point();
    let p1 = topo.vertex(end)?.point();
    let s0 = dot_normal_point(normal, p0) - d;
    let s1 = dot_normal_point(normal, p1) - d;
    let denom = s0 - s1;
    if denom == 0.0 {
        return Err(unsupported(format!(
            "edge {} runs parallel to the cutting plane yet straddles it",
            eid.index()
        )));
    }
    let point = p0 + (p1 - p0) * (s0 / denom);
    let vertex = topo.add_vertex(Vertex::new(point, tol.linear));

    // Keep each piece pointing the way the source edge did, so a wire that
    // traverses the source backwards traverses its piece backwards too.
    let (pos, neg) = if s0 > 0.0 {
        (
            topo.add_edge(Edge::new(start, vertex, EdgeCurve::Line)),
            topo.add_edge(Edge::new(vertex, end, EdgeCurve::Line)),
        )
    } else {
        (
            topo.add_edge(Edge::new(vertex, end, EdgeCurve::Line)),
            topo.add_edge(Edge::new(start, vertex, EdgeCurve::Line)),
        )
    };
    Ok(EdgeCut::Crossed { vertex, pos, neg })
}

/// Which half `fid` belongs to whole, or `None` when the plane trims it.
///
/// A face whose edges all lie on one side may still bow across the plane
/// between them (a sphere's cap above its rim). The trimmer has no section
/// for that, so it is refused here and left to the half-space booleans.
fn face_side(
    topo: &Topology,
    body: &BodyShells,
    fid: FaceId,
    cuts: &BTreeMap<usize, EdgeCut>,
    normal: Vec3,
    d: f64,
    eps: f64,
) -> Result<Option<Side>, OperationsError> {
    let face = topo.face(fid)?;
    let outer = wire_side(topo, face.outer_wire(), cuts)?;
    if let Some(side) = outer {
        let want = Reach {
            above: side == Side::Neg,
            below: side == Side::Pos,
        };
        let (lo, hi) = face_interior_reach(topo, body, fid, normal, d, eps, want)?;
        if lo < -eps || hi > eps {
            return Err(unsupported(format!(
                "the cutting plane crosses the interior of face {} between its \
                 edges, which all lie on the {} side; the section through it \
                 is not bounded by any edge of the face, and is not implemented",
                fid.index(),
                side.name()
            )));
        }
    }

    for (slot, &wid) in face.inner_wires().iter().enumerate() {
        match (outer, wire_side(topo, wid, cuts)?) {
            (_, None) => {
                return Err(unsupported(format!(
                    "the cutting plane crosses inner wire {slot} of face {}; that \
                     hole would stop being a hole and become a notch in the face's \
                     own boundary, which is not implemented",
                    fid.index()
                )));
            }
            (Some(o), Some(i)) if o != i => {
                return Err(unsupported(format!(
                    "face {} lies wholly on the {} side but its inner wire {slot} \
                     lies on the {} side; a hole and the face it is cut in cannot \
                     land in different halves",
                    fid.index(),
                    o.name(),
                    i.name()
                )));
            }
            _ => {}
        }
    }
    Ok(outer)
}

/// Which half a wire lies on, or `None` when the plane crosses it.
fn wire_side(
    topo: &Topology,
    wid: WireId,
    cuts: &BTreeMap<usize, EdgeCut>,
) -> Result<Option<Side>, OperationsError> {
    let mut seen: Option<Side> = None;
    for oe in topo.wire(wid)?.edges() {
        match cuts.get(&oe.edge().index()) {
            Some(&EdgeCut::Whole(side)) => match seen {
                None => seen = Some(side),
                Some(prev) if prev != side => return Ok(None),
                Some(_) => {}
            },
            _ => return Ok(None),
        }
    }
    Ok(seen)
}

/// One step of a trimmed wire: a piece that survives, or a piece the cut took.
enum Step {
    Kept(OrientedEdge),
    Cut,
}

/// The opening the cut left in a trimmed wire.
struct Gap {
    /// Where the surviving run ends, and where it has to be picked back up.
    from: VertexId,
    to: VertexId,
    /// The one closed rim the cut dropped, and how the wire traversed it.
    dropped_ring: Option<(EdgeId, bool)>,
}

/// Build one half of a face the plane trims, plus the curve that closes it.
#[allow(clippy::too_many_arguments)]
fn trim_face(
    topo: &mut Topology,
    fid: FaceId,
    side: Side,
    cuts: &BTreeMap<usize, EdgeCut>,
    normal: Vec3,
    d: f64,
    eps: f64,
) -> Result<(FaceId, Connector), OperationsError> {
    let (surface, reversed, outer_wire, source_inner) = {
        let face = topo.face(fid)?;
        (
            face.surface().clone(),
            face.is_reversed(),
            face.outer_wire(),
            face.inner_wires().to_vec(),
        )
    };

    let (mut kept, gap) = trim_wire(topo, outer_wire, side, cuts, fid)?;
    let connector = close_gap(topo, fid, &surface, &gap, normal, d, eps)?;
    kept.push(OrientedEdge::new(connector.edge, connector.forward));

    // Inner wires stay whole; `face_side` already refused any the plane cuts.
    let mut inner = Vec::new();
    for wid in source_inner {
        if wire_side(topo, wid, cuts)? == Some(side) {
            inner.push(wid);
        }
    }

    let wire = Wire::new(kept, true).map_err(OperationsError::Topology)?;
    let wid = topo.add_wire(wire);
    let face = if reversed {
        topo.add_face(Face::new_reversed(wid, inner, surface))
    } else {
        topo.add_face(Face::new(wid, inner, surface))
    };
    Ok((face, connector))
}

/// Walk a wire keeping the pieces on `side`, and report the single gap the cut
/// left. More than one gap means the plane cut this face into more than one
/// piece, which this cannot build.
///
/// The walk records where each edge's *dropped* portion sits as well as its
/// kept one, because a rim circle collapses to a single vertex: a wire that
/// loses one still joins up end to end, and vertex adjacency alone would
/// report no gap at all.
fn trim_wire(
    topo: &Topology,
    wid: WireId,
    side: Side,
    cuts: &BTreeMap<usize, EdgeCut>,
    fid: FaceId,
) -> Result<(Vec<OrientedEdge>, Gap), OperationsError> {
    let oriented = topo.wire(wid)?.edges().to_vec();
    let mut steps: Vec<Step> = Vec::with_capacity(oriented.len() * 2);
    let mut dropped_rings: Vec<(EdgeId, bool)> = Vec::new();

    for oe in &oriented {
        let source = oe.edge();
        let cut = *cuts
            .get(&source.index())
            .ok_or_else(|| unsupported(format!("edge {} was never classified", source.index())))?;
        match cut {
            EdgeCut::Whole(s) if s == side => steps.push(Step::Kept(*oe)),
            EdgeCut::Whole(_) => {
                if topo.edge(source)?.is_closed() {
                    dropped_rings.push((source, oe.is_forward()));
                }
                steps.push(Step::Cut);
            }
            EdgeCut::Crossed { vertex, pos, neg } => {
                let piece = match side {
                    Side::Pos => pos,
                    Side::Neg => neg,
                };
                let kept = OrientedEdge::new(piece, oe.is_forward());
                // The kept piece leads if the traversal starts away from the
                // crossing point and runs into it.
                if kept.oriented_start(topo.edge(piece)?) == vertex {
                    steps.push(Step::Cut);
                    steps.push(Step::Kept(kept));
                } else {
                    steps.push(Step::Kept(kept));
                    steps.push(Step::Cut);
                }
            }
        }
    }

    let n = steps.len();
    let is_kept = |i: usize| matches!(steps[i % n], Step::Kept(_));
    // Start at the first surviving step whose predecessor was cut away.
    let Some(start) = (0..n).find(|&i| is_kept(i) && !is_kept(i + n - 1)) else {
        return Err(unsupported(format!(
            "the cutting plane leaves face {} whole on the {} side, yet it was \
             classified as trimmed",
            fid.index(),
            side.name()
        )));
    };

    let mut kept: Vec<OrientedEdge> = Vec::new();
    let mut consumed = 0;
    while consumed < n {
        match &steps[(start + consumed) % n] {
            Step::Kept(oe) => kept.push(*oe),
            Step::Cut => break,
        }
        consumed += 1;
    }
    for offset in consumed..n {
        if is_kept(start + offset) {
            return Err(unsupported(format!(
                "the cutting plane opens more than one gap in the boundary of face \
                 {}; it cuts that face into more than one piece, which is not \
                 implemented",
                fid.index()
            )));
        }
    }

    let (Some(first), Some(last)) = (kept.first(), kept.last()) else {
        return Err(unsupported(format!(
            "the cutting plane leaves nothing of face {} on the {} side",
            fid.index(),
            side.name()
        )));
    };
    let to = first.oriented_start(topo.edge(first.edge())?);
    let from = last.oriented_end(topo.edge(last.edge())?);

    let dropped_ring = match dropped_rings.as_slice() {
        [] => None,
        [only] => Some(*only),
        rings => {
            return Err(unsupported(format!(
                "the cut drops {} closed rims from the boundary of face {}; only \
                 one can be replaced by the section through it",
                rings.len(),
                fid.index()
            )));
        }
    };
    Ok((
        kept,
        Gap {
            from,
            to,
            dropped_ring,
        },
    ))
}

/// Mint the curve the plane cut across a face: a chord between two boundary
/// points, or — where the cut dropped a whole rim — the rim's own section.
///
/// The edge is created once per face and per side, and handed to the cap too,
/// so the trimmed face and the cap that closes against it share it.
fn close_gap(
    topo: &mut Topology,
    fid: FaceId,
    surface: &FaceSurface,
    gap: &Gap,
    normal: Vec3,
    d: f64,
    eps: f64,
) -> Result<Connector, OperationsError> {
    for vid in [gap.from, gap.to] {
        let p = topo.vertex(vid)?.point();
        if (dot_normal_point(normal, p) - d).abs() > eps {
            return Err(unsupported(format!(
                "the boundary of face {} leaves the cut at a point that is not on \
                 the cutting plane; the plane meets that face tangentially",
                fid.index()
            )));
        }
    }

    if gap.from == gap.to {
        let Some((ring, forward)) = gap.dropped_ring else {
            return Err(unsupported(format!(
                "the cut opens a gap in face {} that begins and ends at the same \
                 point without dropping a rim; there is no curve to close it with",
                fid.index()
            )));
        };
        let face_reversed = topo.face(fid)?.is_reversed();
        let edge = section_ring(topo, fid, surface, ring, gap.from, normal, d, eps)?;
        // The section stands in for the rim in place, so the wire traverses it
        // exactly as it traversed the rim.
        return Ok(Connector {
            edge,
            forward,
            ring: true,
            face_reversed,
        });
    }

    if gap.dropped_ring.is_some() {
        return Err(unsupported(format!(
            "the cut drops a closed rim from face {} but reopens its boundary \
             elsewhere; that section is not a simple curve",
            fid.index()
        )));
    }
    if !matches!(surface, FaceSurface::Plane { .. }) {
        return Err(unsupported(format!(
            "the cutting plane crosses face {}, whose surface is not planar; the \
             section across it is not a straight edge and is not implemented",
            fid.index()
        )));
    }
    let face_reversed = topo.face(fid)?.is_reversed();
    Ok(Connector {
        edge: topo.add_edge(Edge::new(gap.from, gap.to, EdgeCurve::Line)),
        forward: true,
        ring: false,
        face_reversed,
    })
}

/// Add a square cylinder section as one seam-anchored full circle after its
/// start, antipode, and end agree with the cut construction.
fn add_certified_section_ring(
    topo: &mut Topology,
    seam_vertex: VertexId,
    circle: Circle3D,
    radial: Vec3,
) -> Result<EdgeId, OperationsError> {
    let vertex = topo.vertex(seam_vertex)?;
    let seam = vertex.point();
    let vertex_tolerance = vertex.tolerance();
    if !vertex_tolerance.is_finite() || vertex_tolerance.is_sign_negative() {
        return Err(unsupported(format!(
            "the section ring seam has invalid vertex tolerance {vertex_tolerance}"
        )));
    }
    let tolerance = vertex_tolerance.max(Tolerance::new().linear);
    let range = (0.0, std::f64::consts::TAU);
    let antipode = circle.center() - radial;
    for (label, parameter, expected) in [
        ("start seam", range.0, seam),
        ("antipode", f64::midpoint(range.0, range.1), antipode),
        ("end seam", range.1, seam),
    ] {
        let residual = (circle.evaluate(parameter) - expected).length();
        if !residual.is_finite() || residual > tolerance {
            return Err(unsupported(format!(
                "the section ring {label} misses its exact oracle by {residual} mm \
                 (tolerance {tolerance} mm)"
            )));
        }
    }

    let mut edge = Edge::with_tolerance(
        seam_vertex,
        seam_vertex,
        EdgeCurve::Circle(circle),
        Some(tolerance),
    );
    edge.set_trim(Some(range));
    edge.strict_domain().map_err(|error| {
        unsupported(format!(
            "the section ring has no authoritative full-turn domain: {error}"
        ))
    })?;
    Ok(topo.add_edge(edge))
}

/// The circle the cutting plane cuts out of a cylindrical wall, standing in
/// for the rim the cut dropped: same axis, same radius, passing through the
/// point where the wall's seam met the plane.
#[allow(clippy::too_many_arguments)]
fn section_ring(
    topo: &mut Topology,
    fid: FaceId,
    surface: &FaceSurface,
    dropped: EdgeId,
    through: VertexId,
    normal: Vec3,
    d: f64,
    eps: f64,
) -> Result<EdgeId, OperationsError> {
    let FaceSurface::Cylinder(cylinder) = surface else {
        return Err(unsupported(format!(
            "the cut drops a closed rim from face {}, whose surface is not a \
             cylinder; the section through it is not a circle",
            fid.index()
        )));
    };
    let EdgeCurve::Circle(rim) = topo.edge(dropped)?.curve().clone() else {
        return Err(unsupported(format!(
            "the cut drops a closed but non-circular rim from face {}; its section \
             is not a circle",
            fid.index()
        )));
    };
    if cylinder.axis().dot(normal).abs() < AXIS_PARALLEL_COSINE
        || rim.normal().dot(normal).abs() < AXIS_PARALLEL_COSINE
    {
        return Err(unsupported(format!(
            "the cutting plane is not square to the axis of cylindrical face {}; \
             its section is an ellipse, which is not implemented",
            fid.index()
        )));
    }

    // Where the cylinder's own axis meets the cutting plane.
    let origin = cylinder.origin();
    let axis = cylinder.axis();
    let center = origin + axis * ((d - dot_normal_point(normal, origin)) / normal.dot(axis));

    let radial = topo.vertex(through)?.point() - center;
    if (radial.length() - rim.radius()).abs() > eps.max(rim.radius() * Tolerance::new().relative) {
        return Err(unsupported(format!(
            "the section of cylindrical face {} does not pass through the point \
             where its seam met the plane",
            fid.index()
        )));
    }
    // `new_with_ref` pins `evaluate(0)` to the seam point, so the closed edge's
    // single vertex really is where its curve starts. Keeping the rim's own
    // axis keeps the section turning the same way the rim did.
    let circle = Circle3D::new_with_ref(center, rim.normal(), rim.radius(), radial)?;
    add_certified_section_ring(topo, through, circle, radial)
}

/// Build the planar cap that closes one half.
///
/// Its boundary is exactly the curves the cut opened in the trimmed faces,
/// traversed the other way round, so cap and wall share every edge. A rim
/// enclosed by the section is a hole in the cap — that is a bore coming
/// through the cut.
fn build_cap(
    topo: &mut Topology,
    connectors: &[Connector],
    side: Side,
    normal: Vec3,
    d: f64,
    eps: f64,
) -> Result<FaceId, OperationsError> {
    // The cap faces out of its own half.
    let (cap_normal, cap_d) = match side {
        Side::Pos => (-normal, -d),
        Side::Neg => (normal, d),
    };

    let mut loops: Vec<Vec<OrientedEdge>> = Vec::new();
    let mut chords: Vec<OrientedEdge> = Vec::new();
    for c in connectors {
        // Opposite to the face's EFFECTIVE traversal (stored sense XOR its
        // reversal flag): that is what makes cap and wall the two manifold
        // partners along this edge.
        let oe = OrientedEdge::new(c.edge, c.forward == c.face_reversed);
        if c.ring {
            loops.push(vec![oe]);
        } else {
            chords.push(oe);
        }
    }
    loops.extend(chain_chords(topo, chords)?);

    if loops.is_empty() {
        return Err(unsupported(format!(
            "the {} half has no cut boundary to cap",
            side.name()
        )));
    }

    let outer_index = outermost_loop(topo, &loops, cap_normal, eps)?;
    let mut outer = None;
    let mut inner = Vec::new();
    for (i, edges) in loops.into_iter().enumerate() {
        let wire = topo.add_wire(Wire::new(edges, true).map_err(OperationsError::Topology)?);
        if i == outer_index {
            outer = Some(wire);
        } else {
            inner.push(wire);
        }
    }
    let Some(outer) = outer else {
        return Err(unsupported("the cut section has no outer loop"));
    };
    Ok(topo.add_face(Face::new(
        outer,
        inner,
        FaceSurface::Plane {
            normal: cap_normal,
            d: cap_d,
        },
    )))
}

/// Chain cut chords head to tail into closed loops.
fn chain_chords(
    topo: &Topology,
    chords: Vec<OrientedEdge>,
) -> Result<Vec<Vec<OrientedEdge>>, OperationsError> {
    let mut remaining = chords;
    let mut loops = Vec::new();
    while let Some(first) = remaining.pop() {
        let start = first.oriented_start(topo.edge(first.edge())?);
        let mut current = first.oriented_end(topo.edge(first.edge())?);
        let mut chain = vec![first];
        while current != start {
            let mut next = None;
            for (i, oe) in remaining.iter().enumerate() {
                if oe.oriented_start(topo.edge(oe.edge())?) == current {
                    next = Some(i);
                    break;
                }
            }
            let Some(i) = next else {
                return Err(unsupported(
                    "the cut section does not close: the chord across one face does \
                     not meet the chord across the next",
                ));
            };
            let oe = remaining.remove(i);
            current = oe.oriented_end(topo.edge(oe.edge())?);
            chain.push(oe);
        }
        loops.push(chain);
    }
    Ok(loops)
}

/// The loop that contains all the others: the cap's outer boundary.
fn outermost_loop(
    topo: &Topology,
    loops: &[Vec<OrientedEdge>],
    cap_normal: Vec3,
    eps: f64,
) -> Result<usize, OperationsError> {
    if loops.len() == 1 {
        return Ok(0);
    }
    let (u_axis, v_axis) = plane_basis(cap_normal);
    let project = |p: Point3| (dot_normal_point(u_axis, p), dot_normal_point(v_axis, p));

    let mut polygons: Vec<Vec<(f64, f64)>> = Vec::with_capacity(loops.len());
    for edges in loops {
        let mut pts = Vec::new();
        for oe in edges {
            let edge = topo.edge(oe.edge())?;
            let start = topo.vertex(edge.start())?.point();
            let end = topo.vertex(edge.end())?.point();
            if matches!(edge.curve(), EdgeCurve::Line) {
                pts.push(project(topo.vertex(oe.oriented_start(edge))?.point()));
            } else {
                let curve = edge.curve();
                let (t0, t1) = crate::authoritative_edge_domain(edge, "split loop-area sampling")?;
                for i in 0..LOOP_SAMPLES {
                    let t = (t1 - t0).mul_add(i as f64 / LOOP_SAMPLES as f64, t0);
                    pts.push(project(curve.evaluate_with_endpoints(t, start, end)));
                }
            }
        }
        polygons.push(pts);
    }

    let mut best = 0;
    for i in 1..polygons.len() {
        if polygon_area(&polygons[i]) > polygon_area(&polygons[best]) {
            best = i;
        }
    }
    for (i, poly) in polygons.iter().enumerate() {
        if i == best {
            continue;
        }
        let Some(&probe) = poly.first() else {
            return Err(unsupported("the cut section produced an empty loop"));
        };
        if !point_in_polygon(probe, &polygons[best], eps) {
            return Err(unsupported(
                "the cut section falls into more than one outer loop; the plane \
                 breaks the body into more than two pieces, which is not \
                 implemented",
            ));
        }
    }
    Ok(best)
}

/// Unsigned area of a 2D polygon.
fn polygon_area(poly: &[(f64, f64)]) -> f64 {
    let mut acc = 0.0;
    for i in 0..poly.len() {
        let j = (i + 1) % poly.len();
        acc += poly[i].0.mul_add(poly[j].1, -(poly[j].0 * poly[i].1));
    }
    acc.abs() * 0.5
}

/// An orthonormal basis of the plane with the given normal.
fn plane_basis(normal: Vec3) -> (Vec3, Vec3) {
    let seed = if normal.x().abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let u = normal.cross(seed);
    let len = u.length();
    let u = Vec3::new(u.x() / len, u.y() / len, u.z() / len);
    (u, normal.cross(u))
}

/// Even-odd containment of `p` in `poly`.
fn point_in_polygon(p: (f64, f64), poly: &[(f64, f64)], eps: f64) -> bool {
    let mut inside = false;
    for i in 0..poly.len() {
        let j = (i + poly.len() - 1) % poly.len();
        let (xi, yi) = poly[i];
        let (xj, yj) = poly[j];
        if (yi > p.1) != (yj > p.1) {
            let t = (p.1 - yi) / (yj - yi);
            if (xj - xi).mul_add(t, xi) > p.0 - eps {
                inside = !inside;
            }
        }
    }
    inside
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use remus_math::tolerance::Tolerance;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::Topology;
    use remus_topology::test_utils::make_unit_cube_manifold;

    use super::*;

    #[test]
    fn split_cube_at_half_height() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);

        let result = split(
            &mut topo,
            cube,
            Point3::new(0.0, 0.0, 0.5),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();

        let vol_pos = crate::measure::solid_volume(&topo, result.positive, 0.1).unwrap();
        let vol_neg = crate::measure::solid_volume(&topo, result.negative, 0.1).unwrap();

        assert!(
            vol_pos > 0.1,
            "positive half should have volume, got {vol_pos}"
        );
        assert!(
            vol_neg > 0.1,
            "negative half should have volume, got {vol_neg}"
        );

        let tol = Tolerance::loose();
        let total = vol_pos + vol_neg;
        assert!(
            tol.approx_eq(total, 1.0),
            "halves should sum to ~1.0, got {total} ({vol_pos} + {vol_neg})"
        );
    }

    #[test]
    fn split_box_at_quarter() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();

        // Box extends from (0,0,0) to (2,2,2). Cut at z=0.5 (quarter height).
        let result = split(
            &mut topo,
            solid,
            Point3::new(0.0, 0.0, 0.5),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();

        let vol_pos = crate::measure::solid_volume(&topo, result.positive, 0.1).unwrap();
        let vol_neg = crate::measure::solid_volume(&topo, result.negative, 0.1).unwrap();

        let tol = Tolerance::loose();
        assert!(
            tol.approx_eq(vol_pos + vol_neg, 8.0),
            "halves should sum to ~8.0, got {}",
            vol_pos + vol_neg
        );
        assert!(
            tol.approx_eq(vol_pos, 6.0),
            "positive is three quarters, got {vol_pos}"
        );
        assert!(
            tol.approx_eq(vol_neg, 2.0),
            "negative is one quarter, got {vol_neg}"
        );
    }

    #[test]
    fn split_plane_misses_solid() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);

        // Plane above the cube.
        let result = split(
            &mut topo,
            cube,
            Point3::new(0.0, 0.0, 5.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        assert!(result.is_err(), "plane above cube should fail");
    }

    #[test]
    fn split_along_x_axis() {
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);

        let result = split(
            &mut topo,
            cube,
            Point3::new(0.5, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();

        let vol_pos = crate::measure::solid_volume(&topo, result.positive, 0.1).unwrap();
        let vol_neg = crate::measure::solid_volume(&topo, result.negative, 0.1).unwrap();

        let tol = Tolerance::loose();
        assert!(
            tol.approx_eq(vol_pos + vol_neg, 1.0),
            "halves should sum to ~1.0, got {}",
            vol_pos + vol_neg
        );
    }

    /// A plane lying along an edge of the body has no unambiguous answer: the
    /// edge's two faces would each want it and only one can have it.
    #[test]
    fn split_along_an_edge_of_the_body_is_refused() {
        let mut topo = Topology::new();
        let cube = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

        let err = split(
            &mut topo,
            cube,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap_err();
        assert!(
            matches!(err, OperationsError::Unsupported { operation, .. } if operation == "split"),
            "expected a typed refusal, got {err:?}"
        );
    }

    /// The exact half-space boolean reports a side with no material as
    /// `EmptyResult`, which `split` reads as the miss it is: a face interior
    /// misread as crossing near its sampled boundary still ends in
    /// `InvalidInput`, not in a boolean refusal.
    #[test]
    fn half_space_split_reports_an_empty_side_as_empty() {
        let mut topo = Topology::new();
        let cube = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        let err = half_space_split(
            &mut topo,
            cube,
            Vec3::new(0.0, 0.0, 1.0),
            5.0,
            Tolerance::new(),
        )
        .unwrap_err();
        assert!(
            matches!(err, OperationsError::EmptyResult { .. }),
            "expected EmptyResult, got {err:?}"
        );
    }

    /// A refused split must leave the topology exactly as it was: trimming
    /// mints connector faces and each half assembles (allocating
    /// wires/faces/shells/solids) BEFORE the per-half gates and the
    /// volume-sum veto run, so without the transaction wrapper a late
    /// refusal would leave half-built topology behind (B-3).
    #[test]
    fn refused_split_leaves_topology_unchanged() {
        use remus_topology::explorer::solid_entity_counts;
        let mut topo = Topology::new();
        let cube = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        let before = solid_entity_counts(&topo, cube).unwrap();
        let journal_before = topo.journal().snapshot();

        // Plane misses the cube entirely: refused after classification.
        let err = split(
            &mut topo,
            cube,
            Point3::new(0.0, 0.0, 5.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap_err();
        assert!(
            matches!(err, OperationsError::InvalidInput { .. }),
            "expected InvalidInput, got {err:?}"
        );
        assert_eq!(
            solid_entity_counts(&topo, cube).unwrap(),
            before,
            "refused split must not mutate entity counts"
        );
        assert_eq!(
            topo.journal().snapshot(),
            journal_before,
            "refused split must not advance the journal"
        );
    }

    use remus_topology::topology::live_state;

    /// A unit box with a journal entry over its faces, so a refusal that
    /// appended to the journal or dropped an entry would show.
    fn journaled_box(topo: &mut Topology) -> (SolidId, Vec<FaceId>) {
        use remus_topology::journal::EntityKey;
        let cube = crate::primitives::make_box(topo, 1.0, 1.0, 1.0).unwrap();
        let faces = remus_topology::explorer::solid_faces(topo, cube).unwrap();
        let pending = topo.journal_begin("seed");
        topo.journal_record_barrier(
            pending,
            faces.iter().map(|f| EntityKey::face(f.index())).collect(),
        );
        assert!(!topo.journal().is_empty());
        (cube, faces)
    }

    /// Asserts the arena is back at `state_before` after a late refusal:
    /// live entities, journal, closed undo scopes, every half the attempt
    /// built stale, and the source and its faces still resolving.
    fn assert_rolled_back(
        topo: &Topology,
        state_before: &str,
        journal_before: &remus_topology::journal::JournalSnapshot,
        cube: SolidId,
        faces: &[FaceId],
        firings: &[(Vec<SolidId>, usize)],
    ) {
        assert_eq!(
            live_state(topo),
            state_before,
            "a refusal after the halves were built must leave every live entity as it was"
        );
        assert_eq!(
            &topo.journal().snapshot(),
            journal_before,
            "a refusal after the halves were built must not touch the journal"
        );
        assert_eq!(
            topo.undo_record_count(),
            0,
            "every transaction scope the split opened must be closed"
        );
        for (halves, _) in firings {
            for half in halves {
                assert!(
                    topo.solid(*half).is_err(),
                    "a rolled-back half ({half:?}) must not resolve"
                );
            }
        }
        assert!(topo.solid(cube).is_ok());
        for face in faces {
            assert!(topo.face(*face).is_ok());
        }
    }

    /// A refusal raised after both halves are assembled and gated (the
    /// latest mutation a split makes) must roll the whole arena back. The
    /// public `split` reaches it twice: the trimmer's halves are refused and
    /// rolled back, then the half-space fallback builds its own halves (two
    /// booleans, two scaffolding boxes) and is refused too. The plane-misses
    /// test above stops before any allocation, so it cannot see a leak from
    /// either route.
    #[test]
    fn split_refused_after_building_both_halves_rolls_back_the_arena() {
        let mut topo = Topology::new();
        let (cube, faces) = journaled_box(&mut topo);
        let state_before = live_state(&topo);
        let journal_before = topo.journal().snapshot();
        let solids_before = topo.num_solids();
        assert_eq!(topo.undo_record_count(), 0, "no scope open before the call");

        let (err, firings) = {
            let armed = conserve_failpoint::Armed::arm();
            let err = split(
                &mut topo,
                cube,
                Point3::new(0.0, 0.0, 0.5),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap_err();
            (err, armed.firings())
        };
        assert!(
            matches!(&err, OperationsError::Unsupported { reason, .. }
                if reason.matches("test failpoint").count() == 2),
            "expected the trimmer's and the fallback's failpoint refusals, got {err:?}"
        );
        assert_eq!(
            firings.len(),
            2,
            "the trimmer and the half-space fallback each reach the closing check: {firings:?}"
        );
        for (halves, live_solids) in &firings {
            assert_eq!(halves.len(), 2, "both halves are built before the check");
            assert!(
                *live_solids >= solids_before + 2,
                "the failpoint must fire with both halves live \
                 ({live_solids} live solids, {solids_before} before)"
            );
        }

        assert_rolled_back(
            &topo,
            &state_before,
            &journal_before,
            cube,
            &faces,
            &firings,
        );

        // The arena is still usable, and the failpoint is disarmed: the same
        // split now succeeds, on slots past the rolled-back ones.
        let result = split(
            &mut topo,
            cube,
            Point3::new(0.0, 0.0, 0.5),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        let newest = firings
            .iter()
            .flat_map(|(halves, _)| halves.iter().copied().map(remus_topology::arena::Id::index))
            .max()
            .unwrap();
        assert!(result.positive.index() > newest && result.negative.index() > newest);
    }

    /// The trimmer-only entry point reaches the same late refusal once, with
    /// no fallback to retry, and rolls back alike; inside a caller's open
    /// transaction it leaves that scope open, and restoring it lands on the
    /// state before both.
    #[test]
    fn planar_split_refused_after_building_both_halves_rolls_back_the_arena() {
        use remus_topology::transaction::RollbackSnapshot;

        let mut topo = Topology::new();
        let (cube, faces) = journaled_box(&mut topo);
        let state_before = live_state(&topo);
        let journal_before = topo.journal().snapshot();

        let firings = {
            let armed = conserve_failpoint::Armed::arm();
            let err = split_planar_with_evolution(
                &mut topo,
                cube,
                Point3::new(0.0, 0.0, 0.5),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap_err();
            assert!(
                matches!(&err, OperationsError::Unsupported { reason, .. }
                    if reason.contains("test failpoint")),
                "expected the failpoint's refusal, got {err:?}"
            );
            armed.firings()
        };
        assert_eq!(firings.len(), 1, "no fallback on the trimmer-only route");
        assert_eq!(firings[0].0.len(), 2);
        assert_rolled_back(
            &topo,
            &state_before,
            &journal_before,
            cube,
            &faces,
            &firings,
        );

        // Inside a caller's transaction.
        let outer = RollbackSnapshot::capture(&mut topo);
        let inside = crate::primitives::make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
        let state_inside = live_state(&topo);
        {
            let armed = conserve_failpoint::Armed::arm();
            assert!(
                split_planar_with_evolution(
                    &mut topo,
                    cube,
                    Point3::new(0.0, 0.0, 0.5),
                    Vec3::new(0.0, 0.0, 1.0),
                )
                .is_err()
            );
            assert_eq!(armed.firings().len(), 1);
        }
        assert!(
            outer.is_open_in(&topo),
            "the refused split must not close the caller's scope"
        );
        assert_eq!(live_state(&topo), state_inside);
        assert!(topo.solid(inside).is_ok());

        outer.restore(&mut topo);
        assert_eq!(live_state(&topo), state_before);
        assert_eq!(topo.journal().snapshot(), journal_before);
        assert!(topo.solid(inside).is_err());
        assert_eq!(topo.undo_record_count(), 0);
    }
}
