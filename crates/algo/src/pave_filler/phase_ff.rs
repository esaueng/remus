// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Phase FF: Face-face intersection detection.
//!
//! For each (face_a, face_b) pair across solids, computes intersection
//! curves. Results are stored as `IntersectionCurveDS` entries in the
//! GFA arena, with FF interferences referencing them by index.
//!
//! Each raw curve also gets a pave block spanning its full parameter
//! range, with topology vertices and an edge created at the endpoints.

use remus_math::compact_sort::CompactSort;

use remus_math::aabb::Aabb3;
use remus_math::analytic_intersection;
use remus_math::context::OperationContext;
use remus_math::det_hash::{DetHashMap, DetState};
use remus_math::nurbs::intersection as nurbs_isect;
use remus_math::nurbs::reuse::{ReuseError, certify_ruled_offset_section};
use remus_math::tolerance::Tolerance;
use remus_math::traits::ParametricCurve;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;

use crate::classifier::ShellWinding;
use crate::classifier::sphere_patch::SphereTrim;
use crate::ds::{GfaArena, Interference, IntersectionCurveDS, Pave, PaveBlock};
use crate::error::AlgoError;

mod circular_cap_clip;
mod cone_plane;
mod cylinder_section_fit;
mod disc_cap;
mod plane_line_holes;
mod plane_section_certificate;
mod revolved_rims;
mod sphere_section;
mod torus_extent;
mod torus_oval;
pub use torus_extent::torus_section_winding;

/// Default number of samples for NURBS intersection.
const NURBS_SAMPLES: usize = 32;

/// Default march step for NURBS-NURBS intersection.
const NURBS_MARCH_STEP: f64 = 0.01;

/// Refinement is bounded for predictable FF cost. The budget covers the known
/// 1,173 mm / sub-millimetre hazard (11,730 required samples), which the former
/// 1,024 clamp under-sampled. If this larger density still cannot be honoured,
/// callers keep the candidate instead of treating a clamped miss as geometric
/// proof that the curve is outside.
const MAX_FINE_SAMPLES: usize = 16_384;

/// Production eligibility for the bounded oblique cap/cylinder repair.
/// The stored support directions are unit vectors; parallel and perpendicular
/// pairs retain their established boundary-partition and resource paths.
fn oblique_support_directions(first: Vec3, second: Vec3) -> bool {
    let cosine = first.dot(second).abs();
    cosine > 1e-10 && cosine < 1.0 - 1e-10
}

fn fine_sample_count(approx_len: f64, min_dim: f64, coarse: usize) -> Option<usize> {
    if !approx_len.is_finite() || !min_dim.is_finite() || approx_len < 0.0 || min_dim <= 0.0 {
        return None;
    }
    #[allow(clippy::cast_precision_loss)]
    let requested = (8.0 * approx_len / min_dim).ceil().max(coarse as f64);
    #[allow(clippy::cast_precision_loss)]
    if requested > MAX_FINE_SAMPLES as f64 {
        return None;
    }
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    Some(requested as usize)
}

/// `BK_FF_TRACE=<x>`: report every face pair whose AABBs straddle that x, and
/// whether the pair was AABB-rejected. Diagnostic only, and resolved ONCE per
/// process — the pair loop runs hundreds of times per boolean and must not pay
/// an env lookup and allocation each iteration.
fn ff_trace_x() -> Option<f64> {
    static FF_TRACE: std::sync::OnceLock<Option<f64>> = std::sync::OnceLock::new();
    *FF_TRACE.get_or_init(|| {
        std::env::var("BK_FF_TRACE")
            .ok()
            .and_then(|v| v.parse().ok())
    })
}

/// Detect face-face intersections between the two solids.
///
/// For each face pair (one from each solid), computes intersection
/// curves using surface-type-specific algorithms. Plane-plane line
/// curves are trimmed to the mutual overlap of the two faces; other
/// raw curves are stored untrimmed (boundary trimming is a later phase).
///
/// Creates topology vertices and edges for each intersection curve
/// endpoint, and a pave block spanning the full parameter range.
///
/// # Errors
///
/// Returns [`AlgoError`] if any topology lookup or intersection computation fails.
#[allow(clippy::too_many_lines)]
/// Cross-pair triple-junction registry: endpoints of trimmed plane-plane
/// sections that land near a face-boundary corner are pulled to ONE shared
/// junction point per corner, first refiner wins. Pairwise refinement alone
/// gives each pair its own solution (~1e-5 apart at a lattice corner where
/// four faces meet), and the disagreeing copies mint micro-sliver free edges.
///
/// The cells are shared copy-on-write. Every N-way FF solid pair starts from
/// the one seeded registry, and most pairs only read it: cloning the cell
/// table per pair copied every seeded pave endpoint each time. A pair's
/// first write copies it (`Rc::make_mut`), exactly when the per-pair clone
/// used to, so each pair still reads its own cells in the same table order.
#[derive(Default, Clone)]
struct JunctionRegistry {
    cells: std::rc::Rc<DetHashMap<(i64, i64, i64), JunctionEntry>>,
    /// Characteristic size per face pair, so the snap bands below track the
    /// geometry instead of a fixed length. Cached because `resolve` runs per
    /// section endpoint and a face AABB costs a surface sampling pass.
    extents: DetHashMap<(usize, usize), f64>,
    /// Each face's boundary edges as the junction snap reads them, built on
    /// the face's first snap (see [`BoundaryEdge`]).
    boundaries: DetHashMap<FaceId, Option<Vec<BoundaryEdge>>>,
    /// Each face's sampled box for `pair_extent`, `None` where it failed. A
    /// face's box is the same for every pair it is in, and sampling it once
    /// per pair walked a holed face's every rim again.
    face_boxes: DetHashMap<FaceId, Option<Aabb3>>,
}

/// One boundary edge of a face, in wire order (outer wire, then inner
/// wires), with what the junction snap reads from it: endpoints, domain and,
/// for a curve, the box of [`curve_box`].
///
/// Phase FF only adds vertices and edges, so a face's boundary is fixed for
/// the pass, and reading it once per face instead of once per snap returns
/// the same values. On a face carrying many holes the per-snap walk visited
/// every rim (topology lookups, domain, box) for each section endpoint.
#[derive(Clone)]
struct BoundaryEdge {
    edge: remus_topology::edge::EdgeId,
    start: Point3,
    end: Point3,
    domain: (f64, f64),
    curve: BoundaryCurve,
}

/// What the junction snap reads from a boundary edge's curve.
#[derive(Clone, Copy)]
enum BoundaryCurve {
    /// A line, measured in closed form.
    Line,
    /// A curve, sampled unless its box (when it has one) is out of reach.
    Curve(Option<([f64; 3], [f64; 3])>),
}

/// The boundary edges of `face_id` in the order
/// [`snap_to_boundary_junction_band`] walks them, skipping the same missing
/// entities it skips. `None` when an edge lacks an authoritative domain,
/// where that walk returns `None` outright; a missing face reads as no
/// edges, which that walk skips.
fn boundary_edges(topo: &Topology, face_id: FaceId) -> Option<Vec<BoundaryEdge>> {
    let Ok(face) = topo.face(face_id) else {
        return Some(Vec::new());
    };
    let mut out = Vec::new();
    for wire in std::iter::once(face.outer_wire())
        .chain(face.inner_wires().iter().copied())
        .filter_map(|wid| topo.wire(wid).ok())
    {
        for oe in wire.edges() {
            let Ok(edge) = topo.edge(oe.edge()) else {
                continue;
            };
            let (Ok(sv), Ok(ev)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                continue;
            };
            let domain = super::helpers::authoritative_edge_domain(
                edge,
                oe.edge(),
                "boundary-junction search",
            )
            .ok()?;
            out.push(BoundaryEdge {
                edge: oe.edge(),
                start: sv.point(),
                end: ev.point(),
                domain,
                curve: if matches!(edge.curve(), EdgeCurve::Line) {
                    BoundaryCurve::Line
                } else {
                    BoundaryCurve::Curve(curve_box(edge.curve()))
                },
            });
        }
    }
    Some(out)
}

/// [`snap_to_boundary_junction_band`] reading each face's boundary from
/// `boundaries`, built on the face's first use: the same candidates in the
/// same order with the same arithmetic, so the same answer.
fn snap_with_boundaries(
    boundaries: &mut DetHashMap<FaceId, Option<Vec<BoundaryEdge>>>,
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    p: Point3,
    tol: Tolerance,
    weld: f64,
) -> Option<Point3> {
    for fid in [fa, fb] {
        boundaries
            .entry(fid)
            .or_insert_with(|| boundary_edges(topo, fid));
    }
    let (Some(Some(edges_a)), Some(Some(edges_b))) = (boundaries.get(&fa), boundaries.get(&fb))
    else {
        return snap_to_boundary_junction_band(topo, fa, fb, p, tol, weld);
    };
    let mut best: Option<BoundaryFoot> = None;
    for (fid, edges) in [(fa, edges_a), (fb, edges_b)] {
        for entry in edges {
            let (sp, ep, (d0, d1)) = (entry.start, entry.end, entry.domain);
            let BoundaryCurve::Curve(bounds) = entry.curve else {
                let direction = ep - sp;
                let length_squared = direction.length_squared();
                if length_squared > 0.0 {
                    let parameter =
                        ((p - sp).dot(direction) / length_squared).clamp(d0.min(d1), d0.max(d1));
                    let foot = sp + direction * parameter;
                    let distance = (foot - p).length();
                    if distance < weld && best.as_ref().is_none_or(|b| distance < b.0) {
                        best = Some((distance, foot, parameter, fid, entry.edge));
                    }
                }
                continue;
            };
            if bounds
                .and_then(|(lo, hi)| box_gap(&lo, &hi, p))
                .is_some_and(|gap| gap > weld)
            {
                continue;
            }
            let Ok(edge) = topo.edge(entry.edge) else {
                continue;
            };
            crate::perf::bump_junction_curve_scan();
            let (d, foot, tm) = curved_edge_foot(edge.curve(), sp, ep, (d0, d1), p);
            if d < weld && best.as_ref().is_none_or(|b| d < b.0) {
                best = Some((d, foot, tm, fid, entry.edge));
            }
        }
    }
    refine_boundary_junction(topo, fa, fb, best?, tol, weld)
}

#[derive(Clone, Copy)]
struct JunctionEntry {
    point: Point3,
    faces: Option<(FaceId, FaceId)>,
    source_edge: Option<remus_topology::edge::EdgeId>,
}

impl JunctionRegistry {
    const CELL: f64 = 1e-4;
    const BOUNDARY_TRIGGER_MAX: f64 = 1e-3;
    /// Ceiling on the boundary-candidate band as a fraction of the face
    /// pair's own extent.
    ///
    /// The band above is an absolute length, which is a sane search radius
    /// only while the model is much larger than it. On a body whose features
    /// are 1e-3 across, 1e-3 is the WHOLE MODEL: a section endpoint adopts
    /// any boundary junction of the pair however far away, and a through-cut
    /// section lands on the tool's own cap rim instead of the blank's face.
    /// The band was also `.max()`-floored, so lowering the caller's tolerance
    /// could not shrink it — the boolean returned bit-identical wrong output
    /// at every tolerance, which is what disguised this as a tolerance
    /// problem.
    ///
    /// A cap rather than a replacement: the absolute band is load-bearing at
    /// the scales real parts live at (removing it mesh-falls-back the
    /// dovetail nub fuse), so this only ever NARROWS it, and only once it has
    /// grown to a significant fraction of the geometry it searches. Any pair
    /// whose extent exceeds 0.1 keeps the historical band bit-for-bit.
    const BOUNDARY_TRIGGER_EXTENT_FRACTION: f64 = 0.01;

    /// Every cell in key order with bitwise points: a hash-order-independent
    /// view for comparing two registries exactly.
    #[allow(clippy::type_complexity)]
    fn cell_snapshot(
        &self,
    ) -> Vec<(
        (i64, i64, i64),
        [u64; 3],
        Option<(FaceId, FaceId)>,
        Option<remus_topology::edge::EdgeId>,
    )> {
        let mut cells: Vec<_> = self
            .cells
            .iter()
            .map(|(&key, entry)| {
                (
                    key,
                    [
                        entry.point.x().to_bits(),
                        entry.point.y().to_bits(),
                        entry.point.z().to_bits(),
                    ],
                    entry.faces,
                    entry.source_edge,
                )
            })
            .collect();
        cells.compact_sort_unstable_by_key(|cell| cell.0);
        cells
    }

    /// The cells for writing, copied first when another pair shares them.
    fn cells_mut(
        cells: &mut std::rc::Rc<DetHashMap<(i64, i64, i64), JunctionEntry>>,
    ) -> &mut DetHashMap<(i64, i64, i64), JunctionEntry> {
        if std::rc::Rc::strong_count(cells) > 1 {
            crate::perf::bump_junction_cells_copied(cells.len());
        }
        std::rc::Rc::make_mut(cells)
    }

    fn key(p: Point3) -> (i64, i64, i64) {
        #[allow(clippy::cast_possible_truncation)]
        let q = |v: f64| (v / Self::CELL).round() as i64;
        (q(p.x()), q(p.y()), q(p.z()))
    }

    fn lookup(&self, p: Point3, band: f64) -> Option<Point3> {
        let (kx, ky, kz) = Self::key(p);
        // Only the neighbouring cells whose keys a point within `band` of `p`
        // can have, in the same order. An entry is keyed by its own point, so
        // one at distance `d <= band` differs from `p` by at most `d` per
        // axis; the doubled reach covers the distance's rounding. Skipped
        // cells hold no entry within `band`, so the nearest (first on a tie)
        // is unchanged.
        let reach = 2.0 * band;
        #[allow(clippy::cast_possible_truncation)]
        let span = |v: f64, k: i64| {
            let q = |v: f64| (v / Self::CELL).round() as i64;
            (q(v - reach).max(k - 1) - k)..=(q(v + reach).min(k + 1) - k)
        };
        let mut best: Option<(f64, Point3)> = None;
        for dx in span(p.x(), kx) {
            for dy in span(p.y(), ky) {
                for dz in span(p.z(), kz) {
                    if let Some(entry) = self.cells.get(&(kx + dx, ky + dy, kz + dz)) {
                        let d = (entry.point - p).length();
                        if d <= band && best.is_none_or(|(bd, _)| d < bd) {
                            best = Some((d, entry.point));
                        }
                    }
                }
            }
        }
        best.map(|(_, j)| j)
    }

    fn resolve(
        &mut self,
        topo: &Topology,
        fa: FaceId,
        fb: FaceId,
        p: Point3,
        tol: Tolerance,
    ) -> Point3 {
        // The band must track the geometry it searches, never a fixed length.
        // The extent cap applies to the WHOLE band, including the
        // tolerance-scaled term: at default tolerance `tol.linear * 1000.0`
        // is 1e-4, which is the whole model at scale 1e-4 and ten models at
        // 1e-5 — leaving it outside the cap re-created the exact defect the
        // cap exists for, one decade down. At default tolerance, pairs whose
        // extent exceeds 0.1 keep the historical band bit-for-bit.
        let trigger = (tol.linear * 1000.0)
            .max(Self::BOUNDARY_TRIGGER_MAX)
            .min(self.pair_extent(topo, fa, fb, tol) * Self::BOUNDARY_TRIGGER_EXTENT_FRACTION)
            .max(tol.linear);
        // A broad trigger is safe only for finding a boundary candidate: the
        // returned point is recomputed on a boundary of this exact face pair.
        // Never adopt a registry point directly from the untrusted fitted
        // endpoint, because an unrelated nearby feature could redirect it.
        let Some(boundary_junction) =
            snap_with_boundaries(&mut self.boundaries, topo, fa, fb, p, tol, trigger)
        else {
            return p;
        };

        // Reuse only a near-identical, already-validated junction. The wider
        // trigger above must not become a dimensional snap band.
        let weld = (tol.linear * 100.0)
            .min(self.pair_extent(topo, fa, fb, tol) * Self::BOUNDARY_TRIGGER_EXTENT_FRACTION)
            .max(tol.linear);
        if let Some(j) = self.lookup(boundary_junction, weld) {
            return j;
        }

        // Independent face-pair refinements of one physical triple junction
        // can disagree at facet scale. Reuse a wider candidate only when it
        // was itself produced by FF, the old and current pairs share a face,
        // and the candidate independently revalidates as this pair's boundary
        // junction. Raw VE/EF seed points never pass this route.
        let mut proven = self
            .cells
            .values()
            .filter_map(|entry| {
                // The cheap distance test first: the wire walk below visits
                // every boundary edge of both faces.
                if (entry.point - boundary_junction).length() > trigger {
                    return None;
                }
                let face_uses_source = entry.source_edge.is_some_and(|source| {
                    [fa, fb].into_iter().any(|face_id| {
                        topo.face(face_id).is_ok_and(|face| {
                            std::iter::once(face.outer_wire())
                                .chain(face.inner_wires().iter().copied())
                                .filter_map(|wire_id| topo.wire(wire_id).ok())
                                .flat_map(remus_topology::wire::Wire::edges)
                                .any(|edge| edge.edge() == source)
                        })
                    })
                });
                let shares_face = entry.faces.is_some_and(|(prev_a, prev_b)| {
                    [prev_a, prev_b].contains(&fa) || [prev_a, prev_b].contains(&fb)
                });
                if !shares_face && !face_uses_source {
                    return None;
                }
                let validated = snap_with_boundaries(
                    &mut self.boundaries,
                    topo,
                    fa,
                    fb,
                    entry.point,
                    tol,
                    trigger,
                )?;
                ((validated - entry.point).length() <= weld).then_some(entry.point)
            })
            .collect::<Vec<_>>();
        proven.compact_sort_by(|a, b| {
            (*a - boundary_junction)
                .length_squared()
                .partial_cmp(&(*b - boundary_junction).length_squared())
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        if let Some(&candidate) = proven.first()
            && proven
                .iter()
                .skip(1)
                .all(|other| (*other - candidate).length() <= weld)
        {
            return candidate;
        }

        Self::cells_mut(&mut self.cells).insert(
            Self::key(boundary_junction),
            JunctionEntry {
                point: boundary_junction,
                faces: Some((fa, fb)),
                source_edge: None,
            },
        );
        boundary_junction
    }

    /// Diagonal of the union of the two faces' AABBs — the characteristic
    /// length of this pair. Falls back to the caller's tolerance if either
    /// face's box cannot be built, which keeps the band at its minimum rather
    /// than letting a failure widen it.
    fn pair_extent(&mut self, topo: &Topology, fa: FaceId, fb: FaceId, tol: Tolerance) -> f64 {
        let key = if fa.index() <= fb.index() {
            (fa.index(), fb.index())
        } else {
            (fb.index(), fa.index())
        };
        if let Some(&cached) = self.extents.get(&key) {
            return cached;
        }
        let mut face_box = |face_id: FaceId| {
            *self
                .face_boxes
                .entry(face_id)
                .or_insert_with(|| compute_face_bbox(topo, face_id, tol).ok())
        };
        let extent = match (face_box(fa), face_box(fb)) {
            (Some(a), Some(b)) => {
                let dx = a.max.x().max(b.max.x()) - a.min.x().min(b.min.x());
                let dy = a.max.y().max(b.max.y()) - a.min.y().min(b.min.y());
                let dz = a.max.z().max(b.max.z()) - a.min.z().min(b.min.z());
                dz.mul_add(dz, dx.mul_add(dx, dy * dy)).sqrt()
            }
            _ => tol.linear,
        };
        self.extents.insert(key, extent);
        extent
    }

    fn seed(&mut self, p: Point3, source_edge: remus_topology::edge::EdgeId) {
        crate::perf::bump_junction_seed();
        if self.lookup(p, 1e-4).is_none() {
            Self::cells_mut(&mut self.cells).insert(
                Self::key(p),
                JunctionEntry {
                    point: p,
                    faces: None,
                    source_edge: Some(source_edge),
                },
            );
        }
    }
}

#[allow(dead_code)]
pub fn perform(
    topo: &mut Topology,
    solid_a: SolidId,
    solid_b: SolidId,
    tol: Tolerance,
    arena: &mut GfaArena,
) -> Result<(), AlgoError> {
    let context = OperationContext::new().with_tolerance(tol);
    perform_with_context(topo, solid_a, solid_b, &context, arena)
}

/// Detect face-face intersections under an explicit operation context.
///
/// The context tolerance drives geometric predicates and its work budgets
/// bound NURBS surface-surface marching.
///
/// # Errors
///
/// Returns [`AlgoError`] if any topology lookup or intersection computation fails.
#[allow(clippy::too_many_lines)]
pub fn perform_with_context(
    topo: &mut Topology,
    solid_a: SolidId,
    solid_b: SolidId,
    context: &OperationContext,
    arena: &mut GfaArena,
) -> Result<(), AlgoError> {
    context.check_cancelled()?;
    let mut registry = seed_junctions(topo, arena).registry;
    perform_seeded(topo, solid_a, solid_b, context, arena, &mut registry, true)
}

/// The junction registry every FF solid pair starts from, seeded from all
/// prior pave endpoints.
///
/// The N-way driver builds this once and gives each solid pair a private
/// copy instead of re-seeding per pair: the per-pair rebuild was
/// Θ(pairs × paves) and dominated balanced `fuse_all`. Sharing it is sound
/// only while nothing writes the seed inputs between FF pairs; see
/// [`seeds_match_fresh`].
pub(super) struct JunctionSeeds {
    registry: JunctionRegistry,
}

/// Seed prior pave endpoints so a boundary junction computed in FF can reuse
/// the exact vertex already minted by VE/EE/VF/EF. Resolve never snaps to
/// these raw points directly: it first derives a validated junction from the
/// current face pair and only then performs a narrow lookup, so unrelated
/// operand vertices cannot become section anchors.
///
/// Reads only `edge_pave_blocks`, their pave blocks' start/end/extra paves,
/// `same_domain_vertices` (via `resolve_vertex`) and existing vertex points.
pub(super) fn seed_junctions(topo: &Topology, arena: &GfaArena) -> JunctionSeeds {
    let mut registry = JunctionRegistry::default();
    for pbs in arena.edge_pave_blocks.values() {
        for &pb_id in pbs {
            if let Some(pb) = arena.pave_blocks.get(pb_id) {
                for vid in [pb.start.vertex, pb.end.vertex] {
                    let resolved = arena.resolve_vertex(vid);
                    if let Ok(v) = topo.vertex(resolved) {
                        registry.seed(v.point(), pb.original_edge);
                    }
                }
                for pave in &pb.extra_paves {
                    let resolved = arena.resolve_vertex(pave.vertex);
                    if let Ok(v) = topo.vertex(resolved) {
                        registry.seed(v.point(), pb.original_edge);
                    }
                }
            }
        }
    }
    JunctionSeeds { registry }
}

/// Whether `seeds` still equals a fresh [`seed_junctions`] over the current
/// arena: the invariant that lets the N-way driver share one seeding across
/// all FF solid pairs. Compares every cell bitwise, independent of hash
/// order.
pub(super) fn seeds_match_fresh(seeds: &JunctionSeeds, topo: &Topology, arena: &GfaArena) -> bool {
    seeds.registry.cell_snapshot() == seed_junctions(topo, arena).registry.cell_snapshot()
}

/// [`perform_with_context`] starting from a shared [`seed_junctions`] result.
/// The pair reads the shared cells and copies them on its first write, so
/// FF-minted junctions never leak across solid pairs and the shared seeds
/// are never written.
///
/// The per-face caches (boundary edges, face boxes, pair extents) do carry
/// over from pair to pair. Phase FF only adds vertices and edges, and the one
/// vertex move it can make (`canonicalize_cap_anchors`) is refused on this
/// shared path, so a face's boundary and box are the same in every pair and a
/// cached entry equals the one the pair would build.
pub(super) fn perform_with_junction_seeds(
    topo: &mut Topology,
    solid_a: SolidId,
    solid_b: SolidId,
    context: &OperationContext,
    arena: &mut GfaArena,
    seeds: &mut JunctionSeeds,
) -> Result<(), AlgoError> {
    context.check_cancelled()?;
    let shared = &mut seeds.registry;
    let mut registry = JunctionRegistry {
        cells: std::rc::Rc::clone(&shared.cells),
        extents: std::mem::take(&mut shared.extents),
        boundaries: std::mem::take(&mut shared.boundaries),
        face_boxes: std::mem::take(&mut shared.face_boxes),
    };
    let result = perform_seeded(topo, solid_a, solid_b, context, arena, &mut registry, false);
    shared.extents = registry.extents;
    shared.boundaries = registry.boundaries;
    shared.face_boxes = registry.face_boxes;
    result
}

#[allow(clippy::too_many_lines)]
fn perform_seeded(
    topo: &mut Topology,
    solid_a: SolidId,
    solid_b: SolidId,
    context: &OperationContext,
    arena: &mut GfaArena,
    junction_registry: &mut JunctionRegistry,
    permit_seed_updates: bool,
) -> Result<(), AlgoError> {
    let _phase = crate::perf::phase(crate::perf::PhaseKind::Ff);
    let tol = context.tolerance;
    let faces_a = remus_topology::explorer::solid_faces(topo, solid_a)?;
    let faces_b = remus_topology::explorer::solid_faces(topo, solid_b)?;

    // How each shell of either solid winds its faces' loops, which the
    // sphere faces' hemispheres (the boxes below, the extents, the
    // split-circle writer) and trims are read with; read only for a shell
    // with a sphere face, each shell alone.
    let mut windings = DetHashMap::default();
    crate::classifier::sphere_face_windings(topo, solid_a, &mut windings)?;
    crate::classifier::sphere_face_windings(topo, solid_b, &mut windings)?;

    // An off-patch section can still partition a neighbouring
    // coincident sphere. A planar tool has no such patch.
    let trimmed = if windings.is_empty() {
        None
    } else {
        sphere_section::planar_tool_target(topo, &faces_a, &faces_b)
    };
    let separated_caps = !windings.is_empty()
        && trimmed.is_none()
        && matches!(
            crate::cap_relation(topo, solid_a, solid_b, tol),
            Some(crate::CapRelation::Separate | crate::CapRelation::ExternalContact)
        );
    let _windings = SphereWindingScope::enter(windings);
    // Pre-compute face AABBs for rejection. A face of `a` whose conservative
    // box misses every face of `b` keeps that box instead: every pair it
    // forms is rejected either way (see `compute_face_bboxes_against`).
    // `a` is still read first whenever `b` fails, so an error reports as
    // before.
    let bboxes_b = compute_face_bboxes(topo, &faces_b, tol);
    let bboxes_a = match &bboxes_b {
        Ok(partners) => compute_face_bboxes_against(topo, &faces_a, partners, tol)?,
        Err(_) => compute_face_bboxes(topo, &faces_a, tol)?,
    };
    let bboxes_b = bboxes_b?;

    // Collect all surface data upfront so we don't borrow topo immutably
    // while mutating it later.
    let surfs_a: Vec<FaceSurface> = faces_a
        .iter()
        .map(|&fa| topo.face(fa).map(|f| f.surface().clone()))
        .collect::<Result<_, _>>()?;
    let surfs_b: Vec<FaceSurface> = faces_b
        .iter()
        .map(|&fb| topo.face(fb).map(|f| f.surface().clone()))
        .collect::<Result<_, _>>()?;

    // Pre-compute v-parameter bands for analytic surfaces (used by AA
    // intersection and the face extents), with what each band proves.
    let bands_a: Vec<FaceBand> = faces_a
        .iter()
        .zip(surfs_a.iter())
        .map(|(&fid, surf)| face_v_band(topo, fid, surf, tol))
        .collect::<Result<_, _>>()?;
    let bands_b: Vec<FaceBand> = faces_b
        .iter()
        .zip(surfs_b.iter())
        .map(|(&fid, surf)| face_v_band(topo, fid, surf, tol))
        .collect::<Result<_, _>>()?;

    // Registry of endpoint vertices created for the EXACT faceted-ramp arcs
    // (see `trim_ellipse_to_boundary_crossings`). Adjacent treads share a
    // boundary line, so their arcs end at a bit-identical crossing point;
    // snapping the second arc's endpoint to the first's vertex chains the arcs
    // into one continuous split curve. Keyed by a fine quantization so only
    // genuinely-coincident crossings (well under the linear tolerance) merge.
    let mut exact_arc_vertices: DetHashMap<(i64, i64, i64), remus_topology::vertex::VertexId> =
        DetHashMap::default();

    let ff_trace = ff_trace_x();
    // Read once per pass: the per-pair debug dumps below used to look the
    // variable up for every face pair, rejected ones included.
    let raw_curve_dump = std::env::var("BK_RAWC").is_ok();
    let mut face_extents = FaceExtents::default();

    for (idx_a, &fa) in faces_a.iter().enumerate() {
        context.check_cancelled()?;
        let bbox_a = &bboxes_a[idx_a];
        let surf_a = &surfs_a[idx_a];

        for (idx_b, &fb) in faces_b.iter().enumerate() {
            crate::perf::bump_ff_pair_visited();
            context.check_cancelled()?;
            let bbox_b = &bboxes_b[idx_b];

            let traced = ff_trace.is_some_and(|x| {
                bbox_a.min.x() - tol.linear <= x
                    && x <= bbox_a.max.x() + tol.linear
                    && bbox_b.min.x() - tol.linear <= x
                    && x <= bbox_b.max.x() + tol.linear
            });

            // AABB rejection
            if !bbox_a
                .expanded(tol.linear)
                .intersects(bbox_b.expanded(tol.linear))
            {
                if raw_curve_dump {
                    log::debug!(
                        "RAWC-REJ a[{idx_a}]={} b[{idx_b}]={} A[{:.3},{:.3},{:.3}..{:.3},{:.3},{:.3}] B[{:.3},{:.3},{:.3}..{:.3},{:.3},{:.3}]",
                        surfs_a[idx_a].type_tag(),
                        surfs_b[idx_b].type_tag(),
                        bbox_a.min.x(),
                        bbox_a.min.y(),
                        bbox_a.min.z(),
                        bbox_a.max.x(),
                        bbox_a.max.y(),
                        bbox_a.max.z(),
                        bbox_b.min.x(),
                        bbox_b.min.y(),
                        bbox_b.min.z(),
                        bbox_b.max.x(),
                        bbox_b.max.y(),
                        bbox_b.max.z()
                    );
                }
                if traced {
                    log::debug!(
                        "FF_TRACE reject-aabb a={} b={} A[{:.2},{:.2},{:.2}..{:.2},{:.2},{:.2}] B[{:.2},{:.2},{:.2}..{:.2},{:.2},{:.2}]",
                        surfs_a[idx_a].type_tag(),
                        surfs_b[idx_b].type_tag(),
                        bbox_a.min.x(),
                        bbox_a.min.y(),
                        bbox_a.min.z(),
                        bbox_a.max.x(),
                        bbox_a.max.y(),
                        bbox_a.max.z(),
                        bbox_b.min.x(),
                        bbox_b.min.y(),
                        bbox_b.min.z(),
                        bbox_b.max.x(),
                        bbox_b.max.y(),
                        bbox_b.max.z()
                    );
                }
                continue;
            }

            crate::perf::bump_ff_pair_surviving();
            let surf_b = &surfs_b[idx_b];

            let band_a = &bands_a[idx_a];
            let band_b = &bands_b[idx_b];
            let v_range_a = band_a.range;
            let v_range_b = band_b.range;
            if torus_cylinder_faces_have_only_point_contact(topo, fa, fb, tol)?
                || torus_cylinder_faces_meet_on_their_meridian_plane(topo, fa, fb, tol)?
            {
                continue;
            }
            // Pointed cone faces ending at one apex: see the function.
            refuse_cones_sharing_an_apex(surf_a, surf_b, [v_range_a, v_range_b], tol)?;
            // A NURBS carrier whose control net is coplanar IS a plane, and
            // the analytic arm cuts it exactly: a plane converted to a
            // bilinear patch met a peg cylinder through the marcher in an arc
            // that the fitter left 5e-5 off the true circle — more than the
            // 1e-5 weld every section reader gates on, so its endpoints never
            // coincided with the welded junctions the neighbouring generator
            // lines end on and no loop closed on the peg wall. The exact
            // circle carries no such error. Only the intersection arm sees
            // the plane; the face keeps its NURBS carrier everywhere else.
            let plane_a = super::helpers::planar_nurbs_as_plane(surf_a, tol);
            let plane_b = super::helpers::planar_nurbs_as_plane(surf_b, tol);
            // Sections of whole right ruled walls certified to lie on both
            // faces: the rulings two parallel walls share, a cap's section
            // cut to the cap, or the fitted section of two skew walls cut at
            // their rows. They skip the sampled filters below,
            // whose boxes miss a profile's bulge between samples.
            let mut certified_sections = None;
            let mut raw_curves = if let Some(exact) =
                equal_cone_frustum_section(topo, fa, fb, surf_a, surf_b, tol)?
            {
                exact
            } else if let Some(circles) = closed_torus_axis_normal_section(
                topo,
                fa,
                fb,
                plane_a.as_ref().unwrap_or(surf_a),
                plane_b.as_ref().unwrap_or(surf_b),
                tol,
            )? {
                circles
            } else if let Some(sections) = {
                #[cfg(not(target_arch = "wasm32"))]
                {
                    level_face_wall_sections(topo, fa, fb, tol)
                        .or_else(|| level_face_wall_sections(topo, fb, fa, tol))
                        .or_else(|| parallel_right_wall_rulings(topo, fa, fb, tol))
                        .or_else(|| skew_right_wall_sections(topo, fa, fb, tol))
                }
                #[cfg(target_arch = "wasm32")]
                {
                    None::<Vec<RawCurve>>
                }
            } {
                certified_sections = Some(sections);
                Vec::new()
            } else {
                compute_raw_curves_banded(
                    plane_a.as_ref().unwrap_or(surf_a),
                    plane_b.as_ref().unwrap_or(surf_b),
                    bbox_a,
                    bbox_b,
                    band_a,
                    band_b,
                    context,
                )?
            };
            raw_curves =
                restrict_exact_ruled_cap_spans(topo, fa, fb, surf_a, surf_b, raw_curves, tol)?;
            raw_curves =
                restrict_cylinder_end_cap_spans(topo, fa, fb, surf_a, surf_b, raw_curves, tol)?;
            // A tangent rim the pair carries exactly replaces any marched
            // trace of the same tangency: the trace is a co-endpoint duplicate
            // of the rim arc that the loop walker orders by a zero angle.
            let tangent_rims = tangent_torus_boundary_sections(topo, fa, fb, tol)?;
            if !tangent_rims.is_empty() {
                raw_curves.retain(|raw| {
                    !is_marched_trace_of_tangent_rim(raw, &tangent_rims, surf_a, surf_b, tol)
                });
            }
            raw_curves.extend(tangent_rims);
            // A plane holding one of a torus face's rim circles meets that
            // face only along the rim: its boundary arcs replace a sampled
            // trace of it, as a tangent rim does above.
            let plane_rims = torus_rims_in_plane(topo, fa, fb, tol)?;
            if !plane_rims.is_empty() {
                let traced = raw_curves.len();
                raw_curves.retain(|raw| !is_sampled_trace_of_rim(raw, &plane_rims, tol));
                if raw_curves.len() < traced {
                    raw_curves.extend(plane_rims);
                }
            }
            // Intersection implementations are allowed to refuse, never to
            // smuggle an invalid parameter span into a sampler that would
            // quietly classify every NaN point as outside and drop the curve.
            validate_raw_curve_collection("compute_raw_curves", &raw_curves)?;
            if raw_curve_dump {
                log::debug!(
                    "RAWC a[{idx_a}]={} b[{idx_b}]={} n={}",
                    surf_a.type_tag(),
                    surf_b.type_tag(),
                    raw_curves.len()
                );
                for rc in &raw_curves {
                    log::debug!(
                        "RAWC-CURVE {} trim={:?} s=({:.3},{:.3},{:.3}) e=({:.3},{:.3},{:.3})",
                        rc.curve.type_tag(),
                        rc.t_range,
                        rc.p_start.x(),
                        rc.p_start.y(),
                        rc.p_start.z(),
                        rc.p_end.x(),
                        rc.p_end.y(),
                        rc.p_end.z()
                    );
                }
            }
            // For plane-plane Line curves with all-straight-edge faces, trim
            // each curve to the mutual overlap of the two faces' clipped
            // ranges. Without this the section curve spans the union of both
            // face extents, producing over-long chords that cross face
            // boundaries mid-edge and corrupt the downstream face partition.
            // When a face's polygon is built but the line lies outside it the
            // overlap is empty and the curve is dropped; when a polygon can't
            // be built (or is non-convex) the raw curve is kept conservatively.
            let raw_curves: Vec<RawCurve> = if matches!(
                surf_a,
                FaceSurface::Plane { .. } | FaceSurface::Cylinder(_) | FaceSurface::Cone(_)
            ) && matches!(
                surf_b,
                FaceSurface::Plane { .. } | FaceSurface::Cylinder(_) | FaceSurface::Cone(_)
            ) {
                raw_curves
                    .into_iter()
                    .filter_map(|raw| {
                        if !matches!(raw.curve, EdgeCurve::Line) {
                            return Some(raw);
                        }
                        // A banded partner (cylinder/cone) admits an EXACT
                        // v-window clip: the section line lies ON the surface,
                        // and `project_point`'s v is affine along a straight
                        // line there, so the band limits map to exact line
                        // fractions. Without this, a plane×band Line section
                        // keeps its full span (the polygon clip below is
                        // Indeterminate for the band side), crosses the band
                        // overlong, and the plane-side splitter receives a
                        // dangling silhouette chain (the snap-slot wall).
                        let band = |surf: &FaceSurface,
                                    v_range: Option<(f64, f64)>|
                         -> Option<(f64, f64)> {
                            let (mut v0, mut v1) = v_range?;
                            if v1 < v0 {
                                std::mem::swap(&mut v0, &mut v1);
                            }
                            let (vs, ve) = match surf {
                                FaceSurface::Cylinder(c) => {
                                    (c.project_point(raw.p_start).1, c.project_point(raw.p_end).1)
                                }
                                FaceSurface::Cone(c) => {
                                    (c.project_point(raw.p_start).1, c.project_point(raw.p_end).1)
                                }
                                // B24: exhaustive over `FaceSurface` — the
                                // closure only fires on cylinder/cone band
                                // partners (see the `matches!` gate above);
                                // every other carrier declines the band clip.
                                FaceSurface::Plane { .. }
                                | FaceSurface::Nurbs(_)
                                | FaceSurface::Sphere(_)
                                | FaceSurface::Torus(_) => return None,
                            };
                            let dv = ve - vs;
                            if dv.abs() < 1e-12 {
                                return None;
                            }
                            let f0 = (v0 - vs) / dv;
                            let f1 = (v1 - vs) / dv;
                            Some(if f0 <= f1 { (f0, f1) } else { (f1, f0) })
                        };
                        let mut lo = 0.0_f64;
                        let mut hi = 1.0_f64;
                        if let Some((b0, b1)) = band(surf_a, v_range_a) {
                            lo = lo.max(b0);
                            hi = hi.min(b1);
                        }
                        if let Some((b0, b1)) = band(surf_b, v_range_b) {
                            lo = lo.max(b0);
                            hi = hi.min(b1);
                        }
                        if hi - lo <= 0.0 {
                            return None;
                        }
                        let both_planes = matches!(surf_a, FaceSurface::Plane { .. })
                            && matches!(surf_b, FaceSurface::Plane { .. });
                        if let (
                            FaceSurface::Plane { normal: first, .. },
                            FaceSurface::Plane { normal: second, .. },
                        ) = (surf_a, surf_b)
                            // The certified cap-event slice owns genuinely
                            // oblique supports. Preserve established parallel
                            // and perpendicular boundary-partition paths.
                            && oblique_support_directions(*first, *second)
                        {
                            match clip_line_to_two_discs(topo, fa, fb, &raw, tol) {
                                FaceClip::Range((f0, f1)) => {
                                    return trim_raw_line(&raw, f0, f1, tol).map(|mut piece| {
                                        piece.p_start = junction_registry.resolve(
                                            topo,
                                            fa,
                                            fb,
                                            piece.p_start,
                                            tol,
                                        );
                                        piece.p_end = junction_registry.resolve(
                                            topo,
                                            fa,
                                            fb,
                                            piece.p_end,
                                            tol,
                                        );
                                        piece
                                    });
                                }
                                FaceClip::Empty => return None,
                                FaceClip::Indeterminate => {}
                            }
                        }
                        if !both_planes {
                            // Mixed pair: the exact band trim is the only clip
                            // applied — the plane-polygon clip below is
                            // calibrated for plane×plane sections, and running
                            // it on a banded pair's line disturbed the
                            // seam-anchored cylinder band splitting.
                            //
                            // The polygon is still consulted for one thing:
                            // whether the band window overlaps the planar
                            // face AT ALL. A generator whose overlap with the
                            // plane face lies entirely outside the band (a
                            // slab's end face reaching a cylinder only below
                            // its bottom cap, #195) otherwise survives on the
                            // AABB test alone and splits the wall along a
                            // full-height line nothing touches. Drop-only:
                            // endpoints are never moved by the polygon, so the
                            // band-anchored splitting is untouched.
                            let plane_face = if matches!(surf_a, FaceSurface::Plane { .. }) {
                                fa
                            } else {
                                fb
                            };
                            let seg_len = (raw.p_end - raw.p_start).length();
                            match clip_line_to_face(topo, plane_face, &raw, tol) {
                                FaceClip::Empty => return None,
                                FaceClip::Range((a0, a1)) => {
                                    let overlap = hi.min(a1) - lo.max(a0);
                                    if overlap * seg_len <= tol.linear {
                                        return None;
                                    }
                                }
                                FaceClip::Indeterminate => {}
                            }
                            if lo > 0.0 || hi < 1.0 {
                                return trim_raw_line(&raw, lo, hi, tol);
                            }
                            return Some(raw);
                        }
                        if lo > 0.0 || hi < 1.0 {
                            let trimmed = trim_raw_line(&raw, lo, hi, tol)?;
                            return clip_trimmed_line_to_planes(topo, fa, fb, trimmed, tol);
                        }
                        let clip_a = clip_line_to_face(topo, fa, &raw, tol);
                        let clip_b = clip_line_to_face(topo, fb, &raw, tol);
                        match (clip_a, clip_b) {
                            // A face's polygon was built but the line lies
                            // entirely outside it: the mutual overlap is
                            // empty, so the section curve does not belong on
                            // this pair — drop it.
                            (FaceClip::Empty, _) | (_, FaceClip::Empty) => None,
                            // Both clips produced an interval: trim to the
                            // mutual overlap.
                            (FaceClip::Range(a), FaceClip::Range(b)) => {
                                let f0 = a.0.max(b.0);
                                let f1 = a.1.min(b.1);
                                trim_raw_line(&raw, f0, f1, tol).and_then(|mut piece| {
                                    // Unify junction endpoints ACROSS pairs:
                                    // at a lattice corner more than one pair
                                    // meets, and each pair's independent
                                    // refinement lands ~1e-5 apart, minting
                                    // micro-sliver free edges between the
                                    // copies. First refiner registers the
                                    // junction; every later endpoint within
                                    // the band adopts it EXACTLY.
                                    piece.p_start =
                                        junction_registry.resolve(topo, fa, fb, piece.p_start, tol);
                                    piece.p_end =
                                        junction_registry.resolve(topo, fa, fb, piece.p_end, tol);
                                    ((piece.p_start - piece.p_end).length() > tol.linear * 10.0)
                                        .then_some(piece)
                                })
                            }
                            // One face produced an interval, the other could
                            // not build a usable polygon (degenerate wire,
                            // non-line edges such as rounded-rect corner
                            // arcs, or a non-convex outline). The single
                            // interval is still a superset of the mutual
                            // overlap, so trim to it — keeping the raw curve
                            // here produced over-long chords that crossed
                            // the partner's arc sections mid-edge.
                            (FaceClip::Range(r), FaceClip::Indeterminate)
                            | (FaceClip::Indeterminate, FaceClip::Range(r)) => {
                                trim_raw_line(&raw, r.0, r.1, tol)
                            }
                            // Neither face could build a usable polygon.
                            // Conservatively keep the raw curve and leave
                            // trimming to a later phase.
                            (FaceClip::Indeterminate, FaceClip::Indeterminate) => Some(raw),
                        }
                    })
                    .collect()
            } else {
                raw_curves
            };
            // A plane × plane line crossing a HOLE of either face: the outer
            // polygon clips above cannot see it, so cut the line where it
            // enters and leaves the hole and keep only the windows outside
            // every hole of both faces. Both faces then receive the same
            // pieces, ending on the hole's boundary.
            let raw_curves = if matches!(surf_a, FaceSurface::Plane { .. })
                && matches!(surf_b, FaceSurface::Plane { .. })
            {
                let mut out = Vec::with_capacity(raw_curves.len());
                let anchors_a = plane_line_holes::hole_anchors(topo, arena, fa)?;
                let anchors_b = plane_line_holes::hole_anchors(topo, arena, fb)?;
                for raw in raw_curves {
                    if !matches!(raw.curve, EdgeCurve::Line) {
                        out.push(raw);
                        continue;
                    }
                    let a = plane_line_holes::windows_outside_holes(
                        topo,
                        fa,
                        raw.p_start,
                        raw.p_end,
                        &anchors_a,
                        tol,
                    )?;
                    let b = plane_line_holes::windows_outside_holes(
                        topo,
                        fb,
                        raw.p_start,
                        raw.p_end,
                        &anchors_b,
                        tol,
                    )?;
                    if a.is_none() && b.is_none() {
                        out.push(raw);
                        continue;
                    }
                    let whole = vec![(0.0, 1.0)];
                    let (a, b) = (a.unwrap_or_else(|| whole.clone()), b.unwrap_or(whole));
                    for &(a0, a1) in &a {
                        for &(b0, b1) in &b {
                            let (f0, f1) = (a0.max(b0), a1.min(b1));
                            if f1 <= f0 {
                                continue;
                            }
                            let Some(mut piece) = trim_raw_line(&raw, f0, f1, tol) else {
                                continue;
                            };
                            if f0 > 0.0 {
                                piece.p_start =
                                    junction_registry.resolve(topo, fa, fb, piece.p_start, tol);
                            }
                            if f1 < 1.0 {
                                piece.p_end =
                                    junction_registry.resolve(topo, fa, fb, piece.p_end, tol);
                            }
                            if (piece.p_start - piece.p_end).length() > tol.linear * 10.0 {
                                out.push(piece);
                            }
                        }
                    }
                }
                out
            } else {
                raw_curves
            };
            validate_raw_curve_collection("phase_ff line clipping", &raw_curves)?;

            // Exact finite plane × cylinder/cone arc assembly. Circular caps
            // use radial and axial boundary events; straight outlines use
            // their boundary-line crossings. A thin planar
            // tread meeting a corner cylinder yields a closed ellipse whose
            // in-both arc is a sub-millimetre sliver: the 16-sample AABB
            // pre-filter below and the uniform-t restriction both drop it (no
            // sample lands in the band), so the cylinder never splits. When the
            // pair is {planar tread} × {cylinder/cone}, instead trim the
            // ellipse to the EXACT crossings of the tread's boundary lines with
            // the surface — shared between adjacent treads, so the arcs chain.
            // These exact arcs bypass the generic filters below.
            let mut certified_cap_arc_indices = Vec::new();
            let (exact_arcs, raw_curves): (Vec<RawCurve>, Vec<RawCurve>) = {
                face_extents.ensure(topo, fa, surf_a, band_a, tol)?;
                face_extents.ensure(topo, fb, surf_b, band_b, tol)?;
                let mut exact = Vec::new();
                let mut rest = Vec::new();
                for raw in raw_curves {
                    if let Some((mut arcs, anchors)) =
                        circular_cap_clip::clip_closed_ellipse_with_anchors(
                            topo,
                            fa,
                            fb,
                            surf_a,
                            surf_b,
                            &raw,
                            tol,
                            junction_registry,
                        )?
                    {
                        canonicalize_cap_anchors(
                            topo,
                            arena,
                            fa,
                            fb,
                            &mut arcs,
                            &anchors,
                            tol,
                            junction_registry,
                            permit_seed_updates,
                        )?;
                        certified_cap_arc_indices.extend(exact.len()..exact.len() + arcs.len());
                        exact.extend(arcs);
                    } else if let (Some(ea), Some(eb)) =
                        (face_extents.get(fa), face_extents.get(fb))
                        && let Some(arcs) = trim_ellipse_to_boundary_crossings(
                            topo, fa, fb, surf_a, surf_b, &raw, ea, eb, tol,
                        )?
                    {
                        exact.extend(arcs);
                    } else {
                        rest.push(raw);
                    }
                }
                (exact, rest)
            };
            // Certified right-wall sections, written like the exact arcs.
            let exact_arcs = {
                let mut exact = exact_arcs;
                exact.extend(certified_sections.unwrap_or_default());
                exact
            };
            validate_raw_curve_collection("phase_ff exact-arc output", &exact_arcs)?;
            validate_raw_curve_collection("phase_ff exact-arc remainder", &raw_curves)?;

            // Raw curves come from UNTRIMMED surface-surface intersection, so
            // a curve can lie entirely beyond both faces' trimmed extents
            // (e.g. tangency curvelets where a cone grazes a narrower
            // cylinder, or a full cap circle paired with a smaller distant
            // cap). Such curves fragment faces with spurious holes and bogus
            // sub-faces downstream. Keep a curve only if at least one sample
            // lies inside both faces' inflated AABBs. A fixed sample count
            // misses an in-both span much shorter than the curve (a marched
            // plane×cone conic spans the unbounded cone, so a small face's
            // true crossing can be a ~2mm sliver of a ~30mm curve); before
            // declaring a miss, refine with a density scaled to the smaller
            // face AABB dimension — the same escalation the in-both
            // restriction below applies to grazes.
            let bb_a = bbox_a.expanded(tol.linear * 10.0);
            let bb_b = bbox_b.expanded(tol.linear * 10.0);
            if traced {
                let [ln, ci, el, nu, hy, pa] = kind_counts(&raw_curves);
                log::debug!(
                    "FF_TRACE afterF1 a={} b={} n={} line={ln} circle={ci} ellipse={el} nurbs={nu} hyperbola={hy} parabola={pa}",
                    surf_a.type_tag(),
                    surf_b.type_tag(),
                    raw_curves.len()
                );
            }
            // Decide both parallels together, before either can disappear
            // from this face pair's box. An empty assignment drops both.
            let parallel = disc_cap::finite_wall_section(
                topo,
                (fa, surf_a, &faces_a),
                (fb, surf_b, &faces_b),
                &raw_curves,
                context,
            )?;
            let raw_curves: Vec<RawCurve> = raw_curves
                .into_iter()
                .enumerate()
                .filter_map(|(i, raw)| parallel.is_none_or(|keep| keep[i]).then_some(raw))
                .filter(|raw| {
                    in_both_filter_keeps(topo, fa, fb, surf_a, surf_b, raw, bb_a, bb_b, tol, traced)
                })
                .collect();
            if traced {
                let [ln, ci, el, nu, hy, pa] = kind_counts(&raw_curves);
                log::debug!(
                    "FF_TRACE afterF2 a={} b={} n={} line={ln} circle={ci} ellipse={el} nurbs={nu} hyperbola={hy} parabola={pa}",
                    surf_a.type_tag(),
                    surf_b.type_tag(),
                    raw_curves.len()
                );
            }

            // Restrict surface-surface intersection curves to the region that
            // lies inside BOTH faces. `compute_raw_curves` works on the
            // unbounded surfaces; the analytic-analytic marcher already bounds
            // its curves, but the plane-analytic and algebraic paths return
            // the full surface-surface curve. A cylinder/cone or
            // cylinder/tilted-plane ellipse that meets the other face only
            // along a shared cap then reaches far past it and slits the
            // partner face's wire. Keep only the in-both span (curves only).
            let before_restrict = raw_curves.len();
            // A proven whole parallel already has its trim assignment.
            // Re-reading the equator as an oriented convex polygon would
            // lose the shell winding used to decide that assignment.
            let raw_curves = if parallel.is_some() {
                raw_curves
            } else {
                restrict_curves_to_faces(
                    topo,
                    fa,
                    fb,
                    surf_a,
                    surf_b,
                    band_a,
                    band_b,
                    raw_curves,
                    tol,
                    junction_registry,
                    &mut face_extents,
                )?
            };
            validate_raw_curve_collection("phase_ff face restriction", &raw_curves)?;
            let raw_curves = if let (FaceSurface::Cylinder(first), FaceSurface::Cylinder(second)) =
                (surf_a, surf_b)
                // This production slice owns oblique cap/cylinder junctions.
                // Perpendicular and parallel pairs retain their established
                // analytic paths and operation-budget behavior.
                && oblique_support_directions(first.axis(), second.axis())
                && let Some(first_limits) = circular_cap_clip::cylinder_limits(topo, fa, first, tol)
                && let Some(second_limits) =
                    circular_cap_clip::cylinder_limits(topo, fb, second, tol)
            {
                let candidates: Vec<_> = junction_registry
                    .cells
                    .values()
                    .map(|entry| entry.point)
                    .collect();
                let mut fitted = Vec::with_capacity(raw_curves.len());
                let mut early_candidates: Option<Vec<Point3>> = None;
                for mut raw in raw_curves {
                    let previous_anchors = [raw.p_start, raw.p_end];
                    if let EdgeCurve::NurbsCurve(guide) = &raw.curve
                        && early_candidates.is_none()
                        && cylinder_section_fit::needs_anchor_recovery(
                            first,
                            second,
                            guide,
                            raw.t_range,
                            previous_anchors,
                            context,
                        )?
                    {
                        early_candidates = Some(
                            circular_cap_clip::early_cylinder_cap_junctions(topo, fa, fb, context)?
                                .unwrap_or_default(),
                        );
                    }
                    if let EdgeCurve::NurbsCurve(guide) = &raw.curve
                        && let Some(curve) = cylinder_section_fit::fit_open_cylinder_section(
                            first,
                            second,
                            guide,
                            raw.t_range,
                            [raw.p_start, raw.p_end],
                            Some([first_limits, second_limits]),
                            early_candidates.as_deref().unwrap_or(&[]),
                            &candidates,
                            context,
                        )?
                    {
                        let points = curve.control_points();
                        raw.p_start = points[0];
                        raw.p_end = points[points.len() - 1];
                        for (index, point) in [raw.p_start, raw.p_end].into_iter().enumerate() {
                            let changed = point
                                .0
                                .into_iter()
                                .zip(previous_anchors[index].0)
                                .any(|(new, old)| new.to_bits() != old.to_bits());
                            if changed {
                                JunctionRegistry::cells_mut(&mut junction_registry.cells).insert(
                                    JunctionRegistry::key(point),
                                    JunctionEntry {
                                        point,
                                        faces: Some((fa, fb)),
                                        source_edge: None,
                                    },
                                );
                            }
                        }
                        raw.t_range = curve.domain();
                        raw.bbox = nurbs_curve_bbox(&curve);
                        raw.curve = EdgeCurve::NurbsCurve(curve);
                    }
                    fitted.push(raw);
                }
                fitted
            } else {
                raw_curves
            };
            if traced {
                log::debug!(
                    "FF_TRACE restrict a={} b={} {} -> {}",
                    surf_a.type_tag(),
                    surf_b.type_tag(),
                    before_restrict,
                    raw_curves.len()
                );
            }
            // Emit the EXACT faceted-ramp arcs with registry-aware endpoint
            // resolution: each arc's endpoints are bit-identical to the shared
            // boundary-line crossing of the adjacent tread's arc, so consult
            // the registry (and pre-existing paves/boundary vertices) and snap.
            for (index, raw) in exact_arcs.iter().enumerate() {
                emit_exact_arc_with_authority(
                    topo,
                    arena,
                    fa,
                    fb,
                    raw,
                    tol,
                    &mut exact_arc_vertices,
                    certified_cap_arc_indices.contains(&index),
                )?;
            }

            // A sphere's rim arc and its section can share both endpoints
            // while bounding different curves. Give the section an interior
            // vertex so endpoint-pair edge merging cannot collapse that face.
            let raw_curves = if matches!(surf_a, FaceSurface::Sphere(_))
                || matches!(surf_b, FaceSurface::Sphere(_))
            {
                raw_curves
                    .into_iter()
                    .flat_map(|raw| {
                        if matches!(raw.curve, EdgeCurve::NurbsCurve(_))
                            && (raw.p_start - raw.p_end).length() > tol.linear
                        {
                            let tm = f64::midpoint(raw.t_range.0, raw.t_range.1);
                            let pm = raw
                                .curve
                                .evaluate_with_endpoints(tm, raw.p_start, raw.p_end);
                            vec![
                                RawCurve {
                                    curve: raw.curve.clone(),
                                    bbox: raw.bbox,
                                    t_range: (raw.t_range.0, tm),
                                    p_start: raw.p_start,
                                    p_end: pm,
                                },
                                RawCurve {
                                    curve: raw.curve,
                                    bbox: raw.bbox,
                                    t_range: (tm, raw.t_range.1),
                                    p_start: pm,
                                    p_end: raw.p_end,
                                },
                            ]
                        } else {
                            vec![raw]
                        }
                    })
                    .collect()
            } else {
                raw_curves
            };
            // The same lens arises when a torus tube notches a frustum or
            // cylinder wall at ONE rim (B39 oblique cell): the wall section
            // leaves and re-enters the same rim circle, so it and the rim span
            // between its ends share both endpoints. Split it at its midpoint
            // too — into two independent curves (exact knot insertion), so
            // every consumer that reads a NURBS edge over its curve's own
            // domain sees each half, not the whole arc twice.
            let torus_wall_pair = (matches!(surf_a, FaceSurface::Torus(_))
                && matches!(surf_b, FaceSurface::Cone(_) | FaceSurface::Cylinder(_)))
                || (matches!(surf_b, FaceSurface::Torus(_))
                    && matches!(surf_a, FaceSurface::Cone(_) | FaceSurface::Cylinder(_)));
            let raw_curves = if torus_wall_pair {
                let mut out = Vec::with_capacity(raw_curves.len() + 1);
                for raw in raw_curves {
                    if let EdgeCurve::NurbsCurve(nurbs) = &raw.curve
                        && (raw.p_start - raw.p_end).length() > tol.linear
                        && section_notches_one_rim(surf_a, surf_b, v_range_a, v_range_b, &raw, tol)
                        && let Ok((left, right)) = remus_math::nurbs::knot_ops::curve_split(
                            nurbs,
                            f64::midpoint(raw.t_range.0, raw.t_range.1),
                        )
                    {
                        let pm = ParametricCurve::evaluate(&left, left.domain().1);
                        for (piece, p_start, p_end) in
                            [(left, raw.p_start, pm), (right, pm, raw.p_end)]
                        {
                            out.push(RawCurve {
                                bbox: nurbs_curve_bbox(&piece),
                                t_range: piece.domain(),
                                curve: EdgeCurve::NurbsCurve(piece),
                                p_start,
                                p_end,
                            });
                        }
                    } else {
                        out.push(raw);
                    }
                }
                out
            } else {
                raw_curves
            };
            for raw in raw_curves {
                let mut raw = raw;
                // Closed Circle3D sections — produced by plane-sphere
                // intersections — get split at face-boundary crossings so
                // downstream face splitters see open arcs they can match
                // up. Without this, the closed curve is dropped by
                // `split_noseam_face_direct` and the spherical sub-face is
                // lost entirely.
                //
                // Note: the split here is structurally correct (the FF
                // arcs now have proper endpoints on the analytic face's
                // boundary), but `split_noseam_face_direct` still can't
                // form a single closed cap loop when 2+ arcs cross on a
                // sphere hemisphere (e.g. the great circles from x=0 and
                // y=0 planes meeting at the pole). The hemisphere falls
                // back to "unsplit" → the spherical sub-face is missing
                // from the GFA output → the boolean pipeline retries with
                // mesh boolean. Closing that gap requires generalising
                // the face splitter for multi-arc sphere hemispheres —
                // see `crates/algo/src/builder/face_splitter/mod.rs:138`
                // dispatch and `special_cases.rs::split_noseam_face_direct`.
                if let EdgeCurve::Circle(circle) = &raw.curve {
                    let is_closed = (raw.p_start - raw.p_end).length() < tol.linear;
                    if is_closed {
                        // An unsplit section would become an internal loop, even
                        // when it lies on the sphere but off its trimmed face.
                        let sphere_face =
                            if let (FaceSurface::Sphere(s), FaceSurface::Plane { .. }) =
                                (surf_a, surf_b)
                            {
                                Some((fa, s))
                            } else if let (FaceSurface::Plane { .. }, FaceSurface::Sphere(s)) =
                                (surf_a, surf_b)
                            {
                                Some((fb, s))
                            } else {
                                None
                            };
                        if let Some((fid, sphere)) = sphere_face
                            && (separated_caps
                                || trimmed.is_some_and(|faces| {
                                    sphere_section::oblique(topo, faces, sphere, circle, tol)
                                        || sphere_section::opened_cavity(
                                            topo, faces, sphere, circle, tol,
                                        )
                                        .is_some()
                                }))
                            && sphere_section::outside(topo, fid, sphere, circle, tol)?
                        {
                            continue;
                        }
                        let (crossings, contacts) =
                            closed_circle_boundary_crossings(topo, fa, fb, circle, tol)?;
                        if crossings.len() >= 2 {
                            emit_split_circle_arcs(
                                topo, arena, fa, fb, &raw, circle, &crossings, &contacts, tol,
                            )?;
                            continue;
                        }
                        // One hit is a touch, not a crossing: drop the circle
                        // when it touches the pair from OUTSIDE (B33).
                        if let [(t_hit, _)] = crossings.as_slice()
                            && single_hit_circle_is_graze(
                                topo,
                                [(fa, surf_a, band_a), (fb, surf_b, band_b)],
                                circle,
                                *t_hit,
                                tol,
                            )?
                        {
                            log::debug!(
                                "FF: faces {fa:?} × {fb:?} — dropping closed circle touching \
                                 the pair at one point from outside"
                            );
                            continue;
                        }
                    }
                }

                // Create topology vertices at the curve endpoints.
                // For closed curves (Circle/Ellipse), start and end are the same
                // 3D point — reuse one vertex for correct seam topology.
                //
                // Snap to existing vertices (from input face boundaries or
                // earlier intersection curves) when within tolerance. This is
                // the PutPavesOnCurve equivalent: it ensures intersection curve
                // endpoints share vertices with face boundaries, so the face
                // splitter produces sub-faces with consistent vertex identity.
                let is_closed = (raw.p_start - raw.p_end).length() < tol.linear;

                // For closed curves the start/end point is at an arbitrary
                // curve parameter. If an existing boundary vertex of either
                // face already lies on the curve (e.g. the seam vertex of a
                // coincident cap circle), adopt it as the seam and shift the
                // parameter range to start there — so the section edge and
                // the existing boundary edge share endpoint identity and can
                // be linked into a CommonBlock by `link_existing`.
                //
                // Only safe when the circle stays inside (or on) both faces:
                // a circle that properly crosses a face boundary must keep
                // the legacy fresh-seam path so the downstream splitter can
                // trim it to the in-face arcs.
                let adopted_seam = match &raw.curve {
                    EdgeCurve::Circle(c)
                        if is_closed
                            && !closed_circle_crosses_face_boundaries(topo, fa, fb, c, tol) =>
                    {
                        find_boundary_vertex_on_curve(topo, fa, fb, &raw.curve, tol)
                    }
                    // B24: exhaustive over `EdgeCurve` — only a closed
                    // section circle can adopt a boundary seam vertex;
                    // every other carrier keeps the fresh-seam path.
                    EdgeCurve::Line
                    | EdgeCurve::NurbsCurve(_)
                    | EdgeCurve::Ellipse(_)
                    | EdgeCurve::Hyperbola(_)
                    | EdgeCurve::Parabola(_)
                    | EdgeCurve::Circle(_) => None,
                };
                if let Some((_, t_seam, p_seam)) = adopted_seam {
                    let span = raw.t_range.1 - raw.t_range.0;
                    raw.t_range = (t_seam, t_seam + span);
                    raw.p_start = p_seam;
                    raw.p_end = p_seam;
                }

                // Validate the FINAL range, after closed-circle seam adoption,
                // before endpoint resolution can allocate a topology vertex.
                validate_section_range("phase_ff generic writer", raw.t_range)?;

                let start_vid = adopted_seam.map(|(vid, _, _)| vid).unwrap_or_else(|| {
                    super::helpers::find_nearby_pave_vertex(topo, arena, raw.p_start, tol)
                        .or_else(|| find_nearby_face_vertex(topo, fa, raw.p_start, tol))
                        .or_else(|| find_nearby_face_vertex(topo, fb, raw.p_start, tol))
                        .unwrap_or_else(|| topo.add_vertex(Vertex::new(raw.p_start, tol.linear)))
                });
                let end_vid = if is_closed {
                    start_vid
                } else {
                    super::helpers::find_nearby_pave_vertex(topo, arena, raw.p_end, tol)
                        .or_else(|| find_nearby_face_vertex(topo, fa, raw.p_end, tol))
                        .or_else(|| find_nearby_face_vertex(topo, fb, raw.p_end, tol))
                        .unwrap_or_else(|| topo.add_vertex(Vertex::new(raw.p_end, tol.linear)))
                };
                if matches!(raw.curve, EdgeCurve::Line)
                    && let (
                        FaceSurface::Plane { normal: first, .. },
                        FaceSurface::Plane { normal: second, .. },
                    ) = (surf_a, surf_b)
                    && oblique_support_directions(*first, *second)
                    && circular_cap_clip::closed_disc(topo, fa, tol).is_some()
                    && circular_cap_clip::closed_disc(topo, fb, tol).is_some()
                {
                    require_certified_endpoint_vertex(topo, start_vid, raw.p_start, tol)?;
                    require_certified_endpoint_vertex(topo, end_vid, raw.p_end, tol)?;
                }

                let mut edge = Edge::new(start_vid, end_vid, raw.curve.clone());
                // A Line's parameterization is endpoint-local [0, 1], so its
                // DS range is not an authoritative trim on the stored edge.
                // Every other curve keeps the exact writer-owned parameter span.
                if !matches!(raw.curve, EdgeCurve::Line) {
                    edge.set_trim(Some(raw.t_range));
                }
                let edge_id = topo.add_edge(edge);
                arena
                    .section_edge_origins
                    .insert(edge_id.index(), (fa.index(), fb.index()));

                let start_pave = Pave::new(start_vid, raw.t_range.0);
                let end_pave = Pave::new(end_vid, raw.t_range.1);
                let pb = PaveBlock::new(edge_id, start_pave, end_pave);
                let pb_id = arena.pave_blocks.alloc(pb);

                let curve_index = arena.curves.len();
                if traced {
                    log::debug!(
                        "FF_TRACE emit a={} b={} curve#{curve_index} {} z[{:.3},{:.3}] y[{:.3},{:.3}]",
                        surf_a.type_tag(),
                        surf_b.type_tag(),
                        raw.curve.type_tag(),
                        raw.bbox.min.z(),
                        raw.bbox.max.z(),
                        raw.bbox.min.y(),
                        raw.bbox.max.y()
                    );
                }
                arena.curves.push(IntersectionCurveDS {
                    curve: raw.curve,
                    face_a: fa,
                    face_b: fb,
                    bbox: raw.bbox,
                    pave_blocks: vec![pb_id],
                    t_range: raw.t_range,
                    paved: false,
                });

                arena.interference.ff.push(Interference::FF {
                    f1: fa,
                    f2: fb,
                    curve_index,
                });

                log::debug!(
                    "FF: faces {fa:?} and {fb:?} intersect (curve_index={curve_index}, \
                     edge={edge_id:?}, pb={pb_id:?})",
                );
            }
        }
    }

    Ok(())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SectionRangeReason {
    NonFinite,
    NonAscending,
}

impl std::fmt::Display for SectionRangeReason {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NonFinite => f.write_str("bounds must be finite"),
            Self::NonAscending => f.write_str("end must be greater than start"),
        }
    }
}

fn section_range_reason((t0, t1): (f64, f64)) -> Option<SectionRangeReason> {
    if !t0.is_finite() || !t1.is_finite() {
        Some(SectionRangeReason::NonFinite)
    } else if t1 <= t0 {
        Some(SectionRangeReason::NonAscending)
    } else {
        None
    }
}

fn validate_section_range(writer: &str, range: (f64, f64)) -> Result<(), AlgoError> {
    if let Some(reason) = section_range_reason(range) {
        return Err(AlgoError::IntersectionFailed(format!(
            "{writer} refused invalid section range [{:?}, {:?}]: {reason}",
            range.0, range.1
        )));
    }
    Ok(())
}

fn validate_raw_curve_collection(stage: &str, curves: &[RawCurve]) -> Result<(), AlgoError> {
    for (index, raw) in curves.iter().enumerate() {
        if let Some(reason) = section_range_reason(raw.t_range) {
            return Err(AlgoError::IntersectionFailed(format!(
                "{stage} produced invalid section range at curve {index}: [{:?}, {:?}]: {reason}",
                raw.t_range.0, raw.t_range.1
            )));
        }
    }
    Ok(())
}

fn validate_split_crossings(crossings: &[(f64, Point3)]) -> Result<(), AlgoError> {
    for (index, (parameter, _)) in crossings.iter().enumerate() {
        if !parameter.is_finite() {
            return Err(AlgoError::IntersectionFailed(format!(
                "phase_ff split-circle writer refused crossing {index} parameter {parameter:?}: {}",
                SectionRangeReason::NonFinite
            )));
        }
    }
    for (index, pair) in crossings.windows(2).enumerate() {
        if pair[1].0 <= pair[0].0 {
            return Err(AlgoError::IntersectionFailed(format!(
                "phase_ff split-circle writer refused crossing parameters [{:?}, {:?}] at indices [{index}, {}]: {}",
                pair[0].0,
                pair[1].0,
                index + 1,
                SectionRangeReason::NonAscending
            )));
        }
    }
    Ok(())
}

/// Replace only a uniquely attributable, generated EF rim pave with the
/// independently certified cap event. All original source-edge endpoints
/// remain immutable, and unrelated interference/pave uses refuse.
#[allow(clippy::too_many_arguments)]
fn canonicalize_cap_anchors(
    topo: &mut Topology,
    arena: &mut GfaArena,
    fa: FaceId,
    fb: FaceId,
    arcs: &mut [RawCurve],
    anchors: &[circular_cap_clip::CapAnchor],
    tol: Tolerance,
    junctions: &mut JunctionRegistry,
    permit_seed_updates: bool,
) -> Result<(), AlgoError> {
    let trigger = (tol.linear * 1000.0)
        .max(JunctionRegistry::BOUNDARY_TRIGGER_MAX)
        .min(
            junctions.pair_extent(topo, fa, fb, tol)
                * JunctionRegistry::BOUNDARY_TRIGGER_EXTENT_FRACTION,
        )
        .max(tol.linear);
    let mut changed = false;
    let mut claimed_vertices = Vec::new();
    for anchor in anchors {
        let mut selected = None;
        for record in &arena.interference.ef {
            if let Interference::EF {
                edge,
                face,
                new_vertex: Some(vertex),
                parameter: Some(parameter),
            } = record
                && *edge == anchor.source_edge
                && *face == anchor.opposing_face
            {
                let vertex = arena.resolve_vertex(*vertex);
                let point = topo.vertex(vertex)?.point();
                if !parameter.is_finite() || (point - anchor.point).length() > trigger {
                    continue;
                }
                if selected.is_some_and(|previous| previous != vertex) {
                    return Err(AlgoError::FaceSplitFailed(
                        "certified cap event has multiple EF vertices".into(),
                    ));
                }
                selected = Some(vertex);
            }
        }
        if let Some(vertex) = selected {
            if claimed_vertices
                .iter()
                .any(|&(previous, point): &(_, Point3)| {
                    previous == vertex
                        && point
                            .0
                            .into_iter()
                            .zip(anchor.point.0)
                            .any(|(a, b)| a.to_bits() != b.to_bits())
                })
            {
                return Err(AlgoError::FaceSplitFailed(
                    "distinct certified cap roots claim the same EF vertex".into(),
                ));
            }
            claimed_vertices.push((vertex, anchor.point));
        }
        if let Some(vertex) = selected
            && (topo.vertex(vertex)?.point() - anchor.point).length() > tol.linear * 0.125
        {
            if !permit_seed_updates {
                return Err(AlgoError::FaceSplitFailed(
                    "certified cap event requires mutable private EF seeds".into(),
                ));
            }
            let is_original = arena.edge_pave_blocks.keys().any(|&edge| {
                topo.edge(edge).is_ok_and(|edge| {
                    [edge.start(), edge.end()]
                        .into_iter()
                        .any(|end| arena.resolve_vertex(end) == vertex)
                })
            });
            let foreign_ef = arena.interference.ef.iter().any(|record| {
                if let Interference::EF {
                    edge,
                    face,
                    new_vertex: Some(other),
                    ..
                } = record
                {
                    arena.resolve_vertex(*other) == vertex
                        && (*edge != anchor.source_edge || *face != anchor.opposing_face)
                } else {
                    false
                }
            });
            let foreign_pave = arena.pave_blocks.iter().any(|(_, pb)| {
                pb.original_edge != anchor.source_edge
                    && std::iter::once(pb.start)
                        .chain(std::iter::once(pb.end))
                        .chain(pb.extra_paves.iter().copied())
                        .any(|pave| arena.resolve_vertex(pave.vertex) == vertex)
            });
            if is_original || foreign_ef || foreign_pave {
                return Err(AlgoError::FaceSplitFailed(
                    "certified cap event cannot retarget original or unrelated vertex authority"
                        .into(),
                ));
            }
            let old = topo.vertex(vertex)?.point();
            let has_extra_pave = arena.pave_blocks.iter().any(|(_, pb)| {
                pb.original_edge == anchor.source_edge
                    && pb
                        .extra_paves
                        .iter()
                        .any(|pave| arena.resolve_vertex(pave.vertex) == vertex)
            });
            if !has_extra_pave {
                return Err(AlgoError::FaceSplitFailed(
                    "certified cap event lacks an EF extra pave".into(),
                ));
            }
            let aliases: Vec<_> = arena
                .pave_blocks
                .iter()
                .flat_map(|(_, pb)| pb.extra_paves.iter().map(|pave| pave.vertex))
                .chain(arena.interference.ef.iter().filter_map(|record| {
                    if let Interference::EF {
                        new_vertex: Some(vertex),
                        ..
                    } = record
                    {
                        Some(*vertex)
                    } else {
                        None
                    }
                }))
                .filter(|&other| arena.resolve_vertex(other) == vertex)
                .collect();
            topo.vertex_mut(vertex)?.set_point(anchor.point);
            for (_, pb) in arena.pave_blocks.iter_mut() {
                if pb.original_edge == anchor.source_edge {
                    for pave in &mut pb.extra_paves {
                        if aliases.contains(&pave.vertex) {
                            pave.parameter = anchor.parameter;
                        }
                    }
                }
            }
            for record in &mut arena.interference.ef {
                if let Interference::EF {
                    edge,
                    face,
                    new_vertex: Some(other),
                    parameter,
                } = record
                    && *edge == anchor.source_edge
                    && *face == anchor.opposing_face
                    && aliases.contains(other)
                {
                    *parameter = Some(anchor.parameter);
                }
            }
            JunctionRegistry::cells_mut(&mut junctions.cells).retain(|_, entry| {
                entry.source_edge != Some(anchor.source_edge)
                    || (entry.point - old).length() > trigger
            });
            changed = true;
        }
        JunctionRegistry::cells_mut(&mut junctions.cells).insert(
            JunctionRegistry::key(anchor.point),
            JunctionEntry {
                point: anchor.point,
                faces: Some((fa, fb)),
                source_edge: Some(anchor.source_edge),
            },
        );
        for arc in &mut *arcs {
            let native_start =
                arc.curve
                    .evaluate_with_endpoints(arc.t_range.0, arc.p_start, arc.p_end);
            let native_end =
                arc.curve
                    .evaluate_with_endpoints(arc.t_range.1, arc.p_start, arc.p_end);
            let same = |point: Point3| {
                point
                    .0
                    .into_iter()
                    .zip(anchor.point.0)
                    .all(|(a, b)| a.to_bits() == b.to_bits())
            };
            if same(native_start) {
                arc.p_start = anchor.point;
            }
            if same(native_end) {
                arc.p_end = anchor.point;
            }
        }
    }
    if changed {
        arena.build_pave_vertex_index(topo, tol.linear)?;
    }
    Ok(())
}

#[cfg(test)]
mod cap_anchor_tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use remus_math::curves::Circle3D;
    use remus_topology::{
        edge::EdgeId,
        face::Face,
        vertex::VertexId,
        wire::{OrientedEdge, Wire},
    };

    struct Fixture {
        topo: Topology,
        arena: GfaArena,
        fa: FaceId,
        fb: FaceId,
        rim: EdgeId,
        original: VertexId,
        generated: VertexId,
        circle: Circle3D,
        anchor: circular_cap_clip::CapAnchor,
        arcs: Vec<RawCurve>,
    }
    fn fixture() -> Fixture {
        let mut topo = Topology::new();
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.5),
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let original = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let mut edge = Edge::new(original, original, EdgeCurve::Circle(circle.clone()));
        edge.set_trim(Some((0.0, std::f64::consts::TAU)));
        let rim = topo.add_edge(edge);
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(rim, true)], true).unwrap());
        let fa = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.5,
            },
        ));
        let fb = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(1.0, 0.0, 0.0),
                d: 0.0,
            },
        ));
        let parameter = std::f64::consts::FRAC_PI_2;
        let point = circle.evaluate(parameter);
        let old = point + Vec3::new(4e-7, -3e-7, 1e-7);
        let generated = topo.add_vertex(Vertex::new(old, 1e-7));
        let mut arena = GfaArena::new();
        let mut pb = PaveBlock::new(
            rim,
            Pave::new(original, 0.0),
            Pave::new(original, std::f64::consts::TAU),
        );
        pb.extra_paves.push(Pave::new(generated, parameter + 1e-7));
        let id = arena.pave_blocks.alloc(pb);
        arena.edge_pave_blocks.insert(rim, vec![id]);
        arena.interference.ef.push(Interference::EF {
            edge: rim,
            face: fb,
            new_vertex: Some(generated),
            parameter: Some(parameter + 1e-7),
        });
        arena.build_pave_vertex_index(&topo, 1e-7).unwrap();
        let anchor = circular_cap_clip::CapAnchor {
            point,
            source_edge: rim,
            opposing_face: fb,
            parameter,
        };
        let end = circle.evaluate(std::f64::consts::PI);
        let arcs = vec![RawCurve {
            curve: EdgeCurve::Circle(circle.clone()),
            bbox: Aabb3::from_points([point, end]),
            t_range: (parameter, std::f64::consts::PI),
            p_start: old,
            p_end: end,
        }];
        Fixture {
            topo,
            arena,
            fa,
            fb,
            rim,
            original,
            generated,
            circle,
            anchor,
            arcs,
        }
    }
    fn apply(f: &mut Fixture, private: bool) -> Result<(), AlgoError> {
        let mut registry = seed_junctions(&f.topo, &f.arena).registry;
        canonicalize_cap_anchors(
            &mut f.topo,
            &mut f.arena,
            f.fa,
            f.fb,
            &mut f.arcs,
            std::slice::from_ref(&f.anchor),
            Tolerance::default(),
            &mut registry,
            private,
        )
    }
    #[test]
    fn certified_event_retargets_generated_seed_and_all_ef_alias_parameters() {
        let mut f = fixture();
        let original = f.topo.vertex(f.original).unwrap().point();
        let alias = f.topo.add_vertex(Vertex::new(
            f.topo.vertex(f.generated).unwrap().point(),
            1e-7,
        ));
        f.arena.same_domain_vertices.insert(alias, f.generated);
        f.arena.interference.ef.push(Interference::EF {
            edge: f.rim,
            face: f.fb,
            new_vertex: Some(alias),
            parameter: Some(1.0),
        });
        apply(&mut f, true).unwrap();
        assert_eq!(f.topo.vertex(f.generated).unwrap().point(), f.anchor.point);
        assert_eq!(f.topo.vertex(f.original).unwrap().point(), original);
        assert_eq!(f.arcs[0].p_start, f.anchor.point);
        for (_, pb) in f.arena.pave_blocks.iter() {
            assert_eq!(
                pb.extra_paves[0].parameter.to_bits(),
                f.anchor.parameter.to_bits()
            );
        }
        for record in &f.arena.interference.ef {
            if let Interference::EF {
                parameter: Some(parameter),
                ..
            } = record
            {
                assert_eq!(parameter.to_bits(), f.anchor.parameter.to_bits());
            }
        }
        assert_eq!(
            f.arena
                .pave_vertex_index
                .as_ref()
                .unwrap()
                .find_with_entry_radius(original),
            Some(f.original)
        );
    }
    #[test]
    fn shared_seed_retarget_refuses_without_changing_seed_inputs() {
        let mut f = fixture();
        let seeds = seed_junctions(&f.topo, &f.arena);
        let before = f.topo.vertex(f.generated).unwrap().point();
        assert!(matches!(
            apply(&mut f, false),
            Err(AlgoError::FaceSplitFailed(_))
        ));
        assert_eq!(f.topo.vertex(f.generated).unwrap().point(), before);
        assert!(seeds_match_fresh(&seeds, &f.topo, &f.arena));
    }
    #[test]
    fn original_operand_endpoint_cannot_be_retargeted() {
        let mut f = fixture();
        f.anchor.parameter = 5e-5;
        f.anchor.point = f.circle.evaluate(f.anchor.parameter);
        if let Interference::EF { new_vertex, .. } = &mut f.arena.interference.ef[0] {
            *new_vertex = Some(f.original);
        }
        let before = f.topo.vertex(f.original).unwrap().point();
        assert!(matches!(
            apply(&mut f, true),
            Err(AlgoError::FaceSplitFailed(_))
        ));
        assert_eq!(f.topo.vertex(f.original).unwrap().point(), before);
    }
    #[test]
    fn unrelated_interference_or_pave_authority_refuses_retargeting() {
        for foreign_pave in [false, true] {
            let mut f = fixture();
            if foreign_pave {
                let edge = f
                    .topo
                    .add_edge(Edge::new(f.original, f.original, EdgeCurve::Line));
                f.arena.pave_blocks.alloc(PaveBlock::new(
                    edge,
                    Pave::new(f.generated, 0.0),
                    Pave::new(f.original, 1.0),
                ));
            } else {
                f.arena.interference.ef.push(Interference::EF {
                    edge: f.rim,
                    face: f.fa,
                    new_vertex: Some(f.generated),
                    parameter: Some(f.anchor.parameter),
                });
            }
            let before = f.topo.vertex(f.generated).unwrap().point();
            assert!(matches!(
                apply(&mut f, true),
                Err(AlgoError::FaceSplitFailed(_))
            ));
            assert_eq!(f.topo.vertex(f.generated).unwrap().point(), before);
        }
    }
    #[test]
    fn distinct_isolated_events_cannot_claim_one_approximate_seed() {
        let mut f = fixture();
        let second_parameter = f.anchor.parameter + 1e-5;
        let second = circular_cap_clip::CapAnchor {
            point: f.circle.evaluate(second_parameter),
            source_edge: f.rim,
            opposing_face: f.fb,
            parameter: second_parameter,
        };
        let mut registry = seed_junctions(&f.topo, &f.arena).registry;
        assert!(matches!(
            canonicalize_cap_anchors(
                &mut f.topo,
                &mut f.arena,
                f.fa,
                f.fb,
                &mut f.arcs,
                &[f.anchor, second],
                Tolerance::default(),
                &mut registry,
                true
            ),
            Err(AlgoError::FaceSplitFailed(_))
        ));
        assert_eq!(
            f.topo.vertex(f.generated).unwrap().point(),
            f.circle.evaluate(std::f64::consts::FRAC_PI_2)
        );
    }

    #[test]
    fn certified_writer_refuses_large_tolerance_seed_while_legacy_behavior_stays() {
        for strict in [false, true] {
            let mut f = fixture();
            f.topo
                .vertex_mut(f.original)
                .unwrap()
                .set_tolerance(1e-3)
                .unwrap();
            f.arena.build_pave_vertex_index(&f.topo, 1e-7).unwrap();
            let parameter = 2.5e-6;
            let raw = RawCurve {
                curve: EdgeCurve::Circle(f.circle.clone()),
                bbox: f.arcs[0].bbox,
                t_range: (parameter, std::f64::consts::FRAC_PI_2),
                p_start: f.circle.evaluate(parameter),
                p_end: f.anchor.point,
            };
            let mut registry = DetHashMap::default();
            let result = emit_exact_arc_with_authority(
                &mut f.topo,
                &mut f.arena,
                f.fa,
                f.fb,
                &raw,
                Tolerance::default(),
                &mut registry,
                strict,
            );
            if strict {
                assert!(matches!(result, Err(AlgoError::FaceSplitFailed(_))));
            } else {
                assert!(result.is_ok());
            }
        }
    }
}

/// Quantize a point to a fine grid for the exact-arc vertex registry. The
/// step (1e-9) is far below the linear tolerance, so only crossings that are
/// numerically the same point (the same boundary-line × surface root computed
/// from the same edge) collapse to one key.
fn exact_arc_key(p: Point3) -> (i64, i64, i64) {
    let s = 1.0e9;
    #[allow(clippy::cast_possible_truncation)]
    (
        (p.x() * s).round() as i64,
        (p.y() * s).round() as i64,
        (p.z() * s).round() as i64,
    )
}

/// Emit one EXACT faceted-ramp arc as an `IntersectionCurveDS` + edge + pave
/// block. Endpoints resolve through the shared-crossing registry first so the
/// adjacent tread's arc, which ends at the same boundary-line crossing, reuses
/// the same vertex and the arcs chain into a continuous split curve.
#[cfg(test)]
fn emit_exact_arc(
    topo: &mut Topology,
    arena: &mut GfaArena,
    fa: FaceId,
    fb: FaceId,
    raw: &RawCurve,
    tol: Tolerance,
    registry: &mut DetHashMap<(i64, i64, i64), remus_topology::vertex::VertexId>,
) -> Result<(), AlgoError> {
    emit_exact_arc_with_authority(topo, arena, fa, fb, raw, tol, registry, false)
}

fn require_certified_endpoint_vertex(
    topo: &Topology,
    vertex: remus_topology::vertex::VertexId,
    point: Point3,
    tol: Tolerance,
) -> Result<(), AlgoError> {
    let distance = (topo.vertex(vertex)?.point() - point).length();
    if !distance.is_finite() || distance > tol.linear * 0.125 {
        return Err(AlgoError::FaceSplitFailed(
            "certified cap endpoint cannot reuse an imprecise vertex".into(),
        ));
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn emit_exact_arc_with_authority(
    topo: &mut Topology,
    arena: &mut GfaArena,
    fa: FaceId,
    fb: FaceId,
    raw: &RawCurve,
    tol: Tolerance,
    registry: &mut DetHashMap<(i64, i64, i64), remus_topology::vertex::VertexId>,
    strict: bool,
) -> Result<(), AlgoError> {
    // Refuse before `resolve` can allocate or register either endpoint.
    validate_section_range("phase_ff exact-arc writer", raw.t_range)?;

    let resolve = |topo: &mut Topology,
                   arena: &GfaArena,
                   registry: &mut DetHashMap<(i64, i64, i64), remus_topology::vertex::VertexId>,
                   p: Point3|
     -> Result<remus_topology::vertex::VertexId, AlgoError> {
        let key = exact_arc_key(p);
        if let Some(&vid) = registry.get(&key) {
            if strict {
                require_certified_endpoint_vertex(topo, vid, p, tol)?;
            }
            return Ok(vid);
        }
        let vid = super::helpers::find_nearby_pave_vertex(topo, arena, p, tol)
            .or_else(|| find_nearby_face_vertex(topo, fa, p, tol))
            .or_else(|| find_nearby_face_vertex(topo, fb, p, tol))
            .unwrap_or_else(|| topo.add_vertex(Vertex::new(p, tol.linear)));
        if strict {
            require_certified_endpoint_vertex(topo, vid, p, tol)?;
        }
        registry.insert(key, vid);
        Ok(vid)
    };

    let start_vid = resolve(topo, arena, registry, raw.p_start)?;
    let end_vid = resolve(topo, arena, registry, raw.p_end)?;

    let mut edge = Edge::new(start_vid, end_vid, raw.curve.clone());
    if !matches!(raw.curve, EdgeCurve::Line) {
        edge.set_trim(Some(raw.t_range));
    }
    let edge_id = topo.add_edge(edge);
    arena
        .section_edge_origins
        .insert(edge_id.index(), (fa.index(), fb.index()));

    let start_pave = Pave::new(start_vid, raw.t_range.0);
    let end_pave = Pave::new(end_vid, raw.t_range.1);
    let pb = PaveBlock::new(edge_id, start_pave, end_pave);
    let pb_id = arena.pave_blocks.alloc(pb);

    let curve_index = arena.curves.len();
    arena.curves.push(IntersectionCurveDS {
        curve: raw.curve.clone(),
        face_a: fa,
        face_b: fb,
        bbox: raw.bbox,
        pave_blocks: vec![pb_id],
        t_range: raw.t_range,
        paved: false,
    });

    arena.interference.ff.push(Interference::FF {
        f1: fa,
        f2: fb,
        curve_index,
    });

    Ok(())
}

/// A face's trimmed extent, used to test whether a 3D point lies inside the
/// face (so surface-surface intersection curves can be restricted to the
/// region inside both faces — the reference's "true boundary" restriction).
enum FaceExtent {
    Hemisphere {
        center: Point3,
        axis: Vec3,
        radius: f64,
        margin: f64,
    },
    /// Planar face: 2D outer boundary polygon in a plane frame (arc edges
    /// sampled), plus any inner-wire (hole) polygons subtracted from it.
    Plane {
        frame: crate::builder::plane_frame::PlaneFrame,
        poly: Vec<remus_math::vec::Point2>,
        holes: Vec<Vec<remus_math::vec::Point2>>,
        margin: f64,
        /// Largest chord error of the sampled outline against its true
        /// curved edges, in model units (zero for an all-straight outline).
        sagitta: f64,
    },
    /// Analytic lateral face (cylinder/cone/sphere/torus): bound by the
    /// axial `v` parameter range of the face and, for a partial-arc patch
    /// (e.g. a rounded-rect corner quarter-cylinder), the excluded angular
    /// `u` gap so a point on the off-patch side of the full revolution is
    /// rejected.
    Analytic {
        surface: FaceSurface,
        v0: f64,
        v1: f64,
        margin: f64,
        u_gap: Option<(f64, f64)>,
        /// What `[v0, v1]` proves (see [`BandProof`]). A torus band is read
        /// periodically and may straddle the wrap; only
        /// [`BandProof::WholeTube`] skips the `v` test.
        proof: BandProof,
    },
    /// NURBS face whose carrier is a plane in disguise (a coplanar control
    /// net — what `convert_to_bspline` makes of a planar face): its outer-wire
    /// and hole outlines inverted into the surface's own `(u, v)` chart and
    /// tested exactly like the planar polygon.
    ///
    /// Without this a NURBS face had only the `Analytic` v-window (u never
    /// bounded), so a section against it was clipped to the CARRIER, not the
    /// face: a plane converted to a B-spline patch with a 10 % margin met a
    /// peg cylinder in an arc that ran into the margin and never reached the
    /// face's real boundary, the splitter read it as a floating interior loop,
    /// nothing split, and the fuse returned the bar alone.
    ///
    /// Genuinely curved NURBS faces deliberately keep their previous
    /// handling: on an imported freeform body the same machinery clipped
    /// sections and paved crossings that the splitter could not consume, and
    /// the exact recognisers this variant leans on do not exist for them.
    Nurbs {
        surface: remus_math::nurbs::surface::NurbsSurface,
        /// Coarse inversion seed grid, built once for the face.
        grid: remus_math::nurbs::projection::SurfaceSeedGrid,
        poly: Vec<remus_math::vec::Point2>,
        holes: Vec<Vec<remus_math::vec::Point2>>,
        /// In `(u, v)` units.
        margin: f64,
        /// Largest chord error of the sampled outline, in model units.
        sagitta: f64,
    },
}

/// Whether this full-revolution cylinder/cone has a non-degenerate rim in
/// the other carrier's plane. The carrier intersection then rides that rim:
/// fitted-curve noise across its v bound must not choose the window end.
/// A partial-u lateral keeps its angular constraint and never qualifies.
fn full_rim_in_plane(extent: &FaceExtent, partner: &FaceExtent, tolerance: f64) -> bool {
    let (
        FaceExtent::Analytic {
            surface,
            v0,
            v1,
            u_gap: None,
            ..
        },
        FaceExtent::Plane { frame, .. },
    ) = (extent, partner)
    else {
        return false;
    };
    if !matches!(surface, FaceSurface::Cylinder(_) | FaceSurface::Cone(_)) {
        return false;
    }
    let normal = frame.u_axis().cross(frame.v_axis());
    [*v0, *v1].into_iter().any(|v| {
        let (Some(a), Some(b), Some(c)) = (
            surface.evaluate(0.0, v),
            surface.evaluate(std::f64::consts::FRAC_PI_2, v),
            surface.evaluate(std::f64::consts::PI, v),
        ) else {
            return false;
        };
        // An analytic iso-v curve is a circle. These three evaluations
        // reconstruct its centre and two radial basis vectors, so the
        // expression below bounds the plane residual over the WHOLE rim.
        let center = Point3::new(
            0.5 * a.x() + 0.5 * c.x(),
            0.5 * a.y() + 0.5 * c.y(),
            0.5 * a.z() + 0.5 * c.z(),
        );
        let (u, w) = (a - center, b - center);
        let (ru, rw) = (u.length(), w.length());
        if !(ru.is_finite() && rw.is_finite() && ru > tolerance && rw > tolerance) {
            return false;
        }
        let residual =
            (center - frame.origin()).dot(normal).abs() + u.dot(normal).hypot(w.dot(normal));
        residual.is_finite() && residual <= tolerance
    })
}

/// Seventeen samples along a curved boundary edge in traversal order — the
/// outline resolution every polygon extent uses.
///
/// Yields the samples lazily, so a caller appends them straight into its
/// outline buffer instead of allocating a temporary per edge.
fn sample_edge_16(
    curve: &EdgeCurve,
    t0: f64,
    t1: f64,
    forward: bool,
    s3: Point3,
    e3: Point3,
) -> impl Iterator<Item = Point3> + '_ {
    (0..=16).map(move |i| {
        let f = f64::from(i) / 16.0;
        let t = if forward {
            t0 + (t1 - t0) * f
        } else {
            t1 + (t0 - t1) * f
        };
        curve.evaluate_with_endpoints(t, s3, e3)
    })
}

/// Upper bound on the outline points a [`FaceExtent`] polygon samples per
/// boundary edge: one for a straight edge, seventeen for a curved one.
const OUTLINE_SAMPLES_PER_EDGE: usize = 17;

/// Largest distance between a curved edge and the chord of one of its
/// sixteen outline segments, measured at each segment's mid-parameter.
fn chord_sagitta(
    curve: &EdgeCurve,
    t0: f64,
    t1: f64,
    forward: bool,
    s3: Point3,
    e3: Point3,
) -> f64 {
    let at = |f: f64| {
        let t = if forward {
            t0 + (t1 - t0) * f
        } else {
            t1 + (t0 - t1) * f
        };
        curve.evaluate_with_endpoints(t, s3, e3)
    };
    let mut worst = 0.0_f64;
    for i in 0..16 {
        let (a, b) = (at(f64::from(i) / 16.0), at(f64::from(i + 1) / 16.0));
        let m = at((f64::from(i) + 0.5) / 16.0);
        let chord = b - a;
        let len_sq = chord.length_squared();
        let foot = if len_sq > 0.0 {
            a + chord * ((m - a).dot(chord) / len_sq).clamp(0.0, 1.0)
        } else {
            a
        };
        worst = worst.max((m - foot).length());
    }
    worst
}

/// Length of one `(u, v)` unit in model space at `(u, v)`: the smaller of
/// the two partial-derivative magnitudes, so a model-space band converted
/// through it covers every direction (conservative). A degenerate row reads
/// as unit scale rather than infinity.
fn nurbs_uv_scale(surface: &remus_math::nurbs::surface::NurbsSurface, u: f64, v: f64) -> f64 {
    let d = surface.derivatives(u, v, 1);
    let scale = d[1][0].length().min(d[0][1].length());
    if scale.is_finite() && scale > 1e-12 {
        scale
    } else {
        1.0
    }
}

/// Invert `p` onto a NURBS extent's chart. `None` when Newton fails.
fn nurbs_extent_uv(
    surface: &remus_math::nurbs::surface::NurbsSurface,
    grid: &remus_math::nurbs::projection::SurfaceSeedGrid,
    p: Point3,
) -> Option<remus_math::vec::Point2> {
    remus_math::nurbs::projection::project_point_to_surface_with_grid(surface, p, 1e-7, grid)
        .ok()
        .map(|proj| remus_math::vec::Point2::new(proj.u, proj.v))
}

/// Recognize a convex sphere patch bounded by oriented minor great-circle
/// arcs. Each boundary plane supplies one exact inward half-space.
fn convex_spherical_patch_normals(
    topo: &Topology,
    fid: FaceId,
    sphere: &remus_math::surfaces::SphericalSurface,
    tol: Tolerance,
) -> Result<Option<Vec<Vec3>>, AlgoError> {
    let face = topo.face(fid)?;
    if !face.inner_wires().is_empty() {
        return Ok(None);
    }
    let edges = topo.wire(face.outer_wire())?.edges();
    if edges.len() < 3 {
        return Ok(None);
    }
    let mut normals = Vec::with_capacity(edges.len());
    let mut arcs = Vec::with_capacity(edges.len());
    for oe in edges {
        let edge = topo.edge(oe.edge())?;
        let EdgeCurve::Circle(circle) = edge.curve() else {
            return Ok(None);
        };
        if (circle.center() - sphere.center()).length() > tol.linear
            || (circle.radius() - sphere.radius()).abs() > tol.linear
        {
            return Ok(None);
        }
        let (a, b) =
            super::helpers::authoritative_edge_domain(edge, oe.edge(), "convex spherical patch")?;
        let span = b - a;
        if span.abs() >= std::f64::consts::PI || span.abs() <= tol.angular {
            return Ok(None);
        }
        let sign = if oe.is_forward() {
            span.signum()
        } else {
            -span.signum()
        };
        normals.push(circle.normal() * sign);
        arcs.push((circle, a.min(b), a.max(b)));
    }
    // Check the analytic minimum of each arc against every half-space;
    // endpoint-only or fixed sampling can miss an excursion between samples.
    for normal in &normals {
        for &(circle, lo, hi) in &arcs {
            let signed = |t| (circle.evaluate(t) - sphere.center()).dot(*normal);
            let minimum_angle = circle
                .v_axis()
                .dot(*normal)
                .atan2(circle.u_axis().dot(*normal))
                + std::f64::consts::PI;
            let t = lo + (minimum_angle - lo).rem_euclid(std::f64::consts::TAU);
            if signed(lo).min(signed(hi)) < -tol.linear || (t <= hi && signed(t) < -tol.linear) {
                return Ok(None);
            }
        }
    }
    Ok(Some(normals))
}

/// The [`FaceExtent`]s of one FF pass, each built on its face's first use.
///
/// An extent reads only the face's boundary (wires, edges, vertices), its
/// surface and `v_range`, and FF only ever adds vertices and edges, so a
/// face's extent is the same for every pair it takes part in. Building it
/// once per face instead of once per pair is what keeps a face carrying many
/// loops (a drilled plate's top) from paying for all of them on every pair.
#[derive(Default)]
struct FaceExtents {
    built: DetHashMap<FaceId, Option<FaceExtent>>,
}

impl FaceExtents {
    /// Build `face_id`'s extent unless this pass already has.
    fn ensure(
        &mut self,
        topo: &Topology,
        face_id: FaceId,
        surface: &FaceSurface,
        band: &FaceBand,
        tol: Tolerance,
    ) -> Result<(), AlgoError> {
        if let std::collections::hash_map::Entry::Vacant(slot) = self.built.entry(face_id) {
            crate::perf::bump_face_extent_build();
            slot.insert(FaceExtent::from_band(topo, face_id, surface, band, tol)?);
        }
        Ok(())
    }

    /// The extent [`Self::ensure`] built, `None` when the face has none.
    fn get(&self, face_id: FaceId) -> Option<&FaceExtent> {
        self.built.get(&face_id).and_then(Option::as_ref)
    }
}

impl FaceExtent {
    /// [`Self::from_band`] for a face known only by its marcher `v` range,
    /// as [`face_v_range`] returns it. A torus face's provenance and lifted
    /// extent band are re-derived from the face; a range that is not the
    /// face's own is a bound, never a proof.
    #[cfg(test)]
    fn new(
        topo: &Topology,
        face_id: FaceId,
        surface: &FaceSurface,
        v_range: Option<(f64, f64)>,
        tol: Tolerance,
    ) -> Result<Option<Self>, AlgoError> {
        let band = match surface {
            FaceSurface::Torus(_) => {
                let own = face_v_band(topo, face_id, surface, tol)?;
                if own.range == v_range {
                    own
                } else {
                    FaceBand::bounded(v_range)
                }
            }
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_) => FaceBand::bounded(v_range),
        };
        Self::from_band(topo, face_id, surface, &band, tol)
    }

    fn from_band(
        topo: &Topology,
        face_id: FaceId,
        surface: &FaceSurface,
        band: &FaceBand,
        tol: Tolerance,
    ) -> Result<Option<Self>, AlgoError> {
        if let FaceSurface::Sphere(sphere) = surface {
            let face = topo.face(face_id)?;
            if face.inner_wires().is_empty()
                && let Some(axis) = sphere_region_axis(topo, face_id, sphere.center(), tol)?
            {
                let mut equatorial = true;
                for oe in topo.wire(face.outer_wire())?.edges() {
                    let edge = topo.edge(oe.edge())?;
                    let start = topo.vertex(edge.start())?.point();
                    let end = topo.vertex(edge.end())?.point();
                    let domain = super::helpers::authoritative_edge_domain(
                        edge,
                        oe.edge(),
                        "hemisphere extent",
                    )?;
                    for i in 0..=8 {
                        let t = domain.0 + (domain.1 - domain.0) * f64::from(i) / 8.0;
                        let p = edge.curve().evaluate_with_endpoints(t, start, end);
                        equatorial &= (p - sphere.center()).dot(axis).abs() <= tol.linear;
                    }
                }
                if equatorial {
                    return Ok(Some(Self::Hemisphere {
                        center: sphere.center(),
                        axis,
                        radius: sphere.radius(),
                        margin: tol.linear,
                    }));
                }
            }
        }
        // Only a PLANAR NURBS carrier gets the chart-polygon extent. Its
        // bilinear chart is affine, so the polygon test there is exact; a
        // genuinely curved sheet keeps its previous handling (see the
        // variant's documentation for why the scope stops here).
        if let FaceSurface::Nurbs(nurbs) = surface
            && super::helpers::planar_nurbs_as_plane(surface, tol).is_some()
            && let Some(extent) = Self::nurbs_polygon(topo, face_id, nurbs, tol)?
        {
            return Ok(Some(extent));
        }
        if let FaceSurface::Plane { normal, .. } = surface {
            let face = topo.face(face_id)?;
            let outer = topo.wire(face.outer_wire())?;
            let Some(first) = outer.edges().first() else {
                return Ok(None);
            };
            let origin = topo.vertex(topo.edge(first.edge())?.start())?.point();
            let frame =
                crate::builder::plane_frame::PlaneFrame::from_normal_and_point(*normal, origin);
            // Project a wire's boundary into the plane frame, sampling each arc
            // edge (endpoints included) so curved corners aren't chord-cut.
            let mut sagitta = 0.0_f64;
            let mut wire_poly = |wid| -> Result<Vec<remus_math::vec::Point2>, AlgoError> {
                let wire = topo.wire(wid)?;
                let mut poly = Vec::with_capacity(wire.edges().len() * OUTLINE_SAMPLES_PER_EDGE);
                for oe in wire.edges() {
                    let edge = topo.edge(oe.edge())?;
                    let s3 = topo.vertex(edge.start())?.point();
                    let e3 = topo.vertex(edge.end())?.point();
                    match edge.curve() {
                        EdgeCurve::Line => {
                            poly.push(frame.project(if oe.is_forward() { s3 } else { e3 }));
                        }
                        curve => {
                            let (t0, t1) = super::helpers::authoritative_edge_domain(
                                edge,
                                oe.edge(),
                                "face-extent boundary sampling",
                            )?;
                            let samples = sample_edge_16(curve, t0, t1, oe.is_forward(), s3, e3);
                            poly.extend(samples.map(|p| frame.project(p)));
                            sagitta =
                                sagitta.max(chord_sagitta(curve, t0, t1, oe.is_forward(), s3, e3));
                        }
                    }
                }
                Ok(poly)
            };
            let poly = wire_poly(face.outer_wire())?;
            if poly.len() < 3 {
                return Ok(None);
            }
            let mut holes = Vec::with_capacity(face.inner_wires().len());
            for &inner_wire in face.inner_wires() {
                let hole = wire_poly(inner_wire)?;
                if hole.len() >= 3 {
                    holes.push(hole);
                }
            }
            // Margin keeps boundary-coincident points (the shared cap) inside;
            // scaled to the SMALLER in-plane extent so a thin band (a scoop
            // staircase tread is full-width but ~0.1 mm tall) keeps a tight
            // margin instead of one scaled to the wide diagonal — a diagonal
            // margin lets a section overshoot the thin band onto the cylinder
            // seam, so the per-tread arcs never stop at the tread boundary.
            let bb = remus_math::aabb::Aabb3::from_points(
                poly.iter()
                    .map(|p| remus_math::vec::Point3::new(p.x(), p.y(), 0.0)),
            );
            let extent = bb.max - bb.min;
            let smaller = extent.x().abs().min(extent.y().abs());
            Ok(Some(Self::Plane {
                frame,
                poly,
                holes,
                margin: (smaller * 0.01).max(tol.linear),
                sagitta,
            }))
        } else {
            // A whole, untrimmed torus has no marcher `v` range (its boundary
            // is the degenerate fundamental-polygon seam), yet it IS a real
            // extent: the full tube v ∈ [0, 2π], full revolution u (no gap);
            // its band carries that extent (see `face_v_band`). Treating it as
            // full extent lets `restrict_curves_to_faces` run the in-both clip,
            // so a plane×torus oval is trimmed to the partner box face's region
            // instead of bailing unclipped. Mirrors the whole-torus AABB gate
            // (`face_boundary_all_degenerate` → `t.aabb()`).
            let Some((v0, v1)) = band.extent else {
                return Ok(None);
            };
            let margin = (v1 - v0).abs() * 0.01 + tol.linear;
            // For a partial-arc lateral face (rounded-rect corner = a 90°
            // quarter-cylinder), record the angular gap the face does NOT
            // cover so `contains` rejects a point that projects onto the
            // off-patch side of the full revolution. Without this, a
            // near-tangent section curve "inside" the v-band but on the far
            // half of the cylinder is wrongly kept, wrapping the trimmed arc
            // onto the wrong side of the wedge.
            let u_gap = face_circumferential_u_gap(topo, face_id, surface)?;
            Ok(Some(Self::Analytic {
                surface: surface.clone(),
                v0,
                v1,
                margin,
                u_gap,
                proof: band.proof,
            }))
        }
    }

    /// The [`Self::Nurbs`] extent of an open-in-both-directions NURBS face.
    ///
    /// Mirrors the planar construction: Line edges contribute their start
    /// vertex, every other edge is sampled, and each point is inverted onto
    /// the surface. Declines (`None`, so the caller keeps its previous
    /// behaviour) when any inversion fails or the outline degenerates.
    fn nurbs_polygon(
        topo: &Topology,
        face_id: FaceId,
        nurbs: &remus_math::nurbs::surface::NurbsSurface,
        tol: Tolerance,
    ) -> Result<Option<Self>, AlgoError> {
        let grid = remus_math::nurbs::projection::SurfaceSeedGrid::for_surface(nurbs);
        let face = topo.face(face_id)?;
        let mut sagitta = 0.0_f64;
        let mut wire_poly = |wid| -> Result<Option<Vec<remus_math::vec::Point2>>, AlgoError> {
            let wire = topo.wire(wid)?;
            let mut poly = Vec::with_capacity(wire.edges().len() * OUTLINE_SAMPLES_PER_EDGE);
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge())?;
                let s3 = topo.vertex(edge.start())?.point();
                let e3 = topo.vertex(edge.end())?.point();
                let mut samples = Vec::new();
                match edge.curve() {
                    EdgeCurve::Line => samples.push(if oe.is_forward() { s3 } else { e3 }),
                    curve => {
                        let (t0, t1) = super::helpers::authoritative_edge_domain(
                            edge,
                            oe.edge(),
                            "face-extent boundary sampling",
                        )?;
                        samples = sample_edge_16(curve, t0, t1, oe.is_forward(), s3, e3).collect();
                        sagitta =
                            sagitta.max(chord_sagitta(curve, t0, t1, oe.is_forward(), s3, e3));
                    }
                }
                for p in samples {
                    let Some(uv) = nurbs_extent_uv(nurbs, &grid, p) else {
                        return Ok(None);
                    };
                    poly.push(uv);
                }
            }
            Ok(Some(poly))
        };
        let Some(poly) = wire_poly(face.outer_wire())? else {
            return Ok(None);
        };
        if poly.len() < 3 {
            return Ok(None);
        }
        let mut holes = Vec::with_capacity(face.inner_wires().len());
        for &inner_wire in face.inner_wires() {
            let Some(hole) = wire_poly(inner_wire)? else {
                return Ok(None);
            };
            if hole.len() >= 3 {
                holes.push(hole);
            }
        }
        // Same margin rule as the planar polygon: 1 % of the SMALLER extent,
        // here in chart units.
        let (mut min_u, mut max_u) = (f64::INFINITY, f64::NEG_INFINITY);
        let (mut min_v, mut max_v) = (f64::INFINITY, f64::NEG_INFINITY);
        for p in &poly {
            min_u = min_u.min(p.x());
            max_u = max_u.max(p.x());
            min_v = min_v.min(p.y());
            max_v = max_v.max(p.y());
        }
        let smaller = (max_u - min_u).abs().min((max_v - min_v).abs());
        if !smaller.is_finite() || smaller <= 0.0 {
            return Ok(None);
        }
        Ok(Some(Self::Nurbs {
            surface: nurbs.clone(),
            grid,
            poly,
            holes,
            margin: (smaller * 0.01).max(tol.linear),
            sagitta,
        }))
    }

    /// Largest chord error of a polygon extent's sampled outline against its
    /// true curved edges; zero for extents that carry no sampled outline.
    const fn outline_sagitta(&self) -> f64 {
        match self {
            Self::Plane { sagitta, .. } | Self::Nurbs { sagitta, .. } => *sagitta,
            Self::Analytic { .. } | Self::Hemisphere { .. } => 0.0,
        }
    }

    /// Smallest in-face dimension, used to scale the graze-refinement sample
    /// density in `restrict_curves_to_faces`. Plane: the boundary polygon
    /// bbox's smaller side. Analytic: the `v` span (axial length for
    /// cylinders/cones — a coarse but sufficient proxy; the result only
    /// scales a clamped sample count).
    fn min_dimension(&self) -> f64 {
        match self {
            Self::Plane { poly, .. } => {
                let (mut min_x, mut max_x) = (f64::INFINITY, f64::NEG_INFINITY);
                let (mut min_y, mut max_y) = (f64::INFINITY, f64::NEG_INFINITY);
                for p in poly {
                    min_x = min_x.min(p.x());
                    max_x = max_x.max(p.x());
                    min_y = min_y.min(p.y());
                    max_y = max_y.max(p.y());
                }
                (max_x - min_x).min(max_y - min_y).abs()
            }
            Self::Analytic {
                surface,
                v0,
                v1,
                u_gap,
                ..
            } => {
                // A partial-arc patch (a gear tooth's tip land) can be far
                // narrower around the axis than along it.
                let covered = u_gap.map(|(g0, g1)| {
                    std::f64::consts::TAU - (g1 - g0).rem_euclid(std::f64::consts::TAU)
                });
                // `u_gap` is recorded for cylinders, cones and tori. A torus
                // window (a disc's hull, a band between meridian loops) is
                // narrowest on the tube's inner equator, `R − r` from the
                // axis: sampled any coarser, a section crossing a narrow
                // band can fall between the samples and be dropped.
                let width = match (surface, covered) {
                    (FaceSurface::Cylinder(c), Some(covered)) => c.radius() * covered,
                    (FaceSurface::Cone(c), Some(covered)) => {
                        c.radius_at(*v0).abs().min(c.radius_at(*v1).abs()) * covered
                    }
                    (FaceSurface::Torus(t), Some(covered)) => {
                        (t.major_radius() - t.minor_radius()).max(0.0) * covered
                    }
                    (
                        FaceSurface::Plane { .. }
                        | FaceSurface::Nurbs(_)
                        | FaceSurface::Cylinder(_)
                        | FaceSurface::Cone(_)
                        | FaceSurface::Sphere(_)
                        | FaceSurface::Torus(_),
                        _,
                    ) => f64::INFINITY,
                };
                (v1 - v0).abs().min(width)
            }
            Self::Hemisphere { radius, .. } => *radius,
            Self::Nurbs { surface, poly, .. } => {
                let (mut min_u, mut max_u) = (f64::INFINITY, f64::NEG_INFINITY);
                let (mut min_v, mut max_v) = (f64::INFINITY, f64::NEG_INFINITY);
                for p in poly {
                    min_u = min_u.min(p.x());
                    max_u = max_u.max(p.x());
                    min_v = min_v.min(p.y());
                    max_v = max_v.max(p.y());
                }
                // Chart units to model units at the outline's centre.
                let scale = nurbs_uv_scale(
                    surface,
                    f64::midpoint(min_u, max_u),
                    f64::midpoint(min_v, max_v),
                );
                (max_u - min_u).min(max_v - min_v).abs() * scale
            }
        }
    }

    /// Whether a whole curve lies in the stretch round its axis that a
    /// cylinder or cone wall does not cover, proven by the planes through the
    /// axis at the ends of that stretch and, for a wall of less than half a
    /// turn, the one that faces its middle. A spline is read by its control
    /// points and a conic by its extremes, so nothing of it is sampled. A
    /// straight section is read by its `ends`: one that starts at the apex
    /// meets the planes there and keeps to the side its other end lies on, so
    /// it shares the apex with the wall and nothing else. The stretch comes
    /// from samples along the edges of the wall, `face`, which have to be
    /// proven to leave it free ([`edges_leave_gap_free`]). A curve within a
    /// thousandth of a radian of a plane is not counted as past it.
    fn clear_round_the_axis(
        &self,
        topo: &Topology,
        face: FaceId,
        (curve, ends): (&EdgeCurve, [Point3; 2]),
        tol: Tolerance,
    ) -> bool {
        use std::f64::consts::{FRAC_PI_2, PI, TAU};

        let Self::Analytic {
            surface,
            u_gap: Some((from, to)),
            ..
        } = self
        else {
            return false;
        };
        if !edges_leave_gap_free(topo, face, surface, (*from, *to)) {
            return false;
        }
        let (origin, x, y) = match surface {
            FaceSurface::Cylinder(c) => (c.origin(), c.x_axis(), c.y_axis()),
            FaceSurface::Cone(c) => (c.apex(), c.x_axis(), c.y_axis()),
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => return false,
        };
        // How far the curve lies past the half plane at `angle`, at the least
        // and at the most, in the sense of growing angles.
        let past = |angle: f64| -> Option<(f64, f64)> {
            let across = y * angle.cos() - x * angle.sin();
            let mut ends = ends;
            if matches!(curve, EdgeCurve::Line) {
                match ends.map(|p| crate::classifier::is_cone_apex(surface, p)) {
                    [false, false] => {}
                    [true, false] => ends[0] = ends[1],
                    [false, true] => ends[1] = ends[0],
                    [true, true] => return None,
                }
            }
            curve_reach(curve, ends, origin, across)
        };
        // Where the wall faces, a quarter turn back: `past` it is how far a
        // point lies on the wall's side of the axis.
        let bare = (to - from).rem_euclid(TAU);
        let facing = f64::midpoint(TAU, -bare) + to - FRAC_PI_2;
        let (Some(first), Some(last), Some(ahead), Some(aside)) = (
            past(*from),
            past(*to),
            past(facing),
            past(facing + FRAC_PI_2),
        ) else {
            return false;
        };
        let farthest = |(low, high): (f64, f64)| low.abs().max(high.abs());
        let clear = 1e-3_f64.mul_add(farthest(ahead).hypot(farthest(aside)), tol.linear);
        let (after_first, before_last) = (first.0 > clear, last.1 < -clear);
        // Less than half a turn is what the first two half spaces share, more
        // is all but what the other two share.
        if bare < PI {
            after_first && before_last
        } else {
            after_first || before_last || ahead.1 < -clear
        }
    }

    /// Whether a whole curve lies past the ends of a cylinder or cone wall
    /// along its axis, by a thousandth of the wall's height and the tolerances
    /// its edges state. A wall is highest and lowest on its edges, or at a
    /// cone's apex, so their extremes bound it as the curve's own do the
    /// curve ([`curve_reach`]): no sample is taken of either.
    fn clear_along_the_axis(
        &self,
        topo: &Topology,
        face: FaceId,
        (curve, ends): (&EdgeCurve, [Point3; 2]),
        tol: Tolerance,
    ) -> bool {
        let Self::Analytic { surface, .. } = self else {
            return false;
        };
        // Heights are measured from the cone's apex, so it is at none. The
        // wall and the section on it widen by `flare` for each unit of them.
        let (origin, axis, radius, flare, mut wall) = match surface {
            FaceSurface::Cylinder(c) => {
                let empty = (f64::INFINITY, f64::NEG_INFINITY);
                (c.origin(), c.axis(), c.radius(), 0.0, empty)
            }
            FaceSurface::Cone(c) => {
                let flare = c.half_angle().tan().recip();
                (c.apex(), c.axis(), 0.0, flare, (0.0, 0.0))
            }
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => return false,
        };
        let Ok(data) = topo.face(face) else {
            return false;
        };
        let mut stated = tol.linear;
        for &wire in std::iter::once(&data.outer_wire()).chain(data.inner_wires()) {
            let Ok(wire) = topo.wire(wire) else {
                return false;
            };
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge()).ok();
                let read = edge.and_then(|edge| {
                    let start = topo.vertex(edge.start()).ok()?;
                    let end = topo.vertex(edge.end()).ok()?;
                    let loosest = start.tolerance().max(end.tolerance());
                    let loosest = loosest.max(edge.tolerance().unwrap_or(0.0));
                    let ends = [start.point(), end.point()];
                    Some((curve_reach(edge.curve(), ends, origin, axis)?, loosest))
                });
                let Some(((low, high), loosest)) = read else {
                    return false;
                };
                wall = (wall.0.min(low), wall.1.max(high));
                stated = stated.max(loosest);
            }
        }
        let Some(section) = curve_reach(curve, ends, origin, axis) else {
            return false;
        };
        let far = [wall.0, wall.1, section.0, section.1];
        let far = far.into_iter().fold(0.0, |far: f64, h| far.max(h.abs()));
        let out = (origin - Point3::new(0.0, 0.0, 0.0)).length();
        let far = far.mul_add(1.0 + flare, radius + out);
        let clear = 1e-3_f64.mul_add(wall.1 - wall.0, stated) + 64.0 * f64::EPSILON * far;
        section.0 > wall.1 + clear || section.1 < wall.0 - clear
    }

    /// Like `contains`, but requires the point to sit INSIDE the true face
    /// window by at least `depth` (no boundary margin credit). Distinguishes a
    /// section that genuinely crosses the window interior from one that only
    /// rides the margin band along a boundary (a tangency graze).
    ///
    /// Fails closed: a point this extent cannot place (see
    /// [`Self::strict_membership`]) is not certified inside. Production
    /// readers go through [`Self::strict_or_deferred`], which keeps an
    /// unplaceable point apart instead.
    #[cfg(test)]
    fn contains_strict(&self, p: Point3, depth: f64) -> bool {
        self.strict_membership(p, depth) == Strict::Inside
    }

    /// The strict test as section windows and the corner rescue read it: a
    /// point this extent cannot place ([`Strict::Unknown`]) falls back to
    /// the extent's own lenient [`Self::contains`] rather than being
    /// certified inside or rejected. Such an extent then neither widens a
    /// window past its lenient run nor cuts one short: the partner's
    /// certified window bounds it.
    fn strict_or_deferred(&self, p: Point3, depth: f64) -> bool {
        match self.strict_membership(p, depth) {
            Strict::Inside => true,
            Strict::Outside => false,
            Strict::Unknown => self.contains(p),
        }
    }

    /// [`Self::contains_strict`], with the case it cannot decide kept apart:
    /// a point of an [`BandProof::Uncertain`] torus face that no `u` window
    /// excludes. Nothing places it inside or outside the face, so it is
    /// [`Strict::Unknown`]: never an inside certificate, never a rejection.
    fn strict_membership(&self, p: Point3, depth: f64) -> Strict {
        let decided = |inside: bool| {
            if inside {
                Strict::Inside
            } else {
                Strict::Outside
            }
        };
        match self {
            Self::Hemisphere { center, axis, .. } => decided((p - *center).dot(*axis) > depth),
            Self::Plane {
                frame, poly, holes, ..
            } => {
                let uv = frame.project(p);
                decided(
                    crate::builder::classify_2d::point_in_polygon_2d(uv, poly)
                        && point_to_polygon_dist(uv, poly) > depth
                        && !holes.iter().any(|h| {
                            crate::builder::classify_2d::point_in_polygon_2d(uv, h)
                                || point_to_polygon_dist(uv, h) <= depth
                        }),
                )
            }
            Self::Analytic {
                surface,
                v0,
                v1,
                u_gap,
                proof,
                ..
            } => {
                // Unlike `contains` (conservative keep on projection failure),
                // the STRICT gate fails closed: an unprojectable point cannot
                // certify a genuine interior crossing.
                let Some((u, v)) = surface.project_point(p) else {
                    return Strict::Outside;
                };
                if u_gap.is_some_and(|gap| crate::classifier::u_in_gap(u, gap)) {
                    return Strict::Outside;
                }
                if !matches!(surface, FaceSurface::Torus(_)) {
                    return decided(v >= *v0 + depth && v <= *v1 - depth);
                }
                match proof {
                    // A PROVED whole tube has no `v` boundary to keep clear
                    // of: its `[0, 2π]` ends are one parallel, and a depth
                    // margin there stopped section windows short of the rim
                    // they cross wherever that parallel ran (#1242, a
                    // Remus-native swept tube).
                    BandProof::WholeTube => Strict::Inside,
                    // A bound (a certified lifted hull, possibly straddling
                    // the wrap) keeps its depth margin, read periodically.
                    BandProof::Bounded | BandProof::Rims => {
                        decided(torus_v_in_band(v, (*v0 + depth, *v1 - depth)))
                    }
                    BandProof::Uncertain => Strict::Unknown,
                }
            }
            Self::Nurbs {
                surface,
                grid,
                poly,
                holes,
                ..
            } => decided(nurbs_extent_uv(surface, grid, p).is_some_and(|uv| {
                // Fails closed like the analytic strict gate.
                let depth = depth / nurbs_uv_scale(surface, uv.x(), uv.y());
                crate::builder::classify_2d::point_in_polygon_2d(uv, poly)
                    && point_to_polygon_dist(uv, poly) > depth
                    && !holes.iter().any(|h| {
                        crate::builder::classify_2d::point_in_polygon_2d(uv, h)
                            || point_to_polygon_dist(uv, h) <= depth
                    })
            })),
        }
    }

    /// Whether `p` projects past either end of a cylinder or cone extent's
    /// `v` band by more than `band`, with no margin credited. Only a caller
    /// that has proved the band is the face's exact `v` range (see
    /// [`revolved_rims::bounded_by_parallels_and_rulings`]) may read this as
    /// off the face; any other extent answers `false`.
    fn past_v_band(&self, p: Point3, band: f64) -> bool {
        let Self::Analytic {
            surface: surface @ (FaceSurface::Cylinder(_) | FaceSurface::Cone(_)),
            v0,
            v1,
            ..
        } = self
        else {
            return false;
        };
        surface
            .project_point(p)
            .is_some_and(|(_, v)| v < *v0 - band || v > *v1 + band)
    }

    /// Plane extents: is `p` inside the boundary polygon, or ON a boundary
    /// (outer or hole rim) within `band`? Unlike [`Self::contains`], NO
    /// margin credit is given to points genuinely outside — that band is
    /// exactly where a tangency graze rides. Analytic extents always pass
    /// (their v-boundaries are legitimately ridden by cap-rim sections).
    fn contains_or_on_boundary(&self, p: Point3, band: f64) -> bool {
        match self {
            Self::Hemisphere { .. } => true,
            Self::Plane {
                frame, poly, holes, ..
            } => {
                let uv = frame.project(p);
                let on_any_boundary = point_to_polygon_dist(uv, poly) <= band
                    || holes.iter().any(|h| point_to_polygon_dist(uv, h) <= band);
                let inside = crate::builder::classify_2d::point_in_polygon_2d(uv, poly)
                    && !holes
                        .iter()
                        .any(|h| crate::builder::classify_2d::point_in_polygon_2d(uv, h));
                inside || on_any_boundary
            }
            Self::Analytic { .. } => true,
            Self::Nurbs {
                surface,
                grid,
                poly,
                holes,
                ..
            } => nurbs_extent_uv(surface, grid, p).is_none_or(|uv| {
                let band = band / nurbs_uv_scale(surface, uv.x(), uv.y());
                let on_any_boundary = point_to_polygon_dist(uv, poly) <= band
                    || holes.iter().any(|h| point_to_polygon_dist(uv, h) <= band);
                let inside = crate::builder::classify_2d::point_in_polygon_2d(uv, poly)
                    && !holes
                        .iter()
                        .any(|h| crate::builder::classify_2d::point_in_polygon_2d(uv, h));
                inside || on_any_boundary
            }),
        }
    }

    fn contains(&self, p: Point3) -> bool {
        match self {
            Self::Hemisphere {
                center,
                axis,
                margin,
                ..
            } => (p - *center).dot(*axis) >= -*margin,
            Self::Plane {
                frame,
                poly,
                holes,
                margin,
                ..
            } => {
                let uv = frame.project(p);
                let in_outer = crate::builder::classify_2d::point_in_polygon_2d(uv, poly)
                    || point_to_polygon_dist(uv, poly) <= *margin;
                if !in_outer {
                    return false;
                }
                // A point strictly inside a hole (beyond the boundary margin)
                // is not on the trimmed face.
                !holes.iter().any(|h| {
                    crate::builder::classify_2d::point_in_polygon_2d(uv, h)
                        && point_to_polygon_dist(uv, h) > *margin
                })
            }
            Self::Analytic {
                surface,
                v0,
                v1,
                margin,
                u_gap,
                ..
            } => surface.project_point(p).is_none_or(|(u, v)| {
                // A whole-tube or uncertain torus band is `(0, 2π)`, which
                // admits every `v` here: a superset either way.
                let in_v = if matches!(surface, FaceSurface::Torus(_)) {
                    torus_v_in_band(v, (*v0 - *margin, *v1 + *margin))
                } else {
                    v >= *v0 - *margin && v <= *v1 + *margin
                };
                let in_u = u_gap.is_none_or(|gap| !crate::classifier::u_in_gap(u, gap));
                in_v && in_u
            }),
            Self::Nurbs {
                surface,
                grid,
                poly,
                holes,
                margin,
                ..
            } => nurbs_extent_uv(surface, grid, p).is_none_or(|uv| {
                // Conservative keep on inversion failure, as for `Analytic`.
                let in_outer = crate::builder::classify_2d::point_in_polygon_2d(uv, poly)
                    || point_to_polygon_dist(uv, poly) <= *margin;
                in_outer
                    && !holes.iter().any(|h| {
                        crate::builder::classify_2d::point_in_polygon_2d(uv, h)
                            && point_to_polygon_dist(uv, h) > *margin
                    })
            }),
        }
    }
}

/// A [`FaceExtent`]'s strict-interior verdict on a point.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Strict {
    /// Inside the true face window by at least the requested depth.
    Inside,
    /// Not certified inside (outside, within the depth of the boundary, or
    /// unprojectable).
    Outside,
    /// The extent cannot place the point: an uncertified torus face's `v`
    /// extent is unknown.
    Unknown,
}

/// Whether the torus minor angle `v` (as `project_point` returns it, in
/// `[0, 2π)`) lies in the band `[lo, hi]`, read periodically. A band ending
/// on `2π` holds the points of its rim that project to just above `0` (and
/// a band starting at `0` those just below `2π`); a plain comparison
/// dropped them, and only a band misread as `(0, 5.89)` for a
/// `[3π/2, 2π]` fillet patch had hidden that.
fn torus_v_in_band(v: f64, (lo, hi): (f64, f64)) -> bool {
    let span = hi - lo;
    if span >= std::f64::consts::TAU {
        return true;
    }
    span >= 0.0 && (v - lo).rem_euclid(std::f64::consts::TAU) <= span
}

/// The least and greatest distance from `origin` a whole curve reaches along
/// `toward`: a conic's extremes, a spline's control points, a straight one's
/// `ends`. `None` for a spline whose weights are not all positive and for an
/// open conic, whose reach depends on a trim.
fn curve_reach(
    curve: &EdgeCurve,
    ends: [Point3; 2],
    origin: Point3,
    toward: Vec3,
) -> Option<(f64, f64)> {
    let conic = |center: Point3, major: Vec3, minor: Vec3| {
        let middle = (center - origin).dot(toward);
        let reach = major.dot(toward).hypot(minor.dot(toward));
        (middle - reach, middle + reach)
    };
    let hull = |points: &[Point3]| {
        let empty = (f64::INFINITY, f64::NEG_INFINITY);
        let heights = points.iter().map(|&p| (p - origin).dot(toward));
        heights.fold(empty, |(low, high), h| (low.min(h), high.max(h)))
    };
    match curve {
        EdgeCurve::Circle(c) => Some(conic(
            c.center(),
            c.u_axis() * c.radius(),
            c.v_axis() * c.radius(),
        )),
        EdgeCurve::Ellipse(e) => Some(conic(
            e.center(),
            e.u_axis() * e.semi_major(),
            e.v_axis() * e.semi_minor(),
        )),
        EdgeCurve::NurbsCurve(n) if n.weights().iter().all(|&w| w > 0.0) => {
            Some(hull(n.control_points()))
        }
        EdgeCurve::Line => Some(hull(&ends)),
        EdgeCurve::NurbsCurve(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => None,
    }
}

/// Whether the outer edges of a cylinder or cone wall are proven to stay out
/// of `gap`, the stretch round its axis that samples along them found free.
///
/// The samples miss nothing of a ruling or a circle, unless the coordinates
/// round them noticeably round the axis. A spline can run round half a turn
/// between two of them, so it is read by the control points of what its trim
/// keeps: each span lies between the angles of its own, where those face one
/// side of the axis. An edge may reach half a thousandth of a radian into the
/// gap, half of what [`FaceExtent::clear_round_the_axis`] keeps a section
/// clear of its ends.
fn edges_leave_gap_free(
    topo: &Topology,
    face: FaceId,
    surface: &FaceSurface,
    gap: (f64, f64),
) -> bool {
    use std::f64::consts::{PI, TAU};
    const REACH: f64 = 5e-4;

    let (origin, axis) = match surface {
        FaceSurface::Cylinder(c) => (c.origin(), c.axis()),
        FaceSurface::Cone(c) => (c.apex(), c.axis()),
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => return false,
    };
    let zero = Point3::new(0.0, 0.0, 0.0);
    // The angle of a point known to within `off`, unless that and its
    // rounding could turn it noticeably.
    let angle = |p: Point3, off: f64| {
        let arm = p - origin;
        let from_axis = (arm - axis * arm.dot(axis)).length();
        let rounding = 8.0 * f64::EPSILON * ((p - zero).length() + (origin - zero).length()) + off;
        (rounding < 1e-5 * from_axis).then(|| surface.project_point(p).map(|(u, _)| u))?
    };
    let free = (gap.1 - gap.0).rem_euclid(TAU);
    let stays_out = |poles: &[Point3], off: f64| {
        let Some(first) = poles.first().and_then(|&p| angle(p, off)) else {
            return false;
        };
        let (mut low, mut high) = (0.0_f64, 0.0_f64);
        for &pole in poles {
            let Some(u) = angle(pole, off) else {
                return false;
            };
            let turn = (u - first + PI).rem_euclid(TAU) - PI;
            (low, high) = (low.min(turn), high.max(turn));
        }
        let start = (first + low - gap.0).rem_euclid(TAU);
        let end = start + (high - low);
        high - low < 0.9 * PI && (end <= REACH || (start >= free - REACH && end <= TAU + REACH))
    };
    // The apex has no angle, and no sample was taken there.
    let certain = |vertex| {
        topo.vertex(vertex).is_ok_and(|vertex| {
            let p = vertex.point();
            crate::classifier::is_cone_apex(surface, p) || angle(p, 0.0).is_some()
        })
    };
    let leaves_free = |edge| {
        topo.edge(edge).is_ok_and(|edge| match edge.curve() {
            EdgeCurve::Line | EdgeCurve::Circle(_) => certain(edge.start()) && certain(edge.end()),
            EdgeCurve::NurbsCurve(n) => {
                let range = edge.strict_domain().ok();
                let kept = range.and_then(|range| crate::pointed_sector::kept_span(n, range));
                kept.is_some_and(|(kept, off)| {
                    let mut spans = kept.control_points().windows(kept.degree() + 1);
                    spans.all(|poles| stays_out(poles, off))
                })
            }
            EdgeCurve::Ellipse(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => false,
        })
    };
    let outline = topo.face(face).and_then(|f| topo.wire(f.outer_wire()));
    outline.is_ok_and(|wire| wire.edges().iter().all(|oe| leaves_free(oe.edge())))
}

/// Compute the excluded angular `u` gap of a cylinder/cone lateral face from
/// its outer-wire boundary samples. Returns `None` for a full revolution (no
/// gap) or non-cylindrical/conical surfaces.
///
/// `project_point` returns `(u, v)` where `u` is the circumferential angle,
/// so the largest gap between sorted boundary `u`-samples is the arc the face
/// does not cover (e.g. the 270° the rounded-rect corner quarter omits). A
/// cone wall between two rulings has its gap from them.
fn face_circumferential_u_gap(
    topo: &Topology,
    face_id: FaceId,
    surface: &FaceSurface,
) -> Result<Option<(f64, f64)>, AlgoError> {
    // Sample densely so a FULL-revolution rim circle (one closed edge spanning
    // the whole period) leaves only a tiny per-step gap, well under the
    // `largest_u_gap` threshold — otherwise a 16-step pass (~0.39 rad/step)
    // spuriously reports a gap on a full cylinder wall, wrongly excluding genuine
    // on-surface points near that u. A real partial-arc face (a rounded-rect
    // corner) still shows its large angular gap.
    const N_GAP: usize = 64;
    // A torus face gets the certified `u` hull of the disc its outer loop
    // bounds: without it a section circle's in-both window ran round the
    // whole carrier wherever its `v` band admitted it.
    if let FaceSurface::Torus(torus) = surface {
        return torus_extent::torus_u_gap(topo, face_id, torus);
    }
    if !matches!(surface, FaceSurface::Cylinder(_) | FaceSurface::Cone(_)) {
        return Ok(None);
    }
    let face = topo.face(face_id)?;
    // A gap too narrow for `largest_u_gap` to report is left out here too.
    // The section then keeps its whole curve, as ever: cut where it crosses a
    // wedge of ten degrees, booleans that are right with it are refused.
    let wide = |gap: &(f64, f64)| {
        (gap.1 - gap.0).rem_euclid(std::f64::consts::TAU) > crate::classifier::LEAST_U_GAP
    };
    if let FaceSurface::Cone(cone) = surface
        && let Some(gap) = crate::pointed_sector::pointed_sector_gap(topo, face, cone).filter(wide)
    {
        return Ok(Some(gap));
    }
    let wire = topo.wire(face.outer_wire())?;
    let mut u_samples = Vec::new();
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge())?;
        let sp = topo.vertex(edge.start())?.point();
        let ep = topo.vertex(edge.end())?.point();
        let (t0, t1) = super::helpers::authoritative_edge_domain(
            edge,
            oe.edge(),
            "circumferential face-gap sampling",
        )?;
        for i in 0..=N_GAP {
            #[allow(clippy::cast_precision_loss)]
            let f = i as f64 / N_GAP as f64;
            let t = t0 + (t1 - t0) * f;
            let pt = edge.curve().evaluate_with_endpoints(t, sp, ep);
            if crate::classifier::is_cone_apex(surface, pt) {
                continue;
            }
            if let Some((u, _)) = surface.project_point(pt) {
                u_samples.push(u);
            }
        }
    }
    if let FaceSurface::Cone(cone) = surface
        && let Some(gap) =
            crate::pointed_sector::gap_between_rulings(topo, face, cone, &u_samples).filter(wide)
    {
        return Ok(Some(gap));
    }
    Ok(crate::classifier::largest_u_gap(&u_samples))
}

/// Minimum distance from a 2D point to a closed polygon's edges.
fn point_to_polygon_dist(p: remus_math::vec::Point2, poly: &[remus_math::vec::Point2]) -> f64 {
    let n = poly.len();
    let mut best = f64::MAX;
    for i in 0..n {
        let (a, b) = (poly[i], poly[(i + 1) % n]);
        let (abx, aby) = (b.x() - a.x(), b.y() - a.y());
        let (apx, apy) = (p.x() - a.x(), p.y() - a.y());
        let len2 = abx * abx + aby * aby;
        let t = if len2 > 1e-20 {
            ((apx * abx + apy * aby) / len2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let (cx, cy) = (a.x() + abx * t, a.y() + aby * t);
        best = best.min(((p.x() - cx).powi(2) + (p.y() - cy).powi(2)).sqrt());
    }
    best
}

/// Per-kind counts of raw section curves, for the `BK_FF_TRACE` diagnostics.
///
/// Returns `[line, circle, ellipse, nurbs, hyperbola, parabola]`. A fixed
/// histogram keeps the trace line short and allocation-free even when a pair
/// yields many curves, and it is what the reader actually wants — which KINDS
/// survived a filter, not the order they happened to be in.
///
/// The hyperbola and parabola buckets should always read zero: no FF phase
/// mints those curve types, and `gfa::reject_unsupported_curves` refuses
/// inputs carrying them. A non-zero count in the trace means one of those two
/// invariants broke.
fn kind_counts(curves: &[RawCurve]) -> [usize; 6] {
    let mut n = [0usize; 6];
    for c in curves {
        let i = match c.curve {
            EdgeCurve::Line => 0,
            EdgeCurve::Circle(_) => 1,
            EdgeCurve::Ellipse(_) => 2,
            EdgeCurve::NurbsCurve(_) => 3,
            EdgeCurve::Hyperbola(_) => 4,
            EdgeCurve::Parabola(_) => 5,
        };
        n[i] += 1;
    }
    n
}

/// Exact test: does the segment `p0`→`p1` meet the intersection of two AABBs?
///
/// The in-both predicate for a straight section is membership in `a ∩ b`,
/// itself an AABB, so this is the standard slab clip. It replaces sampling for
/// lines, which aliases: the overlap window can be orders of magnitude shorter
/// than the segment, and a missed window silently discards a real section.
fn segment_meets_both_boxes(p0: Point3, p1: Point3, a: Aabb3, b: Aabb3) -> bool {
    let lo = [
        a.min.x().max(b.min.x()),
        a.min.y().max(b.min.y()),
        a.min.z().max(b.min.z()),
    ];
    let hi = [
        a.max.x().min(b.max.x()),
        a.max.y().min(b.max.y()),
        a.max.z().min(b.max.z()),
    ];
    let start = [p0.x(), p0.y(), p0.z()];
    let dir = [p1.x() - p0.x(), p1.y() - p0.y(), p1.z() - p0.z()];
    let (mut t0, mut t1) = (0.0_f64, 1.0_f64);
    for i in 0..3 {
        if lo[i] > hi[i] {
            return false;
        }
        // Exact zero is the only case that would make the slab ratio NaN; a
        // merely tiny component divides to a large finite (or infinite) bound,
        // which the min/max below handle correctly.
        if dir[i] == 0.0 {
            if start[i] < lo[i] || start[i] > hi[i] {
                return false;
            }
            continue;
        }
        let mut ta = (lo[i] - start[i]) / dir[i];
        let mut tb = (hi[i] - start[i]) / dir[i];
        if ta > tb {
            std::mem::swap(&mut ta, &mut tb);
        }
        t0 = t0.max(ta);
        t1 = t1.min(tb);
        if t0 > t1 {
            return false;
        }
    }
    true
}

/// A bound on how far `acos` moves over the ratios within `error` of
/// `ratio` (clamped to `[-1, 1]`): at most `error / √s` where every such
/// ratio stands at least `s` from ±1 (`1 − y² ≥ 1 − |y|`), and at most
/// `acos(1 − error)` across any two ratios `error` apart (the steepest pair
/// ends at ±1). The derivative at the computed ratio alone is no bound: at
/// `ratio = 1 − error` it gives `√(error / 2)` where `acos` moves `√(2·error)`
/// (re-check of remus#2322).
fn acos_turn_bound(ratio: f64, error: f64) -> f64 {
    // Rounded outward throughout: the slack down, the ratio `1 − error` the
    // far bound is read at down, and each result up by a few roundings. Read
    // as computed, the far bound at `error = 33.25 · 2⁻⁵³` came out 8.5601e-8
    // against an exact 8.5924e-8 (re-check of remus#2322).
    let outward = 1.0 + 8.0 * f64::EPSILON;
    let slack = (1.0 - (ratio.abs() + error).min(1.0)).next_down();
    let local = if slack > 0.0 {
        error / slack.sqrt() * outward
    } else {
        f64::INFINITY
    };
    let far = (1.0 - error).next_down().max(-1.0).acos().next_up() * outward;
    local.min(far)
}

/// Whether phase FF's in-both filter keeps `raw` for the face pair (`fa`,
/// `fb`) whose inflated boxes are `bb_a` and `bb_b`: a curve is kept only if
/// some point of it lies inside both boxes, found by samples, by an exact
/// test where the curve admits one, or by refined samples.
///
/// A circle is kept on the exact test only when it is
/// [`CircleBoxMeet::Proven`]; otherwise its verdict is exactly the sampled
/// filter's, as before the exact test existed (re-check of remus#2322: a
/// circle kept within rounding of the boxes and passed on reached the
/// restriction's fine-run keep, which took it whole from samples inside a
/// plane extent's margin, and the writer emitted it off the face).
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn in_both_filter_keeps(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    surf_a: &FaceSurface,
    surf_b: &FaceSurface,
    raw: &RawCurve,
    bb_a: Aabb3,
    bb_b: Aabb3,
    tol: Tolerance,
    traced: bool,
) -> bool {
    const N: usize = 16;
    let sample = |i: usize, n: usize| -> Point3 {
        #[allow(clippy::cast_precision_loss)]
        let f = i as f64 / n as f64;
        // Line t_range is absolute arc length, not a
        // normalized [0,1] span — sample by endpoint lerp.
        if matches!(raw.curve, EdgeCurve::Line) {
            raw.p_start + (raw.p_end - raw.p_start) * f
        } else {
            let t = raw.t_range.0 + (raw.t_range.1 - raw.t_range.0) * f;
            raw.curve.evaluate_with_endpoints(t, raw.p_start, raw.p_end)
        }
    };
    let in_both = |p: Point3| -> bool { bb_a.contains_point(p) && bb_b.contains_point(p) };
    // A straight section against a BANDED quadric partner
    // admits an EXACT answer, so never sample one: the
    // predicate is membership in bb_a ∩ bb_b, itself an AABB,
    // so slab-clip the segment against it. Sampling is not
    // merely wasteful here, it is unsound — the in-both window
    // can be far shorter than the sample pitch. A kumiko
    // lattice band cuts a bin's corner cylinder in a
    // full-height generator (~20mm) whose true in-both span is
    // one ~0.8mm opening, well under this filter's ~1.3mm
    // pitch, so whether the section survived was aliasing luck:
    // 12 of 16 band×cylinder pairs kept their generator and 4
    // silently lost both, leaving 30 free edges that sent the
    // whole kumiko export family to the mesh fallback.
    //
    // Deliberately NOT applied to plane×plane. The two tests
    // can only disagree when the in-both window is shorter than
    // the sample pitch, and on that difference set the inflated
    // AABB is a gross over-approximation of a planar face, so
    // the exact test also admits lines that cross bb_a ∩ bb_b
    // while missing both faces. Widening it there admits two
    // such lines into the dovetail A1-corner nub fuse and takes
    // it from watertight to bnd=158. Plane×plane keeps the
    // sampled test and stays theoretically susceptible to the
    // same aliasing; no repro exhibits it, and closing it needs
    // a test against true face extents rather than AABBs.
    let banded_partner = matches!(surf_a, FaceSurface::Cylinder(_) | FaceSurface::Cone(_))
        || matches!(surf_b, FaceSurface::Cylinder(_) | FaceSurface::Cone(_));
    if banded_partner && matches!(raw.curve, EdgeCurve::Line) {
        return segment_meets_both_boxes(raw.p_start, raw.p_end, bb_a, bb_b);
    }
    if (0..=N).map(|i| sample(i, N)).any(in_both) {
        return true;
    }
    // A circle's in-both window can be far shorter than any
    // sample pitch too (remus#2305: a wall's corner arc above
    // a sphere), and it admits the same exact answer as a
    // line. A witness clear of rounding in all three slabs
    // keeps it. Anything less proves nothing (a circle
    // within rounding of the boxes, review of remus#2322): it
    // takes exactly the refinement below as before the exact
    // test, and is dropped here if that drops it, so no later
    // pass sees a circle the filter did not keep before.
    let meet = match &raw.curve {
        EdgeCurve::Circle(circle) => circle_meets_both_boxes(circle, raw.t_range, bb_a, bb_b),
        EdgeCurve::Line
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => CircleBoxMeet::Clear,
    };
    if meet == CircleBoxMeet::Proven {
        return true;
    }
    // If the AABB samples miss a plane×plane line, upgrade the
    // decision to exact convex face outlines. This stays after
    // the sampled keep: junction-snapped boundary sections rely
    // on the inflated-AABB tolerance band and must not be
    // rejected by a second exact clip. Holes, curved borders,
    // and non-convex outlines fall through to refined sampling.
    let both_planes =
        matches!(surf_a, FaceSurface::Plane { .. }) && matches!(surf_b, FaceSurface::Plane { .. });
    if both_planes
        && matches!(raw.curve, EdgeCurve::Line)
        && let Some(intersects) = exact_plane_line_in_both(topo, fa, fb, raw, tol)
    {
        return intersects;
    }
    if traced && std::env::var("BK_F2_TRACE").is_ok() {
        let dist = |bb: &Aabb3, p: Point3| -> f64 {
            let dx = (bb.min.x() - p.x()).max(0.0).max(p.x() - bb.max.x());
            let dy = (bb.min.y() - p.y()).max(0.0).max(p.y() - bb.max.y());
            let dz = (bb.min.z() - p.z()).max(0.0).max(p.z() - bb.max.z());
            dx.max(dy).max(dz)
        };
        let da: Vec<f64> = (0..=N).map(|i| dist(&bb_a, sample(i, N))).collect();
        let db: Vec<f64> = (0..=N).map(|i| dist(&bb_b, sample(i, N))).collect();
        let fmin = |v: &[f64]| v.iter().copied().fold(f64::MAX, f64::min);
        log::debug!(
            "F2_TRACE drop-candidate {} min_dist_a={:.2e} min_dist_b={:.2e} span=({:.3},{:.3},{:.3})->({:.3},{:.3},{:.3})",
            raw.curve.type_tag(),
            fmin(&da),
            fmin(&db),
            raw.p_start.x(),
            raw.p_start.y(),
            raw.p_start.z(),
            raw.p_end.x(),
            raw.p_end.y(),
            raw.p_end.z()
        );
    }
    let approx_len: f64 = (0..N)
        .map(|i| (sample(i + 1, N) - sample(i, N)).length())
        .sum();
    // Smallest POSITIVE extent: a planar face's bbox is flat
    // along its normal, and that zero span says nothing about
    // how finely the in-both region must be sampled.
    let min_dim = |bb: &Aabb3| -> f64 {
        let e = bb.max - bb.min;
        [e.x(), e.y(), e.z()]
            .into_iter()
            .filter(|&s| s > tol.linear * 1e2)
            .fold(f64::INFINITY, f64::min)
    };
    let dim_of = |a: &Aabb3, b: &Aabb3| -> f64 {
        let d = min_dim(a).min(min_dim(b));
        if d.is_finite() { d } else { tol.linear * 1e2 }
    };
    let dim = dim_of(&bb_a, &bb_b);
    let Some(n_fine) = fine_sample_count(approx_len, dim, N) else {
        return true;
    };
    if n_fine > N && (0..=n_fine).map(|i| sample(i, n_fine)).any(in_both) {
        return true;
    }
    // A plane × torus oval can enter a box face for an arc
    // far shorter than any sample pitch (B266: a notch 1e-5
    // deep on a box edge enters the side face for 1.3e-2 of
    // a 2.2 oval). The box edges' exact crossings with the
    // torus are points of the section: one inside both boxes
    // answers this filter's question without sampling.
    torus_oval_boundary_witness(topo, fa, fb, surf_a, surf_b, raw, bb_a, bb_b)
}

/// How a circle arc stands against the intersection of two AABBs (see
/// [`circle_meets_both_boxes`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum CircleBoxMeet {
    /// A point of the arc lies inside the box with rounding accounted for.
    Proven,
    /// There is only a possible contact within the rounding bounds.
    WithinRounding,
    /// The arc misses the box by more than any rounding.
    Clear,
}

// Knuth's TwoSum for the residuals of dot products and translations.
fn circle_two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let b_hi = s - a;
    (s, (a - (s - b_hi)) + (b - b_hi))
}

struct CircleCoordinate {
    displacement: f64,
    correction: f64,
    margin: f64,
}

impl CircleCoordinate {
    fn gap(&self, center: f64, bound: f64) -> f64 {
        let (offset, tail) = circle_two_sum(bound, -center);
        (self.displacement - offset) + (self.correction - tail)
    }
}

/// Project one direction into the circle plane and normalize it as a
/// vector. Separately correcting three amplitudes can admit coordinates
/// from different points on a tilted circle (#2322).
fn circle_box_point(
    circle: &remus_math::curves::Circle3D,
    t: f64,
) -> Option<[CircleCoordinate; 3]> {
    // Build a single radius direction as tangent × normal. Unlike
    // subtracting an axial residual from an almost horizontal radius,
    // each product for z is bounded by |nx| + |ny| even at tiny tilts.
    // Retain product and sum residuals through normalization.
    let axis = |d: Vec3| [d.x(), d.y(), d.z()];
    let (sin, cos) = t.sin_cos();
    let tangent = axis(circle.v_axis() * cos - circle.u_axis() * sin);
    let n = axis(circle.normal());
    let r = circle.radius();
    let eps = f64::EPSILON;
    let mut p = [0.0; 3];
    let mut tail = [0.0; 3];
    let (mut excess, mut excess_tail) = (-1.0, 0.0);
    for k in 0..3 {
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        let a = tangent[i] * n[j];
        let b = tangent[j] * n[i];
        let (value, error) = circle_two_sum(a, -b);
        p[k] = value;
        tail[k] = error + tangent[i].mul_add(n[j], -a) - tangent[j].mul_add(n[i], -b);
        let square = value * value;
        let (next, remainder) = circle_two_sum(excess, square);
        excess_tail += remainder + value.mul_add(value, -square) + 2.0 * value * tail[k];
        excess = next;
    }
    excess += excess_tail;
    if excess.abs() > 32.0 * eps {
        return None;
    }

    Some(std::array::from_fn(|k| {
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        let amplitude_bound = n[i].abs() + n[j].abs();
        // For e = |p + tail|² - 1, the reciprocal length is 1 - e/2
        // to first order. Keep the low part through the slab comparison.
        let d = r * p[k];
        let correction = r.mul_add(p[k], -d) + r * (tail[k] - 0.5 * p[k] * excess);
        // Angular error acts at the coordinate's tangential speed. Bound
        // second-order terms (including e²) at its projected amplitude.
        let speed = n[i] * p[j] - n[j] * p[i];
        let margin = 32.0 * eps * (r * speed).abs()
            + 4096.0 * eps * eps * r * amplitude_bound
            + 32.0 * f64::from_bits(1) * r.max(1.0);
        CircleCoordinate {
            displacement: d,
            correction,
            margin,
        }
    }))
}

/// A circle can cross the common box between every two samples (#2305).
/// Partition one turn of the trim at the slab crossings. Between consecutive
/// crossings no coordinate changes sides, so test a point in each interval.
/// The computed crossings themselves are poor witnesses: they can round
/// outside a real arc or into a box missed by one ulp (#2322).
///
/// A rounded crossing is only a partition hint. A positive answer requires
/// a separate interior witness. The wider crossing and extremum checks only
/// distinguish a possible contact from a clear miss.
fn circle_meets_both_boxes(
    circle: &remus_math::curves::Circle3D,
    (t0, t1): (f64, f64),
    a: Aabb3,
    b: Aabb3,
) -> CircleBoxMeet {
    use std::f64::consts::TAU;
    let lo = [
        a.min.x().max(b.min.x()),
        a.min.y().max(b.min.y()),
        a.min.z().max(b.min.z()),
    ];
    let hi = [
        a.max.x().min(b.max.x()),
        a.max.y().min(b.max.y()),
        a.max.z().min(b.max.z()),
    ];
    if (0..3).any(|k| lo[k] > hi[k]) || !t0.is_finite() || !t1.is_finite() {
        return CircleBoxMeet::Clear;
    }
    let coords = |p: Point3| [p.x(), p.y(), p.z()];
    let (c, r) = (coords(circle.center()), circle.radius());
    let axis = |d: Vec3| [d.x(), d.y(), d.z()];
    // Use the same in-plane directions as the witness. A residual in
    // the stored frame can exceed the entire span of a near-flat axis.
    let n = circle.normal();
    let u = axis(circle.v_axis().cross(n));
    let v = axis(n.cross(circle.u_axis()));
    let eps = f64::EPSILON;
    let scale = (0..3)
        .map(|k| c[k].abs().max(lo[k].abs()).max(hi[k].abs()))
        .fold(r, f64::max);
    let span = (t1 - t0).abs();
    let start = t0.min(t1);
    let end = t0.max(t1);
    // Keep the ordinary and compensated partitions separate. Even one
    // extra cut can move a narrow interval's midpoint out of the region
    // where we can prove clearance. Each partition holds two trim ends
    // and at most two crossings per slab plane.
    let mut partitions = [([0.0; 14], 2_usize); 2];
    let limit = span.min(TAU);
    for (cuts, _) in &mut partitions {
        cuts[1] = limit;
    }
    let mut retry = false;
    let point_pad = |t: f64| 16.0 * eps * (scale + r * (1.0 + t.abs()));
    let near = |p: Point3, pad: f64| {
        let p = coords(p);
        (0..3).all(|k| lo[k] - pad <= p[k] && p[k] <= hi[k] + pad)
    };
    let ends_pad = point_pad(t0.abs().max(t1.abs()) + TAU);
    let mut possible = [circle.evaluate(t0), circle.evaluate(t1)]
        .into_iter()
        .chain(circle_arc_axis_extrema(circle, t0, t1))
        .any(|p| near(p, ends_pad));
    for k in 0..3 {
        let (ak, bk) = (r * u[k], r * v[k]);
        let amplitude = ak.hypot(bk);
        if amplitude == 0.0 {
            continue;
        }
        let phase = bk.atan2(ak);
        for w in [lo[k], hi[k]] {
            // Solve r(u_k cos t + v_k sin t) = w - c_k.
            let ratio = (w - c[k]) / amplitude;
            let error = 8.0 * eps * (w.abs() + c[k].abs() + amplitude) / amplitude;
            if !ratio.is_finite() || ratio.abs() > 1.0 + error {
                continue;
            }
            // Near an extremum, rounding the amplitude or ratio can
            // collapse both crossings onto the extremum. Another slab
            // may exclude that point but admit half the arc. Recover
            // 1 - |ratio| from the compensated gap before taking the
            // half-angle: 1 - cos(theta) = 2 sin²(theta/2).
            let ordinary = ratio.clamp(-1.0, 1.0).acos();
            let refined = if ratio.abs() > 0.5
                && let Some(peak) = circle_box_point(circle, phase)
            {
                let sign = ratio.signum();
                let gap = peak[k].gap(sign * c[k], sign * w);
                let angle = 2.0 * (0.5 * (gap / amplitude).clamp(0.0, 1.0)).sqrt().asin();
                if ratio < 0.0 {
                    std::f64::consts::PI - angle
                } else {
                    angle
                }
            } else {
                ordinary
            };
            retry |= ordinary.to_bits() != refined.to_bits();
            let slack =
                acos_turn_bound(ratio, error) + 8.0 * eps * (phase.abs() + ordinary.abs() + 1.0);
            for ((cuts, count), half) in partitions.iter_mut().zip([ordinary, refined]) {
                for t in [phase + half, phase - half] {
                    let along = (t - start).rem_euclid(TAU);
                    if along > 0.0 && along < limit {
                        cuts[*count] = along;
                        *count += 1;
                    }
                    if !possible && (along <= span + slack || along >= TAU - slack) {
                        possible = near(circle.evaluate(t), r * slack + point_pad(t));
                    }
                }
            }
        }
    }
    let inside = |pair: &[f64]| {
        let t = (start + pair[0].midpoint(pair[1])).min(end);
        circle_box_point(circle, t).is_some_and(|point| {
            (0..3).all(|k| {
                let normal = axis(n);
                if normal[(k + 1) % 3] == 0.0 && normal[(k + 2) % 3] == 0.0 {
                    return lo[k] <= c[k] && c[k] <= hi[k];
                }
                point[k].gap(c[k], lo[k]) > point[k].margin
                    && point[k].gap(c[k], hi[k]) < -point[k].margin
            })
        })
    };
    let proven = partitions
        .iter_mut()
        .take(1 + usize::from(retry))
        .any(|(cuts, count)| {
            let cuts = &mut cuts[..*count];
            cuts.compact_sort_unstable_by(f64::total_cmp);
            cuts.windows(2).any(inside)
        });
    if proven {
        CircleBoxMeet::Proven
    } else if possible {
        CircleBoxMeet::WithinRounding
    } else {
        CircleBoxMeet::Clear
    }
}

/// Whether `raw`, a section of a torus face's carrier, is proved to miss the
/// torus face: every piece of the curve lies in the face's certified `u` gap
/// or outside its `v` band (see `torus_extent::section_proved_off_face`).
/// `false` for a pair with no torus face, a torus extent with no bounds of
/// its own, and any curve the proof does not settle, which keeps the paths
/// below. Samples decide nothing: a curve that reaches the face between any
/// two of its sample points is kept.
fn torus_section_misses_torus_face(
    surf_a: &FaceSurface,
    surf_b: &FaceSurface,
    ext_a: &FaceExtent,
    ext_b: &FaceExtent,
    raw: &RawCurve,
) -> bool {
    let torus_extent = if matches!(surf_a, FaceSurface::Torus(_)) {
        ext_a
    } else if matches!(surf_b, FaceSurface::Torus(_)) {
        ext_b
    } else {
        return false;
    };
    let FaceExtent::Analytic {
        surface: FaceSurface::Torus(torus),
        v0,
        v1,
        margin,
        u_gap,
        ..
    } = torus_extent
    else {
        return false;
    };
    torus_extent::section_proved_off_face(
        torus,
        &raw.curve,
        raw.t_range,
        *u_gap,
        (*v0 - *margin, *v1 + *margin),
    )
}

/// Restrict surface-surface intersection curves to the region inside BOTH
/// faces. `compute_raw_curves` works on the unbounded surfaces, so a
/// plane-analytic or algebraic curve (e.g. a cylinder/tilted-plane ellipse)
/// can reach far past the faces' shared region and slit the partner face's
/// wire. A non-Line curve whose longest contiguous in-both run spans fewer than
/// two sample segments (at most two consecutive in-both samples out of `N+1`)
/// only grazes the mutual extent at a tangency/point — it never splits either
/// face, so it is dropped. Curves with a real in-both span are kept whole (the
/// downstream splitter trims them to the boundary). Lines are left to the
/// downstream `clip_line_to_face`. Conservative: if either face's extent cannot
/// be built, the curves are returned unchanged.
#[allow(clippy::too_many_arguments, clippy::items_after_statements)]
fn restrict_curves_to_faces(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    surf_a: &FaceSurface,
    surf_b: &FaceSurface,
    band_a: &FaceBand,
    band_b: &FaceBand,
    raw_curves: Vec<RawCurve>,
    tol: Tolerance,
    junctions: &mut JunctionRegistry,
    face_extents: &mut FaceExtents,
) -> Result<Vec<RawCurve>, AlgoError> {
    // Prove complete exclusion before the sampled mutual-extent filter. Using
    // the smaller patch in that filter would incorrectly discard narrow but
    // real sections between its fixed sample points.
    let mut sphere_patches = Vec::new();
    for (fid, surface) in [(fa, surf_a), (fb, surf_b)] {
        if let FaceSurface::Sphere(sphere) = surface
            && let Some(normals) = convex_spherical_patch_normals(topo, fid, sphere, tol)?
        {
            sphere_patches.push((sphere.center(), normals));
        }
    }
    let raw_curves: Vec<_> = raw_curves
        .into_iter()
        .filter(|raw| {
            let EdgeCurve::Circle(circle) = &raw.curve else {
                return true;
            };
            !sphere_patches.iter().any(|(center, normals)| {
                normals.iter().any(|normal| {
                    // The maximum signed distance over the entire carrier circle is
                    // an upper bound for every stored arc, including periodic trims.
                    let offset = (circle.center() - *center).dot(*normal);
                    let amplitude = circle.radius()
                        * circle
                            .u_axis()
                            .dot(*normal)
                            .hypot(circle.v_axis().dot(*normal));
                    offset + amplitude < -tol.linear
                })
            })
        })
        .collect();
    face_extents.ensure(topo, fa, surf_a, band_a, tol)?;
    face_extents.ensure(topo, fb, surf_b, band_b, tol)?;
    let face_extents: &FaceExtents = face_extents;
    let (Some(ext_a), Some(ext_b)) = (face_extents.get(fa), face_extents.get(fb)) else {
        // Conservative: if either face's extent can't be built, don't restrict.
        return Ok(raw_curves);
    };

    // A plane slicing a recognized exact-rational cylinder wall meets it in
    // an exact circle: refit the marched NURBS ring to the plane. The marcher
    // fits the closed loop through its own sample points (interpolation has
    // no planarity constraint), so the ring carries the ~5e-5 LSPIA-class
    // wobble PR #396 names — fifty times the 1e-6 adjacency key and five
    // hundred times the 1e-7 merge cell — and the two copies of the ring
    // (wall side, slab-bottom side) quantize to different midpoint cells and
    // never merge, leaving the cut open. The plane IS the section: projecting
    // the ring's samples onto it is exact, not a tolerance change.
    //
    // Gated to a single closed marched ring on a plane×wall pair whose
    // samples already hug the plane (a genuine transverse section, not a
    // grazing contact): anything else keeps its previous handling.
    let raw_curves =
        snap_wall_section_rings_to_plane(topo, fa, fb, surf_a, surf_b, raw_curves, tol);

    // A pair with a NURBS-polygon extent has no downstream clip of its own:
    // the line clipper is calibrated for plane×plane, and the splitter only
    // trims open sections against PLANE boundaries. Every section on such a
    // pair — lines included — is therefore cut to its in-both windows HERE,
    // with the same bisected, junction-welded endpoints the closed-curve
    // windows get, so it reaches the splitter ending on the face boundary.
    let nurbs_pair =
        matches!(ext_a, FaceExtent::Nurbs { .. }) || matches!(ext_b, FaceExtent::Nurbs { .. });

    const N: usize = 24;
    let mut out = Vec::with_capacity(raw_curves.len());
    for raw in raw_curves {
        // Lines are clipped downstream by `clip_line_to_face`; only the
        // unbounded analytic curves (ellipse/circle/marched NURBS) need the
        // mutual-extent test here. The one exception is a line that touches
        // the plane face along a measure-zero contact: the clip keeps it at
        // full length (it really does lie on both faces), and it then splits
        // the curved partner along a contact with no area.
        if matches!(raw.curve, EdgeCurve::Line) {
            if !nurbs_pair {
                if line_section_is_tangency_graze(&raw, ext_a, ext_b, tol) {
                    log::debug!(
                        "restrict_curves_to_faces: faces {fa:?} × {fb:?} — dropping tangency-graze line section {:?}..{:?}",
                        raw.p_start,
                        raw.p_end
                    );
                    continue;
                }
                // The clip reads a wall by its angles, and a ruling through a
                // cone's apex has none there: off the wall, it was kept for
                // the apex it shares with it.
                let section = (&raw.curve, [raw.p_start, raw.p_end]);
                if ext_a.clear_round_the_axis(topo, fa, section, tol)
                    || ext_b.clear_round_the_axis(topo, fb, section, tol)
                {
                    continue;
                }
                out.push(raw);
                continue;
            }
        } else {
            // The oval trim below reads only the planar face's boundary: a
            // section of the torus carrier that misses the torus FACE
            // altogether (a lid's bottom plane crossing the lower half of a
            // ring whose upper half alone is the face, a handle arching over
            // the lid) would be kept whole on a disc cap and split both
            // faces along a curve neither holds. Drop it when the whole
            // curve is proved off the torus face's extent; any other keeps
            // the paths below.
            if torus_section_misses_torus_face(surf_a, surf_b, ext_a, ext_b, &raw) {
                log::debug!(
                    "restrict_curves_to_faces: faces {fa:?} × {fb:?} — dropping a torus \
                     section off the torus face"
                );
                continue;
            }
            // Torus × box-plane: a plane×torus oval is clipped to its EXACT
            // in-box arc at the box-edge∩torus crossings (shared with the
            // adjacent box wall, so the notch is watertight). Gated to a closed
            // NURBS oval whose partner is a planar face with straight (Line)
            // boundary edges; defers (None) otherwise, so all other sections
            // keep the sample-clip below.
            if let Some(arcs) =
                trim_torus_oval_to_box_face(topo, fa, fb, surf_a, surf_b, &raw, ext_a, ext_b, tol)?
            {
                out.extend(arcs);
                continue;
            }

            // OPEN marched-NURBS conic (plane×cone hyperbola/parabola from the
            // `Points` fit): clip it to EXACT crossings with the plane face's
            // straight boundary edges. The generic sample-clip below keeps open
            // curves whole "for the downstream splitter to trim" — but the
            // splitter never clips an open curved section to a plane face's
            // boundary, so a conic spanning the whole cone extent leaves the
            // face unsplit (the dovetail tongue-relief family: tip/flank faces
            // never partition, the whole face classifies by one interior
            // point, and the cut collapses to an open hole shell). Exact
            // endpoints matter: they land ON boundary edges within tolerance
            // so `split_boundary_edges_at_3d_points` anchors them, and the
            // same crossing points chain with the adjacent faces' sections (a
            // point on the shared edge and on the cone lies on BOTH faces'
            // conics).
            if let Some(pieces) = trim_open_curve_to_plane_face_lines(
                topo, fa, surf_a, surf_b, &raw, ext_a, ext_b, tol,
            ) {
                out.extend(pieces);
                continue;
            }
            if let Some(pieces) = trim_open_curve_to_plane_face_lines(
                topo, fb, surf_b, surf_a, &raw, ext_b, ext_a, tol,
            ) {
                out.extend(pieces);
                continue;
            }
        }

        let pt = |i: usize| -> Point3 {
            #[allow(clippy::cast_precision_loss)]
            let f = i as f64 / N as f64;
            raw_point_at(&raw, raw.t_range.0 + (raw.t_range.1 - raw.t_range.0) * f)
        };
        let inb: Vec<bool> = (0..=N)
            .map(|i| {
                let p = pt(i);
                ext_a.contains(p) && ext_b.contains(p)
            })
            .collect();
        // Longest contiguous in-both run. A closed curve (sample N coincides
        // with sample 0) may have its in-both arc wrap across the seam, so the
        // search extends past N for closed curves (`b1` may exceed N, mapped
        // back via the curve's periodic parameterization).
        let closed = (raw.p_start - raw.p_end).length() < 1e-7;
        let (b0, b1) = longest_inboth_run(&inb, closed);
        // An in-both run spanning fewer than two segments (b1-b0 < 2, i.e. at
        // most two consecutive in-both samples) is a tangency/grazing point —
        // such a curve never splits either face, so drop it.
        //
        // The coarse test cannot distinguish a graze from a REAL crossing much
        // shorter than the curve: a socket-mouth corner circle crossing a 2 mm
        // dovetail tongue face subtends ~8° of the circle — under one 24-sample
        // segment — yet properly splits the tongue face (dropping it gaps the
        // section chain at the corner, the whole top face classifies by a
        // single interior point, and the cut collapses to an open hole shell).
        // Before declaring a graze, refine with a sample density scaled to the
        // SMALLER face extent. A true point tangency stays sub-segment at any
        // resolution and is still dropped.
        if b1 - b0 < 2 {
            let approx_len: f64 = (0..N).map(|i| (pt(i + 1) - pt(i)).length()).sum();
            let min_dim = ext_a
                .min_dimension()
                .min(ext_b.min_dimension())
                .max(tol.linear * 1e3);
            let Some(n_fine) = fine_sample_count(approx_len, min_dim, N) else {
                // Too fine a grid to afford: the curve is kept unread, for
                // the face splitter to trim. Not when it is a closed circle
                // proven to lie wholly inside a hole of the planar face of
                // the pair: that holds no point of the face, and kept it
                // would be cut into both faces (a narrow torus band's
                // window asks for such a grid). Nor when it lies clear of
                // the stretch round its axis a wall covers, or past its
                // ends: a wall that runs to a cone's apex narrows to
                // nothing, so every section asks for such a grid there.
                let faces = [(fa, surf_a), (fb, surf_b)];
                let section = (&raw.curve, [raw.p_start, raw.p_end]);
                let off_a_face = (closed
                    && closed_circle_inside_plane_hole(topo, faces, &raw, tol))
                    || ext_a.clear_round_the_axis(topo, fa, section, tol)
                    || ext_b.clear_round_the_axis(topo, fb, section, tol)
                    || ext_a.clear_along_the_axis(topo, fa, section, tol)
                    || ext_b.clear_along_the_axis(topo, fb, section, tol);
                if !off_a_face {
                    out.push(raw);
                }
                continue;
            };
            // Sampling cannot tell a short real crossing from a graze. For a
            // closed circle lying in a planar face of the pair it is decided
            // exactly instead: two parallel r20 cylinders 39 apart meet each
            // other's cap in a circle that enters the cap for a 26° arc,
            // which neither sample density resolved, so the caps were never
            // split and the fuse was refused (#1742). The circle is kept only
            // under a `ThinCapLensKeep`; otherwise it is counted and dropped
            // as before, so the caller can retry under the keep (see
            // `crate::gfa::ThinCapLensKeep`). Either way the crossing is
            // certified, and the points beside it are recorded for the
            // caller to hold the result to (B288: with the circles dropped,
            // a cut by a raised parallel cylinder came back as the blank
            // whole and passed every structural gate). The in-both run's
            // middle is offered too: where the partner face ends inside
            // the plane face (a wall split at a vertex the circle passes),
            // the middle of the circle's stretch inside the plane face can
            // lie off the partner while the run's middle lies on both.
            //
            // Where no sample lies in both (the partner face holds only a
            // short arc of the stretch inside the plane face: a wall split
            // at its seam, the seam a few degrees past where the circle
            // enters the cap), the middles of the circle's arcs between its
            // crossings with both faces' boundaries are offered, the arcs
            // the split-circle writer keeps or drops whole, each decided on
            // the partner wall by its exact ruling-and-arc reading.
            let entered = if !nurbs_pair && closed {
                let window = inb[b0 % N].then(|| {
                    #[allow(clippy::cast_precision_loss)]
                    let f = ((b0 + b1) as f64 / (2 * N) as f64).rem_euclid(1.0);
                    raw_point_at(&raw, raw.t_range.0 + (raw.t_range.1 - raw.t_range.0) * f)
                });
                let faces = [(fa, surf_a, ext_a), (fb, surf_b, ext_b)];
                let first =
                    closed_circle_enters_plane_face(topo, faces, &raw, window.as_slice(), tol);
                if first.is_some() {
                    first
                } else {
                    let middles = boundary_arc_middles(topo, fa, fb, &raw, tol)?;
                    closed_circle_enters_plane_face(topo, faces, &raw, &middles, tol)
                }
            } else {
                None
            };
            if let Some(crossings) = entered {
                crate::gfa::note_certified_crossing(&crossings);
                if crate::gfa::ThinCapLensKeep::active() {
                    out.push(raw);
                    continue;
                }
                crate::gfa::note_thin_cap_lens();
            }
            if n_fine <= N {
                out.extend(rescue_corner_crossing(
                    topo, fa, fb, &raw, ext_a, ext_b, &inb, tol, junctions,
                ));
                continue;
            }
            let ptf = |i: usize| -> Point3 {
                #[allow(clippy::cast_precision_loss)]
                let f = i as f64 / n_fine as f64;
                raw_point_at(&raw, raw.t_range.0 + (raw.t_range.1 - raw.t_range.0) * f)
            };
            let inb_fine: Vec<bool> = (0..=n_fine)
                .map(|i| {
                    let p = ptf(i);
                    ext_a.contains(p) && ext_b.contains(p)
                })
                .collect();
            let (f0, f1) = longest_inboth_run(&inb_fine, closed);
            if f1 - f0 < 2 {
                out.extend(rescue_corner_crossing(
                    topo, fa, fb, &raw, ext_a, ext_b, &inb_fine, tol, junctions,
                ));
                continue;
            }
            if closed && f1 - f0 < n_fine && !matches!(raw.curve, EdgeCurve::Circle(_)) {
                emit_closed_curve_windows(
                    topo, fa, fb, &raw, ext_a, ext_b, &inb_fine, n_fine, tol, junctions, &mut out,
                );
                continue;
            }
            // A short in-both span resolved at fine resolution still needs
            // its window cut on a NURBS-polygon pair — a section line across
            // a peg cap's disc is 4 % of the converted wall's carrier width.
            if nurbs_pair && !closed && (f0 > 0 || f1 < n_fine) {
                emit_open_curve_windows(
                    topo, fa, fb, &raw, ext_a, ext_b, &inb_fine, n_fine, tol, junctions, &mut out,
                );
                continue;
            }
            out.push(raw);
            continue;
        }
        // Margin-band graze veto: a closed section whose PARTIAL in-both run
        // never enters the true face interior is a tangency graze riding the
        // plane-extent margin band (a cylinder tangent to a box wall puts the
        // cap-plane × wall circle within the 1%-of-face margin for ~10% of its
        // circumference, defeating the run-length graze test above). Such a
        // contact is measure-zero — splitting a face with it mints the
        // non-manifold tangent edge that rejects the whole fuse. A
        // full-circumference run (b1 - b0 == N, e.g. a coaxial rim-riding
        // circle owned by the seam-adoption/CommonBlock path) is deliberately
        // exempt.
        if closed && b1 - b0 < N {
            // The test applies to PLANE extents only: a genuine cap-rim
            // section rides the partner cylinder's v-range boundary by
            // construction (the quarter-overlapped cylinder ∪ box), and the
            // fat margin that masks a graze is the plane polygon's
            // 1%-of-extent band. A probed run point is fine when it is inside
            // the polygon or ON its boundary (within a band covering float
            // noise plus the sagitta of the 16-sample arc-edge polygon — a
            // same-footprint stacked prism's corner arcs legitimately ride
            // the cap outline); only a point OUTSIDE by more than the band —
            // margin-credit territory — marks a graze.
            let band = match &raw.curve {
                EdgeCurve::Circle(c) => c.radius() * 2.0e-3,
                EdgeCurve::Ellipse(e) => e.semi_major() * 2.0e-3,
                // B24: exhaustive over `EdgeCurve` — only closed
                // circle/ellipse sections carry a margin-band graze
                // radius; lines and open conics use no band.
                EdgeCurve::Line
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => 0.0,
            }
            .max(tol.linear * 100.0);
            // A plane extent's polygon chords its curved edges (16 samples a
            // closed rim): a gear root fillet's arc 0.2 inside a collar cap's
            // r 21.35 rim lies outside that polygon by up to its sagitta.
            let outside_a_plane = |p: Point3| -> bool {
                !ext_a.contains_or_on_boundary(p, band.max(ext_a.outline_sagitta()))
                    || !ext_b.contains_or_on_boundary(p, band.max(ext_b.outline_sagitta()))
            };
            // Probe the run's quarter points and midpoint; the run may wrap
            // past N (closed-curve seam) — the curve is periodic there. The
            // veto fires on ANY decisively-outside probe (not "no probe
            // inside"): a graze run's own midpoint is the tangency point,
            // which legitimately touches the boundary, while its flanks bow
            // out into the margin band.
            let any_probe_outside = [0.25, 0.5, 0.75].iter().any(|&q| {
                #[allow(clippy::cast_precision_loss)]
                let f = (((1.0 - q) * b0 as f64 + q * b1 as f64) / N as f64).rem_euclid(1.0);
                let t = raw.t_range.0 + (raw.t_range.1 - raw.t_range.0) * f;
                outside_a_plane(raw.curve.evaluate_with_endpoints(t, raw.p_start, raw.p_end))
            });
            if any_probe_outside {
                continue;
            }
        }
        // A closed ellipse/NURBS loop whose in-both run covers the WHOLE curve
        // (`b1 - b0 == N`) is a genuinely fully-shared seam — e.g. the closed
        // ellipse where two equal perpendicular cylinders cross, every sample of
        // which lies on both lateral faces. Keep it WHOLE: the downstream
        // splitter routes a closed interior loop to
        // `split_face_with_internal_loops` (carving cap + band-with-hole). Only
        // a PARTIAL in-both run (`b1 - b0 < N`, a real out-of-face arc) is
        // trimmed to its in-both arc below: keeping a partial whole would leave a
        // spurious closed self-loop section edge (the splitter only trims OPEN
        // curves and only adopts closed CIRCLES via seam adoption), so a full
        // ellipse from an inner tapered wall meeting an outer corner (the
        // gridfinity lip knife-edge) would survive as a degenerate loop and
        // over-connect the rim. Circles are left whole (seam adoption handles
        // them); open curves are left whole (the splitter clips them).
        // On a NURBS-polygon pair a closed CIRCLE is clipped too: no seam
        // adoption or exact-arc writer serves a NURBS face, and a whole
        // circle would read as an interior hole on a face it only partly
        // crosses.
        if closed && b1 - b0 < N && (nurbs_pair || !matches!(raw.curve, EdgeCurve::Circle(_))) {
            // EVERY maximal in-both run, not just the longest: a closed
            // ellipse crossing a notched face has one window per side of the
            // notch, and dropping the shorter window gaps the section chain
            // at the notch corner (the diagonal magnet pad's east slope).
            // Non-wrapping windows get bisected in/out transitions and
            // boundary-junction snapping — sample-index endpoints sit ~0.03
            // off the junction and never weld.
            emit_closed_curve_windows(
                topo, fa, fb, &raw, ext_a, ext_b, &inb, N, tol, junctions, &mut out,
            );
            continue;
        }
        // An OPEN section (a line, or a marched curve) on a NURBS-polygon
        // pair is trimmed to its in-both windows; nothing downstream will.
        if nurbs_pair && !closed && (b0 > 0 || b1 < N) {
            emit_open_curve_windows(
                topo, fa, fb, &raw, ext_a, ext_b, &inb, N, tol, junctions, &mut out,
            );
            continue;
        }
        out.push(raw);
    }
    Ok(out)
}

/// Exact circle for a plane slicing a recognized converted-cylinder wall.
///
/// On a `(Plane, NURBS-wall)` pair the transverse section is geometrically
/// the plane×recovered-cylinder circle — but the pair routes to the marched
/// NURBS arm (`analytic_nurbs_intersection` via `plane_nurbs_intersection`),
/// whose interpolation fit carries the ~5e-5 planarity wobble (PR #396).
/// That wobble is fifty times the 1e-6 adjacency key, so the wall side's
/// copy of the ring and the slab side's copy never merge and the cut stays
/// open. Substituting the EXACT circle (same math as the analytic
/// plane-cylinder arm, measured against the recovered cylinder) removes the
/// fit error at the source instead of patching it downstream.
///
/// Substitution, not an extra curve: returns `Some` with the single exact
/// circle, or `None` when the pair is not the gated family (anything else
/// keeps its previous handling — including the marched path when the exact
/// solve declines).
///
/// Strict gates:
/// - exactly one of the two faces is a `Plane`, the other a NURBS face the
///   exact-rational wall recognizer accepts;
/// - the plane is NOT parallel to the wall axis (transverse; the parallel
///   case is lines, not a ring — declined);
/// - the recovered-cylinder solve yields a circle (transverse includes
///   near-perpendicular; an oblique plane yields an ellipse, which is
///   returned too — both are exact and both split bands).
fn exact_wall_section_circle(
    surf_a: &FaceSurface,
    surf_b: &FaceSurface,
    tol: Tolerance,
) -> Option<RawCurve> {
    /// Rim seam of a recognized exact-rational wall: the first control point
    /// of the first row sits on the chart-u seam by `to_nurbs` construction
    /// (the coincident first/last rows ARE the seam). The section circle is
    /// transverse (constant height), so the seam vertex at the circle's
    /// height is the rim-seam point raised along the wall axis to the
    /// circle's axial level — the vertex the band emitter and the seam
    /// anchor share, re-derived from the surfaces alone because the FF phase
    /// cannot reach the builder's wire.
    ///
    /// The anchor is only usable when it actually lies ON the circle (radial
    /// check) — otherwise the re-anchor would drag the wire off its carrier
    /// and the preflight would reject it. `None` then (caller keeps the
    /// unanchored circle).
    fn wall_rim_seam_point(
        wall: &remus_math::surfaces::CylindricalSurface,
        nurbs: &remus_math::nurbs::surface::NurbsSurface,
        circle: &remus_math::curves::Circle3D,
        tol: Tolerance,
    ) -> Option<Point3> {
        let rows = nurbs.control_points();
        let seam_base = (*rows.first()?).first()?;
        let (_, circle_v) = wall.project_point(circle.evaluate(0.0));
        let anchor = wall.evaluate(wall.project_point(*seam_base).0, circle_v);
        let radial = anchor - circle.center();
        let on_circle = (radial.length() - circle.radius()).abs() <= tol.linear
            && radial.dot(circle.normal()).abs() <= tol.linear;
        on_circle.then_some(anchor)
    }
    let (normal, d, wall, wall_nurbs) = match (surf_a, surf_b) {
        (FaceSurface::Plane { normal, d }, FaceSurface::Nurbs(nurbs)) => (
            *normal,
            *d,
            super::helpers::rational_cylinder_wall(nurbs, tol)?,
            nurbs,
        ),
        (FaceSurface::Nurbs(nurbs), FaceSurface::Plane { normal, d }) => (
            *normal,
            *d,
            super::helpers::rational_cylinder_wall(nurbs, tol)?,
            nurbs,
        ),
        // B24: exhaustive over the `FaceSurface` pair — only a
        // plane×NURBS-wall pair admits the exact section circle;
        // every other pair keeps the marched path.
        (FaceSurface::Plane { .. } | FaceSurface::Nurbs(_), FaceSurface::Cylinder(_))
        | (FaceSurface::Plane { .. } | FaceSurface::Nurbs(_), FaceSurface::Cone(_))
        | (FaceSurface::Plane { .. } | FaceSurface::Nurbs(_), FaceSurface::Sphere(_))
        | (FaceSurface::Plane { .. } | FaceSurface::Nurbs(_), FaceSurface::Torus(_))
        | (FaceSurface::Plane { .. }, FaceSurface::Plane { .. })
        | (FaceSurface::Nurbs(_), FaceSurface::Nurbs(_))
        | (
            FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_),
            _,
        ) => return None,
    };
    // Transverse only: a plane parallel to the axis meets the wall in lines.
    if normal.dot(wall.axis()).abs() < 1e-9 {
        return None;
    }
    let analytic = remus_math::analytic_intersection::AnalyticSurface::Cylinder(&wall);
    let exact =
        remus_math::analytic_intersection::exact_plane_analytic_bounded(analytic, normal, d, None)
            .ok()?;
    // Exactly one closed ring: a transverse plane meets the cylinder in one
    // circle (perpendicular) or one ellipse (oblique). Anything else (miss,
    // tangent point-chains, lines) declines to the marched path.
    let [one] = exact.as_slice() else {
        return None;
    };
    match one {
        remus_math::analytic_intersection::ExactIntersectionCurve::Circle(circle) => {
            // Re-anchor the seam vertex at the wall's own NURBS rim start:
            // the exact circle's frame is arbitrary (`Frame3::from_normal`),
            // so its t=0 can sit a quarter turn from the rim seam the band
            // emitter shares. A circle anchored elsewhere walks the ring
            // backwards through the shared pool and flips the CDT hole
            // winding on every face that consumes the section as a hole
            // (the fuse slab-bottom disc measured -806 instead of +78:
            // same-handed outer and hole loops, hole never removed).
            // `new_with_ref` fixes t=0 at the rim seam with no geometric
            // change (circles are radially symmetric). The rim start is the
            // NURBS wall's chart-u seam vertex — the same evidence
            // `seam_anchor_on_wall_circle` uses downstream, re-derived here
            // because the FF phase cannot reach the builder's face wire.
            // The stored normal is kept as the exact solver produced it
            // (about the slab-bottom normal); traversal sense is the
            // assembler's decision, not the intersection's.
            let anchored = wall_rim_seam_point(&wall, wall_nurbs, circle, tol)
                .and_then(|seam| {
                    remus_math::curves::Circle3D::new_with_ref(
                        circle.center(),
                        circle.normal(),
                        circle.radius(),
                        seam - circle.center(),
                    )
                    .ok()
                })
                .unwrap_or_else(|| circle.clone());
            if std::env::var("BK_RAWC").is_ok() {
                let probe = anchored.evaluate(0.0);
                log::debug!(
                    "WALLSEAM anchored t=0 at ({:.3},{:.3},{:.3})",
                    probe.x(),
                    probe.y(),
                    probe.z()
                );
            }
            let bbox = circle_bbox(&anchored);
            let domain = (0.0, std::f64::consts::TAU);
            let p_start = ParametricCurve::evaluate(&anchored, domain.0);
            let p_end = ParametricCurve::evaluate(&anchored, domain.1);
            Some(RawCurve {
                curve: EdgeCurve::Circle(anchored),
                bbox,
                t_range: domain,
                p_start,
                p_end,
            })
        }
        remus_math::analytic_intersection::ExactIntersectionCurve::Ellipse(ellipse) => {
            let bbox = ellipse_bbox(ellipse);
            let domain = (0.0, std::f64::consts::TAU);
            let p_start = ParametricCurve::evaluate(ellipse, domain.0);
            let p_end = ParametricCurve::evaluate(ellipse, domain.1);
            Some(RawCurve {
                curve: EdgeCurve::Ellipse(ellipse.clone()),
                bbox,
                t_range: domain,
                p_start,
                p_end,
            })
        }
        _ => None,
    }
}

/// Snap a marched plane×wall section ring onto its plane.
///
/// On a `(Plane, NURBS-wall)` pair a single closed marched NURBS ring is the
/// transverse section — geometrically a circle IN the plane — but the
/// interpolation fit carries the marcher's planarity wobble (~5e-5, the PR
/// #396 fit error). That wobble is fifty times the 1e-6 adjacency key and
/// five hundred times the 1e-7 merge cell, so the wall side's copy of the
/// ring and the slab side's copy quantize to different midpoint cells, never
/// merge, and the cut stays open. Projecting the ring's own samples onto the
/// plane is exact (the plane IS the section), not a tolerance change: the
/// refit interpolates the projected samples, so the ring keeps its shape in
/// the plane and loses only the out-of-plane noise.
///
/// Strict gates — anything else returns the input untouched:
/// - exactly one of the two faces is a `Plane`, the other a NURBS face the
///   exact-rational wall recognizer accepts;
/// - exactly one raw curve, a closed marched `NurbsCurve` (endpoints
///   coincident within linear tolerance);
/// - every one of 25 samples sits within `tol.linear * 100` of the plane
///   (a genuine transverse section hugs it; a grazing contact does not).
#[allow(clippy::items_after_statements)]
fn snap_wall_section_rings_to_plane(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    surf_a: &FaceSurface,
    surf_b: &FaceSurface,
    raw_curves: Vec<RawCurve>,
    tol: Tolerance,
) -> Vec<RawCurve> {
    let [raw] = raw_curves.as_slice() else {
        return raw_curves;
    };
    if !matches!(raw.curve, EdgeCurve::NurbsCurve(_)) {
        return raw_curves;
    }
    if (raw.p_start - raw.p_end).length() >= tol.linear {
        return raw_curves;
    }
    let (normal, d) = match (surf_a, surf_b) {
        (FaceSurface::Plane { normal, d }, FaceSurface::Nurbs(nurbs))
            if super::helpers::rational_cylinder_wall(nurbs, tol).is_some() =>
        {
            (*normal, *d)
        }
        (FaceSurface::Nurbs(nurbs), FaceSurface::Plane { normal, d })
            if super::helpers::rational_cylinder_wall(nurbs, tol).is_some() =>
        {
            (*normal, *d)
        }
        // B24: exhaustive over the `FaceSurface` pair — only a
        // plane×recognized-wall pair admits the ring snap; every
        // other pair returns the input untouched.
        (
            FaceSurface::Plane { .. } | FaceSurface::Nurbs(_),
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_),
        )
        | (
            FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_),
            _,
        ) => return raw_curves,
    };
    // Confirm the ring hugs the plane before touching it: sample the stored
    // curve (not the endpoints alone) so a grazing arc cannot qualify.
    // NOTE: samples are the RAW marched points, whose out-of-plane wobble
    // is exactly what the refit below removes — so the gate must admit the
    // PR #396 fit error (~5e-5), not just `tol.linear`. Anything beyond
    // that is not a transverse section and keeps its previous handling.
    const SNAPS: usize = 25;
    let mut samples = Vec::with_capacity(SNAPS);
    for i in 0..SNAPS {
        #[allow(clippy::cast_precision_loss)]
        let f = i as f64 / SNAPS as f64;
        let t = raw.t_range.0 + (raw.t_range.1 - raw.t_range.0) * f;
        let p = raw.curve.evaluate_with_endpoints(t, raw.p_start, raw.p_end);
        let signed = normal.dot(p - Point3::new(0.0, 0.0, 0.0)) - d;
        if !signed.is_finite() || signed.abs() > 1e-4 {
            return raw_curves;
        }
        samples.push(p - normal * signed);
    }
    // Refit through the projected samples, closed (first point re-appended).
    // `interpolate` passes through every point exactly, so the ring is
    // in-plane to roundoff and keeps its in-plane shape.
    let mut closed = samples.clone();
    if let Some(first) = samples.first() {
        closed.push(*first);
    }
    let Ok(fitted) =
        remus_math::nurbs::fitting::interpolate(&closed, 3.min(closed.len().saturating_sub(1)))
    else {
        return raw_curves;
    };
    // Verify the refit actually hugs the plane: interpolation through
    // projected samples should be exact, but a near-singular sample layout
    // can still wobble. Fail closed (keep the original) over emitting a
    // ring that does not sit in the section plane.
    let verify_domain = fitted.domain();
    for i in 0..=SNAPS {
        #[allow(clippy::cast_precision_loss)]
        let f = i as f64 / SNAPS as f64;
        let t = verify_domain.0 + (verify_domain.1 - verify_domain.0) * f;
        let p = fitted.evaluate(t);
        let signed = normal.dot(p - Point3::new(0.0, 0.0, 0.0)) - d;
        if !signed.is_finite() || signed.abs() > tol.linear {
            return raw_curves;
        }
    }
    let domain = fitted.domain();
    let p_start = fitted.evaluate(domain.0);
    let p_end = fitted.evaluate(domain.1);
    let bbox = nurbs_curve_bbox(&fitted);
    let _ = (topo, fa, fb);
    vec![RawCurve {
        curve: EdgeCurve::NurbsCurve(fitted),
        bbox,
        t_range: domain,
        p_start,
        p_end,
    }]
}

/// Emit every maximal in-both window of an OPEN section with bisected,
/// junction-welded endpoints — the open-curve counterpart of
/// [`emit_closed_curve_windows`], used on pairs with a [`FaceExtent::Nurbs`]
/// extent. Lines are cut by fraction through [`trim_raw_line`] so they keep
/// the convention every other line clip produces; other curves carry the
/// bisected parameter sub-span with its own endpoints, as
/// [`rescue_corner_crossing`] does.
#[allow(clippy::too_many_arguments)]
fn emit_open_curve_windows(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    raw: &RawCurve,
    ext_a: &FaceExtent,
    ext_b: &FaceExtent,
    inb: &[bool],
    n: usize,
    tol: Tolerance,
    junctions: &mut JunctionRegistry,
    out: &mut Vec<RawCurve>,
) {
    let span = raw.t_range.1 - raw.t_range.0;
    #[allow(clippy::cast_precision_loss)]
    let t_at = |i: usize| raw.t_range.0 + span * (i as f64) / (n as f64);
    let point_at = |t: f64| raw_point_at(raw, t);
    // Same anchoring rule as the closed windows: bisect against the
    // margin-free window when a sample certifies it, else keep the margin.
    let strict_inside = |t: f64| {
        let p = point_at(t);
        ext_a.strict_or_deferred(p, 0.0) && ext_b.strict_or_deferred(p, 0.0)
    };
    let lenient_inside = |t: f64| {
        let p = point_at(t);
        ext_a.contains(p) && ext_b.contains(p)
    };
    for (r0, r1) in all_inboth_runs(inb, false) {
        if r1 - r0 < 2 {
            continue;
        }
        // Bracket each end between the outermost sample the chosen predicate
        // certifies and its neighbour beyond. The lenient run can start a
        // sample EARLIER than the strict window does (a sample sitting in the
        // margin band, off the face by less than 1 %), and bisecting from
        // that sample against the strict predicate never moves: every
        // midpoint reads outside and the endpoint stays a whole sample
        // spacing short of the boundary, beyond the junction weld band.
        let strict_first = (r0..=r1).find(|&i| strict_inside(t_at(i)));
        let (inside, i_lo, i_hi): (&dyn Fn(f64) -> bool, usize, usize) = match strict_first {
            Some(first) => (
                &strict_inside,
                first,
                (first..=r1)
                    .rev()
                    .find(|&i| strict_inside(t_at(i)))
                    .unwrap_or(first),
            ),
            None => (&lenient_inside, r0, r1),
        };
        let mut t_lo = t_at(i_lo);
        if i_lo > 0 {
            let (mut out_t, mut in_t) = (t_at(i_lo - 1), t_lo);
            for _ in 0..48 {
                let mid = 0.5 * (out_t + in_t);
                if inside(mid) {
                    in_t = mid;
                } else {
                    out_t = mid;
                }
            }
            t_lo = in_t;
        }
        let mut t_hi = t_at(i_hi);
        if i_hi < n {
            let (mut in_t, mut out_t) = (t_hi, t_at(i_hi + 1));
            for _ in 0..48 {
                let mid = 0.5 * (in_t + out_t);
                if inside(mid) {
                    in_t = mid;
                } else {
                    out_t = mid;
                }
            }
            t_hi = in_t;
        }
        if t_hi <= t_lo || span == 0.0 {
            continue;
        }
        // A bisected end sits on the sampled OUTLINE, which undercuts a
        // curved boundary edge by up to its chord sagitta (a 16-segment
        // r=3 rim: 0.03) — past the junction weld band, so the endpoint
        // would never reach the rim. Pull it onto the true boundary curve
        // within that sagitta first; the snap then refines along the curve
        // to its exact crossing with the partner surface. The parameter
        // follows the point: the section reader hands back the welded
        // vertex only when the curve evaluates within 1e-5 of it. An end
        // that is the raw curve's own end (no bisection) stays where it is.
        let sagitta = ext_a.outline_sagitta().max(ext_b.outline_sagitta());
        let refine_end = |t: f64| -> (f64, Point3) {
            let p = point_at(t);
            if sagitta <= 0.0 {
                return (t, p);
            }
            let Some(q) =
                snap_to_boundary_junction_band(topo, fa, fb, p, tol, sagitta + tol.linear * 10.0)
            else {
                return (t, p);
            };
            (nearest_parameter(raw, q, t, span / (n as f64)), q)
        };
        let (t_lo, p_lo) = if i_lo > 0 {
            refine_end(t_lo)
        } else {
            (t_lo, point_at(t_lo))
        };
        let (t_hi, p_hi) = if i_hi < n {
            refine_end(t_hi)
        } else {
            (t_hi, point_at(t_hi))
        };
        if t_hi <= t_lo {
            continue;
        }
        let piece = if matches!(raw.curve, EdgeCurve::Line) {
            trim_raw_line(
                raw,
                (t_lo - raw.t_range.0) / span,
                (t_hi - raw.t_range.0) / span,
                tol,
            )
        } else {
            let samples = (0..=16).map(|k| point_at(t_lo + (t_hi - t_lo) * f64::from(k) / 16.0));
            Some(RawCurve {
                curve: raw.curve.clone(),
                bbox: Aabb3::from_points(samples),
                t_range: (t_lo, t_hi),
                p_start: p_lo,
                p_end: p_hi,
            })
        };
        let Some(mut piece) = piece else {
            continue;
        };
        piece.p_start = junctions.resolve(topo, fa, fb, piece.p_start, tol);
        piece.p_end = junctions.resolve(topo, fa, fb, piece.p_end, tol);
        if (piece.p_start - piece.p_end).length() > tol.linear * 10.0 {
            out.push(piece);
        }
    }
}

/// Does this LINE section meet the two faces only along a measure-zero
/// contact, leaving the curved partner's material entirely on one side?
///
/// A cylinder set tangent to a box's vertical CORNER edge cuts each adjoining
/// wall plane in two lines, and the one riding that wall's rim IS the box
/// edge. Nothing about it is a crossing — the box material beside it lies
/// outside the cylinder, so the faces share zero area. Kept, it splits the
/// cylinder wall into two sub-faces, the tangent line ends up shared by four
/// faces (both walls plus both cylinder halves), the manifold gate rejects the
/// GFA result, and the fuse mesh-falls-back to hundreds of planar facets. This
/// is the open-curve sibling of the closed-section margin-band veto in
/// [`restrict_curves_to_faces`].
///
/// TWO conditions must both hold, and each blocks a different wrong answer:
///
/// 1. The line RIDES the plane face's rim. A line crossing the face INTERIOR
///    bounds a genuine overlap however thin, so it is never a graze.
/// 2. Stepping off the line into the face's own interior finds NO material
///    inside the curved surface, at any offset on a ladder of them.
///
/// Neither alone is enough. Rim-riding alone would veto a bore breaking
/// through exactly at a wall's rim, which is a real crossing — condition (2)
/// keeps that section. The inside-probe alone would veto a boss overhanging a
/// wall by ~1e-7, where the lens is so thin that every probe lands within
/// `tol.linear` of the cylinder and nothing reads as inside — condition (1)
/// keeps that section by never letting the probe judge an interior line. The
/// offset LADDER earns its place for the same reason: one coarse step
/// overshoots a thin lens entirely, one fine step sits too close to the
/// surface to resolve.
///
/// Gated to a plane × analytic pair. Plane × plane section lines are the
/// coincident-edge contacts `link_existing` turns into `CommonBlock`s, and a
/// NURBS partner has no cheap reliable inside test.
fn line_section_is_tangency_graze(
    raw: &RawCurve,
    ext_a: &FaceExtent,
    ext_b: &FaceExtent,
    tol: Tolerance,
) -> bool {
    let (plane, surface) = match (ext_a, ext_b) {
        (plane @ FaceExtent::Plane { .. }, FaceExtent::Analytic { surface, .. })
        | (FaceExtent::Analytic { surface, .. }, plane @ FaceExtent::Plane { .. }) => {
            (plane, surface)
        }
        _ => return false,
    };
    let FaceExtent::Plane {
        frame, poly, holes, ..
    } = plane
    else {
        return false;
    };
    if !surface.is_analytic() {
        return false;
    }

    // The line in the plane's own 2D frame. `p_start`/`p_end` are the trimmed
    // endpoints and are used directly: a section line's `t_range` is in the
    // line's own arc-length parameterization, while `evaluate_with_endpoints`
    // lerps a Line on a NORMALIZED t, so feeding it the range would overshoot
    // by the line's length.
    let (a, b) = (frame.project(raw.p_start), frame.project(raw.p_end));
    let (dx, dy) = (b.x() - a.x(), b.y() - a.y());
    let len = dx.hypot(dy);
    if !len.is_finite() || len <= tol.linear {
        return false;
    }
    // In-plane normal to the section line.
    let (nx, ny) = (-dy / len, dx / len);

    let in_face = |uv: remus_math::vec::Point2| -> bool {
        crate::builder::classify_2d::point_in_polygon_2d(uv, poly)
            && !holes
                .iter()
                .any(|h| crate::builder::classify_2d::point_in_polygon_2d(uv, h))
    };

    let min_dim = plane.min_dimension();
    // Probe away from the endpoints, which sit on the rim where a face corner
    // can push a flank probe outside the polygon at every offset.
    let fractions = [0.25_f64, 0.5, 0.75];

    // PRECONDITION: the line must RIDE the plane face's rim. A section line
    // running through the face INTERIOR bounds a genuine crossing no matter
    // how thin the lens is — and a thin lens is precisely where the
    // inside-probe below runs out of resolution: a boss overhanging a wall by
    // 1e-7 puts every probe within `tol.linear` of the cylinder, so nothing
    // reads as "inside" and the veto would drop a section that must split the
    // boss wall. Demanding the rim first keeps that blind spot away from
    // interior crossings entirely.
    let rim_band = (min_dim * 1e-6).max(tol.linear * 1e3);
    let rides_rim = fractions.iter().all(|&f| {
        let uv = remus_math::vec::Point2::new(a.x() + dx * f, a.y() + dy * f);
        let to_outer = point_to_polygon_dist(uv, poly);
        let to_hole = holes
            .iter()
            .map(|h| point_to_polygon_dist(uv, h))
            .fold(f64::INFINITY, f64::min);
        to_outer.min(to_hole) <= rim_band
    });
    if !rides_rim {
        return false;
    }

    let offsets = [1e-2, 1e-4, 1e-6].map(|f| (min_dim * f).max(tol.linear * 10.0));
    let mut reached_face_interior = false;
    for f in fractions {
        let (mx, my) = (a.x() + dx * f, a.y() + dy * f);
        for off in offsets {
            for side in [1.0_f64, -1.0] {
                let uv = remus_math::vec::Point2::new(mx + nx * off * side, my + ny * off * side);
                if !in_face(uv) {
                    continue;
                }
                reached_face_interior = true;
                if point_is_inside_surface(surface, frame.evaluate(uv.x(), uv.y()), tol) {
                    return false;
                }
            }
        }
    }
    // A line whose flanks never land in the face interior at any offset (it
    // runs outside the trimmed region, or along a sliver too thin to probe)
    // is not something this test can judge — leave it to the downstream clip.
    reached_face_interior
}

/// Is `p` on the material side of a closed analytic surface — inside the
/// cylinder/cone tube, the sphere, or the torus ring — by more than tolerance?
///
/// Analytic normals all point outward, so the sign of the offset from the
/// projected foot point along the normal gives the side. Face orientation is
/// deliberately not consulted: the question is which side of the SURFACE the
/// point is on, which is the same whether the face bounds a boss or a bore.
fn point_is_inside_surface(surface: &FaceSurface, p: Point3, tol: Tolerance) -> bool {
    let Some((u, v)) = surface.project_point(p) else {
        return false;
    };
    let Some(foot) = surface.evaluate(u, v) else {
        return false;
    };
    let signed = (p - foot).dot(surface.normal(u, v));
    signed.is_finite() && signed < -tol.linear
}

/// Whether a closed plane × torus section meets a straight boundary edge of
/// its planar face at a point inside both faces' boxes `bb_a` and `bb_b`.
///
/// The point is a resolved crossing of the edge's line with the torus
/// ([`analytic_intersection::intersect_line_torus_contacts`]), within the
/// edge, and within the coarse branch distance [`trim_torus_oval_to_box_face`]
/// uses of the sampled `raw` curve, so it is a point of this section, not of
/// another branch on the same plane. Only a `Torus` × `Plane` pair and a
/// closed non-`Line` section are read; anything else answers `false`.
#[allow(clippy::too_many_arguments)]
fn torus_oval_boundary_witness(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    surf_a: &FaceSurface,
    surf_b: &FaceSurface,
    raw: &RawCurve,
    bb_a: Aabb3,
    bb_b: Aabb3,
) -> bool {
    if matches!(raw.curve, EdgeCurve::Line) || (raw.p_start - raw.p_end).length() > 1e-6 {
        return false;
    }
    let (torus, plane_face) = match (surf_a, surf_b) {
        (FaceSurface::Torus(t), FaceSurface::Plane { .. }) => (t, fb),
        (FaceSurface::Plane { .. }, FaceSurface::Torus(t)) => (t, fa),
        // B24: exhaustive over the `FaceSurface` pair — only a torus × plane
        // pair is read here.
        (
            FaceSurface::Plane { .. },
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_),
        )
        | (
            FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_),
            _,
        )
        | (
            FaceSurface::Torus(_),
            FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_),
        ) => return false,
    };
    let Ok(face) = topo.face(plane_face) else {
        return false;
    };
    let Ok(wire) = topo.wire(face.outer_wire()) else {
        return false;
    };
    let on_oval_tol = torus.minor_radius() * 0.1;
    for oe in wire.edges() {
        let Ok(edge) = topo.edge(oe.edge()) else {
            return false;
        };
        let EdgeCurve::Line = edge.curve() else {
            continue;
        };
        let (Ok(start), Ok(end)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
            return false;
        };
        let (s, dir) = (start.point(), end.point() - start.point());
        for contact in analytic_intersection::intersect_line_torus_contacts(torus, s, dir) {
            if !contact.resolved || !(0.0..=1.0).contains(&contact.t) {
                continue;
            }
            let p = s + dir * contact.t;
            if !(bb_a.contains_point(p) && bb_b.contains_point(p)) {
                continue;
            }
            let near = (0..=128).any(|i| {
                let t = raw.t_range.0 + (raw.t_range.1 - raw.t_range.0) * f64::from(i) / 128.0;
                (raw_point_at(raw, t) - p).length() < on_oval_tol
            });
            if near {
                return true;
            }
        }
    }
    false
}

/// Trim a plane×torus oval to its EXACT in-box arc at the box-edge∩torus
/// crossings (the analogue of box∩sphere's `emit_split_circle_arcs`, for a
/// marched torus oval instead of a `Circle`).
///
/// Gated: fires only when one face is a `Torus`, the partner is a `Plane` whose
/// outer wire is all straight `Line` edges (a box wall), and `raw` is a CLOSED
/// non-`Line` oval. Returns:
/// - `Some(arc)` — the single in-box arc, with its endpoints SNAPPED to the
///   exact box-edge∩torus crossings so the adjacent box wall (trimmed against
///   the same edge) shares those vertices and the notch is watertight.
/// - `Some(vec![raw])` — the oval lies wholly inside the box face (no boundary
///   crossing): keep it whole.
/// - `None` — not this case, or a box edge has an unresolved contact with
///   the oval (it is tangent to it, or crosses it twice closer together
///   than the edge's parameter resolves: no certified crossing to split
///   at); the caller's sample-clip handles it.
///
/// The crossings are the resolved contacts of
/// `intersect_line_torus_contacts`: each a certified simple root on the
/// edge, alone in its window, to a few units in its last place. Two
/// crossings of one edge are separate points whenever the edge's parameter
/// holds them in disjoint windows (two `f64` values between them); they
/// share a vertex only within the dedup distance below.
///
/// The kept arc is the one whose midpoint is inside the box-face polygon (the
/// outer arc that wraps most of the tube), not the inner fragment a contiguous
/// sample run would wrongly keep on a mirror-asymmetric marcher parameterisation.
///
/// A kept arc whose two ends lie on straight edges of the box face bounds a
/// lens between itself and those edges, as thick as the arc's farthest
/// distance from them ([`lens_thickness`]; B266: a torus notch on a box
/// edge, whole or split into collinear pieces). An unreadable arc is
/// refused. Read against
/// the section tolerance model ([`crate::section_tolerance`]):
///
/// - within the model's `band` the lens is the edge, to tolerance: the arc
///   is dropped (an oval all of whose arcs are dropped gives `Some(vec![])`);
/// - thinner than its `separate` distance, the arc and the edge are distinct
///   curves that later stages may weld into one, so no partition of the face
///   is certain: [`AlgoError::IntersectionFailed`] refuses the section by
///   name rather than let a weld drop the notch from a valid solid;
/// - thicker, the arc is kept.
///
/// # Errors
///
/// [`AlgoError::IntersectionFailed`] for a lens thinner than the separation
/// distance, as above.
#[allow(clippy::too_many_arguments)]
fn trim_torus_oval_to_box_face(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    surf_a: &FaceSurface,
    surf_b: &FaceSurface,
    raw: &RawCurve,
    ext_a: &FaceExtent,
    ext_b: &FaceExtent,
    tol: Tolerance,
) -> Result<Option<Vec<RawCurve>>, AlgoError> {
    let Some(groups) = torus_oval_box_arcs(topo, fa, fb, surf_a, surf_b, raw, ext_a, ext_b, tol)
    else {
        return Ok(None);
    };
    // `torus_oval_box_arcs` answers only for a torus × plane pair.
    let (torus, plane_face) = if let FaceSurface::Torus(t) = surf_a {
        (t, fb)
    } else if let FaceSurface::Torus(t) = surf_b {
        (t, fa)
    } else {
        return Ok(Some(groups.into_iter().flatten().collect()));
    };
    let coord = (torus.center() - Point3::new(0.0, 0.0, 0.0)).length()
        + torus.major_radius().abs()
        + torus.minor_radius().abs();
    let model = crate::section_tolerance::SectionTolerance::at(tol.linear, coord);
    let face = topo.face(plane_face)?;
    let mut lines = Vec::new();
    for oe in topo.wire(face.outer_wire())?.edges() {
        let edge = topo.edge(oe.edge())?;
        if matches!(edge.curve(), EdgeCurve::Line) {
            lines.push((
                topo.vertex(edge.start())?.point(),
                topo.vertex(edge.end())?.point(),
            ));
        }
    }
    let mut kept = Vec::new();
    let mut dropped = false;
    for group in groups {
        let (Some(first), Some(last)) = (group.first(), group.last()) else {
            continue;
        };
        match lens_thickness(&group, first.p_start, last.p_end, &lines, model) {
            LensReading::Off => {}
            LensReading::Unreadable => {
                return Err(AlgoError::IntersectionFailed(format!(
                    "plane × torus section on face {plane_face:?}: the arc between \
                     {:?} and {:?} cannot be read against the box edges",
                    first.p_start, last.p_end
                )));
            }
            LensReading::Thickness(thickness) if thickness <= model.band => {
                dropped = true;
                continue;
            }
            LensReading::Thickness(thickness) if thickness < model.separate => {
                return Err(AlgoError::IntersectionFailed(format!(
                    "plane × torus section on face {plane_face:?}: the arc between \
                     {:?} and {:?} runs at most {thickness:e} from the box edges they \
                     lie on, inside the separation distance {:e}",
                    first.p_start, last.p_end, model.separate
                )));
            }
            LensReading::Thickness(_) => {}
        }
        kept.extend(group);
    }
    if kept.is_empty() {
        return Ok(dropped.then(Vec::new));
    }
    Ok(Some(kept))
}

/// What [`lens_thickness`] read of a kept arc against the straight edges of
/// its face's outline.
#[derive(Clone, Copy, Debug, PartialEq)]
enum LensReading {
    /// An end of the arc lies on no straight edge: the arc bounds no lens
    /// with the outline's straight edges.
    Off,
    /// The arc's largest distance from the edges its ends lie on.
    Thickness(f64),
    /// A reading of an end or a sample was not finite: no thickness can be
    /// certified, so the caller refuses.
    Unreadable,
}

/// How far the arc made of `pieces`, from `start` to `end`, runs from the
/// straight edges `lines` of the face's outer wire that its ends lie on
/// (within `model.band`).
///
/// The arc is read against those edges only, never against an unrelated
/// edge that happens to lie nearer (re-check of #1867: on a face thinner
/// than the lens, the far side's edge read a `1.5e-7` lens as `9.5e-8`):
///
/// - when an edge holding `start` and an edge holding `end` are collinear
///   (each within the band of the other's line, as the pieces of a split
///   edge are), the distance is to that supporting line;
/// - otherwise (an arc cutting off a corner between two edges), it is to
///   the nearer of the two edges as segments.
///
/// The distance is the largest over 64 samples of each piece, its ends
/// included. Any non-finite reading, of an end or of a sample, answers
/// [`LensReading::Unreadable`].
fn lens_thickness(
    pieces: &[RawCurve],
    start: Point3,
    end: Point3,
    lines: &[(Point3, Point3)],
    model: crate::section_tolerance::SectionTolerance,
) -> LensReading {
    let finite = |p: Point3| p.x().is_finite() && p.y().is_finite() && p.z().is_finite();
    if !(finite(start) && finite(end)) {
        return LensReading::Unreadable;
    }
    // Non-degenerate edges only: a zero-length one has no line.
    let edges: Vec<(Point3, Point3)> = lines
        .iter()
        .copied()
        .filter(|&(a, b)| {
            let len = (b - a).length();
            len.is_finite() && len > 0.0
        })
        .collect();
    let to_segment = |p: Point3, (a, b): (Point3, Point3)| -> f64 {
        let dir = b - a;
        let t = ((p - a).dot(dir) / dir.dot(dir)).clamp(0.0, 1.0);
        (p - (a + dir * t)).length()
    };
    let to_line = |p: Point3, (a, b): (Point3, Point3)| -> f64 {
        let dir = b - a;
        (p - a).cross(dir).length() / dir.length()
    };
    let holding = |p: Point3| -> Vec<(Point3, Point3)> {
        edges
            .iter()
            .copied()
            .filter(|&edge| to_segment(p, edge) <= model.band)
            .collect()
    };
    let (at_start, at_end) = (holding(start), holding(end));
    if at_start.is_empty() || at_end.is_empty() {
        return LensReading::Off;
    }
    let collinear = |s: (Point3, Point3), e: (Point3, Point3)| {
        to_line(e.0, s) <= model.band
            && to_line(e.1, s) <= model.band
            && to_line(s.0, e) <= model.band
            && to_line(s.1, e) <= model.band
    };
    let line = at_start
        .iter()
        .find(|&&s| at_end.iter().any(|&e| collinear(s, e)))
        .copied();
    // Distance of `p` from what the arc's ends lie on.
    let reading = |p: Point3| -> f64 {
        line.map_or_else(
            || {
                let nearest_start = at_start.iter().map(|&s| to_segment(p, s));
                let nearest_end = at_end.iter().map(|&e| to_segment(p, e));
                nearest_start
                    .chain(nearest_end)
                    .fold(f64::INFINITY, f64::min)
            },
            |line| to_line(p, line),
        )
    };
    let mut thickness = 0.0_f64;
    for piece in pieces {
        for i in 0..=64 {
            let t =
                (piece.t_range.1 - piece.t_range.0).mul_add(f64::from(i) / 64.0, piece.t_range.0);
            let p = raw_point_at(piece, t);
            // `f64::min` drops a NaN, so a sample is checked itself.
            let d = if finite(p) { reading(p) } else { f64::NAN };
            if !d.is_finite() {
                return LensReading::Unreadable;
            }
            thickness = thickness.max(d);
        }
    }
    LensReading::Thickness(thickness)
}

/// Which of the sorted oval parameters `fracs` of a section's crossings
/// [`torus_oval_box_arcs`] settles by a closest-point search: on a
/// straight-edged face, the crossings next to a gap shorter than 64 dense
/// steps `dense_step` (the last gap wraps past the oval's seam). Every
/// other crossing, and every crossing on a disk cap, keeps its dense
/// parameter.
fn marks_to_settle(fracs: &[f64], dense_step: f64, straight_box: bool) -> Vec<bool> {
    let n = fracs.len();
    if !straight_box || n < 2 {
        return vec![false; n];
    }
    // `short[i]`: the gap from crossing `i` to the next one.
    let short: Vec<bool> = (0..n)
        .map(|i| {
            let gap = fracs
                .get(i + 1)
                .map_or(fracs[0] + 1.0 - fracs[i], |next| next - fracs[i]);
            gap < 64.0 * dense_step
        })
        .collect();
    (0..n).map(|i| short[i] || short[(i + n - 1) % n]).collect()
}

/// The in-box arcs of [`trim_torus_oval_to_box_face`], each as the one or
/// two pieces it is emitted in.
#[allow(clippy::too_many_arguments)]
fn torus_oval_box_arcs(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    surf_a: &FaceSurface,
    surf_b: &FaceSurface,
    raw: &RawCurve,
    ext_a: &FaceExtent,
    ext_b: &FaceExtent,
    tol: Tolerance,
) -> Option<Vec<Vec<RawCurve>>> {
    // Identify the torus face/surface and the box (plane) face; the oval must be
    // a closed non-Line curve.
    if matches!(raw.curve, EdgeCurve::Line) {
        return None;
    }
    if (raw.p_start - raw.p_end).length() > 1e-6 {
        return None; // open curve — not a closed oval
    }
    let (torus, plane_face, plane_ext) = match (surf_a, surf_b) {
        (FaceSurface::Torus(t), FaceSurface::Plane { .. }) => (t, fb, ext_b),
        (FaceSurface::Plane { .. }, FaceSurface::Torus(t)) => (t, fa, ext_a),
        // B24: exhaustive over the `FaceSurface` pair — only a
        // torus×plane pair admits the oval trim; every other pair
        // defers to the sample-clip path.
        (
            FaceSurface::Plane { .. },
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_),
        )
        | (
            FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_),
            _,
        )
        | (
            FaceSurface::Torus(_),
            FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_),
        ) => return None,
    };
    let _ = ext_a;
    let _ = ext_b;

    // The box face's straight boundary edges (its rectangle sides) — or, for
    // a disk cap (a frustum/cylinder end face: outer wire all circle arcs, no
    // holes), its rim arcs.
    let face = topo.face(plane_face).ok()?;
    let wire = topo.wire(face.outer_wire()).ok()?;
    let mut box_edges: Vec<(Point3, Point3)> = Vec::new();
    let mut rim_arcs: Vec<(remus_math::curves::Circle3D, (f64, f64))> = Vec::new();
    for oe in wire.edges() {
        let e = topo.edge(oe.edge()).ok()?;
        match e.curve() {
            EdgeCurve::Line => {
                let s = topo.vertex(e.start()).ok()?.point();
                let en = topo.vertex(e.end()).ok()?.point();
                box_edges.push((s, en));
            }
            EdgeCurve::Circle(circle) => {
                rim_arcs.push((circle.clone(), e.strict_domain().ok()?));
            }
            // B24: exhaustive over `EdgeCurve` — only straight box sides and
            // circular cap rims have an exact torus crossing here; any other
            // boundary defers to the sample-clip path.
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return None,
        }
    }
    let straight_box = rim_arcs.is_empty() && box_edges.len() >= 3;
    let disk_cap = box_edges.is_empty() && !rim_arcs.is_empty() && face.inner_wires().is_empty();
    if !straight_box && !disk_cap {
        return None; // mixed or degenerate outline — defer
    }

    // Branch membership uses a coarse sampled distance, whose spacing scales
    // with the tube. A fixed length merges small branches or misses crossings
    // on large ones; the emitted fit is separately checked at linear tolerance.
    let on_oval_tol = torus.minor_radius() * 0.1;
    let dedup_tol = tol.linear * 100.0;
    let mut crossings: Vec<Point3> = Vec::new();
    for &(s, en) in &box_edges {
        let dir = en - s;
        let len = dir.length();
        if len < tol.linear {
            continue;
        }
        for contact in analytic_intersection::intersect_line_torus_contacts(torus, s, dir) {
            // Off the edge segment, by the whole window the contact's roots
            // may occupy.
            if contact.t_hi < -1e-6 || contact.t_lo > 1.0 + 1e-6 {
                continue;
            }
            let placed =
                contact.t.is_finite() && contact.t_lo.is_finite() && contact.t_hi.is_finite();
            if !contact.resolved && !placed {
                // A line the solve could not settle: its window is open and
                // it has no point to hold against the oval. Reading "on a
                // different branch" from a point that is not there would
                // drop a crossing, so leave the oval to the sample clip.
                return None;
            }
            let t = contact.t;
            let p = s + dir * t;
            // Must lie on the oval (the marched NURBS), else it's a crossing of
            // a DIFFERENT oval branch on this plane.
            let mut min_d = f64::MAX;
            for i in 0..=128 {
                let tt = raw.t_range.0 + (raw.t_range.1 - raw.t_range.0) * f64::from(i) / 128.0;
                min_d = min_d.min(
                    (raw.curve
                        .evaluate_with_endpoints(tt, raw.p_start, raw.p_end)
                        - p)
                        .length(),
                );
            }
            let on_oval = min_d < on_oval_tol;
            if on_oval && !contact.resolved {
                // The edge is tangent to the oval, or meets it where the
                // arithmetic cannot separate the roots, or crosses it twice
                // where the edge's own parameter cannot hold the crossings
                // in separate windows (`contact.roots >= 2`). `p` is a
                // point of the contact's window, not a crossing, so it is
                // no exact split point. Leave the oval to the sample clip.
                return None;
            }
            if on_oval && !crossings.iter().any(|c| (*c - p).length() < dedup_tol) {
                crossings.push(p);
            }
        }
    }

    // Disk cap: the rim arcs must share ONE circle, so "inside the face" is
    // exactly "inside that circle" — the sampled plane extent carries a
    // margin band wider than the sliver an oval can bulge past a rim (the
    // B39 unit cell's base-cap oval leaves its r=1.5 rim by only ~0.03), so
    // it cannot pick the kept arcs here.
    let rim = if disk_cap {
        let (first, _) = &rim_arcs[0];
        let same_circle = rim_arcs.iter().all(|(c, _)| {
            (c.center() - first.center()).length() <= tol.linear * 100.0
                && (c.radius() - first.radius()).abs() <= tol.linear * 100.0
        });
        if !same_circle {
            return None;
        }
        Some((first.center(), first.radius()))
    } else {
        None
    };
    // Rim ∩ torus crossings, exact to roundoff: the torus implicit changes
    // sign along the rim at every transversal crossing, so bracket it on a
    // dense angle grid and bisect. The oval and the rim both lie in the cap
    // plane, so a rim point on the torus is on the plane×torus section — the
    // SAME point the partner wall section (torus × frustum/cylinder wall,
    // marched onto the wall's rim band edge) ends on, so the composite
    // pierce loop chains through it (B39).
    let torus_implicit = |p: Point3| -> f64 {
        let d = p - torus.center();
        let axial = d.dot(torus.z_axis());
        let radial = (d - torus.z_axis() * axial).length() - torus.major_radius();
        radial.mul_add(radial, axial * axial) - torus.minor_radius() * torus.minor_radius()
    };
    for (circle, (t0, t1)) in &rim_arcs {
        const RIM_SAMPLES: u32 = 720;
        let at = |t: f64| ParametricCurve::evaluate(circle, t);
        let mut prev_t = *t0;
        let mut prev_in = torus_implicit(at(prev_t)) < 0.0;
        for i in 1..=RIM_SAMPLES {
            let t = (t1 - t0).mul_add(f64::from(i) / f64::from(RIM_SAMPLES), *t0);
            let inside = torus_implicit(at(t)) < 0.0;
            if inside != prev_in {
                let (mut lo, mut hi) = (prev_t, t);
                for _ in 0..80 {
                    let mid = f64::midpoint(lo, hi);
                    if (torus_implicit(at(mid)) < 0.0) == prev_in {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                let p = at(f64::midpoint(lo, hi));
                let mut min_d = f64::MAX;
                for j in 0..=128 {
                    let tt = raw.t_range.0 + (raw.t_range.1 - raw.t_range.0) * f64::from(j) / 128.0;
                    min_d = min_d.min(
                        (raw.curve
                            .evaluate_with_endpoints(tt, raw.p_start, raw.p_end)
                            - p)
                            .length(),
                    );
                }
                if min_d < on_oval_tol && !crossings.iter().any(|c| (*c - p).length() < dedup_tol) {
                    crossings.push(p);
                }
            }
            prev_t = t;
            prev_in = inside;
        }
    }
    let inside_face = |p: Point3| -> bool {
        rim.map_or_else(|| plane_ext.contains(p), |(c, r)| (p - c).length() < r)
    };

    // No boundary crossing: the oval is wholly inside (or outside) the box face.
    if crossings.is_empty() {
        // Inside → keep whole; outside → the caller's sample-clip drops it.
        let mid = raw
            .curve
            .evaluate_with_endpoints(0.5, raw.p_start, raw.p_end);
        return if inside_face(mid) {
            Some(vec![vec![raw.clone()]])
        } else {
            None
        };
    }
    // A single tangential crossing never splits the oval into a kept arc.
    if crossings.len() < 2 {
        return None;
    }

    // Find each crossing's parameter on the closed oval (densest sample).
    let n_dense = 1024usize;
    let oval_at = |frac: f64| -> Point3 {
        let tt = raw.t_range.0 + (raw.t_range.1 - raw.t_range.0) * frac;
        raw.curve
            .evaluate_with_endpoints(tt, raw.p_start, raw.p_end)
    };
    let frac_of = |p: Point3| -> f64 {
        let mut best_f = 0.0;
        let mut best_d = f64::MAX;
        for i in 0..=n_dense {
            #[allow(clippy::cast_precision_loss)]
            let f = i as f64 / n_dense as f64;
            let d = (oval_at(f) - p).length();
            if d < best_d {
                best_d = d;
                best_f = f;
            }
        }
        best_f
    };
    let mut marks: Vec<(f64, Point3)> = crossings.iter().map(|&p| (frac_of(p), p)).collect();
    marks.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    if marks.len() < 2 {
        return None;
    }
    // A dense parameter can miss its crossing by half a dense step, on
    // either side, and the arc below is re-sampled at a 48th of the span
    // between two parameters. Between crossings fewer than about 48 dense
    // steps apart the first or last re-sample can then lie past its
    // crossing, and the refit through the exact crossing folds back on
    // itself; two crossings a few steps apart get the same or neighbouring
    // samples, and the arc runs round the whole oval (B266: a notch 3e-7 to
    // 1e-5 deep enters the box face for 2e-3 to 1.3e-2 of a 2.2 oval, one to
    // six steps). On a straight-edged face, settle the parameter of each
    // crossing next to such a gap to the closest point of the oval within a
    // step of the dense one ([`marks_to_settle`]). Every other crossing, and
    // every crossing on a disk cap, keeps its dense parameter.
    #[allow(clippy::cast_precision_loss)]
    let dense_step = 1.0 / n_dense as f64;
    let fracs: Vec<f64> = marks.iter().map(|m| m.0).collect();
    let settle = marks_to_settle(&fracs, dense_step, straight_box);
    if settle.contains(&true) {
        let distance = |f: f64, p: Point3| (oval_at(f.rem_euclid(1.0)) - p).length();
        for ((frac, p), _) in marks.iter_mut().zip(&settle).filter(|(_, s)| **s) {
            // Golden-section search on the closest-point distance, which is
            // unimodal this close to a crossing the oval passes through.
            let golden = 0.5 * (5.0_f64.sqrt() - 1.0);
            let (mut lo, mut hi) = (*frac - dense_step, *frac + dense_step);
            let mut x1 = hi - golden * (hi - lo);
            let mut x2 = lo + golden * (hi - lo);
            let (mut d1, mut d2) = (distance(x1, *p), distance(x2, *p));
            for _ in 0..80 {
                if d1 <= d2 {
                    hi = x2;
                    x2 = x1;
                    d2 = d1;
                    x1 = hi - golden * (hi - lo);
                    d1 = distance(x1, *p);
                } else {
                    lo = x1;
                    x1 = x2;
                    d1 = d2;
                    x2 = lo + golden * (hi - lo);
                    d2 = distance(x2, *p);
                }
            }
            *frac = f64::midpoint(lo, hi).rem_euclid(1.0);
        }
        marks.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    }

    // For each arc between consecutive crossings (wrapping the closed oval), the
    // kept arc has its interior midpoint inside the box face. Re-sample that arc
    // (walking the closed oval the correct way) and fit a FRESH NURBS whose
    // endpoints are the EXACT box-edge crossings — so the adjacent box wall
    // shares those vertices. Re-sampling avoids out-of-domain clamped-NURBS
    // evaluation on a wrapping arc.
    let sample_arc = |f0: f64, f1: f64| -> Vec<Point3> {
        // Walk f0 -> f1 forward on the closed oval (wrapping past 1.0).
        let span = if f1 >= f0 { f1 - f0 } else { f1 + 1.0 - f0 };
        let steps = 48usize;
        (0..=steps)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let f = (f0 + span * (i as f64 / steps as f64)).rem_euclid(1.0);
                oval_at(f)
            })
            .collect()
    };
    // Collect ALL in-box arcs (the oval may cross the box face's boundary into
    // MORE than one in-box interval — e.g. a plane cut that enters the box face
    // twice — and each is a valid section; keeping only the longest would drop
    // the others and leave incomplete walls). Each arc spans between two
    // consecutive boundary crossings whose mid-arc point is inside the box face.
    let mut arc_point_sets: Vec<Vec<Point3>> = Vec::new();
    for i in 0..marks.len() {
        let (f0, p0) = marks[i];
        let (f1, p1) = marks[(i + 1) % marks.len()];
        let mut pts = sample_arc(f0, f1);
        if pts.len() < 4 {
            continue;
        }
        if !inside_face(pts[pts.len() / 2]) {
            continue;
        }
        let last = pts.len() - 1;
        pts[0] = p0;
        pts[last] = p1;
        arc_point_sets.push(pts);
    }
    if arc_point_sets.is_empty() {
        return None;
    }

    // Emit each kept in-box arc ALWAYS SPLIT at its midpoint into two sub-arcs
    // with a distinct middle vertex. Each kept arc shares BOTH its endpoints (the
    // box-edge∩torus crossings) with the partner box-wall edge that closes the
    // same notch-wall lens — a straight box Line for the inner (x=6) wall, the
    // partner arc for the y-walls. The endpoint-pair-keyed `merge_duplicate_edges`
    // (unchanged, gridfinity-load-bearing) would collapse any two co-endpoint
    // edges, degenerating the wall into a one-edge face. The midpoint vertex
    // breaks that: no two edges of the lens then share BOTH endpoints. The split
    // arc is emitted as ONE shared FF section, so BOTH consumers — the kept
    // toroidal band and the box-wall sub-face — see the same midpoint vertex and
    // stay watertight. Geometry is unchanged (the two halves retrace the arc).
    // Refitting sampled ovals preserves their interpolation error unless the
    // samples are first corrected onto both supports. Refine only spans whose
    // interior residual still exceeds the operation's length tolerance.
    let FaceSurface::Plane { normal, d } = topo.face(plane_face).ok()?.surface() else {
        return None;
    };
    let residual = |point: Point3| {
        let (u, v) = torus.project_point(point);
        (point - torus.evaluate(u, v))
            .length()
            .max((normal.dot(point - Point3::new(0.0, 0.0, 0.0)) - d).abs())
    };
    let correct = |mut point: Point3| -> Option<Point3> {
        for _ in 0..16 {
            let (u, v) = torus.project_point(point);
            let on_torus = torus.evaluate(u, v);
            let n = torus.normal(u, v);
            let a = n.dot(point - on_torus);
            let b = normal.dot(point - Point3::new(0.0, 0.0, 0.0)) - d;
            if residual(point) <= tol.linear * 0.01 {
                return Some(point);
            }
            let dot = n.dot(*normal);
            let det = 1.0 - dot * dot;
            if det <= 1e-12 {
                return None;
            }
            point = point - n * ((a - dot * b) / det) - *normal * ((b - dot * a) / det);
        }
        (residual(point) <= tol.linear * 0.01).then_some(point)
    };
    let fit = |seg: &[Point3]| -> Option<RawCurve> {
        let mut points = seg
            .iter()
            .copied()
            .map(correct)
            .collect::<Option<Vec<_>>>()?;
        for _ in 0..9 {
            let curve =
                remus_math::nurbs::fitting::interpolate(&points, 3.min(points.len() - 1)).ok()?;
            let mut parameters = vec![0.0];
            for pair in points.windows(2) {
                parameters.push(parameters[parameters.len() - 1] + (pair[1] - pair[0]).length());
            }
            let total = *parameters.last()?;
            if total <= tol.linear {
                return None;
            }
            for value in &mut parameters {
                *value /= total;
            }
            let mut refined = Vec::with_capacity(points.len() * 2);
            let mut passed = true;
            for (index, range) in parameters.windows(2).enumerate() {
                refined.push(points[index]);
                let bad = [0.25, 0.5, 0.75].into_iter().any(|fraction| {
                    residual(curve.evaluate(range[0] + (range[1] - range[0]) * fraction))
                        > tol.linear * 0.25
                });
                if bad {
                    passed = false;
                    refined.push(correct(curve.evaluate(f64::midpoint(range[0], range[1])))?);
                }
            }
            refined.push(*points.last()?);
            if passed {
                let dom = curve.domain();
                let bbox = Aabb3::try_from_points(curve.control_points().iter().copied())?;
                return Some(RawCurve {
                    curve: EdgeCurve::NurbsCurve(curve),
                    bbox,
                    t_range: dom,
                    p_start: points[0],
                    p_end: *points.last()?,
                });
            }
            if refined.len() > 2048 {
                return None;
            }
            points = refined;
        }
        None
    };
    let mut out_arcs = Vec::new();
    for pts in &arc_point_sets {
        if pts.len() >= 7 {
            let mid = pts.len() / 2;
            if let (Some(a0), Some(a1)) = (fit(&pts[..=mid]), fit(&pts[mid..])) {
                out_arcs.push(vec![a0, a1]);
            } else if let Some(a) = fit(pts) {
                out_arcs.push(vec![a]);
            }
        } else if let Some(a) = fit(pts) {
            out_arcs.push(vec![a]);
        }
    }
    if out_arcs.is_empty() {
        return None;
    }
    Some(out_arcs)
}

/// Whether a closed section circle lies wholly inside one hole of the
/// planar face of its pair, decided exactly
/// ([`plane_section_certificate::PlaneSectionCertificate::section_inside_a_hole`]):
/// the circle lies in the face's plane, comes nowhere within the band of
/// the hole's edges, and is decided inside it. `false` for pairs without
/// exactly one planar face, circles off that face's plane, and whatever
/// the certificate cannot decide.
fn closed_circle_inside_plane_hole(
    topo: &Topology,
    faces: [(FaceId, &FaceSurface); 2],
    raw: &RawCurve,
    tol: Tolerance,
) -> bool {
    let EdgeCurve::Circle(circle) = &raw.curve else {
        return false;
    };
    let plane_of = |surface: &FaceSurface| match surface {
        FaceSurface::Plane { normal, d } => Some((*normal, *d)),
        FaceSurface::Nurbs(_)
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => None,
    };
    let [first, second] = faces;
    let ((plane_face, (normal, d)), partner) = match (plane_of(first.1), plane_of(second.1)) {
        (Some(plane), None) => ((first.0, plane), second.1),
        (None, Some(plane)) => ((second.0, plane), first.1),
        (Some(_), Some(_)) | (None, None) => return false,
    };
    let length = normal.length();
    if !length.is_finite() || length <= 0.0 {
        return false;
    }
    let unit_normal = normal * (1.0 / length);
    let offset = (normal.dot(circle.center() - Point3::new(0.0, 0.0, 0.0)) - d) / length;
    // The whole circle within the linear tolerance of the plane: its
    // centre's offset plus how far its tilt lifts its rim.
    let tilt = circle.normal().cross(unit_normal).length();
    let reach = circle.radius().mul_add(tilt, offset.abs());
    if !(reach.is_finite() && reach <= tol.linear && tilt <= tol.angular) {
        return false;
    }
    plane_section_certificate::PlaneSectionCertificate::of_face(
        topo,
        plane_face,
        &raw.curve,
        Some(partner),
        tol,
    )
    .is_some_and(|certificate| certificate.section_inside_a_hole())
}

/// Whether a closed section circle really crosses into the planar face of
/// its pair, where the sampled graze test in [`restrict_curves_to_faces`]
/// saw too short an in-both run to tell.
///
/// The plane face's loops are read against the circle exactly
/// ([`plane_section_certificate::points_entered_through_outline`]): the
/// circle must cross the outline and run inside it, more than the strict
/// crossing depth (`100 · tol.linear`) clear of the outline and every hole,
/// at a point the partner face's extent also holds. A tangency graze touches
/// the outline without crossing it, or crosses only into the partner's margin
/// band, and stays dropped; so does a lens shallower than that depth.
/// Pairs without exactly one planar face, and circles not lying in that
/// face's plane, are left to the sampled test.
///
/// `windows`, points of the circle the caller evaluated (one sampled inside
/// both faces' extents, or the middles of the circle's arcs between its
/// boundary crossings), are probed after the stretches' middles, and only
/// when none of those lies on the partner: each is held to the same proof.
///
/// `None` when the circle is not proven to enter. Otherwise the points
/// beside each proven crossing at which the operation's result can be held
/// to its operands ([`crossing_probes`]).
fn closed_circle_enters_plane_face(
    topo: &Topology,
    faces: [(FaceId, &FaceSurface, &FaceExtent); 2],
    raw: &RawCurve,
    windows: &[Point3],
    tol: Tolerance,
) -> Option<Vec<crate::gfa::CrossingProbes>> {
    let EdgeCurve::Circle(circle) = &raw.curve else {
        return None;
    };
    let [first, second] = faces;
    let plane_of = |surface: &FaceSurface| match surface {
        FaceSurface::Plane { normal, d } => Some((*normal, *d)),
        FaceSurface::Nurbs(_)
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => None,
    };
    let ((plane_face, (normal, d)), (partner_surface, partner)) =
        match (plane_of(first.1), plane_of(second.1)) {
            (Some(plane), None) => ((first.0, plane), (second.1, second.2)),
            (None, Some(plane)) => ((second.0, plane), (first.1, first.2)),
            (Some(_), Some(_)) | (None, None) => return None,
        };
    let length = normal.length();
    if !length.is_finite() || length <= 0.0 {
        return None;
    }
    let unit_normal = normal * (1.0 / length);
    let offset = (normal.dot(circle.center() - Point3::new(0.0, 0.0, 0.0)) - d) / length;
    if offset.is_nan()
        || offset.abs() > tol.linear
        || circle.normal().cross(unit_normal).length() > tol.angular
    {
        return None;
    }
    // The strict depth `rescue_corner_crossing` holds a real crossing to. A
    // lens shallower than that (two r5 walls overlapping by 1e-6) is left to
    // the sampled test: kept, it assembled with a periodic-seam warning, or
    // not at all, where the previous handling cut it exactly or refused.
    let depth = tol.linear * 100.0;
    let entered_at = |candidates: &[Point3]| -> Vec<_> {
        plane_section_certificate::points_entered_through_outline(
            topo, plane_face, &raw.curve, depth, tol, candidates,
        )
        .into_iter()
        .filter(|entered| partner.contains(entered.point))
        .collect()
    };
    let mut entered = entered_at(&[]);
    if entered.is_empty() && !windows.is_empty() {
        entered = entered_at(windows);
    }
    if entered.is_empty() {
        return None;
    }
    Some(
        entered
            .into_iter()
            .flat_map(|entered| {
                crossing_probes(
                    entered.point,
                    entered.clearance,
                    circle.center(),
                    circle.radius(),
                    unit_normal,
                    partner_surface
                        .project_point(entered.point)
                        .map(|(u, v)| partner_surface.normal(u, v)),
                    LEAST_REACH_IN_TOLERANCES * tol.linear,
                    tol.linear,
                )
            })
            .collect(),
    )
}

/// The middles of a closed section circle's arcs between consecutive
/// crossings of the two faces' boundaries (the crossings
/// [`emit_split_circle_arcs`] cuts the circle at, so each middle stands for
/// one arc it keeps or drops whole), kept only where the pair's cylinder
/// face, read exactly by its rulings and coaxial arcs
/// ([`crate::ruling_trim::RulingTrim`]), is decided to hold it, inside or
/// on one of its rims (the section of a cap's plane with a wall standing on
/// it is that wall's own rim). A face extent is only a bound on its face (a
/// sphere face's is its hemisphere), so a middle no exact reading places on
/// the partner is never offered.
/// Empty for anything but a circle, a pair without a cylinder face that
/// reading reads, or a circle crossing the boundaries fewer than twice.
fn boundary_arc_middles(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    raw: &RawCurve,
    tol: Tolerance,
) -> Result<Vec<Point3>, AlgoError> {
    let EdgeCurve::Circle(circle) = &raw.curve else {
        return Ok(Vec::new());
    };
    let mut wall = None;
    for fid in [fa, fb] {
        let face = topo.face(fid)?;
        if let FaceSurface::Cylinder(surface) = face.surface()
            && let Some(trim) = crate::ruling_trim::RulingTrim::read(topo, face, tol)
        {
            wall = Some((surface.clone(), trim));
            break;
        }
    }
    let Some((surface, trim)) = wall else {
        return Ok(Vec::new());
    };
    let (crossings, _) = closed_circle_boundary_crossings(topo, fa, fb, circle, tol)?;
    let n = crossings.len();
    if n < 2 {
        return Ok(Vec::new());
    }
    let band = 10.0 * tol.linear;
    Ok((0..n)
        .map(|i| {
            let t0 = crossings[i].0;
            let mut t1 = crossings[(i + 1) % n].0;
            if t1 <= t0 {
                t1 += std::f64::consts::TAU;
            }
            circle.evaluate(f64::midpoint(t0, t1))
        })
        .filter(|&middle| {
            let chart = surface.project_point(middle);
            trim.contains(chart, band) == Some(true) || trim.on_arc(chart, band) == Some(true)
        })
        .collect())
}

/// The shortest step a certified crossing's points are read at, in linear
/// tolerances (see [`crate::gfa::CrossingProbes::least_reach`]). A point is
/// read with an on-boundary band of at least one tolerance, so the last
/// step stands a quarter of a tolerance past the band, and a slab over two
/// and a quarter tolerances thick holds a decided point; one under two
/// holds no point a tolerance clear of both its faces. The crossing
/// certificate bounds the lens across the wall (the strict depth), not
/// along the plane's normal, where the partner may end a few tolerances off
/// the plane: a floor tied to the depth (two fifths of it, `4e-6`) passed
/// the blank as the cut by a tool sunk `3e-6` into it, and a floor of four
/// tolerances by one sunk `3e-7`. (Analytic vertices weld at one tolerance,
/// not ten: a slab three tolerances thick is not a contact.)
const LEAST_REACH_IN_TOLERANCES: f64 = 1.25;

/// The points beside a certified crossing at which a result is held to its
/// operands (see [`crate::gfa::CrossingProbes`]).
///
/// `point` lies on a section circle (`centre`, `radius`) in a planar face
/// with unit normal `normal`, proven `clearance` clear of that face's loops.
/// The circle is where the partner's surface meets the plane, so the two
/// surfaces cross along it: stepping along the partner's normal there
/// (`partner_normal`) leaves the partner's surface on one side or the other,
/// and stepping along the plane's normal leaves the planar face (the steps,
/// shorter than `clearance`, stay over the face). The first steps are half
/// the smaller of `clearance` and `radius` long.
///
/// Two ladders, each read on its own, so the check is never weaker than
/// either alone. The first steps across along the circle's radius in the
/// plane, the partner's normal only where the partner stands square to the
/// plane (a cylinder along the plane's normal). Its points fall on the wrong
/// side of a partner meeting the plane under 45 degrees: a sphere cut out of a
/// prism under its top face (43.5 degrees, remus#2305) left the top's corner
/// slivers in no point, and a result without them passed. The second steps
/// along the partner's normal: two equal steps along the two normals put the
/// four points one in each of the four wedges the surfaces make, for any
/// crossing angle (a point's distance from either surface is `s₁ + s₂ cos θ`,
/// `θ` the angle between the normals, which keeps the sign of its own step).
/// The second ladder alone is not enough either: its points stand further off
/// the plane at the same step (`s(1 + cos θ)` for the one inside the
/// partner), so a slab removed under the plane by a tool whose own cap lies
/// 2.5 tolerances under it holds a decided point of the radius ladder's last
/// level and none of the normal ladder's (review of remus#2322). The second
/// ladder is added only where the partner's normal is read, not within a
/// thousandth of the plane's, and not within a millionth of the radius.
///
/// Nothing here bounds either operand's other faces (a tool whose own cap
/// lies a thousandth off the plane), which is why the reader halves the steps
/// toward the crossing, down to `least_reach`, with an on-boundary band of at
/// least `band`. Empty when the radius direction cannot be read.
#[allow(clippy::too_many_arguments)]
fn crossing_probes(
    point: Point3,
    clearance: f64,
    centre: Point3,
    radius: f64,
    normal: Vec3,
    partner_normal: Option<Vec3>,
    least_reach: f64,
    band: f64,
) -> Vec<crate::gfa::CrossingProbes> {
    let radial = point - centre;
    let length = radial.length();
    let reach = 0.5 * clearance.min(radius);
    if !length.is_finite() || length <= 0.0 || !reach.is_finite() || reach <= 0.0 {
        return Vec::new();
    }
    // `across` is the whole first step. The radius ladder's is `radial *
    // (reach / length)`, the arithmetic it has always had, bit for bit: a
    // step one ulp off can move a point into a boundary band.
    let ladder = |across: Vec3| crate::gfa::CrossingProbes {
        crossing: point,
        across,
        off: normal * reach,
        least_reach,
        band,
    };
    let mut ladders = vec![ladder(radial * (reach / length))];
    let radial_unit = radial * (1.0 / length);
    if let Some(across) = partner_normal
        .and_then(|n| n.normalize().ok())
        .filter(|n| n.x().is_finite() && n.y().is_finite() && n.z().is_finite())
        .filter(|n| n.dot(normal).abs() < 1.0 - 1e-3)
        .filter(|n| n.dot(radial_unit).abs() < 1.0 - 1e-6)
    {
        ladders.push(ladder(across * reach));
    }
    ladders
}

/// Rescue a real-but-tiny corner crossing from the graze-drop.
///
/// The extent-scaled refinement above assumes the smallest real crossing spans
/// a fraction of the smaller face's extent — but an open section curve that
/// clips just a CORNER of the mutual face window (entering through one
/// boundary and exiting through an adjacent one, e.g. a parallel-axis
/// cone×cylinder branch leaving through the cone patch's angular window edge)
/// has an in-both run arbitrarily smaller than either face. Dropping it gaps
/// the section chain exactly where the neighbouring faces' sections terminate,
/// so the wire builder backtracks into a zero-area slit (the lite magnet-pad
/// fuse family).
///
/// Bisects the in/out transitions around the sampled in-both run to the exact
/// window crossings and emits the trimmed sub-span. Two gates keep true
/// tangency grazes dropped: the piece midpoint must sit strictly INSIDE both
/// faces' windows (no boundary-margin credit — a graze only ever rides the
/// margin band), and the piece must have real arc length.
#[allow(clippy::too_many_arguments)]
fn rescue_corner_crossing(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    raw: &RawCurve,
    ext_a: &FaceExtent,
    ext_b: &FaceExtent,
    inb: &[bool],
    tol: Tolerance,
    junctions: &mut JunctionRegistry,
) -> Option<RawCurve> {
    // Open curves only: a closed near-tangent loop keeps the historical drop
    // (the seam-adoption / internal-loop paths own closed sections).
    if (raw.p_start - raw.p_end).length() < 1e-7 {
        return None;
    }
    let n = inb.len() - 1;
    let (b0, b1) = longest_inboth_run(inb, false);
    if !inb[b0] {
        return None; // no in-both sample at all
    }
    let span = raw.t_range.1 - raw.t_range.0;
    #[allow(clippy::cast_precision_loss)]
    let t_at = |i: usize| raw.t_range.0 + span * (i as f64) / (n as f64);
    let point_at = |t: f64| raw_point_at(raw, t);
    let inside = |t: f64| {
        let p = point_at(t);
        ext_a.contains(p) && ext_b.contains(p)
    };
    let mut t_lo = t_at(b0);
    if b0 > 0 {
        let (mut out_t, mut in_t) = (t_at(b0 - 1), t_lo);
        for _ in 0..48 {
            let mid = 0.5 * (out_t + in_t);
            if inside(mid) {
                in_t = mid;
            } else {
                out_t = mid;
            }
        }
        t_lo = in_t;
    }
    let mut t_hi = t_at(b1);
    if b1 < n {
        let (mut in_t, mut out_t) = (t_hi, t_at(b1 + 1));
        for _ in 0..48 {
            let mid = 0.5 * (in_t + out_t);
            if inside(mid) {
                in_t = mid;
            } else {
                out_t = mid;
            }
        }
        t_hi = in_t;
    }
    if t_hi <= t_lo {
        return None;
    }
    let depth = tol.linear * 100.0;
    let mid = point_at(0.5 * (t_lo + t_hi));
    // An extent that cannot place the midpoint (an uncertified torus face)
    // has no window margin for a graze to ride: the partner's certified
    // window decides, so an unknown is neither a certificate nor a veto.
    if !(ext_a.strict_or_deferred(mid, depth) && ext_b.strict_or_deferred(mid, depth)) {
        return None;
    }
    let mut len = 0.0;
    let mut prev = point_at(t_lo);
    for k in 1..=16 {
        #[allow(clippy::cast_precision_loss)]
        let p = point_at(t_lo + (t_hi - t_lo) * f64::from(k) / 16.0);
        len += (p - prev).length();
        prev = p;
    }
    if len < depth {
        return None;
    }
    // Snap each endpoint onto the nearest face-boundary curve within the weld
    // band. The trimmed curve is fitted geometry (~1e-6 off the exact
    // surfaces), while the boundary splitters gate candidates at the exact
    // 1e-7 tolerance — the recurring fit-error-vs-exact-gate class. Adopting
    // the boundary FOOT gives both faces the identical on-boundary junction.
    let p_start = junctions.resolve(topo, fa, fb, point_at(t_lo), tol);
    let p_end = junctions.resolve(topo, fa, fb, point_at(t_hi), tol);
    Some(RawCurve {
        curve: raw.curve.clone(),
        bbox: raw.bbox,
        t_range: (t_lo, t_hi),
        p_start,
        p_end,
    })
}

/// Move a section window end from a planar face's chord polygon onto the
/// exact circular rim it crosses.
///
/// [`FaceExtent::Plane`] approximates curved boundary edges by chords, so a
/// window end bisected against it can sit up to the outline sagitta off the
/// rim. When the end lies within that band of a circle (or arc) boundary
/// edge of a planar face, the section's crossing with the rim is solved on
/// the exact curves: the signed in-plane radial distance to the circle is
/// bracketed outward from the end, at most two sample steps, and bisected.
/// The crossing must lie on the edge's own arc. Ends already on a rim, ends
/// near straight edges (which the polygon represents exactly) and ends with
/// no bracketed crossing keep their parameter.
fn refine_window_end_onto_plane_rim(
    topo: &Topology,
    faces: [(FaceId, &FaceExtent); 2],
    point_at: &dyn Fn(f64) -> Point3,
    t: f64,
    step: f64,
) -> f64 {
    let q = point_at(t);
    let mut best: Option<(f64, f64)> = None;
    for (fid, ext) in faces {
        let sagitta = ext.outline_sagitta();
        if sagitta <= 0.0 {
            continue;
        }
        let Ok(face) = topo.face(fid) else {
            continue;
        };
        if !matches!(face.surface(), FaceSurface::Plane { .. }) {
            continue;
        }
        let band = sagitta * 1.5;
        let wires: Vec<_> = std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .collect();
        for wid in wires {
            let Ok(wire) = topo.wire(wid) else {
                continue;
            };
            for oe in wire.edges() {
                let Ok(edge) = topo.edge(oe.edge()) else {
                    continue;
                };
                let EdgeCurve::Circle(circle) = edge.curve() else {
                    continue;
                };
                let Ok((d0, d1)) = super::helpers::authoritative_edge_domain(
                    edge,
                    oe.edge(),
                    "plane rim window end",
                ) else {
                    continue;
                };
                let normal = circle.normal();
                let radial = |p: Point3| {
                    let w = p - circle.center();
                    (w - normal * w.dot(normal)).length() - circle.radius()
                };
                let f0 = radial(q);
                if f0.abs() > band || f0.abs() < f64::MIN_POSITIVE {
                    continue;
                }
                let mut other = None;
                let mut h = step / 16.0;
                while h <= 2.0 * step && other.is_none() {
                    for s in [t - h, t + h] {
                        if radial(point_at(s)).signum() != f0.signum() {
                            other = Some(s);
                            break;
                        }
                    }
                    h *= 2.0;
                }
                let Some(mut far) = other else {
                    continue;
                };
                let mut near = t;
                for _ in 0..80 {
                    let mid = 0.5 * (near + far);
                    if radial(point_at(mid)).signum() == f0.signum() {
                        near = mid;
                    } else {
                        far = mid;
                    }
                }
                let root = 0.5 * (near + far);
                let p = point_at(root);
                if (p - q).length() > 2.0 * band {
                    continue;
                }
                // On this edge's arc, not elsewhere on its carrier circle.
                let (lo, hi) = (d0.min(d1), d0.max(d1));
                if hi - lo < std::f64::consts::TAU - 1e-9 {
                    let a = circle.project(p);
                    let a = a + std::f64::consts::TAU
                        * ((0.5 * (lo + hi) - a) / std::f64::consts::TAU).round();
                    if a < lo - 1e-9 || a > hi + 1e-9 {
                        continue;
                    }
                }
                let dt = (root - t).abs();
                if best.is_none_or(|(b, _)| dt < b) {
                    best = Some((dt, root));
                }
            }
        }
    }
    best.map_or(t, |(_, root)| root)
}

/// How near, in linear tolerances, a closed section's seam sample lies to a
/// boundary edge of either face for [`emit_closed_curve_windows`] to end a
/// window there instead of bisecting across the seam.
const SEAM_ON_BOUNDARY_IN_TOLERANCES: f64 = 10.0;

/// How near, in linear tolerances, a section curve runs past a junction for
/// [`emit_closed_curve_windows`] to cut it at its foot there: a marched curve
/// lies a few tolerances off the exact crossing, more where the faces meet at
/// a small angle.
const PASSES_JUNCTION_IN_TOLERANCES: f64 = 100.0;

/// Emit every maximal in-both window with refined boundary junctions.
/// A wrapping NURBS window is evaluated periodically during bisection, then
/// split into in-domain pieces: clamping or sample-index trimming would leave
/// the adjacent faces with different endpoints at their shared boundary.
#[allow(clippy::too_many_arguments)]
fn emit_closed_curve_windows(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    raw: &RawCurve,
    ext_a: &FaceExtent,
    ext_b: &FaceExtent,
    inb: &[bool],
    n: usize,
    tol: Tolerance,
    junctions: &mut JunctionRegistry,
    out: &mut Vec<RawCurve>,
) {
    let span = raw.t_range.1 - raw.t_range.0;
    #[allow(clippy::cast_precision_loss)]
    let t_at = |i: usize| raw.t_range.0 + span * (i as f64) / (n as f64);
    let point_at = |t: f64| {
        let t = if matches!(raw.curve, EdgeCurve::NurbsCurve(_)) {
            raw.t_range.0 + (t - raw.t_range.0).rem_euclid(span)
        } else {
            t
        };
        raw.curve.evaluate_with_endpoints(t, raw.p_start, raw.p_end)
    };
    // Trim against the MARGIN-FREE window: the boundary margin exists so
    // boundary-coincident sections aren't rejected, but bisecting a window's
    // end against the inflated extent overshoots the true face boundary by
    // the margin (~1% of the extent) — two adjacent coplanar faces' copies of
    // the same section then OVERLAP by that much instead of chaining at the
    // shared boundary, and the overlap span triples the edge use (the lite
    // diagonal pad's east-slope windows).
    let strict_inside = |t: f64| {
        let p = point_at(t);
        ext_a.strict_or_deferred(p, 0.0) && ext_b.strict_or_deferred(p, 0.0)
    };
    let lenient_inside = |t: f64| {
        let p = point_at(t);
        ext_a.contains(p) && ext_b.contains(p)
    };
    let (rim_a, rim_b) = (
        full_rim_in_plane(ext_a, ext_b, tol.linear),
        full_rim_in_plane(ext_b, ext_a, tol.linear),
    );
    // A torus band proves angular coverage, not arbitrary trim membership.
    // Keep torus windows on the established path; in particular a deferred
    // Unknown must never justify this new endpoint refinement.
    let refine_window = ![ext_a, ext_b].into_iter().any(|extent| {
        matches!(
            extent,
            FaceExtent::Analytic {
                surface: FaceSurface::Torus(_),
                ..
            }
        )
    });
    let clipping_inside = |t: f64| {
        let p = point_at(t);
        (if rim_a {
            ext_a.contains(p)
        } else {
            ext_a.strict_membership(p, 0.0) == Strict::Inside
        }) && (if rim_b {
            ext_b.contains(p)
        } else {
            ext_b.strict_membership(p, 0.0) == Strict::Inside
        })
    };
    for (r0, r1) in all_inboth_runs(inb, true) {
        if r1 - r0 < 2 {
            continue;
        }
        // Anchor the bisection on a sample the STRICT predicate certifies.
        // A boundary-hugging run (margin-only samples, or an analytic
        // projection failure — `contains` accepts on failure, strict
        // rejects) has none: bisecting from a false anchor would collapse
        // the window arbitrarily, so such a run keeps the margin-inclusive
        // predicate (the pre-strict behavior; the boundary-coincident
        // re-trace class is handled downstream).
        let anchor = (r0..=r1.min(n)).find(|&i| strict_inside(t_at(i)));
        let inside: &dyn Fn(f64) -> bool = if anchor.is_some() {
            &strict_inside
        } else {
            &lenient_inside
        };
        // Walk inward from each margin-inclusive end to a true anchor.
        // BOTH face constraints remain active: a partner can have a real
        // crossing inside its margin even when the next sample only leaves
        // the other extent. Only an analytically recognized complete rim
        // uses lenient membership for fit wobble on its own band boundary.
        // Margin-only runs retain their established bracket/predicate.
        let bisect = |inner: f64, outer: f64, inside: &dyn Fn(f64) -> bool| {
            let (mut in_t, mut out_t) = (inner, outer);
            for _ in 0..48 {
                let mid = 0.5 * (in_t + out_t);
                if inside(mid) {
                    in_t = mid;
                } else {
                    out_t = mid;
                }
            }
            in_t
        };
        // Every run is partial (the caller keeps a whole in-both curve
        // whole), so each end has an out-sample beside it: the sample before
        // `r0` and the one after `r1`, read periodically across the seam. A
        // run that starts at sample 0 or ends at the seam duplicate `n` is
        // bisected there too (the curve evaluates periodically past its
        // range): left at the seam sample, which lies inside both faces, the
        // window stopped short of the boundary it crosses, and the face's
        // chain dangled there (crossing cylinders, one wall's section ending
        // 0.36 short of the other's rim).
        #[allow(clippy::cast_precision_loss)]
        let step = span / (n as f64);
        let before = |i: usize| if i > 0 { t_at(i - 1) } else { t_at(0) - step };
        let mut t_lo = match anchor
            .filter(|_| refine_window)
            .and_then(|_| (r0..=r1).find(|&i| clipping_inside(t_at(i))))
        {
            Some(first) => bisect(t_at(first), before(first), &clipping_inside),
            None => bisect(t_at(r0), before(r0), inside),
        };
        let mut t_hi = match anchor
            .filter(|_| refine_window)
            .and_then(|_| (r0..=r1).rev().find(|&i| clipping_inside(t_at(i))))
        {
            Some(last) => bisect(t_at(last), t_at(last + 1), &clipping_inside),
            None => bisect(t_at(r1), t_at(r1 + 1), inside),
        };
        // A plane extent chords its circular rims, so the bisected ends sit
        // on a chord, up to its sagitta off the rim the section really
        // crosses (0.04 on a 10 mm annulus rim): the partner sections meeting
        // there end on the rim itself and never chain with them (#1242).
        t_lo = refine_window_end_onto_plane_rim(
            topo,
            [(fa, ext_a), (fb, ext_b)],
            &point_at,
            t_lo,
            step,
        );
        t_hi = refine_window_end_onto_plane_rim(
            topo,
            [(fa, ext_a), (fb, ext_b)],
            &point_at,
            t_hi,
            step,
        );
        // A seam sample on either face's boundary (a marched section that
        // starts where it crosses an edge) stays the end, as before. The
        // membership the bisection reads carries the extents' slack, so
        // bisected past such a sample the window ends a little beyond it,
        // wraps, and leaves a sliver piece across the seam (a keyway's wall
        // section on a shaft, 2e-6 past the keyway's straight edge).
        if (r0 == 0 || r1 == n)
            && snap_with_boundaries(
                &mut junctions.boundaries,
                topo,
                fa,
                fb,
                point_at(t_at(n)),
                tol,
                SEAM_ON_BOUNDARY_IN_TOLERANCES * tol.linear,
            )
            .is_some()
        {
            if r0 == 0 {
                t_lo = t_at(0);
            }
            if r1 == n {
                t_hi = t_at(n);
            }
        }
        if t_hi <= t_lo {
            continue;
        }
        // A window bisected back across the seam starts before the range:
        // move it a period on, where it ends past the range like a window
        // wrapping forward (split there for a clamped NURBS).
        if t_lo < raw.t_range.0 {
            t_lo += span;
            t_hi += span;
        }
        let p_lo = junctions.resolve(topo, fa, fb, point_at(t_lo), tol);
        let p_hi = junctions.resolve(topo, fa, fb, point_at(t_hi), tol);
        // The bisected parameter carries the extents' slack, a millionth of a
        // radian past a wall's straight edge. Cut there, the edge would run
        // on past the junction it ends on, by a hundred tolerances at a
        // radius of ten. Only a curve that passes the junction is cut at its
        // foot there: one that stays clear of it, as a coarse ring of chords
        // does, still ends where it leaves the face.
        let on_junction = |t: f64, p: Point3| {
            let gap = |t: f64| (point_at(t) - p).length();
            if gap(t) <= tol.linear {
                return t;
            }
            let (mut lo, mut hi) = (t - 0.25 * step, t + 0.25 * step);
            for _ in 0..80 {
                let third = (hi - lo) / 3.0;
                if gap(lo + third) < gap(hi - third) {
                    hi -= third;
                } else {
                    lo += third;
                }
            }
            let foot = f64::midpoint(lo, hi);
            let passes = gap(foot) <= PASSES_JUNCTION_IN_TOLERANCES * tol.linear;
            if passes && gap(foot) < gap(t) {
                foot
            } else {
                t
            }
        };
        // Not over the seam: a window ending there would leave a sliver
        // beyond it.
        let seam = raw.t_range.1;
        let within = |t: f64, from: f64| {
            if from <= seam {
                t.min(seam)
            } else {
                t.max(seam)
            }
        };
        let from = within(on_junction(t_lo, p_lo), t_lo).max(raw.t_range.0);
        let to = within(on_junction(t_hi, p_hi), t_hi);
        if from < to {
            (t_lo, t_hi) = (from, to);
        }
        let mut arcs = trim_closed_curve_interval(raw, t_lo, t_hi);
        if let Some(first) = arcs.first_mut() {
            first.p_start = p_lo;
        }
        if let Some(last) = arcs.last_mut() {
            last.p_end = p_hi;
        }
        out.extend(arcs);
    }
}

/// Point of `raw` at parameter `t` of its own range.
///
/// A `Line` raw curve carries its range in length units along the line with
/// `p_start`/`p_end` already at the range ends, while `Line::evaluate_with_endpoints`
/// interpolates a 0..1 fraction between whatever endpoints it is handed — so a
/// line must be sampled by fraction of its range. Every other curve type
/// evaluates its own parameter directly.
fn raw_point_at(raw: &RawCurve, t: f64) -> Point3 {
    if matches!(raw.curve, EdgeCurve::Line) {
        let span = raw.t_range.1 - raw.t_range.0;
        let f = if span == 0.0 {
            0.0
        } else {
            (t - raw.t_range.0) / span
        };
        raw.p_start + (raw.p_end - raw.p_start) * f
    } else {
        raw.curve.evaluate_with_endpoints(t, raw.p_start, raw.p_end)
    }
}

/// Parameter of `raw`'s curve nearest to `p`, searched within `radius` of
/// `t_guess` and clamped to the raw range. A Line takes the exact foot; a
/// curved raw is refined by ternary search on the distance.
fn nearest_parameter(raw: &RawCurve, p: Point3, t_guess: f64, radius: f64) -> f64 {
    let (r0, r1) = (
        raw.t_range.0.min(raw.t_range.1),
        raw.t_range.0.max(raw.t_range.1),
    );
    if matches!(raw.curve, EdgeCurve::Line) {
        let seg = raw.p_end - raw.p_start;
        let len_sq = seg.length_squared();
        if len_sq <= 0.0 {
            return t_guess;
        }
        let f = (p - raw.p_start).dot(seg) / len_sq;
        return (raw.t_range.1 - raw.t_range.0)
            .mul_add(f, raw.t_range.0)
            .clamp(r0, r1);
    }
    let dist = |t: f64| (raw_point_at(raw, t) - p).length();
    let (mut lo, mut hi) = ((t_guess - radius).max(r0), (t_guess + radius).min(r1));
    for _ in 0..64 {
        let m1 = lo + (hi - lo) / 3.0;
        let m2 = hi - (hi - lo) / 3.0;
        if dist(m1) < dist(m2) {
            hi = m2;
        } else {
            lo = m1;
        }
    }
    let t = f64::midpoint(lo, hi);
    if dist(t) <= dist(t_guess) { t } else { t_guess }
}

/// A lower bound on the distance from `p` to any point the curve evaluates
/// to, or `None` when the curve kind has no cheap bound (lines, hyperbolas,
/// parabolas, NURBS with a non-positive weight).
///
/// The bound is the distance to an axis-aligned box holding the whole
/// curve: `centre ± (a·|u_i| + b·|v_i|)` per axis for circles and ellipses
/// (every evaluated point is `centre + a·cos·u + b·sin·v`, whatever the
/// axes' rounding), and the control points' box for a positive-weight NURBS
/// (convex hull). A rounding slack well above the evaluation error is taken
/// off, so the bound never exceeds a distance the sampling could measure.
fn curve_box_distance(curve: &EdgeCurve, p: Point3) -> Option<f64> {
    curve_box(curve).and_then(|(lo, hi)| box_gap(&lo, &hi, p))
}

/// The box [`curve_box_distance`] measures against, or `None` when the curve
/// kind has no cheap bound.
fn curve_box(curve: &EdgeCurve) -> Option<([f64; 3], [f64; 3])> {
    let (lo, hi) = match curve {
        EdgeCurve::Circle(circle) => conic_box(
            circle.center(),
            circle.u_axis(),
            circle.v_axis(),
            circle.radius(),
            circle.radius(),
        ),
        EdgeCurve::Ellipse(ellipse) => conic_box(
            ellipse.center(),
            ellipse.u_axis(),
            ellipse.v_axis(),
            ellipse.semi_major(),
            ellipse.semi_minor(),
        ),
        EdgeCurve::NurbsCurve(nurbs) => {
            if !nurbs.weights().iter().all(|&w| w > 0.0) {
                return None;
            }
            let mut points = nurbs.control_points().iter();
            let first = *points.next()?;
            let (mut lo, mut hi) = (
                [first.x(), first.y(), first.z()],
                [first.x(), first.y(), first.z()],
            );
            for q in points {
                for (axis, value) in [q.x(), q.y(), q.z()].into_iter().enumerate() {
                    lo[axis] = lo[axis].min(value);
                    hi[axis] = hi[axis].max(value);
                }
            }
            (lo, hi)
        }
        EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => return None,
    };
    Some((lo, hi))
}

/// Distance from `p` to the box `lo..hi`, less the rounding slack
/// [`curve_box_distance`] documents; `None` when not finite.
fn box_gap(lo: &[f64; 3], hi: &[f64; 3], p: Point3) -> Option<f64> {
    let mut gap_squared = 0.0;
    let mut scale = 1.0_f64;
    for (axis, value) in [p.x(), p.y(), p.z()].into_iter().enumerate() {
        let outside = (lo[axis] - value).max(value - hi[axis]).max(0.0);
        gap_squared += outside * outside;
        scale = scale
            .max(lo[axis].abs())
            .max(hi[axis].abs())
            .max(value.abs());
    }
    let gap = gap_squared.sqrt() - 1e-12 * scale;
    gap.is_finite().then_some(gap)
}

/// Per-axis box of `centre + a·cos(t)·u + b·sin(t)·v` over all `t`.
fn conic_box(centre: Point3, u: Vec3, v: Vec3, a: f64, b: f64) -> ([f64; 3], [f64; 3]) {
    let c = [centre.x(), centre.y(), centre.z()];
    let (u, v) = ([u.x(), u.y(), u.z()], [v.x(), v.y(), v.z()]);
    let mut lo = [0.0; 3];
    let mut hi = [0.0; 3];
    for axis in 0..3 {
        let reach = (a * u[axis]).abs() + (b * v[axis]).abs();
        lo[axis] = c[axis] - reach;
        hi[axis] = c[axis] + reach;
    }
    (lo, hi)
}

/// Snap a fitted section endpoint onto the nearest boundary curve of either
/// face (outer or inner wires) within the trigger band, then refine along
/// that boundary to its exact crossing with the PARTNER face's surface — the
/// triple junction every section ending here must share. The refine
/// step is exact regardless of the trigger, so a wider band only extends
/// WHICH endpoints get pulled to their true triple junction; the kumiko
/// lattice chain ends carry up to ~2e-5 of accumulated trim rounding and sit
/// outside the default weld band.
fn snap_to_boundary_junction_band(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    p: Point3,
    tol: Tolerance,
    weld: f64,
) -> Option<Point3> {
    // (distance, foot, foot's curve param, owning face, edge)
    let mut best: Option<BoundaryFoot> = None;
    for fid in [fa, fb] {
        let Ok(face) = topo.face(fid) else { continue };
        // Inner (hole) wires are legitimate exit boundaries too: a corner
        // crossing leaving through a bore rim must share its exact vertex.
        let wire_ids: Vec<_> = std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .collect();
        for oe in wire_ids
            .iter()
            .filter_map(|&wid| topo.wire(wid).ok())
            .flat_map(|w| w.edges().to_vec())
        {
            let Ok(edge) = topo.edge(oe.edge()) else {
                continue;
            };
            let (Ok(sv), Ok(ev)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                continue;
            };
            let (sp, ep) = (sv.point(), ev.point());
            let (d0, d1) = super::helpers::authoritative_edge_domain(
                edge,
                oe.edge(),
                "boundary-junction search",
            )
            .ok()?;
            if matches!(edge.curve(), EdgeCurve::Line) {
                // A fixed ternary-search count leaves a model-relative error
                // even when the exact section already meets a straight edge.
                let direction = ep - sp;
                let length_squared = direction.length_squared();
                if length_squared > 0.0 {
                    let parameter =
                        ((p - sp).dot(direction) / length_squared).clamp(d0.min(d1), d0.max(d1));
                    let foot = sp + direction * parameter;
                    let distance = (foot - p).length();
                    if distance < weld && best.as_ref().is_none_or(|b| distance < b.0) {
                        best = Some((distance, foot, parameter, fid, oe.edge()));
                    }
                }
                continue;
            }
            // Every point the search below evaluates lies in the curve's box,
            // so an edge whose box is farther than the band can never be
            // adopted: skip its sampling. On a face carrying many holes this
            // is nearly every edge, and the result is unchanged.
            if curve_box_distance(edge.curve(), p).is_some_and(|gap| gap > weld) {
                continue;
            }
            crate::perf::bump_junction_curve_scan();
            let (d, foot, tm) = curved_edge_foot(edge.curve(), sp, ep, (d0, d1), p);
            if d < weld && best.as_ref().is_none_or(|b| d < b.0) {
                best = Some((d, foot, tm, fid, oe.edge()));
            }
        }
    }
    refine_boundary_junction(topo, fa, fb, best?, tol, weld)
}

/// `(distance, foot, foot's curve parameter, owning face, edge)` of the
/// boundary curve nearest a section endpoint.
type BoundaryFoot = (f64, Point3, f64, FaceId, remus_topology::edge::EdgeId);

/// Nearest point of a curved boundary edge to `p`: a 65-sample scan, then
/// 48 ternary steps around the best sample. Returns `(distance, foot,
/// parameter)`.
fn curved_edge_foot(
    curve: &EdgeCurve,
    sp: Point3,
    ep: Point3,
    (d0, d1): (f64, f64),
    p: Point3,
) -> (f64, Point3, f64) {
    const NS: usize = 64;
    let mut best_k = 0;
    let mut best_d = f64::MAX;
    for k in 0..=NS {
        #[allow(clippy::cast_precision_loss)]
        let t = d0 + (d1 - d0) * (k as f64) / (NS as f64);
        let d = (curve.evaluate_with_endpoints(t, sp, ep) - p).length();
        if d < best_d {
            best_d = d;
            best_k = k;
        }
    }
    #[allow(clippy::cast_precision_loss)]
    let mut lo = d0 + (d1 - d0) * (best_k.saturating_sub(1) as f64) / (NS as f64);
    #[allow(clippy::cast_precision_loss)]
    let mut hi = d0 + (d1 - d0) * ((best_k + 1).min(NS) as f64) / (NS as f64);
    for _ in 0..48 {
        let m1 = lo + (hi - lo) / 3.0;
        let m2 = hi - (hi - lo) / 3.0;
        let f1 = (curve.evaluate_with_endpoints(m1, sp, ep) - p).length();
        let f2 = (curve.evaluate_with_endpoints(m2, sp, ep) - p).length();
        if f1 < f2 {
            hi = m2;
        } else {
            lo = m1;
        }
    }
    let tm = 0.5 * (lo + hi);
    let foot = curve.evaluate_with_endpoints(tm, sp, ep);
    ((foot - p).length(), foot, tm)
}

/// Refine the nearest boundary foot to the triple junction it marks: the
/// boundary edge's own vertex when it lies on the partner surface, else the
/// boundary curve's crossing with the partner surface (see
/// [`snap_to_boundary_junction_band`]).
fn refine_boundary_junction(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    (_, foot, tm, owner_fid, eid): BoundaryFoot,
    tol: Tolerance,
    weld: f64,
) -> Option<Point3> {
    let other = if owner_fid == fa { fb } else { fa };
    let other_surf = topo.face(other).ok()?.surface();
    // The plane normal's length, taken once rather than per evaluation of
    // the search below.
    let plane_length = if let FaceSurface::Plane { normal, .. } = other_surf {
        normal.length()
    } else {
        f64::NAN
    };
    let dist_to_surf = |q: Point3| -> f64 {
        match other_surf {
            FaceSurface::Plane { normal, d } => {
                let length = plane_length;
                if length.is_finite() && length > 0.0 {
                    (normal.dot(q - Point3::new(0.0, 0.0, 0.0)) - d).abs() / length
                } else {
                    f64::MAX
                }
            }
            FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => other_surf
                .project_point(q)
                .and_then(|(u, v)| other_surf.evaluate(u, v))
                .map_or(f64::MAX, |s| (s - q).length()),
        }
    };
    // A foot landing weld-close to the boundary edge's own endpoint can
    // adopt that vertex only if it also lies on the partner surface. The
    // search band accommodates fit error; it must not consume a distinct
    // thin band between the section and a nearby cap. The
    // partner-surface refinement below is degenerate when the boundary
    // curve lies IN the partner surface (coincident faces): the distance
    // objective is flat, the ternary search converges on noise, and every
    // pair mints a different copy of the same corner. The operand vertex is
    // the one position all pairs share.
    if let Ok(e) = topo.edge(eid)
        && let (Ok(sv), Ok(ev)) = (topo.vertex(e.start()), topo.vertex(e.end()))
    {
        let (sp, ep) = (sv.point(), ev.point());
        let (dmin, vp) = if (sp - foot).length() <= (ep - foot).length() {
            ((sp - foot).length(), sp)
        } else {
            ((ep - foot).length(), ep)
        };
        if dmin <= weld && dist_to_surf(vp) <= tol.linear {
            return Some(vp);
        }
    }
    // The foot lies ON the boundary curve but is displaced along it by the
    // section's fit error. The true junction is where that boundary curve
    // meets the PARTNER face's surface — refine to it so every section
    // ending here (this one, and the partner-pair sections computed
    // independently) mints the SAME vertex.
    let edge = topo.edge(eid).ok()?;
    let (Ok(sv), Ok(ev)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
        return None;
    };
    let (sp, ep) = (sv.point(), ev.point());
    let (d0, d1) =
        super::helpers::authoritative_edge_domain(edge, eid, "boundary-junction refinement")
            .ok()?;
    let half = (d1 - d0).abs().max(1e-9) * 0.01;
    // Clamp the refine window to the edge's own span so the search never
    // evaluates (and snaps to) a point past the boundary arc's ends.
    let (span_lo, span_hi) = (d0.min(d1), d0.max(d1));
    let (mut lo, mut hi) = ((tm - half).max(span_lo), (tm + half).min(span_hi));
    for _ in 0..64 {
        let m1 = lo + (hi - lo) / 3.0;
        let m2 = hi - (hi - lo) / 3.0;
        let f1 = dist_to_surf(edge.curve().evaluate_with_endpoints(m1, sp, ep));
        let f2 = dist_to_surf(edge.curve().evaluate_with_endpoints(m2, sp, ep));
        if f1 < f2 {
            hi = m2;
        } else {
            lo = m1;
        }
    }
    let tj = 0.5 * (lo + hi);
    let junction = edge.curve().evaluate_with_endpoints(tj, sp, ep);
    if dist_to_surf(junction) <= tol.linear * 10.0 && (junction - foot).length() <= weld {
        Some(junction)
    } else if dist_to_surf(foot) <= tol.linear * 10.0 {
        Some(foot)
    } else {
        None
    }
}

/// Trim a CLOSED section curve (Ellipse or NURBS) to its in-both arc
/// `[b0, b1]` of `N` samples, where `b1` may exceed `N` for a run that WRAPS the
/// periodic seam (the closed curve's sample `N` coincides with sample `0`).
///
/// - **Periodic curve (Ellipse):** emit ONE open arc with the unwrapped
///   parameters `[t0, t1]` (where `t1` may be past the domain end). The curve's
///   `cos/sin` evaluation handles out-of-domain parameters, so a single arc
///   spans the wrapping run correctly.
/// - **NURBS curve:** a clamped NURBS evaluates an out-of-domain parameter to a
///   garbage point, so a wrapping run cannot be one arc. Emit TWO in-domain
///   arcs — `[t0, domain_end]` and `[domain_start, t1 − span]` — which meet at
///   the seam (where the closed curve's endpoints coincide), preserving BOTH
///   pieces of the wrapping run instead of dropping the head. A non-wrapping
///   NURBS run (`b1 ≤ N`) is a single in-domain arc.
#[cfg(test)]
fn trim_closed_curve_to_inboth_arc(
    raw: &RawCurve,
    b0: usize,
    b1: usize,
    n: usize,
) -> Vec<RawCurve> {
    #[allow(clippy::cast_precision_loss)]
    let frac = |i: usize| i as f64 / n as f64;
    let span = raw.t_range.1 - raw.t_range.0;
    let t0 = raw.t_range.0 + span * frac(b0);
    let t1 = raw.t_range.0 + span * frac(b1);
    trim_closed_curve_interval(raw, t0, t1)
}

/// Keep exact refined transition parameters while splitting at a clamped
/// NURBS seam or at the shorter-arc limit of an open circular conic.
fn trim_closed_curve_interval(raw: &RawCurve, t0: f64, t1: f64) -> Vec<RawCurve> {
    let span = raw.t_range.1 - raw.t_range.0;
    let point_at = |t: f64| raw.curve.evaluate_with_endpoints(t, raw.p_start, raw.p_end);

    let one_arc = |ta: f64, tb: f64| RawCurve {
        curve: raw.curve.clone(),
        bbox: raw.bbox,
        t_range: (ta, tb),
        p_start: point_at(ta),
        p_end: point_at(tb),
    };

    let wraps = t1 > raw.t_range.1;
    if matches!(raw.curve, EdgeCurve::NurbsCurve(_)) && wraps {
        // Split at the domain end / start so neither arc leaves the domain.
        let t1_wrapped = t1 - span;
        vec![
            one_arc(t0, raw.t_range.1),
            one_arc(raw.t_range.0, t1_wrapped),
        ]
    } else if matches!(raw.curve, EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_))
        && (t1 - t0) >= std::f64::consts::PI * 0.999
    {
        // Downstream consumers interpret an open Circle/Ellipse edge as the
        // SHORTER arc between its endpoints (`evaluate_edge_at_t`,
        // `find_splits_on_section_arc/_ellipse`), so a single emitted span
        // ≥ π would flip to the complementary arc at every split site. The
        // exact-crossing emitter already splits such windows into < π
        // sub-arcs; mirror it here. Measured unreachable on the whole io
        // fixture corpus today (no chain trims a > π window through this
        // path), so this cannot perturb any calibrated chain — it guards
        // future large-cutout geometry.
        let span = t1 - t0;
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let n_sub = (span / (std::f64::consts::PI * 0.999)).ceil().max(2.0) as usize;
        #[allow(clippy::cast_precision_loss)]
        let step = span / n_sub as f64;
        (0..n_sub)
            .map(|k| {
                #[allow(clippy::cast_precision_loss)]
                let ta = t0 + step * k as f64;
                #[allow(clippy::cast_precision_loss)]
                let tb = if k + 1 == n_sub {
                    t1
                } else {
                    t0 + step * (k + 1) as f64
                };
                one_arc(ta, tb)
            })
            .collect()
    } else {
        // Periodic curve (any run) or non-wrapping NURBS: a single arc. For a
        // periodic curve `t1` may exceed the domain — that is intentional and
        // evaluates correctly.
        vec![one_arc(t0, t1)]
    }
}

/// Trim a closed `Ellipse` section (the intersection of a thin planar tread
/// with a cylinder/cone lateral face) to its in-both arc(s) using the EXACT
/// points where the planar face's straight boundary edges cross the analytic
/// surface, rather than uniform-t sampling.
///
/// Returns `Some(arcs)` only when the pair is exactly {planar face with
/// straight boundary edges} × {cylinder or cone}, the curve is a closed
/// ellipse, and at least one in-both arc with a real angular span is found.
/// Returns `None` for any other configuration so the caller falls back to the
/// uniform-t restriction. The exact crossings are SHARED between treads that
/// share a boundary line, so consecutive arcs chain through one vertex (the
/// downstream `find_nearby_pave_vertex` snaps them at `tol.linear`).
///
/// The planar face's HOLES bound the section as its outline does. A hole
/// made of lines, and of circle arcs when the section is itself a circle,
/// contributes its transversal crossings (see
/// [`plane_section_certificate`]). Without them a section that leaves the
/// face through a hole (a cutter standing on the wall of a shelled box: the
/// rim is an outline with the cavity opening as its hole) kept running
/// across the opening. A hole with any other edge is not read, as no hole
/// was before.
///
/// A span between consecutive crossings that ends on no hole is kept when
/// its midpoint is not off the planar face — outside the outline or inside
/// one of those holes, decided on the loops themselves — and lies inside
/// both faces' extents, and the certificate shows it to pass through no
/// hole within reach of the section (no work on a face without one). A
/// span that ends on a hole is kept only when the certificate puts it on
/// the face ([`plane_section_certificate::SpanPlan::keep`]).
///
/// A hole's crossing is a split point at the parameter the certificate
/// decided it at, and the arc emitted ends at that parameter: it is not
/// read back off the crossing's point.
///
/// # Errors
///
/// [`AlgoError::IntersectionFailed`] when the kept spans both end on a hole
/// and touch a loop of the planar face (see [`PlaneFaceContacts::pinch`]),
/// when a span that ends on a hole would be kept but cannot be certified
/// on the face or off it, or when a span that ends on none would be kept
/// but cannot be certified clear of every hole or inside one.
#[allow(clippy::too_many_arguments)]
fn trim_ellipse_to_boundary_crossings(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    surf_a: &FaceSurface,
    surf_b: &FaceSurface,
    raw: &RawCurve,
    ext_a: &FaceExtent,
    ext_b: &FaceExtent,
    tol: Tolerance,
) -> Result<Option<Vec<RawCurve>>, AlgoError> {
    let mut refusal = None;
    let arcs = trim_ellipse_to_boundary_crossings_impl(
        topo,
        fa,
        fb,
        surf_a,
        surf_b,
        raw,
        ext_a,
        ext_b,
        tol,
        &mut refusal,
    );
    refusal.map_or(Ok(arcs), Err)
}

/// [`trim_ellipse_to_boundary_crossings`] proper. `refusal` receives the
/// error when the kept spans pinch the planar face or a hole edge's crossings
/// cannot be resolved; the returned arcs are then not to be used.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn trim_ellipse_to_boundary_crossings_impl(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    surf_a: &FaceSurface,
    surf_b: &FaceSurface,
    raw: &RawCurve,
    ext_a: &FaceExtent,
    ext_b: &FaceExtent,
    tol: Tolerance,
    refusal: &mut Option<AlgoError>,
) -> Option<Vec<RawCurve>> {
    use remus_math::curves::{Circle3D, Ellipse3D};

    // The raw plane×analytic section: a tilted plane yields an Ellipse, a
    // plane perpendicular to the axis yields an exact Circle. Both share the
    // same parameterization surface (project/evaluate by angle).
    enum SecCurve<'a> {
        Ell(&'a Ellipse3D),
        Circ(&'a Circle3D),
    }
    impl SecCurve<'_> {
        fn project(&self, p: Point3) -> f64 {
            match self {
                SecCurve::Ell(e) => e.project(p),
                SecCurve::Circ(c) => c.project(p),
            }
        }
        fn evaluate(&self, t: f64) -> Point3 {
            match self {
                SecCurve::Ell(e) => e.evaluate(t),
                SecCurve::Circ(c) => c.evaluate(t),
            }
        }
        fn edge_curve(&self) -> EdgeCurve {
            match self {
                SecCurve::Ell(e) => EdgeCurve::Ellipse((*e).clone()),
                SecCurve::Circ(c) => EdgeCurve::Circle((*c).clone()),
            }
        }
    }
    let sec = match &raw.curve {
        EdgeCurve::Ellipse(e) => SecCurve::Ell(e),
        EdgeCurve::Circle(c) => SecCurve::Circ(c),
        // B24: exhaustive over `EdgeCurve` — only closed
        // circle/ellipse sections admit the exact-arc trim;
        // lines and open conics decline.
        EdgeCurve::Line
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => return None,
    };
    // Must be a closed full section (the raw plane×analytic intersection).
    if (raw.p_start - raw.p_end).length() > 1e-7 {
        return None;
    }

    // Identify the planar face and the analytic (cylinder/cone) face.
    let (plane_face, plane_surf, analytic_face, analytic_surf) = match (surf_a, surf_b) {
        (FaceSurface::Plane { .. }, FaceSurface::Cylinder(_) | FaceSurface::Cone(_)) => {
            (fa, surf_a, fb, surf_b)
        }
        (FaceSurface::Cylinder(_) | FaceSurface::Cone(_), FaceSurface::Plane { .. }) => {
            (fb, surf_b, fa, surf_a)
        }
        // B24: exhaustive over the `FaceSurface` pair — only a
        // plane×cylinder/cone pair admits the exact-arc trim;
        // every other pair declines.
        (
            FaceSurface::Plane { .. },
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_),
        )
        | (FaceSurface::Nurbs(_) | FaceSurface::Sphere(_) | FaceSurface::Torus(_), _)
        | (
            FaceSurface::Cylinder(_) | FaceSurface::Cone(_),
            FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_),
        ) => return None,
    };
    let FaceSurface::Plane {
        normal: plane_n,
        d: plane_d,
    } = plane_surf
    else {
        return None;
    };

    // Collect exact crossings of the planar face's straight boundary edges
    // with the analytic surface. Each crossing is a point lying on BOTH the
    // plane (it is a plane-boundary edge) and the analytic surface, hence on
    // the section ellipse.
    let face = topo.face(plane_face).ok()?;
    let mut crossings: Vec<Point3> = Vec::new();
    // `merge` is the dedup distance for the seam, rim and outline crossings
    // (`CROSSING_DEDUP`). A hole's crossings do not come through here: the
    // certificate hands them over as it placed them.
    let push_crossing = |p: Point3, crossings: &mut Vec<Point3>, merge: f64| {
        // Keep only points actually on the section curve (rejects a cone's
        // far-nappe root or a seam-line crossing that misses the ellipse).
        let foot = sec.evaluate(sec.project(p));
        if (foot - p).length() > SECTION_ROOT_TOL {
            return;
        }
        // Dedup tolerance: the SAME geometric crossing reached two ways (an
        // exact seam-line × plane intersection, and the line-cylinder quadratic
        // root for a tread boundary that meets the seam) can disagree by a
        // little over 1e-6 at these coordinates. A tighter threshold leaves
        // both, spawning a near-degenerate sliver arc whose drifted endpoint
        // then fails the downstream 1e-7 boundary split and dangles. Treads
        // are ~1e-4 apart, so 1e-5 collapses the duplicate without merging
        // genuinely-distinct crossings. Seam crossings are pushed first, so the
        // exact-on-seam point is the one kept.
        if !crossings.iter().any(|q| (*q - p).length() < merge) {
            crossings.push(p);
        }
    };
    // Split at the analytic FACE's seam boundary FIRST: where the ellipse
    // crosses a seam (the quarter-cylinder's straight u-boundary edge), the
    // arc must terminate so it connects to that seam edge and the part beyond
    // the seam (outside the partial face) is excluded. Each seam line lies in
    // the cylinder surface at constant u; it crosses the tread plane at one
    // point. Collected first so the EXACT-on-seam point wins the dedup over a
    // tread-boundary crossing that coincides with the seam but carries ~1e-6
    // of line-cylinder rounding (else the seam-boundary split, which uses the
    // kernel's 1e-7 tolerance, misses it and the chain end dangles).
    //
    // The analytic face's RIM edges (the cap circles of a cylinder or cone,
    // or an oblique cap ellipse) bound the section just as its seams do: the
    // tread's own boundary crossings are computed against the UNBOUNDED
    // surface, so a tread that reaches past a rim yields a crossing beyond
    // the face, and an arc bounded by it overhangs the face and never splits
    // it. A rim × tread-plane crossing is exact (a conic in a plane), so it
    // is collected here alongside the seam crossings.
    if let Ok(aface) = topo.face(analytic_face) {
        for oe in topo.wire(aface.outer_wire()).ok()?.edges() {
            let Ok(edge) = topo.edge(oe.edge()) else {
                continue;
            };
            let Ok(sv) = topo.vertex(edge.start()) else {
                continue;
            };
            let Ok(ev) = topo.vertex(edge.end()) else {
                continue;
            };
            match edge.curve() {
                EdgeCurve::Line => {
                    if let Some(p) = line_segment_plane_crossing(
                        sv.point(),
                        ev.point(),
                        *plane_n,
                        *plane_d,
                        tol.linear,
                    ) {
                        push_crossing(p, &mut crossings, CROSSING_DEDUP);
                    }
                }
                EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) => {
                    // An open rim arc without parameter authority cannot be
                    // clipped exactly; defer the whole pair to the generic path.
                    for p in conic_edge_plane_crossings(edge, *plane_n, *plane_d, tol.linear)? {
                        push_crossing(p, &mut crossings, CROSSING_DEDUP);
                    }
                }
                // B24: exhaustive over `EdgeCurve` — lines are handled
                // above, circle/ellipse rims here; NURBS and open
                // conics contribute no exact seam/rim crossing.
                EdgeCurve::NurbsCurve(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {}
            }
        }
    }

    // The section lies in the face's plane, so any point of it anchors the
    // frame the face's loops are tested in.
    let loop_frame =
        crate::builder::plane_frame::PlaneFrame::from_normal_and_point(*plane_n, raw.p_start);
    let conic = SectionConic::of_curve(&raw.curve)?;
    let model = conic.tolerance(tol);
    let mut contacts = PlaneFaceContacts {
        face: Some(plane_face),
        ..PlaneFaceContacts::default()
    };
    let mut outer_outline = Vec::new();
    for oe in topo.wire(face.outer_wire()).ok()?.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        if !matches!(edge.curve(), EdgeCurve::Line) {
            // A non-straight boundary edge means this is not a faceted-ramp
            // tread; bail to the generic path rather than guess.
            return None;
        }
        let sp = topo.vertex(edge.start()).ok()?.point();
        let ep = topo.vertex(edge.end()).ok()?.point();
        let (from, to) = if oe.is_forward() { (sp, ep) } else { (ep, sp) };
        outer_outline.push(crate::builder::classify_2d::PlanarLoopEdge::Segment(
            loop_frame.project(from),
            loop_frame.project(to),
        ));
        if let LineContact::Touch(foot) = conic.line_contact(sp, ep, tol) {
            contacts.touches.push(foot);
        }
        for p in line_segment_surface_crossings(sp, ep, analytic_surf, tol.linear) {
            push_crossing(p, &mut crossings, CROSSING_DEDUP);
        }
    }

    // The holes, through the certificate: a hole's crossings are split
    // points exactly as it placed them, each at the PARAMETER it decided the
    // crossing at. That parameter is carried to the span's end and into the
    // edge's trim; it is never read back off the crossing's point, which
    // may be a hole vertex within the band of the section, and the chart
    // angle of a point off an eccentric section is not the parameter of its
    // foot. One within the band of a split point already collected is that
    // point, with the parameter that point has on the section (the gate
    // holds the two parameters to one stretch within the band of the
    // crossing); anything farther is its own, and the gate refuses a span
    // kept beside two it cannot keep apart.
    let certificate = plane_section_certificate::PlaneSectionCertificate::of_face(
        topo,
        plane_face,
        &raw.curve,
        Some(analytic_surf),
        tol,
    )?;
    contacts.touches.extend(certificate.hole_touches());
    let mut hole_splits: Vec<(f64, Point3)> = Vec::new();
    for (_, crossing) in certificate.hole_crossings() {
        contacts.hole_crossings.push((crossing.t, crossing.at));
        if !crossings
            .iter()
            .any(|q| (*q - crossing.at).length() <= model.band)
        {
            hole_splits.push((crossing.t, crossing.at));
        }
    }
    // Every crossing with the outline and with the holes read is a split
    // point, so a span between consecutive crossings lies wholly on the face
    // or wholly off it, and one point of the span decides which: off the
    // face is outside the outline or inside a hole. The extent's own test
    // cannot decide it, because its margin (1 % of the face's smaller side,
    // there for sections running along a boundary) also admits a span that
    // left the face by less than that. Such a span over air was harmless;
    // over material (a cutter overlapping the inner wall of a shelled box
    // leaves the cavity floor into the wall) it stayed a section of the
    // partner cylinder, whose band between the floor and the rim then never
    // closed. Undecided — the point within tolerance of a loop, a span
    // touching it there — leaves a span that ends on no hole to the extent
    // test, as before; whether it may then be emitted is the gate's, which
    // certifies it clear of every hole, and so is a span that ends on a
    // hole.
    // A hole is read to the certificate's own band, never a narrower one: it
    // placed the hole's crossings and touches to that band, so a point it
    // holds within the band of a hole's boundary is on a stretch it called
    // a touch, not one inside the hole. A caller tolerance below the band's
    // floor would otherwise drop a whole span, material and all, for a
    // midpoint in a touch.
    let off_face = |p: Point3| {
        let band = tol.linear * 10.0;
        planar_loop_side(loop_frame.project(p), &outer_outline, band) == Some(false)
            || certificate.inside_a_hole(p, band.max(model.band))
    };

    // Need at least two crossings to bound an arc.
    if crossings.len() + hole_splits.len() < 2 {
        return None;
    }

    // Each crossing with its parameter, sorted by it. A crossing of the
    // outline, a seam or a rim is a root of a line or a conic with the cut
    // surface in the face's plane: a point of the section, whose chart
    // angle is its parameter (`push_crossing` kept it only within
    // `SECTION_ROOT_TOL` of the section's point at that angle). A hole's
    // crossing keeps the parameter the certificate gave it.
    let mut t_pts: Vec<(f64, Point3)> = crossings
        .into_iter()
        .map(|p| (sec.project(p).rem_euclid(std::f64::consts::TAU), p))
        .chain(hole_splits)
        .collect();
    t_pts.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
    // Drop a crossing reached twice (by two adjacent edges). Two crossings
    // are one when they are the same POINT: within the band, or, for two
    // that are not a hole's, within a billionth of the section's size (the
    // rounding of two computations of one root, which is what the 1e-9 rad
    // this compared the parameters with comes to on a circle). A parameter
    // difference is not a length: 1e-9 rad is 5 mm on a section of radius
    // 5e6, and far less along an eccentric ellipse's flat side than round
    // its ends. A hole's crossing is one the certificate placed and told
    // apart from every other; it is never merged away here.
    let [(_, a_axis), (_, b_axis)] = conic.axes;
    let same_root = ROOT_ROUNDING * a_axis.max(b_axis);
    let on_a_hole = |p: Point3| {
        certificate
            .hole_crossings()
            .any(|(_, crossing)| (crossing.at - p).length() <= model.band)
    };
    t_pts.dedup_by(|a, b| {
        let apart = (a.1 - b.1).length();
        apart <= model.band || (apart <= same_root && !on_a_hole(a.1) && !on_a_hole(b.1))
    });
    if t_pts.len() < 2 {
        return None;
    }

    // Walk consecutive crossing pairs (including the wrap-around segment).
    // Emit an arc for each interval the gate keeps.
    let plan = certificate.plan(&t_pts);
    let exact_band =
        revolved_rims::bounded_by_parallels_and_rulings(topo, analytic_face, analytic_surf, tol)
            .is_ok_and(|exact| exact);
    let mut arcs = Vec::new();
    let mut kept_spans = Vec::new();
    let m = t_pts.len();
    for i in 0..m {
        let (t0, p0) = t_pts[i];
        let next = (i + 1) % m;
        let (mut t1, p1) = t_pts[next];
        if t1 <= t0 {
            t1 += std::f64::consts::TAU;
        }
        let t_mid = 0.5 * (t0 + t1);
        let mid = sec.evaluate(t_mid);
        let (plane_extent, partner_extent) = if plane_face == fa {
            (ext_a, ext_b)
        } else {
            (ext_b, ext_a)
        };
        // The partner's rims and rulings were split points above, so when
        // they are its whole boundary a span lies wholly on it or wholly
        // past a rim, and its midpoint decides which against the exact
        // band. The extent's margin (1 % of the band) would keep a span
        // that runs past a rim from a crossing of the planar face's outline
        // with the unbounded carrier, a piece of no face that the cone or
        // cylinder face then cannot partition.
        let elsewhere = if !partner_extent.contains(mid)
            || (exact_band && partner_extent.past_v_band(mid, tol.linear * 10.0))
        {
            plane_section_certificate::Elsewhere::Off
        } else if off_face(mid) || !plane_extent.contains(mid) {
            plane_section_certificate::Elsewhere::OffThePlane
        } else {
            plane_section_certificate::Elsewhere::On
        };
        let kept = match plan.keep(i, (t0, t1), elsewhere) {
            Ok(plane_section_certificate::Kept::No) => continue,
            Ok(kept) => kept,
            Err(error) => {
                *refusal = Some(error);
                return None;
            }
        };
        // Skip a degenerate sliver: a span between two copies of one
        // crossing. The same crossing reached two ways (by two boundary
        // edges that meet on the surface, or by an edge and the seam) can
        // differ by the conditioning of a near-tangent root, the square
        // root of the rounding times the section's size, which outgrows
        // the fixed dedup distance on a large section: a box corner on a
        // cylinder at scale 1000 leaves two copies 1e-3 apart. So the
        // sliver is a LENGTH, a millionth of the section's size (what the
        // 1e-6 rad this compared the parameters with comes to on a circle;
        // on an ellipse a parameter difference is a different length at
        // every point). A span that ends on a hole is not skipped: the
        // gate has certified it, and its ends are farther apart than the
        // separation distance.
        if kept == plane_section_certificate::Kept::AsBefore
            && conic.arc_length(t0, t1) < SLIVER_OF_SIZE * a_axis.max(b_axis)
        {
            continue;
        }
        kept_spans.push(i);
        // Split into sub-arcs each spanning strictly less than π, mirroring
        // the closed-circle window emitter: downstream consumers interpret an
        // open Circle/Ellipse edge as the SHORTER arc between its endpoints,
        // so a span ≥ π would flip to the complementary arc, and a diametric
        // pair would collide in the endpoint-keyed edge merge.
        let span = t1 - t0;
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let n_sub = (span / (std::f64::consts::PI * 0.999)).ceil().max(1.0) as usize;
        #[allow(clippy::cast_precision_loss)]
        let step = span / n_sub as f64;
        let mut prev_t = t0;
        let mut prev_p = p0;
        for k in 1..=n_sub {
            #[allow(clippy::cast_precision_loss)]
            let tk = if k == n_sub { t1 } else { t0 + step * k as f64 };
            let pk = if k == n_sub { p1 } else { sec.evaluate(tk) };
            arcs.push(RawCurve {
                curve: sec.edge_curve(),
                bbox: raw.bbox,
                t_range: (prev_t, tk),
                p_start: prev_p,
                p_end: pk,
            });
            prev_t = tk;
            prev_p = pk;
        }
    }

    if let Err(error) = plan.certify_hole_splits(&kept_spans) {
        *refusal = Some(error);
        return None;
    }
    let spans: Vec<(f64, f64)> = arcs.iter().map(|arc| arc.t_range).collect();
    contacts.certificate = Some(certificate);
    // A touch's foot is a point of a loop edge within the band of the
    // section, not of the section: its parameter is that of its nearest
    // point there, not its chart angle.
    if let Some(pinch) = contacts.pinch(&spans, |p| conic.nearest(p).1, a_axis.max(b_axis), tol) {
        *refusal = Some(pinch);
        return None;
    }

    if arcs.is_empty() { None } else { Some(arcs) }
}

/// Whether `p` lies inside a closed planar loop of lines and circular arcs,
/// or `None` when it lies within `band` of the loop.
///
/// [`crate::builder::classify_2d::point_in_planar_loop`] already abstains
/// near an arc and near a vertex; near the interior of a straight edge it
/// returns whichever side the rounding picks, so that case is measured here.
fn planar_loop_side(
    p: remus_math::vec::Point2,
    outline: &[crate::builder::classify_2d::PlanarLoopEdge],
    band: f64,
) -> Option<bool> {
    use crate::builder::classify_2d::PlanarLoopEdge;
    for edge in outline {
        if let PlanarLoopEdge::Segment(a, b) = *edge {
            let ab = b - a;
            let length_squared = ab.x().mul_add(ab.x(), ab.y() * ab.y());
            let ap = p - a;
            let along = if length_squared > 0.0 {
                (ap.x().mul_add(ab.x(), ap.y() * ab.y()) / length_squared).clamp(0.0, 1.0)
            } else {
                0.0
            };
            if (ap - ab * along).length() <= band {
                return None;
            }
        }
    }
    crate::builder::classify_2d::point_in_planar_loop(p, outline, band)
}

/// A span of a trimmed section shorter than this fraction of the section's
/// larger semi-axis is a sliver between two copies of one crossing (see
/// `trim_ellipse_to_boundary_crossings`).
const SLIVER_OF_SIZE: f64 = 1e-6;

/// The rounding of a root of a boundary edge with a section, as a fraction
/// of the parameter range it is found in: the floor of every window a root
/// is accepted in, under the linear tolerance as a length.
const ROOT_ROUNDING: f64 = 1e-9;

/// How far a crossing found on a boundary edge's line may lie from the
/// section and still be taken as a point of it (rejects a cone's far-nappe
/// root or a seam-line crossing that misses the section).
const SECTION_ROOT_TOL: f64 = 1e-6;

/// The distance below which two crossings of a planar face's boundary with
/// an elliptical section are taken for one (see
/// `trim_ellipse_to_boundary_crossings`).
const CROSSING_DEDUP: f64 = 1e-5;

/// The refusal for a straight hole edge whose chord with the section cannot
/// be resolved: the edge stays within tolerance of the cut surface along it
/// (`roots` is `None`), or the crossings found (`roots`) do not bound it
/// (see [`Chord::enters`] and [`Chord::resolved_by`]).
fn unresolved_chord_message(
    edge: remus_topology::edge::EdgeId,
    roots: Option<&[Point3]>,
    chord: Chord,
) -> String {
    let why = roots.map_or_else(
        || "the edge stays within tolerance of the cut surface along it".to_owned(),
        |roots| format!("{} crossing(s) of the edge bound it", roots.len()),
    );
    format!(
        "a section passes hole edge {edge:?} of a planar face by more than the tolerance \
         along a chord of length {:e}, but {why}; the contact cannot be told from a tangency",
        2.0 * chord.half,
    )
}

/// The refusal for a crossing of a hole that lies closer than `separate`,
/// the least distance between two distinct section vertices on a planar
/// face ([`crate::section_tolerance::SectionTolerance::separate`]), to
/// another vertex the face carries there.
fn close_crossings_message(
    hole: remus_topology::wire::WireId,
    at: Point3,
    separate: f64,
    why: &str,
) -> String {
    format!(
        "a section meets hole {hole:?} of a planar face at {at:?} in crossings closer than \
         {separate:e}, the distance at which two crossings are one, and {why}; the contact \
         cannot be told from a tangency"
    )
}

/// A closed circle or ellipse section as its centre and its two axes.
#[derive(Clone, Copy)]
struct SectionConic {
    center: Point3,
    /// Unit axis and semi-axis length, twice (equal lengths for a circle).
    axes: [(Vec3, f64); 2],
}

/// How a [`SectionConic`] meets the line carrying a straight edge.
#[derive(Clone, Copy, PartialEq, Debug)]
enum LineContact {
    /// The line passes clear of the section, or its touch is not inside the
    /// edge.
    Miss,
    /// The section reaches the line within the linear tolerance either way,
    /// at this point strictly inside the edge: a tangency there, not a
    /// change of side.
    Touch(Point3),
    /// The section reaches more than the linear tolerance past the line,
    /// meeting it along this chord.
    Cross(Chord),
}

/// Where a line crosses a [`SectionConic`], measured along a straight edge
/// from its start: the chord's midpoint and half-length, the edge's length,
/// and how close to an end of the edge a chord end may lie and still be
/// counted (see [`Chord::ends_inside`]).
#[derive(Clone, Copy, PartialEq, Debug)]
struct Chord {
    mid: f64,
    half: f64,
    length: f64,
    slack: f64,
    /// Where the EDGE runs deepest inside the section: the chord's midpoint
    /// on the edge's line, or the end of the edge nearer it when the
    /// midpoint lies beyond the edge.
    deepest: Point3,
    /// The band either side of tangency the contact was classified with.
    band: f64,
}

impl Chord {
    /// How many of the chord's two ends lie inside the edge, or `None` when
    /// an end lies within `slack` of an end of the edge: a crossing there is
    /// shared with the neighbouring edge and its count is not this edge's to
    /// decide.
    fn ends_inside(&self) -> Option<usize> {
        let mut inside = 0;
        for end in [self.mid - self.half, self.mid + self.half] {
            if end > self.slack && end < self.length - self.slack {
                inside += 1;
            } else if end > -self.slack && end < self.length + self.slack {
                return None;
            }
        }
        Some(inside)
    }

    /// The length of the chord that lies on the edge itself.
    fn on_edge(&self) -> f64 {
        ((self.mid + self.half).min(self.length) - (self.mid - self.half).max(0.0)).max(0.0)
    }

    /// Whether the crossings `roots` found for this chord's edge (on the
    /// section, not merged yet) resolve it: as many as the chord puts inside
    /// the edge, and two of them farther apart than `merge`, the distance at
    /// which the caller takes two crossings for one.
    ///
    /// When they do not, the section passes more than the tolerance beyond
    /// the edge's line along a stretch the crossings cannot bound, and the
    /// spans between crossings no longer lie wholly on or off the face.
    fn resolved_by(&self, roots: &[Point3], merge: f64) -> bool {
        match self.ends_inside() {
            None => true,
            Some(2) => roots.len() == 2 && (roots[0] - roots[1]).length() > merge,
            Some(n) => roots.len() == n,
        }
    }

    /// Whether the edge runs more than the band inside `surface`, the
    /// surface the section was cut from, where it runs deepest inside the
    /// section.
    ///
    /// Only asked of an edge that runs inside the section for longer than
    /// the separation distance (see [`Chord::on_edge`]): a shorter stretch
    /// ends within that distance of a vertex, and its crossing is decided
    /// with the neighbouring edge's (see [`plane_section_certificate`]).
    ///
    /// The reach past the line is measured in the section's plane. Where
    /// that plane meets the surface at a grazing angle (a cylinder tilted
    /// nearly into the plane, cut along its long axis), the edge can pass
    /// the section by many tolerances in the plane and yet stay within the
    /// tolerance of the surface along the whole chord: the two crossings
    /// and a touch then describe the same contact to within tolerance, and
    /// neither reading is safe.
    fn enters(&self, surface: &FaceSurface) -> bool {
        analytic_surface_distance(surface, self.deepest).is_none_or(|d| d > self.band)
    }
}

/// The distance from `p` to an analytic surface, in closed form; `None` for
/// a spline surface.
///
/// A cone counts both nappes (the distance to the nearer generator line in
/// the point's meridian half-plane: a lower bound where the nearest point
/// would be past the apex).
fn analytic_surface_distance(surface: &FaceSurface, p: Point3) -> Option<f64> {
    // A point's distance from an axis through `origin`, and its height along
    // the axis.
    let meridian = |origin: Point3, axis: Vec3| {
        let w = p - origin;
        let height = axis.dot(w);
        ((w - axis * height).length(), height)
    };
    match surface {
        FaceSurface::Plane { normal, d } => {
            Some((normal.dot(p - Point3::new(0.0, 0.0, 0.0)) - d).abs())
        }
        FaceSurface::Cylinder(c) => {
            let (rho, _) = meridian(c.origin(), c.axis());
            Some((rho - c.radius()).abs())
        }
        FaceSurface::Cone(c) => {
            // `ρ = t · cot(a)`: the generators are the lines through the
            // apex at angle `a` to the radial direction, either side.
            let (rho, t) = meridian(c.apex(), c.axis());
            let (sin, cos) = c.half_angle().sin_cos();
            Some(
                rho.mul_add(sin, -t * cos)
                    .abs()
                    .min(rho.mul_add(sin, t * cos).abs()),
            )
        }
        FaceSurface::Sphere(sphere) => {
            Some(((p - sphere.center()).length() - sphere.radius()).abs())
        }
        FaceSurface::Torus(torus) => {
            let (rho, h) = meridian(torus.center(), torus.z_axis());
            Some(((rho - torus.major_radius()).hypot(h) - torus.minor_radius()).abs())
        }
        FaceSurface::Nurbs(_) => None,
    }
}

impl SectionConic {
    fn of_circle(circle: &remus_math::curves::Circle3D) -> Self {
        Self {
            center: circle.center(),
            axes: [
                (circle.u_axis(), circle.radius()),
                (circle.v_axis(), circle.radius()),
            ],
        }
    }

    /// `None` for anything but a circle or an ellipse.
    fn of_curve(curve: &EdgeCurve) -> Option<Self> {
        match curve {
            EdgeCurve::Circle(circle) => Some(Self::of_circle(circle)),
            EdgeCurve::Ellipse(ellipse) => Some(Self {
                center: ellipse.center(),
                axes: [
                    (ellipse.u_axis(), ellipse.semi_major()),
                    (ellipse.v_axis(), ellipse.semi_minor()),
                ],
            }),
            // B24: exhaustive over `EdgeCurve` — only a closed circle or
            // ellipse is a section conic.
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => None,
        }
    }

    /// The chart angle of `p`: `atan2((p − c)·v / b, (p − c)·u / a)`, the
    /// parameter [`Self::point`] maps back to the section.
    fn angle(&self, p: Point3) -> f64 {
        let [(u, a), (v, b)] = self.axes;
        let w = p - self.center;
        (w.dot(v) / b).atan2(w.dot(u) / a)
    }

    /// The section's point at chart angle `t`.
    fn point(&self, t: f64) -> Point3 {
        let [(u, a), (v, b)] = self.axes;
        let (sin, cos) = t.sin_cos();
        self.center + u * (a * cos) + v * (b * sin)
    }

    /// The section's speed at chart angle `t`: the length it covers per
    /// unit of its parameter there. It runs from the smaller semi-axis (at
    /// the major vertices) to the larger (at the minor ones), so a
    /// parameter difference is a length only through it.
    fn speed(&self, t: f64) -> f64 {
        let [(_, a), (_, b)] = self.axes;
        let (sin, cos) = t.sin_cos();
        (a * sin).hypot(b * cos)
    }

    /// The length of the section from chart angle `t0` to `t1`, by its
    /// inscribed polygon (a lower bound, within a percent below a quarter
    /// turn of a circle; exact in the limit of a short span).
    fn arc_length(&self, t0: f64, t1: f64) -> f64 {
        const STEPS: u32 = 16;
        let mut length = 0.0;
        let mut previous = self.point(t0);
        for step in 1..=STEPS {
            let next = self.point((t1 - t0).mul_add(f64::from(step) / f64::from(STEPS), t0));
            length += (next - previous).length();
            previous = next;
        }
        length
    }

    /// The tolerance model for this section: see
    /// [`crate::section_tolerance`]. The coordinate scale is the centre's
    /// distance from the origin plus the larger semi-axis, the magnitude of
    /// every coordinate a crossing with it is computed from.
    fn tolerance(&self, tol: Tolerance) -> crate::section_tolerance::SectionTolerance {
        let [(_, a), (_, b)] = self.axes;
        let coord = (self.center - Point3::new(0.0, 0.0, 0.0)).length() + a.max(b);
        crate::section_tolerance::SectionTolerance::at(tol.linear, coord)
    }

    /// The distance from `p`, a point of the section's plane, to the
    /// section, and the chart angle of its foot; first order in the
    /// distance (exact for a circle). `F / |∇F|` for the implicit form
    /// `F = (x/a)² + (y/b)² − 1`: the chart's own radial projection moves a
    /// point of an eccentric ellipse along the curve by up to the ratio of
    /// the semi-axes times its distance, and is not a distance at all.
    fn nearest(&self, p: Point3) -> (f64, f64) {
        let [(u, a), (v, b)] = self.axes;
        let w = p - self.center;
        let (x, y) = (w.dot(u), w.dot(v));
        let implicit = (x / a).mul_add(x / a, (y / b) * (y / b)) - 1.0;
        let (gx, gy) = (2.0 * x / (a * a), 2.0 * y / (b * b));
        let slope_squared = gx.mul_add(gx, gy * gy);
        if slope_squared.is_nan() || slope_squared <= 0.0 {
            return (f64::INFINITY, 0.0);
        }
        let step = implicit / slope_squared;
        let (fx, fy) = (gx.mul_add(-step, x), gy.mul_add(-step, y));
        (
            implicit.abs() / slope_squared.sqrt(),
            (fy / b).atan2(fx / a),
        )
    }

    /// The section's bounding box.
    fn bounds(&self) -> Aabb3 {
        let [(u, a), (v, b)] = self.axes;
        let reach = Vec3::new(
            (a * u.x()).hypot(b * v.x()),
            (a * u.y()).hypot(b * v.y()),
            (a * u.z()).hypot(b * v.z()),
        );
        Aabb3 {
            min: self.center + (-reach),
            max: self.center + reach,
        }
    }

    /// Classify the contact with the segment `sp → ep`, which lies in the
    /// section's plane.
    ///
    /// A crossing is reported only where the chord reaches the segment
    /// itself (to within the slack its crossings are clamped with): a line
    /// that crosses the section past the segment's ends is a miss.
    ///
    /// The reach is measured in the plane, in length units: with `n` the
    /// line's unit normal pointing away from the centre and `s` the line's
    /// distance from it, the section reaches `h − s` past the line, where
    /// `h = √((a·n·u)² + (b·n·v)²)` is the conic's support distance along
    /// `n` (`r` for a circle). That is the true penetration whatever the
    /// eccentricity; a chart that maps the section to the unit circle
    /// distorts it, by up to the ratio of the semi-axes.
    ///
    /// The band either side of tangency is the tolerance model's
    /// ([`crate::section_tolerance::SectionTolerance::band`]): the linear
    /// tolerance, widened to the rounding of `h − s` where the coordinates
    /// are large enough for that to exceed it.
    ///
    /// A touch is not a crossing. The section stays on one side of the edge
    /// there to within the band, so a split point would cut off a span that
    /// does not change sides, and the two roots of a grazing pair are
    /// conditioning noise.
    ///
    /// A touch at an END of the edge is not reported. That is where a
    /// straight side of a rounded outline runs tangentially into its corner
    /// arc: a section riding the arc (a stacked part's corner cylinder of
    /// the same radius) meets the side there and nowhere pinches the face.
    fn line_contact(&self, sp: Point3, ep: Point3, tol: Tolerance) -> LineContact {
        let [(u, a), (v, b)] = self.axes;
        let normal = u.cross(v);
        let edge = ep - sp;
        let in_plane = edge - normal * normal.dot(edge);
        let length = in_plane.length();
        if length.is_nan() || length <= 0.0 {
            return LineContact::Miss;
        }
        let dir = in_plane * (1.0 / length);
        let w = sp - self.center;
        let mut away = normal.cross(dir);
        let mut offset = w.dot(away);
        if offset < 0.0 {
            away = -away;
            offset = -offset;
        }
        let support = (a * away.dot(u)).hypot(b * away.dot(v));
        let reach = support - offset;
        if !reach.is_finite() || support <= 0.0 {
            return LineContact::Miss;
        }
        let band = self.tolerance(tol).band;
        // The line in the chart where the section is the unit circle: it
        // runs at `chart_speed` per unit length, and its point nearest the
        // centre (the chord's midpoint) is `mid` along the edge.
        let (wx, wy) = (w.dot(u) / a, w.dot(v) / b);
        let (dx, dy) = (dir.dot(u) / a, dir.dot(v) / b);
        let chart_speed = dx.hypot(dy);
        let mid = -wx.mul_add(dx, wy * dy) / (chart_speed * chart_speed);
        // Half the chord cut by the line moved `depth` toward the centre,
        // from `1 − (chart distance)²` written without cancellation.
        let half_chord = |depth: f64| {
            let past = (reach + depth).max(0.0);
            (past * (2.0f64.mul_add(support, -past)).max(0.0)).sqrt() / (support * chart_speed)
        };
        if reach > band {
            // The chord is on the LINE. An edge that ends short of it (by
            // more than the slack its crossings are clamped with) does not
            // meet the section at all, however deep the line runs: nothing
            // about the line past the edge's ends is the edge's contact.
            let (half, slack) = (half_chord(0.0), 10.0 * band);
            if mid + half < -slack || mid - half > length + slack {
                return LineContact::Miss;
            }
            return LineContact::Cross(Chord {
                mid,
                half,
                length,
                slack,
                deepest: sp + dir * mid.clamp(0.0, length),
                band,
            });
        }
        if reach < -band {
            return LineContact::Miss;
        }
        // Within the band the section stays within it of the line along the
        // chord of the line moved `band` toward the centre; the touch lies
        // inside the edge when that whole stretch does.
        let stretch = half_chord(band) + band;
        if mid > stretch && mid < length - stretch {
            LineContact::Touch(sp + dir * mid)
        } else {
            LineContact::Miss
        }
    }
}

/// Where a section `circle` touches (without crossing) the coplanar circle
/// `rim`, when that is a point strictly inside the boundary edge lying on it.
///
/// Two coplanar circles that graze keep one root in
/// [`remus_math::curves::Circle3D::intersect_circle`], the tangency foot. As
/// for a straight edge, a foot at an end of the arc is the tangent run of
/// one boundary edge into the next and is not reported.
fn circle_touch_on_arc_edge(
    edge: &Edge,
    edge_id: remus_topology::edge::EdgeId,
    (sp, ep): (Point3, Point3),
    rim: &remus_math::curves::Circle3D,
    circle: &remus_math::curves::Circle3D,
    tol: Tolerance,
) -> Result<Option<Point3>, AlgoError> {
    if circle.intersect_circle(rim, tol.linear).len() != 1 {
        return Ok(None);
    }
    let reach = (2.0 * circle.radius().max(rim.radius()) * tol.linear).sqrt() + tol.linear;
    Ok(
        circle_arc_crossings(edge, edge_id, sp, ep, rim, circle, tol)?
            .into_iter()
            .map(|(foot, _)| foot)
            .find(|foot| {
                edge.is_closed() || ((*foot - sp).length() > reach && (*foot - ep).length() > reach)
            }),
    )
}

/// Where a closed section touches the loops of a planar face and where it
/// crosses the face's holes: what decides whether the spans kept of it pinch
/// the face.
#[derive(Default)]
struct PlaneFaceContacts {
    /// The planar face, once it has contributed anything.
    face: Option<FaceId>,
    /// Transversal crossings of the face's holes: the section's parameter
    /// at each, as the certificate decided it, and the point.
    hole_crossings: Vec<(f64, Point3)>,
    /// Touches of the outline or of a hole, strictly inside an edge.
    touches: Vec<Point3>,
    /// The certificate of the section against the face's loops, once its
    /// holes have been read: the gate for every span that ends on a hole.
    certificate: Option<plane_section_certificate::PlaneSectionCertificate>,
}

impl PlaneFaceContacts {
    /// The refusal for kept `spans` of the section (parameter ranges, the
    /// upper end possibly past a full turn) that both end on a hole and pass
    /// through or end at a touch; `project` gives the parameter of the
    /// section's point nearest a touch's foot and `radius` the section's
    /// size.
    ///
    /// What is left of the face then narrows to a point at the touch: a
    /// ring cut through from its hole to a tangency with its outline is one
    /// region whose boundary passes through that point twice. The boundary
    /// representation of it comes out right, but nothing downstream is
    /// qualified on such a face (measured on a shelled wall cut by a cutter
    /// tangent to its outer side: one open mesh edge at the pinch and a
    /// volume 1e-6 off, accepted). Until a pinched face is carried through
    /// meshing and measurement, the pair is refused by name.
    ///
    /// Only contacts on a KEPT span count: a crossing at one of its ends, a
    /// touch along it. A touch of a hole is the stretch of the section
    /// within the tolerance of the hole, and counts when that stretch
    /// reaches into a kept span; one on the far side of a crossing, where
    /// the section runs inside the hole, does not. The section is the whole
    /// circle of its surface, and the partner face may be a small patch of that
    /// surface (a rounded corner): the circle of such a corner touches the
    /// straight sides it runs into and crosses openings far from the patch,
    /// none of which the patch's own arc comes near. A touch alone, or with
    /// crossings of the outline only, is never refused: those keep the
    /// handling they had.
    fn pinch(
        &self,
        spans: &[(f64, f64)],
        project: impl Fn(Point3) -> f64,
        radius: f64,
        tol: Tolerance,
    ) -> Option<AlgoError> {
        use std::f64::consts::TAU;
        let face = self.face?;
        // A touch at tolerance spans a chord of half-length `sqrt(2·r·tol)`.
        let slack = ((2.0 * radius * tol.linear).sqrt() + tol.linear) / radius;
        let on_kept_span = |t: f64| {
            spans.iter().any(|&(t0, t1)| {
                let turns = ((t0 - slack - t) / TAU).ceil();
                TAU.mul_add(turns, t) <= t1 + slack
            })
        };
        // A touch of a hole is a stretch the certificate knows the ends of;
        // any other is placed by its foot and the slack.
        let touch_on_kept_span = |p: &Point3| {
            self.certificate
                .as_ref()
                .and_then(|certificate| certificate.hole_touch_on(*p, spans))
                .unwrap_or_else(|| on_kept_span(project(*p)))
        };
        // A crossing is at the parameter the certificate decided it at.
        (self.hole_crossings.iter().any(|&(t, _)| on_kept_span(t))
            && self.touches.iter().any(touch_on_kept_span))
        .then(|| {
            AlgoError::IntersectionFailed(format!(
                "a section crosses a hole of planar face {face:?} and touches one of its \
                     loops; the face it leaves narrows to a point there"
            ))
        })
    }
}

/// One hole of a planar face against a closed section, as the certificate
/// reads it (see [`plane_section_certificate`]).
#[cfg(test)]
struct PlaneHoleCrossings {
    /// The hole's edges in its frame, in traversal order.
    outline: Vec<crate::builder::classify_2d::PlanarLoopEdge>,
    /// Where the section crosses the hole, one point per crossing.
    crossings: Vec<Point3>,
    /// Where the section touches the hole without crossing it.
    touches: Vec<Point3>,
}

/// One hole of a planar face against a closed plane × cylinder/cone
/// `section`: its outline, the points where the section crosses it, and
/// where the section touches it. `Ok(None)` reports a hole the certificate
/// cannot read (an edge with no exact contact with the section, or an arc
/// with no stored parameter range) or one the section runs along all the
/// way round.
///
/// # Errors
///
/// The refusal the gate raises as soon as a span ending at one of the
/// hole's crossings is kept ([`plane_section_certificate::SpanPlan::keep`]):
/// a crossing that cannot be placed, two closer than the separation
/// distance, one that close to a vertex it is not at, a straight edge whose
/// chord with the section is not resolved, or a side of the hole that could
/// not be read along a stretch of the section.
#[cfg(test)]
fn plane_hole_crossings(
    topo: &Topology,
    wire_id: remus_topology::wire::WireId,
    section: &EdgeCurve,
    analytic_surf: &FaceSurface,
    tol: Tolerance,
) -> Result<Option<PlaneHoleCrossings>, AlgoError> {
    let Some(hole) =
        plane_section_certificate::certify_hole(topo, wire_id, section, Some(analytic_surf), tol)
    else {
        return Ok(None);
    };
    if let Some(why) = hole
        .crossings()
        .find_map(|crossing| crossing.taint.clone())
        .or_else(|| hole.undecided())
    {
        return Err(AlgoError::IntersectionFailed(why));
    }
    Ok(Some(PlaneHoleCrossings {
        crossings: hole.crossings().map(|crossing| crossing.at).collect(),
        touches: hole.touches().collect(),
        outline: hole.outline,
    }))
}

/// Exact crossings of a circular or elliptical EDGE with the plane
/// `normal·p = d`, restricted to the edge's own arc.
///
/// A conic `c + a·cos(t)·u + b·sin(t)·v` meets the plane where
/// `A·cos(t) + B·sin(t) = C` with `A = a·(n·u)`, `B = b·(n·v)`,
/// `C = d − n·c`, which has the closed-form roots
/// `t = atan2(B, A) ± acos(C / √(A² + B²))`. A closed edge keeps both roots;
/// an open arc keeps those inside its stored parameter domain
/// ([`remus_topology::edge::Edge::strict_domain`] — the arc is never
/// reconstructed from its endpoints), and `None` reports an open arc without
/// that authority. A conic lying in the plane (or parallel to it) contributes
/// nothing: the section is then along the rim itself and belongs to the
/// edge-face phases.
///
/// Two roots are one when they are one POINT, within `linear`: a parameter
/// difference is a different length on every conic and at every point of an
/// ellipse, and the fixed 1e-9 rad this compared took two crossings 1e-2
/// apart on a rim of radius 5e6 for one. The windows a root is accepted in
/// (the plane touching the conic, a root at an end of the arc) are `linear`
/// as a length, or the root's own rounding, a billionth of the parameter
/// range, where that is larger.
fn conic_edge_plane_crossings(
    edge: &remus_topology::edge::Edge,
    normal: Vec3,
    d: f64,
    linear: f64,
) -> Option<Vec<Point3>> {
    let (center, u_scaled, v_scaled) = match edge.curve() {
        EdgeCurve::Circle(c) => (c.center(), c.u_axis() * c.radius(), c.v_axis() * c.radius()),
        EdgeCurve::Ellipse(e) => (
            e.center(),
            e.u_axis() * e.semi_major(),
            e.v_axis() * e.semi_minor(),
        ),
        // B24: exhaustive over `EdgeCurve` — only circle/ellipse
        // edges admit conic crossings; lines, NURBS, and open
        // conics contribute none.
        EdgeCurve::Line
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => return Some(Vec::new()),
    };
    let domain = if edge.is_closed() {
        None
    } else {
        let (t0, t1) = edge.strict_domain().ok()?;
        Some(if t0 <= t1 { (t0, t1) } else { (t1, t0) })
    };
    let a = normal.dot(u_scaled);
    let b = normal.dot(v_scaled);
    let c = d - (normal.x() * center.x() + normal.y() * center.y() + normal.z() * center.z());
    // `r` is how far the conic departs from a plane parallel to the section
    // plane. A rim coplanar with the tread (a cap of a bore drilled square
    // through a block) has `a`, `b` and `c` all at rotation-noise level, so
    // the test has to be relative to the conic's size: an absolute 1e-15
    // let `c / r` come out as a random ratio and invented two crossings on
    // every such cap.
    let r = a.hypot(b);
    if r <= 1e-9 * (u_scaled.length() + v_scaled.length()) {
        return Some(Vec::new());
    }
    // The plane may miss the conic by the linear tolerance, or by the
    // rounding of `c` against `r` where that is larger, and still touch it.
    if c.abs() > r.mul_add(1.0 + 1e-9, linear) {
        return Some(Vec::new());
    }
    let phi = b.atan2(a);
    let delta = (c / r).clamp(-1.0, 1.0).acos();
    let at = |t: f64| {
        let (s, co) = t.sin_cos();
        center + u_scaled * co + v_scaled * s
    };
    // The conic's speed: the length it covers per unit of its parameter.
    let speed = |t: f64| {
        let (s, co) = t.sin_cos();
        (v_scaled * co - u_scaled * s).length()
    };
    let mut roots = vec![phi + delta];
    if (at(phi + delta) - at(phi - delta)).length() > linear {
        roots.push(phi - delta);
    }

    let tau = std::f64::consts::TAU;
    let hits = roots
        .into_iter()
        .filter(|&t| {
            domain.is_none_or(|(t0, t1)| {
                // Unwrap `t` into `[t0, t0 + τ)` before testing the arc; a
                // root at the arc's start can round to just under `t0 + τ`.
                let tt = t0 + (t - t0).rem_euclid(tau);
                tt <= t1 + ROOT_ROUNDING.max(linear / speed(t1))
                    || tt >= t0 + tau - ROOT_ROUNDING.max(linear / speed(t0))
            })
        })
        .map(at)
        .collect();
    Some(hits)
}

/// Crossing of a line SEGMENT `[sp, ep]` with the plane `normal·p = d`.
/// Returns the point for the root parameter `s ∈ [0, 1]`, or `None` if the
/// segment is parallel to the plane or crosses it more than `linear` (a
/// length) past one of its ends.
fn line_segment_plane_crossing(
    sp: Point3,
    ep: Point3,
    normal: Vec3,
    d: f64,
    linear: f64,
) -> Option<Point3> {
    let dir = ep - sp;
    let denom = dir.dot(normal);
    if denom.abs() < 1e-15 {
        return None;
    }
    let sp_dot = sp.x() * normal.x() + sp.y() * normal.y() + sp.z() * normal.z();
    let s = (d - sp_dot) / denom;
    let slack = segment_parameter_slack(dir, linear);
    if !(-slack..=1.0 + slack).contains(&s) {
        return None;
    }
    Some(sp + dir * s.clamp(0.0, 1.0))
}

/// How far past an end of a segment with direction vector `dir` (whose
/// parameter runs over `[0, 1]`) a root may lie and still be that end, as a
/// parameter difference: the linear tolerance, a length, or the root's own
/// rounding where that is larger.
///
/// The rounding term is relative, a billionth of the segment: a root of
/// the quadratic at an end of a segment thousands of units long comes out a
/// few 1e-10 of the parameter past it (a box corner on the cylinder at
/// scale 1000 is 3e-6 past, in length), and a length-only window would
/// lose it. The tolerance term is what the fixed 1e-9 lacked: on a segment
/// shorter than a hundred units that is less than the linear tolerance,
/// down to a nanometre on a unit edge, so a crossing at a corner could miss
/// both edges that meet there.
fn segment_parameter_slack(dir: Vec3, linear: f64) -> f64 {
    let length = dir.length();
    if length > 0.0 {
        ROOT_ROUNDING.max(linear / length)
    } else {
        0.0
    }
}

/// Exact crossings of a line SEGMENT `[sp, ep]` with an analytic surface
/// (cylinder or cone lateral). Returns the 3D crossing points whose parameter
/// lies within the segment, to within `linear` (a length) past its ends.
/// Other surface types return an empty vec (the caller treats "no
/// crossings" as "fall back to uniform-t").
fn line_segment_surface_crossings(
    sp: Point3,
    ep: Point3,
    surface: &FaceSurface,
    linear: f64,
) -> Vec<Point3> {
    match surface {
        FaceSurface::Cylinder(cyl) => line_segment_cylinder_crossings(sp, ep, cyl, linear),
        FaceSurface::Cone(cone) => line_segment_cone_crossings(sp, ep, cone, linear),
        // B24: exhaustive over `FaceSurface` — only cylinder/cone
        // laterals admit exact segment crossings; planes, spheres,
        // tori, and NURBS report none (uniform-t fallback).
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => Vec::new(),
    }
}

/// Solve the quadratic for where the segment `[sp, ep]` crosses an infinite
/// cylinder of `radius` about `axis` through `origin`. Returns crossing points
/// for roots `s ∈ [0, 1]`.
fn line_segment_cylinder_crossings(
    sp: Point3,
    ep: Point3,
    cyl: &remus_math::surfaces::CylindricalSurface,
    linear: f64,
) -> Vec<Point3> {
    let axis = cyl.axis();
    let o = cyl.origin();
    let r = cyl.radius();
    let d = ep - sp;
    let w = sp - o;
    // Component of each vector perpendicular to the axis.
    let perp = |v: Vec3| -> Vec3 { v - axis * axis.dot(v) };
    let dp = perp(d);
    let wp = perp(w);
    let a = dp.dot(dp);
    let b = 2.0 * wp.dot(dp);
    let c = wp.dot(wp) - r * r;
    solve_segment_quadratic(a, b, c, sp, d, linear)
}

/// Crossings of the segment `[sp, ep]` with an infinite cone. With the
/// surface convention `P = apex + v(radial·cos a + axis·sin a)`, a point at
/// perpendicular radial distance `ρ` and axial distance `t = axis·(P-apex)`
/// lies on the cone when `ρ = t·cot(a)`, i.e. `ρ²·tan²(a) = t²`. Solved as a
/// quadratic in the segment parameter `s`.
fn line_segment_cone_crossings(
    sp: Point3,
    ep: Point3,
    cone: &remus_math::surfaces::ConicalSurface,
    linear: f64,
) -> Vec<Point3> {
    let apex = cone.apex();
    let axis = cone.axis();
    let tan_a = cone.half_angle().tan();
    let k = tan_a * tan_a;
    let d = ep - sp;
    let w = sp - apex;
    let perp = |v: Vec3| -> Vec3 { v - axis * axis.dot(v) };
    let dp = perp(d);
    let wp = perp(w);
    let da = axis.dot(d);
    let wa = axis.dot(w);
    // k·|perp(w + s d)|^2 = (axis·(w + s d))^2
    let a = k * dp.dot(dp) - da * da;
    let b = 2.0 * (k * wp.dot(dp) - da * wa);
    let c = k * wp.dot(wp) - wa * wa;
    solve_segment_quadratic(a, b, c, sp, d, linear)
}

/// Solve `a s^2 + b s + c = 0` for `s ∈ [0, 1]` and return the 3D points
/// `sp + s·d`; a root within `linear` (a length) past an end of the segment
/// is that end. Handles the near-linear (`a ≈ 0`) and no-real-root cases.
fn solve_segment_quadratic(
    a: f64,
    b: f64,
    c: f64,
    sp: Point3,
    d: Vec3,
    linear: f64,
) -> Vec<Point3> {
    let mut pts = Vec::new();
    let slack = segment_parameter_slack(d, linear);
    let mut push_s = |s: f64| {
        if (-slack..=1.0 + slack).contains(&s) {
            let sc = s.clamp(0.0, 1.0);
            pts.push(sp + d * sc);
        }
    };
    if a.abs() < 1e-15 {
        if b.abs() >= 1e-15 {
            push_s(-c / b);
        }
        return pts;
    }
    let disc = b * b - 4.0 * a * c;
    if disc < 0.0 {
        return pts;
    }
    let sq = disc.sqrt();
    push_s((-b - sq) / (2.0 * a));
    push_s((-b + sq) / (2.0 * a));
    pts
}

/// Clip an OPEN marched-NURBS section to its in-face span(s) at EXACT
/// crossings with a plane face's straight boundary edges.
///
/// Gated (returns `None`, deferring to the generic sample-clip, otherwise):
/// - `raw` is an open `NurbsCurve` (the plane×cone hyperbola/parabola fit;
///   lines are clipped by `clip_line_to_face`, circles/ellipses have exact
///   paths of their own),
/// - `plane_face`'s extent is planar and ALL its boundary edges (outer and
///   inner wires) are straight `Line` edges — the polygon then IS the exact
///   boundary,
/// - every sampled curve point lies in the face's plane (the section of this
///   pair genuinely lives on the plane face).
///
/// Each boundary crossing is found on the sampled 2D polyline, then refined by
/// bisecting the signed side-of-boundary-line function in curve parameter —
/// machine-precision endpoints ON the boundary edge, so
/// `split_boundary_edges_at_3d_points` anchors them and adjacent faces'
/// sections (which cross the same shared edges at the same 3D points) chain
/// into a closed loop. Kept spans are the intervals between consecutive
/// crossings whose midpoints lie inside the face polygon (outside its holes)
/// AND inside the partner face's extent.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn trim_open_curve_to_plane_face_lines(
    topo: &Topology,
    plane_face: FaceId,
    plane_surf: &FaceSurface,
    other_surf: &FaceSurface,
    raw: &RawCurve,
    ext_plane: &FaceExtent,
    ext_other: &FaceExtent,
    tol: Tolerance,
) -> Option<Vec<RawCurve>> {
    use crate::builder::classify_2d::point_in_polygon_2d;
    use remus_math::vec::Point2;

    // Gated to CONE partners: the plane x cone conic (the `Points`-fit
    // hyperbola/parabola) is the configuration whose whole-curve sections
    // leave small plane faces unsplit (the dovetail tongue relief). Marched
    // sections against NURBS/cylinder partners stay on the generic path —
    // the honeycomb wall-cut weave is calibrated against those staying whole
    // (clipping them regressed its over-share pin).
    if !matches!(other_surf, FaceSurface::Cone(_)) {
        return None;
    }
    if !matches!(raw.curve, EdgeCurve::NurbsCurve(_)) {
        return None;
    }
    if (raw.p_start - raw.p_end).length() < 1e-7 {
        return None;
    }
    if !matches!(plane_surf, FaceSurface::Plane { .. }) {
        return None;
    }
    let FaceExtent::Plane {
        frame, poly, holes, ..
    } = ext_plane
    else {
        return None;
    };
    // Exact crossings are only computed against STRAIGHT boundary edges, so
    // the plane face's straight edges must dominate where the conic exits.
    // Curved boundary edges (a prior cut's rim arcs and conics — the second
    // relief cut of a compound-relieved tongue) are tolerated as long as the
    // kept pieces never need a crossing against them: their chords still
    // enter the sampled polygon for containment, and a piece straying into a
    // curved edge's chord/arc ambiguity is rejected below by the dense
    // in-polygon sample check (declining to the generic path as before).
    let face = topo.face(plane_face).ok()?;
    let mut has_curved_boundary = false;
    for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        let wire = topo.wire(wid).ok()?;
        for oe in wire.edges() {
            if !matches!(topo.edge(oe.edge()).ok()?.curve(), EdgeCurve::Line) {
                has_curved_boundary = true;
            }
        }
    }

    let n_samples = 64usize;
    let eval_at =
        |t: f64| -> Point3 { raw.curve.evaluate_with_endpoints(t, raw.p_start, raw.p_end) };
    // The section must lie in the plane (frame round-trip). Sampled check.
    let sample_t = |i: usize| -> f64 {
        #[allow(clippy::cast_precision_loss)]
        let f = i as f64 / n_samples as f64;
        raw.t_range.0 + (raw.t_range.1 - raw.t_range.0) * f
    };
    for i in 0..=n_samples {
        let p = eval_at(sample_t(i));
        let uv = frame.project(p);
        if (frame.evaluate(uv.x(), uv.y()) - p).length() > tol.linear * 10.0 {
            return None;
        }
    }

    // Signed side of a boundary segment's carrier line at curve parameter t.
    let side = |t: f64, a: Point2, b: Point2| -> f64 {
        let uv = frame.project(eval_at(t));
        (b.x() - a.x()).mul_add(uv.y() - a.y(), -((b.y() - a.y()) * (uv.x() - a.x())))
    };

    // Collect refined crossing parameters against every boundary segment
    // (outer polygon + hole polygons).
    let mut crossings: Vec<f64> = Vec::new();
    let mut scan_polygon = |ring: &[Point2]| {
        let m = ring.len();
        for j in 0..m {
            let (a, b) = (ring[j], ring[(j + 1) % m]);
            let seg_len = (b.x() - a.x()).hypot(b.y() - a.y());
            if seg_len < tol.linear {
                continue;
            }
            // A sample landing numerically ON the carrier line zeroes BOTH
            // adjacent products, so a pure sign-change test would skip the
            // crossing entirely; record such a sample as the crossing itself.
            let on_eps = seg_len * 1e-12;
            for i in 0..n_samples {
                let (t_lo, t_hi) = (sample_t(i), sample_t(i + 1));
                let (s_lo, s_hi) = (side(t_lo, a, b), side(t_hi, a, b));
                let t_star = if s_lo.abs() <= on_eps {
                    t_lo
                } else if s_hi.abs() <= on_eps {
                    t_hi
                } else if s_lo * s_hi > 0.0 {
                    continue;
                } else {
                    // Bisect the side function to the carrier-line crossing.
                    let (mut lo, mut hi, mut sl) = (t_lo, t_hi, s_lo);
                    for _ in 0..60 {
                        let mid = f64::midpoint(lo, hi);
                        let sm = side(mid, a, b);
                        if sm * sl < 0.0 {
                            hi = mid;
                        } else {
                            lo = mid;
                            sl = sm;
                        }
                    }
                    f64::midpoint(lo, hi)
                };
                let uv = frame.project(eval_at(t_star));
                // On the SEGMENT (not just its carrier line), with endpoint
                // slack — a crossing at a face corner belongs to both
                // adjacent segments.
                let w = ((uv.x() - a.x()) * (b.x() - a.x()) + (uv.y() - a.y()) * (b.y() - a.y()))
                    / (seg_len * seg_len);
                if !(-1e-6..=1.0 + 1e-6).contains(&w) {
                    continue;
                }
                if !crossings.iter().any(|&c| (c - t_star).abs() < 1e-9) {
                    crossings.push(t_star);
                }
            }
        }
    };
    scan_polygon(poly);
    for h in holes {
        scan_polygon(h);
    }

    // Crossings of the PARTNER (cone) face's angular window edges. A conic
    // through a rounded corner spans past the quarter face's seam ruling onto
    // the neighbouring wall — the out-of-window half is a section of the
    // unbounded cone only, and threading it splits a phantom lens off the
    // plane face (the dovetail tongue tip). Bisect the RAW wrapped angular
    // offset to the gap edge (NOT `u_in_gap`, whose 1e-6 rad margin would
    // land the endpoint microns off the seam and mint a fresh vertex instead
    // of snapping to the EF pave vertex the seam ruling already owns).
    if let FaceExtent::Analytic {
        surface: other_surface,
        u_gap: Some(gap),
        ..
    } = ext_other
    {
        let wrap = |d: f64| -> f64 {
            let w = d.rem_euclid(std::f64::consts::TAU);
            if w > std::f64::consts::PI {
                w - std::f64::consts::TAU
            } else {
                w
            }
        };
        let angle_to = |t: f64, g: f64| -> Option<f64> {
            other_surface
                .project_point(eval_at(t))
                .map(|(u, _)| wrap(u - g))
        };
        let ang_eps = 1e-12_f64;
        for &g in &[gap.0, gap.1] {
            for i in 0..n_samples {
                let (t_lo, t_hi) = (sample_t(i), sample_t(i + 1));
                let (Some(s_lo), Some(s_hi)) = (angle_to(t_lo, g), angle_to(t_hi, g)) else {
                    continue;
                };
                // Only local edge crossings: a sign flip π away is the wrap
                // seam of the offset function, not a window-edge crossing. A
                // sample numerically ON the window edge zeroes both adjacent
                // products, defeating the sign-change test — record it as the
                // crossing itself (its companion must still be local).
                let t_star = if s_lo.abs() <= ang_eps && s_hi.abs() <= 1.0 {
                    t_lo
                } else if s_hi.abs() <= ang_eps && s_lo.abs() <= 1.0 {
                    t_hi
                } else if s_lo * s_hi > 0.0 || s_lo.abs() > 1.0 || s_hi.abs() > 1.0 {
                    continue;
                } else {
                    let (mut lo, mut hi, mut sl) = (t_lo, t_hi, s_lo);
                    for _ in 0..60 {
                        let mid = f64::midpoint(lo, hi);
                        let Some(sm) = angle_to(mid, g) else { break };
                        if sm * sl < 0.0 {
                            hi = mid;
                        } else {
                            lo = mid;
                            sl = sm;
                        }
                    }
                    f64::midpoint(lo, hi)
                };
                if !crossings.iter().any(|&c| (c - t_star).abs() < 1e-9) {
                    crossings.push(t_star);
                }
            }
        }
    }

    // Crossings of the partner face's axial `v`-range rims. The conic is
    // clipped to the plane face's boundary above and to the cone's angular
    // window, but a flank conic can also EXIT through the patch's axial
    // extent (the rim circle at v0/v1) between those — the overshoot then
    // dangles past the rim, the splitter's pendant filter removes the whole
    // section chain, and the cone cap never splits out (the A1-corner
    // doubled-dovetail nub). Bisect v(t) to the exact rim crossing so the
    // kept piece ends ON the rim. The destructure matches any Analytic
    // extent, but this function's entry gate already restricted the partner
    // surface to a Cone, whose `v` is axial and non-periodic.
    if let FaceExtent::Analytic {
        surface: other_surface,
        v0,
        v1,
        ..
    } = ext_other
    {
        let v_of =
            |t: f64| -> Option<f64> { other_surface.project_point(eval_at(t)).map(|(_, v)| v) };
        let v_eps = 1e-12_f64;
        for &vb in &[*v0, *v1] {
            for i in 0..n_samples {
                let (t_lo, t_hi) = (sample_t(i), sample_t(i + 1));
                let (Some(w_lo), Some(w_hi)) = (v_of(t_lo), v_of(t_hi)) else {
                    continue;
                };
                let (s_lo, s_hi) = (w_lo - vb, w_hi - vb);
                let t_star = if s_lo.abs() <= v_eps {
                    t_lo
                } else if s_hi.abs() <= v_eps {
                    t_hi
                } else if s_lo * s_hi > 0.0 {
                    continue;
                } else {
                    let (mut lo, mut hi, mut sl) = (t_lo, t_hi, s_lo);
                    for _ in 0..60 {
                        let mid = f64::midpoint(lo, hi);
                        let Some(sm) = v_of(mid).map(|w| w - vb) else {
                            break;
                        };
                        if sm * sl < 0.0 {
                            hi = mid;
                        } else {
                            lo = mid;
                            sl = sm;
                        }
                    }
                    f64::midpoint(lo, hi)
                };
                if !crossings.iter().any(|&c| (c - t_star).abs() < 1e-9) {
                    crossings.push(t_star);
                }
            }
        }
    }

    // Whole curve inside (or outside) the face: no crossings — keep or drop
    // by a single interior test; deferring (None) would hand the generic
    // sample-clip a curve this path has already proven in-plane, so decide
    // here for consistency.
    let inside_face = |uv: Point2| -> bool {
        point_in_polygon_2d(uv, poly) && !holes.iter().any(|h| point_in_polygon_2d(uv, h))
    };
    let mut ts: Vec<f64> = Vec::with_capacity(crossings.len() + 2);
    ts.push(raw.t_range.0);
    crossings.compact_sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
    ts.extend(crossings);
    ts.push(raw.t_range.1);
    ts.dedup_by(|x, y| (*x - *y).abs() < 1e-9);

    let mut pieces = Vec::new();
    for w in ts.windows(2) {
        let (t0, t1) = (w[0], w[1]);
        let span_len = {
            let (p0, p1) = (eval_at(t0), eval_at(t1));
            (p1 - p0).length()
        };
        if span_len < tol.linear {
            continue;
        }
        let t_mid = f64::midpoint(t0, t1);
        let p_mid = eval_at(t_mid);
        if !inside_face(frame.project(p_mid)) || !ext_other.contains(p_mid) {
            continue;
        }
        let (p0, p1) = (eval_at(t0), eval_at(t1));
        let sub_pts: Vec<Point3> = (0..=8)
            .map(|k| eval_at(t0 + (t1 - t0) * (f64::from(k) / 8.0)))
            .collect();
        // With curved boundary edges present, a kept piece must stay strictly
        // inside the sampled polygon along its whole span: exact crossings
        // were only computed against straight segments, so a piece straying
        // out mid-span would have needed a crossing against a curved edge —
        // where the sampled chord is not the real boundary. Decline the whole
        // call (the pre-relaxation behavior) rather than emit it.
        if has_curved_boundary
            && sub_pts[1..8]
                .iter()
                .any(|p| !inside_face(frame.project(*p)))
        {
            return None;
        }
        let bbox = Aabb3::try_from_points(sub_pts)?;
        // Trim the stored NURBS geometry to the kept span. Downstream
        // consumers normalize over `domain_with_endpoints`, which for a NURBS
        // is the FULL knot domain regardless of endpoints — an untrimmed
        // piece would pcurve-fit, UV-project, and tessellate the WHOLE
        // marched conic (garbage UV endpoints on the cone face, a corrupt
        // refit pcurve on the plane face). `curve_split` preserves the
        // parameterization, so `t_range` stays `(t0, t1)` and the trimmed
        // curve's knot domain IS that span. A failed split (numerical, near a
        // knot) must NOT fall back to the untrimmed curve — that is exactly
        // the corrupt state described above — so defer the WHOLE curve to the
        // generic sample-clip instead.
        let piece_curve = match &raw.curve {
            EdgeCurve::NurbsCurve(n) => EdgeCurve::NurbsCurve(trim_nurbs_to_span(n, t0, t1)?),
            other => other.clone(),
        };
        pieces.push(RawCurve {
            curve: piece_curve,
            bbox: bbox.expanded(tol.linear),
            t_range: (t0, t1),
            p_start: p0,
            p_end: p1,
        });
    }
    Some(pieces)
}

/// Extract the `[t0, t1]` sub-curve of a NURBS curve, preserving the original
/// parameterization (the result's knot domain is exactly `[t0, t1]`).
fn trim_nurbs_to_span(
    n: &remus_math::nurbs::curve::NurbsCurve,
    t0: f64,
    t1: f64,
) -> Option<remus_math::nurbs::curve::NurbsCurve> {
    use remus_math::nurbs::knot_ops::curve_split;
    use remus_math::traits::ParametricCurve;
    let (d0, d1) = ParametricCurve::domain(n);
    let eps = (d1 - d0).abs() * 1e-9;
    let mut cur = n.clone();
    if t1 < d1 - eps {
        cur = curve_split(&cur, t1).ok()?.0;
    }
    if t0 > d0 + eps {
        cur = curve_split(&cur, t0).ok()?.1;
    }
    Some(cur)
}

/// Longest contiguous run of `true` in `inb` (samples `0..=N`). For a closed
/// curve (sample `N` == sample `0`) the run may wrap across the seam, so the
/// search walks the circular sequence and the returned `b1` may exceed `N`
/// (the caller maps it back through the curve's periodic parameterization). A
/// run covering every distinct sample returns the whole span `(0, N)`.
/// Every maximal contiguous in-both run of a sampled curve, in the same
/// index convention as [`longest_inboth_run`] (for a closed curve a run may
/// wrap: its end index exceeds the sample count and maps back periodically).
fn all_inboth_runs(inb: &[bool], closed: bool) -> Vec<(usize, usize)> {
    let n = inb.len();
    if n == 0 {
        return Vec::new();
    }
    if !closed || n < 2 {
        let mut runs = Vec::new();
        let mut start: Option<usize> = None;
        for (i, &v) in inb.iter().enumerate() {
            match (v, start) {
                (true, None) => start = Some(i),
                (false, Some(s)) => {
                    runs.push((s, i - 1));
                    start = None;
                }
                _ => {}
            }
        }
        if let Some(s) = start {
            runs.push((s, n - 1));
        }
        return runs;
    }
    // Closed: distinct samples are 0..m (sample m duplicates sample 0). Scan
    // two periods so a seam-wrapping run appears once, starting at its true
    // beginning; runs beginning in the second period are duplicates, and a
    // run beginning at index 0 while `inb[m-1]` is true is the TAIL of the
    // wrapping run — emitting it too would duplicate that window.
    let m = n - 1;
    if inb[..m].iter().all(|&v| v) {
        return vec![(0, m)];
    }
    let wraps = inb[0] && inb[m - 1];
    let mut runs = Vec::new();
    let mut start: Option<usize> = None;
    for k in 0..2 * m {
        if inb[k % m] {
            start.get_or_insert(k);
        } else if let Some(s) = start.take()
            && s < m
            && !(s == 0 && wraps)
        {
            runs.push((s, k - 1));
        }
    }
    if let Some(s) = start
        && s < m
        && !(s == 0 && wraps)
    {
        runs.push((s, 2 * m - 1));
    }
    runs
}

fn longest_inboth_run(inb: &[bool], closed: bool) -> (usize, usize) {
    let n = inb.len();
    if !closed || n < 2 {
        let (mut b0, mut b1) = (0usize, 0usize);
        let mut start: Option<usize> = None;
        for (i, &v) in inb.iter().enumerate() {
            if v {
                let s = *start.get_or_insert(i);
                if i - s > b1 - b0 {
                    b0 = s;
                    b1 = i;
                }
            } else {
                start = None;
            }
        }
        return (b0, b1);
    }
    // Closed: distinct samples are 0..m (sample m duplicates sample 0).
    let m = n - 1;
    let (mut b0, mut b1) = (0usize, 0usize);
    let mut start: Option<usize> = None;
    for k in 0..2 * m {
        if inb[k % m] {
            let s = *start.get_or_insert(k);
            if k - s >= m {
                return (0, m); // whole curve in-both
            }
            if k - s > b1 - b0 {
                b0 = s;
                b1 = k;
            }
        } else {
            start = None;
        }
    }
    (b0, b1)
}

/// Compute AABB for a face by sampling its boundary edges.
fn compute_face_bbox(topo: &Topology, face_id: FaceId, tol: Tolerance) -> Result<Aabb3, AlgoError> {
    crate::perf::bump_face_bbox_build();
    let edges = remus_topology::explorer::face_edges(topo, face_id)?;
    // Nine samples per edge; conic axis extrema (at most six) grow it rarely.
    let mut points = Vec::with_capacity(edges.len() * 9);

    for eid in edges {
        let edge = topo.edge(eid)?;
        let start_pos = topo.vertex(edge.start())?.point();
        let end_pos = topo.vertex(edge.end())?.point();
        let (t0, t1) =
            super::helpers::authoritative_edge_domain(edge, eid, "face bounding-box sampling")?;

        let n: usize = 8;
        for i in 0..=n {
            let t = t0 + (t1 - t0) * (i as f64 / n as f64);
            let pt = edge.curve().evaluate_with_endpoints(t, start_pos, end_pos);
            points.push(pt);
        }
        // Samples alone under-bound a circle or ellipse: the box of an
        // 8-interval full circle is an inscribed octagon's, up to
        // r·(1 − cos π/8) ≈ 7.6 % of the radius short on an axis, and by how
        // much depends on where the seam puts the samples (B52).
        points.extend(conic_arc_axis_extrema(edge.curve(), t0, t1));
    }

    // A sphere or torus face bulges beyond its boundary edges (a hemisphere's
    // only boundary is its equatorial circle; a full torus's are two degenerate
    // seam points), so the boundary-sampled bbox underestimates the true extent
    // and the broad-phase would wrongly reject genuinely intersecting pairs.
    // Recover the missing extent from the surface, kept as tight as possible so
    // the box stays a sound superset without admitting unrelated geometry.
    let surface_bbox = match topo.face(face_id)?.surface() {
        // Bound to the hemisphere the face occupies (pole side from the boundary
        // winding) — the full-sphere box would let one hemisphere admit the
        // other's sections. Ambiguous winding falls back to the full sphere.
        FaceSurface::Sphere(s) => Some(match sphere_region_axis(topo, face_id, s.center(), tol)? {
            Some(axis) => s.aabb_region(axis),
            None => s.aabb(),
        }),
        // A full, untrimmed torus takes the surface box — its boundary is the
        // degenerate fundamental-polygon seam, which collapses to a point.
        FaceSurface::Torus(t) if face_boundary_all_degenerate(topo, face_id, tol)? => {
            Some(t.aabb())
        }
        // A trimmed torus patch is NOT bounded by its edges: a tube swept
        // round an arc is bounded by its end circles and one equator seam,
        // and bulges a whole tube diameter past them (#1242). Add the interior
        // points where a coordinate is extreme and the face holds them, rather
        // than the whole torus, which would admit omitted angular bands.
        FaceSurface::Torus(t) => torus_extent::torus_face_interior_extent(topo, face_id, t, tol),
        // A NURBS face spanning its whole carrier bulges past its boundary
        // as a sphere does: a tube half swept round a helix is bounded by
        // rails on its middle radius while the tube reaches a wire radius
        // further in and out, so the boundary box missed every plane cutting
        // the outer half of the wire and the pair was never intersected.
        FaceSurface::Nurbs(_) => match Aabb3::try_from_points(points.iter().copied()) {
            Some(boundary) => whole_carrier_nurbs_hull(topo, face_id, tol, &boundary)?,
            None => None,
        },
        // B24: exhaustive over `FaceSurface` — spheres, tori and
        // whole-carrier NURBS widen the AABB above; planes, cylinders,
        // cones and trimmed NURBS are bounded by their boundary samples
        // alone.
        FaceSurface::Plane { .. } | FaceSurface::Cylinder(_) | FaceSurface::Cone(_) => None,
    };

    Ok(match (points.is_empty(), surface_bbox) {
        (false, Some(sb)) => Aabb3::from_points(points).union(sb),
        (false, None) => Aabb3::from_points(points),
        (true, Some(sb)) => sb,
        // Degenerate face with no edges and no surface box -- zero-volume box.
        (true, None) => Aabb3 {
            min: Point3::new(0.0, 0.0, 0.0),
            max: Point3::new(0.0, 0.0, 0.0),
        },
    })
}

/// The control-net box of a NURBS face that reaches all four corners of its
/// carrier and bulges out of its `boundary` box, `None` for any other face.
///
/// The net box holds the whole surface (positive weights keep it in the
/// net's convex hull), so it is a sound bound for any face of the carrier;
/// reaching every corner is what makes it a tight one rather than the box of
/// a much larger surface a small trimmed face was cut from. The bulge test
/// samples the carrier a few times per knot span (at most 33 nodes an axis)
/// and keeps every face whose samples stay inside its boundary box — most
/// faces — on exactly the box it had.
fn whole_carrier_nurbs_hull(
    topo: &Topology,
    face_id: FaceId,
    tol: Tolerance,
    boundary: &Aabb3,
) -> Result<Option<Aabb3>, AlgoError> {
    const MAX_BULGE_NODES: usize = 33;
    let face = topo.face(face_id)?;
    let FaceSurface::Nurbs(nurbs) = face.surface() else {
        return Ok(None);
    };
    let (u0, u1) = nurbs.domain_u();
    let (v0, v1) = nurbs.domain_v();
    let corners = [(u0, v0), (u1, v0), (u0, v1), (u1, v1)].map(|(u, v)| nurbs.evaluate(u, v));
    let mut reached = [false; 4];
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oe in topo.wire(wire)?.edges() {
            let edge = topo.edge(oe.edge())?;
            for vertex in [edge.start(), edge.end()] {
                let vertex = topo.vertex(vertex)?;
                let reach = vertex.tolerance().max(tol.linear);
                for (corner, hit) in corners.iter().zip(reached.iter_mut()) {
                    *hit |= (vertex.point() - *corner).length() <= reach;
                }
            }
        }
    }
    if !reached.iter().all(|&hit| hit) {
        return Ok(None);
    }
    // A right ruled wall's sections are certified against its whole carrier
    // (see `super::ruled_crossings`): its pairs must not be rejected on a
    // box that samples may leave short of a profile's bulge.
    #[cfg(not(target_arch = "wasm32"))]
    if super::ruled_crossings::whole_right_wall(topo, face_id, tol.linear).is_some() {
        return Ok(super::helpers::finite_aabb(
            nurbs.control_points().iter().flatten().copied(),
        ));
    }
    let (n_u, n_v) = nurbs_isect::span_adaptive_samples(nurbs, 9);
    let (n_u, n_v) = (n_u.min(MAX_BULGE_NODES), n_v.min(MAX_BULGE_NODES));
    let reach = boundary.expanded(tol.linear);
    let bulges = (0..n_u).any(|i| {
        #[allow(clippy::cast_precision_loss)]
        let u = (u1 - u0).mul_add(i as f64 / (n_u - 1) as f64, u0);
        (0..n_v).any(|j| {
            #[allow(clippy::cast_precision_loss)]
            let v = (v1 - v0).mul_add(j as f64 / (n_v - 1) as f64, v0);
            !reach.contains_point(nurbs.evaluate(u, v))
        })
    });
    if !bulges {
        return Ok(None);
    }
    Ok(super::helpers::finite_aabb(
        nurbs.control_points().iter().flatten().copied(),
    ))
}

/// The points of a circle or ellipse arc that are extreme along each world
/// axis, restricted to the arc's parameter window `[t0, t1]`.
///
/// Along axis `k` the conic reads `c_k + a·u_k·cos t + b·v_k·sin t`, extreme
/// at `t* = atan2(b·v_k, a·u_k)` and `t* + π`. Each extremum whose periodic
/// copy lands inside the window is returned; together with the arc's endpoints
/// these bound the arc exactly (to rounding), wherever its seam sits. Other
/// carriers return nothing: lines are bounded by their endpoints, and the
/// remaining curves keep their existing sampled bound.
fn conic_arc_axis_extrema(curve: &EdgeCurve, t0: f64, t1: f64) -> Vec<Point3> {
    let (u_axis, v_axis, a, b) = match curve {
        EdgeCurve::Circle(c) => (c.u_axis(), c.v_axis(), c.radius(), c.radius()),
        EdgeCurve::Ellipse(e) => (e.u_axis(), e.v_axis(), e.semi_major(), e.semi_minor()),
        // B24: exhaustive over `EdgeCurve` — only the trigonometric conics
        // have closed-form axis extrema here.
        EdgeCurve::Line
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => return Vec::new(),
    };
    let (lo, hi) = if t0 <= t1 { (t0, t1) } else { (t1, t0) };
    if !(lo.is_finite() && hi.is_finite()) {
        return Vec::new();
    }
    let tau = std::f64::consts::TAU;
    let mut out = Vec::new();
    for (uk, vk) in [
        (u_axis.x(), v_axis.x()),
        (u_axis.y(), v_axis.y()),
        (u_axis.z(), v_axis.z()),
    ] {
        // Every point pushed lies on the arc, so the bound never widens past
        // it — even for an axis normal to the conic plane (`atan2(0, 0)`).
        let t_star = (b * vk).atan2(a * uk);
        for cand in [t_star, t_star + std::f64::consts::PI] {
            // First periodic copy of `cand` at or after `lo`.
            let t = ((lo - cand) / tau).ceil().mul_add(tau, cand);
            if t <= hi {
                // Circles and ellipses ignore the endpoint arguments.
                let unused = Point3::new(0.0, 0.0, 0.0);
                out.push(curve.evaluate_with_endpoints(t, unused, unused));
            }
        }
    }
    out
}

thread_local! {
    /// The loop windings of the shells whose phase-FF pass is open on this
    /// thread, by sphere face, innermost pass last (see
    /// [`SphereWindingScope`]).
    static SPHERE_WINDINGS: std::cell::RefCell<Vec<DetHashMap<FaceId, ShellWinding>>> =
        const { std::cell::RefCell::new(Vec::new()) };
}

/// How the shells of one phase-FF pass wind their faces' loops, read by
/// [`sphere_region_axis`] and the split-circle writer for their sphere
/// faces while the scope is open: a sphere face's hemisphere is the side
/// its shell winds its stored loops, which one loop cannot tell. Each shell
/// is read alone (see [`crate::classifier::sphere_face_windings`]).
struct SphereWindingScope;

impl SphereWindingScope {
    fn enter(windings: DetHashMap<FaceId, ShellWinding>) -> Self {
        SPHERE_WINDINGS.with(|stack| stack.borrow_mut().push(windings));
        Self
    }
}

impl Drop for SphereWindingScope {
    fn drop(&mut self) {
        SPHERE_WINDINGS.with(|stack| {
            stack.borrow_mut().pop();
        });
    }
}

/// How `face_id`'s shell winds its stored loops, in the innermost open
/// [`SphereWindingScope`]; `None` outside a scope or for a face the scope
/// did not read.
fn scoped_sphere_winding(face_id: FaceId) -> Option<ShellWinding> {
    SPHERE_WINDINGS.with(|stack| stack.borrow().last().and_then(|w| w.get(&face_id).copied()))
}

/// The side of its stored loops `face_id` lies on, read from its shell's
/// winding in the open [`SphereWindingScope`] (see [`ShellWinding::left`]):
/// a face the scope did not read is read on the left, as an unmeasured
/// shell is, and a face of an inconsistently wound shell on neither side.
fn sphere_face_left(face_id: FaceId) -> Option<bool> {
    scoped_sphere_winding(face_id).map_or(Some(true), ShellWinding::left)
}

/// Pole-side axis of a spherical face, from its boundary winding: the summed
/// `(midpoint − center) × chord` over the outer wire points from the sphere
/// center into the face's hemisphere when its solid winds its faces on the
/// left of their stored loops, reversed or not (a reversed face keeps its
/// stored loops, and the side they wind is read against the stored outward
/// sphere normal, as the classifiers read it since remus#2305), and away
/// from it when the solid winds them on the right. The winding is the one
/// the open [`SphereWindingScope`] read for the face's shell; a shell
/// without one (a ball or a hollow ball's cavity has no planar face to
/// measure it) is read on the left, the side every boolean result and
/// primitive keeps, and an inconsistently wound shell gives no axis.
/// Negating the axis for every reversed face picked the opposite hemisphere
/// for a ball cut out of a block or out of a larger ball (a dimple, a
/// cavity), so a plane through it was never sectioned against it. Returns
/// `None` when the wire is degenerate or near-planar through the center, so
/// the side is ambiguous. Shared by the
/// broad-phase AABB and the section in-both filter so the two stay
/// consistent.
fn sphere_region_axis(
    topo: &Topology,
    face_id: FaceId,
    center: Point3,
    tol: Tolerance,
) -> Result<Option<Vec3>, AlgoError> {
    let face = topo.face(face_id)?;
    let wire = topo.wire(face.outer_wire())?;
    // Sample the outer wire into an oriented closed polyline. Endpoint-only
    // sampling fails for a boundary built from a single closed `Circle` edge
    // (start == end, so every chord is zero); sampling along each edge recovers
    // the loop shape so the winding below still yields the pole-side axis.
    let mut pts: Vec<Point3> = Vec::new();
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge())?;
        let sv = topo.vertex(edge.start())?;
        let ev = topo.vertex(edge.end())?;
        let (sp, ep) = (sv.point(), ev.point());
        let (t0, t1) = super::helpers::authoritative_edge_domain(
            edge,
            oe.edge(),
            "sphere-region winding sampling",
        )?;
        // Sample in the edge's natural direction (omit the endpoint — it is the
        // next edge's start), then flip for a reversed orientation.
        let n = 8;
        let mut edge_pts: Vec<Point3> = (0..n)
            .map(|i| {
                let t = t0 + (t1 - t0) * (f64::from(i) / f64::from(n));
                edge.curve().evaluate_with_endpoints(t, sp, ep)
            })
            .collect();
        if !oe.is_forward() {
            edge_pts.reverse();
        }
        pts.append(&mut edge_pts);
    }
    if pts.len() < 3 {
        return Ok(None);
    }
    // Summed (midpoint − center) × chord around the closed loop ≈ 2·(area
    // vector): its direction is the face's outward pole axis. The cross
    // products have units of length^2, so the degeneracy threshold is derived
    // from the input magnitudes: `scale` sums each term's bound
    // (|mid − center| · |chord|); a near-planar-through-center loop
    // (ambiguous side) leaves `axis` small relative to it.
    let mut axis = Vec3::new(0.0, 0.0, 0.0);
    let mut scale = 0.0;
    let count = pts.len();
    for i in 0..count {
        let a = pts[i];
        let b = pts[(i + 1) % count];
        let mid = a + (b - a) * 0.5;
        let radial = mid - center;
        let chord = b - a;
        scale += radial.length() * chord.length();
        axis += radial.cross(chord);
    }
    let len = axis.length();
    if scale < tol.linear * tol.linear || len < scale * tol.linear {
        return Ok(None);
    }
    let Some(left) = sphere_face_left(face_id) else {
        return Ok(None);
    };
    Ok(Some(axis * (if left { 1.0 } else { -1.0 } / len)))
}

/// True when every edge of the face has zero spatial extent (a degenerate seam
/// point) — the signature of a full, untrimmed torus, whose boundary is the
/// doubly-periodic fundamental-polygon seam built from `Line(v0, v0)` edges.
///
/// Extent (not just endpoint coincidence) is the test: a closed `Circle` or
/// closed NURBS edge also has `start == end`, yet it spans a real loop and
/// bounds a *trimmed* patch — those must return `false` so the patch is not
/// over-widened to the whole torus. Each edge is sampled along its curve and
/// must stay within `tol` of its start point.
fn face_boundary_all_degenerate(
    topo: &Topology,
    face_id: FaceId,
    tol: Tolerance,
) -> Result<bool, AlgoError> {
    let edges = remus_topology::explorer::face_edges(topo, face_id)?;
    if edges.is_empty() {
        return Ok(false);
    }
    for eid in edges {
        let edge = topo.edge(eid)?;
        let sp = topo.vertex(edge.start())?.point();
        let ep = topo.vertex(edge.end())?.point();
        let (t0, t1) = super::helpers::authoritative_edge_domain(
            edge,
            eid,
            "degenerate face-boundary sampling",
        )?;
        for frac in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let t = t0 + (t1 - t0) * frac;
            let p = edge.curve().evaluate_with_endpoints(t, sp, ep);
            if (p - sp).length() > tol.linear {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Compute AABBs for a list of faces.
/// [`compute_face_bboxes`] for faces that only meet `partners`: a face whose
/// conservative box, expanded by the rejection's tolerance, intersects no
/// expanded partner box gets that conservative box instead of its sampled
/// one.
///
/// The sampled box lies inside the conservative one (every sample and conic
/// extremum is a point of a boundary curve, and [`conservative_curve_aabb`]
/// holds the whole curve; a coordinate slack covers evaluation rounding), so
/// the pair loop's rejection test refuses every pair such a face forms,
/// either box. Those pairs never read the box again. Spheres and tori, whose
/// box also takes surface extent, always take the sampled box, as does any
/// face with a curve that has no conservative box. The lookups match the
/// sampled box's, and edge domains were validated before this phase, so the
/// same errors surface.
///
/// [`conservative_curve_aabb`]: super::helpers::conservative_curve_aabb
fn compute_face_bboxes_against(
    topo: &Topology,
    faces: &[FaceId],
    partners: &[Aabb3],
    tol: Tolerance,
) -> Result<Vec<Aabb3>, AlgoError> {
    let reach: Vec<Aabb3> = partners.iter().map(|b| b.expanded(tol.linear)).collect();
    let mut bboxes = Vec::with_capacity(faces.len());
    for &fid in faces {
        let conservative = match topo.face(fid)?.surface() {
            FaceSurface::Sphere(_) | FaceSurface::Torus(_) => None,
            // The boundary curves alone do not hold a whole-carrier NURBS
            // face (see `whole_carrier_nurbs_hull`); add its net.
            FaceSurface::Nurbs(_) => match conservative_face_bbox(topo, fid)? {
                Some(boundary) => match whole_carrier_nurbs_hull(topo, fid, tol, &boundary)? {
                    Some(hull) => {
                        Some(boundary.union(hull.expanded(super::helpers::coordinate_slack(hull))))
                    }
                    None => Some(boundary),
                },
                None => None,
            },
            FaceSurface::Plane { .. } | FaceSurface::Cylinder(_) | FaceSurface::Cone(_) => {
                conservative_face_bbox(topo, fid)?
            }
        };
        match conservative {
            Some(bbox)
                if !reach
                    .iter()
                    .any(|partner| bbox.expanded(tol.linear).intersects(*partner)) =>
            {
                bboxes.push(bbox);
            }
            Some(_) | None => bboxes.push(compute_face_bbox(topo, fid, tol)?),
        }
    }
    Ok(bboxes)
}

/// The union of a face's boundary curves' conservative boxes, grown by a
/// coordinate slack, or `None` when a curve has none.
fn conservative_face_bbox(topo: &Topology, face_id: FaceId) -> Result<Option<Aabb3>, AlgoError> {
    let mut bbox: Option<Aabb3> = None;
    for eid in remus_topology::explorer::face_edges(topo, face_id)? {
        let edge = topo.edge(eid)?;
        let start = topo.vertex(edge.start())?.point();
        let end = topo.vertex(edge.end())?.point();
        let Some(curve_box) = super::helpers::conservative_curve_aabb(edge.curve(), start, end)
        else {
            return Ok(None);
        };
        bbox = Some(bbox.map_or(curve_box, |b| b.union(curve_box)));
    }
    Ok(bbox.map(|b| b.expanded(super::helpers::coordinate_slack(b))))
}

fn compute_face_bboxes(
    topo: &Topology,
    faces: &[FaceId],
    tol: Tolerance,
) -> Result<Vec<Aabb3>, AlgoError> {
    let mut bboxes = Vec::with_capacity(faces.len());
    for &fid in faces {
        bboxes.push(compute_face_bbox(topo, fid, tol)?);
    }
    Ok(bboxes)
}

/// Whether an open section on a torus × frustum/cylinder-wall pair leaves
/// and re-enters the wall through the SAME rim: both ends sit on one bound of
/// the wall's axial band. Such a section and the rim span between its ends
/// share both endpoints, a co-endpoint lens the endpoint-keyed edge merge
/// cannot tell apart, so the caller gives the section an interior vertex.
/// A section running rim-to-rim across the band has distinct ends on
/// distinct rims and is left whole.
fn section_notches_one_rim(
    surf_a: &FaceSurface,
    surf_b: &FaceSurface,
    v_range_a: Option<(f64, f64)>,
    v_range_b: Option<(f64, f64)>,
    raw: &RawCurve,
    tol: Tolerance,
) -> bool {
    let (wall, v_range) = match (surf_a, surf_b) {
        (FaceSurface::Cone(_) | FaceSurface::Cylinder(_), FaceSurface::Torus(_)) => {
            (surf_a, v_range_a)
        }
        (FaceSurface::Torus(_), FaceSurface::Cone(_) | FaceSurface::Cylinder(_)) => {
            (surf_b, v_range_b)
        }
        // B24: exhaustive over the `FaceSurface` pair — only a torus against
        // a frustum/cylinder wall notches a rim here.
        (FaceSurface::Plane { .. } | FaceSurface::Nurbs(_) | FaceSurface::Sphere(_), _)
        | (
            FaceSurface::Cone(_) | FaceSurface::Cylinder(_),
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_),
        )
        | (
            FaceSurface::Torus(_),
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_),
        ) => return false,
    };
    let Some((v0, v1)) = v_range else {
        return false;
    };
    let (Some((_, vs)), Some((_, ve))) = (
        wall.project_point(raw.p_start),
        wall.project_point(raw.p_end),
    ) else {
        return false;
    };
    // The marcher bisects its band exit onto the rim to roundoff; the
    // weld-scale band only absorbs projection noise.
    let band = tol.linear * 100.0;
    [v0, v1]
        .into_iter()
        .any(|bound| (vs - bound).abs() <= band && (ve - bound).abs() <= band)
}

/// A rectangular ring-torus patch can end at a cylinder's axial end plane.
/// If the patches lie on opposite sides and their section circles differ,
/// their common set has at most two points, never a face-splitting curve.
fn torus_cylinder_faces_have_only_point_contact(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    tol: Tolerance,
) -> Result<bool, AlgoError> {
    let (tf, cf, torus, cylinder) = match (topo.face(fa)?.surface(), topo.face(fb)?.surface()) {
        (FaceSurface::Torus(t), FaceSurface::Cylinder(c)) => (fa, fb, t, c),
        (FaceSurface::Cylinder(c), FaceSurface::Torus(t)) => (fb, fa, t, c),
        // B24: exhaustive over the `FaceSurface` pair — only a
        // torus×cylinder pair admits the point-contact test;
        // every other pair keeps its sections.
        (
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_),
            _,
        )
        | (
            FaceSurface::Cylinder(_),
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_),
        )
        | (
            FaceSurface::Torus(_),
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_),
        ) => return Ok(false),
    };
    let Some(((u0, span), _)) = crate::classifier::rectangular_torus_domain(topo, tf, tol) else {
        return Ok(false);
    };
    let face = topo.face(cf)?;
    if !face.inner_wires().is_empty() {
        return Ok(false);
    }
    // Axial bounds are exact for lines and circle sections perpendicular to
    // the cylinder axis. Other boundary carriers retain the marching path.
    for oe in topo.wire(face.outer_wire())?.edges() {
        match topo.edge(oe.edge())?.curve() {
            EdgeCurve::Line => {}
            EdgeCurve::Circle(c)
                if c.normal().cross(cylinder.axis()).length() * c.radius() <= tol.linear => {}
            // B24: exhaustive over `EdgeCurve` — non-perpendicular
            // circles, ellipses, NURBS, and open conics retain the
            // marching path.
            EdgeCurve::Circle(_)
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Ok(false),
        }
    }
    let Some(range) = face_v_range(topo, cf, face.surface(), tol)? else {
        return Ok(false);
    };
    Ok(torus_cylinder_opposed_end_planes(
        torus,
        (u0, span),
        cylinder,
        range,
        tol,
    ))
}

/// A cylinder whose axis is tangent to a torus's core circle (a straight
/// pipe leg running into a bend) and a torus face that lie on opposite sides
/// of the meridian plane through the tangent point meet only in that plane:
/// on the meridian circle there and the cylinder face's rim, the same circle
/// when the radii agree (the leg meets the bend tangentially along it) and no
/// point otherwise. That circle is already an edge of both faces, so the
/// pair has no section to add; marched, the tangency along the whole circle
/// stalls the marcher and fails the boolean.
///
/// The torus face's side is read from its certified `u` window
/// (`torus_extent::torus_u_gap`: a disc's outer hull or a band between two
/// meridian loops), the cylinder face's from its axial range, exact only when
/// its boundary holds nothing but lines and circles square to its axis.
fn torus_cylinder_faces_meet_on_their_meridian_plane(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    tol: Tolerance,
) -> Result<bool, AlgoError> {
    use std::f64::consts::{PI, TAU};
    let (tf, cf, torus, cylinder) = match (topo.face(fa)?.surface(), topo.face(fb)?.surface()) {
        (FaceSurface::Torus(t), FaceSurface::Cylinder(c)) => (fa, fb, t, c),
        (FaceSurface::Cylinder(c), FaceSurface::Torus(t)) => (fb, fa, t, c),
        // B24: exhaustive over the `FaceSurface` pair — only a
        // torus×cylinder pair has a meridian plane to share.
        (
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_),
            _,
        )
        | (
            FaceSurface::Cylinder(_),
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_),
        )
        | (
            FaceSurface::Torus(_),
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_),
        ) => return Ok(false),
    };
    let (major, minor) = (torus.major_radius(), torus.minor_radius());
    let axis = cylinder.axis();
    if major <= minor || axis.dot(torus.z_axis()).abs() * (major + minor) > tol.linear {
        return Ok(false);
    }
    // The axis's closest point to the torus centre must lie on the core
    // circle: there the axis is the circle's tangent.
    let centre = torus.center();
    let station = (centre - cylinder.origin()).dot(axis);
    let touch = cylinder.origin() + axis * station;
    let radial = touch - centre;
    if radial.dot(torus.z_axis()).abs() > tol.linear || (radial.length() - major).abs() > tol.linear
    {
        return Ok(false);
    }
    let u_touch = radial.dot(torus.y_axis()).atan2(radial.dot(torus.x_axis()));
    // The torus's +u direction at the touch point, against the axis.
    let tangent = torus.y_axis() * u_touch.cos() - torus.x_axis() * u_touch.sin();
    let sigma = tangent.dot(axis).signum();

    // The cylinder face's axial range, exact from its boundary.
    let face = topo.face(cf)?;
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oe in topo.wire(wire)?.edges() {
            match topo.edge(oe.edge())?.curve() {
                EdgeCurve::Line => {}
                EdgeCurve::Circle(c)
                    if c.normal().cross(axis).length() * c.radius() <= tol.linear => {}
                // B24: exhaustive over `EdgeCurve` — any other boundary
                // leaves the axial range unproven.
                EdgeCurve::Circle(_)
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => return Ok(false),
            }
        }
    }
    let Some((v0, v1)) = face_v_range(topo, cf, face.surface(), tol)? else {
        return Ok(false);
    };
    // +1 when the cylinder face lies on the axis's far side of the plane.
    let cylinder_side = if v0 >= station - tol.linear {
        1.0
    } else if v1 <= station + tol.linear {
        -1.0
    } else {
        return Ok(false);
    };

    // The torus face's certified `u` window, which must lie on the other
    // side: `σ sin(u − u_touch)` of the opposite sign throughout.
    let Some((gap_lo, gap_hi)) = torus_extent::torus_u_gap(topo, tf, torus)? else {
        return Ok(false);
    };
    let (lo, hi) = (gap_hi - TAU, gap_lo);
    let start = if -cylinder_side * sigma > 0.0 {
        u_touch
    } else {
        u_touch - PI
    };
    // A window end `δ` past the plane moves a point of the face at most
    // `(R + r) δ` off it, the farthest radius from the axis; the inner
    // equator's `R − r` would let a near-horn torus's window swing radians
    // past the plane (#2514 review).
    let slack = tol.linear / (major + minor);
    let shift = TAU * ((start - slack - lo) / TAU).ceil();
    Ok(hi + shift <= start + PI + slack)
}

fn torus_cylinder_opposed_end_planes(
    torus: &remus_math::surfaces::ToroidalSurface,
    u: (f64, f64),
    cylinder: &remus_math::surfaces::CylindricalSurface,
    v: (f64, f64),
    tol: Tolerance,
) -> bool {
    let axis = cylinder.axis();
    if torus.major_radius() <= torus.minor_radius()
        || u.1 <= tol.angular
        || u.1 >= std::f64::consts::PI - tol.angular
        || axis.dot(torus.z_axis()).abs() * torus.minor_radius() > tol.linear
    {
        return false;
    }
    let radial = |angle: f64| torus.x_axis() * angle.cos() + torus.y_axis() * angle.sin();
    let offset = (cylinder.origin() - torus.center()).dot(axis);
    for end in [u.0, u.0 + u.1] {
        let r = radial(end);
        if r.dot(axis).abs() * (torus.major_radius() + torus.minor_radius()) > tol.linear {
            continue;
        }
        let side = radial(u.0 + 0.5 * u.1).dot(axis);
        // The radial factor R+r*cos(v) is positive for a ring torus, so
        // the whole minor-angle band is on this same side of the end plane.
        let station = if side > tol.angular
            && (offset + v.1).abs() <= tol.linear
            && offset + v.0 < -tol.linear
        {
            v.1
        } else if side < -tol.angular
            && (offset + v.0).abs() <= tol.linear
            && offset + v.1 > tol.linear
        {
            v.0
        } else {
            continue;
        };
        let torus_center = torus.center() + r * torus.major_radius();
        let cylinder_center = cylinder.origin() + axis * station;
        // Coincident section circles can share a real arc and must keep the
        // existing intersection and boundary-section recovery paths.
        if (torus_center - cylinder_center).length() > tol.linear
            || (torus.minor_radius() - cylinder.radius()).abs() > tol.linear
        {
            return true;
        }
    }
    false
}

/// What a face's `v` band proves about the face.
///
/// A torus band's width cannot carry this: a proved whole tube, a certified
/// partial band straddling the projection's `0 = 2π` wrap, and an
/// uncertified face all march over `(0, 2π)`. Only a proof may skip `v`
/// tests or land marched exits on a partner wall's rim.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum BandProof {
    /// The face's `v` lies in the band (every non-torus band, and a certified
    /// torus disc's lifted hull, which may straddle the wrap).
    Bounded,
    /// Torus only: the face provably meets every minor angle.
    WholeTube,
    /// A [`Self::Bounded`] band that is the whole band between two rims,
    /// each a whole turn: a torus band (see
    /// `torus_extent::TorusBandKind::Rims`), or a cylinder or cone band
    /// bounded only by its two end parallels and a seam (see
    /// [`revolved_rims::full_turn_rims`]). Membership reads it as
    /// [`Self::Bounded`]; only the marcher's band exits read the difference.
    Rims,
    /// Torus only: nothing about the face's `v` extent is certified. Its
    /// band is the whole tube as a bound, never as a proof of coverage, and
    /// it certifies no point as strictly inside either.
    Uncertain,
}

/// A face's `v` band as phase FF reads it, with its provenance.
#[derive(Clone, Copy, Debug, PartialEq)]
struct FaceBand {
    /// The band in `project_point`'s range the marcher bounds traces by:
    /// what [`face_v_range`] returns.
    range: Option<(f64, f64)>,
    /// The band a [`FaceExtent::Analytic`] tests membership against. For a
    /// torus it is read periodically (see [`torus_v_in_band`]) and is the
    /// certified lifted hull as lifted, so a band straddling the wrap keeps
    /// its true extent; otherwise it is `range`.
    extent: Option<(f64, f64)>,
    proof: BandProof,
}

impl FaceBand {
    /// No band (a plane, a sphere, or a face whose band is unrecoverable).
    #[cfg(test)]
    const NONE: Self = Self {
        range: None,
        extent: None,
        proof: BandProof::Bounded,
    };

    /// A band known only as a range: a bound, never a proof of coverage.
    const fn bounded(range: Option<(f64, f64)>) -> Self {
        Self {
            range,
            extent: range,
            proof: BandProof::Bounded,
        }
    }

    /// The marcher's hint: whole-tube coverage only from a proof.
    const fn march_hint(&self) -> analytic_intersection::VRangeHint {
        analytic_intersection::VRangeHint::new(
            self.range,
            match self.proof {
                BandProof::WholeTube => analytic_intersection::BandCoverage::WholeTube,
                BandProof::Rims => analytic_intersection::BandCoverage::Rims,
                BandProof::Bounded | BandProof::Uncertain => {
                    analytic_intersection::BandCoverage::Bounded
                }
            },
        )
    }
}

/// Compute the v-parameter range of a face by projecting boundary vertices.
/// Returns `None` for planes (which have no UV parameterization) or if projection fails.
fn face_v_range(
    topo: &Topology,
    face_id: FaceId,
    surface: &FaceSurface,
    tol: Tolerance,
) -> Result<Option<(f64, f64)>, AlgoError> {
    Ok(face_v_band(topo, face_id, surface, tol)?.range)
}

/// [`face_v_range`] with the extent band and provenance phase FF needs (see
/// [`FaceBand`]).
fn face_v_band(
    topo: &Topology,
    face_id: FaceId,
    surface: &FaceSurface,
    tol: Tolerance,
) -> Result<FaceBand, AlgoError> {
    // A torus band comes from the certified boundary lift: a whole-tube
    // proof, a certified disc's hull, or the whole tube when uncertain.
    if let FaceSurface::Torus(torus) = surface {
        let Some(band) = torus_extent::torus_minor_band(topo, face_id, torus, tol)? else {
            // An untrimmed torus (its boundary is the degenerate
            // fundamental-polygon seam) IS the whole tube; it marches the
            // carrier's default range, as before.
            return Ok(FaceBand {
                range: None,
                extent: Some((0.0, std::f64::consts::TAU)),
                proof: BandProof::WholeTube,
            });
        };
        return Ok(FaceBand {
            range: Some(band.marcher),
            extent: Some(band.extent),
            proof: match band.kind {
                torus_extent::TorusBandKind::WholeTube => BandProof::WholeTube,
                torus_extent::TorusBandKind::Certified => BandProof::Bounded,
                torus_extent::TorusBandKind::Rims => BandProof::Rims,
                torus_extent::TorusBandKind::Uncertain => BandProof::Uncertain,
            },
        });
    }
    let range = sampled_v_range(topo, face_id, surface)?;
    if let Some(band) = range
        && matches!(surface, FaceSurface::Cylinder(_) | FaceSurface::Cone(_))
        && revolved_rims::full_turn_rims(topo, face_id, surface, band, tol)?
    {
        return Ok(FaceBand {
            range,
            extent: range,
            proof: BandProof::Rims,
        });
    }
    Ok(FaceBand::bounded(range))
}

/// The sampled `v` range of a non-torus face's outer wire.
fn sampled_v_range(
    topo: &Topology,
    face_id: FaceId,
    surface: &FaceSurface,
) -> Result<Option<(f64, f64)>, AlgoError> {
    // A sphere's boundary does not bound its latitude domain: a hemisphere's
    // equator projects to zero, with a spurious nonzero span after rotation.
    // March the carrier and clip to the face's hemisphere afterward.
    if matches!(surface, FaceSurface::Sphere(_)) {
        return Ok(None);
    }
    let face = topo.face(face_id)?;
    let wire = topo.wire(face.outer_wire())?;
    let mut v_min = f64::MAX;
    let mut v_max = f64::MIN;
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge())?;
        let sp = topo.vertex(edge.start())?.point();
        let ep = topo.vertex(edge.end())?.point();
        let (t0, t1) =
            super::helpers::authoritative_edge_domain(edge, oe.edge(), "face v-range sampling")?;
        // Sample 5 points to capture v-extremes on curved/closed edges
        for frac in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let t = t0 + (t1 - t0) * frac;
            // At a cone apex the sign of the band endpoint selects the
            // nappe. Reconstructing the seam end as sp + (ep - sp) can
            // move it to either side of v = 0 after a translation.
            let pt = if let (FaceSurface::Cone(cone), EdgeCurve::Line, 1.0) =
                (surface, edge.curve(), t)
                && ep == cone.apex()
            {
                ep
            } else {
                edge.curve().evaluate_with_endpoints(t, sp, ep)
            };
            if let Some((_, v)) = surface.project_point(pt) {
                v_min = v_min.min(v);
                v_max = v_max.max(v);
            }
        }
    }
    if v_min < v_max {
        Ok(Some((v_min, v_max)))
    } else {
        Ok(None)
    }
}

/// Intermediate intersection result before face IDs are assigned.
#[derive(Clone)]
struct RawCurve {
    /// The 3D curve geometry.
    curve: EdgeCurve,
    /// Bounding box of the curve.
    bbox: Aabb3,
    /// Parameter range on the curve.
    t_range: (f64, f64),
    /// 3D position at the start of the parameter range.
    p_start: Point3,
    /// 3D position at the end of the parameter range.
    p_end: Point3,
}

/// Recover an existing minor-circle boundary when a torus/cylinder tangency
/// loses or truncates its marched section. Analytic carrier checks prove the whole circle
/// lies on both surfaces; the normal face filters still trim its stored arc.
fn tangent_torus_boundary_sections(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    tol: Tolerance,
) -> Result<Vec<RawCurve>, AlgoError> {
    let (fid, torus, cylinder) = match (topo.face(fa)?.surface(), topo.face(fb)?.surface()) {
        (FaceSurface::Torus(t), FaceSurface::Cylinder(c)) => (fa, t, c),
        (FaceSurface::Cylinder(c), FaceSurface::Torus(t)) => (fb, t, c),
        // B24: exhaustive over the `FaceSurface` pair — only a
        // torus×cylinder pair admits the tangent-boundary recovery;
        // every other pair keeps no extra sections.
        (
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_),
            _,
        )
        | (
            FaceSurface::Cylinder(_),
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_),
        )
        | (
            FaceSurface::Torus(_),
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_),
        ) => return Ok(Vec::new()),
    };
    let mut sections = Vec::new();
    for oe in topo.wire(topo.face(fid)?.outer_wire())?.edges() {
        let edge = topo.edge(oe.edge())?;
        let EdgeCurve::Circle(circle) = edge.curve() else {
            continue;
        };
        let radial = circle.center() - torus.center();
        let delta = circle.center() - cylinder.origin();
        if (circle.radius() - torus.minor_radius()).abs() > tol.linear
            || (circle.radius() - cylinder.radius()).abs() > tol.linear
            || (radial.length() - torus.major_radius()).abs() > tol.linear
            || radial.dot(torus.z_axis()).abs() > tol.linear
            || radial.dot(circle.normal()).abs() > tol.linear
            || circle.normal().dot(torus.z_axis()).abs() > tol.angular
            || circle.normal().cross(cylinder.axis()).length() > tol.angular
            || (delta - cylinder.axis() * delta.dot(cylinder.axis())).length() > tol.linear
        {
            continue;
        }
        let domain =
            super::helpers::authoritative_edge_domain(edge, oe.edge(), "tangent torus boundary")?;
        let domain = (domain.0.min(domain.1), domain.0.max(domain.1));
        let p_start = circle.evaluate(domain.0);
        let p_end = circle.evaluate(domain.1);
        sections.push(RawCurve {
            curve: edge.curve().clone(),
            bbox: circle_bbox(circle),
            t_range: domain,
            p_start,
            p_end,
        });
    }
    Ok(sections)
}

/// Is `raw` a marched trace that merely re-traces one of the pair's exact
/// tangent rim circles?
///
/// A torus fillet patch tangent to a cylinder wall (its own fillet rim, or
/// the same x-axis cylinder on a copy of the body translated along x) has
/// no transversal section there: the surfaces touch along the rim circle,
/// which [`tangent_torus_boundary_sections`] already emits exactly so that
/// `link_existing` welds it onto the boundary edge. The generic marcher
/// still walks the tangency, and a trace along a double root is
/// ill-conditioned: a point within δ of both carriers can sit √(2·r·δ) off
/// the true contact circle (the hammer holder's shifted intersect measured
/// 1.2e-4 at r = 8, with the normals parallel to 1.6e-6 rad along the whole
/// trace), far past every 1e-7 gate downstream. Emitted beside the exact
/// circle it is a co-endpoint duplicate of a rim arc — the lens no
/// endpoint-keyed merge can resolve — and the loop walker orders the two
/// tangent edges at their shared vertices by an angle that is zero to
/// roundoff. Natively that read as an out-and-back spur the builder
/// excised; on wasm32, whose libm rounds differently, the same ~1e-12
/// perturbation made the trace the patch boundary and left the rim arc and
/// the trace as 4 free edges (WASM smoke, 2026-09-24, #618 / #627). No weld
/// band fixes a duplicate; the geometry emitted is controlled instead.
///
/// Dropped when EVERY sample of the trace is a tangency — both carrier
/// normals parallel within the angular conditioning band — lying within the
/// positional conditioning band of one exact rim. Both bands derive from
/// the 100·tol weld scale δ through the tangency conditioning (position
/// √(2·r·δ), angle √(2·δ/r)); nothing global changes. A transversal crossing
/// has finite normal angles and leaves the circle, so it is kept.
fn is_marched_trace_of_tangent_rim(
    raw: &RawCurve,
    tangent_rims: &[RawCurve],
    surf_a: &FaceSurface,
    surf_b: &FaceSurface,
    tol: Tolerance,
) -> bool {
    const SAMPLES: u32 = 32;
    if !matches!(raw.curve, EdgeCurve::NurbsCurve(_)) {
        return false;
    }
    let weld = tol.linear * 100.0;
    let span = raw.t_range.1 - raw.t_range.0;
    let samples: Vec<Point3> = (0..=SAMPLES)
        .map(|k| {
            raw_point_at(
                raw,
                raw.t_range.0 + span * f64::from(k) / f64::from(SAMPLES),
            )
        })
        .collect();
    tangent_rims.iter().any(|rim| {
        let EdgeCurve::Circle(circle) = &rim.curve else {
            return false;
        };
        let r = circle.radius();
        let position_band = (2.0 * r * weld).sqrt().max(weld);
        let angle_band = (2.0 * weld / r).sqrt().min(1.0);
        samples.iter().all(|&p| {
            let d = p - circle.center();
            let h = d.dot(circle.normal());
            let radial = (d - circle.normal() * h).length();
            if h.hypot(radial - r) > position_band {
                return false;
            }
            let (Some((ua, va)), Some((ub, vb))) =
                (surf_a.project_point(p), surf_b.project_point(p))
            else {
                return false;
            };
            surf_a.normal(ua, va).cross(surf_b.normal(ub, vb)).length() <= angle_band
        })
    })
}

/// The rim arcs of a torus face that lie in its partner plane, as exact
/// sections, when the whole face lies on one side of that plane.
///
/// A plane at the height of a torus's equator (a cylinder cap level with the
/// tangent rim of the fillet band beyond it) meets the torus there
/// transversally, but the face only touches the plane along that rim. Plane ×
/// torus sections are sampled, and the sampled trace of the rim lies exactly
/// on the face boundary, where the in-face test that restricts it cannot
/// decide: some pieces are kept, slitting the torus face along its own
/// boundary and leaving free edges. The boundary arcs are the whole section,
/// so they replace the trace and `link_existing` welds them onto the boundary
/// edges. A face that crosses the plane is left alone: its section there is
/// real.
fn torus_rims_in_plane(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    tol: Tolerance,
) -> Result<Vec<RawCurve>, AlgoError> {
    let (torus_face, normal, d) = match (topo.face(fa)?.surface(), topo.face(fb)?.surface()) {
        (FaceSurface::Torus(_), FaceSurface::Plane { normal, d }) => (fa, *normal, *d),
        (FaceSurface::Plane { normal, d }, FaceSurface::Torus(_)) => (fb, *normal, *d),
        // B24: exhaustive over the `FaceSurface` pair — only a torus × plane
        // pair can hold a torus rim in the plane.
        (
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_),
            _,
        )
        | (
            FaceSurface::Torus(_),
            FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_),
        ) => return Ok(Vec::new()),
    };
    let origin = Point3::new(0.0, 0.0, 0.0);
    let face = topo.face(torus_face)?;
    let mut rims = Vec::new();
    let (mut below, mut above) = (false, false);
    for &wire in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
        for oe in topo.wire(wire)?.edges() {
            let edge = topo.edge(oe.edge())?;
            let start = topo.vertex(edge.start())?.point();
            let end = topo.vertex(edge.end())?.point();
            let (t0, t1) =
                super::helpers::authoritative_edge_domain(edge, oe.edge(), "torus rim in plane")?;
            for k in 0..=4_u8 {
                let t = (t1 - t0).mul_add(f64::from(k) / 4.0, t0);
                let p = edge.curve().evaluate_with_endpoints(t, start, end);
                let side = normal.dot(p - origin) - d;
                below |= side < -tol.linear;
                above |= side > tol.linear;
            }
            if let EdgeCurve::Circle(circle) = edge.curve()
                && circle.normal().cross(normal).length() <= tol.angular
                && (normal.dot(circle.center() - origin) - d).abs() <= tol.linear
            {
                let domain = (t0.min(t1), t0.max(t1));
                rims.push(RawCurve {
                    curve: edge.curve().clone(),
                    bbox: circle_bbox(circle),
                    t_range: domain,
                    p_start: circle.evaluate(domain.0),
                    p_end: circle.evaluate(domain.1),
                });
            }
        }
    }
    if below && above {
        return Ok(Vec::new());
    }
    Ok(rims)
}

/// Is `raw` a sampled section that runs along one of `rims` throughout?
fn is_sampled_trace_of_rim(raw: &RawCurve, rims: &[RawCurve], tol: Tolerance) -> bool {
    const SAMPLES: u32 = 32;
    if !matches!(raw.curve, EdgeCurve::NurbsCurve(_)) {
        return false;
    }
    let weld = tol.linear * 100.0;
    let span = raw.t_range.1 - raw.t_range.0;
    rims.iter().any(|rim| {
        let EdgeCurve::Circle(circle) = &rim.curve else {
            return false;
        };
        (0..=SAMPLES).all(|k| {
            let p = raw_point_at(
                raw,
                span.mul_add(f64::from(k) / f64::from(SAMPLES), raw.t_range.0),
            );
            let offset = p - circle.center();
            let height = offset.dot(circle.normal());
            let radial = (offset - circle.normal() * height).length();
            height.hypot(radial - circle.radius()) <= weld
        })
    })
}

/// Compute raw intersection curves between two surfaces.
///
/// Dispatches by surface type pair. Raw curves are returned without
/// trimming to face boundaries.
///
/// The `v` ranges are bounds only: a torus among them never counts as a
/// proved whole tube (see [`compute_raw_curves_banded`]).
fn compute_raw_curves(
    surf_a: &FaceSurface,
    surf_b: &FaceSurface,
    bbox_a: &Aabb3,
    bbox_b: &Aabb3,
    v_range_a: Option<(f64, f64)>,
    v_range_b: Option<(f64, f64)>,
    context: &OperationContext,
) -> Result<Vec<RawCurve>, AlgoError> {
    compute_raw_curves_banded(
        surf_a,
        surf_b,
        bbox_a,
        bbox_b,
        &FaceBand::bounded(v_range_a),
        &FaceBand::bounded(v_range_b),
        context,
    )
}

/// [`compute_raw_curves`] with each face's band provenance, which the
/// marcher needs: only a proved whole-tube torus lands its exits on a
/// partner wall's rim.
#[allow(clippy::too_many_lines)]
fn compute_raw_curves_banded(
    surf_a: &FaceSurface,
    surf_b: &FaceSurface,
    bbox_a: &Aabb3,
    bbox_b: &Aabb3,
    band_a: &FaceBand,
    band_b: &FaceBand,
    context: &OperationContext,
) -> Result<Vec<RawCurve>, AlgoError> {
    context.check_cancelled()?;
    let (v_range_a, v_range_b) = (band_a.range, band_b.range);
    let (hint_a, hint_b) = (band_a.march_hint(), band_b.march_hint());
    match (surf_a, surf_b) {
        (FaceSurface::Plane { normal: na, d: da }, FaceSurface::Plane { normal: nb, d: db }) => {
            plane_plane_intersection(*na, *da, *nb, *db, bbox_a, bbox_b)
        }

        (FaceSurface::Plane { normal, d }, FaceSurface::Cylinder(cyl))
            if normal.dot(cyl.axis()).abs() < 1e-9 =>
        {
            // Plane parallel to the cylinder axis: the intersection is 0 or 2
            // straight lines along the axis (not a circle/ellipse). The exact
            // analytic path samples the base circle and only keeps points
            // that happen to land on the plane, so it returns nothing for a
            // plane that grazes the lateral surface (e.g. a wall's top edge
            // plane cutting a rounded notch corner). Solve the two contact
            // angles directly and emit axis-parallel lines, bbox-trimmed.
            plane_cylinder_parallel_lines(*normal, *d, cyl, bbox_a, bbox_b)
        }

        (FaceSurface::Cylinder(cyl), FaceSurface::Plane { normal, d })
            if normal.dot(cyl.axis()).abs() < 1e-9 =>
        {
            plane_cylinder_parallel_lines(*normal, *d, cyl, bbox_a, bbox_b)
        }

        (FaceSurface::Plane { normal, d }, other) if other.as_analytic().is_some() => {
            if let Some(analytic) = other.as_analytic() {
                plane_analytic_intersection(*normal, *d, &analytic, bbox_b, v_range_b, context)
            } else {
                Ok(Vec::new())
            }
        }

        (other, FaceSurface::Plane { normal, d }) if other.as_analytic().is_some() => {
            if let Some(analytic) = other.as_analytic() {
                plane_analytic_intersection(*normal, *d, &analytic, bbox_a, v_range_a, context)
            } else {
                Ok(Vec::new())
            }
        }

        (FaceSurface::Cone(c1), FaceSurface::Cone(c2)) => {
            // Coaxial cones meet at a single circle that coincides with their
            // shared cap rim. Emit it as an exact Circle so the closed-circle
            // handling (seam adoption + `link_existing`) treats it as the
            // existing shared boundary edge instead of adopting a fresh,
            // redundant section edge. Non-coaxial cones (None) fall through to
            // the general marcher.
            match analytic_intersection::exact_cone_cone(c1, c2)? {
                Some(exacts) => {
                    let mut results = Vec::new();
                    for exact in exacts {
                        if let analytic_intersection::ExactIntersectionCurve::Circle(circle) = exact
                        {
                            let bbox = circle_bbox(&circle);
                            let domain = (0.0, std::f64::consts::TAU);
                            let p_start = ParametricCurve::evaluate(&circle, domain.0);
                            let p_end = ParametricCurve::evaluate(&circle, domain.1);
                            results.push(RawCurve {
                                curve: EdgeCurve::Circle(circle),
                                bbox,
                                t_range: domain,
                                p_start,
                                p_end,
                            });
                        }
                    }
                    Ok(results)
                }
                None => {
                    if let (Some(aa), Some(ab)) = (surf_a.as_analytic(), surf_b.as_analytic()) {
                        analytic_analytic_intersection(&aa, &ab, hint_a, hint_b)
                    } else {
                        Ok(Vec::new())
                    }
                }
            }
        }

        (FaceSurface::Cone(cone), FaceSurface::Cylinder(cyl))
        | (FaceSurface::Cylinder(cyl), FaceSurface::Cone(cone)) => {
            // A coaxial cone and cylinder meet at the single circle where the
            // cone's radius equals the cylinder's — the gridfinity lip's top
            // knife edge (inner tapered corner = cone, outer corner =
            // cylinder, concentric, matching at Z_PEAK). Emit it as an exact
            // Circle so seam adoption links it to the shared cap rim, instead
            // of letting the marcher fragment the near-tangent contact into
            // degenerate micro-arcs (the 98-free-edge corruption). Non-coaxial
            // (None) falls through to the general marcher.
            match analytic_intersection::exact_cone_cylinder(cone, cyl)? {
                Some(exacts) => {
                    let mut results = Vec::new();
                    for exact in exacts {
                        if let analytic_intersection::ExactIntersectionCurve::Circle(circle) = exact
                        {
                            let bbox = circle_bbox(&circle);
                            let domain = (0.0, std::f64::consts::TAU);
                            let p_start = ParametricCurve::evaluate(&circle, domain.0);
                            let p_end = ParametricCurve::evaluate(&circle, domain.1);
                            results.push(RawCurve {
                                curve: EdgeCurve::Circle(circle),
                                bbox,
                                t_range: domain,
                                p_start,
                                p_end,
                            });
                        }
                    }
                    Ok(results)
                }
                None => {
                    if let (Some(aa), Some(ab)) = (surf_a.as_analytic(), surf_b.as_analytic()) {
                        analytic_analytic_intersection(&aa, &ab, hint_a, hint_b)
                    } else {
                        Ok(Vec::new())
                    }
                }
            }
        }

        (FaceSurface::Torus(torus), FaceSurface::Cylinder(cyl))
        | (FaceSurface::Cylinder(cyl), FaceSurface::Torus(torus)) => {
            // A coaxial torus and cylinder meet at one or two exact circles
            // of the cylinder's radius, offset symmetrically from the torus
            // centre plane. Emitting them exactly spares the quartic marcher
            // — whose NURBS fits made this configuration crawl — and gives
            // the closed-circle FF split real circles to carve with.
            // Non-coaxial (None) falls through to the general marcher.
            match analytic_intersection::exact_torus_cylinder(torus, cyl)? {
                Some(exacts) => {
                    let mut results = Vec::new();
                    for exact in exacts {
                        if let analytic_intersection::ExactIntersectionCurve::Circle(circle) = exact
                        {
                            let bbox = circle_bbox(&circle);
                            let domain = (0.0, std::f64::consts::TAU);
                            let p_start = ParametricCurve::evaluate(&circle, domain.0);
                            let p_end = ParametricCurve::evaluate(&circle, domain.1);
                            results.push(RawCurve {
                                curve: EdgeCurve::Circle(circle),
                                bbox,
                                t_range: domain,
                                p_start,
                                p_end,
                            });
                        }
                    }
                    Ok(results)
                }
                None => {
                    if let (Some(aa), Some(ab)) = (surf_a.as_analytic(), surf_b.as_analytic()) {
                        analytic_analytic_intersection(&aa, &ab, hint_a, hint_b)
                    } else {
                        Ok(Vec::new())
                    }
                }
            }
        }

        (FaceSurface::Torus(torus), FaceSurface::Sphere(sphere))
        | (FaceSurface::Sphere(sphere), FaceSurface::Torus(torus)) => {
            // An axis-centred sphere and a torus meet at exact circles about
            // the shared axis (closed form in the tube angle); the quartic
            // marcher only runs for off-axis spheres.
            match analytic_intersection::exact_torus_sphere(torus, sphere)? {
                Some(exacts) => {
                    let mut results = Vec::new();
                    for exact in exacts {
                        if let analytic_intersection::ExactIntersectionCurve::Circle(circle) = exact
                        {
                            let bbox = circle_bbox(&circle);
                            let domain = (0.0, std::f64::consts::TAU);
                            let p_start = ParametricCurve::evaluate(&circle, domain.0);
                            let p_end = ParametricCurve::evaluate(&circle, domain.1);
                            results.push(RawCurve {
                                curve: EdgeCurve::Circle(circle),
                                bbox,
                                t_range: domain,
                                p_start,
                                p_end,
                            });
                        }
                    }
                    Ok(results)
                }
                None => {
                    if let (Some(aa), Some(ab)) = (surf_a.as_analytic(), surf_b.as_analytic()) {
                        analytic_analytic_intersection(&aa, &ab, hint_a, hint_b)
                    } else {
                        Ok(Vec::new())
                    }
                }
            }
        }

        (FaceSurface::Sphere(s1), FaceSurface::Sphere(s2)) => {
            // A proper sphere-sphere crossing is the exact circle in their
            // radical plane.  Keep that carrier analytic so the sphere face
            // splitter receives true small-circle arcs instead of a sampled
            // NURBS approximation whose endpoints cannot partition the
            // hemispheres consistently.
            match analytic_intersection::exact_sphere_sphere(s1, s2)? {
                Some(exacts) => {
                    let mut results = Vec::new();
                    for exact in exacts {
                        if let analytic_intersection::ExactIntersectionCurve::Circle(circle) = exact
                        {
                            let bbox = circle_bbox(&circle);
                            let domain = (0.0, std::f64::consts::TAU);
                            let p_start = ParametricCurve::evaluate(&circle, domain.0);
                            let p_end = ParametricCurve::evaluate(&circle, domain.1);
                            results.push(RawCurve {
                                curve: EdgeCurve::Circle(circle),
                                bbox,
                                t_range: domain,
                                p_start,
                                p_end,
                            });
                        }
                    }
                    Ok(results)
                }
                None => {
                    if let (Some(aa), Some(ab)) = (surf_a.as_analytic(), surf_b.as_analytic()) {
                        analytic_analytic_intersection(&aa, &ab, hint_a, hint_b)
                    } else {
                        Ok(Vec::new())
                    }
                }
            }
        }

        (FaceSurface::Sphere(sphere), FaceSurface::Cylinder(cyl))
        | (FaceSurface::Cylinder(cyl), FaceSurface::Sphere(sphere)) => {
            // A coaxial sphere and cylinder meet at one or two circles (the
            // tunnel rims of a sphere-with-bore). Emit them as exact Circles
            // so the closed-circle FF split carves each hemisphere into a
            // band-with-hole + cap; the marcher would return NURBS fragments
            // the splitter cannot recognise, dropping the spherical faces.
            // Non-coaxial (None) falls through to the general marcher.
            match analytic_intersection::exact_sphere_cylinder(sphere, cyl)? {
                Some(exacts) => {
                    let mut results = Vec::new();
                    for exact in exacts {
                        if let analytic_intersection::ExactIntersectionCurve::Circle(circle) = exact
                        {
                            let bbox = circle_bbox(&circle);
                            let domain = (0.0, std::f64::consts::TAU);
                            let p_start = ParametricCurve::evaluate(&circle, domain.0);
                            let p_end = ParametricCurve::evaluate(&circle, domain.1);
                            results.push(RawCurve {
                                curve: EdgeCurve::Circle(circle),
                                bbox,
                                t_range: domain,
                                p_start,
                                p_end,
                            });
                        }
                    }
                    Ok(results)
                }
                None => {
                    if let (Some(aa), Some(ab)) = (surf_a.as_analytic(), surf_b.as_analytic()) {
                        analytic_analytic_intersection(&aa, &ab, hint_a, hint_b)
                    } else {
                        Ok(Vec::new())
                    }
                }
            }
        }

        (FaceSurface::Cylinder(c1), FaceSurface::Cylinder(c2))
            if c1.axis().dot(c2.axis()).abs() <= 1.0e-9
                && (c1.radius() - c2.radius()).abs() <= 1.0e-9 * c1.radius().max(c2.radius()) =>
        {
            // Equal-radius cylinders with intersecting perpendicular axes
            // meet in two planar ellipses.  Split both at their shared pinch
            // points and again at each half-span midpoint: whole ellipses
            // cannot be woven through the two shared vertices, while two
            // half-ellipses would still have identical endpoint pairs and be
            // co-endpoint-deduplicated downstream.
            match analytic_intersection::exact_cylinder_cylinder(c1, c2)? {
                Some(exacts) => {
                    let common_perpendicular = c1.axis().cross(c2.axis()).normalize()?;
                    let mut results = Vec::new();
                    for exact in exacts {
                        let analytic_intersection::ExactIntersectionCurve::Ellipse(ellipse) = exact
                        else {
                            continue;
                        };
                        let center = ellipse.center();
                        let pinch = [
                            center + common_perpendicular * c1.radius(),
                            center - common_perpendicular * c1.radius(),
                        ];
                        let t0 = ellipse.project(pinch[0]);
                        let mut t2 = ellipse.project(pinch[1]);
                        if t2 <= t0 {
                            t2 += std::f64::consts::TAU;
                        }
                        let t1 = f64::midpoint(t0, t2);
                        let t4 = t0 + std::f64::consts::TAU;
                        let t3 = f64::midpoint(t2, t4);
                        for (start, end) in [(t0, t1), (t1, t2), (t2, t3), (t3, t4)] {
                            let p_start = ParametricCurve::evaluate(&ellipse, start);
                            let p_end = ParametricCurve::evaluate(&ellipse, end);
                            let bbox = Aabb3::from_points((0..=16).map(|index| {
                                let t = start + (end - start) * f64::from(index) / 16.0;
                                ParametricCurve::evaluate(&ellipse, t)
                            }));
                            results.push(RawCurve {
                                curve: EdgeCurve::Ellipse(ellipse.clone()),
                                bbox,
                                t_range: (start, end),
                                p_start,
                                p_end,
                            });
                        }
                    }
                    Ok(results)
                }
                None => {
                    if let (Some(aa), Some(ab)) = (surf_a.as_analytic(), surf_b.as_analytic()) {
                        analytic_analytic_intersection(&aa, &ab, hint_a, hint_b)
                    } else {
                        Ok(Vec::new())
                    }
                }
            }
        }

        (FaceSurface::Cylinder(c1), FaceSurface::Cylinder(c2))
            if c1.axis().dot(c2.axis()).abs() > 1.0 - 1e-10 =>
        {
            // Parallel-axis cylinders meet in 0 or 2 straight generator lines.
            // The algebraic quadratic path bows out for parallel axes and the
            // grid-seeded marcher fragments the straight lines into unusable
            // partial traces, so neither wall ever splits and a whole operand
            // wall gets classified away (the parallel-boss lens fuse). Solve
            // the 2D circle-circle crossing in the plane perpendicular to the
            // shared axis and emit each crossing as an exact axis-parallel
            // Line, bbox-trimmed like `plane_cylinder_parallel_lines`.
            cylinder_cylinder_parallel_lines(c1, c2, bbox_a, bbox_b).map_or_else(
                || {
                    if let (Some(aa), Some(ab)) = (surf_a.as_analytic(), surf_b.as_analytic()) {
                        analytic_analytic_intersection(&aa, &ab, hint_a, hint_b)
                    } else {
                        Ok(Vec::new())
                    }
                },
                Ok,
            )
        }

        (a, b) if a.as_analytic().is_some() && b.as_analytic().is_some() => {
            if let (Some(aa), Some(ab)) = (a.as_analytic(), b.as_analytic()) {
                analytic_analytic_intersection(&aa, &ab, hint_a, hint_b)
            } else {
                Ok(Vec::new())
            }
        }

        (FaceSurface::Plane { normal, d }, FaceSurface::Nurbs(nurbs))
        | (FaceSurface::Nurbs(nurbs), FaceSurface::Plane { normal, d }) => {
            // A coincident surface has a two-dimensional intersection. Sampling
            // its roundoff as a zero-crossing field invents section curves.
            if nurbs.control_points().iter().flatten().all(|p| {
                (normal.dot(*p - Point3::new(0.0, 0.0, 0.0)) - *d).abs() <= context.tolerance.linear
            }) {
                Ok(Vec::new())
            } else if let Some(exact) = exact_wall_section_circle(surf_a, surf_b, context.tolerance)
            {
                // A plane slicing a recognized converted-cylinder wall meets
                // it in an exact circle: substitute it for the marched ring
                // (see the function docs for why the march is unusable here).
                Ok(vec![exact])
            } else if let Some(exact) =
                exact_ruled_plane_section(*normal, *d, nurbs, context.tolerance)?
            {
                Ok(exact)
            } else if let Some(exact) =
                exact_boundary_plane_section(*normal, *d, nurbs, context.tolerance)?
            {
                Ok(exact)
            } else {
                plane_nurbs_intersection(*normal, *d, nurbs)
            }
        }

        (analytic_surf, FaceSurface::Nurbs(nurbs)) if analytic_surf.as_analytic().is_some() => {
            match exact_ruled_offset_section(analytic_surf, nurbs, context)? {
                Some(exact) => Ok(exact),
                None => analytic_nurbs_intersection(analytic_surf, v_range_a, nurbs, context),
            }
        }
        (FaceSurface::Nurbs(nurbs), analytic_surf) if analytic_surf.as_analytic().is_some() => {
            match exact_ruled_offset_section(analytic_surf, nurbs, context)? {
                Some(exact) => Ok(exact),
                None => analytic_nurbs_intersection(analytic_surf, v_range_b, nurbs, context),
            }
        }

        (FaceSurface::Nurbs(na), FaceSurface::Nurbs(nb)) => {
            nurbs_nurbs_intersection(na, nb, context)
        }

        // Defensive: every face-surface pair combination is armed above
        // (specific exact arms, the generic analytic×analytic marcher, and
        // the NURBS arms). If a future surface variant or refactor makes
        // this arm reachable, refuse typed instead of returning empty
        // sections — empty would tell classification the faces provably do
        // not meet, a silent wrong answer whenever they do (issue 2.1, R1).
        (a, b) => Err(AlgoError::UnsupportedSurfacePair {
            a: a.type_tag(),
            b: b.type_tag(),
        }),
    }
}

/// Plane-plane intersection: direction = cross product of normals.
#[allow(clippy::unnecessary_wraps)]
fn plane_plane_intersection(
    na: Vec3,
    da: f64,
    nb: Vec3,
    db: f64,
    bbox_a: &Aabb3,
    bbox_b: &Aabb3,
) -> Result<Vec<RawCurve>, AlgoError> {
    let dir = na.cross(nb);
    let dir_len = dir.length();

    if dir_len < 1e-12 {
        // Planes are parallel or coplanar -- no line intersection.
        // Coplanar case is handled separately by the builder.
        return Ok(Vec::new());
    }

    let dir = dir * (1.0 / dir_len);

    // Find a point on the intersection line.
    let point = find_plane_plane_point(na, da, nb, db, dir);

    // Trim parameter range to the combined face AABBs.
    let t_range = trim_t_range_to_aabb(point, dir, bbox_a, bbox_b);
    let p0 = point + dir * t_range.0;
    let p1 = point + dir * t_range.1;

    let bbox = Aabb3 {
        min: Point3::new(p0.x().min(p1.x()), p0.y().min(p1.y()), p0.z().min(p1.z())),
        max: Point3::new(p0.x().max(p1.x()), p0.y().max(p1.y()), p0.z().max(p1.z())),
    };

    Ok(vec![RawCurve {
        curve: EdgeCurve::Line,
        bbox,
        t_range,
        p_start: p0,
        p_end: p1,
    }])
}

/// Trim a line's parameter range to the combined extent of two AABBs.
///
/// Projects the eight corners of the union of `bbox_a` and `bbox_b` onto
/// the line `origin + t * dir` and returns the (min, max) parameter range.
/// `dir` must be unit-length.
fn trim_t_range_to_aabb(origin: Point3, dir: Vec3, bbox_a: &Aabb3, bbox_b: &Aabb3) -> (f64, f64) {
    let cmin = Point3::new(
        bbox_a.min.x().min(bbox_b.min.x()),
        bbox_a.min.y().min(bbox_b.min.y()),
        bbox_a.min.z().min(bbox_b.min.z()),
    );
    let cmax = Point3::new(
        bbox_a.max.x().max(bbox_b.max.x()),
        bbox_a.max.y().max(bbox_b.max.y()),
        bbox_a.max.z().max(bbox_b.max.z()),
    );

    let mut t_min = f64::MAX;
    let mut t_max = f64::MIN;
    for &x in &[cmin.x(), cmax.x()] {
        for &y in &[cmin.y(), cmax.y()] {
            for &z in &[cmin.z(), cmax.z()] {
                let corner = Point3::new(x, y, z);
                let t = (corner - origin).dot(dir);
                t_min = t_min.min(t);
                t_max = t_max.max(t);
            }
        }
    }

    (t_min, t_max)
}

/// Find a point on the plane-plane intersection line.
///
/// The point lies in the plane spanned by the two normals and satisfies
/// both plane equations.
fn find_plane_plane_point(na: Vec3, da: f64, nb: Vec3, db: f64, dir: Vec3) -> Point3 {
    // P = (da * (nb x dir) + db * (dir x na)) / dot(dir, na x nb)
    let na_cross_nb = na.cross(nb);
    let denom = dir.dot(na_cross_nb);

    if denom.abs() < 1e-15 {
        // Degenerate -- return origin as fallback
        return Point3::new(0.0, 0.0, 0.0);
    }

    let nb_cross_dir = nb.cross(dir);
    let dir_cross_na = dir.cross(na);

    Point3::new(
        (da * nb_cross_dir.x() + db * dir_cross_na.x()) / denom,
        (da * nb_cross_dir.y() + db * dir_cross_na.y()) / denom,
        (da * nb_cross_dir.z() + db * dir_cross_na.z()) / denom,
    )
}

/// The exact section of a complete torus face by a plane normal to its axis
/// (two concentric latitude circles, constant tube angle) or through its axis
/// (two meridian circles, constant ring angle), when the plane crosses the
/// tube transversally.
///
/// A meridian circle winds the tube, so it cuts the whole torus across rather
/// than bounding a disc on it; the band splitter for such loops
/// (`split_torus_meridian_bands`) cuts the face along them. Sampled, the
/// meridian came back as a spline weaving round the true circle, and a pipe
/// leg's exact rim circle against the bend's end read as dozens of edge
/// crossings.
///
/// The generic plane-analytic path samples every plane × torus section into
/// point chains that are refit as NURBS. A latitude circle is exactly the
/// curve the closed-torus band splitter cuts along, and that splitter
/// accepts only `Circle` sections: given the refit curves it declined, the
/// torus face reached assembly unsplit and was dropped whole, so a box cut by
/// a half-embedded torus came back unchanged.
///
/// Only a complete torus (its boundary all degenerate seam edges) takes this
/// path. A trimmed torus patch (a fillet) keeps the sampled path its
/// trimming was built on: an exact circle there split a coplanar neighbour
/// it used to leave whole. `None` also keeps the sampled path for oblique
/// planes, meridian planes off the centre, tangency and misses.
fn closed_torus_axis_normal_section(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    surf_a: &FaceSurface,
    surf_b: &FaceSurface,
    tol: Tolerance,
) -> Result<Option<Vec<RawCurve>>, AlgoError> {
    let (normal, d, torus, torus_face) = match (surf_a, surf_b) {
        (FaceSurface::Plane { normal, d }, FaceSurface::Torus(torus)) => (*normal, *d, torus, fb),
        (FaceSurface::Torus(torus), FaceSurface::Plane { normal, d }) => (*normal, *d, torus, fa),
        // B24: exhaustive over the `FaceSurface` pair — only a plane ×
        // torus pair has a latitude section.
        (
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_),
            _,
        )
        | (
            FaceSurface::Torus(_),
            FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_),
        ) => return Ok(None),
    };
    if !face_boundary_all_degenerate(topo, torus_face, tol)? {
        return Ok(None);
    }
    axis_normal_torus_section_circles(torus, normal, d)
}

/// The two transversal latitude circles of an axis-normal plane × torus
/// section, or `None` for any other plane or contact.
fn axis_normal_torus_section_circles(
    torus: &remus_math::surfaces::ToroidalSurface,
    normal: Vec3,
    d: f64,
) -> Result<Option<Vec<RawCurve>>, AlgoError> {
    use remus_math::intersect::{
        ContactKind, CurveGeometry, IntersectionElement, PlaneOperand, SurfaceOperand,
        intersect_surfaces,
    };
    // A plane normal to the axis (latitudes), or one along it (meridians,
    // when it holds the centre; `intersect_surfaces` decides that).
    let slack = 4.0 * f64::EPSILON * normal.length();
    if normal.cross(torus.z_axis()).length() > slack && normal.dot(torus.z_axis()).abs() > slack {
        return Ok(None);
    }
    let section = intersect_surfaces(
        SurfaceOperand::Plane(PlaneOperand { normal, d }),
        SurfaceOperand::Analytic(analytic_intersection::AnalyticSurface::Torus(torus)),
        &OperationContext::new(),
    )?;
    if !section.complete || section.elements.len() != 2 {
        return Ok(None);
    }
    let mut curves = Vec::with_capacity(2);
    for element in section.elements {
        let IntersectionElement::Curve(curve) = element else {
            return Ok(None);
        };
        let (ContactKind::Transversal, CurveGeometry::Circle(circle)) =
            (curve.kind, curve.geometry)
        else {
            return Ok(None);
        };
        let domain = (0.0, std::f64::consts::TAU);
        let p_start = ParametricCurve::evaluate(&circle, domain.0);
        let p_end = ParametricCurve::evaluate(&circle, domain.1);
        curves.push(RawCurve {
            bbox: circle_bbox(&circle),
            curve: EdgeCurve::Circle(circle),
            t_range: domain,
            p_start,
            p_end,
        });
    }
    Ok(Some(curves))
}

/// Plane-analytic surface intersection using exact curves.
fn plane_analytic_intersection(
    normal: Vec3,
    d: f64,
    analytic: &analytic_intersection::AnalyticSurface<'_>,
    analytic_bbox: &Aabb3,
    band: Option<(f64, f64)>,
    context: &OperationContext,
) -> Result<Vec<RawCurve>, AlgoError> {
    let tolerance = context.tolerance;
    let includes_apex = band.is_some_and(|(v0, _)| v0.abs() <= tolerance.linear);
    let cone_v_max = match analytic {
        analytic_intersection::AnalyticSurface::Cone(cone) => {
            let apex = cone.apex();
            let max_distance = [analytic_bbox.min.x(), analytic_bbox.max.x()]
                .into_iter()
                .flat_map(|x| {
                    [analytic_bbox.min.y(), analytic_bbox.max.y()]
                        .into_iter()
                        .flat_map(move |y| {
                            [analytic_bbox.min.z(), analytic_bbox.max.z()]
                                .into_iter()
                                .map(move |z| (Point3::new(x, y, z) - apex).length())
                        })
                })
                .fold(0.0_f64, f64::max);
            // The face boxes bound topology/sample points rather than every
            // point of an analytic curved edge. Keep a scale-aware envelope
            // around that finite bound so an oblique branch is sampled past
            // both trim boundaries before downstream clipping.
            Some(max_distance.mul_add(2.0, 1.0))
        }
        _ => None,
    };
    // The conic of a plane through the apex is two rulings (or the apex
    // alone), which no sampled chain can start from.
    if let analytic_intersection::AnalyticSurface::Cone(cone) = analytic
        && let Some(v_max) = cone_v_max
        && let Some(curves) =
            cone_plane::section_through_apex(cone, normal, d, band, v_max, tolerance.linear)
    {
        return Ok(curves);
    }
    if let analytic_intersection::AnalyticSurface::Cone(cone) = analytic
        && let Some(curves) = cone_plane::section_across(cone, normal, d, tolerance.linear)
    {
        return Ok(curves);
    }
    // Qualify the pointed-cone repair only. Finite two-rim frustums keep
    // their established section partition and downstream tessellation.
    if includes_apex
        && let analytic_intersection::AnalyticSurface::Cone(cone) = analytic
        && let Some(v_max) = cone_v_max
        && let Some(curves) = cone_plane::parallel_section(cone, normal, d, v_max)
    {
        return Ok(curves);
    }
    let exact_curves =
        analytic_intersection::exact_plane_analytic_bounded(*analytic, normal, d, cone_v_max)?;

    if let analytic_intersection::AnalyticSurface::Torus(ring) = analytic
        && let [analytic_intersection::ExactIntersectionCurve::Points(points)] =
            exact_curves.as_slice()
        && let Some(oval) = torus_oval::fit(ring, normal, d, points, context)?
    {
        return Ok(vec![oval]);
    }
    let mut results = Vec::new();
    for exact in exact_curves {
        match exact {
            analytic_intersection::ExactIntersectionCurve::Circle(circle) => {
                let bbox = circle_bbox(&circle);
                let domain = (0.0, std::f64::consts::TAU);
                let p_start = ParametricCurve::evaluate(&circle, domain.0);
                let p_end = ParametricCurve::evaluate(&circle, domain.1);
                results.push(RawCurve {
                    curve: EdgeCurve::Circle(circle),
                    bbox,
                    t_range: domain,
                    p_start,
                    p_end,
                });
            }
            analytic_intersection::ExactIntersectionCurve::Ellipse(ellipse) => {
                let bbox = ellipse_bbox(&ellipse);
                let domain = (0.0, std::f64::consts::TAU);
                let p_start = ParametricCurve::evaluate(&ellipse, domain.0);
                let p_end = ParametricCurve::evaluate(&ellipse, domain.1);
                results.push(RawCurve {
                    curve: EdgeCurve::Ellipse(ellipse),
                    bbox,
                    t_range: domain,
                    p_start,
                    p_end,
                });
            }
            analytic_intersection::ExactIntersectionCurve::Line { point, direction } => {
                // Plane/plane line: trim to the partner's extent here; lines
                // are clipped exactly downstream by `clip_line_to_face`.
                let t_range = trim_t_range_to_aabb(point, direction, analytic_bbox, analytic_bbox);
                let p0 = point + direction * t_range.0;
                let p1 = point + direction * t_range.1;
                let bbox = Aabb3 {
                    min: Point3::new(p0.x().min(p1.x()), p0.y().min(p1.y()), p0.z().min(p1.z())),
                    max: Point3::new(p0.x().max(p1.x()), p0.y().max(p1.y()), p0.z().max(p1.z())),
                };
                results.push(RawCurve {
                    curve: EdgeCurve::Line,
                    bbox,
                    t_range,
                    p_start: p0,
                    p_end: p1,
                });
            }
            analytic_intersection::ExactIntersectionCurve::Points(pts) => {
                // A tangential contact can sample as one point repeated N
                // times (adjacent half-socket corner cylinders touching the
                // body wall): interpolation through duplicate points is
                // singular and used to abort the whole boolean into the mesh
                // fallback. Deduplicate first; fewer than 2 distinct points
                // is a point contact, not a section curve — skip it (point
                // interferences are EE/EF/VF territory).
                let mut pts_dedup: Vec<Point3> = Vec::with_capacity(pts.len());
                for &p in &pts {
                    if pts_dedup
                        .last()
                        .is_none_or(|&q| (p - q).length() > tolerance.linear)
                    {
                        pts_dedup.push(p);
                    }
                }
                // Fewer than 3 distinct survivors from a dense sample means
                // the whole "curve" spans tolerance scale — a chord through
                // 2 barely-distinct points would only mint micro edges.
                if pts_dedup.len() < 3 {
                    continue;
                }
                let pts = pts_dedup;
                // Fit a degree-3 NURBS curve through the sampled points
                let nurbs = remus_math::nurbs::fitting::interpolate(&pts, 3.min(pts.len() - 1))
                    .map_err(|e| AlgoError::IntersectionFailed(format!("NURBS fit failed: {e}")))?;
                let t_range = nurbs.domain();
                let bbox = Aabb3::try_from_points(pts.iter().copied()).ok_or_else(|| {
                    AlgoError::IntersectionFailed("empty points for NURBS fit".into())
                })?;
                let end_pt = pts[pts.len() - 1];
                results.push(RawCurve {
                    curve: EdgeCurve::NurbsCurve(nurbs),
                    bbox,
                    t_range,
                    p_start: pts[0],
                    p_end: end_pt,
                });
            }
        }
    }

    Ok(results)
}

/// Refuses two pointed cone faces ending at one apex, unless they lie on one
/// nappe of one carrier.
///
/// Every section of such a pair passes through the singular apex, which
/// the marcher cannot start from, and it found nothing: a boolean of two
/// sectors of one ball then classified every face whole (`a ∩ b` read as
/// `b`). Writing the shared rulings in its place does not help. The face
/// splitter cannot close a loop through a pointed cone's apex, so those
/// booleans were refused, or came back wrong when the rims stood at
/// different reaches (`a ∖ b` read as `a`). Pairs that meet only at the apex
/// (one nested in the other, apart, or tip to tip) have an empty section,
/// yet faces about the shared apex are still classified wrongly: nested
/// sectors' `a ∖ b` read as `a`, and apart sectors' union read as one of
/// them. Coaxial pairs, which [`analytic_intersection::exact_cone_cone`]
/// reads as an empty section, fail the same way. Whether the result is
/// right depends on the operation and the operand order, which this stage
/// does not know, so each pair is refused as
/// [`AlgoError::IntersectionFailed`] and the boolean never returns a solid
/// built from it.
///
/// The sampled generator interval tells us which side of the tip the face
/// occupies. At far placements, separately stored tips and seam vertices
/// can differ by a few coordinate ulps. Include that uncertainty only when
/// deciding to refuse a pair. It never establishes carrier equivalence.
fn refuse_cones_sharing_an_apex(
    surf_a: &FaceSurface,
    surf_b: &FaceSurface,
    bands: [Option<(f64, f64)>; 2],
    tol: Tolerance,
) -> Result<(), AlgoError> {
    let (FaceSurface::Cone(c1), FaceSurface::Cone(c2)) = (surf_a, surf_b) else {
        return Ok(());
    };
    let placement = |p: Point3| p.x().abs().max(p.y().abs()).max(p.z().abs());
    let storage = 2.0 * f64::EPSILON * placement(c1.apex()).max(placement(c2.apex()));
    let gap = (c2.apex() - c1.apex()).length();
    if !gap.is_finite() || gap > tol.linear + storage {
        return Ok(());
    }
    // Cone projection divides the axial offset by sin(half_angle).
    let nappe = |band: Option<(f64, f64)>, half: f64| {
        let near = tol.linear + storage / half.sin().abs();
        match band {
            Some((lo, hi)) if lo.abs() <= near && hi > near => Some((1.0, hi)),
            Some((lo, hi)) if hi.abs() <= near && lo < -near => Some((-1.0, -lo)),
            _ => None,
        }
    };
    let (Some((n1, r1)), Some((n2, r2))) = (
        nappe(bands[0], c1.half_angle()),
        nappe(bands[1], c2.half_angle()),
    ) else {
        return Ok(());
    };
    // A cosine threshold alone can hide an axis tilt of order sqrt(tol.angular).
    // Also bound the chord between oriented axes and the resulting drift at the rims.
    let tilt = (c1.axis() * n1 - c2.axis() * n2).length();
    let spread = (c1.half_angle() - c2.half_angle()).abs();
    if tilt <= tol.angular
        && gap + (tilt + spread) * r1.max(r2) <= tol.linear
        && crate::builder::same_domain::surfaces_same_domain(surf_a, surf_b, tol).is_some()
    {
        return Ok(());
    }
    Err(AlgoError::IntersectionFailed(
        "cone faces sharing an apex: no section through the apex can be built".into(),
    ))
}

/// Intersect a plane parallel to a cylinder's axis with the cylinder.
///
/// When the plane normal is perpendicular to the cylinder axis the contact is
/// 0 or 2 straight lines running along the axis (not a circle/ellipse). Solve
/// the contact angle(s) `u` from `r·(cos u·(n·X) + sin u·(n·Y)) = d − n·O` and
/// emit each as an axis-parallel `Line` raw curve, with its parameter range
/// trimmed to the two faces' combined AABBs (mirrors `plane_plane_intersection`).
///
/// Returns `Result` to match the other `compute_raw_curves` arms (uniform
/// dispatch); it never actually fails.
#[allow(clippy::unnecessary_wraps)]
fn plane_cylinder_parallel_lines(
    normal: Vec3,
    d: f64,
    cyl: &remus_math::surfaces::CylindricalSurface,
    bbox_a: &Aabb3,
    bbox_b: &Aabb3,
) -> Result<Vec<RawCurve>, AlgoError> {
    let axis = cyl.axis();
    let r = cyl.radius();
    let origin = cyl.origin();
    let x = cyl.x_axis();
    let y = cyl.y_axis();

    // n·P(u,v) = n·O + v·(n·axis) + r·(cos u·(n·X) + sin u·(n·Y)); n·axis ≈ 0.
    let a = normal.dot(x);
    let b = normal.dot(y);
    let n_dot_o = normal.x() * origin.x() + normal.y() * origin.y() + normal.z() * origin.z();
    let amp = a.hypot(b);
    if amp < 1e-12 {
        return Ok(Vec::new());
    }
    // R·cos(u − φ) = C, φ = atan2(b, a), C = (d − n·O) / r.
    let c = (d - n_dot_o) / r;
    let ratio = c / amp;
    // |ratio| > 1: the plane misses the cylinder; |ratio| ≈ 1: tangent (single
    // grazing line that never splits a face — skip).
    if ratio.abs() > 1.0 - 1e-9 {
        return Ok(Vec::new());
    }
    let phi = b.atan2(a);
    let delta = ratio.clamp(-1.0, 1.0).acos();
    let dir = {
        let len = axis.length();
        if len < 1e-12 {
            return Ok(Vec::new());
        }
        axis * (1.0 / len)
    };

    let mut results = Vec::new();
    for u in [phi + delta, phi - delta] {
        // A point on the contact line at v = 0.
        let base = cyl.evaluate(u, 0.0);
        let t_range = trim_t_range_to_aabb(base, dir, bbox_a, bbox_b);
        if (t_range.1 - t_range.0).abs() < 1e-9 {
            continue;
        }
        let p0 = base + dir * t_range.0;
        let p1 = base + dir * t_range.1;
        let bbox = Aabb3 {
            min: Point3::new(p0.x().min(p1.x()), p0.y().min(p1.y()), p0.z().min(p1.z())),
            max: Point3::new(p0.x().max(p1.x()), p0.y().max(p1.y()), p0.z().max(p1.z())),
        };
        results.push(RawCurve {
            curve: EdgeCurve::Line,
            bbox,
            t_range,
            p_start: p0,
            p_end: p1,
        });
    }
    Ok(results)
}

/// Parallel-axis cylinder-cylinder intersection: 0 or 2 straight generator
/// lines, from the 2D circle-circle crossing in the plane perpendicular to
/// the shared axis.
///
/// Returns `None` for a coaxial pair (no transversal crossing exists; the
/// caller falls through to the general analytic path, which already owns
/// coaxial handling). Returns `Some(vec![])` when the circles miss, one
/// contains the other, or they are tangent — a grazing contact line never
/// splits a face (the same convention as `plane_cylinder_parallel_lines`).
fn cylinder_cylinder_parallel_lines(
    c1: &remus_math::surfaces::CylindricalSurface,
    c2: &remus_math::surfaces::CylindricalSurface,
    bbox_a: &Aabb3,
    bbox_b: &Aabb3,
) -> Option<Vec<RawCurve>> {
    let axis = c1.axis();
    let delta = c2.origin() - c1.origin();
    let perp = delta - axis * delta.dot(axis);
    let d = perp.length();
    if d < 1e-8 {
        return None; // Coaxial — the general analytic path owns this.
    }
    let (r1, r2) = (c1.radius(), c2.radius());
    // Tangent bands collapse to a single grazing line that never splits a
    // face; misses and containment have no crossing at all.
    if d > r1 + r2 - 1e-9 || d < (r1 - r2).abs() + 1e-9 {
        return Some(Vec::new());
    }

    let w = perp * (1.0 / d);
    let n = axis.cross(w);
    // Chord geometry of two crossing circles: the radical-line foot sits at
    // `a` along the centre line, the crossings at ±h off it.
    let a_len = (d * d + r1 * r1 - r2 * r2) / (2.0 * d);
    let h_sq = r1.mul_add(r1, -(a_len * a_len));
    if h_sq <= 0.0 {
        return Some(Vec::new());
    }
    let h = h_sq.sqrt();
    let foot = c1.origin() + w * a_len;

    let mut results = Vec::new();
    for base in [foot + n * h, foot - n * h] {
        let t_range = trim_t_range_to_aabb(base, axis, bbox_a, bbox_b);
        if (t_range.1 - t_range.0).abs() < 1e-9 {
            continue;
        }
        let p0 = base + axis * t_range.0;
        let p1 = base + axis * t_range.1;
        let bbox = Aabb3 {
            min: Point3::new(p0.x().min(p1.x()), p0.y().min(p1.y()), p0.z().min(p1.z())),
            max: Point3::new(p0.x().max(p1.x()), p0.y().max(p1.y()), p0.z().max(p1.z())),
        };
        results.push(RawCurve {
            curve: EdgeCurve::Line,
            bbox,
            t_range,
            p_start: p0,
            p_end: p1,
        });
    }
    Some(results)
}

/// Two whole right ruled walls (planar profiles extruded square to their
/// planes, `extrude_preserving_curves`) with parallel axes meet only along
/// the rulings over the crossings of their profiles: emit those exactly as
/// lines over the heights both walls span. `None` leaves the pair to the
/// general NURBS intersection (see [`super::ruled_crossings`]).
#[cfg(not(target_arch = "wasm32"))]
fn parallel_right_wall_rulings(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    tol: Tolerance,
) -> Option<Vec<RawCurve>> {
    let wall_a = super::ruled_crossings::whole_right_wall(topo, fa, tol.linear)?;
    let wall_b = super::ruled_crossings::whole_right_wall(topo, fb, tol.linear)?;
    let rulings =
        super::ruled_crossings::parallel_wall_rulings(&wall_a, &wall_b, 4.0 * tol.linear)?;
    Some(
        rulings
            .into_iter()
            .map(|(p0, p1)| RawCurve {
                curve: EdgeCurve::Line,
                bbox: Aabb3 {
                    min: Point3::new(p0.x().min(p1.x()), p0.y().min(p1.y()), p0.z().min(p1.z())),
                    max: Point3::new(p0.x().max(p1.x()), p0.y().max(p1.y()), p0.z().max(p1.z())),
                },
                t_range: (0.0, (p1 - p0).length()),
                p_start: p0,
                p_end: p1,
            })
            .collect(),
    )
}

/// Two whole right ruled walls whose axes are skew meet along the fitted
/// section of their carriers, cut where either wall's rows cross the other
/// (the crossings phase EF certifies for those row edges) and kept where it
/// lies between both walls' rows (see
/// [`super::ruled_crossings::skew_wall_sections`]). The fit is held to a
/// sixteenth of the linear tolerance from both carriers at its measured
/// points. `None` leaves the pair to the general NURBS intersection.
#[cfg(not(target_arch = "wasm32"))]
fn skew_right_wall_sections(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    tol: Tolerance,
) -> Option<Vec<RawCurve>> {
    let wall_a = super::ruled_crossings::whole_right_wall(topo, fa, tol.linear)?;
    let wall_b = super::ruled_crossings::whole_right_wall(topo, fb, tol.linear)?;
    let pieces = super::ruled_crossings::skew_wall_sections(
        &wall_a,
        &wall_b,
        4.0 * tol.linear,
        tol.linear / 16.0,
    )?;
    Some(
        pieces
            .into_iter()
            .map(|(curve, (a, b))| {
                let p_start = curve.evaluate(a);
                let p_end = curve.evaluate(b);
                RawCurve {
                    bbox: nurbs_curve_bbox(&curve),
                    curve: EdgeCurve::NurbsCurve(curve),
                    t_range: (a, b),
                    p_start,
                    p_end,
                }
            })
            .collect(),
    )
}

/// A planar face square to the rulings of a whole right ruled wall (a cap
/// of a parallel prism) meets the wall in the wall's profile moved to the
/// plane's height, cut to the face: the pieces inside its boundary, ended
/// at the certified crossings that phase EF puts on that boundary (see
/// [`super::ruled_crossings::level_region_sections`]). A plane oblique to
/// the rulings (a cap of a prism standing at an angle) meets it in the
/// profile projected onto the plane along the axis, cut at the rows and the
/// boundary the same way (see
/// [`super::ruled_crossings::oblique_region_sections`]). `fp` must be the
/// planar face and `fw` the wall; `None` leaves the pair to the general
/// intersection, including any boundary edge other than a line or a NURBS
/// curve in the plane.
#[cfg(not(target_arch = "wasm32"))]
fn level_face_wall_sections(
    topo: &Topology,
    fp: FaceId,
    fw: FaceId,
    tol: Tolerance,
) -> Option<Vec<RawCurve>> {
    let face = topo.face(fp).ok()?;
    let FaceSurface::Plane { normal, d } = face.surface() else {
        return None;
    };
    let wall = super::ruled_crossings::whole_right_wall(topo, fw, tol.linear)?;
    let length = normal.length();
    if length.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return None;
    }
    let level = normal.cross(wall.axis).length() <= 1e-12 * length;
    let mut boundary = Vec::new();
    for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oriented in topo.wire(wire_id).ok()?.edges() {
            let edge = topo.edge(oriented.edge()).ok()?;
            match edge.curve() {
                EdgeCurve::Line => {
                    let start = topo.vertex(edge.start()).ok()?.point();
                    let end = topo.vertex(edge.end()).ok()?.point();
                    boundary.push((
                        super::ruled_crossings::segment_curve(start, end)?,
                        (0.0, 1.0),
                    ));
                }
                EdgeCurve::NurbsCurve(curve) => {
                    boundary.push((curve.clone(), edge.strict_domain().ok()?));
                }
                EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => return None,
            }
        }
    }
    let pieces = if level {
        let on_plane = *normal * (*d / (length * length));
        let h = wall
            .axis
            .dot(Vec3::new(on_plane.x(), on_plane.y(), on_plane.z()));
        super::ruled_crossings::level_region_sections(&wall, h, &boundary, 4.0 * tol.linear)?
    } else {
        super::ruled_crossings::oblique_region_sections(
            &wall,
            *normal * (1.0 / length),
            *d / length,
            &boundary,
            4.0 * tol.linear,
        )?
    };
    Some(
        pieces
            .into_iter()
            .map(|(curve, (a, b))| {
                let p_start = curve.evaluate(a);
                let p_end = curve.evaluate(b);
                RawCurve {
                    bbox: nurbs_curve_bbox(&curve),
                    curve: EdgeCurve::NurbsCurve(curve),
                    t_range: (a, b),
                    p_start,
                    p_end,
                }
            })
            .collect(),
    )
}

/// Qualify a complete native frustum wall; partial and edited trims keep the
/// existing intersection path. Read unresolved topology/domains as a decline.
fn complete_cone_band(
    topo: &Topology,
    face_id: FaceId,
    cone: &remus_math::surfaces::ConicalSurface,
    tol: Tolerance,
) -> Option<(f64, f64, f64, f64)> {
    let face = topo.face(face_id).ok()?;
    let wire = topo.wire(face.outer_wire()).ok()?;
    if !face.inner_wires().is_empty() || !wire.is_closed() || wire.edges().len() != 4 {
        return None;
    }
    let mut levels = Vec::new();
    let mut radii = Vec::new();
    let mut rim_vertices = Vec::new();
    let mut seams = Vec::new();
    for oriented in wire.edges() {
        let edge = topo.edge(oriented.edge()).ok()?;
        match edge.curve() {
            EdgeCurve::Circle(circle) => {
                let (lo, hi) = edge.trim()?;
                let delta = circle.center() - cone.apex();
                let axial = delta.dot(cone.axis());
                let radial = delta - cone.axis() * axial;
                let radius = axial * cone.half_angle().cos() / cone.half_angle().sin();
                if edge.start() != edge.end()
                    || ![
                        lo,
                        hi,
                        axial,
                        radius,
                        circle.radius(),
                        radial.length(),
                        circle.normal().cross(cone.axis()).length(),
                    ]
                    .into_iter()
                    .all(f64::is_finite)
                    || (hi - lo - std::f64::consts::TAU).abs() > tol.angular
                    || circle.normal().cross(cone.axis()).length() > tol.angular
                    || radial.length() > tol.linear
                    || axial <= tol.linear
                    || (circle.radius() - radius).abs() > tol.linear
                {
                    return None;
                }
                let point = topo.vertex(edge.start()).ok()?.point();
                let errors = [
                    (circle.evaluate(lo) - point).length(),
                    (circle.evaluate(hi) - point).length(),
                ];
                if errors.into_iter().any(|d| !d.is_finite() || d > tol.linear) {
                    return None;
                }
                levels.push(axial / cone.half_angle().sin());
                radii.push(circle.radius());
                rim_vertices.push(edge.start());
            }
            EdgeCurve::Line => seams.push((oriented.edge(), oriented.is_forward())),
            EdgeCurve::Ellipse(_)
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return None,
        }
    }
    if levels.len() != 2
        || seams.len() != 2
        || seams[0].0 != seams[1].0
        || seams[0].1 == seams[1].1
        || (levels[0] - levels[1]).abs() <= tol.linear
    {
        return None;
    }
    let seam = topo.edge(seams[0].0).ok()?;
    if !rim_vertices.contains(&seam.start())
        || !rim_vertices.contains(&seam.end())
        || seam.start() == seam.end()
    {
        return None;
    }
    let start = topo.vertex(seam.start()).ok()?.point() - cone.apex();
    let end = topo.vertex(seam.end()).ok()?.point() - cone.apex();
    let deviation = start.cross(end).length() / start.length().max(end.length());
    if !deviation.is_finite() || deviation > tol.linear {
        return None;
    }
    Some((
        levels[0].min(levels[1]),
        levels[0].max(levels[1]),
        radii[0].min(radii[1]),
        radii[0].max(radii[1]),
    ))
}

/// Exact rational quadratic section with endpoints on the two complete bands.
/// A generic march stops inside F17's walls, leaving no boundary anchor. The
/// resolved hyperbola's tangent triangle and positive weight represent its
/// entire finite arc exactly; no sample fitting is involved.
fn equal_cone_frustum_section(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    surface_a: &FaceSurface,
    surface_b: &FaceSurface,
    tol: Tolerance,
) -> Result<Option<Vec<RawCurve>>, AlgoError> {
    let (FaceSurface::Cone(first), FaceSurface::Cone(second)) = (surface_a, surface_b) else {
        return Ok(None);
    };
    let Some(hyperbola) =
        analytic_intersection::exact_equal_parallel_cone_hyperbola(first, second, tol)?
    else {
        return Ok(None);
    };
    let (Some(a), Some(b)) = (
        complete_cone_band(topo, fa, first, tol),
        complete_cone_band(topo, fb, second, tol),
    ) else {
        return Ok(None);
    };
    let axis = first.axis();
    let delta = second.apex() - first.apex();
    let along = delta.dot(axis);
    // The downstream slice is qualified for congruent co-height bands.
    // Structural rim-radius identity excludes unequal finite trims; the
    // existing linear tolerance only admits axial placement roundoff.
    // Genuine axially shifted cones retain the established path even though
    // the independent math helper can represent their radical-plane conic.
    if a.2.to_bits() != b.2.to_bits()
        || a.3.to_bits() != b.3.to_bits()
        || !along.is_finite()
        || along.abs() > tol.linear
    {
        return Ok(None);
    }
    let distance = (delta - axis * along).length();
    let (sin, cos) = first.half_angle().sin_cos();
    let coefficient = distance * sin / (2.0 * cos);
    let lower =
        ((a.0 * sin - along * 0.5) / coefficient).max((b.0 * sin + along * 0.5) / coefficient);
    let upper =
        ((a.1 * sin - along * 0.5) / coefficient).min((b.1 * sin + along * 0.5) / coefficient);
    // This bounded family includes the smooth turn in both face interiors.
    // Other windows, tangencies and near-degenerate ranges retain the old path.
    if ![lower, upper].into_iter().all(f64::is_finite) || lower >= 1.0 || upper <= 1.0 {
        return Ok(None);
    }
    let limit = upper.acosh();
    let weight = limit.cosh();
    let controls = vec![
        hyperbola.evaluate(-limit),
        hyperbola.tangent_intersection(-limit, limit),
        hyperbola.evaluate(limit),
    ];
    if !weight.is_finite()
        || controls
            .iter()
            .any(|p| ![p.x(), p.y(), p.z()].into_iter().all(f64::is_finite))
    {
        return Ok(None);
    }
    let bbox = Aabb3::try_from_points(controls.iter().copied())
        .ok_or_else(|| AlgoError::IntersectionFailed("empty exact cone section hull".into()))?;
    let curve = remus_math::nurbs::curve::NurbsCurve::new(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        controls,
        vec![1.0, weight, 1.0],
    )?;
    // Keep the conic distinct from the rim span with the same endpoints.
    // Exact knot insertion also exposes its turn as a shared section vertex.
    let (left, right) = remus_math::nurbs::knot_ops::curve_split(&curve, 0.5)?;
    Ok(Some(
        [left, right]
            .into_iter()
            .map(|curve| {
                let t_range = curve.domain();
                RawCurve {
                    p_start: curve.evaluate(t_range.0),
                    p_end: curve.evaluate(t_range.1),
                    curve: EdgeCurve::NurbsCurve(curve),
                    bbox,
                    t_range,
                }
            })
            .collect(),
    ))
}

/// Analytic-analytic surface intersection using marching.
fn analytic_analytic_intersection(
    a: &analytic_intersection::AnalyticSurface<'_>,
    b: &analytic_intersection::AnalyticSurface<'_>,
    hint_a: analytic_intersection::VRangeHint,
    hint_b: analytic_intersection::VRangeHint,
) -> Result<Vec<RawCurve>, AlgoError> {
    let isect_curves =
        analytic_intersection::intersect_analytic_analytic_hinted(*a, *b, 32, hint_a, hint_b)?;

    let mut results = Vec::new();
    for ic in isect_curves {
        let domain = ic.curve.domain();
        let bbox = nurbs_curve_bbox(&ic.curve);
        let p_start = ParametricCurve::evaluate(&ic.curve, domain.0);
        let p_end = ParametricCurve::evaluate(&ic.curve, domain.1);
        results.push(RawCurve {
            curve: EdgeCurve::NurbsCurve(ic.curve),
            bbox,
            t_range: domain,
            p_start,
            p_end,
        });
    }

    Ok(results)
}

/// Carry a ruled cap's stored boundary representation and span into its section.
/// Coefficient identity certifies the carrier; endpoint projection cannot recover
/// the parameter authority of a trimmed or reversed profile.
#[allow(clippy::too_many_arguments)]
fn restrict_exact_ruled_cap_spans(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    surf_a: &FaceSurface,
    surf_b: &FaceSurface,
    raw_curves: Vec<RawCurve>,
    tol: Tolerance,
) -> Result<Vec<RawCurve>, AlgoError> {
    if raw_curves.is_empty() {
        return Ok(raw_curves);
    }
    let (normal, d, surface, face) =
        if let (FaceSurface::Plane { normal, d }, FaceSurface::Nurbs(surface)) = (surf_a, surf_b) {
            (*normal, *d, surface, fb)
        } else if let (FaceSurface::Nurbs(surface), FaceSurface::Plane { normal, d }) =
            (surf_a, surf_b)
        {
            (*normal, *d, surface, fa)
        } else {
            return Ok(raw_curves);
        };
    let exact = match exact_ruled_plane_section(normal, d, surface, tol)? {
        Some(exact) => exact,
        None => match exact_boundary_plane_section(normal, d, surface, tol)? {
            Some(exact) => exact,
            None => return Ok(raw_curves),
        },
    };
    let Some(section) = exact.first() else {
        return Ok(raw_curves);
    };
    let EdgeCurve::NurbsCurve(expected) = &section.curve else {
        return Ok(raw_curves);
    };
    let edges = remus_topology::explorer::face_edges(topo, face)?;
    let mut out = Vec::new();
    for raw in raw_curves {
        if !matches!(&raw.curve, EdgeCurve::NurbsCurve(curve) if curve == expected) {
            out.push(raw);
            continue;
        }
        let mut spans = Vec::new();
        for &eid in &edges {
            let edge = topo.edge(eid)?;
            let EdgeCurve::NurbsCurve(boundary) = edge.curve() else {
                continue;
            };
            if boundary != expected && *boundary != expected.reversed() {
                continue;
            }
            let span = super::helpers::authoritative_edge_domain(edge, eid, "ruled cap section")?;
            let span = (span.0.min(span.1), span.0.max(span.1));
            let candidate = RawCurve {
                curve: edge.curve().clone(),
                t_range: span,
                p_start: boundary.evaluate(span.0),
                p_end: boundary.evaluate(span.1),
                bbox: boundary.aabb(),
            };
            if !spans.iter().any(|other: &RawCurve| {
                matches!(&other.curve, EdgeCurve::NurbsCurve(curve) if curve == boundary)
                    && other.t_range == span
            }) {
                spans.push(candidate);
            }
        }
        if spans.is_empty() {
            out.push(raw);
        } else {
            out.extend(spans);
        }
    }
    Ok(out)
}

/// A cylinder face ending on a plane perpendicular to its axis meets that
/// plane only along its own boundary arcs there. The coaxial circle the pair
/// computes, clipped to the face's angular extent, is wider wherever the face
/// is not a straight band: a twisted gear's root land is a helical strip whose
/// angular extent over its height overshoots its end arc. Replace the circle
/// with the face's boundary arcs in the plane.
fn restrict_cylinder_end_cap_spans(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    surf_a: &FaceSurface,
    surf_b: &FaceSurface,
    raw_curves: Vec<RawCurve>,
    tol: Tolerance,
) -> Result<Vec<RawCurve>, AlgoError> {
    if raw_curves.is_empty() {
        return Ok(raw_curves);
    }
    let (normal, d, cylinder, face) =
        if let (FaceSurface::Plane { normal, d }, FaceSurface::Cylinder(c)) = (surf_a, surf_b) {
            (*normal, *d, c, fb)
        } else if let (FaceSurface::Cylinder(c), FaceSurface::Plane { normal, d }) =
            (surf_a, surf_b)
        {
            (*normal, *d, c, fa)
        } else {
            return Ok(raw_curves);
        };
    if normal.cross(cylinder.axis()).length() > tol.angular.max(1e-12) {
        return Ok(raw_curves);
    }
    let distance = |p: Point3| normal.dot(Vec3::new(p.x(), p.y(), p.z())) - d;
    let edges = remus_topology::explorer::face_edges(topo, face)?;
    // Lines on a cylinder are generators and circles on it are parallels, so
    // a face bounded only by those is a straight band: its clipped circle is
    // already its end arc, and the general path keeps handling it.
    let mut curved_boundary = false;
    for &eid in &edges {
        curved_boundary |= !matches!(
            topo.edge(eid)?.curve(),
            EdgeCurve::Line | EdgeCurve::Circle(_)
        );
    }
    if !curved_boundary {
        return Ok(raw_curves);
    }
    // The whole face on one side of the plane: every edge sampled, so a
    // helical boundary bowing across the plane is caught.
    let mut side = 0.0_f64;
    let mut in_plane = Vec::new();
    for &eid in &edges {
        let edge = topo.edge(eid)?;
        let (t0, t1) = super::helpers::authoritative_edge_domain(edge, eid, "cylinder end cap")?;
        let (s3, e3) = (
            topo.vertex(edge.start())?.point(),
            topo.vertex(edge.end())?.point(),
        );
        let mut all_on = true;
        for k in 0..=16 {
            let t = t0 + (t1 - t0) * f64::from(k) / 16.0;
            let h = distance(edge.curve().evaluate_with_endpoints(t, s3, e3));
            if h.abs() <= tol.linear {
                continue;
            }
            all_on = false;
            if h * side < 0.0 {
                return Ok(raw_curves);
            }
            side = h;
        }
        if all_on && matches!(edge.curve(), EdgeCurve::Circle(_)) {
            in_plane.push((eid, (t0.min(t1), t0.max(t1)), s3, e3));
        }
    }
    if in_plane.is_empty() || side == 0.0 {
        return Ok(raw_curves);
    }
    let coaxial_circle = |raw: &RawCurve| {
        matches!(&raw.curve, EdgeCurve::Circle(c)
            if (c.radius() - cylinder.radius()).abs() <= tol.linear
                && distance(c.center()).abs() <= tol.linear)
    };
    if !raw_curves.iter().any(coaxial_circle) {
        return Ok(raw_curves);
    }
    let mut out: Vec<RawCurve> = raw_curves
        .into_iter()
        .filter(|raw| !coaxial_circle(raw))
        .collect();
    for (eid, span, s3, e3) in in_plane {
        let edge = topo.edge(eid)?;
        let EdgeCurve::Circle(circle) = edge.curve() else {
            continue;
        };
        out.push(RawCurve {
            curve: edge.curve().clone(),
            t_range: span,
            p_start: s3,
            p_end: e3,
            bbox: circle_bbox(circle),
        });
    }
    Ok(out)
}

/// A planar profile translated along the linear u direction has an exact
/// constant-u section. Certify the two rows algebraically, then interpolate
/// their control points instead of marching a zero crossing at a cap seam.
/// Equal paired weights make the extrusion parameter affine even for a
/// rational profile. Other surfaces retain the general intersection path.
#[allow(clippy::float_cmp)] // Knot and weight identity is an algebraic precondition.
#[cfg_attr(target_arch = "wasm32", inline(never))]
fn exact_ruled_plane_section(
    normal: Vec3,
    d: f64,
    surface: &remus_math::nurbs::surface::NurbsSurface,
    tol: Tolerance,
) -> Result<Option<Vec<RawCurve>>, AlgoError> {
    let points = surface.control_points();
    let weights = surface.weights();
    if surface.degree_u() != 1 || points.len() != 2 || weights[0] != weights[1] {
        return Ok(None);
    }
    let knots = surface.knots_u();
    if knots.len() != 4 || knots[0] != knots[1] || knots[2] != knots[3] {
        return Ok(None);
    }
    let origin = Point3::new(0.0, 0.0, 0.0);
    let distance = |p: Point3| normal.dot(p - origin) - d;
    let h0 = distance(points[0][0]);
    let h1 = distance(points[1][0]);
    let scale = points.iter().flatten().fold(d.abs().max(1.0), |s, p| {
        s.max(p.x().abs()).max(p.y().abs()).max(p.z().abs())
    });
    let roundoff = (32.0 * f64::EPSILON * scale).min(tol.linear);
    if points[0]
        .iter()
        .any(|&p| (distance(p) - h0).abs() > roundoff)
        || points[1]
            .iter()
            .any(|&p| (distance(p) - h1).abs() > roundoff)
        || (h1 - h0).abs() <= roundoff
    {
        return Ok(None);
    }
    let fraction = -h0 / (h1 - h0);
    if fraction < -roundoff / (h1 - h0).abs() || fraction > 1.0 + roundoff / (h1 - h0).abs() {
        return Ok(Some(Vec::new()));
    }
    let control_points: Vec<Point3> = if h0.abs() <= roundoff {
        points[0].clone()
    } else if h1.abs() <= roundoff {
        points[1].clone()
    } else {
        points[0]
            .iter()
            .zip(&points[1])
            .map(|(&a, &b)| a + (b - a) * fraction)
            .collect()
    };
    // Positive weights keep the whole rational trace inside this hull;
    // certify the final rounded coefficients against the original plane.
    if control_points
        .iter()
        .any(|&p| distance(p).abs() > tol.linear)
    {
        return Ok(None);
    }
    let curve = remus_math::nurbs::curve::NurbsCurve::new(
        surface.degree_v(),
        surface.knots_v().to_vec(),
        control_points,
        weights[0].clone(),
    )?;
    let domain = curve.domain();
    Ok(Some(vec![RawCurve {
        bbox: curve.aabb(),
        p_start: curve.evaluate(domain.0),
        p_end: curve.evaluate(domain.1),
        t_range: domain,
        curve: EdgeCurve::NurbsCurve(curve),
    }]))
}

/// A wall ruled between two offsets of a cylinder or cone, every ruling
/// crossing the offset-zero surface, meets that surface along one iso-curve.
///
/// A region wrapped onto a cylinder or cone (`remus-operations` `wrap`) has
/// side walls ruled between its edge's wrap at an inner and an outer offset,
/// fitted at the same parameters. The exact wrapped curve is linear in the
/// offset, so the ruling through a parameter meets the surface itself where
/// the interpolation reaches offset zero, at one fraction `v*` shared by
/// every ruling: the section is the iso-curve `S(·, v*)`, whose control
/// points interpolate the two rows. Marching it instead stops at the loop's
/// turning points and leaves an open fragment, so no face split closes.
///
/// Sampled rulings nominate `v*`. The whole-span certificate then proves one
/// crossing per ruling and bounds its displacement from the emitted curve.
/// An undecided wall uses the general intersection.
#[allow(clippy::float_cmp)] // Knot and weight identity is an algebraic precondition.
#[cfg_attr(target_arch = "wasm32", inline(never))]
fn exact_ruled_offset_section(
    analytic: &FaceSurface,
    surface: &remus_math::nurbs::surface::NurbsSurface,
    context: &OperationContext,
) -> Result<Option<Vec<RawCurve>>, AlgoError> {
    let tol = context.tolerance;
    let points = surface.control_points();
    let weights = surface.weights();
    let knots_v = surface.knots_v();
    if surface.degree_v() != 1
        || knots_v.len() != 4
        || knots_v[0] != knots_v[1]
        || knots_v[2] != knots_v[3]
        || points.len() < 2
        || points.iter().any(|row| row.len() != 2)
        || weights.iter().any(|row| row.len() != 2 || row[0] != row[1])
    {
        return Ok(None);
    }
    // Signed distance to the surface, positive outside, exact on the
    // surface and first-order exact beside it.
    // `reach`: how far a point is from the carrier's own frame (the axis,
    // or the apex), so the scale below does not grow with translation.
    #[allow(clippy::type_complexity)]
    let (offset, reach): (Box<dyn Fn(Point3) -> f64>, Box<dyn Fn(Point3) -> f64>) = match analytic {
        FaceSurface::Cylinder(c) => {
            let (origin, axis, radius) = (c.origin(), c.axis(), c.radius());
            let radial = move |p: Point3| {
                let to = p - origin;
                (to - axis * axis.dot(to)).length()
            };
            (Box::new(move |p| radial(p) - radius), Box::new(radial))
        }
        FaceSurface::Cone(c) => {
            let (apex, axis) = (c.apex(), c.axis());
            let (sin_a, cos_a) = c.half_angle().sin_cos();
            (
                Box::new(move |p: Point3| {
                    let to = p - apex;
                    let h = axis.dot(to);
                    (to - axis * h).length() * sin_a - h * cos_a
                }),
                Box::new(move |p: Point3| (p - apex).length()),
            )
        }
        // B24: exhaustive over `FaceSurface` — only a cylinder or cone is
        // the carrier a wrapped wall is ruled across.
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => return Ok(None),
    };
    // The wrap certifies its fits within 1e-7 of its own scale (its radius
    // and extent); allow a few. Measured from the carrier's frame and the
    // net's own size, never from the world origin, so a translated pair
    // gets the same band.
    let net = surface.aabb();
    let scale = points
        .iter()
        .flatten()
        .fold((net.max - net.min).length().max(1.0), |s, &p| {
            s.max(reach(p))
        });
    let band = (8e-7 * scale).max(4.0 * tol.linear);
    let (v0, v1) = surface.domain_v();
    let (u0, u1) = surface.domain_u();
    let inside_at_start = offset(surface.evaluate(u0, v0)) < 0.0;
    let mut fractions = Vec::new();
    let mut longest = 0.0_f64;
    // A small grid only nominates a fraction. The certificate below visits
    // every knot span, including those shorter than the sample spacing.
    for k in 0..=8 {
        let u = (u1 - u0).mul_add(f64::from(k) / 8.0, u0);
        let (a, b) = (surface.evaluate(u, v0), surface.evaluate(u, v1));
        let (ga, gb) = (offset(a), offset(b));
        if !(ga.abs() > band && gb.abs() > band && ga * gb < 0.0 && (ga < 0.0) == inside_at_start) {
            return Ok(None);
        }
        longest = longest.max((b - a).length());
        // The ruling is straight: bisect the offset along it.
        let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
        for _ in 0..64 {
            let mid = 0.5 * (lo + hi);
            let g = offset(a + (b - a) * mid);
            if (g < 0.0) == (ga < 0.0) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        fractions.push(0.5 * (lo + hi));
    }
    let mut sorted = fractions.clone();
    sorted.compact_sort_by(f64::total_cmp);
    let fraction = sorted[sorted.len() / 2];
    if fractions
        .iter()
        .any(|&f| (f - fraction).abs() * longest > band)
    {
        return Ok(None);
    }
    let control_points: Vec<Point3> = points
        .iter()
        .map(|row| row[0] + (row[1] - row[0]) * fraction)
        .collect();
    let curve_weights: Vec<f64> = weights.iter().map(|row| row[0]).collect();
    let make_curve = |points| {
        remus_math::nurbs::curve::NurbsCurve::new(
            surface.degree_u(),
            surface.knots_u().to_vec(),
            points,
            curve_weights.clone(),
        )
    };
    let curve = make_curve(control_points)?;
    let i = usize::from(!inside_at_start);
    let inside = make_curve(points.iter().map(|row| row[i]).collect())?;
    let outside = make_curve(points.iter().map(|row| row[1 - i]).collect())?;
    let Some(carrier) = analytic.as_analytic() else {
        return Ok(None);
    };
    let from_inside = if inside_at_start {
        fraction
    } else {
        1.0 - fraction
    };
    match certify_ruled_offset_section(
        &inside,
        &outside,
        &curve,
        carrier,
        from_inside,
        band,
        context,
    ) {
        Ok(true) => {}
        Err(ReuseError::Math(error)) => return Err(error.into()),
        _ => return Ok(None),
    }
    let domain = curve.domain();
    Ok(Some(vec![RawCurve {
        bbox: curve.aabb(),
        p_start: curve.evaluate(domain.0),
        p_end: curve.evaluate(domain.1),
        t_range: domain,
        curve: EdgeCurve::NurbsCurve(curve),
    }]))
}

/// A surface touching a plane only along one boundary: a twisted extrusion's
/// flank against the cap plane at either end. When a boundary row (or column)
/// of the control net lies in the plane and every other control point lies
/// strictly on one side, positive weights keep every interior point off the
/// plane, so the section is exactly that boundary iso-curve. Marching it
/// instead gives an approximate copy that never links to the face's own
/// boundary edge.
#[allow(clippy::float_cmp)] // Knot clamping is an algebraic precondition.
#[cfg_attr(target_arch = "wasm32", inline(never))]
fn exact_boundary_plane_section(
    normal: Vec3,
    d: f64,
    surface: &remus_math::nurbs::surface::NurbsSurface,
    tol: Tolerance,
) -> Result<Option<Vec<RawCurve>>, AlgoError> {
    let points = surface.control_points();
    let weights = surface.weights();
    let (Some(first_row), Some(last_row)) = (points.first(), points.last()) else {
        return Ok(None);
    };
    if points.len() < 2 || first_row.len() < 2 {
        return Ok(None);
    }
    let origin = Point3::new(0.0, 0.0, 0.0);
    let distance = |p: Point3| normal.dot(p - origin) - d;
    let scale = points.iter().flatten().fold(d.abs().max(1.0), |s, p| {
        s.max(p.x().abs()).max(p.y().abs()).max(p.z().abs())
    });
    let roundoff = (32.0 * f64::EPSILON * scale).min(tol.linear);
    let clamped = |knots: &[f64], degree: usize| {
        knots.len() > 2 * degree + 1
            && knots[..=degree].iter().all(|&k| k == knots[0])
            && knots[knots.len() - degree - 1..]
                .iter()
                .all(|&k| k == knots[knots.len() - 1])
    };
    let (rows, cols) = (points.len(), first_row.len());
    // (is a row, index): rows run along v, columns along u.
    let boundaries = [(true, 0), (true, rows - 1), (false, 0), (false, cols - 1)];
    for (is_row, index) in boundaries {
        let on_boundary = |i: usize, j: usize| if is_row { i == index } else { j == index };
        let (degree_across, knots_across) = if is_row {
            (surface.degree_u(), surface.knots_u())
        } else {
            (surface.degree_v(), surface.knots_v())
        };
        if !clamped(knots_across, degree_across) {
            continue;
        }
        let mut side = 0.0_f64;
        let mut certified = true;
        for (i, row) in points.iter().enumerate() {
            for (j, &p) in row.iter().enumerate() {
                let h = distance(p);
                if on_boundary(i, j) {
                    certified &= h.abs() <= roundoff;
                } else if h.abs() <= roundoff || h * side < 0.0 {
                    certified = false;
                } else {
                    side = h;
                }
            }
        }
        if !certified {
            continue;
        }
        let (control_points, curve_weights, degree, knots) = if is_row {
            (
                points[index].clone(),
                weights[index].clone(),
                surface.degree_v(),
                surface.knots_v().to_vec(),
            )
        } else {
            (
                points.iter().map(|row| row[index]).collect(),
                weights.iter().map(|row| row[index]).collect(),
                surface.degree_u(),
                surface.knots_u().to_vec(),
            )
        };
        let curve = remus_math::nurbs::curve::NurbsCurve::new(
            degree,
            knots,
            control_points,
            curve_weights,
        )?;
        let domain = curve.domain();
        return Ok(Some(vec![RawCurve {
            bbox: curve.aabb(),
            p_start: curve.evaluate(domain.0),
            p_end: curve.evaluate(domain.1),
            t_range: domain,
            curve: EdgeCurve::NurbsCurve(curve),
        }]));
    }
    let _ = last_row;
    Ok(None)
}

/// General plane-NURBS intersection when no algebraic section is qualified.
fn plane_nurbs_intersection(
    normal: Vec3,
    d: f64,
    nurbs: &remus_math::nurbs::surface::NurbsSurface,
) -> Result<Vec<RawCurve>, AlgoError> {
    // Seed every knot span, not a fixed square grid: a face of many spans in
    // one direction (a helical sweep side over every turn) otherwise gets
    // under one sample a span and its sections chain into fragments.
    let (samples_u, samples_v) = nurbs_isect::span_adaptive_samples(nurbs, NURBS_SAMPLES);
    let isect_curves =
        nurbs_isect::intersect_plane_nurbs_grid(nurbs, normal, d, samples_u, samples_v)?;

    let mut results = Vec::new();
    for ic in isect_curves {
        let domain = ic.curve.domain();
        let bbox = nurbs_curve_bbox(&ic.curve);
        let p_start = ParametricCurve::evaluate(&ic.curve, domain.0);
        let p_end = ParametricCurve::evaluate(&ic.curve, domain.1);
        results.push(RawCurve {
            curve: EdgeCurve::NurbsCurve(ic.curve),
            bbox,
            t_range: domain,
            p_start,
            p_end,
        });
    }

    Ok(results)
}

/// NURBS-NURBS intersection.
/// Analytic (non-plane) × NURBS face pair: convert the analytic side to its
/// NURBS form and run the NURBS-NURBS marcher.
///
/// This arm historically returned `Ok(vec![])` with a "deferred to later
/// phases" comment — but no later phase existed, so any boolean touching a
/// blend band against a curved analytic wall silently skipped face splitting
/// and misbuilt (or leaned on the operations-layer mesh fallback to notice).
/// A genuine attempt is strictly better on both sides: pairs that truly
/// intersect now split, and pairs that do not still return empty from a real
/// computation rather than from a stub. Cylinder conversion is exact
/// (rational); cone/sphere/torus conversions are sampled fits, in line with
/// every other non-plane pair in this table, whose curves are already
/// marched approximations. When a cylinder/cone face has no recoverable
/// v-range the pair is refused by name instead of silently unsplit.
fn analytic_nurbs_intersection(
    analytic: &FaceSurface,
    v_range: Option<(f64, f64)>,
    nurbs: &remus_math::nurbs::surface::NurbsSurface,
    context: &OperationContext,
) -> Result<Vec<RawCurve>, AlgoError> {
    // The wire-derived v-range under-covers curved faces slightly (5 samples
    // per edge); pad it so the marcher sees the whole face. Overshoot is
    // harmless — raw curves are trimmed against face boundaries downstream.
    let padded = v_range.map(|(a, b)| {
        let (v0, v1) = if a <= b { (a, b) } else { (b, a) };
        let margin = ((v1 - v0) * 0.1).max(1e-9);
        (v0 - margin, v1 + margin)
    });
    let bounded = |kind: &'static str| {
        padded.ok_or_else(|| {
            AlgoError::IntersectionFailed(format!(
                "analytic-NURBS pair: no recoverable v-range for the {kind} face"
            ))
        })
    };
    let converted = match analytic {
        FaceSurface::Cylinder(c) => {
            let (v0, v1) = bounded("cylinder")?;
            let converted = c.to_nurbs(v0, v1)?;
            if nurbs_net_clear_of_cylinder(c, nurbs) {
                crate::perf::bump_ff_cylinder_nurbs_cleared();
                return Ok(Vec::new());
            }
            crate::perf::bump_ff_cylinder_nurbs_march();
            converted
        }
        FaceSurface::Cone(c) => {
            let (v0, v1) = bounded("cone")?;
            c.to_nurbs(v0, v1)?
        }
        FaceSurface::Sphere(s) => s.to_nurbs()?,
        FaceSurface::Torus(t) => t.to_nurbs()?,
        // Plane and Nurbs never reach this helper: planes match earlier arms
        // and `as_analytic()` is None for Nurbs.
        FaceSurface::Plane { .. } | FaceSurface::Nurbs(_) => {
            return Err(AlgoError::IntersectionFailed(
                "analytic-NURBS pair: unexpected surface variant".to_string(),
            ));
        }
    };
    nurbs_nurbs_intersection(&converted, nurbs, context)
}

/// Distance from a cylinder's carrier past which a NURBS control net is
/// taken to be clear of it.
///
/// The marcher reports a section only from a seed where the two surfaces
/// come within `1e-5` of each other (its Newton refinement accepts a
/// residual under `1e-6`, or ten times that after its last iteration) and
/// merges seeds closer than `1e-4`; this is a hundred and ten times those.
/// Its grid search's `0.1` proximity threshold only picks Newton starts and
/// accepts nothing.
const CARRIER_CLEARANCE: f64 = 1e-3;

/// Whether every point of `nurbs` lies more than [`CARRIER_CLEARANCE`] from
/// the infinite cylinder `cylinder`, so no face on either carrier can meet a
/// face on the other and the marcher would return no curve.
///
/// A surface with positive weights lies in the convex hull of its control
/// net, so a convex region clear of the carrier that holds the whole net
/// holds the surface: the coaxial solid cylinder of radius
/// `r - clearance`, or a half-space whose boundary plane is parallel to the
/// axis and `r + clearance` from it. Anything else (a net wrapping the
/// axis, a non-positive weight, a non-finite point) is not cleared and the
/// pair runs the marcher as before.
fn nurbs_net_clear_of_cylinder(
    cylinder: &remus_math::surfaces::CylindricalSurface,
    nurbs: &remus_math::nurbs::surface::NurbsSurface,
) -> bool {
    let (origin, axis, radius) = (cylinder.origin(), cylinder.axis(), cylinder.radius());
    if nurbs
        .weights()
        .iter()
        .flatten()
        .any(|&w| !(w.is_finite() && w > 0.0))
        || (axis.length() - 1.0).abs() > 1e-12
    {
        return false;
    }
    // Radial offsets of the net from the axis, with their largest length
    // and the largest coordinate magnitude involved.
    let world = Point3::new(0.0, 0.0, 0.0);
    let mut radials = Vec::new();
    let mut farthest = 0.0_f64;
    let mut magnitude = (origin - world).length() + radius;
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    for &point in nurbs.control_points().iter().flatten() {
        let offset = point - origin;
        let radial = offset - axis * offset.dot(axis);
        let distance = (point - world).length();
        if !distance.is_finite() {
            return false;
        }
        farthest = farthest.max(radial.length());
        magnitude = magnitude.max(distance);
        sum += radial;
        radials.push(radial);
    }
    if radials.is_empty() || !magnitude.is_finite() {
        return false;
    }
    // The relative term keeps rounding in the offsets (a few ulps of the
    // coordinates) far below the clearance at any distance from the origin.
    let clearance = CARRIER_CLEARANCE.max(1e-9 * magnitude);
    if farthest <= radius - clearance {
        return true;
    }
    let Ok(direction) = sum.normalize() else {
        return false;
    };
    radials
        .iter()
        .all(|radial| radial.dot(direction) >= radius + clearance)
}

fn nurbs_nurbs_intersection(
    na: &remus_math::nurbs::surface::NurbsSurface,
    nb: &remus_math::nurbs::surface::NurbsSurface,
    context: &OperationContext,
) -> Result<Vec<RawCurve>, AlgoError> {
    // Seeds come from Bezier subdivision, one patch per knot span pair, so
    // a face of many spans is already seeded span by span. `NURBS_SAMPLES`
    // sizes only the grid fallback that runs when subdivision finds nothing;
    // that scan compares every sample pair, so it is not grown per span.
    let isect_curves = nurbs_isect::intersect_nurbs_nurbs_with_context(
        na,
        nb,
        NURBS_SAMPLES,
        NURBS_MARCH_STEP,
        context,
    )?;

    let mut results = Vec::new();
    for ic in isect_curves {
        let domain = ic.curve.domain();
        let bbox = nurbs_curve_bbox(&ic.curve);
        let p_start = ParametricCurve::evaluate(&ic.curve, domain.0);
        let p_end = ParametricCurve::evaluate(&ic.curve, domain.1);
        results.push(RawCurve {
            curve: EdgeCurve::NurbsCurve(ic.curve),
            bbox,
            t_range: domain,
            p_start,
            p_end,
        });
    }

    Ok(results)
}

/// Compute AABB for a circle.
fn circle_bbox(circle: &remus_math::curves::Circle3D) -> Aabb3 {
    let n = 16;
    let points: Vec<Point3> = (0..=n)
        .map(|i| {
            let t = std::f64::consts::TAU * (i as f64 / n as f64);
            ParametricCurve::evaluate(circle, t)
        })
        .collect();
    Aabb3::from_points(points)
}

/// The points of the circle arc `[t0, t1]` that attain an extreme world
/// coordinate on some axis.
///
/// With `P(t) = c + r(cos t u + sin t v)`, coordinate `k` is extreme at
/// `t = atan2(v_k, u_k)` (maximum) and that angle plus π (minimum). Each such
/// angle inside the trimmed arc is returned; together with the arc endpoints
/// they give the arc's exact axis-aligned bounds.
fn circle_arc_axis_extrema(circle: &remus_math::curves::Circle3D, t0: f64, t1: f64) -> Vec<Point3> {
    use std::f64::consts::{PI, TAU};
    let span = (t1 - t0).abs();
    let start = t0.min(t1);
    let (u, v) = (circle.u_axis(), circle.v_axis());
    let mut out = Vec::new();
    for (uk, vk) in [(u.x(), v.x()), (u.y(), v.y()), (u.z(), v.z())] {
        // A constant coordinate gives an arbitrary angle; the point is still
        // on the arc's circle, so it never widens the box past the arc.
        let peak = vk.atan2(uk);
        for t in [peak, peak + PI] {
            if span >= TAU || (t - start).rem_euclid(TAU) <= span {
                out.push(circle.evaluate(t));
            }
        }
    }
    out
}

/// Compute AABB for an ellipse.
fn ellipse_bbox(ellipse: &remus_math::curves::Ellipse3D) -> Aabb3 {
    let n = 16;
    let points: Vec<Point3> = (0..=n)
        .map(|i| {
            let t = std::f64::consts::TAU * (i as f64 / n as f64);
            ParametricCurve::evaluate(ellipse, t)
        })
        .collect();
    Aabb3::from_points(points)
}

/// Find an existing vertex on a face's boundary within tolerance of a point.
///
/// Iterates the face's outer and inner wire vertices and returns the first
/// one within `tol.linear` of `point`. This implements the "PutPavesOnCurve"
/// vertex snapping: intersection curve endpoints at face boundaries reuse
/// the face's existing boundary vertices instead of creating duplicates.
/// Inner wires matter as much as the outer one — an intersection curve
/// ending on a hole boundary would otherwise mint a duplicate vertex within
/// tolerance of the existing one.
fn find_nearby_face_vertex(
    topo: &Topology,
    face_id: FaceId,
    point: Point3,
    tol: Tolerance,
) -> Option<remus_topology::vertex::VertexId> {
    let face = topo.face(face_id).ok()?;
    let wires: Vec<remus_topology::wire::WireId> = std::iter::once(face.outer_wire())
        .chain(face.inner_wires().iter().copied())
        .collect();
    for wid in wires {
        let wire = topo.wire(wid).ok()?;
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge()).ok()?;
            for &vid in &[edge.start(), edge.end()] {
                let vpt = topo.vertex(vid).ok()?.point();
                if (vpt - point).length() < tol.linear {
                    return Some(vid);
                }
            }
        }
    }
    None
}

/// Find an existing boundary vertex of either face that lies on a closed
/// section curve, returning the vertex, its curve parameter, and its 3D
/// position.
///
/// Scans the outer and inner wires of both faces and returns the first
/// vertex whose distance to the curve is within `tol.linear`. Only
/// analytic closed curves (Circle, Ellipse) are supported.
fn find_boundary_vertex_on_curve(
    topo: &Topology,
    face_a: FaceId,
    face_b: FaceId,
    curve: &EdgeCurve,
    tol: Tolerance,
) -> Option<(remus_topology::vertex::VertexId, f64, Point3)> {
    let project_eval = |p: Point3| -> Option<(f64, Point3)> {
        match curve {
            EdgeCurve::Circle(c) => {
                let t = c.project(p);
                Some((t, c.evaluate(t)))
            }
            EdgeCurve::Ellipse(e) => {
                let t = e.project(p);
                Some((t, e.evaluate(t)))
            }
            // Hyperbola and parabola are unreachable:
            // `gfa::reject_unsupported_curves` refuses them at the entry point.
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => None,
        }
    };

    for fid in [face_a, face_b] {
        let Ok(face) = topo.face(fid) else {
            continue;
        };
        let wires: Vec<remus_topology::wire::WireId> = std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .collect();
        for wid in wires {
            let Ok(wire) = topo.wire(wid) else {
                continue;
            };
            for oe in wire.edges() {
                let Ok(edge) = topo.edge(oe.edge()) else {
                    continue;
                };
                for vid in [edge.start(), edge.end()] {
                    let Ok(v) = topo.vertex(vid) else {
                        continue;
                    };
                    let p = v.point();
                    let (t, foot) = project_eval(p)?;
                    if (foot - p).length() < tol.linear {
                        return Some((vid, t, p));
                    }
                }
            }
        }
    }
    None
}

/// Check whether a closed section circle properly crosses any boundary
/// edge (outer or inner wire) of either face.
///
/// Line boundary edges count via segment intersection, ignoring hits at
/// the segment endpoints (a seam line legitimately starts on the circle).
/// Circle boundary edges count via the coplanar circle-circle relation:
/// two distinct coplanar circles cross when the in-plane center distance
/// lies strictly between `|r1 - r2|` and `r1 + r2`. Other curve types are
/// not checked.
fn closed_circle_crosses_face_boundaries(
    topo: &Topology,
    face_a: FaceId,
    face_b: FaceId,
    circle: &remus_math::curves::Circle3D,
    tol: Tolerance,
) -> bool {
    for fid in [face_a, face_b] {
        let Ok(face) = topo.face(fid) else {
            continue;
        };
        let wires: Vec<remus_topology::wire::WireId> = std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .collect();
        for wid in wires {
            let Ok(wire) = topo.wire(wid) else {
                continue;
            };
            for oe in wire.edges() {
                let Ok(edge) = topo.edge(oe.edge()) else {
                    continue;
                };
                match edge.curve() {
                    EdgeCurve::Line => {
                        let (Ok(sv), Ok(ev)) = (topo.vertex(edge.start()), topo.vertex(edge.end()))
                        else {
                            continue;
                        };
                        let (sp, ep) = (sv.point(), ev.point());
                        for (p, _) in circle.intersect_segment(sp, ep, tol.linear) {
                            let at_endpoint = (p - sp).length() < tol.linear * 10.0
                                || (p - ep).length() < tol.linear * 10.0;
                            if !at_endpoint {
                                return true;
                            }
                        }
                    }
                    EdgeCurve::Circle(b) => {
                        let coplanar = circle.normal().dot(b.normal()).abs() > 1.0 - 1e-9
                            && (b.center() - circle.center()).dot(circle.normal()).abs()
                                < tol.linear;
                        if !coplanar {
                            continue;
                        }
                        let d = (b.center() - circle.center()).length();
                        let (r1, r2) = (circle.radius(), b.radius());
                        if d > (r1 - r2).abs() + tol.linear && d < r1 + r2 - tol.linear {
                            return true;
                        }
                    }
                    // Hyperbola and parabola are unreachable:
                    // `gfa::reject_unsupported_curves` refuses them at
                    // the entry point.
                    EdgeCurve::Ellipse(_)
                    | EdgeCurve::NurbsCurve(_)
                    | EdgeCurve::Hyperbola(_)
                    | EdgeCurve::Parabola(_) => {}
                }
            }
        }
    }
    false
}

/// Find where a closed `Circle3D` section crosses the outer-wire
/// boundaries of the face pair.
///
/// Returns crossings as `(t_on_circle, point_3d)` sorted by `t`, with
/// duplicates removed. Only `Line`-curve boundary edges are considered.
///
/// Hits are collected per face. A face whose boundary yields more than
/// 4 hits is treated as circle-coincident (a chord polygon inscribed in
/// the circle — every chord endpoint lies on the circle, e.g. the
/// equator polygon of a faceted sphere whose great circle IS the
/// section): its hits describe the boundary itself rather than
/// entry/exit points, so they are excluded and only the other face's
/// crossings are used.
///
/// When the pair contains a sphere face, the surviving hits from BOTH
/// faces are unioned so the arcs are trimmed to the mutual overlap of
/// the two face regions (a sphere face has no seam structure, so its
/// noseam splitter needs arcs whose endpoints all land on the mutual
/// region boundary). For other analytic pairs (cylinder/cone laterals)
/// only the non-plane face's crossings are used — those surfaces keep
/// full closed section circles for the periodic band splitter, and
/// their seam-line hit must not combine with plane-boundary hits.
/// Whether a closed section circle crosses any LINE boundary edge of a plane
/// face at a point interior to that edge (not at a shared endpoint).
///
/// Used to distinguish a prism-corner section arc that exits a plane face's
/// boundary (e.g. a notch corner straddling a wall's top edge) from a
/// periodic-band section circle that stays inside the plane face.
fn circle_exits_plane_boundary(
    topo: &Topology,
    plane_face: FaceId,
    circle: &remus_math::curves::Circle3D,
    tol: Tolerance,
) -> Result<bool, AlgoError> {
    let Ok(face) = topo.face(plane_face) else {
        return Ok(false);
    };
    let wires: Vec<remus_topology::wire::WireId> = std::iter::once(face.outer_wire())
        .chain(face.inner_wires().iter().copied())
        .collect();
    for wid in wires {
        let Ok(wire) = topo.wire(wid) else {
            continue;
        };
        for oe in wire.edges() {
            let Ok(edge) = topo.edge(oe.edge()) else {
                continue;
            };
            let (Ok(sv), Ok(ev)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                continue;
            };
            let (sp, ep) = (sv.point(), ev.point());
            match edge.curve() {
                EdgeCurve::Line => {
                    for (p, _) in circle.intersect_segment(sp, ep, tol.linear) {
                        let at_endpoint = (p - sp).length() < tol.linear * 10.0
                            || (p - ep).length() < tol.linear * 10.0;
                        if !at_endpoint {
                            return Ok(true);
                        }
                    }
                }
                // A circular plane boundary (a cylinder cap rim): a section
                // circle can exit straight through the arc — the Line-only
                // scan read that as "stays inside", excluded the plane face
                // from the crossing set, and the closed section was never
                // split (the parallel-boss coplanar cap crescent drop).
                EdgeCurve::Circle(bc) => {
                    for (p, _) in circle_arc_crossings(edge, oe.edge(), sp, ep, bc, circle, tol)? {
                        let at_endpoint = (p - sp).length() < tol.linear * 10.0
                            || (p - ep).length() < tol.linear * 10.0;
                        if !at_endpoint {
                            return Ok(true);
                        }
                    }
                }
                // B24: exhaustive over `EdgeCurve` — lines and circle
                // arcs are scanned above; ellipse, NURBS, and
                // open-conic boundary edges contribute no exit.
                EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => {}
            }
        }
    }
    Ok(false)
}

/// Crossings of a section `circle` with a boundary edge lying on circle `bc`,
/// filtered to the edge's actual arc span (a full-circle edge accepts all
/// crossings). Returns `(point, t-on-section-circle)` pairs.
fn circle_arc_crossings(
    edge: &remus_topology::edge::Edge,
    edge_id: remus_topology::edge::EdgeId,
    sp: Point3,
    ep: Point3,
    bc: &remus_math::curves::Circle3D,
    circle: &remus_math::curves::Circle3D,
    tol: Tolerance,
) -> Result<Vec<(Point3, f64)>, AlgoError> {
    const NS: usize = 128;
    let full = (sp - ep).length() < tol.linear;
    let cand = circle.intersect_circle(bc, tol.linear);
    if cand.is_empty() || full {
        return Ok(cand);
    }
    // Filter to the edge's actual arc by proximity to its sampled polyline.
    // The band covers the sampling sagitta plus the fit weld.
    let mut samples: Vec<Point3> = Vec::new();
    let (t0, t1) =
        super::helpers::authoritative_edge_domain(edge, edge_id, "circle boundary-arc crossing")?;
    for i in 0..=NS {
        #[allow(clippy::cast_precision_loss)]
        let t = t0 + (t1 - t0) * (i as f64) / (NS as f64);
        samples.push(edge.curve().evaluate_with_endpoints(t, sp, ep));
    }
    let band = {
        let step = if samples.len() > 1 {
            (samples[1] - samples[0]).length()
        } else {
            0.0
        };
        (step * step / (8.0 * bc.radius().max(tol.linear))).mul_add(2.0, tol.linear * 100.0)
    };
    Ok(cand
        .into_iter()
        .filter(|(p, _)| {
            samples.windows(2).any(|w| {
                let d = w[1] - w[0];
                let l2 = d.length_squared();
                let f = if l2 > 1e-20 {
                    ((*p - w[0]).dot(d) / l2).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                (*p - (w[0] + d * f)).length() <= band
            })
        })
        .collect())
}

/// One face of a section pair, as [`FaceExtent::from_band`] consumes it.
type SectionFace<'a> = (FaceId, &'a FaceSurface, &'a FaceBand);

/// Is a closed section circle that meets the pair's boundaries at exactly ONE
/// point a tangency graze lying outside the pair?
///
/// A single boundary hit is never a crossing — a closed curve crosses a
/// closed boundary an even number of times — so it is a touch point (or a
/// lone seam crossing) and the rest of the circle lies on one side of every
/// boundary. [`emit_split_circle_arcs`] keeps each arc between consecutive
/// hits by its midpoint; a one-hit circle is one closed arc whose midpoint is
/// the ANTIPODE of the hit, so this applies that same survival test.
///
/// Degeneracy (B33): a box fused with a cylinder tangent to a box wall along
/// the cylinder's own seam line. The box-bottom plane × cylinder-wall circle
/// touches the box's bottom rectangle at one point — where the seam vertex
/// sits on the rectangle's edge. Seam and tangency coincide, so the collector
/// returns one hit instead of two, the split path (≥ 2 hits) never runs, and
/// the whole circle used to be emitted as a section of the box face, which
/// the splitter carved in as a phantom hole wound the same way as the
/// cylinder wall's use of that circle (`ShellOrientationConsistent`).
///
/// "Outside" is decisive only: outside the extent even with its boundary
/// margin AND farther from its boundary than the sampled outline's sagitta
/// plus a weld band. Analytic extents never fire (their
/// `contains_or_on_boundary` always passes), and a face whose extent cannot
/// be built keeps the circle — both the previous behavior.
fn single_hit_circle_is_graze(
    topo: &Topology,
    faces: [SectionFace<'_>; 2],
    circle: &remus_math::curves::Circle3D,
    t_hit: f64,
    tol: Tolerance,
) -> Result<bool, AlgoError> {
    let antipode = circle.evaluate(t_hit + std::f64::consts::PI);
    for (face_id, surface, band) in faces {
        let Some(extent) = FaceExtent::from_band(topo, face_id, surface, band, tol)? else {
            continue;
        };
        let band = extent.outline_sagitta() + tol.linear * 100.0;
        if !extent.contains(antipode) && !extent.contains_or_on_boundary(antipode, band) {
            return Ok(true);
        }
    }
    Ok(false)
}

fn closed_circle_boundary_crossings(
    topo: &Topology,
    face_a: FaceId,
    face_b: FaceId,
    circle: &remus_math::curves::Circle3D,
    tol: Tolerance,
) -> Result<(Vec<(f64, Point3)>, PlaneFaceContacts), AlgoError> {
    // Hits carry the boundary edge they came from when that edge is an ARC
    // (`Some(edge_id)`); line-edge hits carry `None`. Adjacent same-arc hit
    // pairs get a midpoint inserted below — the kept span between them would
    // otherwise share BOTH endpoints with the boundary arc (a co-endpoint
    // lens), which `merge_duplicate_edges` folds into one edge, collapsing
    // the lens region to a zero-area slit. The midpoint split is the
    // sanctioned splitter-side resolution (never make the shared merge
    // smarter).
    // A plane face's HOLES bound the section as its outline does (the reading
    // `circle_exits_plane_boundary` already takes when it decides whether
    // the face's hits count at all). Only transversal crossings of a hole
    // are hits: a touch is not a change of side. They come from the
    // certificate of the section against the face's loops, which travels
    // with the plane face's touches and hole crossings to the caller (see
    // `PlaneFaceContacts::pinch` and
    // `plane_section_certificate::SpanPlan::keep`); a section circle lies in
    // at most one plane face of its pair.
    type Hit = (f64, Point3, Option<remus_topology::edge::EdgeId>);
    let conic = SectionConic::of_circle(circle);
    let model = conic.tolerance(tol);
    let face_hits =
        |fid: FaceId, contacts: &mut PlaneFaceContacts| -> Result<Vec<Hit>, AlgoError> {
            let mut hits: Vec<Hit> = Vec::new();
            let Ok(face) = topo.face(fid) else {
                return Ok(hits);
            };
            let Ok(wire) = topo.wire(face.outer_wire()) else {
                return Ok(hits);
            };
            let is_plane = matches!(face.surface(), FaceSurface::Plane { .. });
            if is_plane {
                contacts.face = Some(fid);
            }
            for &oe in wire.edges() {
                let Ok(edge) = topo.edge(oe.edge()) else {
                    continue;
                };
                let Ok(sv) = topo.vertex(edge.start()) else {
                    continue;
                };
                let Ok(ev) = topo.vertex(edge.end()) else {
                    continue;
                };
                let mut edge_hits: Vec<Hit> = Vec::new();
                match edge.curve() {
                    EdgeCurve::Line => {
                        if is_plane
                            && let LineContact::Touch(foot) =
                                conic.line_contact(sv.point(), ev.point(), tol)
                        {
                            contacts.touches.push(foot);
                        }
                        for (p, t) in circle.intersect_segment(sv.point(), ev.point(), tol.linear) {
                            edge_hits.push((t, p, None));
                        }
                    }
                    // Arc boundary edges (a plane face rimmed by a cone/cylinder
                    // corner): a section circle crossing them was invisible to the
                    // Line-only scan, leaving an ODD crossing set — the arcs then
                    // desynchronize `emit_split_circle_arcs`' cyclic pairing and
                    // whole in-face spans vanish (the lite magnet-pad fuse).
                    EdgeCurve::Circle(bc) => {
                        let on_arc = circle_arc_crossings(
                            edge,
                            oe.edge(),
                            sv.point(),
                            ev.point(),
                            bc,
                            circle,
                            tol,
                        )?;
                        if is_plane {
                            contacts.touches.extend(circle_touch_on_arc_edge(
                                edge,
                                oe.edge(),
                                (sv.point(), ev.point()),
                                bc,
                                circle,
                                tol,
                            )?);
                        }
                        for (p, t) in on_arc {
                            edge_hits.push((t, p, Some(oe.edge())));
                        }
                    }
                    // B24: exhaustive over `EdgeCurve` — lines and circle
                    // arcs contribute crossings above; ellipse, NURBS,
                    // and open-conic boundary edges contribute none.
                    EdgeCurve::NurbsCurve(_)
                    | EdgeCurve::Ellipse(_)
                    | EdgeCurve::Hyperbola(_)
                    | EdgeCurve::Parabola(_) => continue,
                }
                for (t, p, src) in edge_hits {
                    let dup = hits
                        .iter()
                        .any(|(_, q, _)| (*q - p).length() < tol.linear * 10.0);
                    if !dup {
                        hits.push((t, p, src));
                    }
                }
            }
            Ok(hits)
        };

    let surface_of = |fid: FaceId| topo.face(fid).ok().map(|f| f.surface().clone());
    let surf_a = surface_of(face_a);
    let surf_b = surface_of(face_b);
    let is_plane = |s: &Option<FaceSurface>| matches!(s, Some(FaceSurface::Plane { .. }));
    let is_sphere = |s: &Option<FaceSurface>| matches!(s, Some(FaceSurface::Sphere(_)));

    // The certificate of the section against the pair's plane face, with
    // the other face's surface as the one the section was cut from. A
    // section that crosses a hole leaves the plane face there, whether or
    // not the crossing lies strictly inside a hole edge.
    let certificate = match (is_plane(&surf_a), is_plane(&surf_b)) {
        (true, false) => Some((face_a, surf_b.as_ref())),
        (false, true) => Some((face_b, surf_a.as_ref())),
        _ => None,
    }
    .and_then(|(plane_face, partner)| {
        plane_section_certificate::PlaneSectionCertificate::of_face(
            topo,
            plane_face,
            &EdgeCurve::Circle(circle.clone()),
            partner,
            tol,
        )
    });
    let crosses_a_hole = certificate
        .as_ref()
        .is_some_and(|certificate| certificate.hole_crossings().next().is_some());

    let pair_has_sphere = is_sphere(&surf_a) || is_sphere(&surf_b);
    let faces_to_check: Vec<FaceId> = if pair_has_sphere {
        vec![face_a, face_b]
    } else {
        match (is_plane(&surf_a), is_plane(&surf_b)) {
            // Plane x lateral-analytic (cylinder/cone): the analytic face's
            // boundary alone splits a section circle that stays inside the
            // plane face (the periodic band case — its seam-line hits drive
            // the band splitter). But when the circle is a prism CORNER
            // arc that crosses the plane face's own boundary (e.g. a
            // rounded-rect notch whose top corner straddles a wall's top
            // edge), the analytic boundary splits it only at the corner's
            // angular limits, leaving an arc that bulges past the plane
            // boundary — `emit_split_circle_arcs` then rejects it by its
            // midpoint and the corner section is lost. Add the plane face's
            // crossings too, but only when the circle genuinely exits the
            // plane boundary, so the in-plane band case is unaffected (it
            // yields no plane-boundary hits).
            (true, false) => {
                if crosses_a_hole || circle_exits_plane_boundary(topo, face_a, circle, tol)? {
                    vec![face_a, face_b]
                } else {
                    vec![face_b]
                }
            }
            (false, true) => {
                if crosses_a_hole || circle_exits_plane_boundary(topo, face_b, circle, tol)? {
                    vec![face_a, face_b]
                } else {
                    vec![face_a]
                }
            }
            _ => vec![face_a, face_b],
        }
    };

    let mut contacts = PlaneFaceContacts::default();
    let mut hits: Vec<(f64, Point3, Option<remus_topology::edge::EdgeId>)> = Vec::new();
    for &fid in &faces_to_check {
        // A sphere hemisphere's boundary is a polygon inscribed in the seam
        // (equator) circle. A section circle that genuinely crosses the seam
        // does so at points that lie ON the seam circle but OUTSIDE the
        // inscribed chords (by the polygon sagitta, which is ~5e-2 for 24
        // facets ≫ tol), so the chord-based `face_hits` misses them entirely.
        // Compute those crossings analytically against the seam *plane*
        // instead — exact and independent of the boundary's facet count.
        if matches!(surface_of(fid), Some(FaceSurface::Sphere(_))) {
            let seam = sphere_seam_plane_crossings(topo, fid, circle, tol);
            // Only take the analytic-seam path (and skip the chord-based
            // `face_hits`) when the section actually crosses this face's seam —
            // i.e. a hemisphere whose faceted equator's chords miss the true
            // crossings by the sagitta. A section that doesn't cross the seam (a
            // latitude-circle, or a non-hemisphere sphere face) falls through to
            // the normal `face_hits` path below.
            if !seam.is_empty() {
                for (t, p) in seam {
                    let dup = hits
                        .iter()
                        .any(|(_, q, _)| (*q - p).length() < tol.linear * 10.0);
                    if !dup {
                        hits.push((t, p, None));
                    }
                }
                continue;
            }
        }
        let fh = face_hits(fid, &mut contacts)?;
        // The boundary is coincident with the section circle when its
        // segments are chords of an *inscribed* polygon: every vertex lands
        // on the circle, so the hits are the polygon's vertices, evenly
        // distributed around the full turn. A bare `len > 4` count misses a
        // 4-segment inscribed polygon (square equator → exactly 4 hits), so
        // test even angular distribution instead of relying on the count.
        //
        // Even spacing alone is not that: two parallel chords of the circle
        // (a bore through a strip between two straight edges) cross it at
        // four nearly even angles, and those are genuine crossings. The
        // hits of an inscribed polygon are its corners, so every hit must
        // also be a vertex of the face's boundary.
        let fh_plain: Vec<(f64, Point3)> = fh.iter().map(|&(t, p, _)| (t, p)).collect();
        if hits_are_inscribed_polygon(&fh_plain)
            && hits_are_boundary_vertices(topo, fid, &fh_plain, tol.linear * 100.0)?
        {
            log::debug!(
                "closed_circle_boundary_crossings: {fid:?} has {} hits evenly distributed on \
                 the circle — boundary coincident with circle, excluding its hits",
                fh.len()
            );
            continue;
        }
        for (t, p, src) in fh {
            let dup = hits
                .iter()
                .any(|(_, q, _)| (*q - p).length() < tol.linear * 10.0);
            if !dup {
                hits.push((t, p, src));
            }
        }
    }

    // The holes' crossings, as the certificate placed them. One within the
    // band of a hit already collected is that hit; anything farther is its
    // own, and the gate refuses a span kept beside two it cannot keep apart.
    if let Some(certificate) = certificate {
        contacts.touches.extend(certificate.hole_touches());
        for (_, crossing) in certificate.hole_crossings() {
            contacts.hole_crossings.push((crossing.t, crossing.at));
            if !hits
                .iter()
                .any(|(_, q, _)| (*q - crossing.at).length() <= model.band)
            {
                hits.push((crossing.t, crossing.at, crossing.arc));
            }
        }
        contacts.certificate = Some(certificate);
    }

    hits.compact_sort_by(|a, b| a.0.total_cmp(&b.0));

    // Midpoint-split spans whose BOTH ends were minted by the same boundary
    // ARC edge: the span between them shares both endpoints with that arc (a
    // co-endpoint lens) and `merge_duplicate_edges` would fold the pair,
    // collapsing the lens region into a zero-area slit face. Inserting the
    // angular midpoint keeps the section as two sub-arcs — no shared qpair.
    let n = hits.len();
    if n >= 2 {
        let mut mids: Vec<(f64, Point3)> = Vec::new();
        for i in 0..n {
            let (t0, _, s0) = hits[i];
            let (t1, _, s1) = hits[(i + 1) % n];
            if let (Some(a), Some(b)) = (s0, s1)
                && a == b
            {
                let mut t1u = t1;
                if t1u <= t0 {
                    t1u += std::f64::consts::TAU;
                }
                let tm = 0.5 * (t0 + t1u);
                mids.push((tm.rem_euclid(std::f64::consts::TAU), circle.evaluate(tm)));
            }
        }
        for (t, p) in mids {
            hits.push((t, p, None));
        }
        hits.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
    }

    log::trace!(
        "closed_circle_boundary_crossings: face_a={face_a:?} face_b={face_b:?} hits={}",
        hits.len()
    );

    Ok((hits.into_iter().map(|(t, p, _)| (t, p)).collect(), contacts))
}

/// Crossings of a section `circle` with a sphere face's seam (boundary) plane.
///
/// A sphere hemisphere produced by the primitive builder is bounded by a
/// polygon inscribed in its seam circle. Testing a section circle against
/// those chords misses the true seam crossings by the polygon sagitta, so this
/// computes the crossings analytically: fit the seam plane to the boundary
/// vertices (independent of facet count and sphere orientation), then solve for
/// the circle parameters `t` where the circle pierces that plane.
///
/// Returns the `(t, point)` crossings (0, 1 for a tangent, or 2) where the
/// circle meets the seam plane and the crossing point lies on the sphere.
fn sphere_seam_plane_crossings(
    topo: &Topology,
    fid: FaceId,
    circle: &remus_math::curves::Circle3D,
    tol: Tolerance,
) -> Vec<(f64, Point3)> {
    let Ok(face) = topo.face(fid) else {
        return Vec::new();
    };
    let FaceSurface::Sphere(sphere) = face.surface() else {
        return Vec::new();
    };
    let Ok(wire) = topo.wire(face.outer_wire()) else {
        return Vec::new();
    };

    // Seam-plane normal + a point on it, from the boundary polygon (Newell's
    // method), so the result is independent of facet count and orientation.
    let verts: Vec<Point3> = wire
        .edges()
        .iter()
        .filter_map(|oe| {
            let edge = topo.edge(oe.edge()).ok()?;
            let start = if oe.is_forward() {
                edge.start()
            } else {
                edge.end()
            };
            topo.vertex(start)
                .ok()
                .map(remus_topology::vertex::Vertex::point)
        })
        .collect();
    if verts.len() < 3 {
        return Vec::new();
    }
    let mut normal = Vec3::new(0.0, 0.0, 0.0);
    let mut centroid = Vec3::new(0.0, 0.0, 0.0);
    let n = verts.len();
    for i in 0..n {
        let a = verts[i];
        let b = verts[(i + 1) % n];
        normal += Vec3::new(
            (a.y() - b.y()) * (a.z() + b.z()),
            (a.z() - b.z()) * (a.x() + b.x()),
            (a.x() - b.x()) * (a.y() + b.y()),
        );
        centroid += Vec3::new(a.x(), a.y(), a.z());
    }
    let Ok(plane_n) = normal.normalize() else {
        return Vec::new();
    };
    #[allow(clippy::cast_precision_loss)]
    let inv_n = 1.0 / n as f64;
    let plane_pt = Point3::new(
        centroid.x() * inv_n,
        centroid.y() * inv_n,
        centroid.z() * inv_n,
    );

    // Solve A·cos t + B·sin t = -D for the circle parameter t, where the circle
    // is C(t) = center + r(u·cos t + v·sin t) and the plane is
    // (P - plane_pt)·plane_n = 0.
    let cc = circle.center();
    let r = circle.radius();
    let a = r * circle.u_axis().dot(plane_n);
    let b = r * circle.v_axis().dot(plane_n);
    let d = (cc - plane_pt).dot(plane_n);
    let amp = (a * a + b * b).sqrt();
    if amp < tol.linear {
        // Circle lies in (or parallel to) the seam plane — not a transversal
        // crossing; defer to the chord-based path / interior treatment.
        return Vec::new();
    }
    let rhs = -d / amp;
    if rhs.abs() > 1.0 + 1e-9 {
        return Vec::new();
    }
    let rhs = rhs.clamp(-1.0, 1.0);
    let phase = b.atan2(a);
    let alpha = rhs.acos();
    let mut out: Vec<(f64, Point3)> = Vec::new();
    for &t in &[phase + alpha, phase - alpha] {
        let p = circle.evaluate(t);
        let on_sphere =
            ((p - sphere.center()).length() - sphere.radius()).abs() < tol.linear * 100.0;
        if !on_sphere {
            continue;
        }
        if !out
            .iter()
            .any(|(_, q)| (*q - p).length() < tol.linear * 10.0)
        {
            out.push((t.rem_euclid(std::f64::consts::TAU), p));
        }
    }
    out
}

/// Whether every hit lies within `reach` of a vertex of `fid`'s boundary
/// wires: the corners of a boundary polygon inscribed in the section circle,
/// as opposed to crossings through the interior of its edges.
fn hits_are_boundary_vertices(
    topo: &Topology,
    fid: FaceId,
    hits: &[(f64, Point3)],
    reach: f64,
) -> Result<bool, AlgoError> {
    let face = topo.face(fid)?;
    let mut corners: Vec<Point3> = Vec::new();
    for &wid in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
        for oe in topo.wire(wid)?.edges() {
            let edge = topo.edge(oe.edge())?;
            corners.push(topo.vertex(edge.start())?.point());
            corners.push(topo.vertex(edge.end())?.point());
        }
    }
    Ok(hits
        .iter()
        .all(|(_, p)| corners.iter().any(|c| (*c - *p).length() <= reach)))
}

/// Whether the span `(t0, t1)` of `circle` lies certainly off plane face
/// `fid`: its midpoint outside the face's outer wire, read exactly as lines
/// and circular arcs, and no line or circle carrying an edge of that wire
/// meeting the circle inside the span. A span whose midpoint lies outside
/// but which dips into the face between crossings the collector merged
/// meets an outline carrier inside it and is not read as off. `false` for a
/// face that is not a plane, a circle off its plane, a wire with any other
/// curve, a midpoint near the wire, any tangency or coincidence within ten
/// linear tolerances, and a meet whose rounding bound reaches into the span
/// past them.
fn plane_span_off_outline(
    topo: &Topology,
    fid: FaceId,
    circle: &remus_math::curves::Circle3D,
    (t0, t1): (f64, f64),
    tol: Tolerance,
) -> Result<bool, AlgoError> {
    use crate::builder::classify_2d::{PlanarLoopEdge, point_in_planar_loop};
    use remus_math::vec::Point2;
    let band = tol.linear * 10.0;
    let face = topo.face(fid)?;
    let FaceSurface::Plane { normal, .. } = face.surface() else {
        return Ok(false);
    };
    if circle.normal().cross(*normal).length() > 1e-9 {
        return Ok(false);
    }
    let (c, r) = (circle.center(), circle.radius());
    let frame = crate::builder::plane_frame::PlaneFrame::from_normal_and_point(*normal, c);
    let mut edges = Vec::new();
    // Each outline carrier in the circle's own plane frame (centre at the
    // origin): a line through two points, or a circle.
    let mut lines: Vec<(Point2, Point2)> = Vec::new();
    let mut circles: Vec<(Point2, f64)> = Vec::new();
    // The largest coordinate or radius read: projected points carry
    // rounding in proportion to it.
    let magnitude = |p: Point3| p.x().abs().max(p.y().abs()).max(p.z().abs());
    let mut scale = magnitude(c).max(r);
    for oe in topo.wire(face.outer_wire())?.edges() {
        let edge = topo.edge(oe.edge())?;
        let (s3, e3) = (
            topo.vertex(edge.start())?.point(),
            topo.vertex(edge.end())?.point(),
        );
        scale = scale.max(magnitude(s3)).max(magnitude(e3));
        if (s3 - c).dot(*normal).abs() > band || (e3 - c).dot(*normal).abs() > band {
            return Ok(false);
        }
        match edge.curve() {
            EdgeCurve::Line => lines.push((frame.project(s3), frame.project(e3))),
            EdgeCurve::Circle(carrier) => {
                if carrier.normal().cross(*normal).length() > 1e-9 {
                    return Ok(false);
                }
                scale = scale.max(magnitude(carrier.center())).max(carrier.radius());
                circles.push((frame.project(carrier.center()), carrier.radius()));
            }
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Ok(false),
        }
        // Only an edge with authoritative parameters is read: a circle's
        // branch is not recoverable from its end points.
        let Ok((u0, u1)) = edge.strict_domain() else {
            return Ok(false);
        };
        let forward = oe.is_forward();
        let at = |t: f64| {
            let t = if forward { t } else { 1.0 - t };
            edge.curve()
                .evaluate_with_endpoints((u1 - u0).mul_add(t, u0), s3, e3)
        };
        let closed = edge.start() == edge.end();
        let Some(projected) =
            PlanarLoopEdge::project(edge.curve(), at, closed, &frame, tol.angular)
        else {
            return Ok(false);
        };
        edges.push(projected);
    }
    let mid = circle.evaluate((t0 + t1) * 0.5);
    if edges.is_empty() || point_in_planar_loop(frame.project(mid), &edges, band) != Some(false) {
        return Ok(false);
    }
    // Where the outline's carriers meet the section circle, each with a
    // bound on its position's rounding; a tangency or coincidence the band
    // cannot resolve declines.
    //
    // `delta` bounds the rounding of a projected coordinate, a distance
    // between two of them and a radius. Each meet's bound carries it through
    // the closed form: a meet of two circles of radius 1e8 whose centres lie
    // 1.1 apart moves by units for a rounding of the centres, so such a span
    // is never certified.
    let eps = f64::EPSILON;
    let delta = 16.0 * eps * scale;
    let mut meets: Vec<(Point2, f64)> = Vec::new();
    for (a, b) in lines {
        let (dx, dy) = (b.x() - a.x(), b.y() - a.y());
        let len = dx.hypot(dy);
        if len <= band {
            return Ok(false);
        }
        let (ux, uy) = (dx / len, dy / len);
        let along = a.x().mul_add(ux, a.y() * uy);
        let (fx, fy) = (along.mul_add(-ux, a.x()), along.mul_add(-uy, a.y()));
        let dist = fx.hypot(fy);
        if (dist - r).abs() <= band {
            return Ok(false);
        }
        if dist < r {
            let h = ((r - dist) * (r + dist)).sqrt();
            // The foot moves by the points' rounding and by the direction's
            // turn over `along`; the half chord by `dist / h` times the
            // foot's distance error.
            let err = delta * (3.0 + dist / h + (along.abs() + h) / len) + 4.0 * eps * r;
            meets.push((Point2::new(h.mul_add(ux, fx), h.mul_add(uy, fy)), err));
            meets.push((Point2::new(h.mul_add(-ux, fx), h.mul_add(-uy, fy)), err));
        }
    }
    for (e, re) in circles {
        let dist = e.x().hypot(e.y());
        if dist <= band {
            if (re - r).abs() <= band {
                return Ok(false);
            }
            continue;
        }
        let (outer, inner) = (r + re, (r - re).abs());
        if (dist - outer).abs() <= band || (dist - inner).abs() <= band {
            return Ok(false);
        }
        if dist > outer || dist < inner {
            continue;
        }
        // `r² − re²` as a product, so equal radii cancel exactly.
        let squares = (r - re) * (r + re);
        let a = dist.mul_add(dist, squares) / (2.0 * dist);
        let h = ((r - a) * (r + a)).max(0.0).sqrt();
        if h <= band {
            return Ok(false);
        }
        // `a` moves by `|½ − (r² − re²) / 2d²|` times the centres' distance
        // error and by `re / d` times the radius's; the half chord by
        // `|a| / h` times that; the direction's turn by `(|a| + h) / d`.
        let err_a = delta * ((0.5 - squares / (2.0 * dist * dist)).abs() + re / dist + 1.0)
            + 4.0 * eps * dist.mul_add(dist, squares.abs()) / dist;
        let err_h = err_a * a.abs() / h + 4.0 * eps * r;
        let err = err_a + err_h + (a.abs() + h) * delta / dist;
        let (ux, uy) = (e.x() / dist, e.y() / dist);
        let (fx, fy) = (a * ux, a * uy);
        meets.push((Point2::new(h.mul_add(-uy, fx), h.mul_add(ux, fy)), err));
        meets.push((Point2::new(h.mul_add(uy, fx), h.mul_add(-ux, fy)), err));
    }
    let margin = band / r;
    let width = t1 - t0;
    // A meet is at an end when its whole uncertainty (its rounding bound,
    // and the rounding of its angle) lies within the band of an end or off
    // the span, read round the circle: no true meet then lies inside.
    let (lo, hi) = (margin, width - margin);
    Ok(meets.into_iter().all(|(q, err)| {
        let reach = err / r + 4.0 * eps * std::f64::consts::TAU;
        let t = circle.project(frame.evaluate(q.x(), q.y()));
        let s = (t - t0).rem_euclid(std::f64::consts::TAU);
        [s - std::f64::consts::TAU, s, s + std::f64::consts::TAU]
            .into_iter()
            .all(|x| x + reach <= lo || x - reach >= hi)
    }))
}

/// Whether the span `(t0, t1)` of `circle` lies certainly off cylinder face
/// `fid`: the circle a cross-section of the face's cylinder (its plane
/// square to the axis, its centre on the axis and its radius the
/// cylinder's, each within ten linear tolerances), the face read exactly by
/// its rulings and coaxial arcs ([`RulingTrim`]), and the span's stretch of
/// its level off the face there. `false` for a face that is not a cylinder,
/// any other circle, a face that reading declines, a span whose chart sweep
/// does not match its parameter's, and a stretch the reading cannot decide.
///
/// [`RulingTrim`]: crate::ruling_trim::RulingTrim
fn cylinder_span_off_face(
    topo: &Topology,
    fid: FaceId,
    circle: &remus_math::curves::Circle3D,
    (t0, t1): (f64, f64),
    tol: Tolerance,
) -> Result<bool, AlgoError> {
    use std::f64::consts::TAU;
    let band = tol.linear * 10.0;
    let face = topo.face(fid)?;
    let FaceSurface::Cylinder(cylinder) = face.surface() else {
        return Ok(false);
    };
    let axis = cylinder.axis();
    let offset = circle.center() - cylinder.origin();
    if circle.normal().cross(axis).length() > 1e-9
        || (offset - axis * offset.dot(axis)).length() > band
        || (circle.radius() - cylinder.radius()).abs() > band
    {
        return Ok(false);
    }
    let width = t1 - t0;
    if !(width > 0.0 && width < TAU) {
        return Ok(false);
    }
    let Some(trim) = crate::ruling_trim::RulingTrim::read(topo, face, tol) else {
        return Ok(false);
    };
    let (u0, v) = cylinder.project_point(circle.evaluate(t0));
    let (u1, _) = cylinder.project_point(circle.evaluate(t1));
    // The chart's `u` turns about `x × y`; the circle's parameter about its
    // normal.
    let with_u = circle
        .normal()
        .dot(cylinder.x_axis().cross(cylinder.y_axis()))
        > 0.0;
    let (from, sweep) = if with_u {
        (u0, (u1 - u0).rem_euclid(TAU))
    } else {
        (u1, (u0 - u1).rem_euclid(TAU))
    };
    if (sweep - width).abs() > 1e-9 {
        return Ok(false);
    }
    Ok(trim.level_stretch_off(from, sweep, v, band))
}

/// Whether boundary/circle hits describe an inscribed polygon (the boundary
/// is coincident with the section circle) rather than a small set of
/// entry/exit crossings.
///
/// Hits store the circle parameter `t` (an angle). An inscribed polygon's
/// vertices spread evenly around the full circle, so the sorted angular gaps
/// between consecutive hits (including the wrap-around gap) are all
/// approximately equal and there are at least three of them. Two entry/exit
/// crossings, or a few unevenly clustered hits, fail this test.
fn hits_are_inscribed_polygon(hits: &[(f64, Point3)]) -> bool {
    use std::f64::consts::TAU;
    if hits.len() < 3 {
        return false;
    }
    let mut angles: Vec<f64> = hits.iter().map(|(t, _)| t.rem_euclid(TAU)).collect();
    angles.compact_sort_by(f64::total_cmp);
    #[allow(clippy::cast_precision_loss)]
    let expected = TAU / angles.len() as f64;
    // Relative slack so coarse polygons (few segments) and fine ones (many)
    // are both accepted; a clustered entry/exit pattern has a dominant gap
    // far from `expected` and fails.
    let slack = expected * 0.25;
    for i in 0..angles.len() {
        let next = if i + 1 == angles.len() {
            angles[0] + TAU
        } else {
            angles[i + 1]
        };
        if (next - angles[i] - expected).abs() > slack {
            return false;
        }
    }
    true
}

/// Emit N arc edges + `IntersectionCurveDS` entries for a closed-circle
/// section split at `crossings` (≥ 2 entries, sorted by circle parameter
/// `t`).
///
/// Each arc becomes its own `IntersectionCurveDS` so that the downstream
/// `build_section_edges` path sees N separate (open) section sources
/// instead of one closed curve. `build_section_edges` reconstructs each
/// section's start/end from the curve's `t_range`, so the per-arc t-range
/// here is what carries the split through.
///
/// Arcs whose midpoints fall outside the AABB of either face are dropped
/// — those portions of the original closed curve are not geometrically
/// "on" the face pair, so emitting them as sections would confuse the
/// face splitter.
///
/// `contacts` are the section's known contacts with the pair's plane face
/// (empty when there is none): the call refuses, before any vertex is made,
/// when the arcs it would keep pinch that face (see
/// [`PlaneFaceContacts::pinch`]), when an arc it would keep ends on a
/// hole of that face and cannot be certified on the face, or when one that
/// ends on no hole cannot be certified to pass through none (see
/// [`plane_section_certificate::SpanPlan::keep`]). An arc certified off the
/// face — one that ends on a hole, or lies inside one — is dropped.
#[allow(clippy::too_many_arguments)]
fn emit_split_circle_arcs(
    topo: &mut Topology,
    arena: &mut GfaArena,
    face_a: FaceId,
    face_b: FaceId,
    raw: &RawCurve,
    circle: &remus_math::curves::Circle3D,
    crossings: &[(f64, Point3)],
    contacts: &PlaneFaceContacts,
    tol: Tolerance,
) -> Result<(), AlgoError> {
    // The raw full-circle domain is part of the writer contract even though
    // emitted edges use ranges derived from the crossing sequence.
    validate_section_range("phase_ff split-circle source", raw.t_range)?;
    // The collector contract is sorted, unique circle parameters. Validate it
    // at entry so only the deliberate last-to-first interval wraps through 2π.
    validate_split_crossings(crossings)?;

    // Compute AABBs for each face. For analytic faces the outer wire
    // alone doesn't enclose the face region (e.g. a sphere hemisphere has
    // its outer wire on the equator plane while the surface extends to
    // the pole) — so we union the wire AABB with the surface's AABB to
    // get a usable bounding region.
    let face_aabb = |fid: FaceId| -> Result<Option<Aabb3>, AlgoError> {
        let face = topo.face(fid)?;
        let wire = topo.wire(face.outer_wire())?;
        let mut min = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut max = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        let mut any = false;
        for oe in wire.edges() {
            if let Ok(edge) = topo.edge(oe.edge()) {
                let (Ok(sv), Ok(ev)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                    continue;
                };
                let (sp, ep) = (sv.point(), ev.point());
                let (t0, t1) = super::helpers::authoritative_edge_domain(
                    edge,
                    oe.edge(),
                    "split-circle face bounding box",
                )?;
                // Sample along the curve, not just endpoints: a cylinder/cone
                // lateral face's circular edges are closed (start == end at the
                // seam vertex), so endpoint-only bounds collapse to a line at
                // the seam and the face's radial extent is lost — which then
                // wrongly rejects every in-face section-arc midpoint.
                let n = 8;
                for i in 0..=n {
                    let frac = f64::from(i) / f64::from(n);
                    let p = edge
                        .curve()
                        .evaluate_with_endpoints(t0 + (t1 - t0) * frac, sp, ep);
                    min = Point3::new(min.x().min(p.x()), min.y().min(p.y()), min.z().min(p.z()));
                    max = Point3::new(max.x().max(p.x()), max.y().max(p.y()), max.z().max(p.z()));
                    any = true;
                }
                // Samples alone bound only the inscribed chord polygon: an
                // in-face point near a circular rim can lie outside that box
                // by up to the sagitta, dropping a genuine section arc and
                // leaving a dangling section end. Add the arc's exact
                // per-axis extrema so the box contains the whole rim.
                if let EdgeCurve::Circle(circle) = edge.curve() {
                    for p in circle_arc_axis_extrema(circle, t0, t1) {
                        min =
                            Point3::new(min.x().min(p.x()), min.y().min(p.y()), min.z().min(p.z()));
                        max =
                            Point3::new(max.x().max(p.x()), max.y().max(p.y()), max.z().max(p.z()));
                    }
                }
            }
        }
        if !any {
            return Ok(None);
        }
        // For analytic surfaces with finite extent, union the wire AABB
        // with the surface AABB. This expands a "degenerate-in-Z hemisphere
        // wire" (z=0 only) up to the actual hemisphere extent.
        if let FaceSurface::Sphere(sphere) = face.surface() {
            let r = sphere.radius();
            let c = sphere.center();
            min = Point3::new(
                min.x().min(c.x() - r),
                min.y().min(c.y() - r),
                min.z().min(c.z() - r),
            );
            max = Point3::new(
                max.x().max(c.x() + r),
                max.y().max(c.y() + r),
                max.z().max(c.z() + r),
            );
        }
        Ok(Some(Aabb3 { min, max }.expanded(tol.linear * 10.0)))
    };
    let bbox_a = face_aabb(face_a)?;
    let bbox_b = face_aabb(face_b)?;

    // A sphere face's wire+surface AABB covers the whole ball, so the AABB
    // filter alone cannot tell its hemisphere from its twin's. Derive the
    // hemisphere axis from the boundary wire orientation (region lies to
    // the left of the wire under the outward surface normal): the sum of
    // normal x edge-direction over the wire points into the face's region.
    let sphere_side = |fid: FaceId| -> Result<Option<(Point3, Vec3)>, AlgoError> {
        let face = topo.face(fid)?;
        let FaceSurface::Sphere(s) = face.surface() else {
            return Ok(None);
        };
        let center = s.center();
        Ok(sphere_region_axis(topo, fid, center, tol)?.map(|axis| (center, axis)))
    };
    let side_a = sphere_side(face_a)?;
    let side_b = sphere_side(face_b)?;
    let side_eps = tol.linear * 10.0;
    // The hemisphere is only a bound: a sphere face trimmed further (an
    // elbow's joint, the quarter of a ball outside two crossing pipes) holds
    // points of its hemisphere it does not cover, and a bore's circle across
    // the pipe beside it kept an arc off the face, which the splitter could
    // not place. A face bounded by circle arcs on its sphere is read exactly
    // (the walk the ray classifier reads its hits with, on the side its
    // shell winds its loops); a point within the band of its boundary, or
    // one no walk decides, keeps the bound's answer, as does a face of an
    // inconsistently wound shell.
    let sphere_trim = |fid: FaceId| -> Result<Option<SphereTrim>, AlgoError> {
        let face = topo.face(fid)?;
        let (FaceSurface::Sphere(sphere), Some(left)) = (face.surface(), sphere_face_left(fid))
        else {
            return Ok(None);
        };
        SphereTrim::build(topo, face, sphere, left).map_err(Into::into)
    };
    let trim_a = sphere_trim(face_a)?;
    let trim_b = sphere_trim(face_b)?;
    let off_trim = |trim: &Option<SphereTrim>, p: Point3| {
        trim.as_ref()
            .is_some_and(|t| !t.near_boundary(p, side_eps) && t.contains(p) == Some(false))
    };
    let in_both = |p: Point3| -> bool {
        let a_ok = bbox_a.as_ref().is_none_or(|b| b.contains_point(p));
        let b_ok = bbox_b.as_ref().is_none_or(|b| b.contains_point(p));
        let side_ok = |side: &Option<(Point3, Vec3)>| {
            side.as_ref()
                .is_none_or(|(c, axis)| (p - *c).dot(*axis) >= -side_eps)
        };
        a_ok && b_ok
            && side_ok(&side_a)
            && side_ok(&side_b)
            && !off_trim(&trim_a, p)
            && !off_trim(&trim_b, p)
    };
    // The boxes are a necessary condition only. A disc's box holds its
    // corners, so a span from a cap's rim to a split point just past it (the
    // partner wall's seam) reads as on the cap: a sliver arc off both faces.
    // Beside a rim round, that sliver runs within a hair of the partner's
    // real section over the round, tangent to it at the rim, and the
    // partner's chart cannot tell the two apart. A plane face that is a
    // disc cap alone (one whole circle, no holes) is read in closed form and
    // proves such a span off it; any other outline keeps the boxes'
    // decision.
    let disc_cap = contacts
        .face
        .and_then(|plane| disc_cap::DiscCap::read(topo, plane, circle, tol));
    // A plane face's box is only a necessary condition too: the box of an
    // end face split into a disc part and a rectangle part along a line
    // holds both halves of a bore circle centred on that line, so the half
    // on the rectangle would go to the disc part (and then be skipped as a
    // duplicate for the rectangle). A plane face whose outline is lines and
    // circular arcs proves a span off it when the span's midpoint lies
    // outside and no outline carrier meets the circle within the span.
    //
    // A cylinder face's box is a necessary condition too: a cavity wall the
    // slots of a fused tool cut into rulings spans the slots' gaps, so the
    // cap circle's arcs across them would go to the wall where it has no
    // material. A cylinder face read exactly by its rulings and coaxial arcs
    // proves such a span of its own cross-section off it.
    let span_off_outline = |fid: FaceId, span: (f64, f64)| {
        plane_span_off_outline(topo, fid, circle, span, tol).unwrap_or(false)
            || cylinder_span_off_face(topo, fid, circle, span, tol).unwrap_or(false)
    };

    // Pass 1: determine which arcs survive the AABB filter, *before*
    // allocating any topology vertices. Otherwise dropping an arc could
    // leave its crossing vertices orphaned in the topology (no edges
    // reference them) — visible to any downstream pass that iterates all
    // vertices. We also split each surviving arc into sub-arcs of span
    // ≤ π so the resulting `EdgeCurve::Circle` is unambiguous: several
    // downstream consumers (tessellation's `shorter_arc_range` in
    // `tessellate/mod.rs`, wire sampling in `topology/builder.rs`)
    // interpret an open circle edge as the *shorter* arc between its
    // endpoints, so a span > π would be flipped to the complementary
    // arc and break face splitting/classification.
    //
    // Each survivor records the inserted crossing points along with
    // their (t, 3D) values; pass 2 then materialises just those
    // vertices (in order) and builds the edges.
    //
    // Each point is `(t, 3D point, original-crossing-index-or-None)`.
    // Endpoints carry `Some(crossing_index)` so we can dedup with
    // adjacent arcs sharing the same crossing vertex; midpoints
    // (inserted to keep span ≤ π) carry `None` and always get a fresh
    // vertex allocation.
    let n = crossings.len();
    // The gate for spans that end on a hole of the pair's plane face.
    let plan = contacts
        .certificate
        .as_ref()
        .map(|certificate| certificate.plan(crossings));
    let mut survivors: Vec<Vec<(f64, Point3, Option<usize>)>> = Vec::new();
    let mut kept_spans = Vec::new();
    for i in 0..n {
        let (t0, _p0) = crossings[i];
        // Wrap to next crossing; for the last arc that means going back to
        // the first crossing through the seam (t0 → t1 + 2π).
        let next_i = (i + 1) % n;
        let (mut t1, _p1) = crossings[next_i];
        if t1 <= t0 {
            t1 += std::f64::consts::TAU;
        }

        // Validate before evaluating the midpoint or collecting any survivor;
        // pass 2 is the first point at which this writer mutates topology.
        validate_section_range("phase_ff split-circle writer", (t0, t1))?;

        let t_mid = (t0 + t1) * 0.5;
        let mid_3d = circle.evaluate(t_mid);
        let on_pair = in_both(mid_3d)
            && !disc_cap.as_ref().is_some_and(|cap| cap.span_off((t0, t1)))
            && !span_off_outline(face_a, (t0, t1))
            && !span_off_outline(face_b, (t0, t1));
        let kept = match &plan {
            Some(plan) => {
                let elsewhere = plane_section_certificate::Elsewhere::of(on_pair);
                plan.keep(i, (t0, t1), elsewhere)? != plane_section_certificate::Kept::No
            }
            None => on_pair,
        };
        if !kept {
            log::debug!(
                "FF: drop closed-circle arc {i}/{n} (midpoint {mid_3d:?} outside face pair, \
                 or the span off the plane face)"
            );
            continue;
        }

        // Split into sub-arcs each spanning STRICTLY less than π by inserting
        // midpoint vertices at evenly spaced t-values. A span of exactly π is a
        // diametric semicircle: its two endpoints cannot distinguish it from its
        // complement, so the downstream "shorter arc" interpretation is
        // ambiguous AND the assembler's endpoint-keyed edge merge would collapse
        // two distinct semicircles (e.g. the north/south halves of a sphere's
        // section circle) into one edge. Dividing by a hair under π forces a
        // midpoint vertex for any span ≥ π, giving each piece distinct
        // endpoints.
        let arc_span = t1 - t0;
        let n_sub = (arc_span / (std::f64::consts::PI * 0.999)).ceil().max(1.0) as usize;
        let step = arc_span / n_sub as f64;
        let mut points: Vec<(f64, Point3, Option<usize>)> = Vec::with_capacity(n_sub + 1);
        points.push((t0, crossings[i].1, Some(i)));
        for k in 1..n_sub {
            let tk = t0 + step * k as f64;
            points.push((tk, circle.evaluate(tk), None));
        }
        points.push((t1, crossings[next_i].1, Some(next_i)));

        survivors.push(points);
        kept_spans.push(i);
    }
    if let Some(plan) = &plan {
        plan.certify_hole_splits(&kept_spans)?;
    }

    let spans: Vec<(f64, f64)> = survivors
        .iter()
        .filter_map(|points| Some((points.first()?.0, points.last()?.0)))
        .collect();
    if let Some(refusal) = contacts.pinch(&spans, |p| circle.project(p), circle.radius(), tol) {
        return Err(refusal);
    }

    // Subdivision arithmetic must preserve strict order too. Check every
    // range that pass 2 will write before resolving its first vertex.
    for arc_points in &survivors {
        for pair in arc_points.windows(2) {
            validate_section_range(
                "phase_ff split-circle subdivided writer",
                (pair[0].0, pair[1].0),
            )?;
        }
    }

    // Pass 2: allocate vertices only for crossings/midpoints used by
    // surviving arcs, then materialise edges + pave blocks.
    let mut crossing_vids: Vec<Option<remus_topology::vertex::VertexId>> = vec![None; n];
    let resolve_crossing =
        |topo: &mut Topology, arena: &GfaArena, p: Point3| -> remus_topology::vertex::VertexId {
            super::helpers::find_nearby_pave_vertex(topo, arena, p, tol)
                .or_else(|| find_nearby_face_vertex(topo, face_a, p, tol))
                .or_else(|| find_nearby_face_vertex(topo, face_b, p, tol))
                .unwrap_or_else(|| topo.add_vertex(Vertex::new(p, tol.linear)))
        };

    // A geometrically identical arc may already exist from an earlier pair
    // sharing a face (e.g. both hemispheres of a faceted sphere paired with
    // the same coplanar box face yield the same equator arc). Re-emitting it
    // would hand the shared face two coincident sections and corrupt its
    // split. First pair wins; the later pair contributes nothing new to the
    // shared face anyway (the circle lies along its twin's region boundary).
    let close_pts = |a: Point3, b: Point3| (a - b).length() < tol.linear * 10.0;
    let arc_exists = |arena: &GfaArena, p_s: Point3, p_e: Point3, p_m: Point3| -> bool {
        arena.curves.iter().any(|c| {
            let EdgeCurve::Circle(existing) = &c.curve else {
                return false;
            };
            let shares_face = c.face_a == face_a
                || c.face_a == face_b
                || c.face_b == face_a
                || c.face_b == face_b;
            if !shares_face
                || (existing.center() - circle.center()).length() > tol.linear * 10.0
                || (existing.radius() - circle.radius()).abs() > tol.linear * 10.0
            {
                return false;
            }
            let s = existing.evaluate(c.t_range.0);
            let e = existing.evaluate(c.t_range.1);
            let m = existing.evaluate(0.5 * (c.t_range.0 + c.t_range.1));
            close_pts(m, p_m)
                && ((close_pts(s, p_s) && close_pts(e, p_e))
                    || (close_pts(s, p_e) && close_pts(e, p_s)))
        })
    };

    let mut emitted = 0_usize;
    let num_survivors = survivors.len();
    for (a_idx, arc_points) in survivors.into_iter().enumerate() {
        // Walk consecutive (t, point) pairs to emit one edge per sub-arc.
        for w in arc_points.windows(2) {
            let (t_s, p_s, idx_s) = w[0];
            let (t_e, p_e, idx_e) = w[1];

            let p_m = circle.evaluate(0.5 * (t_s + t_e));
            if arc_exists(arena, p_s, p_e, p_m) {
                log::debug!(
                    "FF: skip duplicate closed-circle arc t=[{t_s:.4},{t_e:.4}] \
                     for {face_a:?}/{face_b:?}"
                );
                continue;
            }

            // Midpoints (idx None) resolve like crossings: one can land on an
            // existing operand vertex (a rim seam) and must adopt it, not
            // mint a position-duplicate.
            let start_vid = match idx_s {
                Some(ci) => {
                    *crossing_vids[ci].get_or_insert_with(|| resolve_crossing(topo, arena, p_s))
                }
                None => resolve_crossing(topo, arena, p_s),
            };
            let end_vid = match idx_e {
                Some(ci) => {
                    *crossing_vids[ci].get_or_insert_with(|| resolve_crossing(topo, arena, p_e))
                }
                None => resolve_crossing(topo, arena, p_e),
            };
            let mut edge = Edge::new(start_vid, end_vid, EdgeCurve::Circle(circle.clone()));
            edge.set_trim(Some((t_s, t_e)));
            let edge_id = topo.add_edge(edge);
            arena
                .section_edge_origins
                .insert(edge_id.index(), (face_a.index(), face_b.index()));

            let start_pave = Pave::new(start_vid, t_s);
            let end_pave = Pave::new(end_vid, t_e);
            let pb = PaveBlock::new(edge_id, start_pave, end_pave);
            let pb_id = arena.pave_blocks.alloc(pb);

            let curve_index = arena.curves.len();
            arena.curves.push(IntersectionCurveDS {
                curve: EdgeCurve::Circle(circle.clone()),
                face_a,
                face_b,
                // The full-circle bbox is a safe over-approximation for any arc.
                bbox: raw.bbox,
                pave_blocks: vec![pb_id],
                t_range: (t_s, t_e),
                paved: false,
            });

            arena.interference.ff.push(Interference::FF {
                f1: face_a,
                f2: face_b,
                curve_index,
            });
            emitted += 1;

            log::debug!(
                "FF: split closed circle arc {a_idx}/{num_survivors}: \
                 faces {face_a:?}/{face_b:?} t=[{t_s:.4},{t_e:.4}] \
                 edge={edge_id:?} pb={pb_id:?}"
            );
        }
    }

    log::debug!("FF: emitted {emitted}/{n} arcs after AABB filter for {face_a:?}/{face_b:?}");
    Ok(())
}

/// Compute AABB for a NURBS curve.
fn nurbs_curve_bbox(curve: &remus_math::nurbs::curve::NurbsCurve) -> Aabb3 {
    let (t0, t1) = curve.domain();
    let n: usize = 32;
    let points: Vec<Point3> = (0..=n)
        .map(|i| {
            let t = t0 + (t1 - t0) * (i as f64 / n as f64);
            ParametricCurve::evaluate(curve, t)
        })
        .collect();
    Aabb3::from_points(points)
}

// ── FF curve boundary filtering ──────────────────────────────────────

/// Apply the plane-side polygon clips to a band-trimmed Line raw curve.
/// Mirrors the plane×plane combination arms for a curve that already went
/// through the exact band-window trim.
fn clip_trimmed_line_to_planes(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    raw: RawCurve,
    tol: Tolerance,
) -> Option<RawCurve> {
    let clip_a = clip_line_to_face(topo, fa, &raw, tol);
    let clip_b = clip_line_to_face(topo, fb, &raw, tol);
    match (clip_a, clip_b) {
        (FaceClip::Empty, _) | (_, FaceClip::Empty) => None,
        (FaceClip::Range(a), FaceClip::Range(b)) => {
            trim_raw_line(&raw, a.0.max(b.0), a.1.min(b.1), tol)
        }
        (FaceClip::Range(r), FaceClip::Indeterminate)
        | (FaceClip::Indeterminate, FaceClip::Range(r)) => trim_raw_line(&raw, r.0, r.1, tol),
        (FaceClip::Indeterminate, FaceClip::Indeterminate) => Some(raw),
    }
}

/// Shrink a `Line` raw curve to the fractional sub-range `[f0, f1]` of its
/// current extent, recomputing endpoints, parameter range, and bbox.
///
/// Returns `None` when the trimmed segment is shorter than `tol.linear`
/// (touching or disjoint clip ranges — no real overlap).
fn trim_raw_line(raw: &RawCurve, f0: f64, f1: f64, tol: Tolerance) -> Option<RawCurve> {
    let span = raw.t_range.1 - raw.t_range.0;
    let t0 = raw.t_range.0 + f0 * span;
    let t1 = raw.t_range.0 + f1 * span;
    let seg = raw.p_end - raw.p_start;
    if (f1 - f0) * seg.length() < tol.linear {
        return None;
    }
    let p0 = raw.p_start + seg * f0;
    let p1 = raw.p_start + seg * f1;
    let bbox = Aabb3 {
        min: Point3::new(p0.x().min(p1.x()), p0.y().min(p1.y()), p0.z().min(p1.z())),
        max: Point3::new(p0.x().max(p1.x()), p0.y().max(p1.y()), p0.z().max(p1.z())),
    };
    Some(RawCurve {
        curve: raw.curve.clone(),
        bbox,
        t_range: (t0, t1),
        p_start: p0,
        p_end: p1,
    })
}

/// Outcome of clipping a Line raw curve to a planar face's outer polygon.
///
/// The two "no overlap" causes are kept distinct: `Empty` means a valid
/// convex polygon was built and the line provably lies outside it (the
/// section should be dropped), while `Indeterminate` means the polygon
/// could not be built or is non-convex (the caller should conservatively
/// keep the untrimmed curve, since the Cyrus-Beck clip is only correct
/// for convex polygons).
#[derive(Debug)]
enum FaceClip {
    /// Fractional `[t_min, t_max]` sub-range of the raw line inside the face.
    Range((f64, f64)),
    /// Convex polygon built; line lies entirely outside it.
    Empty,
    /// Polygon could not be built or is non-convex — keep raw curve.
    Indeterminate,
}

/// A pair of full circular caps admits one exact common chord interval.
/// Testing each disc for an individual hit is insufficient: the two chord
/// intervals can be disjoint on the same infinite plane-plane line.
fn clip_line_to_two_discs(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    raw: &RawCurve,
    tol: Tolerance,
) -> FaceClip {
    let (Some(a), Some(b)) = (
        circular_cap_clip::closed_disc(topo, fa, tol),
        circular_cap_clip::closed_disc(topo, fb, tol),
    ) else {
        return FaceClip::Indeterminate;
    };
    let direction = raw.p_end - raw.p_start;
    let length_squared = direction.length_squared();
    if !length_squared.is_finite() {
        return FaceClip::Indeterminate;
    }
    if length_squared <= tol.linear * tol.linear {
        return FaceClip::Empty;
    }
    let interval = |circle: remus_math::curves::Circle3D| {
        let delta = raw.p_start - circle.center();
        let center_t = -delta.dot(direction) / length_squared;
        // Keep the closest point relative to the circle center. Adding the
        // world origin before subtracting it again can round a translated
        // near-tangent chord entirely outside the disc.
        let relative_foot = delta + direction * center_t;
        let radial_squared = relative_foot.length_squared();
        let half_squared = circle.radius() * circle.radius() - radial_squared;
        if !center_t.is_finite() || !radial_squared.is_finite() || !half_squared.is_finite() {
            return Err(());
        }
        if half_squared <= 0.0 {
            return Ok(None);
        }
        let half_t = (half_squared / length_squared).sqrt();
        let bounds = (center_t - half_t, center_t + half_t);
        if !bounds.0.is_finite() || !bounds.1.is_finite() {
            return Err(());
        }
        Ok(Some(bounds))
    };
    let (a, b) = match (interval(a), interval(b)) {
        (Ok(Some(a)), Ok(Some(b))) => (a, b),
        (Err(()), _) | (_, Err(())) => return FaceClip::Indeterminate,
        (Ok(None), _) | (_, Ok(None)) => return FaceClip::Empty,
    };
    let lo = a.0.max(b.0).max(0.0);
    let hi = a.1.min(b.1).min(1.0);
    if (hi - lo) * length_squared.sqrt() > tol.linear {
        FaceClip::Range((lo, hi))
    } else {
        FaceClip::Empty
    }
}

/// Decide plane×plane Line membership exactly when both trimmed faces have a
/// single convex polygonal boundary. Holes and non-convex outlines can contain
/// disjoint material windows, which [`FaceClip::Range`] intentionally reduces
/// to a hull range; those cases must keep the conservative sampled fallback.
fn exact_plane_line_in_both(
    topo: &Topology,
    fa: FaceId,
    fb: FaceId,
    raw: &RawCurve,
    tol: Tolerance,
) -> Option<bool> {
    if !plane_face_has_exact_line_clip(topo, fa) || !plane_face_has_exact_line_clip(topo, fb) {
        return None;
    }
    match (
        clip_line_to_face(topo, fa, raw, tol),
        clip_line_to_face(topo, fb, raw, tol),
    ) {
        (FaceClip::Empty, _) | (_, FaceClip::Empty) => Some(false),
        (FaceClip::Range(a), FaceClip::Range(b)) =>
        // Point contact is measured in model space, independent of the
        // untrimmed carrier's length.
        {
            Some((a.1.min(b.1) - a.0.max(b.0)) * (raw.p_end - raw.p_start).length() > tol.linear)
        }
        (FaceClip::Range(_) | FaceClip::Indeterminate, FaceClip::Indeterminate)
        | (FaceClip::Indeterminate, FaceClip::Range(_)) => None,
    }
}

fn plane_face_has_exact_line_clip(topo: &Topology, face_id: FaceId) -> bool {
    let Ok(face) = topo.face(face_id) else {
        return false;
    };
    if !matches!(face.surface(), FaceSurface::Plane { .. }) || !face.inner_wires().is_empty() {
        return false;
    }
    let Ok(wire) = topo.wire(face.outer_wire()) else {
        return false;
    };
    let edges: Vec<_> = wire
        .edges()
        .iter()
        .filter_map(|oe| {
            let edge = topo.edge(oe.edge()).ok()?;
            matches!(edge.curve(), EdgeCurve::Line).then_some((edge.start(), edge.end()))
        })
        .collect();
    if edges.len() != wire.edges().len() || edges.len() < 3 {
        return false;
    }
    let Some(mut vertices) = chain_edge_vertices(&edges) else {
        return false;
    };
    if vertices.first() == vertices.last() {
        vertices.pop();
    }
    let points: Option<Vec<_>> = vertices
        .into_iter()
        .map(|vertex| {
            topo.vertex(vertex)
                .ok()
                .map(remus_topology::vertex::Vertex::point)
        })
        .collect();
    let Some(points) = points else {
        return false;
    };
    let FaceSurface::Plane { normal, .. } = face.surface() else {
        return false;
    };
    let frame =
        super::super::builder::plane_frame::PlaneFrame::from_normal_and_point(*normal, points[0]);
    let polygon: Vec<_> = points
        .into_iter()
        .map(|point| {
            let uv = frame.project(point);
            (uv.x(), uv.y())
        })
        .collect();
    polygon_is_convex(&polygon)
}

/// Orders connected edges without repeatedly scanning all unconsumed edges.
fn chain_edge_vertices<T>(edges: &[(T, T)]) -> Option<Vec<T>>
where
    T: Copy + Eq + std::hash::Hash,
{
    let (&(first_start, first_end), rest) = edges.split_first()?;
    let mut incident: DetHashMap<T, Vec<usize>> =
        DetHashMap::with_capacity_and_hasher(edges.len(), DetState);
    for (index, &(start, end)) in edges.iter().enumerate() {
        incident.entry(start).or_default().push(index);
        incident.entry(end).or_default().push(index);
    }

    let mut used = vec![false; edges.len()];
    used[0] = true;
    let mut vertices = Vec::with_capacity(edges.len() + 1);
    vertices.extend([first_start, first_end]);
    for _ in rest {
        let &current = vertices.last()?;
        let candidates = incident.get_mut(&current)?;
        let index = loop {
            let candidate = candidates.pop()?;
            if !used[candidate] {
                break candidate;
            }
        };
        used[index] = true;
        let (start, end) = edges[index];
        vertices.push(if start == current { end } else { start });
    }
    Some(vertices)
}

#[cfg(test)]
mod edge_chaining_tests {
    #![allow(clippy::expect_used)]

    use super::chain_edge_vertices;

    #[test]
    fn chains_large_wire_with_adversarial_storage_order() {
        const EDGE_COUNT: usize = 10_000;
        let mut edges = Vec::with_capacity(EDGE_COUNT);
        edges.push((0, 1));
        edges.push((EDGE_COUNT - 1, 0));
        edges.extend((1..EDGE_COUNT - 1).rev().map(|start| (start, start + 1)));

        let vertices = chain_edge_vertices(&edges).expect("the wire is connected");

        assert_eq!(vertices.len(), EDGE_COUNT + 1);
        assert_eq!(vertices.first(), vertices.last());
    }
}

/// Clip a Line curve to a planar face's boundary polygon.
fn clip_line_to_face(topo: &Topology, face_id: FaceId, raw: &RawCurve, tol: Tolerance) -> FaceClip {
    let Ok(face) = topo.face(face_id) else {
        return FaceClip::Indeterminate;
    };
    let FaceSurface::Plane { normal, .. } = face.surface() else {
        return FaceClip::Indeterminate;
    };
    // Exact disc check (B32): a planar face bounded by a single closed circle
    // is a disc cap. A section line lying entirely outside the disc cannot
    // split the face — it touches only the infinite carrier plane (e.g. a
    // disjoint tool cap plane grazing a stock wall 0.27 outside the disc).
    // The polygon clipper below only handles straight-edge outlines and keeps
    // such lines conservatively, so they survive as spurious splits.
    // DROP-ONLY: a line touching the disc keeps the historic conservative
    // behavior (Indeterminate) — trimming overlapping lines to the disc
    // interval disturbed tangent wall/cap contacts that need their full
    // sections. Only a clean miss is dropped.
    if face.inner_wires().is_empty()
        && let Ok(wire) = topo.wire(face.outer_wire())
        && wire.edges().len() == 1
        && let Some(oe) = wire.edges().first()
        && let Ok(edge) = topo.edge(oe.edge())
        && edge.start() == edge.end()
        && let EdgeCurve::Circle(circle) = edge.curve()
    {
        let frame = super::super::builder::plane_frame::PlaneFrame::from_normal_and_point(
            *normal,
            circle.center(),
        );
        let c2 = frame.project(circle.center());
        let s2 = frame.project(raw.p_start);
        let e2 = frame.project(raw.p_end);
        let (cx, cy) = (c2.x(), c2.y());
        let (sx, sy) = (s2.x(), s2.y());
        let (ex, ey) = (e2.x(), e2.y());
        let r_tol = circle.radius() + tol.linear;
        // Line-disc overlap fractions for the segment p(t) = s + t*(e-s).
        // Solved in the plane frame (orthonormal: distances preserved).
        let dx = ex - sx;
        let dy = ey - sy;
        let fx = sx - cx;
        let fy = sy - cy;
        let a = dx * dx + dy * dy;
        // Degenerate (point) segment: keep iff the point touches the disc.
        if a <= 1e-24 {
            if fx * fx + fy * fy <= r_tol * r_tol {
                return FaceClip::Indeterminate;
            }
            return FaceClip::Empty;
        }
        let b = 2.0 * (fx * dx + fy * dy);
        let c = fx * fx + fy * fy - r_tol * r_tol;
        let disc = b * b - 4.0 * a * c;
        if disc < 0.0 {
            return FaceClip::Empty;
        }
        let sq = disc.sqrt();
        let r0 = (-b - sq) / (2.0 * a);
        let r1 = (-b + sq) / (2.0 * a);
        if r1.min(1.0) < r0.max(0.0) {
            return FaceClip::Empty;
        }
        return FaceClip::Indeterminate;
    }
    let Ok(wire) = topo.wire(face.outer_wire()) else {
        return FaceClip::Indeterminate;
    };
    if !wire.edges().iter().all(|oe| {
        topo.edge(oe.edge())
            .is_ok_and(|e| matches!(e.curve(), EdgeCurve::Line))
    }) {
        return FaceClip::Indeterminate;
    }

    // Chain edges by shared vertex IDs rather than trusting stored
    // orientation flags — wires from external builders may carry
    // inconsistent `is_forward` flags, and a mis-ordered polygon makes
    // the clip silently truncate the range.
    let mut edges: Vec<(
        remus_topology::vertex::VertexId,
        remus_topology::vertex::VertexId,
    )> = Vec::new();
    for oe in wire.edges() {
        let Ok(edge) = topo.edge(oe.edge()) else {
            return FaceClip::Indeterminate;
        };
        edges.push((edge.start(), edge.end()));
    }
    if edges.len() < 3 {
        return FaceClip::Indeterminate;
    }
    let Some(mut vert_ids) = chain_edge_vertices(&edges) else {
        return FaceClip::Indeterminate;
    };
    if vert_ids.first() == vert_ids.last() {
        vert_ids.pop();
    }
    let mut verts = Vec::with_capacity(vert_ids.len());
    for vid in vert_ids {
        let Ok(v) = topo.vertex(vid) else {
            return FaceClip::Indeterminate;
        };
        verts.push(v.point());
    }
    if verts.len() < 3 {
        return FaceClip::Indeterminate;
    }

    let frame =
        super::super::builder::plane_frame::PlaneFrame::from_normal_and_point(*normal, verts[0]);
    let poly: Vec<(f64, f64)> = verts
        .iter()
        .map(|v| {
            let uv = frame.project(*v);
            (uv.x(), uv.y())
        })
        .collect();
    let s = frame.project(raw.p_start);
    let e = frame.project(raw.p_end);
    // Cyrus-Beck is only correct for convex polygons. For a non-convex
    // outline (e.g. a faceted scoop-ramp side face, whose profile is a
    // staircase, or a notched cavity floor) use the general crossing-based
    // clip so the section is still trimmed to the face's true extent. Leaving
    // it untrimmed lets a perpendicular plane×plane section span the union of
    // both faces' bounding boxes and cross a rounded-rect corner arc mid-edge,
    // which forces the downstream planar arrangement to bail.
    if !polygon_is_convex(&poly) {
        return match clip_line_to_polygon_general((s.x(), s.y()), (e.x(), e.y()), &poly, tol.linear)
        {
            Some(range) => FaceClip::Range(range),
            None => FaceClip::Empty,
        };
    }
    match clip_line_to_polygon((s.x(), s.y()), (e.x(), e.y()), &poly, tol.linear) {
        Some(range) => FaceClip::Range(range),
        None => FaceClip::Empty,
    }
}

/// Test whether a simple polygon is convex via a signed-cross-product
/// sweep: all consecutive edge turns must share the same sign.
///
/// Collinear vertices (zero cross product) are tolerated. Degenerate
/// polygons (< 3 vertices) are reported non-convex.
fn polygon_is_convex(polygon: &[(f64, f64)]) -> bool {
    let n = polygon.len();
    if n < 3 {
        return false;
    }
    let mut sign: i32 = 0;
    for i in 0..n {
        let a = polygon[i];
        let b = polygon[(i + 1) % n];
        let c = polygon[(i + 2) % n];
        let cross = (b.0 - a.0) * (c.1 - b.1) - (b.1 - a.1) * (c.0 - b.0);
        if cross.abs() < 1e-12 {
            continue;
        }
        let s = if cross > 0.0 { 1 } else { -1 };
        if sign == 0 {
            sign = s;
        } else if s != sign {
            return false;
        }
    }
    true
}

/// Cyrus-Beck line-polygon clipping. Handles CCW and CW winding.
///
/// Only correct for convex polygons — callers must gate non-convex
/// outlines (see [`polygon_is_convex`]).
fn clip_line_to_polygon(
    start: (f64, f64),
    end: (f64, f64),
    polygon: &[(f64, f64)],
    linear: f64,
) -> Option<(f64, f64)> {
    let n = polygon.len();
    if n < 3 {
        return None;
    }
    let dx = end.0 - start.0;
    let dy = end.1 - start.1;
    let area2: f64 = (0..n)
        .map(|i| {
            let j = (i + 1) % n;
            polygon[i].0 * polygon[j].1 - polygon[j].0 * polygon[i].1
        })
        .sum();
    let sign = if area2 >= 0.0 { 1.0 } else { -1.0 };
    let d_len = dx.hypot(dy);
    if d_len < 1e-12 {
        return None;
    }
    let mut t_min = 0.0_f64;
    let mut t_max = 1.0_f64;
    for i in 0..n {
        let j = (i + 1) % n;
        let ex = polygon[j].0 - polygon[i].0;
        let ey = polygon[j].1 - polygon[i].1;
        let nx = -ey * sign;
        let ny = ex * sign;
        let denom = nx * dx + ny * dy;
        let num = nx * (start.0 - polygon[i].0) + ny * (start.1 - polygon[i].1);
        // Parallelism must be judged relative to |n|·|d|: `denom` is an
        // unnormalized dot product, so an absolute epsilon misreads a section
        // line COLLINEAR with a polygon edge (a coplanar partner face meeting
        // the clip face exactly along that edge — e.g. a lofted wall's top
        // chord lying in the partner cap's plane) as a genuine crossing. The
        // ratio −num/denom of two roundoff residues then clips the span to a
        // garbage sliver or empties it, and which of the two happens varies
        // per edge — nondeterministic partial section emission.
        let n_len = nx.hypot(ny);
        if n_len < 1e-12 {
            continue;
        }
        if denom.abs() < n_len * d_len * 1e-9 {
            let start_distance = num / n_len;
            let end_distance = (num + denom) / n_len;
            // Do not turn roundoff-scale straddling of a nominally collinear
            // boundary into two independently computed trim vertices. This
            // band is far below the adversarial/real crossing scale; larger
            // straddles still compute the exact crossing parameter below.
            if start_distance.abs() <= 1e-7 && end_distance.abs() <= 1e-7 {
                continue;
            }
            // A near-parallel segment can still drift across the edge by up
            // to d_len·1e-9 over its length, so dropping on the start point
            // alone would discard a segment that genuinely enters the face —
            // reject only when BOTH endpoints sit outside the band
            // (num + denom is the end point's signed offset).
            let start_outside = num < -n_len * 1e-9;
            let end_outside = num + denom < -n_len * 1e-9;
            if start_outside && end_outside {
                return None;
            }
            if start_outside == end_outside {
                continue;
            }
        }
        let t = -num / denom;
        if denom > 0.0 {
            t_min = t_min.max(t);
        } else {
            t_max = t_max.min(t);
        }
        if (t_min - t_max) * d_len > linear {
            return None;
        }
    }
    if (t_max - t_min) * d_len <= linear {
        return None;
    }
    Some((t_min.max(0.0), t_max.min(1.0)))
}

/// Clip a line segment `start`→`end` to an arbitrary (possibly non-convex)
/// simple polygon, returning the fractional `[t_min, t_max]` range that bounds
/// the in-polygon portion(s), or `None` when the segment never enters the
/// polygon.
///
/// The intersection of a line with a non-convex polygon can be several disjoint
/// intervals; this returns their convex hull (first entry to last exit). That
/// is exactly what section trimming needs — a conservative single span that no
/// longer over-reaches past the face, while still covering every in-face part.
/// Crossings are found at each polygon edge; the parametric midpoints between
/// consecutive crossings are classified by a point-in-polygon test so that
/// grazing/collinear touches do not spuriously open an interval.
fn clip_line_to_polygon_general(
    start: (f64, f64),
    end: (f64, f64),
    polygon: &[(f64, f64)],
    linear: f64,
) -> Option<(f64, f64)> {
    use remus_math::predicates::point_in_polygon;
    use remus_math::vec::Point2;

    let n = polygon.len();
    if n < 3 {
        return None;
    }
    let dx = end.0 - start.0;
    let dy = end.1 - start.1;
    let d_len = dx.hypot(dy);
    if d_len < 1e-12 {
        return None;
    }

    // Collect t-parameters along the segment where it crosses a polygon edge.
    let mut ts: Vec<f64> = vec![0.0, 1.0];
    for i in 0..n {
        let j = (i + 1) % n;
        let (ax, ay) = polygon[i];
        let (bx, by) = polygon[j];
        let ex = bx - ax;
        let ey = by - ay;
        // Solve start + t*d = a + u*e for t (segment param) and u (edge param).
        let denom = dx * ey - dy * ex;
        if denom.abs() < 1e-15 {
            continue; // parallel
        }
        let t = ((ax - start.0) * ey - (ay - start.1) * ex) / denom;
        let u = ((ax - start.0) * dy - (ay - start.1) * dx) / denom;
        if (-1e-9..=1.0 + 1e-9).contains(&u) {
            ts.push(t.clamp(0.0, 1.0));
        }
    }
    ts.compact_sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    ts.dedup_by(|a, b| (*a - *b).abs() * d_len <= linear);

    let poly_pts: Vec<Point2> = polygon.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let mut lo = f64::MAX;
    let mut hi = f64::MIN;
    for w in ts.windows(2) {
        let (ta, tb) = (w[0], w[1]);
        if (tb - ta) * d_len <= linear {
            continue;
        }
        let tm = 0.5 * (ta + tb);
        let mid = Point2::new(start.0 + dx * tm, start.1 + dy * tm);
        if point_in_polygon(mid, &poly_pts) {
            lo = lo.min(ta);
            hi = hi.max(tb);
        }
    }
    if (hi - lo) * d_len <= linear {
        return None;
    }
    Some((lo.max(0.0), hi.min(1.0)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]
    use super::*;

    /// A quarter torus band (`u` from 0 to π/2, so `y ≥ 0`) and a cylinder
    /// of the tube's radius whose axis runs along `+y` through the core
    /// circle at `u = 0` (a pipe leg on the band's end disc). The pair skips
    /// the marcher only when the leg lies on the other side of the end plane
    /// (`y ≤ 0`). A leg on the band's side crosses the band's interior,
    /// also on a torus a hair from a horn (`R − r = 1e-8`), where reading
    /// the window's slack at the inner equator (`tol / (R − r)`, 10 radians)
    /// once let the same-side pair through (#2514 review).
    #[test]
    fn a_leg_on_the_bands_side_of_its_end_plane_is_marched() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::{CylindricalSurface, ToroidalSurface};
        use remus_topology::face::Face;
        use remus_topology::wire::{OrientedEdge, Wire};
        use std::f64::consts::{FRAC_PI_2, TAU};

        let (x, y, z) = (
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        let origin = Point3::new(0.0, 0.0, 0.0);
        let major = 40.0;
        // (minor radius, leg's axial range, whether the skip must be taken):
        // a leg on the band's side is never skipped; one beyond the end
        // plane is, on an ordinary torus. Near a horn the band's certified
        // window widens past the plane (1.4e-3 rad), so the skip is not
        // proven there and the pair is marched, which is no wrong answer.
        let cases = [
            (12.5, -2.0, 0.0, Some(true)),
            (12.5, 0.0, 2.0, Some(false)),
            (major - 1e-8, -2.0, 0.0, None),
            (major - 1e-8, 0.0, 2.0, Some(false)),
        ];
        for (minor, v0, v1, expected) in cases {
            {
                let mut topo = Topology::new();
                let torus =
                    ToroidalSurface::with_axis_and_ref_dir(origin, major, minor, z, x).unwrap();
                let closed = |topo: &mut Topology, c: Circle3D, forward: bool| {
                    let v = topo.add_vertex(Vertex::new(c.evaluate(0.0), 1e-7));
                    let mut edge = Edge::new(v, v, EdgeCurve::Circle(c));
                    edge.set_trim(Some((0.0, TAU)));
                    let e = topo.add_edge(edge);
                    topo.add_wire(Wire::new(vec![OrientedEdge::new(e, forward)], true).unwrap())
                };
                let meridian = |u: f64| {
                    let radial = x * u.cos() + y * u.sin();
                    Circle3D::new_with_ref(origin + radial * major, radial.cross(z), minor, radial)
                        .unwrap()
                };
                // The sense of the loops whose band is the quarter.
                let mut band = None;
                for forward in [true, false] {
                    let outer = closed(&mut topo, meridian(0.0), forward);
                    let inner = closed(&mut topo, meridian(FRAC_PI_2), !forward);
                    let face = topo.add_face(Face::new(
                        outer,
                        vec![inner],
                        FaceSurface::Torus(torus.clone()),
                    ));
                    if let Some((g0, g1)) = torus_extent::torus_u_gap(&topo, face, &torus).unwrap()
                        && (g1 - g0 - 1.5 * std::f64::consts::PI).abs() < 1e-2
                    {
                        band = Some(face);
                    }
                }
                let band = band.expect("one sense of the loops is the quarter band");
                let foot = origin + x * major;
                let cylinder = CylindricalSurface::new(foot, y, minor).unwrap();
                let rim = |v: f64| Circle3D::new_with_ref(foot + y * v, y, minor, x).unwrap();
                // Two rims joined by a seam used once each way, as a
                // primitive's wall is.
                let (c0, c1) = (rim(v0), rim(v1));
                let s0 = topo.add_vertex(Vertex::new(c0.evaluate(0.0), 1e-7));
                let s1 = topo.add_vertex(Vertex::new(c1.evaluate(0.0), 1e-7));
                let mut bottom = Edge::new(s0, s0, EdgeCurve::Circle(c0));
                bottom.set_trim(Some((0.0, TAU)));
                let mut top = Edge::new(s1, s1, EdgeCurve::Circle(c1));
                top.set_trim(Some((0.0, TAU)));
                let (bottom, top) = (topo.add_edge(bottom), topo.add_edge(top));
                let seam = topo.add_edge(Edge::new(s0, s1, EdgeCurve::Line));
                let wall = topo.add_wire(
                    Wire::new(
                        vec![
                            OrientedEdge::new(bottom, true),
                            OrientedEdge::new(seam, true),
                            OrientedEdge::new(top, false),
                            OrientedEdge::new(seam, false),
                        ],
                        true,
                    )
                    .unwrap(),
                );
                let leg = topo.add_face(Face::new(wall, vec![], FaceSurface::Cylinder(cylinder)));
                let tol = Tolerance::default();
                for (fa, fb) in [(band, leg), (leg, band)] {
                    let skipped =
                        torus_cylinder_faces_meet_on_their_meridian_plane(&topo, fa, fb, tol)
                            .unwrap();
                    if let Some(expected) = expected {
                        assert_eq!(
                            skipped, expected,
                            "minor {minor}, leg over y in [{v0}, {v1}]"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn opposed_torus_cylinder_end_planes_preserve_real_curves_and_overlap() {
        use remus_math::surfaces::{CylindricalSurface, ToroidalSurface};
        for scale in [0.1, 1.0, 100.0] {
            for direction in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 2.0, 3.0)] {
                let torus = ToroidalSurface::with_axis(
                    Point3::new(3.0, -2.0, 5.0),
                    12.0 * scale,
                    3.0 * scale,
                    direction,
                )
                .unwrap();
                let axis = -torus.y_axis();
                let centre = torus.center() + torus.x_axis() * torus.major_radius();
                let tol = Tolerance::default();
                let u = (0.0, std::f64::consts::FRAC_PI_2);
                for (shift, radius_delta, expected) in
                    [(2.0, 0.0, true), (0.0, 0.0, false), (0.0, 0.5, true)]
                {
                    let cylinder = CylindricalSurface::new(
                        centre + torus.z_axis() * (shift * scale),
                        axis,
                        (3.0 + radius_delta) * scale,
                    )
                    .unwrap();
                    assert_eq!(
                        torus_cylinder_opposed_end_planes(
                            &torus,
                            u,
                            &cylinder,
                            (0.0, 4.0 * scale),
                            tol
                        ),
                        expected
                    );
                    // Any real axial overlap must retain the intersection path.
                    assert!(!torus_cylinder_opposed_end_planes(
                        &torus,
                        u,
                        &cylinder,
                        (-1e-4 * scale, 4.0 * scale),
                        tol
                    ));
                    // Patches on the same side are not separated by this plane.
                    assert!(!torus_cylinder_opposed_end_planes(
                        &torus,
                        u,
                        &cylinder,
                        (-4.0 * scale, 0.0),
                        tol
                    ));
                }
                let cylinder =
                    CylindricalSurface::new(centre + torus.z_axis() * scale, axis, 3.0 * scale)
                        .unwrap();
                // A periodic shift of the angular window describes the same patch.
                assert!(torus_cylinder_opposed_end_planes(
                    &torus,
                    (std::f64::consts::TAU, u.1),
                    &cylinder,
                    (0.0, 4.0 * scale),
                    tol
                ));
                assert!(!torus_cylinder_opposed_end_planes(
                    &torus,
                    (0.0, std::f64::consts::PI),
                    &cylinder,
                    (0.0, 4.0 * scale),
                    tol
                ));
                let tilted = CylindricalSurface::new(
                    centre + torus.z_axis() * scale,
                    axis + torus.z_axis() * 0.001,
                    3.0 * scale,
                )
                .unwrap();
                assert!(!torus_cylinder_opposed_end_planes(
                    &torus,
                    u,
                    &tilted,
                    (0.0, 4.0 * scale),
                    tol
                ));
            }
        }
    }

    /// Re-checks of remus#2322: circles within rounding of the faces' boxes,
    /// which the sampled filter drops, are dropped by the in-both filter
    /// itself and never reach the restriction. At z = 1e9 a radius-10 circle
    /// stands 4e-6 under a coaxial cylindrical band 4e-6 tall; on a sphere of
    /// radius 10 centred at (1e9, 0, 0), the radius-8 section at z = 6 misses
    /// a 1 × 1 planar face whose left edge stands at x = 1e9 + 8 + 4e-6. Each
    /// misses its box grown by ten tolerances by about 3e-6, inside the
    /// rounding of coordinates near 1e9 (about 3.6e-6), so the exact test
    /// calls it within rounding; passed on, the restriction's budget keep or
    /// its fine-run keep (samples inside the plane extent's margin) took it
    /// whole and the writer emitted it off the face.
    #[test]
    fn circles_within_rounding_of_the_boxes_are_dropped_by_the_in_both_filter() {
        use remus_math::{
            curves::Circle3D,
            surfaces::{CylindricalSurface, SphericalSurface},
        };
        use remus_topology::{
            face::Face,
            wire::{OrientedEdge, Wire},
        };
        use std::f64::consts::TAU;
        let tol = Tolerance::default();
        let z = Vec3::new(0.0, 0.0, 1.0);
        let full_circle = |topo: &mut Topology, centre: Point3, radius: f64, at: Point3| {
            let vertex = topo.add_vertex(Vertex::new(at, 1e-7));
            let circle = Circle3D::new_with_ref(centre, z, radius, at - centre).unwrap();
            let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
            edge.set_trim(Some((0.0, TAU)));
            (vertex, topo.add_edge(edge))
        };
        let section = |centre: Point3, radius: f64| {
            let start = centre + Vec3::new(radius, 0.0, 0.0);
            let circle =
                Circle3D::new_with_ref(centre, z, radius, Vec3::new(1.0, 0.0, 0.0)).unwrap();
            RawCurve {
                bbox: circle_bbox(&circle),
                curve: EdgeCurve::Circle(circle),
                p_start: start,
                p_end: start,
                t_range: (0.0, TAU),
            }
        };
        let grown = |topo: &Topology, face: FaceId| {
            compute_face_bbox(topo, face, tol)
                .unwrap()
                .expanded(tol.linear * 10.0)
        };
        let verdicts = |topo: &Topology, fa: FaceId, fb: FaceId, raw: &RawCurve| {
            let (bb_a, bb_b) = (grown(topo, fa), grown(topo, fb));
            let EdgeCurve::Circle(circle) = &raw.curve else {
                unreachable!()
            };
            let (surf_a, surf_b) = (
                topo.face(fa).unwrap().surface().clone(),
                topo.face(fb).unwrap().surface().clone(),
            );
            (
                circle_meets_both_boxes(circle, raw.t_range, bb_a, bb_b),
                in_both_filter_keeps(topo, fa, fb, &surf_a, &surf_b, raw, bb_a, bb_b, tol, false),
            )
        };

        // The cylindrical band 4e-6 above the circle.
        let mut topo = Topology::new();
        let z0 = 1e9;
        let cylinder = CylindricalSurface::new(Point3::new(0.0, 0.0, z0), z, 10.0).unwrap();
        let rim = |topo: &mut Topology, v: f64| {
            full_circle(
                topo,
                Point3::new(0.0, 0.0, z0 + v),
                10.0,
                cylinder.evaluate(0.0, v),
            )
        };
        let (bottom_vertex, bottom) = rim(&mut topo, 4e-6);
        let (top_vertex, top) = rim(&mut topo, 8e-6);
        let seam = topo.add_edge(Edge::new(bottom_vertex, top_vertex, EdgeCurve::Line));
        let wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(bottom, true),
                    OrientedEdge::new(seam, true),
                    OrientedEdge::new(top, false),
                    OrientedEdge::new(seam, false),
                ],
                true,
            )
            .unwrap(),
        );
        let band = topo.add_face(Face::new(wire, vec![], FaceSurface::Cylinder(cylinder)));
        let raw = section(Point3::new(0.0, 0.0, z0), 10.0);
        assert_eq!(
            verdicts(&topo, band, band, &raw),
            (CircleBoxMeet::WithinRounding, false)
        );

        // The upper hemisphere and the planar face beside its section.
        let mut topo = Topology::new();
        let centre = Point3::new(1e9, 0.0, 0.0);
        let (_, equator) = full_circle(&mut topo, centre, 10.0, centre + Vec3::new(10.0, 0.0, 0.0));
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(equator, true)], true).unwrap());
        let sphere = SphericalSurface::new(centre, 10.0).unwrap();
        let hemisphere = topo.add_face(Face::new(wire, vec![], FaceSurface::Sphere(sphere)));
        let left = 1e9 + 8.0 + 4e-6;
        let corners = [
            Point3::new(left, -0.5, 6.0),
            Point3::new(left + 1.0, -0.5, 6.0),
            Point3::new(left + 1.0, 0.5, 6.0),
            Point3::new(left, 0.5, 6.0),
        ];
        let vertices: Vec<_> = corners
            .iter()
            .map(|&p| topo.add_vertex(Vertex::new(p, 1e-7)))
            .collect();
        let edges: Vec<_> = (0..4)
            .map(|i| {
                let edge = Edge::new(vertices[i], vertices[(i + 1) % 4], EdgeCurve::Line);
                OrientedEdge::new(topo.add_edge(edge), true)
            })
            .collect();
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        let plane = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane { normal: z, d: 6.0 },
        ));
        let raw = section(Point3::new(1e9, 0.0, 6.0), 8.0);
        assert_eq!(
            verdicts(&topo, hemisphere, plane, &raw),
            (CircleBoxMeet::WithinRounding, false)
        );
    }

    #[test]
    fn convex_sphere_patch_rejects_only_proven_outside_circles() {
        use remus_math::{curves::Circle3D, surfaces::SphericalSurface};
        use remus_topology::{
            face::Face,
            wire::{OrientedEdge, Wire},
        };
        for scale in [0.1, 1.0, 100.0] {
            for reversed in [false, true] {
                let mut topo = Topology::new();
                let center = Point3::new(2.0, -3.0, 4.0);
                let x = Vec3::new(1.0, 2.0, 3.0).normalize().unwrap();
                let y = x.cross(Vec3::new(0.0, 0.0, 1.0)).normalize().unwrap();
                let z = x.cross(y);
                let axes = [x, y, z];
                let vertices: Vec<_> = axes
                    .iter()
                    .map(|v| topo.add_vertex(Vertex::new(center + *v * scale, 1e-7)))
                    .collect();
                let mut edges = Vec::new();
                for i in 0..3 {
                    let j = (i + 1) % 3;
                    let circle =
                        Circle3D::new_with_ref(center, axes[i].cross(axes[j]), scale, axes[i])
                            .unwrap();
                    let (start, end, trim) = if reversed {
                        (vertices[j], vertices[i], (std::f64::consts::FRAC_PI_2, 0.0))
                    } else {
                        (vertices[i], vertices[j], (0.0, std::f64::consts::FRAC_PI_2))
                    };
                    let mut edge = Edge::new(start, end, EdgeCurve::Circle(circle));
                    edge.set_trim(Some(trim));
                    edges.push(OrientedEdge::new(topo.add_edge(edge), !reversed));
                }
                let wire = topo.add_wire(Wire::new(edges, true).unwrap());
                let sphere = SphericalSurface::new(center, scale).unwrap();
                let surface = FaceSurface::Sphere(sphere.clone());
                let mut face = Face::new(wire, vec![], surface.clone());
                face.set_reversed(reversed);
                let fid = topo.add_face(face);
                let tol = Tolerance::default();
                assert!(
                    convex_spherical_patch_normals(&topo, fid, &sphere, tol)
                        .unwrap()
                        .is_some()
                );
                for (offset, expected) in [(-0.5, 0), (0.5, 1)] {
                    let circle = Circle3D::new_with_ref(
                        center + x * (offset * scale),
                        x,
                        0.75_f64.sqrt() * scale,
                        y,
                    )
                    .unwrap();
                    let point = circle.evaluate(0.0);
                    let raw = RawCurve {
                        bbox: Aabb3::from_points([
                            center - Vec3::new(scale, scale, scale),
                            center + Vec3::new(scale, scale, scale),
                        ]),
                        curve: EdgeCurve::Circle(circle),
                        p_start: point,
                        p_end: point,
                        t_range: (0.0, std::f64::consts::TAU),
                    };
                    let result = restrict_curves_to_faces(
                        &topo,
                        fid,
                        fid,
                        &surface,
                        &surface,
                        &FaceBand::NONE,
                        &FaceBand::NONE,
                        vec![raw],
                        tol,
                        &mut JunctionRegistry::default(),
                        &mut FaceExtents::default(),
                    )
                    .unwrap();
                    assert_eq!(
                        result.len(),
                        expected,
                        "scale={scale} reversed={reversed} offset={offset}"
                    );
                }
                let holed = topo.add_face(Face::new(wire, vec![wire], surface));
                assert!(
                    convex_spherical_patch_normals(&topo, holed, &sphere, tol)
                        .unwrap()
                        .is_none()
                );
            }
        }
    }

    #[test]
    fn tangent_torus_boundary_keeps_exact_arc_and_rejects_near_misses() {
        use remus_math::{
            curves::Circle3D,
            surfaces::{CylindricalSurface, ToroidalSurface},
        };
        use remus_topology::{
            face::Face,
            wire::{OrientedEdge, Wire},
        };
        for scale in [0.01, 1.0, 100.0] {
            let torus = ToroidalSurface::with_axis(
                Point3::new(2.0, -3.0, 4.0),
                8.0 * scale,
                3.0 * scale,
                Vec3::new(1.0, 2.0, 3.0),
            )
            .unwrap();
            let radial = torus.x_axis();
            let centre = torus.center() + radial * torus.major_radius();
            let axis = radial.cross(torus.z_axis());
            let circle =
                Circle3D::new_with_ref(centre, axis, torus.minor_radius(), radial).unwrap();
            for domain in [(1.6, 3.1), (6.0, 6.8), (3.1, 1.6)] {
                let mut topo = Topology::new();
                let start = topo.add_vertex(Vertex::new(circle.evaluate(domain.0), 1e-7));
                let end = topo.add_vertex(Vertex::new(circle.evaluate(domain.1), 1e-7));
                let mut edge = Edge::new(start, end, EdgeCurve::Circle(circle.clone()));
                edge.set_trim(Some(domain));
                let eid = topo.add_edge(edge);
                // Only the source boundary arc and partner carrier are needed
                // by this helper; the full face splitting is covered by STEP.
                let wire =
                    topo.add_wire(Wire::new(vec![OrientedEdge::new(eid, true)], false).unwrap());
                let fa = topo.add_face(Face::new(wire, vec![], FaceSurface::Torus(torus.clone())));
                for (offset, radius_delta, expected) in
                    [(0.0, 0.0, 1), (1e-5, 0.0, 0), (0.0, 1e-5, 0)]
                {
                    let cylinder = CylindricalSurface::new(
                        centre + torus.z_axis() * offset,
                        axis,
                        torus.minor_radius() + radius_delta,
                    )
                    .unwrap();
                    let fb =
                        topo.add_face(Face::new(wire, vec![], FaceSurface::Cylinder(cylinder)));
                    for (a, b) in [(fa, fb), (fb, fa)] {
                        let sections =
                            tangent_torus_boundary_sections(&topo, a, b, Tolerance::default())
                                .unwrap();
                        assert_eq!(sections.len(), expected);
                        for section in sections {
                            assert!(matches!(section.curve, EdgeCurve::Circle(_)));
                            assert_eq!(
                                section.t_range,
                                (domain.0.min(domain.1), domain.0.max(domain.1))
                            );
                            for t in [
                                section.t_range.0,
                                f64::midpoint(section.t_range.0, section.t_range.1),
                                section.t_range.1,
                            ] {
                                let p = section.curve.evaluate_with_endpoints(
                                    t,
                                    section.p_start,
                                    section.p_end,
                                );
                                assert!((p - circle.evaluate(t)).length() < 1e-7);
                            }
                        }
                    }
                }
            }
        }
    }

    /// A marched NURBS trace that re-traces a tangent rim within the
    /// tangency conditioning band is dropped; a trace that leaves the
    /// circle, or the same trace on a pair whose normals cross, is kept.
    #[test]
    fn marched_trace_of_tangent_rim_is_dropped_and_crossings_are_kept() {
        use remus_math::{
            curves::Circle3D,
            nurbs::fitting::interpolate,
            surfaces::{CylindricalSurface, ToroidalSurface},
        };
        let tol = Tolerance::default();
        for scale in [0.01, 1.0, 100.0] {
            let torus = ToroidalSurface::with_axis(
                Point3::new(2.0, -3.0, 4.0),
                8.0 * scale,
                3.0 * scale,
                Vec3::new(1.0, 2.0, 3.0),
            )
            .unwrap();
            let radial = torus.x_axis();
            let centre = torus.center() + radial * torus.major_radius();
            let axis = radial.cross(torus.z_axis()).normalize().unwrap();
            let r = torus.minor_radius();
            let circle = Circle3D::new_with_ref(centre, axis, r, radial).unwrap();
            let domain = (1.6, 3.1);
            let rim = RawCurve {
                curve: EdgeCurve::Circle(circle.clone()),
                bbox: circle_bbox(&circle),
                t_range: domain,
                p_start: circle.evaluate(domain.0),
                p_end: circle.evaluate(domain.1),
            };
            let tangent = FaceSurface::Cylinder(CylindricalSurface::new(centre, axis, r).unwrap());
            let torus_surface = FaceSurface::Torus(torus.clone());
            let trace = |off_circle: f64| -> RawCurve {
                // The marcher's noise along a tangency: samples displaced
                // along the tube (the cylinder axis) by up to `off_circle`.
                let points: Vec<Point3> = (0..24)
                    .map(|k| {
                        let t = domain.0 + (domain.1 - domain.0) * f64::from(k) / 23.0;
                        let wobble = if k % 2 == 0 { off_circle } else { -off_circle };
                        circle.evaluate(t) + axis * wobble
                    })
                    .collect();
                let nurbs = interpolate(&points, 3).unwrap();
                let t_range = nurbs.domain();
                RawCurve {
                    bbox: Aabb3::from_points(points.iter().copied()),
                    t_range,
                    p_start: points[0],
                    p_end: points[23],
                    curve: EdgeCurve::NurbsCurve(nurbs),
                }
            };
            // The hammer holder's measured deviation, scaled: 1.2e-4 at r = 8.
            let noisy = trace(1.2e-4 * scale);
            for (a, b) in [(&torus_surface, &tangent), (&tangent, &torus_surface)] {
                assert!(
                    is_marched_trace_of_tangent_rim(&noisy, std::slice::from_ref(&rim), a, b, tol),
                    "tangential trace at scale {scale} must be dropped"
                );
            }
            // Past the positional conditioning band √(2·r·δ) it is not the rim.
            let far = trace((2.0 * r * tol.linear * 100.0).sqrt() * 4.0);
            assert!(!is_marched_trace_of_tangent_rim(
                &far,
                std::slice::from_ref(&rim),
                &torus_surface,
                &tangent,
                tol
            ));
            // The same trace against a cylinder whose axis crosses the rim
            // plane: normals meet at a finite angle, so it is a real section.
            let tilted_axis = (axis + radial * 0.3).normalize().unwrap();
            let crossing =
                FaceSurface::Cylinder(CylindricalSurface::new(centre, tilted_axis, r).unwrap());
            assert!(!is_marched_trace_of_tangent_rim(
                &noisy,
                std::slice::from_ref(&rim),
                &torus_surface,
                &crossing,
                tol
            ));
            // Without an exact rim there is nothing to duplicate; the exact
            // circle itself is never a marched trace.
            assert!(!is_marched_trace_of_tangent_rim(
                &noisy,
                &[],
                &torus_surface,
                &tangent,
                tol
            ));
            assert!(!is_marched_trace_of_tangent_rim(
                &rim,
                std::slice::from_ref(&rim),
                &torus_surface,
                &tangent,
                tol
            ));
        }
    }

    fn square_plane_face(topo: &mut Topology, half_extent: f64) -> FaceId {
        use remus_topology::face::Face;
        use remus_topology::wire::{OrientedEdge, Wire};

        let points = [
            Point3::new(-half_extent, -half_extent, 0.0),
            Point3::new(half_extent, -half_extent, 0.0),
            Point3::new(half_extent, half_extent, 0.0),
            Point3::new(-half_extent, half_extent, 0.0),
        ];
        let vertices: Vec<_> = points
            .into_iter()
            .map(|point| topo.add_vertex(Vertex::new(point, 1e-7)))
            .collect();
        let edges: Vec<_> = (0..vertices.len())
            .map(|i| {
                topo.add_edge(Edge::new(
                    vertices[i],
                    vertices[(i + 1) % vertices.len()],
                    EdgeCurve::Line,
                ))
            })
            .collect();
        let wire = topo.add_wire(
            Wire::new(
                edges
                    .into_iter()
                    .map(|edge| OrientedEdge::new(edge, true))
                    .collect(),
                true,
            )
            .unwrap(),
        );
        topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ))
    }

    fn polygon_plane_face(topo: &mut Topology, points: &[Point3]) -> FaceId {
        use remus_topology::face::Face;
        use remus_topology::wire::{OrientedEdge, Wire};

        let vertices: Vec<_> = points
            .iter()
            .copied()
            .map(|point| topo.add_vertex(Vertex::new(point, 1e-7)))
            .collect();
        let edges: Vec<_> = (0..vertices.len())
            .map(|i| {
                topo.add_edge(Edge::new(
                    vertices[i],
                    vertices[(i + 1) % vertices.len()],
                    EdgeCurve::Line,
                ))
            })
            .collect();
        let wire = topo.add_wire(
            Wire::new(
                edges
                    .into_iter()
                    .map(|edge| OrientedEdge::new(edge, true))
                    .collect(),
                true,
            )
            .unwrap(),
        );
        topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ))
    }

    fn raw_line(start: Point3, end: Point3) -> RawCurve {
        RawCurve {
            curve: EdgeCurve::Line,
            bbox: Aabb3::from_points([start, end]),
            t_range: (0.0, (end - start).length()),
            p_start: start,
            p_end: end,
        }
    }

    /// Whether phase FF keeps the tube's outer equator (the circle of radius
    /// 6 in `z = 0`) as a section of a torus face `2 · half_width` wide round
    /// the ring (a band between two meridian circles, the whole tube) and a
    /// round plate of radius 10 in `z = 0` holed to `hole`: one answer per
    /// operand order.
    fn narrow_torus_band_section_kept(half_width: f64, hole: f64) -> Vec<bool> {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::ToroidalSurface;
        use remus_topology::face::Face;
        use remus_topology::wire::{OrientedEdge, Wire};
        use std::f64::consts::{PI, TAU};

        let (x, y, z) = (
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        let origin = Point3::new(0.0, 0.0, 0.0);
        let torus = ToroidalSurface::with_axis_and_ref_dir(origin, 5.0, 1.0, z, x).unwrap();
        let meridian = |u: f64| {
            let radial = x * u.cos() + y * u.sin();
            let c = Circle3D::new_with_ref(origin + radial * 5.0, radial.cross(z), 1.0, radial)
                .unwrap();
            assert!((c.evaluate(1.3) - torus.evaluate(u, 1.3)).length() < 1e-12);
            c
        };
        let (u0, u1) = (PI / 24.0 - half_width, PI / 24.0 + half_width);
        let section = Circle3D::new_with_ref(origin, z, 6.0, x).unwrap();
        let raw = RawCurve {
            curve: EdgeCurve::Circle(section.clone()),
            bbox: Aabb3::from_points([Point3::new(-6.0, -6.0, 0.0), Point3::new(6.0, 6.0, 0.0)]),
            t_range: (0.0, TAU),
            p_start: section.evaluate(0.0),
            p_end: section.evaluate(TAU),
        };

        // Either sense of the loops gives one of the two bands; the narrow
        // one is the face whose extent leaves the rest of the ring out.
        let mut narrow = 0;
        let mut answers = Vec::new();
        for forward in [true, false] {
            let mut topo = Topology::new();
            // A holed round plate: a square plate or a whole disc takes the
            // exact box-oval trim, an annulus leaves the section to the
            // sampler.
            let plane = {
                let mut ring = |radius: f64, forward: bool| {
                    let rim = Circle3D::new_with_ref(origin, z, radius, x).unwrap();
                    let v = topo.add_vertex(Vertex::new(rim.evaluate(0.0), 1e-7));
                    let mut edge = Edge::new(v, v, EdgeCurve::Circle(rim));
                    edge.set_trim(Some((0.0, TAU)));
                    let e = topo.add_edge(edge);
                    topo.add_wire(Wire::new(vec![OrientedEdge::new(e, forward)], true).unwrap())
                };
                let outer = ring(10.0, true);
                let hole = ring(hole, false);
                topo.add_face(Face::new(
                    outer,
                    vec![hole],
                    FaceSurface::Plane { normal: z, d: 0.0 },
                ))
            };
            let mut loop_at = |u: f64, forward: bool| {
                let c = meridian(u);
                let v = topo.add_vertex(Vertex::new(c.evaluate(0.0), 1e-7));
                let mut edge = Edge::new(v, v, EdgeCurve::Circle(c));
                edge.set_trim(Some((0.0, TAU)));
                let e = topo.add_edge(edge);
                topo.add_wire(Wire::new(vec![OrientedEdge::new(e, forward)], true).unwrap())
            };
            let outer = loop_at(u0, forward);
            let inner = loop_at(u1, !forward);
            let band = topo.add_face(Face::new(
                outer,
                vec![inner],
                FaceSurface::Torus(torus.clone()),
            ));
            let Some((g0, g1)) = super::torus_extent::torus_u_gap(&topo, band, &torus).unwrap()
            else {
                continue;
            };
            if (g1 - g0) < TAU - 0.1 {
                continue;
            }
            narrow += 1;
            let surf_plane = topo.face(plane).unwrap().surface().clone();
            let surf_band = topo.face(band).unwrap().surface().clone();
            let tol = Tolerance::default();
            for (fa, fb, sa, sb) in [
                (plane, band, &surf_plane, &surf_band),
                (band, plane, &surf_band, &surf_plane),
            ] {
                // Each face's own band, as phase FF builds it.
                let band_a = face_v_band(&topo, fa, sa, tol).unwrap();
                let band_b = face_v_band(&topo, fb, sb, tol).unwrap();
                let kept = restrict_curves_to_faces(
                    &topo,
                    fa,
                    fb,
                    sa,
                    sb,
                    &band_a,
                    &band_b,
                    vec![raw.clone()],
                    tol,
                    &mut JunctionRegistry::default(),
                    &mut FaceExtents::default(),
                )
                .unwrap();
                answers.push(!kept.is_empty());
            }
        }
        assert_eq!(narrow, 1, "one sense of the loops is the narrow band");
        answers
    }

    /// A band 0.01 wide crossed by a plate holed to radius 2 along the tube's
    /// outer equator: the crossing is shorter than both sample grids'
    /// spacing unless the fine grid is sized by the band's width, and the
    /// section was dropped (#2502 re-check). A closed circle the fine grid
    /// keeps is passed on whole, as every circle is; the face splitter trims
    /// it.
    #[test]
    fn a_plane_section_crossing_a_narrow_torus_band_is_kept() {
        assert_eq!(
            narrow_torus_band_section_kept(0.005, 2.0),
            [true, true],
            "the crossing at u = π/24 was dropped"
        );
        // A band 0.001 wide asks for a grid past the budget: the section is
        // kept unread.
        assert_eq!(narrow_torus_band_section_kept(0.0005, 2.0), [true, true]);
    }

    /// The same band 0.001 wide, its grid past the budget, against a plate
    /// holed to radius 8: the equator lies wholly in the hole, holds no
    /// point of the plate, and is dropped, as the in-budget grid dropped it
    /// before the band's window sized it (#2502 second re-check).
    #[test]
    fn a_section_wholly_in_a_plate_hole_is_dropped_past_the_grid_budget() {
        assert_eq!(narrow_torus_band_section_kept(0.0005, 8.0), [false, false]);
        // Its in-budget neighbour, a band 0.01 wide.
        assert_eq!(narrow_torus_band_section_kept(0.005, 8.0), [false, false]);
    }

    /// The drop past the grid budget takes a circle only when all of it lies
    /// within the linear tolerance of the plate: a circle of radius 1e6
    /// centred on the plate but tilted 5e-11 (inside the angular tolerance)
    /// lifts its rim 5e-5 off it and is kept, while the untilted circle in
    /// the same hole is dropped.
    #[test]
    fn a_tilted_circle_is_not_read_as_lying_in_a_plate_hole() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::SphericalSurface;
        use remus_topology::face::Face;
        use remus_topology::wire::{OrientedEdge, Wire};
        use std::f64::consts::TAU;

        let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let origin = Point3::new(0.0, 0.0, 0.0);
        let mut topo = Topology::new();
        let mut ring = |radius: f64, forward: bool| {
            let rim = Circle3D::new_with_ref(origin, z, radius, x).unwrap();
            let v = topo.add_vertex(Vertex::new(rim.evaluate(0.0), 1e-7));
            let mut edge = Edge::new(v, v, EdgeCurve::Circle(rim));
            edge.set_trim(Some((0.0, TAU)));
            let e = topo.add_edge(edge);
            topo.add_wire(Wire::new(vec![OrientedEdge::new(e, forward)], true).unwrap())
        };
        let outer = ring(3e6, true);
        let hole = ring(2e6, false);
        let plate_surface = FaceSurface::Plane { normal: z, d: 0.0 };
        let plate = topo.add_face(Face::new(outer, vec![hole], plate_surface.clone()));
        let ball = FaceSurface::Sphere(SphericalSurface::new(origin, 1e6).unwrap());
        let inside = |tilt: f64| {
            let normal = Vec3::new(0.0, tilt.sin(), tilt.cos());
            let section = Circle3D::new(origin, normal, 1e6).unwrap();
            let raw = RawCurve {
                curve: EdgeCurve::Circle(section.clone()),
                bbox: Aabb3::from_points([
                    Point3::new(-1e6, -1e6, -1.0),
                    Point3::new(1e6, 1e6, 1.0),
                ]),
                t_range: (0.0, TAU),
                p_start: section.evaluate(0.0),
                p_end: section.evaluate(TAU),
            };
            closed_circle_inside_plane_hole(
                &topo,
                [(plate, &plate_surface), (plate, &ball)],
                &raw,
                Tolerance {
                    angular: 1e-10,
                    ..Tolerance::default()
                },
            )
        };
        assert!(inside(0.0));
        assert!(!inside(5e-11));
    }

    #[test]
    fn fine_sample_count_refuses_an_aliasing_clamp() {
        assert_eq!(fine_sample_count(1173.0, 0.8, 24), Some(11_730));
        assert_eq!(fine_sample_count(22.261, 0.44, 24), Some(405));
        assert_eq!(fine_sample_count(2000.0, 0.8, 24), None);
    }

    #[test]
    fn exact_plane_line_clip_finds_sub_sample_overlap() {
        let mut topo = Topology::new();
        let a = square_plane_face(&mut topo, 0.01);
        let b = square_plane_face(&mut topo, 0.01);
        // With 16 uniform samples this asymmetric 201 mm segment never probes
        // the 0.02 mm mutual window around x=0.
        let raw = raw_line(Point3::new(-100.0, 0.0, 0.0), Point3::new(101.0, 0.0, 0.0));

        assert_eq!(
            exact_plane_line_in_both(&topo, a, b, &raw, Tolerance::default()),
            Some(true)
        );
    }

    #[test]
    fn exact_plane_line_clip_rejects_overlapping_aabbs_without_face_overlap() {
        let mut topo = Topology::new();
        let lower_left = polygon_plane_face(
            &mut topo,
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            ],
        );
        let upper_right = polygon_plane_face(
            &mut topo,
            &[
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
            ],
        );
        // Both face AABBs contain x=0, y=0.9, but the two triangular material
        // intervals only touch at x=0.1 and have no linear overlap.
        let raw = raw_line(Point3::new(-10.0, 0.9, 0.0), Point3::new(10.0, 0.9, 0.0));

        assert_eq!(
            exact_plane_line_in_both(&topo, lower_left, upper_right, &raw, Tolerance::default()),
            Some(false)
        );
    }

    #[test]
    fn exact_plane_line_clip_defers_nonconvex_outlines() {
        let mut topo = Topology::new();
        let concave = polygon_plane_face(
            &mut topo,
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(2.0, 2.0, 0.0),
                Point3::new(0.0, 2.0, 0.0),
            ],
        );
        let convex = square_plane_face(&mut topo, 2.0);
        let raw = raw_line(Point3::new(-3.0, 1.0, 0.0), Point3::new(3.0, 1.0, 0.0));

        assert_eq!(
            exact_plane_line_in_both(&topo, concave, convex, &raw, Tolerance::default()),
            None
        );
    }

    fn writer_state(
        topo: &Topology,
        arena: &GfaArena,
    ) -> (usize, usize, usize, usize, usize, usize) {
        (
            topo.num_vertices(),
            topo.num_edges(),
            arena.pave_blocks.len(),
            arena.curves.len(),
            arena.interference.ff.len(),
            arena.section_edge_origins.len(),
        )
    }

    #[test]
    fn phase_ff_refuses_missing_boundary_authority_before_mutation() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::SphericalSurface;
        use remus_topology::face::Face;
        use remus_topology::shell::Shell;
        use remus_topology::solid::Solid;
        use remus_topology::wire::{OrientedEdge, Wire};

        let mut topo = Topology::new();
        let plane_face = square_plane_face(&mut topo, 2.0);
        let plane_shell = topo.add_shell(Shell::new(vec![plane_face]).unwrap());
        let plane_solid = topo.add_solid(Solid::new(plane_shell, vec![]));

        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        let seam = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let circle_edge = topo.add_edge(Edge::new(seam, seam, EdgeCurve::Circle(circle)));
        let sphere_wire =
            topo.add_wire(Wire::new(vec![OrientedEdge::new(circle_edge, true)], true).unwrap());
        let sphere = SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 1.0).unwrap();
        let sphere_face =
            topo.add_face(Face::new(sphere_wire, vec![], FaceSurface::Sphere(sphere)));
        let sphere_shell = topo.add_shell(Shell::new(vec![sphere_face]).unwrap());
        let sphere_solid = topo.add_solid(Solid::new(sphere_shell, vec![]));

        let mut arena = GfaArena::new();
        let before = writer_state(&topo, &arena);
        let error = perform(
            &mut topo,
            plane_solid,
            sphere_solid,
            Tolerance::default(),
            &mut arena,
        )
        .unwrap_err();
        assert!(matches!(
            error,
            AlgoError::IntersectionFailed(message)
                if message.contains("face bounding-box sampling")
                    && message.contains(&format!("{circle_edge:?}"))
        ));
        assert_eq!(writer_state(&topo, &arena), before);
    }

    fn assert_range_close(actual: (f64, f64), expected: (f64, f64)) {
        assert!(
            (actual.0 - expected.0).abs() < 1e-12 && (actual.1 - expected.1).abs() < 1e-12,
            "range {actual:?} != {expected:?}"
        );
    }

    fn assert_point_close(actual: Point3, expected: Point3) {
        assert!(
            (actual - expected).length() < 1e-12,
            "point {actual:?} != {expected:?}"
        );
    }

    #[test]
    fn section_range_validator_matrix() {
        use SectionRangeReason::{NonAscending, NonFinite};

        assert_eq!(section_range_reason((0.0, 1.0)), None);
        assert_eq!(section_range_reason((-3.0, -2.0)), None);
        assert_eq!(
            section_range_reason((5.5, std::f64::consts::TAU + 0.5)),
            None,
            "periodic ranges may intentionally cross 2pi"
        );
        assert_eq!(section_range_reason((f64::NAN, 1.0)), Some(NonFinite));
        assert_eq!(section_range_reason((0.0, f64::INFINITY)), Some(NonFinite));
        assert_eq!(section_range_reason((1.0, 1.0)), Some(NonAscending));
        assert_eq!(section_range_reason((2.0, 1.0)), Some(NonAscending));
    }

    #[test]
    fn raw_curve_collection_validator_refuses_invalid_range_before_filtering() {
        let raw = |t_range| RawCurve {
            curve: EdgeCurve::Line,
            bbox: Aabb3::from_points([Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)]),
            t_range,
            p_start: Point3::new(0.0, 0.0, 0.0),
            p_end: Point3::new(1.0, 0.0, 0.0),
        };
        let valid = raw((5.5, std::f64::consts::TAU + 0.5));
        validate_raw_curve_collection("pre-filter test", std::slice::from_ref(&valid)).unwrap();

        for invalid in [(f64::NAN, 1.0), (0.0, f64::INFINITY), (2.0, 1.0)] {
            let curves = vec![valid.clone(), raw(invalid)];
            let err = validate_raw_curve_collection("pre-filter test", &curves).unwrap_err();
            assert!(matches!(err, AlgoError::IntersectionFailed(_)));
            let AlgoError::IntersectionFailed(message) = err else {
                return;
            };
            assert!(message.contains("pre-filter test"));
            assert!(message.contains("curve 1"));
        }
    }

    #[test]
    fn exact_arc_writer_preserves_wrapping_ellipse_range() {
        use remus_math::curves::Ellipse3D;

        let mut topo = Topology::new();
        let face = square_plane_face(&mut topo, 10.0);
        let ellipse = Ellipse3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let expected = (5.5, std::f64::consts::TAU + 0.5);
        let raw = RawCurve {
            curve: EdgeCurve::Ellipse(ellipse.clone()),
            bbox: Aabb3::from_points([Point3::new(-2.0, -1.0, 0.0), Point3::new(2.0, 1.0, 0.0)]),
            t_range: expected,
            p_start: ellipse.evaluate(expected.0),
            p_end: ellipse.evaluate(expected.1),
        };
        let mut arena = GfaArena::new();
        let mut registry = DetHashMap::default();

        emit_exact_arc(
            &mut topo,
            &mut arena,
            face,
            face,
            &raw,
            Tolerance::default(),
            &mut registry,
        )
        .unwrap();

        assert_eq!(arena.curves.len(), 1);
        let ds = &arena.curves[0];
        assert_range_close(ds.t_range, expected);
        assert!(ds.t_range.1 > std::f64::consts::TAU);
        let pb = arena.pave_blocks.get(ds.pave_blocks[0]).unwrap();
        assert_range_close(pb.parameter_range(), expected);
        let edge = topo.edge(pb.original_edge).unwrap();
        assert_range_close(edge.trim().unwrap(), expected);
        assert_eq!(edge.start(), pb.start.vertex);
        assert_eq!(edge.end(), pb.end.vertex);
        assert_point_close(
            topo.vertex(edge.start()).unwrap().point(),
            ellipse.evaluate(expected.0),
        );
        assert_point_close(
            topo.vertex(edge.end()).unwrap().point(),
            ellipse.evaluate(expected.1),
        );
    }

    #[test]
    fn exact_arc_writer_refuses_invalid_range_before_mutation() {
        use remus_math::curves::Ellipse3D;

        let mut topo = Topology::new();
        let face = square_plane_face(&mut topo, 10.0);
        let ellipse = Ellipse3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
            1.0,
        )
        .unwrap();
        let raw = RawCurve {
            curve: EdgeCurve::Ellipse(ellipse.clone()),
            bbox: Aabb3::from_points([Point3::new(-2.0, -1.0, 0.0), Point3::new(2.0, 1.0, 0.0)]),
            t_range: (f64::NAN, 1.0),
            p_start: ellipse.evaluate(0.0),
            p_end: ellipse.evaluate(1.0),
        };
        let mut arena = GfaArena::new();
        let mut registry = DetHashMap::default();
        let before = writer_state(&topo, &arena);

        let err = emit_exact_arc(
            &mut topo,
            &mut arena,
            face,
            face,
            &raw,
            Tolerance::default(),
            &mut registry,
        )
        .unwrap_err();

        assert!(matches!(err, AlgoError::IntersectionFailed(_)));
        assert_eq!(writer_state(&topo, &arena), before);
        assert!(registry.is_empty());
    }

    /// A rim sampled at nine points bounds only its inscribed octagon; the
    /// exact arc extrema close that gap without reaching past the arc.
    #[test]
    fn circle_arc_axis_extrema_bound_rim_exactly() {
        use remus_math::curves::Circle3D;
        use std::f64::consts::{FRAC_PI_2, PI, TAU};

        let bounds = |points: &[Point3]| {
            let mut lo = [f64::INFINITY; 3];
            let mut hi = [f64::NEG_INFINITY; 3];
            for p in points {
                for (k, c) in [p.x(), p.y(), p.z()].into_iter().enumerate() {
                    lo[k] = lo[k].min(c);
                    hi[k] = hi[k].max(c);
                }
            }
            (lo, hi)
        };
        for (normal, reference) in [
            (
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(0.3_f64.cos(), 0.3_f64.sin(), 0.0),
            ),
            (Vec3::new(0.2, -0.6, 1.0), Vec3::new(1.0, 0.4, 0.0)),
        ] {
            let radius = 6.0;
            let centre = Point3::new(10.0, -7.0, 3.0);
            let circle = Circle3D::new_with_ref(centre, normal, radius, reference).unwrap();
            let n = circle.normal();
            let samples: Vec<Point3> = (0..=8)
                .map(|i| circle.evaluate(TAU * f64::from(i) / 8.0))
                .collect();
            let mut exact = samples.clone();
            exact.extend(circle_arc_axis_extrema(&circle, 0.0, TAU));
            let (sample_lo, sample_hi) = bounds(&samples);
            let (lo, hi) = bounds(&exact);
            let c = [centre.x(), centre.y(), centre.z()];
            for (k, nk) in [n.x(), n.y(), n.z()].into_iter().enumerate() {
                // Independent analytic half-extent of a circle on axis k.
                let half = radius * nk.mul_add(-nk, 1.0).max(0.0).sqrt();
                assert!((hi[k] - (c[k] + half)).abs() < 1e-9, "axis {k} max");
                assert!((lo[k] - (c[k] - half)).abs() < 1e-9, "axis {k} min");
            }
            // Negative control: the sampled octagon misses part of the rim.
            assert!(
                (0..3).any(|k| sample_hi[k] < hi[k] - 1e-3 || sample_lo[k] > lo[k] + 1e-3),
                "sampled rim box unexpectedly exact"
            );
        }

        // A trimmed arc keeps only extrema inside its own span, wrapped
        // spans included, so the box never grows past the arc.
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        // Distinct arc parameters; the constant z axis repeats an x extremum.
        let inside = |t0: f64, t1: f64| {
            let mut ts: Vec<f64> = Vec::new();
            for p in circle_arc_axis_extrema(&circle, t0, t1) {
                let t = circle.project(p).rem_euclid(TAU);
                if !ts
                    .iter()
                    .any(|&s| (s - t).abs() < 1e-12 || (s - t).abs() > TAU - 1e-12)
                {
                    ts.push(t);
                }
            }
            ts
        };
        let quarter = inside(0.1, 1.7);
        assert_eq!(quarter.len(), 1);
        assert!((quarter[0] - FRAC_PI_2).abs() < 1e-12);
        let wrapped = inside(TAU - 0.3, TAU + 0.3);
        assert_eq!(wrapped.len(), 1);
        assert!(wrapped[0] < 1e-12 || (wrapped[0] - TAU).abs() < 1e-12);
        assert!(inside(0.2, 1.3).is_empty());
        assert_eq!(inside(PI - 0.1, PI + 0.1).len(), 1);
    }

    #[test]
    fn split_circle_writer_preserves_cyclic_ranges_and_geometry() {
        use remus_math::curves::Circle3D;

        let mut topo = Topology::new();
        let face = square_plane_face(&mut topo, 2.0);
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let raw = RawCurve {
            curve: EdgeCurve::Circle(circle.clone()),
            bbox: Aabb3::from_points([Point3::new(-1.0, -1.0, 0.0), Point3::new(1.0, 1.0, 0.0)]),
            t_range: (0.0, std::f64::consts::TAU),
            p_start: circle.evaluate(0.0),
            p_end: circle.evaluate(std::f64::consts::TAU),
        };
        let crossings = [(0.5, circle.evaluate(0.5)), (5.5, circle.evaluate(5.5))];
        let expected = [(0.5, 3.0), (3.0, 5.5), (5.5, std::f64::consts::TAU + 0.5)];
        let mut arena = GfaArena::new();

        emit_split_circle_arcs(
            &mut topo,
            &mut arena,
            face,
            face,
            &raw,
            &circle,
            &crossings,
            &PlaneFaceContacts::default(),
            Tolerance::default(),
        )
        .unwrap();

        assert_eq!(arena.curves.len(), expected.len());
        for (ds, expected_range) in arena.curves.iter().zip(expected) {
            assert!(ds.t_range.0.is_finite() && ds.t_range.1.is_finite());
            assert_range_close(ds.t_range, expected_range);
            let pb = arena.pave_blocks.get(ds.pave_blocks[0]).unwrap();
            assert_range_close(pb.parameter_range(), expected_range);
            let edge = topo.edge(pb.original_edge).unwrap();
            assert_range_close(edge.trim().unwrap(), expected_range);

            let start = topo.vertex(edge.start()).unwrap().point();
            let end = topo.vertex(edge.end()).unwrap().point();
            let mid = circle.evaluate((expected_range.0 + expected_range.1) * 0.5);
            assert_point_close(start, circle.evaluate(expected_range.0));
            assert_point_close(end, circle.evaluate(expected_range.1));
            assert!(((mid - circle.center()).length() - circle.radius()).abs() < 1e-12);
            assert!(mid.z().abs() < 1e-12);
        }
        assert!(arena.curves.last().unwrap().t_range.1 > std::f64::consts::TAU);
    }

    #[test]
    fn split_circle_writer_refuses_invalid_range_before_mutation() {
        use remus_math::curves::Circle3D;

        let mut topo = Topology::new();
        let face = square_plane_face(&mut topo, 2.0);
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        let raw = RawCurve {
            curve: EdgeCurve::Circle(circle.clone()),
            bbox: Aabb3::from_points([Point3::new(-1.0, -1.0, 0.0), Point3::new(1.0, 1.0, 0.0)]),
            t_range: (0.0, std::f64::consts::TAU),
            p_start: circle.evaluate(0.0),
            p_end: circle.evaluate(std::f64::consts::TAU),
        };
        let mut arena = GfaArena::new();
        let before = writer_state(&topo, &arena);
        let invalid_crossings = [
            vec![
                (0.5, circle.evaluate(0.5)),
                (f64::INFINITY, circle.evaluate(1.0)),
            ],
            vec![(0.5, circle.evaluate(0.5)), (0.5, circle.evaluate(0.5))],
            vec![(1.0, circle.evaluate(1.0)), (0.5, circle.evaluate(0.5))],
        ];

        for crossings in invalid_crossings {
            let err = emit_split_circle_arcs(
                &mut topo,
                &mut arena,
                face,
                face,
                &raw,
                &circle,
                &crossings,
                &PlaneFaceContacts::default(),
                Tolerance::default(),
            )
            .unwrap_err();

            assert!(matches!(err, AlgoError::IntersectionFailed(_)));
            assert_eq!(writer_state(&topo, &arena), before);
        }
    }

    fn boxes(
        a: ([f64; 3], [f64; 3]),
        b: ([f64; 3], [f64; 3]),
    ) -> (remus_math::aabb::Aabb3, remus_math::aabb::Aabb3) {
        let mk = |(lo, hi): ([f64; 3], [f64; 3])| {
            remus_math::aabb::Aabb3::from_points([
                Point3::new(lo[0], lo[1], lo[2]),
                Point3::new(hi[0], hi[1], hi[2]),
            ])
        };
        (mk(a), mk(b))
    }

    #[test]
    fn segment_meets_window_far_shorter_than_sample_pitch() {
        // The goma root: a 20mm generator whose only in-both span is a 0.8mm
        // window. A 16-sample scan (1.27mm pitch) can step right over it; the
        // exact slab clip cannot.
        let (a, b) = boxes(
            ([-1.0, -1.0, 0.0], [1.0, 1.0, 20.3]),
            ([-1.0, -1.0, 11.507], [1.0, 1.0, 12.338]),
        );
        assert!(segment_meets_both_boxes(
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 0.0, 20.3),
            a,
            b
        ));
    }

    #[test]
    fn segment_misses_when_boxes_are_disjoint() {
        let (a, b) = boxes(
            ([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]),
            ([5.0, 5.0, 5.0], [6.0, 6.0, 6.0]),
        );
        assert!(!segment_meets_both_boxes(
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 1.0),
            a,
            b
        ));
    }

    #[test]
    fn segment_stopping_short_of_the_window_is_rejected() {
        // Overlap exists but lies beyond the segment's end: the clip must
        // respect t in [0,1], not treat the segment as an infinite line.
        let (a, b) = boxes(
            ([-1.0, -1.0, 0.0], [1.0, 1.0, 20.0]),
            ([-1.0, -1.0, 15.0], [1.0, 1.0, 16.0]),
        );
        assert!(!segment_meets_both_boxes(
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 0.0, 10.0),
            a,
            b
        ));
    }

    #[test]
    fn axis_parallel_segment_outside_the_slab_is_rejected() {
        // Zero direction component: the degenerate axis is decided by
        // containment alone, and here the segment sits outside the overlap.
        let (a, b) = boxes(
            ([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]),
            ([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]),
        );
        assert!(!segment_meets_both_boxes(
            Point3::new(-5.0, 20.0, 5.0),
            Point3::new(15.0, 20.0, 5.0),
            a,
            b
        ));
        // Same segment, inside the slab this time.
        assert!(segment_meets_both_boxes(
            Point3::new(-5.0, 5.0, 5.0),
            Point3::new(15.0, 5.0, 5.0),
            a,
            b
        ));
    }

    /// The tangency bound covers the whole interval of ratios: at
    /// `1 − d` the derivative there gives `√(d/2)` while `acos` moves
    /// `√(2d)` to 1 (re-check of remus#2322). Checked against the true
    /// largest move over a grid of ratios and errors.
    #[test]
    fn acos_turn_bound_covers_the_whole_ratio_interval() {
        // Production-scale errors at the ends, against the exact move
        // `acos(1 − d) = √(2d)(1 + d/12 + …)`, which floats cannot evaluate
        // at these sizes (re-check of remus#2322: 33.25 · 2⁻⁵³ rounded in).
        for d in [
            8.0 * f64::EPSILON,
            33.25 * 2.0_f64.powi(-53),
            1e-15,
            1e-14,
            1e-13,
        ] {
            let exact = (2.0 * d).sqrt() * (1.0 + d / 12.0);
            for x in [1.0, -1.0] {
                assert!(
                    acos_turn_bound(x, d) >= exact,
                    "bound {} under {exact} at x = {x}, d = {d}",
                    acos_turn_bound(x, d)
                );
            }
        }
        // Errors from 1e-12 up: in use an error is never under 8ε, and a grid
        // finer than the float spacing at ±1 would round past `d` itself.
        for d in [1e-12, 1e-10, 1e-8, 1e-4, 1e-2] {
            let old_local = |x: f64| (d / (1.0 - x * x).sqrt()).min((2.0 * d).sqrt());
            let x = 1.0 - d;
            let truth = x.clamp(-1.0, 1.0).acos();
            assert!(
                old_local(x) < 0.75 * truth,
                "the old pad undershoots at d = {d}"
            );
            for k in 0..=40_i32 {
                let x = (-0.1 * f64::from(k)).mul_add(d, 1.0);
                for x in [x, -x, 0.3] {
                    let centre = x.clamp(-1.0, 1.0).acos();
                    let mut worst = 0.0_f64;
                    for j in 0..=64 {
                        let y = (x - d + 2.0 * d * f64::from(j) / 64.0).clamp(-1.0, 1.0);
                        worst = worst.max((y.acos() - centre).abs());
                    }
                    assert!(
                        acos_turn_bound(x, d) >= worst * (1.0 - 1e-3),
                        "bound {} under {worst} at x = {x}, d = {d}",
                        acos_turn_bound(x, d)
                    );
                }
            }
        }
    }

    #[test]
    fn rounded_crossings_must_not_hide_the_interior_of_a_corner_arc() {
        use remus_math::curves::Circle3D;
        use std::f64::consts::TAU;

        let (x, y, z) = (5.0164, 5.0217_f64, 7.256);
        let r = (100.0 - y * y).sqrt();
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, -y, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            r,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let (wall, upper) = boxes(
            ([-x, -y, -40.0], [x, -y, z]),
            ([-10.0, -10.0, 0.0], [10.0, 10.0, 10.0]),
        );
        let (wall, upper) = (wall.expanded(1e-6), upper.expanded(1e-6));
        // Both scans miss two arcs longer than 0.37. Even the four computed
        // slab crossings round outside, though the arcs have ample interior.
        assert!(r * ((x / r).asin() - (z / r).acos()) > 0.37);
        for n in [16_u32, 44] {
            assert!((0..=n).all(|i| {
                let p = circle.evaluate(TAU * f64::from(i) / f64::from(n));
                !wall.contains_point(p) || !upper.contains_point(p)
            }));
        }
        for range in [(0.0, TAU), (TAU, 0.0)] {
            assert_eq!(
                circle_meets_both_boxes(&circle, range, wall, upper),
                CircleBoxMeet::Proven
            );
        }
    }

    #[test]
    fn shallow_window_around_a_rotated_extremum_survives_rounding() {
        use remus_math::curves::Circle3D;
        use std::f64::consts::TAU;

        // The angular width is tiny, but the arc is over 2,000 units long.
        // An error allowance proportional to the radius hides the entire arc.
        let r = 2.0_f64.powi(34);
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            r,
            Vec3::new(3.0, 4.0, 0.0),
        )
        .unwrap();
        let window = |x| boxes(([x, -r, -1e-6], [2.0 * r, r, 1e-6]), ([0.0; 3], [1.0; 3])).0;
        let inside = window(r - 2.0_f64.powi(-15));
        let outside = window(r.next_up());
        for n in [16_u32, 50] {
            assert!((0..=n).all(|i| {
                !inside.contains_point(circle.evaluate(TAU * f64::from(i) / f64::from(n)))
            }));
        }
        for range in [(0.0, TAU), (TAU, 0.0)] {
            assert_eq!(
                circle_meets_both_boxes(&circle, range, inside, inside),
                CircleBoxMeet::Proven
            );
            assert_ne!(
                circle_meets_both_boxes(&circle, range, outside, outside),
                CircleBoxMeet::Proven
            );
        }
    }

    #[test]
    fn a_peak_retry_must_preserve_the_original_interior_witness() {
        use remus_math::curves::Circle3D;

        let r = 2.0_f64.powi(34);
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            r,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        // A one-ulp shift of the midpoint loses its clearance on the
        // upper side of this narrow window near x = 0.6 r.
        let lo = r * f64::from_bits(0x3fe3_3333_3333_3333);
        let hi = r * f64::from_bits(0x3fe3_3333_3333_339b);
        let (a, b) = boxes(
            ([lo, -2.0 * r, -r], [2.0 * r, 2.0 * r, r]),
            ([-2.0 * r, -2.0 * r, -r], [hi, 2.0 * r, r]),
        );
        for range in [(0.0, 1.0), (1.0, 0.0)] {
            for (first, second) in [(a, b), (b, a)] {
                assert_eq!(
                    circle_meets_both_boxes(&circle, range, first, second),
                    CircleBoxMeet::Proven
                );
            }
        }
    }

    #[test]
    fn a_rounded_amplitude_must_not_collapse_a_half_arc() {
        use remus_math::curves::Circle3D;
        use std::f64::consts::TAU;

        let r = 2.0_f64.powi(34);
        let tilt = 2.0_f64.powi(-10);
        let z = f64::from_bits(0x416f_ffff_0000_0bff);
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(tilt, 0.0, 1.0),
            r,
            Vec3::new(4.0, 3.0, 1.0),
        )
        .unwrap();
        // The computed amplitude rounds down to z. The exact squared
        // maximum 2^68 / (2^20 + 1) lies between z² and next_up(z)².
        // At the extremum y = 0, but either open half contains a real arc.
        for range in [(0.0, TAU), (TAU, 0.0)] {
            for (low, high) in [(0.0, 2.0 * r), (-2.0 * r, 0.0)] {
                for (height, expected) in [
                    (z, CircleBoxMeet::Proven),
                    (z.next_up(), CircleBoxMeet::WithinRounding),
                ] {
                    let (slab, _) = boxes(
                        ([-2.0 * r, low, height], [2.0 * r, high, 2.0 * r]),
                        ([0.0; 3], [1.0; 3]),
                    );
                    assert_eq!(
                        circle_meets_both_boxes(&circle, range, slab, slab),
                        expected
                    );
                }
            }
        }
    }

    #[test]
    fn a_nearly_horizontal_circle_can_still_cross_a_thin_slab() {
        use remus_math::curves::Circle3D;
        use std::f64::consts::TAU;

        let r = 2.0_f64.powi(34);
        let tilt = 2.0_f64.powi(-65);
        let height = r * tilt;
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(tilt, 0.0, 1.0),
            r,
            Vec3::new(3.0, 4.0, 0.0),
        )
        .unwrap();
        for range in [(0.0, TAU), (TAU, 0.0)] {
            // The z amplitude is height / sqrt(1 + tilt²). The lower
            // plane cuts an arc about 262144 units long, the upper misses.
            for (z, expected) in [
                (height * (1.0 - 2.0_f64.powi(-35)), CircleBoxMeet::Proven),
                (height.next_up(), CircleBoxMeet::WithinRounding),
            ] {
                let (slab, _) = boxes(
                    ([-2.0 * r, -2.0 * r, z], [2.0 * r; 3]),
                    ([0.0; 3], [1.0; 3]),
                );
                assert_eq!(
                    circle_meets_both_boxes(&circle, range, slab, slab),
                    expected
                );
            }
        }
    }

    #[test]
    fn tilted_circle_witness_must_be_one_point_in_the_plane() {
        use remus_math::curves::Circle3D;
        use std::f64::consts::TAU;

        let r = 2.0_f64.powi(34);
        let tilt = 2.0_f64.powi(-30);
        // z = -tilt * x on the circle. At the least x of this box,
        // even the greatest possible z is 2^-48 below its lower slab.
        let x = -r + 3.0 * 2.0_f64.powi(-19);
        let z = 16.0_f64.next_down();
        assert_eq!((z + tilt * x).to_bits(), 2.0_f64.powi(-48).to_bits());
        let (slab, _) = boxes(([x, -r, z], [r, r, 32.0]), ([0.0; 3], [1.0; 3]));
        // Lowering that slab opens a real, shallow arc.
        let (hit, _) = boxes(
            ([x, -r, 16.0 - 2.0_f64.powi(-44)], [r, r, 32.0]),
            ([0.0; 3], [1.0; 3]),
        );
        for reference in [
            Vec3::new(tilt + 2.0_f64.powi(-25), 1.0, 1.0),
            Vec3::new(0.0, 1.0, 0.0),
        ] {
            let circle = Circle3D::new_with_ref(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(tilt, 0.0, 1.0),
                r,
                reference,
            )
            .unwrap();
            for range in [(0.0, TAU), (TAU, 0.0)] {
                assert_eq!(
                    circle_meets_both_boxes(&circle, range, hit, hit),
                    CircleBoxMeet::Proven
                );
                assert_ne!(
                    circle_meets_both_boxes(&circle, range, slab, slab),
                    CircleBoxMeet::Proven
                );
            }
        }
    }

    #[test]
    fn rotated_reference_cannot_enlarge_the_geometric_circle() {
        use remus_math::curves::Circle3D;
        use std::f64::consts::TAU;

        let r = 13.0 * 2.0_f64.powi(34);
        // The rounded (1,56) basis makes its x amplitude exceed r by
        // more than one ulp. The true radius is independent of the seam.
        for reference in [Vec3::new(1.0, 56.0, 0.0), Vec3::new(1.0, 0.0, 0.0)] {
            let circle = Circle3D::new_with_ref(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                r,
                reference,
            )
            .unwrap();
            for range in [(0.0, TAU), (TAU, 0.0)] {
                for (x, expected) in [
                    (r.next_up(), CircleBoxMeet::WithinRounding),
                    (r.next_down(), CircleBoxMeet::Proven),
                ] {
                    let (slab, _) =
                        boxes(([x, -r, -1e-6], [2.0 * r, r, 1e-6]), ([0.0; 3], [1.0; 3]));
                    assert_eq!(
                        circle_meets_both_boxes(&circle, range, slab, slab),
                        expected
                    );
                }
            }
        }
    }

    #[test]
    fn a_rounded_corner_is_not_a_witness_for_a_disjoint_circle() {
        use remus_math::curves::Circle3D;
        use std::f64::consts::TAU;

        // 5² + 12² = 13². Moving x up one ulp separates the entire box,
        // even when evaluating the x crossing rounds y back up to 12.
        for scale in [1.0, 2.0_f64.powi(34)] {
            let circle = Circle3D::new_with_ref(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                13.0 * scale,
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let (outside, _) = boxes(
                (
                    [5.0_f64.next_up() * scale, 12.0 * scale, -1.0],
                    [6.0 * scale, 13.0 * scale, 1.0],
                ),
                ([0.0; 3], [1.0; 3]),
            );
            assert_eq!(
                circle_meets_both_boxes(&circle, (0.0, TAU), outside, outside),
                CircleBoxMeet::WithinRounding
            );
        }
    }

    /// Re-check of remus#2322: the radius-13 circle about the origin in the
    /// xy-plane passes through (5, 12), just outside a box whose x runs from
    /// 5.000000000000002. Its computed x = 5 crossing came back at
    /// 5.000000000000001 and, with that axis skipped, read as a point inside:
    /// a crossing must pass all three slabs to prove the circle meets the box.
    #[test]
    fn a_crossing_proves_nothing_off_the_slab_it_was_solved_on() {
        use remus_math::curves::Circle3D;
        use std::f64::consts::TAU;
        assert_eq!(5_i64 * 5 + 12 * 12, 13 * 13);
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            13.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let (just_past, _) = boxes(
            ([5.000_000_000_000_002, 12.0, -1.0], [6.0, 13.0, 1.0]),
            ([0.0; 3], [1.0; 3]),
        );
        assert_eq!(
            circle_meets_both_boxes(&circle, (0.0, TAU), just_past, just_past),
            CircleBoxMeet::WithinRounding
        );
        // A box the circle crosses well inside is proven.
        let (across, _) = boxes(([4.0, 11.0, -1.0], [6.0, 13.0, 1.0]), ([0.0; 3], [1.0; 3]));
        assert_eq!(
            circle_meets_both_boxes(&circle, (0.0, TAU), across, across),
            CircleBoxMeet::Proven
        );
    }

    /// Review of remus#2322: the circle of radius 2098 about the origin in
    /// the xy-plane passes exactly through (640, 1998, 0) (640² + 1998² =
    /// 2098²), the corner of a box whose low x bound is the float just under
    /// 640. The computed crossings of its slab planes land a rounding off the
    /// strict slabs; the test must still find the circle in the box.
    #[test]
    fn circle_meets_a_box_it_touches_at_a_corner_under_rounding() {
        use remus_math::curves::Circle3D;
        use std::f64::consts::TAU;
        assert_eq!(640_i64 * 640 + 1998 * 1998, 2098 * 2098);
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2098.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let (corner, _) = boxes(
            ([640.0_f64.next_down(), 1998.0, -1.0], [641.0, 1999.0, 1.0]),
            ([0.0; 3], [1.0; 3]),
        );
        assert_eq!(
            circle_meets_both_boxes(&circle, (0.0, TAU), corner, corner),
            CircleBoxMeet::WithinRounding
        );
        // A box a hair further out still misses it.
        let (beyond, _) = boxes(
            ([641.0, 1999.0, -1.0], [642.0, 2000.0, 1.0]),
            ([0.0; 3], [1.0; 3]),
        );
        assert_eq!(
            circle_meets_both_boxes(&circle, (0.0, TAU), beyond, beyond),
            CircleBoxMeet::Clear
        );
    }

    /// remus#2305: the wall `y = -5` of a 10 × 10 prism topped at 47.25 meets
    /// a radius-10 sphere at (0, 0, 40) in a circle of radius √75 about
    /// (0, -5, 40). It enters the box the wall shares with the upper
    /// hemisphere only at the two corners, for a 0.3 arc each between
    /// (∓5, 47.07) and (∓4.74, 47.25), and every sample a 16- or 44-point
    /// scan takes misses both. The exact test finds them, keeps an arc over a
    /// window and rejects one that stops short of it, the lower half of the
    /// circle, and a box the circle passes under.
    #[test]
    fn circle_meets_corner_window_far_shorter_than_sample_pitch() {
        use remus_math::curves::Circle3D;
        use std::f64::consts::{PI, TAU};
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, -5.0, 40.0),
            Vec3::new(0.0, 1.0, 0.0),
            75.0_f64.sqrt(),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let (wall, upper) = boxes(
            ([-5.0, -5.0, 0.0], [5.0, -5.0, 47.25]),
            ([-10.0, -10.0, 40.0], [10.0, 10.0, 50.0]),
        );
        let (wall, upper) = (wall.expanded(1e-6), upper.expanded(1e-6));
        let in_both = |t: f64| {
            let p = circle.evaluate(t);
            wall.contains_point(p) && upper.contains_point(p)
        };
        for n in [16_u32, 44] {
            assert!(
                (0..=n).all(|i| !in_both(TAU * f64::from(i) / f64::from(n))),
                "{n} samples unexpectedly find a window"
            );
        }
        assert_eq!(
            circle_meets_both_boxes(&circle, (0.0, TAU), wall, upper),
            CircleBoxMeet::Proven
        );
        // The first window along the circle, from a dense scan.
        let steps = 400_000_u32;
        let window = (0..steps)
            .map(|i| TAU * f64::from(i) / f64::from(steps))
            .find(|&t| in_both(t))
            .expect("a dense scan finds a window");
        assert!(window > PI, "the windows lie on the upper half");
        assert_eq!(
            circle_meets_both_boxes(&circle, (window, window + 1e-3), wall, upper),
            CircleBoxMeet::Proven
        );
        assert_eq!(
            circle_meets_both_boxes(&circle, (window - 0.3, window - 1e-3), wall, upper),
            CircleBoxMeet::Clear
        );
        assert_eq!(
            circle_meets_both_boxes(&circle, (0.0, PI), wall, upper),
            CircleBoxMeet::Clear
        );
        // A box over the circle's top (z = 48.66), which it passes under.
        let (above, _) = boxes(
            ([-5.0, -6.0, 48.7], [5.0, -4.0, 50.0]),
            ([0.0; 3], [1.0; 3]),
        );
        assert_eq!(
            circle_meets_both_boxes(&circle, (0.0, TAU), above, above),
            CircleBoxMeet::Clear
        );
    }

    /// remus#2305: a sphere of radius 10 at (0, 0, 40) meets the plane
    /// z = 47.25 at 43.5 degrees. Stepped along the section circle's radius,
    /// no point of a crossing lies under the plane and outside the ball, where
    /// a prism's corner sliver stands. The ladder stepped along the sphere's
    /// normal, added beside it, puts the four points one on each side of each
    /// surface.
    #[test]
    fn crossing_probes_add_a_ladder_across_an_oblique_partner_along_its_normal() {
        let centre = Point3::new(0.0, 0.0, 40.0);
        let (r, top) = (10.0_f64, 47.25_f64);
        let r0 = (r * r - (top - 40.0) * (top - 40.0)).sqrt();
        let crossing = Point3::new(r0 * 0.6, r0 * 0.8, top);
        let rim_centre = Point3::new(0.0, 0.0, top);
        let plane_normal = Vec3::new(0.0, 0.0, 1.0);
        let sides = |probes: &crate::gfa::CrossingProbes| -> Vec<(bool, bool)> {
            let mut seen: Vec<(bool, bool)> = Vec::new();
            for probe in probes.level(0).unwrap() {
                let side = (probe.point.z() > top, (probe.point - centre).length() > r);
                if !seen.contains(&side) {
                    seen.push(side);
                }
            }
            seen
        };
        // A clearance of 0.02: the ladder's steps come down from there.
        let probes = |partner: Option<Vec3>| {
            crossing_probes(
                crossing,
                0.02,
                rim_centre,
                r0,
                plane_normal,
                partner,
                1.25e-7,
                1e-7,
            )
        };
        let radial_only = probes(None);
        assert_eq!(radial_only.len(), 1);
        assert!(
            !sides(&radial_only[0]).contains(&(false, true)),
            "the radius steps unexpectedly reach the wedge"
        );
        let both = probes(Some(crossing - centre));
        assert_eq!(both.len(), 2);
        assert_eq!(
            both[0].across, radial_only[0].across,
            "the radius ladder stays"
        );
        // Bit for bit main's arithmetic: the radius times reach over length.
        let radial = crossing - rim_centre;
        let reach = 0.5 * 0.02_f64.min(r0);
        let main_step = radial * (reach / radial.length());
        for (got, want) in [
            (both[0].across.x(), main_step.x()),
            (both[0].across.y(), main_step.y()),
            (both[0].across.z(), main_step.z()),
        ] {
            assert_eq!(got.to_bits(), want.to_bits());
        }
        assert_eq!(sides(&both[1]).len(), 4);
        // A partner normal within a thousandth of the plane's (a tangent
        // touch), or along the radius (a partner square to the plane), adds
        // nothing.
        assert_eq!(probes(Some(Vec3::new(1e-5, 0.0, 1.0))).len(), 1);
        assert_eq!(probes(Some(Vec3::new(0.6, 0.8, 0.0))).len(), 1);
    }

    /// Review of remus#2322: a blank topped at z = 0 cut by a radius-10
    /// sphere at (0, 0, -8) clipped to z ≥ -2.5τ removes a slab 2.5τ thick
    /// under the plane. At the crossing (6, 0, 0) the radius ladder's last
    /// level holds a point decided inside both operands (clear of the blank's
    /// top, the tool's cap and the sphere by more than its band); the normal
    /// ladder's points inside the sphere stand `s(1 + 0.8)` under the plane
    /// and never do. The two ladders are read together, so a blank returned
    /// unchanged is still contradicted.
    #[test]
    fn the_radius_ladder_still_reads_a_slab_the_normal_ladder_misses() {
        let tau = 1e-7;
        let centre = Point3::new(0.0, 0.0, -8.0);
        let r = 10.0_f64;
        let crossing = Point3::new(6.0, 0.0, 0.0);
        let ladders = crossing_probes(
            crossing,
            0.5,
            Point3::new(0.0, 0.0, 0.0),
            6.0,
            Vec3::new(0.0, 0.0, 1.0),
            Some(crossing - centre),
            LEAST_REACH_IN_TOLERANCES * tau,
            tau,
        );
        assert_eq!(ladders.len(), 2);
        // A point decided inside the blank (z < 0) and inside the clipped
        // tool, clear of all three surfaces by more than its band.
        let in_removed_slab = |probe: &crate::gfa::MaterialProbe| {
            let p = probe.point;
            let ball = r - (p - centre).length();
            let blank_top = -p.z();
            let tool_cap = p.z() + 2.5 * tau;
            [ball, blank_top, tool_cap]
                .into_iter()
                .all(|clearance| clearance > probe.band)
        };
        let reads = |ladder: &crate::gfa::CrossingProbes| {
            (0..crate::gfa::CrossingProbes::MAX_LEVELS)
                .map_while(|level| ladder.level(level))
                .any(|level| level.iter().any(in_removed_slab))
        };
        assert!(reads(&ladders[0]), "the radius ladder reads the slab");
        assert!(!reads(&ladders[1]), "the normal ladder alone misses it");
    }

    #[test]
    fn longest_run_open_middle() {
        // Open curve: longest contiguous in-both run, no wrap-around.
        let inb = [false, true, true, true, false, true, false];
        assert_eq!(longest_inboth_run(&inb, false), (1, 3));
    }

    #[test]
    fn longest_run_closed_wraps_seam() {
        // Closed curve (sample N duplicates sample 0): in-both at samples 4, 0,
        // 1 — the longest run wraps the seam, so b1 extends past the distinct
        // sample count (the caller maps it back via periodic parameterization).
        let inb = [true, true, false, false, true, true];
        assert_eq!(longest_inboth_run(&inb, true), (4, 6));
    }

    #[test]
    fn longest_run_closed_whole() {
        // A closed curve entirely in-both returns the whole span (0, m).
        let inb = [true, true, true, true, true];
        assert_eq!(longest_inboth_run(&inb, true), (0, 4));
    }

    #[test]
    fn trim_partial_ellipse_to_single_open_arc() {
        // A closed Ellipse whose in-both run is a genuine NON-wrapping partial
        // (b0..b1 strictly inside [0, N]) trims to ONE open arc with those exact
        // parameters — NOT kept whole. Domain [0, 2π], N=24, run = samples 6..17
        // (span < π; a run of ≥ π splits into sub-arcs per the shorter-arc
        // contract — see `sampled_trim_never_emits_open_conic_arc_spanning_pi`).
        use remus_math::curves::Ellipse3D;
        let e = Ellipse3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            4.0,
            3.0,
        )
        .unwrap();
        let raw = RawCurve {
            curve: EdgeCurve::Ellipse(e),
            bbox: Aabb3 {
                min: Point3::new(-4.0, -3.0, 0.0),
                max: Point3::new(4.0, 3.0, 0.0),
            },
            t_range: (0.0, std::f64::consts::TAU),
            p_start: Point3::new(0.0, 0.0, 0.0),
            p_end: Point3::new(0.0, 0.0, 0.0),
        };
        let out = trim_closed_curve_to_inboth_arc(&raw, 6, 17, 24);
        assert_eq!(out.len(), 1, "non-wrapping partial → one open arc");
        let tau = std::f64::consts::TAU;
        assert!((out[0].t_range.0 - tau * 6.0 / 24.0).abs() < 1e-9);
        assert!((out[0].t_range.1 - tau * 17.0 / 24.0).abs() < 1e-9);
        // The arc is OPEN (endpoints differ), so the splitter trims it rather
        // than treating it as a closed internal loop.
        assert!((out[0].p_start - out[0].p_end).length() > 1e-6);
    }

    #[test]
    fn trim_wrapping_nurbs_preserves_both_pieces() {
        // A closed NURBS whose in-both run WRAPS the seam (b1 > N) must emit TWO
        // in-domain arcs (head [t0, domain_end] + tail [domain_start, t1−span]),
        // NOT a clamp-dropped single arc, since a clamped NURBS can't evaluate
        // past its domain. Run = samples 22..28 (i.e. 22,23,0,1,2,3,4 wrapping),
        // N=24, domain [0, 1].
        use remus_math::nurbs::fitting::interpolate;
        // A closed NURBS through 8 points around a circle (start == end).
        let mut pts: Vec<Point3> = (0..8)
            .map(|k| {
                let a = std::f64::consts::TAU * f64::from(k) / 8.0;
                Point3::new(3.0 * a.cos(), 3.0 * a.sin(), 0.0)
            })
            .collect();
        pts.push(pts[0]);
        let nurbs = interpolate(&pts, 3).unwrap();
        let (d0, d1) = nurbs.domain();
        let raw = RawCurve {
            curve: EdgeCurve::NurbsCurve(nurbs),
            bbox: Aabb3 {
                min: Point3::new(-3.0, -3.0, 0.0),
                max: Point3::new(3.0, 3.0, 0.0),
            },
            t_range: (d0, d1),
            p_start: pts[0],
            p_end: pts[0],
        };
        let out = trim_closed_curve_to_inboth_arc(&raw, 22, 28, 24);
        assert_eq!(out.len(), 2, "wrapping NURBS run → two in-domain arcs");
        // Both arcs stay within the curve's domain (no out-of-domain garbage).
        for arc in &out {
            assert!(arc.t_range.0 >= d0 - 1e-9 && arc.t_range.0 <= d1 + 1e-9);
            assert!(arc.t_range.1 >= d0 - 1e-9 && arc.t_range.1 <= d1 + 1e-9);
        }
        // Head ends at the domain end; tail starts at the domain start — they
        // join at the seam where the closed curve's endpoints coincide.
        assert!((out[0].t_range.1 - d1).abs() < 1e-9);
        assert!((out[1].t_range.0 - d0).abs() < 1e-9);
    }

    #[test]
    fn sphere_region_axis_closed_circle_boundary() {
        // A sphere face bounded by a single closed `Circle` edge has start ==
        // end, so endpoint-only winding gives a zero chord and no axis. Sampling
        // along the edge must recover the circle's plane normal as the pole axis
        // (otherwise the broad-phase falls back to the loose full-sphere box).
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::SphericalSurface;
        use remus_topology::face::Face;
        use remus_topology::wire::{OrientedEdge, Wire};
        let mut topo = Topology::default();
        let v0 = topo.add_vertex(Vertex::new(Point3::new(6.0, 0.0, 0.0), 1e-7));
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 6.0).unwrap();
        let mut circle_edge = Edge::new(v0, v0, EdgeCurve::Circle(circle));
        circle_edge.set_trim(Some((0.0, std::f64::consts::TAU)));
        let edge = topo.add_edge(circle_edge);
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
        let sphere = SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 6.0).unwrap();
        let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Sphere(sphere)));
        let axis = sphere_region_axis(
            &topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Tolerance::default(),
        )
        .expect("sphere-region sampling should not fail")
        .expect("closed-circle boundary should yield a pole axis");
        // The equatorial circle's plane normal is ±z; sampling recovers it.
        assert!(axis.z().abs() > 0.99, "axis not aligned with z: {axis:?}");
        assert!(axis.x().abs() < 0.05 && axis.y().abs() < 0.05);
    }

    /// The pole axis of a sphere cap above `z = 3`, its rim wound
    /// counterclockwise about `+z`, follows its solid's measured winding:
    /// north when the solid winds its faces on the left of their stored
    /// loops, south on the right, reversed or not. A face whose solid's
    /// winding is not measured (no planar face) is read on the left; reading
    /// a reversed one as south lost a hollow ball's cavity (#2511 re-check).
    #[test]
    fn sphere_region_axis_follows_its_solids_winding() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::SphericalSurface;
        use remus_topology::face::Face;
        use remus_topology::wire::{OrientedEdge, Wire};
        let centre = Point3::new(0.0, 0.0, 0.0);
        for reversed in [false, true] {
            for (winding, north) in [
                (None, Some(true)),
                (Some(ShellWinding::Unmeasured), Some(true)),
                (Some(ShellWinding::Measured(true)), Some(true)),
                (Some(ShellWinding::Measured(false)), Some(false)),
                (Some(ShellWinding::Inconsistent), None),
            ] {
                let mut topo = Topology::default();
                let rim = Circle3D::new(
                    Point3::new(0.0, 0.0, 3.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    27f64.sqrt(),
                )
                .unwrap();
                let v0 = topo.add_vertex(Vertex::new(rim.evaluate(0.0), 1e-7));
                let mut edge = Edge::new(v0, v0, EdgeCurve::Circle(rim));
                edge.set_trim(Some((0.0, std::f64::consts::TAU)));
                let edge = topo.add_edge(edge);
                let wire =
                    topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
                let sphere = SphericalSurface::new(centre, 6.0).unwrap();
                let mut face = Face::new(wire, vec![], FaceSurface::Sphere(sphere));
                face.set_reversed(reversed);
                let face = topo.add_face(face);
                let mut windings = DetHashMap::default();
                if let Some(winding) = winding {
                    windings.insert(face, winding);
                }
                let axis = {
                    let _scope = SphereWindingScope::enter(windings);
                    sphere_region_axis(&topo, face, centre, Tolerance::default()).unwrap()
                };
                match north {
                    Some(north) => {
                        let axis = axis.unwrap();
                        assert!(
                            (axis.z() - if north { 1.0 } else { -1.0 }).abs() < 1e-9,
                            "reversed {reversed}, winding {winding:?}: axis {axis:?}"
                        );
                    }
                    None => assert!(axis.is_none(), "inconsistent shell: axis {axis:?}"),
                }
                // The scope closes with its guard.
                assert_eq!(scoped_sphere_winding(face), None);
            }
        }
    }

    #[test]
    fn closed_circle_torus_boundary_is_not_full_torus() {
        // A torus patch bounded by a closed `Circle` edge has coincident
        // endpoints but real spatial extent — it must NOT be treated as a full
        // (untrimmed) torus, which would over-widen its AABB to the whole torus.
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::ToroidalSurface;
        use remus_topology::face::Face;
        use remus_topology::wire::{OrientedEdge, Wire};
        let mut topo = Topology::default();
        let v0 = topo.add_vertex(Vertex::new(Point3::new(13.0, 0.0, 0.0), 1e-7));
        // A tube cross-section circle at u=0: centered on the tube center
        // (10,0,0), in the x-z plane, radius = minor radius 3.
        let circle =
            Circle3D::new(Point3::new(10.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), 3.0).unwrap();
        let mut circle_edge = Edge::new(v0, v0, EdgeCurve::Circle(circle));
        circle_edge.set_trim(Some((0.0, std::f64::consts::TAU)));
        let edge = topo.add_edge(circle_edge);
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 10.0, 3.0).unwrap();
        let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Torus(torus)));
        assert!(!face_boundary_all_degenerate(&topo, face, Tolerance::default()).unwrap());
    }

    #[test]
    fn point_seam_boundary_is_full_torus() {
        // Degenerate `Line(v0, v0)` seam edges (zero extent) are the full-torus
        // signature and must return true.
        use remus_math::surfaces::ToroidalSurface;
        use remus_topology::face::Face;
        use remus_topology::wire::{OrientedEdge, Wire};
        let mut topo = Topology::default();
        let v0 = topo.add_vertex(Vertex::new(Point3::new(13.0, 0.0, 0.0), 1e-7));
        let e0 = topo.add_edge(Edge::new(v0, v0, EdgeCurve::Line));
        let e1 = topo.add_edge(Edge::new(v0, v0, EdgeCurve::Line));
        let wire = topo.add_wire(
            Wire::new(
                vec![OrientedEdge::new(e0, true), OrientedEdge::new(e1, true)],
                true,
            )
            .unwrap(),
        );
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 10.0, 3.0).unwrap();
        let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Torus(torus)));
        assert!(face_boundary_all_degenerate(&topo, face, Tolerance::default()).unwrap());
    }

    #[test]
    fn clip_inside_square() {
        let poly = vec![(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
        let r = clip_line_to_polygon((0.2, 0.5), (0.8, 0.5), &poly, 1e-7).unwrap();
        assert!((r.0).abs() < 1e-6 && (r.1 - 1.0).abs() < 1e-6);
    }

    #[test]
    fn clip_crossing() {
        let poly = vec![(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
        let r = clip_line_to_polygon((-1.0, 0.5), (2.0, 0.5), &poly, 1e-7).unwrap();
        assert!((r.0 - 1.0 / 3.0).abs() < 1e-6);
        assert!((r.1 - 2.0 / 3.0).abs() < 1e-6);
    }

    #[test]
    fn clip_outside() {
        let poly = vec![(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
        assert!(clip_line_to_polygon((2.0, 0.5), (3.0, 0.5), &poly, 1e-7).is_none());
    }

    #[test]
    fn clip_collinear_with_edge_keeps_full_span() {
        // Roundoff-scale residues off the bottom edge of a scale-100 square:
        // the natural scale of the unnormalized denom is |n|·|d| ≈ 8000, so
        // an absolute parallel epsilon reads this as a genuine crossing and
        // clips the span to the ratio of two residues (t_max = 0.5 here).
        let poly = vec![(0.0, 0.0), (100.0, 0.0), (100.0, 100.0), (0.0, 100.0)];
        let r = clip_line_to_polygon((10.0, 1e-13), (90.0, -1e-13), &poly, 1e-7).unwrap();
        assert!(r.0.abs() < 1e-9 && (r.1 - 1.0).abs() < 1e-9);
    }

    #[test]
    fn clip_near_parallel_entering_segment_is_kept() {
        // Within the parallel band (sin(angle) < 1e-9) a long segment can
        // still drift across the edge: start 2e-8 outside, end 2e-8 inside.
        // Rejecting on the start point alone would drop it entirely.
        let poly = vec![(0.0, 0.0), (100.0, 0.0), (100.0, 100.0), (0.0, 100.0)];
        let r = clip_line_to_polygon((10.0, -2e-8), (90.0, 2e-8), &poly, 1e-7).unwrap();
        assert!((r.1 - 1.0).abs() < 1e-9);
    }

    #[test]
    fn clip_parallel_outside_edge_is_dropped() {
        let poly = vec![(0.0, 0.0), (100.0, 0.0), (100.0, 100.0), (0.0, 100.0)];
        assert!(clip_line_to_polygon((10.0, -0.5), (90.0, -0.5), &poly, 1e-7).is_none());
    }

    #[test]
    fn clip_zero_length_segment_is_dropped() {
        let poly = vec![(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
        assert!(clip_line_to_polygon((0.5, 0.5), (0.5, 0.5), &poly, 1e-7).is_none());
    }

    #[test]
    fn clip_cw_polygon() {
        let poly = vec![(0.0, 1.0), (1.0, 1.0), (1.0, 0.0), (0.0, 0.0)];
        let r = clip_line_to_polygon((-1.0, 0.5), (2.0, 0.5), &poly, 1e-7).unwrap();
        assert!((r.0 - 1.0 / 3.0).abs() < 1e-6);
        assert!((r.1 - 2.0 / 3.0).abs() < 1e-6);
    }

    #[test]
    fn clip_outside_means_drop() {
        // A line provably outside a built (convex) polygon yields `None`,
        // which the FF trim path maps to `FaceClip::Empty` → drop the curve.
        let poly = vec![(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
        assert!(clip_line_to_polygon((2.0, 0.5), (3.0, 0.5), &poly, 1e-7).is_none());
    }

    #[test]
    fn convex_square_is_convex() {
        let poly = vec![(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
        assert!(polygon_is_convex(&poly));
    }

    #[test]
    fn convex_check_tolerates_collinear() {
        let poly = vec![(0.0, 0.0), (0.5, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
        assert!(polygon_is_convex(&poly));
    }

    #[test]
    fn arrow_polygon_is_non_convex() {
        // A concave "arrowhead": the reflex vertex flips the turn sign.
        let poly = vec![(0.0, 0.0), (2.0, 1.0), (0.0, 2.0), (1.0, 1.0)];
        assert!(!polygon_is_convex(&poly));
    }

    #[test]
    fn general_clip_trims_to_nonconvex_extent() {
        // An L-shaped (non-convex) polygon: the staircase profile of a scoop
        // side face. A horizontal section line spanning well past the polygon
        // must be trimmed to the polygon's actual x-extent, not the line's full
        // length — this is what stops a perpendicular plane×plane section from
        // over-reaching across a rounded-rect corner arc.
        // L: (0,0)-(2,0)-(2,1)-(1,1)-(1,2)-(0,2)
        let poly = vec![
            (0.0, 0.0),
            (2.0, 0.0),
            (2.0, 1.0),
            (1.0, 1.0),
            (1.0, 2.0),
            (0.0, 2.0),
        ];
        // Line at y=0.5 (in the wide lower arm): inside for x in [0,2].
        let r = clip_line_to_polygon_general((-5.0, 0.5), (5.0, 0.5), &poly, 1e-7).unwrap();
        let x0 = -5.0 + 10.0 * r.0;
        let x1 = -5.0 + 10.0 * r.1;
        assert!((x0 - 0.0).abs() < 1e-6, "x0={x0}");
        assert!((x1 - 2.0).abs() < 1e-6, "x1={x1}");

        // Line at y=1.5 (in the narrow upper arm): inside only for x in [0,1].
        let r = clip_line_to_polygon_general((-5.0, 1.5), (5.0, 1.5), &poly, 1e-7).unwrap();
        let x0 = -5.0 + 10.0 * r.0;
        let x1 = -5.0 + 10.0 * r.1;
        assert!((x0 - 0.0).abs() < 1e-6, "x0={x0}");
        assert!((x1 - 1.0).abs() < 1e-6, "x1={x1}");

        // A line entirely outside returns None.
        assert!(clip_line_to_polygon_general((-5.0, 3.0), (5.0, 3.0), &poly, 1e-7).is_none());
    }

    fn hit_at(angle: f64) -> (f64, Point3) {
        (angle, Point3::new(angle.cos(), angle.sin(), 0.0))
    }

    #[test]
    fn inscribed_square_equator_is_coincident() {
        // A 4-segment polygon inscribed in the circle (square equator)
        // yields exactly 4 evenly distributed hits — the bare `len > 4`
        // count missed this, treating the boundary as entry/exit crossings.
        use std::f64::consts::FRAC_PI_2;
        let hits: Vec<_> = (0..4).map(|k| hit_at(k as f64 * FRAC_PI_2)).collect();
        assert!(hits_are_inscribed_polygon(&hits));
    }

    #[test]
    fn inscribed_hexagon_is_coincident() {
        use std::f64::consts::FRAC_PI_3;
        let hits: Vec<_> = (0..6).map(|k| hit_at(k as f64 * FRAC_PI_3)).collect();
        assert!(hits_are_inscribed_polygon(&hits));
    }

    #[test]
    fn entry_exit_pair_is_not_coincident() {
        // Two crossings (genuine entry/exit) must not be mistaken for an
        // inscribed boundary.
        let hits = vec![hit_at(0.3), hit_at(2.9)];
        assert!(!hits_are_inscribed_polygon(&hits));
    }

    #[test]
    fn clustered_hits_are_not_coincident() {
        // Four hits clustered on one side leave a dominant wrap-around gap,
        // far from the even spacing of an inscribed polygon.
        let hits = vec![hit_at(0.1), hit_at(0.2), hit_at(0.3), hit_at(0.4)];
        assert!(!hits_are_inscribed_polygon(&hits));
    }

    #[test]
    fn all_inboth_runs_finds_disjoint_windows() {
        // Open scan: two disjoint runs.
        let inb = [false, true, true, true, false, true, true, false];
        assert_eq!(all_inboth_runs(&inb, false), vec![(1, 3), (5, 6)]);
    }

    #[test]
    fn all_inboth_runs_merges_seam_wrapping_run_once() {
        // Closed: distinct samples 0..6, sample 6 duplicates sample 0.
        // Trues at [5, 0, 1] wrap the seam: ONE run starting at 5, no
        // duplicate (0, 1) prefix emission.
        let inb = [true, true, false, false, false, true, true];
        assert_eq!(all_inboth_runs(&inb, true), vec![(5, 7)]);
    }

    #[test]
    fn all_inboth_runs_wrapping_plus_interior_window() {
        // Closed: a seam-wrapping run AND an interior run must both appear,
        // each exactly once.
        let inb = [true, false, false, true, false, true, true];
        assert_eq!(all_inboth_runs(&inb, true), vec![(3, 3), (5, 6)]);
    }

    #[test]
    fn all_inboth_runs_all_true_is_the_whole_curve() {
        let inb = [true, true, true, true, true];
        assert_eq!(all_inboth_runs(&inb, true), vec![(0, 4)]);
    }

    #[test]
    fn closed_window_trim_lands_on_the_true_boundary() {
        // A square plane face and a wide second extent; a closed circle
        // section crossing the square's bottom edge (y = 0) in one window.
        // The window's transitions must bisect to the TRUE boundary, not the
        // margin-inflated one (adjacent coplanar faces' copies of a shared
        // section must chain at the boundary, not overlap by the margin).
        use remus_topology::edge::{Edge, EdgeCurve as EC};
        use remus_topology::face::{Face, FaceSurface as FS};
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};

        const N: usize = 24;
        let mut topo = Topology::new();
        let mk = |t: &mut Topology, p: Point3| t.add_vertex(Vertex::new(p, 1e-7));
        let corners = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
        ];
        let vids: Vec<_> = corners.iter().map(|&p| mk(&mut topo, p)).collect();
        let mut oes = Vec::new();
        for i in 0..4 {
            let e = topo.add_edge(Edge::new(vids[i], vids[(i + 1) % 4], EC::Line));
            oes.push(OrientedEdge::new(e, true));
        }
        let wid = topo.add_wire(Wire::new(oes, true).unwrap());
        let face = topo.add_face(Face::new(
            wid,
            vec![],
            FS::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        let tol = Tolerance::default();
        let surface = topo.face(face).unwrap().surface().clone();
        let ext = FaceExtent::new(&topo, face, &surface, None, tol)
            .unwrap()
            .unwrap();

        // Circular ellipse r=3 centered (5,-1,0) with u_axis pinned to +x
        // (a raw Circle3D picks its own reference axis, and closed Circles
        // route through seam adoption in production, not this path): inside
        // the square for y in [0, 2], one non-wrapping window.
        let c = remus_math::curves::Ellipse3D::new_with_ref(
            Point3::new(5.0, -1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            3.0,
            3.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let p0 = c.evaluate(0.0);
        let raw = RawCurve {
            curve: EdgeCurve::Ellipse(c.clone()),
            bbox: remus_math::aabb::Aabb3 {
                min: Point3::new(2.0, -4.0, 0.0),
                max: Point3::new(8.0, 2.0, 0.0),
            },
            t_range: (0.0, std::f64::consts::TAU),
            p_start: p0,
            p_end: p0,
        };
        let inb: Vec<bool> = (0..=N)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let t = std::f64::consts::TAU * (i as f64) / (N as f64);
                ext.contains(c.evaluate(t))
            })
            .collect();
        assert!(ext.contains(Point3::new(5.0, 0.2, 0.0)));
        assert!(
            ext.contains_strict(Point3::new(5.0, 0.2, 0.0), 0.0),
            "probe point (5,0.2) must be strictly inside the square"
        );
        let mut out = Vec::new();
        let mut junctions = JunctionRegistry::default();
        // Both extents the same square: the second face in a real pair only
        // narrows the window further, which this test doesn't need.
        emit_closed_curve_windows(
            &topo,
            face,
            face,
            &raw,
            &ext,
            &ext,
            &inb,
            N,
            tol,
            &mut junctions,
            &mut out,
        );
        assert_eq!(out.len(), 1, "one crossing window expected");
        let w = &out[0];
        assert!(
            w.p_start.y().abs() < 1e-6 && w.p_end.y().abs() < 1e-6,
            "window ends must land ON y=0 (no margin overshoot): start_y={} end_y={}",
            w.p_start.y(),
            w.p_end.y()
        );
        assert!(w.p_start.y().abs() < 1e-9 || w.p_end.y().abs() < 1e-9);
    }
}

#[cfg(test)]
mod ellipse_span_tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use remus_math::vec::{Point3, Vec3};
    use remus_topology::edge::EdgeCurve;

    use super::{RawCurve, trim_closed_curve_to_inboth_arc};

    /// The shorter-arc contract (#1150): an OPEN Circle/Ellipse section edge
    /// is interpreted downstream as the SHORTER arc between its endpoints,
    /// so the sampled closed-section trim must never emit a single arc
    /// spanning ≥ π. Circle sections were already covered by the FF
    /// closed-circle emitter; this pins the ellipse (and circle) guarantee
    /// on the sampled path, where a large cutout can leave a > π in-both
    /// window. Unreachable on the current fixture corpus (measured), so this
    /// is the guard for future large-cutout geometry.
    #[test]
    fn sampled_trim_never_emits_open_conic_arc_spanning_pi() {
        let ellipse = remus_math::curves::Ellipse3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            4.0,
            2.0,
        )
        .unwrap();
        let curve = EdgeCurve::Ellipse(ellipse.clone());
        let raw = RawCurve {
            curve,
            bbox: remus_math::aabb::Aabb3::from_points([
                Point3::new(-4.0, -2.0, 0.0),
                Point3::new(4.0, 2.0, 0.0),
            ]),
            t_range: (0.0, std::f64::consts::TAU),
            p_start: ellipse.evaluate(0.0),
            p_end: ellipse.evaluate(std::f64::consts::TAU),
        };
        // A large in-both window: samples 10..58 of 64 → span ≈ 4.71 (> π).
        let arcs = trim_closed_curve_to_inboth_arc(&raw, 10, 58, 64);
        assert!(
            arcs.len() >= 2,
            "a > π window must be split into < π sub-arcs, got {} arc(s)",
            arcs.len()
        );
        for arc in &arcs {
            let span = arc.t_range.1 - arc.t_range.0;
            assert!(
                span < std::f64::consts::PI,
                "emitted open conic arc spans {span:.4} ≥ π"
            );
            // Endpoints stay on the curve and chain contiguously.
            let start = ellipse.evaluate(arc.t_range.0);
            assert!((start - arc.p_start).length() < 1e-9);
        }
        // Chained coverage: sub-arcs abut exactly and cover the window.
        for w in arcs.windows(2) {
            assert!((w[0].t_range.1 - w[1].t_range.0).abs() < 1e-12);
        }
        let total: f64 = arcs.iter().map(|a| a.t_range.1 - a.t_range.0).sum();
        let expected = (58.0 - 10.0) / 64.0 * std::f64::consts::TAU;
        assert!((total - expected).abs() < 1e-9);

        // A small window stays ONE arc (no perturbation of the normal case).
        let small = trim_closed_curve_to_inboth_arc(&raw, 10, 20, 64);
        assert_eq!(small.len(), 1);
    }
}

#[cfg(test)]
mod context_budget_tests {
    #![allow(clippy::unwrap_used)]

    use remus_math::context::{OperationContext, WorkBudgets};
    use remus_math::nurbs::surface::NurbsSurface;
    use remus_math::vec::Point3;
    use remus_topology::edge::EdgeCurve;

    use super::nurbs_nurbs_intersection;

    fn flat_surface() -> NurbsSurface {
        NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
                vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
            ],
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .unwrap()
    }

    fn tilted_surface() -> NurbsSurface {
        NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![Point3::new(0.0, 0.0, -0.5), Point3::new(0.0, 1.0, -0.5)],
                vec![Point3::new(1.0, 0.0, 0.5), Point3::new(1.0, 1.0, 0.5)],
            ],
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .unwrap()
    }

    fn off_center_tilted_surface() -> NurbsSurface {
        NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![Point3::new(0.0, 0.0, -0.3), Point3::new(0.0, 1.0, -0.3)],
                vec![Point3::new(1.0, 0.0, 0.7), Point3::new(1.0, 1.0, 0.7)],
            ],
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .unwrap()
    }

    #[test]
    fn coplanar_nurbs_does_not_emit_noise_sections_but_transverse_patch_does() {
        use remus_math::aabb::Aabb3;
        use remus_math::vec::Vec3;
        use remus_topology::face::FaceSurface;
        let near = NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![Point3::new(0.0, 0.0, -1e-12), Point3::new(0.0, 1.0, -1e-12)],
                vec![Point3::new(1.0, 0.0, 1e-12), Point3::new(1.0, 1.0, 1e-12)],
            ],
            vec![vec![1.0; 2]; 2],
        )
        .unwrap();
        let plane = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };
        let bbox = Aabb3 {
            min: Point3::new(-1.0, -1.0, -1.0),
            max: Point3::new(2.0, 2.0, 1.0),
        };
        for (surface, coincident) in [
            (flat_surface(), true),
            (near, true),
            (tilted_surface(), false),
        ] {
            let surface = FaceSurface::Nurbs(surface);
            for (a, b) in [(&plane, &surface), (&surface, &plane)] {
                let curves = super::compute_raw_curves(
                    a,
                    b,
                    &bbox,
                    &bbox,
                    None,
                    None,
                    &OperationContext::default(),
                )
                .unwrap();
                assert_eq!(curves.is_empty(), coincident);
            }
        }
    }

    fn control_point_count(curves: &[super::RawCurve]) -> usize {
        curves
            .iter()
            .map(|raw| match &raw.curve {
                EdgeCurve::NurbsCurve(curve) => curve.control_points().len(),
                // B24: exhaustive over `EdgeCurve` — only marched
                // NURBS sections carry control points; analytic
                // section curves contribute none.
                EdgeCurve::Line
                | EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => 0,
            })
            .sum()
    }

    #[test]
    fn caller_budgets_reach_nurbs_ff_marching() {
        let a = flat_surface();
        let b = tilted_surface();
        let full = nurbs_nurbs_intersection(&a, &b, &OperationContext::new()).unwrap();
        let tiny = OperationContext::new().with_budgets(
            WorkBudgets::new()
                .with_march_steps(2)
                .with_segments(1)
                .with_queue_size(1),
        );
        let bounded = nurbs_nurbs_intersection(&a, &b, &tiny).unwrap();

        let full_points = control_point_count(&full);
        let bounded_points = control_point_count(&bounded);
        assert!(full_points > 4, "fixture must trace a real FF curve");
        assert!(
            bounded_points < full_points,
            "tiny caller budget must bound FF output ({bounded_points} vs {full_points})"
        );
    }

    #[test]
    fn caller_newton_budget_reaches_nurbs_ff_refinement() {
        let a = flat_surface();
        let b = off_center_tilted_surface();
        let full = nurbs_nurbs_intersection(&a, &b, &OperationContext::new()).unwrap();
        assert!(
            control_point_count(&full) > 4,
            "default Newton budget must recover the off-centre FF curve"
        );

        let disabled =
            OperationContext::new().with_budgets(WorkBudgets::new().with_newton_iterations(0));
        let bounded = nurbs_nurbs_intersection(&a, &b, &disabled).unwrap();
        assert!(
            bounded.is_empty(),
            "a zero-iteration caller budget must prevent FF Newton refinement"
        );
    }
}

#[cfg(test)]
mod conic_crossing_tests {
    #![allow(clippy::unwrap_used)]
    use remus_math::curves::{Circle3D, Ellipse3D, Hyperbola3D, Parabola3D};
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::Topology;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::vertex::Vertex;

    use super::conic_edge_plane_crossings;

    fn closed_circle_edge(topo: &mut Topology, circle: Circle3D) -> Edge {
        let v = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        Edge::new(v, v, EdgeCurve::Circle(circle))
    }

    /// The cylinder rim of the #190 slab cut: a radius-6 circle at z = 0
    /// against the slab's inner face `0.866 y + 0.5 z = -4.464`, which the
    /// rim crosses at `y = -5.155`, `x = ±3.071`.
    #[test]
    fn closed_rim_crosses_tilted_plane_twice() {
        let mut topo = Topology::new();
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            6.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let edge = closed_circle_edge(&mut topo, circle);
        let (c30, s30) = (30.0_f64.to_radians().cos(), 30.0_f64.to_radians().sin());
        let normal = Vec3::new(0.0, c30, s30);
        let d = c30 * (-4.0 + c30) + s30 * (-4.0 + s30);
        // At z = 0 the plane is the line y = d / cos 30°; the rim meets it at
        // x = ±√(36 − y²).
        let y = d / c30;
        let x = (36.0 - y * y).sqrt();

        let mut hits = conic_edge_plane_crossings(&edge, normal, d, 1e-7).unwrap();
        hits.sort_by(|a, b| a.x().total_cmp(&b.x()));
        assert_eq!(hits.len(), 2);
        for h in &hits {
            assert!((h.x().hypot(h.y()) - 6.0).abs() < 1e-9, "on the rim: {h:?}");
            assert!((normal.dot(*h - Point3::new(0.0, 0.0, 0.0)) - d).abs() < 1e-9);
            assert!(h.z().abs() < 1e-12);
            assert!((h.y() - y).abs() < 1e-9);
        }
        assert!((hits[0].x() + x).abs() < 1e-9);
        assert!((hits[1].x() - x).abs() < 1e-9);
    }

    /// An open rim arc keeps only the crossings inside its own span.
    #[test]
    fn open_arc_keeps_only_in_span_crossings() {
        let mut topo = Topology::new();
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            6.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        // Quarter arc through the third quadrant only: t in [π, 3π/2].
        let sp = circle.evaluate(std::f64::consts::PI);
        let ep = circle.evaluate(1.5 * std::f64::consts::PI);
        let vs = topo.add_vertex(Vertex::new(sp, 1e-7));
        let ve = topo.add_vertex(Vertex::new(ep, 1e-7));
        let mut edge = Edge::new(vs, ve, EdgeCurve::Circle(circle));
        edge.set_trim(Some((std::f64::consts::PI, 1.5 * std::f64::consts::PI)));

        // Plane y = -5.155 crosses the full circle at x = ±3.071; only the
        // x < 0 root lies on this arc.
        let hits =
            conic_edge_plane_crossings(&edge, Vec3::new(0.0, 1.0, 0.0), -5.155, 1e-7).unwrap();
        assert_eq!(hits.len(), 1);
        assert!(hits[0].x() < 0.0);
    }

    /// An open arc without a stored trim has no parameter authority; the
    /// helper reports that rather than reconstructing the arc from endpoints.
    #[test]
    fn open_arc_without_trim_is_refused() {
        let mut topo = Topology::new();
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            6.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let vs = topo.add_vertex(Vertex::new(circle.evaluate(std::f64::consts::PI), 1e-7));
        let ve = topo.add_vertex(Vertex::new(
            circle.evaluate(1.5 * std::f64::consts::PI),
            1e-7,
        ));
        let edge = Edge::new(vs, ve, EdgeCurve::Circle(circle));
        assert!(
            conic_edge_plane_crossings(&edge, Vec3::new(0.0, 1.0, 0.0), -5.155, 1e-7).is_none()
        );
    }

    /// A rim lying in the tread plane (a bore drilled square through a block)
    /// is not a transversal crossing. With a rotated frame the plane normal
    /// carries ~1e-16 of noise in the rim's plane, which an absolute 1e-15
    /// parallel test let through as two invented crossings.
    #[test]
    fn coplanar_rim_with_rotation_noise_yields_nothing() {
        let mut topo = Topology::new();
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 5.0).unwrap();
        let edge = closed_circle_edge(&mut topo, circle);
        let normal = Vec3::new(3.0e-16, -2.0e-16, -1.0);
        let hits = conic_edge_plane_crossings(&edge, normal, 4.0e-16, 1e-7).unwrap();
        assert!(hits.is_empty(), "coplanar rim must not cross: {hits:?}");
    }

    #[test]
    fn ellipse_rim_crosses_plane() {
        let mut topo = Topology::new();
        let ellipse = Ellipse3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            4.0,
            2.0,
        )
        .unwrap();
        let p = ellipse.evaluate(0.0);
        let v = topo.add_vertex(Vertex::new(p, 1e-7));
        let edge = Edge::new(v, v, EdgeCurve::Ellipse(ellipse.clone()));
        let hits = conic_edge_plane_crossings(&edge, Vec3::new(1.0, 0.0, 0.0), 1.0, 1e-7).unwrap();
        assert_eq!(hits.len(), 2);
        for h in hits {
            assert!((h.x() - 1.0).abs() < 1e-9);
            assert!((ellipse.evaluate(ellipse.project(h)) - h).length() < 1e-9);
        }
    }

    /// B24: the exhaustive `EdgeCurve` arms converted in this file preserve
    /// the pre-conversion behavior on every carrier family.
    ///
    /// A line segment, an open NURBS span, and the open hyperbola/parabola
    /// arcs decline the conic-crossing helper exactly as the former `_ =>`
    /// did (empty vec for the closed-form path, `None` without parameter
    /// authority); the circle and ellipse rims keep their exact crossings.
    /// Any future `EdgeCurve` variant that reaches one of the converted
    /// arms fails to compile here first; a silent behavior change fails
    /// the pins.
    #[test]
    fn b24_exhaustive_curve_arms_preserve_behavior() {
        let mut topo = Topology::new();
        let normal = Vec3::new(0.0, 1.0, 0.0);
        // Line edges decline: no conic crossings.
        let vs = topo.add_vertex(Vertex::new(Point3::new(-6.0, 0.0, 0.0), 1e-7));
        let ve = topo.add_vertex(Vertex::new(Point3::new(6.0, 0.0, 0.0), 1e-7));
        let line = Edge::new(vs, ve, EdgeCurve::Line);
        let hits = conic_edge_plane_crossings(&line, normal, -5.155, 1e-7).unwrap();
        assert!(hits.is_empty());
        // Circle rim keeps its two exact crossings (the #190 slab cut).
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            6.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let rim = closed_circle_edge(&mut topo, circle);
        let hits = conic_edge_plane_crossings(&rim, normal, -5.155, 1e-7).unwrap();
        assert_eq!(hits.len(), 2);
        // Ellipse rim keeps its crossings.
        let ellipse = Ellipse3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            4.0,
            2.0,
        )
        .unwrap();
        let p = ellipse.evaluate(0.0);
        let v = topo.add_vertex(Vertex::new(p, 1e-7));
        let erim = Edge::new(v, v, EdgeCurve::Ellipse(ellipse));
        let hits = conic_edge_plane_crossings(&erim, Vec3::new(1.0, 0.0, 0.0), 1.0, 1e-7).unwrap();
        assert_eq!(hits.len(), 2);
        // Open hyperbola/parabola arcs decline without parameter authority.
        let hyperbola = Hyperbola3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            4.0,
            2.0,
        )
        .unwrap();
        let hs = topo.add_vertex(Vertex::new(hyperbola.evaluate(-1.0), 1e-7));
        let he = topo.add_vertex(Vertex::new(hyperbola.evaluate(1.0), 1e-7));
        let hedge = Edge::new(hs, he, EdgeCurve::Hyperbola(hyperbola));
        let hits = conic_edge_plane_crossings(&hedge, normal, 0.5, 1e-7).unwrap();
        assert!(hits.is_empty());
        let parabola =
            Parabola3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), 1.0).unwrap();
        let ps = topo.add_vertex(Vertex::new(parabola.evaluate(-1.0), 1e-7));
        let pe = topo.add_vertex(Vertex::new(parabola.evaluate(1.0), 1e-7));
        let pedge = Edge::new(ps, pe, EdgeCurve::Parabola(parabola));
        let hits = conic_edge_plane_crossings(&pedge, normal, 0.5, 1e-7).unwrap();
        assert!(hits.is_empty());
    }
}

#[cfg(test)]
mod face_bbox_conic_tests {
    #![allow(clippy::unwrap_used)]
    use remus_math::aabb::Aabb3;
    use remus_math::curves::{Circle3D, Ellipse3D};
    use remus_math::tolerance::Tolerance;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::Topology;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::{Face, FaceId, FaceSurface};
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    use super::{
        FaceClip, RawCurve, clip_line_to_two_discs, compute_face_bbox, conic_arc_axis_extrema,
        oblique_support_directions,
    };

    #[test]
    fn oblique_production_supports_preserve_perpendicular_and_parallel_paths() {
        let axis = Vec3::new(0.0, 0.0, 1.0);
        assert!(!oblique_support_directions(axis, Vec3::new(0.0, 1.0, 0.0)));
        assert!(!oblique_support_directions(axis, axis));
        assert!(!oblique_support_directions(axis, -axis));
        assert!(!oblique_support_directions(
            axis,
            Vec3::new(f64::NAN, 0.0, 1.0)
        ));
        let tilted = Vec3::new(0.0, 0.5, 3.0_f64.sqrt() * 0.5);
        assert!(oblique_support_directions(axis, tilted));
        assert!(oblique_support_directions(-axis, tilted));
    }

    /// A z = 0.5 disc bounded by one closed circle edge.
    fn disc_face(topo: &mut Topology, circle: Circle3D) -> FaceId {
        let v = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let mut edge = Edge::new(v, v, EdgeCurve::Circle(circle));
        edge.set_trim(Some((0.0, std::f64::consts::TAU)));
        let e = topo.add_edge(edge);
        let w = topo.add_wire(Wire::new(vec![OrientedEdge::new(e, true)], true).unwrap());
        topo.add_face(Face::new(
            w,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.5,
            },
        ))
    }

    #[test]
    #[allow(clippy::panic)]
    fn two_disc_line_clip_intersects_chords_instead_of_individual_hits() {
        for scale in [1e-3, 1.0, 1e3] {
            for shift in [0.0, 100.0 * scale] {
                for (separation, expected) in [(5.0, None), (4.0, None), (3.0, Some((1.0, 2.0)))] {
                    let mut topo = Topology::new();
                    let disc = |topo: &mut Topology, x, normal| {
                        let center = Point3::new(shift + x * scale, shift, shift);
                        let circle = Circle3D::new(center, normal, 2.0 * scale).unwrap();
                        let v = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
                        let mut edge = Edge::new(v, v, EdgeCurve::Circle(circle));
                        edge.set_trim(Some((0.0, std::f64::consts::TAU)));
                        let e = topo.add_edge(edge);
                        let w = topo
                            .add_wire(Wire::new(vec![OrientedEdge::new(e, true)], true).unwrap());
                        topo.add_face(Face::new(
                            w,
                            vec![],
                            FaceSurface::Plane {
                                normal,
                                d: normal.dot(center - Point3::new(0.0, 0.0, 0.0)),
                            },
                        ))
                    };
                    let a = disc(&mut topo, 0.0, Vec3::new(0.0, 0.0, 1.0));
                    let b = disc(&mut topo, separation, Vec3::new(0.0, 1.0, 0.0));
                    let start = Point3::new(shift - 10.0 * scale, shift, shift);
                    let end = Point3::new(shift + 10.0 * scale, shift, shift);
                    let raw = RawCurve {
                        curve: EdgeCurve::Line,
                        bbox: Aabb3 {
                            min: start,
                            max: end,
                        },
                        t_range: (0.0, 20.0 * scale),
                        p_start: start,
                        p_end: end,
                    };
                    let clipped = clip_line_to_two_discs(&topo, a, b, &raw, Tolerance::default());
                    match (clipped, expected) {
                        (FaceClip::Empty, None) => {}
                        (FaceClip::Range((lo, hi)), Some((x0, x1))) => {
                            assert!((lo - (x0 + 10.0) / 20.0).abs() < 1e-12);
                            assert!((hi - (x1 + 10.0) / 20.0).abs() < 1e-12);
                        }
                        (actual, expected) => panic!(
                            "scale={scale}, shift={shift}, separation={separation}: {actual:?} vs {expected:?}"
                        ),
                    }
                }
            }
        }
    }

    #[test]
    #[allow(clippy::panic)]
    fn translated_near_tangent_disc_chord_retains_its_resolved_interval() {
        for shift in [0.0, 1e8] {
            let mut topo = Topology::new();
            let center = Point3::new(shift, shift, 0.5);
            let circle = Circle3D::new(center, Vec3::new(0.0, 0.0, 1.0), 2.0).unwrap();
            let a = disc_face(&mut topo, circle.clone());
            let b = disc_face(&mut topo, circle);
            let start = Point3::new(shift - 10.0, shift - 7.171_572_878_956_795, 0.5);
            let end = start + Vec3::new(20.0, 20.0, 0.0);
            let raw = RawCurve {
                curve: EdgeCurve::Line,
                bbox: Aabb3 {
                    min: start,
                    max: end,
                },
                t_range: (0.0, 800.0_f64.sqrt()),
                p_start: start,
                p_end: end,
            };
            let FaceClip::Range((lo, hi)) =
                clip_line_to_two_discs(&topo, a, b, &raw, Tolerance::default())
            else {
                panic!("translated resolved chord must survive at shift={shift}");
            };
            // Exact stored coordinates give y=x+beta in the local plane,
            // beta=2.82842712104320526123046875. Independently solving
            // x²+(x+beta)²=4 with 80-digit decimal arithmetic gives these
            // parameter fractions and a positive 0.0002046814378 chord.
            assert!((lo - 0.429_285_703_683_103_26).abs() < 1e-10, "lo={lo}");
            assert!((hi - 0.429_292_940_264_736_5).abs() < 1e-10, "hi={hi}");
            assert!((hi - lo) * 800.0_f64.sqrt() > 0.0002);
        }
    }

    #[test]
    fn two_disc_line_clip_declines_unresolved_arithmetic() {
        let mut topo = Topology::new();
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.5), Vec3::new(0.0, 0.0, 1.0), 2.0).unwrap();
        let a = disc_face(&mut topo, circle.clone());
        let b = disc_face(&mut topo, circle);
        let start = Point3::new(-1e200, 0.0, 0.5);
        let end = Point3::new(1e200, 0.0, 0.5);
        let raw = RawCurve {
            curve: EdgeCurve::Line,
            bbox: Aabb3 {
                min: start,
                max: end,
            },
            t_range: (0.0, 2e200),
            p_start: start,
            p_end: end,
        };
        assert!(matches!(
            clip_line_to_two_discs(&topo, a, b, &raw, Tolerance::default()),
            FaceClip::Indeterminate
        ));
    }

    /// B52: the face broad-phase box must contain the whole rim wherever the
    /// seam sits. The box–cylinder notch (rim r = 2 about (0.5, −1.5)) lost
    /// its x = 0 generator at y = 0.436 when the seam at 2.0 rad put the
    /// 8-interval sampled box top at y = 0.374 instead of 0.5.
    #[test]
    fn closed_circle_face_box_is_exact_at_every_seam() {
        let (cx, cy, r) = (0.5, -1.5, 2.0);
        for k in 0..64 {
            let seam = f64::from(k).mul_add(std::f64::consts::TAU / 64.0, 0.3);
            let mut topo = Topology::new();
            let circle = Circle3D::new_with_ref(
                Point3::new(cx, cy, 0.5),
                Vec3::new(0.0, 0.0, 1.0),
                r,
                Vec3::new(seam.cos(), seam.sin(), 0.0),
            )
            .unwrap();
            let face = disc_face(&mut topo, circle);
            let bb = compute_face_bbox(&topo, face, Tolerance::default()).unwrap();
            for (got, want) in [
                (bb.min.x(), cx - r),
                (bb.max.x(), cx + r),
                (bb.min.y(), cy - r),
                (bb.max.y(), cy + r),
            ] {
                assert!(
                    (got - want).abs() <= 1e-12,
                    "seam {seam:.4}: box bound {got} vs rim extent {want}"
                );
            }
        }
    }

    /// Ellipse arcs: the extrema plus the endpoints bound a dense sampling of
    /// every window, and every returned point lies on the ellipse (the bound
    /// never widens past the arc).
    #[test]
    fn ellipse_arc_extrema_bound_a_dense_sampling() {
        let (a, b) = (3.0, 1.25);
        let center = Point3::new(1.0, 2.0, 3.0);
        let ellipse = Ellipse3D::new_with_ref(
            center,
            Vec3::new(1.0, 2.0, 2.0),
            a,
            b,
            Vec3::new(2.0, -1.0, 0.0),
        )
        .unwrap();
        let curve = EdgeCurve::Ellipse(ellipse.clone());
        for (t0, t1) in [
            (0.2, 1.4),
            (-2.0, 3.5),
            (5.0, 9.0),
            (0.0, std::f64::consts::TAU),
        ] {
            let extrema = conic_arc_axis_extrema(&curve, t0, t1);
            for p in &extrema {
                let d = *p - center;
                let (x, y) = (d.dot(ellipse.u_axis()) / a, d.dot(ellipse.v_axis()) / b);
                assert!(
                    (x.hypot(y) - 1.0).abs() <= 1e-12 && d.dot(ellipse.normal()).abs() <= 1e-12,
                    "arc ({t0}, {t1}): extremum {p:?} off the ellipse"
                );
            }
            let mut pts = vec![ellipse.evaluate(t0), ellipse.evaluate(t1)];
            pts.extend(extrema);
            let boxed = Aabb3::from_points(pts).expanded(1e-12);
            for i in 0..=20_000 {
                let t = (t1 - t0).mul_add(f64::from(i) / 20_000.0, t0);
                assert!(
                    boxed.contains_point(ellipse.evaluate(t)),
                    "arc ({t0}, {t1}): point at t={t} escapes the box"
                );
            }
        }
    }
}

#[cfg(test)]
mod helper_oracle_tests;

#[cfg(test)]
mod carrier_clearance_oracle_tests;

#[cfg(test)]
mod ruled_plane_tests;

#[cfg(test)]
mod ruled_offset_tests;

#[cfg(test)]
mod multi_span_section_tests;

#[cfg(test)]
mod junction_snap_oracle_tests;

#[cfg(test)]
mod closed_window_end_tests;

#[cfg(test)]
mod closed_window_partner_tests;

#[cfg(test)]
mod plane_hole_tests;

#[cfg(test)]
mod plane_section_oracle_tests;

#[cfg(test)]
mod span_off_outline_tests;

#[cfg(test)]
mod cylinder_span_off_face_tests;

#[cfg(test)]
mod pointed_sector_tests;

#[cfg(test)]
mod shared_apex_tests {
    #![allow(clippy::unwrap_used)]

    use std::f64::consts::{FRAC_PI_2, PI};

    use remus_math::surfaces::ConicalSurface;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::face::FaceSurface;

    use super::{AlgoError, refuse_cones_sharing_an_apex};

    use remus_math::tolerance::Tolerance;
    /// A face from the apex out to `v = 5`, and one on the other nappe.
    const UP: Option<(f64, f64)> = Some((0.0, 5.0));
    const DOWN: Option<(f64, f64)> = Some((-5.0, 0.0));

    fn apex() -> Point3 {
        Point3::new(1.0, 2.0, 3.0)
    }

    /// A cone on `apex` with its axis `s` from `z` in the `x z` plane, and
    /// `half` its half-angle from the radial plane.
    fn cone_at(apex: Point3, s: f64, half: f64) -> FaceSurface {
        FaceSurface::Cone(
            ConicalSurface::new(apex, Vec3::new(s.sin(), 0.0, s.cos()), half).unwrap(),
        )
    }

    fn cone(s: f64, half: f64) -> FaceSurface {
        cone_at(apex(), s, half)
    }

    fn refused(a: &FaceSurface, b: &FaceSurface, bands: [Option<(f64, f64)>; 2]) -> bool {
        let refused = |result| {
            matches!(result, Err(AlgoError::IntersectionFailed(m))
                if m.starts_with("cone faces sharing an apex"))
        };
        let forward = refused(refuse_cones_sharing_an_apex(
            a,
            b,
            bands,
            Tolerance::default(),
        ));
        let back = refused(refuse_cones_sharing_an_apex(
            b,
            a,
            [bands[1], bands[0]],
            Tolerance::default(),
        ));
        assert_eq!(forward, back, "the reading depends on the operand order");
        forward
    }

    /// Half-angles 0.6 and 0.8 put the rulings `0.971` and `0.771` from the
    /// axes. Every separation is refused: crossing (0.2 to 1.742), touching
    /// along a ruling at either end, nested, apart, tip to tip, nearly
    /// parallel (under the coaxial test and above it) and coaxial, and
    /// coaxial cones of one half-angle on opposite nappes.
    #[test]
    fn pointed_cones_on_one_apex_are_refused_at_every_separation() {
        let touch = (FRAC_PI_2 - 0.6) + (FRAC_PI_2 - 0.8);
        for s in [
            1.0,
            0.25,
            1.7,
            touch,
            0.2,
            0.1,
            touch + 0.2,
            PI - 1e-3,
            PI,
            5e-4,
            1e-6,
            0.0,
        ] {
            assert!(refused(&cone(0.0, 0.6), &cone(s, 0.8), [UP, UP]), "s {s}");
        }
        // Equal half-angles, nearly parallel axes: they cross along
        // two rulings, and are refused too.
        for s in [5e-4, 2e-5, 1e-5, 1e-6] {
            assert!(refused(&cone(0.0, 0.6), &cone(s, 0.6), [UP, UP]), "s {s}");
        }
        // One face on each nappe: tip to tip about one axis, or crossing.
        assert!(refused(&cone(0.0, 0.6), &cone(0.0, 0.6), [UP, DOWN]));
        assert!(refused(&cone(0.0, 0.6), &cone(PI - 1.0, 0.8), [UP, DOWN]));
        // Apexes within the tolerance.
        let near = apex() + Vec3::new(0.0, 5e-8, 0.0);
        assert!(refused(&cone(0.0, 0.6), &cone_at(near, 1.0, 0.8), [UP, UP]));
    }

    #[test]
    fn placement_uncertainty_can_refuse_but_never_proves_coincidence() {
        let p = Point3::new(1e9, 0.0, 0.0);
        let q = Point3::new(1e9_f64.next_up(), 0.0, 0.0);
        let a = cone_at(p, 0.0, 0.6);
        let rounded = Some((-2e-7, 5.0));
        assert!(refused(&a, &cone_at(q, 0.7, 0.6), [rounded, UP]));
        assert!(refused(&a, &cone_at(q, 0.0, 0.6), [rounded, UP]));
        assert!(!refused(&a, &a, [rounded, UP]));
        let long = Some((0.0, 1e7));
        assert!(refused(&a, &cone_at(p, 5e-13, 0.6), [long, long]));
    }

    /// Pairs the reading leaves to the established path: two faces of one
    /// nappe (the stored axes either way round), apexes apart, a face that
    /// does not end at its apex, a face straddling it, a missing band, and
    /// a cone against another carrier.
    #[test]
    fn other_pairs_keep_the_established_path() {
        let kept = |a: &FaceSurface, b: &FaceSurface, bands| {
            !refused(a, b, bands)
                && refuse_cones_sharing_an_apex(a, b, bands, Tolerance::default()).is_ok()
        };
        let c = cone(0.3, 0.6);
        assert!(kept(&c, &cone(0.3, 0.6), [UP, UP]));
        assert!(kept(&c, &cone(0.3 + PI, 0.6), [UP, DOWN]));
        assert!(kept(&c, &cone(0.3, 0.6 + 1e-13), [UP, UP]));
        let apart = cone_at(apex() + Vec3::new(0.0, 0.0, 0.1), 1.0, 0.8);
        assert!(kept(&c, &apart, [UP, UP]));
        for band in [
            Some((1.0, 5.0)),
            Some((-1.0, 5.0)),
            Some((-5.0, -1.0)),
            None,
        ] {
            assert!(kept(&c, &cone(1.0, 0.8), [UP, band]), "{band:?}");
        }
        let plane = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 3.0,
        };
        assert!(kept(&c, &plane, [UP, None]));
    }
}
