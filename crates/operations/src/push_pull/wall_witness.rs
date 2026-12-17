//! The verify-after rung of a partial boss-wall resize: the
//! topology-preserving rebuild without its sweep-clearance certificate,
//! accepted only when a boolean construction of the resized wall agrees with
//! it.
//!
//! The rebuild keeps every face, edge and vertex and re-intersects the
//! wall's neighbours with the new cylinder; what the clearance certificate
//! guards against is a contact the rebuild cannot see (the sweep reaching a
//! face or edge it does not re-intersect). The witness is built from the
//! untouched source by the boolean engine, which computes every contact,
//! the way a fresh part would be built:
//!
//! 1. Cut the old boss away: the cylinder just outside the old radius over
//!    the wall's axial span (slightly extended), less the region behind the
//!    wall's side planes (the intersection of their inner half-spaces, over
//!    the sides' heights). That region is the material the boss shares with
//!    what it stands against; outside it, everything within the old wall
//!    belongs to the boss.
//! 2. Fuse the cylinder at the new radius over the wall's exact axial span.
//!
//! The witness is unified and must then match the rebuild exactly
//! ([`crate::verify_after::bodies_agree`]). Both read the same edit, so the
//! side planes are the edit's own semantics; the boolean computes, and the
//! rebuild assumes, everything else. Any material the cut takes that is not
//! the boss (a feature within the cut's reach) is not put back, so it makes
//! the two disagree and the edit keeps its refusal. A hidden block corner
//! that would cross the wall is a proven limit the rebuild still refuses
//! (`remus_offset`'s `wall_corners`), so a rung never sees one.
//!
//! When the boolean engine refuses that construction, the witness is built
//! once more another way ([`detour`]), on a copy with a unified wall split
//! back at its block's top: the fuse with the new cylinder for a wall that
//! grows (which contains the old boss), or, for one that shrinks, the
//! strip and fuse after first growing the wall off every plane it touched.
//! A boss tangent to a block side needs it: the strip's cap on the block's
//! top meets that top where the tangency pinches it to a point. The shrink
//! path is taken only when it builds the source's own reading
//! ([`detour_keeps_the_reading`]): the growth the strip keeps lies in
//! source material, and any side the growth adds strips only air.
//!
//! The order matters to the boolean engine: a cutter or tool whose cap plane
//! meets the old partial wall along its rim leaves the section circle whole
//! across the wall's angular gap and fails shell assembly, so the witness
//! never fuses onto the old wall or cuts across it with a plane.

use remus_check::classify::{ClassifyOptions, PointClassification, PreparedSolid};
use remus_math::compact_sort::CompactSort;
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::{axial_extent, place_cylinder, unit};
use crate::boolean::{BooleanOp, boolean};
use crate::verify_after::Disagreement;

/// How far past the old radius the cut that strips the old boss reaches,
/// relative to it: clear of the old wall, so the cut never runs along it.
const OUTER_REACH: f64 = 0.02;
/// How far past the wall's rims that cut reaches, relative to the wall's
/// height.
const AXIAL_REACH: f64 = 0.05;
/// How far, relative to the old radius, the witness's detour grows a wall
/// that shrinks before stripping it ([`detour`]): within the strip's reach
/// ([`OUTER_REACH`]), so the strip still runs clear of the grown wall.
const DETOUR_GROWTH: f64 = 0.01;
/// Seam directions tried for the witness's cylinders.
const SEAM_CANDIDATES: usize = 16;
/// How many other seam directions the construction falls back to when the
/// boolean engine refuses it with the first.
const SEAM_RETRIES: usize = 2;

fn refuse<T>(reason: &str) -> Result<T, Disagreement> {
    Err(Disagreement(format!("witness: {reason}")))
}

/// The witness step that failed, named in the decline (diagnostics only).
fn step(name: &'static str) -> impl Fn(crate::OperationsError) -> Disagreement {
    move |error| Disagreement(format!("witness {name}: {error}"))
}

/// The edit's reading that the witness builds, in the wall's frame: a point
/// `p` has coordinates `x = (p − origin)·u`, `y = (p − origin)·v` and level
/// `w = (p − origin)·axis`.
///
/// The resized body is `(S \ X) ∪ N`, where `S` is the source, `X` the old
/// boss (the cylinder of the old radius over the wall's levels, less the
/// prism) and `N` the cylinder of the new radius over the same levels. The
/// witness cuts a slightly larger `X` (see [`OUTER_REACH`]); material of the
/// source between the two makes the witness differ from the reading.
#[derive(Debug, Clone)]
pub(super) struct Reading {
    pub origin: Point3,
    pub axis: Vec3,
    pub u: Vec3,
    pub v: Vec3,
    /// The old radius.
    pub radius: f64,
    /// The new radius.
    pub new_radius: f64,
    /// The wall's levels, low then high.
    pub levels: [f64; 2],
    /// The radius the witness's strip reaches to.
    pub reach: f64,
    /// How far past each of the wall's levels the strip reaches.
    pub over: f64,
    /// The prism behind the wall's side planes, when it has sides.
    pub prism: Option<Prism>,
}

/// The region behind a partial wall's side planes: `n_u x + n_v y ≤ offset`
/// for every `[n_u, n_v, offset]` of `planes`, between `levels`.
#[derive(Debug, Clone)]
pub(super) struct Prism {
    pub planes: Vec<[f64; 3]>,
    pub levels: [f64; 2],
}

/// Build the witness of resizing the outward partial wall `face` of `solid`
/// to `new_radius`, on a private arena.
pub(super) fn partial_wall_witness(
    source: &Topology,
    solid: SolidId,
    face: FaceId,
    cylinder: &CylindricalSurface,
    new_radius: f64,
) -> Result<(Topology, SolidId), Disagreement> {
    let plan = plan_witness(source, solid, face, cylinder, new_radius)?;
    construct_witness(source, solid, &plan)
}

/// [`partial_wall_witness`], with the edit's reading it builds.
#[cfg(test)]
pub(super) fn build_witness(
    source: &Topology,
    solid: SolidId,
    face: FaceId,
    cylinder: &CylindricalSurface,
    new_radius: f64,
) -> Result<(Topology, SolidId, Reading), Disagreement> {
    let plan = plan_witness(source, solid, face, cylinder, new_radius)?;
    let (topo, result) = construct_witness(source, solid, &plan)?;
    Ok((topo, result, plan.reading))
}

/// [`build_witness`] through the [`detour`] alone, whether or not the plain
/// construction would build.
#[cfg(test)]
pub(super) fn build_detour(
    source: &Topology,
    solid: SolidId,
    face: FaceId,
    cylinder: &CylindricalSurface,
    new_radius: f64,
) -> Result<(Topology, SolidId), Disagreement> {
    let plan = plan_witness(source, solid, face, cylinder, new_radius)?;
    detour(source, solid, &plan)
}

/// The shrink [`detour`]'s guard on `face`'s wall, read as if its grown wall
/// kept the old wall's sides, without building anything (a part whose
/// detour fuse the boolean engine refuses still has its guard read).
///
/// `added` are side planes the grown wall would add, each as a model-space
/// outward normal and a point on it.
#[cfg(test)]
pub(super) fn detour_guard(
    source: &Topology,
    solid: SolidId,
    face: FaceId,
    cylinder: &CylindricalSurface,
    new_radius: f64,
    added: &[(Vec3, Point3)],
) -> Result<(), Disagreement> {
    let plan = plan_witness(source, solid, face, cylinder, new_radius)?;
    let mut grown = plan.reading.clone();
    if let Some(prism) = grown.prism.as_mut() {
        for &(normal, point) in added {
            prism.planes.push([
                normal.dot(grown.u),
                normal.dot(grown.v),
                normal.dot(point - grown.origin),
            ]);
        }
    }
    detour_keeps_the_reading(
        source,
        solid,
        &plan,
        &grown,
        plan.reading.radius * (1.0 + DETOUR_GROWTH),
    )
}

/// The levels [`detour_keeps_the_reading`] reads `probe`, a face of the
/// source, at, in the frame of the wall `face`'s reading.
#[cfg(test)]
pub(super) fn detour_face_levels(
    source: &Topology,
    solid: SolidId,
    face: FaceId,
    cylinder: &CylindricalSurface,
    probe: FaceId,
) -> Result<[f64; 2], Disagreement> {
    let plan = plan_witness(source, solid, face, cylinder, cylinder.radius())?;
    let frame = Frame {
        reading: &plan.reading,
    };
    Ok(frame.face_extent(source, probe)?.levels)
}

/// The levels [`detour_keeps_the_reading`] reads `probe`, an edge of the
/// source, at, in the frame of the wall `face`'s reading.
#[cfg(test)]
pub(super) fn detour_edge_levels(
    source: &Topology,
    solid: SolidId,
    face: FaceId,
    cylinder: &CylindricalSurface,
    probe: remus_topology::edge::EdgeId,
) -> Result<[f64; 2], Disagreement> {
    let plan = plan_witness(source, solid, face, cylinder, cylinder.radius())?;
    let frame = Frame {
        reading: &plan.reading,
    };
    Ok(frame.edge_extent(source, probe)?.levels)
}

/// A witness one rung built, kept for the next rung of the same edit. The
/// construction reads only the untouched source and the edit, and runs on a
/// fresh arena, so a second build would repeat the first exactly, failure
/// included (a failed strip can spend most of a second in the boolean
/// engine).
pub(super) type BuiltWitness = Result<(Topology, SolidId), Disagreement>;

/// Everything the witness's construction reads from the source, decided
/// before any of it is built: the edit's reading, the direction of its
/// cylinders' seams and the footprint of the prism its strip spares. The
/// boolean rung's cheap exact checks read the plan, so a part they decline
/// never reaches the boolean engine.
#[derive(Debug, Clone)]
pub(super) struct WitnessPlan {
    /// The edit's reading the witness builds.
    pub reading: Reading,
    /// The wall in the source.
    face: FaceId,
    /// The wall's base point and height along the axis.
    base: Point3,
    height: f64,
    /// The seam directions of the witness's cylinders, the preferred one
    /// first: the construction falls back to the others, in order, only when
    /// the boolean engine refuses it with the ones before.
    seams: Vec<Vec3>,
    /// The hidden prism's floor polygon (world points) and its height, when
    /// the wall has sides.
    hidden: Option<(Vec<Point3>, f64)>,
}

/// The witness's plan: its reading and the shapes its construction builds,
/// read from the source alone. Declines what [`construct_witness`] would
/// decline before its first boolean (sides that are not planes along the
/// axis, sides of different heights, no seam direction clear of them).
pub(super) fn plan_witness(
    source: &Topology,
    solid: SolidId,
    face: FaceId,
    cylinder: &CylindricalSurface,
    new_radius: f64,
) -> Result<WitnessPlan, Disagreement> {
    plan_with_reach(
        source,
        solid,
        face,
        cylinder,
        new_radius,
        cylinder.radius() * (1.0 + OUTER_REACH),
    )
}

/// [`plan_witness`] with the strip reaching to `reach` about the axis.
fn plan_with_reach(
    source: &Topology,
    solid: SolidId,
    face: FaceId,
    cylinder: &CylindricalSurface,
    new_radius: f64,
    reach: f64,
) -> Result<WitnessPlan, Disagreement> {
    let radius = cylinder.radius();
    let axis = unit(cylinder.axis())?;
    let (base, height) = axial_extent(source, face, cylinder)?;
    let over = height * AXIAL_REACH;
    let hidden = hidden_prism(
        source,
        solid,
        face,
        cylinder,
        [base, base + axis * height],
        over,
        [new_radius.min(reach), reach],
    )?;
    let (u, v) = frame(cylinder)?;
    let origin = cylinder.origin();
    let level = |point: Point3| (point - origin).dot(axis);
    let (seams, hidden, prism) = if let Some(HiddenPrism {
        floor,
        height,
        seams,
        prism,
    }) = hidden
    {
        (seams, Some((floor, height)), Some(prism))
    } else {
        // No sides: any direction is clear. The others turn one candidate
        // step either way off the cylinder's own.
        let (x, y) = (cylinder.x_axis(), cylinder.y_axis());
        #[allow(clippy::cast_precision_loss)]
        let (sin, cos) = (std::f64::consts::TAU / SEAM_CANDIDATES as f64).sin_cos();
        (vec![x, x * cos + y * sin, x * cos - y * sin], None, None)
    };
    Ok(WitnessPlan {
        reading: Reading {
            origin,
            axis,
            u,
            v,
            radius,
            new_radius,
            levels: [level(base), level(base + axis * height)],
            reach,
            over,
            prism,
        },
        face,
        base,
        height,
        seams,
        hidden,
    })
}

/// Build the witness `plan` describes from the untouched `source`, on a
/// private arena: strip the old boss with the boolean engine, fuse the
/// cylinder at the new radius, unify.
///
/// The seam direction of the construction's cylinders is the plan's first.
/// When the boolean engine refuses a step with it, the whole construction is
/// repeated, on a fresh arena, with each of the plan's other seam directions
/// in turn. The seam only places a vertex on each circle, so every attempt
/// builds the same body; the engine can refuse one placement (a seam on the
/// wall's mirror line, where the prism's side meets the cylinder
/// symmetrically about it) and build another. The first refusal is
/// returned when every attempt is refused.
pub(super) fn construct_witness(
    source: &Topology,
    solid: SolidId,
    plan: &WitnessPlan,
) -> Result<(Topology, SolidId), Disagreement> {
    let first = match strip_and_fuse(source, solid, plan) {
        Ok(built) => return Ok(built),
        Err(refusal) => refusal,
    };
    detour(source, solid, plan).map_err(|refusal| {
        log::debug!("witness detour declined: {}", refusal.0);
        first
    })
}

/// The same body built another way, for when the boolean engine refuses
/// [`strip_and_fuse`] on the source (a boss tangent to a block side, whose
/// strip caps the block's top where it pinches to a point at the tangency).
///
/// On a private copy of the source, a wall unified across the level where
/// its sides stop is first split there ([`split_wall_at`]). Then:
///
/// - a wall that grows contains the old boss, so the reading `(S \ X) ∪ N`
///   is `S ∪ N`, and the fuse with the new cylinder is the construction;
/// - a wall that shrinks is first grown by [`DETOUR_GROWTH`], moving it off
///   every plane it touched, and that body is stripped and fused at the new
///   radius as the plan does, the strip reaching only as far as the plan's.
///   The grown wall's sides are its crossings with the planes it touched,
///   so the strip takes everything the growth added outside them.
///
/// Neither changes what a rung accepts: the rungs check the result against
/// the source's own reading.
fn detour(
    source: &Topology,
    solid: SolidId,
    plan: &WitnessPlan,
) -> Result<(Topology, SolidId), Disagreement> {
    let reading = &plan.reading;
    let grows = reading.new_radius >= reading.radius;
    let radius = if grows {
        reading.new_radius
    } else {
        reading.radius * (1.0 + DETOUR_GROWTH)
    };
    let mut first = None;
    for &seam in &plan.seams {
        let attempt = (|| -> Result<(Topology, SolidId), Disagreement> {
            let mut scratch = Topology::new();
            let copied =
                crate::copy::copy_solid_between_with_entity_map(source, &mut scratch, solid)?;
            if let Some(level) = plan.side_top() {
                let face = *copied.face_map.get(&plan.face.index()).ok_or_else(|| {
                    Disagreement("witness: the copied source lost its wall".into())
                })?;
                split_wall_at(&mut scratch, copied.solid, face, reading, level)?;
            }
            let wall = place_cylinder(
                &mut scratch,
                plan.base,
                reading.axis,
                seam,
                radius,
                plan.height,
            )?;
            let grown = boolean(&mut scratch, BooleanOp::Fuse, copied.solid, wall)
                .map_err(step("detour fuse"))?;
            crate::heal::unify_faces_checked(&mut scratch, grown).map_err(step("detour unify"))?;
            if grows {
                return Ok((scratch, grown));
            }
            let face = coaxial_wall(&scratch, grown, reading, radius)?;
            let FaceSurface::Cylinder(cylinder) = scratch.face(face)?.surface().clone() else {
                return refuse("detour: the grown wall is not a cylinder");
            };
            let grown_plan = plan_with_reach(
                &scratch,
                grown,
                face,
                &cylinder,
                reading.new_radius,
                reading.reach,
            )?;
            detour_keeps_the_reading(source, solid, plan, &grown_plan.reading, radius)?;
            strip_and_fuse(&scratch, grown, &grown_plan)
        })();
        match attempt {
            Ok(built) => return Ok(built),
            Err(refusal) => {
                first.get_or_insert(refusal);
            }
        }
    }
    Err(first.unwrap_or_else(|| Disagreement("witness: no seam direction".into())))
}

/// Whether the shrink [`detour`] builds the source's own reading. Within the
/// strip's reach it builds `((S ∪ G) ∩ P') ∪ N`, where `G` is the growth to
/// `grown` and `P'` the prism the grown wall's sides span (`grown`'s
/// reading), against the reading's `(S ∩ P) ∪ N`. They agree when `P'`
/// keeps every side plane of `P` at its levels and adds only planes the old
/// boss lies wholly behind (a block side the wall was tangent to, or missed,
/// that the growth crosses), and two regions read as follows:
///
/// - `D` (what the growth keeps): the points within `grown` of the axis,
///   inside `P'` and between the levels `G` and `P'` share must all be
///   source material, so `G` adds nothing there. No source face other than
///   the old wall may meet `D`, no edge of the old wall may run inside it on
///   the old radius, and a point just outside the old wall in every arc of
///   the old radius inside `P'` must classify inside the source. With no
///   face inside `D` and the wall wholly in or out of each such arc, `D` is
///   one convex block of material or the wall bounds air in it, and the
///   points tell which.
/// - `B_i`, for each added plane: the points within the strip's reach,
///   inside `P`, beyond the added plane and between the strip's levels must
///   all be air, so the strip takes nothing of the source there. No source
///   face other than the old wall (wholly behind the plane) may meet it, and
///   one of its points must classify outside the source.
///
/// Each region is read shrunk by the rounding band ([`rounding_band`]), not
/// the level band, which far from the origin is wider than a real feature;
/// past the placement envelope, where the rounding passes a sixteenth of
/// the linear tolerance, the detour declines. A face is read from pieces
/// whose hull holds it (a planar face over both its outer wire's edges and
/// its stored plane, any other from its conservative box), so a face near
/// a region declines rather than passes.
fn detour_keeps_the_reading(
    source: &Topology,
    solid: SolidId,
    plan: &WitnessPlan,
    grown: &Reading,
    radius: f64,
) -> Result<(), Disagreement> {
    let reading = &plan.reading;
    let added = match (&reading.prism, &grown.prism) {
        (None, None) => return Ok(()),
        (Some(_), Some(_)) => match added_planes(reading, grown) {
            Some(added) => added,
            None => return refuse("detour: the grown wall's sides do not narrow the wall's"),
        },
        _ => return refuse("detour: the grown wall's sides do not narrow the wall's"),
    };
    let Some(prism) = reading.prism.as_ref() else {
        return Ok(());
    };
    let on = rounding_band(reading);
    let linear = Tolerance::new().linear;
    if on - linear > linear / 16.0 {
        // The band hides what lies within it of a region's boundary: the
        // tolerance, within which positions are the same, and the rounding
        // of reading them. Past the placement envelope that rounding passes
        // a sixteenth of the tolerance, and a feature the band hides could
        // be real material.
        return refuse("detour: the part lies too far from the origin to read to its tolerance");
    }
    if added
        .iter()
        .any(|&[nu, nv, offset]| offset < reading.radius * nu.hypot(nv) - on)
    {
        return refuse("detour: the grown wall's sides cut into the old boss");
    }
    let margin = reading.reach.mul_add(1e-4, 1e-6);
    let kept = Region {
        planes: prism.planes.iter().chain(&added).copied().collect(),
        levels: [
            prism.levels[0].max(reading.levels[0]),
            prism.levels[1].min(reading.levels[1]),
        ],
        reach: radius + margin,
    };
    let stripped: Vec<Region> = added
        .iter()
        .map(|&[nu, nv, offset]| Region {
            planes: prism
                .planes
                .iter()
                .copied()
                .chain(std::iter::once([-nu, -nv, -offset]))
                .collect(),
            levels: [
                prism.levels[0].max(reading.levels[0] - reading.over),
                prism.levels[1].min(reading.levels[1] + reading.over),
            ],
            reach: reading.reach + margin,
        })
        .collect();
    let reader = Frame { reading };

    for face in remus_topology::explorer::solid_faces(source, solid)? {
        if face == plan.face {
            continue;
        }
        let extent = reader.face_extent(source, face)?;
        if kept.may_meet(&extent, on) {
            return refuse("detour: a source face meets the growth the strip keeps");
        }
        if stripped.iter().any(|region| region.may_meet(&extent, on)) {
            return refuse("detour: a source face meets what the grown wall's sides strip");
        }
    }

    let classifier = PreparedSolid::prepare(source, solid)
        .map_err(|error| Disagreement(format!("classifier preparation failed: {error}")))?;
    let options = ClassifyOptions {
        tolerance: on,
        ..ClassifyOptions::default()
    };
    let classify = |[x, y, w]: [f64; 3]| {
        classifier
            .classify_point(
                reading.origin + reading.u * x + reading.v * y + reading.axis * w,
                &options,
            )
            .map_err(|error| Disagreement(format!("classification failed: {error}")))
    };

    if kept.levels[1] - kept.levels[0] > 2.0 * on {
        let wall = source.face(plan.face)?;
        for wire in std::iter::once(wall.outer_wire()).chain(wall.inner_wires().iter().copied()) {
            for oriented in source.wire(wire)?.edges() {
                let extent = reader.edge_extent(source, oriented.edge())?;
                if kept.may_meet(&extent, on) {
                    return refuse("detour: the old wall's boundary runs inside the growth kept");
                }
            }
        }
        let mid = 0.5 * (kept.levels[0] + kept.levels[1]);
        let arcs = kept.arcs_inside(reading.radius, on);
        if arcs.is_empty() {
            return refuse("detour: no arc of the old wall's circle lies in the prism kept");
        }
        for angle in arcs {
            // Halfway from the old wall to the growth or to the nearest
            // side ahead along the ray, whichever comes first.
            let (sin, cos) = angle.sin_cos();
            let ahead = kept
                .planes
                .iter()
                .filter_map(|&[nu, nv, offset]| {
                    let rate = nu.mul_add(cos, nv * sin);
                    (rate > 0.0).then(|| (offset - on) / rate)
                })
                .fold(radius, f64::min);
            let probe = 0.5 * (reading.radius + ahead);
            let point = [probe * cos, probe * sin];
            if probe - reading.radius <= 2.0 * on || !kept.strictly_inside(point, on) {
                return refuse("detour: the growth kept has no probe clear of its sides");
            }
            if classify([point[0], point[1], mid])? != PointClassification::Inside {
                return refuse("detour: the growth kept is not all source material");
            }
        }
    }

    for region in &stripped {
        if region.levels[1] - region.levels[0] <= 2.0 * on {
            continue;
        }
        let Some(point) = region.beyond_probe(reading.reach, on)? else {
            continue;
        };
        let mid = 0.5 * (region.levels[0] + region.levels[1]);
        if classify([point[0], point[1], mid])? != PointClassification::Outside {
            return refuse("detour: the grown wall's sides strip source material");
        }
    }
    Ok(())
}

/// A region of the wall's frame [`detour_keeps_the_reading`] reads: the
/// points inside every half-plane `n_u x + n_v y ≤ offset` of `planes`,
/// between `levels` and nearer the axis than `reach`. Read shrunk by a band:
/// a point belongs only when it is inside each by more than the band.
struct Region {
    planes: Vec<[f64; 3]>,
    levels: [f64; 2],
    reach: f64,
}

/// What [`Region::may_meet`] reads of a face or an edge, in the wall's
/// frame: the pieces whose hull holds it, its levels, a lower bound on its
/// distance from the axis and, for a planar face, its plane
/// `n_u x + n_v y + n_w w = offset` with `[n_u, n_v, n_w]` unit.
struct Extent {
    pieces: Vec<Piece>,
    levels: [f64; 2],
    radial: f64,
    plane: Option<[f64; 4]>,
}

/// One edge (or box) of an [`Extent`] in the wall's frame, held by the hull
/// of `points` and, for a circle about the axis, by its `disc`
/// (`[x, y, radius]` across the axis) too: either proves it on one side of
/// a plane. It may lie `slack` past them (its stated tolerance beyond the
/// linear one, which the regions' band already takes).
struct Piece {
    points: Option<Vec<[f64; 3]>>,
    disc: Option<[f64; 3]>,
    levels: [f64; 2],
    slack: f64,
}

impl Piece {
    /// Whether the piece lies on the outer side of `plane`, past `-on`.
    fn outside(&self, plane: [f64; 3], on: f64) -> bool {
        let length = plane[0].hypot(plane[1]);
        let allowance = self.slack.mul_add(length, -on);
        self.points.as_ref().is_some_and(|points| {
            points
                .iter()
                .all(|&[x, y, _]| side(plane, [x, y]) >= allowance)
        }) || self
            .disc
            .is_some_and(|[x, y, radius]| radius.mul_add(-length, side(plane, [x, y])) >= allowance)
    }
}

fn side([nu, nv, offset]: [f64; 3], [x, y]: [f64; 2]) -> f64 {
    nu.mul_add(x, nv * y) - offset
}

impl Region {
    /// Whether the face or edge read as `extent` may meet the region shrunk
    /// by `on`; `false` only when it provably does not.
    fn may_meet(&self, extent: &Extent, on: f64) -> bool {
        if extent.radial >= self.reach
            || extent.levels[1] <= self.levels[0] + on
            || extent.levels[0] >= self.levels[1] - on
        {
            return false;
        }
        let reach = self.reach;
        let tallest = self.levels[0].abs().max(self.levels[1].abs());
        !self.planes.iter().any(|&plane| {
            let [nu, nv, _] = plane;
            extent.pieces.iter().all(|piece| piece.outside(plane, on))
                || extent.plane.is_some_and(|[fu, fv, fw, offset]| {
                    // The face's plane within the region lies within the
                    // band of this one, taken either way round.
                    [1.0, -1.0].iter().any(|&sign: &f64| {
                        let turn = sign.mul_add(fu, -nu).hypot(sign.mul_add(fv, -nv));
                        let tilt = fw.abs() * tallest;
                        turn.mul_add(reach, tilt) + sign.mul_add(offset, -plane[2]).abs() <= on
                    })
                })
        })
    }

    /// Whether `point` is inside every half-plane by more than `on`.
    fn strictly_inside(&self, point: [f64; 2], on: f64) -> bool {
        self.planes.iter().all(|&plane| side(plane, point) < -on)
    }

    /// One angle in each arc of the circle of `radius` about the axis that
    /// lies inside every half-plane by more than `on` (more than one in an
    /// arc where the half-planes' crossings split it).
    fn arcs_inside(&self, radius: f64, on: f64) -> Vec<f64> {
        use std::f64::consts::TAU;
        let mut breaks = Vec::new();
        for &[nu, nv, offset] in &self.planes {
            let length = nu.hypot(nv);
            let bound = (offset - on) / (radius * length);
            if bound <= -1.0 {
                return Vec::new();
            }
            if bound < 1.0 {
                let (direction, opening) = (nv.atan2(nu), bound.acos());
                breaks.push((direction + opening).rem_euclid(TAU));
                breaks.push((direction - opening).rem_euclid(TAU));
            }
        }
        breaks.compact_sort_by(f64::total_cmp);
        let middles: Vec<f64> = if breaks.is_empty() {
            vec![0.0]
        } else {
            (0..breaks.len())
                .map(|index| {
                    let start = breaks[index];
                    let end = if index + 1 < breaks.len() {
                        breaks[index + 1]
                    } else {
                        breaks[0] + TAU
                    };
                    (start, end)
                })
                // Repeated crossings (a side plane read twice) bound no arc.
                .filter(|&(start, end)| end - start > 1e-9)
                .map(|(start, end)| 0.5 * (start + end))
                .collect()
        };
        middles
            .into_iter()
            .filter(|&angle| {
                let (sin, cos) = angle.sin_cos();
                self.strictly_inside([radius * cos, radius * sin], on)
            })
            .collect()
    }

    /// A point inside the region (its last half-plane is the reversed added
    /// plane): `None` when the region lies within the band of that plane, so
    /// there is nothing to read; declined when no probe is found.
    fn beyond_probe(&self, reach: f64, on: f64) -> Result<Option<[f64; 2]>, Disagreement> {
        let Some(&[nu, nv, offset]) = self.planes.last() else {
            return Ok(None);
        };
        let length = nu.hypot(nv);
        let (nu, nv, offset) = (-nu / length, -nv / length, -offset / length);
        if reach - offset <= 2.0 * on {
            return Ok(None);
        }
        let depth = 0.5 * (offset + reach);
        let half = depth.mul_add(-depth, reach * reach).max(0.0).sqrt();
        [0.0, 0.5, -0.5, 0.9, -0.9]
            .iter()
            .map(|&along| {
                [
                    nu.mul_add(depth, -nv * along * half),
                    nv.mul_add(depth, nu * along * half),
                ]
            })
            .find(|&point| point[0].hypot(point[1]) < reach && self.strictly_inside(point, on))
            .map_or_else(
                || refuse("detour: what the grown wall's sides strip has no probe"),
                |point| Ok(Some(point)),
            )
    }
}

/// Reads faces and edges in the wall's frame for [`Region::may_meet`].
struct Frame<'a> {
    reading: &'a Reading,
}

impl Frame<'_> {
    fn local(&self, point: Point3) -> [f64; 3] {
        let d = point - self.reading.origin;
        [
            d.dot(self.reading.u),
            d.dot(self.reading.v),
            d.dot(self.reading.axis),
        ]
    }

    fn box_extent(&self, min: Point3, max: Point3) -> Extent {
        let corners: Vec<[f64; 3]> = (0..8)
            .map(|corner| {
                let pick = |bit: usize, low: f64, high: f64| {
                    if corner & bit == 0 { low } else { high }
                };
                self.local(Point3::new(
                    pick(1, min.x(), max.x()),
                    pick(2, min.y(), max.y()),
                    pick(4, min.z(), max.z()),
                ))
            })
            .collect();
        hull_extent(vec![points_piece(corners, 0.0)])
    }

    /// A face's extent: a planar face's from the hull of its outer wire's
    /// edges (it lies in that hull, which a box turned off the wall's frame
    /// would swell), else from its conservative box; a planar face is also
    /// read by its stored plane (never a vertex, which may lie off it by its
    /// tolerance), which narrows the levels of one across the axis.
    fn face_extent(&self, topo: &Topology, face: FaceId) -> Result<Extent, Disagreement> {
        let data = topo.face(face)?;
        let FaceSurface::Plane { normal, d } = data.surface() else {
            let bounds = crate::measure::conservative_face_set_bounding_box(topo, &[face])?;
            return Ok(self.box_extent(bounds.min, bounds.max));
        };
        let length = normal.length();
        let unit_normal = unit(*normal)?;
        let mut pieces = Some(Vec::new());
        for edge in topo.wire(data.outer_wire())?.edges() {
            let (Some(whole), Some(piece)) = (pieces.as_mut(), self.edge_hull(topo, edge.edge())?)
            else {
                pieces = None;
                break;
            };
            whole.push(piece);
        }
        let mut extent = match pieces {
            Some(pieces) if !pieces.is_empty() => hull_extent(pieces),
            _ => {
                let bounds = crate::measure::conservative_face_set_bounding_box(topo, &[face])?;
                self.box_extent(bounds.min, bounds.max)
            }
        };
        let [nu, nv, nw] = [
            unit_normal.dot(self.reading.u),
            unit_normal.dot(self.reading.v),
            unit_normal.dot(self.reading.axis),
        ];
        let origin = self.reading.origin;
        let offset = (d - normal.dot(Vec3::new(origin.x(), origin.y(), origin.z()))) / length;
        if nw.abs() > 0.5 {
            // Across the axis: within the reach its level departs from the
            // level on the axis by at most the tilt times the reach, and its
            // edges lie off it by at most their slack. The face is read over
            // both its edges and its plane, so neither can hide it. (Its
            // rounding is the band the regions are shrunk by: grown by it
            // too, a face on a region's level would meet it on a tie.)
            let level = offset / nw;
            let slack = extent
                .pieces
                .iter()
                .fold(0.0_f64, |a, piece| a.max(piece.slack));
            let spread = (nu.hypot(nv) * self.reading.reach).mul_add(1.0 / nw.abs(), slack);
            extent.levels = [
                extent.levels[0].min(level - spread),
                extent.levels[1].max(level + spread),
            ];
        }
        extent.plane = Some([nu, nv, nw, offset]);
        Ok(extent)
    }

    /// An edge's extent, from [`Frame::edge_hull`]; declined when the edge
    /// has no certified bound.
    fn edge_extent(
        &self,
        topo: &Topology,
        edge: remus_topology::edge::EdgeId,
    ) -> Result<Extent, Disagreement> {
        match self.edge_hull(topo, edge)? {
            Some(piece) => Ok(hull_extent(vec![piece])),
            None => refuse("detour: an edge of the old wall has no certified bound"),
        }
    }

    /// The edge as a [`Piece`]: a segment by its ends; a circle about a
    /// line along the axis by its whole circle's disc (its tilt off the
    /// frame bounding its levels) and its certified span box; any other
    /// edge by its certified span box. `None` when it has neither.
    fn edge_hull(
        &self,
        topo: &Topology,
        edge: remus_topology::edge::EdgeId,
    ) -> Result<Option<Piece>, Disagreement> {
        let data = topo.edge(edge)?;
        let (start, end) = (topo.vertex(data.start())?, topo.vertex(data.end())?);
        let stated = data
            .tolerance()
            .unwrap_or(0.0)
            .max(start.tolerance())
            .max(end.tolerance());
        let slack = (stated - Tolerance::new().linear).max(0.0);
        if matches!(data.curve(), EdgeCurve::Line) {
            let ends = vec![self.local(start.point()), self.local(end.point())];
            return Ok(Some(points_piece(ends, slack)));
        }
        let bound = remus_check::distance::face_bounds::edge_span_bound(topo, edge)
            .map_err(|error| Disagreement(format!("witness: edge bound failed: {error}")))?;
        let boxed = bound.is_prunable().then(|| {
            let aabb = bound.aabb();
            self.box_extent(aabb.min, aabb.max)
        });
        if let EdgeCurve::Circle(circle) = data.curve() {
            let tilt = circle.normal().cross(self.reading.axis).length();
            if tilt <= 1e-9 {
                // Its projection on the frame's plane lies within the disc of
                // its radius about its centre's.
                let [x, y, level] = self.local(circle.center());
                let radius = circle.radius();
                let spread = tilt.mul_add(radius, slack);
                let levels = [level - spread, level + spread];
                // Both hold the edge, each with its slack; where rounding
                // leaves them disjoint, it lies within either.
                let (levels, points) = boxed.map_or((levels, None), |boxed| {
                    let boxed_levels = [boxed.levels[0] - slack, boxed.levels[1] + slack];
                    let both = [
                        levels[0].max(boxed_levels[0]),
                        levels[1].min(boxed_levels[1]),
                    ];
                    (
                        if both[0] <= both[1] {
                            both
                        } else {
                            [
                                levels[0].min(boxed_levels[0]),
                                levels[1].max(boxed_levels[1]),
                            ]
                        },
                        boxed
                            .pieces
                            .into_iter()
                            .next()
                            .and_then(|piece| piece.points),
                    )
                });
                return Ok(Some(Piece {
                    points,
                    disc: Some([x, y, radius]),
                    levels,
                    slack,
                }));
            }
        }
        Ok(boxed
            .and_then(|boxed| boxed.pieces.into_iter().next())
            .map(|mut piece| {
                piece.slack = slack;
                piece.levels = [piece.levels[0] - slack, piece.levels[1] + slack];
                piece
            }))
    }
}

/// A [`Piece`] held by the hull of `points`, `slack` past them.
fn points_piece(points: Vec<[f64; 3]>, slack: f64) -> Piece {
    let levels = points
        .iter()
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], c| {
            [a.min(c[2]), b.max(c[2])]
        });
    Piece {
        points: Some(points),
        disc: None,
        levels: [levels[0] - slack, levels[1] + slack],
        slack,
    }
}

/// The extent of `pieces`. Its distance from the axis is read twice, from
/// each piece's points and from its disc's box where it has one, either
/// holding it, and the larger bound kept, less the pieces' slack.
fn hull_extent(pieces: Vec<Piece>) -> Extent {
    let levels = pieces
        .iter()
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], piece| {
            [a.min(piece.levels[0]), b.max(piece.levels[1])]
        });
    let slack = pieces.iter().fold(0.0_f64, |a, piece| a.max(piece.slack));
    let disc_box = |piece: &Piece| -> Option<Vec<[f64; 3]>> {
        let [x, y, radius] = piece.disc?;
        let mut corners = Vec::with_capacity(8);
        for w in piece.levels {
            for (du, dv) in [(-1.0_f64, -1.0_f64), (1.0, -1.0), (-1.0, 1.0), (1.0, 1.0)] {
                corners.push([du.mul_add(radius, x), dv.mul_add(radius, y), w]);
            }
        }
        Some(corners)
    };
    let read = |prefer_disc: bool| -> f64 {
        let mut corners = Vec::new();
        for piece in &pieces {
            let chosen = if prefer_disc {
                disc_box(piece).or_else(|| piece.points.clone())
            } else {
                piece.points.clone().or_else(|| disc_box(piece))
            };
            match chosen {
                Some(more) => corners.extend(more),
                None => return 0.0,
            }
        }
        super::wall_boolean::hull_distance_from_axis(&corners)
    };
    Extent {
        radial: read(false).max(read(true)) - slack,
        pieces,
        levels,
        plane: None,
    }
}

/// The side planes `b`'s prism adds to `a`'s, in `a`'s frame, when it keeps
/// every plane of `a`'s at the same levels; `None` when it does not. Each
/// reading has its own frame and origin, so `b`'s planes and levels are
/// carried into `a`'s frame, and two planes are the same only when they
/// stay within the level band of each other over the strip's reach.
fn added_planes(a: &Reading, b: &Reading) -> Option<Vec<[f64; 3]>> {
    let (pa, pb) = (a.prism.as_ref()?, b.prism.as_ref()?);
    let on = rounding_band(a).max(rounding_band(b));
    let reach = a.reach.max(b.reach);
    let tallest = pa.levels[0].abs().max(pa.levels[1].abs());
    let shift = b.origin - a.origin;
    let carried: Vec<([f64; 3], f64)> = pb
        .planes
        .iter()
        .map(|&[nu, nv, offset]| {
            let normal = b.u * nu + b.v * nv;
            (
                [normal.dot(a.u), normal.dot(a.v), offset + normal.dot(shift)],
                normal.dot(a.axis),
            )
        })
        .collect();
    let same = |[nu, nv, offset]: [f64; 3], ([mu, mv, other], tilt): ([f64; 3], f64)| {
        (nu - mu)
            .hypot(nv - mv)
            .mul_add(reach, tilt.abs() * tallest)
            + (offset - other).abs()
            <= on
    };
    let level_shift = shift.dot(a.axis);
    if a.axis.dot(b.axis) <= 0.0
        || a.axis.cross(b.axis).length() * reach.max(tallest) > on
        || pa
            .levels
            .iter()
            .zip(pb.levels)
            .any(|(x, y)| (x - (y + level_shift)).abs() > on)
        || !pa
            .planes
            .iter()
            .all(|&plane| carried.iter().any(|&other| same(plane, other)))
    {
        return None;
    }
    Some(
        carried
            .iter()
            .filter(|&&other| !pa.planes.iter().any(|&own| same(own, other)))
            .map(|&(plane, _)| plane)
            .collect(),
    )
}

/// The one face of `solid` on the cylinder of `radius` about the reading's
/// axis.
fn coaxial_wall(
    topo: &Topology,
    solid: SolidId,
    reading: &Reading,
    radius: f64,
) -> Result<FaceId, Disagreement> {
    let band = level_band(reading);
    let mut found = None;
    for face in remus_topology::explorer::solid_faces(topo, solid)? {
        let FaceSurface::Cylinder(cylinder) = topo.face(face)?.surface() else {
            continue;
        };
        let axis = unit(cylinder.axis())?;
        let offset = cylinder.origin() - reading.origin;
        let off_axis = (offset - reading.axis * offset.dot(reading.axis)).length();
        if axis.cross(reading.axis).length() > Tolerance::new().angular
            || off_axis > band
            || (cylinder.radius() - radius).abs() > band
        {
            continue;
        }
        if found.replace(face).is_some() {
            return refuse("detour: the grown wall is more than one face");
        }
    }
    found.map_or_else(|| refuse("detour: the grown wall is missing"), Ok)
}

/// Strip the old boss and fuse the new cylinder, with each of the plan's
/// seam directions in turn; the first refusal when every one is refused.
fn strip_and_fuse(
    source: &Topology,
    solid: SolidId,
    plan: &WitnessPlan,
) -> Result<(Topology, SolidId), Disagreement> {
    let mut first = None;
    for seam in &plan.seams {
        match construct_with_seam(source, solid, plan, *seam) {
            Ok(built) => return Ok(built),
            Err(refusal) => {
                first.get_or_insert(refusal);
            }
        }
    }
    Err(first.unwrap_or_else(|| Disagreement("witness: no seam direction".into())))
}

impl WitnessPlan {
    /// The level where the wall's sides stop below its top rim (a boss
    /// taller than the block it stands in), if they do.
    fn side_top(&self) -> Option<f64> {
        let prism = self.reading.prism.as_ref()?;
        let top = self.reading.levels[1];
        (prism.levels[1] < top - level_band(&self.reading)).then_some(prism.levels[1])
    }
}

/// Levels and radii closer than this are one, for the wall of `reading`.
/// The band [`detour_keeps_the_reading`] reads its regions with: the
/// rounding of carrying the part's points into the wall's frame (a few
/// roundings of the largest coordinate), and the kernel's linear tolerance.
/// Unlike [`level_band`] it does not grow with the part's distance from the
/// origin beyond its rounding, so a feature thinner than `level_band` far
/// out is still read.
fn rounding_band(reading: &Reading) -> f64 {
    let scale = reading
        .origin
        .0
        .iter()
        .fold(reading.radius.max(reading.levels[1].abs()), |a, b| {
            a.max(b.abs())
        });
    scale.mul_add(64.0 * f64::EPSILON, Tolerance::new().linear)
}

fn level_band(reading: &Reading) -> f64 {
    let scale = reading
        .origin
        .0
        .iter()
        .fold(reading.radius.max(reading.levels[1].abs()), |a, b| {
            a.max(b.abs())
        });
    scale.mul_add(1e-12, Tolerance::new().linear)
}

/// Split the wall `face` of `solid` at `level`, where its sides stop, into
/// the full turn above and the partial wall below, in place: the layout the
/// fuse of a block and a taller boss has before it is unified.
///
/// Unifying merges those faces into one whose boundary runs up the wall's
/// sides, along the arcs at `level` where the wall meets the block's top,
/// round the top rim by a seam slit, and back down (where the seam runs
/// through the partial wall, by its pieces below the level too). Every
/// boundary edge must be a line or an arc across the axis lying wholly at
/// or above `level` (upper) or wholly at or below it with a point below
/// (lower), and the boundary alternates between runs of the two kinds, each
/// upper run starting and ending on the circle at `level`. The split adds,
/// after each upper run, the arc of that circle to the next upper run's
/// start (the gap the lower run between them leaves), turning the way the
/// arcs at `level` do, and requires the arcs and the gaps to make exactly
/// one turn. The upper runs and gaps bound the face above; each lower run
/// closed by its gap reversed bounds a face below. Anything else is
/// declined, and so is a split whose solid does not validate strictly.
fn split_wall_at(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    reading: &Reading,
    level: f64,
) -> Result<(), Disagreement> {
    use remus_topology::edge::Edge;
    use remus_topology::face::Face;
    use remus_topology::wire::{OrientedEdge, Wire};

    let band = level_band(reading);
    let axis = reading.axis;
    let at = |point: Point3| (point - reading.origin).dot(axis);
    let data = topo.face(face)?.clone();
    if !data.inner_wires().is_empty() {
        return refuse("split wall: the wall has holes");
    }
    let FaceSurface::Cylinder(cylinder) = data.surface() else {
        return refuse("split wall: the wall is not a cylinder");
    };
    let edges = topo.wire(data.outer_wire())?.edges().to_vec();
    // Per edge: whether it lies at or above the level, and its turn about
    // the axis when it is an arc of the circle at the level.
    let mut upper = Vec::with_capacity(edges.len());
    let mut turns = Vec::with_capacity(edges.len());
    for oriented in &edges {
        let edge = topo.edge(oriented.edge())?;
        let (start, end) = (
            topo.vertex(edge.start())?.point(),
            topo.vertex(edge.end())?.point(),
        );
        let (lo, hi, turn) = match edge.curve() {
            EdgeCurve::Line => (at(start).min(at(end)), at(start).max(at(end)), None),
            EdgeCurve::Circle(circle) => {
                let along = unit(circle.normal())?.dot(axis);
                if (along.abs() - 1.0).abs() > Tolerance::new().angular {
                    return refuse("split wall: an arc is not across the axis");
                }
                let centre = at(circle.center());
                // The stored trim; one reconstructed from the ends only
                // when none is stored, and an invalid one refused.
                let (t0, t1) = match edge.strict_domain() {
                    Ok(domain) => domain,
                    Err(remus_topology::edge::EdgeDomainError::Missing { .. }) => {
                        edge.curve().reconstruct_domain_from_endpoints(start, end)
                    }
                    Err(_) => return refuse("split wall: an arc's trim is invalid"),
                };
                let sense = if oriented.is_forward() { 1.0 } else { -1.0 };
                let turn =
                    ((centre - level).abs() <= band).then(|| (t1 - t0) * along.signum() * sense);
                (centre, centre, turn)
            }
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::PerpendicularCylinderSection(_) => {
                return refuse("split wall: an edge is neither a line nor an arc");
            }
        };
        let is_upper = lo >= level - band;
        if !is_upper && hi > level + band {
            return refuse("split wall: an edge crosses the level");
        }
        upper.push(is_upper);
        turns.push(turn);
    }
    let n = edges.len();
    // The boundary as alternating runs, each starting where an upper run
    // starts: `runs[2 k]` upper, `runs[2 k + 1]` lower.
    let Some(first) = (0..n).find(|&index| upper[index] && !upper[(index + n - 1) % n]) else {
        return refuse("split wall: the boundary does not cross the level");
    };
    let mut runs: Vec<Vec<usize>> = Vec::new();
    for k in 0..n {
        let index = (first + k) % n;
        match runs.last_mut() {
            Some(run) if upper[run[0]] == upper[index] => run.push(index),
            _ => runs.push(vec![index]),
        }
    }
    let vertex_of = |index: usize, end: bool| -> Result<_, Disagreement> {
        let edge = topo.edge(edges[index].edge())?;
        Ok(if end {
            edges[index].oriented_end(edge)
        } else {
            edges[index].oriented_start(edge)
        })
    };
    let radius = cylinder.radius();
    let angle_of = |vertex| -> Result<f64, Disagreement> {
        let point = topo.vertex(vertex)?.point();
        let offset = point - reading.origin;
        let across = (offset - axis * offset.dot(axis)).length();
        if (at(point) - level).abs() > band || (across - radius).abs() > band {
            return refuse("split wall: a run does not end on the circle at the level");
        }
        Ok(offset.dot(reading.v).atan2(offset.dot(reading.u)))
    };
    let turn: f64 = (0..n).filter_map(|index| turns[index]).sum();
    let tau = std::f64::consts::TAU;
    if turn.abs() <= band / radius {
        return refuse("split wall: no arc lies on the circle at the level");
    }
    let sense = turn.signum();
    // The gap after each upper run, from its end to the next upper run's
    // start, turning the same way about the axis as the arcs at the level.
    let uppers = runs.len() / 2;
    let mut gaps = Vec::with_capacity(uppers);
    let mut covered = turn.abs();
    for k in 0..uppers {
        let run = &runs[2 * k];
        let next = &runs[(2 * k + 2) % runs.len()];
        let (from, to) = (
            vertex_of(run[run.len() - 1], true)?,
            vertex_of(next[0], false)?,
        );
        if from == to {
            return refuse("split wall: a lower run returns where it left the level");
        }
        let span = (sense * (angle_of(to)? - angle_of(from)?)).rem_euclid(tau);
        covered += span;
        gaps.push((from, to, span));
    }
    if (covered - tau).abs() > 1e-9 {
        return refuse("split wall: the arcs and gaps at the level are not one turn");
    }
    let mut gap_edges = Vec::with_capacity(uppers);
    for &(from, to, span) in &gaps {
        let circle = remus_math::curves::Circle3D::new_with_ref(
            reading.origin + axis * level,
            axis * sense,
            radius,
            cylinder.x_axis(),
        )
        .map_err(crate::OperationsError::Math)?;
        let curve = EdgeCurve::Circle(circle);
        let (t0, t1) = curve.reconstruct_domain_from_endpoints(
            topo.vertex(from)?.point(),
            topo.vertex(to)?.point(),
        );
        if ((t1 - t0) - span).abs() > 1e-9 {
            return refuse("split wall: a gap's arc does not span its gap");
        }
        let mut gap = Edge::new(from, to, curve);
        gap.set_trim(Some((t0, t1)));
        gap_edges.push(topo.add_edge(gap));
    }

    let mut make = |wire: Vec<OrientedEdge>| -> Result<FaceId, Disagreement> {
        let wire = topo.add_wire(Wire::new(wire, true)?);
        let mut piece = Face::new(wire, Vec::new(), data.surface().clone());
        if data.is_reversed() {
            piece.set_reversed(true);
        }
        Ok(topo.add_face(piece))
    };
    // Above: every upper run, each followed by its gap. Below: each lower
    // run, closed by its gap back.
    let mut above = Vec::with_capacity(n + uppers);
    let mut pieces = Vec::with_capacity(uppers + 1);
    for k in 0..uppers {
        above.extend(runs[2 * k].iter().map(|&index| edges[index]));
        above.push(OrientedEdge::new(gap_edges[k], true));
        let mut below: Vec<OrientedEdge> =
            runs[2 * k + 1].iter().map(|&index| edges[index]).collect();
        below.push(OrientedEdge::new(gap_edges[k], false));
        pieces.push(make(below)?);
    }
    pieces.push(make(above)?);
    let shell = topo.solid(solid)?.outer_shell();
    let faces = topo.shell(shell)?.faces().to_vec();
    if !faces.contains(&face) {
        return refuse("split wall: the wall is not on the outer shell");
    }
    let faces: Vec<FaceId> = faces
        .into_iter()
        .flat_map(|other| {
            if other == face {
                pieces.clone()
            } else {
                vec![other]
            }
        })
        .collect();
    let shell = topo.add_shell(remus_topology::shell::Shell::new(faces)?);
    topo.solid_mut(solid)?.set_outer_shell(shell);
    if crate::validate::validate_solid(topo, solid)?.error_count() > 0 {
        return refuse("split wall: the split solid does not validate");
    }
    Ok(())
}

/// [`construct_witness`] with one seam direction.
fn construct_with_seam(
    source: &Topology,
    solid: SolidId,
    plan: &WitnessPlan,
    seam: Vec3,
) -> Result<(Topology, SolidId), Disagreement> {
    let WitnessPlan {
        reading,
        base,
        height,
        hidden,
        ..
    } = plan;
    let (axis, over) = (reading.axis, reading.over);
    let mut scratch = Topology::new();
    let copied =
        crate::copy::copy_solid_between_with_entity_map(source, &mut scratch, solid)?.solid;
    let hidden = match hidden {
        Some((floor, rise)) => {
            let profile = remus_topology::builder::make_planar_face(
                &mut scratch,
                floor,
                Tolerance::new().linear,
            )?;
            Some(crate::extrude::extrude(&mut scratch, profile, axis, *rise)?)
        }
        None => None,
    };
    let mut boss = place_cylinder(
        &mut scratch,
        *base - axis * over,
        axis,
        seam,
        reading.reach,
        over.mul_add(2.0, *height),
    )?;
    if let Some(hidden) = hidden {
        boss = boolean(&mut scratch, BooleanOp::Cut, boss, hidden).map_err(step("cutter"))?;
    }
    let stripped = boolean(&mut scratch, BooleanOp::Cut, copied, boss).map_err(step("strip"))?;
    let wall = place_cylinder(&mut scratch, *base, axis, seam, reading.new_radius, *height)?;
    let result = boolean(&mut scratch, BooleanOp::Fuse, stripped, wall).map_err(step("fuse"))?;
    crate::heal::unify_faces_checked(&mut scratch, result).map_err(step("unify"))?;
    Ok((scratch, result))
}

/// The wall's frame across its axis: `u` along the cylinder's reference
/// direction, `v = axis × u`.
fn frame(
    cylinder: &CylindricalSurface,
) -> Result<(remus_math::vec::Vec3, remus_math::vec::Vec3), Disagreement> {
    let axis = unit(cylinder.axis())?;
    let u = unit(cylinder.x_axis() - axis * cylinder.x_axis().dot(axis))?;
    Ok((u, axis.cross(u)))
}

/// The prism behind the wall's side planes, over the sides' heights, that
/// stripping the boss must not cut, read without building it: the intersection of the side planes' inner
/// half-spaces with a square about the axis twice the cut's reach, across
/// the axis. With it, the direction for the seams of the witness's
/// cylinders: the one of sixteen about the axis whose seams, at both of
/// `radii`, stand farthest outside the prism (a cylinder whose seam the
/// prism cuts away comes out of the engine with a non-manifold shell).
/// `None` when the wall has no sides. With them, the prism as the reading
/// states it.
#[allow(clippy::too_many_arguments)]
fn hidden_prism(
    source: &Topology,
    solid: SolidId,
    face: FaceId,
    cylinder: &CylindricalSurface,
    [bottom, top]: [Point3; 2],
    over: f64,
    radii: [f64; 2],
) -> Result<Option<HiddenPrism>, Disagreement> {
    let reach = radii[1];
    let tolerance = Tolerance::new();
    let axis = unit(cylinder.axis())?;
    let (u, v) = frame(cylinder)?;
    let origin = cylinder.origin();
    let level = |point: Point3| (point - origin).dot(axis);
    let (w_lo, w_hi) = (level(bottom), level(top));
    let height = w_hi - w_lo;
    let edge_faces = remus_topology::explorer::edge_to_face_map(source, solid)?;

    // Each side support's inner half-plane across the axis, and its heights.
    let mut supports: std::collections::BTreeMap<usize, ([f64; 3], [f64; 2])> =
        std::collections::BTreeMap::new();
    let data = source.face(face)?;
    for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
        for oriented in source.wire(wire)?.edges() {
            let edge = source.edge(oriented.edge())?;
            if !matches!(edge.curve(), EdgeCurve::Line) {
                continue;
            }
            let Some(neighbors) = edge_faces.get(&oriented.edge().index()) else {
                return refuse("a wall side has no adjacency");
            };
            let Some(&side) = neighbors.iter().find(|&&other| other != face) else {
                // The wall's own seam.
                continue;
            };
            let side_face = source.face(side)?;
            let (FaceSurface::Plane { .. }, Some(normal)) =
                (side_face.surface(), side_face.effective_plane_normal())
            else {
                return refuse("a wall side is not planar");
            };
            let normal = unit(normal)?;
            if normal.dot(axis).abs() > tolerance.angular {
                return refuse("a wall side plane is not parallel to the axis");
            }
            let start = source.vertex(edge.start())?.point();
            let end = source.vertex(edge.end())?.point();
            let offset = normal.dot(start - origin);
            let (lo, hi) = (level(start).min(level(end)), level(start).max(level(end)));
            let entry = supports
                .entry(side.index())
                .or_insert_with(|| ([normal.dot(u), normal.dot(v), offset], [lo, hi]));
            entry.1 = [entry.1[0].min(lo), entry.1[1].max(hi)];
        }
    }
    let Some(&(_, [s_lo, s_hi])) = supports.values().next() else {
        return Ok(None);
    };
    let span_tolerance = tolerance.linear * height.max(1.0);
    if supports.values().any(|(_, [lo, hi])| {
        (lo - s_lo).abs() > span_tolerance || (hi - s_hi).abs() > span_tolerance
    }) {
        return refuse("the wall's sides span different heights");
    }

    // The square about the axis clipped by every inner half-plane.
    let half = 2.0 * reach;
    let mut polygon = vec![[-half, -half], [half, -half], [half, half], [-half, half]];
    for &([nu, nv, offset], _) in supports.values() {
        polygon = clip(&polygon, [nu, nv], offset);
        if polygon.len() < 3 {
            return Ok(None);
        }
    }
    let area = polygon.iter().enumerate().fold(0.0, |sum, (index, a)| {
        let b = polygon[(index + 1) % polygon.len()];
        a[0].mul_add(b[1], sum) - a[1] * b[0]
    });
    if 0.5 * area <= tolerance.linear * reach {
        return Ok(None);
    }
    // A point is outside the prism by how far it stands past the half-plane
    // it is farthest past.
    let clearance = |[x, y]: [f64; 2]| {
        supports
            .values()
            .map(|&([nu, nv, offset], _)| nu.mul_add(x, nv * y) - offset)
            .fold(f64::NEG_INFINITY, f64::max)
    };
    let mut candidates: Vec<(f64, Vec3)> = (0..SEAM_CANDIDATES)
        .map(|step| {
            #[allow(clippy::cast_precision_loss)]
            let angle = std::f64::consts::TAU * step as f64 / SEAM_CANDIDATES as f64;
            let (sin, cos) = angle.sin_cos();
            let clear = radii
                .iter()
                .map(|&radius| clearance([radius * cos, radius * sin]))
                .fold(f64::INFINITY, f64::min);
            (clear, u * cos + v * sin)
        })
        .filter(|(clear, _)| !clear.is_nan())
        .collect();
    // Clearest first; among equals, the earlier direction (a stable sort),
    // so the first is the direction a single pick takes.
    candidates.compact_sort_by(|a, b| b.0.total_cmp(&a.0));
    let seams: Vec<Vec3> = candidates
        .iter()
        .take_while(|&&(clear, _)| clear > reach * 1e-3)
        .take(1 + SEAM_RETRIES)
        .map(|&(_, seam)| seam)
        .collect();
    if seams.is_empty() {
        return refuse("no seam direction clears the wall's sides");
    }

    // Past a rim the sides reach, the prism runs out with the cut; at a
    // side end below it (a boss taller than its block), it stops there.
    let lo = if s_lo <= w_lo + span_tolerance {
        w_lo - 2.0 * over
    } else {
        s_lo
    };
    let hi = if s_hi >= w_hi - span_tolerance {
        w_hi + 2.0 * over
    } else {
        s_hi
    };
    if hi - lo <= tolerance.linear {
        return refuse("the wall's sides have no height");
    }
    let floor = origin + axis * lo;
    Ok(Some(HiddenPrism {
        floor: polygon
            .iter()
            .map(|&[x, y]| floor + u * x + v * y)
            .collect(),
        height: hi - lo,
        seams,
        prism: Prism {
            planes: supports.values().map(|&(plane, _)| plane).collect(),
            levels: [lo, hi],
        },
    }))
}

/// The prism behind a partial wall's side planes, as [`hidden_prism`] reads
/// it: the floor polygon to extrude along the axis by `height`, the seam
/// directions for the witness's cylinders (preferred first), and the prism
/// as the reading states it.
struct HiddenPrism {
    floor: Vec<Point3>,
    height: f64,
    seams: Vec<Vec3>,
    prism: Prism,
}

/// Clip a convex polygon to `normal · p ≤ offset` (Sutherland–Hodgman).
pub(super) fn clip(polygon: &[[f64; 2]], normal: [f64; 2], offset: f64) -> Vec<[f64; 2]> {
    let side = |p: [f64; 2]| normal[0].mul_add(p[0], normal[1] * p[1]) - offset;
    let mut clipped = Vec::with_capacity(polygon.len() + 1);
    for (index, &a) in polygon.iter().enumerate() {
        let b = polygon[(index + 1) % polygon.len()];
        let (sa, sb) = (side(a), side(b));
        if sa <= 0.0 {
            clipped.push(a);
        }
        if (sa < 0.0 && sb > 0.0) || (sa > 0.0 && sb < 0.0) {
            let t = sa / (sa - sb);
            clipped.push([t.mul_add(b[0] - a[0], a[0]), t.mul_add(b[1] - a[1], a[1])]);
        }
    }
    clipped
}

#[cfg(test)]
mod tests {
    use super::{Prism, Reading, added_planes, clip};
    use remus_math::vec::{Point3, Vec3};

    /// One prism read in two frames about the same axis (the detour's grown
    /// wall has its own seam and origin) adds no planes; an added side plane
    /// is returned in the first frame; a moved plane, other levels or no
    /// prism do not narrow it.
    #[test]
    fn added_planes_compares_in_model_space() {
        let reading = |origin: Point3, u: Vec3, v: Vec3, prism: Option<Prism>| Reading {
            origin,
            axis: Vec3::new(0.0, 0.0, 1.0),
            u,
            v,
            radius: 10.0,
            new_radius: 8.0,
            levels: [0.0, 40.0],
            reach: 10.2,
            over: 2.0,
            prism,
        };
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        // x ≥ 5 and y ≤ 20 about the origin (5, 0, 0), levels 0 to 20.
        let a = reading(
            Point3::new(5.0, 0.0, 0.0),
            x,
            y,
            Some(Prism {
                planes: vec![[-1.0, 0.0, 0.0], [0.0, 1.0, 20.0]],
                levels: [0.0, 20.0],
            }),
        );
        // The same, about (5, 0, 3) with the frame turned a quarter turn
        // (u = y, v = −x) and the planes listed the other way round.
        let turned = |planes: Vec<[f64; 3]>, levels: [f64; 2]| {
            reading(
                Point3::new(5.0, 0.0, 3.0),
                y,
                Vec3::new(-1.0, 0.0, 0.0),
                Some(Prism { planes, levels }),
            )
        };
        let b = turned(vec![[1.0, 0.0, 20.0], [0.0, 1.0, 0.0]], [-3.0, 17.0]);
        assert_eq!(added_planes(&a, &b), Some(Vec::new()));
        assert_eq!(added_planes(&b, &a), Some(Vec::new()));
        // x ≤ 35 added: 30 from a's origin along a's u.
        let extra = turned(
            vec![[1.0, 0.0, 20.0], [0.0, 1.0, 0.0], [0.0, -1.0, 30.0]],
            [-3.0, 17.0],
        );
        assert_eq!(added_planes(&a, &extra), Some(vec![[1.0, 0.0, 30.0]]));
        assert_eq!(added_planes(&extra, &a), None);
        let moved = turned(vec![[1.0, 0.0, 20.5], [0.0, 1.0, 0.0]], [-3.0, 17.0]);
        assert_eq!(added_planes(&a, &moved), None);
        let taller = turned(vec![[1.0, 0.0, 20.0], [0.0, 1.0, 0.0]], [-3.0, 18.0]);
        assert_eq!(added_planes(&a, &taller), None);
        let none = reading(Point3::new(5.0, 0.0, 0.0), x, y, None);
        assert_eq!(added_planes(&a, &none), None);
    }

    /// Far from the model's origin, planes are compared in the wall's own
    /// frame over the strip's reach: `x ≤ 2` and a plane turned 5e-10 off it
    /// with offset 1.5 are 0.5 apart at the axis, though their offsets
    /// measured from the model's origin (1e9 away along `y`) agree.
    #[test]
    fn added_planes_tells_turned_planes_apart_far_out() {
        let far = Point3::new(0.0, 1e9, 0.0);
        let reading = |planes: Vec<[f64; 3]>| Reading {
            origin: far,
            axis: Vec3::new(0.0, 0.0, 1.0),
            u: Vec3::new(1.0, 0.0, 0.0),
            v: Vec3::new(0.0, 1.0, 0.0),
            radius: 10.0,
            new_radius: 8.0,
            levels: [0.0, 40.0],
            reach: 10.2,
            over: 2.0,
            prism: Some(Prism {
                planes,
                levels: [0.0, 20.0],
            }),
        };
        let (sin, cos) = 5e-10_f64.sin_cos();
        let a = reading(vec![[1.0, 0.0, 2.0]]);
        let turned = reading(vec![[cos, sin, 1.5]]);
        assert_eq!(added_planes(&a, &turned), None);
        assert_eq!(added_planes(&a, &a), Some(Vec::new()));
    }

    /// The unit square clipped by `x ≤ 0.25`, `y ≤ x` and a line missing it.
    #[test]
    fn clip_keeps_the_inner_half_plane() {
        let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let left = clip(&square, [1.0, 0.0], 0.25);
        assert_eq!(left, vec![[0.0, 0.0], [0.25, 0.0], [0.25, 1.0], [0.0, 1.0]]);
        let below = clip(&square, [-1.0, 1.0], 0.0);
        assert_eq!(below, vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]]);
        assert!(clip(&square, [1.0, 0.0], -1.0).is_empty());
        assert_eq!(clip(&square, [1.0, 0.0], 2.0), square.to_vec());
    }
}
