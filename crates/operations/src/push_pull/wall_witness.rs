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
//! The order matters to the boolean engine: a cutter or tool whose cap plane
//! meets the old partial wall along its rim leaves the section circle whole
//! across the wall's angular gap and fails shell assembly, so the witness
//! never fuses onto the old wall or cuts across it with a plane.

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
    let radius = cylinder.radius();
    let axis = unit(cylinder.axis())?;
    let (base, height) = axial_extent(source, face, cylinder)?;
    let reach = radius * (1.0 + OUTER_REACH);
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
    use super::clip;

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
