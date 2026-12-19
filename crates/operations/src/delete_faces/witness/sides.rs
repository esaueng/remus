//! The witness's material `M ∩ B` from the neighbour groups' carrier sides,
//! and the witness `W = (S ∖ B) ∪ (M ∩ B)`.

use std::collections::BTreeSet;

use remus_math::aabb::Aabb3;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::cells::Cover;
use super::{Mode, Stop, decline};
use crate::boolean::{BooleanOp, boolean, boolean_with_evolution};
use crate::delete_faces::carrier::{Carrier, Curved};
use crate::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};

/// A side's primitive reaches past `B` by this fraction of `B`'s diagonal,
/// an uneven amount so its faces fall on no plane of the part.
const REACH: f64 = 0.6173;

/// One side of a carrier as a solid: `inside` when the material lies inside
/// the primitive, else outside it.
pub(in crate::delete_faces) struct Side {
    pub(in crate::delete_faces) solid: SolidId,
    pub(in crate::delete_faces) inside: bool,
}

fn corners(b: Aabb3) -> [Point3; 8] {
    std::array::from_fn(|i| {
        Point3::new(
            if i & 1 == 0 { b.min.x() } else { b.max.x() },
            if i & 2 == 0 { b.min.y() } else { b.max.y() },
            if i & 4 == 0 { b.min.z() } else { b.max.z() },
        )
    })
}

/// A unit vector square to unit `z`.
fn square_to(z: Vec3) -> Vec3 {
    let axes = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let mut best = axes[0];
    for axis in axes {
        if axis.dot(z).abs() < best.dot(z).abs() {
            best = axis;
        }
    }
    (best - z * z.dot(best))
        .normalize()
        .unwrap_or(Vec3::new(1.0, 0.0, 0.0))
}

/// The rigid map taking the primitive frame (`x`, `z × x`, `z`) at the
/// origin to `origin`.
fn placement(origin: Point3, x: Vec3, z: Vec3) -> Mat4 {
    let y = z.cross(x);
    Mat4([
        [x.x(), y.x(), z.x(), origin.x()],
        [x.y(), y.y(), z.y(), origin.y()],
        [x.z(), y.z(), z.z(), origin.z()],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

fn placed(topo: &mut Topology, solid: SolidId, map: &Mat4) -> Result<SolidId, Stop> {
    crate::transform::transform_solid(topo, solid, map)?;
    Ok(solid)
}

/// The range of `(p − origin) · axis` over `region`'s corners.
fn axial(region: Aabb3, origin: Point3, axis: Vec3) -> (f64, f64) {
    corners(region)
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &p| {
            let h = (p - origin).dot(axis);
            (lo.min(h), hi.max(h))
        })
}

/// Build one carrier's side over `region` (a box holding `B` with room to
/// spare), its primitive's own faces outside `inner` (the hull of `B`)
/// except the carrier.
pub(in crate::delete_faces) fn side(
    topo: &mut Topology,
    carrier: &Carrier,
    region: Aabb3,
    inner: Aabb3,
) -> Result<Side, Stop> {
    let span = (region.max - region.min).length();
    match carrier {
        Carrier::Plane(plane) => {
            let n = plane.normal;
            let u = square_to(n);
            let v = n.cross(u);
            let (ulo, uhi) = axial(region, plane.anchor, u);
            let (vlo, vhi) = axial(region, plane.anchor, v);
            let (wlo, _) = axial(region, plane.anchor, n);
            let depth = (-wlo).max(0.0) + 0.1 * span;
            let solid = make_box(topo, uhi - ulo, vhi - vlo, depth)?;
            let origin = plane.anchor + u * ulo + v * vlo - n * depth;
            let solid = placed(topo, solid, &placement(origin, u, n))?;
            Ok(Side {
                solid,
                inside: true,
            })
        }
        Carrier::Curved { surface, reversed } => {
            let solid = match surface {
                Curved::Cylinder(c) => {
                    let axis = c.axis();
                    let (lo, hi) = axial(region, c.origin(), axis);
                    let solid = make_cylinder(topo, c.radius(), hi - lo)?;
                    placed(
                        topo,
                        solid,
                        &placement(c.origin() + axis * lo, square_to(axis), axis),
                    )?
                }
                Curved::Sphere(s) => {
                    let solid = make_sphere(topo, s.radius(), 8)?;
                    let z = Vec3::new(0.0, 0.0, 1.0);
                    placed(topo, solid, &placement(s.center(), square_to(z), z))?
                }
                Curved::Torus(t) => {
                    if t.minor_radius() >= t.major_radius() {
                        return decline("a neighbour torus passes through its own axis");
                    }
                    let solid = make_torus(topo, t.major_radius(), t.minor_radius(), 8)?;
                    let z = t.z_axis();
                    placed(topo, solid, &placement(t.center(), square_to(z), z))?
                }
                Curved::Cone(c) => {
                    let axis = c.axis();
                    let (inner_lo, _) = axial(inner, c.apex(), axis);
                    let (lo, hi) = axial(region, c.apex(), axis);
                    let tan = c.half_angle().tan();
                    if !(inner_lo > 1e-6 * span && tan.is_finite() && tan > 0.0) {
                        return decline("a cell reaches a neighbour cone's apex");
                    }
                    let lo = lo.max(0.5 * inner_lo);
                    let solid = make_cone(topo, lo / tan, hi / tan, hi - lo)?;
                    placed(
                        topo,
                        solid,
                        &placement(c.apex() + axis * lo, square_to(axis), axis),
                    )?
                }
            };
            Ok(Side {
                solid,
                inside: !*reversed,
            })
        }
    }
}

fn boxed(topo: &mut Topology, b: Aabb3) -> Result<SolidId, Stop> {
    let d = b.max - b.min;
    let solid = make_box(topo, d.x(), d.y(), d.z())?;
    placed(
        topo,
        solid,
        &Mat4::translation(b.min.x(), b.min.y(), b.min.z()),
    )
}

fn op(
    topo: &mut Topology,
    which: BooleanOp,
    a: SolidId,
    b: SolidId,
    what: &str,
) -> Result<SolidId, Stop> {
    boolean(topo, which, a, b)
        .map_err(|error| Stop::Decline(format!("the witness's {what} refused: {error}")))
}

/// `B` as one solid.
pub(in crate::delete_faces) fn region(topo: &mut Topology, cover: &Cover) -> Result<SolidId, Stop> {
    let mut cells = cover.cells.iter();
    let Some(&first) = cells.next() else {
        return decline("the deleted faces have no cell");
    };
    let mut b = boxed(topo, first)?;
    for &cell in cells {
        let next = boxed(topo, cell)?;
        b = op(topo, BooleanOp::Fuse, b, next, "union of cells")?;
    }
    Ok(b)
}

/// `M ∩ B`; see the module docs (step 3).
pub(in crate::delete_faces) fn material(
    topo: &mut Topology,
    b: SolidId,
    hull: Aabb3,
    classes: &[Carrier],
    mode: Mode,
) -> Result<SolidId, Stop> {
    let span = (hull.max - hull.min).length();
    let region = hull.expanded(REACH * span);
    let mut sides = Vec::with_capacity(classes.len());
    for carrier in classes {
        sides.push(side(topo, carrier, region, hull)?);
    }
    match mode {
        Mode::Intersection => {
            let mut x = b;
            for s in &sides {
                let which = if s.inside {
                    BooleanOp::Intersect
                } else {
                    BooleanOp::Cut
                };
                x = op(topo, which, x, s.solid, "material")?;
            }
            Ok(x)
        }
        Mode::Union => {
            // B ∩ (∪ sides) = B ∖ (E ∖ ∪ sides), E a box past every cell.
            let mut q = boxed(topo, hull.expanded(0.5 * REACH * span))?;
            for s in &sides {
                let which = if s.inside {
                    BooleanOp::Cut
                } else {
                    BooleanOp::Intersect
                };
                q = op(topo, which, q, s.solid, "void outside the sides")?;
            }
            op(topo, BooleanOp::Cut, b, q, "material")
        }
    }
}

/// The witness and the pieces it was built from.
pub(in crate::delete_faces) struct Built {
    /// `W`, or why the fuse that builds it is not trusted (it refused, or
    /// its volume is not the sum of its parts'): the caller then compares
    /// the result piece by piece.
    pub(in crate::delete_faces) witness: Result<SolidId, String>,
    /// `B`.
    pub(in crate::delete_faces) region: SolidId,
    /// `M ∩ B`.
    pub(in crate::delete_faces) material: SolidId,
    /// `S ∖ B`.
    pub(in crate::delete_faces) rest: SolidId,
}

/// Volumes read for the witness's own checks agree within this fraction of
/// the source's volume.
pub(in crate::delete_faces) const VOLUME_AUDIT: f64 = 1e-7;

pub(in crate::delete_faces) fn volume(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
) -> Result<f64, Stop> {
    crate::measure::solid_volume(topo, solid, deflection)
        .map_err(|error| Stop::Decline(format!("the witness's volume could not be read: {error}")))
}

/// Build `W` in `topo` (the scratch arena, in the part's frame); see the
/// module docs (step 4). Each step's volume is held to the sum it must
/// be, so a boolean that loses or gains material declines.
#[allow(clippy::too_many_arguments)]
pub(in crate::delete_faces) fn build(
    topo: &mut Topology,
    source: SolidId,
    selected: &BTreeSet<FaceId>,
    classes: &[Carrier],
    mode: Mode,
    cover: &Cover,
    deflection: f64,
    eps: f64,
) -> Result<Built, Stop> {
    let Some(hull) = cover.cells.iter().copied().reduce(Aabb3::union) else {
        return decline("the deleted faces have no cell");
    };
    let b = region(topo, cover)?;
    let x = material(topo, b, hull, classes, mode)?;
    let (rest, evolution) =
        boolean_with_evolution(topo, BooleanOp::Cut, source, b).map_err(|error| {
            Stop::Decline(format!("the witness's cut of the cells refused: {error}"))
        })?;
    for face in selected {
        let index = face.index();
        if [&evolution.modified, &evolution.generated]
            .into_iter()
            .any(|map| map.get(&index).is_some_and(|images| !images.is_empty()))
        {
            return decline(format!(
                "the cells leave a piece of deleted face {}",
                face.index()
            ));
        }
        if evolution
            .unresolved
            .values()
            .any(|candidates| candidates.contains(&face.index()))
        {
            return decline(format!(
                "the cut of the cells may leave a piece of deleted face {}",
                face.index()
            ));
        }
    }
    let witness = fuse(topo, source, rest, x, deflection, cover, eps);
    Ok(Built {
        witness,
        region: b,
        material: x,
        rest,
    })
}

/// `W = (S ∖ B) ∪ (M ∩ B)`, unified, its volume held to the sum of its
/// parts' at every step and no face of it left on a cell wall; `Err` names
/// the step that failed.
fn fuse(
    topo: &mut Topology,
    source: SolidId,
    rest: SolidId,
    x: SolidId,
    deflection: f64,
    cover: &Cover,
    eps: f64,
) -> Result<SolidId, String> {
    let reason = |stop: Stop| match stop {
        Stop::Decline(reason) | Stop::Differ(reason) => reason,
    };
    let witness = op(topo, BooleanOp::Fuse, rest, x, "fuse").map_err(reason)?;
    let scale = volume(topo, source, deflection).map_err(reason)?.abs();
    let fused = volume(topo, witness, deflection).map_err(reason)?;
    let parts = volume(topo, rest, deflection).map_err(reason)?
        + volume(topo, x, deflection).map_err(reason)?;
    if (fused - parts).abs() > VOLUME_AUDIT * scale {
        return Err(format!(
            "the witness's fuse reads {fused}, not the {parts} of its parts"
        ));
    }
    crate::heal::unify_faces(topo, witness)
        .map_err(|error| format!("the witness's faces did not unify: {error}"))?;
    let unified = volume(topo, witness, deflection).map_err(reason)?;
    if (unified - fused).abs() > VOLUME_AUDIT * scale {
        return Err(format!(
            "the witness's faces unified from {fused} to {unified}"
        ));
    }
    walls_dissolve(topo, witness, cover, eps).map_err(reason)?;
    Ok(witness)
}

/// No face of `W` lies on a cell wall.
fn walls_dissolve(topo: &Topology, witness: SolidId, cover: &Cover, eps: f64) -> Result<(), Stop> {
    for face in remus_topology::explorer::solid_faces(topo, witness)? {
        if wall_of(topo, face, cover, eps)?.is_some() {
            return decline(format!(
                "a cell wall stays in the witness (face {}): the cells do not hold the \
                 closure, or the kept carriers' sides are not the part's material there",
                face.index()
            ));
        }
    }
    Ok(())
}

/// The cell wall a planar face lies on, as its axis and its level, or
/// `None`.
fn wall_of(
    topo: &Topology,
    face: FaceId,
    cover: &Cover,
    eps: f64,
) -> Result<Option<(usize, f64)>, Stop> {
    let axes = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let data = topo.face(face)?;
    let FaceSurface::Plane { normal, .. } = data.surface() else {
        return Ok(None);
    };
    let Ok(normal) = normal.normalize() else {
        return Ok(None);
    };
    let wire = topo.wire(data.outer_wire())?;
    let Some(first) = wire.edges().first() else {
        return Ok(None);
    };
    let point = topo.vertex(topo.edge(first.edge())?.start())?.point();
    for (axis, &unit) in axes.iter().enumerate() {
        if 1.0 - normal.dot(unit).abs() > 1e-9 {
            continue;
        }
        let at = [point.x(), point.y(), point.z()][axis];
        for cell in &cover.cells {
            for wall in [
                [cell.min.x(), cell.min.y(), cell.min.z()][axis],
                [cell.max.x(), cell.max.y(), cell.max.z()][axis],
            ] {
                if (wall - at).abs() <= 16.0 * eps {
                    return Ok(Some((axis, wall)));
                }
            }
        }
    }
    Ok(None)
}

/// Points read along each wall edge, its ends included.
const WALL_SAMPLES: usize = 9;

/// What a piece of the cells' region holds on their walls: per wall (axis
/// and level), the area of its faces there and their edges.
type WallTrace = Vec<((usize, f64), f64, Vec<EdgeId>)>;

fn wall_trace(
    topo: &Topology,
    solid: SolidId,
    cover: &Cover,
    deflection: f64,
    eps: f64,
) -> Result<WallTrace, Stop> {
    let mut trace: WallTrace = Vec::new();
    for face in remus_topology::explorer::solid_faces(topo, solid)? {
        let Some(wall) = wall_of(topo, face, cover, eps)? else {
            continue;
        };
        let area = crate::measure::face_area(topo, face, deflection)?;
        let mut points = Vec::new();
        for wire in std::iter::once(topo.face(face)?.outer_wire())
            .chain(topo.face(face)?.inner_wires().iter().copied())
        {
            for oriented in topo.wire(wire)?.edges() {
                points.push(oriented.edge());
            }
        }
        if let Some(entry) = trace.iter_mut().find(|entry| entry.0 == wall) {
            entry.1 += area;
            entry.2.extend(points);
        } else {
            trace.push((wall, area, points));
        }
    }
    Ok(trace)
}

/// `M ∩ B` and `S ∩ B` hold the same on every cell wall: the same walls,
/// the same area on each, and every vertex of either on a wall within the
/// band of one of the other's. Otherwise the cells do not hold what the
/// closure changes, or the carriers' sides are not the part's material at a
/// wall, and the witness declines: comparing inside the cells alone could
/// then charge its own misreading to the closure.
pub(in crate::delete_faces) fn walls_agree(
    topo: &Topology,
    material: SolidId,
    inside: SolidId,
    cover: &Cover,
    deflection: f64,
    eps: f64,
) -> Result<(), Stop> {
    let ours = wall_trace(topo, material, cover, deflection, eps)?;
    let theirs = wall_trace(topo, inside, cover, deflection, eps)?;
    let size = cover
        .cells
        .iter()
        .copied()
        .reduce(Aabb3::union)
        .map_or(0.0, |hull| (hull.max - hull.min).length());
    let band = 16.0 * eps;
    // Every edge of one on a wall lies, at its ends and between, within the
    // band of the other's edges on that wall (lines and circles by exact
    // distance; any other edge declines).
    let near = |point: Point3, edges: &[EdgeId]| -> Result<bool, Stop> {
        for &edge in edges {
            let (distance, _) = remus_check::distance::point_to_edge(topo, point, edge)
                .map_err(|error| Stop::Decline(format!("a wall edge cannot be read: {error}")))?;
            if distance <= band {
                return Ok(true);
            }
        }
        Ok(false)
    };
    let covered = |from: &WallTrace, to: &WallTrace| -> Result<bool, Stop> {
        for (wall, area, edges) in from {
            let Some(entry) = to.iter().find(|entry| entry.0 == *wall) else {
                return Ok(false);
            };
            if (entry.1 - area).abs() > 1e-7 * size * size {
                return Ok(false);
            }
            for &edge in edges {
                for point in super::edge_samples(topo, edge, WALL_SAMPLES)? {
                    if !near(point, &entry.2)? {
                        return Ok(false);
                    }
                }
            }
        }
        Ok(true)
    };
    if covered(&ours, &theirs)? && covered(&theirs, &ours)? {
        Ok(())
    } else {
        decline(
            "the carriers' sides are not the part's material on a cell wall, or the cells do \
             not hold the closure",
        )
    }
}
