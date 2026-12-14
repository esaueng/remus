//! Cuts that would leave two wedges of material meeting at one point.
//!
//! Two cylinder walls with non-parallel axes touch with one inside the
//! other exactly when the axes' common perpendicular meets both walls at the
//! same point `P`, on the same side of both axes: `|d| = |r₁ − r₂|` for the
//! axes' separation `d` (#2375: a radius-7 drill at `y = 3` through a radius-10
//! bar touches the bar's wall at `(0, 10, 0)`). Both walls curve the same way
//! there, about different directions, so the height between them is an
//! indefinite quadratic form: the section crosses itself at `P` in an X.
//!
//! The material between the walls lies in two opposite sectors of that X.
//! An intersect or a fuse keeps the region below or above both walls, which
//! is a manifold solid with a vertex at `P`; a cut keeps the region between
//! them wherever the two solids' outward normals at `P` agree (the drill's
//! material removed from the bar's), which is two wedges meeting only at
//! `P`. No sampled section through the crossing carries that through: the
//! fit rounds the X into two loops passing either side of `P`, and the
//! result kept a sliver of tool material along the rounded gap (caught by
//! a consumer's acceptance check before #2341's denser sections, a mesh
//! with non-manifold edges after). Like the pinched planar face in phase FF
//! (`PlaneFaceContacts::pinch`), such a cut is refused by name until a
//! pinched result is carried through meshing and measurement.

use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use crate::bop::BooleanOp;
use crate::builder::FaceClass;
use crate::classifier::classify_point_with_tolerance;
use crate::error::AlgoError;

/// Sine of the angle between axes below which a pair is treated as parallel
/// and left alone: parallel walls touch along a line, not at a point.
const PARALLEL_SINE: f64 = 1e-9;

/// Probe offset along the normal at the tangency point, as a fraction of the
/// smaller radius: far above the tolerance, far below any feature of the
/// faces that meet there.
const PROBE_FRACTION: f64 = 1e-3;

/// A cylinder wall of one operand: its surface's origin, unit axis and
/// radius, and the sign that turns the surface normal into the solid's
/// outward normal.
struct Wall {
    origin: Point3,
    axis: Vec3,
    radius: f64,
    sense: f64,
}

fn walls(topo: &Topology, faces: &[FaceId]) -> Result<Vec<(FaceId, Wall)>, AlgoError> {
    let mut out = Vec::new();
    for &face_id in faces {
        let face = topo.face(face_id)?;
        if let FaceSurface::Cylinder(cylinder) = face.surface() {
            out.push((
                face_id,
                Wall {
                    origin: cylinder.origin(),
                    axis: cylinder.axis(),
                    radius: cylinder.radius(),
                    sense: if face.is_reversed() { -1.0 } else { 1.0 },
                },
            ));
        }
    }
    Ok(out)
}

/// The point where walls `a` and `b` are tangent with the section crossing
/// itself there, and the two walls' outward normals at it: `None` unless
/// their axes are skew or meet at an angle and one wall lies inside the
/// other, touching it, within `tol`.
fn internal_tangency(a: &Wall, b: &Wall, tol: f64) -> Option<(Point3, Vec3, Vec3)> {
    let cross = a.axis.cross(b.axis);
    let cross_sq = cross.length_squared();
    if cross_sq.sqrt() <= PARALLEL_SINE {
        return None;
    }
    // Equal radii are the crossing ellipses, a separate configuration.
    if (a.radius - b.radius).abs() <= tol {
        return None;
    }
    let delta = b.origin - a.origin;
    let delta = Vec3::new(delta.x(), delta.y(), delta.z());
    // Closest points of the two axes.
    let t_a = delta.cross(b.axis).dot(cross) / cross_sq;
    let t_b = delta.cross(a.axis).dot(cross) / cross_sq;
    let c_a = a.origin + a.axis * t_a;
    let c_b = b.origin + b.axis * t_b;
    let w = cross * (1.0 / cross_sq.sqrt());
    // `c_a = c_b + d·w`. A point `c_a + s·r_a·w` of `a` is the point
    // `c_b + s·r_b·w` of `b` (the same side of both axes) when
    // `d = s·(r_b − r_a)`.
    let d = (c_a - c_b).dot(w);
    let side = if d * (b.radius - a.radius) >= 0.0 {
        1.0
    } else {
        -1.0
    };
    if (d - side * (b.radius - a.radius)).abs() > tol {
        return None;
    }
    let on_a = c_a + w * (side * a.radius);
    let on_b = c_b + w * (side * b.radius);
    let point = on_a + (on_b - on_a) * 0.5;
    Some((point, w * (side * a.sense), w * (side * b.sense)))
}

/// Whether `solid` has material just inside `point` along `normal` and none
/// just outside: the point lies on its boundary there.
fn bounds_at(
    topo: &Topology,
    solid: SolidId,
    point: Point3,
    normal: Vec3,
    step: f64,
    tolerance: Tolerance,
) -> Result<bool, AlgoError> {
    let inside = classify_point_with_tolerance(topo, solid, point - normal * step, tolerance)?;
    let outside = classify_point_with_tolerance(topo, solid, point + normal * step, tolerance)?;
    Ok(inside == FaceClass::Inside && outside == FaceClass::Outside)
}

/// Refuse a cut of `solid_b` from `solid_a` (only `faces_a` of it, when
/// given) that would leave two wedges meeting at a point where a cylinder
/// wall of each touches the other from inside (see the module docs). Other
/// operations, and cuts where the walls do not both bound their solids at
/// that point, pass.
///
/// # Errors
///
/// [`AlgoError::IntersectionFailed`] naming the two faces and the point, or
/// a classification or topology error.
pub fn reject_pinching_cut(
    topo: &Topology,
    op: BooleanOp,
    solid_a: SolidId,
    faces_a: Option<&[FaceId]>,
    solid_b: SolidId,
    tolerance: Tolerance,
) -> Result<(), AlgoError> {
    if op != BooleanOp::Cut {
        return Ok(());
    }
    let all_a;
    let faces_a = if let Some(faces) = faces_a {
        faces
    } else {
        all_a = solid_faces(topo, solid_a)?;
        &all_a
    };
    let walls_a = walls(topo, faces_a)?;
    if walls_a.is_empty() {
        return Ok(());
    }
    let walls_b = walls(topo, &solid_faces(topo, solid_b)?)?;
    for (face_a, a) in &walls_a {
        for (face_b, b) in &walls_b {
            let Some((point, normal_a, normal_b)) = internal_tangency(a, b, tolerance.linear)
            else {
                continue;
            };
            // The cut keeps the region inside `a` and outside `b`: two
            // wedges where the outward normals agree.
            if normal_a.dot(normal_b) <= 0.0 {
                continue;
            }
            let step = PROBE_FRACTION * a.radius.min(b.radius);
            if bounds_at(topo, solid_a, point, normal_a, step, tolerance)?
                && bounds_at(topo, solid_b, point, normal_b, step, tolerance)?
            {
                return Err(AlgoError::IntersectionFailed(format!(
                    "cylinder faces {:?} and {:?} touch at ({:.6}, {:.6}, {:.6}), one inside the \
                     other, and their section crosses itself there; the cut leaves two wedges \
                     meeting at that point",
                    face_a,
                    face_b,
                    point.x(),
                    point.y(),
                    point.z()
                )));
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;

    fn wall(origin: [f64; 3], axis: [f64; 3], radius: f64, sense: f64) -> Wall {
        Wall {
            origin: Point3::new(origin[0], origin[1], origin[2]),
            axis: Vec3::new(axis[0], axis[1], axis[2]),
            radius,
            sense,
        }
    }

    /// The #2375 pair, both orders: the drill touches the bar's wall at
    /// `(0, 10, 0)`, with outward normals `+y` on both.
    #[test]
    fn a_drill_inside_a_bar_touches_it_at_one_point() {
        let bar = wall([-30.0, 0.0, 0.0], [1.0, 0.0, 0.0], 10.0, 1.0);
        let drill = wall([0.0, 3.0, -30.0], [0.0, 0.0, 1.0], 7.0, 1.0);
        for (a, b) in [(&bar, &drill), (&drill, &bar)] {
            let (p, na, nb) = internal_tangency(a, b, 1e-7).expect("tangent");
            assert!((p - Point3::new(0.0, 10.0, 0.0)).length() < 1e-12, "{p:?}");
            assert!((na - Vec3::new(0.0, 1.0, 0.0)).length() < 1e-12, "{na:?}");
            assert!((nb - Vec3::new(0.0, 1.0, 0.0)).length() < 1e-12, "{nb:?}");
        }
    }

    /// Short of tangency, past it, externally tangent, parallel axes and
    /// equal radii are not this configuration.
    #[test]
    fn other_configurations_are_not_internal_tangencies() {
        let bar = wall([-30.0, 0.0, 0.0], [1.0, 0.0, 0.0], 10.0, 1.0);
        for (origin, axis, r) in [
            ([0.0, 3.0, -30.0], [0.0, 0.0, 1.0], 6.999),
            ([0.0, 3.0, -30.0], [0.0, 0.0, 1.0], 7.001),
            ([0.0, 16.0, -30.0], [0.0, 0.0, 1.0], 6.0),
            ([0.0, 3.0, 0.0], [1.0, 0.0, 0.0], 7.0),
            ([0.0, 0.0, -30.0], [0.0, 0.0, 1.0], 10.0),
        ] {
            let other = wall(origin, axis, r, 1.0);
            assert!(
                internal_tangency(&bar, &other, 1e-7).is_none(),
                "{origin:?} r {r}"
            );
        }
    }
}
