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
//!
//! Both faces must reach `P` within their trims: a wall whose face stops
//! short of the touch (an earlier cut or fuse ended it there) leaves the
//! touch to other faces, and the cut is the ordinary one.

use std::f64::consts::TAU;

use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point2, Point3, Vec3};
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

/// Samples per boundary edge when testing whether the touch point lies
/// within a face's trim.
const TRIM_SAMPLES_PER_EDGE: usize = 64;

/// A cylinder wall of one operand: its surface, and the sign that turns
/// the surface normal into the solid's outward normal.
struct Wall {
    surface: CylindricalSurface,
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
                    surface: cylinder.clone(),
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
    let (axis_a, axis_b) = (a.surface.axis(), b.surface.axis());
    let (r_a, r_b) = (a.surface.radius(), b.surface.radius());
    let cross = axis_a.cross(axis_b);
    let cross_sq = cross.length_squared();
    if cross_sq.sqrt() <= PARALLEL_SINE {
        return None;
    }
    // Equal radii are the crossing ellipses, a separate configuration.
    if (r_a - r_b).abs() <= tol {
        return None;
    }
    let delta = b.surface.origin() - a.surface.origin();
    let delta = Vec3::new(delta.x(), delta.y(), delta.z());
    // Closest points of the two axes.
    let t_a = delta.cross(axis_b).dot(cross) / cross_sq;
    let t_b = delta.cross(axis_a).dot(cross) / cross_sq;
    let c_a = a.surface.origin() + axis_a * t_a;
    let c_b = b.surface.origin() + axis_b * t_b;
    let w = cross * (1.0 / cross_sq.sqrt());
    // `c_a = c_b + d·w`. A point `c_a + s·r_a·w` of `a` is the point
    // `c_b + s·r_b·w` of `b` (the same side of both axes) when
    // `d = s·(r_b − r_a)`.
    let d = (c_a - c_b).dot(w);
    let side = if d * (r_b - r_a) >= 0.0 { 1.0 } else { -1.0 };
    if (d - side * (r_b - r_a)).abs() > tol {
        return None;
    }
    let on_a = c_a + w * (side * r_a);
    let on_b = c_b + w * (side * r_b);
    let point = on_a + (on_b - on_a) * 0.5;
    Some((point, w * (side * a.sense), w * (side * b.sense)))
}

/// Whether `point`, on the cylinder of `face_id`, lies inside the face's
/// trim and at least `margin` from every boundary edge other than a seam.
///
/// Every wire is sampled and lifted continuously into the cylinder's
/// `(u, v)` chart. A wire that closes there is an outline; a wire that winds
/// the period (a rim circle) is a periodic curve. Either way the parity of
/// its crossings with the chart half-line below the point, `u = u_P + k·2π`,
/// `v < v_P` over every `k`, counts the boundaries between the point and the
/// face's far end; odd parity is inside. A point within `margin` of a
/// boundary is not decided and reads as outside: the touch there is on an
/// edge of the face, not this configuration. A seam (an edge used both ways
/// in one wire) is no boundary.
fn inside_trim(
    topo: &Topology,
    face_id: FaceId,
    cylinder: &CylindricalSurface,
    point: Point3,
    margin: f64,
) -> Result<bool, AlgoError> {
    let face = topo.face(face_id)?;
    let (u_p, v_p) = cylinder.project_point(point);
    let mut crossings = 0_usize;
    for &wire_id in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
        let wire = topo.wire(wire_id)?;
        let mut chart: Vec<Point2> = Vec::new();
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge())?;
            let seam = wire
                .edges()
                .iter()
                .any(|other| other.edge() == oe.edge() && other.is_forward() != oe.is_forward());
            let start = topo.vertex(edge.start())?.point();
            let end = topo.vertex(edge.end())?.point();
            let Ok((t0, t1)) = edge.strict_domain() else {
                return Ok(false);
            };
            let mut samples: Vec<Point3> = (0..=TRIM_SAMPLES_PER_EDGE)
                .map(|k| {
                    #[allow(clippy::cast_precision_loss)]
                    let f = k as f64 / TRIM_SAMPLES_PER_EDGE as f64;
                    edge.curve()
                        .evaluate_with_endpoints((t1 - t0).mul_add(f, t0), start, end)
                })
                .collect();
            if !oe.is_forward() {
                samples.reverse();
            }
            if !seam
                && samples
                    .windows(2)
                    .any(|w| segment_distance(point, w[0], w[1]) < margin)
            {
                return Ok(false);
            }
            for p in &samples[..TRIM_SAMPLES_PER_EDGE] {
                let (u, v) = cylinder.project_point(*p);
                chart.push(Point2::new(lift(u, chart.last().map(|q| q.x())), v));
            }
        }
        let Some(&first) = chart.first() else {
            continue;
        };
        // The closing segment, lifted from the last sample: back to the
        // first for an outline, one period on for a wire that winds.
        let last_u = chart.last().map(|q| q.x());
        chart.push(Point2::new(lift(first.x(), last_u), first.y()));
        for w in chart.windows(2) {
            crossings += crossings_below(w[0], w[1], u_p, v_p);
        }
    }
    Ok(crossings % 2 == 1)
}

/// `u` shifted by whole periods to lie within half a period of `previous`.
fn lift(u: f64, previous: Option<f64>) -> f64 {
    previous.map_or(u, |prev| TAU.mul_add(((prev - u) / TAU).round(), u))
}

/// How many images `u = u_p + k·2π` of the chart half-line below `v_p` the
/// segment `a`–`b` crosses, each image counted on the half-open `u` span of
/// the segment so that a polyline passing through an image counts it once.
fn crossings_below(a: Point2, b: Point2, u_p: f64, v_p: f64) -> usize {
    let (lo, hi) = if a.x() <= b.x() {
        (a.x(), b.x())
    } else {
        (b.x(), a.x())
    };
    if hi <= lo {
        return 0;
    }
    let first = TAU.mul_add(((lo - u_p) / TAU).ceil(), u_p);
    std::iter::successors(Some(first), |u| Some(u + TAU))
        .take_while(|&u| u < hi)
        .filter(|&u| {
            let t = (u - a.x()) / (b.x() - a.x());
            u >= lo && t.mul_add(b.y() - a.y(), a.y()) < v_p
        })
        .count()
}

/// Distance from `p` to the segment `a`–`b`.
fn segment_distance(p: Point3, a: Point3, b: Point3) -> f64 {
    let ab = b - a;
    let len_sq = ab.length_squared();
    let foot = if len_sq > 0.0 {
        a + ab * ((p - a).dot(ab) / len_sq).clamp(0.0, 1.0)
    } else {
        a
    };
    (p - foot).length()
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
            let step = PROBE_FRACTION * a.surface.radius().min(b.surface.radius());
            // Both faces must reach the touch within their trims.
            if !inside_trim(topo, *face_a, &a.surface, point, step)?
                || !inside_trim(topo, *face_b, &b.surface, point, step)?
            {
                continue;
            }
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
            surface: CylindricalSurface::new(
                Point3::new(origin[0], origin[1], origin[2]),
                Vec3::new(axis[0], axis[1], axis[2]),
                radius,
            )
            .unwrap(),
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
