//! Native display drawings from trimmed edges and qualified silhouettes.

use remus_topology::explorer::{face_edges, solid_faces};
use remus_topology::face::FaceSurface;

use super::{
    EdgeCurve, Point3, ProjectedEdges, SolidId, Topology, Vec3, View, project_edges,
    project_silhouettes,
};
use crate::OperationsError;

fn unsupported() -> OperationsError {
    OperationsError::Unsupported {
        operation: "project_drawing",
        reason: "drawing requires line/circle planar trims, complete circular cylinder bands or a complete sphere".into(),
    }
}

/// Project the edges and silhouettes of a valid closed solid about the world
/// origin.
///
/// The viewer looks along `direction`, with `x_axis` to the right.
/// Directions may have any finite nonzero magnitude. The horizontal axis is
/// orthogonalized against the view. Both outputs use model units.
///
/// Visibility is sampled. The chord deflection controls curve discretization,
/// not the minimum detectable width of an occluder. This is a display query.
///
/// # Errors
/// Rejects parallel or numerically indistinguishable view axes, nonpositive
/// or nonfinite deflection and excess sampling work. Refuses unqualified carriers and trims instead of returning
/// partial outlines. Propagates topology and classification errors.
pub fn project_drawing(
    topo: &Topology,
    solid: SolidId,
    direction: Vec3,
    x_axis: Vec3,
    deflection: f64,
) -> Result<ProjectedEdges, OperationsError> {
    let origin = Point3::new(0., 0., 0.);
    let invalid = || OperationsError::InvalidInput {
        reason: "expected independent finite view axes and a positive finite drawing deflection"
            .into(),
    };
    if !deflection.is_finite() || deflection <= 0. {
        return Err(invalid());
    }
    let scaled = |v: Vec3| {
        let max = v.x().abs().max(v.y().abs()).max(v.z().abs());
        if max == 0. || !v.0.iter().all(|x| x.is_finite()) {
            return Err(invalid());
        }
        Ok(Vec3::new(v.x() / max, v.y() / max, v.z() / max))
    };
    let direction = scaled(direction)?;
    let x_axis = scaled(x_axis)?;
    // Subtracting the axial projection of two parallel vectors can leave
    // a tiny axial residual. Normalizing it would collapse the image. Bound
    // roundoff in the scaled products before building the horizontal axis.
    let transverse = direction.cross(x_axis);
    if transverse.length() <= 32. * f64::EPSILON * direction.length() * x_axis.length() {
        return Err(invalid());
    }
    let x_axis = scaled(transverse.cross(direction))?;
    View::new(origin, direction, x_axis)?;
    if remus_check::distance::complete_sphere(topo, solid)?.is_none() {
        for face_id in solid_faces(topo, solid)? {
            let face = topo.face(face_id)?;
            match face.surface() {
                FaceSurface::Plane { .. } => {
                    for edge in face_edges(topo, face_id)? {
                        if !matches!(
                            topo.edge(edge)?.curve(),
                            EdgeCurve::Line | EdgeCurve::Circle(_)
                        ) {
                            return Err(unsupported());
                        }
                    }
                }
                FaceSurface::Cylinder(c) => {
                    crate::measure::helpers::axial_band(
                        topo,
                        face,
                        c,
                        remus_math::tolerance::Tolerance::new(),
                        "project_drawing",
                    )?;
                }
                FaceSurface::Sphere(_)
                | FaceSurface::Torus(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Nurbs(_) => return Err(unsupported()),
            }
        }
    }
    let outlines = project_silhouettes(topo, solid, origin, direction, x_axis, true, deflection)?;
    if !outlines.unsupported.is_empty() || !outlines.approximate.is_empty() {
        return Err(unsupported());
    }
    let mut drawing = project_edges(topo, solid, origin, direction, x_axis, true, deflection)?;
    drawing.visible.extend(outlines.visible);
    drawing.hidden.extend(outlines.hidden);
    Ok(drawing)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use remus_math::mat::Mat4;

    use super::{OperationsError, Topology, Vec3, project_drawing};
    use crate::boolean::{BooleanOp, boolean};
    use crate::primitives::{make_box, make_cylinder, make_sphere, make_torus};
    use crate::transform::transform_solid;

    const X: Vec3 = Vec3::new(1., 0., 0.);
    const DOWN: Vec3 = Vec3::new(0., 0., -1.);

    #[test]
    fn sphere_horizon_rescales_extreme_view_axes() {
        let mut t = Topology::new();
        let sphere = make_sphere(&mut t, 2., 32).unwrap();
        for scale in [1., f64::MAX, f64::from_bits(1)] {
            let result = project_drawing(&t, sphere, DOWN * scale, X * scale, 0.01).unwrap();
            assert!(result.hidden.is_empty());
            assert!(!result.visible.is_empty());
            for p in result.visible.iter().flatten() {
                assert!((p.x().hypot(p.y()) - 2.).abs() < 1e-10);
            }
        }
        let diagonal = Vec3::new(1., 1., 1.);
        for (view, right, deflection) in [
            (diagonal, diagonal, 0.01),
            (diagonal, diagonal * -3., 0.01),
            (Vec3::new(0.6, 0.8, 1.), Vec3::new(0.3, 0.4, 0.5), 0.01),
            (DOWN, DOWN, 0.01),
            (DOWN, X, 0.),
            (X * f64::NAN, X, 0.01),
            (DOWN, Vec3::new(0., 0., 0.), 0.01),
        ] {
            assert!(matches!(
                project_drawing(&t, sphere, view, right, deflection),
                Err(OperationsError::InvalidInput { .. })
            ));
        }
    }

    #[test]
    fn plane_and_through_bore_both_have_visible_and_hidden_edges() {
        let mut t = Topology::new();
        let plate = make_box(&mut t, 40., 40., 10.).unwrap();
        let tool = make_cylinder(&mut t, 2., 30.).unwrap();
        transform_solid(&mut t, tool, &Mat4::translation(20., 20., -10.)).unwrap();
        let drilled = boolean(&mut t, BooleanOp::Cut, plate, tool).unwrap();
        for s in [plate, tool, drilled] {
            let result = project_drawing(&t, s, Vec3::new(1., 1., -2.), X, 0.01).unwrap();
            assert!(!result.hidden.is_empty() && !result.visible.is_empty());
        }
    }

    #[test]
    fn sampled_torus_notch_does_not_qualify_as_a_complete_outline() {
        let mut t = Topology::new();
        let ring = make_torus(&mut t, 10., 3., 32).unwrap();
        let tool = make_box(&mut t, 8., 8., 8.).unwrap();
        transform_solid(&mut t, tool, &Mat4::translation(6., -4., -4.)).unwrap();
        let notched = boolean(&mut t, BooleanOp::Cut, ring, tool).unwrap();
        assert!(matches!(
            project_drawing(&t, notched, DOWN, X, 1e-6),
            Err(OperationsError::Unsupported { .. })
        ));
    }
}
