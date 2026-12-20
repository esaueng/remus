//! A separating face can be invisible to world-axis bounds. Empty common
//! material must still be distinguished from an assembly failure.

#![allow(clippy::unwrap_used)]

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::tolerance::Tolerance;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::measure::{solid_bounding_box, solid_surface_area, solid_volume};
use remus_operations::primitives::make_box;
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::{SolidId, Topology};

fn check_common(
    topo: &mut Topology,
    a: SolidId,
    b: SolidId,
    tol: Tolerance,
    expected: Option<(f64, f64)>,
) {
    let bounds = solid_bounding_box(topo, a).unwrap();
    assert!(bounds.intersects(solid_bounding_box(topo, b).unwrap()));
    let ctx = OperationContext::new()
        .with_fallback(FallbackPolicy::ExactOnly)
        .with_tolerance(tol);
    for (x, y) in [(a, b), (b, a)] {
        let out = boolean_with_context(topo, BooleanOp::Intersect, x, y, &ctx).unwrap();
        assert_eq!(out.quality, BooleanQuality::Exact);
        assert_eq!(topo.is_empty_solid(out.solid), expected.is_none());
        if let Some((volume, area)) = expected {
            assert!(validate_solid(topo, out.solid).unwrap().is_valid());
            let v = solid_volume(topo, out.solid, 0.01).unwrap();
            let s = solid_surface_area(topo, out.solid, 0.01).unwrap();
            assert!((v - volume).abs() < 1e-9, "volume {v} vs {volume}");
            assert!((s - area).abs() < 1e-9, "area {s} vs {area}");
        }
    }
}

#[test]
fn shared_placement_preserves_gap_contact_and_overlap() {
    let placement = Mat4::translation(14.0, -26.0, 33.0)
        * Mat4::rotation_x(0.38)
        * Mat4::rotation_y(0.69)
        * Mat4::rotation_z(0.86);
    for gap in [0.5, 0.0, -0.5, -5e-5] {
        let mut topo = Topology::new();
        let a = make_box(&mut topo, 4.0, 5.0, 6.0).unwrap();
        let b = make_box(&mut topo, 3.0, 4.0, 5.0).unwrap();
        transform_solid(&mut topo, a, &placement).unwrap();
        let offset = Mat4::translation(4.0 + gap, 2.0, 3.0);
        transform_solid(&mut topo, b, &(placement * offset)).unwrap();
        // A positive intersection has dimensions -gap × 3 × 3.
        for tol in [Tolerance::new(), Tolerance::loose()] {
            let expected = (-gap > tol.linear).then_some((-9.0 * gap, 18.0 - 12.0 * gap));
            check_common(&mut topo, a, b, tol, expected);
        }
    }
}

#[test]
fn separated_after_a_distant_translation() {
    placed_witness(2e7, 0.5);
}

#[test]
fn overlap_strictly_below_regularization_after_rotation() {
    placed_witness(0., -9.999_99e-8);
}

fn placed_witness(shift: f64, gap: f64) {
    let m = Mat4::translation(14. + shift, -26., 33.)
        * Mat4::rotation_x(0.38)
        * Mat4::rotation_y(0.69)
        * Mat4::rotation_z(0.86);
    let mut t = Topology::new();
    let a = make_box(&mut t, 4., 5., 6.).unwrap();
    let b = make_box(&mut t, 3., 4., 5.).unwrap();
    transform_solid(&mut t, a, &m).unwrap();
    transform_solid(&mut t, b, &(m * Mat4::translation(4. + gap, 2., 3.))).unwrap();
    check_common(&mut t, a, b, Tolerance::new(), None);
}

#[test]
fn only_the_second_box_has_the_separating_normal() {
    for gap in [0.25, 0.0, -0.25] {
        let mut topo = Topology::new();
        let a = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
        let b = make_box(&mut topo, 2.0, 2.0, 1.0).unwrap();
        // Centre the near face on A's vertical edge and move along the
        // diagonal. At zero gap the common set is a line segment.
        let m = Mat4::translation(2.0, 2.0, 0.5)
            * Mat4::rotation_z(std::f64::consts::FRAC_PI_4)
            * Mat4::translation(gap, -1.0, 0.0);
        transform_solid(&mut topo, b, &m).unwrap();
        // A cut into the corner leaves a unit-height right triangular prism.
        let area = 2.0 * gap * gap - 2.0 * gap * (1.0 + std::f64::consts::SQRT_2);
        let expected = (gap < 0.0).then_some((gap * gap, area));
        check_common(&mut topo, a, b, Tolerance::new(), expected);
    }
}
