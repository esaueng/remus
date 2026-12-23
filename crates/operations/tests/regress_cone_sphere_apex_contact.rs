//! A single cone apex on a sphere must not split the touched hemisphere.
//! A spurious closed section used to double the sphere's measured volume
//! or leave an invalid integration domain, depending on the cone tilt.
#![allow(clippy::unwrap_used)]

use std::f64::consts::PI;

use remus_check::properties::{PropertiesOptions, solid_properties};
use remus_check::validate::{ValidateOptions, validate_solid};
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_regions, boolean_with_context};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_cone, make_sphere};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

fn pair(scale: f64, tilt: f64, apex_z: f64) -> (Topology, SolidId, SolidId) {
    let mut topo = Topology::new();
    let sphere = make_sphere(&mut topo, 2.0 * scale, 16).unwrap();
    transform_solid(
        &mut topo,
        sphere,
        &Mat4::translation(0.0, 0.0, -2.0 * scale),
    )
    .unwrap();
    let cone = make_cone(&mut topo, 0.0, 3.0 * scale, 5.0 * scale).unwrap();
    let placement =
        Mat4::translation(0.0, 0.0, apex_z) * Mat4::rotation_z(0.31) * Mat4::rotation_y(tilt);
    transform_solid(&mut topo, cone, &placement).unwrap();
    (topo, sphere, cone)
}

#[test]
fn external_apex_leaves_both_hemispheres_whole() {
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    // Every point of the base disc is strictly above the supporting plane
    // z = 0 since 5 cos(tilt) - 3 sin(tilt) > 0. Only the apex meets it.
    for (scale, tilt) in [(1.0, 0.3), (1.0, 0.5), (0.125, 0.7), (32.0, 0.2)] {
        let (mut topo, sphere, cone) = pair(scale, tilt, 0.0);
        let cut = boolean_with_context(&mut topo, BooleanOp::Cut, sphere, cone, &context).unwrap();
        assert_eq!(cut.quality, BooleanQuality::Exact);
        let regions = boolean_regions(&mut topo, BooleanOp::Cut, sphere, cone).unwrap();
        assert_eq!(regions.regions.len(), 1);
        let radius = 2.0 * scale;
        let expected = 4.0 * PI * radius.powi(3) / 3.0;
        for solid in [cut.solid, regions.regions[0].solid] {
            let faces = solid_faces(&topo, solid).unwrap();
            assert_eq!(faces.len(), 2);
            for id in faces {
                let face = topo.face(id).unwrap();
                assert!(matches!(face.surface(), FaceSurface::Sphere(_)));
                assert!(face.inner_wires().is_empty());
            }
            let report = validate_solid(&topo, solid, &ValidateOptions::default()).unwrap();
            assert!(report.issues.is_empty(), "{:?}", report.issues);
            let props = solid_properties(&topo, solid, &PropertiesOptions::default()).unwrap();
            assert!((props.mass - expected).abs() < 1e-10 * expected);
            assert!((props.center - Point3::new(0.0, 0.0, -radius)).length() < 1e-10 * radius);
            let volume = solid_volume(&topo, solid, 0.01).unwrap();
            assert!((volume - expected).abs() < 1e-10 * expected);
        }
        for (a, b) in [(sphere, cone), (cone, sphere)] {
            let common =
                boolean_with_context(&mut topo, BooleanOp::Intersect, a, b, &context).unwrap();
            assert_eq!(common.quality, BooleanQuality::Exact);
            assert!(solid_faces(&topo, common.solid).unwrap().is_empty());
        }
    }
}

#[test]
fn a_crossing_at_the_apex_is_not_a_certified_external_touch() {
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    // At 1.2 radians some rulings enter the sphere. In the second case
    // the apex is inside, even though the centre distance rounds to two.
    for (tilt, apex_z) in [(1.2, 0.0), (0.3, -0.5 * f64::EPSILON)] {
        let (mut topo, sphere, cone) = pair(1.0, tilt, apex_z);
        for (a, b) in [(sphere, cone), (cone, sphere)] {
            let cut = boolean_with_context(&mut topo, BooleanOp::Cut, a, b, &context);
            assert!(
                matches!(cut, Err(OperationsError::ExactOnlyUnattainable { .. })),
                "{tilt} {apex_z} {a:?} {cut:?}"
            );
        }
    }
}
