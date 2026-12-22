//! A plane supporting a cone along a generator need not be axis aligned.
#![cfg(not(target_arch = "wasm32"))]
#![allow(clippy::unwrap_used, clippy::panic)]

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_operations::OperationsError;
use remus_operations::boolean::{
    BooleanOp::Intersect, BooleanQuality, boolean_compound_regions, boolean_regions,
    boolean_with_context, boolean_with_entity_evolution,
};
use remus_operations::journal_ops::boolean_journaled_with_operation;
use remus_operations::primitives::{make_box, make_cone};
use remus_operations::transform::transform_solid;
use remus_topology::compound::Compound;
use remus_topology::{SolidId, Topology};

fn placement(scale: f64, angle: f64) -> Mat4 {
    Mat4::translation(17. * scale, -11. * scale, 23. * scale)
        * Mat4::rotation_y(angle)
        * Mat4::rotation_x(0.41)
}

fn tilt(scale: f64, gap: f64) -> Mat4 {
    Mat4([
        [0., 0.6, 0.8, 3.8 * scale],
        [1., 0., 0., 4. * scale],
        [0., 0.8, -0.6, 4.4 * scale + gap],
        [0., 0., 0., 1.],
    ])
}

// A 3-4-5 triangle in the xz plane. The base centre is 12/5 above
// the block, as is the drop both to the apex (4 * 3/5) and to the
// lowest point of the rim (3 * 4/5). Those points lie at x=7 and x=2.
fn pair(scale: f64, gap: f64, angle: f64) -> (Topology, SolidId, SolidId) {
    let mut t = Topology::new();
    let block = make_box(&mut t, 10. * scale, 8. * scale, 2. * scale).unwrap();
    let cone = make_cone(&mut t, 3. * scale, 0., 4. * scale).unwrap();
    let place = placement(scale, angle);
    transform_solid(&mut t, block, &place).unwrap();
    transform_solid(&mut t, cone, &(place * tilt(scale, gap))).unwrap();
    (t, block, cone)
}

#[test]
fn supporting_generator_is_empty_in_either_order() {
    for scale in [0.01, 1., 100.] {
        for angle in [0.17, -1.21, 2.75] {
            for gap in [0., 1e-9, 1e-4] {
                let (mut t, block, cone) = pair(scale, gap, angle);
                for (a, b) in [(block, cone), (cone, block)] {
                    for touching in [false, true] {
                        let context = OperationContext::new()
                            .with_fallback(FallbackPolicy::ExactOnly)
                            .with_touching_results(touching);
                        let out = boolean_with_context(&mut t, Intersect, a, b, &context)
                            .unwrap_or_else(|e| panic!("{scale} {angle} {gap}: {e:?}"));
                        assert_eq!(out.quality, BooleanQuality::Exact);
                        assert!(t.is_empty_solid(out.solid));
                    }
                }
            }
        }
    }
}

#[test]
fn contact_writes_no_history() {
    let (mut t, block, cone) = pair(1., 0., -0.73);
    for (a, b) in [(block, cone), (cone, block)] {
        let x = t.add_compound(Compound::new(vec![a]));
        let y = t.add_compound(Compound::new(vec![b]));
        let before = t.allocated_slot_count();
        let entries = t.journal().len();
        assert!(matches!(
            boolean_regions(&mut t, Intersect, a, b),
            Err(OperationsError::EmptyResult { .. })
        ));
        assert!(matches!(
            boolean_compound_regions(&mut t, Intersect, x, y),
            Err(OperationsError::EmptyResult { .. })
        ));
        assert!(matches!(
            boolean_with_entity_evolution(&mut t, Intersect, a, b),
            Err(OperationsError::EmptyResult { .. })
        ));
        assert!(matches!(
            boolean_journaled_with_operation(&mut t, Intersect, a, b),
            Err(OperationsError::EmptyResult { .. })
        ));
        assert_eq!(t.allocated_slot_count(), before);
        assert_eq!(t.journal().len(), entries);
    }
}

#[test]
fn a_sunk_generator_is_never_empty() {
    let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for depth in [1e-10, 1e-8, 1e-6, 0.1] {
        let (mut t, block, cone) = pair(1., -depth, 0.17);
        for (a, b) in [(block, cone), (cone, block)] {
            match boolean_with_context(&mut t, Intersect, a, b, &ctx) {
                Ok(out) => assert!(!t.is_empty_solid(out.solid), "{depth}"),
                // Even the deep cut can fail assembly. A typed refusal
                // is safe here. Reporting no material would lose the wedge.
                Err(OperationsError::ExactOnlyUnattainable { .. }) => {}
                Err(e) => panic!("{depth}: {e:?}"),
            }
        }
    }
}

#[test]
fn a_compound_keeps_its_other_intersection() {
    // The second member is centred one unit along the axis from the base,
    // inside the cone and clear of the supporting block.
    let (mut t, block, cone) = pair(1., 0., -0.73);
    let cube = make_box(&mut t, 0.5, 0.5, 0.5).unwrap();
    let at = placement(1., -0.73) * Mat4::translation(4.35, 3.75, 3.55);
    transform_solid(&mut t, cube, &at).unwrap();
    let left = t.add_compound(Compound::new(vec![block, cube]));
    let right = t.add_compound(Compound::new(vec![cone]));
    for (a, b) in [(left, right), (right, left)] {
        let out = boolean_compound_regions(&mut t, Intersect, a, b).unwrap();
        assert_eq!(out.regions.len(), 1);
        let volume =
            remus_operations::measure::solid_volume(&t, out.regions[0].solid, 0.001).unwrap();
        assert!((volume - 0.125).abs() < 1e-10);
    }
}

#[test]
fn the_world_box_margin_must_not_swallow_a_wedge() {
    // Undo the common placement by building directly in the block frame.
    // The cone's bounding box reaches just below z=2, by less than the
    // linear tolerance but thousands of times more than rounding.
    for depth in [1e-10, 1e-8] {
        let mut t = Topology::new();
        let block = make_box(&mut t, 10., 8., 2.).unwrap();
        let cone = make_cone(&mut t, 3., 0., 4.).unwrap();
        transform_solid(&mut t, cone, &tilt(1., -depth)).unwrap();
        for (a, b) in [(block, cone), (cone, block)] {
            let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
            match boolean_with_context(&mut t, Intersect, a, b, &ctx) {
                Ok(out) => assert!(!t.is_empty_solid(out.solid), "{depth}"),
                Err(OperationsError::ExactOnlyUnattainable { .. }) => {}
                Err(e) => panic!("{depth}: {e:?}"),
            }
        }
    }
}
