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

fn assert_empty(t: &mut Topology, p: SolidId, c: SolidId, ctx: &OperationContext) {
    for (a, b) in [(p, c), (c, p)] {
        let out = boolean_with_context(t, Intersect, a, b, ctx).unwrap();
        assert_eq!(out.quality, BooleanQuality::Exact);
        assert!(t.is_empty_solid(out.solid));
    }
}

#[test]
fn both_parallel_faces_are_considered_for_a_45_degree_cone() {
    use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4};
    // A second generator is parallel to a side face. Place the cone
    // on each of the cube's six faces in turn, rotating about its centre.
    let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for face in [
        Mat4::identity(),
        Mat4::rotation_x(FRAC_PI_2),
        Mat4::rotation_x(-FRAC_PI_2),
        Mat4::rotation_x(2. * FRAC_PI_2),
        Mat4::rotation_y(FRAC_PI_2),
        Mat4::rotation_y(-FRAC_PI_2),
    ] {
        for pose in [Mat4::identity(), placement(1., 0.28)] {
            for az in 0..4 {
                let mut t = Topology::new();
                let p = make_box(&mut t, 10., 10., 10.).unwrap();
                let c = make_cone(&mut t, 3., 0., 3.).unwrap();
                let contact = pose
                    * Mat4::translation(5., 5., 5.)
                    * face
                    * Mat4::rotation_z(f64::from(az) * FRAC_PI_2)
                    * Mat4::translation(0., 0., 5. + 3. * FRAC_1_SQRT_2)
                    * Mat4::rotation_y(3. * FRAC_PI_4);
                transform_solid(&mut t, p, &pose).unwrap();
                transform_solid(&mut t, c, &contact).unwrap();
                assert_empty(&mut t, p, c, &ctx);
            }
        }
    }
}

fn tipped(depth: f64, angle: f64) -> (Topology, SolidId, SolidId) {
    let mut t = Topology::new();
    let p = make_box(&mut t, 10., 8., 2.).unwrap();
    let c = make_cone(&mut t, 3., 0., 4.).unwrap();
    // Pivot through the middle of the generator. At least one end
    // stays at or below the pivot, for either sign of the tilt.
    let m = Mat4::translation(4.5, 4., 2. - depth)
        * Mat4::rotation_y(angle)
        * Mat4::translation(-4.5, -4., depth - 2.)
        * tilt(1., -depth);
    transform_solid(&mut t, c, &m).unwrap();
    (t, p, c)
}

#[test]
fn a_tiny_tilt_cannot_restore_the_box_margin() {
    let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for (depth, angle) in [(1e-9, 4e-15), (5e-8, -1e-12), (9e-8, 1e-9)] {
        let (mut t, p, c) = tipped(depth, angle);
        for (a, b) in [(p, c), (c, p)] {
            match boolean_with_context(&mut t, Intersect, a, b, &ctx) {
                Ok(out) => assert!(!t.is_empty_solid(out.solid), "{depth} {angle}"),
                Err(OperationsError::ExactOnlyUnattainable { .. }) => {}
                Err(e) => panic!("{depth} {angle}: {e:?}"),
            }
        }
    }
}

#[test]
fn cancellation_and_budgets_apply_to_the_work_actually_done() {
    use remus_math::context::{CancellationToken, WorkBudgets};
    let token = CancellationToken::new();
    let ctx = OperationContext::new()
        .with_fallback(FallbackPolicy::ExactOnly)
        .with_cancellation(token.clone())
        .with_budgets(WorkBudgets::new().with_vertex_pairs(0));
    let (mut t, p, c) = tipped(0., 0.);
    assert_empty(&mut t, p, c, &ctx);

    let (mut u, block, cone) = tipped(1e-8, 1e-10);
    for (a, b) in [(block, cone), (cone, block)] {
        let before = u.allocated_slot_count();
        let err = boolean_with_context(&mut u, Intersect, a, b, &ctx).unwrap_err();
        assert!(
            matches!(
                err,
                OperationsError::Algo(remus_algo::error::AlgoError::ResourceLimitExceeded {
                    resource: "GFA vertex pairs",
                    limit: 0,
                    ..
                })
            ),
            "{err:?}"
        );
        assert_eq!(u.allocated_slot_count(), before);
    }
    token.cancel();
    let before = t.allocated_slot_count();
    for (a, b) in [(p, c), (c, p)] {
        assert!(matches!(
            boolean_with_context(&mut t, Intersect, a, b, &ctx),
            Err(OperationsError::Math(remus_math::MathError::Cancelled))
        ));
        assert_eq!(t.allocated_slot_count(), before);
    }
}

#[test]
fn coordinate_support_is_local_and_does_not_spend_edge_tolerance() {
    use remus_topology::explorer::solid_edges;
    let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for depth in [0., 1e-9] {
        let (mut t, p, c) = tipped(depth, 0.);
        for solid in [p, c] {
            for id in solid_edges(&t, solid).unwrap() {
                t.edge_mut(id).unwrap().set_tolerance(Some(1e-6)).unwrap();
            }
            transform_solid(&mut t, solid, &Mat4::translation(1e6, 0., 0.)).unwrap();
        }
        if depth == 0. {
            assert_empty(&mut t, p, c, &ctx);
        } else {
            for (a, b) in [(p, c), (c, p)] {
                match boolean_with_context(&mut t, Intersect, a, b, &ctx) {
                    Ok(out) => assert!(!t.is_empty_solid(out.solid)),
                    Err(OperationsError::ExactOnlyUnattainable { .. }) => {}
                    Err(e) => panic!("{e:?}"),
                }
            }
        }
    }
}

#[test]
fn sideways_translation_cannot_hide_a_resolved_wedge() {
    // At 1e4 an empty face selection used the world-coordinate rounding
    // to confirm contact cone-first. Farther out, the classifier loses
    // the cone. Neither affects the resolution of the penetration in z.
    let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for (shift, depth) in [(1e4, 1e-10), (1e7, 1e-9), (1e8, 1e-9)] {
        let (mut t, p, c) = tipped(depth, 0.);
        for solid in [p, c] {
            transform_solid(&mut t, solid, &Mat4::translation(shift, 0., 0.)).unwrap();
        }
        for (a, b) in [(p, c), (c, p)] {
            match boolean_with_context(&mut t, Intersect, a, b, &ctx) {
                Ok(out) => assert!(!t.is_empty_solid(out.solid), "{shift}"),
                Err(OperationsError::ExactOnlyUnattainable { .. }) => {}
                Err(e) => panic!("{shift}: {e:?}"),
            }
        }
    }
}

#[test]
fn a_standing_cone_has_no_generator_in_the_box_contact_band() {
    let ctx = OperationContext::new()
        .with_fallback(FallbackPolicy::ExactOnly)
        .with_cancellation(remus_math::context::CancellationToken::new());
    for bottom in [0., 1.] {
        let mut t = Topology::new();
        let p = make_box(&mut t, 6., 6., 1.).unwrap();
        let c = make_cone(&mut t, bottom, 1. - bottom, 2.).unwrap();
        transform_solid(&mut t, p, &Mat4::translation(1e6, 0., 0.)).unwrap();
        transform_solid(&mut t, c, &Mat4::translation(1e6 + 3., 3., 1.)).unwrap();
        assert_empty(&mut t, p, c, &ctx);
    }
}

/// Centre the five-unit generator on (10,10,height), scaling its length
/// independently of the height. The centre of the base is 2.4s above
/// the plate, the apex and the lowest point of the rim exactly on it.
fn on_plate(scale: f64, height: f64, level: f64, pose: Mat4) -> (Topology, SolidId, SolidId) {
    let mut t = Topology::new();
    let p = make_box(&mut t, 20., 20., height).unwrap();
    let c = make_cone(&mut t, 3. * scale, 0., 4. * scale).unwrap();
    let m = Mat4([
        [0., 0.6, 0.8, 10. - 0.7 * scale],
        [1., 0., 0., 10.],
        [0., 0.8, -0.6, level + 2.4 * scale],
        [0., 0., 0., 1.],
    ]);
    transform_solid(&mut t, p, &pose).unwrap();
    transform_solid(&mut t, c, &(pose * m)).unwrap();
    (t, p, c)
}

#[test]
fn the_rim_rounds_at_the_height_of_the_plate() {
    let exact = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for (s, h) in [
        (0.01, 9.05),
        (0.1, 20.1),
        (0.1, 25.4),
        (0.1, 30.3),
        (1., 1000.1),
    ] {
        for pose in [
            Mat4::identity(),
            // Turn the normal onto -x without trigonometric residuals.
            Mat4([
                [0., 0., -1., 0.],
                [0., 1., 0., 0.],
                [1., 0., 0., 0.],
                [0., 0., 0., 1.],
            ]),
            Mat4::rotation_x(0.37) * Mat4::rotation_y(0.37),
        ] {
            let (mut t, p, c) = on_plate(s, h, h, pose);
            assert_empty(&mut t, p, c, &exact);
            assert_empty(&mut t, p, c, &OperationContext::new());
            for (a, b) in [(p, c), (c, p)] {
                assert!(matches!(
                    boolean_regions(&mut t, Intersect, a, b),
                    Err(OperationsError::EmptyResult { .. })
                ));
            }
        }
    }
}

fn require_material_or_refusal(t: &mut Topology, p: SolidId, c: SolidId) {
    let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    require_material_or_refusal_with_context(t, p, c, &ctx);
}

fn require_material_or_refusal_with_context(
    t: &mut Topology,
    p: SolidId,
    c: SolidId,
    ctx: &OperationContext,
) {
    for (a, b) in [(p, c), (c, p)] {
        match boolean_with_context(t, Intersect, a, b, ctx) {
            Ok(out) => assert!(!t.is_empty_solid(out.solid)),
            Err(OperationsError::ExactOnlyUnattainable { .. }) => {}
            Err(e) => panic!("{e:?}"),
        }
    }
}

#[test]
fn one_stored_step_into_the_plate_is_outside_the_rim_allowance() {
    for (s, h) in [(0.1, 25.4_f64), (1., 1000.1)] {
        // The centre and the plate are in the same binade. A whole
        // spacing exceeds half a spacing plus the local arithmetic.
        assert!(h - h.next_down() > 0.5 * (h.next_up() - h) + 8. * f64::EPSILON * 5. * s);
        let (mut t, p, c) = on_plate(s, h, h.next_down(), Mat4::identity());
        require_material_or_refusal(&mut t, p, c);
    }
}

#[test]
fn a_block_beside_the_rim_can_separate_on_another_axis() {
    let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    // The generator runs from (2,4,2) to (7,4,2). The block rises
    // from its level on the left, meeting only the rim at x=2.
    for shift in [0., 0.3] {
        for penetration in [0., 1e-9] {
            let mut t = Topology::new();
            let p = make_box(&mut t, 4., 20., 2.).unwrap();
            let c = make_cone(&mut t, 3., 0., 4.).unwrap();
            let common = Mat4::translation(shift, shift, shift);
            transform_solid(
                &mut t,
                p,
                &(common * Mat4::translation(-2. + penetration, -6., 2.)),
            )
            .unwrap();
            transform_solid(&mut t, c, &(common * tilt(1., 0.))).unwrap();
            if penetration == 0. {
                assert_empty(&mut t, p, c, &ctx);
                for (a, b) in [(p, c), (c, p)] {
                    assert!(matches!(
                        boolean_regions(&mut t, Intersect, a, b),
                        Err(OperationsError::EmptyResult { .. })
                    ));
                }
            } else {
                require_material_or_refusal(&mut t, p, c);
            }
        }
    }
}

#[test]
fn a_tilt_about_the_apex_can_put_only_the_disk_past_the_budget() {
    use remus_topology::{
        edge::EdgeCurve, explorer::solid_edges, explorer::solid_faces, face::FaceSurface,
    };
    let h = 25.4_f64;
    let spacing = h.next_up() - h;
    let mut t = Topology::new();
    let p = make_box(&mut t, 20., 20., h).unwrap();
    let c = make_cone(&mut t, 0.3, 0., 0.4).unwrap();
    // The generator starts at the origin and reaches x=-0.5. Rotate
    // about the apex by enough to sink the foot by about one spacing.
    let axis = Mat4([
        [0., 0.6, 0.8, -0.32],
        [1., 0., 0., 0.],
        [0., 0.8, -0.6, 0.24],
        [0., 0., 0., 1.],
    ]);
    let pose = Mat4::translation(10., 10., h) * (Mat4::rotation_y(-1.1 * spacing / 0.5) * axis);
    transform_solid(&mut t, c, &pose).unwrap();
    let apex = solid_faces(&t, c)
        .unwrap()
        .into_iter()
        .find_map(|id| match t.face(id).unwrap().surface() {
            FaceSurface::Cone(wall) => Some(wall.apex()),
            _ => None,
        })
        .unwrap();
    let rim = solid_edges(&t, c)
        .unwrap()
        .into_iter()
        .find_map(|id| match t.edge(id).unwrap().curve() {
            EdgeCurve::Circle(rim) => Some(rim),
            _ => None,
        })
        .unwrap();
    // Read the stored placement, independent of the construction.
    let depth = rim.radius() * rim.u_axis().z().hypot(rim.v_axis().z()) - (rim.center().z() - h);
    let bound = 8. * f64::EPSILON * 0.5 + 0.5 * spacing;
    assert_eq!(apex.z().to_bits(), h.to_bits());
    assert!(
        depth > bound && depth < 1.2 * bound,
        "{depth:e} vs {bound:e}"
    );
    require_material_or_refusal(&mut t, p, c);
}

fn turn_normal() -> Mat4 {
    // A proper rotation sending +z to -x and +x to +z.
    Mat4([
        [0., 0., -1., 0.],
        [0., 1., 0., 0.],
        [1., 0., 0., 0.],
        [0., 0., 0., 1.],
    ])
}

#[test]
fn composed_placement_rounds_the_tip_and_the_plate_separately() {
    use remus_topology::{explorer::solid_faces, face::FaceSurface};
    let h = 0.2;
    for shift in [39.6_f64, -64.1] {
        let top = shift + h;
        let step = top - top.next_down();
        // The plate rounds (shift + h) up. The tip is formed by adding the
        // rotated height to the already rounded translation of the base centre.
        assert_eq!(
            ((shift + (h + 0.24)) - 0.24).to_bits(),
            top.next_down().to_bits()
        );
        // Explicitly placing the generator one step below the stored
        // face gives the same centre. The B-Rep cannot distinguish those
        // two intentions. A further step down must fail the check.
        assert_eq!(
            (shift + (h + 0.24)).to_bits(),
            (top.next_down() + 0.24).to_bits()
        );
        for turn in [Mat4::identity(), turn_normal()] {
            let pose = turn * Mat4::translation(-45., 26.1, shift);
            for gap in [0., step, -step] {
                let (mut t, p, c) = on_plate(0.1, h, h + gap, pose);
                let n = remus_math::vec::Vec3::new(turn.0[0][2], turn.0[1][2], turn.0[2][2]);
                let tip = solid_faces(&t, c)
                    .unwrap()
                    .into_iter()
                    .find_map(|f| {
                        if let FaceSurface::Cone(wall) = t.face(f).unwrap().surface() {
                            Some(n.dot(wall.apex() - remus_math::vec::Point3::new(0., 0., 0.)))
                        } else {
                            None
                        }
                    })
                    .unwrap();
                assert_eq!(tip.to_bits(), (top.next_down() + gap).to_bits());
                if gap < 0. {
                    require_material_or_refusal(&mut t, p, c);
                } else {
                    assert_empty(&mut t, p, c, &OperationContext::new());
                    assert_empty(
                        &mut t,
                        p,
                        c,
                        &OperationContext::new().with_fallback(FallbackPolicy::ExactOnly),
                    );
                }
            }
        }
    }
}

#[test]
fn adjacent_coordinates_alone_do_not_qualify_far_placements() {
    // The disk again lies above a tip one step below the plane, but
    // placement exceeds the full carrier certificate's rounding ceiling.
    for h in [1e6_f64, 1e7] {
        assert!(h - h.next_down() > 1e-10);
        assert!(h.next_down() + 2.4 - h.next_down() > 3. * 0.8);
        for turn in [Mat4::identity(), turn_normal()] {
            let (mut t, p, c) = on_plate(1., h, h.next_down(), turn);
            require_material_or_refusal(&mut t, p, c);
        }
    }
}

#[test]
fn sloping_prism_sides_do_not_move_the_supporting_plane() {
    use remus_math::vec::{Point3, Vec3};
    use remus_operations::extrude::extrude;
    use remus_topology::{
        builder::make_polygon_wire,
        face::{Face, FaceSurface},
    };
    let exact = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    // The generator runs from x=-2.5 to +2.5 at z=0. Put either the
    // prism's top underneath it or the right flat against its foot.
    for beside in [false, true] {
        for turn in [Mat4::identity(), turn_normal()] {
            for gap in [0., 1e-9, -1e-9] {
                let mut t = Topology::new();
                let z = if beside { 0. } else { -2. - gap };
                let dx = if beside { -8.5 - gap } else { 0. };
                let corners = [
                    (6., -3.),
                    (6., 3.),
                    (0., 6.),
                    (-6., 3.),
                    (-6., -3.),
                    (0., -6.),
                ]
                .map(|(x, y)| Point3::new(x + dx, y, z));
                let wire = make_polygon_wire(&mut t, &corners, 1e-7).unwrap();
                let normal = Vec3::new(0., 0., 1.);
                let face = t.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d: z }));
                let p = extrude(&mut t, face, normal, 2.).unwrap();
                let c = make_cone(&mut t, 3., 0., 4.).unwrap();
                transform_solid(
                    &mut t,
                    c,
                    &(Mat4::translation(-4.5, -4., -2.) * tilt(1., 0.)),
                )
                .unwrap();
                let pose = turn * Mat4::translation(100.1, 50.2, 0.);
                for solid in [p, c] {
                    transform_solid(&mut t, solid, &pose).unwrap();
                }
                if gap < 0. {
                    require_material_or_refusal(&mut t, p, c);
                } else {
                    assert_empty(&mut t, p, c, &exact);
                    assert_empty(&mut t, p, c, &OperationContext::new());
                }
            }
        }
    }
}

#[test]
fn triangulating_a_trapezoidal_side_keeps_the_level_support() {
    use remus_math::vec::Point3;
    use remus_operations::primitives::make_convex_hull;
    let exact = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    // Each side consists of two triangles on one geometric plane.
    // Their separately normalized carrier normals can differ by an ulp.
    let moved = turn_normal() * Mat4::translation(100.1, 50.2, -41.3);
    for (y, ratio, pose, depth) in [
        (6., 1.5, Mat4::identity(), 1e-9),
        (5., 1.5, moved, 1e-12),
        (5., 1.2, Mat4::identity(), 1e-12),
    ] {
        for gap in [0., 1e-9, -depth] {
            let mut t = Topology::new();
            let corners = [(6., -y), (6., y), (-6., y), (-6., -y)];
            let points: Vec<_> = corners
                .into_iter()
                .flat_map(|(x, y)| {
                    [
                        Point3::new(x, y, 0.),
                        Point3::new(ratio * x, ratio * y, -2.),
                    ]
                })
                .collect();
            let p = make_convex_hull(&mut t, &points).unwrap();
            let c = make_cone(&mut t, 3., 0., 4.).unwrap();
            transform_solid(&mut t, p, &pose).unwrap();
            let place = Mat4::translation(-4.5, -4., -2.) * tilt(1., gap);
            transform_solid(&mut t, c, &(pose * place)).unwrap();
            if gap < 0. {
                require_material_or_refusal(&mut t, p, c);
            } else {
                assert_empty(&mut t, p, c, &exact);
                assert_empty(&mut t, p, c, &OperationContext::new());
            }
        }
    }
}

#[test]
fn coarser_centre_spacing_can_hide_a_two_step_penetration() {
    let shift = 63.795_f64;
    let h = 0.2;
    let d = shift + h;
    let centre = shift + (h + 0.12);
    let step = d - d.next_down();
    assert_eq!((centre.next_up() - centre).to_bits(), (2. * step).to_bits());
    // The nominal composition and an explicitly lowered placement
    // produce exactly the same translation. The disk is below the tip.
    assert_eq!(centre.to_bits(), (d - 2. * step + 0.12).to_bits());
    assert_eq!((centre - 0.12).to_bits(), d.next_down().to_bits());
    assert!(centre - d - 0.8 * 0.15 < -step);
    for turn in [Mat4::identity(), turn_normal()] {
        let pose = turn * Mat4::translation(-45., 26.1, shift);
        let (mut t, p, c) = on_plate(0.05, h, h, pose);
        require_material_or_refusal(&mut t, p, c);
    }
}

// Centre the generator from x = -2.5 to 2.5 at the given height.
fn horizontal_cone(t: &mut Topology, z: f64) -> SolidId {
    let c = make_cone(t, 3., 0., 4.).unwrap();
    transform_solid(t, c, &(Mat4::translation(-4.5, -4., -2.) * tilt(1., z))).unwrap();
    c
}

fn stepped_block() -> (Topology, SolidId) {
    use remus_operations::boolean::{BooleanOp::Cut, boolean};
    let mut t = Topology::new();
    let block = make_box(&mut t, 12., 10., 2.).unwrap();
    transform_solid(&mut t, block, &Mat4::translation(-6., -5., -2.)).unwrap();
    let tool = make_box(&mut t, 3., 20., 1.).unwrap();
    transform_solid(&mut t, tool, &Mat4::translation(4.5, -10., -1.)).unwrap();
    let p = boolean(&mut t, Cut, block, tool).unwrap();
    (t, p)
}

#[test]
fn a_step_clear_of_the_generator_does_not_hide_a_wedge() {
    let (mut t, p) = stepped_block();
    assert!(remus_algo::classifier::try_build_analytic_classifier(&t, p).is_none());
    for gap in [0., 1e-9, -1e-12, -9e-8] {
        let c = horizontal_cone(&mut t, gap);
        if gap < 0. {
            require_material_or_refusal(&mut t, p, c);
        } else {
            assert_empty(
                &mut t,
                p,
                c,
                &OperationContext::new().with_fallback(FallbackPolicy::ExactOnly),
            );
            for (a, b) in [(p, c), (c, p)] {
                assert!(matches!(
                    boolean_regions(&mut t, Intersect, a, b),
                    Err(OperationsError::EmptyResult { .. })
                ));
            }
        }
    }
}

#[test]
fn a_rotated_step_keeps_its_separating_plane() {
    let (mut t, p) = stepped_block();
    // The step stays beyond the generator. The rotation puts the top
    // corners 5e-8 above and below it in the world box.
    let rotation = Mat4::rotation_x(1e-8);
    transform_solid(&mut t, p, &rotation).unwrap();
    assert!(remus_algo::classifier::try_build_analytic_classifier(&t, p).is_none());
    for gap in [1e-12, 1e-9, 0., -1e-12, -1e-9, -9e-8] {
        let c = horizontal_cone(&mut t, gap);
        transform_solid(&mut t, c, &rotation).unwrap();
        for touching in [false, true] {
            let ctx = OperationContext::new()
                .with_fallback(FallbackPolicy::ExactOnly)
                .with_touching_results(touching);
            if gap >= 0. {
                assert_empty(&mut t, p, c, &ctx);
            } else {
                require_material_or_refusal_with_context(&mut t, p, c, &ctx);
            }
        }
    }
}

#[test]
fn an_unclassified_ridge_above_the_generator_has_material() {
    use remus_math::vec::Point3;
    use remus_operations::primitives::make_convex_hull;
    let mut t = Topology::new();
    let mut points: Vec<_> = [(6., -5.), (6., 5.), (-6., 5.), (-6., -5.)]
        .into_iter()
        .flat_map(|(x, y)| [Point3::new(x, y, 2.), Point3::new(1.2 * x, 1.2 * y, 0.)])
        .collect();
    for x in [-6., 6.] {
        points.push(Point3::new(x, 0., 2. + 1e-10));
    }
    let p = make_convex_hull(&mut t, &points).unwrap();
    assert!(remus_algo::classifier::try_build_analytic_classifier(&t, p).is_none());
    let c = horizontal_cone(&mut t, 2.);
    require_material_or_refusal(&mut t, p, c);
}

// Replace only the two triangles on top of a hull with the quadrilateral
// bounded by their four exterior edges. The side diagonals stay in place.
fn quad_top(t: &mut Topology, hull: SolidId) -> SolidId {
    use remus_math::vec::Vec3;
    use remus_topology::{
        explorer::solid_faces,
        face::{Face, FaceSurface},
        shell::Shell,
        solid::Solid,
        wire::Wire,
    };
    let n = Vec3::new(0., 0., 1.);
    let mut sides = Vec::new();
    let mut edges = Vec::new();
    for id in solid_faces(t, hull).unwrap() {
        let face = t.face(id).unwrap();
        if matches!(face.surface(),FaceSurface::Plane{normal,..} if normal.z()>0.99) {
            edges.extend_from_slice(t.wire(face.outer_wire()).unwrap().edges());
        } else {
            sides.push(id);
        }
    }
    let mut rim: Vec<_> = edges
        .iter()
        .filter(|e| edges.iter().filter(|q| q.edge() == e.edge()).count() == 1)
        .copied()
        .collect();
    assert_eq!(rim.len(), 4);
    for i in 1..4 {
        let prev = rim[i - 1];
        let e = t.edge(prev.edge()).unwrap();
        let v = if prev.is_forward() {
            e.end()
        } else {
            e.start()
        };
        let next = rim[i..]
            .iter()
            .position(|oe| {
                let e = t.edge(oe.edge()).unwrap();
                v == if oe.is_forward() { e.start() } else { e.end() }
            })
            .unwrap();
        rim.swap(i, i + next);
    }
    let w = t.add_wire(Wire::new(rim, true).unwrap());
    sides.push(t.add_face(Face::new(
        w,
        vec![],
        FaceSurface::Plane { normal: n, d: 0. },
    )));
    let shell = t.add_shell(Shell::new(sides).unwrap());
    t.add_solid(Solid::new(shell, vec![]))
}

#[test]
fn a_level_cap_bounds_rounded_sides_and_mixed_facets() {
    use remus_math::vec::Point3;
    use remus_operations::primitives::make_convex_hull;
    for mixed in [false, true] {
        let mut t = Topology::new();
        let points: Vec<_> = [(6., -5.), (6., 5.), (-6., 5.), (-6., -5.)]
            .into_iter()
            .flat_map(|(x, y)| [Point3::new(x, y, 0.), Point3::new(1.5 * x, 1.5 * y, -2.)])
            .collect();
        let hull = make_convex_hull(&mut t, &points).unwrap();
        let p = if mixed {
            quad_top(&mut t, hull)
        } else {
            transform_solid(&mut t, hull, &Mat4::rotation_z(10_f64.to_radians())).unwrap();
            hull
        };
        for gap in [0., -1e-9] {
            let c = horizontal_cone(&mut t, gap);
            if gap < 0. {
                require_material_or_refusal(&mut t, p, c);
            } else {
                assert_empty(
                    &mut t,
                    p,
                    c,
                    &OperationContext::new().with_fallback(FallbackPolicy::ExactOnly),
                );
                assert_empty(&mut t, p, c, &OperationContext::new());
            }
        }
    }
}
