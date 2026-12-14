//! #2021. At the inside corner of an L, the floor contact has to extend
//! the neighbouring edge. Shortening it put the contact at x=16 instead
//! of x=14, twisting the bevel in a shell that still validated.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_check::classify::{
    ClassifyOptions,
    PointClassification::{Inside, Outside},
    classify_point,
};
use remus_math::{mat::Mat4, vec::Point3};
use remus_operations::{
    blend_ops::{
        BlendEngine, chamfer_v2, evolution_from_blend_origins, planar_chamfer_with_origins,
    },
    boolean::{BooleanOp, boolean},
    chamfer::chamfer,
    measure::solid_volume,
    primitives::make_box,
    transform::transform_solid,
    validate::validate_solid,
};
use remus_topology::{
    Topology,
    edge::EdgeId,
    explorer::{solid_edges, solid_entity_counts, solid_faces},
    face::FaceSurface,
    solid::SolidId,
    validation::{validate_shell_closed, validate_shell_manifold},
};

fn notched_block(t: &mut Topology, scale: f64) -> SolidId {
    let block = make_box(t, 20.0 * scale, 10.0 * scale, 10.0 * scale).unwrap();
    let notch = make_box(t, 10.0 * scale, 10.0 * scale, 30.0 * scale).unwrap();
    transform_solid(t, notch, &Mat4::translation(15.0 * scale, 5.0 * scale, 0.0)).unwrap();
    boolean(t, BooleanOp::Cut, block, notch).unwrap()
}

fn rim_between(t: &Topology, body: SolidId, scale: f64, placement: Mat4, ends: [f64; 2]) -> EdgeId {
    let p = |x, y, z| placement.mul_point(Point3::new(x * scale, y * scale, z * scale));
    let near = |a: Point3, b: Point3| (a - b).length() < 1e-7 * scale;
    solid_edges(t, body)
        .unwrap()
        .into_iter()
        .find(|&id| {
            let edge = t.edge(id).unwrap();
            let a = t.vertex(edge.start()).unwrap().point();
            let b = t.vertex(edge.end()).unwrap().point();
            ends.into_iter()
                .all(|y| near(a, p(15.0, y, 0.0)) || near(b, p(15.0, y, 0.0)))
        })
        .expect("floor rim of the cut")
}

fn check_rim(scale: f64, placement: Mat4, distance: f64) {
    let t = &mut Topology::new();
    let body = notched_block(t, scale);
    transform_solid(t, body, &placement).unwrap();
    let rim = rim_between(t, body, scale, placement, [5.0, 10.0]);
    let p = |x, y, z| placement.mul_point(Point3::new(x * scale, y * scale, z * scale));
    let near = |a: Point3, b: Point3| (a - b).length() < 1e-7 * scale;
    let supports = t
        .build_adjacency(body)
        .unwrap()
        .faces_for_edge(rim)
        .to_vec();
    assert_eq!(supports.len(), 2);
    let input = solid_faces(t, body).unwrap();
    let volume = |t: &Topology, s| solid_volume(t, s, 0.01 * scale).unwrap() / scale.powi(3);
    assert!((volume(t, body) - 1750.0).abs() < 1e-7);

    // The first engine and the construction map used by chamferWithEvolution.
    let (result, origins) = planar_chamfer_with_origins(t, body, &[rim], distance * scale).unwrap();
    let after = volume(t, result);
    let expected = 1750.0 - 5.0 * distance * distance / 2.0;
    assert!(
        (after - expected).abs() < 1e-7,
        "expected {expected}, got {after}"
    );
    assert_eq!(solid_entity_counts(t, result).unwrap(), (9, 21, 14));
    let shell = t.shell(t.solid(result).unwrap().outer_shell()).unwrap();
    validate_shell_closed(shell, t).unwrap();
    validate_shell_manifold(shell, t).unwrap();
    assert!(validate_solid(t, result).unwrap().is_valid());

    let map = evolution_from_blend_origins(t, result, Some(&origins), &[]).unwrap();
    let output = solid_faces(t, result).unwrap();
    assert!(map.is_construction_resolved_for_result(output.iter().map(|f| f.index())));
    assert!(map.deleted.is_empty());
    assert_eq!(map.modified.len(), input.len());
    for source in input {
        assert_eq!(map.modified[&source.index()].len(), 1);
    }
    assert_eq!(origins.created.len(), 1);
    let bevel = origins.created[0].0;
    assert_eq!(map.generated.len(), 2);
    for support in supports {
        assert_eq!(map.generated[&support.index()], [bevel.index()]);
    }

    // x - z = 15 - d for the full length, including the reflex end.
    let face = t.face(bevel).unwrap();
    let FaceSurface::Plane { normal: plane, d } = face.surface() else {
        panic!("the bevel must be planar");
    };
    let normal = face.effective_plane_normal().unwrap();
    let outward = (p(1.0, 0.0, -1.0) - p(0.0, 0.0, 0.0)).normalize().unwrap();
    assert!(
        (normal - outward).length() < 1e-10,
        "bevel normal {normal:?}"
    );
    let corners: Vec<_> = t
        .wire(face.outer_wire())
        .unwrap()
        .edges()
        .iter()
        .map(|oe| {
            t.vertex(oe.oriented_start(t.edge(oe.edge()).unwrap()))
                .unwrap()
                .point()
        })
        .collect();
    assert_eq!(corners.len(), 4);
    for y in [5.0, 10.0] {
        for contact in [p(15.0 - distance, y, 0.0), p(15.0, y, distance)] {
            assert!((plane.dot(contact - Point3::new(0.0, 0.0, 0.0)) - d).abs() < 1e-7 * scale);
            assert!(
                corners.iter().any(|&c| near(c, contact)),
                "missing {contact:?}"
            );
        }
    }

    let classify = |point| classify_point(t, result, point, &ClassifyOptions::default()).unwrap();
    for y in [5.1, 7.5, 9.9] {
        assert_eq!(
            classify(p(15.0 - 0.25 * distance, y, 0.25 * distance)),
            Outside
        );
        assert_eq!(
            classify(p(15.0 - 0.75 * distance, y, 0.75 * distance)),
            Inside
        );
    }
    // The bevel stops at the end wall. The neighbouring leg stays intact.
    assert_eq!(classify(p(14.9, 4.9, 0.1)), Inside);
    assert_eq!(classify(p(15.1, 5.1, 0.1)), Outside);
}

#[test]
fn floor_rim_removes_a_triangular_prism() {
    check_rim(1.0, Mat4::identity(), 1.0);
}

#[test]
fn floor_rim_follows_placement_scale_and_setback() {
    let placement =
        Mat4::translation(17.0, -23.0, 31.0) * Mat4::rotation_y(0.37) * Mat4::rotation_x(0.11);
    for scale in [0.1, 1.0, 100.0] {
        check_rim(scale, placement, 0.5);
    }
}

#[test]
fn a_floor_slot_in_the_setback_is_not_crossed() {
    let t = &mut Topology::new();
    let body = notched_block(t, 1.0);
    // A second cut from the left leaves just 0.5 mm behind the rim over
    // part of its span. The requested setback still fits at both ends.
    let slot = make_box(t, 15.5, 3.0, 30.0).unwrap();
    transform_solid(t, slot, &Mat4::translation(-1.0, 6.0, 0.0)).unwrap();
    let body = boolean(t, BooleanOp::Cut, body, slot).unwrap();
    let rim = rim_between(t, body, 1.0, Mat4::identity(), [5.0, 10.0]);
    let before = remus_io::arena_io::serialize_solids(t, &[body]).unwrap();
    let result = planar_chamfer_with_origins(t, body, &[rim], 1.0);
    assert!(
        matches!(
            result,
            Err(remus_operations::OperationsError::Unsupported { .. })
        ),
        "{result:?}"
    );
    assert_eq!(
        remus_io::arena_io::serialize_solids(t, &[body]).unwrap(),
        before
    );
}

#[test]
fn a_holed_floor_cannot_return_a_twisted_bevel() {
    let t = &mut Topology::new();
    let body = notched_block(t, 1.0);
    let hole = make_box(t, 4.0, 4.0, 30.0).unwrap();
    transform_solid(t, hole, &Mat4::translation(3.0, 3.0, -2.0)).unwrap();
    let body = boolean(t, BooleanOp::Cut, body, hole).unwrap();
    let rim = rim_between(t, body, 1.0, Mat4::identity(), [5.0, 10.0]);
    let result = planar_chamfer_with_origins(t, body, &[rim], 1.0);
    assert!(
        matches!(result, Err(remus_operations::OperationsError::Unsupported { ref reason, .. }) if reason.contains("not coplanar")),
        "{result:?}"
    );
}

// A 4 mm rim with two reflex ends.
fn notched_rim(t: &mut Topology) -> SolidId {
    let block = make_box(t, 20.0, 10.0, 10.0).unwrap();
    let notch = make_box(t, 10.0, 4.0, 30.0).unwrap();
    transform_solid(t, notch, &Mat4::translation(15.0, 3.0, 0.0)).unwrap();
    boolean(t, BooleanOp::Cut, block, notch).unwrap()
}

// The blind pocket opens on the opposite side. Its walls touch neither
// the floor nor the notch.
fn pocket_at_rim(t: &mut Topology, end: f64, y: f64, placement: Mat4) -> (SolidId, EdgeId) {
    let body = notched_rim(t);
    let pocket = make_box(t, end + 1.0, 2.0, 0.2).unwrap();
    transform_solid(t, pocket, &Mat4::translation(-1.0, y, 0.1)).unwrap();
    let body = boolean(t, BooleanOp::Cut, body, pocket).unwrap();
    transform_solid(t, body, &placement).unwrap();
    let rim = rim_between(t, body, 1.0, placement, [3.0, 7.0]);
    (body, rim)
}

#[test]
fn a_pocket_through_the_bevel_interior_needs_the_analytic_cut() {
    let t = &mut Topology::new();
    let (body, rim) = pocket_at_rim(t, 14.8, 4.0, Mat4::identity());
    let before = remus_io::arena_io::serialize_solids(t, &[body]).unwrap();
    let planar = planar_chamfer_with_origins(t, body, &[rim], 1.0);
    assert!(
        matches!(
            planar,
            Err(remus_operations::OperationsError::Unsupported { .. })
        ),
        "{planar:?}"
    );
    assert_eq!(
        remus_io::arena_io::serialize_solids(t, &[body]).unwrap(),
        before
    );

    let result = chamfer_v2(t, body, &[rim], 1.0, 1.0).unwrap();
    assert_eq!(result.engine, BlendEngine::AnalyticCut);
    assert!(validate_solid(t, result.solid).unwrap().is_valid());
    // The 2 mm³ prism overlaps the pocket by 2 × 0.2 × (0.8 - 0.2)
    // = 0.24 mm³. The shared void must only be subtracted once.
    let after = solid_volume(t, result.solid, 0.01).unwrap();
    assert!((after - 1792.32).abs() < 1e-7, "volume {after}");
    let probe = |x, y| {
        classify_point(
            t,
            result.solid,
            Point3::new(x, y, 0.2),
            &ClassifyOptions::default(),
        )
        .unwrap()
    };
    assert_eq!(probe(14.55, 5.0), Outside);
    assert_eq!(probe(14.1, 5.0), Outside);
    assert_eq!(probe(14.1, 3.5), Inside);
}

#[test]
fn a_pocket_just_clear_of_the_bevel_keeps_the_planar_route() {
    let t = &mut Topology::new();
    // At z=0.1 the bevel starts at x=14.1. The pocket stops 0.05 mm
    // short even though its box overlaps the bevel's box.
    let (body, rim) = pocket_at_rim(t, 14.05, 4.0, Mat4::identity());
    let result = chamfer_v2(t, body, &[rim], 1.0, 1.0).unwrap();
    assert_eq!(result.engine, BlendEngine::PlanarBevel);
    assert!(validate_solid(t, result.solid).unwrap().is_valid());
    let after = solid_volume(t, result.solid, 0.01).unwrap();
    assert!((after - 1792.38).abs() < 1e-7, "volume {after}");
    let probe = |x| {
        classify_point(
            t,
            result.solid,
            Point3::new(x, 5.0, 0.2),
            &ClassifyOptions::default(),
        )
        .unwrap()
    };
    assert_eq!(probe(14.0), Outside);
    assert_eq!(probe(14.1), Inside);
    assert_eq!(probe(14.55), Outside);
}

fn pocket_placements() -> [Mat4; 3] {
    [
        Mat4::identity(),
        Mat4::rotation_z(std::f64::consts::FRAC_PI_4),
        Mat4::translation(17.0, -23.0, 31.0) * Mat4::rotation_y(0.37) * Mat4::rotation_z(0.7),
    ]
}

#[test]
fn a_skew_pocket_clears_the_bevel_along_an_edge_pair_axis() {
    use std::f64::consts::{FRAC_PI_4, SQRT_2};

    let t = &mut Topology::new();
    let body = notched_rim(t);
    // At the near end the wedge has x + y - z >= 17. The pocket has
    // x + y <= 17.05 and z >= 0.1. No face normal alone shows the gap.
    let pocket = make_box(t, SQRT_2, 5.0 * SQRT_2, 0.2).unwrap();
    let pose = Mat4::translation(17.05, -2.0, 0.1) * Mat4::rotation_z(FRAC_PI_4);
    transform_solid(t, pocket, &pose).unwrap();
    let body = boolean(t, BooleanOp::Cut, body, pocket).unwrap();
    let rim = rim_between(t, body, 1.0, Mat4::identity(), [3.0, 7.0]);
    let result = chamfer_v2(t, body, &[rim], 1.0, 1.0).unwrap();
    assert_eq!(result.engine, BlendEngine::PlanarBevel);
    assert!(validate_solid(t, result.solid).unwrap().is_valid());
    // Inside the block the pocket has a trapezoidal footprint of area 7.
    let after = solid_volume(t, result.solid, 0.01).unwrap();
    assert!((after - 1796.6).abs() < 1e-7, "volume {after}");
}

#[test]
fn a_pocket_clear_along_the_rim_keeps_both_planar_entry_points() {
    for placement in pocket_placements() {
        // Leave 0.1 mm beyond either end. After rotation the bounding
        // boxes can overlap even though the gap along the rim is unchanged.
        for (y, gap) in [(0.9, 2.95), (7.1, 7.05)] {
            let t = &mut Topology::new();
            let (body, rim) = pocket_at_rim(t, 14.8, y, placement);
            let direct = chamfer(t, body, &[rim], 1.0).unwrap();
            let result = chamfer_v2(t, body, &[rim], 1.0, 1.0).unwrap();
            assert_eq!(result.engine, BlendEngine::PlanarBevel);
            for solid in [direct, result.solid] {
                assert!(validate_solid(t, solid).unwrap().is_valid());
                let after = solid_volume(t, solid, 0.01).unwrap();
                assert!((after - 1792.08).abs() < 1e-7, "volume {after}");
                let probe = |along| {
                    let point = placement.mul_point(Point3::new(14.55, along, 0.2));
                    classify_point(t, solid, point, &ClassifyOptions::default()).unwrap()
                };
                assert_eq!(probe(y + 1.0), Outside);
                assert_eq!(probe(gap), Inside);
                assert_eq!(probe(5.0), Outside);
            }
        }
    }
}

#[test]
fn a_pocket_across_either_rim_end_still_requires_the_analytic_cut() {
    for placement in pocket_placements() {
        for (y, overlap) in [(1.1, 3.05), (6.9, 6.95)] {
            let t = &mut Topology::new();
            let (body, rim) = pocket_at_rim(t, 14.8, y, placement);
            let before = remus_io::arena_io::serialize_solids(t, &[body]).unwrap();
            let direct = chamfer(t, body, &[rim], 1.0);
            assert!(
                matches!(
                    direct,
                    Err(remus_operations::OperationsError::Unsupported { .. })
                ),
                "{direct:?}"
            );
            assert_eq!(
                remus_io::arena_io::serialize_solids(t, &[body]).unwrap(),
                before
            );

            let result = chamfer_v2(t, body, &[rim], 1.0, 1.0).unwrap();
            assert_eq!(result.engine, BlendEngine::AnalyticCut);
            assert!(validate_solid(t, result.solid).unwrap().is_valid());
            // 0.1 mm of overlap along the rim shares 0.1 × 0.2 × 0.6 mm³.
            let after = solid_volume(t, result.solid, 0.01).unwrap();
            assert!((after - 1792.092).abs() < 1e-7, "volume {after}");
            let point = placement.mul_point(Point3::new(14.55, overlap, 0.2));
            assert_eq!(
                classify_point(t, result.solid, point, &ClassifyOptions::default()).unwrap(),
                Outside
            );
        }
    }
}
