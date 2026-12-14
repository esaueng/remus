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
    blend_ops::{evolution_from_blend_origins, planar_chamfer_with_origins},
    boolean::{BooleanOp, boolean},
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

fn floor_rim(t: &Topology, body: SolidId, scale: f64, placement: Mat4) -> EdgeId {
    let p = |x, y, z| placement.mul_point(Point3::new(x * scale, y * scale, z * scale));
    let near = |a: Point3, b: Point3| (a - b).length() < 1e-7 * scale;
    solid_edges(t, body)
        .unwrap()
        .into_iter()
        .find(|&id| {
            let edge = t.edge(id).unwrap();
            let a = t.vertex(edge.start()).unwrap().point();
            let b = t.vertex(edge.end()).unwrap().point();
            [5.0, 10.0]
                .into_iter()
                .all(|y| near(a, p(15.0, y, 0.0)) || near(b, p(15.0, y, 0.0)))
        })
        .expect("floor rim of the cut")
}

fn check_rim(scale: f64, placement: Mat4, distance: f64) {
    let t = &mut Topology::new();
    let body = notched_block(t, scale);
    transform_solid(t, body, &placement).unwrap();
    let rim = floor_rim(t, body, scale, placement);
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
    let rim = floor_rim(t, body, 1.0, Mat4::identity());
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
    let rim = floor_rim(t, body, 1.0, Mat4::identity());
    let result = planar_chamfer_with_origins(t, body, &[rim], 1.0);
    assert!(
        matches!(result, Err(remus_operations::OperationsError::Unsupported { ref reason, .. }) if reason.contains("not coplanar")),
        "{result:?}"
    );
}
