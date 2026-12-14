//! #2286: a blind pocket must leave an outward shell at any placement.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_box;
use remus_operations::transform::transform_solid;
use remus_topology::{Topology, explorer::solid_faces};

fn check_pocket(scale: f64, placement: Mat4, mouth_at_top: bool, what: &str) {
    let mut topo = Topology::new();
    let body = make_box(&mut topo, 64.0 * scale, 42.0 * scale, 16.0 * scale).unwrap();
    transform_solid(&mut topo, body, &placement).unwrap();
    let tool = make_box(&mut topo, 23.0 * scale, 19.0 * scale, 6.0 * scale).unwrap();
    let cutter_z = if mouth_at_top { 12.0 } else { -2.0 };
    let cutter = placement * Mat4::translation(18.0 * scale, 10.0 * scale, cutter_z * scale);
    transform_solid(&mut topo, tool, &cutter).unwrap();
    let result = boolean(&mut topo, BooleanOp::Cut, body, tool)
        .unwrap_or_else(|err| panic!("{what}: {err}"));
    let faces = solid_faces(&topo, result).unwrap();
    assert!(
        faces
            .iter()
            .any(|&f| !topo.face(f).unwrap().inner_wires().is_empty()),
        "{what}: expected a face with an inner wire at the pocket mouth"
    );
    let expected = (64.0 * 42.0 * 16.0 - 23.0 * 19.0 * 4.0) * scale.powi(3);
    let measured = solid_volume(&topo, result, 1e-4 * scale).unwrap();
    assert!(
        (measured - expected).abs() <= 1e-9 * expected,
        "{what}: measured {measured}, expected {expected}"
    );
    for (x, y, z, expected) in [
        (25.0, 20.0, 2.0, PointClassification::Outside),
        (25.0, 20.0, 6.0, PointClassification::Inside),
        (8.0, 20.0, 2.0, PointClassification::Inside),
    ] {
        let z = if mouth_at_top { 16.0 - z } else { z };
        let point = placement.mul_point(Point3::new(x * scale, y * scale, z * scale));
        let got = classify_point(&topo, result, point, &ClassifyOptions::default()).unwrap();
        assert_eq!(got, expected, "{what}: probe {point:?}");
    }
}

#[test]
fn blind_pockets_keep_their_orientation_on_either_side_of_the_origin() {
    for z in [0.0, 250.0, 300.0, 800.0, 5000.0] {
        check_pocket(
            1.0,
            Mat4::translation(0.0, 0.0, z),
            false,
            &format!("bottom at {z}"),
        );
    }
    check_pocket(
        1.0,
        Mat4::translation(0.0, 0.0, -800.0),
        true,
        "top at -800",
    );
}

#[test]
fn turned_pockets_keep_their_orientation_at_multiple_scales() {
    for scale in [0.5, 8.0] {
        for distance in [0.0, 5000.0] {
            let distance = distance * scale;
            let placement = Mat4::translation(0.14 * distance, -0.18 * distance, distance)
                * Mat4::rotation_x(0.7)
                * Mat4::rotation_z(-1.1);
            check_pocket(
                scale,
                placement,
                false,
                &format!("turned at {distance}, scale {scale}"),
            );
        }
    }
}
