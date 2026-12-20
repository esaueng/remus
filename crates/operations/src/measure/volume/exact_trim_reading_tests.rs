//! The volume guard reads every exact-trim cylinder face at two (or three)
//! Gauss orders, and its boundary reading does not depend on the order, so
//! the orders share one reading within the measurement. The volume is bit
//! for bit the one each order reading the face afresh gives.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use super::*;
use remus_math::mat::Mat4;
use remus_topology::explorer::solid_edges;

/// Both readings, the shared one and the one with every order reading
/// afresh, bit for bit, and the shared one's value.
fn shared_and_fresh_agree(topo: &Topology, solid: SolidId, label: &str) -> f64 {
    let shared = qualified_face_integral_volume(topo, solid)
        .unwrap()
        .unwrap_or_else(|| panic!("{label}: the face integrals declined"));
    let fresh = read_face_integral_volume(topo, solid).unwrap().unwrap();
    assert_eq!(
        shared.to_bits(),
        fresh.to_bits(),
        "{label}: {shared} != {fresh}"
    );
    shared
}

/// A 20 × 10 × 8 box with all twelve edges rounded r 2: twelve exact-trim
/// cylinder bands and eight ball corners, Steiner's volume.
#[test]
fn a_box_rounded_on_every_edge_reads_as_afresh() {
    let (a, b, c, r) = (20.0, 10.0, 8.0, 2.0);
    for offset in [0.0, 1e4] {
        let mut topo = Topology::new();
        let block = crate::primitives::make_box(&mut topo, a, b, c).unwrap();
        crate::transform::transform_solid(
            &mut topo,
            block,
            &Mat4::translation(offset, -offset, 0.5 * offset),
        )
        .unwrap();
        let edges = solid_edges(&topo, block).unwrap();
        let rounded = crate::blend_ops::fillet_cascade(&mut topo, block, &edges, r)
            .unwrap()
            .solid;
        let volume = shared_and_fresh_agree(&topo, rounded, &format!("offset {offset}"));
        let (ai, bi, ci) = (a - 2.0 * r, b - 2.0 * r, c - 2.0 * r);
        let steiner = ai * bi * ci
            + 2.0 * r * (ai * bi + bi * ci + ai * ci)
            + PI * r * r * (ai + bi + ci)
            + 4.0 / 3.0 * PI * r.powi(3);
        assert!(
            (volume - steiner).abs() <= 1e-9 * steiner,
            "offset {offset}: {volume} against {steiner}"
        );
    }
}

/// Cylinder walls trimmed by circles, lines and an ellipse: a block with a
/// bore through it, and a cylinder cut by a tilted plane.
#[test]
fn bores_and_oblique_rims_read_as_afresh() {
    let mut topo = Topology::new();
    let block = crate::primitives::make_box(&mut topo, 30.0, 20.0, 10.0).unwrap();
    let drill = crate::primitives::make_cylinder(&mut topo, 5.0, 12.0).unwrap();
    crate::transform::transform_solid(&mut topo, drill, &Mat4::translation(15.0, 10.0, -1.0))
        .unwrap();
    let bored =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, block, drill).unwrap();
    let volume = shared_and_fresh_agree(&topo, bored, "bored block");
    let expected = 6000.0 - PI * 25.0 * 10.0;
    assert!(
        (volume - expected).abs() <= 1e-9 * expected,
        "{volume} against {expected}"
    );

    let mut topo = Topology::new();
    let (radius, height, pivot, tilt) = (2.0, 10.0, 6.0, 0.35_f64);
    let cylinder = crate::primitives::make_cylinder(&mut topo, radius, height).unwrap();
    let cutter = crate::primitives::make_box(&mut topo, 40.0, 40.0, 40.0).unwrap();
    for step in [
        Mat4::translation(-20.0, -20.0, 0.0),
        Mat4::rotation_x(tilt),
        Mat4::translation(0.0, 0.0, pivot),
    ] {
        crate::transform::transform_solid(&mut topo, cutter, &step).unwrap();
    }
    let cut = crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, cylinder, cutter)
        .unwrap();
    let volume = shared_and_fresh_agree(&topo, cut, "oblique cut");
    // The plane passes through the axis at `pivot`: the volume below it.
    let expected = PI * radius * radius * pivot;
    assert!(
        (volume - expected).abs() <= 1e-9 * expected,
        "{volume} against {expected}"
    );
}
