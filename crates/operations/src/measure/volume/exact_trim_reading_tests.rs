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
    let fresh = read_face_integral_volume(topo, solid, None)
        .unwrap()
        .unwrap();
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

/// The volume guard reads each rounded face at two orders and keeps what
/// does not depend on the order. A box rounded on every edge (eight ball
/// corners), on its four upright edges, and on one edge, at radii 2 and 1,
/// placed far out and scaled, keeps its rounds and reads its closed-form
/// volume, the same on every later read.
#[test]
fn rounded_box_volumes_read_their_closed_form() {
    use crate::blend_ops::fillet_cascade_mitered;
    use crate::primitives::make_box;
    use crate::transform::transform_solid;
    use std::f64::consts::FRAC_PI_4;

    type Pick = fn(Point3, Point3) -> bool;
    let run = |r: f64| (1. - FRAC_PI_4) * r * r;

    let (a, b, c) = (20., 10., 8.);
    // Every edge: the box shrunk by `r`, grown back by `r` (slabs on the
    // faces, quarter cylinders on the edges, eighth balls at the corners).
    let all = |r: f64| {
        let (x, y, z) = (a - 2. * r, b - 2. * r, c - 2. * r);
        x * y * z
            + 2. * r * (x * y + y * z + x * z)
            + PI * r * r * (x + y + z)
            + 4. / 3. * PI * r.powi(3)
    };
    let upright = |r: f64| a * b * c - 4. * run(r) * c;
    let single = |r: f64| a * b * c - run(r) * a;
    let picks: [(&str, Pick); 3] = [
        ("all", |_, _| true),
        ("upright", |p, q| {
            (p.x() - q.x()).abs() < 1e-6 && (p.y() - q.y()).abs() < 1e-6
        }),
        // The edge along x at y = z = 0.
        ("single", |p, q| {
            (p.y() - q.y()).abs() < 1e-6
                && (p.z() - q.z()).abs() < 1e-6
                && p.y().abs() < 1e-6
                && p.z().abs() < 1e-6
        }),
    ];
    for r in [2., 1.] {
        for (name, pick) in picks {
            for (scale, shift) in [(1., 0.), (1., 1e3), (0.01, 0.), (100., -5e4)] {
                let case = format!("{name} R{r} scale {scale} shift {shift}");
                let mut t = Topology::new();
                let body = make_box(&mut t, a, b, c).unwrap();
                let edges: Vec<_> = solid_edges(&t, body)
                    .unwrap()
                    .into_iter()
                    .filter(|&id| {
                        let e = t.edge(id).unwrap();
                        let p = t.vertex(e.start()).unwrap().point();
                        let q = t.vertex(e.end()).unwrap().point();
                        pick(p, q)
                    })
                    .collect();
                assert_eq!(
                    edges.len(),
                    match name {
                        "all" => 12,
                        "upright" => 4,
                        _ => 1,
                    },
                    "{case}"
                );
                let frame =
                    Mat4::translation(shift, 2. * shift, -shift) * Mat4::scale(scale, scale, scale);
                transform_solid(&mut t, body, &frame).unwrap();
                let result = fillet_cascade_mitered(&mut t, body, &edges, r * scale).unwrap();
                assert!(!result.is_partial, "{case}");
                let want = match name {
                    "all" => all(r),
                    "upright" => upright(r),
                    _ => single(r),
                } * scale.powi(3);
                let shared = shared_and_fresh_agree(&t, result.solid, &case);
                let first = solid_volume(&t, result.solid, 0.1 * scale).unwrap();
                assert!(
                    ((first - want) / want).abs() < 1e-9,
                    "{case}: {first} vs {want}"
                );
                // The public query may use a different analytic sum. Compare
                // each sum to the formula, and compare the same integral
                // with and without reuse bit for bit in shared_and_fresh_agree.
                assert!(
                    ((shared - want) / want).abs() < 1e-9,
                    "{case}: integral {shared} vs {want}"
                );
                let again = solid_volume(&t, result.solid, 0.1 * scale).unwrap();
                assert_eq!(again.to_bits(), first.to_bits(), "{case}");
            }
        }
    }
}
