//! Balls in corners of three rounds: filling the inside corner of a notch or
//! a pocket, and at the corners of a prism whose edges are barely long enough
//! for them (conformance families `inside-corner-of-a-notch` and
//! `prism-all-edges`). Every volume is a closed form.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, missing_docs)]

use std::f64::consts::PI;

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::classify::{PointClassification, classify_points};
use remus_operations::extrude::extrude;
use remus_operations::measure::mass_properties;
use remus_operations::primitives::make_box;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::{rotation_degrees, transform_solid};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::builder::make_polygon_wire;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::solid_edges;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;

fn placements(scale: f64) -> [(Mat4, f64); 3] {
    let zero = Point3::new(0.0, 0.0, 0.0);
    let turn = rotation_degrees(Vec3::new(1.0, 2.0, 3.0), 37.0, zero).unwrap();
    let out = Mat4::translation(1e4 * scale, -7e3 * scale, 4e3 * scale);
    [
        (Mat4::identity(), 1e-10),
        (turn * Mat4::scale(-1.0, 1.0, 1.0), 1e-10),
        (out * turn, 1e-8),
    ]
}

/// Round `edges` and hold the result to `expected`, `probes` to their side.
fn check(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
    (scale, to, loose): (f64, Mat4, f64),
    (expected, probes): (f64, &[(Point3, bool)]),
    label: &str,
) {
    transform_solid(topo, solid, &to).unwrap();
    let result = fillet_cascade(topo, solid, edges, radius * scale)
        .unwrap_or_else(|e| panic!("{label}: {e}"));
    let options = remus_check::validate::ValidateOptions::default();
    let strict = remus_check::validate::validate_solid(topo, result.solid, &options).unwrap();
    assert!(strict.is_valid(), "{label}: {:?}", strict.issues);
    let report = validate_solid(topo, result.solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let mesh = tessellate_solid(topo, result.solid, 0.01 * scale).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{label}");
    assert_eq!(non_manifold_edge_count(&mesh), 0, "{label}");
    let volume = mass_properties(topo, result.solid).unwrap().mass;
    let expected = expected * scale.powi(3);
    assert!(
        (volume - expected).abs() <= loose * expected,
        "{label}: volume {volume} against {expected}"
    );
    let at: Vec<Point3> = probes
        .iter()
        .map(|(p, _)| to.mul_point(Point3::new(p.x() * scale, p.y() * scale, p.z() * scale)))
        .collect();
    let read = classify_points(topo, result.solid, &at, 1e-3 * scale, 1e-9).unwrap();
    for (read, (p, held)) in read.iter().zip(probes) {
        let want = if *held {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        assert_eq!(*read, want, "{label}: {p:?}");
    }
}

fn block(topo: &mut Topology, low: [f64; 3], high: [f64; 3], scale: f64) -> SolidId {
    let size = [0, 1, 2].map(|i| (high[i] - low[i]) * scale);
    let block = make_box(topo, size[0], size[1], size[2]).unwrap();
    let to = Mat4::translation(low[0] * scale, low[1] * scale, low[2] * scale);
    transform_solid(topo, block, &to).unwrap();
    block
}

/// Every edge with both ends in the closed box `low..high`.
fn edges_in(
    topo: &Topology,
    solid: SolidId,
    low: [f64; 3],
    high: [f64; 3],
    scale: f64,
) -> Vec<EdgeId> {
    let held = |p: Point3| {
        [p.x(), p.y(), p.z()]
            .iter()
            .enumerate()
            .all(|(i, x)| *x > (low[i] - 1e-3) * scale && *x < (high[i] + 1e-3) * scale)
    };
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let edge = topo.edge(edge).unwrap();
            [edge.start(), edge.end()]
                .iter()
                .all(|&v| held(topo.vertex(v).unwrap().point()))
        })
        .collect()
}

/// A notch cut from a block's corner: its three inside edges meet at a point,
/// where the ball fills all but an octant of itself.
#[test]
fn a_ball_fills_the_inside_corner_of_a_notch() {
    let [a, b, c] = [5.0, 4.0, 3.0];
    for scale in [1e-2, 1.0, 1e2] {
        for radius in [0.3, 1.0, 2.7] {
            for how in placements(scale) {
                let mut topo = Topology::new();
                let body = block(&mut topo, [-6.0; 3], [a, b, c], scale);
                let bit = block(&mut topo, [0.0; 3], [a + 1.0, b + 1.0, c + 1.0], scale);
                let solid = boolean(&mut topo, BooleanOp::Cut, body, bit).unwrap();
                let edges: Vec<EdgeId> = edges_in(&topo, solid, [0.0; 3], [a, b, c], scale)
                    .into_iter()
                    .filter(|&edge| {
                        let edge = topo.edge(edge).unwrap();
                        [edge.start(), edge.end()].iter().any(|&v| {
                            let p = topo.vertex(v).unwrap().point();
                            (p - Point3::new(0.0, 0.0, 0.0)).length() < 1e-3 * scale
                        })
                    })
                    .collect();
                assert_eq!(edges.len(), 3);
                let whole = (a + 6.0) * (b + 6.0) * (c + 6.0) - a * b * c;
                let along = a + b + c - 3.0 * radius;
                let filled =
                    (1.0 - PI / 4.0) * radius * radius * along + (1.0 - PI / 6.0) * radius.powi(3);
                // Either side of the ball on the way into the corner.
                let on = radius * (1.0 - 1.0 / 3.0_f64.sqrt());
                let probe = |s: f64| Point3::new(s * on, s * on, s * on);
                check(
                    &mut topo,
                    solid,
                    &edges,
                    radius,
                    (scale, how.0, how.1),
                    (whole + filled, &[(probe(0.9), true), (probe(1.1), false)]),
                    &format!("notch {radius} at {scale}"),
                );
            }
        }
    }
}

/// Every inside edge of a pocket: four such corners at once.
#[test]
fn balls_fill_the_corners_of_a_pocket() {
    let (a, b, h) = (6.0, 4.0, 3.0);
    for radius in [0.4, 1.5, 1.9] {
        for how in placements(1.0) {
            let mut topo = Topology::new();
            let body = block(&mut topo, [-3.0; 3], [a + 3.0, b + 3.0, h], 1.0);
            let bit = block(&mut topo, [0.0; 3], [a, b, h + 1.0], 1.0);
            let solid = boolean(&mut topo, BooleanOp::Cut, body, bit).unwrap();
            // All but the four edges of its mouth.
            let mouth = edges_in(&topo, solid, [0.0, 0.0, h], [a, b, h], 1.0);
            let mut edges = edges_in(&topo, solid, [0.0; 3], [a, b, h], 1.0);
            edges.retain(|edge| !mouth.contains(edge));
            assert_eq!(edges.len(), 8);
            let whole = (a + 6.0) * (b + 6.0) * (h + 3.0) - a * b * h;
            let along = 2.0 * (a + b - 4.0 * radius) + 4.0 * (h - radius);
            let filled = (1.0 - PI / 4.0) * radius * radius * along
                + 4.0 * (1.0 - PI / 6.0) * radius.powi(3);
            check(
                &mut topo,
                solid,
                &edges,
                radius,
                (1.0, how.0, how.1),
                (whole + filled, &[]),
                &format!("pocket {radius}"),
            );
        }
    }
}

/// Every edge of a prism whose base turns sharply, or so gently that a wall is
/// narrower than two radii: how far a ball stands along an edge follows from
/// the angles it stands between, and an edge need only be long enough for
/// that. The rest is the prism moved in by
/// the radius with a ball swept over it (Steiner's formula).
#[test]
fn balls_at_the_corners_of_a_prism_need_no_more_than_their_own_room() {
    let triangle = [(0.0, 0.0), (8.0, 0.0), (0.0, 6.0)];
    let slim = [(0.0, 0.0), (9.0, 0.0), (4.5, 5.0)];
    let hexagon = [
        (4.0, 0.0),
        (2.0, 3.4),
        (-2.0, 3.4),
        (-4.0, 0.0),
        (-2.0, -3.4),
        (2.0, -3.4),
    ];
    let kite = [(0.0, 0.0), (6.0, -2.0), (8.0, 0.0), (6.0, 2.0)];
    for (base, h, radii) in [
        (&triangle[..], 5.0, &[0.5, 1.5, 1.8][..]),
        (&slim, 4.0, &[0.5, 1.2, 1.6]),
        (&kite, 4.0, &[0.4, 0.9, 1.2]),
        (&hexagon, 7.0, &[1.0, 2.2, 3.0]),
    ] {
        for &r in radii {
            for how in placements(1.0) {
                let mut topo = Topology::new();
                let points: Vec<Point3> =
                    base.iter().map(|&(x, y)| Point3::new(x, y, 0.0)).collect();
                let up = Vec3::new(0.0, 0.0, 1.0);
                let wire = make_polygon_wire(&mut topo, &points, 1e-7).unwrap();
                let plane = FaceSurface::Plane { normal: up, d: 0.0 };
                let face = topo.add_face(Face::new(wire, Vec::new(), plane));
                let solid = extrude(&mut topo, face, up, h).unwrap();
                let edges = solid_edges(&topo, solid).unwrap();
                // The base moved in: each edge loses `r cot(half its corner)`
                // at either end.
                let count = base.len();
                let edge = |i: usize| {
                    let (a, b) = (base[i % count], base[(i + 1) % count]);
                    (b.0 - a.0, b.1 - a.1)
                };
                let turns: Vec<f64> = (0..count)
                    .map(|i| {
                        let (u, v) = (edge(i + count - 1), edge(i));
                        (u.0 * v.1 - u.1 * v.0).atan2(u.0 * v.0 + u.1 * v.1)
                    })
                    .collect();
                let loss = |i: usize| r * (0.5 * turns[i % count]).tan();
                let around: f64 = (0..count)
                    .map(|i| edge(i).0.hypot(edge(i).1) - loss(i) - loss(i + 1))
                    .sum();
                let full: f64 = (0..count)
                    .map(|i| {
                        let (a, b) = (base[i], base[(i + 1) % count]);
                        0.5 * (a.0 * b.1 - a.1 * b.0)
                    })
                    .sum();
                let whole: f64 = (0..count).map(|i| edge(i).0.hypot(edge(i).1)).sum();
                let area = full - 0.5 * r * (whole + around);
                let tall = h - 2.0 * r;
                let expected = area * tall
                    + r * (2.0 * area + around * tall)
                    + 0.5 * r * r * (2.0 * around * PI / 2.0 + tall * 2.0 * PI)
                    + 4.0 / 3.0 * PI * r.powi(3);
                check(
                    &mut topo,
                    solid,
                    &edges,
                    r,
                    (1.0, how.0, how.1),
                    (expected, &[]),
                    &format!("prism of {count} by {r}"),
                );
            }
        }
    }
}
