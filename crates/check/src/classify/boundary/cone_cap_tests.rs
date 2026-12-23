//! Trim membership on cone faces that hold their apex with no edge reaching
//! it: caps whose one outer loop winds once round the axis, read as the
//! strip between that loop and the apex line by [`pole_cap_loop`].
//!
//! Covered: either winding sense, the lower nappe (where the parameter `v`
//! along the generator is negative), a hole that winds round nothing, and
//! the layouts the cap reading declines (a band between two winding loops,
//! a loop winding twice, a loop crossing the apex line), which keep their
//! earlier reading.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::{PreparedFaceTrim, pole_cap_loop, surface_point_in_face};
use remus_math::surfaces::ConicalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

const HALF_ANGLE: f64 = 0.4;

fn cone() -> ConicalSurface {
    ConicalSurface::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        HALF_ANGLE,
    )
    .unwrap()
}

/// The cone's point at longitude `theta`, height `z` (negative below the
/// apex, on the lower nappe).
fn on_cone(theta: f64, z: f64) -> Point3 {
    let r = z.abs() * HALF_ANGLE.tan();
    Point3::new(r * theta.cos(), r * theta.sin(), z)
}

/// A closed wire of straight edges through `points`.
fn straight_wire(topo: &mut Topology, points: &[Point3]) -> WireId {
    let vertices: Vec<_> = points
        .iter()
        .map(|&p| topo.add_vertex(Vertex::new(p, 1e-7)))
        .collect();
    let edges = (0..vertices.len())
        .map(|i| {
            let next = vertices[(i + 1) % vertices.len()];
            OrientedEdge::new(
                topo.add_edge(Edge::new(vertices[i], next, EdgeCurve::Line)),
                true,
            )
        })
        .collect();
    topo.add_wire(Wire::new(edges, true).unwrap())
}

/// `n` points of the parallel at height `z`, counter-clockwise seen down
/// the axis unless `clockwise`.
#[allow(clippy::cast_precision_loss)]
fn parallel(z: f64, n: usize, clockwise: bool) -> Vec<Point3> {
    let sense = if clockwise { -1.0 } else { 1.0 };
    (0..n)
        .map(|k| on_cone(sense * std::f64::consts::TAU * k as f64 / n as f64 + 0.3, z))
        .collect()
}

fn cone_face(topo: &mut Topology, outer: &[Point3], holes: &[Vec<Point3>]) -> FaceId {
    let outer = straight_wire(topo, outer);
    let holes = holes.iter().map(|hole| straight_wire(topo, hole)).collect();
    topo.add_face(Face::new(outer, holes, FaceSurface::Cone(cone())))
}

/// Every probe answers as expected, one-shot and prepared alike.
fn assert_probes(topo: &Topology, face: FaceId, probes: &[(f64, f64, bool)], what: &str) {
    let prepared = PreparedFaceTrim::new(topo, face).unwrap();
    for &(theta, z, inside) in probes {
        let p = on_cone(theta, z);
        assert_eq!(
            surface_point_in_face(topo, face, p).unwrap(),
            inside,
            "{what}: probe at longitude {theta}, height {z}"
        );
        assert_eq!(
            prepared.contains(p).unwrap(),
            inside,
            "{what}: prepared probe at longitude {theta}, height {z}"
        );
    }
}

/// A cap bounded by a parallel holds every point between it and the apex,
/// at every longitude, whichever way its loop runs, on either nappe.
#[test]
fn cap_holds_every_longitude_between_its_rim_and_the_apex() {
    for (z, what) in [(2.0, "upper nappe"), (-2.0, "lower nappe")] {
        for clockwise in [false, true] {
            let mut topo = Topology::new();
            let face = cone_face(&mut topo, &parallel(z, 24, clockwise), &[]);
            let probes: Vec<(f64, f64, bool)> = [0.0, 0.3, 1.6, 3.1, 3.3, 4.7, 6.2]
                .iter()
                .flat_map(|&theta| {
                    [
                        (theta, 0.05 * z, true),
                        (theta, 0.5 * z, true),
                        (theta, 0.97 * z, true),
                        (theta, 1.5 * z, false),
                        // The other nappe is no part of the cap.
                        (theta, -0.5 * z, false),
                    ]
                })
                .collect();
            assert_probes(
                &topo,
                face,
                &probes,
                &format!("{what}, clockwise {clockwise}"),
            );
        }
    }
}

/// A hole that winds round nothing removes its own patch from the cap and
/// nothing else.
#[test]
fn cap_with_a_hole_winding_round_nothing() {
    for (z, what) in [(2.0, "upper nappe"), (-2.0, "lower nappe")] {
        let mut topo = Topology::new();
        // A quadrilateral about longitude 1, half way down to the apex.
        let hole = vec![
            on_cone(0.7, 0.4 * z),
            on_cone(1.3, 0.4 * z),
            on_cone(1.3, 0.6 * z),
            on_cone(0.7, 0.6 * z),
        ];
        let face = cone_face(&mut topo, &parallel(z, 24, false), &[hole]);
        assert_probes(
            &topo,
            face,
            &[
                (1.0, 0.5 * z, false),
                (0.8, 0.45 * z, false),
                (1.0, 0.3 * z, true),
                (1.0, 0.7 * z, true),
                (0.4, 0.5 * z, true),
                (1.6, 0.5 * z, true),
                (1.0 + std::f64::consts::PI, 0.5 * z, true),
                (1.0, 1.5 * z, false),
            ],
            what,
        );
    }
}

/// The cap reading declines every other layout: a band between two winding
/// loops, a loop winding twice, a loop with samples on both sides of the
/// apex line or on it, and a loop winding round nothing.
#[test]
fn cap_reading_declines_other_layouts() {
    use std::f64::consts::TAU;
    #[allow(clippy::cast_precision_loss)]
    let turn = |v: f64, turns: f64, n: usize| -> Vec<(f64, f64)> {
        (0..n)
            .map(|k| (turns * TAU * k as f64 / n as f64, v))
            .collect()
    };
    let rim = turn(2.0, 1.0, 24);
    assert!(pole_cap_loop(&rim, &[], 0.0).is_some());
    assert!(pole_cap_loop(&turn(-2.0, -1.0, 24), &[], 0.0).is_some());
    // A band: a second loop winding round the axis, as a hole.
    assert!(pole_cap_loop(&rim, &[turn(1.0, 1.0, 24)], 0.0).is_none());
    assert!(pole_cap_loop(&rim, &[turn(1.0, -1.0, 24)], 0.0).is_none());
    // A hole winding round nothing keeps the cap.
    let patch = vec![(0.5, 1.0), (1.0, 1.0), (1.0, 1.5), (0.5, 1.5)];
    assert!(pole_cap_loop(&rim, &[patch], 0.0).is_some());
    // Twice round.
    assert!(pole_cap_loop(&turn(2.0, 2.0, 48), &[], 0.0).is_none());
    // Samples on both nappes, or one on the apex line.
    let mut both = rim.clone();
    both[5].1 = -0.5;
    assert!(pole_cap_loop(&both, &[], 0.0).is_none());
    let mut touching = rim;
    touching[5].1 = 0.0;
    assert!(pole_cap_loop(&touching, &[], 0.0).is_none());
    // A patch winding round nothing is no cap.
    let patch = vec![(0.5, 1.0), (1.0, 1.0), (1.0, 1.5), (0.5, 1.5)];
    assert!(pole_cap_loop(&patch, &[], 0.0).is_none());
}

/// A band between two parallels with no seam takes no cap reading, and it
/// counts as a face that may hold the apex (its outer loop winds round the
/// axis), so the boolean engine takes no exact route with it. (Its trim is
/// left to the reading it had before caps were read, which finds no point
/// of such a band on the face.)
#[test]
fn seamless_band_between_two_parallels_is_not_a_cap() {
    for (z, what) in [(2.0, "upper nappe"), (-2.0, "lower nappe")] {
        let mut topo = Topology::new();
        let face = cone_face(
            &mut topo,
            &parallel(z, 24, false),
            &[parallel(0.5 * z, 24, true)],
        );
        assert!(
            crate::util::cone_face_may_hold_apex(&topo, face).unwrap(),
            "{what}"
        );
    }
}
