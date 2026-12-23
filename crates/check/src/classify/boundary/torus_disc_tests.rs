//! A tiny patch straddling either angular cut of the chart. The end of
//! the last span is the only corner a uniform parameter grid can see.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::{PreparedFaceTrim, surface_point_in_face};
use remus_math::nurbs::NurbsCurve;
use remus_math::surfaces::ToroidalSurface;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};
use std::f64::consts::PI;

#[test]
fn narrow_knot_intervals_cross_both_seams() {
    let torus = ToroidalSurface::new(Point3::new(0., 0., 0.), 4., 1.).unwrap();
    // Both parallel and meridian chords stay within the edge tolerance.
    let d = 1e-4;
    for u in [0., PI] {
        for v in [0., PI] {
            let point = |x: f64, y: f64| torus.evaluate(u + x * d, v + y * d);
            let corner = point(-1., -1.);
            let mut topo = Topology::new();
            let vertex = topo.add_vertex(Vertex::new(corner, 1e-7));
            let curve = NurbsCurve::new(
                1,
                vec![2., 2., 2.000_001, 2.000_002, 2.000_003, 5., 5.],
                vec![
                    corner,
                    point(1., -1.),
                    point(1., 1.),
                    point(-1., 1.),
                    corner,
                ],
                vec![1., 2., 1., 3., 1.],
            )
            .unwrap();
            let narrow = curve.evaluate(2.000_000_45);
            let mut edge = Edge::new(vertex, vertex, EdgeCurve::NurbsCurve(curve));
            edge.set_trim(Some((2., 5.)));
            let edge = topo.add_edge(edge);
            for reverse in [true, false] {
                let wire =
                    topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, reverse)], true).unwrap());
                let mut face = Face::new(wire, vec![], FaceSurface::Torus(torus.clone()));
                face.set_reversed(reverse);
                let id = topo.add_face(face);
                let trim = PreparedFaceTrim::new(&topo, id).unwrap();
                for (x, y, want) in [
                    (0., 0., true),
                    (-0.99, 0., true),
                    (0., 1.01, false),
                    (1.01, 0., false),
                    (0., -0.99, true),
                ] {
                    let q = point(x, y);
                    assert_eq!(trim.contains(q).unwrap(), want);
                    assert_eq!(surface_point_in_face(&topo, id, q).unwrap(), want);
                }
                // An unresolved contact is never a vote for either side.
                assert!(trim.contains(corner).is_err());
                assert!(surface_point_in_face(&topo, id, corner).is_err());
                // The first span is too short for a uniform parameter
                // search. A physical witness on it still counts.
                for q in [corner, narrow] {
                    assert!(crate::classify::is_on_boundary(&topo, &[id], q, 1e-7).unwrap());
                    let (distance, _) = crate::distance::point_to_face(&topo, q, id)
                        .unwrap()
                        .unwrap();
                    assert!(distance < 1e-7);
                }
                // The edge tolerance alone cannot justify an answer. This
                // point lies 2e-8 beyond the corner in model units.
                let beyond = point(-1., -1.0002);
                assert!(trim.contains(beyond).is_err());
                assert!(crate::classify::is_on_boundary(&topo, &[id], beyond, 1e-10).is_err());
                let options = crate::distance::DistanceOptions {
                    projection_tolerance: 1e-10,
                };
                assert!(
                    crate::distance::point_to_face_with_options(&topo, beyond, id, options)
                        .is_err()
                );
            }
        }
    }
}

#[test]
fn a_single_winding_circle_cannot_bound_a_disc() {
    use remus_geometry::convert::circle_to_nurbs;
    use remus_math::curves::Circle3D;
    use remus_math::vec::Vec3;
    use std::f64::consts::TAU;

    let origin = Point3::new(0., 0., 0.);
    let torus = ToroidalSurface::new(origin, 4., 1.).unwrap();
    for circle in [
        Circle3D::new(origin, Vec3::new(0., 0., 1.), 5.).unwrap(),
        Circle3D::new(Point3::new(4., 0., 0.), Vec3::new(0., 1., 0.), 1.).unwrap(),
    ] {
        let mut topo = Topology::new();
        let vertex = topo.add_vertex(Vertex::new(circle.evaluate(0.), 1e-7));
        let spline = circle_to_nurbs(&circle, 0., TAU).unwrap();
        let domain = spline.domain();
        let mut edge = Edge::new(vertex, vertex, EdgeCurve::NurbsCurve(spline));
        edge.set_trim(Some(domain));
        let edge = topo.add_edge(edge);
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
        let id = topo.add_face(Face::new(wire, vec![], FaceSurface::Torus(torus.clone())));
        let point = torus.evaluate(1., 1.);
        assert!(surface_point_in_face(&topo, id, point).is_err());
        assert!(
            PreparedFaceTrim::new(&topo, id)
                .unwrap()
                .contains(point)
                .is_err()
        );
    }
}

#[test]
fn unclamped_periodic_disc_checks_the_actual_endpoints() {
    use std::f64::consts::TAU;

    let t = ToroidalSurface::new(Point3::new(0., 0., 0.), 4., 1.).unwrap();
    // Simple knots and doubled knots with an empty span at either end.
    for (step, phase, broken) in [(1, 0, false), (2, 0, false), (2, 1, false), (1, 0, true)] {
        // Wrap three poles of a uniform cubic. Neither end pole lies
        // at the closure. Moving the last one opens the actual curve.
        let mut poles: Vec<_> = (0..67)
            .map(|i| {
                let a = TAU * f64::from(i % 64) / 64.;
                t.evaluate(0.3 * a.cos(), 0.3 * a.sin())
            })
            .collect();
        if broken {
            poles[66] = poles[12];
        }
        let curve = NurbsCurve::new(
            3,
            (0..71).map(|i| f64::from((i + phase) / step)).collect(),
            poles,
            vec![1.; 67],
        )
        .unwrap();
        let (lo, hi) = curve.domain();
        let start = curve.evaluate(lo);
        assert_eq!((start - curve.evaluate(hi)).length() > 1e-7, broken);
        let mut topo = Topology::new();
        let vertex = topo.add_vertex(Vertex::new(start, 1e-7));
        let mut edge = Edge::new(vertex, vertex, EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some((lo, hi)));
        let edge = topo.add_edge(edge);
        for forward in [false, true] {
            let wire =
                topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, forward)], true).unwrap());
            let id = topo.add_face(Face::new(wire, vec![], FaceSurface::Torus(t.clone())));
            let trim = PreparedFaceTrim::new(&topo, id).unwrap();
            for (q, expected) in [(t.evaluate(0., 0.), true), (t.evaluate(2., 2.), false)] {
                for result in [trim.contains(q), surface_point_in_face(&topo, id, q)] {
                    if broken {
                        assert!(result.is_err());
                    } else {
                        assert_eq!(result.unwrap(), expected);
                    }
                }
            }
        }
    }
}

// Exercise a single trimmed face through the boundary pre-check and
// distance APIs. The shell only collects the face. No parity vote on an
// open shell can establish containment.
fn check_contact(torus: &ToroidalSurface, curve: NurbsCurve, tol: f64, accepted: bool) {
    use crate::classify::{PreparedSolid, is_point_on_boundary};
    use crate::distance::{DistanceOptions, point_to_face_with_options};
    use remus_topology::{shell::Shell, solid::Solid};

    let q = torus.evaluate(0., 0.);
    let mut topo = Topology::new();
    let vertex = topo.add_vertex(Vertex::new(curve.control_points()[0], 1e-7));
    let domain = curve.domain();
    let mut edge = Edge::new(vertex, vertex, EdgeCurve::NurbsCurve(curve));
    edge.set_trim(Some(domain));
    let edge = topo.add_edge(edge);
    for forward in [true, false] {
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, forward)], true).unwrap());
        let id = topo.add_face(Face::new(wire, vec![], FaceSurface::Torus(torus.clone())));
        let shell = topo.add_shell(Shell::new(vec![id]).unwrap());
        let solid = topo.add_solid(Solid::new(shell, vec![]));
        assert!(surface_point_in_face(&topo, id, q).is_err());
        let one_shot = is_point_on_boundary(&topo, solid, q, tol);
        let prepared =
            PreparedSolid::prepare(&topo, solid).and_then(|s| s.is_point_on_boundary(q, tol));
        let options = DistanceOptions {
            projection_tolerance: tol,
        };
        let distance = point_to_face_with_options(&topo, q, id, options);
        if accepted {
            assert!(one_shot.unwrap());
            assert!(prepared.unwrap());
            let (d, witness) = distance.unwrap().unwrap();
            assert!(d < tol && (witness - q).length() < tol);
        } else {
            assert!(one_shot.is_err(), "{one_shot:?}");
            assert!(prepared.is_err(), "{prepared:?}");
            assert!(distance.is_err(), "{distance:?}");
        }
    }
}

#[test]
fn a_world_midpoint_that_rounds_onto_the_query_is_not_proof_of_contact() {
    let tol = 1e-9;
    for (centre, spacing, accepted) in [
        (0., 2_f64.powi(-32), true),
        (2_f64.powi(20), 2_f64.powi(-32), true),
        (2_f64.powi(30), 2_f64.powi(-22), false),
    ] {
        let t = ToroidalSurface::new(Point3::new(centre, centre, centre), 4., 1.).unwrap();
        let q = t.evaluate(0., 0.);
        let start = t.evaluate(0.0002, 0.);
        let poles = vec![
            start,
            Point3::new(q.x(), centre + spacing, centre),
            Point3::new(q.x(), centre, centre + spacing),
            t.evaluate(0., 0.0002),
            t.evaluate(0.0002, 0.0002),
            start,
        ];
        // Relative y + z >= spacing on every segment. The midpoint of
        // the second segment attains the lower bound spacing / sqrt(2).
        for p in &poles {
            let d = *p - q;
            assert!(d.y() + d.z() >= spacing);
        }
        assert_eq!(spacing / std::f64::consts::SQRT_2 < tol, accepted);
        let curve =
            NurbsCurve::new(1, vec![0., 0., 1., 2., 3., 4., 5., 5.], poles, vec![1.; 6]).unwrap();
        check_contact(&t, curve, tol, accepted);
    }
}

#[test]
fn contact_on_a_tiny_span_requires_a_normal_width_and_reciprocal() {
    let t = ToroidalSurface::new(Point3::new(0., 0., 0.), 4., 1.).unwrap();
    let start = t.evaluate(-0.0002, 0.0002);
    let poles = vec![
        start,
        t.evaluate(-1e-4, 0.),
        t.evaluate(1e-4, 0.),
        t.evaluate(0.0002, 0.0002),
        t.evaluate(0., 0.0003),
        start,
    ];
    // The segment passes within 2.51e-8 of the query regardless of
    // parametrization. The basis recurrence overflows on 1e-310.
    for width in [1e-310, f64::MIN_POSITIVE, 1e-300, 1e-180, 1e-60] {
        let curve = NurbsCurve::new(
            1,
            vec![-1., -1., 0., width, 1., 2., 3., 3.],
            poles.clone(),
            vec![1.; 6],
        )
        .unwrap();
        check_contact(&t, curve, 1e-7, width.is_normal());
    }
}
