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
