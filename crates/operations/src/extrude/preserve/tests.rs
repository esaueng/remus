//! Carrier and orientation checks for the planar curve-preserving extrusion.
#![allow(clippy::unwrap_used)]

use super::*;
use remus_math::nurbs::NurbsCurve;
use remus_math::vec::Point3;
use remus_topology::{
    builder::make_circle_edge,
    edge::Edge,
    explorer::solid_faces,
    vertex::Vertex,
    wire::{OrientedEdge, Wire, WireId},
};
use std::f64::consts::{FRAC_1_SQRT_2, PI};

const Z: Vec3 = Vec3::new(0., 0., 1.);

fn p(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.)
}

fn ring(t: &mut Topology, r: f64) -> WireId {
    let e = make_circle_edge(t, p(0., 0.), Z, r, 1e-9).unwrap();
    t.add_wire(Wire::new(vec![OrientedEdge::new(e, true)], true).unwrap())
}

fn planar(t: &mut Topology, outer: WireId, holes: Vec<WireId>) -> FaceId {
    t.add_face(Face::new(
        outer,
        holes,
        FaceSurface::Plane { normal: Z, d: 0. },
    ))
}

fn sector(t: &mut Topology, c: &NurbsCurve, hole: bool) -> WireId {
    let a = t.add_vertex(Vertex::new(p(1., 0.), 1e-9));
    let b = t.add_vertex(Vertex::new(p(0., 1.), 1e-9));
    let o = t.add_vertex(Vertex::new(p(0., 0.), 1e-9));
    let mut arc = Edge::new(a, b, EdgeCurve::NurbsCurve(c.clone()));
    arc.set_trim(Some(c.domain()));
    let mut edges = vec![
        OrientedEdge::new(t.add_edge(arc), !hole),
        OrientedEdge::new(t.add_edge(Edge::new(b, o, EdgeCurve::Line)), !hole),
        OrientedEdge::new(t.add_edge(Edge::new(o, a, EdgeCurve::Line)), !hole),
    ];
    if hole {
        edges.reverse();
    }
    t.add_wire(Wire::new(edges, true).unwrap())
}

#[test]
fn nearly_linear_and_nearly_circular_spans_keep_their_poles_and_weights() {
    for (apex, w) in [(1., FRAC_1_SQRT_2 + 1e-8), (0.5 + 1e-8, 1.)] {
        let curve = NurbsCurve::new(
            2,
            vec![2., 2., 2., 4., 4., 4.],
            vec![p(1., 0.), p(apex, apex), p(0., 1.)],
            vec![1., w, 1.],
        )
        .unwrap();
        for hole in [false, true] {
            let mut t = Topology::new();
            let wire = sector(&mut t, &curve, hole);
            let face = if hole {
                let outer = ring(&mut t, 3.);
                planar(&mut t, outer, vec![wire])
            } else {
                planar(&mut t, wire, vec![])
            };
            let solid = extrude_preserving_curves(&mut t, face, Z, 2.).unwrap();
            let mut walls = 0;
            let mut cylinders = 0;
            let mut unexpected = 0;
            for id in solid_faces(&t, solid).unwrap() {
                let wall = t.face(id).unwrap();
                match wall.surface() {
                    FaceSurface::Nurbs(s) => {
                        walls += 1;
                        assert_eq!(s.degree_v(), curve.degree());
                        assert_eq!(s.knots_v(), curve.knots());
                        assert_eq!(s.weights()[0], curve.weights());
                        assert_eq!(s.weights()[1], curve.weights());
                        assert_eq!(s.control_points()[0], curve.control_points());
                        for (&base, &top) in
                            s.control_points()[0].iter().zip(&s.control_points()[1])
                        {
                            assert_eq!(base + Z * 2., top);
                        }
                        assert_eq!(wall.is_reversed(), !hole);
                    }
                    FaceSurface::Cylinder(_) => cylinders += 1,
                    FaceSurface::Plane { .. } => {}
                    FaceSurface::Sphere(_) | FaceSurface::Cone(_) | FaceSurface::Torus(_) => {
                        unexpected += 1;
                    }
                }
            }
            assert_eq!((walls, cylinders, unexpected), (1, usize::from(hole), 0));
            let edge = t.wire(wire).unwrap().edges()[if hole { 2 } else { 0 }].edge();
            assert!(
                matches!(t.edge(edge).unwrap().curve(), EdgeCurve::NurbsCurve(c) if c == &curve)
            );
        }
    }
}

#[test]
fn integrated_quarter_cylinder_area_is_independent_of_chord_deflection() {
    let mut t = Topology::new();
    let quarter = NurbsCurve::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![p(1., 0.), p(1., 1.), p(0., 1.)],
        vec![1., FRAC_1_SQRT_2, 1.],
    )
    .unwrap();
    let wire = sector(&mut t, &quarter, false);
    let face = planar(&mut t, wire, vec![]);
    let solid = extrude_preserving_curves(&mut t, face, Z, 2.).unwrap();
    for deflection in [0.1, 1e-5] {
        let area = crate::measure::solid_area_with_ruled_walls(&t, solid, deflection).unwrap();
        assert!((area - (4. + 1.5 * PI)).abs() < 1e-8, "{area}");
    }
}

#[test]
fn full_analytic_circles_stay_unsplit_on_both_wires() {
    let mut t = Topology::new();
    let outer = ring(&mut t, 3.);
    let hole = ring(&mut t, 1.);
    let face = planar(&mut t, outer, vec![hole]);
    let solid = extrude_preserving_curves(&mut t, face, Z, 2.).unwrap();
    assert_eq!(solid_faces(&t, solid).unwrap().len(), 4);
    let volume = crate::measure::mass_properties(&t, solid).unwrap().mass;
    assert!((volume - 16. * PI).abs() < 1e-10);
}

#[test]
fn closed_spline_on_either_wire_refuses_before_chordal_split() {
    for hole in [false, true] {
        let mut t = Topology::new();
        let seam = t.add_vertex(Vertex::new(p(0., 0.), 1e-9));
        let c = NurbsCurve::new(
            3,
            vec![0., 0., 0., 0., 1., 1., 1., 1.],
            vec![p(0., 0.), p(1., 0.), p(0., 1.), p(0., 0.)],
            vec![1.; 4],
        )
        .unwrap();
        let mut edge = Edge::new(seam, seam, EdgeCurve::NurbsCurve(c));
        edge.set_trim(Some((0., 1.)));
        let e = t.add_edge(edge);
        let wire = t.add_wire(Wire::new(vec![OrientedEdge::new(e, !hole)], true).unwrap());
        let face = if hole {
            let outer = ring(&mut t, 3.);
            planar(&mut t, outer, vec![wire])
        } else {
            planar(&mut t, wire, vec![])
        };
        let before = t.allocated_slot_count();
        let result = extrude_preserving_curves(&mut t, face, Z, 2.);
        assert!(matches!(result, Err(OperationsError::Unsupported { .. })));
        assert_eq!(t.allocated_slot_count(), before);
    }
}
