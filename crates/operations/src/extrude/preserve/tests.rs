//! Carrier and orientation checks for the planar curve-preserving extrusion.
#![allow(clippy::unwrap_used)]

use super::*;
use remus_math::vec::Point3;
use remus_math::{curves::Circle3D, nurbs::NurbsCurve};
use remus_topology::{
    builder::{make_circle_edge, make_polygon_wire},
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

fn assert_invalid(t: &mut Topology, face: FaceId) {
    let before = format!("{t:?}");
    for extrude in [extrude_preserving_curves, super::super::extrude] {
        let result = extrude(t, face, Z, 2.);
        assert!(
            matches!(result, Err(OperationsError::InvalidInput { .. })),
            "{result:?}"
        );
        assert_eq!(format!("{t:?}"), before);
    }
}

#[test]
fn crossing_polygon_on_either_boundary_is_invalid() {
    for hole in [false, true] {
        let mut t = Topology::new();
        // Unequal lobes: a nonzero signed area does not prove simplicity.
        let wire = make_polygon_wire(
            &mut t,
            &[p(-2., -1.), p(2., 1.), p(-1., 1.), p(1.5, -1.)],
            1e-9,
        )
        .unwrap();
        let face = if hole {
            let outer = ring(&mut t, 5.);
            planar(&mut t, outer, vec![wire])
        } else {
            planar(&mut t, wire, vec![])
        };
        assert_invalid(&mut t, face);
    }
}

#[test]
fn outside_and_straddling_holes_are_invalid_but_tangency_is_not_a_crossing() {
    for x in [8., 3., 2.0001, 2., 2. + 1e-9, 1.] {
        let mut t = Topology::new();
        let outer = make_polygon_wire(
            &mut t,
            &[p(-3., -3.), p(3., -3.), p(3., 3.), p(-3., 3.)],
            1e-9,
        )
        .unwrap();
        let e = make_circle_edge(&mut t, p(x, 0.), Z, 1., 1e-9).unwrap();
        // A refusal must also undo reconstruction of a missing raw trim.
        t.edge_mut(e).unwrap().set_trim(None);
        let hole = t.add_wire(Wire::new(vec![OrientedEdge::new(e, false)], true).unwrap());
        let face = planar(&mut t, outer, vec![hole]);
        if x > 2. + Tolerance::new().linear {
            assert_invalid(&mut t, face);
        } else {
            extrude_preserving_curves(&mut t, face, Z, 2.).unwrap();
        }
    }
}

#[test]
fn a_rational_hole_can_leave_a_circular_outline() {
    let mut t = Topology::new();
    let outer = ring(&mut t, 1.5);
    let curve = NurbsCurve::new(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![p(1., 0.), p(3., 3.), p(0., 1.)],
        vec![1., 0.75, 1.],
    )
    .unwrap();
    let hole = sector(&mut t, &curve, true);
    let face = planar(&mut t, outer, vec![hole]);
    assert_invalid(&mut t, face);
}

fn arc_wire(t: &mut Topology, spans: &[(Circle3D, f64, f64)], corners: &[Point3]) -> WireId {
    let vertices: Vec<_> = spans
        .iter()
        .map(|(c, a, _)| c.evaluate(*a))
        .chain(corners.iter().copied())
        .map(|q| t.add_vertex(Vertex::new(q, 1e-9)))
        .collect();
    let mut edges = vec![];
    for (i, &a) in vertices.iter().enumerate() {
        let b = vertices[(i + 1) % vertices.len()];
        let mut edge = Edge::new(a, b, EdgeCurve::Line);
        if let Some((c, lo, hi)) = spans.get(i) {
            edge = Edge::new(a, b, EdgeCurve::Circle(c.clone()));
            edge.set_trim(Some((*lo, *hi)));
        }
        edges.push(OrientedEdge::new(t.add_edge(edge), true));
    }
    t.add_wire(Wire::new(edges, true).unwrap())
}

fn circle(x: f64) -> Circle3D {
    Circle3D::new_with_ref(p(x, 0.), Z, 2., Vec3::new(1., 0., 0.)).unwrap()
}

#[test]
fn a_line_can_cross_its_neighbor_again_only_on_the_trimmed_arc() {
    for y in [-3., 3.] {
        let mut t = Topology::new();
        let wire = arc_wire(
            &mut t,
            &[(circle(0.), -2. * PI, -PI)],
            &[p(-2., 0.), p(0., y)],
        );
        let face = planar(&mut t, wire, vec![]);
        if y > 0. {
            assert_invalid(&mut t, face);
        } else {
            extrude_preserving_curves(&mut t, face, Z, 2.).unwrap();
        }
    }
}

#[test]
fn adjacent_arcs_can_cross_again_or_retrace_beyond_their_join() {
    // The circles share both (0, ±sqrt(3)), only the lower one is a join.
    let mut t = Topology::new();
    let spans = [
        (circle(-1.), 0., 5. * PI / 3.),
        (circle(1.), 4. * PI / 3., 3. * PI),
    ];
    let wire = arc_wire(&mut t, &spans, &[p(-1., 0.)]);
    let face = planar(&mut t, wire, vec![]);
    assert_invalid(&mut t, face);

    let mut t = Topology::new();
    let spans = [
        (circle(0.), 0., PI),
        (circle(0.).reversed(), -PI, -PI / 2.),
        (circle(0.), PI / 2., 2. * PI),
    ];
    let wire = arc_wire(&mut t, &spans, &[]);
    let face = planar(&mut t, wire, vec![]);
    assert_invalid(&mut t, face);
}

#[test]
fn fine_tilted_polygon_retains_only_the_simple_order() {
    let mut points: Vec<_> = (0..32)
        .map(|i| {
            let (s, c) = (f64::from(i) * PI / 16.).sin_cos();
            Point3::new(c, 0.6 * s, 0.8 * s)
        })
        .collect();
    for crossed in [false, true] {
        let mut t = Topology::new();
        if crossed {
            points.swap(1, 2);
        }
        let outline = make_polygon_wire(&mut t, &points, 1e-9).unwrap();
        let face = t.add_face(Face::new(
            outline,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0., -0.8, 0.6),
                d: 0.,
            },
        ));
        if crossed {
            assert_invalid(&mut t, face);
        } else {
            extrude_preserving_curves(&mut t, face, Z, 2.).unwrap();
        }
    }
}

#[test]
fn vertex_crossing_and_tangent_have_different_outcomes() {
    for y in [-1., 1.] {
        let mut t = Topology::new();
        let wire = make_polygon_wire(
            &mut t,
            &[
                p(-3., 0.),
                p(3., 0.),
                p(3., 2.),
                p(1., 0.),
                p(0., y),
                p(-1., 0.),
                p(-3., 2.),
            ],
            1e-9,
        )
        .unwrap();
        let face = planar(&mut t, wire, vec![]);
        if y < 0. {
            assert_invalid(&mut t, face);
        } else {
            extrude_preserving_curves(&mut t, face, Z, 2.).unwrap();
        }
    }
}

#[test]
fn outside_hole_is_invalid_even_with_a_second_hole() {
    let mut t = Topology::new();
    let outer = make_polygon_wire(
        &mut t,
        &[p(-3., -3.), p(3., -3.), p(3., 3.), p(-3., 3.)],
        1e-9,
    )
    .unwrap();
    let inside = ring(&mut t, 1.);
    let e = make_circle_edge(&mut t, p(8., 0.), Z, 1., 1e-9).unwrap();
    let outside = t.add_wire(Wire::new(vec![OrientedEdge::new(e, false)], true).unwrap());
    let face = planar(&mut t, outer, vec![inside, outside]);
    for trim in [t.edge(e).unwrap().trim(), None] {
        t.edge_mut(e).unwrap().set_trim(trim);
        let before = format!("{t:?}");
        assert!(matches!(
            extrude_preserving_curves(&mut t, face, Z, 2.),
            Err(OperationsError::InvalidInput { .. })
        ));
        assert_eq!(format!("{t:?}"), before);
        // The recognition API already promises Unsupported for unqualified
        // multiple inner boundaries.
        assert!(matches!(
            super::super::extrude(&mut t, face, Z, 2.),
            Err(OperationsError::Unsupported { .. })
        ));
        assert_eq!(format!("{t:?}"), before);
    }
}
