//! Contacts on directed open arcs, including the atan2 cut and lifted turns.

#![allow(clippy::unwrap_used)]

use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};

use remus_math::curves::Circle3D;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

use super::build_boundary_plan;
use crate::tessellate::mesh_audit::audit_display_mesh;
use crate::tessellate::pool_index::test_hooks::with_fallback;

/// Put two genuine contacts and two points on the complementary arc in the
/// pool. One lies within 1e-8 radians of the end, but on the large
/// circle it is five weld distances outside. Splice only the contacts.
/// Compare by position and signed chord turn, independent of projection.
#[test]
fn contacts_follow_the_trim_in_both_wire_directions() {
    for (a, b) in [(2.6, 3.9), (-0.8, 0.7), (7.0, 12.9), (-13.0, -7.1)] {
        for (start, end) in [(a, b), (b, a)] {
            for radius in [0.001, 1000.] {
                let mut t = Topology::new();
                let normal = Vec3::new(0., 0., 1.);
                let center = Point3::new(0., 0., 0.);
                let c = Circle3D::new(center, normal, radius).unwrap();
                let [first, last, p, q, outside, near_end] = [
                    a,
                    b,
                    a + 0.213 * (b - a),
                    a + 0.731 * (b - a),
                    b + 0.1,
                    b + 5e-9,
                ]
                .map(|u| t.add_vertex(Vertex::new(c.evaluate(u), 1e-7)));
                let (v, w) = if start < end {
                    (first, last)
                } else {
                    (last, first)
                };
                let mut arc = Edge::new(v, w, EdgeCurve::Circle(c.clone()));
                arc.set_trim(Some((start, end)));
                let arc = t.add_edge(arc).index();
                let edges = [
                    arc,
                    t.add_edge(Edge::new(p, q, EdgeCurve::Line)).index(),
                    t.add_edge(Edge::new(outside, near_end, EdgeCurve::Line))
                        .index(),
                ];
                for floor in [false, true] {
                    for scan in [false, true] {
                        let (plan, verdict) = with_fallback(Some(scan), || {
                            build_boundary_plan(
                                &t,
                                &BTreeMap::<usize, Vec<FaceId>>::new(),
                                &[],
                                &edges,
                                None,
                                0.01 * radius,
                                0.35,
                                floor,
                                None,
                            )
                            .unwrap()
                        });
                        assert_eq!(verdict.cells > 0, !scan);
                        assert_eq!(plan.metrics.contact_circle_insertions, 2, "{start}..{end}");
                        for forward in [true, false] {
                            let increasing = forward == (start < end);
                            let chain = plan.ordered_chain(arc, forward).unwrap();
                            let points: Vec<_> = chain
                                .iter()
                                .map(|&i| plan.merged.positions[i as usize])
                                .collect();
                            assert_eq!(points.len(), plan.edge_points[&arc].len() + 2);
                            let [from, to] = if increasing {
                                [first, last]
                            } else {
                                [last, first]
                            };
                            assert_eq!(points[0], t.vertex(from).unwrap().point());
                            assert_eq!(*points.last().unwrap(), t.vertex(to).unwrap().point());
                            for contact in [p, q] {
                                assert!(points.contains(&t.vertex(contact).unwrap().point()));
                            }
                            assert!(!points.contains(&t.vertex(outside).unwrap().point()));
                            for pair in points.windows(2) {
                                let turn = (pair[0] - center).cross(pair[1] - center).dot(normal);
                                assert!(if increasing { turn > 0. } else { turn < 0. });
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Split a cylinder's top circle at a non-diametric point. Its wall and
/// cap walk the very same arcs in opposite directions. No interior point
/// of either arc is a contact of the other.
#[test]
fn split_rim_keeps_opposite_incidence_and_outward_winding() {
    for radius in [0.01, 1., 1000.] {
        for reverse in [[false, false], [false, true], [true, false], [true, true]] {
            let mut t = Topology::new();
            let solid = crate::primitives::make_cylinder(&mut t, radius, radius).unwrap();
            let faces = solid_faces(&t, solid).unwrap();
            let cap = t.face(faces[2]).unwrap().outer_wire();
            let wall = t.face(faces[0]).unwrap().outer_wire();
            let rim = t.edge(t.wire(cap).unwrap().edges()[0].edge()).unwrap();
            let EdgeCurve::Circle(c) = rim.curve().clone() else {
                unreachable!()
            };
            let seam = rim.start();
            let start = rim.strict_domain().unwrap().0 + TAU;
            let middle = start + 0.68 * TAU;
            let split = t.add_vertex(Vertex::new(c.evaluate(middle), 1e-7));
            let mut pieces = Vec::new();
            for (v, w, a, b, rev) in [
                (seam, split, start, middle, reverse[0]),
                (split, seam, middle, start + TAU, reverse[1]),
            ] {
                let (v, w, a, b) = if rev { (w, v, b, a) } else { (v, w, a, b) };
                let mut edge = Edge::new(v, w, EdgeCurve::Circle(c.clone()));
                edge.set_trim(Some((a, b)));
                pieces.push(OrientedEdge::new(t.add_edge(edge), !rev));
            }
            let mut boundary = t.wire(wall).unwrap().edges().to_vec();
            boundary.splice(
                2..3,
                pieces
                    .iter()
                    .rev()
                    .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward())),
            );
            t.replace_boundary_wire(wall, Wire::new(boundary, true).unwrap())
                .unwrap();
            t.replace_boundary_wire(cap, Wire::new(pieces, true).unwrap())
                .unwrap();
            assert!(
                crate::validate::validate_solid(&t, solid)
                    .unwrap()
                    .is_valid()
            );
            let deflection = 0.01 * radius;
            let audit = audit_display_mesh(&t, solid, deflection, 0.35);
            assert!(
                audit.sound(deflection, PI * radius.powi(3)),
                "{radius} {reverse:?}: {audit:?}"
            );
        }
    }
}

#[test]
fn an_open_arc_cannot_wrap_twice() {
    let mut topo = Topology::new();
    let circle = Circle3D::new(Point3::new(0., 0., 0.), Vec3::new(0., 0., 1.), 1.).unwrap();
    let [a, b] = [0., 0.5].map(|t| topo.add_vertex(Vertex::new(circle.evaluate(t), 1e-7)));
    for (v, w, start, end) in [(a, b, 0., TAU + 0.5), (b, a, TAU + 0.5, 0.)] {
        let mut edge = Edge::new(v, w, EdgeCurve::Circle(circle.clone()));
        edge.set_trim(Some((start, end)));
        let index = topo.add_edge(edge).index();
        assert!(matches!(
            build_boundary_plan(
                &topo,
                &BTreeMap::<usize, Vec<FaceId>>::new(),
                &[],
                &[index],
                None,
                0.01,
                0.35,
                false,
                None
            ),
            Err(crate::OperationsError::InvalidInput { .. })
        ));
    }
}
