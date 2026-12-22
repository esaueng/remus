//! Contacts on directed open arcs, including the atan2 cut and lifted turns.

#![allow(clippy::unwrap_used)]

use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};

use remus_math::curves::Circle3D;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::Solid;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

use super::{OpenArcEnds, build_boundary_plan, compare_places};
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

/// A contact 5e-6 before the end of a radius 5e10 arc. The endpoint
/// exclusion keeps it, but its angle from the start rounds to the whole
/// span. It still belongs between the last sample and the end vertex. A
/// point 50 units past the end does not.
#[test]
fn a_contact_that_rounds_onto_the_end_stays_before_it() {
    let radius = 5e10;
    for start in [-2., 2.] {
        let mut t = Topology::new();
        let c = Circle3D::new(Point3::new(0., 0., 0.), Vec3::new(0., 0., 1.), radius).unwrap();
        let before = f64::copysign(1e-16, start);
        let [first, last, contact, past] = [start, 0., before, -1e7 * before]
            .map(|u| t.add_vertex(Vertex::new(c.evaluate(u), 1e-7)));
        let [end, near] = [last, contact].map(|v| t.vertex(v).unwrap().point());
        assert!(((end - near).length() - 5e-6).abs() < 1e-9);
        // The contact's angle from the start rounds onto the end exactly.
        let turned = (c.project(near) - start).abs();
        assert_eq!(turned.to_bits(), start.abs().to_bits());
        let mut arc = Edge::new(first, last, EdgeCurve::Circle(c));
        arc.set_trim(Some((start, 0.)));
        let arc = t.add_edge(arc).index();
        let line = t
            .add_edge(Edge::new(contact, past, EdgeCurve::Line))
            .index();
        for floor in [false, true] {
            for scan in [false, true] {
                let (plan, _) = with_fallback(Some(scan), || {
                    build_boundary_plan(
                        &t,
                        &BTreeMap::<usize, Vec<FaceId>>::new(),
                        &[],
                        &[arc, line],
                        None,
                        0.01 * radius,
                        0.35,
                        floor,
                        None,
                    )
                    .unwrap()
                });
                assert_eq!(plan.metrics.contact_circle_insertions, 1, "{start}");
                let chain = plan.ordered_chain(arc, true).unwrap();
                let points: Vec<_> = chain
                    .iter()
                    .map(|&i| plan.merged.positions[i as usize])
                    .collect();
                assert_eq!(points.len(), plan.edge_points[&arc].len() + 1);
                assert_eq!(points[points.len() - 2..], [near, end]);
            }
        }
    }
}

/// Start, end, points at these angles, the one kept, whether at the start.
type EndCase<'a> = (f64, f64, &'a [f64], Option<f64>, bool);

/// Points within the rounding of an angle of a radius 5e10 arc's end. Their
/// angles cannot tell which side of the vertex they lie on, up to 1e-4 away,
/// but their positions can. Keep exactly the ones on the arc, beside that end,
/// whichever order the pool holds them in and either way round. The angular
/// deduplication still keeps one of two such contacts, always the same one.
#[test]
fn contacts_within_the_rounding_of_an_end_are_placed_by_position() {
    let radius = 5e10;
    let almost_full = 6.283_185_307_179_582;
    let cases: [EndCase<'_>; 5] = [
        (0., 2., &[-2e-15, 4e-15], Some(4e-15), true),
        (-2., 0., &[2e-15], None, false),
        (0., almost_full, &[-1e-15], None, false),
        (0., almost_full, &[-1e-15, 2e-15], Some(2e-15), true),
        (-2., 0., &[-4e-17, -9e-17, 1e-15], Some(-9e-17), false),
    ];
    for (start, end, extra, kept, at_start) in cases {
        for (mirror, backwards) in [(1., false), (1., true), (-1., false), (-1., true)] {
            let mut t = Topology::new();
            let c = Circle3D::new(Point3::new(0., 0., 0.), Vec3::new(0., 0., 1.), radius).unwrap();
            let mut add = |p| t.add_vertex(Vertex::new(p, 1e-7));
            let [first, last] = [start, end].map(|u| add(c.evaluate(mirror * u)));
            let hub = add(Point3::new(0.3 * radius, 0.3 * radius, 0.));
            let mut extra: Vec<_> = extra.iter().map(|u| add(c.evaluate(mirror * u))).collect();
            if backwards {
                extra.reverse();
            }
            let kept = kept.map(|u| c.evaluate(mirror * u));
            let mut arc = Edge::new(first, last, EdgeCurve::Circle(c));
            arc.set_trim(Some((mirror * start, mirror * end)));
            let arc = t.add_edge(arc).index();
            let mut edges = vec![arc];
            for v in extra {
                edges.push(t.add_edge(Edge::new(v, hub, EdgeCurve::Line)).index());
            }
            for scan in [false, true] {
                let (plan, _) = with_fallback(Some(scan), || {
                    build_boundary_plan(
                        &t,
                        &BTreeMap::<usize, Vec<FaceId>>::new(),
                        &[],
                        &edges,
                        None,
                        0.01 * radius,
                        0.35,
                        false,
                        None,
                    )
                    .unwrap()
                });
                let points: Vec<_> = plan
                    .ordered_chain(arc, true)
                    .unwrap()
                    .iter()
                    .map(|&i| plan.merged.positions[i as usize])
                    .collect();
                let tag = format!("{start}..{end} mirror {mirror} backwards {backwards}");
                let sampled = plan.edge_points[&arc].len();
                assert_eq!(points.len(), sampled + usize::from(kept.is_some()), "{tag}");
                if let Some(kept) = kept {
                    let at = if at_start { 1 } else { points.len() - 2 };
                    assert_eq!(points[at], kept, "{tag}");
                }
            }
        }
    }
}

/// A contact and a seam split just before the end keep their order along the
/// arc though both angles round onto the end, and so do two past the start.
#[test]
fn places_beside_an_end_keep_their_order_along_the_arc() {
    let c = Circle3D::new(Point3::new(0., 0., 0.), Vec3::new(0., 0., 1.), 5e10).unwrap();
    for sign in [1., -1.] {
        let ends = |start: f64, end: f64| OpenArcEnds {
            start: (c.evaluate(sign * start), c.tangent(sign * start) * sign),
            end: (c.evaluate(sign * end), c.tangent(sign * end) * sign),
            span: end - start,
        };
        let point = |length: f64| c.evaluate(sign * length / 5e10);
        let arc = ends(-2., 0.);
        let [contact, seam] = [-5.4e-6, -4e-6].map(|s| arc.place(2., point(s)).unwrap());
        assert!(compare_places(contact, seam).is_lt());
        assert!(compare_places(arc.place(1.9, point(-5e9)).unwrap(), contact).is_lt());
        assert_eq!(arc.place(2., point(1e-4)), None);
        let arc = ends(0., 2.);
        let [near, far] = [2e-6, 5e-6].map(|s| arc.place(0., point(s)).unwrap());
        assert!(compare_places(near, far).is_lt());
        assert_eq!(arc.place(0., point(-1e-4)), None);
        // An arc shorter than the rounding holds only what lies between its
        // vertices.
        let arc = ends(0., 1e-15);
        let inside = [-1e-5, 2e-5, 6e-5].map(|s| arc.place(0., point(s)).is_some());
        assert_eq!(inside, [false, true, false]);
    }
}

/// The chain of the arc `edges[0]`, as positions from its start.
fn arc_chain(t: &Topology, edges: &[usize], deflection: f64, scan: bool) -> Vec<Point3> {
    let (plan, _) = with_fallback(Some(scan), || {
        build_boundary_plan(
            t,
            &BTreeMap::<usize, Vec<FaceId>>::new(),
            &[],
            edges,
            None,
            deflection,
            0.35,
            false,
            None,
        )
        .unwrap()
    });
    plan.ordered_chain(edges[0], true)
        .unwrap()
        .iter()
        .map(|&i| plan.merged.positions[i as usize])
        .collect()
}

/// An arc 0.0075 long on a circle of radius 5e12: every sample lies within
/// the rounding of both ends' angles. A contact still goes between the two
/// samples it lies between.
#[test]
fn a_contact_on_an_arc_shorter_than_its_rounding_keeps_its_order() {
    for x in [1.5e-4, 1.1e-3, 3e-3, 6.2e-3, 7.4e-3] {
        for flip in [false, true] {
            for scan in [false, true] {
                let mut t = Topology::new();
                let c = far_circle(5e12);
                let at = |x: f64| Point3::new(x, 0., 0.);
                let [v, w, p, q] = [at(0.), at(0.0075), at(x), Point3::new(x, 0.5, 0.)]
                    .map(|p| t.add_vertex(Vertex::new(p, 1e-7)));
                let (v, w, trim) = if flip {
                    (w, v, (SHORT_ARC, 0.))
                } else {
                    (v, w, (0., SHORT_ARC))
                };
                let mut arc = Edge::new(v, w, EdgeCurve::Circle(c));
                arc.set_trim(Some(trim));
                let arc = t.add_edge(arc).index();
                let alone = arc_chain(&t, &[arc], 1e-4, scan);
                assert!(alone.len() > 2, "the arc has no interior sample");
                let spur = t.add_edge(Edge::new(p, q, EdgeCurve::Line)).index();
                let chain = arc_chain(&t, &[arc, spur], 1e-4, scan);
                assert_eq!(chain.len(), alone.len() + 1);
                assert!(chain.contains(&at(x)));
                for pair in chain.windows(2) {
                    assert!((pair[1].x() > pair[0].x()) != flip, "{x} {flip}: {chain:?}");
                }
            }
        }
    }
}

/// A contact 2e-6 to 3e-4 before or after an interior sample of an arc 100
/// long at radius 5e10, the trim plain or lifted by whole turns, where a
/// parameter resolves 4e-5. It goes on the side of the sample it lies on.
#[test]
fn a_contact_beside_an_interior_sample_stays_on_its_side() {
    use std::f64::consts::TAU;
    let c = far_circle(5e10);
    for lift in [0., TAU, -TAU, 3. * TAU] {
        for (start, end) in [(lift, lift + 2e-9), (lift + 2e-9, lift)] {
            for gap in [-3e-4, -5e-5, -2e-5, -2e-6, 2e-6, 2e-5, 5e-5, 3e-4] {
                let mut t = Topology::new();
                let [v, w] = [start, end].map(|u| t.add_vertex(Vertex::new(c.evaluate(u), 1e-7)));
                let mut arc = Edge::new(v, w, EdgeCurve::Circle(c.clone()));
                arc.set_trim(Some((start, end)));
                let arc = t.add_edge(arc).index();
                let alone = arc_chain(&t, &[arc], 1e-4, false);
                let k = alone.len() / 2;
                assert!(k > 0 && k + 1 < alone.len());
                let contact = alone[k] + Vec3::new(gap * (end - start).signum(), 0., 0.);
                let [p, q] = [contact, contact + Vec3::new(0., 0.5, 0.)]
                    .map(|p| t.add_vertex(Vertex::new(p, 1e-7)));
                let spur = t.add_edge(Edge::new(p, q, EdgeCurve::Line)).index();
                for scan in [false, true] {
                    let chain = arc_chain(&t, &[arc, spur], 1e-4, scan);
                    assert_eq!(chain.len(), alone.len() + 1);
                    let at = chain.iter().position(|&q| q == contact).unwrap();
                    let expected = if gap < 0. { k } else { k + 1 };
                    assert_eq!(at, expected, "{start}..{end} gap {gap}");
                }
            }
        }
    }
}

/// An arc of radius 1e9 whose end vertices are pinned 2e-5 inside its trim,
/// within their tolerance, and a contact between one of them and the end of
/// the trim beside it. The chain still starts and ends at its vertices.
#[test]
fn a_contact_past_a_pinned_vertex_stays_inside_the_chain() {
    let c = far_circle(1e9);
    let at = |x: f64| Point3::new(x, 0., 0.);
    for x in [-1.2e-5, 0.015 + 1.2e-5] {
        for flip in [false, true] {
            for scan in [false, true] {
                let mut t = Topology::new();
                let mut ends = [(0., -2e-14), (0.015, 1.502e-11)];
                if flip {
                    ends.reverse();
                }
                let contact = Point3::new(x, 2e-7, 2e-7);
                let [v, w] = ends.map(|(x, _)| t.add_vertex(Vertex::new(at(x), 2.2e-5)));
                let [p, q] = [contact, contact + Vec3::new(0., 0.5, 0.)]
                    .map(|p| t.add_vertex(Vertex::new(p, 1e-7)));
                let mut arc = Edge::new(v, w, EdgeCurve::Circle(c.clone()));
                arc.set_trim(Some((ends[0].1, ends[1].1)));
                let arc = t.add_edge(arc).index();
                let spur = t.add_edge(Edge::new(p, q, EdgeCurve::Line)).index();
                let chain = arc_chain(&t, &[arc, spur], 1e-4, scan);
                let last = chain.len() - 1;
                assert_eq!((chain[0], chain[last]), (at(ends[0].0), at(ends[1].0)));
                let beside = if (x < 0.) == flip { last - 1 } else { 1 };
                assert_eq!(chain[beside], contact, "{x} {flip}: {chain:?}");
            }
        }
    }
}

/// The angle of an arc 0.0075 long at radius 5e12.
const SHORT_ARC: f64 = 1.5e-15;

/// A circle running along +X through the origin at parameter zero.
fn far_circle(radius: f64) -> Circle3D {
    Circle3D::with_axes(
        Point3::new(0., -radius, 0.),
        Vec3::new(0., 0., -1.),
        radius,
        Vec3::new(0., 1., 0.),
        Vec3::new(1., 0., 0.),
    )
    .unwrap()
}

/// A box whose lower front edge is that arc, with a cavity whose lowest
/// vertex lies 2e-7 above it, before the arc's first interior sample.
/// The vertex is a contact of the arc and the display mesh stays closed.
#[test]
fn a_contact_on_a_very_short_arc_leaves_the_display_mesh_closed() {
    let mut t = Topology::new();
    let solid = crate::primitives::make_box(&mut t, 0.0075, 1., 1.).unwrap();
    let front = remus_topology::explorer::solid_edges(&t, solid)
        .unwrap()
        .into_iter()
        .find(|&e| {
            let edge = t.edge(e).unwrap();
            [edge.start(), edge.end()].iter().all(|&v| {
                let p = t.vertex(v).unwrap().point();
                p.y().abs() + p.z().abs() < 1e-12
            })
        })
        .unwrap();
    let forward = t
        .vertex(t.edge(front).unwrap().start())
        .unwrap()
        .point()
        .x()
        < 1e-3;
    let edge = t.edge_mut(front).unwrap();
    edge.set_curve(EdgeCurve::Circle(far_circle(5e12)));
    edge.set_trim(Some(if forward {
        (0., SHORT_ARC)
    } else {
        (SHORT_ARC, 0.)
    }));

    let p = Point3::new(1.5e-4, 1e-9, 2e-7);
    let s = 3e-5;
    let corners = [
        p,
        p + Vec3::new(-s, s, s),
        p + Vec3::new(s, s, s),
        p + Vec3::new(0., 2. * s, s),
    ];
    let ids = corners.map(|p| t.add_vertex(Vertex::new(p, 1e-7)));
    let mut lines = BTreeMap::new();
    let mut line = |t: &mut Topology, a: usize, b: usize| {
        let key = (a.min(b), a.max(b));
        let id = *lines
            .entry(key)
            .or_insert_with(|| t.add_edge(Edge::new(ids[key.0], ids[key.1], EdgeCurve::Line)));
        OrientedEdge::new(id, a < b)
    };
    let centre = corners
        .iter()
        .fold(Vec3::new(0., 0., 0.), |sum, &q| sum + (q - p) * 0.25);
    let mut faces = Vec::new();
    for [a, b, c] in [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]] {
        // Wind each face so its normal points into the cavity.
        let normal = (corners[b] - corners[a]).cross(corners[c] - corners[a]);
        let inward = (p + centre) - corners[a];
        let ([a, b, c], normal) = if normal.dot(inward) > 0. {
            ([a, b, c], normal)
        } else {
            ([a, c, b], -normal)
        };
        let normal = normal.normalize().unwrap();
        let d = normal.dot(corners[a] - Point3::new(0., 0., 0.));
        let edges = vec![line(&mut t, a, b), line(&mut t, b, c), line(&mut t, c, a)];
        let wire = t.add_wire(Wire::new(edges, true).unwrap());
        faces.push(t.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d })));
    }
    let cavity = t.add_shell(Shell::new(faces).unwrap());
    let outer = t.solid(solid).unwrap().outer_shell();
    let solid = t.add_solid(Solid::new(outer, vec![cavity]));
    assert!(
        crate::validate::validate_solid(&t, solid)
            .unwrap()
            .is_valid()
    );
    let volume = 0.0075
        - (corners[1] - p)
            .cross(corners[2] - p)
            .dot(corners[3] - p)
            .abs()
            / 6.;
    let audit = audit_display_mesh(&t, solid, 1e-4, 0.35);
    assert!(audit.sound(1e-4, volume), "{audit:?}");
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
