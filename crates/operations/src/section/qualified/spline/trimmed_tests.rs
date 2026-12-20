//! Rims that use part of their span, as booleans leave them: each rim is
//! the middle half of a span twice as long, each wall the strip of a
//! taller net between two of its iso-rows. Expected areas are the closed
//! forms of the lens between y = ±(1 - x²).

#![allow(clippy::unwrap_used)]

use super::super::solid_section_area;
use super::tests::{O, X, Z, check, lens};
use super::*;
use crate::{
    boolean::{BooleanOp, boolean},
    primitives::make_box,
    transform::transform_solid,
};
use remus_math::{mat::Mat4, nurbs::surface::NurbsSurface};
use remus_topology::{
    edge::EdgeId,
    vertex::Vertex,
    wire::{OrientedEdge, Wire},
};

/// The span over twice the parameter length about the same middle.
fn widened((u, v): (f64, f64)) -> Vec<f64> {
    let h = (v - u) / 2.;
    vec![u - h, u - h, u - h, v + h, v + h, v + h]
}

/// Poles of the parabola over |x| <= 2, at height `h` along `z`. `s` is
/// the side as `lens` stores it: 1 for y = x² - 1 run towards +x, -1 for
/// y = 1 - x² run towards -x.
fn wide_poles(o: Point3, x: Vec3, z: Vec3, s: f64, h: f64) -> Vec<Point3> {
    let y = z.cross(x);
    let o = o + z * h;
    vec![
        o + x * (-2. * s) + y * (3. * s),
        o + y * (-5. * s),
        o + x * (2. * s) + y * (3. * s),
    ]
}

fn side(o: Point3, x: Vec3, z: Vec3, middle: Point3) -> f64 {
    -(middle - o).dot(z.cross(x)).signum()
}

/// `lens` with its rims and walls widened, every stored trim unchanged.
fn trimmed(o: Point3, x: Vec3, z: Vec3) -> (Topology, SolidId) {
    let (mut t, id) = lens(o, x, z, 1.);
    let faces = t
        .shell(t.solid(id).unwrap().outer_shell())
        .unwrap()
        .faces()
        .to_vec();
    let mut edges = Vec::new();
    for &f in &faces {
        let face = t.face(f).unwrap();
        for oe in t.wire(face.outer_wire()).unwrap().edges() {
            if !edges.contains(&oe.edge()) {
                edges.push(oe.edge());
            }
        }
        if let FaceSurface::Nurbs(s) = face.surface() {
            let rows = s.control_points();
            let knots = s.knots_v();
            let sign = side(o, x, z, rows[0][1]);
            let net = rows
                .iter()
                .map(|row| {
                    let h = (row[0] - o).dot(z);
                    wide_poles(o, x, z, sign, 2. * h - 1.)
                })
                .collect();
            let wall = NurbsSurface::new(
                1,
                2,
                s.knots_u().to_vec(),
                widened((knots[0], knots[5])),
                net,
                vec![vec![1.; 3]; 2],
            )
            .unwrap();
            t.face_mut(f).unwrap().set_surface(FaceSurface::Nurbs(wall));
        }
    }
    for e in edges {
        let edge = t.edge_mut(e).unwrap();
        if let EdgeCurve::NurbsCurve(c) = edge.curve() {
            let h = (c.control_points()[0] - o).dot(z);
            let sign = side(o, x, z, c.control_points()[1]);
            let wide = NurbsCurve::new(
                2,
                widened(c.domain()),
                wide_poles(o, x, z, sign, h),
                vec![1.; 3],
            )
            .unwrap();
            let trim = edge.trim();
            edge.set_curve(EdgeCurve::NurbsCurve(wide));
            edge.set_trim(trim);
        }
    }
    (t, id)
}

fn rims(t: &Topology, id: SolidId) -> Vec<EdgeId> {
    let mut rims = Vec::new();
    for &f in t.shell(t.solid(id).unwrap().outer_shell()).unwrap().faces() {
        for oe in t.wire(t.face(f).unwrap().outer_wire()).unwrap().edges() {
            let curved = matches!(t.edge(oe.edge()).unwrap().curve(), EdgeCurve::NurbsCurve(_));
            if curved && !rims.contains(&oe.edge()) {
                rims.push(oe.edge());
            }
        }
    }
    rims
}

/// Store every rim the other way round: start and end exchanged, the
/// trim descending where it ascended, and every use flipped.
fn reverse_rims(t: &mut Topology, id: SolidId) {
    reverse_selected(t, id, &rims(t, id));
}

fn reverse_selected(t: &mut Topology, id: SolidId, rims: &[EdgeId]) {
    for &e in rims {
        let edge = t.edge_mut(e).unwrap();
        let (a, b) = (edge.start(), edge.end());
        let (u, v) = edge.trim().unwrap();
        edge.set_start(b);
        edge.set_end(a);
        edge.set_trim(Some((v, u)));
    }
    rewire(t, id, |oe| {
        let flip = rims.contains(&oe.edge());
        vec![OrientedEdge::new(oe.edge(), oe.is_forward() != flip)]
    });
}

/// Replace every face's outer wire by the uses `map` makes of its uses.
fn rewire(t: &mut Topology, id: SolidId, map: impl Fn(OrientedEdge) -> Vec<OrientedEdge>) {
    let faces = t
        .shell(t.solid(id).unwrap().outer_shell())
        .unwrap()
        .faces()
        .to_vec();
    for f in faces {
        let edges = t
            .wire(t.face(f).unwrap().outer_wire())
            .unwrap()
            .edges()
            .to_vec();
        let edges = edges.into_iter().flat_map(&map).collect();
        let wire = t.add_wire(Wire::new(edges, true).unwrap());
        t.set_face_boundary_wires(f, wire, vec![]).unwrap();
    }
}

/// Cut one rim in two at the middle of its trim, the halves keeping its
/// curve and meeting at a new vertex. `skip` leaves a gap between their
/// trims.
fn split_rim(t: &mut Topology, id: SolidId, rim: EdgeId, skip: f64) {
    let edge = t.edge(rim).unwrap().clone();
    let (u, v) = edge.trim().unwrap();
    let m = u.midpoint(v);
    let EdgeCurve::NurbsCurve(c) = edge.curve() else {
        unreachable!()
    };
    let point = c.evaluate(m);
    let middle = t.add_vertex(Vertex::new(point, 1e-9));
    let mut first = edge.clone();
    first.set_end(middle);
    first.set_trim(Some((u, m)));
    let mut second = edge;
    second.set_start(middle);
    second.set_trim(Some((m + skip * (v - u).signum(), v)));
    let (first, second) = (t.add_edge(first), t.add_edge(second));
    rewire(t, id, |oe| {
        if oe.edge() != rim {
            vec![oe]
        } else if oe.is_forward() {
            vec![
                OrientedEdge::new(first, true),
                OrientedEdge::new(second, true),
            ]
        } else {
            vec![
                OrientedEdge::new(second, false),
                OrientedEdge::new(first, false),
            ]
        }
    });
}

const FRAMES: [(Point3, Vec3, Vec3); 2] = [
    (O, X, Z),
    (
        Point3::new(3., -1., 7.),
        Vec3::new(0.6, 0.8, 0.),
        Vec3::new(0.48, -0.36, 0.8),
    ),
];

fn lens_areas(t: &Topology, id: SolidId, o: Point3, x: Vec3, z: Vec3) {
    let y = z.cross(x);
    check(t, id, o + z, z, 8. / 3.);
    check(t, id, o + z, z - x * 0.5, 8. / 3. * 1.25_f64.sqrt());
    check(t, id, o + z, z - x * 2., 11. / 6. * 5_f64.sqrt());
    check(t, id, o + z * (-0.75), z - y, 2_f64.sqrt() / 6.);
    check(t, id, o + z * 3., z, 0.);
    assert!(solid_section_area(t, id, o, x).is_err());
}

#[test]
fn rims_trimmed_to_part_of_their_span() {
    for (o, x, z) in FRAMES {
        let (mut t, id) = trimmed(o, x, z);
        lens_areas(&t, id, o, x, z);
        // A boolean stores the same rims with descending trims.
        reverse_rims(&mut t, id);
        lens_areas(&t, id, o, x, z);
    }
}

#[test]
fn rim_split_into_two_edges_of_one_span() {
    for (o, x, z) in FRAMES {
        for reversed in [false, true] {
            for which in 0..4 {
                let (mut t, id) = trimmed(o, x, z);
                if reversed {
                    reverse_rims(&mut t, id);
                }
                let rim = rims(&t, id)[which];
                split_rim(&mut t, id, rim, 0.);
                lens_areas(&t, id, o, x, z);
            }
        }
    }
}

#[test]
fn a_whole_span_with_a_trim_a_rounding_off_its_end_is_refused() {
    // A trim one rounding inside the domain cannot be told from a
    // whole span whose trim is corrupt: neither end is a trimmed end.
    for rim in 0..4 {
        for end in [false, true] {
            let (mut t, id) = lens(O, X, Z, 1.);
            let rim = rims(&t, id)[rim];
            let edge = t.edge_mut(rim).unwrap();
            let (u, v) = edge.trim().unwrap();
            edge.set_trim(Some(if end {
                (u, v.next_down())
            } else {
                (u.next_up(), v)
            }));
            assert!(solid_section_area(&t, id, O + Z, Z).is_err());
        }
    }
}

#[test]
fn cap_cut_through_the_walls_by_a_boolean() {
    // The intersection's caps lie on iso-rows a quarter and three
    // quarters up the walls, which keep their whole spans.
    let (mut t, id) = lens(O, X, Z, 1.);
    let block = make_box(&mut t, 6., 6., 1.).unwrap();
    transform_solid(&mut t, block, &Mat4::translation(-3., -3., 0.5)).unwrap();
    let result = boolean(&mut t, BooleanOp::Intersect, id, block).unwrap();
    check(&t, result, O + Z, Z, 8. / 3.);
    check(&t, result, O + Z, Z - X * 0.5, 8. / 3. * 1.25_f64.sqrt());
    check(&t, result, O + Z * 1.5_f64.next_up(), Z, 0.);
}

#[test]
fn refuses_trims_off_their_vertices_and_rims_off_the_walls() {
    for mutation in 0..4 {
        let (mut t, id) = trimmed(O, X, Z);
        let rim = rims(&t, id)[0];
        match mutation {
            0 => {
                let edge = t.edge_mut(rim).unwrap();
                let (u, v) = edge.trim().unwrap();
                edge.set_trim(Some((u, v - 0.1)));
            }
            1 => {
                let edge = t.edge_mut(rim).unwrap();
                let EdgeCurve::NurbsCurve(c) = edge.curve() else {
                    unreachable!()
                };
                let mut poles = c.control_points().to_vec();
                poles[1] = poles[1] + X * 1e-9;
                let moved = NurbsCurve::new(2, c.knots().to_vec(), poles, vec![1.; 3]).unwrap();
                let trim = edge.trim();
                edge.set_curve(EdgeCurve::NurbsCurve(moved));
                edge.set_trim(trim);
            }
            // The two halves of a split rim leave a gap between them.
            2 => split_rim(&mut t, id, rim, 0.05),
            _ => {
                reverse_rims(&mut t, id);
                split_rim(&mut t, id, rim, 0.05);
            }
        }
        assert!(solid_section_area(&t, id, O + Z, Z).is_err(), "{mutation}");
    }
}

/// The stored vertices of every rim, with their height along `z`.
fn rim_vertices(t: &Topology, id: SolidId, o: Point3, z: Vec3) -> Vec<(Point3, f64)> {
    let mut points = Vec::new();
    for rim in rims(t, id) {
        let edge = t.edge(rim).unwrap();
        for v in [edge.start(), edge.end()] {
            let p = t.vertex(v).unwrap().point();
            if !points.iter().any(|&(q, _)| q == p) {
                points.push((p, (p - o).dot(z)));
            }
        }
    }
    points
}

#[test]
fn a_cut_through_a_stored_cap_vertex_of_trimmed_rims_owns_the_cap() {
    for (o, x, z) in FRAMES {
        // Each of the four edges can be stored in either direction.
        // In particular, both rims of one cap may start at the same vertex.
        for mask in 0_u8..16 {
            let (mut t, id) = trimmed(o, x, z);
            let mut selected = rims(&t, id);
            assert_eq!(selected.len(), 4);
            let mut bits = mask;
            selected.retain(|_| {
                let flip = bits & 1 != 0;
                bits >>= 1;
                flip
            });
            reverse_selected(&mut t, id, &selected);
            let points = rim_vertices(&t, id, o, z);
            assert_eq!(points.len(), 4);
            for (p, h) in points {
                // Each cap is the plane through its stored vertices. The
                // normals are exactly parallel to the caps' (a normal that
                // rounds off them tilts the plane through the vertex).
                let out = if h > 1. { 1e-10 } else { -1e-10 };
                for n in [z, z * (-8.)] {
                    let area = solid_section_area(&t, id, p, n).unwrap();
                    assert!((area - 8. / 3.).abs() < 1e-11, "{area} at {p:?}");
                    // Displaced along the axis, the plane leaves the solid
                    // beyond its cap and crosses it inside.
                    let area = solid_section_area(&t, id, p + z * out, n).unwrap();
                    assert_eq!(area.to_bits(), 0_f64.to_bits(), "{p:?}");
                    let area = solid_section_area(&t, id, p - z * out, n).unwrap();
                    assert!((area - 8. / 3.).abs() < 1e-11, "{area} inside {p:?}");
                }
            }
        }
    }
}

/// Move one wall's far row, and its far rim, by `shift`; the vertices
/// stay where they are and state a tolerance that covers the move.
fn shift_one_wall(t: &mut Topology, id: SolidId, o: Point3, z: Vec3, shift: Vec3) {
    let faces = t
        .shell(t.solid(id).unwrap().outer_shell())
        .unwrap()
        .faces()
        .to_vec();
    let wall = *faces
        .iter()
        .find(|&&f| matches!(t.face(f).unwrap().surface(), FaceSurface::Nurbs(_)))
        .unwrap();
    let face = t.face(wall).unwrap();
    let far = t
        .wire(face.outer_wire())
        .unwrap()
        .edges()
        .iter()
        .map(OrientedEdge::edge)
        .find(|&e| match t.edge(e).unwrap().curve() {
            EdgeCurve::NurbsCurve(c) => (c.control_points()[0] - o).dot(z) > 1.,
            EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => false,
        })
        .unwrap();
    if let FaceSurface::Nurbs(s) = face.surface() {
        let mut net = s.control_points().to_vec();
        for p in &mut net[1] {
            *p = *p + shift;
        }
        let moved = s.with_control_points(net).unwrap();
        t.face_mut(wall)
            .unwrap()
            .set_surface(FaceSurface::Nurbs(moved));
    }
    let edge = t.edge_mut(far).unwrap();
    if let EdgeCurve::NurbsCurve(c) = edge.curve() {
        let poles = c.control_points().iter().map(|&p| p + shift).collect();
        let moved = NurbsCurve::new(c.degree(), c.knots().to_vec(), poles, vec![1.; 3]).unwrap();
        let trim = edge.trim();
        edge.set_curve(EdgeCurve::NurbsCurve(moved));
        edge.set_trim(trim);
    }
    for rim in rims(t, id) {
        let edge = t.edge(rim).unwrap().clone();
        for v in [edge.start(), edge.end()] {
            t.vertex_mut(v).unwrap().set_tolerance(1e-7).unwrap();
        }
    }
}

#[test]
fn walls_whose_sweeps_disagree_are_refused_within_vertex_tolerances() {
    // Each wall is a translation on its own, but one moves its far rim
    // 5e-8 along the cap from the other's. Whole rims fail the endpoint
    // check first. Trimmed rims allow this much endpoint error and must
    // still fail the common-sweep check.
    for (o, x, z) in FRAMES {
        for trim in [false, true] {
            let (mut t, id) = if trim {
                trimmed(o, x, z)
            } else {
                lens(o, x, z, 1.)
            };
            shift_one_wall(&mut t, id, o, z, x * 5e-8);
            assert!(solid_section_area(&t, id, o + z, z).is_err());
            assert!(solid_section_area(&t, id, o + z, z - x * 0.5).is_err());
        }
    }
}

/// Replace one rim by edges of its curve used over `pieces`, given as
/// the parameters at which the cap's use of each starts and ends, in
/// the order the cap passes them. Consecutive edges meet at a new
/// vertex on the curve where the earlier one ends.
fn rechain(t: &mut Topology, id: SolidId, rim: EdgeId, pieces: &[(f64, f64)]) -> bool {
    let faces = t
        .shell(t.solid(id).unwrap().outer_shell())
        .unwrap()
        .faces()
        .to_vec();
    let forward = faces
        .iter()
        .filter(|&&f| matches!(t.face(f).unwrap().surface(), FaceSurface::Plane { .. }))
        .find_map(|&f| {
            let wire = t.wire(t.face(f).unwrap().outer_wire()).unwrap();
            wire.edges()
                .iter()
                .find(|oe| oe.edge() == rim)
                .map(OrientedEdge::is_forward)
        })
        .unwrap();
    let edge = t.edge(rim).unwrap().clone();
    let EdgeCurve::NurbsCurve(c) = edge.curve() else {
        unreachable!()
    };
    let (first, last) = if forward {
        (edge.start(), edge.end())
    } else {
        (edge.end(), edge.start())
    };
    let mut vertices = vec![first];
    for &(_, end) in &pieces[..pieces.len() - 1] {
        vertices.push(t.add_vertex(Vertex::new(c.evaluate(end), 1e-9)));
    }
    vertices.push(last);
    let chain: Vec<_> = pieces
        .iter()
        .enumerate()
        .map(|(i, &trim)| {
            let mut piece = edge.clone();
            piece.set_start(vertices[i]);
            piece.set_end(vertices[i + 1]);
            piece.set_trim(Some(trim));
            t.add_edge(piece)
        })
        .collect();
    rewire(t, id, |oe| {
        if oe.edge() != rim {
            vec![oe]
        } else if oe.is_forward() == forward {
            chain.iter().map(|&e| OrientedEdge::new(e, true)).collect()
        } else {
            chain
                .iter()
                .rev()
                .map(|&e| OrientedEdge::new(e, false))
                .collect()
        }
    });
    let (s, e) = edge.trim().unwrap();
    // Whether the cap passes the rim towards increasing parameters.
    forward == (e > s)
}

/// The parameters at which the cap's use of `rim` starts and ends.
fn cap_traversal(t: &Topology, id: SolidId, rim: EdgeId) -> (f64, f64) {
    let faces = t.shell(t.solid(id).unwrap().outer_shell()).unwrap().faces();
    let forward = faces
        .iter()
        .filter(|&&f| matches!(t.face(f).unwrap().surface(), FaceSurface::Plane { .. }))
        .find_map(|&f| {
            let wire = t.wire(t.face(f).unwrap().outer_wire()).unwrap();
            wire.edges()
                .iter()
                .find(|oe| oe.edge() == rim)
                .map(OrientedEdge::is_forward)
        })
        .unwrap();
    let (u, v) = t.edge(rim).unwrap().trim().unwrap();
    if forward { (u, v) } else { (v, u) }
}

#[test]
fn split_rims_with_small_gaps_and_overlaps_read_alike_both_ways() {
    for (o, x, z) in FRAMES {
        for fixture in 0..3 {
            for which in 0..4 {
                for skip in [1e-12, -1e-12, 0.05, -0.05] {
                    let (mut t, id) = if fixture == 0 {
                        lens(o, x, z, 1.)
                    } else {
                        trimmed(o, x, z)
                    };
                    if fixture == 2 {
                        reverse_rims(&mut t, id);
                    }
                    let rim = rims(&t, id)[which];
                    let (s, e) = cap_traversal(&t, id, rim);
                    let m = s.midpoint(e);
                    let d = skip * (e - s);
                    rechain(&mut t, id, rim, &[(s, m), (m + d, e)]);
                    if skip.abs() < 1e-6 {
                        lens_areas(&t, id, o, x, z);
                    } else {
                        assert!(
                            solid_section_area(&t, id, o + z, z).is_err(),
                            "{fixture} {which} {skip}"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn an_edge_of_a_rim_must_end_past_the_one_before_it_in_either_direction() {
    // A sliver edge that steps back and ends where the edge before it
    // ended makes no progress along the rim, whichever way the cap
    // passes it. One that steps on past it overlaps it by the sliver.
    for (o, x, z) in FRAMES {
        for fixture in 0..2 {
            for which in 0..4 {
                for progress in [false, true] {
                    let (mut t, id) = trimmed(o, x, z);
                    if fixture == 1 {
                        reverse_rims(&mut t, id);
                    }
                    let rim = rims(&t, id)[which];
                    let (s, e) = cap_traversal(&t, id, rim);
                    let m = s.midpoint(e);
                    let d = 1e-12 * (e - s);
                    let sliver = if progress { (m, m + d) } else { (m - d, m) };
                    let ascending = rechain(&mut t, id, rim, &[(s, m), sliver, (m, e)]);
                    if progress {
                        lens_areas(&t, id, o, x, z);
                    } else {
                        assert!(
                            solid_section_area(&t, id, o + z, z).is_err(),
                            "{fixture} {which} ascending {ascending}"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn gaps_between_the_edges_of_rims_are_charged_together() {
    // Every rim in 160 edges, each starting `skip` after the one before
    // it ends. Each junction is well within its vertex's tolerance
    // (1e-9); together they pass the linear tolerance and are refused.
    for (o, x, z) in FRAMES {
        for skip in [0., 3e-10] {
            let (mut t, id) = lens(o, x, z, 1.);
            for rim in rims(&t, id) {
                let (s, e) = cap_traversal(&t, id, rim);
                let d = (e - s) / 160.;
                let sign = d.signum();
                let pieces: Vec<_> = (0..160)
                    .map(|i| {
                        let from = if i == 0 {
                            s
                        } else {
                            s + d * f64::from(i) + skip * sign
                        };
                        let to = if i == 159 {
                            e
                        } else {
                            s + d * f64::from(i + 1)
                        };
                        (from, to)
                    })
                    .collect();
                rechain(&mut t, id, rim, &pieces);
            }
            if skip == 0. {
                lens_areas(&t, id, o, x, z);
            } else {
                assert!(solid_section_area(&t, id, o + z, z).is_err());
            }
        }
    }
}
