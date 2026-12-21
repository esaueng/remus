//! Rims that use part of their span, as booleans leave them: each rim is
//! the middle half of a span twice as long, each wall the strip of a
//! taller net between two of its iso-rows. Expected areas are the closed
//! forms of the lens between y = ±(1 - x²).

#![allow(clippy::unwrap_used)]

use super::super::solid_section_area;
use super::tests::{O, X, Z, check, lens};
use super::*;
use crate::{
    boolean::{BooleanOp, boolean, boolean_with_context},
    extrude::extrude_preserving_curves,
    measure::solid_volume,
    primitives::make_box,
    transform::transform_solid,
};
use remus_math::{
    context::{FallbackPolicy, OperationContext},
    mat::Mat4,
    nurbs::{decompose::curve_to_bezier_segments, surface::NurbsSurface},
};
use remus_topology::{
    builder::wire_plane,
    edge::{Edge, EdgeId},
    face::Face,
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

/// Turn the stored normal of the cap whose normal points along `toward`
/// by `by`, square to it: a normal fitted to another operand's profile,
/// as a boolean keeps it. The cap's vertices and rims stay where they are.
fn tilt_cap(t: &mut Topology, id: SolidId, toward: Vec3, by: Vec3) {
    let faces = t
        .shell(t.solid(id).unwrap().outer_shell())
        .unwrap()
        .faces()
        .to_vec();
    let mut found = 0;
    for f in faces {
        if let FaceSurface::Plane { normal, d } = *t.face(f).unwrap().surface()
            && normal.dot(toward) > 0.5
        {
            let normal = normal + by;
            t.face_mut(f)
                .unwrap()
                .set_surface(FaceSurface::Plane { normal, d });
            found += 1;
        }
    }
    assert_eq!(found, 1);
}

#[test]
fn caps_opposite_only_to_rounding_keep_their_areas() {
    for (o, x, z) in FRAMES {
        let y = z.cross(x);
        for toward in [z, -z] {
            for by in [x * 1e-15, y * -3e-15, (x + y) * 4e-15] {
                for fixture in 0..2 {
                    let (mut t, id) = if fixture == 0 {
                        lens(o, x, z, 1.)
                    } else {
                        trimmed(o, x, z)
                    };
                    tilt_cap(&mut t, id, toward, by);
                    lens_areas(&t, id, o, x, z);
                    // Along a cap, the plane reads what it reads on the
                    // untilted body, or is refused where the tilt leaves
                    // that in doubt.
                    let (u, uid) = if fixture == 0 {
                        lens(o, x, z, 1.)
                    } else {
                        trimmed(o, x, z)
                    };
                    for (h, is_top) in [(0., false), (2., true)] {
                        for n in [z, z * (-8.)] {
                            let want = solid_section_area(&u, uid, o + z * h, n).unwrap();
                            // When the base cap is the tilted one, cutting
                            // along the exact top cap must always succeed.
                            if toward == -z && is_top {
                                let area = solid_section_area(&t, id, o + z * h, n).unwrap();
                                assert!((area - want).abs() < 1e-11, "{area} {want} at {h}");
                            } else if let Ok(area) = solid_section_area(&t, id, o + z * h, n) {
                                assert!((area - want).abs() < 1e-11, "{area} {want} at {h}");
                            }
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn caps_tilted_past_rounding_or_cut_along_a_tilted_cap_are_refused() {
    // Isolate the 64*EPSILON cap-normal gate on the origin frame: a 2e-14
    // tilt exceeds 64*EPSILON (~1.42e-14) while keeping rim residuals
    // (<= 2e-14) inside the rim-on-plane check's 64*EPSILON*scale (~2.84e-14).
    for toward in [Z, -Z] {
        let (mut t, id) = lens(O, X, Z, 1.);
        tilt_cap(&mut t, id, toward, X * 2e-14);
        assert!(solid_section_area(&t, id, O + Z, Z).is_err());
        assert!(solid_section_area(&t, id, O + Z, Z - X * 0.5).is_err());
    }
    for (o, x, z) in FRAMES {
        // Fitted to the same profile, the caps of a prism are opposite
        // to rounding. One turned 1e-12 off is a cap it does not have.
        for toward in [z, -z] {
            let (mut t, id) = lens(o, x, z, 1.);
            tilt_cap(&mut t, id, toward, x * 1e-12);
            assert!(solid_section_area(&t, id, o + z, z).is_err());
            assert!(solid_section_area(&t, id, o + z, z - x * 0.5).is_err());
        }
        // A cut along the base cap, which leans off it by the tilt, may
        // keep any part of it: it is refused, where the exact cap gives
        // the whole lens.
        for tilted in [false, true] {
            let (mut t, id) = lens(o, x, z, 1.);
            if tilted {
                tilt_cap(&mut t, id, -z, x * 1e-15);
            }
            for n in [z, z * (-8.)] {
                let area = solid_section_area(&t, id, o, n);
                if tilted {
                    assert!(area.is_err());
                } else {
                    assert!((area.unwrap() - 8. / 3.).abs() < 1e-11);
                }
            }
        }
    }
}

/// A seed's turned pair from the spline-prism benchmark family: closed
/// uniform cubic profiles, each first three points repeated at the end.
/// Their intersection's caps come from different operands: the base is
/// `b`'s, the top `a`'s.
const TURN_A: &[[f64; 2]] = &[
    [2.801_860_663_413_204_4, 0.0],
    [2.567_943_937_734_215_3, 1.482_603_123_714_716_4],
    [1.379_755_753_407_181_8, 2.389_807_066_936_713_3],
    [1.707_513_984_222_268_5e-16, 2.788_581_957_526_212_7],
    [-1.478_020_647_694_243_7, 2.560_006_856_442_291_3],
    [-1.682_133_032_855_744, 0.971_179_959_332_025_3],
    [-2.790_185_857_661_741_3, 3.416_992_179_611_664e-16],
    [-2.179_280_367_485_408, -1.258_208_106_807_366],
    [-1.151_009_952_895_204_2, -1.993_607_718_431_951_6],
    [-4.884_311_554_764_415e-16, -2.658_895_369_214_516],
    [1.270_143_525_842_360_6, -2.199_953_119_663_641_5],
    [2.157_623_321_111_984, -1.245_704_405_253_82],
    [2.801_860_663_413_204_4, 0.0],
    [2.567_943_937_734_215_3, 1.482_603_123_714_716_4],
    [1.379_755_753_407_181_8, 2.389_807_066_936_713_3],
];
const TURN_B: &[[f64; 2]] = &[
    [2.787_863_030_624_791, 0.279_719_322_996_888_8],
    [2.407_101_578_874_299, 1.731_562_900_611_871_3],
    [1.134_280_117_087_439_3, 2.515_613_716_813_649],
    [-0.278_393_664_419_541_9, 2.774_650_662_957_732_5],
    [-1.726_210_931_940_638, 2.399_661_634_166_511],
    [-1.770_685_587_762_267_1, 0.798_395_016_845_428_7],
    [-2.776_246_550_273_273_6, -0.278_553_787_250_031_8],
    [-2.042_781_828_801_291_3, -1.469_487_311_977_332],
    [-0.946_231_027_422_643, -2.098_557_239_962_246_5],
    [0.265_446_609_215_114_26, -2.645_611_967_406_898],
    [1.483_426_935_112_936_3, -2.062_159_749_665_019],
    [2.271_207_118_515_926, -1.024_078_163_949_250_9],
    [2.787_863_030_624_791, 0.279_719_322_996_888_8],
    [2.407_101_578_874_299, 1.731_562_900_611_871_3],
    [1.134_280_117_087_439_3, 2.515_613_716_813_649],
];
const TURN_HEIGHT: f64 = 5.913_208_355_872_665;
const TURN_LIFT: f64 = 1.751_749_848_883_579_2;

/// The benchmark's prism over `ctrl` from `z0` up `h`: one edge per
/// Bézier span, the cap's plane fitted to its rims.
fn spline_prism(t: &mut Topology, ctrl: &[[f64; 2]], z0: f64, h: f64) -> SolidId {
    let n = ctrl.len();
    let knots = (0..n + 4).map(|k| k as f64).collect();
    let points = ctrl.iter().map(|p| Point3::new(p[0], p[1], z0)).collect();
    let curve = NurbsCurve::new(3, knots, points, vec![1.; n]).unwrap();
    let spans = curve_to_bezier_segments(&curve).unwrap();
    let vertices: Vec<_> = spans
        .iter()
        .map(|c| t.add_vertex(Vertex::new(c.evaluate(c.domain().0), 1e-7)))
        .collect();
    let edges = spans
        .into_iter()
        .enumerate()
        .map(|(i, c)| {
            let domain = c.domain();
            let mut edge = Edge::with_tolerance(
                vertices[i],
                vertices[(i + 1) % vertices.len()],
                EdgeCurve::NurbsCurve(c),
                Some(1e-7),
            );
            edge.set_trim(Some(domain));
            OrientedEdge::new(t.add_edge(edge), true)
        })
        .collect();
    let wire = t.add_wire(Wire::new(edges, true).unwrap());
    let (normal, d) = wire_plane(t, wire).unwrap();
    let face = t.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }));
    extrude_preserving_curves(t, face, Z, h).unwrap()
}

#[test]
fn benchmark_turned_pair_sections_through_caps_from_both_operands() {
    let mut t = Topology::new();
    let a = spline_prism(&mut t, TURN_A, 0., TURN_HEIGHT);
    let b = spline_prism(&mut t, TURN_B, TURN_LIFT, TURN_HEIGHT);
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let both = boolean_with_context(&mut t, BooleanOp::Intersect, a, b, &context)
        .unwrap()
        .solid;
    // The two caps are opposite only to rounding: this is the case.
    let caps: Vec<_> = t
        .shell(t.solid(both).unwrap().outer_shell())
        .unwrap()
        .faces()
        .iter()
        .filter_map(|&f| match *t.face(f).unwrap().surface() {
            FaceSurface::Plane { normal, .. } => Some(normal),
            FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => None,
        })
        .collect();
    assert_eq!(caps.len(), 2);
    assert_ne!(
        caps[0], -caps[1],
        "replay witness expects boolean caps to differ by rounding"
    );

    let height = TURN_HEIGHT - TURN_LIFT;
    let middle = Point3::new(0., 0., TURN_LIFT + height / 2.);
    let level = solid_section_area(&t, both, middle, Z).unwrap();
    // Independent of the sectioner: the prism's volume over its height,
    // within `solid_volume`'s error control (1e-8 of the operands).
    let volume = solid_volume(&t, both, 0.01).unwrap();
    assert!(
        (level - volume / height).abs() <= 1e-8 * 2. * 25. * TURN_HEIGHT / height,
        "{level} against {}",
        volume / height
    );
    // A cut through the walls alone is the profile's overlap stretched
    // by the secant of its tilt, whichever way it leans.
    for (lean, turn) in [(0.3, 0.), (0.5, 1.1), (0.45, -2.4), (0.2, 3.)] {
        let (s, c) = f64::sin_cos(turn);
        let n = Vec3::new(lean * c, lean * s, 1.);
        let cos = 1. / n.length();
        for normal in [n, n * (-3.)] {
            let area = solid_section_area(&t, both, middle, normal).unwrap();
            assert!(
                (area * cos - level).abs() < 1e-11 * level,
                "{area} at {lean} {turn}"
            );
        }
    }
    // Above the top cap the plane misses; along the tilted base cap it
    // is refused rather than guessed.
    let above = Point3::new(0., 0., TURN_HEIGHT + 1e-6);
    assert_eq!(
        solid_section_area(&t, both, above, Z).unwrap().to_bits(),
        0_f64.to_bits()
    );
    let base = Point3::new(0., 0., TURN_LIFT);
    assert!(solid_section_area(&t, both, base, Z).is_err());
}

/// What `lens(O, X, Z, 1.)` keeps of its section where the plane leaves
/// the material on the side `x <= x_max` only: the profile's area there.
fn lens_area_to(x_max: f64) -> f64 {
    2. * (x_max - x_max.powi(3) / 3. + 2. / 3.)
}

/// The base cap tilted to `z = 1e-15 x`, cut within rounding of it.
/// The plane's side of the base poles says nothing of the cap between
/// them: refused, or the area the tilted cap leaves.
fn assert_refused_or(t: &Topology, id: SolidId, origin: Point3, normal: Vec3, want: f64) {
    for n in [normal, normal * (-7.)] {
        if let Ok(area) = solid_section_area(t, id, origin, n) {
            assert!(
                (area - want).abs() < 1e-9,
                "{area} qualified where the tilted cap leaves {want} ({origin:?}, {n:?})"
            );
        }
    }
}

#[test]
fn cuts_nearly_along_a_tilted_base_cap_are_refused() {
    let (mut t, id) = lens(O, X, Z, 1.);
    tilt_cap(&mut t, id, -Z, X * 1e-15);
    // z = 1.5e-16 - 1e-16 x meets z = 1e-15 x at x = 3/22: every pole
    // lies below it, yet the cap rises through it.
    assert_refused_or(
        &t,
        id,
        Point3::new(0., 0., 1.5e-16),
        Vec3::new(1e-16, 0., 1.),
        lens_area_to(3. / 22.),
    );
    // z = -1.5e-16 + 1e-16 x keeps x <= -1/6 though every pole is above.
    assert_refused_or(
        &t,
        id,
        Point3::new(0., 0., -1.5e-16),
        Vec3::new(-1e-16, 0., 1.),
        lens_area_to(-1. / 6.),
    );
    // Nearly parallel cuts clear of the tilted cap still read the lens.
    for n in [Vec3::new(1e-16, 0., 1.), Vec3::new(-1e-16, 0., 1.)] {
        for h in [0.5, 1., 1.5] {
            check(&t, id, O + Z * h, n, 8. / 3.);
        }
        assert_eq!(
            solid_section_area(&t, id, O + Z * 3., n).unwrap().to_bits(),
            0_f64.to_bits()
        );
        assert_eq!(
            solid_section_area(&t, id, O + Z * (-1.), n)
                .unwrap()
                .to_bits(),
            0_f64.to_bits()
        );
    }
}

#[test]
fn tiny_normals_keep_the_tilted_base_cap_clearance() {
    let (mut t, id) = lens(O, X, Z, 1.);
    tilt_cap(&mut t, id, -Z, X * 1e-15);
    // A normal whose squared length underflows still measures the base
    // poles' clearance: z = 1e-16 keeps x <= 1/10, z = -1e-16 x <= -1/10.
    assert_refused_or(
        &t,
        id,
        Point3::new(0., 0., 1e-16),
        Vec3::new(0., 0., 1e-200),
        lens_area_to(0.1),
    );
    assert_refused_or(
        &t,
        id,
        Point3::new(0., 0., -1e-16),
        Vec3::new(0., 0., 1e-200),
        lens_area_to(-0.1),
    );
    check(&t, id, O + Z, Z * 1e-200, 8. / 3.);
    check(&t, id, O + Z * 2., Z * 1e-200, 8. / 3.);
}
