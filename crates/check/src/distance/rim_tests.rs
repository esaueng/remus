//! Which edges of a flat face's rim a point is measured to: a proof is run
//! only where the edge's box may be nearer than the best so far, and what is
//! left out changes no answer.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::f64::consts::{PI, TAU};

use remus_math::curves::{Ellipse3D, Hyperbola3D, Parabola3D};
use remus_math::nurbs::curve::NurbsCurve;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::Face;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

use super::edge_extrema::SEARCHES;
use super::*;

const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn edge_of(topo: &mut Topology, curve: EdgeCurve, trim: (f64, f64)) -> EdgeId {
    let zero = Point3::new(0.0, 0.0, 0.0);
    let ends = [trim.0, trim.1].map(|t| {
        topo.add_vertex(Vertex::new(
            curve.evaluate_with_endpoints(t, zero, zero),
            1e-7,
        ))
    });
    let mut edge = Edge::new(ends[0], ends[1], curve);
    edge.set_trim(Some(trim));
    topo.add_edge(edge)
}

fn wire_of(topo: &mut Topology, edges: Vec<EdgeId>) -> WireId {
    let uses = edges
        .into_iter()
        .map(|e| OrientedEdge::new(e, true))
        .collect();
    topo.add_wire(Wire::new(uses, true).unwrap())
}

/// A closed cubic about `(x, y)`, mirrored where `flip`.
fn blob(topo: &mut Topology, x: f64, y: f64, size: f64, flip: bool) -> WireId {
    let radii = [1.0, 1.6, 0.7, 1.3, 0.8, 1.7, 0.9, 1.4];
    let mut poles: Vec<Point3> = (0_u8..)
        .zip(radii)
        .map(|(i, r)| {
            let angle = TAU * f64::from(i) / 8.0;
            let u = size * r * angle.cos();
            Point3::new(
                x + if flip { -u } else { u },
                y + size * r * angle.sin(),
                0.0,
            )
        })
        .collect();
    poles.push(poles[0]);
    let knots = vec![
        0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 6.0, 6.0, 6.0,
    ];
    let start = topo.add_vertex(Vertex::new(poles[0], 1e-7));
    let curve = NurbsCurve::new(3, knots, poles, vec![1.0; 9]).unwrap();
    let mut edge = Edge::new(start, start, EdgeCurve::NurbsCurve(curve));
    edge.set_trim(Some((0.0, 6.0)));
    let edge = topo.add_edge(edge);
    wire_of(topo, vec![edge])
}

/// A square plate of half width `half` with the given holes.
fn plate(topo: &mut Topology, half: f64, holes: Vec<WireId>) -> FaceId {
    let corners = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
        .map(|(x, y)| topo.add_vertex(Vertex::new(Point3::new(half * x, half * y, 0.0), 1e-7)));
    let sides = (0..4)
        .map(|i| topo.add_edge(Edge::new(corners[i], corners[(i + 1) % 4], EdgeCurve::Line)))
        .collect();
    let outer = wire_of(topo, sides);
    topo.add_face(Face::new(
        outer,
        holes,
        FaceSurface::Plane { normal: Z, d: 0.0 },
    ))
}

fn grid(topo: &mut Topology, across: u8) -> FaceId {
    let half = 2.5 * f64::from(across);
    let mut holes = Vec::new();
    for i in 0..across {
        for j in 0..across {
            let at = |k: u8| 5.0 * f64::from(k) + 2.5 - half;
            holes.push(blob(topo, at(i), at(j), 1.0, false));
        }
    }
    plate(topo, half, holes)
}

fn searches(topo: &Topology, face: FaceId, point: Point3) -> (usize, f64) {
    SEARCHES.with(|n| n.set(0));
    let (distance, _) = point_to_face(topo, point, face).unwrap().unwrap();
    (SEARCHES.with(std::cell::Cell::get), distance)
}

/// The nearest over every edge in turn, the first of equals, as a rim was
/// measured before any edge was left out.
fn every_edge(topo: &Topology, face: FaceId, point: Point3) -> (f64, Point3) {
    let mut best: Option<(f64, Point3)> = None;
    let face = topo.face(face).unwrap();
    for &wire in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
        for oriented in topo.wire(wire).unwrap().edges() {
            let found = proven_edge(topo, point, oriented.edge()).unwrap();
            if best.is_none_or(|(distance, _)| found.0 < distance) {
                best = Some(found);
            }
        }
    }
    best.unwrap()
}

#[test]
fn the_proofs_run_do_not_grow_with_the_holes() {
    for across in [2_u8, 4, 8] {
        let mut topo = Topology::new();
        let face = grid(&mut topo, across);
        let half = 2.5 * f64::from(across);
        // Beside the plate the outer edge is nearest, off its corner too.
        let beside = searches(&topo, face, Point3::new(half + 0.5, 1.1, 0.5));
        assert_eq!(beside.0, 0, "{across}");
        assert!((beside.1 - 0.5_f64.sqrt()).abs() <= 1e-15 * half);
        let corner = searches(&topo, face, Point3::new(half + 0.5, half + 0.5, 0.0));
        assert_eq!(corner.0, 0, "{across}");
        // Over a hole, that hole alone is searched.
        let over = Point3::new(half - 2.5, half - 2.5, 0.5);
        let (count, distance) = searches(&topo, face, over);
        assert_eq!(count, 1, "{across}");
        assert_eq!(
            distance.to_bits(),
            every_edge(&topo, face, over).0.to_bits(),
            "{across}"
        );
    }
}

#[test]
fn leaving_edges_out_changes_no_answer() {
    let mut topo = Topology::new();
    // Holes that mirror each other, so points between them have two nearest
    // points at one distance.
    let holes = [
        (-3.0, -3.0, false),
        (3.0, -3.0, true),
        (3.0, 3.0, true),
        (-3.0, 3.0, false),
        (-2.2, 0.0, false),
        (2.2, 0.0, true),
    ]
    .map(|(x, y, flip)| blob(&mut topo, x, y, 0.6, flip))
    .to_vec();
    let face = plate(&mut topo, 5.0, holes);
    let inside = PlanarTrim::build(&topo, face, Z).unwrap();
    let mut open = 0;
    for i in -13_i32..=13 {
        for j in -13_i32..=13 {
            for z in [0.0, 0.3, -4.0] {
                let point = Point3::new(0.45 * f64::from(i), 0.45 * f64::from(j), z);
                let foot = Point3::new(point.x(), point.y(), 0.0);
                if inside.contains(foot).unwrap() {
                    continue;
                }
                open += 1;
                let want = every_edge(&topo, face, point);
                let got = point_to_face(&topo, point, face).unwrap().unwrap();
                assert_eq!(got.0.to_bits(), want.0.to_bits(), "{point:?}");
                assert_eq!(
                    got.1.0.map(f64::to_bits),
                    want.1.0.map(f64::to_bits),
                    "{point:?}"
                );
            }
        }
    }
    assert!(open > 300, "{open}");
    // Equally near holes: the first of the wires is kept, whichever way
    // around they are listed.
    let mut swapped = Topology::new();
    let holes = [(2.2, true), (-2.2, false)]
        .map(|(x, flip)| blob(&mut swapped, x, 0.0, 0.6, flip))
        .to_vec();
    let other = plate(&mut swapped, 5.0, holes);
    // A foot in neither hole is on the plate, so only their order is asked.
    let point = Point3::new(0.0, 0.0, 0.0);
    let pick = |topo: &Topology, face| nearest_on_rim(topo, point, face, false, None);
    let first = pick(&topo, face).unwrap().unwrap();
    let second = pick(&swapped, other).unwrap().unwrap();
    assert_eq!(first.0.to_bits(), second.0.to_bits());
    assert!(
        first.1.x() < 0.0 && second.1.x() > 0.0,
        "{first:?} {second:?}"
    );
}

#[test]
fn an_edges_lower_bound_is_never_past_its_minimum() {
    for (size, origin) in [
        (1.0, Point3::new(0.0, 0.0, 0.0)),
        (1e-3, Point3::new(4.0, -7.0, 2.0)),
        (1.0, Point3::new(3e5, -1e6, 2e4)),
        (1e3, Point3::new(-2e6, 1e6, 0.0)),
    ] {
        let (x, y) = (Vec3::new(0.6, 0.8, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let n = x.cross(y);
        let at = |u: f64, v: f64| origin + x * (size * u) + y * (size * v);
        let ellipse = Ellipse3D::with_axes(at(0.0, 0.0), n, 3.0 * size, size, x, y).unwrap();
        let parabola = Parabola3D::with_axes(at(0.0, 0.0), x, y, 0.4 * size).unwrap();
        let hyperbola = Hyperbola3D::with_axes(at(0.0, 0.0), n, x, 1.5 * size, 0.7 * size).unwrap();
        let spline = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 0.3, 1.0, 1.0, 1.0],
            vec![at(0.0, 0.0), at(2.0, 3.0), at(4.0, -1.0), at(5.0, 1.0)],
            vec![1.0, 30.0, 0.2, 2.0],
        )
        .unwrap();
        let mut topo = Topology::new();
        let edges = [
            (EdgeCurve::Ellipse(ellipse.clone()), (0.4, 2.9)),
            (EdgeCurve::Ellipse(ellipse), (-1.0, PI)),
            (EdgeCurve::Parabola(parabola), (-1.5 * size, 2.0 * size)),
            (EdgeCurve::Hyperbola(hyperbola), (-1.2, 0.9)),
            (EdgeCurve::NurbsCurve(spline.clone()), (0.0, 1.0)),
            (EdgeCurve::NurbsCurve(spline), (0.35, 0.8)),
        ]
        .map(|(curve, trim)| edge_of(&mut topo, curve, trim));
        for edge in edges {
            let mut positive = 0;
            for i in -6_i32..=6 {
                for j in -6_i32..=6 {
                    let point = at(1.3 * f64::from(i), 1.3 * f64::from(j))
                        + n * (size * 0.1 * f64::from(i + j));
                    let bound = edge::edge_lower_bound(&topo, point, edge).unwrap();
                    let (distance, _) = proven_edge(&topo, point, edge).unwrap();
                    assert!(bound <= distance, "{point:?}: {bound} past {distance}");
                    positive += u8::from(bound > 0.5 * distance);
                }
            }
            // And it is worth having.
            assert!(positive > 100, "{positive}");
        }
    }
}
