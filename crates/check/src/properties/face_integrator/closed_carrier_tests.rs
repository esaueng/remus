//! Closed-form areas and volumes of spline walls whose boundary meets the
//! carrier's own seam: a notch in a rim beside a doubled seam, a patch across
//! the seam with no slit, a hole across it, closed in either parameter over
//! periods of 1, 7 and a full turn.

// Chart corners are compared as written.
#![allow(clippy::unwrap_used, clippy::float_cmp)]

use super::*;
use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::fitting::interpolate;
use remus_math::surfaces::{CylindricalSurface, ToroidalSurface};
use remus_topology::edge::{Edge, EdgeId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire, WireId};
use std::f64::consts::{FRAC_1_SQRT_2, TAU};

const RADIUS: f64 = 2.0;
const HEIGHT: f64 = 5.0;

/// The nine poles and weights of a unit circle.
const ROUND: [(f64, f64, f64); 9] = [
    (1.0, 0.0, 1.0),
    (1.0, 1.0, FRAC_1_SQRT_2),
    (0.0, 1.0, 1.0),
    (-1.0, 1.0, FRAC_1_SQRT_2),
    (-1.0, 0.0, 1.0),
    (-1.0, -1.0, FRAC_1_SQRT_2),
    (0.0, -1.0, 1.0),
    (1.0, -1.0, FRAC_1_SQRT_2),
    (1.0, 0.0, 1.0),
];

fn quarters() -> Vec<f64> {
    vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ]
}

/// The same surface with its parameters exchanged, or scaled to a period of
/// `period` along the closed ones.
fn restated(s: &NurbsSurface, period: f64, transpose: bool) -> NurbsSurface {
    let scaled = |knots: &[f64], closed: bool| -> Vec<f64> {
        let (a, b) = (knots[0], knots[knots.len() - 1]);
        let to = if closed { period } else { b - a };
        let at = |k: f64| {
            if k == b { to } else { (k - a) / (b - a) * to }
        };
        knots.iter().map(|&k| at(k)).collect()
    };
    let (ku, kv) = (
        scaled(s.knots_u(), s.is_periodic_u()),
        scaled(s.knots_v(), s.is_periodic_v()),
    );
    let (net, weights) = (s.control_points().to_vec(), s.weights().to_vec());
    if !transpose {
        return NurbsSurface::new(s.degree_u(), s.degree_v(), ku, kv, net, weights).unwrap();
    }
    let columns = 0..net[0].len();
    let turned = columns.clone().map(|j| net.iter().map(|r| r[j]).collect());
    let heavy = columns.map(|j| weights.iter().map(|r| r[j]).collect());
    NurbsSurface::new(
        s.degree_v(),
        s.degree_u(),
        kv,
        ku,
        turned.collect(),
        heavy.collect(),
    )
    .unwrap()
}

/// An edge's curve and trim.
type Drawn = (EdgeCurve, Option<(f64, f64)>);

/// Wires drawn through corners `(a, b)` of a chart whose iso lines are lines
/// or circles, every edge between two corners made once.
struct Drawing<'a> {
    topo: Topology,
    at: &'a dyn Fn(f64, f64) -> Point3,
    /// The curve from one corner to the next.
    edge: &'a dyn Fn((f64, f64), (f64, f64)) -> Drawn,
    vertices: Vec<(Point3, VertexId)>,
    edges: Vec<(Point3, Point3, Point3, EdgeId)>,
}

impl Drawing<'_> {
    fn vertex(&mut self, p: Point3) -> VertexId {
        let known = self.vertices.iter().find(|(q, _)| (*q - p).length() < 1e-9);
        if let Some(&(_, v)) = known {
            return v;
        }
        let v = self.topo.add_vertex(Vertex::new(p, 1e-7));
        self.vertices.push((p, v));
        v
    }

    fn wire(&mut self, corners: &[(f64, f64)]) -> WireId {
        let mut uses = Vec::new();
        for (i, &from) in corners.iter().enumerate() {
            let to = corners[(i + 1) % corners.len()];
            if i + 1 == corners.len() && from == to {
                break;
            }
            let ends = [from, to].map(|(a, b)| (self.at)(a, b));
            let middle = (self.at)(f64::midpoint(from.0, to.0), f64::midpoint(from.1, to.1));
            let same = |p: Point3, q: Point3| (p - q).length() < 1e-9;
            let known = self.edges.iter().find(|(p, q, m, _)| {
                same(*m, middle)
                    && ((same(*p, ends[0]) && same(*q, ends[1]))
                        || (same(*p, ends[1]) && same(*q, ends[0])))
            });
            if let Some(&(p, .., edge)) = known {
                uses.push(OrientedEdge::new(edge, same(p, ends[0])));
                continue;
            }
            let [a, b] = ends.map(|p| self.vertex(p));
            let (curve, trim) = (self.edge)(from, to);
            let mut edge = Edge::new(a, b, curve);
            edge.set_trim(trim);
            let edge = self.topo.add_edge(edge);
            self.edges.push((ends[0], ends[1], middle, edge));
            uses.push(OrientedEdge::new(edge, true));
        }
        self.topo.add_wire(Wire::new(uses, true).unwrap())
    }
}

/// A closed loop of corners, the last joined to the first.
type Corners = Vec<(f64, f64)>;

/// A circle about `axis`, its angles the chart's own.
fn circle(center: Point3, axis: Vec3, radius: f64, zero: Vec3) -> EdgeCurve {
    EdgeCurve::Circle(Circle3D::new_with_ref(center, axis, radius, zero).unwrap())
}

/// The areas and volumes about the origin of a face at the orders the callers
/// use, held to `area` and `volume`.
fn holds(topo: &Topology, face: FaceId, area: f64, volume: f64, what: &str) {
    for (order, within) in [(3, 1e-11), (5, 1e-11), (8, 1e-11)] {
        let read = integrate_face(topo, face, order).unwrap();
        for (got, want) in [(read.area, area), (read.volume.abs(), volume)] {
            assert!(
                (got - want).abs() < within * want,
                "{what}, order {order}: {got}, not {want}"
            );
        }
        let alone = integrate_face_area(topo, face, order).unwrap();
        assert!((alone - area).abs() < within * area, "{what}: area {alone}");
    }
}

#[test]
fn a_cylinder_wall_cut_across_its_own_seam_measures_its_closed_form() {
    let wall =
        CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), RADIUS);
    let wall = wall.unwrap();
    let at = |a: f64, z: f64| wall.evaluate(a, z);
    let zero = at(0.0, 0.0) - Point3::new(0.0, 0.0, 0.0);
    let across = at(0.25 * TAU, 0.0) - Point3::new(0.0, 0.0, 0.0);
    let pole = |x: f64, y: f64, z: f64| Point3::new(0.0, 0.0, z) + zero * x + across * y;
    let net = NurbsSurface::new(
        2,
        1,
        quarters(),
        vec![0.0, 0.0, 1.0, 1.0],
        ROUND
            .map(|(x, y, _)| vec![pole(x, y, 0.0), pole(x, y, HEIGHT)])
            .to_vec(),
        ROUND.map(|(.., w)| vec![w; 2]).to_vec(),
    )
    .unwrap();
    let edge = |(a, z): (f64, f64), (b, y): (f64, f64)| {
        if a == b {
            assert!(z != y);
            return (EdgeCurve::Line, None);
        }
        let rim = circle(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            RADIUS,
            zero,
        );
        (rim, Some((a, b)))
    };
    // Each region by its corners, with the turn it covers times its height.
    let band = |slit: f64, from: f64, to: f64, deep: f64| -> Corners {
        vec![
            (slit, 0.0),
            (from, 0.0),
            (from, deep),
            (to, deep),
            (to, 0.0),
            (slit + TAU, 0.0),
            (slit + TAU, HEIGHT),
            (slit, HEIGHT),
        ]
    };
    let boxed =
        |a: f64, b: f64, z: f64, y: f64| -> Corners { vec![(a, z), (b, z), (b, y), (a, y)] };
    let whole = |slit: f64| boxed(slit, slit + TAU, 0.0, HEIGHT);
    let cases: Vec<(&str, Corners, Vec<Corners>, f64)> = vec![
        (
            "a notch beside the seam",
            band(0.0, 3.2, 6.2, 2.6),
            vec![],
            TAU * HEIGHT - 3.0 * 2.6,
        ),
        (
            "a notch across the seam",
            band(1.0, 6.0, 6.9, 1.5),
            vec![],
            TAU * HEIGHT - 0.9 * 1.5,
        ),
        (
            "a patch clear of the seam",
            boxed(1.5, 2.9, 1.0, 3.5),
            vec![],
            1.4 * 2.5,
        ),
        (
            "a patch across the seam",
            boxed(-0.5, 0.9, 1.0, 3.5),
            vec![],
            1.4 * 2.5,
        ),
        (
            "a patch over half a turn",
            boxed(2.0, 7.5, 0.0, 3.5),
            vec![],
            5.5 * 3.5,
        ),
        (
            "a hole across the seam",
            whole(1.0),
            vec![boxed(-0.3, 0.4, 1.0, 2.0)],
            TAU * HEIGHT - 0.7,
        ),
        (
            "two holes in a slit wall",
            whole(0.0),
            vec![boxed(5.0, 6.0, 1.0, 2.0), boxed(0.5, 1.0, 3.0, 4.0)],
            TAU * HEIGHT - 1.5,
        ),
        (
            "a holed patch across the seam",
            boxed(-2.0, 2.5, 0.0, HEIGHT),
            vec![boxed(-0.3, 0.4, 1.0, 2.0), boxed(-1.5, -1.0, 1.0, 4.0)],
            4.5 * HEIGHT - 0.7 - 1.5,
        ),
    ];
    for transpose in [false, true] {
        for period in [1.0, 7.0, TAU] {
            let surface = restated(&net, period, transpose);
            for (what, outer, holes, spread) in &cases {
                for start in 0..outer.len() {
                    let mut drawing = Drawing {
                        topo: Topology::new(),
                        at: &at,
                        edge: &edge,
                        vertices: vec![],
                        edges: vec![],
                    };
                    let mut outer = outer.clone();
                    outer.rotate_left(start);
                    let outer = drawing.wire(&outer);
                    let mut inner = Vec::new();
                    for hole in holes {
                        let mut hole = hole.clone();
                        hole.reverse();
                        inner.push(drawing.wire(&hole));
                    }
                    let mut topo = drawing.topo;
                    let face = Face::new(outer, inner, FaceSurface::Nurbs(surface.clone()));
                    let face = topo.add_face(face);
                    let area = RADIUS * spread;
                    let what = format!("{what}, period {period}, transposed {transpose}, {start}");
                    holds(&topo, face, area, area * RADIUS / 3.0, &what);
                }
            }
        }
    }
}

#[test]
fn a_ring_patch_across_both_seams_measures_its_closed_form() {
    let (major, minor) = (5.0, 1.5);
    let origin = Point3::new(0.0, 0.0, 0.0);
    let ring = ToroidalSurface::new(origin, major, minor).unwrap();
    let at = |u: f64, v: f64| ring.evaluate(u, v);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let out = |a: f64| (at(a, 0.0) - origin) * (1.0 / (major + minor));
    let pole = |(x, y, _): (f64, f64, f64), (c, s, _): (f64, f64, f64)| {
        let reach = minor.mul_add(c, major);
        origin + out(0.0) * (x * reach) + out(0.25 * TAU) * (y * reach) + up * (minor * s)
    };
    let net = NurbsSurface::new(
        2,
        2,
        quarters(),
        quarters(),
        ROUND.map(|p| ROUND.map(|q| pole(p, q)).to_vec()).to_vec(),
        ROUND.map(|p| ROUND.map(|q| p.2 * q.2).to_vec()).to_vec(),
    )
    .unwrap();
    let edge = |(a, v): (f64, f64), (b, w): (f64, f64)| {
        if a == b {
            let out = out(a);
            let center = origin + out * major;
            return (circle(center, out.cross(up), minor, out), Some((v, w)));
        }
        let center = origin + up * (minor * v.sin());
        let reach = minor.mul_add(v.cos(), major);
        (circle(center, up, reach, at(0.0, v) - center), Some((a, b)))
    };
    // The patch's area and its volume about the ring's centre.
    let of = |a: f64, b: f64, v: f64, w: f64| {
        let sines = w.sin() - v.sin();
        let squares = 0.5 * (w - v) + 0.25 * ((2.0 * w).sin() - (2.0 * v).sin());
        let area = minor * (b - a) * (major * (w - v) + minor * sines);
        let flux = (major * major + minor * minor) * sines
            + major * minor * (w - v)
            + major * minor * squares;
        (area, minor * (b - a) * flux / 3.0)
    };
    let (outer, hole) = ((-0.4, 0.7, -0.5, 0.6), (-0.2, 0.3, -0.25, 0.1));
    let corners = |(a, b, v, w): (f64, f64, f64, f64)| vec![(a, v), (b, v), (b, w), (a, w)];
    let (whole, cut) = (
        of(outer.0, outer.1, outer.2, outer.3),
        of(hole.0, hole.1, hole.2, hole.3),
    );
    for period in [1.0, 7.0] {
        let surface = restated(&net, period, false);
        for holed in [false, true] {
            let mut drawing = Drawing {
                topo: Topology::new(),
                at: &at,
                edge: &edge,
                vertices: vec![],
                edges: vec![],
            };
            let rim = drawing.wire(&corners(outer));
            let mut inside = corners(hole);
            inside.reverse();
            let inner = if holed {
                vec![drawing.wire(&inside)]
            } else {
                vec![]
            };
            let mut topo = drawing.topo;
            let face = topo.add_face(Face::new(rim, inner, FaceSurface::Nurbs(surface.clone())));
            let less = if holed { cut } else { (0.0, 0.0) };
            let what = format!("period {period}, holed {holed}");
            holds(&topo, face, whole.0 - less.0, whole.1 - less.1, &what);
        }
    }
}

/// A square prism's walls as one spline closed round it, whose first side
/// takes most of the period: a straight edge along that side spans more than
/// half of it, with no sample between its ends. The seam stands at a corner,
/// or halfway along the side, where the edge crosses it, or most of the period
/// lies on a stretch of the side 0.2 long.
#[test]
fn a_straight_edge_over_most_of_a_period_keeps_its_own_side() {
    let square = [(0.0, 1.0), (10.0, 1.0), (10.0, 11.0), (0.0, 11.0)];
    let at_a_corner = (
        [square[0], square[1], square[2], square[3], square[0]].to_vec(),
        vec![3.0, 3.8, 3.86, 3.93, 4.0],
    );
    let halfway = (
        [
            (5.0, 1.0),
            square[1],
            square[2],
            square[3],
            square[0],
            (5.0, 1.0),
        ]
        .to_vec(),
        vec![3.0, 3.4, 3.5, 3.6, 3.7, 4.0],
    );
    let on_a_stretch = (
        [
            square[0],
            (5.9, 1.0),
            (6.1, 1.0),
            square[1],
            square[2],
            square[3],
            square[0],
        ]
        .to_vec(),
        vec![0.0, 0.0001, 0.995, 0.997, 0.998, 0.999, 1.0],
    );
    for (corners, breaks) in [at_a_corner, halfway, on_a_stretch] {
        let row = |z: f64| -> Vec<Point3> {
            let up = |&(x, y): &(f64, f64)| Point3::new(x, y, z);
            corners.iter().map(up).collect()
        };
        let knots = [&breaks[..1], &breaks[..], &breaks[breaks.len() - 1..]].concat();
        let surface = NurbsSurface::new(
            1,
            1,
            vec![2.0, 2.0, 4.0, 4.0],
            knots,
            vec![row(0.0), row(2.0)],
            vec![vec![1.0; corners.len()]; 2],
        )
        .unwrap();
        for transpose in [false, true] {
            let surface = if transpose {
                restated(&surface, 1.0, true)
            } else {
                surface.clone()
            };
            for (from, to) in [(1.0, 9.0), (0.5, 9.5), (4.0, 9.75), (0.25, 5.5)] {
                let at = |x: f64, z: f64| Point3::new(x, 1.0, z);
                // The rising edges are splines, so the outline is sampled.
                let edge = |(x, z): (f64, f64), (w, y): (f64, f64)| {
                    if x != w {
                        return (EdgeCurve::Line, None);
                    }
                    let poles = [z, f64::midpoint(z, y), y].map(|z| at(x, z)).to_vec();
                    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
                    let curve =
                        remus_math::nurbs::curve::NurbsCurve::new(2, knots, poles, vec![1.0; 3]);
                    (EdgeCurve::NurbsCurve(curve.unwrap()), Some((0.0, 1.0)))
                };
                for start in [0, 1, 6, 7] {
                    let mut drawing = Drawing {
                        topo: Topology::new(),
                        at: &at,
                        edge: &edge,
                        vertices: vec![],
                        edges: vec![],
                    };
                    let mut corners = vec![(from, 0.4), (to, 0.4), (to, 1.4), (from, 1.4)];
                    corners.rotate_left(start % 4);
                    if start >= 4 {
                        corners.reverse();
                    }
                    let wire = drawing.wire(&corners);
                    let mut topo = drawing.topo;
                    let face =
                        topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface.clone())));
                    let what = format!("{from} to {to}, transposed {transpose}, start {start}");
                    holds(&topo, face, to - from, (to - from) / 3.0, &what);
                }
            }
        }
    }
}

/// Knots that start 2^25 from zero leave a patch across the seam its area:
/// the products of such parameters round the patch's own away.
#[test]
fn a_patch_across_the_seam_of_far_knots_measures_its_closed_form() {
    let far = f64::from(1 << 25);
    let pole = |x: f64, y: f64, z: f64| Point3::new(RADIUS * x, RADIUS * y, z);
    let surface = NurbsSurface::new(
        2,
        1,
        quarters().iter().map(|k| far + k).collect(),
        vec![far, far, far + 1.0, far + 1.0],
        ROUND
            .map(|(x, y, _)| vec![pole(x, y, 0.0), pole(x, y, HEIGHT)])
            .to_vec(),
        ROUND.map(|(.., w)| vec![w; 2]).to_vec(),
    )
    .unwrap();
    let at = |a: f64, z: f64| Point3::new(RADIUS * a.cos(), RADIUS * a.sin(), z);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let edge = |(a, z): (f64, f64), (b, _): (f64, f64)| {
        if a == b {
            return (EdgeCurve::Line, None);
        }
        let rim = circle(
            Point3::new(0.0, 0.0, z),
            up,
            RADIUS,
            Vec3::new(1.0, 0.0, 0.0),
        );
        (rim, Some((a, b)))
    };
    let mut drawing = Drawing {
        topo: Topology::new(),
        at: &at,
        edge: &edge,
        vertices: vec![],
        edges: vec![],
    };
    let wire = drawing.wire(&[(-0.13, 1.0), (0.16, 1.0), (0.16, 3.0), (-0.13, 3.0)]);
    let mut topo = drawing.topo;
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface)));
    // The parameters themselves are spaced 7.5e-9 apart there.
    for order in [3, 5, 8] {
        let read = integrate_face(&topo, face, order).unwrap();
        assert!((read.area - 1.16).abs() < 1e-6, "{}", read.area);
        let volume = 1.16 * RADIUS / 3.0;
        assert!((read.volume.abs() - volume).abs() < 1e-6, "{}", read.volume);
    }
}

/// A side of a square prism whose level edges come in 1,500 straight pieces
/// each: every piece is short beside the carrier, so nothing is read between
/// its ends.
#[test]
fn an_edge_in_many_pieces_costs_no_more_projections() {
    // The seam stands halfway along the side.
    let corners = [
        (5.0, 1.0),
        (10.0, 1.0),
        (10.0, 11.0),
        (0.0, 11.0),
        (0.0, 1.0),
        (5.0, 1.0),
    ];
    let row = |z: f64| corners.map(|(x, y)| Point3::new(x, y, z)).to_vec();
    let surface = NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 0.8, 0.85, 0.9, 0.95, 1.0, 1.0],
        vec![row(0.0), row(2.0)],
        vec![vec![1.0; 6]; 2],
    )
    .unwrap();
    let at = |x: f64, z: f64| Point3::new(x, 1.0, z);
    let edge = |(x, z): (f64, f64), (w, y): (f64, f64)| {
        if x != w {
            return (EdgeCurve::Line, None);
        }
        let poles = [z, f64::midpoint(z, y), y].map(|z| at(x, z)).to_vec();
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let curve = remus_math::nurbs::curve::NurbsCurve::new(2, knots, poles, vec![1.0; 3]);
        (EdgeCurve::NurbsCurve(curve.unwrap()), Some((0.0, 1.0)))
    };
    let mut drawing = Drawing {
        topo: Topology::new(),
        at: &at,
        edge: &edge,
        vertices: vec![],
        edges: vec![],
    };
    let share = |i: u32| 8.0f64.mul_add(f64::from(i) / 1500.0, 1.0);
    let there = (0..=1500).map(|i| (share(i), 0.4));
    let back = (0..=1500).rev().map(|i| (share(i), 1.4));
    let wire = drawing.wire(&there.chain(back).collect::<Corners>());
    let mut topo = drawing.topo;
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface)));
    let read_between = || super::periodic_nurbs_trim::READ_BETWEEN.with(std::cell::Cell::get);
    let before = read_between();
    let read = integrate_face(&topo, face, 5).unwrap();
    assert!((read.area - 8.0).abs() < 1e-7, "{}", read.area);
    assert!(read_between() - before < 32, "{}", read_between() - before);
}

/// The upper half of the ball of `RADIUS` about the origin, round its axis
/// along `u` and up a quarter turn along `v`.
fn dome() -> NurbsSurface {
    let quarter = [(1.0, 0.0, 1.0), (1.0, 1.0, FRAC_1_SQRT_2), (0.0, 1.0, 1.0)];
    let pole = |(c, s, _): (f64, f64, f64), (x, y, _): (f64, f64, f64)| {
        Point3::new(RADIUS * c * x, RADIUS * c * y, RADIUS * s)
    };
    NurbsSurface::new(
        2,
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        quarters(),
        quarter.map(|p| ROUND.map(|q| pole(p, q)).to_vec()).to_vec(),
        quarter.map(|p| ROUND.map(|q| p.2 * q.2).to_vec()).to_vec(),
    )
    .unwrap()
}

/// The direction of a longitude.
fn out(a: f64) -> Vec3 {
    Vec3::new(a.cos(), a.sin(), 0.0)
}

/// The dome's point at a longitude and a latitude.
fn on_dome(a: f64, b: f64) -> Point3 {
    let up = Vec3::new(0.0, 0.0, 1.0);
    Point3::new(0.0, 0.0, 0.0) + (out(a) * b.cos() + up * b.sin()) * RADIUS
}

/// The latitude or the meridian from one corner of the dome to the next.
fn dome_edge((a, b): (f64, f64), (c, d): (f64, f64)) -> Drawn {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let up = Vec3::new(0.0, 0.0, 1.0);
    if b == d {
        let level = origin + up * (RADIUS * b.sin());
        let rim = circle(level, up, RADIUS * b.cos(), Vec3::new(1.0, 0.0, 0.0));
        return (rim, Some((a, c)));
    }
    // The corner at the pole stands at no longitude of its own.
    let out = out(if b > d { c } else { a });
    (circle(origin, out.cross(up), RADIUS, out), Some((b, d)))
}

/// A face of the dome through `corners`, whose vertices that `loose` names
/// state the tolerance it gives them.
fn dome_face(
    surface: &NurbsSurface,
    corners: &[(f64, f64)],
    loose: &dyn Fn(Point3) -> Option<f64>,
) -> (Topology, FaceId) {
    let mut drawing = Drawing {
        topo: Topology::new(),
        at: &on_dome,
        edge: &dome_edge,
        vertices: vec![],
        edges: vec![],
    };
    let wire = drawing.wire(corners);
    let Drawing {
        mut topo, vertices, ..
    } = drawing;
    for (p, vertex) in vertices {
        if let Some(stated) = loose(p) {
            *topo.vertex_mut(vertex).unwrap() = Vertex::new(p, stated);
        }
    }
    let face = Face::new(wire, vec![], FaceSurface::Nurbs(surface.clone()));
    let face = topo.add_face(face);
    (topo, face)
}

/// Sectors of a hemisphere from a latitude to its pole, which is one side of
/// the carrier shrunk to a point: a sample there may project to any longitude.
#[test]
fn a_sector_up_to_a_pole_across_the_seam_measures_its_closed_form() {
    for transpose in [false, true] {
        for period in [1.0, TAU] {
            let surface = restated(&dome(), period, transpose);
            for (from, to) in [(-0.8, 0.2), (0.5, 1.5), (-1.5, 2.5), (2.0, 7.5), (0.0, 1.0)] {
                for start in [0, 1, 5] {
                    let mut corners = vec![(from, 0.2), (to, 0.2), (to, 0.25 * TAU)];
                    corners.rotate_left(start % 3);
                    if start >= 3 {
                        corners.reverse();
                    }
                    let (topo, face) = dome_face(&surface, &corners, &|_| None);
                    let area = RADIUS * RADIUS * (to - from) * (1.0 - 0.2_f64.sin());
                    let what =
                        format!("{from} to {to}, period {period}, transposed {transpose}, {start}");
                    holds(&topo, face, area, area * RADIUS / 3.0, &what);
                }
            }
        }
    }
}

/// The same sectors on a carrier that goes half way round only, so that
/// nothing about it is closed. Where the pole ends `u` instead of `v` it was
/// not read as one: the outline ran straight past it, and a hemispherical
/// shell of such faces came out 1.3 % too heavy. The exchange turns the
/// carrier's normal, and with it the volume's sign.
#[test]
fn a_sector_up_to_a_pole_at_either_end_of_an_open_carrier() {
    let whole = dome();
    let half = NurbsSurface::new(
        2,
        2,
        whole.knots_u().to_vec(),
        vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
        whole
            .control_points()
            .iter()
            .map(|row| row[..5].to_vec())
            .collect(),
        whole
            .weights()
            .iter()
            .map(|row| row[..5].to_vec())
            .collect(),
    )
    .unwrap();
    let mut signs = [Vec::new(), Vec::new()];
    for transpose in [false, true] {
        let surface = restated(&half, 1.0, transpose);
        for (from, to) in [(0.0, 0.5 * TAU), (0.4, 2.9), (0.0, 1.0)] {
            for low in [0.0, 0.2, 1.2] {
                for reversed in [false, true] {
                    let mut corners = vec![(from, low), (to, low), (to, 0.25 * TAU)];
                    if reversed {
                        corners.reverse();
                    }
                    let (topo, face) = dome_face(&surface, &corners, &|_| None);
                    let area = RADIUS * RADIUS * (to - from) * (1.0 - f64::sin(low));
                    let what = format!(
                        "{from} to {to} from {low}, transposed {transpose}, reversed {reversed}"
                    );
                    holds(&topo, face, area, area * RADIUS / 3.0, &what);
                    let volume = integrate_face(&topo, face, 5).unwrap().volume;
                    signs[usize::from(transpose)].push(volume.signum());
                }
            }
        }
    }
    assert!(signs[0].iter().zip(&signs[1]).all(|(a, b)| *a == -*b));
}

/// Sectors that stop short of the pole keep their upper rim, however near it
/// runs and whatever a vertex of the boundary states.
#[test]
fn a_sector_short_of_a_pole_keeps_its_upper_rim() {
    let surface = restated(&dome(), 1.0, false);
    for short in [0.3, 0.05, 0.005, 5e-4, 5e-5] {
        for (from, to) in [(-0.8, 0.2), (0.5, 1.5), (-1.5, 2.5)] {
            let top = 0.25 * TAU - short;
            let corners = [(from, 0.2), (to, 0.2), (to, top), (from, top)];
            // No vertex, a lower one, and one of the upper rim itself, whose
            // tolerance then reaches the pole.
            for loose in [
                None,
                Some((0, 0.006)),
                Some((3, 0.006)),
                Some((2, 2.4 * short)),
            ] {
                let stated = |p: Point3| {
                    let (corner, stated) = loose?;
                    let (a, b): (f64, f64) = corners[corner];
                    ((p - on_dome(a, b)).length() < 1e-9).then_some(stated)
                };
                let (topo, face) = dome_face(&surface, &corners, &stated);
                let area = RADIUS * RADIUS * (to - from) * (top.sin() - 0.2_f64.sin());
                let what = format!("{from} to {to}, {short} short, {loose:?}");
                holds(&topo, face, area, area * RADIUS / 3.0, &what);
            }
        }
    }
}

/// A sector of the dome up to its pole whose meridians stop short of it.
struct Pointed {
    around: (f64, f64),
    /// How far each meridian stops short, and how far from the pole it is
    /// split once more, or not at all.
    short: (f64, f64),
    split: f64,
    /// How far the meridians stand off the dome.
    off: f64,
    /// The meridian whose end the vertex stands at, or the pole itself.
    at: Option<bool>,
}

impl Pointed {
    const BASE: f64 = 0.2;

    fn area(&self) -> f64 {
        let (from, to) = self.around;
        RADIUS * RADIUS * (to - from) * (1.0 - Self::BASE.sin())
    }

    /// The sector, its vertex just loose enough for the pole and both ends.
    fn face(&self, surface: &NurbsSurface) -> (Topology, FaceId) {
        let (from, to) = self.around;
        let pole = 0.25 * TAU;
        let end = |second: bool| pole - if second { self.short.1 } else { self.short.0 };
        let edge = |p: (f64, f64), q: (f64, f64)| {
            let (curve, trim) = dome_edge(p, q);
            let EdgeCurve::Circle(c) = &curve else {
                return (curve, trim);
            };
            if p.1 == q.1 {
                return (curve, trim);
            }
            let end = end((if p.1 > q.1 { q.0 } else { p.0 }) == to);
            let off = circle(c.center(), c.normal(), c.radius() + self.off, c.u_axis());
            (off, trim.map(|(a, b)| (a.min(end), b.min(end))))
        };
        let mut corners = vec![(from, Self::BASE), (to, Self::BASE), (to, pole)];
        if self.split > 0.0 {
            corners.insert(2, (to, end(true) - self.split));
            corners.push((from, end(false) - self.split));
        }
        let mut drawing = Drawing {
            topo: Topology::new(),
            at: &on_dome,
            edge: &edge,
            vertices: vec![],
            edges: vec![],
        };
        let wire = drawing.wire(&corners);
        let Drawing {
            mut topo, vertices, ..
        } = drawing;
        let tip = self.at.map_or_else(
            || on_dome(0.0, pole),
            |second| on_dome(if second { to } else { from }, end(second)),
        );
        let holds = [
            on_dome(0.0, pole),
            on_dome(from, end(false)),
            on_dome(to, end(true)),
        ]
        .map(|p| (p - tip).length());
        for (p, vertex) in vertices {
            let stated = if (p - on_dome(0.0, pole)).length() < 1e-9 {
                holds.into_iter().fold(0.0, f64::max) * 1.05 + self.off
            } else {
                1e-7 + self.off
            };
            let p = if (p - on_dome(0.0, pole)).length() < 1e-9 {
                tip
            } else {
                p
            };
            *topo.vertex_mut(vertex).unwrap() = Vertex::new(p, stated);
        }
        let face = Face::new(wire, vec![], FaceSurface::Nurbs(surface.clone()));
        let face = topo.add_face(face);
        (topo, face)
    }
}

/// Two meridians that end short of the pole, at a vertex whose tolerance
/// bridges the gap: on the pole itself, or on the end of either. Each may be
/// split close to the pole, so that its last samples lie as near it as its end.
#[test]
fn a_loose_vertex_at_a_pole_stands_for_it() {
    let surface = restated(&dome(), 1.0, false);
    for around in [(-0.8, 0.2), (0.5, 1.5), (-1.5, 2.5), (2.0, 7.5)] {
        for (short, split) in [
            (1e-4, 0.0),
            (1e-4, 5e-5),
            (4e-3, 0.0),
            (4e-3, 0.3),
            (4e-3, 1e-3),
        ] {
            for at in [None, Some(false), Some(true)] {
                let sector = Pointed {
                    around,
                    short: (short, short),
                    split,
                    off: 0.0,
                    at,
                };
                let (topo, face) = sector.face(&surface);
                let what = format!("{around:?}, {short} short, split {split}, {at:?}");
                holds(
                    &topo,
                    face,
                    sector.area(),
                    sector.area() * RADIUS / 3.0,
                    &what,
                );
            }
        }
    }
}

/// One meridian may stop much farther off than the other, on edges that stand
/// off the dome, and the way over their gap may be the way round the pole or
/// the way past it, or, half a turn apart, neither.
#[test]
fn meridians_come_to_a_pole_however_far_each_stops_short() {
    let widths = [0.01, 0.03, 0.06, 0.3, 1.5, 3.1, 0.5 * TAU, 3.2, 5.5, 6.2];
    let gaps = [
        (4e-3, 1e-3),
        (1e-3, 4e-3),
        (1e-4, 1e-4),
        (0.0, 1e-3),
        (2e-5, 1e-2),
    ];
    for (period, transpose) in [(1.0, false), (TAU, true)] {
        let surface = restated(&dome(), period, transpose);
        for (i, wide) in widths.into_iter().enumerate() {
            for (j, short) in gaps.into_iter().enumerate() {
                // Every width and every gap meets each of these.
                let off = [0.0, 1e-5][(i + j) % 2];
                let at = [None, Some(false), Some(true)][(i + 2 * j) % 3];
                let sector = Pointed {
                    around: (2.0, 2.0 + wide),
                    short,
                    split: 0.0,
                    off,
                    at,
                };
                let (topo, face) = sector.face(&surface);
                let what = format!("{wide} wide, {short:?} short, {off} off, {at:?}, {period}");
                let area = sector.area();
                if wide > 0.1 {
                    holds(&topo, face, area, area * RADIUS / 3.0, &what);
                    continue;
                }
                // A sample's foot is off by a few 1e-9, which is more to a
                // narrow sector. Its tip is up to a hundred times that.
                let read = integrate_face(&topo, face, 5).unwrap();
                for (got, want) in [(read.area, area), (read.volume.abs() * 3.0 / RADIUS, area)] {
                    assert!(
                        (got - want).abs() < 1e-8 * want + 1e-8,
                        "{what}: {got}, not {want}"
                    );
                }
            }
        }
    }
}

/// The cap may be long or flat, and its meridians may stop far short of the
/// pole: however the carrier leans where they end, they come to it.
#[test]
fn meridians_of_a_long_or_flat_cap_come_to_its_pole() {
    let (origin, up) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let pole = 0.25 * TAU;
    for (i, tall) in [0.1, 0.5, 2.0, 10.0].into_iter().enumerate() {
        let stretched = |p: Point3| Point3::new(p.x(), p.y(), p.z() * tall);
        let round = dome();
        let net = round.control_points().iter();
        let cap = NurbsSurface::new(
            2,
            2,
            round.knots_u().to_vec(),
            round.knots_v().to_vec(),
            net.map(|row| row.iter().map(|&p| stretched(p)).collect())
                .collect(),
            round.weights().to_vec(),
        )
        .unwrap();
        let surface = restated(&cap, 1.0, i % 2 == 1);
        let on_cap = |a: f64, b: f64| stretched(on_dome(a, b));
        for half in [0.03, 0.3, 1.2] {
            for (low, shorts) in [(0.6, (0.30, 0.15)), (1.2, (0.004, 0.02))] {
                let end = |a: f64| pole - if a < 0.0 { shorts.0 } else { shorts.1 };
                let edge = |(a, b): (f64, f64), (c, d): (f64, f64)| {
                    let (flat, long) = (RADIUS, RADIUS * tall);
                    if b == d {
                        let level = origin + up * (long * b.sin());
                        let rim = circle(level, up, flat * b.cos(), Vec3::new(1.0, 0.0, 0.0));
                        return (rim, Some((a, c)));
                    }
                    let a = if b > d { c } else { a };
                    let (out, side) = (out(a), out(a).cross(up));
                    let ruling = Ellipse3D::with_axes(origin, side, flat, long, out, up).unwrap();
                    let trim = (b.min(end(a)), d.min(end(a)));
                    (EdgeCurve::Ellipse(ruling), Some(trim))
                };
                let mut drawing = Drawing {
                    topo: Topology::new(),
                    at: &on_cap,
                    edge: &edge,
                    vertices: vec![],
                    edges: vec![],
                };
                let base = pole - low;
                let wire = drawing.wire(&[(-half, base), (half, base), (half, pole)]);
                let Drawing {
                    mut topo, vertices, ..
                } = drawing;
                let tip = on_cap(0.0, pole);
                let holds = [-half, half].map(|a| (on_cap(a, end(a)) - tip).length());
                for (p, vertex) in vertices {
                    let stated = if (p - tip).length() < 1e-9 {
                        1.01 * holds[0].max(holds[1])
                    } else {
                        1e-7
                    };
                    *topo.vertex_mut(vertex).unwrap() = Vertex::new(p, stated);
                }
                let face = Face::new(wire, vec![], FaceSurface::Nurbs(surface.clone()));
                let face = topo.add_face(face);
                // Simpson's rule on the meridian's length times its radius.
                let steps = 2_000_u32;
                let step = low / f64::from(steps);
                let slice = |k: u32| {
                    let (s, c) = step.mul_add(f64::from(k), base).sin_cos();
                    let times = if k == 0 || k == steps {
                        1.0
                    } else {
                        f64::from(2 + 2 * (k % 2))
                    };
                    times * RADIUS * c * RADIUS * s.hypot(tall * c)
                };
                let area = 2.0 * half * step / 3.0 * (0..=steps).map(slice).sum::<f64>();
                let read = integrate_face(&topo, face, 8).unwrap().area;
                assert!(
                    (read - area).abs() < 1e-6 * area,
                    "{tall} tall, {half} to either side, {shorts:?} short: {read}, not {area}"
                );
            }
        }
    }
}

/// The rulings of a slanted cone come to its apex, also where they look
/// parallel from above.
#[test]
fn rulings_of_a_slanted_cone_come_to_its_apex() {
    let (origin, up) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let quarter = 0.25 * TAU;
    let tips = [
        (1.5, -0.5, 1.5),
        (0.0, 0.0, 1.5),
        (3.0, 0.0, 0.5),
        (-0.2, 0.9, 8.0),
    ];
    for (i, (x, y, z)) in tips.into_iter().enumerate() {
        let tip = Point3::new(x, y, z);
        let cone = NurbsSurface::new(
            1,
            2,
            vec![0.0, 0.0, 1.0, 1.0],
            quarters(),
            vec![
                ROUND.map(|(x, y, _)| Point3::new(x, y, 0.0)).to_vec(),
                vec![tip; 9],
            ],
            vec![ROUND.map(|q| q.2).to_vec(); 2],
        )
        .unwrap();
        let surface = restated(&cone, 1.0, i % 2 == 1);
        // Along the ruling at a longitude, from the base to the apex.
        let on_cone = |a: f64, share: f64| {
            let foot = origin + out(a);
            foot + (tip - foot) * share
        };
        for (from, to) in [(0.0, quarter), (-0.4, 0.4), (3.0, 3.1), (-1.0, 1.9)] {
            for shorts in [(0.02, 0.02), (0.005, 0.03)] {
                let end = |a: f64| 1.0 - if a == from { shorts.0 } else { shorts.1 };
                let edge = |(a, r): (f64, f64), (c, s): (f64, f64)| {
                    if r == s {
                        let rim = circle(origin, up, 1.0, Vec3::new(1.0, 0.0, 0.0));
                        return (rim, Some((a, c)));
                    }
                    let a = if r > s { c } else { a };
                    let mut poles = vec![on_cone(a, 0.0), on_cone(a, end(a))];
                    if r > s {
                        poles.reverse();
                    }
                    let ruling = NurbsCurve::new(1, vec![0.0, 0.0, 1.0, 1.0], poles, vec![1.0; 2]);
                    (EdgeCurve::NurbsCurve(ruling.unwrap()), Some((0.0, 1.0)))
                };
                let mut drawing = Drawing {
                    topo: Topology::new(),
                    at: &on_cone,
                    edge: &edge,
                    vertices: vec![],
                    edges: vec![],
                };
                let wire = drawing.wire(&[(from, 0.0), (to, 0.0), (to, 1.0)]);
                let Drawing {
                    mut topo, vertices, ..
                } = drawing;
                let holds = [from, to].map(|a| (on_cone(a, end(a)) - tip).length());
                for (p, vertex) in vertices {
                    let stated = if (p - tip).length() < 1e-9 {
                        1.01 * holds[0].max(holds[1])
                    } else {
                        1e-7
                    };
                    *topo.vertex_mut(vertex).unwrap() = Vertex::new(p, stated);
                }
                let face = Face::new(wire, vec![], FaceSurface::Nurbs(surface.clone()));
                let face = topo.add_face(face);
                // Simpson's rule on the triangles between the apex and the rim.
                let steps = 2_000_u32;
                let step = (to - from) / f64::from(steps);
                let slice = |k: u32| {
                    let a = step.mul_add(f64::from(k), from);
                    let along = Vec3::new(-a.sin(), a.cos(), 0.0);
                    let times = if k == 0 || k == steps {
                        1.0
                    } else {
                        f64::from(2 + 2 * (k % 2))
                    };
                    times * 0.5 * (origin + out(a) - tip).cross(along).length()
                };
                let area = step / 3.0 * (0..=steps).map(slice).sum::<f64>();
                let read = integrate_face(&topo, face, 8).unwrap().area;
                assert!(
                    (read - area).abs() < 1e-6 * area,
                    "apex {tip:?}, {from} to {to}, {shorts:?} short: {read}, not {area}"
                );
            }
        }
    }
}

/// The great circle from one point of the dome to another.
fn great_circle((a, b): (f64, f64), (c, d): (f64, f64)) -> Drawn {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let (p, q) = (on_dome(a, b) - origin, on_dome(c, d) - origin);
    let along = p.cross(q).normalize().unwrap();
    let turn = p.cross(q).length().atan2(p.dot(q));
    let from = p.normalize().unwrap();
    (circle(origin, along, RADIUS, from), Some((0.0, turn)))
}

/// A triangle of great circles on the dome and its closed form. The side into
/// the last corner (1) or out of it (2) is `short` there, and the vertex there
/// states `loose`.
fn triangle(
    surface: &NurbsSurface,
    corners: [(f64, f64); 3],
    (cut, short): (usize, f64),
    loose: f64,
) -> (Topology, FaceId, f64) {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let [p, q, r] = corners.map(|(a, b)| (on_dome(a, b) - origin) * RADIUS.recip());
    // Van Oosterom and Strackee's solid angle.
    let over = p.dot(q) + q.dot(r) + r.dot(p) + 1.0;
    let area = 2.0 * p.dot(q.cross(r)).atan2(over).abs() * RADIUS * RADIUS;
    let edge = |p: (f64, f64), q: (f64, f64)| {
        let (curve, trim) = great_circle(p, q);
        let (a, b) = trim.unwrap();
        let trim = match cut {
            1 if q == corners[2] => (a, b - short),
            2 if p == corners[2] => (a + short, b),
            _ => (a, b),
        };
        (curve, Some(trim))
    };
    let mut drawing = Drawing {
        topo: Topology::new(),
        at: &on_dome,
        edge: &edge,
        vertices: vec![],
        edges: vec![],
    };
    let wire = drawing.wire(&corners);
    let Drawing {
        mut topo, vertices, ..
    } = drawing;
    let tip = on_dome(corners[2].0, corners[2].1);
    for (p, vertex) in vertices {
        let beside = (p - tip).length() < 1e-9;
        let stated = if beside { loose } else { 1e-7 };
        *topo.vertex_mut(vertex).unwrap() = Vertex::new(p, stated);
    }
    let face = Face::new(wire, vec![], FaceSurface::Nurbs(surface.clone()));
    let face = topo.add_face(face);
    (topo, face, area)
}

/// The tip of a triangle just below the pole is no visit to it, though both
/// sides head for the pole as well as for the tip, one ends short of it, and
/// the vertex is loose enough to hold the pole.
#[test]
fn a_triangle_beside_a_pole_keeps_its_own_tip() {
    let surface = restated(&dome(), 1.0, false);
    let pole = 0.25 * TAU;
    for at in [0.0, 0.5 * TAU] {
        for (half, base, tip) in [
            (0.04, 0.012, 0.010),
            (0.004, 0.012, 0.010),
            (0.5, 0.02, 5e-3),
        ] {
            let corners = [
                (at - half, pole - base),
                (at + half, pole - base),
                (at, pole - tip),
            ];
            for (cut, short) in [(1, 5e-4), (2, 5e-4), (1, 1e-6)] {
                let loose = 1.01 * RADIUS * tip;
                let (topo, face, area) = triangle(&surface, corners, (cut, short), loose);
                let read = integrate_face(&topo, face, 5).unwrap().area;
                // The sides are read by the chords of their samples, and the
                // cut is bridged along the side itself.
                assert!(
                    (read - area).abs() < 5e-3 * area,
                    "{at}, {half} wide, {tip} below, side {cut} {short} short: {read}, not {area}"
                );
            }
        }
    }
}

/// What a straight line in the angles from where a side stops to the corner
/// `to` leaves out of the great circle it stands for.
fn left_out(from: (f64, f64), to: (f64, f64), short: f64) -> f64 {
    let (curve, trim) = great_circle(from, to);
    let EdgeCurve::Circle(circle) = curve else {
        return f64::NAN;
    };
    let end = trim.unwrap().1;
    // The place of a point beside `to` round the pole, and its height.
    let angles = |t: f64| {
        let p = circle.evaluate(t);
        let round = p.y().atan2(p.x()) - to.0;
        let round = (round / TAU).round().mul_add(-TAU, round);
        (round, (p.z() / RADIUS).asin())
    };
    let (start, height) = angles(end - short);
    // Under the circle less under the line, over the place round the pole.
    let steps = 2000;
    let mut sum = 0.0;
    let (mut before, mut above) = (start, height);
    for k in 1..=steps {
        let t = short.mul_add(-(1.0 - f64::from(k) / f64::from(steps)), end);
        let (round, on) = angles(t);
        let line = |x: f64| (height - to.1).mul_add(x / start, to.1).sin();
        let gap = 0.5 * (above.sin() - line(before) + on.sin() - line(round));
        sum += gap * (round - before);
        (before, above) = (round, on);
    }
    sum.abs() * RADIUS * RADIUS
}

/// A side that passes close beside the pole turns the faster the nearer it is,
/// so one that ends well before the tip hardly turns yet. It is taken to the
/// tip all the same, and not to the pole beyond.
#[test]
fn a_side_that_passes_beside_a_pole_ends_at_its_tip() {
    let surface = restated(&dome(), 1.0, false);
    let pole = 0.25 * TAU;
    for from in [0.25, -0.1, 3.0] {
        for (wide, base, tip) in [
            (0.25, 0.008, 0.002),
            (0.1, 0.008, 0.002),
            (0.5, 0.008, 0.001),
            (0.25, 0.08, 0.02),
            (0.06, 0.2, 0.004),
        ] {
            for share in [0.3, 1.05, 2.0] {
                // The tip stands over either end of the base, and the side
                // from the other one stops short of it.
                for (cut, over) in [(1, from), (2, from + wide)] {
                    let corners = [(from, pole - base), (from + wide, pole - base)];
                    let corners = [corners[0], corners[1], (over, pole - tip)];
                    let short = share * tip;
                    let loose = 1.1 * RADIUS * tip.max(short);
                    let (topo, face, area) = triangle(&surface, corners, (cut, short), loose);
                    let read = integrate_face(&topo, face, 8).unwrap().area;
                    // The cut is bridged straight in the carrier's parameters.
                    let start = corners[if cut == 1 { 1 } else { 0 }];
                    let area = area - left_out(start, corners[2], short);
                    assert!(
                        (read - area).abs() < 5e-3 * area,
                        "{from}, {wide} wide, {base} to {tip} below, side {cut} {short} short: \
                         {read}, not {area}"
                    );
                }
            }
        }
    }
}

/// A cone's sector comes to its apex however narrow it is, along rulings that
/// stop short of it, plain or as quadratics whose last two poles are one and
/// which stand still there.
#[test]
fn rulings_that_stop_short_of_an_apex_come_to_it() {
    let tip = Point3::new(0.0, 0.0, 0.0);
    let on_cone = |a: f64, r: f64| tip + out(a) * r + Vec3::new(0.0, 0.0, 1.0) * r;
    let base = 1.4;
    let cases = [0.4, 0.03, 1e-3].into_iter().flat_map(|wide| {
        [(0.004, true), (0.2, false), (0.2, true)].map(|(short, still)| (wide, short, still))
    });
    let cone = NurbsSurface::new(
        1,
        2,
        vec![0.0, 0.0, 1.0, 1.0],
        quarters(),
        [2.0, 0.0]
            .map(|r| ROUND.map(|(x, y, _)| Point3::new(r * x, r * y, r)).to_vec())
            .to_vec(),
        [2.0, 0.0].map(|_| ROUND.map(|q| q.2).to_vec()).to_vec(),
    )
    .unwrap();
    for (i, (wide, short, still)) in cases.enumerate() {
        let surface = restated(&cone, 1.0, i % 2 == 1);
        let edge = |(a, r): (f64, f64), (c, s): (f64, f64)| {
            if r == s {
                let level = tip + Vec3::new(0.0, 0.0, r);
                let rim = circle(level, Vec3::new(0.0, 0.0, 1.0), r, Vec3::new(1.0, 0.0, 0.0));
                return (rim, Some((a, c)));
            }
            let (far, near) = (
                on_cone(if r > s { a } else { c }, base),
                if r > s { a } else { c },
            );
            let near = on_cone(near, short);
            let (mut poles, mut knots) = (vec![far, near], vec![0.0, 0.0, 1.0, 1.0]);
            if still {
                poles.push(near);
                knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
            }
            if r < s {
                poles.reverse();
            }
            let weights = vec![1.0; poles.len()];
            let ruling = NurbsCurve::new(poles.len() - 1, knots, poles, weights).unwrap();
            (EdgeCurve::NurbsCurve(ruling), Some((0.0, 1.0)))
        };
        let mut drawing = Drawing {
            topo: Topology::new(),
            at: &on_cone,
            edge: &edge,
            vertices: vec![],
            edges: vec![],
        };
        let wire = drawing.wire(&[(-wide, base), (wide, base), (wide, 0.0)]);
        let Drawing {
            mut topo, vertices, ..
        } = drawing;
        for (p, vertex) in vertices {
            let stated = if (p - tip).length() < 1e-9 {
                1.5 * short
            } else {
                1e-7
            };
            *topo.vertex_mut(vertex).unwrap() = Vertex::new(p, stated);
        }
        let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface)));
        let area = wide * base * base * 2.0_f64.sqrt();
        let read = integrate_face(&topo, face, 5).unwrap().area;
        let what = format!("{wide} wide, {short} short, still {still}");
        assert!(
            (read - area).abs() < 1e-8 * area,
            "{what}: {read}, not {area}"
        );
    }
}

/// The two apices of a bicone flat enough for one vertex to hold both: a
/// sector of either half comes to its own.
#[test]
fn a_vertex_that_holds_two_apices_is_taken_to_the_one_its_edges_come_to() {
    let high = 1e-4;
    let bicone = NurbsSurface::new(
        1,
        2,
        vec![0.0, 0.0, 0.5, 1.0, 1.0],
        quarters(),
        [(0.0, -high), (1.0, 0.0), (0.0, high)]
            .map(|(r, z)| ROUND.map(|(x, y, _)| Point3::new(r * x, r * y, z)).to_vec())
            .to_vec(),
        [(); 3].map(|()| ROUND.map(|q| q.2).to_vec()).to_vec(),
    )
    .unwrap();
    let short = 4e-4;
    for (upper, amid) in [(true, 0.2), (false, 0.2), (true, 2.9), (false, -1.4)] {
        let side = if upper { high } else { -high };
        let mut topo = Topology::new();
        let on = |a: f64, r: f64| Point3::new(r * a.cos(), r * a.sin(), side * (1.0 - r));
        let (from, to) = (amid - 0.25 * TAU, amid + 0.25 * TAU);
        let [a, b] = [from, to].map(|a| topo.add_vertex(Vertex::new(on(a, 1.0), 1e-7)));
        let tip = topo.add_vertex(Vertex::new(on(0.0, 0.0), 5e-4));
        let up = Vec3::new(0.0, 0.0, 1.0);
        let rim = circle(on(0.0, 1.0) - out(0.0), up, 1.0, out(0.0));
        let mut base = Edge::new(a, b, rim);
        base.set_trim(Some((from, to)));
        let base = topo.add_edge(base);
        let [first, second] = [(a, from), (b, to)].map(|(foot, along)| {
            let poles = vec![on(along, 1.0), on(along, short)];
            let ruling = NurbsCurve::new(1, vec![0.0, 0.0, 1.0, 1.0], poles, vec![1.0; 2]);
            let mut edge = Edge::new(foot, tip, EdgeCurve::NurbsCurve(ruling.unwrap()));
            edge.set_trim(Some((0.0, 1.0)));
            topo.add_edge(edge)
        });
        // On the left about the carrier's normal, which points inward.
        let uses = if upper {
            [(first, true), (second, false), (base, false)]
        } else {
            [(base, true), (second, true), (first, false)]
        };
        let uses = uses
            .into_iter()
            .map(|(edge, way)| OrientedEdge::new(edge, way));
        let wire = topo.add_wire(Wire::new(uses.collect(), true).unwrap());
        let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(bicone.clone())));
        let area = 0.25 * TAU * high.hypot(1.0);
        let read = integrate_face(&topo, face, 8).unwrap().area;
        assert!(
            (read - area).abs() < 1e-8,
            "upper {upper}, about {amid}: {read}, not {area}"
        );
    }
}

/// A corner of a strip beside the pole is no visit to it, though its vertex
/// is loose enough to hold the pole and its edges end a hair apart.
#[test]
fn a_loose_corner_beside_a_pole_stays_beside_it() {
    let surface = restated(&dome(), 1.0, false);
    let pole = 0.25 * TAU;
    for (from, to) in [(0.5, 1.5), (-0.8, 0.2), (2.0, 7.5)] {
        for (upper, lower) in [(0.010, 0.012), (0.001, 0.3)] {
            // The upper rim or a side stops short, at either end.
            for (shortened, gap) in [(0, 1e-4), (1, 1e-4), (2, 1e-5), (3, 1e-5)] {
                let edge = |p: (f64, f64), q: (f64, f64)| {
                    let (curve, trim) = dome_edge(p, q);
                    let (a, b) = trim.unwrap();
                    let rim = p.1 == q.1 && p.1 > pole - 0.5 * (upper + lower);
                    let trim = match shortened {
                        0 if rim => (a + (b - a).signum() * gap, b),
                        1 if rim => (a, b - (b - a).signum() * gap),
                        2 if p.1 < q.1 => (a, b - gap),
                        3 if p.1 > q.1 => (a - gap, b),
                        _ => (a, b),
                    };
                    (curve, Some(trim))
                };
                let mut drawing = Drawing {
                    topo: Topology::new(),
                    at: &on_dome,
                    edge: &edge,
                    vertices: vec![],
                    edges: vec![],
                };
                let (low, high) = (pole - lower, pole - upper);
                let wire = drawing.wire(&[(from, low), (to, low), (to, high), (from, high)]);
                let Drawing {
                    mut topo, vertices, ..
                } = drawing;
                for (p, vertex) in vertices {
                    let beside = (p - on_dome(0.0, pole)).length() < 1.01 * RADIUS * upper;
                    let stated = if beside { 1.05 * RADIUS * upper } else { 1e-7 };
                    *topo.vertex_mut(vertex).unwrap() = Vertex::new(p, stated);
                }
                let face = Face::new(wire, vec![], FaceSurface::Nurbs(surface.clone()));
                let face = topo.add_face(face);
                let area = RADIUS * RADIUS * (to - from) * (high.sin() - low.sin());
                let read = integrate_face(&topo, face, 5).unwrap();
                // The feet of a rim this near the pole turn by a few 1e-8. Over
                // the gap the outline runs from the rim's last sample, under
                // 0.02 rad before its end, to the next edge's first.
                let cut = 0.02 * RADIUS * RADIUS * upper * gap;
                for (got, want) in [(read.area, area), (read.volume.abs() * 3.0 / RADIUS, area)] {
                    assert!(
                        (got - want).abs() < 1e-6 * want + cut,
                        "{from} to {to}, {upper} below, edge {shortened}: {got}, not {want}"
                    );
                }
            }
        }
    }
}

/// Edges that wind on their way to a cone's apex and stop up to half way short
/// of it, at a vertex put on it: the boundary goes there however they turn.
#[test]
fn winding_edges_come_to_the_apex_their_vertex_is_put_on() {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let on_cone = |a: f64, r: f64| Point3::new(0.0, 0.0, 0.0) + out(a) * r + up * r;
    let cone = NurbsSurface::new(
        1,
        2,
        vec![0.0, 0.0, 1.0, 1.0],
        quarters(),
        [0.04, 0.0]
            .map(|r| ROUND.map(|(x, y, _)| Point3::new(r * x, r * y, r)).to_vec())
            .to_vec(),
        [0.04, 0.0].map(|_| ROUND.map(|q| q.2).to_vec()).to_vec(),
    )
    .unwrap();
    let base = 0.03;
    for transpose in [false, true] {
        let surface = restated(&cone, 1.0, transpose);
        // Where each edge meets the apex, how it winds on the way there, by
        // the square of how far it still is, and how far short it stops.
        for (wide, winds, short) in [
            (0.16, [0.0, 3.9], 0.02),
            (0.16, [0.0, -39.0], 0.01),
            (0.5, [-200.0, 150.0], 0.015),
            (0.06, [40.0, 40.0], 0.02),
            (1.4, [300.0, -100.0], 0.002),
        ] {
            let at = |side: usize, r: f64| [-0.3 * wide, 0.7 * wide][side] + winds[side] * r * r;
            let edge = |(a, r): (f64, f64), (c, s): (f64, f64)| {
                if r == s {
                    let rim = circle(on_cone(0.0, r) - out(0.0) * r, up, r, out(0.0));
                    return (rim, Some((a, c)));
                }
                let side = usize::from(if r > s { a } else { c } > at(0, base) + 1e-9);
                let mut points: Vec<Point3> = (0..=64)
                    .map(|i| (base - short).mul_add(f64::from(i) / 64.0, short))
                    .map(|r| on_cone(at(side, r), r))
                    .collect();
                if r > s {
                    points.reverse();
                }
                let curve = interpolate(&points, 3).unwrap();
                let trim = curve.domain();
                (EdgeCurve::NurbsCurve(curve), Some(trim))
            };
            let mut drawing = Drawing {
                topo: Topology::new(),
                at: &on_cone,
                edge: &edge,
                vertices: vec![],
                edges: vec![],
            };
            let (from, to) = (at(0, base), at(1, base));
            let wire = drawing.wire(&[(from, base), (to, base), (to, 0.0)]);
            let Drawing {
                mut topo, vertices, ..
            } = drawing;
            for (p, vertex) in vertices {
                let tip = (p - on_cone(0.0, 0.0)).length() < 1e-9;
                let stated = if tip { 1.5 * short } else { 1e-7 };
                *topo.vertex_mut(vertex).unwrap() = Vertex::new(p, stated);
            }
            let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface.clone())));
            // Beyond their ends the edges are run on at the places they have
            // there: a flat triangle of the cone's own development.
            let (high, low) = (base * base, short * short);
            let bend = winds[1] - winds[0];
            let area = 2.0_f64.sqrt()
                * (0.5 * wide).mul_add(high, 0.25 * bend * high.mul_add(high, low * low));
            let read = integrate_face(&topo, face, 8).unwrap().area;
            let what = format!("{wide} wide, {winds:?}, {short} short, transposed {transpose}");
            assert!(
                (read - area).abs() < 1e-6 * area,
                "{what}: {read}, not {area}"
            );
            let alone = integrate_face_area(&topo, face, 8).unwrap();
            assert!((alone - area).abs() < 1e-6 * area, "{what}: area {alone}");
        }
    }
}

/// A strip of a whole ball from pole to pole comes to both, whichever of its
/// edges stop short, wind on their way there, or end on the pole itself.
#[test]
fn a_strip_that_stops_short_of_two_poles_comes_to_both() {
    // The ball round its axis along `u`, and up half a turn along `v`.
    let half = [
        (0.0, -1.0, 1.0),
        (1.0, -1.0, FRAC_1_SQRT_2),
        (1.0, 0.0, 1.0),
        (1.0, 1.0, FRAC_1_SQRT_2),
        (0.0, 1.0, 1.0),
    ];
    let ball = NurbsSurface::new(
        2,
        2,
        vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
        quarters(),
        half.map(|(c, z, _)| {
            ROUND
                .map(|(x, y, _)| Point3::new(RADIUS * c * x, RADIUS * c * y, RADIUS * z))
                .to_vec()
        })
        .to_vec(),
        half.map(|p| ROUND.map(|q| p.2 * q.2).to_vec()).to_vec(),
    )
    .unwrap();
    let pole = 0.25 * TAU;
    // Narrow strips, and wide ones whose edges are nearest to each other on the
    // other side of the ball; over the seam and clear of it.
    let strips = [(0.4, 0.0), (5.5, 3.0), (0.4, 3.0), (5.5, 0.0), (3.1, 1.0)];
    for (transpose, (wide, amid)) in [false, true]
        .into_iter()
        .flat_map(|t| strips.map(|strip| (t, strip)))
    {
        let surface = restated(&ball, 1.0, transpose);
        // How far the two edges at either pole stop short of it, the south one
        // first, and how far they wind by the square of the latitude: alike,
        // so the strip is as wide all the way where both stop at one place.
        for (short, winds) in [
            ([(0.1_f64, 0.1), (0.2, 0.2)], [0.0_f64, 0.0]),
            ([(0.35, 0.35), (0.18, 0.18)], [0.0, 0.6]),
            ([(0.02, 0.3), (0.2, 0.001)], [0.0, 0.0]),
            ([(0.2, 0.2), (0.3, 0.05)], [-0.4, 0.0]),
            ([(0.0, 0.0), (0.15, 0.15)], [0.0, 0.5]),
            ([(0.25, 0.25), (0.0, 0.0)], [0.3, 0.0]),
        ] {
            // A strip lies within one turn round the ball, winding and all.
            let winds = winds.map(|wind| if wide > 5.0 { 0.25 * wind } else { wind });
            let mut topo = Topology::new();
            let up = Vec3::new(0.0, 0.0, 1.0);
            let origin = Point3::new(0.0, 0.0, 0.0);
            let mut vertex = |p: Point3, stated: f64| topo.add_vertex(Vertex::new(p, stated));
            let tips = [0, 1].map(|end| {
                let far: f64 = short[end].0.max(short[end].1);
                let sign = if end == 0 { -1.0 } else { 1.0 };
                vertex(origin + up * (sign * RADIUS), 1e-7 + 1.05 * RADIUS * far)
            });
            let sides = [amid + 0.5 * wide, amid - 0.5 * wide];
            let middles = sides.map(|a| vertex(on_dome(a, 0.0), 1e-7));
            // Up the one side and down the other.
            let mut uses = Vec::new();
            for (side, end) in [(0, 0), (0, 1), (1, 1), (1, 0)] {
                let stop = if side == 0 {
                    short[end].0
                } else {
                    short[end].1
                };
                let last = pole - stop;
                let sign = if end == 0 { -1.0 } else { 1.0 };
                let points: Vec<Point3> = (0..=96)
                    .map(|i| last * f64::from(i) / 96.0)
                    .map(|b| on_dome(winds[end].mul_add(b * b, sides[side]), sign * b))
                    .collect();
                let curve = interpolate(&points, 3).unwrap();
                let trim = curve.domain();
                let mut edge = Edge::new(middles[side], tips[end], EdgeCurve::NurbsCurve(curve));
                edge.set_trim(Some(trim));
                let to_the_pole = (side == 0) == (end == 1);
                uses.push(OrientedEdge::new(topo.add_edge(edge), to_the_pole));
            }
            // The face lies on the left of its wire, about the carrier's own
            // normal. It points into the ball, and out of it with the
            // parameters exchanged.
            if !transpose {
                uses.reverse();
                for used in &mut uses {
                    *used = OrientedEdge::new(used.edge(), !used.is_forward());
                }
            }
            let wire = topo.add_wire(Wire::new(uses, true).unwrap());
            let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface.clone())));
            let area = 2.0 * wide * RADIUS * RADIUS;
            let read = integrate_face(&topo, face, 8).unwrap();
            let alone = integrate_face_area(&topo, face, 8).unwrap();
            let what = format!(
                "{wide} wide about {amid}, {short:?} short, wind {winds:?}, transposed {transpose}"
            );
            for got in [read.area, alone, read.volume.abs() * 3.0 / RADIUS] {
                assert!(
                    (got - area).abs() < 1e-6 * area,
                    "{what}: {got}, not {area}"
                );
            }
        }
    }
}
