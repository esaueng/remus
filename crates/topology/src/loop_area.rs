//! The vector area a loop encloses, read off its curves.
//!
//! A polygon through samples of a loop has the wrong area by what its chords
//! cut off, which grows with the square of the loop's size, while the area of
//! a thin strip grows with its width: round a strip 0.12 wide and 100 across,
//! sixteen chords an arc cut off ten times the strip, and one side of it cut in
//! two turned the sign over.

use remus_math::nurbs::curve::NurbsCurve;
use remus_math::quadrature::gauss_kronrod_points;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};

use crate::edge::{Edge, EdgeCurve};
use crate::vertex::VertexId;
use crate::wire::{OrientedEdge, WireId};
use crate::{Topology, TopologyError};

/// The vector area of a loop, and how much of it says nothing.
#[derive(Debug, Clone, Copy)]
pub struct LoopArea {
    /// It points along the normal the loop runs counter-clockwise about, as
    /// long as the area the loop encloses there.
    pub vector: Vec3,
    /// What the loop's own tolerance, rounding and the reading of its splines
    /// may be off by.
    pub doubt: f64,
}

impl LoopArea {
    /// Whether the loop runs counter-clockwise about the unit vector `normal`,
    /// and `None` for one that encloses too little to tell, or lies across it.
    #[must_use]
    pub fn turns_left_about(&self, normal: Vec3) -> Option<bool> {
        let along = self.vector.dot(normal);
        (along.abs() > self.doubt && along.abs() >= 0.5 * self.vector.length())
            .then_some(along > 0.0)
    }
}

/// The vector area of the loop `wire`, running the way its edges are stored.
///
/// It is the area of the polygon through the ends of its curves, and what lies
/// between each curve and its chord: in closed form for a conic, and span by
/// span for a spline. `None` where an edge does not state which part of its
/// curve it is.
///
/// # Errors
/// Returns an error when a topology lookup fails.
pub fn loop_area(topo: &Topology, wire: WireId) -> Result<Option<LoopArea>, TopologyError> {
    let mut sum = Sum::new();
    let mut at = None;
    for &used in topo.wire(wire)?.edges() {
        let edge = topo.edge(used.edge())?;
        let Ok((mut t0, mut t1)) = edge.strict_domain() else {
            return Ok(None);
        };
        let forward = runs_forward(topo, edge, used, at)?;
        at = Some(if forward { edge.end() } else { edge.start() });
        let start = topo.vertex(edge.start())?.point();
        let end = topo.vertex(edge.end())?.point();
        if !forward {
            (t0, t1) = (t1, t0);
        }
        // A marched conic may run against its own vertices.
        let from = if forward { start } else { end };
        let point = |t: f64| edge.curve().evaluate_with_endpoints(t, start, end);
        if edge.start() != edge.end() && (point(t0) - from).length() > (point(t1) - from).length() {
            (t0, t1) = (t1, t0);
        }
        sum.add(edge.curve(), [t0, t1], [point(t0), point(t1)]);
    }
    Ok(Some(sum.close()))
}

/// Whether a loop that has come to the vertex `at` runs along `used` from its
/// start: told by the vertex they share or the nearer one, as wires hold edges
/// in order but not every stored direction chains.
fn runs_forward(
    topo: &Topology,
    edge: &Edge,
    used: OrientedEdge,
    at: Option<VertexId>,
) -> Result<bool, TopologyError> {
    let Some(at) = at.filter(|_| edge.start() != edge.end()) else {
        return Ok(used.is_forward());
    };
    if edge.start() == at || edge.end() == at {
        return Ok(edge.start() == at);
    }
    let last = topo.vertex(at)?.point();
    let [start, end] = [edge.start(), edge.end()]
        .map(|vertex| topo.vertex(vertex).map(|v| (v.point() - last).length()));
    Ok(start? <= end?)
}

/// Twice the area so far: of the fan of chords from the loop's first point, and
/// of what lies between the curves and their chords.
struct Sum {
    first: Option<Point3>,
    last: Point3,
    twice: Vec3,
    length: f64,
    /// How far out the numbers reach that the points come from.
    reach: f64,
    doubt: f64,
    /// How many spans of splines were read in halves.
    halvings: usize,
}

impl Sum {
    const fn new() -> Self {
        Self {
            first: None,
            last: ORIGIN,
            twice: Vec3::new(0.0, 0.0, 0.0),
            length: 0.0,
            reach: 0.0,
            doubt: 0.0,
            halvings: 0,
        }
    }

    fn go_to(&mut self, point: Point3) {
        if let Some(first) = self.first {
            self.twice += (self.last - first).cross(point - first);
        } else {
            self.first = Some(point);
        }
        self.last = point;
        self.reach = self.reach.max((point - ORIGIN).length());
    }

    /// One curve of the loop from `t0` to `t1`, and its points there.
    fn add(&mut self, curve: &EdgeCurve, [t0, t1]: [f64; 2], [from, to]: [Point3; 2]) {
        self.go_to(from);
        let turn = t1 - t0;
        // Twice the area between the curve and its chord, its length and how
        // far out its numbers reach.
        let (between, length, reach) = match curve {
            EdgeCurve::Line => (NOTHING, (to - from).length(), 0.0),
            EdgeCurve::NurbsCurve(spline) => (NOTHING, self.along_spline(spline, t0, t1), 0.0),
            EdgeCurve::Circle(c) => (
                c.u_axis().cross(c.v_axis()) * (c.radius() * c.radius() * less_sine(turn)),
                c.radius() * turn.abs(),
                (c.center() - ORIGIN).length() + c.radius(),
            ),
            EdgeCurve::Ellipse(c) => (
                c.u_axis().cross(c.v_axis()) * (c.semi_major() * c.semi_minor() * less_sine(turn)),
                c.semi_major() * turn.abs(),
                (c.center() - ORIGIN).length() + c.semi_major(),
            ),
            EdgeCurve::Hyperbola(c) => (
                c.u_axis().cross(c.v_axis()) * (c.semi_major() * c.semi_minor() * less_sinh(turn)),
                c.arc_length(t0, t1).abs(),
                (c.center() - ORIGIN).length() + (from - c.center()).length(),
            ),
            // `P(t) = V + t U + t²/4f A`.
            EdgeCurve::Parabola(c) => (
                c.u_axis().cross(c.axis_dir()) * (turn * turn * turn / (12.0 * c.focal_length())),
                c.arc_length(t0, t1).abs(),
                (c.vertex() - ORIGIN).length(),
            ),
        };
        self.go_to(to);
        self.twice += between;
        self.length += length;
        self.reach = self.reach.max(reach);
    }

    /// The spans of a spline from `t0` to `t1`; its length there.
    ///
    /// A span the rule does not read to the loop's own tolerance, or as far as
    /// its numbers tell, is read in halves: weights far apart crowd most of an
    /// arc into a little of its parameter.
    fn along_spline(&mut self, spline: &NurbsCurve, t0: f64, t1: f64) -> f64 {
        let (low, high) = (t0.min(t1), t0.max(t1));
        let mut stops = vec![low];
        for &knot in spline.knots() {
            if knot > stops[stops.len() - 1] && knot < high {
                stops.push(knot);
            }
        }
        stops.push(high);
        if t0 > t1 {
            stops.reverse();
        }
        let rule = gauss_kronrod_points(7);
        let spans = stops.windows(2).rev();
        let mut left: Vec<_> = spans.map(|span| (span[0], span[1])).collect();
        let most = self.halvings + MOST_HALVINGS;
        let mut length = 0.0;
        while let Some((start, end)) = left.pop() {
            let (half, middle) = (0.5 * (end - start), 0.5 * (start + end));
            let from = spline.evaluate(start) - ORIGIN;
            let (mut fine, mut coarse, mut run) = (NOTHING, NOTHING, 0.0);
            for (k, node) in rule.kronrod.iter().enumerate() {
                let [at, along, _] = spline.derivatives2(half.mul_add(node.x, middle));
                let swept = (at - from).cross(along) * half;
                fine += swept * node.w;
                if k % 2 == 1 {
                    coarse += swept * rule.gauss[k / 2].w;
                }
                run += along.length() * half.abs() * node.w;
            }
            let doubt = 0.5 * (fine - coarse).length();
            if doubt > self.slack(from.length()) * run && self.halvings < most {
                self.halvings += 1;
                left.push((middle, end));
                left.push((start, middle));
                continue;
            }
            self.go_to(spline.evaluate(end));
            self.twice += fine;
            length += run;
            self.doubt += doubt;
        }
        length
    }

    /// How far off a curve may be whose numbers reach `reach`.
    fn slack(&self, reach: f64) -> f64 {
        let reach = self.reach.max(reach);
        16.0f64.mul_add(f64::EPSILON * reach, Tolerance::new().linear)
    }

    fn close(self) -> LoopArea {
        LoopArea {
            vector: self.twice * 0.5,
            doubt: self.length.mul_add(self.slack(0.0), self.doubt),
        }
    }
}

/// How many spans of one spline are halved at most to read its area. An arc
/// whose ends weigh a hundred million to one needs 14.
const MOST_HALVINGS: usize = 64;

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);
const NOTHING: Vec3 = Vec3::new(0.0, 0.0, 0.0);

/// `x - sin x`, without cancelling where `x` is small.
fn less_sine(x: f64) -> f64 {
    if x.abs() > 0.5 {
        x - x.sin()
    } else {
        cube_series(x, -x * x)
    }
}

/// `x - sinh x`, without cancelling where `x` is small.
fn less_sinh(x: f64) -> f64 {
    if x.abs() > 0.5 {
        x - x.sinh()
    } else {
        -cube_series(x, x * x)
    }
}

/// `x³/3! + x³y/5! + x³y²/7! + ...`
fn cube_series(x: f64, y: f64) -> f64 {
    let tail = [156.0, 110.0, 72.0, 42.0, 20.0]
        .into_iter()
        .fold(1.0_f64, |sum, by| (y / by).mul_add(sum, 1.0));
    x * x * x / 6.0 * tail
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use std::f64::consts::{FRAC_1_SQRT_2, PI};

    use remus_math::curves::{Circle3D, Ellipse3D, Hyperbola3D, Parabola3D};

    use super::*;
    use crate::vertex::Vertex;
    use crate::wire::Wire;

    const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);

    /// A loop of curves, each over a range of its parameter, joined by lines
    /// where one does not begin where the last ended; run the other way round
    /// for `back`.
    fn looped(topo: &mut Topology, curves: &[(EdgeCurve, f64, f64)], back: bool) -> WireId {
        let mut uses = Vec::new();
        let mut ends = Vec::new();
        for (curve, t0, t1) in curves {
            let [from, to] = [*t0, *t1].map(|t| curve.evaluate_with_endpoints(t, ORIGIN, ORIGIN));
            let [start, end] = [from, to].map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
            let mut edge = Edge::new(start, end, curve.clone());
            edge.set_trim(Some((*t0, *t1)));
            ends.push((start, end));
            uses.push(OrientedEdge::new(topo.add_edge(edge), true));
        }
        let mut all = Vec::new();
        for (k, used) in uses.into_iter().enumerate() {
            all.push(used);
            let (from, to) = (ends[k].1, ends[(k + 1) % ends.len()].0);
            let line = topo.add_edge(Edge::new(from, to, EdgeCurve::Line));
            all.push(OrientedEdge::new(line, true));
        }
        if back {
            all.reverse();
            for used in &mut all {
                *used = OrientedEdge::new(used.edge(), !used.is_forward());
            }
        }
        topo.add_wire(Wire::new(all, true).unwrap())
    }

    /// The area of the same loop from many short chords, taken to the limit.
    fn chorded(curves: &[(EdgeCurve, f64, f64)]) -> Vec3 {
        let [coarse, fine] = [2000_u32, 4000].map(|n| {
            let points: Vec<Vec3> = curves
                .iter()
                .flat_map(|(curve, t0, t1)| {
                    (0..=n).map(move |k| {
                        let t = (t1 - t0).mul_add(f64::from(k) / f64::from(n), *t0);
                        curve.evaluate_with_endpoints(t, ORIGIN, ORIGIN) - ORIGIN
                    })
                })
                .collect();
            let mut sum = NOTHING;
            for (k, &p) in points.iter().enumerate() {
                let next = points[(k + 1) % points.len()];
                sum += (p - points[0]).cross(next - points[0]) * 0.5;
            }
            sum
        });
        fine + (fine - coarse) * (1.0 / 3.0)
    }

    fn strip(radii: [f64; 2], sweep: f64, pieces: u32, at: Point3) -> Vec<(EdgeCurve, f64, f64)> {
        let [inner, outer] = radii.map(|r| Circle3D::new(at, UP, r).unwrap());
        let piece = sweep / f64::from(pieces);
        std::iter::once((EdgeCurve::Circle(outer), 0.0, sweep))
            .chain((0..pieces).rev().map(|k| {
                let from = f64::from(k + 1) * piece;
                (EdgeCurve::Circle(inner.clone()), from, from - piece)
            }))
            .collect()
    }

    #[test]
    fn a_thin_strip_has_its_own_area_however_its_arcs_are_cut() {
        for (radius, width) in [(100.0, 0.12), (1000.0, 1e-3), (1.0, 1e-5)] {
            for pieces in [1, 2, 3, 7] {
                for at in [ORIGIN, Point3::new(3e4, -2e4, 1e4)] {
                    let sweep = f64::to_radians(340.0);
                    let curves = strip([radius - width, radius], sweep, pieces, at);
                    let want = sweep * width * 0.5f64.mul_add(-width, radius);
                    for back in [false, true] {
                        let mut topo = Topology::new();
                        let wire = looped(&mut topo, &curves, back);
                        let area = loop_area(&topo, wire).unwrap().unwrap();
                        let along = area.vector.dot(UP);
                        let want = if back { -want } else { want };
                        assert!((along - want).abs() < 1e-7 * radius, "{along} for {want}");
                        assert_eq!(area.turns_left_about(UP), Some(!back));
                        assert_eq!(area.turns_left_about(-UP), Some(back));
                        assert_eq!(area.turns_left_about(Vec3::new(1.0, 0.0, 0.0)), None);
                    }
                }
            }
        }
    }

    #[test]
    fn a_strip_no_wider_than_the_tolerance_tells_nothing() {
        let mut topo = Topology::new();
        let curves = strip([1.0 - 5e-8, 1.0], 6.0, 2, ORIGIN);
        let wire = looped(&mut topo, &curves, false);
        let area = loop_area(&topo, wire).unwrap().unwrap();
        assert_eq!(area.turns_left_about(UP), None);
    }

    #[test]
    fn every_curve_adds_what_lies_between_it_and_its_chord() {
        let at = Point3::new(3.0, -2.0, 5.0);
        let (normal, along) = (Vec3::new(0.3, -0.2, 0.9), Vec3::new(1.0, 0.4, 0.1));
        let ellipse = Ellipse3D::new(at, normal, 3.0, 1.2).unwrap();
        let hyperbola = Hyperbola3D::with_axes(at, normal, along, 2.0, 0.7).unwrap();
        let parabola = Parabola3D::with_axes(at, along, normal, 0.6).unwrap();
        let circle = Circle3D::new(at, normal, 2.5).unwrap();
        let point = |x: f64, y: f64| Point3::new(x, y, 0.5 * x);
        let cubic = NurbsCurve::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 0.3, 0.7, 1.0, 1.0, 1.0, 1.0],
            vec![
                point(0.0, 0.0),
                point(1.0, 2.0),
                point(3.0, 1.0),
                point(4.0, -2.0),
                point(5.0, 3.0),
                point(7.0, 0.0),
            ],
            vec![1.0, 2.0, 0.5, 1.0, 1.5, 1.0],
        )
        .unwrap();
        for (curve, ranges) in [
            (
                EdgeCurve::Circle(circle),
                [[0.1, 6.2], [2.0, 2.3], [4.0, 0.5]],
            ),
            (
                EdgeCurve::Ellipse(ellipse),
                [[0.1, 6.2], [2.0, 2.3], [4.0, 0.5]],
            ),
            (
                EdgeCurve::Hyperbola(hyperbola),
                [[-1.5, 2.0], [0.3, 0.6], [1.0, -1.0]],
            ),
            (
                EdgeCurve::Parabola(parabola),
                [[-1.5, 2.0], [0.3, 0.6], [1.0, -1.0]],
            ),
            (
                EdgeCurve::NurbsCurve(cubic),
                [[0.0, 1.0], [0.2, 0.8], [0.9, 0.1]],
            ),
        ] {
            for [t0, t1] in ranges {
                let curves = [(curve.clone(), t0, t1)];
                let mut topo = Topology::new();
                let wire = looped(&mut topo, &curves, false);
                let area = loop_area(&topo, wire).unwrap().unwrap();
                let want = chorded(&curves);
                let off = (area.vector - want).length();
                let name = curve.type_tag();
                assert!(off < 1e-9 * want.length(), "{name} {t0} {t1}: {off:e}");
                let unit = want.normalize().unwrap();
                assert_eq!(area.turns_left_about(unit), Some(true), "{name} {t0} {t1}");
            }
        }
    }

    /// A circle as four rational quarters, its first split from the rest by a
    /// knot 1e-9 of the way along.
    #[test]
    fn a_rational_circle_encloses_a_disc() {
        let corner = |k: usize| {
            let (x, y) = [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (-1.0, 1.0)][k % 4];
            if (k / 4_usize).is_multiple_of(2) {
                (x, y)
            } else {
                (-x, -y)
            }
        };
        let poles = (0..9).map(|k| {
            let (x, y) = corner(k);
            Point3::new(2.0 * x + 40.0, 2.0 * y, 1.0)
        });
        let weights = (0..9).map(|k| if k % 2 == 0 { 1.0 } else { FRAC_1_SQRT_2 });
        let knots = [0.0, 1e-9, 0.5, 0.75, 1.0].map(|t| [t; 2]).concat();
        let knots = [vec![0.0], knots, vec![1.0]].concat();
        let circle = NurbsCurve::new(2, knots, poles.collect(), weights.collect()).unwrap();
        for (t0, t1) in [(0.0, 1.0), (1.0, 0.0)] {
            let mut topo = Topology::new();
            let v = topo.add_vertex(Vertex::new(Point3::new(42.0, 0.0, 1.0), 1e-7));
            let mut edge = Edge::new(v, v, EdgeCurve::NurbsCurve(circle.clone()));
            edge.set_trim(Some((t0, t1)));
            let used = OrientedEdge::new(topo.add_edge(edge), true);
            let wire = topo.add_wire(Wire::new(vec![used], true).unwrap());
            let area = loop_area(&topo, wire).unwrap().unwrap();
            let want = if t1 > t0 { 4.0 * PI } else { -4.0 * PI };
            assert!(
                (area.vector.dot(UP) - want).abs() < 1e-9,
                "{:?}",
                area.vector
            );
            assert!(area.doubt < 1e-4);
        }
    }

    /// The quadratic of a circle's arc whose end weighs `heavy` times its start:
    /// the same points, crowded towards one end of its parameter.
    fn heavy_arc(radius: f64, from: f64, to: f64, heavy: f64) -> EdgeCurve {
        let half = 0.5 * (to - from);
        let at = |turn: f64, r: f64| Point3::new(r * turn.cos(), r * turn.sin(), 0.0);
        let poles = vec![
            at(from, radius),
            at(from + half, radius / half.cos()),
            at(to, radius),
        ];
        let weights = vec![1.0, heavy.sqrt() * half.cos(), heavy];
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        EdgeCurve::NurbsCurve(NurbsCurve::new(2, knots, poles, weights).unwrap())
    }

    /// A strip between two such arcs keeps its area and its side, however much
    /// their ends weigh and wherever they are split.
    #[test]
    fn a_thin_strip_has_its_own_area_however_its_arcs_are_weighed() {
        let (inner, outer) = (999.6, 1000.0);
        let [from, split, to] = [-90.0_f64, 80.0, 90.0].map(f64::to_radians);
        let want = 0.5 * (to - from) * (outer * outer - inner * inner);
        for heavy in [1.0, 16.0, 1.0 / 16.0, 1e4, 1e8] {
            let curves = [
                (heavy_arc(outer, from, split, heavy), 0.0, 1.0),
                (heavy_arc(outer, split, to, heavy), 0.0, 1.0),
                (heavy_arc(inner, split, to, heavy), 1.0, 0.0),
                (heavy_arc(inner, from, split, heavy), 1.0, 0.0),
            ];
            for back in [false, true] {
                let mut topo = Topology::new();
                let wire = looped(&mut topo, &curves, back);
                let area = loop_area(&topo, wire).unwrap().unwrap();
                let along = area.vector.dot(UP) * if back { -1.0 } else { 1.0 };
                assert!((along - want).abs() < 1e-3, "{heavy}: {along} for {want}");
                assert!(area.doubt < 1e-2, "{heavy}: {}", area.doubt);
                assert_eq!(area.turns_left_about(UP), Some(!back), "{heavy}");
            }
        }
    }

    /// An arc is halved only for its weights: where it lies far out, its spans
    /// disagree by their rounding, and no halving mends that.
    #[test]
    fn an_arc_is_halved_for_its_weights_and_not_for_its_place() {
        let [from, to] = [-1.2_f64, 1.0];
        let far = Vec3::new(2e10, -1.46e10, 3.4e9);
        for reach in [0.0, 1e-4, 1e-2, 1.0] {
            for (heavy, most) in [(1.0, 1), (16.0, 4), (1e8, 16)] {
                let EdgeCurve::NurbsCurve(arc) = heavy_arc(1000.0, from, to, heavy) else {
                    unreachable!()
                };
                let poles = arc.control_points().iter().map(|p| *p + far * reach);
                let arc = NurbsCurve::new(
                    2,
                    arc.knots().to_vec(),
                    poles.collect(),
                    arc.weights().to_vec(),
                )
                .unwrap();
                let mut sum = Sum::new();
                sum.go_to(arc.evaluate(0.0));
                sum.along_spline(&arc, 0.0, 1.0);
                assert!(sum.halvings <= most, "{reach}, {heavy}: {}", sum.halvings);
            }
        }
    }

    /// A half disc whose arc is stored as used the wrong way, and one whose
    /// arc runs against its own vertices, enclose what they enclose.
    #[test]
    fn a_loop_is_followed_where_its_stored_directions_do_not_chain() {
        for (against, flag) in [(false, false), (true, true), (true, false)] {
            let mut topo = Topology::new();
            let [a, b] =
                [1.0, -1.0].map(|x| topo.add_vertex(Vertex::new(Point3::new(x, 0.0, 0.0), 1e-7)));
            let circle = Circle3D::new(ORIGIN, UP, 1.0).unwrap();
            let begin = circle.project(Point3::new(1.0, 0.0, 0.0));
            let mut arc = Edge::new(a, b, EdgeCurve::Circle(circle));
            arc.set_trim(Some(if against {
                (begin + PI, begin)
            } else {
                (begin, begin + PI)
            }));
            let arc = topo.add_edge(arc);
            let line = topo.add_edge(Edge::new(b, a, EdgeCurve::Line));
            let uses = vec![OrientedEdge::new(line, true), OrientedEdge::new(arc, flag)];
            let wire = topo.add_wire(Wire::new(uses, true).unwrap());
            let area = loop_area(&topo, wire).unwrap().unwrap();
            assert!((area.vector.dot(UP) - 0.5 * PI).abs() < 1e-12);
        }
    }
}
