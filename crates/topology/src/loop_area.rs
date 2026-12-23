//! The vector area a loop encloses, read off its curves.
//!
//! A polygon through samples of a loop has the wrong area by what its chords
//! cut off, which grows with the square of the loop's size, while the area of
//! a thin strip grows with its width: round a strip 0.12 wide and 100 across,
//! sixteen chords an arc cut off ten times the strip, and one side of it cut in
//! two turned the sign over.

use remus_math::nurbs::curve::NurbsCurve;
use remus_math::quadrature::{MAX_ORDER, gauss_legendre_points};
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
    /// How many times spans of splines were halved.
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

    /// The spans of a spline from `t0` to `t1`; no less than its length there.
    fn along_spline(&mut self, spline: &NurbsCurve, t0: f64, t1: f64) -> f64 {
        let (low, high) = (t0.min(t1), t0.max(t1));
        let mut stops = vec![low];
        for &knot in spline.knots() {
            if knot > stops[stops.len() - 1] && knot < high {
                stops.push(knot);
            }
        }
        stops.push(high);
        let backwards = t0 > t1;
        let mut length = 0.0;
        let mut spans: Vec<_> = stops.windows(2).map(|ends| (ends[0], ends[1])).collect();
        if backwards {
            spans.reverse();
        }
        for (start, end) in spans {
            let mut piece = Piece::of(spline, start, end);
            if backwards {
                piece.poles.reverse();
            }
            length += self.along_piece(piece);
        }
        length
    }

    /// A piece of a spline from its first pole to its last; no less than its
    /// length.
    ///
    /// A straight one is its chord. Any other is read where the reading is
    /// proven to the loop's own tolerance, and in halves elsewhere. What is
    /// still left after all halvings counts for its chord, and may be off by as
    /// much as fits between its poles.
    fn along_piece(&mut self, piece: Piece) -> f64 {
        let mut left = vec![piece];
        let most = self.halvings + MOST_HALVINGS;
        let mut length = 0.0;
        while let Some(piece) = left.pop() {
            let reach = piece.reach();
            let slack = self.slack((piece.from - ORIGIN).length() + reach.longest);
            let little = 0.1 * slack * reach.longest;
            let (from, to) = (piece.from, piece.end());
            let mut whole = (NOTHING, reach.between());
            if whole.1 > little && !piece.lost {
                let piece = piece.clone().evened();
                let doubt = piece.doubt(&reach);
                if doubt <= little {
                    whole = (piece.read(), doubt);
                } else if self.halvings < most {
                    self.halvings += 1;
                    let [first, second] = piece.halves();
                    left.extend([second, first]);
                    continue;
                }
            }
            let (twice, doubt) = whole;
            self.go_to(from + to);
            self.twice += twice;
            self.doubt += doubt;
            length += piece.no_longer_than(3);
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

/// How often one span of a spline is halved at most to read its area. An arc
/// whose middle outweighs its ends by 1e8 takes 5.
const MOST_HALVINGS: usize = 128;

/// The part of a spline within one knot span, by poles of its own: a Bezier
/// curve that has nothing to do with the spline's parameter. Weights far apart
/// crowd most of an arc into a little of that, where few numbers lie.
#[derive(Clone)]
struct Piece {
    /// What the poles are counted from: one of them, so that they are as
    /// exact far out as at the origin.
    from: Point3,
    poles: Vec<Pole>,
    /// Whether a weight is so much lighter than the heaviest that no number
    /// holds it any more: only the poles still say where the curve runs.
    lost: bool,
}

/// A pole, from where its piece counts them, and its weight.
#[derive(Clone, Copy)]
struct Pole {
    at: Vec3,
    weight: f64,
}

impl Pole {
    /// `share` of the way to `other`, where `rest` of it is left. The weights
    /// only say how much of that way: a straight curve stays straight.
    fn towards(self, other: Self, share: f64, rest: f64) -> Self {
        let pull = share * other.weight;
        let weight = rest.mul_add(self.weight, pull);
        let part = if weight > 0.0 { pull / weight } else { share };
        Self {
            at: self.at + (other.at - self.at) * part,
            weight,
        }
    }
}

/// How far a piece's poles reach.
struct Reach {
    /// The way along them: the piece is no longer.
    longest: f64,
    /// The farthest from the first.
    far: f64,
    /// The farthest from the line through the first and that one.
    wide: f64,
}

impl Reach {
    /// No less than the area between any part of the piece and that part's
    /// chord.
    ///
    /// A curve `w` off a line at most and `l` long sweeps no more than `6 w l`
    /// about its start, twice its area, and never `l²`.
    fn between(&self) -> f64 {
        (3.0 * self.wide).min(0.5 * self.longest) * self.longest
    }
}

impl Piece {
    /// The part from `low` to `high`, with no knot between them.
    fn of(spline: &NurbsCurve, low: f64, high: f64) -> Self {
        let (degree, knots) = (spline.degree(), spline.knots());
        let count = spline.control_points().len();
        let after = knots.partition_point(|&knot| knot <= low);
        let first = after.clamp(degree + 1, count) - 1 - degree;
        let points = &spline.control_points()[first..=first + degree];
        let weights = &spline.weights()[first..=first + degree];
        let heaviest = weights.iter().copied().fold(0.0, f64::max);
        let own: Vec<_> = points
            .iter()
            .zip(weights)
            .map(|(&point, weight)| Pole {
                at: point - points[0],
                weight: weight / heaviest,
            })
            .collect();
        let lost = own.iter().any(|pole| pole.weight < f64::MIN_POSITIVE);
        // The spline's polar form: `k` of its arguments at `high`, the others
        // at `low`.
        let mut poles = own.clone();
        let mut pole = |k: usize| {
            poles.clone_from(&own);
            for round in 1..=degree {
                let t = if round <= k { high } else { low };
                for j in (round..=degree).rev() {
                    let (a, b) = (knots[first + j], knots[first + j + degree + 1 - round]);
                    let [share, rest] = [t - a, b - t].map(|part| part / (b - a));
                    poles[j] = poles[j - 1].towards(poles[j], share, rest);
                }
            }
            poles[degree]
        };
        let mut poles: Vec<_> = (0..=degree).map(&mut pole).collect();
        if weights.iter().all(|w| w.to_bits() == weights[0].to_bits()) {
            // Rounding aside they still are the same.
            for pole in &mut poles {
                pole.weight = 1.0;
            }
        }
        Self {
            from: points[0],
            poles,
            lost,
        }
    }

    fn start(&self) -> Vec3 {
        self.poles[0].at
    }

    fn end(&self) -> Vec3 {
        self.poles[self.poles.len() - 1].at
    }

    /// The same curve run at another pace, so that its ends weigh the same.
    fn evened(mut self) -> Self {
        let degree = (self.poles.len() - 1) as f64;
        let [first, last] = [0, self.poles.len() - 1].map(|k| self.poles[k].weight);
        let by = first.powf(1.0 / degree) / last.powf(1.0 / degree);
        // Both ends meet halfway: neither gets lighter than the lighter was.
        let mut factor = last.sqrt() / first.sqrt();
        if by.is_normal() && factor.is_normal() && first.to_bits() != last.to_bits() {
            for pole in &mut self.poles {
                pole.weight *= factor;
                factor *= by;
            }
        }
        self
    }

    fn halves(&self) -> [Self; 2] {
        let mut poles = self.poles.clone();
        let (mut first, mut second) = (Vec::new(), Vec::new());
        while let (Some(&start), Some(&end)) = (poles.first(), poles.last()) {
            first.push(start);
            second.push(end);
            let pairs = poles.windows(2);
            poles = pairs
                .map(|pair| pair[0].towards(pair[1], 0.5, 0.5))
                .collect();
        }
        second.reverse();
        let (from, lost) = (self.from, self.lost);
        [first, second].map(|poles| Self { from, poles, lost })
    }

    /// No less than its length, and hardly more: the way along its poles, taken
    /// of its halves, `more` times, where that is much more than its chord.
    fn no_longer_than(&self, more: usize) -> f64 {
        let along = self.poles.windows(2);
        let along: f64 = along.map(|pair| (pair[1].at - pair[0].at).length()).sum();
        if more == 0 || self.lost || along <= 1.01 * (self.end() - self.start()).length() {
            return along;
        }
        let halves = self.halves();
        halves
            .iter()
            .map(|half| half.no_longer_than(more - 1))
            .sum()
    }

    fn reach(&self) -> Reach {
        let steps = self.poles.windows(2);
        let (far, wide) = spread(&self.poles);
        Reach {
            longest: steps.map(|pair| (pair[1].at - pair[0].at).length()).sum(),
            far,
            wide,
        }
    }

    /// The least and the greatest of its weights.
    fn weights(&self) -> (f64, f64) {
        let weights = self.poles.iter().map(|pole| pole.weight);
        weights.fold((f64::INFINITY, 0.0), |(low, high), weight| {
            (low.min(weight), high.max(weight))
        })
    }

    /// How many points [`Self::read`] takes: enough to be exact where all
    /// weights are the same, up to a degree of [`MAX_ORDER`].
    fn points(&self) -> usize {
        let (low, high) = self.weights();
        let degree = self.poles.len() - 1;
        if high > low {
            MOST_POINTS
        } else {
            degree.min(MAX_ORDER)
        }
    }

    /// How far off the area that [`Self::read`] reads may be, by proof.
    ///
    /// The rule adds up `N / w²`: twice the area that the poles times their
    /// weights sweep, by the weight squared. At a complex `t` the Bernstein
    /// polynomials of degree `n` add up to no more than `aⁿ` in size, where
    /// `a = |t| + |1 - t|` is the same all along an ellipse about the piece. So
    /// `|w| >= c - h aⁿ` there with weights of `c ± h`, and
    /// `|N| <= 6 n far wide (c + h)² a²ⁿ⁻¹`. A function no larger than `F`
    /// inside such an ellipse is a polynomial of degree `d` but for
    /// `2 F r⁻ᵈ / (r - 1)`, with `r = a + sqrt(a² - 1)`. A rule with positive
    /// weights that is exact for those is off by twice that at most, and the
    /// area by half as much.
    fn doubt(&self, reach: &Reach) -> f64 {
        let (low, high) = self.weights();
        let degree = i32::try_from(self.poles.len() - 1).unwrap_or(i32::MAX);
        let exact = 2 * i32::try_from(self.points()).unwrap_or(0) - 1;
        if high <= low && exact >= 2 * degree - 2 {
            return 0.0;
        }
        let (middle, half) = (0.5 * (low + high), 0.5 * (high - low));
        let most = 6.0 * f64::from(degree) * reach.far * reach.wide;
        let off = |share: f64| {
            let a = (share * middle / half)
                .powf(1.0 / f64::from(degree))
                .min(8.0);
            if a.is_nan() || a <= 1.0 {
                return f64::INFINITY;
            }
            let r = a + a.mul_add(a, -1.0).sqrt();
            let heavier = high / (middle - half * a.powi(degree));
            2.0 * most * a.powi(2 * degree - 1) * heavier * heavier * r.powi(-exact) / (r - 1.0)
        };
        [0.3, 0.6, 0.8]
            .into_iter()
            .map(off)
            .fold(f64::INFINITY, f64::min)
    }

    /// Twice the area between it and its chord.
    fn read(&self) -> Vec3 {
        let start = self.start();
        let mut twice = NOTHING;
        let mut poles = Vec::with_capacity(self.poles.len());
        for node in gauss_legendre_points(self.points()) {
            let [share, rest] = [node.x, -node.x].map(|x| 0.5f64.mul_add(x, 0.5));
            poles.clone_from(&self.poles);
            while poles.len() > 2 {
                for i in 1..poles.len() {
                    poles[i - 1] = poles[i - 1].towards(poles[i], share, rest);
                }
                poles.pop();
            }
            let (a, b) = (poles[0], poles[1]);
            let here = a.towards(b, share, rest);
            let pace = 0.5
                * (self.poles.len() - 1) as f64
                * (a.weight / here.weight)
                * (b.weight / here.weight);
            let along = (b.at - a.at) * pace;
            twice += (here.at - start).cross(along) * node.w;
        }
        twice
    }
}

/// How many points a rational piece is read at.
const MOST_POINTS: usize = 15;

/// How far the poles lie from the first at most, and from the line through it
/// and the farthest of them.
fn spread(poles: &[Pole]) -> (f64, f64) {
    let from = |pole: &Pole| pole.at - poles[0].at;
    let farthest = poles
        .iter()
        .map(from)
        .max_by(|a, b| a.length_squared().total_cmp(&b.length_squared()));
    let far = farthest.map_or(0.0, Vec3::length);
    let Some(Ok(along)) = farthest.map(Vec3::normalize) else {
        return (far, far);
    };
    let off = poles.iter().map(|pole| from(pole).cross(along).length());
    (far, off.fold(0.0, f64::max))
}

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
    use remus_math::nurbs::knot_ops::curve_knot_insert;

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

    /// The quadratic spline of a circle's arc in `spans` equal spans whose ends
    /// weigh 1 and `heavy` in turn: the same points, crowded towards one end of
    /// each span's parameter.
    fn heavy_arc(radius: f64, [from, to]: [f64; 2], heavy: f64, spans: u32) -> NurbsCurve {
        let half = 0.5 * (to - from) / f64::from(spans);
        let at = |turn: f64, r: f64| Point3::new(r * turn.cos(), r * turn.sin(), 0.0);
        let (mut poles, mut weights) = (vec![at(from, radius)], vec![1.0]);
        let mut knots = vec![0.0; 3];
        for k in 0..spans {
            let middle = f64::from(2 * k + 1).mul_add(half, from);
            poles.extend([at(middle, radius / half.cos()), at(middle + half, radius)]);
            let end = if k % 2 == 0 { heavy } else { 1.0 };
            weights.extend([heavy.sqrt() * half.cos(), end]);
            knots.extend([f64::from(k + 1) / f64::from(spans); 2]);
        }
        knots.push(1.0);
        NurbsCurve::new(2, knots, poles, weights).unwrap()
    }

    /// A strip between two such arcs keeps its area and its side, however much
    /// their ends weigh and wherever they are split.
    #[test]
    fn a_thin_strip_has_its_own_area_however_its_arcs_are_weighed() {
        let (inner, outer) = (999.6, 1000.0);
        let [from, split, to] = [-90.0_f64, 80.0, 90.0].map(f64::to_radians);
        let want = 0.5 * (to - from) * (outer * outer - inner * inner);
        let heavies = [1.0, 16.0, 1.0 / 16.0, 1e4, 1e8, 1e-8, 1e14];
        for (heavy, spans) in heavies.into_iter().flat_map(|w| [(w, 1), (w, 8), (w, 41)]) {
            let arc = |r, ends| EdgeCurve::NurbsCurve(heavy_arc(r, ends, heavy, spans));
            let curves = [
                (arc(outer, [from, split]), 0.0, 1.0),
                (arc(outer, [split, to]), 0.0, 1.0),
                (arc(inner, [split, to]), 1.0, 0.0),
                (arc(inner, [from, split]), 1.0, 0.0),
            ];
            for back in [false, true] {
                let mut topo = Topology::new();
                let wire = looped(&mut topo, &curves, back);
                let area = loop_area(&topo, wire).unwrap().unwrap();
                let along = area.vector.dot(UP) * if back { -1.0 } else { 1.0 };
                let what = format!("{spans} spans to {heavy}");
                assert!((along - want).abs() < 1e-3, "{what}: {along} for {want}");
                assert!(area.doubt < 1e-2, "{what}: {}", area.doubt);
                assert_eq!(area.turns_left_about(UP), Some(!back), "{what}");
            }
        }
    }

    /// An arc whose middle pole outweighs its ends runs nearly along its poles,
    /// all of it within a sliver of its parameter by either end. It is read as
    /// that, never as the chord its points seem to lie on.
    #[test]
    fn an_arc_crowded_into_the_ends_of_its_spline_is_read_as_what_it_is() {
        let [left, right] = [-1.0, 1.0].map(|x| Point3::new(x, 0.0, 0.0));
        let poles = vec![left, Point3::new(0.0, -1.0, 0.0), right];
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let over = Circle3D::new(ORIGIN, UP, 1.0).unwrap();
        for heavy in [2.0_f64, 1e3, 1e6, 1e8, 1e12, 1e20, 1e100, 1e300] {
            let weights = vec![1.0, heavy, 1.0];
            let arc = NurbsCurve::new(2, knots.clone(), poles.clone(), weights).unwrap();
            for back in [false, true] {
                let curves = [
                    (EdgeCurve::NurbsCurve(arc.clone()), 0.0, 1.0),
                    (EdgeCurve::Circle(over.clone()), 0.0, PI),
                ];
                let mut topo = Topology::new();
                let wire = looped(&mut topo, &curves, back);
                let area = loop_area(&topo, wire).unwrap().unwrap();
                let along = area.vector.dot(UP) * if back { -1.0 } else { 1.0 };
                // What a hyperbola's arc cuts off its triangle of area 1.
                let share = heavy.acosh() / heavy.mul_add(heavy, -1.0).sqrt();
                let below = (1.0 - share / heavy) / (1.0 - heavy.recip().powi(2));
                let off = (along - 0.5 * PI - below).abs();
                assert!(off <= area.doubt, "{heavy}: {off} {}", area.doubt);
                assert!(area.doubt < 1e-6, "{heavy}: {}", area.doubt);
                assert_eq!(area.turns_left_about(UP), Some(!back), "{heavy}");
            }
        }
    }

    /// A strip whose one arc is crowded into the last billionth of its
    /// spline's knots, where one end outweighs the other by `heavy`.
    #[test]
    fn a_strip_keeps_its_side_where_an_arc_is_crowded_into_a_sliver_of_its_knots() {
        let (inner, outer, half) = (100.0, 100.05, 0.5_f64);
        let at = |turn: f64, r: f64| Point3::new(r * turn.cos(), r * turn.sin(), 0.0);
        let want = half * (outer * outer - inner * inner);
        for (heavy, first) in [1.0_f64, 1e4, 1e10, 1e-10, 1e16]
            .into_iter()
            .flat_map(|heavy| [0.0, 0.5, 0.999_999_999].map(|first| (heavy, first)))
        {
            let mut poles = vec![
                at(-half, inner),
                at(0.0, inner / half.cos()),
                at(half, inner),
            ];
            let mut weights = vec![1.0, heavy.sqrt() * half.cos(), heavy];
            let mut knots = vec![first, first, first, 1.0, 1.0, 1.0];
            if first > 0.0 {
                // A straight way there.
                poles.splice(0..0, [at(-half, 90.0), at(-half, 95.0)]);
                weights.splice(0..0, [1.0; 2]);
                knots.splice(0..1, [0.0; 3]);
            }
            let arc = NurbsCurve::new(2, knots, poles, weights).unwrap();
            let curves = [
                (
                    EdgeCurve::Circle(Circle3D::new(ORIGIN, UP, outer).unwrap()),
                    -half,
                    half,
                ),
                (EdgeCurve::NurbsCurve(arc), 1.0, first),
            ];
            for back in [false, true] {
                let mut topo = Topology::new();
                let wire = looped(&mut topo, &curves, back);
                let area = loop_area(&topo, wire).unwrap().unwrap();
                let along = area.vector.dot(UP) * if back { -1.0 } else { 1.0 };
                let what = format!("{heavy} from {first}");
                assert!((along - want).abs() < 1e-6, "{what}: {along} for {want}");
                assert!(area.doubt < 1e-3, "{what}: {}", area.doubt);
                assert_eq!(area.turns_left_about(UP), Some(!back), "{what}");
            }
        }
    }

    /// A little of a long, slightly bent spline, and its chord `gap` beside it:
    /// what the rest of the spline does is no doubt about this strip.
    #[test]
    fn a_strip_is_read_by_the_part_of_its_spline_it_runs_along() {
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let poles = [(0.0, 0.0), (5000.0, 2e-9), (10000.0, 0.0)];
        let poles = poles.map(|(x, y)| Point3::new(x, y, 0.0)).to_vec();
        let bent = NurbsCurve::new(2, knots, poles, vec![1.0; 3]).unwrap();
        let ends = [0.25, 0.251].map(|t| bent.evaluate(t));
        for gap in [1e-6, 2e-6, 4e-6] {
            let side = ends.map(|p| p + Vec3::new(0.0, gap, 0.0)).to_vec();
            let side = NurbsCurve::new(1, vec![0.0, 0.0, 1.0, 1.0], side, vec![1.0; 2]).unwrap();
            let curves = [
                (EdgeCurve::NurbsCurve(bent.clone()), 0.25, 0.251),
                (EdgeCurve::NurbsCurve(side), 1.0, 0.0),
            ];
            for back in [false, true] {
                let mut topo = Topology::new();
                let wire = looped(&mut topo, &curves, back);
                let area = loop_area(&topo, wire).unwrap().unwrap();
                assert_eq!(area.turns_left_about(UP), Some(!back), "{gap}");
            }
        }
    }

    /// The side of a loop of two splines, read both ways round.
    fn assert_side(curves: &[(EdgeCurve, f64, f64)], want: f64, name: &str) {
        for back in [false, true] {
            let mut topo = Topology::new();
            let wire = looped(&mut topo, curves, back);
            let area = loop_area(&topo, wire).unwrap().unwrap();
            let along = area.vector.dot(UP) * if back { -1.0 } else { 1.0 };
            let off = (along - want).abs();
            assert!(off <= area.doubt, "{name}: {along}, {}", area.doubt);
            let left = (want > 0.0) != back;
            assert_eq!(area.turns_left_about(UP), Some(left), "{name}");
        }
    }

    /// A long rational cubic and a copy of it a little to its side, in one span
    /// and in two. With these weights the seven points of a Gauss rule and the
    /// fifteen of its Kronrod partner agree to 1e-4 on an area both miss by 0.2.
    #[test]
    fn a_reading_is_not_trusted_because_two_rules_agree() {
        let clamped = [vec![0.0; 4], vec![1.0; 4]].concat();
        let poles = [
            (0.0, 0.0),
            (10000.0 / 3.0, -2826.98),
            (20000.0 / 3.0, 4444.643),
            (10000.0, 0.0),
        ];
        let weights = vec![
            1.0,
            6.415_305_890_047_923,
            4.241_747_895_495_594,
            5.832_000_000_000_001,
        ];
        let gap = 1.4e-5;
        let [one, two] = [0.0, gap].map(|down| {
            let poles = poles.map(|(x, y)| Point3::new(x, y - down, 0.0)).to_vec();
            NurbsCurve::new(3, clamped.clone(), poles, weights.clone()).unwrap()
        });
        let two = curve_knot_insert(&two, 0.5, 1).unwrap();
        let curves = [
            (EdgeCurve::NurbsCurve(one), 0.0, 1.0),
            (EdgeCurve::NurbsCurve(two), 1.0, 0.0),
        ];
        assert_side(&curves, -1e4 * gap, "two cubics");
    }

    /// A weight as light as numbers go, and one halfway to the other end's in
    /// size: the curve of three equal weights, run at another pace.
    #[test]
    fn an_arc_with_a_weight_as_light_as_numbers_go_is_no_other_arc() {
        let clamped = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let arc = |high: f64, weights: [f64; 3]| {
            let poles = [(0.0, 0.0), (5.0, high), (10.0, 0.0)];
            let poles = poles.map(|(x, y)| Point3::new(x, y, 0.0)).to_vec();
            NurbsCurve::new(2, clamped.clone(), poles, weights.to_vec()).unwrap()
        };
        let (light, least) = (f64::MIN_POSITIVE, f64::from_bits(1));
        for (weights, told) in [
            ([light, light.sqrt(), 1.0], true),
            ([1.0, light.sqrt(), light], true),
            ([1e-200, 1e-100, 1.0], true),
            ([1.0, 1e100, 1e200], true),
            // Too light for a number of full length: told by the poles alone,
            // which leave both sides open.
            ([least, least.sqrt(), 1.0], false),
            ([1.0, least.sqrt(), least], false),
            ([1e-300, 1.0, 1e300], false),
        ] {
            let curves = [
                (EdgeCurve::NurbsCurve(arc(6.0, weights)), 0.0, 1.0),
                (EdgeCurve::NurbsCurve(arc(7.0, [1.0; 3])), 1.0, 0.0),
            ];
            if told {
                assert_side(&curves, 10.0 / 3.0, &format!("{weights:?}"));
                continue;
            }
            let mut topo = Topology::new();
            let wire = looped(&mut topo, &curves, false);
            let area = loop_area(&topo, wire).unwrap().unwrap();
            assert!((area.vector.dot(UP) - 10.0 / 3.0).abs() <= area.doubt);
            assert_eq!(area.turns_left_about(UP), None);
        }
    }

    /// A parabola in poles of a high degree over the same one in poles of its
    /// own, a little to its side.
    #[test]
    fn an_arc_of_a_high_degree_is_read_as_the_arc_it_is() {
        for degree in [2_u32, 9, 15, 16, 17, 20] {
            let n = f64::from(degree);
            let poles = (0..=degree).map(|i| {
                let i = f64::from(i);
                Point3::new(100.0 * i / n, 100.0 * i * (n - i) / (n * (n - 1.0)), 0.0)
            });
            let size = degree as usize + 1;
            let knots = [vec![0.0; size], vec![1.0; size]].concat();
            let high = NurbsCurve::new(size - 1, knots, poles.collect(), vec![1.0; size]).unwrap();
            let poles = [(0.0, 0.001), (50.0, 50.001), (100.0, 0.001)];
            let poles = poles.map(|(x, y)| Point3::new(x, y, 0.0)).to_vec();
            let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
            let low = NurbsCurve::new(2, knots, poles, vec![1.0; 3]).unwrap();
            let curves = [
                (EdgeCurve::NurbsCurve(high), 0.0, 1.0),
                (EdgeCurve::NurbsCurve(low), 1.0, 0.0),
            ];
            assert_side(&curves, 0.1, &format!("degree {degree}"));
        }
    }

    /// An arc that turns back before the points it is read at: the loop is as
    /// long as it is, and its area no more than its tolerance times that.
    #[test]
    fn a_way_there_and_back_counts_for_the_length_of_a_loop() {
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let poles = [(0.0, 0.0), (-100.0 / 3.0, 0.0), (100.0, 1.86e-6)];
        let poles = poles.map(|(x, y)| Point3::new(x, y, 0.0)).to_vec();
        let arc = NurbsCurve::new(2, knots, poles, vec![1.0; 3]).unwrap();
        for back in [false, true] {
            let mut topo = Topology::new();
            let curves = [(EdgeCurve::NurbsCurve(arc.clone()), 0.0, 1.0)];
            let wire = looped(&mut topo, &curves, back);
            let area = loop_area(&topo, wire).unwrap().unwrap();
            // There and back on the arc is 113.3 long, the chord 100.
            assert!(area.doubt > 640.0 / 3.0 * 1e-7 && area.doubt < 2.3e-5);
            assert_eq!(area.turns_left_about(UP), None);
        }
    }

    /// Straight sides far out whose poles do not follow each other: they are as
    /// long as their chords, not as the way along their poles.
    #[test]
    fn a_straight_side_is_as_long_as_its_chord() {
        let side = |y: f64| {
            let poles = [0.0, 80.0, 20.0, 100.0].map(|x| Point3::new(2e10 + x, y, 0.0));
            let knots = [vec![0.0; 4], vec![1.0; 4]].concat();
            NurbsCurve::new(3, knots, poles.to_vec(), vec![1.0; 4]).unwrap()
        };
        let curves = [
            (EdgeCurve::NurbsCurve(side(0.0)), 0.0, 1.0),
            (EdgeCurve::NurbsCurve(side(3e-4)), 1.0, 0.0),
        ];
        assert_side(&curves, 0.03, "far sides");
    }

    /// A weight whose reciprocal is no number any more.
    #[test]
    fn a_side_with_a_weight_of_next_to_nothing_is_read() {
        let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
        let knots = vec![0.0, 0.0, 1.0, 1.0];
        let side = |y: f64, weights: Vec<f64>| {
            let ends = vec![at(0.0, y), at(10.0, y)];
            NurbsCurve::new(1, knots.clone(), ends, weights).unwrap()
        };
        for weights in [[1e-310, 1.0], [1.0, 1e-310], [1e-320, 1e300]] {
            let (bottom, top) = (side(0.0, weights.to_vec()), side(1.0, vec![1.0; 2]));
            let curves = [
                (EdgeCurve::NurbsCurve(bottom), 0.0, 1.0),
                (EdgeCurve::NurbsCurve(top), 1.0, 0.0),
            ];
            assert_side(&curves, 10.0, &format!("{weights:?}"));
        }
    }

    /// A straight spline is its chord however it is weighed: the side of a box,
    /// and the many sides of a closed polygon, which take no halving at all.
    #[test]
    fn a_straight_spline_is_read_as_its_chord() {
        let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
        let corners = [at(1.0, 0.0), at(1.0, 0.25), at(-1.0, 0.25), at(-1.0, 0.0)];
        let side = |degree: usize, knots: Vec<f64>, weights: Vec<f64>| {
            let step = 2.0 / f64::from(u32::try_from(weights.len() - 1).unwrap());
            let poles = (0..weights.len()).scan(-1.0, |x, _| {
                let here = *x;
                *x += step;
                Some(at(here, 0.0))
            });
            NurbsCurve::new(degree, knots, poles.collect(), weights).unwrap()
        };
        let clamped = |degree: usize| [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
        for bottom in [
            side(2, clamped(2), vec![1.0, 3e11, 1.0]),
            side(3, clamped(3), vec![1.0, 1e-9, 1e15, 1e3]),
            side(1, vec![0.0, 0.0, 1e-9, 1.0, 1.0], vec![1.0, 1e8, 1.0]),
        ] {
            for back in [false, true] {
                let mut topo = Topology::new();
                let line = |a, b| {
                    let poles = vec![a, b];
                    let line = NurbsCurve::new(1, clamped(1), poles, vec![1.0; 2]).unwrap();
                    (EdgeCurve::NurbsCurve(line), 0.0, 1.0)
                };
                let mut curves = vec![(EdgeCurve::NurbsCurve(bottom.clone()), 0.0, 1.0)];
                curves.extend(corners.windows(2).map(|pair| line(pair[0], pair[1])));
                let wire = looped(&mut topo, &curves, back);
                let area = loop_area(&topo, wire).unwrap().unwrap();
                let along = area.vector.dot(UP) * if back { -1.0 } else { 1.0 };
                assert!((along - 0.5).abs() < 1e-12, "{along}");
                assert!(area.doubt < 1e-6, "{}", area.doubt);
                assert_eq!(area.turns_left_about(UP), Some(!back));
            }
        }
        let sides = 512_u32;
        let turn = |k: u32| 2.0 * PI * f64::from(k) / f64::from(sides);
        let around = (0..=sides).map(|k| at(100.0 * turn(k).cos(), 100.0 * turn(k).sin()));
        let weights = (0..=sides).map(|k| if k % 2 == 0 { 1.0 } else { 100.0 });
        let mut knots: Vec<_> = (0..=sides).map(f64::from).collect();
        knots.insert(0, 0.0);
        knots.push(f64::from(sides));
        let polygon = NurbsCurve::new(1, knots, around.collect(), weights.collect()).unwrap();
        let mut sum = Sum::new();
        sum.go_to(polygon.evaluate(0.0));
        sum.along_spline(&polygon, 0.0, f64::from(sides));
        assert_eq!(sum.halvings, 0);
        let want = 0.5 * f64::from(sides) * 1e4 * turn(1).sin();
        let area = sum.close();
        assert!((area.vector.dot(UP) - want).abs() < 1e-6 && area.doubt < 1e-3);
    }

    /// An arc is halved where it bends too far to be read at once, not for the
    /// weights of its ends, nor for where it lies: no halving mends what is
    /// rounded far out.
    #[test]
    fn an_arc_is_not_halved_for_its_place_nor_for_the_weights_of_its_ends() {
        let [from, to] = [-1.2_f64, 1.0];
        let far = Vec3::new(2e10, -1.46e10, 3.4e9);
        for reach in [0.0, 1e-4, 1e-2, 1.0] {
            let heavies = [1.0, 16.0, 1e8];
            for (heavy, spans) in heavies.into_iter().flat_map(|w| [(w, 1), (w, 40)]) {
                let arc = heavy_arc(1000.0, [from, to], heavy, spans);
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
                let what = format!("{reach}, {spans} spans to {heavy}");
                let most = usize::from(spans == 1);
                assert!(sum.halvings <= most, "{what}: {}", sum.halvings);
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
