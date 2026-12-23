//! How far a stored edge reaches along a direction.
//!
//! A carrier that leans is told from a straight one by how far the lean
//! carries it over the faces it holds. An angle alone says nothing: 5e-11 is
//! rounding across a pin and a micron along a wall 2e4 long. Nor does the
//! distance to a stored origin, which may lie anywhere along an axis.

use std::f64::consts::PI;

use remus_math::nurbs::curve::NurbsCurve;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::vertex::Vertex;

/// How far a spline that stands for a straight edge may lie off it.
const STRAIGHT: f64 = 5e-9;

/// The largest `|(p - on) . along|` over the points `p` of an edge: exact for
/// a line, an arc of a circle or an ellipse, and a spline that draws the
/// straight line between its ends; `None` for any other curve.
pub(super) fn edge_reach(topo: &Topology, id: EdgeId, on: Point3, along: Vec3) -> Option<f64> {
    let edge = topo.edge(id).ok()?;
    let height = |p: Point3| (p - on).dot(along);
    let ends = [edge.start(), edge.end()].map(|v| topo.vertex(v).map(|v| height(v.point())));
    let [Ok(start), Ok(end)] = ends else {
        return None;
    };
    let reach = start.abs().max(end.abs());
    match edge.curve() {
        EdgeCurve::Line => Some(reach),
        EdgeCurve::Circle(circle) => {
            let u = circle.radius() * circle.u_axis().dot(along);
            let v = circle.radius() * circle.v_axis().dot(along);
            let turns = arc_reach(height(circle.center()), u, v, edge.strict_domain().ok()?);
            Some(reach.max(turns))
        }
        EdgeCurve::Ellipse(ellipse) => {
            let u = ellipse.semi_major() * ellipse.u_axis().dot(along);
            let v = ellipse.semi_minor() * ellipse.v_axis().dot(along);
            let turns = arc_reach(height(ellipse.center()), u, v, edge.strict_domain().ok()?);
            Some(reach.max(turns))
        }
        EdgeCurve::NurbsCurve(curve) => {
            let points = [edge.start(), edge.end()].map(|v| topo.vertex(v).map(Vertex::point));
            let [Ok(from), Ok(to)] = points else {
                return None;
            };
            is_segment(curve, edge.strict_domain().ok()?, from, to).then_some(reach)
        }
        EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => None,
    }
}

/// Whether the part of a spline its trim keeps is the segment from `from` to
/// `to`. Every control point of that part lies on it, or halving the part
/// brings them onto it; what the trim leaves out draws nothing, wherever its
/// control points are.
///
/// The part is cut at the trim's own ends: a cut that took an end a few
/// roundings from a knot for the knot would lose a sliver that poles 1e27 out
/// still bend off the line.
fn is_segment(curve: &NurbsCurve, (t0, t1): (f64, f64), from: Point3, to: Point3) -> bool {
    let (low, high) = (t0.min(t1), t0.max(t1));
    let (first, last) = curve.domain();
    let run = to - from;
    let length = run.length();
    if !(first <= low && low < high && high <= last && length > STRAIGHT) {
        return false;
    }
    let heaviest = curve.weights().iter().copied().fold(0.0, f64::max);
    // Lighter poles than this blend below what a float resolves.
    let blends = |w: f64| w >= heaviest * 1e-100 && w >= f64::MIN_POSITIVE;
    if !(heaviest.is_finite() && curve.weights().iter().all(|&w| blends(w))) {
        return false;
    }
    let line = Line {
        along: run * (1.0 / length),
        length,
    };
    let poles: Vec<Pole> = curve
        .control_points()
        .iter()
        .zip(curve.weights())
        .map(|(&p, &w)| Pole::new(p - from, w / heaviest))
        .collect();
    let (degree, knots) = (curve.degree(), curve.knots());
    let mut work = MOST_BLENDS;
    (degree..poles.len()).all(|span| {
        let (a, b) = (low.max(knots[span]), high.min(knots[span + 1]));
        let own = &poles[span - degree..=span];
        // A part of a span is a blend of the span's own poles.
        a >= b
            || own.iter().all(|&p| line.holds(p, 0.0))
            || line.holds_piece(piece(own, &knots[span + 1 - degree..], (a, b)), &mut work)
    })
}

/// Blends of two poles that [`is_segment`] may spend on one spline.
const MOST_BLENDS: usize = 1 << 22;

/// A control point in homogeneous form, with the sum of the sizes it was
/// blended from: its rounding is a share of that sum.
#[derive(Clone, Copy)]
struct Pole {
    weighted: Vec3,
    weight: f64,
    size: f64,
}

impl Pole {
    fn new(at: Vec3, weight: f64) -> Self {
        Self {
            weighted: at * weight,
            weight,
            size: at.length() * weight,
        }
    }

    /// `self (1 - s) + other s`, each share given on its own so that neither
    /// is rounded away. Both are positive: nothing cancels but the poles.
    fn blend(self, own: f64, other: Self, share: f64) -> Self {
        Self {
            weighted: self.weighted * own + other.weighted * share,
            weight: self.weight.mul_add(own, other.weight * share),
            size: self.size.mul_add(own, other.size * share),
        }
    }
}

/// The control points of a span's part between `a` and `b`, by the blossom:
/// one triangle of blends puts `a` in for every knot, the next one `b`.
/// `knots` starts at the first knot the span's own poles depend on.
fn piece(own: &[Pole], knots: &[f64], (a, b): (f64, f64)) -> Vec<Pole> {
    let degree = own.len() - 1;
    let mut row = own.to_vec();
    let mut poles = own.to_vec();
    for level in 1..=degree {
        for j in (level..=degree).rev() {
            let (left, right) = (knots[j - 1], knots[j + degree - level]);
            let width = right - left;
            row[j] = row[j - 1].blend((right - a) / width, row[j], (a - left) / width);
        }
        poles[degree - level] = row[degree];
    }
    // `poles[m]` now stands for `a` and the `m` knots that follow the span.
    for level in 1..=degree {
        for m in (level..=degree).rev() {
            let right = knots[degree + m - level];
            let width = right - a;
            poles[m] = poles[m - 1].blend((right - b) / width, poles[m], (b - a) / width);
        }
    }
    poles
}

/// A segment from the frame's origin.
struct Line {
    along: Vec3,
    length: f64,
}

impl Line {
    /// Whether a pole known to `rounding` of its size is on the segment.
    fn holds(&self, pole: Pole, rounding: f64) -> bool {
        let p = pole.weighted * (1.0 / pole.weight);
        let at = p.dot(self.along);
        let slack = STRAIGHT - rounding * pole.size / pole.weight;
        (-slack..=self.length + slack).contains(&at) && (p - self.along * at).length() <= slack
    }

    /// Whether a rational Bezier piece stays on the segment: its poles do, or
    /// those of its halves. `work` is what may still be spent.
    fn holds_piece(&self, piece: Vec<Pole>, work: &mut usize) -> bool {
        let degree = piece.len() - 1;
        let cost = degree * degree + 1;
        let mut open = vec![(piece, 0_u32)];
        while let Some((mut poles, halvings)) = open.pop() {
            let Some(left) = work.checked_sub(cost) else {
                return false;
            };
            *work = left;
            // Four roundings a blend, two triangles and one for each halving.
            let blends = (degree + 1) * (halvings as usize + 2);
            let rounding = 4.0 * f64::EPSILON * blends as f64;
            if poles.iter().all(|&p| self.holds(p, rounding)) {
                continue;
            }
            // The curve runs through its end poles, so one off the segment
            // settles it. A piece this short should have settled long before.
            if halvings == 24 || ![0, degree].iter().all(|&i| self.holds(poles[i], rounding)) {
                return false;
            }
            // Each level leaves one more pole of either half in place.
            let mut tail = poles.clone();
            for level in 1..=degree {
                for j in (level..=degree).rev() {
                    poles[j] = poles[j - 1].blend(0.5, poles[j], 0.5);
                }
                tail[degree - level] = poles[degree];
            }
            open.push((tail, halvings + 1));
            open.push((poles, halvings + 1));
        }
        true
    }
}

/// The largest `|middle + u cos t + v sin t|` for `t` between `t0` and `t1`.
fn arc_reach(middle: f64, u: f64, v: f64, (t0, t1): (f64, f64)) -> f64 {
    let at = |t: f64| (middle + u * t.cos() + v * t.sin()).abs();
    let reach = at(t0).max(at(t1));
    let (start, sweep) = if t0 <= t1 {
        (t0, t1 - t0)
    } else {
        (t1, t0 - t1)
    };
    // The crest is at the angle of `(u, v)`. How far the arc starts past it is
    // read from the start's own sine and cosine: whole turns of a parameter
    // far from zero would round it away.
    let (sin, cos) = start.sin_cos();
    let past = (sin * u - cos * v).atan2(cos * u + sin * v);
    let swing = u.hypot(v);
    // Crests and troughs take turns every half turn from there on.
    let first = (past / PI).ceil();
    [first, first + 1.0]
        .into_iter()
        .filter(|turn| turn.mul_add(PI, -past) <= sweep)
        .map(|turn| {
            let side = if turn.rem_euclid(2.0) < 0.5 {
                swing
            } else {
                -swing
            };
            (middle + side).abs()
        })
        .fold(reach, f64::max)
}

/// The point `run` along `direction` from `from`, each coordinate rounded
/// once. A carrier's stored point may lie 2e9 along its axis; stepping back
/// from there in two roundings leaves the axis by 1e-7.
pub(super) fn step(from: Point3, direction: Vec3, run: f64) -> Point3 {
    Point3::new(
        direction.x().mul_add(run, from.x()),
        direction.y().mul_add(run, from.y()),
        direction.z().mul_add(run, from.z()),
    )
}

/// How far the line through `on` along `direction` is from the one through
/// `origin` along the unit vector `e3`, at a height `z` over `origin`.
pub(super) fn drift(origin: Point3, e3: Vec3, on: Point3, direction: Vec3, z: f64) -> f64 {
    let run = (z - (on - origin).dot(e3)) / direction.dot(e3);
    let at = step(on, direction, run) - origin;
    (at - e3 * at.dot(e3)).length()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::f64::consts::{FRAC_PI_2, TAU};

    use remus_math::curves::{Circle3D, Ellipse3D};
    use remus_topology::edge::Edge;

    use super::*;

    #[test]
    fn an_arc_reaches_as_far_as_its_samples() {
        let circle = Circle3D::new(
            Point3::new(1.0, -2.0, 0.5),
            Vec3::new(0.3, -0.4, 1.0).normalize().unwrap(),
            3.0,
        )
        .unwrap();
        let on = Point3::new(0.2, 0.1, -0.3);
        for along in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.7, -0.2, 0.1)] {
            for start in [-4.0, -1.0, 0.0, 0.7, 2.0, 5.0] {
                for sweep in [0.01, 1.0, FRAC_PI_2, 3.0, 4.5, TAU, -0.8, -5.0] {
                    let mut topo = Topology::new();
                    let trim = (start, start + sweep);
                    let [a, b] = [trim.0, trim.1]
                        .map(|t| topo.add_vertex(Vertex::new(circle.evaluate(t), 1e-7)));
                    let mut edge = Edge::new(a, b, EdgeCurve::Circle(circle.clone()));
                    edge.set_trim(Some(trim));
                    let id = topo.add_edge(edge);
                    let reach = edge_reach(&topo, id, on, along).unwrap();
                    let sampled = (0..=4000)
                        .map(|i| {
                            let t = start + sweep * f64::from(i) / 4000.0;
                            (circle.evaluate(t) - on).dot(along).abs()
                        })
                        .fold(0.0, f64::max);
                    assert!(
                        (reach - sampled).abs() < 1e-5 && reach > sampled - 1e-12,
                        "{start} {sweep}: {reach}, sampled {sampled}"
                    );
                }
            }
        }
    }

    /// Far from zero a parameter carries whole turns of rounding, and the arc
    /// is still the one its sine and cosine say.
    #[test]
    fn an_arc_is_read_where_its_parameters_put_it() {
        let far = 2.0_f64.powi(52);
        let x = Vec3::new(1.0, 0.0, 0.0);
        for shift in [0.0, far, -far, 1e15, -1e15, 7e13] {
            for start in 0..12 {
                for sweep in [0.25, 0.5, 1.0, 2.0, 4.0, 6.0] {
                    let t0 = shift + f64::from(start);
                    let t1 = t0 + sweep;
                    // Fine enough where the parameter still has the digits;
                    // from the start's own angle where it has not.
                    let angle = t0.sin().atan2(t0.cos());
                    let sampled = (0..=4000)
                        .map(|i| (angle + (t1 - t0) * f64::from(i) / 4000.0).cos().abs())
                        .fold(0.0, f64::max);
                    for ends in [(t0, t1), (t1, t0)] {
                        let reach = arc_reach(0.0, x.x(), 0.0, ends);
                        assert!(
                            (reach - sampled).abs() < 1e-5 && reach > sampled - 1e-12,
                            "{ends:?}: {reach}, sampled {sampled}"
                        );
                    }
                }
            }
        }
        // A crest just inside an arc half a radian long, 2^52 before zero.
        let phase = -1.75_f64;
        let (u, v) = (5.01e-9 * phase.cos(), 5.01e-9 * phase.sin());
        let sampled = (0..=4000)
            .map(|i| {
                let t = (-far).sin().atan2((-far).cos()) + 0.5 * f64::from(i) / 4000.0;
                u.mul_add(t.cos(), v * t.sin()).abs()
            })
            .fold(0.0, f64::max);
        let reach = arc_reach(0.0, u, v, (-far, -far + 0.5));
        assert!(
            (reach - sampled).abs() < 1e-14,
            "{reach}, sampled {sampled}"
        );
    }

    #[test]
    fn an_ellipse_reaches_as_far_as_its_samples() {
        let mut topo = Topology::new();
        let on = Point3::new(0.1, 0.2, 0.3);
        let along = Vec3::new(0.2, -0.5, 0.7);
        let ellipse = Ellipse3D::new_with_ref(
            Point3::new(1.0, -2.0, 0.5),
            Vec3::new(0.3, -0.4, 1.0),
            3.0,
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        for trim in [(0.3, 2.0), (-1.0, 4.0), (5.0, 1.0)] {
            let [a, b] =
                [trim.0, trim.1].map(|t| topo.add_vertex(Vertex::new(ellipse.evaluate(t), 1e-7)));
            let mut edge = Edge::new(a, b, EdgeCurve::Ellipse(ellipse.clone()));
            edge.set_trim(Some(trim));
            let id = topo.add_edge(edge);
            let reach = edge_reach(&topo, id, on, along).unwrap();
            let sampled = (0..=4000)
                .map(|i| {
                    let t = trim.0 + (trim.1 - trim.0) * f64::from(i) / 4000.0;
                    (ellipse.evaluate(t) - on).dot(along).abs()
                })
                .fold(0.0, f64::max);
            assert!(
                (reach - sampled).abs() < 1e-5 && reach > sampled - 1e-12,
                "{trim:?}: {reach}, sampled {sampled}"
            );
        }
    }

    /// A spline counts as the straight edge it draws, whatever control points
    /// its trim leaves out; one that bulges off it is not read.
    #[test]
    fn a_spline_is_read_only_as_the_segment_it_draws() {
        let on = Point3::new(0.1, 0.2, 0.3);
        let along = Vec3::new(0.2, -0.5, 0.7);
        let (a, b) = (Point3::new(0.0, 0.0, 0.0), Point3::new(3.0, 0.0, 1.0));
        let part = |t: f64| a + (b - a) * t;
        let off = |p: Point3, by: f64| p + Vec3::new(0.0, by, 0.0);
        let read = |points: Vec<Point3>, knots: Vec<f64>, weight: f64, trim: (f64, f64)| {
            let mut weights = vec![1.0; points.len()];
            weights[1] = weight;
            let degree = knots.len() - points.len() - 1;
            let curve = NurbsCurve::new(degree, knots, points, weights).unwrap();
            let mut topo = Topology::new();
            let [from, to] =
                [trim.0, trim.1].map(|t| topo.add_vertex(Vertex::new(curve.evaluate(t), 1e-7)));
            let mut edge = Edge::new(from, to, EdgeCurve::NurbsCurve(curve));
            edge.set_trim(Some(trim));
            let id = topo.add_edge(edge);
            edge_reach(&topo, id, on, along)
        };
        let ends = [a, b]
            .map(|p| (p - on).dot(along).abs())
            .into_iter()
            .fold(0.0, f64::max);
        let whole = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let is = |found: Option<f64>| (found.unwrap() - ends).abs() < 1e-14;
        for weight in [1.0, 7.0] {
            for trim in [(0.0, 1.0), (1.0, 0.0)] {
                assert!(is(read(vec![a, part(0.3), b], whole.clone(), weight, trim)));
                for middle in [off(part(0.5), 1e-3), part(1.4), part(-0.4)] {
                    let bent = read(vec![a, middle, b], whole.clone(), weight, trim);
                    assert_eq!(bent, None);
                }
            }
        }
        // The rest of the carrier turns off 1000 to the side, past the trim.
        let far = off(b, 1000.0);
        let knots = vec![0.0, 0.0, 1.0, 2.0, 2.0];
        for trim in [(0.0, 1.0), (1.0, 0.0)] {
            assert!(is(read(vec![a, b, far], knots.clone(), 1.0, trim)));
        }
        for trim in [(1.0, 2.0), (2.0, 1.0)] {
            assert!(is(read(vec![far, a, b], knots.clone(), 1.0, trim)));
        }
        assert_eq!(read(vec![a, b, far], knots, 1.0, (0.0, 1.5)), None);
        // Poles that run past an end, though the curve never does; and a pair
        // that takes the curve itself past it.
        let clamped = [vec![0.0; 5], vec![1.0; 5]].concat();
        for trim in [(0.0, 1.0), (1.0, 0.0)] {
            let along =
                |shares: [f64; 5]| read(shares.map(part).to_vec(), clamped.clone(), 1.0, trim);
            assert!(is(along([0.0, 0.4, 1.1, 0.8, 1.0])));
            assert!(is(along([0.0, 0.2, -0.1, 0.6, 1.0])));
            assert_eq!(along([0.0, 0.4, 1.1, 1.01, 1.0]), None);
        }
    }

    /// A trim that starts a few roundings before a knot keeps a sliver that
    /// poles 1e27 out bend 7e-5 off the line, though both its ends are on it.
    #[test]
    fn a_sliver_before_a_knot_is_part_of_the_edge() {
        let (from, to) = (Point3::new(0.0, 0.0, 0.0), Point3::new(6.0, 0.0, 0.0));
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
        for (short, straight) in [(5e-16, false), (1e-9, false), (0.0, true)] {
            let low = 1.0 - short;
            let high = 1e27;
            let points = vec![
                Point3::new(0.0, high, 0.0),
                Point3::new(0.0, -high * (1.0 - low) / (2.0 * low), 0.0),
                from,
                Point3::new(3.0, 0.0, 0.0),
                to,
            ];
            let curve = NurbsCurve::new(2, knots.clone(), points, vec![1.0; 5]).unwrap();
            assert_eq!(is_segment(&curve, (low, 2.0), from, to), straight);
            assert_eq!(is_segment(&curve, (2.0, low), to, from), straight);
        }
    }

    /// The work one spline may take is bounded: this one is straight to
    /// 1e-9, and only its poles say otherwise.
    #[test]
    fn a_spline_too_heavy_to_cut_is_not_read() {
        let (from, to) = (Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
        let read = |degree: usize| {
            let mut points = vec![from; degree + 1];
            points[degree] = to;
            points[degree / 2] = Point3::new(0.0, 1e-8, 0.0);
            let knots = [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
            let curve = NurbsCurve::new(degree, knots, points, vec![1.0; degree + 1]).unwrap();
            is_segment(&curve, (0.0, 1.0), from, to)
        };
        assert!(read(100));
        assert!(!read(2100));
    }

    /// The poles of a cut are those of the part it keeps: evaluated on their
    /// own they draw it, wherever the trim's ends fall among the knots.
    #[test]
    fn a_cut_keeps_the_part_between_its_ends() {
        for degree in 1..=6_usize {
            let spans = 4_usize;
            let count = degree + spans;
            let mut knots = vec![0.0; degree + 1];
            knots.extend([1.0, 1.0 + 1e-9, 4.0]);
            knots.extend(vec![5.0; degree + 1]);
            #[allow(clippy::cast_precision_loss)]
            let point = |i: usize| {
                let t = i as f64;
                Point3::new(t, (2.3 * t).sin() * 3.0, (1.7 * t).cos())
            };
            #[allow(clippy::cast_precision_loss)]
            let weights: Vec<f64> = (0..count).map(|i| 1.0 + (i % 3) as f64).collect();
            let points: Vec<Point3> = (0..count).map(point).collect();
            let curve = NurbsCurve::new(degree, knots.clone(), points, weights).unwrap();
            let origin = Point3::new(0.0, 0.0, 0.0);
            let poles: Vec<Pole> = curve
                .control_points()
                .iter()
                .zip(curve.weights())
                .map(|(&p, &w)| Pole::new(p - origin, w))
                .collect();
            for (span, a, b) in [
                (degree, 0.0, 1.0),
                (degree, 0.3, 1.0 - 5e-16),
                (degree, 1.0 - 5e-16, 1.0),
                (degree + 1, 1.0 + 2e-10, 1.0 + 1e-9),
                (degree + 2, 1.5, 3.0),
                (degree + 3, 4.0, 4.0 + 1e-15),
            ] {
                let own = &poles[span - degree..=span];
                let mut part = piece(own, &knots[span + 1 - degree..], (a, b));
                for share in [0.0, 0.25, 0.5, 1.0] {
                    let mut row = part.clone();
                    for level in 1..=degree {
                        for j in (level..=degree).rev() {
                            row[j] = row[j - 1].blend(1.0 - share, row[j], share);
                        }
                    }
                    let found = origin + row[degree].weighted * (1.0 / row[degree].weight);
                    let expected = curve.evaluate(a + (b - a) * share);
                    assert!(
                        (found - expected).length() < 1e-12,
                        "{degree} {a} {b} {share}: {found:?}, not {expected:?}"
                    );
                }
                part.reverse();
                assert!(part.iter().all(|p| p.weight > 0.0));
            }
        }
    }

    #[test]
    fn an_axis_is_read_at_the_height_asked_for() {
        let e3 = Vec3::new(0.0, 0.0, 1.0);
        let origin = Point3::new(1.0, 2.0, 3.0);
        let leaning = Vec3::new(2e-8, 0.0, 1.0).normalize().unwrap();
        // The stored point is 2e4 along the axis, 4e-4 off at its own height.
        let on = origin + leaning * 2e4;
        assert!(drift(origin, e3, on, leaning, 0.0) < 1e-11);
        assert!((drift(origin, e3, on, leaning, 4.0) - 8e-8).abs() < 1e-11);
        assert!((drift(origin, e3, on, leaning, 2e4) - 4e-4).abs() < 1e-11);
    }
}
