//! How far a stored edge reaches along a direction.
//!
//! A carrier that leans is told from a straight one by how far the lean
//! carries it over the faces it holds. An angle alone says nothing: 5e-11 is
//! rounding across a pin and a micron along a wall 2e4 long. Nor does the
//! distance to a stored origin, which may lie anywhere along an axis.

use std::f64::consts::PI;

use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::knot_ops::curve_split;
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
/// `to`: every control point of that part lies on it. What the trim leaves
/// out draws nothing, wherever its control points are.
fn is_segment(curve: &NurbsCurve, (t0, t1): (f64, f64), from: Point3, to: Point3) -> bool {
    let (low, high) = (t0.min(t1), t0.max(t1));
    let (first, last) = curve.domain();
    let trimmed = first <= low && low < high && high <= last;
    let weighted = curve.weights().iter().all(|&w| w.is_finite() && w > 0.0);
    if !(trimmed && weighted) {
        return false;
    }
    // A parameter the split takes for the domain's own end cuts nothing off.
    let slack = 1e-9 * (last - first);
    let mut kept = curve.clone();
    if high < last - slack {
        let Ok((head, _)) = curve_split(&kept, high) else {
            return false;
        };
        kept = head;
    }
    if low > first + slack {
        let Ok((_, tail)) = curve_split(&kept, low) else {
            return false;
        };
        kept = tail;
    }
    let run = to - from;
    let length = run.length();
    if length <= STRAIGHT {
        return false;
    }
    let along = run * (1.0 / length);
    kept.control_points().iter().all(|&p| {
        let at = (p - from).dot(along);
        (-STRAIGHT..=length + STRAIGHT).contains(&at)
            && (p - from - along * at).length() <= STRAIGHT
    })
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
