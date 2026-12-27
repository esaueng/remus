//! Exact pcurves for the circles and ellipses that trim a plane face.
//!
//! Exporters state such a pcurve as a rational quadratic spline. The spline
//! traces the conic, but at a speed of its own, so equal fractions of the
//! edge and of its pcurve are different points; and a closed one passes the
//! edge's vertex at both ends of its domain, so projecting the vertices onto
//! it can pick the other arc. Stated as the conic itself, in the edge's own
//! parameter, the pcurve has neither problem.
//!
//! A spline is replaced only where it is proved, over its whole length, to
//! trace the edge's conic and to pass every point of the use.

use std::f64::consts::{PI, TAU};

use remus_math::curves2d::{Circle2D, Curve2D, Ellipse2D, NurbsCurve2D};
use remus_math::frame::Frame3;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point2, Vec2, Vec3};
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::pcurve::PCurve;

use super::pcurve_uv_tolerance;

/// The use of `edge` that `spline` traces in the plane chart `frame`, in the
/// edge's own parameter; `None` unless the edge is a circle or an ellipse in
/// that plane and the spline provably covers the use.
///
/// `declared` is the trim the file states for the spline. It has to be the
/// use's own arc; an untrimmed spline only has to contain it. Either way the
/// spline and the conic both come within the linear tolerance of the use's
/// `vertices`, as the importer asks of any pcurve.
pub(super) fn exact_use(
    frame: &Frame3,
    edge: &Edge,
    forward: bool,
    spline: &NurbsCurve2D,
    declared: Option<(f64, f64)>,
    vertices: (Point2, Point2),
) -> Option<PCurve> {
    let tolerance = Tolerance::new().linear;
    let conic = ChartConic::of(edge.curve(), frame, tolerance)?;
    let (t0, t1) = edge.strict_domain().ok()?;
    let arc = conic.arc_of(spline, declared)?;
    let (low, high) = (t0.min(t1), t0.max(t1));
    let (from, to) = if forward { (t0, t1) } else { (t1, t0) };
    let exact = conic.pcurve(from, to)?;
    let gap_to = |vertex: Point2, end: Point2| {
        let gap = (end - vertex).length();
        (gap <= pcurve_uv_tolerance(&[end, vertex])).then_some(gap)
    };
    let gap = gap_to(vertices.0, exact.evaluate(exact.t_start()))?
        .max(gap_to(vertices.1, exact.evaluate(exact.t_end()))?);
    // One tolerance covers all that separates a vertex from the spline: no
    // point of the conic moves further than its major axis per radian.
    let slack = (tolerance - gap - arc.miss) / conic.major - arc.retraced;
    let covers = if declared.is_some() {
        arc.is(low, high, slack)
    } else {
        arc.contains(low, high, slack)
    };
    covers.then_some(exact)
}

/// The least weight of a spline, as a share of its greatest, for which its
/// distance from a conic is worked out: a light pole is reached from heavier
/// ones, and takes on their rounding. An arc of nearly half a turn in one
/// piece, the most uneven that exporters write, stays well above it.
const LEAST_WEIGHT_RATIO: f64 = 1.0e-3;

/// A circle or an ellipse in a plane's chart, in the parameter of the edge
/// it comes from: `center + cosine * cos(t) + sine * sin(t)`.
struct ChartConic {
    center: Point2,
    cosine: Vec2,
    sine: Vec2,
    major: f64,
    minor: f64,
    round: bool,
}

impl ChartConic {
    fn of(curve: &EdgeCurve, frame: &Frame3, tolerance: f64) -> Option<Self> {
        let (center, cosine, sine, major, minor, round) = match curve {
            EdgeCurve::Circle(circle) => {
                let radius = circle.radius();
                (
                    circle.center(),
                    circle.u_axis() * radius,
                    circle.v_axis() * radius,
                    radius,
                    radius,
                    true,
                )
            }
            EdgeCurve::Ellipse(ellipse) => (
                ellipse.center(),
                ellipse.u_axis() * ellipse.semi_major(),
                ellipse.v_axis() * ellipse.semi_minor(),
                ellipse.semi_major(),
                ellipse.semi_minor(),
                false,
            ),
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return None,
        };
        // How far the conic leaves the plane, which its chart image loses.
        let height = |along: Vec3| along.dot(frame.z).abs();
        let off = height(center - frame.origin) + height(cosine) + height(sine);
        let sizes = major >= minor && minor > 0.0 && major.is_finite();
        if !(off <= tolerance && sizes) {
            return None;
        }
        let in_chart = |along: Vec3| Vec2::new(along.dot(frame.x), along.dot(frame.y));
        let center = in_chart(center - frame.origin);
        Some(Self {
            center: Point2::new(center.x(), center.y()),
            cosine: in_chart(cosine),
            sine: in_chart(sine),
            major,
            minor,
            round,
        })
    }

    /// The parameters of this conic `spline` runs over between the declared
    /// trim's ends, or over its whole domain; `None` where that has no
    /// bound.
    fn arc_of(&self, spline: &NurbsCurve2D, declared: Option<(f64, f64)>) -> Option<TracedArc> {
        let (knots, poles, weights) = (spline.knots(), spline.control_points(), spline.weights());
        if spline.degree() != 2
            || poles.len() < 3
            || weights.len() != poles.len()
            || knots.len() != poles.len() + 3
        {
            return None;
        }
        let domain = (knots[2], knots[poles.len()]);
        let (low, high) = declared.map_or(domain, |(from, to)| (from.min(to), from.max(to)));
        if !(domain.0 <= low && low < high && high <= domain.1) {
            return None;
        }
        // A knot below the one before it, which rounding may leave, takes
        // the pieces out of order.
        if knots.windows(2).any(|pair| pair[0] > pair[1]) {
            return None;
        }
        // A knot counted three times may be a break, which STEP allows a
        // spline to have at its ends only.
        let ends = [0, knots.len() - 3];
        let mut runs = knots.windows(3).enumerate();
        if runs.any(|(at, run)| run[0] >= run[2] && !ends.contains(&at)) {
            return None;
        }
        // Only the weights' ratios count. Next to the largest their squares
        // and products are ordinary numbers, which the distance needs.
        let heaviest = weights.iter().copied().fold(0.0, f64::max);
        let lightest = weights.iter().copied().fold(f64::INFINITY, f64::min);
        let width = knots[knots.len() - 1] - knots[0];
        if !(lightest / heaviest >= LEAST_WEIGHT_RATIO && width.is_finite()) {
            return None;
        }
        let homogeneous = |index: usize| {
            let (offset, weight) = (poles[index] - self.center, weights[index] / heaviest);
            // Coordinates in which the conic is the unit circle and a point
            // of it at `t` is `(cos t, sin t)`.
            Homogeneous {
                x: offset.dot(self.cosine) / (self.major * self.major) * weight,
                y: offset.dot(self.sine) / (self.minor * self.minor) * weight,
                w: weight,
            }
        };
        let mut start = None;
        let mut miss = 0.0_f64;
        let mut run = Run::default();
        for span in 2..poles.len() {
            let (a, b) = (knots[span].max(low), knots[span + 1].min(high));
            if a >= b {
                continue;
            }
            // The Bezier poles of the piece over `[a, b]`, by blossoming.
            let local = [span - 2, span - 1, span].map(homogeneous);
            let at = |s: f64, t: f64| {
                let ratio = |from: usize, to: usize, at: f64| {
                    (at - knots[from]) / (knots[to] - knots[from])
                };
                let first = local[0].toward(local[1], ratio(span - 1, span + 1, s));
                let second = local[1].toward(local[2], ratio(span, span + 2, s));
                first.toward(second, ratio(span, span + 1, t))
            };
            let piece = [at(a, a), at(a, b), at(b, b)];
            miss = miss.max(conic_miss(&piece)? * self.major);
            start.get_or_insert_with(|| piece[0].y.atan2(piece[0].x));
            // A piece of positive weights on the unit circle turns by less
            // than half a turn, and one way if its poles do.
            let from = run.at;
            run.to(from + piece[0].turn_to(piece[1]));
            run.to(from + piece[0].turn_to(piece[2]));
        }
        let arc = TracedArc {
            start: start?,
            sweep: run.at,
            retraced: run.up.min(run.down),
            miss,
        };
        (arc.start.is_finite() && arc.sweep.is_finite()).then_some(arc)
    }

    /// The conic from `from` to `to`, two of the edge's parameters.
    fn pcurve(&self, from: f64, to: f64) -> Option<PCurve> {
        let phase = self.cosine.y().atan2(self.cosine.x());
        // The chart's own circles and ellipses turn one way only.
        let turns: f64 = if self.cosine.x() * self.sine.y() - self.cosine.y() * self.sine.x() > 0.0
        {
            1.0
        } else {
            -1.0
        };
        let (curve, zero) = if self.round {
            let circle = Circle2D::new(self.center, self.major).ok()?;
            (Curve2D::Circle(circle), phase)
        } else {
            let ellipse = Ellipse2D::new(self.center, self.major, self.minor, phase).ok()?;
            (Curve2D::Ellipse(ellipse), 0.0)
        };
        Some(PCurve::new(
            curve,
            turns.mul_add(from, zero),
            turns.mul_add(to, zero),
        ))
    }
}

/// The parameters a spline covers on its conic, from `start` on.
#[derive(Clone, Copy)]
struct TracedArc {
    start: f64,
    sweep: f64,
    /// How far in all the spline runs against its sweep, which is also the
    /// most it runs past either end.
    retraced: f64,
    /// The spline's greatest distance from the conic.
    miss: f64,
}

/// How a trace moves along its conic, in the conic's parameter.
#[derive(Default)]
struct Run {
    at: f64,
    /// How far it has gone up in all, and how far down.
    up: f64,
    down: f64,
}

impl Run {
    fn to(&mut self, at: f64) {
        self.up += (at - self.at).max(0.0);
        self.down += (self.at - at).max(0.0);
        self.at = at;
    }
}

impl TracedArc {
    /// Whether this is the arc from `low` to `high`, whole turns aside.
    /// Nothing is within a negative `slack`.
    fn is(self, low: f64, high: f64, slack: f64) -> bool {
        let from = self.start.min(self.start + self.sweep);
        let apart = (from - low + PI).rem_euclid(TAU) - PI;
        apart.abs() <= slack && (apart + self.sweep.abs() - (high - low)).abs() <= slack
    }

    /// Whether the arc from `low` to `high` is part of this one, whole turns
    /// aside. Nothing is within a negative `slack`.
    fn contains(self, low: f64, high: f64, slack: f64) -> bool {
        let from = self.start.min(self.start + self.sweep);
        let turns = ((low + slack - from) / TAU).floor() * TAU;
        slack >= 0.0
            && high - low <= TAU + slack
            && (self.sweep.abs() >= TAU - slack || high <= from + turns + self.sweep.abs() + slack)
    }
}

/// A weighted point, in coordinates where the conic is the unit circle.
#[derive(Clone, Copy)]
struct Homogeneous {
    x: f64,
    y: f64,
    w: f64,
}

impl Homogeneous {
    fn toward(self, other: Self, ratio: f64) -> Self {
        let mix = |a: f64, b: f64| (b - a).mul_add(ratio, a);
        Self {
            x: mix(self.x, other.x),
            y: mix(self.y, other.y),
            w: mix(self.w, other.w),
        }
    }

    /// `x x' + y y' - w w'`, zero for a point on the circle with itself.
    fn polar(self, other: Self) -> f64 {
        self.x
            .mul_add(other.x, self.y.mul_add(other.y, -(self.w * other.w)))
    }

    fn turn_to(self, other: Self) -> f64 {
        (self.x * other.y - self.y * other.x).atan2(self.x.mul_add(other.x, self.y * other.y))
    }
}

/// How far a quadratic piece can leave the unit circle anywhere on it.
///
/// With homogeneous coordinates `x`, `y`, `w` the quartics `x^2 + y^2 - w^2`
/// and `w^2` have Bernstein coefficients, the second's all positive, and their
/// quotient `r^2 - 1` lies within the quotients of the coefficients. `None`
/// where a pole is so far out that one of them has no value. The weights are
/// positive and at most one, and none is so small that its square loses digits.
fn conic_miss(piece: &[Homogeneous; 3]) -> Option<f64> {
    let [a, b, c] = *piece;
    let across = |off: f64, weight: f64| (off / weight).abs();
    let quotients = [
        across(a.polar(a), a.w * a.w),
        across(a.polar(b), a.w * b.w),
        across(
            2.0f64.mul_add(b.polar(b), a.polar(c)),
            2.0f64.mul_add(b.w * b.w, a.w * c.w),
        ),
        across(b.polar(c), b.w * c.w),
        across(c.polar(c), c.w * c.w),
    ];
    let most = quotients.into_iter().fold(0.0, f64::max);
    // `|r - 1| = |r^2 - 1| / (r + 1)`, and `r` is at least `sqrt(1 - most)`.
    let miss = most / (1.0 + (1.0 - most).max(0.0).sqrt());
    quotients.into_iter().all(f64::is_finite).then_some(miss)
}
