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
/// spline and the conic both come as close to the use's `vertices` as the
/// importer asks of any pcurve.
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
    let arc = conic.arc_of(spline, declared, tolerance)?;
    let (low, high) = (t0.min(t1), t0.max(t1));
    let (from, to) = if forward { (t0, t1) } else { (t1, t0) };
    let exact = conic.pcurve(from, to)?;
    let gaps = |ends: (Point2, Point2)| {
        let gap = |end: Point2, vertex: Point2| {
            let gap = (end - vertex).length();
            (gap <= pcurve_uv_tolerance(&[end, vertex])).then_some(gap)
        };
        Some(gap(ends.0, vertices.0)?.max(gap(ends.1, vertices.1)?))
    };
    let gap = gaps((
        exact.evaluate(exact.t_start()),
        exact.evaluate(exact.t_end()),
    ))?;
    // No point of the conic moves further than its major axis per radian.
    let covers = if let Some((first, last)) = declared {
        let (first, last) = (spline.evaluate(first), spline.evaluate(last));
        // A trim that ends on a break reads the point beyond it.
        let limits = [first, last].map(|end| conic.unit(end - conic.center, 1.0));
        arc.is(low, high, tolerance / conic.major)
            && arc.ends_at(limits, tolerance / conic.major)
            && (gaps((first, last)).is_some() || gaps((last, first)).is_some())
    } else {
        // What separates a vertex from the spline at most.
        let slack = (tolerance - gap - arc.miss - arc.jump) / conic.major;
        slack >= 0.0 && arc.contains(low, high, slack)
    };
    covers.then_some(exact)
}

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
    /// trim's ends, or over its whole domain; `None` unless every point of
    /// it is within `tolerance` of the conic, and it runs one way without a
    /// jump.
    fn arc_of(
        &self,
        spline: &NurbsCurve2D,
        declared: Option<(f64, f64)>,
        tolerance: f64,
    ) -> Option<TracedArc> {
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
        let homogeneous = |index: usize| self.unit(poles[index] - self.center, weights[index]);
        let angle = tolerance / self.major;
        let mut arc: Option<TracedArc> = None;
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
            let miss = conic_miss(&piece)? * self.major;
            if miss > tolerance {
                return None;
            }
            // A piece of positive weights on the unit circle turns by less
            // than half a turn, and one way if its poles do.
            let turn = piece[0].turn_to(piece[2]);
            let back = |turned: f64| turned * turn.signum() < -angle;
            if back(piece[0].turn_to(piece[1])) || back(piece[1].turn_to(piece[2])) {
                return None;
            }
            let Some(so_far) = &mut arc else {
                arc = Some(TracedArc {
                    start: piece[0].y.atan2(piece[0].x),
                    sweep: turn,
                    miss,
                    jump: 0.0,
                    ends: [piece[0], piece[2]],
                });
                continue;
            };
            let jump = so_far.ends[1].apart(piece[0]) * self.major;
            if jump > tolerance || so_far.sweep * turn < 0.0 {
                return None;
            }
            // What the pieces overlap by is not run over twice.
            so_far.sweep += so_far.ends[1].turn_to(piece[0]) + turn;
            so_far.miss = so_far.miss.max(miss);
            so_far.jump = so_far.jump.max(jump);
            so_far.ends[1] = piece[2];
        }
        arc.filter(|arc| arc.start.is_finite() && arc.sweep.is_finite())
    }

    /// A point `offset` from the center, in coordinates in which the conic is
    /// the unit circle and its point at `t` is `(cos t, sin t)`.
    fn unit(&self, offset: Vec2, weight: f64) -> Homogeneous {
        Homogeneous {
            x: offset.dot(self.cosine) / (self.major * self.major) * weight,
            y: offset.dot(self.sine) / (self.minor * self.minor) * weight,
            w: weight,
        }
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
struct TracedArc {
    start: f64,
    sweep: f64,
    /// The spline's greatest distance from the conic.
    miss: f64,
    /// The greatest distance between two pieces where they join.
    jump: f64,
    /// Where its first piece starts and its last one ends.
    ends: [Homogeneous; 2],
}

impl TracedArc {
    /// Whether this is the arc from `low` to `high`, whole turns aside.
    fn is(&self, low: f64, high: f64, slack: f64) -> bool {
        let from = self.start.min(self.start + self.sweep);
        let apart = (from - low + PI).rem_euclid(TAU) - PI;
        apart.abs() <= slack && (apart + self.sweep.abs() - (high - low)).abs() <= slack
    }

    /// Whether `limits`, which the spline's evaluation gives at its trim's
    /// ends, are where the arc starts and ends, in either order.
    fn ends_at(&self, limits: [Homogeneous; 2], slack: f64) -> bool {
        let [first, last] = self.ends;
        let near =
            |a: Homogeneous, b: Homogeneous| first.apart(a) <= slack && last.apart(b) <= slack;
        near(limits[0], limits[1]) || near(limits[1], limits[0])
    }

    /// Whether the arc from `low` to `high` is part of this one, whole turns
    /// aside.
    fn contains(&self, low: f64, high: f64, slack: f64) -> bool {
        let from = self.start.min(self.start + self.sweep);
        let turns = ((low + slack - from) / TAU).floor() * TAU;
        high - low <= TAU + slack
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

    /// The distance between the two points.
    fn apart(self, other: Self) -> f64 {
        (self.x / self.w - other.x / other.w).hypot(self.y / self.w - other.y / other.w)
    }

    fn turn_to(self, other: Self) -> f64 {
        (self.x * other.y - self.y * other.x).atan2(self.x.mul_add(other.x, self.y * other.y))
    }
}

/// How far a quadratic piece can leave the unit circle anywhere on it.
///
/// With homogeneous coordinates `x`, `y`, `w` the quartic `x^2 + y^2 - w^2`
/// lies within its Bernstein coefficients, and dividing by the least `w^2`
/// bounds `|r^2 - 1|`, which is at least `|r - 1|`.
fn conic_miss(piece: &[Homogeneous; 3]) -> Option<f64> {
    let [a, b, c] = *piece;
    let least = a.w.min(b.w).min(c.w);
    let most = [
        a.polar(a),
        a.polar(b),
        (a.polar(c) + 2.0 * b.polar(b)) / 3.0,
        b.polar(c),
        c.polar(c),
    ]
    .into_iter()
    .map(f64::abs)
    .fold(0.0, f64::max);
    let miss = most / (least * least);
    (least > 0.0 && miss.is_finite()).then_some(miss)
}
