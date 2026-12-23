//! Affine conversion of STEP pcurves and the signed cone evaluation chart.

use std::f64::consts::{PI, TAU};

use remus_math::curves2d::{Circle2D, Curve2D, Ellipse2D, Line2D, NurbsCurve2D};
use remus_math::surfaces::ConicalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point2, Point3, Vec2, Vec3};
use remus_topology::edge::{Edge, EdgeCurve};

use crate::IoError;

#[derive(Debug, Clone, Copy)]
pub(super) struct PcurveTransform {
    pub(super) origin: Point2,
    pub(super) x_axis: Vec2,
    pub(super) y_axis: Vec2,
}

impl PcurveTransform {
    pub(super) const fn diagonal(x_scale: f64, y_scale: f64) -> Self {
        Self {
            origin: Point2::new(0.0, 0.0),
            x_axis: Vec2::new(x_scale, 0.0),
            y_axis: Vec2::new(0.0, y_scale),
        }
    }

    pub(super) fn point(self, point: Point2) -> Point2 {
        self.origin + self.x_axis * point.x() + self.y_axis * point.y()
    }

    fn vector(self, vector: Vec2) -> Vec2 {
        self.x_axis * vector.x() + self.y_axis * vector.y()
    }
}

/// A parameter of a swept surface that is an angle in the file, and in the
/// kernel the parameter of four equal arcs, a rational quadratic each, over
/// `[0, 1]`.
#[derive(Debug, Clone, Copy)]
pub(super) struct ConicArcs {
    /// The file's angle where the first arc starts, in radians.
    pub(super) start: f64,
    /// The angle of one arc, at most a quarter turn.
    pub(super) step: f64,
}

impl ConicArcs {
    /// The kernel's parameter at `angle`: along an arc, the tangent of half
    /// the angle from its middle runs evenly. Angles past the ends continue
    /// with further arcs.
    fn parameter(self, angle: f64) -> f64 {
        let angle = angle - self.start;
        let arc = (angle / self.step).floor();
        let from_middle = (arc + 0.5).mul_add(-self.step, angle);
        let along = (0.5 * from_middle).tan() / (0.25 * self.step).tan();
        0.25 * (arc + along.mul_add(0.5, 0.5))
    }
}

/// The parameters of a swept B-spline surface that are angles in the file
/// and [`ConicArcs`] in the kernel: the turn of a revolved curve, and the
/// parameter of a swept conic.
///
/// The two differ by more than a scale, so only a pcurve along one of the
/// surface's parameters keeps its shape; any other has no exact counterpart
/// here and is refused.
#[derive(Debug, Clone, Copy)]
pub(super) struct ConicTurns {
    /// Radians per unit of the file's angles.
    pub(super) angle: f64,
    /// For `u` and `v`, `None` for a parameter the two share.
    pub(super) arcs: (Option<ConicArcs>, Option<ConicArcs>),
}

impl ConicTurns {
    /// How far a file may stray from a parameter line, or from a whole
    /// turn, and be on it: the rounding of its text, as a share of the
    /// value's own size where that is over one.
    const FLAT: f64 = 1e-12;

    fn parameter(self, value: f64, arcs: Option<ConicArcs>) -> f64 {
        arcs.map_or(value, |arcs| {
            let at = arcs.parameter(value * self.angle);
            // The text of a whole turn rounds to either side of it.
            let end = at.clamp(0.0, 1.0);
            if (at - end).abs() <= Self::FLAT {
                end
            } else {
                at
            }
        })
    }

    pub(super) fn point(self, at: Point2) -> Point2 {
        Point2::new(
            self.parameter(at.x(), self.arcs.0),
            self.parameter(at.y(), self.arcs.1),
        )
    }

    /// `curve` over its declared `range` on the kernel's parameters.
    pub(super) fn curve(
        self,
        curve: &Curve2D,
        range: Option<(f64, f64)>,
        pcurve_ref: u64,
    ) -> Result<(Curve2D, Option<(f64, f64)>), IoError> {
        let refuse = || IoError::UnsupportedEntity {
            entity: format!(
                "PCURVE #{pcurve_ref} across the parameter lines of a swept surface whose \
                 angle the kernel holds as a rational parameter"
            ),
        };
        let invalid = |error| IoError::ParseError {
            reason: format!("PCURVE #{pcurve_ref} on a swept surface: {error}"),
        };
        // The parameter a curve runs along: it moves by `along` and starts
        // at `from`.
        let runs_along_u = |along: Vec2, from: Point2| {
            let still = |along: f64, from: f64| along.abs() <= Self::FLAT * from.abs().max(1.0);
            match (still(along.x(), from.x()), still(along.y(), from.y())) {
                (false, true) => Some(true),
                (true, false) => Some(false),
                _ => None,
            }
        };
        let is_turn = |along_u: bool| {
            if along_u {
                self.arcs.0.is_some()
            } else {
                self.arcs.1.is_some()
            }
        };
        match curve {
            Curve2D::Line(line) => {
                let along_u =
                    runs_along_u(line.direction(), Point2::new(0.0, 0.0)).ok_or_else(refuse)?;
                let ahead = if along_u {
                    line.direction().x().signum()
                } else {
                    line.direction().y().signum()
                };
                let direction = if along_u {
                    Vec2::new(ahead, 0.0)
                } else {
                    Vec2::new(0.0, ahead)
                };
                let origin = self.point(line.origin());
                let range = if is_turn(along_u) {
                    range.map(|(first, last)| {
                        let at = |t| (self.point(line.evaluate(t)) - origin).dot(direction);
                        (at(first), at(last))
                    })
                } else {
                    range
                };
                let line = Line2D::new(origin, direction).map_err(invalid)?;
                Ok((Curve2D::Line(line), range))
            }
            Curve2D::Nurbs(spline) => {
                let points = spline.control_points();
                let across = points.iter().fold((0.0_f64, 0.0_f64), |across, at| {
                    let off = *at - points[0];
                    (across.0.max(off.x().abs()), across.1.max(off.y().abs()))
                });
                let along_u =
                    runs_along_u(Vec2::new(across.0, across.1), points[0]).ok_or_else(refuse)?;
                if !is_turn(along_u) {
                    let points = points.iter().map(|at| self.point(*at)).collect();
                    let (knots, weights) = (spline.knots().to_vec(), spline.weights().to_vec());
                    let spline = NurbsCurve2D::new(spline.degree(), knots, points, weights)
                        .map_err(invalid)?;
                    return Ok((Curve2D::Nurbs(spline), range));
                }
                // One that turns back would trace more than its ends' line.
                let ahead = points.windows(2).fold((true, true), |ahead, pair| {
                    let step = pair[1] - pair[0];
                    let step = if along_u { step.x() } else { step.y() };
                    (ahead.0 && step >= 0.0, ahead.1 && step <= 0.0)
                });
                if !(ahead.0 || ahead.1) {
                    return Err(refuse());
                }
                // A line keeps the spline's ends: an edge may use a part of
                // it, never more.
                let (first, last) = spline.domain();
                let ends = [first, last].map(|t| self.point(spline.evaluate(t)));
                let length = (ends[1] - ends[0]).length();
                let range = range.map(|(first, last)| {
                    let at = |t| (self.point(spline.evaluate(t)) - ends[0]).length();
                    (at(first), at(last))
                });
                let knots = vec![0.0, 0.0, length, length];
                let line =
                    NurbsCurve2D::new(1, knots, ends.to_vec(), vec![1.0; 2]).map_err(invalid)?;
                Ok((Curve2D::Nurbs(line), range))
            }
            Curve2D::Circle(_) | Curve2D::Ellipse(_) => Err(refuse()),
        }
    }
}

pub(super) fn transform_curve2d(
    transform: PcurveTransform,
    curve: Curve2D,
    pcurve_ref: u64,
    rotate_conic_axes: bool,
) -> Result<(Curve2D, f64, f64), IoError> {
    let invalid = |reason: &str| IoError::ParseError {
        reason: format!("PCURVE #{pcurve_ref} cannot be transformed exactly: {reason}"),
    };
    match curve {
        Curve2D::Line(line) => {
            let direction = transform.vector(line.direction());
            let scale = direction.length();
            if !scale.is_finite() || scale <= f64::EPSILON {
                return Err(invalid("its line direction collapses"));
            }
            let origin = transform.point(line.origin());
            if !origin.0.into_iter().all(f64::is_finite) {
                return Err(invalid("its line origin is non-finite"));
            }
            let line = Line2D::new(origin, direction)
                .map_err(|_| invalid("its line direction is invalid"))?;
            Ok((Curve2D::Line(line), scale, 0.0))
        }
        Curve2D::Circle(circle) => {
            let center = transform.point(circle.center());
            let axis_a = transform.vector(Vec2::new(circle.radius(), 0.0));
            let axis_b = transform.vector(Vec2::new(0.0, circle.radius()));
            transformed_ellipse(center, axis_a, axis_b, true, pcurve_ref, rotate_conic_axes)
        }
        Curve2D::Ellipse(ellipse) => {
            let (sin_rotation, cos_rotation) = ellipse.rotation().sin_cos();
            let axis_a = transform.vector(Vec2::new(
                ellipse.semi_major() * cos_rotation,
                ellipse.semi_major() * sin_rotation,
            ));
            let axis_b = transform.vector(Vec2::new(
                -ellipse.semi_minor() * sin_rotation,
                ellipse.semi_minor() * cos_rotation,
            ));
            transformed_ellipse(
                transform.point(ellipse.center()),
                axis_a,
                axis_b,
                false,
                pcurve_ref,
                rotate_conic_axes,
            )
        }
        Curve2D::Nurbs(nurbs) => {
            let control_points: Vec<_> = nurbs
                .control_points()
                .iter()
                .map(|point| transform.point(*point))
                .collect();
            if !control_points
                .iter()
                .all(|point| point.0.into_iter().all(f64::is_finite))
            {
                return Err(invalid("its NURBS control points are non-finite"));
            }
            let transformed = NurbsCurve2D::new(
                nurbs.degree(),
                nurbs.knots().to_vec(),
                control_points,
                nurbs.weights().to_vec(),
            )
            .map_err(|error| invalid(&format!("NURBS reconstruction failed: {error}")))?;
            Ok((Curve2D::Nurbs(transformed), 1.0, 0.0))
        }
    }
}

fn transformed_ellipse(
    center: Point2,
    mut axis_a: Vec2,
    mut axis_b: Vec2,
    prefer_circle: bool,
    pcurve_ref: u64,
    rotate_conic_axes: bool,
) -> Result<(Curve2D, f64, f64), IoError> {
    // Diagonal chart scaling can shear a rotated ellipse's two axes.
    // Diagonalize their Gram matrix by rotating the parameter phase, which
    // preserves both the curve and the order of its parameter values.
    let mut phase = 0.0;
    let scale = axis_a.length().max(axis_b.length());
    if rotate_conic_axes && scale.is_finite() && scale > 0.0 {
        let a = axis_a * (1.0 / scale);
        let b = axis_b * (1.0 / scale);
        let cross = a.dot(b);
        if cross.abs() > 128.0 * f64::EPSILON {
            phase = 0.5 * (2.0 * cross).atan2(a.dot(a) - b.dot(b));
            let (sin, cos) = phase.sin_cos();
            (axis_a, axis_b) = (axis_a * cos + axis_b * sin, axis_b * cos - axis_a * sin);
        }
    }
    let length_a = axis_a.length();
    let length_b = axis_b.length();
    let scale = length_a.max(length_b).max(1.0);
    let orthogonal = axis_a.dot(axis_b).abs() <= 128.0 * f64::EPSILON * scale * scale;
    let determinant = axis_a.x().mul_add(axis_b.y(), -(axis_a.y() * axis_b.x()));
    if !center.0.into_iter().all(f64::is_finite)
        || !length_a.is_finite()
        || !length_b.is_finite()
        || length_a <= f64::EPSILON
        || length_b <= f64::EPSILON
        || !orthogonal
        || determinant <= 0.0
    {
        return Err(IoError::ParseError {
            reason: format!(
                "PCURVE #{pcurve_ref} has a conic whose parameter-space unit transform is not an orientation-preserving orthogonal ellipse"
            ),
        });
    }
    let equal = (length_a - length_b).abs() <= 128.0 * f64::EPSILON * scale;
    if prefer_circle && equal {
        let circle = Circle2D::new(center, 0.5 * (length_a + length_b)).map_err(|error| {
            IoError::ParseError {
                reason: format!("PCURVE #{pcurve_ref} circle transform failed: {error}"),
            }
        })?;
        return Ok((
            Curve2D::Circle(circle),
            1.0,
            axis_a.y().atan2(axis_a.x()) - phase,
        ));
    }
    let (major, minor, shift) = if length_a >= length_b {
        (axis_a, length_b, 0.0)
    } else {
        (axis_b, length_a, -std::f64::consts::FRAC_PI_2)
    };
    let ellipse = Ellipse2D::new(center, major.length(), minor, major.y().atan2(major.x()))
        .map_err(|error| IoError::ParseError {
            reason: format!("PCURVE #{pcurve_ref} ellipse transform failed: {error}"),
        })?;
    Ok((Curve2D::Ellipse(ellipse), 1.0, shift - phase))
}

/// The evaluator uses a signed radius. On the lower nappe the outward
/// radial longitude returned by the kernel occurs half a turn from its
/// evaluation longitude. STEP also uses the signed radius.
pub(super) fn cone_uv(cone: &ConicalSurface, point: Point3) -> Point2 {
    let offset = point - cone.apex();
    let height = offset.dot(cone.axis());
    let mut u = offset.dot(cone.y_axis()).atan2(offset.dot(cone.x_axis()));
    if height < 0.0 {
        u += PI;
    }
    Point2::new(u.rem_euclid(TAU), height / cone.half_angle().sin())
}

/// A generator reaching the apex keeps the longitude of its other end.
/// At the apex every longitude evaluates to the same point.
pub(super) fn cone_vertex_uvs(
    cone: &ConicalSurface,
    (start, end): (Point3, Point3),
) -> (Point2, Point2) {
    let (mut a, mut b) = (cone_uv(cone, start), cone_uv(cone, end));
    let is_apex = |p: Point3| (p - cone.apex()).length() <= Tolerance::new().linear;
    if is_apex(start) {
        a = Point2::new(b.x(), 0.0);
    }
    if is_apex(end) {
        b = Point2::new(a.x(), 0.0);
    }
    (a, b)
}

/// A cone point's offset from the apex at kernel parameters `(u, v)`.
///
/// The same arithmetic as [`ConicalSurface::evaluate`] without its final
/// addition of the apex, so its rounding scales with the offset, not with
/// how far the part lies from the origin.
pub(super) fn cone_offset(cone: &ConicalSurface, u: f64, v: f64) -> Vec3 {
    let (sin_u, cos_u) = u.sin_cos();
    let (sin_a, cos_a) = cone.half_angle().sin_cos();
    let radial = cone.x_axis() * cos_u + cone.y_axis() * sin_u;
    (radial * cos_a + cone.axis() * sin_a) * v
}

/// An affine pcurve over a trim inside its knot span: a line, or a
/// degree-one B-spline with exactly two equally weighted poles and the
/// clamped knots `[k0, k0, k1, k1]`, which is exactly
/// `P0 + (t - k0) / (k1 - k0) · (P1 - P0)` on `[k0, k1]`. Anything else (an
/// interior pole, unequal weights, a trim outside the span) is not one.
#[derive(Debug, Clone)]
pub(super) enum AffineTrace {
    Line(Line2D),
    Spline { poles: [Point2; 2], knots: [f64; 2] },
}

impl AffineTrace {
    pub(super) fn of(curve: &Curve2D, (from, to): (f64, f64)) -> Option<Self> {
        match curve {
            Curve2D::Line(line) => Some(Self::Line(line.clone())),
            Curve2D::Nurbs(nurbs) => {
                let &[p0, p1] = nurbs.control_points() else {
                    return None;
                };
                let &[k0, k0_end, k1_start, k1] = nurbs.knots() else {
                    return None;
                };
                let &[w0, w1] = nurbs.weights() else {
                    return None;
                };
                // The clamped knots and the two weights must agree exactly.
                #[allow(clippy::float_cmp)]
                let clamped_equal = k0 == k0_end && k1 == k1_start && w0 == w1;
                let finite = [k0, k1, k1 - k0, w0, from, to]
                    .into_iter()
                    .chain(p0.0)
                    .chain(p1.0)
                    .all(f64::is_finite);
                let in_span = |t: f64| k0 <= t && t <= k1;
                if nurbs.degree() != 1
                    || !clamped_equal
                    || !finite
                    || k0 >= k1
                    || w0 <= 0.0
                    || !in_span(from)
                    || !in_span(to)
                {
                    return None;
                }
                Some(Self::Spline {
                    poles: [p0, p1],
                    knots: [k0, k1],
                })
            }
            Curve2D::Circle(_) | Curve2D::Ellipse(_) => None,
        }
    }

    /// The line it traces, and the trim in that line's own (arc-length)
    /// parameter.
    pub(super) fn line(&self, (from, to): (f64, f64)) -> Option<(Line2D, (f64, f64))> {
        match self {
            Self::Line(line) => Some((line.clone(), (from, to))),
            Self::Spline {
                poles: [p0, p1],
                knots: [k0, k1],
            } => {
                let span = *p1 - *p0;
                let length = span.length();
                if !length.is_finite() {
                    return None;
                }
                let line = Line2D::new(*p0, span).ok()?;
                let at = |t: f64| (t - k0) / (k1 - k0) * length;
                Some((line, (at(from), at(to))))
            }
        }
    }

    /// The control points and knots [`Self::into_curve`] allocates.
    pub(super) const fn construction(&self) -> Option<(usize, usize)> {
        match self {
            Self::Line(_) => None,
            Self::Spline { .. } => Some((2, 4)),
        }
    }

    /// The curve to keep: a line as it is, a B-spline with its poles and
    /// knots and unit weights. Its equal weights cancel exactly, but
    /// evaluated as stored they can vanish or overflow in the weighted sums
    /// (the evaluator falls back to the first pole below machine epsilon),
    /// so the kept curve would not trace the certified line.
    pub(super) fn into_curve(self) -> Option<Curve2D> {
        match self {
            Self::Line(line) => Some(Curve2D::Line(line)),
            Self::Spline {
                poles,
                knots: [k0, k1],
            } => NurbsCurve2D::new(1, vec![k0, k0, k1, k1], poles.to_vec(), vec![1.0, 1.0])
                .ok()
                .map(Curve2D::Nurbs),
        }
    }
}

/// The line an affine pcurve traces over a trim inside its knot span, and
/// that trim in the line's own (arc-length) parameter (see
/// [`AffineTrace`]).
pub(super) fn affine_pcurve_line(
    curve: &Curve2D,
    range: (f64, f64),
) -> Option<(Line2D, (f64, f64))> {
    AffineTrace::of(curve, range)?.line(range)
}

/// Certify the entire lift of an affine UV segment against an oriented
/// line or circular edge. The two parameters may advance at different
/// speeds in general; affine generators and parallels admit this direct
/// comparison at equal trim fractions.
pub(super) fn cone_line_follows_edge(
    cone: &ConicalSurface,
    edge: &Edge,
    forward: bool,
    (start, end): (Point3, Point3),
    line: &Line2D,
    (from, to): (f64, f64),
    tolerance: f64,
) -> Option<bool> {
    let (a, b) = (line.evaluate(from), line.evaluate(to));
    // Every comparison is made in offsets from the apex. Subtracting two
    // stored points rounds relative to their difference, so the bound
    // follows the part's own size wherever it is placed.
    let (start, end) = (start - cone.apex(), end - cone.apex());
    let center = if let EdgeCurve::Circle(circle) = edge.curve() {
        circle.center() - cone.apex()
    } else {
        Vec3::new(0.0, 0.0, 0.0)
    };
    let offset_scale = start
        .0
        .into_iter()
        .chain(end.0)
        .chain(center.0)
        .fold(1.0_f64, |m, x| m.max(x.abs()));
    let local_scale = a.y().abs().max(b.y().abs()).max(1.0);
    let phase = a.x().abs().max(b.x().abs()).max(1.0);
    let radius = cone.radius_at(a.y());
    let max_radius = radius.abs().max(cone.radius_at(b.y()).abs());
    let parameter_size = from.abs().max(to.abs());
    let chart_size = line.origin() - Point2::new(0.0, 0.0);
    let chart_roundoff = (Vec2::new(chart_size.x().abs(), chart_size.y().abs())
        + Vec2::new(line.direction().x().abs(), line.direction().y().abs()) * parameter_size)
        * (8.0 * f64::EPSILON);
    let rounding = f64::EPSILON * (4.0 * offset_scale + 32.0 * local_scale * phase)
        + chart_roundoff.x() * max_radius
        + chart_roundoff.y();
    let sweep = b.x() - a.x();
    let error = match edge.curve() {
        EdgeCurve::Line => {
            // Holding U fixed gives a straight generator. Bound the
            // difference to that line over the full V and U excursions.
            let endpoint_gap = (cone_offset(cone, a.x(), a.y()) - start)
                .length()
                .max((cone_offset(cone, a.x(), b.y()) - end).length());
            if sweep.abs() >= PI / 2.0 {
                return Some(false);
            }
            let angular_gap = max_radius * sweep.abs();
            endpoint_gap + angular_gap
        }
        EdgeCurve::Circle(circle) => {
            let Ok((from, to)) = edge.strict_domain() else {
                return Some(false);
            };
            let (from, to) = if forward { (from, to) } else { (to, from) };
            let sense = cone.axis().dot(circle.normal()).signum();
            let expected_sweep = sense * (to - from);
            let angle_gap = (sweep - expected_sweep).abs();
            if sweep.signum() != expected_sweep.signum() || angle_gap >= PI / 2.0 {
                return Some(false);
            }
            let (sin, cos) = a.x().sin_cos();
            let radial = cone.x_axis() * cos + cone.y_axis() * sin;
            let tangent = cone.y_axis() * cos - cone.x_axis() * sin;
            let (edge_sin, edge_cos) = from.sin_cos();
            let edge_radial = circle.u_axis() * edge_cos + circle.v_axis() * edge_sin;
            let center_gap = (cone.axis() * (a.y() * cone.half_angle().sin()) - center).length();
            // Compare the cosine and sine coefficients at the same
            // directed phase, then charge the angular and slant drift.
            let cosine_gap = (radial * radius - edge_radial * circle.radius()).length();
            let sine_gap =
                (tangent * (radius * sense) - circle.tangent(from) * circle.radius()).length();
            center_gap
                + cosine_gap.hypot(sine_gap)
                + angle_gap * radius.abs()
                + (b.y() - a.y()).abs()
        }
        EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_)
        | EdgeCurve::NurbsCurve(_) => return None,
    };
    Some(error.is_finite() && error + rounding <= tolerance)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn cone_chart_scaling_preserves_a_rotated_ellipse_and_its_trim_phase() {
        let curve =
            Curve2D::Ellipse(Ellipse2D::new(Point2::new(1.2, -4.3), 3.0, 0.5, 0.83).unwrap());
        let mut chart = PcurveTransform::diagonal(0.25, 4.0);
        chart.origin = Point2::new(0.0, 1.4);
        let (transformed, scale, shift) = transform_curve2d(chart, curve.clone(), 1, true).unwrap();
        for i in 0..=48 {
            let t = f64::from(i) / 6.0 - 2.0;
            let expected = chart.point(curve.evaluate(t));
            assert!((transformed.evaluate(t.mul_add(scale, shift)) - expected).length() < 1e-12);
        }
    }

    #[test]
    fn affine_pcurve_line_traces_a_two_pole_spline_over_its_trim() {
        let spline = |degree, poles: Vec<Point2>, knots: Vec<f64>, weights: Vec<f64>| {
            Curve2D::Nurbs(NurbsCurve2D::new(degree, knots, poles, weights).unwrap())
        };
        let (p0, p1) = (Point2::new(TAU, 5.0), Point2::new(0.0, 5.0));
        let curve = spline(1, vec![p0, p1], vec![8.0, 8.0, 11.0, 11.0], vec![2.0, 2.0]);
        for (from, to) in [(8.0, 11.0), (11.0, 8.0), (8.5, 10.25)] {
            let (line, (a, b)) = affine_pcurve_line(&curve, (from, to)).unwrap();
            for i in 0..=8 {
                let fraction = f64::from(i) / 8.0;
                let t = from + fraction * (to - from);
                let s = a + fraction * (b - a);
                assert!((line.evaluate(s) - curve.evaluate(t)).length() < 1e-14);
            }
        }
        // Trims past the knots, unequal weights and interior poles (even on
        // the segment) have no line.
        assert!(affine_pcurve_line(&curve, (7.0, 11.0)).is_none());
        let rational = spline(1, vec![p0, p1], vec![8.0, 8.0, 11.0, 11.0], vec![1.0, 2.0]);
        assert!(affine_pcurve_line(&rational, (8.0, 11.0)).is_none());
        let middle = Point2::new(PI, 5.0);
        for (degree, knots) in [
            (1, vec![8.0, 8.0, 9.5, 11.0, 11.0]),
            (2, vec![8.0, 8.0, 8.0, 11.0, 11.0, 11.0]),
        ] {
            let curve = spline(degree, vec![p0, middle, p1], knots, vec![1.0; 3]);
            assert!(affine_pcurve_line(&curve, (8.0, 11.0)).is_none());
        }
    }

    #[test]
    fn affine_trace_keeps_a_curve_that_traces_its_line() {
        let (p0, p1) = (Point2::new(0.0, 5.0), Point2::new(TAU, 5.0));
        // Equal weights that vanish (the evaluator's epsilon cutoff returns
        // the first pole) or overflow in its weighted sums, and spans from
        // 1e-9 down to one ulp.
        for weight in [1e-18, f64::EPSILON / 2.0, 5e-324, 1e300, f64::MAX] {
            for (k0, k1) in [(8.0, 11.0), (8.0, 8.0 + 1e-9), (8.0, 8.0_f64.next_up())] {
                let stored = Curve2D::Nurbs(
                    NurbsCurve2D::new(1, vec![k0, k0, k1, k1], vec![p0, p1], vec![weight; 2])
                        .unwrap(),
                );
                for range in [(k0, k1), (k1, k0)] {
                    let trace = AffineTrace::of(&stored, range).unwrap();
                    assert_eq!(trace.construction(), Some((2, 4)));
                    let (line, _) = trace.line(range).unwrap();
                    let kept = match trace.clone().into_curve() {
                        Some(Curve2D::Nurbs(kept)) => kept,
                        other => unreachable!("{weight} on [{k0}, {k1}]: {other:?}"),
                    };
                    assert_eq!(kept.knots(), [k0, k0, k1, k1]);
                    assert_eq!(kept.control_points(), [p0, p1]);
                    assert_eq!(kept.weights(), [1.0, 1.0]);
                    // The kept curve's whole trim is the certified line's.
                    let ends = [kept.evaluate(range.0), kept.evaluate(range.1)];
                    let expected = if range.0 < range.1 {
                        [p0, p1]
                    } else {
                        [p1, p0]
                    };
                    for (end, expected) in ends.into_iter().zip(expected) {
                        assert!((end - expected).length() < 1e-14, "{weight} {range:?}");
                    }
                    // Every trim parameter lands on the certified line, at
                    // the point the line's own parameter puts it.
                    for i in 0..=16 {
                        let fraction = f64::from(i) / 16.0;
                        let t = (range.1 - range.0).mul_add(fraction, range.0);
                        let (_, (s, _)) = trace.line((t, t)).unwrap();
                        let gap = (line.evaluate(s) - kept.evaluate(t)).length();
                        assert!(
                            gap < 1e-12,
                            "{weight} [{k0}, {k1}] {range:?} {fraction}: {gap}"
                        );
                    }
                }
            }
        }
        let line = Curve2D::Line(Line2D::new(p0, Vec2::new(1.0, 0.0)).unwrap());
        let trace = AffineTrace::of(&line, (0.0, 1.0)).unwrap();
        assert_eq!(trace.construction(), None);
        assert!(matches!(trace.into_curve(), Some(Curve2D::Line(_))));
    }
}
