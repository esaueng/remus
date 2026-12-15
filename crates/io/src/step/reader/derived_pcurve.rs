//! Whole-span qualification of derived pcurve trims on cylindrical rings.
//!
//! On a cylinder the ring is a constant-height segment in the lifted chart.
//! A pcurve can change speed along it: the proof uses its directed angular
//! coverage and a bound on its height, without pairing equal fractions of
//! the two native parameter ranges. An affine map of the actual angular
//! ends to the 3D edge trim lets the carrier proof bound their joint residual.

use std::f64::consts::{PI, TAU};
use std::ops::RangeInclusive;

use remus_math::curves2d::{Curve2D, NurbsCurve2D};
use remus_math::nurbs::NurbsCurve;
use remus_math::nurbs::basis::find_span;
use remus_math::nurbs::knot_ops::curve_knot_insert;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::FaceSurface;

use super::{
    MAX_UNTRIMMED_NURBS_RECOVERY_CONTROL_POINTS, MAX_UNTRIMMED_NURBS_RECOVERY_DEGREE,
    RECTANGLE_KNOT_EPS, knots_exact, vertex_lifts_in_bounds,
};
use crate::IoError;
use crate::limits::ensure_limit;

type Range = (f64, f64);
// A loose file uncertainty can account for carrier disagreement. The trace
// must still follow the right angular interval at the ring's height.
const MAX_RING_TRACE_TOLERANCE_MM: f64 = 1e-6;
const MAX_ENDPOINT_HITS: usize = 16;
const MAX_CARRIER_PROOF_DEPTH: u8 = 8;

#[allow(clippy::too_many_arguments)]
pub(super) fn qualify(
    surface: &FaceSurface,
    edge: &Edge,
    forward: bool,
    curve: &Curve2D,
    range: Range,
    expected: (Point2, Point2),
    tolerance: f64,
    entity: u64,
    reserve: impl Fn(usize, usize) -> Result<(), IoError>,
    bindable: impl Fn((Point2, Point2)) -> bool,
) -> Result<Range, IoError> {
    let (FaceSurface::Cylinder(cylinder), EdgeCurve::Circle(circle)) = (surface, edge.curve())
    else {
        return Ok(range);
    };
    let failure = || IoError::ParseError {
        reason: format!("PCURVE #{entity} has no derived trim certified on its 3D edge"),
    };
    if let Curve2D::Nurbs(nurbs) = curve {
        ensure_limit(
            "degree of a derived ring pcurve",
            nurbs.degree(),
            MAX_UNTRIMMED_NURBS_RECOVERY_DEGREE,
        )?;
        // The generic constructor admits a few ulps of noise in knot
        // order. Positivity and span lookup here require exact order.
        if nurbs.knots().windows(2).any(|pair| pair[1] < pair[0]) {
            return Err(failure());
        }
    }
    let (start, end) = edge.strict_domain().map_err(|_| failure())?;
    let edge_range = if forward { (start, end) } else { (end, start) };
    let ring = Ring::new(cylinder, circle, edge_range, tolerance).ok_or_else(failure)?;
    if bindable((curve.evaluate(range.0), curve.evaluate(range.1)))
        && ring.certifies(curve, range, &reserve)?
    {
        return Ok(range);
    }
    // Only a piecewise linear basis has a bounded exhaustive inverse on
    // its spans here. Higher-degree certification failures keep the parse error.
    if edge.start() != edge.end()
        && let Curve2D::Nurbs(nurbs) = curve
        && nurbs.degree() == 1
        && let Some(alternate) =
            ring.linear_alternative(curve, nurbs, expected, &reserve, &bindable)?
    {
        return Ok(alternate);
    }
    Err(failure())
}

struct Ring {
    start: f64,
    sweep: f64,
    height: f64,
    angular_gain: f64,
    height_gain: f64,
    budget: f64,
    carrier_roundoff: f64,
    center_gap: Vec3,
    radial_gap: f64,
    edge_arc: Arc,
    cylinder_axes: (Vec3, Vec3),
}

#[derive(Clone, Copy)]
struct Arc {
    radial: Vec3,
    tangent: Vec3,
    sweep: f64,
}

impl Arc {
    fn at(self, fraction: f64) -> Vec3 {
        let (sin, cos) = (fraction * self.sweep).sin_cos();
        self.radial * cos + self.tangent * sin
    }
}

impl Ring {
    fn new(
        cylinder: &remus_math::surfaces::CylindricalSurface,
        circle: &remus_math::curves::Circle3D,
        (start, end): Range,
        tolerance: f64,
    ) -> Option<Self> {
        let sign = cylinder.axis().dot(circle.normal()).signum();
        let (sin, cos) = start.sin_cos();
        let edge_radial = circle.u_axis() * cos + circle.v_axis() * sin;
        let edge_tangent = circle.tangent(start);
        let phase = edge_radial
            .dot(cylinder.y_axis())
            .atan2(edge_radial.dot(cylinder.x_axis()));
        let (sin, cos) = phase.sin_cos();
        let radial = cylinder.x_axis() * cos + cylinder.y_axis() * sin;
        let tangent = cylinder.y_axis() * cos - cylinder.x_axis() * sin;
        let relative_center = circle.center() - cylinder.origin();
        let height = relative_center.dot(cylinder.axis());
        let radius = cylinder.radius();
        let edge_radius = circle.radius();
        // The two harmonic coefficients act on one unit vector. Bounding
        // them jointly charges an exact coaxial radius difference once.
        let edge_arc = Arc {
            radial: edge_radial * edge_radius,
            tangent: edge_tangent * edge_radius,
            sweep: end - start,
        };
        let radial_gap = harmonic_gain(
            edge_arc.radial - radial * radius,
            edge_arc.tangent * sign - tangent * radius,
        );
        // The subtraction of stored centers rounds at their separation.
        // Carrier construction and trigonometry also use this local scale.
        let local_scale = radius
            .max(edge_radius * start.abs().max(end.abs()).max(1.0))
            .max(relative_center.length())
            .max(height.abs())
            .max(1.0);
        let carrier_roundoff = 128.0 * f64::EPSILON * local_scale;
        // Charge each world-coordinate addition once, at the spacing of
        // the binade containing that component's largest intermediate.
        // Four local scales cover both radial terms, the axial term and
        // the permitted chart excursion, before padding for rounding.
        let reach = 4.0 * local_scale;
        let evaluation_roundoff = (placement_roundoff(circle.center(), reach, 2.0)
            + placement_roundoff(cylinder.origin(), reach, 3.0))
        .length();
        let budget = tolerance - carrier_roundoff - evaluation_roundoff;
        (budget.is_finite() && budget > 0.0).then_some(Self {
            start: phase,
            sweep: sign * (end - start),
            height,
            angular_gain: radius * harmonic_gain(cylinder.x_axis(), cylinder.y_axis()),
            height_gain: cylinder.axis().length(),
            budget,
            carrier_roundoff,
            center_gap: relative_center - cylinder.axis() * height,
            radial_gap,
            edge_arc,
            cylinder_axes: (cylinder.x_axis() * radius, cylinder.y_axis() * radius),
        })
    }

    fn certifies(
        &self,
        curve: &Curve2D,
        (from, to): Range,
        reserve: &impl Fn(usize, usize) -> Result<(), IoError>,
    ) -> Result<bool, IoError> {
        let start = curve.evaluate(from);
        let end = curve.evaluate(to);
        if !start.0.into_iter().chain(end.0).all(f64::is_finite) {
            return Ok(false);
        }
        let phase = lift_angle(self.start, start.x());
        let angle_gap = (start.x() - phase)
            .abs()
            .max((end.x() - (phase + self.sweep)).abs());
        let sweep = end.x() - start.x();
        let follows_use = (sweep > 0.0 && self.sweep > 0.0) || (sweep < 0.0 && self.sweep < 0.0);
        // Keep the nominal phase as a guard against a different branch.
        // The residual proof compares arcs joining the actual ends.
        if !angle_gap.is_finite() || angle_gap >= PI / 2.0 || !follows_use {
            return Ok(false);
        }
        let (sin, cos) = start.x().sin_cos();
        let (x, y) = self.cylinder_axes;
        let wall_arc = Arc {
            radial: x * cos + y * sin,
            tangent: y * cos - x * sin,
            sweep,
        };
        let low = from.min(to);
        let high = from.max(to);
        let direction = self.sweep.signum() * (to - from).signum();
        let mut bounds = ChartBounds::new(direction, self.height);
        let degree = match curve {
            Curve2D::Line(line) => {
                bounds.include(curve.evaluate(low));
                bounds.include(curve.evaluate(high));
                bounds.include_scale(line.origin());
                bounds.include_scale(Point2::new(
                    line.direction().x() * low.abs().max(high.abs()),
                    line.direction().y() * low.abs().max(high.abs()),
                ));
                1
            }
            Curve2D::Nurbs(nurbs) => {
                let degree = nurbs.degree();
                reserve(nurbs.control_points().len(), 0)?;
                let Some(active) = active_controls(nurbs, low, high) else {
                    return Ok(false);
                };
                if degree == 1 {
                    // The trimmed part of a rational linear span is the
                    // chord between its clipped ends, even with unequal
                    // weights and very short or nonuniform knot intervals.
                    bounds.include(nurbs.evaluate(low));
                    for &pole in &nurbs.control_points()[*active.start() + 1..*active.end()] {
                        bounds.include(pole);
                    }
                    bounds.include(nurbs.evaluate(high));
                    // A clipped end can be small due to cancellation of
                    // large poles. Charge evaluation roundoff at their
                    // original magnitude.
                    bounds.include_scale(nurbs.control_points()[*active.start()]);
                    bounds.include_scale(nurbs.control_points()[*active.end()]);
                } else {
                    // Positive rational B-spline bases preserve ordered
                    // scalar controls. Replacing each angular control by
                    // the running maximum would make the trace monotone,
                    // shifting any point by at most the control backtrack.
                    for &pole in &nurbs.control_points()[active] {
                        bounds.include(pole);
                    }
                }
                degree
            }
            // Coordinate extrema partition a UV conic into intervals
            // monotone in both axes. These events bound the height and all
            // backtracking, including a conic arc close to a straight line.
            Curve2D::Circle(_) | Curve2D::Ellipse(_) => {
                let Some(events) = conic_extrema(curve, low, high, &mut bounds) else {
                    return Ok(false);
                };
                for t in events {
                    bounds.include(curve.evaluate(t));
                }
                1
            }
        };
        if self.bounds_fit(&bounds, (wall_arc, angle_gap), degree + 1, reserve)? {
            return Ok(true);
        }
        if let Curve2D::Nurbs(nurbs) = curve
            && degree > 1
            && let Some((refined, operations)) = refine_bounds(nurbs, low, high, bounds, reserve)?
        {
            return self.bounds_fit(
                &refined,
                (wall_arc, angle_gap),
                degree + 1 + operations,
                reserve,
            );
        }
        Ok(false)
    }

    fn bounds_fit(
        &self,
        bounds: &ChartBounds,
        (wall_arc, angle_gap): (Arc, f64),
        arithmetic_steps: usize,
        reserve: &impl Fn(usize, usize) -> Result<(), IoError>,
    ) -> Result<bool, IoError> {
        let roundoff = 128.0 * f64::EPSILON * arithmetic_steps as f64;
        let angle_roundoff = roundoff
            * bounds
                .scale_u
                .max(self.start.abs())
                .max(self.sweep.abs())
                .max(1.0);
        let height_roundoff = roundoff * bounds.scale_v.max(self.height.abs()).max(1.0);
        // The wall arc joins the actual UV endpoints at the ring height.
        // Monotone coverage gives a correspondence in angle regardless of
        // pcurve speed. The backtrack bound also bounds any overshoot past
        // its endpoints. Carrier alignment is charged separately below.
        let gap = self.height_gain * (bounds.height_gap + height_roundoff)
            + self.angular_gain * (bounds.backtrack + angle_roundoff);
        if !(gap.is_finite()
            && gap <= MAX_RING_TRACE_TOLERANCE_MM
            && bounds.backtrack <= angle_roundoff)
        {
            return Ok(false);
        }
        self.carriers_fit(
            wall_arc,
            angle_gap + angle_roundoff,
            self.budget - gap,
            reserve,
        )
    }

    fn carriers_fit(
        &self,
        wall: Arc,
        angle_gap: f64,
        budget: f64,
        reserve: &impl Fn(usize, usize) -> Result<(), IoError>,
    ) -> Result<bool, IoError> {
        let radial_bound = self.radial_gap + self.angular_gain * angle_gap + self.carrier_roundoff;
        if self.center_gap.length() + radial_bound <= budget {
            return Ok(true);
        }
        if budget <= 0.0 {
            return Ok(false);
        }
        // Compare the two arcs with an affine map of their angular ranges.
        // For their radial vectors E and W, the residual's second derivative
        // is -edge_speed² (E - W) + (wall_speed² - edge_speed²) W.
        // Phase drift from the matched-speed pair is affine and bounded by
        // the ends, so radial_bound bounds E - W throughout the span.
        let speed_gap = (wall.sweep - self.sweep).abs();
        let speed_sum = wall.sweep.abs() + self.sweep.abs();
        let curvature = (self.sweep.powi(2) * radial_bound
            + speed_gap * speed_sum * self.angular_gain)
            * (1.0 + 16.0 * f64::EPSILON);
        if !curvature.is_finite() {
            return Ok(false);
        }
        let gap_at = |fraction| {
            ((self.edge_arc.at(fraction) - wall.at(fraction)) + self.center_gap).length()
        };
        reserve(2, 0)?;
        carrier_span_fits(
            &gap_at,
            (0.0, 1.0),
            (gap_at(0.0), gap_at(1.0)),
            curvature,
            budget,
            MAX_CARRIER_PROOF_DEPTH,
            reserve,
        )
    }

    fn linear_alternative(
        &self,
        curve: &Curve2D,
        nurbs: &NurbsCurve2D,
        (start, end): (Point2, Point2),
        reserve: &impl Fn(usize, usize) -> Result<(), IoError>,
        bindable: &impl Fn((Point2, Point2)) -> bool,
    ) -> Result<Option<Range>, IoError> {
        let point_count = nurbs.control_points().len();
        ensure_limit(
            "control points per derived ring pcurve branch search",
            point_count,
            MAX_UNTRIMMED_NURBS_RECOVERY_CONTROL_POINTS,
        )?;
        reserve(point_count, 0)?;
        let tolerance = self.budget.min(MAX_RING_TRACE_TOLERANCE_MM);
        let angle_tolerance = (tolerance / self.angular_gain).min(PI / 4.0);
        for lift in vertex_lifts_in_bounds(nurbs, start, (true, false), angle_tolerance)? {
            reserve(point_count, 0)?;
            let starts = linear_endpoint_hits(nurbs, lift.x(), angle_tolerance, self)?;
            let end_u = lift.x() + (end.x() - start.x());
            let ends = linear_endpoint_hits(nurbs, end_u, angle_tolerance, self)?;
            for &from in &starts {
                for &to in &ends {
                    let range = (from, to);
                    if (from - to).abs() > 0.0
                        && bindable((curve.evaluate(from), curve.evaluate(to)))
                        && self.certifies(curve, range, reserve)?
                    {
                        return Ok(Some(range));
                    }
                }
            }
        }
        Ok(None)
    }
}

fn placement_roundoff(origin: Point3, reach: f64, additions: f64) -> Vec3 {
    let [x, y, z] = origin.0.map(|coordinate| {
        let extent = (coordinate.abs() + reach) * (1.0 + 16.0 * f64::EPSILON);
        (extent.next_up() - extent) * (0.5 * additions)
    });
    Vec3::new(x, y, z)
}

fn carrier_span_fits(
    gap_at: &impl Fn(f64) -> f64,
    (low, high): Range,
    (left, right): Range,
    curvature: f64,
    budget: f64,
    depth: u8,
    reserve: &impl Fn(usize, usize) -> Result<(), IoError>,
) -> Result<bool, IoError> {
    if !(left <= budget && right <= budget) {
        return Ok(false);
    }
    // The norm of the interpolating chord is bounded by its endpoint
    // norms. The vector interpolation remainder is at most M h² / 8.
    let remainder = curvature * (high - low).powi(2) * 0.125;
    if remainder <= budget - left.max(right) {
        return Ok(true);
    }
    if depth == 0 {
        return Ok(false);
    }
    reserve(1, 0)?;
    let mid = f64::midpoint(low, high);
    let gap = gap_at(mid);
    Ok(carrier_span_fits(
        gap_at,
        (low, mid),
        (left, gap),
        curvature,
        budget,
        depth - 1,
        reserve,
    )? && carrier_span_fits(
        gap_at,
        (mid, high),
        (gap, right),
        curvature,
        budget,
        depth - 1,
        reserve,
    )?)
}

/// The operator norm of the cosine/sine coefficient pair, from the larger
/// eigenvalue of its two-by-two Gram matrix.
fn harmonic_gain(cos: Vec3, sin: Vec3) -> f64 {
    let a = 0.5 * cos.length_squared();
    let b = 0.5 * sin.length_squared();
    (a + b + (a - b).hypot(cos.dot(sin))).sqrt()
}

fn lift_angle(angle: f64, reference: f64) -> f64 {
    ((reference - angle) / TAU).round().mul_add(TAU, angle)
}

fn conic_extrema(
    curve: &Curve2D,
    low: f64,
    high: f64,
    bounds: &mut ChartBounds,
) -> Option<Vec<f64>> {
    if high - low > TAU || low.abs().max(high.abs()) > 2.0 * TAU {
        return None;
    }
    let phases = match curve {
        Curve2D::Circle(circle) => {
            bounds.include_scale(circle.center());
            bounds.include_scale(Point2::new(circle.radius(), circle.radius()));
            [0.0, PI / 2.0]
        }
        Curve2D::Ellipse(ellipse) => {
            let radius = ellipse.semi_major().max(ellipse.semi_minor());
            bounds.include_scale(ellipse.center());
            bounds.include_scale(Point2::new(radius, radius));
            let (sin, cos) = ellipse.rotation().sin_cos();
            [
                (-sin * ellipse.semi_minor()).atan2(cos * ellipse.semi_major()),
                (cos * ellipse.semi_minor()).atan2(sin * ellipse.semi_major()),
            ]
        }
        Curve2D::Line(_) | Curve2D::Nurbs(_) => return None,
    };
    let mut events = vec![low, high];
    for phase in phases {
        let first = ((low - phase) / PI).floor().mul_add(PI, phase);
        events.extend(
            [first, first + PI, first + TAU, first + 3.0 * PI]
                .into_iter()
                .filter(|&t| low < t && t < high),
        );
    }
    events.sort_unstable_by(f64::total_cmp);
    Some(events)
}

/// The controls that influence the open trim interior. Reject a knot
/// discontinuity anywhere in the trim, including its end as read from the
/// following span. A support hull is valid only with positive weights and
/// finite basis arithmetic.
#[allow(clippy::float_cmp)]
fn active_controls(nurbs: &NurbsCurve2D, low: f64, high: f64) -> Option<RangeInclusive<usize>> {
    let (domain_low, domain_high) = nurbs.domain();
    if !(domain_low <= low && low < high && high <= domain_high) {
        return None;
    }
    let knots = nurbs.knots();
    let count = nurbs.control_points().len();
    let degree = nurbs.degree();
    let first = find_span(count, degree, low, knots);
    let last = knots.partition_point(|&knot| knot < high).checked_sub(1)?;
    let active = (first - degree)..=last;
    let discontinuous = knots.windows(degree + 1).any(|run| {
        let knot = run[0];
        domain_low < knot && knot < domain_high && low < knot && knot <= high && run[degree] == knot
    });
    let support = &knots[first - degree..=last + degree + 1];
    let unsafe_knots = !(knots[last + degree + 1] - knots[first - degree]).is_finite()
        || support.windows(2).any(|pair| {
            let delta = pair[1] - pair[0];
            delta > 0.0 && delta < f64::MIN_POSITIVE
        });
    let unsafe_controls = active.clone().any(|index| {
        let weight = nurbs.weights()[index];
        weight <= f64::EPSILON
            || !weight.is_finite()
            || weight > f64::MAX / 2.0
            || nurbs.control_points()[index]
                .0
                .into_iter()
                .any(|coordinate| {
                    !coordinate.is_finite() || (coordinate * weight).abs() > f64::MAX / 2.0
                })
    });
    (!discontinuous && !unsafe_knots && !unsafe_controls).then_some(active)
}

/// A non-monotone control polygon can still describe a monotone trace.
/// Clip the two trim ends and bisect each selected span once. This only
/// sharpens the proof: the imported basis and native parameters stay the
/// same. The small net limit bounds the copying in repeated knot insertion.
fn refine_bounds(
    nurbs: &NurbsCurve2D,
    low: f64,
    high: f64,
    original: ChartBounds,
    reserve: &impl Fn(usize, usize) -> Result<(), IoError>,
) -> Result<Option<(ChartBounds, usize)>, IoError> {
    let degree = nurbs.degree();
    let points = nurbs.control_points();
    let knots = nurbs.knots();
    if degree > 8 || points.len() > 64 || !knots_exact(knots, [low, high]) {
        return Ok(None);
    }
    let (domain_low, domain_high) = nurbs.domain();
    let mut cuts = Vec::new();
    if low > domain_low {
        cuts.push(low);
    }
    for pair in knots.windows(2) {
        let left = low.max(pair[0]);
        let right = high.min(pair[1]);
        let mid = f64::midpoint(left, right);
        if mid - left > RECTANGLE_KNOT_EPS && right - mid > RECTANGLE_KNOT_EPS {
            cuts.push(mid);
        }
    }
    if high < domain_high {
        cuts.push(high);
    }
    let operations = cuts.len() * degree;
    reserve(
        (points.len() + operations) * (operations + 1),
        (knots.len() + operations) * (operations + 1),
    )?;
    let Ok(mut refined) = NurbsCurve::new(
        degree,
        knots.to_vec(),
        points
            .iter()
            .map(|p| Point3::new(p.x(), p.y(), 0.0))
            .collect(),
        nurbs.weights().to_vec(),
    ) else {
        return Ok(None);
    };
    for cut in cuts {
        let Ok(inserted) = curve_knot_insert(&refined, cut, degree) else {
            return Ok(None);
        };
        refined = inserted;
    }
    let first = find_span(refined.control_points().len(), degree, low, refined.knots()) - degree;
    let last = refined.knots().partition_point(|&knot| knot < high) - 1;
    let mut bounds = ChartBounds::new(original.direction, original.height);
    bounds.scale_u = original.scale_u;
    bounds.scale_v = original.scale_v;
    for index in first..=last {
        let weight = refined.weights()[index];
        if !weight.is_finite() || weight <= f64::EPSILON {
            return Ok(None);
        }
        let pole = refined.control_points()[index];
        bounds.include(Point2::new(pole.x(), pole.y()));
    }
    Ok(Some((bounds, operations)))
}

struct ChartBounds {
    direction: f64,
    height: f64,
    farthest_u: f64,
    backtrack: f64,
    height_gap: f64,
    scale_u: f64,
    scale_v: f64,
}

impl ChartBounds {
    fn new(direction: f64, height: f64) -> Self {
        Self {
            direction,
            height,
            farthest_u: f64::NEG_INFINITY,
            backtrack: 0.0,
            height_gap: 0.0,
            scale_u: 0.0,
            scale_v: 0.0,
        }
    }

    fn include(&mut self, uv: Point2) {
        if !uv.x().is_finite() || !uv.y().is_finite() {
            self.height_gap = f64::INFINITY;
            return;
        }
        let directed_u = uv.x() * self.direction;
        self.backtrack = self.backtrack.max(self.farthest_u - directed_u);
        self.farthest_u = self.farthest_u.max(directed_u);
        self.height_gap = self.height_gap.max((uv.y() - self.height).abs());
        self.include_scale(uv);
    }

    fn include_scale(&mut self, uv: Point2) {
        self.scale_u = self.scale_u.max(uv.x().abs());
        self.scale_v = self.scale_v.max(uv.y().abs());
    }
}

/// Every bounded candidate on a degree-one basis at the specified angular
/// coordinate. Interior abscissae invert the rational linear span in its
/// own knot coordinates. Ends near a knot are kept when within the ring's
/// tolerance. Each complete candidate still needs a whole-trim proof.
fn linear_endpoint_hits(
    nurbs: &NurbsCurve2D,
    angle: f64,
    angular_tolerance: f64,
    ring: &Ring,
) -> Result<Vec<f64>, IoError> {
    let mut hits = Vec::new();
    let mut push = |parameter: f64| -> Result<(), IoError> {
        let [u, v] = nurbs.evaluate(parameter).0;
        if (u - angle).abs() <= angular_tolerance
            && (v - ring.height).abs() * ring.height_gain
                <= ring.budget.min(MAX_RING_TRACE_TOLERANCE_MM)
            && hits.last().is_none_or(|&last| last < parameter)
        {
            ensure_limit(
                "endpoint hits per derived ring pcurve lift",
                hits.len() + 1,
                MAX_ENDPOINT_HITS,
            )?;
            hits.push(parameter);
        }
        Ok(())
    };
    let knots = nurbs.knots();
    for (i, pair) in nurbs.control_points().windows(2).enumerate() {
        let low = knots[i + 1];
        let high = knots[i + 2];
        if low >= high {
            continue;
        }
        push(low)?;
        let fraction = (angle - pair[0].x()) / (pair[1].x() - pair[0].x());
        if fraction > 0.0 && fraction < 1.0 {
            let weights = &nurbs.weights()[i..=i + 1];
            let scale = weights[0].max(weights[1]);
            let right = fraction * (weights[0] / scale);
            let left = (1.0 - fraction) * (weights[1] / scale);
            let parameter = (high - low).mul_add(right / (left + right), low);
            if parameter > low && parameter < high {
                push(parameter)?;
            }
        }
    }
    push(nurbs.domain().1)?;
    Ok(hits)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use remus_math::curves::Circle3D;
    use remus_math::curves2d::Line2D;
    use remus_math::surfaces::CylindricalSurface;
    use remus_math::vec::Vec2;

    use super::*;

    fn cylinder() -> CylindricalSurface {
        CylindricalSurface::with_ref_dir(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    fn certifies_ring(cylinder: &CylindricalSurface, circle: &Circle3D, tolerance: f64) -> bool {
        let curve = Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        Ring::new(cylinder, circle, (0.0, PI), tolerance)
            .is_some_and(|ring| ring.certifies(&curve, (0.0, PI), &|_, _| Ok(())).unwrap())
    }

    #[test]
    fn joint_carrier_bound_accounts_for_tilt_and_combined_offsets() {
        let x_axis = Vec3::new(1.0, 0.0, 0.0);
        let cylinder = cylinder();
        let tolerance = 1e-7;
        for (radius_delta, center_y, tilt, expected) in [
            (5e-8, 3e-8, 1.5e-8_f64, true),
            (7e-8, 3e-8, 1.5e-8, false),
            (0.0, 0.0, 5.02e-8, false),
            (0.0, 1.005e-7, 0.0, false),
        ] {
            let circle = Circle3D::new_with_ref(
                Point3::new(0.0, center_y, 0.0),
                Vec3::new(0.0, -tilt.sin(), tilt.cos()),
                2.0 + radius_delta,
                x_axis,
            )
            .unwrap();
            // At pi/2 the radial offset, lateral shift and tilt attain
            // their joint maximum in these fixtures.
            let deviation = (circle.evaluate(PI / 2.0) - cylinder.evaluate(PI / 2.0, 0.0)).length();
            assert_eq!(deviation <= tolerance, expected, "{deviation:.9e}");
            assert_eq!(
                certifies_ring(&cylinder, &circle, tolerance),
                expected,
                "{deviation:.9e}"
            );
        }
    }

    #[test]
    fn diagonal_tilt_checks_the_joint_peak_between_axis_angles() {
        let cylinder = cylinder();
        let tolerance = 1e-7;
        for (tilt, expected) in [(3.4e-8, true), (4e-8, false)] {
            let circle = Circle3D::new_with_ref(
                cylinder.origin(),
                Vec3::new(tilt, tilt, 1.0),
                cylinder.radius(),
                cylinder.x_axis(),
            )
            .unwrap();
            let gap = |angle| (circle.evaluate(angle) - cylinder.evaluate(angle, 0.0)).length();
            assert!(gap(0.0) < tolerance && gap(PI / 2.0) < tolerance);
            assert_eq!(gap(PI / 4.0) < tolerance, expected);
            assert_eq!(certifies_ring(&cylinder, &circle, tolerance), expected);
        }
    }
}
