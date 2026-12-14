//! A roundness and winding check over each rational quadratic span.

use std::f64::consts::TAU;

use remus_math::nurbs::curve::NurbsCurve;
use remus_math::vec::{Point3, Vec3};

use super::Rim;

/// Read a complete quadratic Bézier chain, including the representation
/// produced by `circle_to_nurbs`. The endpoint fit proposes a circle. The
/// stored homogeneous controls must bound the plane and radial residuals
/// over every span and prove a single directed turn.
#[allow(clippy::float_cmp)] // The trim and knot multiplicities identify native intervals.
pub(super) fn read(
    curve: &NurbsCurve,
    trim: (f64, f64),
    origin: Point3,
    radius: f64,
) -> Option<Rim> {
    let points = curve.control_points();
    let weights = curve.weights();
    let knots = curve.knots();
    let count = points.len();
    if curve.degree() != 2
        || !(7..=65).contains(&count)
        || count.is_multiple_of(2)
        || weights.len() != count
        || knots.len() != count + 3
        || points
            .iter()
            .any(|point| point.0.iter().any(|value| !value.is_finite()))
    {
        return None;
    }
    let (start, end) = curve.domain();
    if (trim.0.min(trim.1), trim.0.max(trim.1)) != (start, end)
        || knots[..3] != [start; 3]
        || knots[count..] != [end; 3]
    {
        return None;
    }
    let mut previous = start;
    for knot in knots[3..count].chunks_exact(2) {
        if knot[0] != knot[1] || !(previous < knot[0] && knot[0] < end) {
            return None;
        }
        previous = knot[0];
    }

    let coordinate_scale = points
        .iter()
        .flat_map(|point| point.0)
        .chain(origin.0)
        .fold(radius, |scale, value| scale.max(value.abs()));
    let roundoff = (256.0 * f64::EPSILON * (coordinate_scale / radius)).min(1e-10);
    let points: Vec<_> = points
        .iter()
        .map(|&point| (point - origin) * radius.recip())
        .collect();
    let mut rim = fit(&points)?;
    let angular_roundoff = 8.0 * roundoff / rim.radius;
    if !angular_roundoff.is_finite()
        || angular_roundoff > 1e-6
        || (points[0] - points[count - 1]).length() > roundoff
    {
        return None;
    }
    let mut turn = 0.0_f64;
    let mut departure: f64 = 0.0;
    for i in (0..count - 2).step_by(2) {
        let offsets = [points[i], points[i + 1], points[i + 2]].map(|point| point - rim.centre);
        let weights = [weights[i], weights[i + 1], weights[i + 2]];
        let (span_turn, error) = check_span(offsets, weights, rim.axis, rim.radius)?;
        if error > roundoff
            || (turn != 0.0 && span_turn.is_sign_positive() != turn.is_sign_positive())
        {
            return None;
        }
        turn += span_turn;
        departure = departure.max(error);
    }
    if (turn.abs() - TAU).abs() > angular_roundoff + 256.0 * f64::EPSILON {
        return None;
    }
    if (turn > 0.0) != (trim.1 > trim.0) {
        rim.axis = -rim.axis;
    }
    rim.departure = departure;
    rim.angular_roundoff = angular_roundoff;
    Some(rim)
}

/// A circumcircle from three separated Bézier endpoints in sphere-relative
/// coordinates. The farthest endpoint supplies the chord, and the point
/// farthest from that chord supplies the plane.
fn fit(points: &[Vec3]) -> Option<Rim> {
    let first = points[0];
    let endpoints = points.iter().step_by(2).map(|&point| point - first);
    let chord = endpoints
        .clone()
        .max_by(|a, b| a.length_squared().total_cmp(&b.length_squared()))?;
    let u = chord.normalize().ok()?;
    let third = endpoints.max_by(|a, b| {
        u.cross(*a)
            .length_squared()
            .total_cmp(&u.cross(*b).length_squared())
    })?;
    let axis = u.cross(third).normalize().ok()?;
    let v = axis.cross(u);
    let half_chord = 0.5 * chord.length();
    let height = third.dot(v);
    if height < 0.125 * half_chord {
        return None;
    }
    let offset =
        u * half_chord + v * ((0.5 * third.length_squared() - half_chord * third.dot(u)) / height);
    let radius = offset.length();
    Some(Rim {
        centre: first + offset,
        native_centre: None,
        radius,
        axis,
        u_axis: (-offset).normalize().ok()?,
        departure: 0.0,
        angular_roundoff: 0.0,
    })
}

/// Bound the plane distance using the positive control hull. For radius,
/// `|Q|² − r²W²` is degree four, where `Q/W` is the sphere-relative curve
/// about the fitted circle centre. The five Bernstein coefficients bound
/// its absolute value, and W stays above the least normalized weight.
fn check_span(p: [Vec3; 3], weights: [f64; 3], axis: Vec3, radius: f64) -> Option<(f64, f64)> {
    if weights.iter().any(|w| !w.is_finite() || *w <= 0.0) {
        return None;
    }
    let w_max = weights.into_iter().fold(0.0, f64::max);
    let w = weights.map(|w| w / w_max);
    let w_min = w.into_iter().fold(1.0, f64::min);
    if w_min < 0.25 {
        return None;
    }
    let length_squared = p
        .iter()
        .map(|p| p.length_squared())
        .fold(radius * radius, f64::max);
    let arithmetic_pad = 32.0 * f64::EPSILON * length_squared;
    let residual = |i: usize, j: usize| w[i] * w[j] * (p[i].dot(p[j]) - radius * radius);
    let square_error = [
        residual(0, 0),
        residual(0, 1),
        (residual(0, 2) + 2.0 * residual(1, 1)) / 3.0,
        residual(1, 2),
        residual(2, 2),
    ]
    .into_iter()
    .map(f64::abs)
    .fold(0.0, f64::max)
        + arithmetic_pad;
    let axis_error = p
        .iter()
        .map(|&point| point.dot(axis).abs())
        .fold(0.0, f64::max)
        + 32.0 * f64::EPSILON * length_squared.sqrt();
    let error = axis_error + square_error / (w_min * w_min * radius);
    if !error.is_finite() {
        return None;
    }

    // The middle control and both endpoints lie in a common open
    // half-plane, so the span can only run through the minor angle. The
    // three cross products are the signs of the Bernstein coefficients
    // of Q × Q′. Positive weights leave their signs unchanged.
    let projected = p.map(|point| point - axis * point.dot(axis));
    let half_plane = (projected[0] + projected[2]).normalize().ok()?;
    if projected
        .iter()
        .any(|&point| half_plane.dot(point) <= axis_error)
    {
        return None;
    }
    let crosses =
        [p[0].cross(p[1]), p[0].cross(p[2]), p[1].cross(p[2])].map(|cross| cross.dot(axis));
    if crosses.iter().any(|&cross| {
        cross.abs() <= arithmetic_pad || cross.is_sign_positive() != crosses[1].is_sign_positive()
    }) {
        return None;
    }
    let dot = p[0].dot(p[2]) - p[0].dot(axis) * p[2].dot(axis);
    Some((crosses[1].atan2(dot), error))
}
