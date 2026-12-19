//! How far a trimmed edge curve strays from a line, a plane or another
//! carrier, for the elementary conversions.
//!
//! Where it can, a reading is a bound: a positive-weight NURBS curve lies
//! in the convex hull of the poles of the knot spans its trim meets, and a
//! line's, circle's or ellipse's distance from a plane has a closed form (a
//! sinusoid for the conics) whose largest value over the trim lies at an
//! end or at a critical point. Elsewhere the curve is sampled at every knot inside its
//! trim and between them, and each sampled local peak is refined by a
//! golden-section search between its neighbours, so a narrow bump between
//! samples is not missed as long as some sample sees its slope.

use remus_math::fma::fma;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::EdgeCurve;

/// Samples between consecutive knots (or uniform breaks) of a trim.
const SPAN_SAMPLES: usize = 8;
/// Uniform breaks a trim is cut into besides its knots.
const UNIFORM_BREAKS: usize = 32;
/// Golden-section steps refining one sampled peak.
const REFINE_STEPS: usize = 48;

/// The poles of the knot spans `[t0, t1]` meets, when every weight there is
/// positive and finite (so the trimmed curve lies in their convex hull);
/// `None` otherwise.
pub(super) fn trim_poles(curve: &NurbsCurve, (t0, t1): (f64, f64)) -> Option<Vec<Point3>> {
    let (first, final_span) = trim_spans(curve, (t0, t1))?;
    let range = first - curve.degree()..=final_span;
    if curve.weights()[range.clone()]
        .iter()
        .any(|weight| !weight.is_finite() || *weight <= 0.0)
    {
        return None;
    }
    Some(curve.control_points()[range].to_vec())
}

/// The first and last knot spans (by the index of their lower knot) that
/// can hold a point of `[t0, t1]`, either side of a knot an end lands on
/// (the evaluator takes the right-hand span there, a discontinuity at a
/// repeated knot included): the first span ending at or after the lower
/// end, through the last one starting at or before the upper end. Their
/// poles run from `first - degree` to `last`. `None` for a knot vector
/// whose length does not match the poles.
fn trim_spans(curve: &NurbsCurve, (t0, t1): (f64, f64)) -> Option<(usize, usize)> {
    let knots = curve.knots();
    let degree = curve.degree();
    let last = curve.control_points().len().checked_sub(1)?;
    if knots.len() != last + degree + 2 || degree > last {
        return None;
    }
    let (low, high) = if t0 <= t1 { (t0, t1) } else { (t1, t0) };
    let mut first = last;
    for span in (degree..=last).rev() {
        if knots[span + 1] >= low {
            first = span;
        }
    }
    let mut final_span = degree;
    for span in degree..=last {
        if knots[span] <= high {
            final_span = span;
        }
    }
    Some((first, final_span.max(first)))
}

/// The poles of the trimmed curve itself, with a bound on how far rounding
/// moved any of them: each trim end inserted as a knot to multiplicity
/// `degree` (Boehm's insertion in homogeneous coordinates, knots compared
/// exactly, so a cut however near a knot is made where it lies), keeping
/// the poles between the two cuts. Each is a convex combination of the
/// source's, and unlike [`trim_poles`] none stands for curve past the trim,
/// so their extent along a line is the trimmed curve's own. The work runs
/// in a frame at the first pole, so placement adds only the rounding of
/// the move there and back, and the bound follows every blend (each weight
/// read from the exact trim and knots to a relative `3u`). `None` for a
/// trim outside the domain or of no length, a knot vector the insertion
/// cannot read, or a weight of the piece that is not positive past its
/// rounding.
pub(super) fn trimmed_piece_poles(
    curve: &NurbsCurve,
    (t0, t1): (f64, f64),
) -> Option<(Vec<Point3>, f64)> {
    let (low, high) = if t0 <= t1 { (t0, t1) } else { (t1, t0) };
    let (domain_low, domain_high) = curve.domain();
    if !low.is_finite()
        || !high.is_finite()
        || low >= high
        || low < domain_low
        || high > domain_high
    {
        return None;
    }
    let degree = curve.degree();
    let knots = curve.knots().to_vec();
    let origin = *curve.control_points().first()?;
    // Homogeneous coordinates about `origin`, then bounds on the rounding
    // of the first three and of the weight (exact as stored). The move and
    // the product by the weight are each read with their exact error.
    let homogeneous: Vec<Pole> = curve
        .control_points()
        .iter()
        .zip(curve.weights())
        .map(|(pole, &weight)| {
            let mut value = [0.0, 0.0, 0.0, weight, 0.0, 0.0];
            let coordinates = [
                (pole.x(), origin.x()),
                (pole.y(), origin.y()),
                (pole.z(), origin.z()),
            ];
            for (c, (at, from)) in coordinates.into_iter().enumerate() {
                let (moved, moved_error) = difference(at, from);
                let product = moved * weight;
                let product_error = fma(moved, weight, -product);
                value[c] = product;
                // `UNDERFLOW` for a product or residual rounded below the
                // normal range, where no relative bound holds.
                value[4] = value[4]
                    .max((moved_error * weight).abs() + product_error.abs() + 2.0 * UNDERFLOW);
            }
            value
        })
        .collect();
    if knots.len() != homogeneous.len() + degree + 1 {
        return None;
    }
    // Cut off what lies below `low`; then, on the curve run backwards
    // (knots negated, exactly), what lies above `high`. Each cut so falls at
    // the start of a span, where the insertion finds it even at a domain
    // end the knot vector does not clamp.
    let (knots, homogeneous) = cut_below(knots, homogeneous, degree, low)?;
    let (knots, homogeneous) = reversed(knots, homogeneous);
    let (knots, homogeneous) = cut_below(knots, homogeneous, degree, -high)?;
    let (_, homogeneous) = reversed(knots, homogeneous);
    let mut rounding = 0.0_f64;
    let mut poles = Vec::with_capacity(homogeneous.len());
    for [x, y, z, weight, error, weight_error] in homogeneous {
        if !(weight.is_finite()
            && error.is_finite()
            && weight_error.is_finite()
            && weight > weight_error)
        {
            return None;
        }
        let local = Point3::new(x / weight, y / weight, z / weight);
        let pole = origin + (local - Point3::new(0.0, 0.0, 0.0));
        let local_size = local.x().abs().max(local.y().abs()).max(local.z().abs());
        let size = pole.x().abs().max(pole.y().abs()).max(pole.z().abs());
        // `X / W` with `X` and `W` off by their bounds, its own rounding,
        // then the move back.
        let off = (error + local_size * weight_error) / (weight - weight_error)
            + 0.5 * f64::EPSILON * (local_size + size)
            + 2.0 * UNDERFLOW;
        rounding = rounding.max(off);
        poles.push(pole);
    }
    rounding.is_finite().then_some((poles, rounding))
}

/// A homogeneous pole `[x w, y w, z w, w]`, then bounds on the rounding of
/// its first three coordinates and of its weight.
type Pole = [f64; 6];

/// The spacing of the subnormal numbers: the absolute error of a result
/// rounded below the normal range, where a relative bound does not hold.
const UNDERFLOW: f64 = f64::MIN_POSITIVE * f64::EPSILON;

/// `a - b` and its exact rounding error (Knuth's TwoSum).
fn difference(a: f64, b: f64) -> (f64, f64) {
    let sum = a - b;
    let virtual_a = sum + b;
    let virtual_b = virtual_a - sum;
    let error = (a - virtual_a) + (virtual_b - b);
    (sum, error)
}

/// The largest magnitude among `value`.
fn largest(value: &[f64]) -> f64 {
    value.iter().fold(0.0_f64, |most, c| most.max(c.abs()))
}

/// The knots and homogeneous poles of the curve from `u` on: `u` inserted
/// to multiplicity `degree`, then everything before the pole `degree`
/// before its last copy dropped (the knot vector stays one pole count
/// plus `degree + 1` long, its domain now starting at `u`).
fn cut_below(
    knots: Vec<f64>,
    poles: Vec<Pole>,
    degree: usize,
    u: f64,
) -> Option<(Vec<f64>, Vec<Pole>)> {
    let (knots, poles) = insert_to_degree(knots, poles, degree, u)?;
    #[allow(clippy::float_cmp)]
    let first = knots
        .iter()
        .rposition(|&knot| knot == u)?
        .checked_sub(degree)?;
    let kept_knots = knots.get(first..)?.to_vec();
    let kept_poles = poles.get(first..)?.to_vec();
    (!kept_poles.is_empty() && kept_knots.len() == kept_poles.len() + degree + 1)
        .then_some((kept_knots, kept_poles))
}

/// The same curve run backwards: knots negated in reverse order (exact),
/// poles reversed.
fn reversed(knots: Vec<f64>, mut poles: Vec<Pole>) -> (Vec<f64>, Vec<Pole>) {
    poles.reverse();
    (knots.iter().rev().map(|&knot| -knot).collect(), poles)
}

/// Knots and homogeneous poles with `u` inserted until it has multiplicity
/// `degree` (unchanged if it already has), by Boehm's algorithm; knots are
/// compared exactly. `None` when `u` has no span among the poles or a
/// span it divides has no length.
fn insert_to_degree(
    knots: Vec<f64>,
    poles: Vec<Pole>,
    degree: usize,
    u: f64,
) -> Option<(Vec<f64>, Vec<Pole>)> {
    #[allow(clippy::float_cmp)]
    let multiplicity = knots.iter().filter(|&&knot| knot == u).count();
    if multiplicity >= degree {
        return Some((knots, poles));
    }
    let inserts = degree - multiplicity;
    let n = poles.len().checked_sub(1)?;
    if multiplicity > n {
        return None;
    }
    // The span holding `u`: the last knot at or below it.
    let span = knots.iter().rposition(|&knot| knot <= u)?;
    if span < degree || span > n {
        return None;
    }
    let mut out = vec![[0.0; 6]; poles.len() + inserts];
    out[..=span - degree].copy_from_slice(&poles[..=span - degree]);
    out[span - multiplicity + inserts..].copy_from_slice(&poles[span - multiplicity..]);
    let mut work: Vec<Pole> = poles[span - degree..=span - multiplicity].to_vec();
    for j in 1..=inserts {
        let left = span - degree + j;
        for i in 0..=degree - j - multiplicity {
            let below = *knots.get(left + i)?;
            let above = *knots.get(i + span + 1)?;
            let width = above - below;
            if width.is_nan() || width <= 0.0 {
                return None;
            }
            // Both weights read from the knots, each accurate to its own
            // size: `1 - alpha` would lose a small one to rounding (a cut
            // 1e-17 from a knot at 1, read from the knot at 0).
            let alpha = (u - below) / width;
            let beta = (above - u) / width;
            let (right, left) = (work[i + 1], work[i]);
            for c in 0..4 {
                work[i][c] = alpha * right[c] + beta * left[c];
            }
            // Each blend weight within `3u` of its own size, then a product
            // and a sum: `4ε` of the blended magnitudes covers both. Below
            // the normal range each weight is off by up to `UNDERFLOW`
            // instead (a weight of half the least subnormal reads as zero),
            // and each product and the sum by `UNDERFLOW` more.
            let (right_size, left_size) = (largest(&right[..3]), largest(&left[..3]));
            work[i][4] = alpha * right[4]
                + beta * left[4]
                + 4.0 * f64::EPSILON * (alpha * right_size + beta * left_size)
                + UNDERFLOW * (right_size + left_size + 3.0);
            let (right_weight, left_weight) = (right[3].abs(), left[3].abs());
            work[i][5] = alpha * right[5]
                + beta * left[5]
                + 4.0 * f64::EPSILON * (alpha * right_weight + beta * left_weight)
                + UNDERFLOW * (right_weight + left_weight + 3.0);
        }
        out[left] = work[0];
        out[span + inserts - j - multiplicity] = work[degree - j - multiplicity];
    }
    let left = span - degree + inserts;
    if left + 1 < span - multiplicity {
        out[left + 1..span - multiplicity].copy_from_slice(&work[1..span - multiplicity - left]);
    }
    let mut new_knots = Vec::with_capacity(knots.len() + inserts);
    new_knots.extend_from_slice(&knots[..=span]);
    new_knots.extend(std::iter::repeat_n(u, inserts));
    new_knots.extend_from_slice(&knots[span + 1..]);
    Some((new_knots, out))
}

/// Parameters reading `[t0, t1]`: its ends, every distinct knot strictly
/// inside it, `UNIFORM_BREAKS` even breaks, and `SPAN_SAMPLES` points
/// between each pair of consecutive breaks. Ascending from `t0` to `t1`
/// (descending if `t1 < t0`).
pub(super) fn trim_parameters(curve: &EdgeCurve, (t0, t1): (f64, f64)) -> Vec<f64> {
    let (low, high) = if t0 <= t1 { (t0, t1) } else { (t1, t0) };
    let mut breaks: Vec<f64> = Vec::with_capacity(UNIFORM_BREAKS + 1);
    for index in 0..=UNIFORM_BREAKS {
        #[allow(clippy::cast_precision_loss)]
        let fraction = index as f64 / UNIFORM_BREAKS as f64;
        breaks.push(low + (high - low) * fraction);
    }
    if let EdgeCurve::NurbsCurve(nurbs) = curve {
        breaks.extend(
            nurbs
                .knots()
                .iter()
                .copied()
                .filter(|knot| *knot > low && *knot < high),
        );
    }
    remus_math::compact_sort::CompactSort::compact_sort_unstable_by(
        &mut breaks[..],
        f64::total_cmp,
    );
    breaks.dedup();
    let mut values: Vec<f64> = Vec::with_capacity(breaks.len() * SPAN_SAMPLES + 1);
    for pair in breaks.windows(2) {
        for step in 0..SPAN_SAMPLES {
            #[allow(clippy::cast_precision_loss)]
            let fraction = step as f64 / SPAN_SAMPLES as f64;
            values.push(pair[0] + (pair[1] - pair[0]) * fraction);
        }
    }
    values.push(high);
    if t1 < t0 {
        values.reverse();
    }
    values
}

/// The largest value of `f` over `parameters` (ascending or descending),
/// each local peak refined by a golden-section search between its sampled
/// neighbours. Infinite when any reading is not finite.
pub(super) fn refined_peak(parameters: &[f64], f: impl Fn(f64) -> f64) -> f64 {
    let values: Vec<f64> = parameters.iter().map(|&t| f(t)).collect();
    if values.iter().any(|value| !value.is_finite()) {
        return f64::INFINITY;
    }
    let mut peak = values.iter().copied().fold(0.0, f64::max);
    let last = values.len().saturating_sub(1);
    for index in 0..values.len() {
        let left = index.saturating_sub(1);
        let right = (index + 1).min(last);
        if values[index] < values[left] || values[index] < values[right] || left == right {
            continue;
        }
        let (mut a, mut b) = (parameters[left], parameters[right]);
        let ratio = 0.5 * (5.0_f64.sqrt() - 1.0);
        let mut c = b - (b - a) * ratio;
        let mut d = a + (b - a) * ratio;
        let (mut fc, mut fd) = (f(c), f(d));
        for _ in 0..REFINE_STEPS {
            if !fc.is_finite() || !fd.is_finite() {
                return f64::INFINITY;
            }
            if fc >= fd {
                b = d;
                d = c;
                fd = fc;
                c = b - (b - a) * ratio;
                fc = f(c);
            } else {
                a = c;
                c = d;
                fc = fd;
                d = a + (b - a) * ratio;
                fd = f(d);
            }
        }
        peak = peak.max(fc).max(fd);
    }
    peak
}

/// An upper bound on the distance of a trimmed edge from the plane
/// `normal · p = d`, or `None` when it has no closed form here (a NURBS
/// curve with a weight that is not positive, a parabola or a hyperbola).
pub(super) fn plane_offset_bound(
    curve: &EdgeCurve,
    domain: (f64, f64),
    start: Point3,
    end: Point3,
    normal: Vec3,
    d: f64,
) -> Option<f64> {
    let length = normal.length();
    if !length.is_finite() || length == 0.0 {
        return None;
    }
    let signed =
        |point: Point3| (normal.dot(Vec3::new(point.x(), point.y(), point.z())) - d) / length;
    let at = |t: f64| signed(curve.evaluate_with_endpoints(t, start, end));
    let (t0, t1) = domain;
    let (low, high) = if t0 <= t1 { (t0, t1) } else { (t1, t0) };
    // Rounding of the readings a closed form is rebuilt from, scaled by
    // the magnitudes involved.
    let rounding = |scale: f64| 64.0 * f64::EPSILON * (scale + d.abs() / length);
    let bound = match curve {
        EdgeCurve::Line => {
            let (a, b) = (signed(start), signed(end));
            a.abs().max(b.abs()) + rounding(a.abs().max(b.abs()))
        }
        EdgeCurve::NurbsCurve(nurbs) => {
            let poles = trim_poles(nurbs, domain)?;
            let largest = poles
                .iter()
                .map(|pole| signed(*pole).abs())
                .fold(0.0, f64::max);
            largest + rounding(largest)
        }
        EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) => {
            // f(t) = c + A cos t + B sin t.
            let (f0, f1, f2) = (
                at(0.0),
                at(std::f64::consts::FRAC_PI_2),
                at(std::f64::consts::PI),
            );
            let c = 0.5 * (f0 + f2);
            let a = 0.5 * (f0 - f2);
            let b = f1 - c;
            let value = |t: f64| (c + a * t.cos() + b * t.sin()).abs();
            let mut largest = value(low).max(value(high));
            // Critical points `phase + k π` inside the trim (a trim spans at
            // most a turn and a little, so a handful).
            let phase = b.atan2(a);
            let pi = std::f64::consts::PI;
            let first = ((low - phase) / pi).ceil();
            for step in 0..8_u8 {
                let critical = phase + (first + f64::from(step)) * pi;
                if critical > high {
                    break;
                }
                largest = largest.max(value(critical));
            }
            largest + rounding(c.abs() + a.abs() + b.abs())
        }
        // A parabola's or hyperbola's distance from a plane has at most
        // one critical point, which the refined samples find; rebuilt from
        // three readings its curvature can round away far from the origin.
        EdgeCurve::Parabola(_) | EdgeCurve::Hyperbola(_) => return None,
    };
    bound.is_finite().then_some(bound)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use super::*;
    use remus_math::curves::{Circle3D, Ellipse3D};

    #[test]
    fn the_trimmed_piece_poles_match_a_split_and_cut_where_the_trim_lies() {
        use remus_math::nurbs::knot_ops::curve_split;
        // A rational cubic with an interior double knot, cut inside spans,
        // on a knot and at the domain's ends: the piece's poles are the
        // poles `curve_split` cuts out.
        let curve = NurbsCurve::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 0.3, 0.6, 0.6, 1.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 2.0, 0.5),
                Point3::new(2.0, -1.0, 1.0),
                Point3::new(3.0, 1.0, 0.0),
                Point3::new(4.0, 3.0, -1.0),
                Point3::new(5.0, 0.0, 2.0),
                Point3::new(6.0, 1.0, 0.0),
            ],
            vec![1.0, 0.8, 1.3, 0.7, 1.1, 0.9, 1.0],
        )
        .unwrap();
        for (low, high) in [(0.1, 0.8), (0.3, 0.6), (0.0, 0.45), (0.2, 1.0), (0.0, 1.0)] {
            let mut expected = curve.clone();
            if low > 0.0 {
                expected = curve_split(&expected, low).unwrap().1;
            }
            if high < 1.0 {
                expected = curve_split(&expected, high).unwrap().0;
            }
            let (poles, _) = trimmed_piece_poles(&curve, (low, high)).unwrap();
            assert_eq!(poles.len(), expected.control_points().len(), "{low} {high}");
            for (got, want) in poles.iter().zip(expected.control_points()) {
                assert!(
                    (*got - *want).length() < 1e-12,
                    "{low} {high}: {got:?} {want:?}"
                );
            }
            assert!((poles[0] - curve.evaluate(low)).length() < 1e-12);
            assert!((poles[poles.len() - 1] - curve.evaluate(high)).length() < 1e-12);
        }
        // The third re-check's witness: knots unclamped at the right, domain
        // [0, 1], running from x = 0 to x = 1.5.
        let unclamped = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
            ],
            vec![1.0; 3],
        )
        .unwrap();
        for trim in [(0.0, 1.0), (0.2, 1.0), (0.2, 0.7)] {
            let (poles, _) = trimmed_piece_poles(&unclamped, trim).unwrap();
            assert!(
                (poles[0] - unclamped.evaluate(trim.0)).length() < 1e-12,
                "{trim:?}"
            );
            assert!(
                (poles[poles.len() - 1] - unclamped.evaluate(trim.1)).length() < 1e-12,
                "{trim:?}"
            );
        }
        // The re-check's witness: a cut 5e-16 from the start knot of a
        // segment 1e10 long lies 5e-6 along it, and is made there.
        let fast = NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1e10, 0.0, 0.0)],
            vec![1.0; 2],
        )
        .unwrap();
        let (poles, _) = trimmed_piece_poles(&fast, (5e-16, 0.001)).unwrap();
        assert_eq!(poles.len(), 2);
        assert!((poles[0].x() - 5e-6).abs() < 1e-12, "{:?}", poles[0]);
        assert!((poles[1].x() - 1e7).abs() < 1e-6, "{:?}", poles[1]);
    }

    #[test]
    fn a_cut_near_a_knot_keeps_its_small_weight_and_states_its_rounding() {
        // The fourth re-check's witness: a segment 1e20 long cut at 1e-17,
        // its upper end read on the reversed curve, ends near x = 1000.
        let far = NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1e20, 0.0, 0.0)],
            vec![1.0; 2],
        )
        .unwrap();
        let (poles, rounding) = trimmed_piece_poles(&far, (0.0, 1e-17)).unwrap();
        assert!(poles[0].x().abs() < 1e-30, "{poles:?}");
        assert!((poles[1].x() - 1000.0).abs() < 1e-9, "{poles:?}");
        // Its rounding is the piece's own, not the far pole's.
        assert!(rounding < 1e-11, "{rounding}");
        // Far out, the move into the first pole's frame keeps the rounding
        // at the coordinates' own.
        let unit = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(1e6, 0.0, 0.0),
                Point3::new(1e6 + 0.3, 0.0, 0.0),
                Point3::new(1e6 + 1.0, 0.0, 0.0),
            ],
            vec![1.0; 3],
        )
        .unwrap();
        let (_, rounding) = trimmed_piece_poles(&unit, (0.25, 0.75)).unwrap();
        assert!(rounding < 1e-9, "{rounding}");
    }

    #[test]
    fn a_blend_weight_below_the_normal_range_is_charged_to_the_rounding() {
        // The sixth re-check's witness: a segment to x = 1e308 trimmed to
        // the least subnormal parameter. On the reversed curve one blend
        // weight is half the least subnormal and reads as zero, so both
        // poles land at the origin; the true end lies at about 2.47e-16.
        let far = NurbsCurve::new(
            1,
            vec![0.0, 0.0, 2.0, 2.0],
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1e308, 0.0, 0.0)],
            vec![1.0; 2],
        )
        .unwrap();
        let tiny = f64::from_bits(1);
        let (poles, rounding) = trimmed_piece_poles(&far, (0.0, tiny)).unwrap();
        let end = 5e307 * tiny;
        assert!(end > 2e-16, "{end}");
        assert_eq!(poles.len(), 2, "{poles:?}");
        assert!(poles[0].x().abs() <= rounding, "{poles:?} {rounding}");
        assert!(
            (poles[1].x() - end).abs() <= rounding,
            "{poles:?} {end} {rounding}"
        );
        // The charge stays far below anything a tolerance sees.
        assert!(rounding < 1e-14, "{rounding}");
    }

    #[test]
    fn the_trimmed_piece_poles_span_only_the_trim() {
        let segment = NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
            vec![1.0; 2],
        )
        .unwrap();
        for trim in [(0.25, 0.75), (0.75, 0.25)] {
            let (poles, _) = trimmed_piece_poles(&segment, trim).unwrap();
            assert_eq!(poles.len(), 2);
            assert!((poles[0].x() - 0.25).abs() < 1e-15, "{poles:?}");
            assert!((poles[1].x() - 0.75).abs() < 1e-15, "{poles:?}");
        }
        // At the domain's ends nothing is cut, and a cut however near one is
        // made where it lies.
        assert_eq!(
            trimmed_piece_poles(&segment, (0.0, 1.0)).unwrap().0.len(),
            2
        );
        assert_eq!(
            trimmed_piece_poles(&segment, (1e-17, 1.0 - 1e-17))
                .unwrap()
                .0
                .len(),
            2
        );
        // A trim past the domain or of no length reads nothing.
        assert!(trimmed_piece_poles(&segment, (-0.5, 0.5)).is_none());
        assert!(trimmed_piece_poles(&segment, (0.5, 0.5)).is_none());
    }

    fn tent(height: f64) -> NurbsCurve {
        // Degree one from (0, 0, 0) to (1, 0, 0) with a tent up to `height`
        // over [0.10, 0.12].
        let points = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.10, 0.0, 0.0),
            Point3::new(0.11, height, 0.0),
            Point3::new(0.12, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        ];
        let knots = vec![0.0, 0.0, 0.10, 0.11, 0.12, 1.0, 1.0];
        NurbsCurve::new(1, knots, points, vec![1.0; 5]).unwrap()
    }

    #[test]
    fn a_narrow_tent_is_bounded_by_its_poles_and_found_by_the_knot_samples() {
        let curve = tent(0.1);
        let edge = EdgeCurve::NurbsCurve(curve.clone());
        // Distance from the plane y = 0.
        let bound = plane_offset_bound(
            &edge,
            (0.0, 1.0),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            0.0,
        )
        .unwrap();
        assert!((bound - 0.1).abs() < 1e-12, "{bound}");
        let parameters = trim_parameters(&edge, (0.0, 1.0));
        assert!(parameters.contains(&0.11));
        let peak = refined_peak(&parameters, |t| curve.evaluate(t).y().abs());
        assert!((peak - 0.1).abs() < 1e-12, "{peak}");
    }

    #[test]
    fn the_poles_read_are_those_of_the_spans_the_trim_meets() {
        let curve = tent(0.1);
        assert_eq!(trim_poles(&curve, (0.5, 1.0)).unwrap().len(), 2);
        assert_eq!(trim_poles(&curve, (0.0, 0.105)).unwrap().len(), 3);
        assert_eq!(trim_poles(&curve, (0.0, 1.0)).unwrap().len(), 5);
    }

    #[test]
    fn a_tilted_circle_peaks_between_uniform_samples_and_is_read_in_closed_form() {
        // A unit circle tilted so its height is cos(t − π/32) · 1e-3.
        let tilt = 1e-3;
        let phase = std::f64::consts::PI / 32.0;
        let normal = Vec3::new(-tilt * phase.cos(), -tilt * phase.sin(), 1.0)
            .normalize()
            .unwrap();
        let circle = Circle3D::new(Point3::new(0.0, 0.0, 0.0), normal, 1.0).unwrap();
        let edge = EdgeCurve::Circle(circle.clone());
        let point = circle.evaluate(0.0);
        let bound = plane_offset_bound(
            &edge,
            (0.0, std::f64::consts::TAU),
            point,
            point,
            Vec3::new(0.0, 0.0, 1.0),
            0.0,
        )
        .unwrap();
        let mut truth = 0.0_f64;
        for step in 0..=100_000 {
            let t = std::f64::consts::TAU * f64::from(step) / 100_000.0;
            truth = truth.max(circle.evaluate(t).z().abs());
        }
        assert!(bound >= truth, "{bound} < {truth}");
        assert!(bound - truth < 1e-12, "{bound} vs {truth}");
        // A partial arc: its peak inside it or at an end, read alike.
        for (low, high) in [(1.0, 1.5), (2.0, 4.5), (-0.3, 0.2)] {
            let arc = plane_offset_bound(
                &edge,
                (low, high),
                point,
                point,
                Vec3::new(0.0, 0.0, 1.0),
                0.0,
            )
            .unwrap();
            let mut truth = 0.0_f64;
            for step in 0..=100_000 {
                let t = low + (high - low) * f64::from(step) / 100_000.0;
                truth = truth.max(circle.evaluate(t).z().abs());
            }
            assert!(arc >= truth && arc - truth < 1e-12, "{arc} vs {truth}");
        }
    }

    #[test]
    fn an_ellipse_is_read_in_closed_form() {
        let ellipse = Ellipse3D::with_axes(
            Point3::new(0.0, 0.0, 0.5),
            Vec3::new(0.0, -0.6, 0.8),
            3.0,
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.8, 0.6),
        )
        .unwrap();
        let edge = EdgeCurve::Ellipse(ellipse.clone());
        let point = ellipse.evaluate(0.0);
        let bound = plane_offset_bound(
            &edge,
            (0.0, std::f64::consts::TAU),
            point,
            point,
            Vec3::new(0.0, 0.0, 1.0),
            0.0,
        )
        .unwrap();
        // Height 0.5 + 0.6 sin t: largest 1.1.
        assert!((bound - 1.1).abs() < 1e-12, "{bound}");
    }

    #[test]
    fn a_trim_ending_on_a_repeated_knot_reads_the_span_the_evaluator_takes() {
        // Degree one, discontinuous at a full interior knot: height 0 on
        // [0, 0.5), 1 from 0.5 on, and the evaluator at 0.5 reads 1.
        let curve = NurbsCurve::new(
            1,
            vec![0.0, 0.0, 0.5, 0.5, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.5, 0.0, 0.0),
                Point3::new(0.5, 0.0, 1.0),
                Point3::new(1.0, 0.0, 1.0),
            ],
            vec![1.0; 4],
        )
        .unwrap();
        let end = curve.evaluate(0.5);
        let edge = EdgeCurve::NurbsCurve(curve);
        let bound = plane_offset_bound(
            &edge,
            (0.0, 0.5),
            Point3::new(0.0, 0.0, 0.0),
            end,
            Vec3::new(0.0, 0.0, 1.0),
            0.0,
        )
        .unwrap();
        assert!(bound >= end.z(), "{bound} < {}", end.z());
        // And from the left of the knot at the start.
        let bound = plane_offset_bound(
            &edge,
            (0.5, 1.0),
            end,
            Point3::new(1.0, 0.0, 1.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
        )
        .unwrap();
        assert!(bound >= 1.0, "{bound}");
    }

    #[test]
    fn a_far_parabola_is_sampled_not_rebuilt_from_rounded_readings() {
        use remus_math::curves::Parabola3D;
        // z = 1e16 + t² over [0, 1e8]: three readings about t = 0 all
        // round to 1e16, but the trim's end stands at 2e16.
        let parabola = Parabola3D::with_axes(
            Point3::new(0.0, 0.0, 1e16),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            0.25,
        )
        .unwrap();
        let edge = EdgeCurve::Parabola(parabola.clone());
        let (start, end) = (parabola.evaluate(0.0), parabola.evaluate(1e8));
        assert!(
            plane_offset_bound(&edge, (0.0, 1e8), start, end, Vec3::new(0.0, 0.0, 1.0), 0.0)
                .is_none()
        );
        let peak = refined_peak(&trim_parameters(&edge, (0.0, 1e8)), |t| {
            edge.evaluate_with_endpoints(t, start, end).z().abs()
        });
        assert!((peak - 2e16).abs() <= 1e16 * 1e-12, "{peak}");
    }
}
