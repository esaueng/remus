//! Bounded adaptive cubic spline for a perpendicular cylinder section, with
//! a conservative error certificate over the whole trimmed interval.
//!
//! # Construction
//!
//! The spline is the piecewise cubic Hermite interpolant of the carrier
//! `Q(t)` ([`super::carrier`]) at breakpoints `t₀ < … < tₙ`, written as a
//! non-rational degree-3 B-spline whose parameter *is* the section angle:
//! knots `t₀` and `tₙ` with multiplicity four and every interior breakpoint
//! with multiplicity two (C¹). Its control points are `Q(t₀)`, then for each
//! span `Q(tᵢ) + Δᵢ/3 · Q'(tᵢ)` and `Q(tᵢ₊₁) − Δᵢ/3 · Q'(tᵢ₊₁)`, then
//! `Q(tₙ)`. In exact arithmetic that B-spline equals the Hermite interpolant
//! (at a double knot the junction point is the `Δ`-weighted mean of its two
//! neighbours, which is `Q(tᵢ)` exactly because both carry `Q'(tᵢ)`).
//!
//! Breakpoints start at the trim ends and every multiple of π/2 between
//! them (the pinch points and the extremes) and spans are bisected until
//! each one's bound meets the approximation share of the tolerance. The
//! span count is capped by the request's budget; past it, or when a span
//! can no longer be split in `f64`, construction is refused.
//!
//! # Certificate
//!
//! For every `t` in the trim the emitted spline `S̃` and the exact section
//! `T` of the two support cylinders satisfy
//!
//! ```text
//! |S̃(t) − T(t)| ≤ approximation + rounding + carrier + serialization
//! ```
//!
//! * **approximation** — the Hermite remainder, per coordinate
//!   `e_k(t) = Q_k⁗(ξ)/4! · (t − a)²(t − b)²`, so each span is within
//!   `B₄ Δ⁴ / 384` where `B₄ = |u| + |v| + |w| H₄` bounds the vector of
//!   per-coordinate fourth derivatives. `H₄` bounds `h⁗` for
//!   `h(t) = sqrt(g² + r² cos² t)` by a Cauchy estimate on discs of radius
//!   `ρ` centred on the span: there `Re(g² + r² cos² z) ≥ g² + r² m − r²
//!   sinh² ρ > 0` (`m` the least `cos²` over the widened span), so the
//!   principal root is analytic, and `|h(z) − h(t)| ≤ r² (s + sinh ρ) sinh ρ
//!   / (2 sqrt(min Re))` (`s` the largest `|sin|` over the doubled widened
//!   span). The best of a geometric ladder of radii is used.
//! * **rounding** — the largest bound on a control point's distance from
//!   its exact-arithmetic value (evaluation, the `Δ/3` scaling, and any
//!   seam closure). A B-spline is a convex combination of its control
//!   points, so this bounds the whole curve's displacement.
//! * **carrier** — the rederived frame's distance from the exact section
//!   ([`super::carrier::Carrier::allowance`]).
//! * **serialization** — every number is formatted as the STEP writer
//!   formats reals (`{:.17E}`), parsed back with Rust's correctly rounded
//!   parser, and any control point change is added; a knot that does not
//!   read back bit for bit refuses the spline.
//!
//! Nothing here samples the curve to certify it; the tests sample only to
//! cross-check the certificate.

use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::fmt::Write as _;

use remus_math::nurbs::curve::NurbsCurve;
use remus_math::vec::{Point3, Vec3};

use super::carrier::Carrier;
use super::{CompatibilityRequest, Refusal};

const EPS: f64 = f64::EPSILON;

/// Hard ceiling on spans, whatever the request asks for.
pub const MAX_SPANS: usize = 1 << 14;

/// Disc radii tried for each span's Cauchy estimate: `2⁰ … 2⁻⁶⁰`.
const RHO_STEPS: i32 = 60;

/// Relative headroom for the floating-point evaluation of each bound.
const BOUND_HEADROOM: f64 = 1.0 + 1e-9;

/// The pieces of a full-interval certificate, all in model length units.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Certificate {
    /// The tolerance the spline was certified against.
    pub tolerance: f64,
    /// Largest Hermite remainder bound over the spans.
    pub approximation: f64,
    /// Largest control-point rounding bound.
    pub rounding: f64,
    /// The carrier frame's distance from the exact section.
    pub carrier: f64,
    /// Largest control-point change through STEP text.
    pub serialization: f64,
    /// Sum of the above: the certified deviation.
    pub total: f64,
    /// Number of polynomial spans.
    pub spans: usize,
}

/// A certified approximation of one trimmed section.
#[derive(Debug, Clone)]
pub struct CertifiedSpline {
    /// The B-spline in the parameterization of the section angle.
    pub curve: NurbsCurve,
    /// Distinct breakpoints `t₀ < … < tₙ`.
    pub breaks: Vec<f64>,
    /// Whether the trim is a full period and the spline closes exactly.
    pub closed: bool,
    /// Its certificate.
    pub certificate: Certificate,
}

/// Validate a trim `[start, end]` on the section angle.
pub fn check_trim((start, end): (f64, f64)) -> Result<(), Refusal> {
    let bounded = start.is_finite() && end.is_finite() && start.abs() <= 2.0 * TAU;
    if !bounded || start >= end || end - start > TAU || end.abs() > 2.0 * TAU {
        return Err(Refusal::InvalidTrim);
    }
    Ok(())
}

/// `a < b`, false for NaN.
fn increasing(a: f64, b: f64) -> bool {
    a.partial_cmp(&b) == Some(std::cmp::Ordering::Less)
}

/// Whether `[start, end]` is exactly one full period.
fn is_full_period((start, end): (f64, f64)) -> bool {
    (start + TAU).to_bits() == end.to_bits()
}

/// Build and certify the adaptive spline for `carrier` over `trim`.
pub fn approximate(
    carrier: &Carrier,
    trim: (f64, f64),
    request: &CompatibilityRequest,
) -> Result<CertifiedSpline, Refusal> {
    let tolerance = request.tolerance;
    if !(tolerance.is_finite() && tolerance > 0.0) {
        return Err(Refusal::InvalidTolerance);
    }
    if request.max_spans == 0 || request.max_spans > MAX_SPANS {
        return Err(Refusal::InvalidBudget);
    }
    check_trim(trim)?;
    // The parts no amount of subdivision reduces must leave at least half
    // the tolerance for the approximation itself.
    let floor = carrier.allowance + 4.0 * carrier.point_error;
    if floor.is_nan() || floor >= tolerance / 2.0 {
        return Err(Refusal::ToleranceBelowRoundingFloor);
    }
    let share = tolerance / 2.0;

    let mut pending: Vec<(f64, f64)> = initial_spans(trim).into_iter().rev().collect();
    let mut breaks = vec![trim.0];
    while let Some((a, b)) = pending.pop() {
        if hermite_bound(carrier, a, b) <= share {
            breaks.push(b);
            if breaks.len() - 1 > request.max_spans {
                return Err(Refusal::BudgetExceeded);
            }
            continue;
        }
        let mid = a + (b - a) / 2.0;
        if !(a < mid && mid < b) || b - a <= 64.0 * EPS * a.abs().max(b.abs()).max(1.0) {
            return Err(Refusal::BudgetExceeded);
        }
        if breaks.len() + pending.len() + 1 > request.max_spans {
            return Err(Refusal::BudgetExceeded);
        }
        pending.push((mid, b));
        pending.push((a, mid));
    }
    let spline = build(carrier, &breaks, tolerance)?;
    if spline.certificate.total > tolerance {
        return Err(Refusal::NotCertified);
    }
    Ok(spline)
}

/// The trim cut at every multiple of π/2 strictly inside it.
fn initial_spans((start, end): (f64, f64)) -> Vec<(f64, f64)> {
    let mut cuts = vec![start];
    let mut k = (start / FRAC_PI_2).floor() + 1.0;
    loop {
        let cut = k * FRAC_PI_2;
        if cut >= end {
            break;
        }
        // Skip a cut that would leave a sliver span of a few ulps.
        let last = cuts[cuts.len() - 1];
        if cut - last > 1e-9 && end - cut > 1e-9 {
            cuts.push(cut);
        }
        k += 1.0;
    }
    cuts.push(end);
    cuts.windows(2).map(|pair| (pair[0], pair[1])).collect()
}

/// The spline on fixed `breaks` and its certificate against `tolerance`.
/// Used for construction and, on import, to rebuild the spline a record
/// claims from the imported supports.
pub fn build(
    carrier: &Carrier,
    breaks: &[f64],
    tolerance: f64,
) -> Result<CertifiedSpline, Refusal> {
    if breaks.len() < 2 || breaks.windows(2).any(|pair| !increasing(pair[0], pair[1])) {
        return Err(Refusal::InvalidTrim);
    }
    let trim = (breaks[0], breaks[breaks.len() - 1]);
    check_trim(trim)?;
    let spans = breaks.len() - 1;
    if spans > MAX_SPANS {
        return Err(Refusal::BudgetExceeded);
    }

    let mut approximation = 0.0_f64;
    for pair in breaks.windows(2) {
        approximation = approximation.max(hermite_bound(carrier, pair[0], pair[1]));
    }

    // Control points and, for each, a bound on its rounding error.
    let mut points: Vec<Point3> = Vec::with_capacity(2 * spans + 2);
    let mut errors: Vec<f64> = Vec::with_capacity(2 * spans + 2);
    let node = |t: f64| (carrier.point(t), carrier.velocity(t));
    let size = |p: Point3| Vec3::new(p.x(), p.y(), p.z()).length();
    let (p0, _) = node(breaks[0]);
    points.push(p0);
    errors.push(carrier.point_error);
    for pair in breaks.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        let delta = b - a;
        let third = delta / 3.0;
        for (t, sign) in [(a, 1.0), (b, -1.0)] {
            let (q, dq) = node(t);
            let p = q + dq * (sign * third);
            // Evaluation of Q and Q', the rounding of Δ and Δ/3 against the
            // exact knot difference, the product and the sum.
            let error = carrier.point_error
                + (delta / 3.0) * (carrier.velocity_error + 4.0 * EPS * dq.length())
                + 2.0 * EPS * (size(q) + delta * dq.length());
            points.push(p);
            errors.push(error * BOUND_HEADROOM);
        }
    }
    let (pn, _) = node(trim.1);
    points.push(pn);
    errors.push(carrier.point_error);

    // A full period closes on the first point; the snap moves the last
    // point by its own distance, added to that point's bound.
    let closed = is_full_period(trim);
    if closed {
        let last = points.len() - 1;
        let moved = (points[last] - points[0]).length();
        points[last] = points[0];
        errors[last] += moved * BOUND_HEADROOM;
    }
    let rounding = errors.iter().copied().fold(0.0_f64, f64::max);

    let mut serialization = 0.0_f64;
    for point in &mut points {
        let read = read_back_point(*point).ok_or(Refusal::NotCertified)?;
        serialization = serialization.max((read - *point).length() * BOUND_HEADROOM);
        *point = read;
    }
    let knots = expanded_knots(breaks);
    for &knot in &knots {
        if read_back(knot).map(f64::to_bits) != Some(knot.to_bits()) && knot != 0.0 {
            return Err(Refusal::NotCertified);
        }
    }

    let total = (approximation + rounding + carrier.allowance + serialization) * BOUND_HEADROOM;
    if !total.is_finite() {
        return Err(Refusal::NotCertified);
    }
    let weights = vec![1.0; points.len()];
    let curve = NurbsCurve::new(3, knots, points, weights).map_err(|_| Refusal::NotCertified)?;
    Ok(CertifiedSpline {
        curve,
        breaks: breaks.to_vec(),
        closed,
        certificate: Certificate {
            tolerance,
            approximation,
            rounding,
            carrier: carrier.allowance,
            serialization,
            total,
            spans,
        },
    })
}

/// Knot vector with end multiplicity four and interior multiplicity two.
pub fn expanded_knots(breaks: &[f64]) -> Vec<f64> {
    let last = breaks.len() - 1;
    let mut knots = Vec::with_capacity(2 * breaks.len() + 4);
    for (i, &t) in breaks.iter().enumerate() {
        let multiplicity = if i == 0 || i == last { 4 } else { 2 };
        knots.extend(std::iter::repeat_n(t, multiplicity));
    }
    knots
}

/// The distinct breakpoints of a spline with exactly the structure
/// [`build`] emits: non-rational degree 3, end knots of multiplicity four,
/// interior knots of multiplicity two, `2n + 2` control points.
pub fn breaks_of(curve: &NurbsCurve) -> Option<Vec<f64>> {
    if curve.degree() != 3
        || curve
            .weights()
            .iter()
            .any(|w| w.to_bits() != 1.0_f64.to_bits())
    {
        return None;
    }
    let knots = curve.knots();
    if knots.len() < 8 || !knots.len().is_multiple_of(2) {
        return None;
    }
    let distinct = (knots.len() - 4) / 2;
    let rebuilt: Vec<f64> = (0..distinct)
        .map(|i| if i == 0 { knots[0] } else { knots[2 * i + 2] })
        .collect();
    if rebuilt.windows(2).any(|pair| !increasing(pair[0], pair[1])) {
        return None;
    }
    let same = expanded_knots(&rebuilt)
        .iter()
        .zip(knots)
        .all(|(a, b)| a.to_bits() == b.to_bits());
    (same && curve.control_points().len() == 2 * distinct).then_some(rebuilt)
}

/// `B₄ Δ⁴ / 384` for the span `[a, b]`, or `+∞` when no disc qualifies.
pub fn hermite_bound(carrier: &Carrier, a: f64, b: f64) -> f64 {
    let delta = b - a;
    let fourth = carrier.circular_bound() + carrier.side_length() * h4_bound(carrier, a, b);
    let bound = fourth * delta.powi(4) / 384.0 * BOUND_HEADROOM;
    if bound.is_nan() { f64::INFINITY } else { bound }
}

/// A bound on `|h⁗(t)|` over `[a, b]` for `h = sqrt(g² + r² cos² t)`.
fn h4_bound(carrier: &Carrier, a: f64, b: f64) -> f64 {
    let (g, r) = (carrier.gap, carrier.radius);
    // Widen every interval by a few ulps of its ends so the rounded ends
    // cannot exclude a critical point.
    let slack = 8.0 * EPS * a.abs().max(b.abs()).max(1.0);
    let mut best = f64::INFINITY;
    for step in 0..=RHO_STEPS {
        let rho = 2.0_f64.powi(-step);
        let sh = rho.sinh() * (1.0 + 4.0 * EPS);
        let m = min_cos_squared(a - rho - slack, b + rho + slack);
        let raw = g * g + r * r * m - (r * sh) * (r * sh);
        let min_re = raw - 8.0 * EPS * (g * g + r * r * (m + sh * sh));
        if min_re.is_nan() || min_re <= 0.0 {
            continue;
        }
        let s = max_abs_sin(2.0 * a - rho - 2.0 * slack, 2.0 * b + rho + 2.0 * slack);
        let m_disc = r * r * (s + sh) * sh / (2.0 * min_re.sqrt());
        let h4 = 24.0 * m_disc / rho.powi(4);
        if h4 < best {
            best = h4;
        }
    }
    best * BOUND_HEADROOM
}

/// A lower bound on `cos² x` over `[lo, hi]`.
fn min_cos_squared(lo: f64, hi: f64) -> f64 {
    if hi - lo >= PI || contains_odd_half_pi(lo, hi) {
        return 0.0;
    }
    let ends = lo.cos().powi(2).min(hi.cos().powi(2));
    (ends - 4.0 * EPS).max(0.0)
}

/// An upper bound on `|sin x|` over `[lo, hi]`.
fn max_abs_sin(lo: f64, hi: f64) -> f64 {
    if hi - lo >= PI || contains_odd_half_pi(lo, hi) {
        return 1.0;
    }
    let ends = lo.sin().abs().max(hi.sin().abs());
    (ends + 4.0 * EPS).min(1.0)
}

/// Whether `[lo, hi]` contains (or comes within 1e-12 of) some `π/2 + kπ`.
fn contains_odd_half_pi(lo: f64, hi: f64) -> bool {
    let k = ((lo - FRAC_PI_2) / PI).ceil();
    let first = FRAC_PI_2 + k * PI;
    first <= hi + 1e-12 || (first - PI) >= lo - 1e-12
}

/// A finite number as the STEP writer formats it.
pub fn format_real(value: f64) -> String {
    if value == 0.0 {
        "0.".to_string()
    } else {
        format!("{value:.17E}")
    }
}

/// The value a correctly rounded reader recovers from [`format_real`].
fn read_back(value: f64) -> Option<f64> {
    let text = format_real(value);
    let text = if text == "0." { "0.0" } else { text.as_str() };
    text.parse::<f64>().ok().filter(|read| read.is_finite())
}

fn read_back_point(point: Point3) -> Option<Point3> {
    Some(Point3::new(
        read_back(point.x())?,
        read_back(point.y())?,
        read_back(point.z())?,
    ))
}

/// The certified spline as STEP Part 21 instances, numbered from `first`:
/// one `CARTESIAN_POINT` per control point and the
/// `B_SPLINE_CURVE_WITH_KNOTS`, whose name discloses the approximation.
/// Returns the text and the spline's instance number.
pub fn step_instances(spline: &CertifiedSpline, first: u64) -> (String, u64) {
    let mut text = String::new();
    let mut id = first;
    let mut refs = Vec::with_capacity(spline.curve.control_points().len());
    for point in spline.curve.control_points() {
        let _ = writeln!(
            text,
            "#{id} = CARTESIAN_POINT('', ({}, {}, {}));",
            format_real(point.x()),
            format_real(point.y()),
            format_real(point.z())
        );
        refs.push(format!("#{id}"));
        id += 1;
    }
    let last = spline.breaks.len() - 1;
    let multiplicities: Vec<String> = (0..=last)
        .map(|i| if i == 0 || i == last { "4" } else { "2" }.to_string())
        .collect();
    let knots: Vec<String> = spline.breaks.iter().map(|&t| format_real(t)).collect();
    let _ = writeln!(
        text,
        "#{id} = B_SPLINE_CURVE_WITH_KNOTS('{}', 3, ({}), .UNSPECIFIED., {}, .F., ({}), ({}), .UNSPECIFIED.);",
        super::disclosure(&spline.certificate),
        refs.join(", "),
        if spline.closed { ".T." } else { ".F." },
        multiplicities.join(", "),
        knots.join(", ")
    );
    (text, id)
}
