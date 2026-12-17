//! Bounded adaptive cubic spline for a perpendicular cylinder section, with
//! a rigorous error certificate over the whole trimmed interval.
//!
//! # Construction
//!
//! The spline is the piecewise cubic Hermite interpolant of the exact
//! section `T(t)` ([`super::carrier`]) at breakpoints `t₀ < … < tₙ`, written
//! as a non-rational degree-3 B-spline whose parameter *is* the section
//! angle: knots `t₀` and `tₙ` with multiplicity four and every interior
//! breakpoint with multiplicity two (C¹). Its exact control points are
//! `T(t₀)`, then for each span `T(tᵢ) + Δᵢ/3 · T'(tᵢ)` and
//! `T(tᵢ₊₁) − Δᵢ/3 · T'(tᵢ₊₁)`, then `T(tₙ)`. With those control points the
//! B-spline *is* the Hermite interpolant (at a double knot the junction
//! point is the `Δ`-weighted mean of its two neighbours, which is `T(tᵢ)`
//! exactly because both carry `T'(tᵢ)`). The emitted control points are
//! doubles inside rigorous enclosures of those exact ones.
//!
//! Breakpoints start at the trim ends and every multiple of π/2 between
//! them (the pinch points and the extremes) and spans are bisected until
//! each one's remainder bound meets half the tolerance. The span count is
//! capped by the request's budget; past it, or when a span can no longer be
//! split in `f64`, construction is refused.
//!
//! # Certificate
//!
//! For every `t` in the trim, the emitted spline `S̃` and the exact section
//! `T` of the two support cylinders (as exact real surfaces) satisfy
//!
//! ```text
//! |S̃(t) − T(t)| ≤ approximation + maxᵢ budgetᵢ = total
//! ```
//!
//! * **approximation** — the Hermite remainder, per coordinate
//!   `e_k(t) = T_k⁗(ξ)/4! · (t − a)²(t − b)²`, so each span is within
//!   `B₄ Δ⁴ / 384`. `T⁗ = r cos · L̂ + r sin · (Ŝ × L̂) + σ h⁗ Ŝ` with
//!   orthonormal `L̂, Ŝ × L̂, Ŝ`, so the vector of per-coordinate maxima has
//!   norm at most `B₄ = √2 r + H₄`. `H₄` bounds `h⁗` for
//!   `h(t) = sqrt(g² + r² cos² t)` by a Cauchy estimate on discs of radius
//!   `ρ` centred on the span: there `Re(g² + r² cos² z) ≥ g² + r² m − r²
//!   sinh² ρ > 0` (`m` the least `cos²` over the widened span), so the
//!   principal root is analytic, and `|h(z) − h(t)| ≤ r² (s + sinh ρ) sinh ρ
//!   / (2 sqrt(min Re))` (`s` the largest `|sin|` over the doubled widened
//!   span). The best of a geometric ladder of radii is used.
//! * **budgetᵢ** — for each control point, the distance from the emitted
//!   double to every point of the enclosure of its exact value (frame,
//!   evaluation and the `Δ/3` scaling, all enclosed; for a closed loop the
//!   last point is the first one, measured against the last enclosure),
//!   plus the rounding of the change back to model units (nonzero only for
//!   a subnormal coordinate), plus the decimal representation: the STEP
//!   writer's `{:.17E}` text of a coordinate is within `2⁻⁵⁷` of it,
//!   relatively, and is required to parse back to the same double. A
//!   B-spline is a convex combination of its control points, so the largest
//!   budget bounds the whole curve's displacement from the exact-control
//!   Hermite interpolant, both for the doubles and for the decimal values
//!   written to the file.
//!
//! All of it is outward-rounded interval arithmetic over IEEE-754 basic
//! operations ([`super::interval`]), evaluated in the normalized frame of
//! [`super::carrier`] and changed back to model units with upward
//! rounding. No libm function is trusted, and nothing samples the curve;
//! the tests sample only to cross-check the certificate.
//!
//! # Numerical scope
//!
//! The certificate holds for trims within `±4π`, model scales the math
//! crate qualifies, and tolerances that are normal doubles. It holds for a
//! reader that parses the written reals correctly rounded (or uses their
//! exact decimal values). Anything outside is refused, never certified.

use std::f64::consts::{FRAC_PI_2, TAU};
use std::fmt::Write as _;

use remus_math::nurbs::curve::NurbsCurve;
use remus_math::vec::Point3;

use super::carrier::Carrier;
use super::interval::{
    IVec, Interval, add_upper, max_abs_sin, min_cos_squared, norm_upper, pow2, scaled,
    scaled_upper, sinh_upper,
};
use super::{CompatibilityRequest, LengthUnit, Refusal};

/// Hard ceiling on spans, whatever the request asks for.
pub const MAX_SPANS: usize = 1 << 14;

/// Disc radii tried for each span's Cauchy estimate: `2⁰ … 2⁻⁶⁰`.
const RHO_STEPS: i32 = 60;

/// Stop the radius ladder after this many valid radii without improvement
/// (any radius gives a valid bound; this only saves work).
const RHO_PATIENCE: u32 = 6;

/// `2⁻⁵⁶`: twice the relative error of an 18-significant-digit decimal.
const DECIMAL_RELATIVE: f64 = 1.0 / (1u64 << 56) as f64;

/// An upper bound on the rounding of one subnormal coordinate's change of
/// units (half the least subnormal), for three coordinates: `2⁻¹⁰⁷³`.
const SUBNORMAL_POINT: f64 = 2.0 * 2.0 * f64::MIN_POSITIVE * f64::EPSILON;

/// The pieces of a full-interval certificate, in model (file) length units.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Certificate {
    /// The tolerance the spline was certified against.
    pub tolerance: f64,
    /// Largest Hermite remainder bound over the spans.
    pub approximation: f64,
    /// Largest control-point enclosure (frame, evaluation, scaling and the
    /// change back to model units).
    pub enclosure: f64,
    /// Largest decimal representation bound of a control point.
    pub serialization: f64,
    /// `approximation` plus the largest control-point budget: the certified
    /// deviation, at most the sum of the three terms above.
    pub total: f64,
    /// Number of polynomial spans.
    pub spans: usize,
}

/// A certified approximation of one trimmed section.
#[derive(Debug, Clone)]
pub struct CertifiedSpline {
    /// The B-spline in the parameterization of the section angle, in model
    /// units.
    pub curve: NurbsCurve,
    /// Distinct breakpoints `t₀ < … < tₙ`.
    pub breaks: Vec<f64>,
    /// Whether the trim is a full period and the spline closes exactly.
    pub closed: bool,
    /// For each control point, an upper bound on its distance from the
    /// exact control point it stands for (and on the distance of its
    /// decimal text from that point), in model units.
    pub budgets: Vec<f64>,
    /// The file length unit the spline and its certificate are in.
    pub unit: LengthUnit,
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

/// A lower bound on the tolerance in normalized units, refusing tolerances
/// that are not positive normal doubles.
fn normalized_tolerance(carrier: &Carrier, tolerance: f64) -> Result<f64, Refusal> {
    if !(tolerance.is_finite() && tolerance > 0.0) {
        return Err(Refusal::InvalidTolerance);
    }
    if !tolerance.is_normal() {
        return Err(Refusal::ToleranceBelowRoundingFloor);
    }
    Ok(scaled(tolerance, -carrier.exponent).lo)
}

/// Build and certify the adaptive spline for `carrier` over `trim`.
pub fn approximate(
    carrier: &Carrier,
    trim: (f64, f64),
    request: &CompatibilityRequest,
) -> Result<CertifiedSpline, Refusal> {
    let tolerance = normalized_tolerance(carrier, request.tolerance)?;
    if request.max_spans == 0 || request.max_spans > MAX_SPANS {
        return Err(Refusal::InvalidBudget);
    }
    check_trim(trim)?;
    let share = (tolerance / 2.0).next_down();
    // What no amount of subdivision reduces must leave room for the
    // approximation itself: a control point carries about twice the
    // enclosure of the point it starts from.
    let (point, _) = carrier.node(trim.0).ok_or(Refusal::NotCertified)?;
    let floor = (4.0 * point.reach(point.mid())).next_up();
    if floor.is_nan() || floor >= share {
        return Err(Refusal::ToleranceBelowRoundingFloor);
    }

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
        if !(a < mid && mid < b) || b - a <= 64.0 * f64::EPSILON * a.abs().max(b.abs()).max(1.0) {
            return Err(Refusal::BudgetExceeded);
        }
        if breaks.len() + pending.len() + 1 > request.max_spans {
            return Err(Refusal::BudgetExceeded);
        }
        pending.push((mid, b));
        pending.push((a, mid));
    }
    let spline = build(carrier, &breaks, request.tolerance, request.unit)?;
    if spline.certificate.total.is_nan() || spline.certificate.total > request.tolerance {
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

/// The spline on fixed `breaks` and its certificate against `tolerance`
/// (which it records but does not enforce). Used for construction and, on
/// import, to rebuild the spline a record describes from the imported
/// supports.
pub fn build(
    carrier: &Carrier,
    breaks: &[f64],
    tolerance: f64,
    unit: LengthUnit,
) -> Result<CertifiedSpline, Refusal> {
    if breaks.len() < 2 || breaks.len() - 1 > MAX_SPANS {
        return Err(Refusal::BudgetExceeded);
    }
    if breaks.windows(2).any(|pair| !increasing(pair[0], pair[1])) {
        return Err(Refusal::InvalidTrim);
    }
    // STEP spells both signs of zero as 0. Use that same representation
    // for the spline, its evaluation and the bit-exact recovery record.
    let mut breaks = breaks.to_vec();
    for t in &mut breaks {
        if *t == 0.0 {
            *t = 0.0;
        }
    }
    let trim = (breaks[0], breaks[breaks.len() - 1]);
    check_trim(trim)?;
    let spans = breaks.len() - 1;
    let e = carrier.exponent;

    let mut approximation = 0.0_f64;
    for pair in breaks.windows(2) {
        approximation = approximation.max(hermite_bound(carrier, pair[0], pair[1]));
    }
    if !approximation.is_finite() {
        return Err(Refusal::NotCertified);
    }

    // Enclosures of the exact control points, in normalized units.
    let mut boxes: Vec<IVec> = Vec::with_capacity(2 * spans + 2);
    let node = |t: f64| carrier.node(t).ok_or(Refusal::NotCertified);
    let mut previous = node(trim.0)?;
    boxes.push(previous.0);
    for pair in breaks.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        let third = (Interval::point(b) - Interval::point(a)) / Interval::point(3.0);
        let next = node(b)?;
        boxes.push(previous.0 + previous.1.scale(third));
        boxes.push(next.0 - next.1.scale(third));
        previous = next;
    }
    boxes.push(previous.0);
    if !boxes.iter().all(IVec::is_finite) {
        return Err(Refusal::NotCertified);
    }

    // A full period closes on the first point, measured against the last
    // enclosure.
    let closed = is_full_period(trim);
    let first = boxes[0].mid();
    let mut points = Vec::with_capacity(boxes.len());
    let mut budgets = Vec::with_capacity(boxes.len());
    let (mut enclosure, mut serialization) = (0.0_f64, 0.0_f64);
    let last = boxes.len() - 1;
    for (i, enclosed) in boxes.iter().enumerate() {
        let chosen = if closed && i == last {
            first
        } else {
            enclosed.mid()
        };
        let reach = enclosed.reach(chosen);
        let mut model = [0.0; 3];
        let mut exact = true;
        for k in 0..3 {
            model[k] = chosen[k] * pow2(e);
            exact &= model[k].is_finite() && (model[k] * pow2(-e)).to_bits() == chosen[k].to_bits();
        }
        if !model.iter().all(|x| x.is_finite()) {
            return Err(Refusal::NotCertified);
        }
        let point_enclosure = add_upper(&[
            scaled_upper(reach, e),
            if exact { 0.0 } else { SUBNORMAL_POINT },
        ]);
        let decimal = decimal_bound(model).ok_or(Refusal::NotCertified)?;
        enclosure = enclosure.max(point_enclosure);
        serialization = serialization.max(decimal);
        budgets.push(add_upper(&[point_enclosure, decimal]));
        points.push(Point3::new(model[0], model[1], model[2]));
    }
    let knots = expanded_knots(&breaks);
    for &knot in &knots {
        if read_back(knot).map(f64::to_bits) != Some(knot.to_bits()) {
            return Err(Refusal::NotCertified);
        }
    }

    let approximation = scaled_upper(approximation, e);
    let largest = budgets.iter().copied().fold(0.0_f64, f64::max);
    let total = add_upper(&[approximation, largest]);
    if !(total.is_finite() && enclosure.is_finite()) {
        return Err(Refusal::NotCertified);
    }
    let weights = vec![1.0; points.len()];
    let curve = NurbsCurve::new(3, knots, points, weights).map_err(|_| Refusal::NotCertified)?;
    Ok(CertifiedSpline {
        curve,
        breaks,
        closed,
        budgets,
        unit,
        certificate: Certificate {
            tolerance,
            approximation,
            enclosure,
            serialization,
            total,
            spans,
        },
    })
}

/// An upper bound on the distance between a model point and the point its
/// three [`format_real`] texts denote, `None` unless every coordinate reads
/// back to the same double.
fn decimal_bound(point: [f64; 3]) -> Option<f64> {
    let mut sum = 0.0_f64;
    for x in point {
        if read_back(x)?.to_bits() != x.to_bits() && x != 0.0 {
            return None;
        }
        sum = (sum + x.abs()).next_up();
    }
    Some((sum * DECIMAL_RELATIVE).next_up())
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
/// interior knots of multiplicity two, `2n + 2` control points, and at most
/// [`MAX_SPANS`] spans (checked before anything is allocated).
pub fn breaks_of(curve: &NurbsCurve) -> Option<Vec<f64>> {
    let knots = curve.knots();
    if curve.degree() != 3
        || knots.len() < 8
        || knots.len() > 2 * MAX_SPANS + 6
        || !knots.len().is_multiple_of(2)
        || curve
            .weights()
            .iter()
            .any(|w| w.to_bits() != 1.0_f64.to_bits())
    {
        return None;
    }
    let distinct = (knots.len() - 4) / 2;
    if curve.control_points().len() != 2 * distinct {
        return None;
    }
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
    same.then_some(rebuilt)
}

/// `B₄ Δ⁴ / 384` for the span `[a, b]` in normalized units, or `+∞` when no
/// disc qualifies or an enclosure is not finite.
pub fn hermite_bound(carrier: &Carrier, a: f64, b: f64) -> f64 {
    let delta = Interval::point(b) - Interval::point(a);
    let sqrt2 = Interval {
        lo: std::f64::consts::SQRT_2.next_down(),
        hi: std::f64::consts::SQRT_2.next_up(),
    };
    let fourth = sqrt2 * carrier.radius_normalized() + Interval::point(h4_bound(carrier, a, b));
    let delta4 = delta.square().square();
    let bound = (fourth * delta4 / Interval::point(384.0)).hi;
    if bound.is_finite() {
        bound
    } else {
        f64::INFINITY
    }
}

/// An upper bound on `|h⁗(t)|` over `[a, b]` for `h = sqrt(g² + r² cos² t)`
/// in normalized units, `+∞` when no radius of the ladder qualifies.
fn h4_bound(carrier: &Carrier, a: f64, b: f64) -> f64 {
    let r = carrier.radius_normalized();
    let r2 = r.square();
    let g2 = carrier.gap_squared();
    let mut best = f64::INFINITY;
    let mut stale = 0;
    for step in 0..=RHO_STEPS {
        let rho = pow2(-step);
        let sh = Interval::point(sinh_upper(rho));
        let (lo, hi) = ((a - rho).next_down(), (b + rho).next_up());
        let Some(m) = min_cos_squared(lo, hi) else {
            continue;
        };
        let min_re = (g2 + r2 * Interval::point(m) - (r * sh).square()).lo;
        if min_re.is_nan() || min_re <= 0.0 {
            continue;
        }
        let (lo2, hi2) = ((2.0 * a - rho).next_down(), (2.0 * b + rho).next_up());
        let Some(s) = max_abs_sin(lo2, hi2) else {
            continue;
        };
        let Some(root) = Interval::point(min_re).sqrt() else {
            continue;
        };
        let disc = r2 * (Interval::point(s) + sh) * sh / (Interval::point(2.0) * root);
        let rho4 = Interval::point(rho).square().square();
        let h4 = (Interval::point(24.0) * disc / rho4).hi;
        if !h4.is_finite() {
            continue;
        }
        if h4 < best {
            best = h4;
            stale = 0;
        } else {
            stale += 1;
            if stale >= RHO_PATIENCE {
                break;
            }
        }
    }
    best
}

/// A finite number as the STEP writer formats it.
pub fn format_real(value: f64) -> String {
    if value == 0.0 {
        "0.".to_string()
    } else {
        format!("{value:.17E}")
    }
}

/// A short decimal no smaller than a non-negative bound: three significant
/// digits of the bound raised by one percent (the rounding to three digits
/// moves it by at most half a percent).
pub fn format_bound(value: f64) -> String {
    if value == 0.0 {
        return "0.00E0".into();
    }
    // Round the padded product outward. At the bottom of the subnormal
    // range the entire one-percent increment can round away.
    let padded = (value * 1.01).next_up();
    if padded.is_infinite() {
        // The next three-digit decimal above the largest finite double.
        return "1.80E308".into();
    }
    format!("{padded:.2E}")
}

/// The value a correctly rounded reader recovers from [`format_real`].
fn read_back(value: f64) -> Option<f64> {
    let text = format_real(value);
    let text = if text == "0." { "0.0" } else { text.as_str() };
    text.parse::<f64>().ok().filter(|read| read.is_finite())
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
        super::disclosure(&spline.certificate, spline.unit),
        refs.join(", "),
        if spline.closed { ".T." } else { ".F." },
        multiplicities.join(", "),
        knots.join(", ")
    );
    (text, id)
}

/// An upper bound on the distance between two model points, computed
/// without squaring anything that could underflow.
pub fn distance_upper(a: Point3, b: Point3) -> f64 {
    // With gradual underflow a difference of doubles rounds to zero only
    // when they are equal.
    let gap = |x: f64, y: f64| {
        let d = x - y;
        if d == 0.0 { 0.0 } else { d.abs().next_up() }
    };
    norm_upper([gap(a.x(), b.x()), gap(a.y(), b.y()), gap(a.z(), b.z())])
}
