//! Adaptive parameter sampling of exact perpendicular cylinder sections.
//!
//! The section of a small cylinder (radius `r`, axis `S`) with a larger one
//! (radius `R`, axis `L`) crossing it at a right angle is
//!
//! ```text
//! C(t) = c + r cos t·L + r sin t·(S × L) + σ S h(t),   h = hypot(g, r cos t),
//! ```
//!
//! with `g² = R² − r²`. Its radial part is a circle of radius `r`; its
//! height `h` bends sharply only near the quarter turns `cos t = 0`, where
//! `h'' = r²/g` (huge when the radii are close) while elsewhere it stays of
//! order `r`. A single step sized by the whole-loop bounds therefore wastes
//! almost every sample (and a full turn of `r = 12`, `R = 12.01` needed more
//! than the edge budget). Instead the trim is bisected, and each piece is
//! accepted once conservative bounds over that piece alone certify it:
//!
//! - chord sag: `|C(t) − chord| ≤ M₂ w² / 8`, the linear-interpolation
//!   error bound, with `M₂ ≥ max |C''|` over the piece and `w` its width;
//! - tangent turn: at most `∫ |C''| / |C'| ≤ w M₂ / r`, since `|C'| ≥ r`
//!   (the radial part alone moves at `r`, orthogonal to `S`).
//!
//! `|C''|² = r² + h''²` and `h'' = r² sin²t g²/h³ − x²/h` with
//! `x = r cos t`, so `|h''| ≤ r² g² / h_min³ + |x|_max`, where `h_min` and
//! `|x|_max` come from the extremes of `|cos t|` over the piece (a quarter
//! turn or a half turn inside it pins them to 0 or 1). Every bound is
//! inflated by a relative slack far above the rounding of its inputs.
//! Both are read relative to `r` (`M₂ ≤ r · bend` with `bend`
//! dimensionless, the sag against `deflection / r`): squaring `r` itself
//! underflowed at a common length scale of `2⁻⁶⁰⁰` and dropped the bend,
//! so the turn went unbounded, and overflows at the reciprocal scale.
//!
//! The pieces are bisected at `f64::midpoint` and tested on `|cos|`, both
//! symmetric under negation, so the carrier traced backward over the
//! negated trim (`reversed()`) samples the negated parameters. The
//! parameters returned are the ones every caller evaluates and retains: no
//! caller rebuilds them from a count.

use remus_math::analytic_intersection::PerpendicularCylinderSectionCurve;

/// Relative inflation of every bound: far above the rounding of the radii,
/// the gap, `|cos t|` and the stored unit axes (four units in the last
/// place), and far below any change in sampling density that matters.
const SLACK: f64 = 1e-9;

/// The deepest bisection: a piece `2⁻⁶⁴` of the trim is narrower than any
/// parameter step the curve's evaluation resolves.
const MAX_DEPTH: u32 = 64;

/// The fewest bisection levels: four segments, as the uniform sizing's
/// least count, or eight when there is no deflection to size by (the chord
/// helper's count for a non-positive deflection).
const MIN_DEPTH: u32 = 2;
const MIN_DEPTH_WITHOUT_DEFLECTION: u32 = 3;

/// Local derivative bounds of one carrier, all relative to the small
/// radius: `|C''| ≤ r_hi · bend(a, b)` with `bend` a dimensionless ratio, so
/// no length is ever squared or cubed and the bounds read the same at every
/// length scale (a carrier `2⁻⁶⁰⁰` or `2⁶⁰⁰` the size of another samples the
/// same parameters, with neither underflow nor overflow).
struct Bounds {
    /// `r` inflated, for `|C''|`.
    r_hi: f64,
    /// `r` deflated, the least speed.
    r_lo: f64,
    /// `g` inflated (numerator) and deflated (denominator).
    g_hi: f64,
    g_lo: f64,
}

impl Bounds {
    fn new(section: &PerpendicularCylinderSectionCurve) -> Option<Self> {
        let data = section.data();
        let (r, big) = (data.small_radius, data.large_radius);
        // The carrier's own expression for the gap.
        let g = big * (((big - r) / big) * (1.0 + r / big)).sqrt();
        let bounds = Self {
            r_hi: r * (1.0 + SLACK),
            r_lo: r * (1.0 - SLACK),
            g_hi: g * (1.0 + SLACK),
            g_lo: g * (1.0 - SLACK),
        };
        // A subnormal radius or gap carries no relative precision for the
        // slack to cover: such a carrier is refused, never under-sampled.
        (bounds.r_lo >= f64::MIN_POSITIVE
            && bounds.g_lo >= f64::MIN_POSITIVE
            && bounds.r_hi.is_finite()
            && bounds.g_hi.is_finite())
        .then_some(bounds)
    }

    /// A dimensionless upper bound on `|C''| / r_hi` over the parameters
    /// between `a` and `b`: with `|h''| ≤ r²g²/h_min³ + |x|_max`,
    /// `|C''| ≤ r_hi · hypot(1, (r_hi/h_min)(g_hi/h_min)² + |cos|_max)`.
    fn bend(&self, a: f64, b: f64) -> f64 {
        let (cos_min, cos_max) = abs_cos_range(a.min(b), a.max(b));
        let h_min = self.g_lo.hypot(self.r_lo * cos_min);
        let squeeze = self.g_hi / h_min;
        let height = (self.r_hi / h_min) * squeeze * squeeze + cos_max;
        1.0f64.hypot(height) * (1.0 + SLACK)
    }

    /// The least speed relative to `r_hi`, `r_lo / r_hi`, as its inverse.
    fn speed_ratio(&self) -> f64 {
        self.r_hi / self.r_lo
    }
}

/// The least and greatest `|cos t|` over `[lo, hi]`: `0` once a quarter
/// turn `(2k + 1)π/2` may lie inside, `1` once a half turn `kπ` may, else
/// the ends' values (`|cos|` is monotone between those points). Points
/// within a few units in the last place of an end count as inside.
#[allow(clippy::float_cmp)] // Integer-valued floors and ceilings compared exactly.
fn abs_cos_range(lo: f64, hi: f64) -> (f64, f64) {
    use std::f64::consts::FRAC_PI_2;
    let (ka, kb) = (lo / FRAC_PI_2, hi / FRAC_PI_2);
    let slack = 8.0 * f64::EPSILON * ka.abs().max(kb.abs()).max(1.0);
    let (first, last) = ((ka - slack).ceil(), (kb + slack).floor());
    let (ca, cb) = (lo.cos().abs(), hi.cos().abs());
    let mut cos_min = (ca.min(cb) - 4.0 * f64::EPSILON).max(0.0);
    let mut cos_max = (ca.max(cb) + 4.0 * f64::EPSILON).min(1.0);
    if last >= first + 1.0 {
        // Two consecutive multiples of π/2: one odd, one even.
        return (0.0, 1.0);
    }
    if last == first {
        if (first * 0.5).fract() == 0.0 {
            cos_max = 1.0;
        } else {
            cos_min = 0.0;
        }
    }
    (cos_min, cos_max)
}

/// Refusal once the shared sequence would pass `limit` points.
fn over_budget(limit: usize) -> crate::OperationsError {
    crate::OperationsError::InvalidInput {
        reason: format!(
            "edge sampling needs more than {limit} points; limit is {limit}; increase tolerances"
        ),
    }
}

/// The adaptive sample parameters of a perpendicular section over `trim`,
/// from `trim.0` to `trim.1` (either way round), both ends exact: every
/// segment's chord lies within `deflection` of the curve and its tangent
/// turns by at most `angular_tol` (when positive). At most `limit` points.
///
/// # Errors
///
/// [`crate::OperationsError::InvalidInput`] when the trim is not finite,
/// the carrier admits no finite bound, the sequence would pass `limit`
/// points, or a piece cannot be split further before it is certified.
#[allow(clippy::float_cmp)] // An empty trim and a midpoint that cannot split are exact identities.
pub(super) fn section_sample_params(
    section: &PerpendicularCylinderSectionCurve,
    trim: (f64, f64),
    deflection: f64,
    angular_tol: f64,
    limit: usize,
) -> Result<Vec<f64>, crate::OperationsError> {
    let (t0, t1) = trim;
    if !t0.is_finite() || !t1.is_finite() || t0 == t1 {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("perpendicular section sampling needs a finite trim, not {trim:?}"),
        });
    }
    let Some(bounds) = Bounds::new(section) else {
        return Err(crate::OperationsError::InvalidInput {
            reason: "perpendicular section sampling has no finite curvature bound".into(),
        });
    };
    let sag_active = deflection.is_finite() && deflection > 0.0;
    let turn_active = angular_tol.is_finite() && angular_tol > 0.0;
    let min_depth = if sag_active {
        MIN_DEPTH
    } else {
        MIN_DEPTH_WITHOUT_DEFLECTION
    };
    // Both criteria are read relative to the small radius: the sag
    // `r_hi · bend · w² / 8` against `deflection / r_hi`, the turn
    // `w · r_hi · bend / r_lo` as it stands. A deflection whose ratio to the
    // radius is not a normal float certifies nothing.
    let sag_limit = deflection / bounds.r_hi;
    let sag_limit = if sag_limit >= f64::MIN_POSITIVE {
        sag_limit
    } else {
        0.0
    };
    let certified = |a: f64, b: f64| {
        let width = (b - a).abs();
        let bend = bounds.bend(a, b);
        if !bend.is_finite() {
            return false;
        }
        (!sag_active || bend * width * width / 8.0 <= sag_limit)
            && (!turn_active || width * bend * bounds.speed_ratio() <= angular_tol)
    };

    // Depth-first, left piece first, so accepted pieces arrive in order.
    let mut params = vec![t0];
    let mut pending = vec![(t0, t1, 0u32)];
    while let Some((a, b, depth)) = pending.pop() {
        if depth >= min_depth && certified(a, b) {
            params.push(b);
            continue;
        }
        let mid = a.midpoint(b);
        if depth >= MAX_DEPTH || mid == a || mid == b {
            return Err(crate::OperationsError::InvalidInput {
                reason: format!(
                    "perpendicular section sampling cannot resolve deflection {deflection} \
                     and angular tolerance {angular_tol} near parameter {a}"
                ),
            });
        }
        // Every pending piece ends in at least one more point.
        if params.len() + pending.len() + 2 > limit {
            return Err(over_budget(limit));
        }
        pending.push((mid, b, depth + 1));
        pending.push((a, mid, depth + 1));
    }
    Ok(params)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::float_cmp)]

    use super::*;
    use std::f64::consts::{FRAC_PI_2, PI, TAU};

    #[test]
    fn cos_range_pins_quarter_and_half_turns() {
        assert_eq!(abs_cos_range(1.0, 2.0).0, 0.0);
        assert_eq!(abs_cos_range(-0.5, 0.5).1, 1.0);
        assert_eq!(abs_cos_range(1.0, 4.0), (0.0, 1.0));
        let (lo, hi) = abs_cos_range(0.2, 0.4);
        assert!(lo <= 0.4f64.cos() && hi >= 0.2f64.cos() && lo > 0.9);
        // The rounded quarter and half turns count as inside from either side.
        for k in 1..8 {
            let at = f64::from(k) * FRAC_PI_2;
            let (lo, hi) = abs_cos_range(at.next_up(), at + 0.1);
            let (lo2, hi2) = abs_cos_range(at - 0.1, at.next_down());
            if k % 2 == 1 {
                assert_eq!((lo, lo2), (0.0, 0.0), "{k}");
            } else {
                assert_eq!((hi, hi2), (1.0, 1.0), "{k}");
            }
        }
        // Symmetric under negation.
        for (lo, hi) in [(0.3, 1.9), (-2.0, -1.5), (1.5, PI), (-TAU, 0.1)] {
            assert_eq!(abs_cos_range(lo, hi), abs_cos_range(-hi, -lo));
        }
    }

    fn carrier(r: f64, big: f64) -> PerpendicularCylinderSectionCurve {
        use remus_math::analytic_intersection::{
            PerpendicularCylinderSectionData, PerpendicularSectionSide,
        };
        use remus_math::vec::{Point3, Vec3};
        PerpendicularCylinderSectionCurve::new(PerpendicularCylinderSectionData {
            center: Point3::new(0.0, 0.0, 0.0),
            small_axis: Vec3::new(0.0, 0.0, 1.0),
            large_axis: Vec3::new(1.0, 0.0, 0.0),
            small_radius: r,
            large_radius: big,
            side: PerpendicularSectionSide::Positive,
        })
        .unwrap()
    }

    /// The bounds never square a length: whole turns of `12`, `12.01` at
    /// 0.005 / 0.5 scaled by `2⁻¹⁰⁰⁰` to `2¹⁰⁰⁰` (past where an edge can
    /// still state its closure) sample the unscaled parameters bit for bit.
    /// The squared radius underflowed at `2⁻⁶⁰⁰` (157 samples) and
    /// overflowed at `2⁶⁰⁰` (refused).
    #[test]
    fn whole_turns_sample_alike_at_every_scale() {
        for trim in [(0.0, TAU), (TAU, 0.0), (-1.0, TAU - 1.0)] {
            let unscaled =
                section_sample_params(&carrier(12.0, 12.01), trim, 0.005, 0.5, 16_384).unwrap();
            for exponent in [-1000, -600, -300, 300, 600, 1000] {
                let scale = 2.0f64.powi(exponent);
                let curve = carrier(12.0 * scale, 12.01 * scale);
                let params =
                    section_sample_params(&curve, trim, 0.005 * scale, 0.5, 16_384).unwrap();
                assert_eq!(params, unscaled, "2^{exponent}, {trim:?}");
            }
        }
    }
}
