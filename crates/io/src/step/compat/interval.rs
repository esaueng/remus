//! Outward-rounded interval arithmetic for the compatibility certificate.
//!
//! Every operation here is built from IEEE-754 binary64 addition,
//! subtraction, multiplication, division and square root, which Rust
//! specifies as correctly rounded to nearest, and from `next_up` and
//! `next_down`, which are exact bit steps. A correctly rounded result `y` of
//! a real `x` satisfies `next_down(y) <= x <= next_up(y)` for every finite
//! `y`, including results in the subnormal range and results that round to
//! zero. Widening every computed end by one such step therefore keeps the
//! true value inside, whatever the magnitude. A result that overflows is
//! infinite, and every caller refuses non-finite enclosures.
//!
//! No libm function (`sin`, `cos`, `hypot`, `sinh`, ...) is used: their
//! precision is unspecified in Rust. Sine and cosine are enclosed by an
//! interval reduction against an enclosure of `π/2` and a Taylor series with
//! its Lagrange remainder ([`sin_cos`]); `sinh` likewise ([`sinh_upper`]).
//! Nothing depends on the platform's libm, so the same inputs give the same
//! enclosures, bit for bit, on every target with IEEE-754 binary64
//! arithmetic in round-to-nearest (every Rust target this crate builds for;
//! x87-only 32-bit x86 without SSE2 is out of scope).

use std::f64::consts::FRAC_PI_2;
use std::ops::{Add, Div, Mul, Neg, Sub};
use std::sync::LazyLock;

/// A closed interval `[lo, hi]` that contains a real quantity.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Interval {
    pub lo: f64,
    pub hi: f64,
}

/// `π/2` lies strictly between `FRAC_PI_2` and the next double:
/// `FRAC_PI_2 = 1.570796326794896557998981734272…` and
/// `π/2 = 1.570796326794896619231321691639…`, and the next double is
/// `FRAC_PI_2 + 2⁻⁵²`. The test `the_half_pi_enclosure_holds` checks the
/// exact decimal expansions.
pub const HALF_PI: Interval = Interval {
    lo: FRAC_PI_2,
    hi: 1.570_796_326_794_896_8,
};

/// Taylor terms kept in [`sin_cos`]: the remainder after `y²⁴/24!` or
/// `y²⁵/25!` is below `10⁻²⁷` for `|y| <= 0.8`.
const TAYLOR_TERMS: usize = 12;

/// Largest argument [`sin_cos`] accepts. The certificate never asks for more
/// than about `8π + 1`; the reduction stays well conditioned far beyond.
pub const MAX_TRIG_ARGUMENT: f64 = 64.0;

impl Interval {
    pub const ZERO: Self = Self::point(0.0);
    pub const ONE: Self = Self::point(1.0);

    /// The degenerate interval of an exactly known value.
    pub const fn point(value: f64) -> Self {
        Self {
            lo: value,
            hi: value,
        }
    }

    /// Both ends finite and ordered.
    pub fn is_finite(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite() && self.lo <= self.hi
    }

    /// Strictly positive.
    pub fn is_positive(self) -> bool {
        self.lo > 0.0 && self.is_finite()
    }

    /// The largest magnitude in the interval.
    pub fn magnitude(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }

    /// A double inside the interval (its rounded midpoint).
    pub fn mid(self) -> f64 {
        if !self.is_finite() {
            return f64::NAN;
        }
        let mid = self.lo / 2.0 + self.hi / 2.0;
        mid.max(self.lo).min(self.hi)
    }

    /// An upper bound on `|x − p|` for every `x` in the interval, even
    /// when `p` lies outside it.
    pub fn reach(self, p: f64) -> f64 {
        let above = (self.hi - p).next_up();
        let below = (p - self.lo).next_up();
        above.max(below).max(0.0)
    }

    /// The square, never negative.
    pub fn square(self) -> Self {
        let (a, b) = (self.lo.abs(), self.hi.abs());
        let (small, large) = if a <= b { (a, b) } else { (b, a) };
        let lo = if self.lo <= 0.0 && self.hi >= 0.0 {
            0.0
        } else {
            (small * small).next_down().max(0.0)
        };
        Self {
            lo,
            hi: (large * large).next_up(),
        }
    }

    /// The square root of a quantity known to be non-negative: a negative
    /// lower end (rounding) is clamped to zero. `None` when even the upper
    /// end is negative or an end is not finite.
    pub fn sqrt(self) -> Option<Self> {
        if !self.is_finite() || self.hi < 0.0 {
            return None;
        }
        let lo = if self.lo <= 0.0 {
            0.0
        } else {
            self.lo.sqrt().next_down().max(0.0)
        };
        Some(Self {
            lo,
            hi: self.hi.sqrt().next_up(),
        })
    }

    /// The quotient, `None` when the divisor may be zero.
    pub fn checked_div(self, other: Self) -> Option<Self> {
        if !(other.lo > 0.0 || other.hi < 0.0) {
            return None;
        }
        let q = [
            self.lo / other.lo,
            self.lo / other.hi,
            self.hi / other.lo,
            self.hi / other.hi,
        ];
        Some(hull(q))
    }

    /// `[−m, m]`.
    pub fn symmetric(m: f64) -> Self {
        Self { lo: -m, hi: m }
    }

    /// Intersection with `[lo, hi]`, used for known ranges such as
    /// `[−1, 1]` for sine and cosine.
    pub fn clamp(self, lo: f64, hi: f64) -> Self {
        Self {
            lo: self.lo.max(lo),
            hi: self.hi.min(hi),
        }
    }
}

/// The outward-rounded hull of four candidate ends. NaN poisons both ends.
fn hull(values: [f64; 4]) -> Interval {
    if values.iter().any(|v| v.is_nan()) {
        return Interval {
            lo: f64::NAN,
            hi: f64::NAN,
        };
    }
    let lo = values.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    Interval {
        lo: lo.next_down(),
        hi: hi.next_up(),
    }
}

impl Add for Interval {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        Self {
            lo: (self.lo + other.lo).next_down(),
            hi: (self.hi + other.hi).next_up(),
        }
    }
}

impl Sub for Interval {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        Self {
            lo: (self.lo - other.hi).next_down(),
            hi: (self.hi - other.lo).next_up(),
        }
    }
}

impl Neg for Interval {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            lo: -self.hi,
            hi: -self.lo,
        }
    }
}

impl Mul for Interval {
    type Output = Self;
    fn mul(self, other: Self) -> Self {
        hull([
            self.lo * other.lo,
            self.lo * other.hi,
            self.hi * other.lo,
            self.hi * other.hi,
        ])
    }
}

impl Mul<f64> for Interval {
    type Output = Self;
    fn mul(self, other: f64) -> Self {
        self * Self::point(other)
    }
}

/// Division by a divisor that must exclude zero; a divisor that does not
/// yields `[NaN, NaN]`, which every caller refuses as non-finite.
impl Div for Interval {
    type Output = Self;
    fn div(self, other: Self) -> Self {
        self.checked_div(other).unwrap_or(Self {
            lo: f64::NAN,
            hi: f64::NAN,
        })
    }
}

/// A vector of three intervals.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IVec(pub [Interval; 3]);

impl IVec {
    pub fn from_f64(v: [f64; 3]) -> Self {
        Self(v.map(Interval::point))
    }

    pub fn is_finite(&self) -> bool {
        self.0.iter().all(|c| c.is_finite())
    }

    pub fn scale(&self, s: Interval) -> Self {
        Self(self.0.map(|c| c * s))
    }

    pub fn dot(&self, other: &Self) -> Interval {
        self.0[0] * other.0[0] + self.0[1] * other.0[1] + self.0[2] * other.0[2]
    }

    pub fn cross(&self, other: &Self) -> Self {
        let (a, b) = (&self.0, &other.0);
        Self([
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ])
    }

    pub fn mid(&self) -> [f64; 3] {
        self.0.map(Interval::mid)
    }

    /// An upper bound on the distance from `p` to every point of the box.
    pub fn reach(&self, p: [f64; 3]) -> f64 {
        norm_upper([
            self.0[0].reach(p[0]),
            self.0[1].reach(p[1]),
            self.0[2].reach(p[2]),
        ])
    }

    /// An upper bound on the distance from `p` to the nearest point of the
    /// box (zero inside it).
    pub fn gap(&self, p: [f64; 3]) -> f64 {
        let gap = |c: Interval, x: f64| ((c.lo - x).next_up()).max((x - c.hi).next_up()).max(0.0);
        norm_upper([
            gap(self.0[0], p[0]),
            gap(self.0[1], p[1]),
            gap(self.0[2], p[2]),
        ])
    }

    /// The largest coordinate magnitude.
    pub fn magnitude(&self) -> f64 {
        self.0.iter().map(|c| c.magnitude()).fold(0.0, f64::max)
    }
}

impl Add for IVec {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        Self([
            self.0[0] + other.0[0],
            self.0[1] + other.0[1],
            self.0[2] + other.0[2],
        ])
    }
}

impl Sub for IVec {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        Self([
            self.0[0] - other.0[0],
            self.0[1] - other.0[1],
            self.0[2] - other.0[2],
        ])
    }
}

/// An upper bound on the Euclidean norm of non-negative components, without
/// squaring anything that could underflow: the components are divided by
/// the largest first, every step is rounded up, and a square that underflows
/// to zero is replaced by the least positive double.
pub fn norm_upper(components: [f64; 3]) -> f64 {
    if components.iter().any(|c| c.is_nan()) {
        return f64::NAN;
    }
    let largest = components
        .iter()
        .copied()
        .fold(0.0_f64, |m, c| m.max(c.abs()));
    if largest == 0.0 || largest.is_infinite() {
        return largest;
    }
    let mut sum = 0.0_f64;
    for c in components {
        let ratio = (c.abs() / largest).next_up();
        sum = (sum + (ratio * ratio).next_up()).next_up();
    }
    (sum.sqrt().next_up() * largest).next_up()
}

/// A sum of non-negative bounds, rounded up.
pub fn add_upper(values: &[f64]) -> f64 {
    values.iter().fold(0.0_f64, |sum, &v| (sum + v).next_up())
}

/// `1/n!` for `n = 0 … 2 TAYLOR_TERMS + 1`, as enclosures.
static INVERSE_FACTORIALS: LazyLock<[Interval; 2 * TAYLOR_TERMS + 2]> = LazyLock::new(|| {
    let mut table = [Interval::ONE; 2 * TAYLOR_TERMS + 2];
    for n in 1..table.len() {
        table[n] = table[n - 1] / Interval::point(n as f64);
    }
    table
});

/// Enclosures of `sin y` and `cos y` for `y` in a narrow interval with
/// `|y| <= 0.8`: the Taylor polynomials through `y²³/23!` and `y²²/22!` by
/// Horner's rule in `y²`, plus the Lagrange remainders `|y|²⁵/25!` and
/// `|y|²⁴/24!` (every derivative of sine and cosine is bounded by one).
fn sin_cos_reduced(y: Interval) -> (Interval, Interval) {
    let inv = &*INVERSE_FACTORIALS;
    let y2 = y.square();
    let mut s = Interval::ZERO;
    let mut c = Interval::ZERO;
    // sin y = y Σ (−1)ⁿ y²ⁿ/(2n+1)!, cos y = Σ (−1)ⁿ y²ⁿ/(2n)!.
    for n in (0..TAYLOR_TERMS).rev() {
        let sign = if n % 2 == 0 { 1.0 } else { -1.0 };
        s = s * y2 + inv[2 * n + 1] * sign;
        c = c * y2 + inv[2 * n] * sign;
    }
    let s = s * y;
    let m = Interval::point(y.magnitude());
    let mut power = Interval::ONE;
    for _ in 0..2 * TAYLOR_TERMS {
        power = power * m;
    }
    let cos_rest = (power * inv[2 * TAYLOR_TERMS]).hi;
    let sin_rest = (power * m * inv[2 * TAYLOR_TERMS + 1]).hi;
    (
        (s + Interval::symmetric(sin_rest)).clamp(-1.0, 1.0),
        (c + Interval::symmetric(cos_rest)).clamp(-1.0, 1.0),
    )
}

/// Enclosures of `sin x` and `cos x` for a double `|x| <= MAX_TRIG_ARGUMENT`,
/// `None` otherwise. The argument is reduced as `x − k π/2` against
/// [`HALF_PI`], so the reduction is itself enclosed.
pub fn sin_cos(x: f64) -> Option<(Interval, Interval)> {
    if x.is_nan() || x.abs() > MAX_TRIG_ARGUMENT {
        return None;
    }
    let k = (x / FRAC_PI_2).round();
    let y = Interval::point(x) - HALF_PI * k;
    if y.magnitude() > 0.8 {
        return None;
    }
    let (s, c) = sin_cos_reduced(y);
    // sin(y + kπ/2), cos(y + kπ/2) by the quadrant k mod 4.
    let quadrant = (k as i64).rem_euclid(4);
    Some(match quadrant {
        0 => (s, c),
        1 => (c, -s),
        2 => (-s, -c),
        _ => (-c, s),
    })
}

/// An upper bound on `sinh ρ` for `0 < ρ <= 1`: the odd Taylor terms
/// through `ρ²³/23!` plus twice the next term, which bounds the tail since
/// consecutive terms fall by a factor of at least 600 there.
pub fn sinh_upper(rho: f64) -> f64 {
    let inv = &*INVERSE_FACTORIALS;
    let r = Interval::point(rho);
    let r2 = r.square();
    let mut sum = Interval::ZERO;
    for n in (0..TAYLOR_TERMS).rev() {
        sum = sum * r2 + inv[2 * n + 1];
    }
    let sum = sum * r;
    let mut power = Interval::ONE;
    for _ in 0..=2 * TAYLOR_TERMS {
        power = power * r;
    }
    (sum + power * inv[2 * TAYLOR_TERMS + 1] * 2.0).hi
}

/// An enclosure of `kπ + π/2` for an integer-valued `k`.
fn odd_half_pi(k: f64) -> Interval {
    HALF_PI * (2.0 * k + 1.0)
}

/// Whether `[lo, hi]` may contain some `π/2 + kπ` (a zero of cosine and an
/// extreme of sine). Conservative: true whenever the interval is wide or an
/// enclosure of such a point meets it.
pub fn may_contain_odd_half_pi(lo: f64, hi: f64) -> bool {
    let width = hi - lo;
    if width.is_nan() || width >= 3.0 {
        return true;
    }
    // A point of [lo, hi] has k in [(lo − π/2)/π, (hi − π/2)/π), a range
    // shorter than one; the estimate below is within one of its floor.
    let estimate = ((lo - FRAC_PI_2) / std::f64::consts::PI).floor();
    (-1..=2).any(|offset| {
        let z = odd_half_pi(estimate + f64::from(offset));
        z.hi >= lo && z.lo <= hi
    })
}

/// A lower bound on `cos² x` over `[lo, hi]`. Without a zero of cosine
/// inside, `|cos|` has no interior minimum, so an end attains it.
pub fn min_cos_squared(lo: f64, hi: f64) -> Option<f64> {
    if may_contain_odd_half_pi(lo, hi) {
        return Some(0.0);
    }
    let (_, a) = sin_cos(lo)?;
    let (_, b) = sin_cos(hi)?;
    Some(a.square().lo.min(b.square().lo).max(0.0))
}

/// An upper bound on `|sin x|` over `[lo, hi]`. Without an odd multiple of
/// `π/2` inside, `|sin|` has no interior maximum, so an end attains it.
pub fn max_abs_sin(lo: f64, hi: f64) -> Option<f64> {
    if may_contain_odd_half_pi(lo, hi) {
        return Some(1.0);
    }
    let (a, _) = sin_cos(lo)?;
    let (b, _) = sin_cos(hi)?;
    Some(a.magnitude().max(b.magnitude()).min(1.0))
}

/// `2^e` for `−1022 <= e <= 1023`, built from its bits (exact).
pub fn pow2(e: i32) -> f64 {
    debug_assert!((-1022..=1023).contains(&e));
    f64::from_bits(((e + 1023) as u64) << 52)
}

/// The exponent `e` with `2^e <= x < 2^(e+1)` for a normal positive `x`.
pub fn exponent(x: f64) -> i32 {
    ((x.to_bits() >> 52) & 0x7ff) as i32 - 1023
}

/// `x · 2^e` as an enclosure: exact (a point) unless the product falls
/// into the subnormal range and rounds, in which case it is widened.
/// Scaling up is exact whenever it does not overflow; scaling down rounds
/// only in the subnormal range, which the round trip detects because
/// scaling back up is then exact.
pub fn scaled(x: f64, e: i32) -> Interval {
    let y = x * pow2(e);
    if y.is_finite() && (y * pow2(-e)).to_bits() == x.to_bits() {
        Interval::point(y)
    } else {
        Interval {
            lo: y.next_down(),
            hi: y.next_up(),
        }
    }
}

/// An upper bound on `x · 2^e` for a non-negative `x`.
pub fn scaled_upper(x: f64, e: i32) -> f64 {
    scaled(x, e).hi
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]

    use super::*;

    /// π/2 to 60 decimals.
    const HALF_PI_DIGITS: &str = "1.570796326794896619231321691639751442098584699687552910487472";

    #[test]
    fn the_half_pi_enclosure_holds() {
        // `{:.60}` prints the exact binary value's expansion (to 60 places).
        let lo = format!("{:.60}", HALF_PI.lo);
        let hi = format!("{:.60}", HALF_PI.hi);
        assert_eq!(HALF_PI.hi, FRAC_PI_2.next_up());
        assert!(lo.as_str() < HALF_PI_DIGITS, "{lo}");
        assert!(hi.as_str() > HALF_PI_DIGITS, "{hi}");
    }

    #[test]
    fn sine_and_cosine_are_enclosed_and_tight() {
        for i in -4000..=4000 {
            let x = f64::from(i) * 0.0157;
            let (s, c) = sin_cos(x).unwrap();
            let (ls, lc) = x.sin_cos();
            // The platform libm is within an ulp or two; the enclosure is
            // a few ulps wide and must contain the true value, so it must
            // come within a few ulps of libm.
            assert!(s.lo - 4e-16 <= ls && ls <= s.hi + 4e-16, "{x} {s:?} {ls}");
            assert!(c.lo - 4e-16 <= lc && lc <= c.hi + 4e-16, "{x} {c:?} {lc}");
            // The reduction's width grows with the quadrant count; the
            // certificate never goes past about 8π + 1.
            let width = if x.abs() <= 30.0 { 2e-14 } else { 6e-14 };
            assert!(
                s.hi - s.lo < width && c.hi - c.lo < width,
                "{x} {s:?} {c:?}"
            );
        }
        // Exact values the enclosures must contain.
        let (s, c) = sin_cos(0.0).unwrap();
        assert!(s.lo <= 0.0 && 0.0 <= s.hi && c.lo <= 1.0 && c.hi >= 1.0);
        assert!(sin_cos(MAX_TRIG_ARGUMENT.next_up()).is_none());
        assert!(sin_cos(f64::NAN).is_none());
    }

    #[test]
    fn sinh_bounds_from_above() {
        for e in 0..=60 {
            let rho = pow2(-e);
            let upper = sinh_upper(rho);
            assert!(upper >= rho.sinh() * (1.0 - 1e-15));
            assert!(upper <= rho.sinh() * (1.0 + 1e-14), "{e}");
        }
    }

    #[test]
    fn odd_half_pi_detection_is_conservative() {
        let half = FRAC_PI_2;
        assert!(may_contain_odd_half_pi(half - 1e-3, half + 1e-3));
        assert!(may_contain_odd_half_pi(half, half));
        assert!(may_contain_odd_half_pi(-half - 1e-9, -half + 1e-9));
        assert!(may_contain_odd_half_pi(7.0 * half - 1e-9, 7.0 * half));
        assert!(!may_contain_odd_half_pi(0.1, 1.5));
        assert!(!may_contain_odd_half_pi(1.6, 4.5));
        assert!(may_contain_odd_half_pi(1.6, 4.7));
        assert!(may_contain_odd_half_pi(0.0, 3.0));
        assert_eq!(min_cos_squared(1.0, 1.2).map(|m| m > 0.13), Some(true));
        assert_eq!(max_abs_sin(-0.5, 0.5).map(|m| m < 0.48), Some(true));
    }

    #[test]
    fn tiny_norms_never_underflow_to_zero() {
        let tiny = f64::from_bits(1);
        assert!(norm_upper([tiny, tiny, 0.0]) >= tiny);
        assert!(norm_upper([3e-300, 4e-300, 0.0]) >= 5e-300);
        assert!(norm_upper([3e-300, 4e-300, 0.0]) <= 5e-300 * (1.0 + 1e-14));
        assert_eq!(norm_upper([0.0; 3]), 0.0);
    }

    #[test]
    fn scaling_is_exact_or_widened() {
        assert_eq!(scaled(3.0, -2), Interval::point(0.75));
        // 2⁻¹⁰⁰⁰ (1 + 2⁻⁵²) scaled by 2⁻⁶⁰ is not a subnormal double.
        let x = pow2(-1000).next_up();
        let sub = scaled(x, -60);
        assert!(sub.lo < sub.hi);
        assert!(sub.lo * pow2(60) <= x && x <= sub.hi * pow2(60));
        // Scaling a subnormal up is exact.
        assert_eq!(
            scaled(f64::from_bits(3), 1000).lo,
            f64::from_bits(3) * pow2(1000)
        );
        let x = pow2(-540);
        assert_eq!(scaled(x, 540), Interval::point(1.0));
        assert_eq!(exponent(x), -540);
        assert_eq!(exponent(1.5), 0);
    }
}
