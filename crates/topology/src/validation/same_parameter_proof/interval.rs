//! Outward-rounded intervals and the Taylor expansions built on them.
//!
//! An [`Interval`] encloses the exact result of the arithmetic it stands
//! for, so a bound read off one holds without a separate roundoff estimate.
//! A [`Taylor`] holds the normalized derivatives `f^(k) / k!` of a function
//! over an interval of its argument.

/// Expansions carry the value and `ORDER` normalized derivatives.
pub(super) const ORDER: usize = 7;

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Interval {
    pub(super) lo: f64,
    pub(super) hi: f64,
}

impl Interval {
    pub(super) const ZERO: Self = Self { lo: 0.0, hi: 0.0 };

    pub(super) const fn point(value: f64) -> Self {
        Self {
            lo: value,
            hi: value,
        }
    }

    pub(super) const fn between(a: f64, b: f64) -> Self {
        Self {
            lo: a.min(b),
            hi: a.max(b),
        }
    }

    /// The enclosure of a value a library function returned as `value`: its
    /// error is far below four units in the last place.
    fn computed(value: f64) -> Self {
        let error = 4.0 * f64::EPSILON * value.abs() + f64::MIN_POSITIVE;
        Self {
            lo: value - error,
            hi: value + error,
        }
    }

    fn is_zero(self) -> bool {
        self.lo == 0.0 && self.hi == 0.0
    }

    pub(super) fn is_finite(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite() && self.lo <= self.hi
    }

    pub(super) fn middle(self) -> f64 {
        f64::midpoint(self.lo, self.hi)
    }

    /// A bound on the distance of any member from [`Self::middle`].
    pub(super) fn radius(self) -> f64 {
        let middle = self.middle();
        (self.hi - middle).max(middle - self.lo).next_up()
    }

    /// The largest absolute value of a member.
    pub(super) fn most(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }

    /// The smallest absolute value of a member.
    pub(super) fn least(self) -> f64 {
        if self.lo > 0.0 {
            self.lo
        } else if self.hi < 0.0 {
            -self.hi
        } else {
            0.0
        }
    }

    // Exact zeros stay exact: most coefficients of a polynomial's expansion
    // are zero, and rounding them outward would only breed subnormals.

    pub(super) fn plus(self, other: Self) -> Self {
        if self.is_zero() {
            return other;
        }
        if other.is_zero() {
            return self;
        }
        Self {
            lo: (self.lo + other.lo).next_down(),
            hi: (self.hi + other.hi).next_up(),
        }
    }

    pub(super) fn minus(self, other: Self) -> Self {
        self.plus(Self {
            lo: -other.hi,
            hi: -other.lo,
        })
    }

    pub(super) fn times(self, other: Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::ZERO;
        }
        let products = [
            self.lo * other.lo,
            self.lo * other.hi,
            self.hi * other.lo,
            self.hi * other.hi,
        ];
        // A NaN has to survive: `min` and `max` would drop it.
        if products.iter().any(|product| product.is_nan()) {
            return Self::point(f64::NAN);
        }
        let [a, b, c, d] = products;
        Self {
            lo: a.min(b).min(c.min(d)).next_down(),
            hi: a.max(b).max(c.max(d)).next_up(),
        }
    }

    /// `1 / self`; everything once zero is a member.
    fn inverse(self) -> Self {
        if self.lo > 0.0 || self.hi < 0.0 {
            Self {
                lo: (1.0 / self.hi).next_down(),
                hi: (1.0 / self.lo).next_up(),
            }
        } else {
            Self {
                lo: f64::NEG_INFINITY,
                hi: f64::INFINITY,
            }
        }
    }

    /// Enclosures of the sine and the cosine: neither changes faster than
    /// its argument.
    fn sin_cos(self) -> (Self, Self) {
        let (sin, cos) = self.middle().sin_cos();
        let reach = self.radius();
        let around = |value: f64| {
            let value = Self::computed(value);
            Self {
                lo: (value.lo - reach).next_down().max(-1.0),
                hi: (value.hi + reach).next_up().min(1.0),
            }
        };
        (around(sin), around(cos))
    }

    /// Enclosures of the hyperbolic sine and cosine.
    fn sinh_cosh(self) -> (Self, Self) {
        let sinh = Self {
            lo: Self::computed(self.lo.sinh()).lo,
            hi: Self::computed(self.hi.sinh()).hi,
        };
        let cosh = Self {
            lo: Self::computed(self.least().cosh()).lo,
            hi: Self::computed(self.most().cosh()).hi,
        };
        (sinh, cosh)
    }
}

/// A function's value and normalized derivatives, in that order.
#[derive(Clone, Copy, Debug)]
pub(super) struct Taylor(pub(super) [Interval; ORDER + 1]);

impl Taylor {
    pub(super) const ZERO: Self = Self([Interval::ZERO; ORDER + 1]);

    pub(super) const fn constant(value: Interval) -> Self {
        let mut terms = [Interval::ZERO; ORDER + 1];
        terms[0] = value;
        Self(terms)
    }

    /// The function `argument * slope + at` over `argument`.
    pub(super) fn affine(argument: Interval, slope: Interval, at: f64) -> Self {
        let mut terms = [Interval::ZERO; ORDER + 1];
        terms[0] = argument.times(slope).plus(Interval::point(at));
        terms[1] = slope;
        Self(terms)
    }

    pub(super) fn plus(self, other: Self) -> Self {
        Self(std::array::from_fn(|k| self.0[k].plus(other.0[k])))
    }

    pub(super) fn minus(self, other: Self) -> Self {
        Self(std::array::from_fn(|k| self.0[k].minus(other.0[k])))
    }

    pub(super) fn scaled(self, by: Interval) -> Self {
        Self(self.0.map(|term| term.times(by)))
    }

    pub(super) fn times(self, other: Self) -> Self {
        Self(std::array::from_fn(|k| {
            (0..=k).fold(Interval::ZERO, |sum, j| {
                sum.plus(self.0[j].times(other.0[k - j]))
            })
        }))
    }

    pub(super) fn over(self, other: Self) -> Self {
        let inverse = other.0[0].inverse();
        let mut terms = [Interval::ZERO; ORDER + 1];
        for k in 0..=ORDER {
            let known = (1..=k).fold(Interval::ZERO, |sum, j| {
                sum.plus(other.0[j].times(terms[k - j]))
            });
            terms[k] = self.0[k].minus(known).times(inverse);
        }
        Self(terms)
    }

    /// The solution of `s' = c x'`, `c' = sign s x'` with the given values.
    fn oscillator(self, (s, c): (Interval, Interval), sign: f64) -> (Self, Self) {
        let mut first = [Interval::ZERO; ORDER + 1];
        let mut second = [Interval::ZERO; ORDER + 1];
        (first[0], second[0]) = (s, c);
        for k in 1..=ORDER {
            let (mut to_first, mut to_second) = (Interval::ZERO, Interval::ZERO);
            for j in 1..=k {
                #[allow(clippy::cast_precision_loss)] // At most ORDER.
                let rate = self.0[j].times(Interval::point(j as f64));
                to_first = to_first.plus(rate.times(second[k - j]));
                to_second = to_second.plus(rate.times(first[k - j]));
            }
            #[allow(clippy::cast_precision_loss)] // At most ORDER.
            let part = Interval::point(k as f64).inverse();
            first[k] = to_first.times(part);
            second[k] = to_second.times(part).times(Interval::point(sign));
        }
        (Self(first), Self(second))
    }

    pub(super) fn sin_cos(self) -> (Self, Self) {
        self.oscillator(self.0[0].sin_cos(), -1.0)
    }

    pub(super) fn sinh_cosh(self) -> (Self, Self) {
        self.oscillator(self.0[0].sinh_cosh(), 1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn holds(interval: Interval, value: f64) -> bool {
        interval.lo <= value && value <= interval.hi
    }

    fn members(interval: Interval) -> impl Iterator<Item = f64> {
        (0..=8).map(move |k| (interval.hi - interval.lo).mul_add(f64::from(k) / 8.0, interval.lo))
    }

    const SAMPLES: [Interval; 7] = [
        Interval { lo: -2.5, hi: -0.7 },
        Interval { lo: -0.3, hi: 0.9 },
        Interval { lo: 0.0, hi: 0.4 },
        Interval { lo: 1.1, hi: 1.1 },
        Interval { lo: 0.6, hi: 3.0 },
        Interval { lo: 6.0, hi: 14.0 },
        Interval::ZERO,
    ];

    /// No result of the exact operation on two members falls outside.
    #[test]
    fn an_operation_encloses_its_result_for_every_pair_of_members() {
        for a in SAMPLES {
            for b in SAMPLES {
                for x in members(a) {
                    for y in members(b) {
                        assert!(holds(a.plus(b), x + y), "{x} + {y}");
                        assert!(holds(a.minus(b), x - y), "{x} - {y}");
                        assert!(holds(a.times(b), x * y), "{x} * {y}");
                    }
                }
            }
            for x in members(a) {
                assert!(holds(a.inverse(), 1.0 / x), "1 / {x}");
                assert!(a.least() <= x.abs() && x.abs() <= a.most());
                assert!((x - a.middle()).abs() <= a.radius());
                let ((sin, cos), (sinh, cosh)) = (a.sin_cos(), a.sinh_cosh());
                assert!(holds(sin, x.sin()) && holds(cos, x.cos()), "{x}");
                assert!(sin.most() <= 1.0 && cos.most() <= 1.0);
                assert!(holds(sinh, x.sinh()) && holds(cosh, x.cosh()), "{x}");
            }
        }
    }

    /// Rounding goes outward: one step past the nearest value either way.
    #[test]
    fn a_rounded_result_keeps_the_exact_one_inside() {
        let tenth = Interval::point(0.1);
        let sum = tenth.plus(Interval::point(0.2));
        assert!(sum.lo < 0.1 + 0.2 && 0.1 + 0.2 < sum.hi);
        let product = tenth.times(tenth);
        assert!(product.lo < 0.1 * 0.1 && 0.1 * 0.1 < product.hi);
        // Sums with zero and products by it are exact.
        assert_eq!(tenth.plus(Interval::ZERO), tenth);
        assert_eq!(tenth.times(Interval::ZERO), Interval::ZERO);
    }

    #[test]
    fn what_is_not_finite_stays_so() {
        let all = Interval::between(-1.0, 1.0).inverse();
        assert!(!all.is_finite());
        assert!(!all.times(Interval::between(0.0, 1.0)).is_finite());
        assert!(
            !Interval::point(f64::NAN)
                .plus(Interval::point(1.0))
                .is_finite()
        );
    }

    /// `argument * slope + at` over the interval, as the argument of `f`,
    /// whose normalized derivatives by the argument `exact` gives.
    fn assert_expands(
        name: &str,
        f: impl Fn(Taylor) -> Taylor,
        exact: impl Fn(f64) -> [f64; ORDER + 1],
    ) {
        let (slope, at) = (1.7, 0.2);
        for argument in [
            Interval::point(0.4),
            Interval::between(0.1, 0.35),
            Interval::between(0.8, 1.3),
        ] {
            let terms = f(Taylor::affine(argument, Interval::point(slope), at));
            for x in members(argument) {
                let mut chain = 1.0;
                for (k, value) in exact(slope.mul_add(x, at)).into_iter().enumerate() {
                    let (term, value) = (terms.0[k], value * chain);
                    chain *= slope;
                    // The reference value rounds too.
                    let slack = 1e-14 * value.abs().max(1.0);
                    assert!(
                        term.lo <= value + slack && value - slack <= term.hi,
                        "{name}, term {k} at {x}: {value} outside {term:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn an_expansion_encloses_the_derivatives_over_its_interval() {
        let factorials = [1.0, 1.0, 2.0, 6.0, 24.0, 120.0, 720.0, 5040.0];
        let over = |cycle: [f64; 4]| -> [f64; ORDER + 1] {
            std::array::from_fn(|k| cycle[k % 4] / factorials[k])
        };
        assert_expands(
            "sin",
            |t| t.sin_cos().0,
            |x| over([x.sin(), x.cos(), -x.sin(), -x.cos()]),
        );
        assert_expands(
            "cos",
            |t| t.sin_cos().1,
            |x| over([x.cos(), -x.sin(), -x.cos(), x.sin()]),
        );
        assert_expands(
            "sinh",
            |t| t.sinh_cosh().0,
            |x| over([x.sinh(), x.cosh(), x.sinh(), x.cosh()]),
        );
        assert_expands(
            "cosh",
            |t| t.sinh_cosh().1,
            |x| over([x.cosh(), x.sinh(), x.cosh(), x.sinh()]),
        );
        // x^3 / (1 + x) = x^2 - x + 1 - 1 / (1 + x)
        let one = Taylor::constant(Interval::point(1.0));
        assert_expands(
            "quotient",
            |t| t.times(t).times(t).over(one.plus(t)),
            |x| {
                let pole = |k: i32| (1.0 + x).powi(-k - 1) * if k % 2 == 0 { 1.0 } else { -1.0 };
                let smooth = [x * x - x + 1.0, 2.0 * x - 1.0, 1.0];
                std::array::from_fn(|k| {
                    smooth.get(k).copied().unwrap_or(0.0) - pole(i32::try_from(k).unwrap_or(0))
                })
            },
        );
    }
}
