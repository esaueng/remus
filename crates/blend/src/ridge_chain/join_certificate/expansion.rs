//! Exact sums and products of `f64` values as nonoverlapping expansions
//! (Shewchuk, *Adaptive Precision Floating-Point Arithmetic and Fast Robust
//! Geometric Predicates*, 1997), for [`super::segment_gap`]'s decisions that
//! rounding cannot make.
//!
//! An expansion's value is the exact sum of its components, which are kept
//! nonzero, nonoverlapping and in order of increasing magnitude, so its
//! sign is its last component's. Exact barring overflow and underflow.

use remus_math::vec::Point3;

/// An exact value: the sum of its components.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Expansion(Vec<f64>);

/// `a + b` and its rounding error, exactly.
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let sum = a + b;
    let b_part = sum - a;
    let a_part = sum - b_part;
    (sum, (a - a_part) + (b - b_part))
}

/// `a · b` and its rounding error, exactly (the error by a fused
/// multiply-add).
fn two_product(a: f64, b: f64) -> (f64, f64) {
    let product = a * b;
    (product, a.mul_add(b, -product))
}

impl Expansion {
    /// `a − b`, exactly.
    pub(super) fn difference(a: f64, b: f64) -> Self {
        let (high, low) = two_sum(a, -b);
        Self([low, high].into_iter().filter(|&x| x != 0.0).collect())
    }

    /// `self + other`, exactly.
    pub(super) fn plus(&self, other: &Self) -> Self {
        let mut sum = self.0.clone();
        for &component in &other.0 {
            sum = grow(&sum, component);
        }
        Self(compress(&sum))
    }

    /// `self − other`, exactly.
    pub(super) fn minus(&self, other: &Self) -> Self {
        self.plus(&Self(other.0.iter().map(|&x| -x).collect()))
    }

    /// `self · other`, exactly.
    pub(super) fn times(&self, other: &Self) -> Self {
        let mut product = Vec::new();
        for &component in &other.0 {
            for &part in &scale(&self.0, component) {
                product = grow(&product, part);
            }
        }
        Self(compress(&product))
    }

    /// −1, 0 or 1, the sign of the value.
    pub(super) fn sign(&self) -> i8 {
        match self.0.last() {
            Some(&top) if top > 0.0 => 1,
            Some(_) => -1,
            None => 0,
        }
    }

    /// The value rounded: the components summed from the smallest, within
    /// a few roundings of it.
    pub(super) fn estimate(&self) -> f64 {
        self.0.iter().sum()
    }
}

/// The expansion `e` with `b` added (Grow-Expansion, zero components
/// dropped).
fn grow(e: &[f64], b: f64) -> Vec<f64> {
    let mut grown = Vec::with_capacity(e.len() + 1);
    let mut carry = b;
    for &component in e {
        let (sum, error) = two_sum(carry, component);
        if error != 0.0 {
            grown.push(error);
        }
        carry = sum;
    }
    if carry != 0.0 {
        grown.push(carry);
    }
    grown
}

/// The expansion `e` times `b` (Scale-Expansion, zero components dropped).
fn scale(e: &[f64], b: f64) -> Vec<f64> {
    let mut scaled = Vec::with_capacity(2 * e.len());
    let Some((&first, rest)) = e.split_first() else {
        return scaled;
    };
    let (mut carry, low) = two_product(first, b);
    if low != 0.0 {
        scaled.push(low);
    }
    for &component in rest {
        let (high, low) = two_product(component, b);
        let (sum, error) = two_sum(carry, low);
        if error != 0.0 {
            scaled.push(error);
        }
        let (sum, error) = two_sum(high, sum);
        if error != 0.0 {
            scaled.push(error);
        }
        carry = sum;
    }
    if carry != 0.0 {
        scaled.push(carry);
    }
    scaled
}

/// The same value in as few components as the sums below allow (Compress),
/// which keeps products of sums short.
fn compress(e: &[f64]) -> Vec<f64> {
    if e.len() < 2 {
        return e.to_vec();
    }
    // Top down: gather the large components.
    let mut gathered = Vec::with_capacity(e.len());
    let mut carry = e[e.len() - 1];
    for &component in e[..e.len() - 1].iter().rev() {
        let (sum, error) = two_sum(carry, component);
        if error == 0.0 {
            carry = sum;
        } else {
            gathered.push(sum);
            carry = error;
        }
    }
    gathered.push(carry);
    // `gathered` runs from the largest down; bottom up again.
    let mut compressed = Vec::with_capacity(gathered.len());
    let mut iter = gathered.into_iter().rev();
    let mut carry = iter.next().unwrap_or(0.0);
    for component in iter {
        let (sum, error) = two_sum(component, carry);
        if error != 0.0 {
            compressed.push(error);
        }
        carry = sum;
    }
    if carry != 0.0 {
        compressed.push(carry);
    }
    compressed
}

/// A vector whose coordinates are exact.
#[derive(Debug, Clone)]
pub(super) struct ExactVec([Expansion; 3]);

impl ExactVec {
    /// `to − from`, exactly.
    pub(super) fn between(from: Point3, to: Point3) -> Self {
        Self([0, 1, 2].map(|i| Expansion::difference(to.0[i], from.0[i])))
    }

    pub(super) fn dot(&self, other: &Self) -> Expansion {
        let [a, b, c] = &self.0;
        let [x, y, z] = &other.0;
        a.times(x).plus(&b.times(y)).plus(&c.times(z))
    }

    pub(super) fn cross(&self, other: &Self) -> Self {
        let [a, b, c] = &self.0;
        let [x, y, z] = &other.0;
        Self([
            b.times(z).minus(&c.times(y)),
            c.times(x).minus(&a.times(z)),
            a.times(y).minus(&b.times(x)),
        ])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sums_and_products_keep_what_rounding_loses() {
        let one = Expansion::difference(1.0, 0.0);
        let tiny = Expansion::difference(2.0_f64.powi(-60), 0.0);
        // 1 + 2⁻⁶⁰ − 1 is 2⁻⁶⁰, not 0.
        let back = one.plus(&tiny).minus(&one);
        assert_eq!(back, tiny);
        assert_eq!(back.sign(), 1);
        // (1 + 2⁻⁴⁰)² − 1 − 2⁻³⁹ = 2⁻⁸⁰.
        let near = Expansion::difference(1.0 + 2.0_f64.powi(-40), 0.0);
        let square = near.times(&near);
        let rest = square
            .minus(&one)
            .minus(&Expansion::difference(2.0_f64.powi(-39), 0.0));
        assert_eq!(rest.estimate().to_bits(), 2.0_f64.powi(-80).to_bits());
        assert_eq!(rest.minus(&rest).sign(), 0);
        assert_eq!(one.minus(&square).sign(), -1);
        // The difference of two floats that do not subtract exactly.
        let gap = Expansion::difference(1e16, -1.0);
        assert_eq!(
            gap.minus(&Expansion::difference(1e16, 0.0))
                .estimate()
                .to_bits(),
            1.0_f64.to_bits()
        );
    }
}
