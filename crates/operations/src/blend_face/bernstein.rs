//! Tensor-product Bernstein polynomials on `[0, 1]²` with a companion that
//! bounds their rounding.
//!
//! Every coefficient is carried with the coefficient the same arithmetic
//! gives on the absolute values of its inputs. A product or sum of `k`
//! terms is then within `(k + 2) ε` of that companion of its exact value,
//! so [`Poly::max_abs`] can charge the rounding: the
//! returned extreme is a bound on the exact polynomial's coefficients,
//! which bound the polynomial itself on the whole square (the convex hull
//! property of the Bernstein basis).

/// The unit roundoff, generously doubled for the companion's own rounding.
const ROUND: f64 = 2.0 * f64::EPSILON;

/// A polynomial of degree `(du, dv)` in Bernstein form on `[0, 1]²`.
#[derive(Debug, Clone)]
pub(super) struct Poly {
    du: usize,
    dv: usize,
    /// Coefficients, `(du + 1) × (dv + 1)`, row `i` along `u`.
    coef: Vec<f64>,
    /// The same arithmetic on absolute values.
    abs: Vec<f64>,
    /// Rounding steps a coefficient has been through, for the charge.
    steps: f64,
}

/// `C(n, k)` as a float (exact for every degree used here).
fn choose(n: usize, k: usize) -> f64 {
    let k = k.min(n - k);
    let mut value = 1.0_f64;
    for i in 0..k {
        #[allow(clippy::cast_precision_loss)]
        {
            value = value * (n - i) as f64 / (i + 1) as f64;
        }
    }
    value.round()
}

impl Poly {
    /// A polynomial from exact coefficients (rows along `u`).
    pub(super) fn from_rows(rows: &[Vec<f64>]) -> Self {
        let du = rows.len() - 1;
        let dv = rows[0].len() - 1;
        let coef: Vec<f64> = rows.iter().flatten().copied().collect();
        let abs = coef.iter().map(|c| c.abs()).collect();
        Self {
            du,
            dv,
            coef,
            abs,
            steps: 0.0,
        }
    }

    /// The polynomial `a (1 − s) + b s` in `v`, constant in `u`.
    pub(super) fn linear_v(a: f64, b: f64) -> Self {
        Self::from_rows(&[vec![a, b]])
    }

    /// The constant `value`.
    pub(super) fn constant(value: f64) -> Self {
        Self::from_rows(&[vec![value]])
    }

    fn at(&self, i: usize, j: usize) -> f64 {
        self.coef[i * (self.dv + 1) + j]
    }

    fn abs_at(&self, i: usize, j: usize) -> f64 {
        self.abs[i * (self.dv + 1) + j]
    }

    /// The product, of degree `(du + du', dv + dv')`.
    pub(super) fn mul(&self, other: &Self) -> Self {
        let du = self.du + other.du;
        let dv = self.dv + other.dv;
        let mut coef = vec![0.0; (du + 1) * (dv + 1)];
        let mut abs = vec![0.0; (du + 1) * (dv + 1)];
        for i in 0..=self.du {
            for k in 0..=other.du {
                let cu = choose(self.du, i) * choose(other.du, k) / choose(du, i + k);
                for j in 0..=self.dv {
                    for l in 0..=other.dv {
                        let cv = choose(self.dv, j) * choose(other.dv, l) / choose(dv, j + l);
                        let factor = cu * cv;
                        let at = (i + k) * (dv + 1) + j + l;
                        coef[at] += factor * self.at(i, j) * other.at(k, l);
                        abs[at] += factor * self.abs_at(i, j) * other.abs_at(k, l);
                    }
                }
            }
        }
        #[allow(clippy::cast_precision_loss)]
        let terms = ((self.du + 1) * (self.dv + 1)) as f64;
        Self {
            du,
            dv,
            coef,
            abs,
            steps: self.steps + other.steps + terms + 4.0,
        }
    }

    /// Raise the degree to `(du, dv)` (each at least the current one).
    fn elevated(&self, du: usize, dv: usize) -> Self {
        if du == self.du && dv == self.dv {
            return self.clone();
        }
        let ones = Self::from_rows(&vec![vec![1.0; dv - self.dv + 1]; du - self.du + 1]);
        self.mul(&ones)
    }

    /// `self + scale · other`.
    pub(super) fn add_scaled(&self, other: &Self, scale: f64) -> Self {
        let du = self.du.max(other.du);
        let dv = self.dv.max(other.dv);
        let a = self.elevated(du, dv);
        let b = other.elevated(du, dv);
        let coef = a
            .coef
            .iter()
            .zip(&b.coef)
            .map(|(x, y)| scale.mul_add(*y, *x))
            .collect();
        let abs = a
            .abs
            .iter()
            .zip(&b.abs)
            .map(|(x, y)| scale.abs().mul_add(*y, *x))
            .collect();
        Self {
            du,
            dv,
            coef,
            abs,
            steps: a.steps.max(b.steps) + 2.0,
        }
    }

    /// The rounding charge for a coefficient with companion `abs`.
    fn charge(&self, abs: f64) -> f64 {
        (self.steps + 2.0) * ROUND * abs
    }

    /// An upper bound on `|p|` over the square.
    pub(super) fn max_abs(&self) -> f64 {
        self.coef
            .iter()
            .zip(&self.abs)
            .map(|(c, a)| c.abs() + self.charge(*a))
            .fold(0.0, f64::max)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]
    use super::*;

    /// The Bernstein value at `(u, v)`, by the definition.
    fn value(p: &Poly, u: f64, v: f64) -> f64 {
        let mut sum = 0.0;
        for i in 0..=p.du {
            for j in 0..=p.dv {
                #[allow(clippy::cast_possible_wrap, clippy::cast_possible_truncation)]
                let bu = choose(p.du, i) * u.powi(i as i32) * (1.0 - u).powi((p.du - i) as i32);
                #[allow(clippy::cast_possible_wrap, clippy::cast_possible_truncation)]
                let bv = choose(p.dv, j) * v.powi(j as i32) * (1.0 - v).powi((p.dv - j) as i32);
                sum += p.at(i, j) * bu * bv;
            }
        }
        sum
    }

    #[test]
    fn products_and_sums_match_pointwise_values() {
        let a = Poly::from_rows(&[vec![1.0, -2.0], vec![0.5, 3.0], vec![-1.0, 0.25]]);
        let b = Poly::from_rows(&[vec![2.0, 1.0, -0.5], vec![0.0, 4.0, 1.5]]);
        let ab = a.mul(&b);
        let sum = ab.add_scaled(&a, -3.0);
        for &(u, v) in &[(0.0, 0.0), (0.3, 0.7), (1.0, 0.2), (0.55, 1.0)] {
            let expect = value(&a, u, v) * value(&b, u, v);
            assert!((value(&ab, u, v) - expect).abs() < 1e-12);
            let expect = expect - 3.0 * value(&a, u, v);
            assert!((value(&sum, u, v) - expect).abs() < 1e-12);
            assert!(value(&sum, u, v).abs() <= sum.max_abs() + 1e-15);
        }
    }

    #[test]
    fn a_linear_polynomial_in_v_is_its_endpoints() {
        let p = Poly::linear_v(2.0, -1.0).mul(&Poly::constant(1.0));
        assert!((value(&p, 0.4, 0.0) - 2.0).abs() < 1e-15);
        assert!((value(&p, 0.4, 1.0) + 1.0).abs() < 1e-15);
        assert!(p.max_abs() >= 2.0);
    }
}
