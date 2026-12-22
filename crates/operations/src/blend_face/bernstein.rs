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

/// The same degree pairs recur across every patch of the band. Cache only
/// the small products, independent of the surface or its coefficients.
/// Larger degrees keep the original calculation and allocation bounds.
fn product_weights(a: usize, b: usize) -> impl Fn(usize, usize) -> f64 {
    use std::sync::OnceLock;
    const N: usize = 17;
    static TABLE: [[OnceLock<Vec<f64>>; N]; N] = [const { [const { OnceLock::new() }; N] }; N];
    let weight = move |i, j| choose(a, i) * choose(b, j) / choose(a + b, i + j);
    let cached = TABLE.get(a).and_then(|row| row.get(b)).map(|slot| {
        slot.get_or_init(|| {
            (0..=a)
                .flat_map(|i| (0..=b).map(move |j| weight(i, j)))
                .collect()
        })
    });
    move |i, j| cached.map_or_else(|| weight(i, j), |table| table[i * (b + 1) + j])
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
        let u_weight = product_weights(self.du, other.du);
        let v_weight = product_weights(self.dv, other.dv);
        for i in 0..=self.du {
            for k in 0..=other.du {
                let cu = u_weight(i, k);
                for j in 0..=self.dv {
                    for l in 0..=other.dv {
                        let cv = v_weight(j, l);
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
        let mut a = self.elevated(du, dv);
        let elevated;
        let b = if (other.du, other.dv) == (du, dv) {
            other
        } else {
            elevated = other.elevated(du, dv);
            &elevated
        };
        // Multiplication by ±1 is exact. Avoid a software FMA on wasm
        // for these sums, retaining a fused rounding for every other scale.
        let add = |x: &mut [f64], y: &[f64], factor: f64| {
            for (x, y) in x.iter_mut().zip(y) {
                *x = if factor.abs().to_bits() == 1.0_f64.to_bits() {
                    factor * *y + *x
                } else {
                    factor.mul_add(*y, *x)
                };
            }
        };
        add(&mut a.coef, &b.coef, scale);
        add(&mut a.abs, &b.abs, scale.abs());
        a.steps = a.steps.max(b.steps) + 2.0;
        a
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

impl Poly {
    /// A lower bound on `p` over the square.
    pub(super) fn min_value(&self) -> f64 {
        self.coef
            .iter()
            .zip(&self.abs)
            .map(|(c, a)| c - self.charge(*a))
            .fold(f64::INFINITY, f64::min)
    }

    /// An upper bound on `p` over the square.
    pub(super) fn max_value(&self) -> f64 {
        self.coef
            .iter()
            .zip(&self.abs)
            .map(|(c, a)| c + self.charge(*a))
            .fold(f64::NEG_INFINITY, f64::max)
    }

    /// The least upper bound of `p` at a corner of the square: where it is
    /// negative, `p` is negative at that corner (a corner coefficient is the
    /// polynomial's value there).
    pub(super) fn least_corner_upper(&self) -> f64 {
        let (du, dv) = (self.du, self.dv);
        [(0, 0), (0, dv), (du, 0), (du, dv)]
            .into_iter()
            .map(|(i, j)| self.at(i, j) + self.charge(self.abs_at(i, j)))
            .fold(f64::INFINITY, f64::min)
    }

    /// The side `u = 0` (or `u = 1` when `last`), a polynomial in `v`.
    pub(super) fn edge(&self, last: bool) -> Self {
        let i = if last { self.du } else { 0 };
        let row = i * (self.dv + 1)..(i + 1) * (self.dv + 1);
        Self {
            du: 0,
            dv: self.dv,
            coef: self.coef[row.clone()].to_vec(),
            abs: self.abs[row].to_vec(),
            steps: self.steps,
        }
    }

    /// The derivative along `u` (`along_u`) or `v`: the hodograph, one
    /// degree lower (zero for a constant).
    pub(super) fn derivative(&self, along_u: bool) -> Self {
        let (du, dv) = (self.du, self.dv);
        let degree = if along_u { du } else { dv };
        if degree == 0 {
            return Self::constant(0.0);
        }
        let (ru, rv) = if along_u { (du - 1, dv) } else { (du, dv - 1) };
        let mut coef = Vec::with_capacity((ru + 1) * (rv + 1));
        let mut abs = Vec::with_capacity(coef.capacity());
        #[allow(clippy::cast_precision_loss)]
        let n = degree as f64;
        for i in 0..=ru {
            for j in 0..=rv {
                let (i1, j1) = if along_u { (i + 1, j) } else { (i, j + 1) };
                coef.push(n * (self.at(i1, j1) - self.at(i, j)));
                abs.push(n * (self.abs_at(i1, j1) + self.abs_at(i, j)));
            }
        }
        Self {
            du: ru,
            dv: rv,
            coef,
            abs,
            steps: self.steps + 2.0,
        }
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
    fn cached_and_uncached_weights_match_the_direct_product_bit_for_bit() {
        for a in 0..=18 {
            for b in 0..=18 {
                let weight = product_weights(a, b);
                for i in 0..=a {
                    for j in 0..=b {
                        let direct = choose(a, i) * choose(b, j) / choose(a + b, i + j);
                        assert_eq!(weight(i, j).to_bits(), direct.to_bits());
                    }
                }
            }
        }
    }

    #[test]
    fn scaled_sums_keep_the_fused_coefficients_and_rounding_charges() {
        let small = Poly::from_rows(&[vec![0.0, -0.0], vec![1.0, -1.0]]);
        let large = Poly::from_rows(&[
            vec![-0.0, 0.0],
            vec![1.0_f64.next_up(), -1.0_f64.next_up()],
            vec![1.0_f64.next_down(), -1.0_f64.next_down()],
        ]);
        for (a, b) in [(&small, &large), (&large, &small), (&large, &large)] {
            let left = a.elevated(2, 1);
            let right = b.elevated(2, 1);
            for scale in [1.0, -1.0, 1.0_f64.next_up(), -1.0_f64.next_down()] {
                let sum = a.add_scaled(b, scale);
                for i in 0..left.coef.len() {
                    assert_eq!(
                        sum.coef[i].to_bits(),
                        scale.mul_add(right.coef[i], left.coef[i]).to_bits()
                    );
                    assert_eq!(
                        sum.abs[i].to_bits(),
                        scale.abs().mul_add(right.abs[i], left.abs[i]).to_bits()
                    );
                }
                assert_eq!(
                    sum.steps.to_bits(),
                    (left.steps.max(right.steps) + 2.0).to_bits()
                );
            }
        }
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
    fn edges_derivatives_and_bounds_match_pointwise_values() {
        let p = Poly::from_rows(&[
            vec![1.0, -2.0, 0.5],
            vec![0.5, 3.0, -1.0],
            vec![-1.0, 0.25, 2.0],
        ]);
        let h = 1e-6;
        for &(u, v) in &[(0.2, 0.3), (0.7, 0.9), (0.5, 0.1)] {
            let du = (value(&p, u + h, v) - value(&p, u - h, v)) / (2.0 * h);
            let dv = (value(&p, u, v + h) - value(&p, u, v - h)) / (2.0 * h);
            assert!((value(&p.derivative(true), u, v) - du).abs() < 1e-6);
            assert!((value(&p.derivative(false), u, v) - dv).abs() < 1e-6);
            assert!(value(&p, u, v) >= p.min_value());
        }
        for &v in &[0.0, 0.4, 1.0] {
            assert!((value(&p.edge(false), 0.3, v) - value(&p, 0.0, v)).abs() < 1e-14);
            assert!((value(&p.edge(true), 0.3, v) - value(&p, 1.0, v)).abs() < 1e-14);
        }
        assert!(p.least_corner_upper() >= -1.0 && p.least_corner_upper() < -0.99);
        assert!(value(&Poly::constant(4.0).derivative(false), 0.5, 0.5).abs() < 1e-300);
    }

    #[test]
    fn a_linear_polynomial_in_v_is_its_endpoints() {
        let p = Poly::linear_v(2.0, -1.0).mul(&Poly::constant(1.0));
        assert!((value(&p, 0.4, 0.0) - 2.0).abs() < 1e-15);
        assert!((value(&p, 0.4, 1.0) + 1.0).abs() < 1e-15);
        assert!(p.max_abs() >= 2.0);
    }
}
