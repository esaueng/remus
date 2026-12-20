//! Exact rational charts for the support gradient in docs/design/fillet-setback.md.

pub(super) mod g2;

use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};

use crate::OperationsError;

/// Bernstein coefficients multiplied by the two binomial factors. Products
/// are then ordinary convolutions. The only sums below have equal bidegrees.
struct Net(Vec<Vec<f64>>);

impl Net {
    fn product(&self, other: &Self) -> Self {
        let mut out = vec![
            vec![0.; self.0[0].len() + other.0[0].len() - 1];
            self.0.len() + other.0.len() - 1
        ];
        for (i, row) in self.0.iter().enumerate() {
            for (j, x) in row.iter().enumerate() {
                for (k, rhs) in other.0.iter().enumerate() {
                    for (l, y) in rhs.iter().enumerate() {
                        out[i + k][j + l] += x * y;
                    }
                }
            }
        }
        Self(out)
    }

    fn square(&self) -> Self {
        self.product(self)
    }

    fn add_scaled(&self, other: &Self, scale: f64) -> Self {
        debug_assert_eq!(self.0.len(), other.0.len());
        debug_assert_eq!(self.0[0].len(), other.0[0].len());
        let mut sum = self.0.clone();
        for (row, rhs) in sum.iter_mut().zip(&other.0) {
            for (x, y) in row.iter_mut().zip(rhs) {
                *x += scale * y;
            }
        }
        Self(sum)
    }

    // In the two triangular charts the first row vanishes. Cancelling
    // one power of u exposes a full side on the support plane.
    fn cancel_u(mut self) -> Self {
        debug_assert!(self.0[0].iter().all(|&x| x == 0.0));
        self.0.remove(0);
        self
    }
}

fn binomials(n: usize) -> Vec<f64> {
    let mut row = vec![1.];
    for k in 1..=n {
        row.push(row[k - 1] * (n + 1 - k) as f64 / k as f64);
    }
    row
}

fn knots(degree: usize) -> Vec<f64> {
    let mut knots = vec![0.; degree + 1];
    knots.resize(2 * (degree + 1), 1.);
    knots
}

/// Corners [00, 01, 10, 11] in the half-angle square. The two cuts
/// run from (1/2,0) to (1,1/3) and from (1/2,1) to (1,2/3).
pub(super) fn charts() -> [Chart; 4] {
    use Side::{Flat, Inside, Round};
    [
        Chart {
            sides: [Flat(0), Round(2), Inside, Round(1)],
            a: [0., 0., 0.5, 0.5],
            b: [0., 1., 0., 1.],
            pole: false,
        },
        Chart {
            sides: [Inside, Inside, Round(0), Inside],
            a: [0.5, 0.5, 1., 1.],
            b: [0., 1., 1. / 3., 2. / 3.],
            pole: false,
        },
        Chart {
            sides: [Flat(1), Round(2), Inside, Round(0)],
            a: [1., 1., 0.5, 1.],
            b: [0., 0., 0., 1. / 3.],
            pole: true,
        },
        Chart {
            sides: [Flat(2), Round(1), Inside, Round(0)],
            a: [1., 1., 0.5, 1.],
            b: [1., 1., 1., 2. / 3.],
            pole: true,
        },
    ]
}

pub(super) enum Side {
    Flat(usize),
    Round(usize),
    Inside,
}

pub(super) struct Chart {
    /// Sides u=0, v=0, u=1, v=1, in that order.
    pub(super) sides: [Side; 4],
    a: [f64; 4],
    b: [f64; 4],
    pole: bool,
}

impl Chart {
    pub(super) fn surface(
        &self,
        origin: Point3,
        axes: [Vec3; 3],
        radius: f64,
        setback: f64,
    ) -> Result<NurbsSurface, OperationsError> {
        let (ca, sa, wa) = half_angle(self.a);
        let (cb, sb, wb) = half_angle(self.b);
        let n = [ca.product(&wb), sa.product(&cb), sa.product(&sb)];
        let w = wa.product(&wb);
        // t_i proportional to n_j n_k. Cancel sin A everywhere first.
        let mut ratios = [
            sa.product(&cb).product(&sb),
            n[0].product(&sb),
            n[0].product(&cb),
        ];
        if self.pole {
            ratios = ratios.map(Net::cancel_u);
        }
        let sum_sq = ratios[0]
            .add_scaled(&ratios[1], 1.)
            .add_scaled(&ratios[2], 1.)
            .square();
        let denom = w.product(&sum_sq);
        let xyz: [Net; 3] = std::array::from_fn(|i| {
            w.add_scaled(&n[i], -1.)
                .product(&sum_sq)
                .add_scaled(&w.product(&ratios[i].square()), (setback - radius) / radius)
        });
        rational_surface(origin, |_, _| axes, radius, &xyz, &denom)
    }
}

fn rational_surface(
    origin: Point3,
    axes_at: impl Fn(bool, bool) -> [Vec3; 3],
    radius: f64,
    xyz: &[Net; 3],
    denom: &Net,
) -> Result<NurbsSurface, OperationsError> {
    let du = denom.0.len() - 1;
    let dv = denom.0[0].len() - 1;
    let bu = binomials(du);
    let bv = binomials(dv);
    let mut points = vec![vec![origin; dv + 1]; du + 1];
    let mut weights = denom.0.clone();
    for (i, row) in weights.iter_mut().enumerate() {
        for (j, weight) in row.iter_mut().enumerate() {
            let axes = axes_at(i == du, j == dv);
            let offset = |k: usize| axes[k] * (radius * (xyz[k].0[i][j] / *weight));
            points[i][j] = origin + (offset(0) + offset(1) + offset(2));
            *weight /= bu[i] * bv[j];
        }
    }
    Ok(NurbsSurface::new(
        du,
        dv,
        knots(du),
        knots(dv),
        points,
        weights,
    )?)
}

/// Homogeneous cosine, sine and denominator for twice the arctangent
/// of a bilinear parameter. Drop any constant direction before products.
#[allow(clippy::float_cmp)] // Exact repeated constants in the chart definitions.
fn half_angle([p, q, r, s]: [f64; 4]) -> (Net, Net, Net) {
    let rows = if p == r && q == s { 1 } else { 2 };
    let cols = if p == q && r == s { 1 } else { 2 };
    let unit = Net(vec![vec![1.; cols]; rows]);
    let mut t = vec![vec![p, q], vec![r, s]];
    t.truncate(rows);
    for row in &mut t {
        row.truncate(cols);
    }
    let t = Net(t);
    let one = unit.square();
    let sq = t.square();
    let linear = unit.product(&t);
    (
        one.add_scaled(&sq, -1.),
        linear.add_scaled(&linear, 1.),
        one.add_scaled(&sq, 1.),
    )
}
