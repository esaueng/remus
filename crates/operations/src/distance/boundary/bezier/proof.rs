//! Bounds over the entire closed parameter square. All subdivision is on
//! homogeneous Bernstein coefficients, with outward rounding.

use super::{NurbsCurve, NurbsSurface, Point3, Vec3};

#[derive(Clone, Copy)]
struct Range(f64, f64);

impl Range {
    fn exact(x: f64) -> Self {
        Self(x, x)
    }

    fn hull(self, b: Self) -> Self {
        Self(self.0.min(b.0), self.1.max(b.1))
    }

    fn half_sum(self, b: Self) -> Self {
        Self(
            ((self.0 + b.0) * 0.5).next_down(),
            ((self.1 + b.1) * 0.5).next_up(),
        )
    }

    fn over(self, w: Self) -> Self {
        self * Self(w.1.recip().next_down(), w.0.recip().next_up())
    }

    fn abs_min(self) -> f64 {
        self.0.max(-self.1).max(0.)
    }
}

impl std::ops::Add for Range {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self((self.0 + b.0).next_down(), (self.1 + b.1).next_up())
    }
}

impl std::ops::Sub for Range {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self((self.0 - b.1).next_down(), (self.1 - b.0).next_up())
    }
}

impl std::ops::Mul for Range {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let p = [self.0 * b.0, self.0 * b.1, self.1 * b.0, self.1 * b.1];
        Self(
            p.into_iter().fold(f64::INFINITY, f64::min).next_down(),
            p.into_iter().fold(f64::NEG_INFINITY, f64::max).next_up(),
        )
    }
}

type Pole = [Range; 4];
type Vector = [Range; 3];
fn dot(x: Vector, y: Vector) -> Range {
    x[0] * y[0] + x[1] * y[1] + x[2] * y[2]
}

#[derive(Clone)]
pub(in super::super) struct Net {
    poles: Vec<Pole>,
    size: [usize; 2],
    origin: Point3,
}

impl Net {
    pub(super) fn new(s: &NurbsSurface) -> Self {
        Self::from_poles(
            s.control_points()[0][0],
            [s.degree_u() + 1, s.degree_v() + 1],
            s.control_points()
                .iter()
                .flatten()
                .zip(s.weights().iter().flatten()),
        )
    }

    pub(super) fn curve(c: &NurbsCurve) -> Self {
        Self::from_poles(
            c.control_points()[0],
            [c.degree() + 1, 1],
            c.control_points().iter().zip(c.weights()),
        )
    }

    fn from_poles<'a>(
        origin: Point3,
        size: [usize; 2],
        input: impl Iterator<Item = (&'a Point3, &'a f64)>,
    ) -> Self {
        let poles = input
            .map(|(p, &w)| {
                let w = Range::exact(w);
                let xyz: Vector =
                    std::array::from_fn(|i| (Range::exact(p.0[i]) - Range::exact(origin.0[i])) * w);
                [xyz[0], xyz[1], xyz[2], w]
            })
            .collect();
        Self {
            poles,
            size,
            origin,
        }
    }

    fn split(&self, axis: usize) -> [Self; 2] {
        let mut left = self.clone();
        let mut right = self.clone();
        let stride = if axis == 0 { self.size[1] } else { 1 };
        let last = self.size[axis] - 1;
        for k in 0..self.size[1 - axis] {
            let base = if axis == 0 { k } else { k * self.size[1] };
            let at = |i: usize| base + i * stride;
            for d in 1..=last {
                for i in 0..=last - d {
                    let a = right.poles[at(i)];
                    let b = right.poles[at(i + 1)];
                    right.poles[at(i)] = std::array::from_fn(|j| a[j].half_sum(b[j]));
                }
                left.poles[at(d)] = right.poles[base];
            }
        }
        [left, right]
    }

    fn difference(&self, axis: usize) -> Self {
        let mut size = self.size;
        if size[axis] == 1 {
            return Self {
                size,
                origin: self.origin,
                poles: vec![[Range::exact(0.); 4]; self.poles.len()],
            };
        }
        size[axis] -= 1;
        let stride = if axis == 0 { self.size[1] } else { 1 };
        let mut poles = Vec::with_capacity(size[0] * size[1]);
        for i in 0..size[0] {
            for j in 0..size[1] {
                let k = i * self.size[1] + j;
                poles.push(std::array::from_fn(|r| {
                    (self.poles[k + stride][r] - self.poles[k][r]) * Range::exact(size[axis] as f64)
                }));
            }
        }
        Self {
            poles,
            size,
            origin: self.origin,
        }
    }

    fn hull(&self) -> Pole {
        self.poles.iter().fold(self.poles[0], |h, p| {
            std::array::from_fn(|i| h[i].hull(p[i]))
        })
    }

    fn position(&self) -> Vector {
        let xyz = |p: &Pole| -> Vector { std::array::from_fn(|i| p[i].over(p[3])) };
        self.poles
            .iter()
            .map(xyz)
            .fold(xyz(&self.poles[0]), |h, p| {
                std::array::from_fn(|i| h[i].hull(p[i]))
            })
    }

    fn residual(&self, p: Point3) -> Vector {
        let x = self.position();
        std::array::from_fn(|i| x[i] - (Range::exact(p.0[i]) - Range::exact(self.origin.0[i])))
    }

    pub(super) fn outside(&self, p: Point3, limit: f64) -> bool {
        let r = self.residual(p);
        if r.iter().any(|x| x.abs_min() > limit) {
            return true;
        }
        // A diagonal box can clear the search ball without clearing
        // its projection on any single axis. Compare the squared
        // minimum distance to the box with the squared radius, rounding
        // the former down and the latter up.
        let nearest = r.map(|x| Range::exact(x.abs_min()));
        dot(nearest, nearest).0 > (limit * limit).next_up()
    }

    // A thin cell pointing diagonally across the axes can overlap
    // the query in every coordinate. Try a separating plane normal
    // to the offset from its long meridian. The direction is only
    // a proposal. Check the whole homogeneous hull with intervals.
    fn separated(&self, p: Point3, limit: f64) -> bool {
        let approx = |pole: Pole| Vec3::new(pole[0].0, pole[1].0, pole[2].0) * pole[3].0.recip();
        let a = approx(self.poles[0]);
        let v = approx(self.poles[self.size[1] - 1]) - a;
        let delta = p - self.origin - a;
        if v.dot(v) == 0. {
            return false;
        }
        let Ok(n) = (delta - v * (v.dot(delta) / v.dot(v))).normalize() else {
            return false;
        };
        let axis = n.0.map(Range::exact);
        let gap = Range::exact(limit) * Range::exact(dot(axis, axis).1.sqrt().next_up());
        let offset: Vector =
            std::array::from_fn(|i| Range::exact(p.0[i]) - Range::exact(self.origin.0[i]));
        self.poles.iter().all(|q| {
            let residual = std::array::from_fn(|i| offset[i] * q[3] - q[i]);
            dot(residual, axis).0 > (gap * q[3]).1
        })
    }

    // Differentiate X = w S once and twice. Use the same test on the
    // Gram matrix (regularity) and the Hessian of |S-p|²/2 (uniqueness).
    fn positive(&self, query: Option<Point3>, tip: bool) -> bool {
        let x = self.position();
        let w = self.hull()[3];
        let nets = [self.difference(0), self.difference(1)];
        let d = nets.each_ref().map(Self::hull);
        // Subtract the weight term before taking the hull. Hulls of X'
        // and w' separately would lose their strong correlation on a
        // high-degree patch, particularly after translation.
        let derivative = |net: &Self| -> Vector {
            let at = |p: &Pole| -> Vector { std::array::from_fn(|i| p[i] - x[i] * p[3]) };
            net.poles.iter().map(at).fold(at(&net.poles[0]), |h, p| {
                std::array::from_fn(|i| h[i].hull(p[i]))
            })
        };
        let tangent = nets
            .each_ref()
            .map(|net| derivative(net).map(|a| a.over(w)));
        let [mut u, v] = tangent;
        if tip {
            // At a collapsed last column the numerator X, measured
            // from the pole, vanishes at v=1. Divide out (1-v) on
            // the cell touching it. For a quadratic the remaining
            // linear numerator has coefficients X0, 2 X1. Elevate
            // back to degree two so it shares the original weights.
            // Its u derivative is S_u/(1-v), with the same direction
            // everywhere short of the pole.
            let mut scaled = self.clone();
            for row in scaled.poles.chunks_exact_mut(3) {
                for j in 0..3 {
                    row[2][j] = row[1][j] * Range::exact(2.);
                    row[1][j] = row[0][j].half_sum(row[2][j]);
                }
            }
            u = scaled.tangent_u();
        }
        let cross: Vector = std::array::from_fn(|i| {
            let j = (i + 1) % 3;
            let k = (i + 2) % 3;
            u[j] * v[k] - u[k] * v[j]
        });
        let Some(p) = query else {
            return cross.iter().any(|r| r.abs_min() > 0.);
        };
        let r = self.residual(p);
        let correction = |a: usize, b: usize| {
            let dd = derivative(&nets[a].difference(b));
            let second = std::array::from_fn(|i| {
                (dd[i] - tangent[a][i] * d[b][3] - tangent[b][i] * d[a][3]).over(w)
            });
            dot(r, second)
        };
        let a = correction(0, 0);
        let uu = dot(u, u);
        if (uu + a).0 <= 0. {
            return false;
        }
        if self.size[1] == 1 {
            return true;
        }
        let (b, c) = (correction(0, 1), correction(1, 1));
        // det(JᵀJ + C) = |u × v|² + c|u|² + a|v|² - 2b(u·v) + det C.
        // The cross product avoids subtracting two broad Gram intervals.
        let area = cross.map(|v| Range::exact(v.abs_min()));
        let det = dot(area, area) + uu * c + dot(v, v) * a + a * c
            - b * b
            - Range::exact(2.) * dot(u, v) * b;
        det.0 > 0.
    }

    fn tangent_u(&self) -> Vector {
        let x = self.position();
        let w = self.hull()[3];
        let d = self.difference(0).hull();
        std::array::from_fn(|i| (d[i] - x[i] * d[3]).over(w))
    }

    // The trim certificate has accounted for the three nonconstant
    // sides. An isolated pole may have no regular parameterization,
    // but the entire open chart must still be regular. The nearest
    // point proof below continues to require a positive Hessian on
    // the original (unscaled) net around every accepted foot.
    pub(super) fn regular_to_tip(s: &NurbsSurface) -> bool {
        let p = s.control_points();
        if s.degree_v() != 2 || !p.iter().all(|row| row[2] == p[0][2]) {
            return false;
        }
        let net = Self::from_poles(
            p[0][2],
            [s.degree_u() + 1, 3],
            p.iter().flatten().zip(s.weights().iter().flatten()),
        );
        net.visit(&mut 8192, &|cell, _, hi| {
            cell.positive(None, hi[1].to_bits() == 1f64.to_bits())
        })
    }

    pub(super) fn regular(&self) -> bool {
        self.visit(&mut 8192, &|cell, _, _| cell.positive(None, false))
    }

    // Use a union of whole dyadic cells forming one rectangle around
    // the proposed constrained minimum. Require strict convexity on
    // *all* of it, including parts already outside the search ball.
    // Everywhere else prove separation by the positive-weight hull.
    pub(in super::super) fn certify(&self, p: Point3, limit: f64, foot: Option<[f64; 2]>) -> bool {
        let axes = if self.size[1] == 1 { 1 } else { 2 };
        let Some(uv) = foot else {
            return self.visit(&mut 4096, &|cell, _, _| cell.outside(p, limit));
        };
        // On a rapidly changing parameterization the Hessian can become
        // indefinite only a fraction of a cell from the foot. Retry with
        // a smaller rectangle, proving separation anew over its entire
        // complement. Each attempt has its own bounded traversal: the
        // first may spend its entire budget near a change of sign.
        [256., 4096.].into_iter().any(|count: f64| {
            let region = uv.map(|t| {
                let k = (t * count).floor().min(count - 1.);
                [(k - 1.).max(0.) / count, (k + 2.).min(count) / count]
            });
            self.visit(&mut 4096, &|cell, lo, hi| {
                if (0..axes).all(|i| lo[i] < region[i][1] && hi[i] > region[i][0]) {
                    (0..axes).all(|i| lo[i] >= region[i][0] && hi[i] <= region[i][1])
                        && cell.positive(Some(p), false)
                } else {
                    cell.outside(p, limit) || cell.separated(p, limit)
                }
            })
        })
    }

    // In a half-space missing the planar query, the curve and the
    // chord are homotopic relative to their endpoints. Sum their exact
    // change of argument, never the angle of an unchecked chord.
    pub(super) fn angle(
        &self,
        q: Point3,
        n: Vec3,
        a: Point3,
        b: Point3,
        guard: f64,
        depth: usize,
    ) -> Option<f64> {
        if self.outside(q, guard) {
            let (x, y) = (a - q, b - q);
            return Some(n.dot(x.cross(y)).atan2(x.dot(y)));
        }
        if depth == 48 {
            return None;
        }
        let [left, right] = self.split(0);
        let h = right.poles[0];
        let mid = self.origin + Vec3::new(h[0].0, h[1].0, h[2].0) * h[3].0.recip();
        Some(
            left.angle(q, n, a, mid, guard, depth + 1)?
                + right.angle(q, n, mid, b, guard, depth + 1)?,
        )
    }

    fn visit(&self, budget: &mut usize, test: &impl Fn(&Self, [f64; 2], [f64; 2]) -> bool) -> bool {
        self.visit_box(0, budget, test, [0.; 2], [1.; 2])
    }

    fn visit_box(
        &self,
        depth: usize,
        budget: &mut usize,
        test: &impl Fn(&Self, [f64; 2], [f64; 2]) -> bool,
        lo: [f64; 2],
        hi: [f64; 2],
    ) -> bool {
        if *budget == 0 {
            return false;
        }
        *budget -= 1;
        if test(self, lo, hi) {
            return true;
        }
        if depth == 40 {
            return false;
        }
        let axis = if self.size[1] == 1 { 0 } else { depth % 2 };
        let mut mid_lo = lo;
        let mut mid_hi = hi;
        mid_lo[axis] = lo[axis].midpoint(hi[axis]);
        mid_hi[axis] = mid_lo[axis];
        let [left, right] = self.split(axis);
        left.visit_box(depth + 1, budget, test, lo, mid_hi)
            && right.visit_box(depth + 1, budget, test, mid_lo, hi)
    }
}
