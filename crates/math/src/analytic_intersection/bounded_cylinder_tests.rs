//! Bounded cylinder pairs that both algebraic readings refuse reach the
//! general marcher, whose fits are qualified by wall residuals alone. Near
//! tangency those say nothing of the section: radius-5 cylinders whose axes
//! cross at sine `1e-4`, radii one ulp apart, marched two half loops up to
//! `8e-5` off the section. These tests hold every marched section to an
//! independent double-double reading of the stored surfaces: exact within
//! [`CYL_CYL_FIT_TARGET`] or refused, in both operand orders.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::float_cmp
)]

use super::*;
use crate::traits::ParametricCurve;

/// A double-double number `hi + lo`, `|lo| ≤ ulp(hi) / 2`.
#[derive(Clone, Copy, Debug)]
struct Dd(f64, f64);

impl Dd {
    const fn of(x: f64) -> Self {
        Self(x, 0.0)
    }

    fn normalized(hi: f64, lo: f64) -> Self {
        let s = hi + lo;
        Self(s, lo - (s - hi))
    }

    fn add(self, o: Self) -> Self {
        let s = self.0 + o.0;
        let bb = s - self.0;
        let e = (self.0 - (s - bb)) + (o.0 - bb);
        Self::normalized(s, e + self.1 + o.1)
    }

    const fn neg(self) -> Self {
        Self(-self.0, -self.1)
    }

    fn sub(self, o: Self) -> Self {
        self.add(o.neg())
    }

    fn mul(self, o: Self) -> Self {
        let p = self.0 * o.0;
        let e = self.0.mul_add(o.0, -p);
        Self::normalized(p, self.0.mul_add(o.1, self.1.mul_add(o.0, e)))
    }

    fn div(self, o: Self) -> Self {
        let q1 = self.0 / o.0;
        let r = self.sub(o.mul(Self::of(q1)));
        let q2 = r.0 / o.0;
        let r = r.sub(o.mul(Self::of(q2)));
        Self::normalized(q1, q2).add(Self::of(r.0 / o.0))
    }

    fn sqrt(self) -> Self {
        if self.0 <= 0.0 {
            return Self::of(0.0);
        }
        let x = self.0.sqrt();
        let r = self.sub(Self::of(x).mul(Self::of(x)));
        Self::normalized(x, r.0 / (2.0 * x))
    }

    fn value(self) -> f64 {
        self.0 + self.1
    }
}

/// The section of a cylinder about the `z` axis through the origin (`c1`)
/// and an arbitrary cylinder `c2`, read in double-double on their stored
/// data: at each angle `u` of `c1`, the heights where `c1`'s point lies on
/// `c2` solve
///
/// `(|a|² − a_z²) v² + 2(Q_z|a|² − (Q·a)a_z) v + |Q|²|a|² − (Q·a)² − r₂²|a|² = 0`,
///
/// `Q` the point at height zero less `c2`'s origin and `a` its stored axis
/// (its length kept, not assumed one). Near tangency the section moves by
/// `1e-4` for an ulp of the data, so nothing here is rounded to `f64` before
/// the roots.
struct SectionOracle {
    r1: f64,
    o2: [f64; 3],
    a2: [f64; 3],
    r2: f64,
}

impl SectionOracle {
    fn new(c1: &CylindricalSurface, c2: &CylindricalSurface) -> Self {
        let (o1, a1) = (c1.origin(), c1.axis());
        assert!(
            [o1.x(), o1.y(), o1.z(), a1.x(), a1.y()] == [0.0; 5] && a1.z() == 1.0,
            "the oracle reads c1 about the z axis through the origin"
        );
        let (o2, a2) = (c2.origin(), c2.axis());
        Self {
            r1: c1.radius(),
            o2: [o2.x(), o2.y(), o2.z()],
            a2: [a2.x(), a2.y(), a2.z()],
            r2: c2.radius(),
        }
    }

    /// The section points at angle `u` of `c1`.
    fn at(&self, u: f64) -> Vec<Point3> {
        let (su, cu) = u.sin_cos();
        let norm = Dd::of(cu)
            .mul(Dd::of(cu))
            .add(Dd::of(su).mul(Dd::of(su)))
            .sqrt();
        let r1 = Dd::of(self.r1);
        let (x, y) = (r1.mul(Dd::of(cu)).div(norm), r1.mul(Dd::of(su)).div(norm));
        let q = [
            x.sub(Dd::of(self.o2[0])),
            y.sub(Dd::of(self.o2[1])),
            Dd::of(-self.o2[2]),
        ];
        let a = self.a2.map(Dd::of);
        let dot = |p: &[Dd; 3], r: &[Dd; 3]| p[0].mul(r[0]).add(p[1].mul(r[1])).add(p[2].mul(r[2]));
        let aa = dot(&a, &a);
        let qa = dot(&q, &a);
        let quad = a[0].mul(a[0]).add(a[1].mul(a[1]));
        let lin = Dd::of(2.0).mul(q[2].mul(aa).sub(qa.mul(a[2])));
        let r2 = Dd::of(self.r2);
        let cst = dot(&q, &q).mul(aa).sub(qa.mul(qa)).sub(r2.mul(r2).mul(aa));
        assert!(quad.0 > 0.0, "the oracle reads crossing axes");
        let disc = lin.mul(lin).sub(Dd::of(4.0).mul(quad).mul(cst));
        if disc.0 < 0.0 {
            return Vec::new();
        }
        let root = disc.sqrt();
        let t = if lin.0 >= 0.0 {
            lin.add(root)
        } else {
            lin.sub(root)
        }
        .mul(Dd::of(-0.5));
        let mut heights = vec![t.div(quad)];
        if t.0 != 0.0 {
            heights.push(cst.div(t));
        }
        let (x, y) = (x.value(), y.value());
        heights
            .into_iter()
            .map(|v| Point3::new(x, y, v.value()))
            .collect()
    }

    /// The nearest section point at angles within `1e-4` of `p`'s own:
    /// sampled at `1e-6`, then refined by golden section. An upper bound on
    /// `p`'s distance to the section (infinite when none is near).
    fn distance(&self, p: Point3) -> f64 {
        let near = |u: f64| {
            self.at(u)
                .into_iter()
                .map(|s| (s - p).length())
                .fold(f64::INFINITY, f64::min)
        };
        let up = p.y().atan2(p.x());
        let h = 1e-6;
        let (mut best, mut at) = (f64::INFINITY, up);
        for k in -100..=100 {
            let u = f64::from(k).mul_add(h, up);
            let d = near(u);
            if d < best {
                (best, at) = (d, u);
            }
        }
        golden(near, at - h, at + h).min(best)
    }
}

/// The least value of `f` over `[lo, hi]` golden section reaches.
fn golden(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    let g = 0.5 * (5.0f64.sqrt() - 1.0);
    let (mut x1, mut x2) = ((hi - lo).mul_add(-g, hi), (hi - lo).mul_add(g, lo));
    let (mut f1, mut f2) = (f(x1), f(x2));
    for _ in 0..80 {
        if f1 <= f2 {
            hi = x2;
            (x2, f2) = (x1, f1);
            x1 = (hi - lo).mul_add(-g, hi);
            f1 = f(x1);
        } else {
            lo = x1;
            (x1, f1) = (x2, f2);
            x2 = (hi - lo).mul_add(g, lo);
            f2 = f(x2);
        }
    }
    f1.min(f2)
}

fn cyl(o: [f64; 3], a: [f64; 3], r: f64) -> CylindricalSurface {
    CylindricalSurface::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(a[0], a[1], a[2]),
        r,
    )
    .unwrap()
}

/// `c1` about `z` through the origin, radius 5; `c2` through `(0, offset,
/// 0)` along `(s, 0, √(1 − s²))` with radius `r2`.
fn pair(s: f64, offset: f64, r2: f64) -> (CylindricalSurface, CylindricalSurface) {
    (
        cyl([0.0; 3], [0.0, 0.0, 1.0], 5.0),
        cyl([0.0, offset, 0.0], [s, 0.0, s.mul_add(-s, 1.0).sqrt()], r2),
    )
}

const BAND: (f64, f64) = (-1.0, 1.0);

fn bounded(
    a: &CylindricalSurface,
    b: &CylindricalSurface,
) -> Result<Vec<IntersectionCurve>, MathError> {
    intersect_analytic_analytic_bounded(
        AnalyticSurface::Cylinder(a),
        AnalyticSurface::Cylinder(b),
        32,
        Some(BAND),
        Some(BAND),
    )
}

/// Axial coordinate of `p` on `c`.
fn height(c: &CylindricalSurface, p: Point3) -> f64 {
    (p - c.origin()).dot(c.axis())
}

/// Every sample of `curves`, and four evaluations per sample, lies within
/// [`CYL_CYL_FIT_TARGET`] of the oracle's section and within both bands;
/// every section point within both bands, clear of their edges by a march
/// step's reach (where an open trace may stop), lies within it of a curve.
/// Returns the worst sample distance.
fn assert_exact(
    c1: &CylindricalSurface,
    c2: &CylindricalSurface,
    curves: &[IntersectionCurve],
) -> f64 {
    let oracle = SectionOracle::new(c1, c2);
    let tol = CYL_CYL_FIT_TARGET;
    let mut worst = 0.0f64;
    let mut dense: Vec<Vec<(f64, Point3)>> = Vec::new();
    for c in curves {
        let (t0, t1) = c.curve.domain();
        let n = 4 * c.points.len().max(16);
        #[allow(clippy::cast_precision_loss)]
        let evals: Vec<(f64, Point3)> = (0..=n)
            .map(|i| {
                let t = (t1 - t0).mul_add(i as f64 / n as f64, t0);
                (t, ParametricCurve::evaluate(&c.curve, t))
            })
            .collect();
        for p in c
            .points
            .iter()
            .map(|ip| ip.point)
            .chain(evals.iter().map(|e| e.1))
        {
            let d = oracle.distance(p);
            assert!(d <= tol, "curve point {p:?} lies {d:e} off the section");
            for c in [c1, c2] {
                let v = height(c, p);
                assert!(
                    (BAND.0 - tol..=BAND.1 + tol).contains(&v),
                    "curve point {p:?} outside a band"
                );
            }
            worst = worst.max(d);
        }
        dense.push(evals);
    }
    let reach = 0.2;
    let to_curves = |s: Point3| {
        let mut best = f64::INFINITY;
        for (c, evals) in curves.iter().zip(&dense) {
            let Some(i) = (0..evals.len()).min_by(|&i, &j| {
                (evals[i].1 - s)
                    .length()
                    .total_cmp(&(evals[j].1 - s).length())
            }) else {
                continue;
            };
            let (lo, hi) = (
                evals[i.saturating_sub(1)].0,
                evals[(i + 1).min(evals.len() - 1)].0,
            );
            let d = golden(
                |t| (ParametricCurve::evaluate(&c.curve, t) - s).length(),
                lo,
                hi,
            );
            best = best.min(d);
        }
        best
    };
    let mut checked = 0;
    for k in 0..4000 {
        let u = TAU * f64::from(k) / 4000.0;
        for s in oracle.at(u) {
            let inside = [c1, c2].iter().all(|c| {
                let v = height(c, s);
                v > BAND.0 + reach && v < BAND.1 - reach
            });
            if inside {
                let d = to_curves(s);
                assert!(d <= tol, "section point {s:?} lies {d:e} from every curve");
                checked += 1;
            }
        }
    }
    assert!(
        curves.is_empty() || checked > 0,
        "no section point checked for coverage"
    );
    worst
}

/// The reported pair, axes `z` and `(1e-4, 0, √(1 − 1e-8))` through one
/// origin, radii `5` and `5⁺`: its walls are parallel to `1e-10` where the
/// two half loops nearly cross. Exact or refused, in either order.
#[test]
fn near_tangent_crossing_is_exact_or_refused() {
    let (c1, c2) = pair(1e-4, 0.0, 5.0f64.next_up());
    for (a, b) in [(&c1, &c2), (&c2, &c1)] {
        match bounded(a, b) {
            Ok(curves) => {
                assert_exact(&c1, &c2, &curves);
            }
            Err(MathError::ConvergenceFailure { .. }) => {}
            Err(e) => panic!("unexpected error {e:?}"),
        }
    }
}

/// The same crossing an axis offset of `1e-3` away from tangency is marched
/// and kept, within the fit target of the oracle's section, in either order.
#[test]
fn conditioned_crossing_is_kept_exact() {
    let (c1, c2) = pair(1e-3, 1e-3, 5.0f64.next_up());
    for (a, b) in [(&c1, &c2), (&c2, &c1)] {
        let alg = try_algebraic_intersection(
            &AnalyticSurface::Cylinder(a),
            &AnalyticSurface::Cylinder(b),
            Some(BAND),
            Some(BAND),
        );
        assert!(matches!(alg, Ok(None)), "the pair must reach the marcher");
        let curves = bounded(a, b).unwrap();
        assert_eq!(curves.len(), 2);
        let worst = assert_exact(&c1, &c2, &curves);
        assert!(worst <= CYL_CYL_FIT_TARGET, "worst {worst:e}");
    }
}

/// Pairs an algebraic reading answers never reach the qualification: the
/// bounded result is that reading, bit for bit.
#[test]
fn algebraic_readings_are_unchanged() {
    let s30 = (0.5f64, 0.75f64.sqrt());
    let cases = [
        pair(1e-4, 0.0, 5.0),
        pair(1e-4, 0.1, 5.0),
        (
            cyl([0.0; 3], [0.0, 0.0, 1.0], 5.0),
            cyl([0.0; 3], [s30.0, 0.0, s30.1], 5.01),
        ),
        (
            cyl([-30.0, 0.0, 0.0], [1.0, 0.0, 0.0], 10.0),
            cyl([0.0, 3.0, -30.0], [0.0, 0.0, 1.0], 6.999_999_9),
        ),
    ];
    for (c1, c2) in &cases {
        for (a, b) in [(c1, c2), (c2, c1)] {
            let alg = try_algebraic_intersection(
                &AnalyticSurface::Cylinder(a),
                &AnalyticSurface::Cylinder(b),
                Some(BAND),
                Some(BAND),
            )
            .unwrap()
            .expect("an algebraic reading");
            assert!(!alg.is_empty());
            assert_eq!(format!("{:?}", bounded(a, b).unwrap()), format!("{alg:?}"));
        }
    }
}

/// Without bands nothing is qualified. Unbounded cylinder pairs are answered
/// or refused by their algebraic reading (the marcher's default band is no
/// face's), and that answer is the result, bit for bit; one the reading
/// declined would be marched exactly as before.
#[test]
fn unbounded_result_is_unchanged() {
    for (s, offset, r2) in [
        (1e-4, 0.0, 5.0f64.next_up()),
        (1e-3, 1e-3, 5.0f64.next_up()),
        (1e-4, 1.0, 4.0),
        (1e-2, 1e-2, 5.0),
    ] {
        let (c1, c2) = pair(s, offset, r2);
        for (a, b) in [(&c1, &c2), (&c2, &c1)] {
            let (sa, sb) = (AnalyticSurface::Cylinder(a), AnalyticSurface::Cylinder(b));
            let expected = match try_algebraic_intersection(&sa, &sb, None, None) {
                Ok(Some(curves)) => Ok(curves),
                Err(e) => Err(e),
                Ok(None) => {
                    let hint = VRangeHint::from_width(None);
                    march_analytic_section(&sa, &sb, 32, hint, hint).map(|m| m.curves)
                }
            };
            let unbounded = intersect_analytic_analytic(sa, sb, 32);
            assert_eq!(format!("{unbounded:?}"), format!("{expected:?}"));
        }
    }
}
