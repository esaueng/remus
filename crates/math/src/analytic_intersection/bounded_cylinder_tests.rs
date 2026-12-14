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
    assert_exact_in(c1, c2, [BAND, BAND], 0.2, curves)
}

/// [`assert_exact`] over `bands` (on `c1`, then `c2`), section points
/// within `margin` of a band edge left out of the coverage check.
fn assert_exact_in(
    c1: &CylindricalSurface,
    c2: &CylindricalSurface,
    bands: [(f64, f64); 2],
    margin: f64,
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
            for (c, band) in [c1, c2].into_iter().zip(bands) {
                let v = height(c, p);
                assert!(
                    (band.0 - tol..=band.1 + tol).contains(&v),
                    "curve point {p:?} outside a band"
                );
            }
            worst = worst.max(d);
        }
        dense.push(evals);
    }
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
            let inside = [c1, c2].into_iter().zip(bands).all(|(c, band)| {
                let v = height(c, s);
                v > band.0 + margin && v < band.1 - margin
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

/// What the bounded call returned before any qualification: the algebraic
/// reading, or else the marcher's section.
fn unqualified(
    a: &CylindricalSurface,
    b: &CylindricalSurface,
) -> Result<Vec<IntersectionCurve>, MathError> {
    let (sa, sb) = (AnalyticSurface::Cylinder(a), AnalyticSurface::Cylinder(b));
    match try_algebraic_intersection(&sa, &sb, Some(BAND), Some(BAND)) {
        Ok(Some(curves)) => Ok(curves),
        Err(e) => Err(e),
        Ok(None) => {
            let hint = VRangeHint::from_width(Some(BAND));
            march_analytic_section(&sa, &sb, 32, hint, hint).map(|m| m.curves)
        }
    }
}

/// Axes at sine `9e-7`, the second through `(0, 2e-5, 0)`: both algebraic
/// readings decline and the marcher finds nothing, yet the section crosses
/// both bands (at `z = 0` near `x = ±5`, `y ≈ 9.49e-6`). Never an empty
/// result: exact or refused, in either order.
#[test]
fn near_parallel_section_is_never_dropped() {
    let (c1, c2) = pair(9e-7, 2e-5, 5.0f64.next_up());
    let oracle = SectionOracle::new(&c1, &c2);
    let inside = [0.0, std::f64::consts::PI]
        .iter()
        .flat_map(|&u| oracle.at(u))
        .any(|p| {
            [&c1, &c2]
                .iter()
                .all(|c| (BAND.0..=BAND.1).contains(&height(c, p)))
        });
    assert!(inside, "the oracle's section must cross both bands");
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

/// Axes at sine `0.01`, the second through `(0, 1e-4, 0)`: the marcher's
/// two branches are accurate, but their single-arc radius (about `0.156`)
/// is under the longest step the marcher allows (`0.16`). Their actual
/// steps are far shorter, so both are kept unchanged, in either order.
#[test]
fn accurate_branches_are_kept_by_their_own_steps() {
    let (c1, c2) = pair(0.01, 1e-4, 5.0f64.next_up());
    for (a, b) in [(&c1, &c2), (&c2, &c1)] {
        let curves = bounded(a, b).unwrap();
        assert_eq!(curves.len(), 2);
        assert_eq!(
            format!("{curves:?}"),
            format!("{:?}", unqualified(a, b).unwrap())
        );
        let worst = assert_exact(&c1, &c2, &curves);
        assert!(worst <= CYL_CYL_FIT_TARGET, "worst {worst:e}");
    }
}

/// Parallel axes (to rounding) are left to the marcher as before, and a
/// near-parallel pair whose section misses the bands stays empty: each
/// result is the unqualified one, bit for bit.
#[test]
fn parallel_and_empty_controls_are_unchanged() {
    let z = |o: [f64; 3], a: [f64; 3], r: f64| (cyl([0.0; 3], [0.0, 0.0, 1.0], 5.0), cyl(o, a, r));
    let cases = [
        z([20.0, 0.0, 0.0], [0.0, 0.0, 1.0], 5.0),
        z([3.0, 0.0, 0.0], [0.0, 0.0, 1.0], 5.0),
        z([10.0, 0.0, 0.0], [0.0, 0.0, 1.0], 5.0),
        z([0.0; 3], [0.0, 0.0, 1.0], 5.0),
        z([0.0; 3], [1e-17, 0.0, 1.0], 5.0),
        pair(9e-7, 2.0, 2.0),
    ];
    for (c1, c2) in &cases {
        for (a, b) in [(c1, c2), (c2, c1)] {
            assert_eq!(
                format!("{:?}", bounded(a, b)),
                format!("{:?}", unqualified(a, b))
            );
        }
    }
    let (c1, c2) = pair(9e-7, 2.0, 2.0);
    assert!(bounded(&c1, &c2).unwrap().is_empty());
}

/// The marched section of `a` and `b` over their bands.
fn marched(
    a: &CylindricalSurface,
    b: &CylindricalSurface,
    band_a: (f64, f64),
    band_b: (f64, f64),
) -> MarchedSection {
    march_analytic_section(
        &AnalyticSurface::Cylinder(a),
        &AnalyticSurface::Cylinder(b),
        32,
        VRangeHint::from_width(Some(band_a)),
        VRangeHint::from_width(Some(band_b)),
    )
    .unwrap()
}

/// Bands trimmed through the section, and narrower than two march steps
/// (`0.32`): the accurate crossing of
/// [`accurate_branches_are_kept_by_their_own_steps`] (its section within
/// `0.03` of both bands' middles) cut by a trim at `0.02`, and a crossing
/// at sine `0.05` over bands `0.2` and `0.24` wide, marched in four
/// branches (the qualification read directly: an algebraic reading answers
/// that pair). Each marched section is kept exact, in either order; with
/// any one branch left out, or all of them, the rest is refused, so no
/// search domain is shrunk around a trim or a narrow band.
#[test]
fn trimmed_and_narrow_bands_keep_every_branch() {
    let cases = [
        ((0.01, 1e-4), [BAND, (-1.0, 0.02)]),
        ((0.01, 1e-4), [BAND, BAND]),
        ((0.05, 1e-3), [(-0.3, 0.3), (-0.1, 0.1)]),
        ((0.05, 1e-3), [(-0.12, 0.12), BAND]),
    ];
    for ((s, dy), bands) in cases {
        let (c1, c2) = pair(s, dy, 5.0f64.next_up());
        for swap in [false, true] {
            let (a, b, band_a, band_b) = if swap {
                (&c2, &c1, bands[1], bands[0])
            } else {
                (&c1, &c2, bands[0], bands[1])
            };
            let m = marched(a, b, band_a, band_b);
            assert!(m.curves.len() >= 2, "{bands:?}: {} curves", m.curves.len());
            let qualify = |curves: &[IntersectionCurve]| {
                qualify_bounded_cylinder_section(a, b, curves, m.v_range_a, m.v_range_b, m.reach)
            };
            assert!(qualify(&m.curves).is_ok(), "{bands:?} swap {swap}: refused");
            assert_exact_in(&c1, &c2, bands, m.reach, &m.curves);
            for k in 0..m.curves.len() {
                let mut kept = m.curves.clone();
                kept.remove(k);
                assert!(
                    qualify(&kept).is_err(),
                    "{bands:?}: branch {k} dropped silently"
                );
            }
            assert!(qualify(&[]).is_err(), "{bands:?}: empty section accepted");
        }
    }
}

/// A hole's wall touching a perpendicular round's crest on the hole face's
/// trim (the hammer holder's opening): the radius-3 wall's top meets the
/// radius-15 wall's top at `(−17, 21.5, 62.5)`, on the edge `y = 21.5` of
/// the hole's band, where the section's two branches meet at a tangency.
/// The marched section is kept unchanged, in either order.
#[test]
fn tangency_on_a_trim_keeps_the_marched_section() {
    let round = cyl([41.0, 21.5, 47.5], [-1.0, 0.0, 0.0], 15.0);
    let hole = cyl([-17.0, 17.0, 59.5], [0.0, -1.0, 0.0], 3.0);
    let (band_round, band_hole) = ((56.0, 59.0), (-17.5, -4.5));
    for (a, b, band_a, band_b) in [
        (&round, &hole, band_round, band_hole),
        (&hole, &round, band_hole, band_round),
    ] {
        let (sa, sb) = (AnalyticSurface::Cylinder(a), AnalyticSurface::Cylinder(b));
        let alg = try_algebraic_intersection(&sa, &sb, Some(band_a), Some(band_b));
        assert!(matches!(alg, Ok(None)), "the pair must reach the marcher");
        let m = marched(a, b, band_a, band_b);
        assert!(!m.curves.is_empty());
        let result =
            intersect_analytic_analytic_bounded(sa, sb, 32, Some(band_a), Some(band_b)).unwrap();
        assert_eq!(format!("{result:?}"), format!("{:?}", m.curves));
        for p in result
            .iter()
            .flat_map(|c| c.points.iter().map(|ip| ip.point))
        {
            let d = hammer_distance(&hole, p);
            assert!(
                d <= CYL_CYL_FIT_TARGET,
                "sample {p:?} lies {d:e} off the section"
            );
        }
    }
}

/// The hammer holder's round (radius 15 about `−x` through
/// `(41, 21.5, 47.5)`) and hole (radius 3 about `−y` through
/// `(−17, 17, 59.5 + lift)`): their tops touch at `(−17, 21.5, 62.5)` when
/// `lift` is zero.
fn hammer_pair(lift: f64) -> (CylindricalSurface, CylindricalSurface) {
    (
        cyl([41.0, 21.5, 47.5], [-1.0, 0.0, 0.0], 15.0),
        cyl([-17.0, 17.0, 59.5 + lift], [0.0, -1.0, 0.0], 3.0),
    )
}

/// The hammer pair's section point at height `y` on the top of both walls
/// and on the `side` of the hole's axis, in closed form and double-double:
/// `z` from the round, `(y − 21.5)² + (z − 47.5)² = 225`, then `x` from the
/// hole, `(x + 17)² + (z − z₀)² = 9`. `None` where either root is not real.
fn hammer_witness(hole: &CylindricalSurface, y: f64, side: f64) -> Option<Point3> {
    let dy = Dd::of(y).sub(Dd::of(21.5));
    let rise = Dd::of(225.0).sub(dy.mul(dy));
    (rise.0 >= 0.0).then_some(())?;
    let z = Dd::of(47.5).add(rise.sqrt());
    let dz = z.sub(Dd::of(hole.origin().z()));
    let reach = Dd::of(9.0).sub(dz.mul(dz));
    (reach.0 >= 0.0).then_some(())?;
    let x = Dd::of(-17.0).add(Dd::of(side).mul(reach.sqrt()));
    Some(Point3::new(x.value(), y, z.value()))
}

/// An upper bound on `p`'s distance to the hammer pair's section: to the
/// nearest closed-form point at heights within `1e-3` of `p`'s own (sampled
/// at `1e-6`, refined by golden section), so a turning point of the section
/// in `y` is measured across, not along a line of constant height.
fn hammer_distance(hole: &CylindricalSurface, p: Point3) -> f64 {
    let at = |y: f64| {
        [-1.0, 1.0]
            .into_iter()
            .filter_map(|side| hammer_witness(hole, y, side))
            .map(|w| (w - p).length())
            .fold(f64::INFINITY, f64::min)
    };
    let h = 1e-6;
    let (mut best, mut y0) = (at(p.y()), p.y());
    for k in -1000..=1000 {
        let y = f64::from(k).mul_add(h, p.y());
        let d = at(y);
        if d < best {
            (best, y0) = (d, y);
        }
    }
    golden(at, y0 - h, y0 + h).min(best)
}

/// Both orders of a bounded hammer-pair intersection are refused, or exact
/// (every sample and evaluation within the fit target of the closed-form
/// section) and pass within the fit target of every `witness`.
fn assert_hammer_exact_or_refused(
    round: &CylindricalSurface,
    hole: &CylindricalSurface,
    band_round: (f64, f64),
    band_hole: (f64, f64),
    witnesses: &[Point3],
) {
    for w in witnesses {
        assert!(
            hammer_distance(hole, *w) < 1e-12,
            "witness {w:?} off the section"
        );
        assert!(
            (band_round.0..=band_round.1).contains(&height(round, *w)),
            "{w:?}"
        );
        assert!(
            (band_hole.0..=band_hole.1).contains(&height(hole, *w)),
            "{w:?}"
        );
    }
    for (a, b, band_a, band_b) in [
        (round, hole, band_round, band_hole),
        (hole, round, band_hole, band_round),
    ] {
        let result = intersect_analytic_analytic_bounded(
            AnalyticSurface::Cylinder(a),
            AnalyticSurface::Cylinder(b),
            32,
            Some(band_a),
            Some(band_b),
        );
        let curves = match result {
            Err(MathError::ConvergenceFailure { .. }) => continue,
            Err(e) => panic!("unexpected error {e:?}"),
            Ok(curves) => curves,
        };
        let mut points = Vec::new();
        for c in &curves {
            let (t0, t1) = c.curve.domain();
            let n = 64 * c.points.len().max(16);
            points.extend(c.points.iter().map(|ip| ip.point));
            #[allow(clippy::cast_precision_loss)]
            points.extend((0..=n).map(|i| {
                ParametricCurve::evaluate(&c.curve, (t1 - t0).mul_add(i as f64 / n as f64, t0))
            }));
        }
        for p in &points {
            let d = hammer_distance(hole, *p);
            assert!(
                d <= CYL_CYL_FIT_TARGET,
                "curve point {p:?} lies {d:e} off the section"
            );
        }
        // Distance from a witness to the curves themselves: the nearest
        // evaluation on each, refined by golden section over the parameter
        // steps either side of it.
        let to_curves = |w: Point3| {
            let mut best = f64::INFINITY;
            for c in &curves {
                let (t0, t1) = c.curve.domain();
                let n = 64 * c.points.len().max(16);
                #[allow(clippy::cast_precision_loss)]
                let t = |i: usize| (t1 - t0).mul_add(i as f64 / n as f64, t0);
                let Some(i) = (0..=n).min_by(|&i, &j| {
                    let di = (ParametricCurve::evaluate(&c.curve, t(i)) - w).length();
                    let dj = (ParametricCurve::evaluate(&c.curve, t(j)) - w).length();
                    di.total_cmp(&dj)
                }) else {
                    continue;
                };
                let (lo, hi) = (t(i.saturating_sub(1)), t((i + 1).min(n)));
                let d = golden(
                    |s| (ParametricCurve::evaluate(&c.curve, s) - w).length(),
                    lo,
                    hi,
                );
                best = best.min(d);
            }
            best
        };
        for w in witnesses {
            let d = to_curves(*w);
            assert!(
                d <= CYL_CYL_FIT_TARGET,
                "witness {w:?} lies {d:e} from the result"
            );
        }
    }
}

/// The hammer pair with the hole lifted `1e-10` and both bands cut to a
/// sliver round the near-tangency: the section crosses both bands on either
/// side of the hole's axis at `y = 21.50018`, yet the marcher finds
/// nothing. A ball that may hold a singular point proves nothing about the
/// regular branches through it: refused, never empty.
#[test]
fn branches_beside_a_near_tangency_are_never_excused() {
    let (round, hole) = hammer_pair(1e-10);
    let witnesses = [-1.0, 1.0].map(|side| hammer_witness(&hole, 21.500_18, side).unwrap());
    assert_hammer_exact_or_refused(
        &round,
        &hole,
        (57.9994, 58.0006),
        (-4.5003, -4.50006),
        &witnesses,
    );
}

/// The hammer pair's two arms in narrow bands beside the tangency: with the
/// hole first, one arm is marched and the other not. A trace's end near a
/// band edge vouches only for its own branch: refused or both arms traced.
#[test]
fn a_trace_end_does_not_cover_another_branch() {
    let (round, hole) = hammer_pair(0.0);
    let witnesses = [
        hammer_witness(&hole, 21.507, -1.0).unwrap(),
        hammer_witness(&hole, 21.507, 1.0).unwrap(),
    ];
    assert_hammer_exact_or_refused(&round, &hole, (57.96, 58.004), (-4.52, -4.505), &witnesses);
}

/// A band of zero width still holds section points: the accurate crossing
/// of [`accurate_branches_are_kept_by_their_own_steps`] over the `z` band
/// `[0, 0]` meets the section at `(±2.863236, −4.099010, 0)`. Never an
/// empty result: refused, or a curve through both points, in either order.
#[test]
fn a_zero_width_band_is_not_empty() {
    let (c1, c2) = pair(0.01, 1e-4, 5.0f64.next_up());
    let oracle = SectionOracle::new(&c1, &c2);
    let witnesses: Vec<Point3> = [(2.863_236, -4.099_010), (-2.863_236, -4.099_010)]
        .into_iter()
        .map(|(x, y): (f64, f64)| {
            let u = y.atan2(x);
            let found = (-2000..=2000)
                .flat_map(|k| oracle.at(f64::from(k).mul_add(1e-7, u)))
                .min_by(|p, q| p.z().abs().total_cmp(&q.z().abs()))
                .unwrap();
            assert!(
                found.z().abs() < 1e-6,
                "no section point at z = 0 near {x}, {y}"
            );
            assert!((height(&c2, found)).abs() <= 1.0);
            found
        })
        .collect();
    for (a, b, band_a, band_b) in [(&c1, &c2, (0.0, 0.0), BAND), (&c2, &c1, BAND, (0.0, 0.0))] {
        let result = intersect_analytic_analytic_bounded(
            AnalyticSurface::Cylinder(a),
            AnalyticSurface::Cylinder(b),
            32,
            Some(band_a),
            Some(band_b),
        );
        match result {
            Err(MathError::ConvergenceFailure { .. }) => {}
            Err(e) => panic!("unexpected error {e:?}"),
            Ok(curves) => {
                for w in &witnesses {
                    let d = curves
                        .iter()
                        .flat_map(|c| c.points.iter().map(|ip| (ip.point - *w).length()))
                        .fold(f64::INFINITY, f64::min);
                    assert!(d <= 1e-5, "witness {w:?} lies {d:e} from the result");
                }
            }
        }
    }
}

/// The hammer pair with the round's origin moved `shift` along its own
/// axis: the same walls, its band read `shift` further along.
fn shifted_hammer_pair(shift: f64) -> (CylindricalSurface, CylindricalSurface) {
    let (_, hole) = hammer_pair(0.0);
    (
        cyl([41.0 + shift, 21.5, 47.5], [-1.0, 0.0, 0.0], 15.0),
        hole,
    )
}

/// A round band, a hole band, and in-band witnesses as `(height, side)`.
type TrimCase = ((f64, f64), (f64, f64), &'static [(f64, f64)]);

/// Both arms of the hammer pair beside its tangency, in a round band
/// `[57.45, 58.027727006065]` (read from the origin at `x = 41`) and a hole
/// band `[−4.6, −4.56]`, with the round's origin at `x = 41` and moved
/// `30 000` along its axis. Where its origin lies must not widen what the
/// field leaves unresolved: with the hole first, one arm was traced and the
/// one through `(−17.0272798, 21.561, 62.4998760)` let through as fog. Each
/// placement, and trims either side, refused or traced through both arms.
#[test]
fn an_axial_origin_does_not_widen_the_fog() {
    // Each case's bands and the heights of in-band witnesses on the left
    // arm (`x < −17`, inside the round band only near the hole band's
    // lower edge) and the right one.
    let cases: [TrimCase; 3] = [
        (
            (57.45, 58.027_727_006_065),
            (-4.6, -4.56),
            &[(21.561, -1.0), (21.58, 1.0)],
        ),
        (
            (57.4, 58.03),
            (-4.61, -4.55),
            &[(21.558, -1.0), (21.58, 1.0)],
        ),
        ((57.45, 58.02), (-4.58, -4.56), &[(21.57, 1.0)]),
    ];
    for shift in [0.0, 30_000.0] {
        let (round, hole) = shifted_hammer_pair(shift);
        for (round_band, hole_band, heights) in &cases {
            let witnesses: Vec<Point3> = heights
                .iter()
                .map(|&(y, side)| hammer_witness(&hole, y, side).unwrap())
                .collect();
            assert_hammer_exact_or_refused(
                &round,
                &hole,
                (round_band.0 + shift, round_band.1 + shift),
                *hole_band,
                &witnesses,
            );
        }
    }
}

/// The hammer replay's pair with the round's origin moved `30 000` along its
/// axis: refused or exact against the closed-form section in either order,
/// through in-band witnesses on both branches. A sample 2e-11 below the
/// section's turning point at `y = 33.5` reads `1.011e-6` off at its own
/// height but `1.45e-10` from `(−17.000011806, 33.499999999983,
/// 56.500000000023)`, on both walls and in both bands: the oracle measures
/// across that turning point.
#[test]
fn the_replay_pair_far_along_the_axis_is_exact_or_refused() {
    let shift = 30_000.0;
    let (round, hole) = shifted_hammer_pair(shift);
    // Both in-band branches on the traced stretch, and across the turning
    // point at y = 33.5 where the hole's bottom meets the round (the left
    // branch leaves the round's band below y ≈ 33.2).
    let witnesses = [
        (22.0, -1.0),
        (22.0, 1.0),
        (22.5, -1.0),
        (22.5, 1.0),
        (23.0, -1.0),
        (23.0, 1.0),
        (33.0, 1.0),
        (33.4, -1.0),
        (33.4, 1.0),
    ]
    .map(|(y, side)| hammer_witness(&hole, y, side).unwrap());
    assert_hammer_exact_or_refused(
        &round,
        &hole,
        (56.0 + shift, 59.0 + shift),
        (-17.5, -4.5),
        &witnesses,
    );
}
