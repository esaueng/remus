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

/// The section point at height `y` on the top of both walls and on the
/// `side` of the hole's axis, of a round about a line along `±x` and a hole
/// about a line along `±y`, read from the stored surfaces wherever their
/// origins lie along their axes, in closed form and double-double: `z` from
/// the round, `(y − y_r)² + (z − z_r)² = R²`, then `x` from the hole,
/// `(x − x_h)² + (z − z_h)² = r²`. `None` where either root is not real.
fn perp_witness(
    round: &CylindricalSurface,
    hole: &CylindricalSurface,
    y: f64,
    side: f64,
) -> Option<Point3> {
    let (ra, ha) = (round.axis(), hole.axis());
    assert!(
        ra.x().abs() == 1.0 && ha.y().abs() == 1.0,
        "a round along x and a hole along y"
    );
    let (ro, ho) = (round.origin(), hole.origin());
    let dy = Dd::of(y).sub(Dd::of(ro.y()));
    let big = Dd::of(round.radius());
    let rise = big.mul(big).sub(dy.mul(dy));
    (rise.0 >= 0.0).then_some(())?;
    let z = Dd::of(ro.z()).add(rise.sqrt());
    let dz = z.sub(Dd::of(ho.z()));
    let small = Dd::of(hole.radius());
    let reach = small.mul(small).sub(dz.mul(dz));
    (reach.0 >= 0.0).then_some(())?;
    let x = Dd::of(ho.x()).add(Dd::of(side).mul(reach.sqrt()));
    Some(Point3::new(x.value(), y, z.value()))
}

/// The hammer pair's section point at height `y` on the top of both walls
/// and on the `side` of the hole's axis ([`perp_witness`] with the hammer
/// round: `(y − 21.5)² + (z − 47.5)² = 225`, then `(x + 17)² + (z − z₀)² =
/// 9`).
fn hammer_witness(hole: &CylindricalSurface, y: f64, side: f64) -> Option<Point3> {
    perp_witness(&hammer_pair(0.0).0, hole, y, side)
}

/// An upper bound on `p`'s distance to the section of a [`perp_witness`]
/// pair: the closed-form point at `p`'s own height when that already lies
/// within a sixteenth of the fit target, else the nearest closed-form point
/// at heights within `1e-3·scale` of `p`'s own (sampled at `1e-6·scale`,
/// refined by golden section), so a turning point of the section in `y` is
/// measured across, not along a line of constant height.
fn perp_distance(
    round: &CylindricalSurface,
    hole: &CylindricalSurface,
    p: Point3,
    scale: f64,
) -> f64 {
    let at = |y: f64| {
        [-1.0, 1.0]
            .into_iter()
            .filter_map(|side| perp_witness(round, hole, y, side))
            .map(|w| (w - p).length())
            .fold(f64::INFINITY, f64::min)
    };
    let (mut best, mut y0) = (at(p.y()), p.y());
    if best <= CYL_CYL_FIT_TARGET / 16.0 {
        return best;
    }
    let h = 1e-6 * scale;
    for k in -1000..=1000 {
        let y = f64::from(k).mul_add(h, p.y());
        let d = at(y);
        if d < best {
            (best, y0) = (d, y);
        }
    }
    let by_height = golden(at, y0 - h, y0 + h).min(best);
    // Where the section turns in `y` (the hole's top or bottom generator)
    // `x` moves as the square root of the height: read it by the hole's
    // angle there, smooth in it, within `1e-3` of `p`'s own.
    let (ho, hr) = (hole.origin(), hole.radius());
    let (ro, rr) = (round.origin(), round.radius());
    let on_angle = |phi: f64| {
        let (sin, cos) = phi.sin_cos();
        let (x, z) = (hr.mul_add(cos, ho.x()), hr.mul_add(sin, ho.z()));
        let dz = Dd::of(z).sub(Dd::of(ro.z()));
        let big = Dd::of(rr);
        let rise = big.mul(big).sub(dz.mul(dz));
        if rise.0 < 0.0 {
            return f64::INFINITY;
        }
        [-1.0, 1.0]
            .into_iter()
            .map(|side| {
                let y = Dd::of(ro.y()).add(Dd::of(side).mul(rise.sqrt())).value();
                (Point3::new(x, y, z) - p).length()
            })
            .fold(f64::INFINITY, f64::min)
    };
    let phi0 = (p.z() - ho.z()).atan2(p.x() - ho.x());
    let (mut best_phi, mut at_phi) = (on_angle(phi0), phi0);
    let step = 1e-6;
    for k in -1000..=1000 {
        let phi = f64::from(k).mul_add(step, phi0);
        let d = on_angle(phi);
        if d < best_phi {
            (best_phi, at_phi) = (d, phi);
        }
    }
    let by_angle = golden(on_angle, at_phi - step, at_phi + step).min(best_phi);
    by_height.min(by_angle)
}

/// [`perp_distance`] for the hammer pair.
fn hammer_distance(hole: &CylindricalSurface, p: Point3) -> f64 {
    perp_distance(&hammer_pair(0.0).0, hole, p, 1.0)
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
    assert_perp_exact_or_refused(round, hole, band_round, band_hole, witnesses, 1.0);
}

/// [`assert_hammer_exact_or_refused`] for any [`perp_witness`] pair, its
/// distances read at `scale`. Returns each order's outcome, round first:
/// `None` refused, else the number of curves.
fn assert_perp_exact_or_refused(
    round: &CylindricalSurface,
    hole: &CylindricalSurface,
    band_round: (f64, f64),
    band_hole: (f64, f64),
    witnesses: &[Point3],
    scale: f64,
) -> [Option<usize>; 2] {
    let mut outcomes = [None; 2];
    for w in witnesses {
        assert!(
            perp_distance(round, hole, *w, scale) < 1e-12 * scale.max(1.0),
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
    for (order, (a, b, band_a, band_b)) in [
        (round, hole, band_round, band_hole),
        (hole, round, band_hole, band_round),
    ]
    .into_iter()
    .enumerate()
    {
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
        outcomes[order] = Some(curves.len());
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
            let d = perp_distance(round, hole, *p, scale);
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
    outcomes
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

/// A round (radius `15k`) about a line along `x` through `(·, 21.5k,
/// 47.5k)` and a hole (radius `3k`) about a line along `y` through
/// `(−17k, ·, z_h)`, each origin moved along its axis (`round_x`,
/// `hole_y`) and each axis turned round when `reversed`: the same walls.
fn placed_perp_pair(
    k: f64,
    z_h: f64,
    (round_x, hole_y): (f64, f64),
    reversed: bool,
) -> (CylindricalSurface, CylindricalSurface) {
    let turn = if reversed { 1.0 } else { -1.0 };
    (
        cyl([round_x, 21.5 * k, 47.5 * k], [turn, 0.0, 0.0], 15.0 * k),
        cyl([-17.0 * k, hole_y, z_h], [0.0, turn, 0.0], 3.0 * k),
    )
}

/// The `[v0, v1]` band of `c` holding the points whose coordinate along the
/// axis' line (`x` for the round, `y` for the hole) lies in `[lo, hi]`.
fn band_along(c: &CylindricalSurface, (lo, hi): (f64, f64)) -> (f64, f64) {
    let p = |t: f64| {
        let o = c.origin();
        if c.axis().x() == 0.0 {
            Point3::new(o.x(), t, o.z())
        } else {
            Point3::new(t, o.y(), o.z())
        }
    };
    let (a, b) = (height(c, p(lo)), height(c, p(hi)));
    (a.min(b), a.max(b))
}

/// Bands holding the whole section of a [`placed_perp_pair`] at scale `k`:
/// the round over the hole's width along `x`, the hole over the round's
/// height along `y`, each a margin wider; the round's band first.
fn whole_section_bands(
    round: &CylindricalSurface,
    hole: &CylindricalSurface,
    k: f64,
) -> ((f64, f64), (f64, f64)) {
    (
        band_along(round, (-21.0 * k, -13.0 * k)),
        band_along(hole, (5.0 * k, 38.0 * k)),
    )
}

/// The deferred review witness of #2359: the hammer pair's arms beside its
/// tangency, with the round's origin moved `30 000` along its axis and the
/// hole's to `(−17, −29983, 59.5)`, its band moved with it. Read about the
/// stored origins, the hole-first algebraic sampler's `disc` rounded by
/// `1e-6`, read the tangency node as a gap and returned an oval 2.9e-6 from
/// the right arm at `y = 21.58`, before any qualification. Every placement
/// along either axis, either way round, with either axis reversed, now
/// reads as the pair at its section: refused, or exact through every
/// in-band witness, the same outcome in each operand order.
#[test]
fn the_hammer_pair_reads_alike_wherever_its_origins_lie() {
    // The round's band read as `x` in `[−17 − 41 + …]`: the three trims of
    // `an_axial_origin_does_not_widen_the_fog`, as world coordinates.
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
    let placements = [
        (0.0, 0.0),
        (30_000.0, 30_000.0),
        (-30_000.0, -30_000.0),
        (30_000.0, -30_000.0),
        (0.0, 30_000.0),
    ];
    for (round_band, hole_band, heights) in &cases {
        // At the origins of the hammer pair: `x = 41 − v` and `y = 17 − v`.
        let x_range = (41.0 - round_band.1, 41.0 - round_band.0);
        let y_range = (17.0 - hole_band.1, 17.0 - hole_band.0);
        let mut at_section = None;
        for reversed in [false, true] {
            for &(dr, dh) in &placements {
                let (round, hole) = placed_perp_pair(1.0, 59.5, (41.0 + dr, 17.0 - dh), reversed);
                let witnesses: Vec<Point3> = heights
                    .iter()
                    .map(|&(y, side)| perp_witness(&round, &hole, y, side).unwrap())
                    .collect();
                let outcome = assert_perp_exact_or_refused(
                    &round,
                    &hole,
                    band_along(&round, x_range),
                    band_along(&hole, y_range),
                    &witnesses,
                    1.0,
                );
                let first = *at_section.get_or_insert(outcome);
                assert_eq!(
                    outcome, first,
                    "placed ({dr}, {dh}), reversed {reversed}: {outcome:?} where the pair at its section reads {first:?}"
                );
            }
        }
    }
}

/// Every probe of `curves` (its samples and eight evaluations per sample)
/// lies within `limit` of the section of the [`perp_witness`] pair.
fn assert_on_perp_section(
    round: &CylindricalSurface,
    hole: &CylindricalSurface,
    curves: &[IntersectionCurve],
    (scale, limit): (f64, f64),
    what: &str,
) {
    for c in curves {
        let (t0, t1) = c.curve.domain();
        let n = 8 * c.points.len();
        #[allow(clippy::cast_precision_loss)]
        let along = (0..=n).map(|i| {
            ParametricCurve::evaluate(&c.curve, (t1 - t0).mul_add(i as f64 / n as f64, t0))
        });
        for p in c.points.iter().map(|ip| ip.point).chain(along) {
            let d = perp_distance(round, hole, p, scale);
            assert!(d <= limit, "{what}: {p:?} lies {d:e} off the section");
        }
    }
}

/// A conditioned pair (the hammer hole lowered to cross the round's wall
/// transversally) is read by the algebraic sampler wherever its origins lie
/// along their axes: the same walls give the same number of curves, every
/// probe on the section, in both orders and forms, at scales `1e-2` to
/// `1e2` and origins moved up to `1e6` along either axis. (Samples may
/// slide along the section: an oval's ends are bisected tangencies, which
/// the placement's rounding moves along it.) Only placements whose
/// stored-origin rounding reaches the clamp are read about the axes'
/// closest points (a bounded call): at the section the stored origins are
/// kept.
#[test]
fn transverse_readings_do_not_depend_on_where_the_origins_lie() {
    for k in [1e-2, 1.0, 1e2] {
        let at = |shift: (f64, f64)| {
            placed_perp_pair(
                k,
                52.0 * k,
                (41.0f64.mul_add(k, shift.0), 17.0f64.mul_add(k, -shift.1)),
                false,
            )
        };
        let (round, hole) = at((0.0, 0.0));
        assert!(cylinder_section_anchor(&round, &hole).is_none() || k > 1.0);
        for hole_first in [false, true] {
            let ordered = |(r, h): (CylindricalSurface, CylindricalSurface)| {
                if hole_first { (h, r) } else { (r, h) }
            };
            for fit in [CylCylFit::Direct, CylCylFit::Stable] {
                let (a, b) = ordered((round.clone(), hole.clone()));
                let reference = sample_cylinder_cylinder(&a, &b, fit, Some([None, None]))
                    .unwrap()
                    .expect("a transverse section");
                assert_on_perp_section(
                    &round,
                    &hole,
                    &reference,
                    (k, CYL_CYL_FIT_TARGET),
                    "at its section",
                );
                for shift in [(30_000.0, 30_000.0), (-30_000.0, 0.0), (1e6, -1e6)] {
                    let (a, b) = ordered(at(shift));
                    let reading = sample_cylinder_cylinder(&a, &b, fit, Some([None, None]))
                        .unwrap()
                        .expect("a transverse section, moved");
                    assert_eq!(reading.len(), reference.len(), "k {k}, {shift:?}, {fit:?}");
                    assert_on_perp_section(
                        &round,
                        &hole,
                        &reading,
                        (k, CYL_CYL_FIT_TARGET),
                        &format!("k {k}, {shift:?}, {fit:?}"),
                    );
                }
            }
        }
    }
}

/// [`transverse_readings_do_not_depend_on_where_the_origins_lie`] the same, with the bands real faces would hold (the whole section, a margin wider).
#[test]
fn transverse_readings_in_face_bands_do_not_depend_on_where_the_origins_lie() {
    for k in [1e-2, 1.0, 1e2] {
        let at = |shift: (f64, f64)| {
            placed_perp_pair(
                k,
                52.0 * k,
                (41.0f64.mul_add(k, shift.0), 17.0f64.mul_add(k, -shift.1)),
                false,
            )
        };
        let (round, hole) = at((0.0, 0.0));
        assert!(cylinder_section_anchor(&round, &hole).is_none() || k > 1.0);
        for hole_first in [false, true] {
            let ordered = |(r, h): (CylindricalSurface, CylindricalSurface)| {
                if hole_first { (h, r) } else { (r, h) }
            };
            for fit in [CylCylFit::Direct, CylCylFit::Stable] {
                let (a, b) = ordered((round.clone(), hole.clone()));
                let bands = |round: &CylindricalSurface, hole: &CylindricalSurface| {
                    let (r, h) = whole_section_bands(round, hole, k);
                    Some(if hole_first {
                        [Some(h), Some(r)]
                    } else {
                        [Some(r), Some(h)]
                    })
                };
                let reference = sample_cylinder_cylinder(&a, &b, fit, bands(&round, &hole))
                    .unwrap()
                    .expect("a transverse section");
                assert_on_perp_section(
                    &round,
                    &hole,
                    &reference,
                    (k, CYL_CYL_FIT_TARGET),
                    "at its section",
                );
                for shift in [(30_000.0, 30_000.0), (-30_000.0, 0.0), (1e6, -1e6)] {
                    let (moved_round, moved_hole) = at(shift);
                    let moved = bands(&moved_round, &moved_hole);
                    let (a, b) = ordered((moved_round, moved_hole));
                    let reading = sample_cylinder_cylinder(&a, &b, fit, moved)
                        .unwrap()
                        .expect("a transverse section, moved");
                    assert_eq!(reading.len(), reference.len(), "k {k}, {shift:?}, {fit:?}");
                    assert_on_perp_section(
                        &round,
                        &hole,
                        &reading,
                        (k, CYL_CYL_FIT_TARGET),
                        &format!("k {k}, {shift:?}, {fit:?}"),
                    );
                }
            }
        }
    }
}

/// Whether any probe of `curves` (samples and eight evaluations per sample)
/// lies farther than the fit target from the [`perp_witness`] pair's section.
fn any_off_perp_section(
    round: &CylindricalSurface,
    hole: &CylindricalSurface,
    curves: &[IntersectionCurve],
    scale: f64,
) -> bool {
    curves.iter().any(|c| {
        let (t0, t1) = c.curve.domain();
        let n = 8 * c.points.len();
        #[allow(clippy::cast_precision_loss)]
        let mut along = (0..=n).map(|i| {
            ParametricCurve::evaluate(&c.curve, (t1 - t0).mul_add(i as f64 / n as f64, t0))
        });
        c.points
            .iter()
            .map(|ip| ip.point)
            .chain(&mut along)
            .any(|p| perp_distance(round, hole, p, scale) > CYL_CYL_FIT_TARGET)
    })
}

/// The hammer pair with its hole raised or lowered `lift` against the
/// round's crest (a touch at `lift = 0`), at scales `1e-2` to `1e2`, both
/// origins moved `±30 000` along their axes. Read about the stored origins
/// (as on `main`), a bounded call's sampled sections there are up to
/// `1.2e-3` off the section, or refused, as the placement's rounding falls;
/// read about the closest points they are the pair's own readings at its
/// section, which near tangency can miss it as far. Held to the section,
/// every such reading, in either order and form, and every algebraic answer
/// a bounded call returns, lies within the fit target of the section or is
/// refused: no placement adds a reading off the section, and some readings
/// `main` returned off it are now on it or refused.
#[test]
fn far_bounded_readings_add_no_reading_off_the_section() {
    let lifts = [
        1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 0.0, -1e-10, -1e-8, -1e-6, -1e-4, -1e-3,
    ];
    let wide = Some([Some((-1e9, 1e9)), Some((-1e9, 1e9))]);
    let (mut main_off, mut read) = (0, 0);
    for k in [1e-2, 1.0, 1e2] {
        for lift in lifts {
            for shift in [30_000.0, -30_000.0] {
                let (round, hole) = placed_perp_pair(
                    k,
                    59.5f64.mul_add(k, lift * k),
                    (41.0f64.mul_add(k, shift), 17.0f64.mul_add(k, -shift)),
                    false,
                );
                assert!(cylinder_section_anchor(&round, &hole).is_some());
                for (a, b) in [(&round, &hole), (&hole, &round)] {
                    for fit in [CylCylFit::Direct, CylCylFit::Stable] {
                        let what = format!("k {k}, lift {lift:e}, shift {shift}, {fit:?}");
                        if let Some(curves) = sample_cylinder_cylinder(a, b, fit, wide).unwrap() {
                            read += 1;
                            assert!(
                                !any_off_perp_section(&round, &hole, &curves, k),
                                "{what}: a reading off the section"
                            );
                        }
                        if with_stored_origins(|| sample_cylinder_cylinder(a, b, fit, wide))
                            .unwrap()
                            .is_some_and(|c| any_off_perp_section(&round, &hole, &c, k))
                        {
                            main_off += 1;
                        }
                    }
                    if let Some(curves) = try_algebraic_intersection(
                        &AnalyticSurface::Cylinder(a),
                        &AnalyticSurface::Cylinder(b),
                        Some((-1e9, 1e9)),
                        Some((-1e9, 1e9)),
                    )
                    .unwrap()
                    {
                        assert!(
                            !any_off_perp_section(&round, &hole, &curves, k),
                            "k {k}, lift {lift:e}, shift {shift}: a bounded answer off the section"
                        );
                    }
                }
            }
        }
    }
    // The family reaches both: readings kept on the section, and stored-origin
    // readings off it.
    assert!(read > 0 && main_off > 0, "read {read}, main off {main_off}");
}

/// [`far_bounded_readings_add_no_reading_off_the_section`] the same, with the bands real faces would hold (the whole section, a margin wider).
#[test]
fn far_readings_in_face_bands_add_no_reading_off_the_section() {
    let lifts = [
        1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 0.0, -1e-10, -1e-8, -1e-6, -1e-4, -1e-3,
    ];
    let (mut main_off, mut read) = (0, 0);
    for k in [1e-2, 1.0, 1e2] {
        for lift in lifts {
            for shift in [30_000.0, -30_000.0] {
                let (round, hole) = placed_perp_pair(
                    k,
                    59.5f64.mul_add(k, lift * k),
                    (41.0f64.mul_add(k, shift), 17.0f64.mul_add(k, -shift)),
                    false,
                );
                assert!(cylinder_section_anchor(&round, &hole).is_some());
                let (band_round, band_hole) = whole_section_bands(&round, &hole, k);
                for (a, b, band_a, band_b) in [
                    (&round, &hole, band_round, band_hole),
                    (&hole, &round, band_hole, band_round),
                ] {
                    let wide = Some([Some(band_a), Some(band_b)]);
                    for fit in [CylCylFit::Direct, CylCylFit::Stable] {
                        let what = format!("k {k}, lift {lift:e}, shift {shift}, {fit:?}");
                        if let Some(curves) = sample_cylinder_cylinder(a, b, fit, wide).unwrap() {
                            read += 1;
                            assert!(
                                !any_off_perp_section(&round, &hole, &curves, k),
                                "{what}: a reading off the section"
                            );
                        }
                        if with_stored_origins(|| sample_cylinder_cylinder(a, b, fit, wide))
                            .unwrap()
                            .is_some_and(|c| any_off_perp_section(&round, &hole, &c, k))
                        {
                            main_off += 1;
                        }
                    }
                    if let Some(curves) = try_algebraic_intersection(
                        &AnalyticSurface::Cylinder(a),
                        &AnalyticSurface::Cylinder(b),
                        Some(band_a),
                        Some(band_b),
                    )
                    .unwrap()
                    {
                        assert!(
                            !any_off_perp_section(&round, &hole, &curves, k),
                            "k {k}, lift {lift:e}, shift {shift}: a bounded answer off the section"
                        );
                    }
                }
            }
        }
    }
    // The family reaches both: readings kept on the section, and stored-origin
    // readings off it.
    assert!(read > 0 && main_off > 0, "read {read}, main off {main_off}");
}

/// Wherever the stored origins' rounding stays within a sixteenth of the
/// clamp, and for every unbounded call wherever the origins lie, the
/// sampler reads exactly as before the closest-point form: the hammer pair
/// touching and either side of the touch, the drill touching a fillet's
/// cylinder (#1739's tangent holes) and a drill at and either side of
/// internal tangency with a bar (the cross-drill breakout family), in both
/// orders and forms, bit for bit, through the sampler and the algebraic
/// answer of bounded and unbounded calls.
#[test]
fn readings_about_the_stored_origins_are_unchanged() {
    let mut pairs = vec![
        (
            cyl([35.0, 10.0, -10.0], [0.0, 0.0, 1.0], 3.0),
            cyl([36.0, 0.0, 6.0], [0.0, 1.0, 0.0], 4.0),
            true,
        ),
        // Far along the axes: the stored origins cost the clamp its
        // digits, but an unbounded call reads them as it always has.
        (
            cyl([35.0, 10.0, -30_010.0], [0.0, 0.0, 1.0], 3.0),
            cyl([36.0, 30_000.0, 6.0], [0.0, 1.0, 0.0], 4.0),
            false,
        ),
    ];
    for r in [6.999, 7.0, 7.001] {
        pairs.push((
            cyl([-30.0, 0.0, 0.0], [1.0, 0.0, 0.0], 10.0),
            cyl([0.0, 3.0, -30.0], [0.0, 0.0, 1.0], r),
            true,
        ));
    }
    for lift in [1e-6, 1e-9, 0.0, -1e-9, -1e-6] {
        let (round, hole) = hammer_pair(lift);
        pairs.push((round, hole, true));
    }
    let band = Some([Some((-100.0, 100.0)), Some((-100.0, 100.0))]);
    for (c1, c2, ordinary) in &pairs {
        assert_eq!(cylinder_section_anchor(c1, c2).is_none(), *ordinary);
        for (a, b) in [(c1, c2), (c2, c1)] {
            for fit in [CylCylFit::Direct, CylCylFit::Stable] {
                let main = with_stored_origins(|| sample_cylinder_cylinder(a, b, fit, None));
                let unbounded = sample_cylinder_cylinder(a, b, fit, None);
                assert_eq!(format!("{unbounded:?}"), format!("{main:?}"));
                if *ordinary {
                    let bounded = sample_cylinder_cylinder(a, b, fit, band);
                    assert_eq!(format!("{bounded:?}"), format!("{main:?}"));
                }
            }
            let algebraic = |ranges: Option<(f64, f64)>| {
                format!(
                    "{:?}",
                    try_algebraic_intersection(
                        &AnalyticSurface::Cylinder(a),
                        &AnalyticSurface::Cylinder(b),
                        ranges,
                        ranges,
                    )
                )
            };
            assert_eq!(algebraic(None), with_stored_origins(|| algebraic(None)));
            if *ordinary {
                let range = Some((-100.0, 100.0));
                assert_eq!(algebraic(range), with_stored_origins(|| algebraic(range)));
            }
        }
    }
}

/// The review of #2370: readings about the closest points must be proved in
/// both directions within the bands, never taken on their probes alone.
/// Grid 32, a round of radius 15 along `x` and a hole of radius 3 along
/// `y`, every combination of axis senses, both operand orders, bands read
/// from the same world ranges:
///
/// 1. The round's origin `1 000 041` along `x`, the hole's `−999 983` along
///    `y` and raised to `z = 65.49549228044306`, so it dips `0.0045` into the
///    round's crest: the section is one small oval through
///    `(−17 ± 0.164395857022125, 21.5, 62.5)`, narrower than a grid step on
///    the round. Round first, every sample angle missed it and the reading
///    came back empty.
/// 2. The round's origin `30 041` along `x`, the hole's `−29 983` along `y`
///    and lowered `1e-6`, trimmed to `y ∈ [21.50994, 21.51006]`: no probe of
///    either reading lay in that sliver, which let both through, missing both
///    arms at `y = 21.51` by more than `3e-6` (hole first `6.83e-4`).
///
/// Each is now refused, or exact through in-band witnesses on both arms.
#[test]
fn closest_point_readings_are_proved_both_ways_or_refused() {
    type Case = (
        [f64; 3],
        [f64; 3],
        (f64, f64),
        (f64, f64),
        &'static [(f64, f64)],
    );
    let cases: [Case; 2] = [
        (
            [1_000_041.0, 21.5, 47.5],
            [-17.0, -999_983.0, 65.495_492_280_443_06],
            (-17.4, -16.6),
            (21.1, 21.9),
            &[(21.5, -1.0), (21.5, 1.0), (21.7, -1.0), (21.7, 1.0)],
        ),
        (
            [30_041.0, 21.5, 47.5],
            [-17.0, -29_983.0, 59.499_999],
            (-17.2, -16.8),
            (21.509_94, 21.510_06),
            &[(21.51, -1.0), (21.51, 1.0)],
        ),
    ];
    for (round_origin, hole_origin, x_range, y_range, heights) in cases {
        for (round_sense, hole_sense) in [(-1.0, -1.0), (1.0, -1.0), (-1.0, 1.0), (1.0, 1.0)] {
            let round = cyl(round_origin, [round_sense, 0.0, 0.0], 15.0);
            let hole = cyl(hole_origin, [0.0, hole_sense, 0.0], 3.0);
            assert!(cylinder_section_anchor(&round, &hole).is_some());
            let (band_round, band_hole) = (band_along(&round, x_range), band_along(&hole, y_range));
            let witnesses: Vec<Point3> = heights
                .iter()
                .map(|&(y, side)| perp_witness(&round, &hole, y, side).unwrap())
                .collect();
            // The sampler never answers a crossing section with nothing.
            for (a, b, bands) in [
                (&round, &hole, [Some(band_round), Some(band_hole)]),
                (&hole, &round, [Some(band_hole), Some(band_round)]),
            ] {
                for fit in [CylCylFit::Direct, CylCylFit::Stable] {
                    let reading = sample_cylinder_cylinder(a, b, fit, Some(bands)).unwrap();
                    assert!(
                        reading.as_ref().is_none_or(|c| !c.is_empty()),
                        "{round_origin:?} {round_sense} {hole_sense} {fit:?}: an empty reading"
                    );
                }
            }
            assert_perp_exact_or_refused(&round, &hole, band_round, band_hole, &witnesses, 1.0);
        }
    }
}

/// Every probe of `curves` (samples and eight evaluations per sample) lies
/// within the fit target of the section `distance` measures, and every
/// witness within the fit target of the curves.
fn assert_probes_and_witnesses(
    curves: &[IntersectionCurve],
    distance: &dyn Fn(Point3) -> f64,
    witnesses: &[Point3],
    what: &str,
) {
    for c in curves {
        let (t0, t1) = c.curve.domain();
        let n = 8 * c.points.len().max(16);
        #[allow(clippy::cast_precision_loss)]
        let along = (0..=n).map(|i| {
            ParametricCurve::evaluate(&c.curve, (t1 - t0).mul_add(i as f64 / n as f64, t0))
        });
        for p in c.points.iter().map(|ip| ip.point).chain(along) {
            let d = distance(p);
            assert!(
                d <= CYL_CYL_FIT_TARGET,
                "{what}: {p:?} lies {d:e} off the section"
            );
        }
    }
    for w in witnesses {
        let d = curves
            .iter()
            .map(|c| curve_distance(&c.curve, *w))
            .fold(f64::INFINITY, f64::min);
        assert!(
            d <= CYL_CYL_FIT_TARGET,
            "{what}: witness {w:?} lies {d:e} from the result"
        );
    }
}

/// The recheck of #2370 at `929b5dea`, grid 32, both operand orders:
///
/// 1. A radius-`0.015` cylinder along `+x` with its origin at `2⁵²`, band
///    `[−2⁵² − 8, −2⁵² + 8]`, and a radius-`0.003` one along `(1, 1, 0)/√2`
///    through `(0, 0.5, 0.01799549228044306)`, band `[−0.708, −0.706]`: an
///    oval through `(−0.5 ± 0.000232490850599, 0, 0.015)`. The closest points'
///    parameters, read `2⁵²` out, put `t₂` `0.35` off, the band clipped to an
///    unwidened extent inverted, and the first order returned nothing.
/// 2. The sliver pair with the round's band left out and the hole's band at
///    `y ∈ [23.99994, 24.00006]`: the marcher searched its default `[−1, 1]`
///    along the round and the qualification proved that range, not the
///    section, empty, so both orders returned nothing where two arms cross.
///
/// Each is now refused, or every probe on the section and every witness
/// traced. The section is read in closed form: on the first cylinder at
/// angle `φ`, the second holds `x = y_A − 0.5 ± √(2r_B² − 2(z_A − z_B)²)`.
#[test]
fn far_and_one_band_readings_are_proved_or_refused() {
    // Case 1.
    let far = 2f64.powi(52);
    let thin = cyl([far, 0.0, 0.0], [1.0, 0.0, 0.0], 0.015);
    let z_b = 0.017_995_492_280_443_06;
    let diagonal = cyl([0.0, 0.5, z_b], [1.0, 1.0, 0.0], 0.003);
    let at = |phi: f64, side: f64| {
        let (sin, cos) = phi.sin_cos();
        let (y, z) = (0.015 * cos, 0.015 * sin);
        let dz = Dd::of(z).sub(Dd::of(z_b));
        let reach = Dd::of(2.0 * 0.003 * 0.003).sub(Dd::of(2.0).mul(dz.mul(dz)));
        (reach.0 >= 0.0).then(|| {
            let x = Dd::of(y)
                .sub(Dd::of(0.5))
                .add(Dd::of(side).mul(reach.sqrt()));
            Point3::new(x.value(), y, z)
        })
    };
    let distance = |p: Point3| {
        let to = |phi: f64| {
            [-1.0, 1.0]
                .into_iter()
                .filter_map(|side| at(phi, side))
                .map(|w| (w - p).length())
                .fold(f64::INFINITY, f64::min)
        };
        let phi0 = p.z().atan2(p.y());
        let step = 1e-5;
        let (mut best, mut at_phi) = (to(phi0), phi0);
        for k in -2000..=2000 {
            let phi = f64::from(k).mul_add(step, phi0);
            if to(phi) < best {
                (best, at_phi) = (to(phi), phi);
            }
        }
        golden(to, at_phi - step, at_phi + step).min(best)
    };
    let witnesses: Vec<Point3> = [-1.0, 1.0]
        .map(|side| at(std::f64::consts::FRAC_PI_2, side).unwrap())
        .to_vec();
    for w in &witnesses {
        assert!((w.x() + 0.5).abs() > 2.3e-4 && (w.x() + 0.5).abs() < 2.4e-4);
    }
    let (band_thin, band_diagonal) = ((-far - 8.0, -far + 8.0), (-0.708, -0.706));
    for (a, b, band_a, band_b) in [
        (&thin, &diagonal, band_thin, band_diagonal),
        (&diagonal, &thin, band_diagonal, band_thin),
    ] {
        match intersect_analytic_analytic_bounded(
            AnalyticSurface::Cylinder(a),
            AnalyticSurface::Cylinder(b),
            32,
            Some(band_a),
            Some(band_b),
        ) {
            Err(MathError::ConvergenceFailure { .. }) => {}
            Err(e) => panic!("unexpected error {e:?}"),
            Ok(curves) => assert_probes_and_witnesses(&curves, &distance, &witnesses, "2⁵² pair"),
        }
    }

    // Case 2.
    let round = cyl([30_041.0, 21.5, 47.5], [-1.0, 0.0, 0.0], 15.0);
    let hole = cyl([-17.0, -29_983.0, 59.499_999], [0.0, -1.0, 0.0], 3.0);
    let band_hole = (-30_007.000_06, -30_006.999_94);
    let witnesses = [-1.0, 1.0].map(|side| perp_witness(&round, &hole, 24.0, side).unwrap());
    let distance = |p: Point3| perp_distance(&round, &hole, p, 1.0);
    for (a, b, band_a, band_b) in [
        (&round, &hole, None, Some(band_hole)),
        (&hole, &round, Some(band_hole), None),
    ] {
        match intersect_analytic_analytic_bounded(
            AnalyticSurface::Cylinder(a),
            AnalyticSurface::Cylinder(b),
            32,
            band_a,
            band_b,
        ) {
            Err(MathError::ConvergenceFailure { .. }) => {}
            Err(e) => panic!("unexpected error {e:?}"),
            Ok(curves) => assert_probes_and_witnesses(&curves, &distance, &witnesses, "one band"),
        }
    }
}

/// The recheck of #2370 at `522400c2`, grid 32, both operand orders:
///
/// 1. The `2⁵²` pair of [`far_and_one_band_readings_are_proved_or_refused`]
///    with the diagonal cylinder through `(0, 0.75, 0.01799549228044306)`,
///    band `[−1.062, −1.059]`: an oval through
///    `(−0.75 ± 0.000232490850599, 0, 0.015)`. The coverage proof read its
///    cells about the stored origin, `2⁵²` out, where every parameter and
///    midpoint rounds to a grid of half a unit; a ball sized for an exact
///    midpoint missed the oval, and the first order returned nothing.
/// 2. The one-band sliver of the same test with the round's origin at
///    `x = 2⁵²⁰`, along its own axis: the section's extent does not round
///    to finite values there, and the qualification read the missing band
///    as the marcher's default `[−1, 1]`; the hole first returned nothing
///    where both arms cross `y = 24`.
///
/// Each is now refused, or every probe on the section and every witness
/// traced. The section is read in closed form as in that test.
#[test]
fn rounded_cells_and_unread_extents_are_refused_or_exact() {
    // Case 1.
    let far = 2f64.powi(52);
    let thin = cyl([far, 0.0, 0.0], [1.0, 0.0, 0.0], 0.015);
    let (y_b, z_b) = (0.75, 0.017_995_492_280_443_06);
    let diagonal = cyl([0.0, y_b, z_b], [1.0, 1.0, 0.0], 0.003);
    let at = |phi: f64, side: f64| {
        let (sin, cos) = phi.sin_cos();
        let (y, z) = (0.015 * cos, 0.015 * sin);
        let dz = Dd::of(z).sub(Dd::of(z_b));
        let reach = Dd::of(2.0 * 0.003 * 0.003).sub(Dd::of(2.0).mul(dz.mul(dz)));
        (reach.0 >= 0.0).then(|| {
            let x = Dd::of(y)
                .sub(Dd::of(y_b))
                .add(Dd::of(side).mul(reach.sqrt()));
            Point3::new(x.value(), y, z)
        })
    };
    let distance = |p: Point3| {
        let to = |phi: f64| {
            [-1.0, 1.0]
                .into_iter()
                .filter_map(|side| at(phi, side))
                .map(|w| (w - p).length())
                .fold(f64::INFINITY, f64::min)
        };
        let phi0 = p.z().atan2(p.y());
        let step = 1e-5;
        let (mut best, mut at_phi) = (to(phi0), phi0);
        for k in -2000..=2000 {
            let phi = f64::from(k).mul_add(step, phi0);
            if to(phi) < best {
                (best, at_phi) = (to(phi), phi);
            }
        }
        golden(to, at_phi - step, at_phi + step).min(best)
    };
    let witnesses: Vec<Point3> = [-1.0, 1.0]
        .map(|side| at(std::f64::consts::FRAC_PI_2, side).unwrap())
        .to_vec();
    for w in &witnesses {
        assert!((w.x() + 0.75).abs() > 2.3e-4 && (w.x() + 0.75).abs() < 2.4e-4);
        // On the diagonal's band, which holds the whole oval.
        let v = (w.x() + w.y() - y_b) / 2f64.sqrt();
        assert!(v > -1.062 && v < -1.059, "witness at {v}");
    }
    let (band_thin, band_diagonal) = ((-far - 8.0, -far + 8.0), (-1.062, -1.059));
    for (a, b, band_a, band_b) in [
        (&thin, &diagonal, band_thin, band_diagonal),
        (&diagonal, &thin, band_diagonal, band_thin),
    ] {
        match intersect_analytic_analytic_bounded(
            AnalyticSurface::Cylinder(a),
            AnalyticSurface::Cylinder(b),
            32,
            Some(band_a),
            Some(band_b),
        ) {
            Err(MathError::ConvergenceFailure { .. }) => {}
            Err(e) => panic!("unexpected error {e:?}"),
            Ok(curves) => assert_probes_and_witnesses(&curves, &distance, &witnesses, "2⁵² pair"),
        }
    }

    // Case 2.
    let round = cyl([2f64.powi(520), 21.5, 47.5], [-1.0, 0.0, 0.0], 15.0);
    let hole = cyl([-17.0, -29_983.0, 59.499_999], [0.0, -1.0, 0.0], 3.0);
    let band_hole = (-30_007.000_06, -30_006.999_94);
    let witnesses = [-1.0, 1.0].map(|side| perp_witness(&round, &hole, 24.0, side).unwrap());
    let distance = |p: Point3| perp_distance(&round, &hole, p, 1.0);
    for (a, b, band_a, band_b) in [
        (&round, &hole, None, Some(band_hole)),
        (&hole, &round, Some(band_hole), None),
    ] {
        match intersect_analytic_analytic_bounded(
            AnalyticSurface::Cylinder(a),
            AnalyticSurface::Cylinder(b),
            32,
            band_a,
            band_b,
        ) {
            Err(MathError::ConvergenceFailure { .. }) => {}
            Err(e) => panic!("unexpected error {e:?}"),
            Ok(curves) => {
                assert_probes_and_witnesses(&curves, &distance, &witnesses, "2⁵²⁰ sliver");
            }
        }
    }
}
