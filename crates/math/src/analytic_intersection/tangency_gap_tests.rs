//! The cylinder-cylinder sampler's reading of a hidden gap between two
//! windows (#2375 follow-up).
//!
//! The K10 drill (radius 7 along `z` at `y = 3 + dy`) inside a radius-10 bar
//! along `x`: for `dy < 0` the drill stops `|dy|` short of the bar's wall and
//! the section is two loops either side of a bridge; for `dy > 0` it breaks
//! through and the section is one loop. The sampler's `-tol` clamp is in
//! squared lengths, so at a hundredth of the scale it read the drill
//! `3e-10` short of the wall as touching it and joined the two loops. A dip
//! between two firmly read windows now splits them wherever the gap it opens
//! is wider than the tangency band, at every scale and in either order; every
//! other reading, the nearly parallel pairs whose discriminants all lie
//! inside the clamp among them, is the clamp's own, bit for bit.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::*;

/// The K10 bar and drill at `scale`, the drill's axis at `y = 3 + dy`, the
/// bar's and the drill's seams turned by `spin`.
fn k10(scale: f64, dy: f64, spin: [f64; 2]) -> (CylindricalSurface, CylindricalSurface) {
    let bar = CylindricalSurface::with_ref_dir(
        Point3::new(-30.0 * scale, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        10.0 * scale,
        Vec3::new(0.0, spin[0].cos(), spin[0].sin()),
    )
    .unwrap();
    let drill = CylindricalSurface::with_ref_dir(
        Point3::new(0.0, (3.0 + dy) * scale, -30.0 * scale),
        Vec3::new(0.0, 0.0, 1.0),
        7.0 * scale,
        Vec3::new(spin[1].cos(), spin[1].sin(), 0.0),
    )
    .unwrap();
    (bar, drill)
}

const SPINS: [[f64; 2]; 4] = [[0.0, 0.0], [0.7, 0.0], [0.0, 1.3], [2.0, 2.5]];

fn sampled(c1: &CylindricalSurface, c2: &CylindricalSurface) -> Option<Vec<IntersectionCurve>> {
    sample_cylinder_cylinder(c1, c2, CylCylFit::Direct, None).unwrap()
}

/// Distance of `p` from a cylinder, in closed form.
fn off(c: &CylindricalSurface, p: Point3) -> f64 {
    let q = p - c.origin();
    let radial = q - c.axis() * q.dot(c.axis());
    (radial.length() - c.radius()).abs()
}

/// Every sample of `curves`, and eight evaluations per sample interval,
/// within the fit target of both walls.
fn assert_on_both_walls(
    c1: &CylindricalSurface,
    c2: &CylindricalSurface,
    curves: &[IntersectionCurve],
    label: &str,
) {
    use crate::traits::ParametricCurve;
    for c in curves {
        let (t0, t1) = c.curve.domain();
        let n = 8 * c.points.len();
        #[allow(clippy::cast_precision_loss)]
        let along = (0..=n).map(|i| {
            ParametricCurve::evaluate(&c.curve, (t1 - t0).mul_add(i as f64 / n as f64, t0))
        });
        for p in c.points.iter().map(|ip| ip.point).chain(along) {
            let worst = off(c1, p).max(off(c2, p));
            assert!(worst <= CYL_CYL_FIT_TARGET, "{label}: {p:?} {worst:e} off");
        }
    }
}

/// The bridge's two loops and the slot's one, read on the bar's angle (a
/// hidden dip) and on the drill's (all-angle branches, or one window), at
/// every scale the welds still resolve, every seam, in both orders. At full
/// scale, where the clamp alone decides the same, the reading (or refusal)
/// is its own bit for bit; at a hundredth of the scale the clamp joined the
/// bridge's loops.
#[test]
fn k10_gap_is_read_at_every_scale() {
    for scale in [1.0, 0.1, 0.01, 1e-3] {
        for spin in SPINS {
            for dy in [-2e-7, -3e-8, 3e-8, 2e-7] {
                let (bar, drill) = k10(scale, dy, spin);
                for (c1, c2, first) in [(&bar, &drill, "bar"), (&drill, &bar, "drill")] {
                    let label = format!("scale {scale}, spin {spin:?}, dy {dy}, {first} first");
                    let read = sampled(c1, c2);
                    if scale >= 1.0 {
                        let clamp = with_clamp_only(|| sampled(c1, c2));
                        assert_eq!(
                            format!("{read:?}"),
                            format!("{clamp:?}"),
                            "{label}: the full-scale reading changed"
                        );
                    }
                    // At full scale one order is refused for some seams (the
                    // fit or the turning point), as it always was, and phase
                    // FF reads the other; below it every order reads.
                    let Some(curves) = read else {
                        assert!(scale >= 1.0, "{label}: refused");
                        continue;
                    };
                    let want = if dy < 0.0 { 2 } else { 1 };
                    assert_eq!(curves.len(), want, "{label}: loops");
                    assert_on_both_walls(c1, c2, &curves, &label);
                    if want == 2 {
                        // The loops pass the bridge `√(2 g R)`-ish apart: far
                        // past the linear tolerance even at the smallest scale.
                        let gap = curves[0]
                            .points
                            .iter()
                            .flat_map(|a| {
                                curves[1]
                                    .points
                                    .iter()
                                    .map(move |b| (a.point - b.point).length())
                            })
                            .fold(f64::INFINITY, f64::min);
                        assert!(gap > 10.0 * Tolerance::new().linear, "{label}: gap {gap:e}");
                    }
                }
            }
        }
    }
    // The defect itself: the clamp alone joins the small bridge's loops.
    let (bar, drill) = k10(0.01, -3e-8, [0.0, 0.0]);
    assert_eq!(with_clamp_only(|| sampled(&bar, &drill)).unwrap().len(), 1);
}

/// Within the tangency band (`1e-9 · (r₁ + r₂)`) and at exact tangency the
/// reading is the clamp's, bit for bit, at every scale: the contact is left
/// to the tangent-contact gate, as before.
#[test]
fn tangency_band_keeps_the_clamp_reading() {
    for scale in [1.0, 0.1, 0.01, 1e-3] {
        for spin in SPINS {
            for dy in [-1e-8, -5e-9, 0.0, 5e-9, 1e-8] {
                let (bar, drill) = k10(scale, dy, spin);
                for (c1, c2) in [(&bar, &drill), (&drill, &bar)] {
                    let read = sample_cylinder_cylinder(c1, c2, CylCylFit::Direct, None);
                    let clamp = with_clamp_only(|| {
                        sample_cylinder_cylinder(c1, c2, CylCylFit::Direct, None)
                    });
                    assert_eq!(
                        format!("{read:?}"),
                        format!("{clamp:?}"),
                        "scale {scale}, spin {spin:?}, dy {dy}"
                    );
                }
            }
        }
    }
}

/// Nearly parallel pairs (the bounded-cylinder review's, axes `z` and
/// `(s, 0, √(1 − s²))`, radii 5 and `r₂`, the second axis `offset` along
/// `y`): every `disc` scales with `1 − α²` and many lie inside the clamp, so
/// no dip is read between firm windows and the algebraic reading, or its
/// refusal to the marcher, is the clamp's bit for bit, in either order,
/// bounded and not.
#[test]
fn nearly_parallel_readings_are_unchanged() {
    let band = Some((-1.0, 1.0));
    let mut kept = 0;
    for s in [1e-4, 1e-3, 3e-3, 1e-2] {
        for offset in [0.0, 1e-4, 1e-3, 1e-2, 0.1] {
            for r2 in [5.0, 5.0f64.next_up(), 5.01, 4.99] {
                let c1 = CylindricalSurface::new(
                    Point3::new(0.0, 0.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    5.0,
                )
                .unwrap();
                let c2 = CylindricalSurface::new(
                    Point3::new(0.0, offset, 0.0),
                    Vec3::new(s, 0.0, s.mul_add(-s, 1.0).sqrt()),
                    r2,
                )
                .unwrap();
                for (a, b) in [(&c1, &c2), (&c2, &c1)] {
                    for bands in [(None, None), (band, band)] {
                        let read = || {
                            try_algebraic_intersection(
                                &AnalyticSurface::Cylinder(a),
                                &AnalyticSurface::Cylinder(b),
                                bands.0,
                                bands.1,
                            )
                        };
                        let now = read();
                        kept += usize::from(matches!(now, Ok(Some(_))));
                        assert_eq!(
                            format!("{now:?}"),
                            format!("{:?}", with_clamp_only(read)),
                            "s {s}, offset {offset}, r2 {r2}, bands {bands:?}"
                        );
                    }
                }
            }
        }
    }
    // Not a family the sampler refuses wholesale: the comparison covers
    // readings it keeps.
    assert!(kept > 0);
}
