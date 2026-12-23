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
    k10_at(scale, dy, spin, Vec3::new(0.0, 0.0, 0.0))
}

/// The K10 pair at `scale`, both operands then moved by `shift`.
fn k10_at(
    scale: f64,
    dy: f64,
    spin: [f64; 2],
    shift: Vec3,
) -> (CylindricalSurface, CylindricalSurface) {
    let bar = CylindricalSurface::with_ref_dir(
        Point3::new(-30.0 * scale, 0.0, 0.0) + shift,
        Vec3::new(1.0, 0.0, 0.0),
        10.0 * scale,
        Vec3::new(0.0, spin[0].cos(), spin[0].sin()),
    )
    .unwrap();
    let drill = CylindricalSurface::with_ref_dir(
        Point3::new(0.0, (3.0 + dy) * scale, -30.0 * scale) + shift,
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

/// The algebraic reading of a K10 pair at `scale`, bounded by the faces'
/// bands (`[0, 60 · scale]` along each axis from its stored origin) or not.
fn algebraic(
    c1: &CylindricalSurface,
    c2: &CylindricalSurface,
    scale: f64,
    bounded: bool,
) -> Result<Option<Vec<IntersectionCurve>>, MathError> {
    let band = bounded.then_some((0.0, 60.0 * scale));
    try_algebraic_intersection(
        &AnalyticSurface::Cylinder(c1),
        &AnalyticSurface::Cylinder(c2),
        band,
        band,
    )
}

const SHIFTS: [[f64; 3]; 6] = [
    [0.0, 0.0, 0.0],
    [2000.0, 0.0, 0.0],
    [5000.0, 0.0, 0.0],
    [-3000.0, 0.0, 0.0],
    [0.0, 0.0, 2000.0],
    [700.0, -900.0, 1300.0],
];

/// #2375 review: the K10 pair read where it lies and moved after scaling,
/// from a hundredth of the scale down to `1e-5`, every seam, both orders,
/// bounded and not. Every reading is the true loop count with every sample
/// on both walls, or a refusal (`ConvergenceFailure`, which stops the
/// marcher too), never the other count: 2000 out the stored origins' rounding
/// (`2.4e-10`) hid the bridge's dip (`-1.7e-10`) and joined its loops, and at
/// `7e-4` the flanks' discriminants (`8.3e-8`) fell under the absolute
/// `1e-7` firmness and did the same. The review's own cells (a hundredth of
/// the scale 2000 and 5000 out, the bridge at `7e-4` and `8e-4` where it
/// lies) read.
#[test]
fn k10_reads_or_refuses_wherever_it_lies() {
    let mut refused = 0;
    // The review's cells: a hundredth of the scale (index 0) moved 2000 and
    // 5000 (shifts 1 and 2), and the bridge at `8e-4` and `7e-4` (indices 3
    // and 4) where it lies (shift 0).
    let scales = [1e-2, 3e-3, 1e-3, 8e-4, 7e-4, 5e-4, 3e-4, 1e-4, 1e-5];
    for (s_at, scale) in scales.into_iter().enumerate() {
        for (k_at, shift) in SHIFTS.into_iter().enumerate() {
            let at = Vec3::new(shift[0], shift[1], shift[2]);
            for spin in SPINS {
                for dy in [-2e-7, -3e-8, 3e-8, 2e-7] {
                    let (bar, drill) = k10_at(scale, dy, spin, at);
                    for (c1, c2, first) in [(&bar, &drill, "bar"), (&drill, &bar, "drill")] {
                        for bounded in [false, true] {
                            let label = format!(
                                "scale {scale}, shift {shift:?}, spin {spin:?}, dy {dy}, \
                                 {first} first, bounded {bounded}"
                            );
                            let must_read = (s_at == 0 && (k_at == 1 || k_at == 2))
                                || ((s_at == 3 || s_at == 4) && k_at == 0 && dy < 0.0);
                            match algebraic(c1, c2, scale, bounded) {
                                Ok(Some(curves)) => {
                                    let want = if dy < 0.0 { 2 } else { 1 };
                                    assert_eq!(curves.len(), want, "{label}: loops");
                                    assert_on_both_walls(c1, c2, &curves, &label);
                                }
                                Err(MathError::ConvergenceFailure { .. }) if !must_read => {
                                    refused += 1;
                                }
                                other => panic!("{label}: {other:?}"),
                            }
                        }
                    }
                }
            }
        }
    }
    // Not refused wholesale: the comparison covers readings it keeps.
    assert!(refused > 0);
    // The defects themselves: about the stored origins 2000 out, and with
    // the absolute firmness at `7e-4`, the bridge's loops join.
    let (bar, drill) = k10_at(1e-2, -3e-8, [0.0, 0.0], Vec3::new(2000.0, 0.0, 0.0));
    assert_eq!(
        with_stored_origins(|| sampled(&bar, &drill)).unwrap().len(),
        1
    );
    let (bar, drill) = k10(7e-4, -3e-8, [0.0, 0.0]);
    assert_eq!(with_clamp_only(|| sampled(&bar, &drill)).unwrap().len(), 1);
}

/// The nearly parallel pairs of `nearly_parallel_readings_are_unchanged`
/// moved far from the origin (and along their axes, which grows the stored
/// origins' rounding): still the clamp's reading bit for bit, in either
/// order, bounded and not.
#[test]
fn far_nearly_parallel_readings_are_unchanged() {
    let band = Some((-1.0, 1.0));
    let mut kept = 0;
    for shift in [
        [2000.0, 0.0, 0.0],
        [0.0, 0.0, 5000.0],
        [700.0, -900.0, 1300.0],
    ] {
        let at = Vec3::new(shift[0], shift[1], shift[2]);
        for s in [1e-4, 1e-3, 1e-2] {
            for offset in [0.0, 1e-3, 0.1] {
                for r2 in [5.0, 5.0f64.next_up(), 5.01] {
                    let c1 = CylindricalSurface::new(
                        Point3::new(0.0, 0.0, 0.0) + at,
                        Vec3::new(0.0, 0.0, 1.0),
                        5.0,
                    )
                    .unwrap();
                    let c2 = CylindricalSurface::new(
                        Point3::new(0.0, offset, 0.0) + at,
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
                                "shift {shift:?}, s {s}, offset {offset}, r2 {r2}, \
                                 bands {bands:?}"
                            );
                        }
                    }
                }
            }
        }
    }
    assert!(kept > 0);
}

/// The K10 bands (`c1`'s then `c2`'s, from each stored origin) at `scale`:
/// the bar over `x ∈ [x0, 30]`, the drill over `z ∈ [z0, 30]`, either left
/// out where `None`.
fn k10_bands(scale: f64, x0: Option<f64>, z0: Option<f64>) -> [Option<(f64, f64)>; 2] {
    [
        x0.map(|x| ((30.0 + x) * scale, 60.0 * scale)),
        z0.map(|z| ((30.0 + z) * scale, 60.0 * scale)),
    ]
}

/// #2375 review (round 4): the K10 neck lies at `(0, 10, 0)`; a bounded
/// call whose bands keep the faces clear of it (the bar from `x = 6.8`, or
/// the drill from `z = 9.95`, or both, the other band whole or left out)
/// is never refused there, at any scale, seam or placement, in either
/// order: the faces never come near the contact. Where the whole bands
/// refuse the neck, the trimmed reading is the `-tol` clamp's own, bit for
/// bit, and the refusal counter stays at zero. A trimmed bar alone still
/// crosses the drill (at `x ∈ [6.8, 7]`): that section is read, on both
/// walls. Before, the neck refused every bounded call, wherever its bands.
#[test]
fn a_neck_outside_a_band_is_read_as_the_clamp_reads_it() {
    let shifts = [Vec3::new(0.0, 0.0, 0.0), Vec3::new(2000.0, 0.0, 0.0)];
    let trims = [
        (Some(6.8), Some(9.95)),
        (Some(6.8), Some(-30.0)),
        (Some(6.8), None),
        (Some(-30.0), Some(9.95)),
        (None, Some(9.95)),
    ];
    let mut whole_refused = 0;
    for scale in [1e-2, 1e-3, 7e-4, 5e-4, 1e-4] {
        for &shift in &shifts {
            for spin in SPINS {
                for dy in [-2e-7, -3e-8, 3e-8, 2e-7] {
                    let (bar, drill) = k10_at(scale, dy, spin, shift);
                    for (x0, z0) in trims {
                        let bands = k10_bands(scale, x0, z0);
                        let whole = k10_bands(scale, x0.map(|_| -30.0), z0.map(|_| -30.0));
                        for (c1, c2, bands, whole, first) in [
                            (&bar, &drill, bands, whole, "bar"),
                            (
                                &drill,
                                &bar,
                                [bands[1], bands[0]],
                                [whole[1], whole[0]],
                                "drill",
                            ),
                        ] {
                            let label = format!(
                                "scale {scale}, shift {shift:?}, spin {spin:?}, dy {dy}, \
                                 trims {x0:?}/{z0:?}, {first} first"
                            );
                            for fit in [CylCylFit::Direct, CylCylFit::Stable] {
                                let scope = UnresolvedSectionScope::enter();
                                let read = sample_cylinder_cylinder(c1, c2, fit, Some(bands));
                                assert!(read.is_ok(), "{label}, {fit:?}: refused");
                                assert_eq!(scope.refused(), 0, "{label}, {fit:?}: counted");
                                let refused =
                                    sample_cylinder_cylinder(c1, c2, fit, Some(whole)).is_err();
                                if refused {
                                    whole_refused += 1;
                                    let clamp = with_clamp_only(|| {
                                        sample_cylinder_cylinder(c1, c2, fit, Some(bands))
                                    });
                                    assert_eq!(
                                        format!("{read:?}"),
                                        format!("{clamp:?}"),
                                        "{label}, {fit:?}: not the clamp's reading"
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    // The neck the trims clear is one the whole bands refuse.
    assert!(whole_refused > 0, "no whole-band refusal to clear");
    // The trimmed bar still crosses the drill, and that section is read.
    let (bar, drill) = k10(7e-4, 3e-8, [0.0, 0.0]);
    let curves = try_algebraic_intersection(
        &AnalyticSurface::Cylinder(&bar),
        &AnalyticSurface::Cylinder(&drill),
        k10_bands(7e-4, Some(6.8), None)[0],
        None,
    )
    .unwrap()
    .unwrap();
    assert!(!curves.is_empty(), "the crossing at x ∈ [6.8, 7] was lost");
    assert_on_both_walls(&bar, &drill, &curves, "trimmed bar");
}

/// #2375 review (round 4): a neck inside the bands (both whole, or one
/// starting half a unit before it, `x ≥ −0.5` or `z ≥ −0.5`), or with a band
/// left out, is refused as before in both orders and counted by
/// [`UnresolvedSectionScope`] as the sampler's quality refusal. A neck half a
/// unit past a band's edge (`x ≥ 0.5` or `z ≥ 0.5`) is refused, or read only
/// where every sampled point of its window lies past that edge (the other
/// wall's rulings at the neck lie wholly at `x = 7 cos u` or `z = 10 sin u`),
/// and then exactly as the clamp alone reads it, as before #2375.
#[test]
fn a_neck_inside_or_near_the_bands_is_still_refused() {
    let scale = 7e-4;
    let (bar, drill) = k10(scale, 3e-8, [0.0, 0.0]);
    let mut read_past = 0;
    for (x0, z0, inside) in [
        (Some(-30.0), Some(-30.0), true),
        (Some(-0.5), Some(-30.0), true),
        (Some(-30.0), Some(-0.5), true),
        (Some(-0.5), Some(-0.5), true),
        (Some(-30.0), None, true),
        (None, Some(-30.0), true),
        (Some(0.5), Some(-30.0), false),
        (Some(-30.0), Some(0.5), false),
    ] {
        let [band_bar, band_drill] = k10_bands(scale, x0, z0);
        for (a, b, band_a, band_b, first) in [
            (&bar, &drill, band_bar, band_drill, "bar"),
            (&drill, &bar, band_drill, band_bar, "drill"),
        ] {
            let read = || {
                try_algebraic_intersection(
                    &AnalyticSurface::Cylinder(a),
                    &AnalyticSurface::Cylinder(b),
                    band_a,
                    band_b,
                )
            };
            let scope = UnresolvedSectionScope::enter();
            let reading = read();
            let label = format!("trims {x0:?}/{z0:?}, {first} first");
            match reading {
                Err(error) => {
                    assert!(
                        matches!(error, MathError::ConvergenceFailure { iterations: 0 }),
                        "{label}: {error:?}"
                    );
                    assert!(scope.refused() > 0, "{label}: not counted");
                    assert!(
                        scope.refused_with(&error),
                        "{label}: not the sampler's refusal"
                    );
                    // A solver's own failure is never read as the refusal.
                    assert!(!scope.refused_with(&MathError::ConvergenceFailure { iterations: 12 }));
                }
                Ok(curves) => {
                    assert!(!inside, "{label}: a neck inside the bands was read");
                    assert_eq!(scope.refused(), 0, "{label}: read yet counted");
                    assert_eq!(
                        format!("{curves:?}"),
                        format!("{:?}", with_clamp_only(read).unwrap()),
                        "{label}: not the clamp's reading"
                    );
                    read_past += 1;
                }
            }
        }
    }
    assert!(read_past > 0, "no neck past a band was read");
    // Outside any scope's count, the same error is no refusal.
    let scope = UnresolvedSectionScope::enter();
    assert!(!scope.refused_with(&MathError::ConvergenceFailure { iterations: 0 }));
}

/// #2375 review (round 5): a scope counts its own thread's refusals. The K10
/// neck at `7e-4` of the scale refused on another thread is counted by a scope
/// entered there, and not by this thread's, entered before it and read after;
/// a scope cannot cross threads (see its compile-fail examples).
#[test]
fn a_scope_counts_only_its_own_threads_refusals() {
    let scale = 7e-4;
    let (bar, drill) = k10(scale, 3e-8, [0.0, 0.0]);
    let [band_bar, band_drill] = k10_bands(scale, Some(-30.0), Some(-30.0));
    let refuse = || {
        try_algebraic_intersection(
            &AnalyticSurface::Cylinder(&bar),
            &AnalyticSurface::Cylinder(&drill),
            band_bar,
            band_drill,
        )
    };
    let here = UnresolvedSectionScope::enter();
    let there = std::thread::scope(|threads| {
        threads
            .spawn(|| {
                let scope = UnresolvedSectionScope::enter();
                let error = refuse().expect_err("the neck is refused");
                (scope.refused(), scope.refused_with(&error))
            })
            .join()
            .expect("the reading thread finishes")
    });
    assert!(there.0 > 0 && there.1, "{there:?}");
    assert_eq!(here.refused(), 0);
    // The same refusal on this thread is counted here.
    let error = refuse().expect_err("the neck is refused");
    assert!(here.refused() > 0 && here.refused_with(&error));
}

/// The common normal falls halfway between samples on each cylinder.
/// At the first wall's crest the partner cuts its ruling at
/// ±sqrt(p (2r − p)) / sin(angle), where p is the penetration.
#[test]
fn shallow_external_oval_between_samples() {
    let y = Vec3::new(0.0, 1.0, 0.0);
    for axis in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.6, 0.0, 0.8)] {
        let a = CylindricalSurface::with_ref_dir(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            3.0,
            y,
        )
        .unwrap();
        for depth in [2e-4, 2e-6, 0.0, -2e-6] {
            let b =
                CylindricalSurface::with_ref_dir(Point3::new(0.0, 8.0 - depth, 0.0), axis, 5.0, y)
                    .unwrap();
            for (first, second) in [(&a, &b), (&b, &a)] {
                let curves = sampled(first, second).expect("resolved section");
                if depth <= 0.0 {
                    assert!(curves.is_empty());
                    continue;
                }
                assert_eq!(curves.len(), 1);
                assert_on_both_walls(first, second, &curves, "shallow crossing");
                let points = &curves[0].points;
                assert_eq!(points[0].point, points.last().unwrap().point);
                let toward = (second.origin() - first.origin()).dot(y).signum();
                let crest = first.origin() + y * (toward * first.radius());
                let reach = (depth * (2.0 * second.radius() - depth)).sqrt() / axis.z();
                // The plus and minus branches pass the central ruling
                // a quarter and three quarters of the way around the oval.
                let curve = &curves[0].curve;
                let (lo, hi) = curve.domain();
                for (sign, t) in [(1.0, 0.25), (-1.0, 0.75)] {
                    let witness = crest + first.axis() * (sign * reach);
                    let actual = curve.evaluate(lo + t * (hi - lo));
                    assert!((actual - witness).length() < CYL_CYL_FIT_TARGET);
                }
            }
        }
    }
}

/// The nearest rulings at ±π/128 miss the partner by less than the wall
/// fit target. Their clamped double roots are well outside the true oval.
#[test]
fn clamped_samples_do_not_hide_a_shallow_external_oval() {
    let y = Vec3::new(0.0, 1.0, 0.0);
    // At half scale even the rulings one full step from the crest
    // survive the clamp on a grid centred there.
    for (r, d) in [(0.001, 0.001_999_99), (0.0005, 0.000_999_995)] {
        // Rotate the seam through half a grid step so the crest lands
        // exactly on a sampled ruling, or a little to either side.
        for spin in [0., TAU / 256., TAU / 256. - 0.001, TAU / 256. + 0.001] {
            let reference = Vec3::new(0., spin.cos(), spin.sin());
            let a = CylindricalSurface::with_ref_dir(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                r,
                reference,
            )
            .unwrap();
            let b = CylindricalSurface::with_ref_dir(
                Point3::new(0.0, d, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                r,
                y,
            )
            .unwrap();
            // At either turning point the partner is at its crest, leaving a
            // half-chord of the first cylinder along the partner's axis.
            let reach = (d * (2.0 * r - d)).sqrt();
            for (first, second) in [(&a, &b), (&b, &a)] {
                let curves = sampled(first, second).expect("resolved section");
                assert_eq!(curves.len(), 1);
                assert_on_both_walls(first, second, &curves, "shallow crossing");
                let points = &curves[0].points;
                assert_eq!(points[0].point, points.last().unwrap().point);
                let center = second.origin() + (first.origin() - second.origin()) * (r / d);
                for sign in [-1.0, 1.0] {
                    let tip = center + second.axis() * (sign * reach);
                    let error = [points[0].point, points[points.len() / 2].point]
                        .map(|p| (p - tip).length())
                        .into_iter()
                        .fold(f64::INFINITY, f64::min);
                    assert!(
                        error <= CYL_CYL_FIT_TARGET,
                        "tip {tip:?} missed by {error:e}"
                    );
                }
            }
        }
    }
}
