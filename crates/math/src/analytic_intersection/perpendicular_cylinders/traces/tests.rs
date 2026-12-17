#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::float_cmp
)]

use super::*;
use crate::traits::ParametricCurve;
use crate::vec::{Point3, Vec3};

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);
const SUPPORTS: [Support; 2] = [Support::Run, Support::Branch];

struct Pair {
    run: CylindricalSurface,
    branch: CylindricalSurface,
    sections: [PerpendicularCylinderSection; 2],
}

impl Pair {
    fn new(run: CylindricalSurface, branch: CylindricalSurface) -> Self {
        let sections = exact_perpendicular_cylinder_sections(&run, &branch)
            .unwrap()
            .expect("test pair must qualify");
        Self {
            run,
            branch,
            sections,
        }
    }

    fn chart(&self, support: Support) -> &CylindricalSurface {
        match support {
            Support::Run => &self.run,
            Support::Branch => &self.branch,
        }
    }

    fn trace(&self, section: usize, support: Support) -> ChartTrace {
        ChartTrace::new(&self.run, &self.branch, &self.sections[section], support).unwrap()
    }
}

fn unit(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z).normalize().unwrap()
}

/// Translated and rotated frames, both radius orders, every axis sign, and
/// chart reference directions that put the larger chart's seam on a loop,
/// beside both loops, or at a skew angle.
fn pairs(radii: &[(f64, f64)]) -> Vec<Pair> {
    let aligned = (Point3::new(-3.0, 4.0, 2.0), X, Z);
    let rotated = (
        Point3::new(11.0, -7.0, 9.0),
        unit(1.0, 2.0, 2.0),
        unit(2.0, 1.0, -2.0),
    );
    let skew = unit(0.3, -0.7, 0.2);
    let mut out = Vec::new();
    for (center, a, b) in [aligned, rotated] {
        for &(r, s) in radii {
            for (sa, sb) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
                for (ra, rb) in [(b, a), (-b, a.cross(b)), (skew, skew.cross(Y))] {
                    let run =
                        CylindricalSurface::with_ref_dir(center - a * 24.0, a * sa, r, ra).unwrap();
                    let branch =
                        CylindricalSurface::with_ref_dir(center + b * 15.0, b * sb, s, rb).unwrap();
                    out.push(Pair::new(run, branch));
                }
            }
        }
    }
    out
}

/// Crossings far from the world origin with chart origins far along both
/// axes (the charts' heights are offset by up to `10⁶`).
fn far_pairs() -> Vec<Pair> {
    let center = Point3::new(30_000.0, -20_000.0, 10_000.0);
    let mut out = Vec::new();
    for (r, s) in [(3.0, 2.0), (2.0, 3.0)] {
        for sign in [1.0, -1.0] {
            let run =
                CylindricalSurface::with_ref_dir(center + X * 1e6, X * sign, r, Z + Y).unwrap();
            let branch = CylindricalSurface::with_ref_dir(center - Z * 5e5, Z, s, -X).unwrap();
            out.push(Pair::new(run, branch));
        }
    }
    out
}

const ORDERS: [(f64, f64); 4] = [(15.0, 12.0), (12.0, 15.0), (15.0, 1.5), (1.5, 15.0)];

fn near_equal() -> [(f64, f64); 6] {
    let up = 15.0_f64.next_up();
    [
        (15.0, up),
        (up, 15.0),
        (1.0, 4.0f64.mul_add(f64::EPSILON, 1.0)),
        (4.0f64.mul_add(f64::EPSILON, 1.0), 1.0),
        (7.0, 7.0 * (1.0 + 1e-9)),
        (7.0 * (1.0 + 1e-9), 7.0),
    ]
}

fn uses(section: &PerpendicularCylinderSection) -> Vec<(f64, f64)> {
    let mut out = vec![
        (0.0, TAU),
        (TAU, 0.0),
        (-2.0, TAU - 2.0),
        (1.0, 2.5),
        (2.5, 1.0),
        (-0.5, 0.5),
    ];
    if let Some((lo, hi)) = section.upper_domain() {
        out.extend([(lo, hi), (hi, lo)]);
    }
    out
}

/// `n + 1` parameters from `start` to `end`, in that direction.
fn walk(start: f64, end: f64, n: u32) -> impl Iterator<Item = f64> {
    (0..=n).map(move |i| (end - start).mul_add(f64::from(i) / f64::from(n), start))
}

/// The multiples of π/2 in `[lo, hi]`: every critical parameter of both
/// charts' coordinates.
fn critical(lo: f64, hi: f64) -> impl Iterator<Item = f64> {
    let first = (lo / FRAC_PI_2).ceil() as i32;
    let last = (hi / FRAC_PI_2).floor() as i32;
    (first..=last).map(|k| f64::from(k) * FRAC_PI_2)
}

fn scale(tr: &ChartTrace) -> f64 {
    tr.length_pad / (64.0 * f64::EPSILON)
}

fn angle_pad(tr: &ChartTrace, u: f64) -> f64 {
    64.0f64.mul_add(f64::EPSILON * u.abs(), tr.angle_pad)
}

fn chart_radius(tr: &ChartTrace) -> f64 {
    match tr.role {
        Role::Small => tr.small,
        Role::Large => tr.large,
    }
}

/// The lifted trace agrees with the independent lift (projecting the
/// carrier onto the support's chart) within its stated envelope, maps back
/// onto the carrier, is continuous, starts in `[0, 2π)`, stays inside its
/// box, which is tight to the envelope, and its seam roots are exactly the
/// places where the raw projected angle wraps.
fn check_use(pair: &Pair, section: usize, support: Support, (start, end): (f64, f64)) {
    let curve = &pair.sections[section];
    let chart = pair.chart(support);
    let tr = pair.trace(section, support);
    let used = tr.over(start, end).unwrap();
    let (lo, hi) = used.interval();
    let ctx = format!(
        "section {section} {support:?} {:?} use {start}..{end}",
        tr.role
    );

    let (u0, _) = used.at(start);
    assert!(
        u0 < TAU && u0 >= -angle_pad(&tr, 0.0),
        "{ctx}: start angle {u0}"
    );

    let b = used.bounds();
    let roots = used.seam_roots();
    let len_pad = tr.length_pad;
    let mut extremes = [
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ];
    let mut previous: Option<(f64, f64, f64)> = None;
    let n = 2048;
    let step = (hi - lo) / f64::from(n);
    for t in walk(start, end, n).chain(critical(lo, hi)) {
        let (u, v) = used.at(t);
        let p = curve.evaluate(t);
        let (pu, pv) = chart.project_point(p);
        let apad = angle_pad(&tr, u);
        assert!(
            wrap(u - pu).abs() <= apad,
            "{ctx}: angle at {t}: {u} vs {pu}"
        );
        assert!(
            (v - pv).abs() <= len_pad,
            "{ctx}: height at {t}: {v} vs {pv}"
        );
        let back = chart.evaluate(u, v);
        let reach = chart_radius(&tr).mul_add(apad, len_pad);
        assert!((back - p).length() <= reach, "{ctx}: chart point at {t}");
        let lifted = u - wrap(u - pu);
        for w in [u, lifted] {
            assert!(
                b.angle.0 <= w && w <= b.angle.1,
                "{ctx}: angle {w} outside {b:?}"
            );
        }
        for w in [v, pv] {
            assert!(
                b.height.0 <= w && w <= b.height.1,
                "{ctx}: height {w} outside {b:?}"
            );
        }
        extremes[0] = extremes[0].min(u);
        extremes[1] = extremes[1].max(u);
        extremes[2] = extremes[2].min(v);
        extremes[3] = extremes[3].max(v);

        // Continuity between neighbouring samples; the raw angle wraps
        // exactly where the lift passes a multiple of 2π (unless a sample
        // lies on a seam to rounding, where either reading is right).
        let on_seam = |w: f64| (w - (w / TAU).round() * TAU).abs() <= 2.0 * angle_pad(&tr, w);
        if let Some((tp, up, pup)) = previous {
            if (t - tp).abs() <= 1.5 * step {
                assert!(
                    (u - up).abs() <= (t - tp).abs() + apad,
                    "{ctx}: jump at {t}"
                );
            }
            if (t - tp).abs() <= 1.5 * step && !on_seam(u) && !on_seam(up) {
                let wraps = (u / TAU).floor() != (up / TAU).floor();
                let raw_wraps = (pu - pup).abs() > PI;
                assert_eq!(wraps, raw_wraps, "{ctx}: seam between {tp} and {t}");
                if wraps {
                    let (a, z) = (tp.min(t), tp.max(t));
                    assert!(
                        roots.iter().any(|&r| a - 1e-9 <= r && r <= z + 1e-9),
                        "{ctx}: no seam root between {tp} and {t}: {roots:?}"
                    );
                }
            }
        }
        previous = Some((t, u, pu));
    }
    // Tight: each side within twice its envelope of an attained value.
    let apad = angle_pad(&tr, extremes[0].abs().max(extremes[1].abs()));
    assert!(
        extremes[0] - b.angle.0 <= 2.0 * apad,
        "{ctx}: loose {b:?} {extremes:?}"
    );
    assert!(
        b.angle.1 - extremes[1] <= 2.0 * apad,
        "{ctx}: loose {b:?} {extremes:?}"
    );
    assert!(
        extremes[2] - b.height.0 <= 2.0 * len_pad,
        "{ctx}: loose {b:?} {extremes:?}"
    );
    assert!(
        b.height.1 - extremes[3] <= 2.0 * len_pad,
        "{ctx}: loose {b:?} {extremes:?}"
    );

    for (i, &r) in roots.iter().enumerate() {
        assert!(lo <= r && r <= hi, "{ctx}: root {r} outside");
        let (u, _) = used.at(r);
        let seam = (u / TAU).round() * TAU;
        assert!((u - seam).abs() <= 1e-9, "{ctx}: root {r} at angle {u}");
        if i > 0 {
            let ordered = if end > start {
                roots[i - 1] < r
            } else {
                roots[i - 1] > r
            };
            assert!(ordered, "{ctx}: roots out of use order {roots:?}");
        }
    }
}

/// Every chart point of the use maps back to its parameter, lifted or as
/// projected; points off the trace, of the other loop or of the trimmed
/// remainder are refused.
fn check_inverse(pair: &Pair, section: usize, support: Support, (start, end): (f64, f64)) {
    let curve = &pair.sections[section];
    let other = &pair.sections[1 - section];
    let chart = pair.chart(support);
    let tr = pair.trace(section, support);
    let used = tr.over(start, end).unwrap();
    let (lo, hi) = used.interval();
    let ctx = format!(
        "section {section} {support:?} {:?} use {start}..{end}",
        tr.role
    );
    let rho = chart_radius(&tr);
    let tol = 16.0 * rho.mul_add(angle_pad(&tr, 2.0 * TAU), tr.length_pad);

    for t in walk(start, end, 96) {
        let p = curve.evaluate(t);
        let (u, v) = used.at(t);
        let (pu, pv) = chart.project_point(p);
        for (cu, cv) in [(u, v), (pu, pv)] {
            let back = used
                .parameter(cu, cv, tol)
                .unwrap_or_else(|| panic!("{ctx}: lost {t}"));
            assert!(lo <= back && back <= hi, "{ctx}: {back} outside");
            assert!(
                (curve.evaluate(back) - p).length() <= tol,
                "{ctx}: {t} -> {back}"
            );
        }
        // Step off the trace along its chart normal in the (ρu, v) metric.
        let (du, dv) = tr.rates(t);
        let norm = (rho * du).hypot(dv);
        let offset = 1e-3 * tr.small;
        for sign in [1.0, -1.0] {
            let (ou, ov) = (
                u - sign * offset * dv / norm / rho,
                v + sign * offset * rho * du / norm,
            );
            assert!(
                used.parameter(ou, ov, tol).is_none(),
                "{ctx}: off-trace at {t}"
            );
        }
        // The other loop at the same parameter, as projected on this chart.
        let (ou, ov) = chart.project_point(other.evaluate(t));
        assert!(
            used.parameter(ou, ov, tol).is_none(),
            "{ctx}: other loop at {t}"
        );
    }
    if hi - lo < TAU - 2e-3 {
        for t in walk(hi + 1e-3, lo + TAU - 1e-3, 48) {
            let (u, v) = chart.project_point(curve.evaluate(t));
            assert!(used.parameter(u, v, tol).is_none(), "{ctx}: trimmed {t}");
        }
    }
}

/// The analytic rates reproduce the carrier tangent through each chart,
/// both charts give the same speed, and (away from near tangency) central
/// differences of the lifted trace.
fn check_rates(pair: &Pair, section: usize, differences: bool) {
    let curve = &pair.sections[section];
    let traces = SUPPORTS.map(|s| (pair.trace(section, s), pair.chart(s)));
    for t in walk(-1.0, TAU + 1.0, 400) {
        let tangent = curve.tangent(t);
        let mut speeds = [0.0; 2];
        for (i, (tr, chart)) in traces.iter().enumerate() {
            let used = tr.over(-1.0, TAU - 1.0).unwrap();
            let (u, _) = used.at(t);
            let (du, dv) = tr.rates(t);
            let rho = chart_radius(tr);
            let (s, c) = u.sin_cos();
            let along = (chart.y_axis() * c - chart.x_axis() * s) * (rho * du);
            let through = along + chart.axis() * dv;
            let tol = 1e-12 * scale(tr) + rho * angle_pad(tr, u) * 4.0;
            assert!(
                (through - tangent).length() <= tol,
                "{:?} at {t}: {through:?} vs {tangent:?}",
                tr.role
            );
            speeds[i] = (rho * du).hypot(dv);
            if tr.role == Role::Large {
                assert!(du.abs() <= 1.0 + 4.0 * f64::EPSILON, "|dψ/dt| = {du}");
            }
            if differences {
                let h = 1e-6;
                let (u1, v1) = used.at(t + h);
                let (u0, v0) = used.at(t - h);
                assert!(((u1 - u0) / (2.0 * h) - du).abs() <= 1e-6, "du at {t}");
                let dv_fd = (v1 - v0) / (2.0 * h);
                assert!((dv_fd - dv).abs() <= 1e-6 * scale(tr), "dv at {t}");
            }
        }
        let speed = speeds[0].max(speeds[1]);
        assert!(
            (speeds[0] - speeds[1]).abs() <= 1e-12 * speed.max(1.0),
            "{speeds:?}"
        );
    }
}

fn check_pairs(pairs: &[Pair], differences: bool) {
    for pair in pairs {
        for section in 0..2 {
            for support in SUPPORTS {
                for interval in uses(&pair.sections[section]) {
                    check_use(pair, section, support, interval);
                    check_inverse(pair, section, support, interval);
                }
            }
            check_rates(pair, section, differences);
        }
    }
}

#[test]
fn traces_follow_independent_lifts_for_both_orders_signs_and_charts() {
    check_pairs(&pairs(&ORDERS), true);
}

#[test]
fn far_crossings_with_far_chart_origins_keep_their_traces() {
    check_pairs(&far_pairs(), true);
}

#[test]
fn near_equal_radii_keep_both_loops_continuous_and_apart() {
    check_pairs(&pairs(&near_equal()), false);
}

#[test]
fn both_traces_follow_the_documented_closed_forms() {
    // Run along X (R = 15), branch along Z (r = 12), sharing the origin.
    let run = CylindricalSurface::with_ref_dir(Point3::new(-5.0, 0.0, 0.0), X, 15.0, Y).unwrap();
    let branch = CylindricalSurface::with_ref_dir(Point3::new(0.0, 0.0, 2.0), Z, 12.0, X).unwrap();
    let pair = Pair::new(run, branch);
    let gap = 9.0;
    for (section, sigma) in [(0, 1.0_f64), (1, -1.0)] {
        let small = pair.trace(section, Support::Branch).over(0.0, TAU).unwrap();
        let large = pair.trace(section, Support::Run).over(0.0, TAU).unwrap();
        assert_eq!(small.trace.role, Role::Small);
        assert_eq!(large.trace.role, Role::Large);
        for t in walk(0.0, TAU, 64) {
            let (s, c) = t.sin_cos();
            let h = f64::hypot(gap, 12.0 * c);
            // Smaller chart: x = L = X so φ = 0, ε = +1; κ = −2.
            let (u, v) = small.at(t);
            assert!((u - t).abs() <= 1e-15 * TAU, "{u} vs {t}");
            assert!((v - sigma.mul_add(h, -2.0)).abs() <= 1e-13);
            // Larger chart: x = Y = S×L so θ = 0; λ = 5.
            let (u, v) = large.at(t);
            let psi = (sigma * h).atan2(12.0 * s);
            assert!((wrap(u - psi)).abs() <= 1e-15, "{u} vs {psi}");
            assert!((v - 12.0f64.mul_add(c, 5.0)).abs() <= 1e-13);
        }
    }
}

#[test]
fn seam_roots_count_each_crossing_of_each_chart() {
    // The larger chart's x axis near +S puts the seam across the upper
    // loop, at sin t = 15 sin(atan 0.2) / 12 (t ≈ 0.2475 and π − 0.2475).
    let run =
        CylindricalSurface::with_ref_dir(Point3::new(0.0, 0.0, 0.0), X, 15.0, Z + Y * 0.2).unwrap();
    let branch = CylindricalSurface::with_ref_dir(Point3::new(0.0, 0.0, 0.0), Z, 12.0, Y).unwrap();
    let pair = Pair::new(run, branch);
    for (section, crossings) in [(0, 2), (1, 0)] {
        for (start, end) in [(0.0, TAU), (TAU, 0.0), (-3.0, TAU - 3.0)] {
            let large = pair.trace(section, Support::Run).over(start, end).unwrap();
            assert_eq!(
                large.seam_roots().len(),
                crossings,
                "{section} {start}..{end}"
            );
            // The winding smaller chart crosses once per period, inside.
            let small = pair
                .trace(section, Support::Branch)
                .over(start, end)
                .unwrap();
            let roots = small.seam_roots();
            assert_eq!(roots.len(), 1, "{roots:?}");
            assert!(roots[0] > start.min(end) && roots[0] < start.max(end));
        }
        // A half-period use holding one of the two crossings.
        let half = pair
            .trace(section, Support::Run)
            .over(-FRAC_PI_2, FRAC_PI_2)
            .unwrap();
        let roots = half.seam_roots();
        assert_eq!(roots.len(), crossings / 2, "{roots:?}");
        let expected = (15.0 * 0.2f64.atan().sin() / 12.0).asin();
        assert!(
            roots.iter().all(|r| (r - expected).abs() <= 1e-12),
            "{roots:?}"
        );
    }
    // The x axis on S×L keeps the seam off both arcs.
    let run = CylindricalSurface::with_ref_dir(Point3::new(0.0, 0.0, 0.0), X, 15.0, Y).unwrap();
    let pair = Pair::new(run, pair.branch);
    for section in 0..2 {
        let large = pair.trace(section, Support::Run).over(0.0, TAU).unwrap();
        assert!(large.seam_roots().is_empty());
    }
}

#[test]
fn reversed_uses_share_points_bounds_and_roots() {
    for pair in pairs(&ORDERS).iter().step_by(5) {
        for section in 0..2 {
            for support in SUPPORTS {
                let tr = pair.trace(section, support);
                let forward = tr.over(-1.0, 4.0).unwrap();
                let backward = tr.over(4.0, -1.0).unwrap();
                assert_eq!(forward.interval(), backward.interval());
                let mut roots = backward.seam_roots();
                roots.reverse();
                assert_eq!(forward.seam_roots().len(), roots.len());
                for (a, b) in forward.seam_roots().iter().zip(&roots) {
                    assert!((a - b).abs() <= 1e-12);
                }
                let (fb, bb) = (forward.bounds(), backward.bounds());
                let shift = (fb.angle.0 - bb.angle.0) / TAU;
                assert!((shift - shift.round()).abs() <= 1e-12);
                assert_eq!(fb.height, bb.height);
                for t in walk(-1.0, 4.0, 32) {
                    let ((fu, fv), (bu, bv)) = (forward.at(t), backward.at(t));
                    assert_eq!(fv.to_bits(), bv.to_bits());
                    assert!(wrap(fu - bu).abs() <= 1e-12);
                }
            }
        }
    }
}

#[test]
fn either_operand_order_reads_the_same_traces() {
    for pair in pairs(&ORDERS).iter().step_by(3) {
        for section in 0..2 {
            let curve = &pair.sections[section];
            for (support, swapped) in [
                (Support::Run, Support::Branch),
                (Support::Branch, Support::Run),
            ] {
                let a = pair.trace(section, support);
                let b = ChartTrace::new(&pair.branch, &pair.run, curve, swapped).unwrap();
                assert_eq!(a.role, b.role);
                let (ua, ub) = (a.over(0.0, TAU).unwrap(), b.over(0.0, TAU).unwrap());
                for t in walk(0.0, TAU, 16) {
                    assert_eq!(ua.at(t), ub.at(t));
                }
            }
        }
    }
}

#[test]
fn refuses_equal_foreign_and_unqualified_inputs() {
    // Equal radii: the ellipse carriers are out of this prototype's scope.
    let run = CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), X, 12.0).unwrap();
    let branch = CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Z, 12.0).unwrap();
    let equal = exact_perpendicular_cylinder_sections(&run, &branch)
        .unwrap()
        .unwrap();
    for section in &equal {
        for support in SUPPORTS {
            assert!(ChartTrace::new(&run, &branch, section, support).is_none());
        }
    }

    let pair = Pair::new(
        CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), X, 15.0).unwrap(),
        CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Z, 12.0).unwrap(),
    );
    // Another pair's sections: moved, resized, rotated about an axis, or
    // with an axis reversed (whose loops swap sides).
    let foreign = [
        Pair::new(
            pair.run.translated(Vec3::new(0.0, 1.0, 0.0)),
            pair.branch.translated(Vec3::new(0.0, 1.0, 0.0)),
        ),
        Pair::new(
            pair.run.clone(),
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Z, 11.0).unwrap(),
        ),
        Pair::new(
            pair.run.clone(),
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Y, 12.0).unwrap(),
        ),
        Pair::new(
            pair.run.clone(),
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), -Z, 12.0).unwrap(),
        ),
    ];
    for other in &foreign {
        for section in &other.sections {
            for support in SUPPORTS {
                assert!(ChartTrace::new(&pair.run, &pair.branch, section, support).is_none());
            }
        }
    }

    let tr = pair.trace(0, Support::Run);
    for (start, end) in [
        (0.0, 0.0),
        (0.0, TAU.next_up() + 1e-9),
        (f64::NAN, 1.0),
        (0.0, f64::INFINITY),
    ] {
        assert!(tr.over(start, end).is_none(), "{start}..{end}");
    }

    // Points of the larger chart beyond the smaller cylinder's reach
    // (`R |cos ψ| > r`) and of the wrong half-turn are refused.
    let thin = Pair::new(
        CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), X, 15.0).unwrap(),
        CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Z, 1.5).unwrap(),
    );
    for section in 0..2 {
        let tr = thin.trace(section, Support::Run);
        let used = tr.over(0.0, TAU).unwrap();
        let (u, _) = used.at(FRAC_PI_2);
        for du in [0.3, -0.3, PI] {
            for v in [-1.0, 0.0, 1.0] {
                assert!(used.parameter(u + du, v, 1e-6).is_none(), "{du} {v}");
            }
        }
    }
}
