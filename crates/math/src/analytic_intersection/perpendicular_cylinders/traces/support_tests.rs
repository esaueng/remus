//! Derived traces of stored section carriers on incident cylinder charts:
//! the exact support identity ([`ChartTrace::on_support`]) and the public
//! `cylinder_trace_*` reads, held to independent projections onto each
//! chart as stored.
//!
//! Charts are varied the ways a face may legitimately carry its support:
//! the axis negated, the origin moved along the axis, the reference
//! direction turned off the quarters; and carriers the ways an edge may: in
//! either radius order, translated, and reversed with its trim mirrored.
//! Foreign radii, axes and axis lines, origins rounded off the axis line and
//! charts too coarse for the loops are refused.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::float_cmp
)]

use super::super::edge_carrier::PerpendicularCylinderSectionCurve;
use super::*;
use crate::traits::ParametricCurve;
use crate::vec::{Point3, Vec3};

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn unit(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z).normalize().unwrap()
}

/// Both stored carriers of a pair, with the pair.
struct Stored {
    run: CylindricalSurface,
    branch: CylindricalSurface,
    curves: Vec<PerpendicularCylinderSectionCurve>,
}

fn stored(run: CylindricalSurface, branch: CylindricalSurface) -> Stored {
    let sections = exact_perpendicular_cylinder_sections(&run, &branch)
        .unwrap()
        .expect("test pair must qualify");
    let curves = sections
        .iter()
        .map(|s| {
            PerpendicularCylinderSectionCurve::from_section(&run, &branch, s)
                .unwrap()
                .unwrap()
        })
        .collect();
    Stored {
        run,
        branch,
        curves,
    }
}

/// Aligned and rotated pairs, both radius orders, every axis sign, with
/// reference directions on, beside and off the quarters.
fn pairs() -> Vec<Stored> {
    let aligned = (Point3::new(-3.0, 4.0, 2.0), X, Z);
    let rotated = (
        Point3::new(11.0, -7.0, 9.0),
        unit(1.0, 2.0, 2.0),
        unit(2.0, 1.0, -2.0),
    );
    let skew = unit(0.3, -0.7, 0.2);
    let mut out = Vec::new();
    for (center, a, b) in [aligned, rotated] {
        for (r, s) in [(15.0, 12.0), (12.0, 15.0), (15.0, 1.5), (1.5, 15.0)] {
            for (sa, sb) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
                for (ra, rb) in [(b, a), (-b, a.cross(b)), (skew, skew.cross(Y))] {
                    let run =
                        CylindricalSurface::with_ref_dir(center - a * 24.0, a * sa, r, ra).unwrap();
                    let branch =
                        CylindricalSurface::with_ref_dir(center + b * 15.0, b * sb, s, rb).unwrap();
                    out.push(stored(run, branch));
                }
            }
        }
    }
    out
}

/// The same support carried by another chart: its axis negated or not, its
/// origin `shift` along the axis, its reference direction `turn` radians
/// round it from the stored one.
fn rechart(c: &CylindricalSurface, negate: bool, shift: f64, turn: f64) -> CylindricalSurface {
    let axis = if negate { -c.axis() } else { c.axis() };
    let reference = c.x_axis() * turn.cos() + c.y_axis() * turn.sin();
    CylindricalSurface::with_ref_dir(c.origin() + c.axis() * shift, axis, c.radius(), reference)
        .unwrap()
}

fn uses() -> [(f64, f64); 7] {
    [
        (0.0, TAU),
        (TAU, 0.0),
        (-2.0, TAU - 2.0),
        (1.0, 2.5),
        (2.5, 1.0),
        (-0.5, 0.5),
        (FRAC_PI_2, FRAC_PI_2 + 1e-9),
    ]
}

/// The derived trace of `curve` on `chart` over `(start, end)` follows the
/// stored chart's own projection of the carrier within its stated envelope,
/// starts in `[0, 2π)`, is continuous, agrees with the public reads, and its
/// seam events are where the stored chart's raw angle wraps (a crossing) or
/// comes within the envelope of its seam (a touch).
fn check(curve: &PerpendicularCylinderSectionCurve, chart: &CylindricalSurface, use_: (f64, f64)) {
    let (start, end) = use_;
    let tr = ChartTrace::on_support(curve, chart).expect("a support");
    let used = tr.over(start, end).unwrap();
    let (lo, hi) = used.interval();
    let ctx = format!("{:?} use {start}..{end} on {chart:?}", tr.role);
    let rho = chart.radius();
    let (u0, _) = used.at(start);
    assert!((0.0..TAU).contains(&u0), "{ctx}: start {u0}");
    let raw = |t: f64| chart.project_point(curve.evaluate(t));
    let n = 512;
    let mut previous: Option<(f64, f64)> = None;
    for i in 0..=n {
        // A span a rounding over a period can step an ulp past its end.
        let t = (end - start)
            .mul_add(f64::from(i) / f64::from(n), start)
            .clamp(lo, hi);
        let (u, v) = used.at(t);
        assert_eq!(curve.cylinder_trace_point(chart, use_, t), Some((u, v)));
        let (pu, pv) = raw(t);
        let apad = used.angle_envelope(u);
        assert!(wrap(u - pu).abs() <= apad, "{ctx}: angle at {t}: {u} {pu}");
        assert!((v - pv).abs() <= tr.length_pad, "{ctx}: height at {t}");
        let reach = rho.mul_add(apad, tr.length_pad);
        assert!((chart.evaluate(u, v) - curve.evaluate(t)).length() <= reach);
        if let Some((tp, up)) = previous {
            // Both charts move their angle at most at unit rate.
            assert!((u - up).abs() <= (t - tp).abs() + 2.0 * apad, "{ctx}: jump");
        }
        previous = Some((t, u));
    }
    for t in [lo - 1e-3, hi + 1e-3] {
        assert_eq!(curve.cylinder_trace_point(chart, use_, t), None);
    }
    let events = used.seam_events();
    let public: Vec<_> = events
        .iter()
        .map(|e| match *e {
            SeamEvent::Crossing(t) => (t, None),
            SeamEvent::Touch { at, window } => (at, Some(window)),
        })
        .collect();
    assert_eq!(curve.cylinder_trace_seams(chart, use_), Some(public));
    for event in &events {
        match *event {
            SeamEvent::Crossing(c) => {
                let (u, _) = used.at(c);
                assert!((u - (u / TAU).round() * TAU).abs() <= 1e-9, "{ctx}: {c}");
                let d = 1e-6_f64.min(0.25 * (hi - lo));
                // Probe either side where the use leaves room to (an ulp-long
                // use has none).
                if d >= 1e-12 && c - d >= lo && c + d <= hi && tr.role == Role::Small {
                    assert!((raw(c - d).0 - raw(c + d).0).abs() > PI, "{ctx}: {c}");
                }
            }
            SeamEvent::Touch { at, window } => {
                assert_eq!(tr.role, Role::Large, "{ctx}");
                assert!(window.0 <= at && at <= window.1, "{ctx}");
                let off = wrap(raw(at).0).abs();
                assert!(off <= 2.0 * tr.seam_envelope(), "{ctx}: touch {off}");
            }
        }
    }
}

#[test]
fn stored_carriers_trace_on_every_legitimate_chart_of_both_supports() {
    let mut checked = [0_usize; 2];
    for pair in pairs() {
        for curve in &pair.curves {
            for support in [&pair.run, &pair.branch] {
                for (negate, shift, turn) in [
                    (false, 0.0, 0.0),
                    (true, 0.0, 0.0),
                    (false, 5.0, 0.3),
                    (true, -7.25, 2.0),
                    (true, 0.0, -FRAC_PI_2),
                ] {
                    let chart = rechart(support, negate, shift, turn);
                    // Rebuilding a frame normalizes the axis again, which
                    // can move a rotated axis by a rounding unit: such a
                    // chart is another cylinder and is refused. A shifted
                    // origin stays on the axis line only where the shift is
                    // exact. Every other chart is a support.
                    let same_axis =
                        chart.axis() == support.axis() || chart.axis() == -support.axis();
                    let Some(tr) = ChartTrace::on_support(curve, &chart) else {
                        assert!(shift != 0.0 || !same_axis, "{chart:?} refused");
                        continue;
                    };
                    assert!(same_axis);
                    checked[usize::from(tr.role == Role::Large)] += 1;
                    for use_ in uses() {
                        check(curve, &chart, use_);
                    }
                }
            }
        }
    }
    assert!(checked[0] > 300 && checked[1] > 300, "{checked:?}");
}

/// On the pair's own charts the support identity derives the trace the
/// pair-built construction does, field for field.
#[test]
fn the_support_identity_reads_the_pair_built_trace() {
    for pair in pairs() {
        for (i, curve) in pair.curves.iter().enumerate() {
            let section = exact_perpendicular_cylinder_sections(&pair.run, &pair.branch)
                .unwrap()
                .unwrap();
            for (support, chart) in [(Support::Run, &pair.run), (Support::Branch, &pair.branch)] {
                let a = ChartTrace::new(&pair.run, &pair.branch, &section[i], support).unwrap();
                let b = ChartTrace::on_support(curve, chart).unwrap();
                assert_eq!(format!("{a:?}"), format!("{b:?}"));
            }
        }
    }
}

/// A translated carrier on translated charts, and a reversed carrier
/// (`S → −S`, side flipped, trim `(t0, t1) → (−t1, −t0)`) on the same
/// charts, read the same chart points.
#[test]
fn translated_and_reversed_carriers_keep_their_traces() {
    let offset = Vec3::new(64.0, -32.0, 0.5);
    let mut moved_checked = 0;
    for pair in pairs() {
        // Translations are exact only for the axis-aligned pairs.
        let aligned = [&pair.run, &pair.branch]
            .iter()
            .all(|c| c.axis().0.iter().all(|x| *x == 0.0 || x.abs() == 1.0));
        for curve in &pair.curves {
            let moved = curve.translated(offset).unwrap();
            let back = curve.reversed().unwrap();
            for support in [&pair.run, &pair.branch] {
                let shifted = support.translated(offset);
                for (start, end) in uses() {
                    let span = (start, end);
                    let mirrored = (-start, -end);
                    for i in 0..=16 {
                        let t = (end - start).mul_add(f64::from(i) / 16.0, start);
                        let (u, v) = curve.cylinder_trace_point(support, span, t).unwrap();
                        let pad = 1e-12 * (1.0 + v.abs());
                        let (ru, rv) = back.cylinder_trace_point(support, mirrored, -t).unwrap();
                        assert!(wrap(u - ru).abs() <= 1e-12, "{u} {ru}");
                        assert!((v - rv).abs() <= pad, "{v} {rv}");
                        if aligned {
                            let (mu, mv) = moved.cylinder_trace_point(&shifted, span, t).unwrap();
                            assert!((u - mu).abs() <= 1e-12 && (v - mv).abs() <= pad);
                            moved_checked += 1;
                        }
                    }
                    let seams = |c: &PerpendicularCylinderSectionCurve, s, span| {
                        c.cylinder_trace_seams(s, span).unwrap()
                    };
                    let forward = seams(curve, support, span);
                    let reversed = seams(&back, support, mirrored);
                    assert_eq!(forward.len(), reversed.len());
                    for (f, r) in forward.iter().zip(&reversed) {
                        assert!((f.0 + r.0).abs() <= 1e-12, "{forward:?} {reversed:?}");
                        assert_eq!(f.1.is_some(), r.1.is_some());
                    }
                    if aligned {
                        assert_eq!(forward.len(), seams(&moved, &shifted, span).len());
                    }
                }
            }
        }
    }
    assert!(moved_checked > 0);
}

/// Uses one rounding unit or one nanoradian long, and trims meeting at the
/// carrier's critical parameters, still derive and read their ends.
#[test]
fn near_equal_trims_derive_their_ends() {
    let pair = &pairs()[0];
    for curve in &pair.curves {
        for chart in [&pair.run, &pair.branch] {
            for base in [0.0, FRAC_PI_2, PI, -FRAC_PI_2, 1.0] {
                for end in [base + 1e-9, base_up(base), base - 1e-9] {
                    let span = (base, end);
                    let a = curve.cylinder_trace_point(chart, span, base).unwrap();
                    let b = curve.cylinder_trace_point(chart, span, end).unwrap();
                    assert!(wrap(a.0 - b.0).abs() <= 1e-8 && (a.1 - b.1).abs() <= 1e-7);
                    check(curve, chart, span);
                }
            }
            // A zero-length use is not a use.
            assert_eq!(curve.cylinder_trace_point(chart, (1.0, 1.0), 1.0), None);
        }
    }
}

fn base_up(base: f64) -> f64 {
    let up = base.next_up();
    if up == base { base + f64::EPSILON } else { up }
}

/// Charts that are not this carrier's support, or that cannot resolve it,
/// derive nothing.
#[test]
fn foreign_and_unresolved_charts_are_refused() {
    for pair in pairs() {
        for curve in &pair.curves {
            for support in [&pair.run, &pair.branch] {
                let refused = |c: &CylindricalSurface| {
                    ChartTrace::on_support(curve, c).is_none()
                        && curve.cylinder_trace_point(c, (0.0, 1.0), 0.5).is_none()
                        && curve.cylinder_trace_seams(c, (0.0, 1.0)).is_none()
                };
                let (o, a, r) = (support.origin(), support.axis(), support.radius());
                let x = support.x_axis();
                let make = |o: Point3, a: Vec3, r: f64| {
                    CylindricalSurface::with_ref_dir(o, a, r, x).unwrap()
                };
                // A radius one unit in the last place off, either way.
                assert!(refused(&make(o, a, r.next_up())));
                assert!(refused(&make(o, a, r.next_down())));
                // The other support's radius on this axis line.
                let other = if r == curve.data().small_radius {
                    curve.data().large_radius
                } else {
                    curve.data().small_radius
                };
                assert!(refused(&make(o, a, other)));
                // A parallel axis line one radius over.
                assert!(refused(&make(o + x * r, a, r)));
                // An origin rounded off the axis line: a nanometre, and the
                // least representable step of each coordinate.
                assert!(refused(&make(o + x * 1e-9, a, r)));
                for k in 0..3 {
                    let mut p = o;
                    if x.0[k] != 0.0 {
                        p.0[k] = p.0[k].next_up();
                        assert!(refused(&make(p, a, r)), "{k}");
                    }
                }
                // An axis a rounding unit off its support's.
                let mut tilted = a;
                let k = (0..3).find(|&k| tilted.0[k] != 0.0).unwrap();
                tilted.0[k] = tilted.0[k].next_up();
                if let Ok(c) = CylindricalSurface::with_ref_dir(o, tilted, r, x)
                    && c.axis() != a
                    && c.axis() != -a
                {
                    assert!(refused(&c));
                }
                // The other support's axis through this origin.
                let turned = if a == curve.data().small_axis || a == -curve.data().small_axis {
                    curve.data().large_axis
                } else {
                    curve.data().small_axis
                };
                assert!(refused(&make(o, turned, r)));
            }
        }
    }
}

/// A chart origin `2⁶⁰` along the smaller support's axis cannot tell the
/// loops' heights apart: that support is refused, the larger kept. The same
/// carrier reads on the larger support's chart, and on the smaller's at a
/// resolvable distance.
#[test]
fn a_chart_too_coarse_for_the_loops_is_refused() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let run = CylindricalSurface::with_ref_dir(origin, X, 2.0, Y).unwrap();
    let branch = CylindricalSurface::with_ref_dir(origin, Z, 1.0, X).unwrap();
    let pair = stored(run, branch);
    for curve in &pair.curves {
        assert!(ChartTrace::on_support(curve, &pair.run).is_some());
        for (shift, kept) in [(2f64.powi(60), false), (-(2f64.powi(26)), false)] {
            let far = rechart(&pair.branch, false, shift, 0.0);
            assert_eq!(ChartTrace::on_support(curve, &far).is_some(), kept);
        }
        let near = rechart(&pair.branch, true, 2f64.powi(10), 0.0);
        check(curve, &near, (0.0, TAU));
    }
}

/// The seam of a branch chart at the loop's start is one crossing at each
/// end of a whole-loop use; the run chart's seam at the extreme of an upper
/// loop is one touch, read the same through the reversed carrier.
#[test]
fn seam_crossings_and_touches_survive_the_public_reads() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    // R = 29 along X, its x axis toward (0, 20, 21); r = 20 along Z.
    let run =
        CylindricalSurface::with_ref_dir(origin, X, 29.0, Vec3::new(0.0, 20.0, 21.0)).unwrap();
    let branch = CylindricalSurface::with_ref_dir(origin, Z, 20.0, X).unwrap();
    let pair = stored(run, branch);
    let upper = &pair.curves[0];
    let seams = upper.cylinder_trace_seams(&pair.run, (0.0, TAU)).unwrap();
    assert_eq!(seams.len(), 1, "{seams:?}");
    let (at, window) = seams[0];
    assert!(
        (at - FRAC_PI_2).abs() <= 1e-12 && window.is_some(),
        "{seams:?}"
    );
    let back = upper.reversed().unwrap();
    let mirrored = back.cylinder_trace_seams(&pair.run, (0.0, -TAU)).unwrap();
    assert_eq!(mirrored.len(), 1);
    assert!((mirrored[0].0 + FRAC_PI_2).abs() <= 1e-12 && mirrored[0].1.is_some());
    // The branch's seam along +X: the loop starts on it.
    let seams = upper
        .cylinder_trace_seams(&pair.branch, (0.0, TAU))
        .unwrap();
    assert_eq!(seams, vec![(0.0, None), (TAU, None)]);
    let seams = upper
        .cylinder_trace_seams(&pair.branch, (TAU, 0.0))
        .unwrap();
    assert_eq!(seams, vec![(TAU, None), (0.0, None)]);
    for chart in [&pair.run, &pair.branch] {
        check(upper, chart, (0.0, TAU));
        check(&back, chart, (0.0, -TAU));
    }
}

/// Both axes in one coordinate plane, centre `(1.5, 1.5, 0)`: an origin one
/// unit in the last place off either support's axis line keeps its line in
/// that plane, and the line still crosses the other support's within
/// rounding of the stored centre. Only the centre's exact incidence on the
/// chart's line refuses it. Origins slid exactly along the line are the
/// same support and still trace.
#[test]
fn an_origin_an_ulp_beside_a_diagonal_axis_line_is_refused() {
    let center = Point3::new(1.5, 1.5, 0.0);
    let (small_axis, large_axis) = (unit(1.0, 1.0, 0.0), unit(1.0, -1.0, 0.0));
    let run = CylindricalSurface::with_ref_dir(center, large_axis, 2.0, Z).unwrap();
    let branch = CylindricalSurface::with_ref_dir(center, small_axis, 1.0, Z).unwrap();
    let pair = stored(run, branch);
    assert_eq!(pair.curves.len(), 2);
    for curve in &pair.curves {
        assert_eq!(curve.data().center, center);
        for (support, other) in [(&pair.branch, large_axis), (&pair.run, small_axis)] {
            let mut beside = support.origin();
            beside.0[0] = beside.0[0].next_up();
            let chart =
                CylindricalSurface::with_ref_dir(beside, support.axis(), support.radius(), Z)
                    .unwrap();
            // The rounded crossing alone cannot tell this line apart.
            let limit = curve.data().small_radius / EPS.sqrt();
            let met = super::super::crossing(beside, chart.axis(), center, other, limit);
            assert_eq!(met, Some(center));
            assert!(ChartTrace::on_support(curve, &chart).is_none());
            assert_eq!(curve.cylinder_trace_point(&chart, (0.0, 1.0), 0.5), None);
            assert_eq!(curve.cylinder_trace_seams(&chart, (0.0, 1.0)), None);
            // Exact slides: either diagonal moves both coordinates by the same
            // representable amount within one binade.
            for (negate, shift) in [(false, 0.25), (true, -0.25), (false, 0.0)] {
                let slid = rechart(support, negate, shift, 0.4);
                assert!(ChartTrace::on_support(curve, &slid).is_some(), "{shift}");
                for use_ in uses() {
                    check(curve, &slid, use_);
                }
            }
        }
    }
}

/// A whole turn anchored at `1.8`, as a closed edge stores it, subtracts to
/// a rounding unit over `2π`: it is one use either way round on both
/// supports. A use past that rounding is refused.
#[test]
fn an_anchored_whole_turn_an_ulp_over_two_pi_is_one_use_either_way() {
    // The topology's closed-turn allowance.
    let roundoff = 4.0 * EPS * TAU;
    assert_eq!(TURN_ROUNDOFF, roundoff);
    let (start, end) = (1.8_f64, 1.8 + TAU);
    assert!(end - start > TAU && end - start <= TAU + roundoff);
    for pair in pairs() {
        for curve in &pair.curves {
            for chart in [&pair.run, &pair.branch] {
                for use_ in [(start, end), (end, start), (-start, -end), (-end, -start)] {
                    check(curve, chart, use_);
                    let (lo, hi) = (use_.0.min(use_.1), use_.0.max(use_.1));
                    let seams = curve.cylinder_trace_seams(chart, use_).unwrap();
                    assert!(seams.iter().all(|&(t, _)| (lo..=hi).contains(&t)));
                }
                let over = TAU + 2.0 * roundoff;
                for use_ in [(0.5, 0.5 + over), (0.5 + over, 0.5)] {
                    assert_eq!(curve.cylinder_trace_point(chart, use_, 1.0), None);
                    assert_eq!(curve.cylinder_trace_seams(chart, use_), None);
                }
            }
        }
    }
}

/// The smaller chart's seam at `t = 0` (its reference along the larger
/// axis) lies outside a use from `1e-15` to `2e-15`, though within the old
/// period-sized slack of it: no crossing there, either way round. A seam on
/// an end or inside a use as short is still read, and where it is.
#[test]
fn a_seam_just_outside_a_short_use_is_no_crossing() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let run = CylindricalSurface::with_ref_dir(origin, X, 2.0, Y).unwrap();
    let branch = CylindricalSurface::with_ref_dir(origin, Z, 1.0, X).unwrap();
    let pair = stored(run, branch);
    for curve in &pair.curves {
        let seams = |span| curve.cylinder_trace_seams(&pair.branch, span).unwrap();
        for span in [
            (1e-15, 2e-15),
            (2e-15, 1e-15),
            (-2e-15, -1e-15),
            (-1e-15, -2e-15),
        ] {
            assert_eq!(seams(span), vec![], "{span:?}");
            check(curve, &pair.branch, span);
        }
        for span in [(0.0, 1e-15), (1e-15, 0.0), (-1e-15, 1e-15), (1e-15, -1e-15)] {
            assert_eq!(seams(span), vec![(0.0, None)], "{span:?}");
            check(curve, &pair.branch, span);
        }
        assert_eq!(seams((0.0, TAU)), vec![(0.0, None), (TAU, None)]);
    }
}

/// `seams` of a use, with each crossing's parameter checked to lie in it.
fn crossings(
    curve: &PerpendicularCylinderSectionCurve,
    chart: &CylindricalSurface,
    span: (f64, f64),
) -> Vec<f64> {
    let (lo, hi) = (span.0.min(span.1), span.0.max(span.1));
    let seams = curve.cylinder_trace_seams(chart, span).unwrap();
    seams
        .iter()
        .map(|&(t, window)| {
            assert!(window.is_none(), "{span:?}: {seams:?}");
            assert!((lo..=hi).contains(&t), "{span:?}: {seams:?}");
            t
        })
        .collect()
}

/// R = 2 along X charted from `σZ`, r = 1 along Z, both through the origin:
/// the run chart's seam meets the `σ` loop at `t = 0` exactly and at `t = π`
/// (between `π`'s float and the next), where its larger-chart roots are read
/// from `π/2 ∓ τ`, which rounds `0` to about `−2.2e-16`. A use beside either
/// seam, inside the old period-sized slack of that root, is no crossing in
/// either direction, through the carrier or its reverse; a use ending
/// exactly on the seam at `0`, holding it, or a whole loop still is.
#[test]
fn a_larger_chart_seam_just_outside_a_short_use_is_no_crossing() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    for sigma in [1.0, -1.0] {
        let run = CylindricalSurface::with_ref_dir(origin, X, 2.0, Z * sigma).unwrap();
        let branch = CylindricalSurface::with_ref_dir(origin, Z, 1.0, X).unwrap();
        let pair = stored(run, branch);
        let curve = pair
            .curves
            .iter()
            .find(|c| c.data().side.sign() == sigma)
            .unwrap();
        let back = curve.reversed().unwrap();
        for (c, flip) in [(curve, 1.0), (&back, -1.0)] {
            let seams = |a: f64, b: f64| crossings(c, &pair.run, (flip * a, flip * b));
            for (a, b) in [
                (-2e-15, -1e-15),
                (1e-15, 2e-15),
                (PI - 2e-15, PI - 1e-15),
                (PI + 1e-15, PI + 2e-15),
            ] {
                assert_eq!(seams(a, b), Vec::<f64>::new(), "{sigma} {flip}: {a}..{b}");
                assert_eq!(seams(b, a), Vec::<f64>::new(), "{sigma} {flip}: {b}..{a}");
                check(c, &pair.run, (flip * a, flip * b));
                check(c, &pair.run, (flip * b, flip * a));
            }
            for (a, b) in [(0.0, 1e-15), (-1e-15, 0.0)] {
                assert_eq!(seams(a, b), vec![0.0], "{sigma} {flip}: {a}..{b}");
                assert_eq!(seams(b, a), vec![0.0], "{sigma} {flip}: {b}..{a}");
            }
            for (a, b) in [(-1e-15, 1e-15), (PI - 1e-15, PI + 1e-15)] {
                assert_eq!(seams(a, b).len(), 1, "{sigma} {flip}: {a}..{b}");
                assert_eq!(seams(b, a).len(), 1, "{sigma} {flip}: {b}..{a}");
                check(c, &pair.run, (flip * a, flip * b));
            }
            let whole = seams(0.0, TAU);
            assert_eq!(whole.len(), 3, "{sigma} {flip}: {whole:?}");
            assert_eq!((whole[0], whole[2]), (0.0, flip * TAU));
            assert!((whole[1] - flip * PI).abs() <= 1e-12, "{whole:?}");
            let mut reversed = seams(TAU, 0.0);
            reversed.reverse();
            assert_eq!(reversed, whole);
        }
    }
}

/// r = 1 along Z charted from X (and from X about −Z), R = 2 along X, both
/// through the origin: the branch chart's seam sits at `t = 0`. A use
/// starting a rounding below it (`−2e-17`, whose angle no multiple of `2π`
/// lands in `[0, 2π)`) starts its display on `0`, but the seam is no
/// crossing of it in either direction; nor of the mirrored use on the
/// mirrored chart. A use ending exactly on the seam or holding it still
/// crosses it at `0`.
#[test]
fn a_start_a_rounding_below_the_smaller_chart_seam_is_no_crossing() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let run = CylindricalSurface::with_ref_dir(origin, X, 2.0, Z).unwrap();
    let branch = CylindricalSurface::with_ref_dir(origin, Z, 1.0, X).unwrap();
    let pair = stored(run, branch);
    let mirror = rechart(&pair.branch, true, 0.0, 0.0);
    for curve in &pair.curves {
        let back = curve.reversed().unwrap();
        for (c, flip) in [(curve, 1.0), (&back, -1.0)] {
            for chart in [&pair.branch, &mirror] {
                let seams = |a: f64, b: f64| crossings(c, chart, (flip * a, flip * b));
                for (a, b) in [(-2e-17, -1e-17), (1e-17, 2e-17)] {
                    assert_eq!(seams(a, b), Vec::<f64>::new(), "{flip}: {a}..{b}");
                    assert_eq!(seams(b, a), Vec::<f64>::new(), "{flip}: {b}..{a}");
                    check(c, chart, (flip * a, flip * b));
                    check(c, chart, (flip * b, flip * a));
                }
                for (a, b) in [(-1e-17, 0.0), (0.0, 1e-17), (-1e-17, 1e-17)] {
                    assert_eq!(seams(a, b), vec![0.0], "{flip}: {a}..{b}");
                    assert_eq!(seams(b, a), vec![0.0], "{flip}: {b}..{a}");
                    check(c, chart, (flip * a, flip * b));
                }
                let whole = seams(0.0, TAU);
                assert_eq!(whole, vec![0.0, flip * TAU]);
            }
        }
    }
}

/// At this scale the seam-side coordinate r sin(t) rounds to zero even
/// for both ends of a nonempty use entirely on one side of the seam.
#[test]
fn a_subnormal_trim_keeps_the_geometric_seam_at_zero() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let delta = f64::from_bits(1);
    for radius in [0.125, 1.0, 2.0_f64.powi(-600)] {
        for sigma in [-1.0, 1.0] {
            let run = CylindricalSurface::with_ref_dir(origin, X, 2.0 * radius, Z * sigma).unwrap();
            let branch = CylindricalSurface::with_ref_dir(origin, Z, radius, X).unwrap();
            let pair = stored(run, branch);
            let curve = pair
                .curves
                .iter()
                .find(|c| c.data().side.sign() == sigma)
                .unwrap();
            let reversed = curve.reversed().unwrap();
            for c in [curve, &reversed] {
                for chart in [&pair.run, &pair.branch] {
                    for t in [-delta, delta] {
                        for span in [(2.0 * t, t), (t, 2.0 * t)] {
                            assert!(
                                crossings(c, chart, span).is_empty(),
                                "{radius} {sigma} {span:?}"
                            );
                        }
                        for span in [(0.0, t), (t, 0.0), (-t, t)] {
                            assert_eq!(
                                crossings(c, chart, span),
                                vec![0.0],
                                "{radius} {sigma} {span:?}"
                            );
                        }
                    }
                }
            }
        }
    }
}
