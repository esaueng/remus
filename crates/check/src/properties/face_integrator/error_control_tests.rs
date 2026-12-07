//! The error-controlled knot-aligned rule (RFC 0011) against closed forms,
//! the polygon it must keep, and the fixed rule it falls back to: #2191's
//! counterexamples, steep-carrier holes, the design reviews' witnesses, and
//! the trim limits' own contracts.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::cast_precision_loss,
    clippy::float_cmp,
    clippy::too_many_lines,
    clippy::cast_possible_wrap
)]

use super::*;

/// One face's reading by [`integrate_knot_aligned`].
type Reading = Result<Option<FaceContribution>, CheckError>;

fn uv_of(points: &[(f64, f64)]) -> FaceUv {
    FaceUv {
        boundary: UvLoop::new(
            points.iter().map(|&(u, v)| Point2::new(u, v)).collect(),
            false,
            false,
        ),
        ..FaceUv::default()
    }
}

/// A loop whose points carry the sampler's junction flags.
fn marked(points: &[(f64, f64, bool)]) -> UvLoop {
    let mut l = UvLoop::new(
        points.iter().map(|&(u, v, _)| Point2::new(u, v)).collect(),
        false,
        false,
    );
    l.corners = points.iter().map(|p| p.2).collect();
    l
}

fn unit_square() -> FaceUv {
    uv_of(&[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)])
}

fn rule(
    s: &NurbsSurface,
    order: usize,
    moments: MomentRequest,
    reference: Point3,
) -> IntegrationRule<'_> {
    IntegrationRule {
        order,
        adaptive: None,
        knots: Some((s.knots_u(), s.knots_v())),
        reference,
        moments,
        ruled_guard: false,
        flux: None,
        cone_apex: None,
        boundary: None,
    }
}

/// One face's reading by the error-controlled rule wherever it can read it,
/// even where its row count would leave the face to the fixed rule: these
/// tests are of the rule itself. [`read_gated`] reads as production does.
fn read(
    s: &NurbsSurface,
    uv: &FaceUv,
    order: usize,
    moments: MomentRequest,
    reference: Point3,
) -> Reading {
    with_error_control_forced(|| read_gated(s, uv, order, moments, reference))
}

/// One face's reading as production reads it.
fn read_gated(
    s: &NurbsSurface,
    uv: &FaceUv,
    order: usize,
    moments: MomentRequest,
    reference: Point3,
) -> Reading {
    let trim = UvTrim::boundary_of(uv);
    let scale = PatchScale {
        u: knot_axis_patch_scale(s.knots_u(), s.domain_u()),
        v: knot_axis_patch_scale(s.knots_v(), s.domain_v()),
    };
    integrate_knot_aligned::<_, false>(
        s,
        s.domain_u(),
        s.domain_v(),
        rule(s, order, moments, reference),
        -1.0,
        &trim,
        scale,
        (s.knots_u(), s.knots_v()),
    )
}

fn area(reading: &Reading) -> f64 {
    reading.as_ref().unwrap().as_ref().unwrap().area
}

fn bits(reading: &Reading) -> String {
    match reading {
        Ok(Some(c)) => format!(
            "{:?}",
            [
                c.area,
                c.volume,
                c.volume_moment_x,
                c.volume_moment_y,
                c.volume_moment_z,
                c.volume_second_x,
                c.volume_second_y,
                c.volume_second_z,
                c.volume_product_xy,
                c.volume_product_xz,
                c.volume_product_yz,
                c.centroid_x,
                c.centroid_y,
                c.centroid_z,
            ]
            .map(f64::to_bits)
        ),
        Ok(None) => "none".into(),
        Err(e) => format!("error: {e}"),
    }
}

/// Work counters of one reading, where the build counts them.
#[derive(Debug, PartialEq, Eq)]
struct Work {
    lines: u64,
    faces: u64,
    fallbacks: u64,
    splits: u64,
}

/// `f`'s reading and its work.
fn counted(f: impl FnOnce() -> Reading) -> (Reading, Option<Work>) {
    #[cfg(feature = "perf-counters")]
    {
        crate::perf::reset_integration();
        let reading = f();
        let s = crate::perf::integration_snapshot();
        (
            reading,
            Some(Work {
                lines: s.knot_aligned_lines,
                faces: s.error_controlled_faces,
                fallbacks: s.error_controlled_fallbacks,
                splits: s.error_controlled_splits,
            }),
        )
    }
    #[cfg(not(feature = "perf-counters"))]
    (f(), None)
}

/// Read `uv` by both rules; the proposed reading must be the fixed rule's,
/// bit for bit. Returns both work counts.
fn assert_reads_as_fixed(
    label: &str,
    s: &NurbsSurface,
    uv: &FaceUv,
    order: usize,
    moments: MomentRequest,
    reference: Point3,
) -> (Option<Work>, Option<Work>) {
    let (fixed, fixed_work) =
        counted(|| with_fixed_rule(|| read(s, uv, order, moments, reference)));
    let (proposed, work) = counted(|| read(s, uv, order, moments, reference));
    assert_eq!(bits(&proposed), bits(&fixed), "{label}, order {order}");
    (fixed_work, work)
}

/// The steep rational carrier of #2191: degree 1 in `u` with weights
/// `1 : w`, so `x = w u / (1 + (w − 1) u)`, and unit `v` speed with a `v`
/// knot at ½.
fn steep(weight: f64) -> NurbsSurface {
    NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 0.5, 1.0, 1.0],
        (0..2)
            .map(|i| {
                [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5)]
                    .iter()
                    .map(|&(y, z)| Point3::new(f64::from(i), y, z))
                    .collect()
            })
            .collect(),
        vec![vec![1.0; 3], vec![weight; 3]],
    )
    .unwrap()
}

/// #2191's counterexamples: the fixed rule broke `u` at the trim's vertices
/// but still integrated across a carrier's steep or folded density with a
/// fixed order; the error-controlled rule reads both to rounding (RFC 0011
/// §5.2: 4.4e-16 and 7.6e-12 at worst).
#[test]
fn issue_2191_counterexamples_read_to_rounding() {
    let s = steep(100.0);
    let uv = uv_of(&[
        (0.0, 0.0),
        (1.0, 0.0),
        (1.0, 0.51),
        (0.06, 0.51),
        (0.06, 1.0),
        (0.015, 1.0),
        (0.015, 0.51),
        (0.0, 0.51),
    ]);
    let x = |u: f64| 100.0 * u / (1.0 + 99.0 * u);
    let exact = 0.51 + 0.49 * (x(0.06) - x(0.015));
    for order in [3, 5, 8] {
        let proposed = read(
            &s,
            &uv,
            order,
            MomentRequest::Full,
            Point3::new(0.13, -0.27, 0.41),
        );
        let main = with_main_rule(|| {
            read(
                &s,
                &uv,
                order,
                MomentRequest::Full,
                Point3::new(0.13, -0.27, 0.41),
            )
        });
        let err = (area(&proposed) - exact).abs();
        assert!(err < 1e-14, "rational, order {order}: {err:e}");
        assert!(
            err <= (area(&main) - exact).abs(),
            "rational, order {order}"
        );
    }

    // A folded polynomial carrier whose density is √((u − ½)² + 1e-8).
    let (y, z) = ([0.0, 0.25, 0.75, 1.0], [0.125, -0.125, 0.125]);
    let s = NurbsSurface::new(
        2,
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
        (0..3)
            .map(|i| {
                y.iter()
                    .map(|&y| Point3::new(f64::from(i) / 20000.0, y, z[i as usize]))
                    .collect()
            })
            .collect(),
        vec![vec![1.0; 4]; 3],
    )
    .unwrap();
    let uv = uv_of(&[
        (0.0, 0.0),
        (1.0, 0.0),
        (1.0, 0.75),
        (0.5, 0.75),
        (0.5, 1.0),
        (0.0, 1.0),
        (0.0, 0.25),
        (1.0 / 9.0, 0.25),
        (1.0 / 9.0, 0.125),
        (0.0, 0.125),
    ]);
    let c = 1e-8_f64;
    let anti = |u: f64| {
        let x = u - 0.5;
        let r = x.hypot(c.sqrt());
        0.5 * (x * r + c * (x + r).ln())
    };
    let integral = |a: f64, b: f64| anti(b) - anti(a);
    let exact = integral(0.0, 1.0) - integral(0.0, 1.0 / 9.0) / 8.0 - integral(0.5, 1.0) / 4.0;
    for order in [3, 5, 8] {
        let proposed = read(
            &s,
            &uv,
            order,
            MomentRequest::Full,
            Point3::new(0.13, -0.27, 0.41),
        );
        let main = with_main_rule(|| {
            read(
                &s,
                &uv,
                order,
                MomentRequest::Full,
                Point3::new(0.13, -0.27, 0.41),
            )
        });
        let err = (area(&proposed) - exact).abs();
        assert!(err < 2e-11, "folded, order {order}: {err:e}");
        assert!(err <= (area(&main) - exact).abs(), "folded, order {order}");
    }
}

/// A circular hole sampled at 128 points with one edge junction (its seam)
/// on the steep carrier: the fixed rule reads it 3.5e-6 to 3.4e-1 off the
/// true area, the error-controlled rule 1.7e-7 to 3.7e-6, the monotone
/// limits' interpolation error, at every order (RFC 0011 §5.2).
#[test]
fn steep_carrier_holes_read_to_their_limits() {
    for (weight, cu, r) in [
        (1.0_f64, 0.5_f64, 0.3_f64),
        (100.0, 0.12, 0.1),
        (100.0, 0.2, 0.15),
        (1000.0, 0.1, 0.08),
    ] {
        let s = steep(weight);
        let hole = marked(
            &(0..128)
                .map(|k| {
                    let t = std::f64::consts::TAU * f64::from(k) / 128.0;
                    (r.mul_add(t.cos(), cu), r.mul_add(t.sin(), 0.42), k == 0)
                })
                .collect::<Vec<_>>(),
        );
        let mut uv = unit_square();
        uv.pockets = vec![hole];
        smooth_trim::mark_turns(&mut uv);
        // `1 − ∫∫_disk dx/du`, the disk's `u` substituted as `c + r sin θ`:
        // a smooth integrand, summed by Simpson's rule.
        let density = |u: f64| weight / (1.0 + (weight - 1.0) * u).powi(2);
        let f = |t: f64| 2.0 * r * r * t.cos().powi(2) * density(r.mul_add(t.sin(), cu));
        let (a, b, n) = (
            -std::f64::consts::FRAC_PI_2,
            std::f64::consts::FRAC_PI_2,
            20_000,
        );
        let h = (b - a) / f64::from(n);
        let simpson = (0..=n)
            .map(|i| {
                let w = if i == 0 || i == n {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                w * f(a + h * f64::from(i))
            })
            .sum::<f64>()
            * h
            / 3.0;
        let truth = 1.0 - simpson;
        for order in [3, 5, 8] {
            let reference = Point3::new(0.13, -0.27, 0.41);
            let proposed = read(&s, &uv, order, MomentRequest::Full, reference);
            let main = with_main_rule(|| read(&s, &uv, order, MomentRequest::Full, reference));
            let err = ((area(&proposed) - truth) / truth).abs();
            let main_err = ((area(&main) - truth) / truth).abs();
            let label = format!("w = {weight}, c = {cu}, r = {r}, order {order}");
            assert!(err < 5e-6, "{label}: {err:e}");
            assert!(err <= main_err, "{label}: {err:e} against {main_err:e}");
        }
    }
}

/// Faces on both sides of a sampled edge must read it on one limit, or a
/// solid's volume keeps the chord error of the side still on chords: a
/// throated worm wheel read 2.9e-6 off when only the error-controlled rule
/// read the curved limits. The error-controlled rule, the knot-aligned
/// fixed rule and the analytic faces' trimmed rule all read a sampled hole
/// on the same limit, which `main`'s chords are well off.
#[test]
fn every_rule_reads_a_sampled_trim_on_one_limit() {
    let s = steep(1.0);
    let (cu, cv, r) = (0.5, 0.42, 0.3_f64);
    let hole = marked(
        &(0..128)
            .map(|k| {
                let t = std::f64::consts::TAU * f64::from(k) / 128.0;
                (r.mul_add(t.cos(), cu), r.mul_add(t.sin(), cv), k == 0)
            })
            .collect::<Vec<_>>(),
    );
    let mut uv = unit_square();
    uv.pockets = vec![hole];
    smooth_trim::mark_turns(&mut uv);
    let exact = std::f64::consts::PI.mul_add(-r * r, 1.0);
    let reference = Point3::new(0.13, -0.27, 0.41);
    for order in [3, 5, 8] {
        let proposed = area(&read(&s, &uv, order, MomentRequest::Full, reference));
        let fixed = area(&with_fixed_rule(|| {
            read(&s, &uv, order, MomentRequest::Full, reference)
        }));
        let scale = PatchScale {
            u: knot_axis_patch_scale(s.knots_u(), s.domain_u()),
            v: knot_axis_patch_scale(s.knots_v(), s.domain_v()),
        };
        let trimmed = integrate_with_trimming::<_, false>(
            &s,
            s.domain_u(),
            s.domain_v(),
            rule(&s, order, MomentRequest::Full, reference),
            -1.0,
            &uv,
            scale,
        )
        .unwrap()
        .area;
        let main = area(&with_main_rule(|| {
            read(&s, &uv, order, MomentRequest::Full, reference)
        }));
        // The fixed rules keep their own `u` quadrature error, far below the
        // chord error that tells the two limits apart.
        let (err, main_err) = ((proposed - exact).abs(), (main - exact).abs());
        let chord = (main - proposed).abs();
        assert!(chord > 1e-5, "order {order}: {chord:e}");
        for (label, other) in [("fixed", fixed), ("trimmed", trimmed)] {
            let gap = (other - proposed).abs();
            assert!(
                gap < chord * 1e-4,
                "{label}, order {order}: {gap:e} against {chord:e}"
            );
        }
        // Monotone limits flatten at the circle's `v` extrema: 40 times
        // closer to the circle than the chords, not more.
        assert!(
            err < main_err / 20.0,
            "order {order}: {err:e} against {main_err:e}"
        );
    }
}

/// A carrier of degree 1 in `u` with a knot at 0.1, `x` through `xs` with
/// weights `ws`, and `v` along `y` through `vs` with knots `v_knots`.
fn bent(xs: [f64; 3], ws: [f64; 3], v_knots: Vec<f64>, vs: &[f64]) -> NurbsSurface {
    NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 0.1, 1.0, 1.0],
        v_knots,
        (0..3)
            .map(|i| vs.iter().map(|&v| Point3::new(xs[i], v, 0.0)).collect())
            .collect(),
        (0..3).map(|i| vec![ws[i]; vs.len()]).collect(),
    )
    .unwrap()
}

fn shoelace(points: &[(f64, f64)]) -> f64 {
    let n = points.len();
    (0..n)
        .map(|i| {
            let (a, b) = (points[i], points[(i + 1) % n]);
            a.0 * b.1 - b.0 * a.1
        })
        .sum::<f64>()
        .abs()
        / 2.0
}

/// Review finding 1 (§3.4): weights 1 : 1e12 hide half the face's `x` range
/// in `u < 1e-12`. No sampled rule sees it; the rule reads 0.5, as the fixed
/// rule does, at every order.
#[test]
fn hidden_mass_stays_hidden() {
    let s = bent(
        [0.0, 0.5, 1.0],
        [1.0, 1e12, 1e12],
        vec![0.0, 0.0, 1.0, 1.0],
        &[0.0, 1.0],
    );
    let uv = uv_of(&[
        (0.0, 0.0),
        (1.0, 0.0),
        (1.0, 1.0),
        (0.1, 1.0),
        (0.1, 0.5),
        (0.0, 0.5),
    ]);
    for order in [3, 5, 8] {
        let proposed = read(
            &s,
            &uv,
            order,
            MomentRequest::Full,
            Point3::new(0.0, -1.49999, -1.0),
        );
        assert!((area(&proposed) - 0.5).abs() < 1e-9, "order {order}");
    }
}

/// Review finding 2: a straight-edged peak 1.5e-4 high whose every turn is
/// below the corner threshold reads exactly.
#[test]
fn flat_peak_reads_exactly() {
    let s = bent(
        [0.0, 0.1, 1.0],
        [1.0; 3],
        vec![0.0, 0.0, 1.0, 1.0],
        &[0.0, 1.0],
    );
    let uv = uv_of(&[
        (0.0, 0.0),
        (1.0, 0.0),
        (1.0, 0.5),
        (0.058, 0.5),
        (0.053, 0.5),
        (0.048, 0.50015),
        (0.043, 0.5),
        (0.038, 0.5),
        (0.0, 0.5),
    ]);
    let exact = 0.5 + 0.5 * 0.01 * 0.00015;
    for order in [3, 5, 8] {
        let proposed = read(
            &s,
            &uv,
            order,
            MomentRequest::Full,
            Point3::new(0.0, -1.49999, -1.0),
        );
        assert!((area(&proposed) - exact).abs() < 1e-14, "order {order}");
    }
}

/// Review finding 3: sampled curves within their interpolants' deviation of
/// another segment keep their chords, so the reading is the polygon's: a
/// curve under a flat top beside a `v` knot at 0.501, and a strip 1e-3
/// thick over a concave curve (no negative span, no erased hole).
#[test]
fn close_segments_keep_the_polygon() {
    let s = bent(
        [0.0, 0.1, 1.0],
        [1.0; 3],
        vec![0.0, 0.0, 0.501, 1.0, 1.0],
        &[0.0, 0.501, 1.0],
    );
    let flat_top = [
        (0.2, 0.48, true),
        (0.4, 0.5, false),
        (0.6, 0.5, false),
        (0.8, 0.48, true),
        (0.8, 0.5005, true),
        (0.2, 0.5005, true),
    ];
    let strip = [
        (0.2, 0.30, true),
        (0.4, 0.40, false),
        (0.6, 0.48, false),
        (0.8, 0.54, true),
        (0.8, 0.541, true),
        (0.6, 0.481, true),
        (0.4, 0.401, true),
        (0.2, 0.301, true),
    ];
    for (label, hole) in [("flat top", &flat_top[..]), ("strip", &strip[..])] {
        let mut uv = unit_square();
        uv.pockets = vec![marked(hole)];
        smooth_trim::mark_turns(&mut uv);
        let polygon: Vec<(f64, f64)> = hole.iter().map(|&(u, v, _)| (u, v)).collect();
        let exact = 1.0 - shoelace(&polygon);
        for order in [3, 5, 8] {
            for moments in [MomentRequest::Full, MomentRequest::SignedVolume] {
                let reading = read(&s, &uv, order, moments, Point3::new(0.0, -1.49999, -1.0));
                let c = reading.unwrap().unwrap();
                // The plane z = 0 about a reference one below: volume is
                // area / 3.
                let read_area = if moments == MomentRequest::Full {
                    c.area
                } else {
                    3.0 * c.volume.abs()
                };
                assert!(
                    (read_area - exact).abs() < 1e-13,
                    "{label}, order {order}: {:e}",
                    read_area - exact
                );
            }
        }
    }
}

fn grid(nu: usize, nv: usize, col0_weight: f64) -> NurbsSurface {
    let knots = |n: usize| {
        let mut k = vec![0.0, 0.0];
        k.extend((1..n).map(|i| i as f64 / n as f64));
        k.extend([1.0, 1.0]);
        k
    };
    NurbsSurface::new(
        1,
        1,
        knots(nu),
        knots(nv),
        (0..=nu)
            .map(|i| {
                (0..=nv)
                    .map(|j| Point3::new(i as f64 / nu as f64, j as f64 / nv as f64, 0.0))
                    .collect()
            })
            .collect(),
        (0..=nu)
            .map(|i| vec![if i == 0 { col0_weight } else { 1.0 }; nv + 1])
            .collect(),
    )
    .unwrap()
}

/// Review finding 4: a 520 × 520-span face passes the line budget before
/// anything is read; both rules refuse it the same way, reading nothing.
#[test]
fn over_budget_faces_take_the_fixed_refusal() {
    let s = grid(520, 520, 1.0);
    let (fixed, proposed) = assert_reads_as_fixed(
        "520 x 520",
        &s,
        &unit_square(),
        5,
        MomentRequest::Full,
        Point3::new(0.0, 0.0, -1.0),
    );
    if let (Some(fixed), Some(proposed)) = (fixed, proposed) {
        assert_eq!((fixed.lines, proposed.lines), (0, 0));
    }

    // Re-check 2, finding 2: 2¹⁸ `u` spans at order 3, exactly the budget,
    // refused on the break count.
    let n = 1usize << 18;
    let mut ku = vec![0.0, 0.0];
    ku.extend((1..n).map(|i| i as f64 / n as f64));
    ku.extend([1.0, 1.0]);
    let ctrl = (0..=n)
        .map(|i| {
            let x = i as f64 / n as f64;
            vec![Point3::new(x, 0.0, 0.0), Point3::new(x, 1.0, 0.0)]
        })
        .collect();
    let s = NurbsSurface::new(
        1,
        1,
        ku,
        vec![0.0, 0.0, 1.0, 1.0],
        ctrl,
        vec![vec![1.0; 2]; n + 1],
    )
    .unwrap();
    let (fixed, proposed) = assert_reads_as_fixed(
        "2^18 spans",
        &s,
        &unit_square(),
        3,
        MomentRequest::Full,
        Point3::new(0.0, 0.0, -1.0),
    );
    if let (Some(fixed), Some(proposed)) = (fixed, proposed) {
        assert_eq!((fixed.lines, proposed.lines), (0, 0));
    }
}

/// Re-check findings 1 and 3: faces the fixed rule admits under its budget
/// whose Kronrod rows do not fit in what it leaves are read by the fixed
/// rule, bit for bit, and the lines spent with the fallback stay within the
/// budget.
#[test]
fn faces_whose_kronrod_rows_do_not_fit_read_as_fixed() {
    for (label, s, order, main_lines) in [
        ("450 x 450", grid(450, 450, 1.0), 5, 1_012_500),
        (
            "396 x 396, steep first column",
            grid(396, 396, 2.0),
            3,
            470_448,
        ),
    ] {
        let (fixed, proposed) = assert_reads_as_fixed(
            label,
            &s,
            &unit_square(),
            order,
            MomentRequest::Full,
            Point3::new(0.0, 0.0, -1.0),
        );
        if let (Some(fixed), Some(proposed)) = (fixed, proposed) {
            assert_eq!(fixed.lines, main_lines, "{label}");
            assert_eq!((proposed.faces, proposed.fallbacks), (1, 1), "{label}");
            let budget = (MAX_KNOT_ALIGNED_CELLS * order) as u64;
            assert!(proposed.lines <= budget, "{label}: {}", proposed.lines);
        }
    }
}

/// A slit 3.1e-6 wide over a sampled curve with two dips: limits that would
/// swap between Kronrod nodes.
fn slit_face() -> FaceUv {
    let lower = [0.0, 0.54, 0.55, 0.57, 0.59, 0.61, 0.63, 0.65, 0.66, 1.0];
    let mut points: Vec<(f64, f64, bool)> = lower
        .iter()
        .map(|&x| {
            let dip = if x == 0.57 || x == 0.63 {
                0.001 / 16.0
            } else {
                0.0
            };
            (
                0.25 + x / 16.0,
                0.4 + 0.1 * x / 16.0 - dip,
                x == 0.0 || x == 1.0,
            )
        })
        .collect();
    points.push((0.25 + 1.0 / 16.0, 0.4 + (0.1 + 0.00005) / 16.0, true));
    points.push((0.25, 0.4 + 0.00005 / 16.0, true));
    let mut uv = unit_square();
    uv.pockets = vec![marked(&points)];
    smooth_trim::mark_turns(&mut uv);
    uv
}

/// Re-check findings 2 and 5: on the slit the close segments stay on their
/// chords and the reading is the polygon's (area `1 − 3.515625e-7`) to the
/// limits' error; with a `v` knot between the chord's and the cubic's
/// crossing, a capped attempt reads as the fixed rule, bit for bit: its
/// breaks are the fixed rule's, crossings found on the chords.
#[test]
fn slit_reads_its_polygon_or_falls_back() {
    let affine = NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 0.2, 1.0, 1.0],
        (0..2)
            .map(|i| {
                [0.0, 0.2, 1.0]
                    .iter()
                    .map(|&y| Point3::new(f64::from(i), y, 0.0))
                    .collect()
            })
            .collect(),
        vec![vec![1.0; 3]; 2],
    )
    .unwrap();
    let uv = slit_face();
    for order in [3, 5, 8] {
        let reading = read(
            &affine,
            &uv,
            order,
            MomentRequest::Full,
            Point3::new(0.0, 0.0, -1.0),
        );
        let err = (area(&reading) - (1.0 - 3.515_625e-7)).abs();
        assert!(err < 5e-9, "order {order}: {err:e}");
    }
    let k = 0.4 + 0.0587 / 16.0;
    let speed = NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, k, 1.0, 1.0],
        (0..2)
            .map(|i| {
                [0.0, 2.0 * k, 2.0 * k + (1.0 - k)]
                    .iter()
                    .map(|&y| Point3::new(f64::from(i), y, 0.0))
                    .collect()
            })
            .collect(),
        vec![vec![1.0; 3]; 2],
    )
    .unwrap();
    for order in [5, 8] {
        let reference = Point3::new(0.0, 0.0, -1.0);
        let unforced = area(&read(&speed, &uv, order, MomentRequest::Full, reference));
        let fixed = area(&with_fixed_rule(|| {
            read(&speed, &uv, order, MomentRequest::Full, reference)
        }));
        assert!((unforced - fixed).abs() < 1e-8, "order {order}");
        let restore = error_control::FORCE_CAP.replace(true);
        let (_, work) = assert_reads_as_fixed(
            "slit beside a knot",
            &speed,
            &uv,
            order,
            MomentRequest::Full,
            reference,
        );
        error_control::FORCE_CAP.set(restore);
        if let Some(work) = work {
            assert_eq!(work.fallbacks, 1, "order {order}");
        }
    }
}

/// Re-check finding 4: a degree-5 graph face refines alike in two frames,
/// and re-check 2, finding 1: `(u + u², v, 0)` with full moments about the
/// origin, plain and turned 45° about `y`, converges in both frames without
/// a cap, though its moment integrands differ between them.
#[test]
fn frames_refine_without_a_cap() {
    // h on each of 16 spans: 3e-8 / 16 · ∫₀ᵗ P₄(2s − 1) ds, in Bernstein form.
    let p4 = [3.0 / 8.0, 0.0, -30.0 / 8.0, 0.0, 35.0 / 8.0];
    let mut q = [0.0_f64; 5];
    for (k, &c) in p4.iter().enumerate() {
        for (j, qj) in q.iter_mut().enumerate().take(k + 1) {
            let binom = (1..=j).fold(1.0, |acc, i| acc * (k + 1 - i) as f64 / i as f64);
            *qj += c * binom * 2f64.powi(j as i32) * (-1f64).powi((k - j) as i32);
        }
    }
    let mut a = [0.0_f64; 6];
    for j in 0..5 {
        a[j + 1] = 3e-8 / 16.0 * q[j] / (j + 1) as f64;
    }
    let choose =
        |n: usize, r: usize| (1..=r).fold(1.0, |acc, i| acc * (n + 1 - i) as f64 / i as f64);
    let bern: Vec<f64> = (0..6)
        .map(|j| (0..=j).map(|i| choose(j, i) / choose(5, i) * a[i]).sum())
        .collect();
    let mut knots = vec![0.0; 6];
    for k in 1..16 {
        knots.extend(std::iter::repeat_n(f64::from(k) / 16.0, 5));
    }
    knots.extend([1.0; 6]);
    let r = std::f64::consts::FRAC_1_SQRT_2;
    let graph = |turned: bool| {
        let ctrl = (0..81)
            .map(|i| {
                let (span, j) = if i == 80 { (15, 5) } else { (i / 5, i % 5) };
                let x = (span as f64 + j as f64 / 5.0) / 16.0;
                let z = bern[j];
                [0.0, 1.0]
                    .iter()
                    .map(|&y| {
                        if turned {
                            Point3::new(r * (x - y), r * (x + y), z)
                        } else {
                            Point3::new(x, y, z)
                        }
                    })
                    .collect()
            })
            .collect();
        NurbsSurface::new(
            5,
            1,
            knots.clone(),
            vec![0.0, 0.0, 1.0, 1.0],
            ctrl,
            vec![vec![1.0; 2]; 81],
        )
        .unwrap()
    };
    let mut works = Vec::new();
    for turned in [false, true] {
        let (reading, work) = counted(|| {
            read(
                &graph(turned),
                &unit_square(),
                3,
                MomentRequest::VolumeAreaAndFlux,
                Point3::new(0.0, 0.0, -1.0),
            )
        });
        assert!(
            (area(&reading) - 1.0).abs() < 1e-15,
            "graph, turned {turned}"
        );
        works.extend(work);
    }
    if let [plain, turned] = &works[..] {
        assert_eq!(plain.fallbacks + turned.fallbacks, 0);
        assert_eq!(plain.splits, turned.splits);
    }

    for turned in [false, true] {
        let ctrl = [0.0, 0.5, 2.0]
            .iter()
            .map(|&x| {
                [0.0, 0.5, 1.0]
                    .iter()
                    .map(|&y| {
                        if turned {
                            Point3::new(r * x, y, -r * x)
                        } else {
                            Point3::new(x, y, 0.0)
                        }
                    })
                    .collect()
            })
            .collect();
        let s = NurbsSurface::new(
            2,
            1,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.5, 1.0, 1.0],
            ctrl,
            vec![vec![1.0; 3]; 3],
        )
        .unwrap();
        let (reading, work) = counted(|| {
            read(
                &s,
                &unit_square(),
                3,
                MomentRequest::Full,
                Point3::new(0.0, 0.0, 0.0),
            )
        });
        assert!(
            (area(&reading) - 2.0).abs() < 1e-13,
            "u + u², turned {turned}"
        );
        if let Some(work) = work {
            assert_eq!(work.fallbacks, 0, "u + u², turned {turned}");
        }
    }
}

/// The order-3 signed volume of `uv` about `(0, 0, −1)` and about `far`,
/// both read by the error-controlled rule.
fn read_near_and_far(
    s: &NurbsSurface,
    uv: &FaceUv,
    far: Point3,
) -> (FaceContribution, FaceContribution) {
    let read_about = |reference| {
        let (reading, work) = counted(|| read(s, uv, 3, MomentRequest::SignedVolume, reference));
        if let Some(work) = work {
            assert_eq!((work.faces, work.fallbacks), (1, 0));
        }
        reading.unwrap().unwrap()
    };
    (read_about(Point3::new(0.0, 0.0, -1.0)), read_about(far))
}

/// Re-checks 3 to 5: nothing that is not finite is accepted. A reference
/// 1e160 away reads the signed volume through scaled bounds, and a full
/// reading reads it alike, its `|p|³` moments overflowing as the fixed
/// rule's do. About references 1e308 away the face-wide sums would
/// overflow; the rule refines about a point of the face instead, so it
/// reads these faces as it reads them nearby (the same area), and a sum
/// it cannot form about the caller's reference is the fixed rule's.
#[test]
fn non_finite_values_fall_back_to_the_fixed_rule() {
    // x = u / (0.05 + 0.95 u), z = u, y = v.
    let ctrl = [(0.0, 0.0), (0.5 / 0.525, 0.025 / 0.525), (1.0, 1.0)]
        .iter()
        .map(|&(x, z)| {
            [0.0, 0.5, 1.0]
                .iter()
                .map(|&y| Point3::new(x, y, z))
                .collect()
        })
        .collect();
    let s = NurbsSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 0.5, 1.0, 1.0],
        ctrl,
        vec![vec![0.05; 3], vec![0.525; 3], vec![1.0; 3]],
    )
    .unwrap();
    let far = Point3::new(0.0, 0.0, -1e160);
    let exact = 1e160 / 3.0;
    let proposed = read(&s, &unit_square(), 3, MomentRequest::SignedVolume, far);
    let fixed = with_fixed_rule(|| read(&s, &unit_square(), 3, MomentRequest::SignedVolume, far));
    let volume = |r: &Reading| r.as_ref().unwrap().as_ref().unwrap().volume.abs();
    let err = ((volume(&proposed) - exact) / exact).abs();
    assert!(err < 1e-7, "{err:e}");
    assert!(((volume(&fixed) - exact) / exact).abs() > 1e-3);
    // A full reading refines as the signed volume does and is moved to the
    // reference after, so its area and volume are the signed volume's bit
    // for bit; its third-order moments overflow as the fixed rule's do.
    let full = read(&s, &unit_square(), 3, MomentRequest::Full, far);
    let (light, heavy) = (
        proposed.as_ref().unwrap().as_ref().unwrap(),
        full.as_ref().unwrap().as_ref().unwrap(),
    );
    assert_eq!(heavy.area.to_bits(), light.area.to_bits());
    assert_eq!(heavy.volume.to_bits(), light.volume.to_bits());
    assert!(
        !heavy.volume_second_z.is_finite(),
        "{}",
        heavy.volume_second_z
    );
    let fixed_full = with_fixed_rule(|| read(&s, &unit_square(), 3, MomentRequest::Full, far));
    assert!(!fixed_full.unwrap().unwrap().volume_second_z.is_finite());

    // x = t / (0.1 + 0.9 t), y = 2 v, z = 3 t, t = u / 256: every cell's
    // magnitude finite, their sum not.
    let ctrl = [(0.0, 0.0), (0.5 / 0.55, 0.15 / 0.55), (1.0, 3.0)]
        .iter()
        .map(|&(x, z)| {
            [0.0, 1.0, 2.0]
                .iter()
                .map(|&y| Point3::new(x, y, z))
                .collect()
        })
        .collect();
    let s = NurbsSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, 256.0, 256.0, 256.0],
        vec![0.0, 0.0, 0.5, 1.0, 1.0],
        ctrl,
        vec![vec![0.1; 3], vec![0.55; 3], vec![1.0; 3]],
    )
    .unwrap();
    let uv = uv_of(&[(0.0, 0.0), (256.0, 0.0), (256.0, 1.0), (0.0, 1.0)]);
    // The face's vector area is `(1, 0, 3) × (0, 2, 0) = (−6, 0, 2)`, so
    // about `z = −1e308` its volume is `1e308 · 2 / 3` give or take its
    // own (unit-sized) volume.
    let (near, far) = read_near_and_far(&s, &uv, Point3::new(0.0, 0.0, -1e308));
    assert_eq!(far.area.to_bits(), near.area.to_bits());
    let exact = 2.0 * (1e308 / 3.0);
    assert!(
        ((far.volume.abs() - exact) / exact).abs() < 1e-12,
        "volume {:e}",
        far.volume
    );

    // x = t / (0.004 + 0.996 t), y = 5.4 v, z = 0.001 t, t = u / 65536:
    // every cell and the sums finite, the assembled volume not.
    let ctrl = [(0.0, 0.0), (0.5 / 0.502, 0.000_002 / 0.502), (1.0, 0.001)]
        .iter()
        .map(|&(x, z)| {
            [0.0, 2.7, 5.4]
                .iter()
                .map(|&y| Point3::new(x, y, z))
                .collect()
        })
        .collect();
    let d = 65536.0;
    let s = NurbsSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, d, d, d],
        vec![0.0, 0.0, 0.5, 1.0, 1.0],
        ctrl,
        vec![vec![0.004; 3], vec![0.502; 3], vec![1.0; 3]],
    )
    .unwrap();
    let uv = uv_of(&[(0.0, 0.0), (d, 0.0), (d, 1.0), (0.0, 1.0)]);
    // Vector area `(1, 0, 0.001) × (0, 5.4, 0)`: about `z = −1e308` the
    // volume is `1e308 · 5.4 / 3`, past `f64`. The error-controlled sum
    // overflows, and the volume read about a vertex of the trim and moved
    // to the reference by the same vector area the face cache moves it by
    // overflows too: the volume reads infinite, as it is. (The fixed rule's
    // sum, of its own accuracy, reads finite.)
    let far_reference = Point3::new(0.0, 0.0, -1e308);
    let (near, far) = read_near_and_far(&s, &uv, far_reference);
    assert_eq!(far.area.to_bits(), near.area.to_bits());
    assert!(far.volume.is_infinite(), "volume {:e}", far.volume);
}

/// A full reading and a volume-only one refine alike, so the full reading
/// answers the volume request bit for bit (the face cache serves one from
/// the other).
#[test]
fn volume_only_readings_match_full_ones() {
    let s = steep(100.0);
    let mut uv = unit_square();
    uv.pockets = vec![marked(
        &(0..64)
            .map(|k| {
                let t = std::f64::consts::TAU * f64::from(k) / 64.0;
                (
                    0.1f64.mul_add(t.cos(), 0.2),
                    0.1f64.mul_add(t.sin(), 0.42),
                    k == 0,
                )
            })
            .collect::<Vec<_>>(),
    )];
    smooth_trim::mark_turns(&mut uv);
    for order in [3, 5, 8] {
        let reference = Point3::new(0.13, -0.27, 0.41);
        let full = read(&s, &uv, order, MomentRequest::Full, reference)
            .unwrap()
            .unwrap();
        let light = read(&s, &uv, order, MomentRequest::VolumeAreaAndFlux, reference)
            .unwrap()
            .unwrap();
        assert_eq!(full.area.to_bits(), light.area.to_bits(), "order {order}");
        assert_eq!(
            full.volume.to_bits(),
            light.volume.to_bits(),
            "order {order}"
        );
        assert_eq!(light.volume_moment_x, 0.0, "order {order}");
    }
}

/// Review findings 1 and 5: on the unit patch `(100u / (1 + 99u), v, 0)`
/// an order-5 reading about `(0, 0, −1e104)` used to refine about that
/// reference: its volume bounds overflowed, the attempt fell back, and the
/// face read area 0.964 where one about `(0, 0, −1)` read 1, while a
/// signed-volume request refined otherwise again. Every request now refines
/// about a point of the face and moves the reading to the reference, so the
/// requests agree bit for bit and every reference reads the closed form.
#[test]
fn every_request_and_reference_refines_alike() {
    let s = NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 0.5, 1.0, 1.0],
        (0..2)
            .map(|i| {
                [0.0, 0.5, 1.0]
                    .iter()
                    .map(|&y| Point3::new(f64::from(i), y, 0.0))
                    .collect()
            })
            .collect(),
        vec![vec![1.0; 3], vec![100.0; 3]],
    )
    .unwrap();
    for height in [1.0, 1e104] {
        let reference = Point3::new(0.0, 0.0, -height);
        let readings = [
            MomentRequest::SignedVolume,
            MomentRequest::VolumeAreaAndFlux,
            MomentRequest::Full,
        ]
        .map(|moments| {
            read(&s, &unit_square(), 5, moments, reference)
                .unwrap()
                .unwrap()
        });
        for c in &readings {
            assert!((c.area - 1.0).abs() < 1e-13, "{height:e}: area {}", c.area);
            let exact = height / 3.0;
            assert!(
                ((c.volume.abs() - exact) / exact).abs() < 1e-13,
                "{height:e}: volume {:e}",
                c.volume
            );
            assert_eq!(c.area.to_bits(), readings[2].area.to_bits(), "{height:e}");
            assert_eq!(
                c.volume.to_bits(),
                readings[2].volume.to_bits(),
                "{height:e}"
            );
        }
    }
}

/// A full reading moved to the caller's reference matches the order-20 fixed
/// rule read about it on the same limits: every moment of a holed face on a
/// moderately steep carrier, about references near and far. Order 8 reads
/// this face within 1e-9 of that rule about its own point, so what is left
/// is the move. (At order 5 the error estimates pass on a reading 7e-8 off
/// in area: they estimate the error, they do not bound it.)
#[test]
fn moved_readings_match_fresh_ones() {
    let s = steep(2.0);
    let mut uv = unit_square();
    uv.pockets = vec![marked(
        &(0..64)
            .map(|k| {
                let t = std::f64::consts::TAU * f64::from(k) / 64.0;
                (
                    0.1f64.mul_add(t.cos(), 0.2),
                    0.1f64.mul_add(t.sin(), 0.42),
                    k == 0,
                )
            })
            .collect::<Vec<_>>(),
    )];
    smooth_trim::mark_turns(&mut uv);
    let values = |r: Reading| {
        let c = r.unwrap().unwrap();
        [
            c.volume,
            c.volume_moment_x,
            c.volume_moment_y,
            c.volume_moment_z,
            c.volume_second_x,
            c.volume_second_y,
            c.volume_second_z,
            c.volume_product_xy,
            c.volume_product_xz,
            c.volume_product_yz,
            c.centroid_x,
            c.centroid_y,
            c.centroid_z,
        ]
    };
    for reference in [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.13, -0.27, 0.41),
        Point3::new(-3.0, 5.0, 2.0),
        Point3::new(400.0, -900.0, 250.0),
    ] {
        let moved = values(read(&s, &uv, 8, MomentRequest::Full, reference));
        let fixed = values(with_fixed_rule(|| {
            read(&s, &uv, 20, MomentRequest::Full, reference)
        }));
        let d = (reference - Point3::new(0.0, 0.0, 0.0)).length() + 1.0;
        // Each field's degree in the reference's distance.
        let degrees = [1, 2, 2, 2, 3, 3, 3, 3, 3, 3, 1, 1, 1];
        for (k, ((a, b), degree)) in moved.iter().zip(fixed).zip(degrees).enumerate() {
            let scale = d.powi(degree);
            assert!(
                (a - b).abs() <= 1e-9 * scale,
                "{reference:?}, field {k}: {a:e} vs fixed {b:e}"
            );
        }
    }
}

/// Review finding 4: an order past the Gauss tables reads as the largest
/// order the tables hold, as the fixed rule clamps it, instead of
/// overflowing.
#[test]
fn orders_past_the_tables_read_as_the_largest() {
    let s = steep(3.0);
    let reference = Point3::new(0.0, 0.0, -1.0);
    for moments in [MomentRequest::SignedVolume, MomentRequest::Full] {
        let largest = read(
            &s,
            &unit_square(),
            remus_math::quadrature::MAX_ORDER,
            moments,
            reference,
        );
        let past = read(&s, &unit_square(), usize::MAX, moments, reference);
        assert_eq!(bits(&past), bits(&largest));
    }
}

/// Error control reads a face only where its first pass needs fewer `u` rows
/// than the fixed rule: on a sampled hole, whose every sample breaks the
/// fixed rule's `u`. A face read as its parameter rectangle, or trimmed by a
/// polygon of a few vertices, needs `2m + 1` Kronrod rows per cell against
/// `order` Gauss rows, and is read by the fixed rule bit for bit (a helical
/// gear's volume took 1.6 times `main`'s time before this gate).
#[test]
fn error_control_reads_only_where_it_reads_fewer_rows() {
    let reference = Point3::new(0.13, -0.27, 0.41);
    let polygon = uv_of(&[
        (0.0, 0.0),
        (1.0, 0.0),
        (1.0, 0.51),
        (0.06, 0.51),
        (0.06, 1.0),
        (0.015, 1.0),
        (0.015, 0.51),
        (0.0, 0.51),
    ]);
    for (label, s, uv) in [
        ("rectangle, 8 x 8 spans", grid(8, 8, 1.0), unit_square()),
        ("rectangle, steep", steep(100.0), unit_square()),
        ("few-vertex polygon", steep(100.0), polygon),
    ] {
        for order in [3, 5, 8] {
            let (fixed, _) = counted(|| {
                with_fixed_rule(|| read_gated(&s, &uv, order, MomentRequest::Full, reference))
            });
            let (gated, work) =
                counted(|| read_gated(&s, &uv, order, MomentRequest::Full, reference));
            assert_eq!(bits(&gated), bits(&fixed), "{label}, order {order}");
            if let Some(work) = work {
                assert_eq!(work.faces, 0, "{label}, order {order}");
            }
        }
    }

    let s = steep(1.0);
    let mut uv = unit_square();
    uv.pockets = vec![marked(
        &(0..128)
            .map(|k| {
                let t = std::f64::consts::TAU * f64::from(k) / 128.0;
                (
                    0.3f64.mul_add(t.cos(), 0.5),
                    0.3f64.mul_add(t.sin(), 0.42),
                    k == 0,
                )
            })
            .collect::<Vec<_>>(),
    )];
    smooth_trim::mark_turns(&mut uv);
    for order in [3, 5, 8] {
        let forced = read(&s, &uv, order, MomentRequest::Full, reference);
        let (gated, work) = counted(|| read_gated(&s, &uv, order, MomentRequest::Full, reference));
        assert_eq!(bits(&gated), bits(&forced), "sampled hole, order {order}");
        if let Some(work) = work {
            assert_eq!((work.faces, work.fallbacks), (1, 0), "order {order}");
        }
    }
}

/// Zigzag outlines and holes, unmarked: no sampler provenance.
fn unmarked_trims() -> Vec<FaceUv> {
    let zigzag = |n: u32, lo: f64| {
        (0..n)
            .map(|i| {
                (
                    lo + 0.6 * f64::from(i % 2),
                    0.1 + 0.8 * f64::from(i) / f64::from(n),
                )
            })
            .collect::<Vec<_>>()
    };
    let mut faces = Vec::new();
    let mut face = uv_of(&zigzag(17, 0.2));
    faces.push(face.clone());
    face.boundary = UvLoop::new(
        [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
            .iter()
            .map(|&(u, v)| Point2::new(u, v))
            .collect(),
        false,
        false,
    );
    face.pockets = vec![UvLoop::new(
        (0..40)
            .map(|k| {
                let t = std::f64::consts::TAU * f64::from(k) / 40.0;
                Point2::new(0.2f64.mul_add(t.cos(), 0.45), 0.25f64.mul_add(t.sin(), 0.5))
            })
            .collect(),
        false,
        false,
    )];
    faces.push(face);
    faces
}

/// An unmarked trim (no sampler provenance) reads exactly as the fixed
/// rule reads it: the same spans, bit for bit, at every abscissa, and the
/// same `u` breaks.
#[test]
fn unmarked_trims_read_as_the_fixed_rule() {
    let v_knots = [0.3, 0.5, 0.71];
    let u_knots = [0.25, 0.6];
    for (n, uv) in unmarked_trims().iter().enumerate() {
        let trim = UvTrim::boundary_of(uv);
        let (mut cuts, mut pairs) = (Vec::new(), Vec::new());
        let (mut fixed, mut curved) = (Vec::new(), Vec::new());
        for i in 0..=2000 {
            let u = f64::from(i) / 2000.0;
            trim.v_spans_into(u, (0.0, 1.0), &mut cuts, &mut fixed);
            trim.v_spans_curved_into(u, (0.0, 1.0), &mut pairs, &mut curved);
            let b = |s: &[(f64, f64)]| {
                s.iter()
                    .map(|p| (p.0.to_bits(), p.1.to_bits()))
                    .collect::<Vec<_>>()
            };
            assert_eq!(b(&fixed), b(&curved), "trim {n}, u = {u}");
        }
        let mut expected = trim.u_breaks((0.0, 1.0));
        expected.extend(u_knots);
        expected.extend(
            trim.knot_crossing_breaks((0.0, 1.0), &v_knots, usize::MAX)
                .unwrap(),
        );
        expected.compact_sort_by(f64::total_cmp);
        expected.dedup();
        let breaks = trim
            .smooth_u_breaks((0.0, 1.0), &u_knots, &v_knots, usize::MAX)
            .unwrap();
        assert_eq!(breaks, expected, "trim {n}");
    }
}

/// A sampled circle marked at its seam keeps its interior segments curved,
/// each within its deviation bound of its chord and monotone between its
/// end values, and its breaks drop to the seam, its `u` extrema and the
/// knot crossings.
#[test]
fn monotone_limits_stay_within_their_bounds() {
    let n = 96;
    let hole = marked(
        &(0..n)
            .map(|k| {
                let t = std::f64::consts::TAU * f64::from(k) / f64::from(n);
                (
                    0.3f64.mul_add(t.cos(), 0.5),
                    0.2f64.mul_add(t.sin(), 0.5),
                    k == 0,
                )
            })
            .collect::<Vec<_>>(),
    );
    let mut uv = unit_square();
    uv.pockets = vec![hole];
    smooth_trim::mark_turns(&mut uv);
    let trim = UvTrim::boundary_of(&uv);
    let curves = &trim.curves().pockets[0];
    let l = &uv.pockets[0];
    let mut curved = 0;
    for i in 0..l.points.len() {
        let (a, b) = l.crossing_segment(i, false);
        if curves.is_chord(i) {
            continue;
        }
        curved += 1;
        let h = b.x() - a.x();
        let secant = (b.y() - a.y()) / h;
        let mut departure = 0.0_f64;
        for t in [0.0, 1.0] {
            // The cubic's end slopes from finite differences of the limit.
            let e = 1e-6;
            let (t0, t1) = if t == 0.0 { (0.0, e) } else { (1.0 - e, 1.0) };
            let slope =
                (curves.limit(i, a, b, t1).unwrap() - curves.limit(i, a, b, t0).unwrap()) / (h * e);
            departure = departure.max((slope - secant).abs());
        }
        let bound = h.abs() * departure / 4.0 * (1.0 + 1e-4) + 1e-15;
        let (lo, hi) = (a.y().min(b.y()), a.y().max(b.y()));
        for k in 0..=64 {
            let t = f64::from(k) / 64.0;
            let v = curves.limit(i, a, b, t).unwrap();
            let chord = (b.y() - a.y()).mul_add(t, a.y());
            assert!((v - chord).abs() <= bound, "segment {i} at {t}");
            assert!(v >= lo - 1e-15 && v <= hi + 1e-15, "segment {i} at {t}");
        }
    }
    assert!(curved > n as usize - 8, "{curved} curved segments");
    let breaks = trim
        .smooth_u_breaks((0.0, 1.0), &[], &[], usize::MAX)
        .unwrap();
    // The ends, the seam (u = 0.8, also the u maximum), the u minimum, and
    // the vertices of the few segments next to them.
    assert!(breaks.len() < 12, "{breaks:?}");
}

/// Review finding 2: a face at the line budget whose chords cross a `v`
/// knot on one more row than its curved limit. `main` counted its chords and
/// refused it; the counting pass counts both, so the face is refused still.
#[test]
fn faces_main_refused_on_their_chords_stay_refused() {
    let mut ku = vec![0.0, 0.0];
    ku.extend(
        (1..512)
            .filter(|k| k % 4 != 0)
            .map(|k| f64::from(k) / 512.0),
    );
    ku.extend([1.0, 1.0]);
    let mut kv = vec![0.0, 0.0];
    kv.extend((1..=510).map(|k| 0.79 * f64::from(k) / 510.0));
    kv.push(0.819_941_528_916_015_7);
    kv.extend([1.0, 1.0]);
    let us = ku[1..ku.len() - 1].to_vec();
    let vs = kv[1..kv.len() - 1].to_vec();
    let ctrl = us
        .iter()
        .map(|&u| vs.iter().map(|&v| Point3::new(u, v, 0.0)).collect())
        .collect();
    let s = NurbsSurface::new(1, 1, ku, kv, ctrl, vec![vec![1.0; vs.len()]; us.len()]).unwrap();
    // v = 0.8 + 0.01 u + 0.01 u², sampled at 129 points from u = 1 to 0.
    let n = 128;
    let mut points = vec![(0.0, 0.0, true), (1.0, 0.0, true)];
    points.extend((0..=n).map(|k| {
        let u = 1.0 - f64::from(k) / f64::from(n);
        (
            u,
            0.01f64.mul_add(u * u, 0.01f64.mul_add(u, 0.8)),
            k == 0 || k == n,
        )
    }));
    let uv = FaceUv {
        boundary: marked(&points),
        ..FaceUv::default()
    };
    let reference = Point3::new(0.0, 0.0, -1.0);
    let refused = |r: &Reading| matches!(r, Err(e) if is_knot_aligned_work_refusal(e));
    for moments in [MomentRequest::SignedVolume, MomentRequest::Full] {
        let main = with_main_rule(|| read(&s, &uv, 1, moments, reference));
        assert!(refused(&main), "main: {}", bits(&main));
        let fixed = with_fixed_rule(|| read(&s, &uv, 1, moments, reference));
        assert!(refused(&fixed), "fixed: {}", bits(&fixed));
        let proposed = read(&s, &uv, 1, moments, reference);
        assert!(refused(&proposed), "proposed: {}", bits(&proposed));
    }
}

/// A flat unit square in `x = 0` whose carrier rises to a bump of height
/// `height` (in `x`) over `[0.4, 0.6]²`, and a marked circular hole of
/// radius 0.2 around the bump: the face itself is flat.
fn bump_under_a_hole(height: f64) -> (NurbsSurface, FaceUv) {
    let at = [0.0, 0.4, 0.5, 0.6, 1.0];
    let s = NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 0.4, 0.5, 0.6, 1.0, 1.0],
        vec![0.0, 0.0, 0.4, 0.5, 0.6, 1.0, 1.0],
        at.iter()
            .enumerate()
            .map(|(i, &y)| {
                at.iter()
                    .enumerate()
                    .map(|(j, &z)| {
                        let x = if (i, j) == (2, 2) { height } else { 0.0 };
                        Point3::new(x, y, z)
                    })
                    .collect()
            })
            .collect(),
        vec![vec![1.0; 5]; 5],
    )
    .unwrap();
    let mut uv = unit_square();
    uv.pockets = vec![marked(
        &(0..64)
            .map(|k| {
                let t = std::f64::consts::TAU * f64::from(k) / 64.0;
                (
                    0.2f64.mul_add(t.cos(), 0.5),
                    0.2f64.mul_add(t.sin(), 0.5),
                    k == 0,
                )
            })
            .collect::<Vec<_>>(),
    )];
    smooth_trim::mark_turns(&mut uv);
    (s, uv)
}

/// Re-check finding 1 of RFC 0011 stage 2: the rule refined about the middle
/// of the parameter box, which here lies on a bump the hole cuts away, so
/// moving the reading back to the origin cancelled the bump's height away:
/// a flat face read `volume_second_x = -832` at height 1e6 and volume 0.25
/// at 1e15. Refined about a vertex of its trim, every sum of `x` vanishes.
#[test]
fn excluded_carrier_does_not_reach_the_reading() {
    for height in [1e6, 1e15] {
        let (s, uv) = bump_under_a_hole(height);
        let c = read(&s, &uv, 5, MomentRequest::Full, Point3::new(0.0, 0.0, 0.0))
            .unwrap()
            .unwrap();
        let hole = std::f64::consts::PI * 0.04;
        assert!(
            (c.area - (1.0 - hole)).abs() < 1e-3,
            "{height:e}: area {}",
            c.area
        );
        for (name, value) in [
            ("volume", c.volume),
            ("volume_moment_x", c.volume_moment_x),
            ("volume_second_x", c.volume_second_x),
            ("volume_product_xy", c.volume_product_xy),
            ("volume_product_xz", c.volume_product_xz),
            ("centroid_x", c.centroid_x),
        ] {
            assert!(value.abs() < 1e-12, "{height:e}: {name} {value:e}");
        }
    }
}

/// A `4 × 4` plane in `x = 0` on a steep rational carrier with a marked
/// hole: its vector area is `(±area, 0, 0)` exactly.
fn steep_square_in_x() -> (NurbsSurface, FaceUv) {
    let s = NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 0.5, 1.0, 1.0],
        (0..2)
            .map(|i| {
                [0.0, 2.0, 4.0]
                    .iter()
                    .map(|&z| Point3::new(0.0, 4.0 * f64::from(i), z))
                    .collect()
            })
            .collect(),
        vec![vec![1.0; 3], vec![100.0; 3]],
    )
    .unwrap();
    let mut uv = unit_square();
    uv.pockets = vec![marked(
        &(0..64)
            .map(|k| {
                let t = std::f64::consts::TAU * f64::from(k) / 64.0;
                (
                    0.1f64.mul_add(t.cos(), 0.5),
                    0.1f64.mul_add(t.sin(), 0.4),
                    k == 0,
                )
            })
            .collect::<Vec<_>>(),
    )];
    smooth_trim::mark_turns(&mut uv);
    (s, uv)
}

/// Re-check findings 2 and 4, and round 2's findings 1 and 4: references
/// at which the caller's sums overflow, or fit only barely, refine as the
/// near one does (one face read, no fallback, the same area bits), and their
/// moments overflow exactly where the fixed rule's do. About `x = -3e307`
/// the volume `3e307 · Nₓ / 3` fits although the fixed rule's product
/// overflows before its division: the volume read about a vertex of the trim
/// and moved in units of a power of two reads it (round 4). About
/// `x = -3e102` the third moment overflows, as the fixed rule's does.
#[test]
fn caller_sums_overflow_where_the_fixed_rule_does() {
    let (s, uv) = steep_square_in_x();
    let (near, work) =
        counted(|| read(&s, &uv, 5, MomentRequest::Full, Point3::new(-1.0, 0.0, 0.0)));
    let near = near.unwrap().unwrap();
    assert!(near.area > 15.0 && near.area < 16.0, "area {}", near.area);
    if let Some(work) = work {
        assert_eq!((work.faces, work.fallbacks), (1, 0));
    }
    let finite = |c: &FaceContribution| {
        [
            c.volume_moment_x,
            c.volume_second_x,
            c.volume_product_xy,
            c.centroid_x,
        ]
        .map(f64::is_finite)
    };
    let mut overflowed = 0;
    for x in [-3e307, -1e307, -3e102, -1e102, -1e50] {
        let reference = Point3::new(x, 0.0, 0.0);
        for (name, moments) in [
            ("signed volume", MomentRequest::SignedVolume),
            ("full", MomentRequest::Full),
        ] {
            let (far, work) = counted(|| read(&s, &uv, 5, moments, reference));
            let far = far.unwrap().unwrap();
            if let Some(work) = work {
                assert_eq!((work.faces, work.fallbacks), (1, 0), "{name} about {x:e}");
            }
            assert_eq!(
                far.area.to_bits(),
                near.area.to_bits(),
                "{name} about {x:e}"
            );
            let fixed = with_fixed_rule(|| read(&s, &uv, 5, moments, reference))
                .unwrap()
                .unwrap();
            assert_eq!(finite(&far), finite(&fixed), "{name} about {x:e}");
            if finite(&far).contains(&false) {
                overflowed += 1;
            }
            let exact = -x / 3.0 * near.area;
            assert!(
                ((far.volume.abs() - exact) / exact).abs() < 1e-13,
                "{name} about {x:e}: volume {:e}",
                far.volume
            );
        }
    }
    // Neither outcome is vacuous.
    assert!(overflowed > 0 && overflowed < 10, "{overflowed}");
}

/// A flat unit sheet, `(u, v) ↦ corner + u·a + v·b`, as a bilinear NURBS
/// with an interior `u` knot (the knot-aligned rule reads no other).
fn sheet(corner: Point3, a: Vec3, b: Vec3) -> NurbsSurface {
    NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 0.5, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        [0.0, 0.5, 1.0]
            .iter()
            .map(|&u| vec![corner + a * u, corner + a * u + b])
            .collect(),
        vec![vec![1.0; 2]; 3],
    )
    .unwrap()
}

/// Which of a reading's sums are finite.
fn finite_sums(c: &FaceContribution) -> [bool; 14] {
    [
        c.area,
        c.volume,
        c.volume_moment_x,
        c.volume_moment_y,
        c.volume_moment_z,
        c.volume_second_x,
        c.volume_second_y,
        c.volume_second_z,
        c.volume_product_xy,
        c.volume_product_xz,
        c.volume_product_yz,
        c.centroid_x,
        c.centroid_y,
        c.centroid_z,
    ]
    .map(f64::is_finite)
}

/// Round 2 of the RFC 0011 re-check, findings 1 and 4: references at which
/// some sums cannot be formed sample by sample. About `(1e160, 0, 1e-170)` a
/// unit square in `z = 0` has the volume `−1e-170 / 3`, though `pₓ³ nₓ`
/// is `∞ · 0`; about `(4e154, 0.55, 0)` a unit square in `x = 0` has a
/// mixed moment of `−4e307`, though `pₓ²` overflows. The reading used to
/// be moved from a point of the face, which returned a volume of zero for
/// the first and `NaN` for the second. Each sum is now the fixed rule's own
/// sample expression about the caller's reference: finite exactly where the
/// fixed rule's is, and equal to it there.
#[test]
fn extreme_references_read_as_the_fixed_rule_does() {
    let flat_z = sheet(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let flat_x = sheet(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let cases = [
        (&flat_z, Point3::new(1e160, 0.0, 1e-170), -1e-170_f64 / 3.0),
        (&flat_x, Point3::new(4e154, 0.55, 0.0), -4e154 / 3.0),
        (&flat_x, Point3::new(-1e103, 0.3, 1e103), 1e103 / 3.0),
    ];
    let uv = unit_square();
    for (k, &(s, reference, volume)) in cases.iter().enumerate() {
        for (name, moments) in [
            ("signed volume", MomentRequest::SignedVolume),
            ("full", MomentRequest::Full),
        ] {
            let (c, work) = counted(|| read(s, &uv, 5, moments, reference));
            let c = c.unwrap().unwrap();
            if let Some(work) = work {
                assert_eq!((work.faces, work.fallbacks), (1, 0), "{k} {name}");
            }
            let fixed = with_fixed_rule(|| read(s, &uv, 5, moments, reference))
                .unwrap()
                .unwrap();
            assert_eq!(finite_sums(&c), finite_sums(&fixed), "{k} {name}");
            // A face's sign is the integrator's (`-1.0` in `read`).
            assert!(
                ((c.volume.abs() - volume.abs()) / volume).abs() < 1e-13,
                "{k} {name}: volume {:e}",
                c.volume
            );
            assert!((c.area - 1.0).abs() < 1e-14, "{k} {name}: area {}", c.area);
        }
    }
}

/// Round 2 of the re-check, finding 5: the refinement's point of the face
/// read from a trim vertex a period below the parameter box. A flat sheet
/// in `x = 0` is read over `u ∈ [3, 3 + 2π]` on a periodic axis with no
/// outer wire, its pocket round `(3, 0.5)` written from `u = 2.8`, and a
/// bump `1e110` high at `(3, 0.5)` inside the pocket. Clamped into the box
/// the vertex lay on the bump, the refinement's sums overflowed and the face
/// fell back to the fixed rule; wrapped a period up it lies on the face.
#[test]
fn a_vertex_a_period_away_is_read_on_the_face() {
    let tau = std::f64::consts::TAU;
    let us = [3.0, 3.1, 3.0 + tau - 0.1, 3.0 + tau];
    let vs = [0.0, 0.4, 0.5, 0.6, 1.0];
    let mut knots_u = vec![3.0];
    knots_u.extend(us);
    knots_u.push(3.0 + tau);
    let mut knots_v = vec![0.0];
    knots_v.extend(vs);
    knots_v.push(1.0);
    let s = NurbsSurface::new(
        1,
        1,
        knots_u,
        knots_v,
        us.iter()
            .enumerate()
            .map(|(i, &u)| {
                vs.iter()
                    .enumerate()
                    .map(|(j, &v)| {
                        let x = if (i, j) == (0, 2) { 1e110 } else { 0.0 };
                        Point3::new(x, u, v)
                    })
                    .collect()
            })
            .collect(),
        vec![vec![1.0; vs.len()]; us.len()],
    )
    .unwrap();
    let mut pocket = UvLoop::new(
        (0..64)
            .map(|k| {
                let t = std::f64::consts::PI + tau * f64::from(k) / 64.0;
                Point2::new(0.2f64.mul_add(t.cos(), 3.0), 0.2f64.mul_add(t.sin(), 0.5))
            })
            .collect(),
        true,
        false,
    );
    pocket.corners = (0..64).map(|k| k == 0).collect();
    assert!((pocket.points[0].x() - 2.8).abs() < 1e-12);
    let pockets = [pocket];
    let trim = UvTrim::new(None, &pockets, &[], true);
    let scale = PatchScale {
        u: knot_axis_patch_scale(s.knots_u(), s.domain_u()),
        v: knot_axis_patch_scale(s.knots_v(), s.domain_v()),
    };
    let (c, work) = counted(|| {
        with_error_control_forced(|| {
            integrate_knot_aligned::<_, false>(
                &s,
                s.domain_u(),
                s.domain_v(),
                rule(&s, 5, MomentRequest::Full, Point3::new(0.0, 0.0, 0.0)),
                -1.0,
                &trim,
                scale,
                (s.knots_u(), s.knots_v()),
            )
        })
    });
    let c = c.unwrap().unwrap();
    if let Some(work) = work {
        assert_eq!((work.faces, work.fallbacks), (1, 0));
    }
    let expected = tau - std::f64::consts::PI * 0.04;
    assert!((c.area - expected).abs() < 1e-3, "area {}", c.area);
    for (name, value) in [
        ("volume", c.volume),
        ("volume_moment_x", c.volume_moment_x),
        ("volume_second_x", c.volume_second_x),
        ("volume_product_xy", c.volume_product_xy),
        ("volume_product_xz", c.volume_product_xz),
        ("centroid_x", c.centroid_x),
    ] {
        assert!(value.abs() < 1e-12, "{name} {value:e}");
    }
}

/// A circular hole of radius `0.125` about `(0.5, 0.5)`, marked as the
/// sampler marks it.
fn centred_hole() -> FaceUv {
    let mut uv = unit_square();
    uv.pockets = vec![marked(
        &(0..64)
            .map(|k| {
                let t = std::f64::consts::TAU * f64::from(k) / 64.0;
                (
                    0.125f64.mul_add(t.cos(), 0.5),
                    0.125f64.mul_add(t.sin(), 0.5),
                    k == 0,
                )
            })
            .collect::<Vec<_>>(),
    )];
    smooth_trim::mark_turns(&mut uv);
    uv
}

/// Round 3 of the re-check, findings 2 and 4, and round 4: the
/// error-controlled rule's abscissae are not the fixed rule's, so its own
/// sums of the caller's reading can overflow or underflow where the fixed
/// rule's do not. On `(2u / (1 + u), v, 0)` about `(0, 0, 9.05e307)` a
/// Kronrod abscissa near `u = 0`, where the Jacobian nears 2, overflowed
/// `p · n`; on a uniform sheet about `(0, 0, 1.3e-320)` the subnormal offsets
/// lost the whole volume. The volume is then the one read about a vertex of
/// the trim, moved to the reference by the rule's own vector area (`−z · A / 3`
/// for these sheets in `z = 0`), and a full request's moments are the fixed
/// rule's, bit for bit; the area and every decision stay the error-controlled
/// rule's.
#[test]
fn caller_sums_out_of_range_move_the_volume_and_read_moments_by_the_fixed_rule() {
    let rational = NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 0.5, 1.0, 1.0],
        [0.0, 1.0]
            .iter()
            .map(|&x| {
                [0.0, 0.5, 1.0]
                    .iter()
                    .map(|&y| Point3::new(x, y, 0.0))
                    .collect()
            })
            .collect(),
        vec![vec![1.0; 3], vec![2.0; 3]],
    )
    .unwrap();
    let uniform = sheet(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let uv = centred_hole();
    for (k, (s, reference)) in [
        (&rational, Point3::new(0.0, 0.0, 9.05e307)),
        (&uniform, Point3::new(0.0, 0.0, 1.3e-320)),
    ]
    .into_iter()
    .enumerate()
    {
        let near = read(s, &uv, 5, MomentRequest::Full, Point3::new(0.0, 0.0, -1.0))
            .unwrap()
            .unwrap();
        for (name, moments) in [
            ("signed volume", MomentRequest::SignedVolume),
            ("full", MomentRequest::Full),
        ] {
            let (c, work) = counted(|| read(s, &uv, 5, moments, reference));
            let c = c.unwrap().unwrap();
            if let Some(work) = work {
                assert_eq!((work.faces, work.fallbacks), (1, 0), "{k} {name}");
            }
            assert_eq!(c.area.to_bits(), near.area.to_bits(), "{k} {name}");
            let fixed = with_fixed_rule(|| read(s, &uv, 5, moments, reference))
                .unwrap()
                .unwrap();
            assert!(
                c.volume.is_finite() && c.volume != 0.0,
                "{k} {name}: {:e}, fixed {:e}",
                c.volume,
                fixed.volume
            );
            // About `z = 9.05e307` the fixed rule reads to its own accuracy
            // (7.5e-10 here). About `z = 1.3e-320` its products underflow
            // and it reads 4.74e-322, as on `main`; the moved volume carries
            // the three digits a subnormal reference has.
            let exact = reference.z() * c.area / 3.0;
            let err = |v: f64| ((v.abs() - exact) / exact).abs();
            let (tol, fixed_tol) = if k == 0 {
                (1e-12, 1e-8)
            } else {
                (1e-2, f64::INFINITY)
            };
            assert!(
                err(c.volume) < tol,
                "{k} {name}: {:e} against {exact:e}",
                c.volume
            );
            assert!(
                err(fixed.volume) < fixed_tol,
                "{k} {name}: fixed {:e} against {exact:e}",
                fixed.volume
            );
            assert_eq!(finite_sums(&c)[1..], finite_sums(&fixed)[1..], "{k} {name}");
        }
    }
}
