//! Closed-form oracles for the curved-carrier termination: exact iso-curves,
//! the traces' crossing on the sharp line (transversal and grazing), the
//! re-cut spans, and each measured refusal.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::*;

const QUAD: [f64; 6] = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];

fn bulge(y: f64) -> f64 {
    10.0 + 0.05 * (y + 4.0) * (y + 4.0)
}

/// `x = 10 + 0.05 (y + 4)²` over `y ∈ [-1, 9]`, `z ∈ [-1, 7]`, as a
/// biquadratic patch with `u` along `y` and `v` along `z`; `skew` adds
/// `skew · (v - ½)` to `y` without changing the surface. The net
/// interpolates the map on the 3 × 3 grid `{0, ½, 1}²`, which is exact since
/// the map is biquadratic.
fn parabolic(skew: f64) -> NurbsSurface {
    biquadratic(|u: f64, v: f64| {
        let y = -1.0 + 10.0 * u + skew * (v - 0.5);
        Vec3::new(bulge(y), y, -1.0 + 8.0 * v)
    })
}

/// The biquadratic Bézier patch of a map whose coordinates are polynomials
/// of degree at most two in each parameter, interpolated exactly on the
/// 3 × 3 grid `{0, ½, 1}²`.
fn biquadratic(map: impl Fn(f64, f64) -> Vec3) -> NurbsSurface {
    let inverse = [[1.0, 0.0, 0.0], [-0.5, 2.0, -0.5], [0.0, 0.0, 1.0]];
    let mut net = vec![vec![Point3::new(0.0, 0.0, 0.0); 3]; 3];
    for (a, row) in net.iter_mut().enumerate() {
        for (b, slot) in row.iter_mut().enumerate() {
            let mut sum = Vec3::new(0.0, 0.0, 0.0);
            for (k, inverse_k) in inverse[a].iter().enumerate() {
                for (l, inverse_l) in inverse[b].iter().enumerate() {
                    #[allow(clippy::cast_precision_loss)]
                    let sample = map(k as f64 / 2.0, l as f64 / 2.0);
                    sum += sample * (inverse_k * inverse_l);
                }
            }
            *slot = Point3::new(sum.x(), sum.y(), sum.z());
        }
    }
    NurbsSurface::new(
        2,
        2,
        QUAD.to_vec(),
        QUAD.to_vec(),
        net,
        vec![vec![1.0; 3]; 3],
    )
    .unwrap()
}

/// A rational quarter cylinder of radius 2.5 about the line `x = 7.5,
/// z = 3.5` along `y ∈ [-1, 9]`: `u` from the top (tangent to `z = 6`) to
/// the front (tangent to `x = 10`), `v` along `y`.
fn rounded() -> NurbsSurface {
    let section = [
        (7.5, 6.0, 1.0),
        (10.0, 6.0, std::f64::consts::FRAC_1_SQRT_2),
        (10.0, 3.5, 1.0),
    ];
    NurbsSurface::new(
        2,
        1,
        QUAD.to_vec(),
        vec![0.0, 0.0, 1.0, 1.0],
        section
            .iter()
            .map(|(x, z, _)| vec![Point3::new(*x, -1.0, *z), Point3::new(*x, 9.0, *z)])
            .collect(),
        section.iter().map(|(_, _, w)| vec![*w, *w]).collect(),
    )
    .unwrap()
}

/// The top support `z = 6` and the side support `y = 0` (outward `-y`).
fn top() -> (Vec3, f64) {
    (Vec3::new(0.0, 0.0, 1.0), 6.0)
}

fn side() -> (Vec3, f64) {
    (Vec3::new(0.0, -1.0, 0.0), 0.0)
}

fn line_direction() -> Vec3 {
    top().0.cross(side().0)
}

/// The quadratic Bézier of the profile `x = bulge(y)` at height `z`, from
/// `y0` to `y1` (exactly the parabola).
fn profile(y0: f64, y1: f64, z: f64) -> NurbsCurve {
    NurbsCurve::new(
        2,
        QUAD.to_vec(),
        vec![
            Point3::new(bulge(y0), y0, z),
            Point3::new(10.0 + 0.05 * (y0 + 4.0) * (y1 + 4.0), 0.5 * (y0 + y1), z),
            Point3::new(bulge(y1), y1, z),
        ],
        vec![1.0; 3],
    )
    .unwrap()
}

/// The iso span `direction = at` of `surface` from parameter `far` to `near`.
fn iso_span(
    surface: &NurbsSurface,
    direction: IsoDirection,
    at: f64,
    far: f64,
    near: f64,
) -> NurbsCurve {
    let curve = iso_curve(surface, direction, at).unwrap();
    let span = sub_curve(&curve, far.min(near), far.max(near)).unwrap();
    if far > near {
        reversed(&span).unwrap()
    } else {
        span
    }
}

/// The bulged end's traces for an R1 band along the top edge `y = 0`.
fn parabolic_traces() -> [SupportTrace; 2] {
    let top_at = |y: f64| Point3::new(bulge(y), y, 6.0);
    let side_at = |z: f64| Point3::new(bulge(0.0), 0.0, z);
    [
        SupportTrace {
            plane: top(),
            near: top_at(1.0),
            far: top_at(8.0),
            existing: ExistingTrace::Curve(profile(8.0, 1.0, 6.0)),
        },
        SupportTrace {
            plane: side(),
            near: side_at(5.0),
            far: side_at(0.0),
            existing: ExistingTrace::Line,
        },
    ]
}

fn run(
    surface: &NurbsSurface,
    traces: &[SupportTrace; 2],
) -> Result<Termination, TerminationRefusal> {
    terminate(surface, [&traces[0], &traces[1]], line_direction())
}

#[test]
fn iso_curves_are_the_surface_parameter_lines_exactly() {
    for surface in [parabolic(0.0), parabolic(1.5), rounded()] {
        for at in [0.0, 0.137, 0.5, 0.91, 1.0] {
            let along_v = iso_curve(&surface, IsoDirection::U, at).unwrap();
            let along_u = iso_curve(&surface, IsoDirection::V, at).unwrap();
            for i in 0..=20 {
                let t = f64::from(i) / 20.0;
                let miss_v = (along_v.evaluate(t) - surface.evaluate(at, t)).length();
                let miss_u = (along_u.evaluate(t) - surface.evaluate(t, at)).length();
                assert!(
                    miss_v <= 1e-13 && miss_u <= 1e-13,
                    "{miss_v:.3e} {miss_u:.3e}"
                );
            }
        }
    }
}

#[test]
fn transversal_piercing_meets_the_sharp_line_at_the_traces_crossing() {
    let surface = parabolic(0.0);
    let traces = parabolic_traces();
    let termination = run(&surface, &traces).unwrap();
    let corner = Point3::new(bulge(0.0), 0.0, 6.0);
    assert!((termination.corner - corner).length() <= 1e-12);
    // The piercing is transversal: the end face's normal has a large
    // component along the sharp line (u = 0.1 is y = 0, v = 7/8 is z = 6).
    assert!((surface.evaluate(0.1, 0.875) - corner).length() <= 1e-12);
    let sine = surface
        .normal(0.1, 0.875)
        .unwrap()
        .dot(line_direction())
        .abs();
    assert!(sine > 0.9, "transversal piercing, sine {sine}");
    // Top: the curved profile in z = 6 from y = 8 to the corner. Side: the
    // straight ruling, kept a line.
    let TraceGeometry::Curve(top_trace) = &termination.traces[0] else {
        panic!("the top trace is curved");
    };
    let (t0, t1) = top_trace.domain();
    assert!((top_trace.evaluate(t0) - traces[0].far).length() <= 1e-12);
    assert!((top_trace.evaluate(t1) - corner).length() <= 1e-12);
    for point in top_trace.control_points() {
        assert!(
            (point.z() - 6.0).abs() <= 1e-12,
            "control net in the top plane"
        );
    }
    for i in 0..=16 {
        let point = top_trace.evaluate(t0 + (t1 - t0) * f64::from(i) / 16.0);
        assert!((point.x() - bulge(point.y())).abs() <= 1e-12);
        assert!(point.y() >= -1e-12 && point.y() <= 8.0 + 1e-12);
    }
    assert!(matches!(termination.traces[1], TraceGeometry::Line));
    sharp_edge_clear(&surface, corner, Point3::new(0.0, 0.0, 6.0)).unwrap();
}

/// The round's section at `y = 0` as a circular arc from the front
/// (`(10, 0, 3.5)`) up to the angle `near_angle` from the top.
fn side_arc(near_angle: f64) -> ExistingTrace {
    let circle = Circle3D::new_with_ref(
        Point3::new(7.5, 0.0, 3.5),
        Vec3::new(0.0, -1.0, 0.0),
        2.5,
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let angle = std::f64::consts::FRAC_PI_2 - near_angle;
    ExistingTrace::Arc {
        midpoint: circle.evaluate(0.5 * angle),
        circle,
        angle,
    }
}

#[test]
fn grazing_piercing_resolves_from_the_traces() {
    // The round is tangent to the top support, so the sharp line touches it
    // at the corner (`n · d = 0`): the line has no transversal root there,
    // but the traces still cross exactly on it.
    let surface = rounded();
    let arc = |angle: f64| Point3::new(7.5 + 2.5 * angle.sin(), 0.0, 3.5 + 2.5 * angle.cos());
    // The R1 band's side spring at z = 5: angle asin(√(2.5² − 1.5²)/2.5).
    let near_angle = (2.0_f64 / 2.5).asin();
    let traces = [
        SupportTrace {
            plane: top(),
            near: Point3::new(7.5, 1.0, 6.0),
            far: Point3::new(7.5, 8.0, 6.0),
            existing: ExistingTrace::Line,
        },
        SupportTrace {
            plane: side(),
            near: arc(near_angle),
            far: arc(std::f64::consts::FRAC_PI_2),
            existing: side_arc(near_angle),
        },
    ];
    assert!((traces[1].near.z() - 5.0).abs() <= 1e-12);
    let termination = run(&surface, &traces).unwrap();
    let corner = Point3::new(7.5, 0.0, 6.0);
    assert!((termination.corner - corner).length() <= 1e-12);
    let sine = surface
        .normal(0.0, 0.1)
        .unwrap()
        .dot(line_direction())
        .abs();
    assert!(
        sine <= 1e-12,
        "the sharp line only touches the round, sine {sine}"
    );
    assert!(matches!(termination.traces[0], TraceGeometry::Line));
    let TraceGeometry::Curve(side_trace) = &termination.traces[1] else {
        panic!("the side trace is the round's section");
    };
    for point in side_trace.control_points() {
        assert!(point.y().abs() <= 1e-12, "control net in the side plane");
    }
    let (t0, t1) = side_trace.domain();
    assert!((side_trace.evaluate(t0) - traces[1].far).length() <= 1e-12);
    assert!((side_trace.evaluate(t1) - corner).length() <= 1e-12);
    for i in 0..=16 {
        let point = side_trace.evaluate(t0 + (t1 - t0) * f64::from(i) / 16.0);
        let radius = ((point.x() - 7.5).powi(2) + (point.z() - 3.5).powi(2)).sqrt();
        assert!(
            (radius - 2.5).abs() <= 1e-12,
            "exact section, radius {radius}"
        );
    }
    // A grazing contact at the corner is not a crossing of the sharp edge.
    sharp_edge_clear(&surface, corner, Point3::new(0.0, 0.0, 6.0)).unwrap();
}

#[test]
fn a_diagonal_trace_refuses_with_its_measured_miss() {
    // Same surface, sheared parameter lines: the side trace y = 0 is a
    // diagonal of the parameter square.
    let surface = parabolic(1.5);
    let refusal = run(&surface, &parabolic_traces()).unwrap_err();
    assert!(
        refusal
            .0
            .contains("trace on support 1 is not an iso-parametric curve")
            && refusal.0.contains(" mm)"),
        "{refusal}"
    );
}

#[test]
fn traces_along_one_direction_refuse() {
    // Two rulings (both `v`-curves at fixed `u`) never cross.
    let surface = parabolic(0.0);
    let ruling = |y: f64, z: f64| Point3::new(bulge(y), y, z);
    let traces = [
        SupportTrace {
            plane: (Vec3::new(0.0, -1.0, 0.0), -2.0),
            near: ruling(2.0, 5.0),
            far: ruling(2.0, 1.0),
            existing: ExistingTrace::Line,
        },
        SupportTrace {
            plane: side(),
            near: ruling(0.0, 5.0),
            far: ruling(0.0, 0.0),
            existing: ExistingTrace::Line,
        },
    ];
    let refusal = run(&surface, &traces).unwrap_err();
    assert!(
        refusal
            .0
            .contains("are u-iso-curves of the carrier, so they never cross"),
        "{refusal}"
    );
}

#[test]
fn traces_crossing_off_a_support_refuse() {
    // The top support claimed one unit above the plane its trace lies in.
    let surface = parabolic(0.0);
    let mut traces = parabolic_traces();
    traces[0].plane = (Vec3::new(0.0, 0.0, 1.0), 7.0);
    let refusal = run(&surface, &traces).unwrap_err();
    assert!(
        refusal.0.contains("cross 1.000e0 mm off support 0"),
        "{refusal}"
    );
}

#[test]
fn a_trace_folding_back_past_the_band_refuses() {
    // The kept vertex lies between the band vertex and the corner.
    let surface = parabolic(0.0);
    let mut traces = parabolic_traces();
    let top_at = |y: f64| Point3::new(bulge(y), y, 6.0);
    traces[0].near = top_at(3.0);
    traces[0].far = top_at(1.0);
    traces[0].existing = ExistingTrace::Curve(profile(1.0, 3.0, 6.0));
    let refusal = run(&surface, &traces).unwrap_err();
    assert!(
        refusal.0.contains("does not run on past the band vertex"),
        "{refusal}"
    );
}

#[test]
fn a_degenerate_chart_at_the_corner_refuses() {
    // A biquadratic patch whose `u` and `v` directions coincide at the
    // corner (0, 0): its v = 0 line leaves along +x and curls into the plane
    // z = 0, its u = 0 line leaves along +x and curls into y = 0. The traces
    // are those lines; they cross at the corner, but no regular chart names
    // it there.
    let p = Point3::new;
    let net = vec![
        vec![p(0.0, 0.0, 0.0), p(0.5, 0.0, 0.0), p(1.0, 0.0, 1.0)],
        vec![p(1.0, 0.0, 0.0), p(1.0, 0.5, 0.5), p(1.5, 0.5, 1.5)],
        vec![p(2.0, 1.0, 0.0), p(2.0, 1.5, 0.5), p(2.5, 1.5, 1.5)],
    ];
    let surface = NurbsSurface::new(
        2,
        2,
        QUAD.to_vec(),
        QUAD.to_vec(),
        net,
        vec![vec![1.0; 3]; 3],
    )
    .unwrap();
    let traces = [
        SupportTrace {
            plane: (Vec3::new(0.0, 0.0, 1.0), 0.0),
            near: surface.evaluate(0.5, 0.0),
            far: surface.evaluate(1.0, 0.0),
            existing: ExistingTrace::Curve(iso_span(&surface, IsoDirection::V, 0.0, 1.0, 0.5)),
        },
        SupportTrace {
            plane: (Vec3::new(0.0, -1.0, 0.0), 0.0),
            near: surface.evaluate(0.0, 0.5),
            far: surface.evaluate(0.0, 1.0),
            existing: ExistingTrace::Curve(iso_span(&surface, IsoDirection::U, 0.0, 1.0, 0.5)),
        },
    ];
    let refusal = terminate(
        &surface,
        [&traces[0], &traces[1]],
        Vec3::new(0.0, 0.0, 1.0).cross(Vec3::new(0.0, -1.0, 0.0)),
    )
    .unwrap_err();
    assert!(
        refusal
            .0
            .contains("parameterization degenerates at the corner"),
        "{refusal}"
    );
}

#[test]
fn a_carrier_crossing_the_sharp_edge_is_refused() {
    // A U-shaped profile in the xy-plane extruded along z: y(t) = -1 + 8t − 8t²
    // and x = 20t, so the line y = 0 crosses it at t = ½ ± √2/4.
    let profile = [(0.0, -1.0), (10.0, 3.0), (20.0, -1.0)];
    let surface = NurbsSurface::new(
        2,
        1,
        QUAD.to_vec(),
        vec![0.0, 0.0, 1.0, 1.0],
        profile
            .iter()
            .map(|(x, y)| vec![Point3::new(*x, *y, 0.0), Point3::new(*x, *y, 10.0)])
            .collect(),
        vec![vec![1.0; 2]; 3],
    )
    .unwrap();
    let root = std::f64::consts::SQRT_2 / 4.0;
    let (near, far) = (20.0 * (0.5 - root), 20.0 * (0.5 + root));
    let corner = Point3::new(far, 0.0, 6.0);
    let refusal = sharp_edge_clear(&surface, corner, Point3::new(-5.0, 0.0, 6.0)).unwrap_err();
    let expected = format!("{:.3e} mm from the corner", far - near);
    assert!(
        refusal.0.contains(&expected),
        "{refusal} (expected `{expected}`)"
    );
    // A sharp edge stopping short of the second crossing is clear.
    sharp_edge_clear(&surface, corner, Point3::new(near + 1.0, 0.0, 6.0)).unwrap();
}

// ---------------------------------------------------------------------------
// Review regressions (remus#2300).

/// The reviewer's cap `S(u, v) = (u, v, u (0.05 − u − v))` over
/// `u, v ∈ [−0.1, 0.2]`: on the sharp line `y = z = 0` it vanishes at the
/// corner `u = 0` and again at `u = 0.05`.
fn crossing_cap() -> NurbsSurface {
    biquadratic(|a, b| {
        let (u, v) = (-0.1 + 0.3 * a, -0.1 + 0.3 * b);
        Vec3::new(u, v, u * (0.05 - u - v))
    })
}

#[test]
fn a_crossing_close_to_the_corner_on_a_long_edge_is_refused() {
    // 0.05 mm from the corner of a 100 mm edge: inside the old 0.1 %
    // end window, so it used to be discarded.
    let surface = crossing_cap();
    let corner = Point3::new(0.0, 0.0, 0.0);
    let refusal = sharp_edge_clear(&surface, corner, Point3::new(100.0, 0.0, 0.0)).unwrap_err();
    assert!(
        refusal.0.contains("5.000e-2 mm from the corner"),
        "{refusal}"
    );
    // Stopping short of the second crossing is clear.
    sharp_edge_clear(&surface, corner, Point3::new(0.04, 0.0, 0.0)).unwrap();
}

#[test]
fn an_existing_trace_is_certified_by_its_net_not_by_samples() {
    let surface = parabolic(0.0);
    // The same parabola written with extra knots certifies...
    let mut refined = profile(8.0, 1.0, 6.0);
    for at in [0.2, 0.55, 0.8] {
        refined = curve_knot_insert(&refined, at, 1).unwrap();
    }
    let mut traces = parabolic_traces();
    traces[0].existing = ExistingTrace::Curve(refined.clone());
    let corner = run(&surface, &traces).unwrap().corner;
    assert!((corner - Point3::new(bulge(0.0), 0.0, 6.0)).length() <= 1e-12);
    // ...but a trace that leaves it by 0.1 mm in one span, in the support
    // plane and through the same ends, is refused however few points of it
    // a sampler would look at.
    let mut points = refined.control_points().to_vec();
    points[2] = points[2] + Vec3::new(0.1, 0.0, 0.0);
    let bumped = NurbsCurve::new(
        refined.degree(),
        refined.knots().to_vec(),
        points,
        refined.weights().to_vec(),
    )
    .unwrap();
    traces[0].existing = ExistingTrace::Curve(bumped);
    let refusal = run(&surface, &traces).unwrap_err();
    assert!(
        refusal.0.contains("not certified to be the iso-curve")
            && refusal.0.contains("by up to 1.000e-1 mm"),
        "{refusal}"
    );
}

#[test]
fn a_line_or_a_wrong_arc_is_not_taken_for_a_curved_trace() {
    let surface = rounded();
    let near_angle = (2.0_f64 / 2.5).asin();
    let arc = |angle: f64| Point3::new(7.5 + 2.5 * angle.sin(), 0.0, 3.5 + 2.5 * angle.cos());
    let side_trace = |existing| SupportTrace {
        plane: side(),
        near: arc(near_angle),
        far: arc(std::f64::consts::FRAC_PI_2),
        existing,
    };
    let top_trace = SupportTrace {
        plane: top(),
        near: Point3::new(7.5, 1.0, 6.0),
        far: Point3::new(7.5, 8.0, 6.0),
        existing: ExistingTrace::Line,
    };
    // The chord of the section.
    let refusal = run(&surface, &[top_trace, side_trace(ExistingTrace::Line)]).unwrap_err();
    assert!(
        refusal.0.contains("not certified to be the iso-curve"),
        "{refusal}"
    );
    // An arc through the same ends on a larger circle (the reflex side of a
    // shifted centre is excluded: same ends, smaller bulge).
    let (far, near) = (arc(std::f64::consts::FRAC_PI_2), arc(near_angle));
    let chord_mid = Point3::new(0.5 * (far.x() + near.x()), 0.0, 0.5 * (far.z() + near.z()));
    let outward = (chord_mid - Point3::new(7.5, 0.0, 3.5))
        .normalize()
        .unwrap();
    let half_chord = 0.5 * (near - far).length();
    let radius = 4.0;
    let center = chord_mid - outward * (radius * radius - half_chord * half_chord).sqrt();
    let circle =
        Circle3D::new_with_ref(center, Vec3::new(0.0, -1.0, 0.0), radius, far - center).unwrap();
    let angle = 2.0 * (half_chord / radius).asin();
    assert!((circle.evaluate(angle) - near).length() <= 1e-9);
    let wrong = ExistingTrace::Arc {
        midpoint: circle.evaluate(0.5 * angle),
        circle,
        angle,
    };
    let top_trace = SupportTrace {
        plane: top(),
        near: Point3::new(7.5, 1.0, 6.0),
        far: Point3::new(7.5, 8.0, 6.0),
        existing: ExistingTrace::Line,
    };
    let refusal = run(&surface, &[top_trace, side_trace(wrong)]).unwrap_err();
    assert!(
        refusal.0.contains("not certified to be the iso-curve"),
        "{refusal}"
    );
}

#[test]
fn a_span_bowing_tens_of_nanometres_keeps_its_exact_curve() {
    // The bulged end with its side rulings bowed: x gains
    // 2.5e-9 (z + 1)(7 − z), a quadratic whose middle control point sits
    // 80 nm off its chord over z ∈ [−1, 7]. The re-cut side trace bows by
    // tens of nanometres, inside the linear tolerance, and must stay a
    // curve rather than collapse onto its chord.
    let bow = |z: f64| 2.5e-9 * (z + 1.0) * (7.0 - z);
    let surface = biquadratic(|u, v| {
        let (y, z) = (-1.0 + 10.0 * u, -1.0 + 8.0 * v);
        Vec3::new(bulge(y) + bow(z), y, z)
    });
    let top_at = |y: f64| Point3::new(bulge(y) + bow(6.0), y, 6.0);
    let side_at = |z: f64| Point3::new(bulge(0.0) + bow(z), 0.0, z);
    let top_existing = NurbsCurve::new(
        2,
        QUAD.to_vec(),
        profile(8.0, 1.0, 6.0)
            .control_points()
            .iter()
            .map(|point| *point + Vec3::new(bow(6.0), 0.0, 0.0))
            .collect(),
        vec![1.0; 3],
    )
    .unwrap();
    let traces = [
        SupportTrace {
            plane: top(),
            near: top_at(1.0),
            far: top_at(8.0),
            existing: ExistingTrace::Curve(top_existing),
        },
        SupportTrace {
            plane: side(),
            near: side_at(5.0),
            far: side_at(0.0),
            existing: ExistingTrace::Curve(iso_span(
                &surface,
                IsoDirection::U,
                0.1,
                1.0 / 8.0,
                6.0 / 8.0,
            )),
        },
    ];
    let termination = run(&surface, &traces).unwrap();
    let TraceGeometry::Curve(side_trace) = &termination.traces[1] else {
        panic!("a bowed span must keep its curve");
    };
    let (t0, t1) = side_trace.domain();
    let middle = side_trace.evaluate(0.5 * (t0 + t1));
    let chord_offset = middle.x() - bulge(0.0);
    assert!(
        chord_offset > 1e-8 && chord_offset < 1e-7,
        "bow {chord_offset:.3e}"
    );
}

#[test]
fn a_net_with_huge_weights_terminates_like_unit_weights() {
    // All weights 1e308: the same surface (weights act up to a common
    // factor), whose homogeneous sums used to overflow.
    let unit = parabolic(0.0);
    let heavy = NurbsSurface::new(
        2,
        2,
        QUAD.to_vec(),
        QUAD.to_vec(),
        unit.control_points().to_vec(),
        vec![vec![1e308; 3]; 3],
    )
    .unwrap();
    for at in [0.1, 0.5, 0.875] {
        let light = iso_curve(&unit, IsoDirection::U, at).unwrap();
        let curve = iso_curve(&heavy, IsoDirection::U, at).unwrap();
        for i in 0..=8 {
            let t = f64::from(i) / 8.0;
            assert!((curve.evaluate(t) - light.evaluate(t)).length() <= 1e-12);
        }
    }
    let traces = parabolic_traces();
    let corner = run(&heavy, &traces).unwrap().corner;
    assert!((corner - Point3::new(bulge(0.0), 0.0, 6.0)).length() <= 1e-12);
}

#[test]
fn cutting_at_a_full_multiplicity_knot_keeps_the_geometry() {
    // A smooth quadratic written with a knot of multiplicity three at ½
    // (the two pieces share their end point).
    let p = Point3::new;
    let curve = NurbsCurve::new(
        2,
        vec![0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0],
        vec![
            p(0.0, 0.0, 0.0),
            p(1.0, 1.0, 0.0),
            p(2.0, 1.0, 0.0),
            p(2.0, 1.0, 0.0),
            p(3.0, 1.0, 0.0),
            p(4.0, 0.0, 0.0),
        ],
        vec![1.0; 6],
    )
    .unwrap();
    for (lo, hi) in [(0.5, 0.75), (0.25, 0.5), (0.25, 0.75), (0.5, 1.0)] {
        let piece = sub_curve(&curve, lo, hi).unwrap();
        let (start, end) = piece.domain();
        assert!((start - lo).abs() <= 1e-15 && (end - hi).abs() <= 1e-15);
        for i in 0..=8 {
            let t = lo + (hi - lo) * f64::from(i) / 8.0;
            assert!(
                (piece.evaluate(t) - curve.evaluate(t)).length() <= 1e-12,
                "[{lo}, {hi}] at {t}"
            );
        }
    }
}

// ---------------------------------------------------------------------------
// Re-check regressions (remus#2300, second round), with the reviewer's
// numbers.

#[test]
fn a_shallow_second_crossing_within_tolerance_is_still_a_crossing() {
    // S(u, v) = (u, v, 1e-4 · u (0.05 − u)): the x-axis meets it at u = 0 and
    // u = 0.05, and between them the carrier stays within 6.25e-8 mm of the
    // line. Every hit off the corner is a crossing.
    let surface = biquadratic(|a, b| {
        let (u, v) = (-0.1 + 0.3 * a, -0.1 + 0.3 * b);
        Vec3::new(u, v, 1e-4 * u * (0.05 - u))
    });
    let refusal = sharp_edge_clear(
        &surface,
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(100.0, 0.0, 0.0),
    )
    .unwrap_err();
    assert!(
        refusal.0.contains("crosses the restored sharp edge"),
        "{refusal}"
    );
}

fn clamped_quadratic(interior: &[f64], points: Vec<Point3>, weights: Vec<f64>) -> NurbsCurve {
    let mut knots = vec![0.0; 3];
    knots.extend_from_slice(interior);
    knots.extend([1.0; 3]);
    NurbsCurve::new(2, knots, points, weights).unwrap()
}

fn certified_apart(first: &NurbsCurve, second: &NurbsCurve) -> bool {
    same_curve(first, second).map_or(true, |bound| bound > Tolerance::new().linear)
}

#[test]
fn knots_a_hair_apart_are_not_one_basis() {
    // Same control points (point 3 at height 1 mm), interior knots
    // [a, a+h, a+2h, a+3h] against [a, a+h, a+h, a+3h], h = 2⁻³⁶: peaks
    // 0.75 against 1 mm.
    let (a, h) = (0.5, 2.0_f64.powi(-36));
    let points: Vec<Point3> = (0..7)
        .map(|i| Point3::new(f64::from(i), 0.0, if i == 3 { 1.0 } else { 0.0 }))
        .collect();
    let first = clamped_quadratic(
        &[a, a + h, a + 2.0 * h, a + 3.0 * h],
        points.clone(),
        vec![1.0; 7],
    );
    let second = clamped_quadratic(&[a, a + h, a + h, a + 3.0 * h], points, vec![1.0; 7]);
    let peak = |curve: &NurbsCurve| {
        (0..=64)
            .map(|i| curve.evaluate(a + 3.0 * h * f64::from(i) / 64.0).z())
            .fold(0.0_f64, f64::max)
    };
    assert!(peak(&second) - peak(&first) > 0.2, "the curves differ");
    assert!(certified_apart(&first, &second));
    assert!(certified_apart(&second, &first));
    // Knots 2⁻³⁶ apart are under the knot gap: refused outright.
    assert!(same_curve(&first, &first.clone()).is_err());
    // Conditioned knots certify the same curve against itself, and tell the
    // two parameterizations apart by their nets.
    let h = 0.05;
    let points: Vec<Point3> = (0..7)
        .map(|i| Point3::new(f64::from(i), 0.0, if i == 3 { 1.0 } else { 0.0 }))
        .collect();
    let first = clamped_quadratic(
        &[a, a + h, a + 2.0 * h, a + 3.0 * h],
        points.clone(),
        vec![1.0; 7],
    );
    let second = clamped_quadratic(&[a, a + h, a + h, a + 3.0 * h], points, vec![1.0; 7]);
    assert!(same_curve(&first, &first.clone()).unwrap() <= 1e-12);
    assert!(certified_apart(&first, &second));
}

#[test]
fn a_weight_difference_counts_through_its_geometric_effect() {
    // Middle height 1000 mm, middle weight 1 against 1 + 8e-10: the peaks
    // differ by about 2e-7 mm, over the linear tolerance.
    let points = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 1000.0),
        Point3::new(2.0, 0.0, 0.0),
    ];
    let first = clamped_quadratic(&[], points.clone(), vec![1.0, 1.0, 1.0]);
    let second = clamped_quadratic(&[], points, vec![1.0, 1.0 + 8e-10, 1.0]);
    let gap = (first.evaluate(0.5) - second.evaluate(0.5)).length();
    assert!(gap > Tolerance::new().linear, "peaks differ by {gap:.3e}");
    assert!(certified_apart(&first, &second));
    // A common weight factor is not a difference.
    let scaled = clamped_quadratic(&[], first.control_points().to_vec(), vec![3.0, 3.0, 3.0]);
    assert!(same_curve(&first, &scaled).unwrap() <= 1e-9);
}

#[test]
fn a_cut_at_a_triple_knot_beside_close_knots_refuses() {
    // Degree 2: a triple knot at a = ½, then distinct knots a + h and
    // a + 2h with h = 2⁻⁴²; point 4 at height 1 mm with weight 2. Knots
    // 2⁻⁴² apart are under the knot gap, so the cut refuses rather than
    // rely on arithmetic at that scale (round 2 merged them).
    let (a, h) = (0.5, 2.0_f64.powi(-42));
    let points: Vec<Point3> = (0..8)
        .map(|i| Point3::new(f64::from(i), 0.0, if i == 4 { 1.0 } else { 0.0 }))
        .collect();
    let mut weights = vec![1.0; 8];
    weights[4] = 2.0;
    let curve = clamped_quadratic(
        &[a, a, a, a + h, a + 2.0 * h],
        points.clone(),
        weights.clone(),
    );
    let refusal = sub_curve(&curve, a, 1.0).unwrap_err();
    assert!(refusal.0.contains("under the"), "{refusal}");
    // The same shape with its close knots a conditioned gap apart cuts
    // exactly, keeping the spans after the triple knot.
    let h = 0.01;
    let curve = clamped_quadratic(&[a, a, a, a + h, a + 2.0 * h], points, weights);
    let piece = sub_curve(&curve, a, 1.0).unwrap();
    for t in [a + 0.5 * h, a + h, a + 1.5 * h, 0.9] {
        assert!(
            (piece.evaluate(t) - curve.evaluate(t)).length() <= 1e-12,
            "at {t}"
        );
    }
}

#[test]
fn a_bowed_span_far_from_the_origin_stays_a_curve() {
    // A quadratic whose middle control point is 2e-5 mm off its chord (a
    // 1e-5 mm bow), with its ends near x = 1e9 mm.
    let (far, corner) = (Point3::new(1e9, 0.0, 0.0), Point3::new(1e9 + 1.0, 0.0, 0.0));
    let bowed = NurbsCurve::new(
        2,
        QUAD.to_vec(),
        vec![far, Point3::new(1e9 + 0.5, 0.0, 2e-5), corner],
        vec![1.0; 3],
    )
    .unwrap();
    assert!(!stays_line(&bowed, far, corner));
    // A span straight to round-off on the same chord still becomes a line.
    let straight = NurbsCurve::new(
        2,
        QUAD.to_vec(),
        vec![
            Point3::new(0.0, 0.0, 6.0),
            Point3::new(0.0, 0.0, 9.0),
            Point3::new(0.0, 0.0, 12.0),
        ],
        vec![1.0; 3],
    )
    .unwrap();
    assert!(stays_line(
        &straight,
        Point3::new(0.0, 0.0, 6.0),
        Point3::new(0.0, 0.0, 12.0)
    ));
}

#[test]
fn a_tiny_active_weight_beside_a_huge_inactive_one_keeps_its_points() {
    // u is degree one over [0, 2] with three rows: rows 0 and 1 carry weight
    // 5e-16 and x = 0.5, row 2 carries weight 1e308 and does not reach
    // u ≤ 1. The iso-curves there must keep x = 0.5.
    let p = Point3::new;
    let surface = NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 2.0, 2.0],
        vec![0.0, 0.0, 1.0, 1.0],
        vec![
            vec![p(0.5, 0.0, 0.0), p(0.5, 0.0, 1.0)],
            vec![p(0.5, 1.0, 0.0), p(0.5, 1.0, 1.0)],
            vec![p(7.0, 2.0, 0.0), p(7.0, 2.0, 1.0)],
        ],
        vec![vec![5e-16; 2], vec![5e-16; 2], vec![1e308; 2]],
    )
    .unwrap();
    for at in [0.25, 0.5, 1.0] {
        let curve = iso_curve(&surface, IsoDirection::U, at).unwrap();
        for point in curve.control_points() {
            assert!(
                (point.x() - 0.5).abs() <= 1e-15,
                "x = {} at u = {at}",
                point.x()
            );
            assert!(
                (point.y() - at).abs() <= 1e-15,
                "y = {} at u = {at}",
                point.y()
            );
        }
    }
}

// ---------------------------------------------------------------------------
// Re-check 2 regressions (remus#2300, third round): the conditioning gates
// refuse the floating-point extremes, with the reviewer's numbers.

/// The smallest positive `f64` (a subnormal).
const Q: f64 = f64::from_bits(1);

#[test]
fn subnormal_weights_are_refused_by_the_certificate() {
    let points = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 1.0),
        Point3::new(2.0, 0.0, 0.0),
    ];
    // (a) [1, 0.75, 1] against [q, q, q]: peaks 3/7 against 1/2 mm.
    let first = clamped_quadratic(&[], points.clone(), vec![1.0, 0.75, 1.0]);
    let second = clamped_quadratic(&[], points.clone(), vec![Q, Q, Q]);
    assert!((first.evaluate(0.5).z() - 3.0 / 7.0).abs() <= 1e-12);
    let refusal = same_curve(&first, &second).unwrap_err();
    assert!(
        refusal.contains("not a normal positive number"),
        "{refusal}"
    );
    // (b) weights 2q, whose 0.25 mm excursion knot insertion would lose.
    let doubled = clamped_quadratic(&[], points.clone(), vec![2.0 * Q, Q, 2.0 * Q]);
    let refusal = same_curve(&first, &doubled).unwrap_err();
    assert!(
        refusal.contains("not a normal positive number"),
        "{refusal}"
    );
    // The same shapes at normal (if tiny) weights compare correctly: the
    // uniform net's peak is 1/2 mm, so the bound is at least the 1/14 mm
    // between the peaks.
    let tiny = clamped_quadratic(&[], points.clone(), vec![1e-300; 3]);
    assert!((tiny.evaluate(0.5).z() - 0.5).abs() <= 1e-12);
    assert!(same_curve(&first, &tiny).map_or(true, |bound| bound >= 0.5 - 3.0 / 7.0));
    // …and knot insertion keeps the shape of [2, 1, 2] weights scaled to
    // 1e-300 (peak 1/3 mm): a refined twin certifies as the same curve, the
    // uniform net (peak 1/2 mm) does not.
    let doubled = clamped_quadratic(&[], points, vec![2e-300, 1e-300, 2e-300]);
    assert!((doubled.evaluate(0.5).z() - 1.0 / 3.0).abs() <= 1e-12);
    let refined = curve_knot_insert(&doubled, 0.25, 2).unwrap();
    assert!(same_curve(&doubled, &refined).unwrap() <= 1e-12);
    assert!(same_curve(&refined, &doubled).unwrap() <= 1e-12);
    assert!(certified_apart(&doubled, &tiny));
    // A weight ratio past the limit refuses too.
    let lopsided = clamped_quadratic(&[], first.control_points().to_vec(), vec![1.0, 1e-7, 1.0]);
    let refusal = same_curve(&first, &lopsided).unwrap_err();
    assert!(refusal.contains("span a ratio"), "{refusal}");
}

#[test]
fn subnormal_carrier_rows_are_refused_by_iso_extraction() {
    // Active rows [4q, q, 4q] and [4q, 2q, 4q] at basis ½ / ½: the middle
    // weight should be 1.5q and rounds to 2q (peak 1/3 instead of 3/11).
    let p = Point3::new;
    let surface = NurbsSurface::new(
        1,
        2,
        vec![0.0, 0.0, 1.0, 1.0],
        QUAD.to_vec(),
        vec![
            vec![p(0.0, 0.0, 0.0), p(0.0, 1.0, 1.0), p(0.0, 2.0, 0.0)],
            vec![p(1.0, 0.0, 0.0), p(1.0, 1.0, 1.0), p(1.0, 2.0, 0.0)],
        ],
        vec![vec![4.0 * Q, Q, 4.0 * Q], vec![4.0 * Q, 2.0 * Q, 4.0 * Q]],
    )
    .unwrap();
    let refusal = iso_curve(&surface, IsoDirection::U, 0.5).unwrap_err();
    assert!(
        refusal.0.contains("not a normal positive number"),
        "{refusal}"
    );
    let refusal = surface_conditioned(&surface).unwrap_err();
    assert!(
        refusal.0.contains("not a normal positive number"),
        "{refusal}"
    );
    // The same rows scaled to normal weights give the exact middle weight
    // 1.5 (relative) and the peak 3/11 mm.
    let s = 1e-300;
    let surface = NurbsSurface::new(
        1,
        2,
        vec![0.0, 0.0, 1.0, 1.0],
        QUAD.to_vec(),
        surface.control_points().to_vec(),
        vec![vec![4.0 * s, s, 4.0 * s], vec![4.0 * s, 2.0 * s, 4.0 * s]],
    )
    .unwrap();
    surface_conditioned(&surface).unwrap();
    let curve = iso_curve(&surface, IsoDirection::U, 0.5).unwrap();
    let weights = curve.weights();
    assert!(
        (weights[1] / weights[0] - 1.5 / 4.0).abs() <= 1e-15,
        "{weights:?}"
    );
    assert!((curve.evaluate(0.5).z() - 3.0 / 11.0).abs() <= 1e-12);
}

#[test]
fn knots_an_ulp_apart_are_refused_before_reversal() {
    // Degree one, interior knots 0.25 and 0.25 + 2⁻⁵⁴: both would reflect to
    // 0.75 and the vertical segment between them would vanish.
    let p = Point3::new;
    let curve = NurbsCurve::new(
        1,
        vec![0.0, 0.0, 0.25, 0.25 + 2.0_f64.powi(-54), 1.0, 1.0],
        vec![
            p(0.0, 0.0, 0.0),
            p(1.0, 0.0, 0.0),
            p(1.0, 0.0, 1.0),
            p(2.0, 0.0, 1.0),
        ],
        vec![1.0; 4],
    )
    .unwrap();
    let refusal = reversed(&curve).unwrap_err();
    assert!(refusal.0.contains("under the"), "{refusal}");
    assert!(same_curve(&curve, &curve).is_err());
    // Knots a conditioned gap apart keep the segment: reversal mirrors it.
    let curve = NurbsCurve::new(
        1,
        vec![0.0, 0.0, 0.25, 0.3, 1.0, 1.0],
        curve.control_points().to_vec(),
        vec![1.0; 4],
    )
    .unwrap();
    let back = reversed(&curve).unwrap();
    for t in [0.0, 0.25, 0.275, 0.3, 0.6, 1.0] {
        assert!((back.evaluate(-t) - curve.evaluate(t)).length() <= 1e-14);
    }
}

#[test]
fn knots_too_close_for_their_distance_from_zero_are_refused() {
    // On [1e9, 1e9 + 1] a knot gap of 1e-9 is far under an ulp of 1e9
    // (≈ 1.2e-7): reflection could merge neighbouring knots, so the domain
    // refuses even with knots an ulp apart. On [1e3, 1e3 + 1] the gap is
    // many ulps and reversal is exact.
    let p = Point3::new;
    let points = vec![p(0.0, 0.0, 0.0), p(1.0, 0.0, 1.0), p(2.0, 0.0, 0.0)];
    let far = NurbsCurve::new(
        1,
        vec![1e9, 1e9, 1e9 + 0.5, 1e9 + 1.0, 1e9 + 1.0],
        points.clone(),
        vec![1.0; 3],
    )
    .unwrap();
    let refusal = reversed(&far).unwrap_err();
    assert!(refusal.0.contains("ulps"), "{refusal}");
    let near = NurbsCurve::new(
        1,
        vec![1e3, 1e3, 1e3 + 0.5, 1e3 + 1.0, 1e3 + 1.0],
        points,
        vec![1.0; 3],
    )
    .unwrap();
    let back = reversed(&near).unwrap();
    assert_eq!(back.domain(), (-1001.0, -1000.0));
    assert!((back.evaluate(-(1e3 + 0.75)) - near.evaluate(1e3 + 0.75)).length() <= 1e-12);
}

#[test]
#[allow(clippy::float_cmp)]
fn a_cut_between_knots_ulps_apart_refuses_and_a_clear_cut_is_kept() {
    // Knots a = ½, a + 2⁻⁵² and b = a + 2⁻⁵¹ with a 1 mm detour: a cut at b
    // used to snap to a.
    let p = Point3::new;
    let a = 0.5;
    let b = a + 2.0_f64.powi(-51);
    let curve = NurbsCurve::new(
        1,
        vec![0.0, 0.0, a, a + 2.0_f64.powi(-52), b, 1.0, 1.0],
        vec![
            p(0.0, 0.0, 0.0),
            p(1.0, 0.0, 0.0),
            p(1.0, 0.0, 1.0),
            p(1.0, 0.0, 0.0),
            p(2.0, 0.0, 0.0),
        ],
        vec![1.0; 5],
    )
    .unwrap();
    let refusal = sub_curve(&curve, b, 1.0).unwrap_err();
    assert!(refusal.0.contains("under the"), "{refusal}");
    // On a conditioned curve a cut within the knot gap of one knot snaps to
    // it, and a cut clear of every knot is made where it was asked.
    let curve = NurbsCurve::new(
        1,
        vec![0.0, 0.0, 0.5, 1.0, 1.0],
        vec![p(0.0, 0.0, 0.0), p(1.0, 0.0, 1.0), p(2.0, 0.0, 0.0)],
        vec![1.0; 3],
    )
    .unwrap();
    assert_eq!(sub_curve(&curve, 0.5 + 1e-10, 1.0).unwrap().domain().0, 0.5);
    let clear = sub_curve(&curve, 0.6, 1.0).unwrap();
    assert_eq!(clear.domain().0, 0.6);
    assert!((clear.evaluate(0.6) - curve.evaluate(0.6)).length() <= 1e-15);
    // A bound within the gap of the domain's end is that end.
    assert_eq!(sub_curve(&curve, 1e-10, 1.0).unwrap().domain(), (0.0, 1.0));
    // Between two knots 1.5 gaps apart, a cut within the gap of both is
    // ambiguous and refuses instead of picking one.
    let (k, gap) = (0.5, MIN_KNOT_GAP);
    let curve = NurbsCurve::new(
        1,
        vec![0.0, 0.0, k, k + 1.5 * gap, 1.0, 1.0],
        vec![
            p(0.0, 0.0, 0.0),
            p(1.0, 0.0, 0.0),
            p(1.0, 0.0, 1.0),
            p(2.0, 0.0, 1.0),
        ],
        vec![1.0; 4],
    )
    .unwrap();
    let refusal = sub_curve(&curve, k + 0.75 * gap, 1.0).unwrap_err();
    assert!(refusal.0.contains("ambiguous"), "{refusal}");
}

#[test]
fn the_straightness_overhang_is_measured_in_millimetres() {
    // A 1 µm chord with a control point 1e-14 mm past its end: the flatness
    // band is 1024 ε of the chord (≈ 2.3e-16 mm). Compared as a dot product
    // (mm², here 1e-17) the overhang passed; in mm it does not.
    let (far, corner) = (Point3::new(0.0, 0.0, 0.0), Point3::new(1e-3, 0.0, 0.0));
    let overhanging = NurbsCurve::new(
        2,
        QUAD.to_vec(),
        vec![far, Point3::new(1e-3 + 1e-14, 0.0, 0.0), corner],
        vec![1.0; 3],
    )
    .unwrap();
    assert!(!stays_line(&overhanging, far, corner));
    // A control point inside the chord stays a line.
    let inside = NurbsCurve::new(
        2,
        QUAD.to_vec(),
        vec![far, Point3::new(0.5e-3, 0.0, 0.0), corner],
        vec![1.0; 3],
    )
    .unwrap();
    assert!(stays_line(&inside, far, corner));
}

#[test]
fn a_snap_across_a_bulging_sliver_refuses() {
    // Conditioned knots 0.5 and 0.5 + 3e-9 (the gap is 1e-9) carry a 1 mm
    // detour between them. A cut 0.9e-9 past 0.5 is within the gap of 0.5
    // only, but snapping there would skip (or keep) 0.3 mm of curve: the
    // sliver bound refuses either way.
    let p = Point3::new;
    let (a, h) = (0.5, 3e-9);
    let curve = NurbsCurve::new(
        1,
        vec![0.0, 0.0, a, a + h, 1.0, 1.0],
        vec![
            p(0.0, 0.0, 0.0),
            p(1.0, 0.0, 0.0),
            p(1.0, 0.0, 1.0),
            p(2.0, 0.0, 0.0),
        ],
        vec![1.0; 4],
    )
    .unwrap();
    curve_conditioned(&curve, "the test curve").unwrap();
    let at = a + 0.3 * h;
    assert!((curve.evaluate(at).z() - 0.3).abs() <= 1e-6);
    for refusal in [
        sub_curve(&curve, 0.0, at).unwrap_err(),
        sub_curve(&curve, at, 1.0).unwrap_err(),
        split_at(&curve, at).unwrap_err(),
    ] {
        assert!(refusal.0.contains("certified bound"), "{refusal}");
    }
    // Cut clear of the gap, the detour's point is kept exactly.
    let piece = sub_curve(&curve, 0.0, a + 0.5 * h).unwrap();
    let (_, end) = piece.domain();
    assert!((piece.evaluate(end) - p(1.0, 0.0, 0.5)).length() <= 1e-6);
}

#[test]
fn a_nearby_trim_cannot_snap_off_a_discontinuous_span() {
    let curve = NurbsCurve::new(
        1,
        vec![0.0, 0.0, 0.5, 0.5, 1.0, 1.0],
        (0..4)
            .map(|x| Point3::new(f64::from(x), 0.0, 0.0))
            .collect(),
        vec![1.0; 4],
    )
    .unwrap();
    let refusal = sub_curve(&curve, 0.0, 0.5 + 1e-10).unwrap_err();
    assert!(
        refusal.0.contains("fully repeated interior knot"),
        "{refusal}"
    );
    let refusal = sub_curve(&curve, 0.5 - 1e-10, 1.0).unwrap_err();
    assert!(
        refusal.0.contains("fully repeated interior knot"),
        "{refusal}"
    );
}

#[test]
fn reversing_a_translated_domain_preserves_short_nonuniform_spans() {
    let start = 1000.0;
    let ulp = 2.0_f64.powi(-43);
    let first_knot = start + 10000.0 * ulp;
    let second_knot = start + 20000.0 * ulp;
    let end = 1001.0 + ulp;
    let curve = NurbsCurve::new(
        2,
        vec![start, start, start, first_knot, second_knot, end, end, end],
        (0..5)
            .map(|i| Point3::new(f64::from(i), f64::from(u8::from(i == 1)), 0.0))
            .collect(),
        vec![1.0; 5],
    )
    .unwrap();
    let back = reversed(&curve).unwrap();
    for t in [start, start + 6000.0 * ulp, first_knot, second_knot, end] {
        assert!((back.evaluate(-t) - curve.evaluate(t)).length() <= 1e-12);
    }
}

#[test]
fn identity_certificate_refuses_nonclamped_knots() {
    let points = [0.0, -1.0 / 3.0, 4.0 / 3.0, 1.0]
        .map(|x| Point3::new(x, 0.0, 0.0))
        .to_vec();
    let unclamped = NurbsCurve::new(
        3,
        vec![-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0],
        points.clone(),
        vec![1.0; 4],
    )
    .unwrap();
    let clamped = NurbsCurve::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        points,
        vec![1.0; 4],
    )
    .unwrap();
    let refusal = same_curve(&unclamped, &clamped).unwrap_err();
    assert!(refusal.contains("must be clamped"), "{refusal}");
}
