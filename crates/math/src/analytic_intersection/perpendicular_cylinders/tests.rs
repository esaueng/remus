#![allow(clippy::unwrap_used)]

use super::*;
use crate::analytic_intersection::{ExactIntersectionCurve, exact_cylinder_cylinder};

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);
const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn tee(run: f64, branch: f64) -> [PerpendicularCylinderSection; 2] {
    let run = CylindricalSurface::new(Point3::new(-50.0, 0.0, 0.0), X, run).unwrap();
    let branch = CylindricalSurface::new(ORIGIN, Z, branch).unwrap();
    exact_perpendicular_cylinder_sections(&run, &branch)
        .unwrap()
        .unwrap()
}

fn check_carriers(run: &CylindricalSurface, branch: &CylindricalSurface, center: Point3) {
    let sections = exact_perpendicular_cylinder_sections(run, branch)
        .unwrap()
        .unwrap();
    for section in sections {
        let (start, end) = section.domain();
        assert_eq!((start, end), (0.0, TAU));
        assert!((section.evaluate(start) - section.evaluate(end)).length() < 1e-12);
        assert!((section.tangent(start) - section.tangent(end)).length() < 1e-12);
        for i in 0..128 {
            let t = TAU * f64::from(i) / 128.0;
            let p = section.evaluate(t);
            let (velocity, acceleration) = section.derivative_pair(t).unwrap();
            assert_eq!(velocity, section.tangent(t));
            assert!(velocity.length() > 0.0);
            for cylinder in [run, branch] {
                let axis = cylinder.axis();
                let radial = |v: Vec3| v - axis * v.dot(axis);
                let n = radial(p - cylinder.origin());
                assert!((n.length() - cylinder.radius()).abs() < 1e-12);
                // Differentiate the cylinder equation twice.
                assert!(n.dot(velocity).abs() < 1e-10);
                assert!((n.dot(acceleration) + radial(velocity).length_squared()).abs() < 1e-9);
                let (u, v) = cylinder.project_point(p);
                assert!((cylinder.evaluate(u, v) - p).length() < 1e-12);
            }
            let height = (p - center).dot(branch.axis());
            if height.abs() > 1e-12 {
                let upper = section.upper_domain().is_some_and(|(lo, hi)| {
                    (lo..=hi).contains(&t) || (lo..=hi).contains(&(t - TAU))
                });
                assert_eq!(upper, height > 0.0);
            }
        }
    }
}

#[test]
fn rotated_translated_axes_and_reversed_branch_with_independent_charts() {
    let center = Point3::new(11.0, -7.0, 9.0);
    let a = Vec3::new(1.0, 2.0, 2.0).normalize().unwrap();
    let b = Vec3::new(2.0, 1.0, -2.0).normalize().unwrap();
    for (r, s) in [(15.0, 12.0), (12.0, 15.0), (15.0, 15.0), (12.0, 12.0)] {
        let run = CylindricalSurface::with_ref_dir(center - a * 24.0, a, r, Z).unwrap();
        for direction in [b, -b] {
            let branch =
                CylindricalSurface::with_ref_dir(center + b * 15.0, direction, s, Y).unwrap();
            check_carriers(&run, &branch, center);
        }
    }
}

#[test]
fn larger_run_has_two_disjoint_loops_and_only_one_upper_loop() {
    let [top, bottom] = tee(15.0, 12.0);
    assert_eq!(top.upper_domain(), Some((0.0, TAU)));
    assert_eq!(bottom.upper_domain(), None);
    for (curve, sign) in [(top, 1.0), (bottom, -1.0)] {
        assert!(curve.ellipse().is_none());
        assert!((curve.evaluate(0.0) - Point3::new(12.0, 0.0, sign * 15.0)).length() < 1e-12);
        assert!((curve.evaluate(FRAC_PI_2) - Point3::new(0.0, 12.0, sign * 9.0)).length() < 1e-12);
        assert!((curve.tangent(0.0) - Y * 12.0).length() < 1e-12);
    }
}

#[test]
fn larger_branch_has_four_distinct_foot_endpoints() {
    for (curve, x) in tee(12.0, 15.0).into_iter().zip([9.0, -9.0]) {
        assert!(curve.ellipse().is_none());
        let (start, end) = curve.upper_domain().unwrap();
        assert_eq!((start, end), (-FRAC_PI_2, FRAC_PI_2));
        assert!((curve.evaluate(start) - Point3::new(x, 12.0, 0.0)).length() < 1e-12);
        assert!((curve.evaluate(end) - Point3::new(x, -12.0, 0.0)).length() < 1e-12);
        assert!((curve.evaluate(0.0).z() - 12.0).abs() < 1e-12);
    }
}

#[test]
fn equal_tee_walls_retain_the_two_legacy_ellipses_and_shared_pinches() {
    for r in [15.0, 12.0] {
        let run = CylindricalSurface::new(ORIGIN, X, r).unwrap();
        let branch = CylindricalSurface::new(ORIGIN, Z, r).unwrap();
        let legacy = exact_cylinder_cylinder(&run, &branch).unwrap().unwrap();
        assert_eq!(legacy.len(), 2);
        for ((curve, old), sign) in tee(r, r).into_iter().zip(legacy).zip([1.0, -1.0]) {
            let ExactIntersectionCurve::Ellipse(e) = old else {
                unreachable!()
            };
            let (lo, hi) = curve.upper_domain().unwrap();
            let mid = lo.midpoint(hi);
            assert!((curve.evaluate(lo) - Point3::new(0.0, -sign * r, 0.0)).length() < 1e-12);
            assert!((curve.evaluate(hi) - Point3::new(0.0, sign * r, 0.0)).length() < 1e-12);
            assert!((curve.evaluate(mid) - Point3::new(sign * r, 0.0, r)).length() < 1e-12);
            assert_eq!(curve.ellipse().unwrap().evaluate(mid), e.evaluate(mid));
            assert_eq!(curve.tangent(mid), e.tangent(mid));
        }
    }
}

#[test]
fn one_ulp_difference_keeps_both_sides_at_near_tangency() {
    let small = 15.0_f64;
    let large = small.next_up();
    let run = CylindricalSurface::new(ORIGIN, X, large).unwrap();
    let branch = CylindricalSurface::new(ORIGIN, Z, small).unwrap();
    assert!(exact_cylinder_cylinder(&run, &branch).unwrap().is_some());
    let gap = ((large - small) * (large + small)).sqrt();
    for (r, s, axis) in [(large, small, Z), (small, large, X)] {
        for (section, sign) in tee(r, s).into_iter().zip([1.0, -1.0]) {
            assert!(section.ellipse().is_none());
            for t in [FRAC_PI_2, 3.0 * FRAC_PI_2] {
                let height = (section.evaluate(t) - ORIGIN).dot(axis);
                assert!((height / gap - sign).abs() < 1e-14);
                let (d1, d2) = section.derivative_pair(t).unwrap();
                assert!(d1.length().is_finite());
                assert!((d2.dot(axis) * gap / small.powi(2) - sign).abs() < 1e-14);
            }
        }
    }
}

#[test]
fn refuses_unqualified_axes_and_non_finite_input() {
    let run = CylindricalSurface::new(ORIGIN, X, 15.0).unwrap();
    for (origin, axis, radius) in [
        (ORIGIN, X, 12.0),
        (ORIGIN, Vec3::new(1e-16, 0.0, 1.0), 12.0),
        (Point3::new(0.0, 4e-15, 0.0), Z, 15.0_f64.next_up()),
        (ORIGIN, Vec3::new(1e-12, 0.0, 1.0), 12.0),
        (Point3::new(0.0, 1e-12, 0.0), Z, 15.0),
        (Point3::new(0.0, f64::NAN, 0.0), Z, 15.0),
        (ORIGIN, Z, f64::INFINITY),
        (ORIGIN, Z, f64::NAN),
    ] {
        let branch = CylindricalSurface::new(origin, axis, radius).unwrap();
        assert!(
            exact_perpendicular_cylinder_sections(&run, &branch)
                .unwrap()
                .is_none()
        );
    }
}

#[test]
fn near_equal_extreme_scales_do_not_square_the_radii() {
    for r in [1e-180_f64, 1e180] {
        let big = r.next_up();
        let run = CylindricalSurface::new(ORIGIN, X, big).unwrap();
        let branch = CylindricalSurface::new(ORIGIN, Z, r).unwrap();
        let [top, bottom] = exact_perpendicular_cylinder_sections(&run, &branch)
            .unwrap()
            .unwrap();
        let gap = (big - r).sqrt() * (big + r).sqrt();
        assert!((top.evaluate(FRAC_PI_2).z() / gap - 1.0).abs() < 1e-14);
        assert!((bottom.evaluate(FRAC_PI_2).z() / gap + 1.0).abs() < 1e-14);
    }
}

#[test]
fn cancellation_cannot_hide_skew_or_tilt() {
    let run = CylindricalSurface::new(ORIGIN, X, 1.0).unwrap();
    let diagonal = Vec3::new(0.0, 1.0, 1.0);
    let skew = Point3::new(0.0, 1.0, 1.0 + 4.0 * f64::EPSILON);
    // The separation is larger than the radius difference. Snapping to
    // intersecting axes here changes which sides of the section connect.
    let branch = CylindricalSurface::new(skew, diagonal, 1.0_f64.next_up()).unwrap();
    let tilted =
        CylindricalSurface::new(ORIGIN, Vec3::new(0.0, 1.0, -1.0 - 2.0 * f64::EPSILON), 1.0)
            .unwrap();
    let crossing = CylindricalSurface::new(ORIGIN + diagonal, diagonal, 1.0_f64.next_up()).unwrap();
    for (a, b) in [(&run, &branch), (&crossing, &tilted)] {
        for (first, second) in [(a, b), (b, a)] {
            assert!(
                exact_perpendicular_cylinder_sections(first, second)
                    .unwrap()
                    .is_none()
            );
        }
    }
    for section in exact_perpendicular_cylinder_sections(&run, &crossing)
        .unwrap()
        .unwrap()
    {
        assert!(section.ellipse().is_none());
    }
}

#[test]
fn refuses_loops_below_world_coordinate_resolution() {
    let far = 2.0_f64.powi(60);
    for (center, radius) in [
        (ORIGIN, far),
        (Point3::new(far, -far, far), 2.0),
        (Point3::new(far, -far, far), 1.0),
    ] {
        let run = CylindricalSurface::new(center, Vec3::new(1.0, -1.0, 0.0), radius).unwrap();
        let branch = CylindricalSurface::new(center, Vec3::new(1.0, 1.0, 1.0), 1.0).unwrap();
        for (first, second) in [(&run, &branch), (&branch, &run)] {
            assert!(
                exact_perpendicular_cylinder_sections(first, second)
                    .unwrap()
                    .is_none()
            );
        }
    }
}

#[test]
fn sliding_origins_along_diagonals_preserves_the_crossing() {
    let a = Vec3::new(1.0, 1.0, 0.0);
    let b = Vec3::new(1.0, -1.0, 0.0);
    for slide in [0.0, 4.0, -32.0] {
        let run = CylindricalSurface::new(ORIGIN - a * slide, a, 1.0).unwrap();
        let branch = CylindricalSurface::new(ORIGIN + b * slide, b, 2.0).unwrap();
        check_carriers(&run, &branch, ORIGIN);
        check_carriers(&branch, &run, ORIGIN);
    }
}

#[test]
fn diagonal_crossing_keeps_both_parts_of_the_origin_difference() {
    // Both offsets are exactly 3v, even though the subtractions round.
    let v = 1.0_f64.next_up();
    let center = Point3::new(0.0, -2.0 * v, -4.0 * v);
    let run = CylindricalSurface::new(center, X, 1.0).unwrap();
    let branch = CylindricalSurface::new(Point3::new(0.0, v, -v), Y + Z, 2.0).unwrap();
    check_carriers(&run, &branch, center);
    check_carriers(&branch, &run, center);
}

#[test]
fn far_axis_origins_do_not_set_the_resolution_at_the_crossing() {
    let a = X + Y;
    let b = X - Y;
    let far = 2.0_f64.powi(60);
    let sections = |slide| {
        let run = CylindricalSurface::new(ORIGIN - a * slide, a, 1.0).unwrap();
        let branch = CylindricalSurface::new(ORIGIN + b * slide, b, 1.0_f64.next_up()).unwrap();
        exact_perpendicular_cylinder_sections(&run, &branch)
            .unwrap()
            .unwrap()
    };
    for (local, remote) in sections(0.0).into_iter().zip(sections(far)) {
        assert!(remote.ellipse().is_none());
        for i in 0..128 {
            let t = TAU * f64::from(i) / 128.0;
            assert_eq!(local.evaluate(t), remote.evaluate(t));
        }
    }
}

#[test]
fn resolved_translated_loops_keep_their_radial_motion() {
    let offset = 2.0_f64.powi(22);
    let center = Point3::new(offset, -offset, offset);
    for radius in [1.0_f64.next_up(), offset] {
        let run = CylindricalSurface::new(center, X - Y, radius).unwrap();
        let branch = CylindricalSurface::new(center, X + Y + Z, 1.0).unwrap();
        let [top, bottom] = exact_perpendicular_cylinder_sections(&run, &branch)
            .unwrap()
            .unwrap();
        assert_ne!(top.evaluate(FRAC_PI_2), bottom.evaluate(FRAC_PI_2));
        for section in [top, bottom] {
            let chord = 2.0 * (TAU / 2048.0).sin();
            for i in 0..1024 {
                let at = |k| section.evaluate(TAU * f64::from(k) / 1024.0);
                let step = at(i + 1) - at(i);
                let radial = step - branch.axis() * step.dot(branch.axis());
                assert!((radial.length() - chord).abs() < 1e-8);
            }
        }
    }
}

fn check_qualification(a: &CylindricalSurface, b: &CylindricalSurface, expected: bool) {
    let sections = |x, y| exact_perpendicular_cylinder_sections(x, y).unwrap();
    let forward = sections(a, b);
    let reverse = sections(b, a);
    assert_eq!(
        [forward.is_some(), reverse.is_some()],
        [expected; 2],
        "{a:?} {b:?}"
    );
    if let (Some(ab), Some(ba)) = (forward, reverse) {
        for (left, right) in ab.into_iter().zip(ba) {
            for t in [0.0, 1.0, FRAC_PI_2] {
                assert_eq!(left.evaluate(t), right.evaluate(t));
            }
        }
    }
}

#[test]
fn tiny_direction_component_does_not_preclude_a_resolved_crossing() {
    let direction = Vec3::new(0.0, 1.0, 2.0_f64.powi(-500));
    for slide in [0.0, 1.0, -8.0] {
        let a = CylindricalSurface::new(ORIGIN + X * slide, X, 1.0).unwrap();
        let b = CylindricalSurface::new(ORIGIN - direction * slide, direction, 2.0).unwrap();
        check_qualification(&a, &b, true);
        check_carriers(&a, &b, ORIGIN);
        check_carriers(&b, &a, ORIGIN);
    }
}

#[test]
fn crossing_scale_is_inclusive_in_both_orders() {
    let limit = 2.0_f64.powi(26);
    for y in [1.0, 3.0] {
        let direction = Vec3::new(0.0, y, 2.0);
        for x in [limit.next_down(), limit, limit.next_up()] {
            for slide in [0.0, 8.0, -32.0] {
                let center = Point3::new(x, 0.0, 0.0);
                let a = CylindricalSurface::new(center + X * slide, X, 1.0).unwrap();
                let b = CylindricalSurface::new(
                    center - direction.normalize().unwrap() * slide,
                    direction,
                    2.0,
                )
                .unwrap();
                check_qualification(&a, &b, x <= limit);
            }
        }
    }
}

#[test]
fn shifted_diagonals_check_the_exact_crossing_before_rounding() {
    // The crossing is ±(limit + delta, 0, 0), even when the addition
    // rounds back to limit. Neither origin alone determines its scale.
    for exponent in [-1022, -838, 0, 990] {
        let r = 2.0_f64.powi(exponent);
        let limit = r * 2.0_f64.powi(26);
        for sign in [-1.0, 1.0] {
            for delta in [-1.0, -2.0_f64.powi(-30), 0.0, 2.0_f64.powi(-30), 1.0] {
                let x = sign * (limit - r);
                let y = sign * (1.0 + delta) * r;
                for (a, b) in signed_pairs(X + Y, X - Y) {
                    let run = CylindricalSurface::new(Point3::new(x, -y, 0.0), a, r).unwrap();
                    let branch =
                        CylindricalSurface::new(Point3::new(x, y, 0.0), b, 2.0 * r).unwrap();
                    check_qualification(&run, &branch, delta <= 0.0);
                }
            }
        }
    }
}

#[test]
fn shared_origin_still_needs_room_for_the_frame_offsets() {
    let center = Point3::new(f64::MAX, 0.0, 0.0);
    let a = CylindricalSurface::new(center, X, f64::MAX / 8.0).unwrap();
    let b = CylindricalSurface::new(center, Y, f64::MAX / 4.0).unwrap();
    check_qualification(&a, &b, false);
}

fn signed_pairs(a: Vec3, b: Vec3) -> [(Vec3, Vec3); 4] {
    [(a, b), (a, -b), (-a, b), (-a, -b)]
}

fn check_scaled_trims(
    run: &CylindricalSurface,
    branch: &CylindricalSurface,
    center: Point3,
    s: f64,
) {
    let sections = exact_perpendicular_cylinder_sections(run, branch)
        .unwrap()
        .unwrap();
    for section in sections {
        for t in [0.0, std::f64::consts::PI] {
            // Rescale before computing lengths to avoid squaring extreme radii.
            let offset = (section.evaluate(t) - center) * s.recip();
            let upper = section
                .upper_domain()
                .is_some_and(|(lo, hi)| (lo..=hi).contains(&t));
            assert_eq!(upper, offset.dot(branch.axis()) > 0.0);
            for cylinder in [run, branch] {
                let radius = offset.cross(cylinder.axis()).length();
                assert!((radius - cylinder.radius() / s).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn crossing_is_independent_of_axis_signs_and_order_at_extreme_scales() {
    let a = Vec3::new(1.0, 22.0, 0.0);
    let b = Vec3::new(22.0, -1.0, 0.0);
    // With s = 2^-838 one orientation used to lose the low determinant
    // term to the product range guard while correcting the quotient.
    for exponent in [0, -838, -1022, 1000] {
        let s = 2.0_f64.powi(exponent);
        for slide in [0.0, -4.0, 8.0] {
            let o = ORIGIN + a * (slide * s);
            let p = Point3::new(s, 0.0, 0.0) - b * (slide * s);
            let center = ORIGIN + a * (s / 485.0);
            for (u, v) in signed_pairs(a, b) {
                let small = CylindricalSurface::new(o, u, s).unwrap();
                let large = CylindricalSurface::new(p, v, 2.0 * s).unwrap();
                check_qualification(&small, &large, true);
                check_scaled_trims(&small, &large, center, s);
                check_scaled_trims(&large, &small, center, s);

                // Even the smallest nonzero out-of-plane offset is skew.
                let skew = CylindricalSurface::new(p + Z * f64::from_bits(1), v, 2.0 * s).unwrap();
                check_qualification(&small, &skew, false);
            }
        }
    }
}

#[test]
fn large_origins_preserve_products_with_tiny_direction_components() {
    // Scaling all the way down to unit origins would push the y coordinate
    // times the low term of the determinant below the product range.
    let s = 2.0_f64.powi(700);
    let e = 2.0_f64.powi(-470);
    for (a, b) in signed_pairs(X + Y * e, X * e - Y) {
        let run = CylindricalSurface::new(ORIGIN, a, s).unwrap();
        let branch = CylindricalSurface::new(Point3::new(s, 0.0, 0.0), b, 2.0 * s).unwrap();
        check_qualification(&run, &branch, true);
    }
}

fn check_distant_crossing(small: &CylindricalSurface, large: &CylindricalSurface, center: Point3) {
    for (first, second) in [(small, large), (large, small)] {
        // An error in the tiny component is invisible in unit-radius samples.
        for section in exact_perpendicular_cylinder_sections(first, second)
            .unwrap()
            .unwrap()
        {
            let Carrier::Quartic { center: actual, .. } = section.carrier else {
                unreachable!();
            };
            assert_eq!(actual, center);
        }
        check_scaled_trims(first, second, center, 1.0);
    }
}

#[test]
fn distant_axial_shift_preserves_the_small_crossing_coordinate() {
    let e = 2.0_f64.powi(-321);
    // For p = (x, 0, 0) the crossing is (x, ex, 0)/(1 + e²).
    // Both nonzero components round to the numerator. The correction
    // product ex·e² hits the lower guard at x = 8 in original units.
    for shift in [995, 996, 997, 998, 999, 1000, 1001, 1023] {
        let l = 2.0_f64.powi(shift);
        let o = Point3::new(l, e * l, 0.0);
        for (a, b) in signed_pairs(X + Y * e, X * e - Y) {
            let small = CylindricalSurface::new(o, a, 1.0).unwrap();
            for x in [16.0, 8.0, 8.0_f64.next_down()] {
                let p = Point3::new(x, 0.0, 0.0);
                let center = Point3::new(x, e * x, 0.0);
                let large = CylindricalSurface::new(p, b, 2.0).unwrap();
                check_distant_crossing(&small, &large, center);
                for z in [f64::from_bits(1), 1.0] {
                    let skew = CylindricalSurface::new(p + Z * z, b, 2.0).unwrap();
                    check_qualification(&small, &skew, false);
                }
            }
        }
    }
}

#[test]
fn distant_axial_shift_checks_the_unrounded_scale_limit() {
    let e = 2.0_f64.powi(-321);
    let limit = 2.0_f64.powi(26);
    for shift in [995, 998, 1001] {
        let l = 2.0_f64.powi(shift);
        for (a, b) in signed_pairs(X + Y * e, X * e - Y) {
            let small = CylindricalSurface::new(Point3::new(l, e * l, 0.0), a, 1.0).unwrap();
            // x = limit (1 + k e²)/(1 + e²) rounds to limit on both sides.
            for k in [0.0, 1.0, 2.0] {
                let p = Point3::new(limit, k * e * limit, 0.0);
                let large = CylindricalSurface::new(p, b, 2.0).unwrap();
                check_qualification(&small, &large, k <= 1.0);
            }
        }
    }
}

#[test]
fn distant_axial_shift_uses_only_the_required_overflow_headroom() {
    let e = 2.0_f64.powi(-321);
    for shift in [1000, 1001, 1016, 1023] {
        let l = 2.0_f64.powi(shift);
        // With the other line shifted, L and e²x hit the upper and lower
        // product guards simultaneously after dividing by 2^(shift-1000).
        let x = 2.0_f64.powi(shift - 1318);
        let o = Point3::new(e * l, -l, 0.0);
        let p = Point3::new(x, 0.0, 0.0);
        let center = Point3::new(e * e * x, -e * x, 0.0);
        for (a, b) in signed_pairs(X * e - Y, X + Y * e) {
            let small = CylindricalSurface::new(o, a, 1.0).unwrap();
            let large = CylindricalSurface::new(p, b, 2.0).unwrap();
            check_distant_crossing(&small, &large, center);
        }
    }
}
