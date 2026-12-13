//! The general analytic marcher sizes its step and seed-merge radius from the
//! carriers, so a pair finds the same section loops at every scale. Its old
//! unit-sized floors (a 0.1 characteristic size, a 0.005 step) merged the
//! seeds of both loops of a sub-unit sphere-torus pair into one and marched
//! only that one, and its absolute 1e-9 fit residual left the fitted loop
//! further off a small sphere, relative to its radius, than the
//! holed-hemisphere mesher accepts (B38, seed 1146 at 1e-3).

#![allow(clippy::unwrap_used, clippy::panic)]

use super::*;

/// Seed 1146's sphere (r 8 at the origin) and z-axis torus (R 4, r 2 at
/// (-7, 0, -3)) at `scale`: the tube pierces the sphere twice, once on each
/// side of y = 0.
fn seed1146(scale: f64) -> (SphericalSurface, ToroidalSurface) {
    let sphere = SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 8.0 * scale).unwrap();
    let torus = ToroidalSurface::new(
        Point3::new(-7.0 * scale, 0.0, -3.0 * scale),
        4.0 * scale,
        2.0 * scale,
    )
    .unwrap();
    (sphere, torus)
}

#[test]
fn off_axis_sphere_torus_finds_both_loops_at_every_scale() {
    for scale in [1.0, 0.1, 0.01, 0.001] {
        let (sphere, torus) = seed1146(scale);
        for (a, b, order) in [
            (
                AnalyticSurface::Sphere(&sphere),
                AnalyticSurface::Torus(&torus),
                "sphere-torus",
            ),
            (
                AnalyticSurface::Torus(&torus),
                AnalyticSurface::Sphere(&sphere),
                "torus-sphere",
            ),
        ] {
            let label = format!("{order} at {scale}");
            // Off the shared axis, so no closed form: the marcher runs.
            assert!(exact_torus_sphere(&torus, &sphere).unwrap().is_none());
            let curves = intersect_analytic_analytic(a, b, 32).unwrap();
            assert_eq!(curves.len(), 2, "{label}: section loops");
            assert_each_loop_winds_the_tube_once(
                &curves,
                Point3::new(-7.0 * scale, 0.0, -3.0 * scale),
                Vec3::new(0.0, 0.0, 1.0),
                4.0 * scale,
                &label,
            );
            let mut sides = Vec::new();
            for curve in &curves {
                let first = curve.points.first().unwrap().point;
                let last = curve.points.last().unwrap().point;
                assert!((first - last).length() < 1e-9, "{label}: loop closes");
                for sample in &curve.points {
                    let p = sample.point;
                    let to_sphere = (p - Point3::new(0.0, 0.0, 0.0)).length() - 8.0 * scale;
                    let ring = (p.x() + 7.0 * scale).hypot(p.y()) - 4.0 * scale;
                    let to_torus = ring.hypot(p.z() + 3.0 * scale) - 2.0 * scale;
                    assert!(
                        to_sphere.abs() < 1e-9 && to_torus.abs() < 1e-9,
                        "{label}: off carrier by {to_sphere:e} / {to_torus:e}"
                    );
                }
                // The fitted spline, not only its samples, stays as close to
                // both carriers, relative to the sphere, at every scale.
                let (t0, t1) = curve.curve.domain();
                for i in 0..=400 {
                    let p = curve.curve.evaluate(t0 + (t1 - t0) * f64::from(i) / 400.0);
                    let to_sphere = (p - Point3::new(0.0, 0.0, 0.0)).length() - 8.0 * scale;
                    let ring = (p.x() + 7.0 * scale).hypot(p.y()) - 4.0 * scale;
                    let to_torus = ring.hypot(p.z() + 3.0 * scale) - 2.0 * scale;
                    assert!(
                        to_sphere.abs().max(to_torus.abs()) < 1e-8 * 8.0 * scale,
                        "{label}: spline off carrier by {to_sphere:e} / {to_torus:e}"
                    );
                }
                let ys: Vec<f64> = curve.points.iter().map(|s| s.point.y()).collect();
                let positive = ys.iter().all(|&y| y > 0.0);
                let negative = ys.iter().all(|&y| y < 0.0);
                assert!(positive || negative, "{label}: a loop crosses y = 0");
                sides.push(positive);
            }
            assert_ne!(sides[0], sides[1], "{label}: both loops on one side");
        }
    }
}

/// Both operand orders of one pair through the bounded entry point.
fn both_orders<'a>(
    a: AnalyticSurface<'a>,
    hint_a: Option<(f64, f64)>,
    b: AnalyticSurface<'a>,
    hint_b: Option<(f64, f64)>,
) -> [Result<Vec<IntersectionCurve>, MathError>; 2] {
    [
        intersect_analytic_analytic_bounded(a, b, 32, hint_a, hint_b),
        intersect_analytic_analytic_bounded(b, a, 32, hint_b, hint_a),
    ]
}

/// One closed loop, every sample on both carriers to `tolerance`.
fn assert_one_closed_loop(
    curves: &[IntersectionCurve],
    on_a: impl Fn(Point3) -> f64,
    on_b: impl Fn(Point3) -> f64,
    tolerance: f64,
    label: &str,
) {
    assert_eq!(curves.len(), 1, "{label}: loops");
    let points = &curves[0].points;
    let (first, last) = (points[0].point, points[points.len() - 1].point);
    assert!((first - last).length() <= tolerance, "{label}: loop closes");
    for sample in points {
        let (da, db) = (on_a(sample.point), on_b(sample.point));
        assert!(
            da.abs() <= tolerance && db.abs() <= tolerance,
            "{label}: sample off carrier by {da:e} / {db:e}"
        );
    }
}

fn torus_gap(p: Point3, centre: Point3, major: f64, minor: f64) -> f64 {
    let d = p - centre;
    (d.x().hypot(d.y()) - major).hypot(d.z()) - minor
}

/// A unit cylinder's narrow axial band: its parameter corners are one band
/// height apart, which says nothing about its size. A radius-1 z cylinder
/// offset 0.005 along x, band [0.245, 0.255], against an origin torus R 1,
/// r 0.25 marches one closed loop, as unit geometry always did.
#[test]
fn a_narrow_band_on_a_unit_cylinder_marches_at_unit_size() {
    let cylinder =
        CylindricalSurface::new(Point3::new(0.005, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
            .unwrap();
    let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 1.0, 0.25).unwrap();
    for (order, result) in both_orders(
        AnalyticSurface::Cylinder(&cylinder),
        Some((0.245, 0.255)),
        AnalyticSurface::Torus(&torus),
        None,
    )
    .into_iter()
    .enumerate()
    {
        let label = format!("order {order}");
        let curves = result.unwrap_or_else(|e| panic!("{label}: {e:?}"));
        assert_one_closed_loop(
            &curves,
            |p| (p.x() - 0.005).hypot(p.y()) - 1.0,
            |p| torus_gap(p, Point3::new(0.0, 0.0, 0.0), 1.0, 0.25),
            1e-9,
            &label,
        );
    }
}

/// A sphere of radius 6e-4 at (2.34e-3, 0, 0) against an origin torus
/// R 1.2e-3, r 6e-4 marches one closed loop. Its fit target must stay above
/// what the intersection corrector delivers (it stops at 1e-11 off each
/// carrier); a size-relative target alone (4.8e-12 here) refused it.
#[test]
fn a_tiny_pair_fits_no_tighter_than_its_corrector() {
    let sphere = SphericalSurface::new(Point3::new(0.00234, 0.0, 0.0), 0.0006).unwrap();
    let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 0.0012, 0.0006).unwrap();
    for (order, result) in both_orders(
        AnalyticSurface::Sphere(&sphere),
        None,
        AnalyticSurface::Torus(&torus),
        None,
    )
    .into_iter()
    .enumerate()
    {
        let label = format!("order {order}");
        let curves = result.unwrap_or_else(|e| panic!("{label}: {e:?}"));
        assert_one_closed_loop(
            &curves,
            |p| (p - Point3::new(0.00234, 0.0, 0.0)).length() - 0.0006,
            |p| torus_gap(p, Point3::new(0.0, 0.0, 0.0), 0.0012, 0.0006),
            1e-9,
            &label,
        );
    }
}

/// A radius-6e-3 sphere at (0.0225, 0, 0) against an origin torus R 0.012,
/// r 0.006 marches one loop at the origin and the same loop moved by 1e5 on
/// every axis: there the coordinates' own rounding (about 1.5e-11 a step)
/// rules out a size-relative fit target, and the fit falls back towards the
/// unit 1e-9, never past it.
#[test]
fn a_small_pair_far_from_the_origin_marches_as_at_the_origin() {
    for offset in [0.0, 1e5] {
        let centre = Point3::new(offset, offset, offset);
        let sphere_centre = Point3::new(offset + 0.0225, offset, offset);
        let sphere = SphericalSurface::new(sphere_centre, 0.006).unwrap();
        let torus = ToroidalSurface::new(centre, 0.012, 0.006).unwrap();
        for (order, result) in both_orders(
            AnalyticSurface::Sphere(&sphere),
            None,
            AnalyticSurface::Torus(&torus),
            None,
        )
        .into_iter()
        .enumerate()
        {
            let label = format!("offset {offset} order {order}");
            let curves = result.unwrap_or_else(|e| panic!("{label}: {e:?}"));
            // Far out, a sample's own coordinates round at ~1.5e-11, and the
            // gap formulas below add a few such roundings.
            let tolerance = if offset > 0.0 { 1e-9 } else { 1e-10 };
            assert_one_closed_loop(
                &curves,
                |p| (p - sphere_centre).length() - 0.006,
                |p| torus_gap(p, centre, 0.012, 0.006),
                tolerance,
                &label,
            );
        }
    }
}

/// Two closed loops, one wholly above z = 0 and one wholly below, every
/// sample on both carriers to `tolerance`.
fn assert_one_loop_each_side_of_z0(
    curves: &[IntersectionCurve],
    on_a: impl Fn(Point3) -> f64,
    on_b: impl Fn(Point3) -> f64,
    tolerance: f64,
    label: &str,
) {
    assert_eq!(curves.len(), 2, "{label}: loops");
    let mut signs = Vec::new();
    for curve in curves {
        let points = &curve.points;
        let (first, last) = (points[0].point, points[points.len() - 1].point);
        assert!((first - last).length() <= tolerance, "{label}: loop closes");
        let above = points.iter().all(|s| s.point.z() > 0.0);
        let below = points.iter().all(|s| s.point.z() < 0.0);
        assert!(above != below, "{label}: a loop crosses z = 0");
        signs.push(above);
        for sample in points {
            let (da, db) = (on_a(sample.point), on_b(sample.point));
            assert!(
                da.abs() <= tolerance && db.abs() <= tolerance,
                "{label}: sample off carrier by {da:e} / {db:e}"
            );
        }
    }
    assert_ne!(signs[0], signs[1], "{label}: both loops on one side");
}

/// A z cylinder through (nearly) a torus's spine circle cuts its tube in two
/// loops, at the top and bottom of the tube, one tube diameter apart. With a
/// radius-0.14 cylinder offset 0.001 along x, band [-0.019, 0.019], against
/// an origin torus R 0.14, r 0.014, they are 0.028 apart: closer than the
/// unit seed-merge radius (0.05), but many march steps (0.005). Seeds of
/// one loop near the other, and seeds within that radius of the first
/// marched loop, must not count as that loop; both orders return both
/// loops. Tubes from 0.01 to 0.05 bracket the old merge radius.
#[test]
fn loops_closer_than_the_seed_merge_radius_both_survive() {
    for minor in [0.014, 0.01, 0.02, 0.03, 0.05] {
        let half_band = minor + 0.005;
        let cylinder =
            CylindricalSurface::new(Point3::new(0.001, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 0.14)
                .unwrap();
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 0.14, minor).unwrap();
        for (order, result) in both_orders(
            AnalyticSurface::Cylinder(&cylinder),
            Some((-half_band, half_band)),
            AnalyticSurface::Torus(&torus),
            None,
        )
        .into_iter()
        .enumerate()
        {
            let label = format!("tube {minor} order {order}");
            let curves = result.unwrap_or_else(|e| panic!("{label}: {e:?}"));
            assert_one_loop_each_side_of_z0(
                &curves,
                |p| (p.x() - 0.001).hypot(p.y()) - 0.14,
                |p| torus_gap(p, Point3::new(0.0, 0.0, 0.0), 0.14, minor),
                1e-9,
                &label,
            );
        }
    }
}

/// The unit sphere (r 3) and torus (R 4, r 0.5, axis -x, centre
/// (1.5, 2, 1)) of B26 finding 13 cut in two closed loops. Each closes with a
/// jump of up to nine steps from its last sample back to its seed, and a
/// seed on the curve in that gap is the same loop: marching it again closed
/// a bogus 13-sample loop that refused the fit. Exactly two loops, in both
/// orders.
#[test]
fn a_seed_in_a_loop_closing_gap_is_not_marched_again() {
    let sphere = SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 3.0).unwrap();
    let centre = Point3::new(1.5, 2.0, 1.0);
    let axis = Vec3::new(-1.0, 0.0, 0.0);
    let torus = ToroidalSurface::with_axis(centre, 4.0, 0.5, axis).unwrap();
    for (order, result) in both_orders(
        AnalyticSurface::Sphere(&sphere),
        None,
        AnalyticSurface::Torus(&torus),
        None,
    )
    .into_iter()
    .enumerate()
    {
        let label = format!("order {order}");
        let curves = result.unwrap_or_else(|e| panic!("{label}: {e:?}"));
        assert_eq!(curves.len(), 2, "{label}: loops");
        assert_each_loop_winds_the_tube_once(&curves, centre, axis, 4.0, &label);
        for curve in &curves {
            let points = &curve.points;
            let (first, last) = (points[0].point, points[points.len() - 1].point);
            assert!((first - last).length() <= 1e-9, "{label}: loop closes");
            for sample in points {
                let p = sample.point;
                let d = p - centre;
                let along = d.dot(axis);
                let radial = (d - axis * along).length();
                let on_torus = (radial - 4.0).hypot(along) - 0.5;
                let on_sphere = (p - Point3::new(0.0, 0.0, 0.0)).length() - 3.0;
                assert!(
                    on_torus.abs() <= 1e-9 && on_sphere.abs() <= 1e-9,
                    "{label}: sample off carrier by {on_sphere:e} / {on_torus:e}"
                );
            }
        }
    }
}

/// Two closed loops, one wholly at y > 0 and one wholly at y < 0, every
/// sample on both carriers to `tolerance`.
fn assert_one_loop_each_side_of_y0(
    curves: &[IntersectionCurve],
    on_a: impl Fn(Point3) -> f64,
    on_b: impl Fn(Point3) -> f64,
    tolerance: f64,
    label: &str,
) {
    assert_eq!(curves.len(), 2, "{label}: loops");
    let mut signs = Vec::new();
    for curve in curves {
        let points = &curve.points;
        let (first, last) = (points[0].point, points[points.len() - 1].point);
        assert!((first - last).length() <= tolerance, "{label}: loop closes");
        let above = points.iter().all(|s| s.point.y() > 0.0);
        let below = points.iter().all(|s| s.point.y() < 0.0);
        assert!(above != below, "{label}: a loop crosses y = 0");
        signs.push(above);
        for sample in points {
            let (da, db) = (on_a(sample.point), on_b(sample.point));
            assert!(
                da.abs() <= tolerance && db.abs() <= tolerance,
                "{label}: sample off carrier by {da:e} / {db:e}"
            );
        }
    }
    assert_ne!(signs[0], signs[1], "{label}: both loops on one side");
}

/// Turns a fitted section curve makes round a torus's tube: the angle
/// `atan2(along, radial - major)` about the tube's centre circle, unwrapped
/// over 4096 samples of the fitted spline (not its interpolation points),
/// in whole turns.
#[allow(clippy::cast_precision_loss)]
fn tube_winding(curve: &IntersectionCurve, centre: Point3, axis: Vec3, major: f64) -> f64 {
    let (t0, t1) = curve.curve.domain();
    let angle = |p: Point3| {
        let d = p - centre;
        let along = d.dot(axis);
        let radial = (d - axis * along).length();
        along.atan2(radial - major)
    };
    let mut previous = angle(curve.curve.evaluate(t0));
    let mut total = 0.0;
    for k in 1..=4096 {
        let t = t0 + (t1 - t0) * f64::from(k) / 4096.0;
        let next = angle(curve.curve.evaluate(t));
        let mut step = next - previous;
        if step > std::f64::consts::PI {
            step -= TAU;
        } else if step < -std::f64::consts::PI {
            step += TAU;
        }
        total += step;
        previous = next;
    }
    total / TAU
}

/// Every curve winds once round the tube (either sense).
fn assert_each_loop_winds_the_tube_once(
    curves: &[IntersectionCurve],
    centre: Point3,
    axis: Vec3,
    major: f64,
    label: &str,
) {
    for curve in curves {
        let winding = tube_winding(curve, centre, axis, major);
        assert!(
            (winding.abs() - 1.0).abs() < 1e-6,
            "{label}: loop winds the tube {winding} times"
        );
    }
}

/// A sphere through the tube of an origin z torus R `major` cuts it in two
/// loops, each winding once round the tube, one at y > 0 and one at y < 0:
/// a thin unit tube (0.05, 0.1), a moderate one (0.3) under two spheres, and
/// a 1e-4 tube on a 0.01 torus, whose loops are narrower than the pair's
/// unit-relative march step. Every loop must be marched round its whole
/// tube, once, in both orders.
#[test]
fn a_sphere_through_a_tube_marches_each_loop_round_it_once() {
    for (major, minor, centre, radius) in [
        (1.0, 0.05, Point3::new(0.95, 0.0, 0.15), 0.55),
        (1.0, 0.1, Point3::new(0.95, 0.0, 0.3), 1.4),
        (1.0, 0.3, Point3::new(2.0, 0.0, 0.75), 1.551),
        (1.0, 0.3, Point3::new(2.0, 0.0, 1.5), 3.053),
        (0.01, 0.0001, Point3::new(0.004, 0.0, 0.003), 0.007_549),
        // The tube-0.05 pair's sphere, scaled with the tube about its spine
        // point (1, 0, 0) on the same unit torus.
        (1.0, 0.01, Point3::new(0.99, 0.0, 0.03), 0.11),
        (1.0, 0.001, Point3::new(0.999, 0.0, 0.003), 0.011),
        // A 1.9e-4 tube on a 0.1 torus, crossed by a sphere much larger than
        // the tube: seeds round the tube within a step of each other face
        // every way, so none merges before marching.
        (
            0.1,
            0.000_190_034_490_447_528_84,
            Point3::new(0.103_812_084_315_735_44, 0.0, 0.112_963_442_852_223_19),
            0.179_959_792_555_734_13,
        ),
    ] {
        let sphere = SphericalSurface::new(centre, radius).unwrap();
        let origin = Point3::new(0.0, 0.0, 0.0);
        let torus = ToroidalSurface::new(origin, major, minor).unwrap();
        for (order, result) in both_orders(
            AnalyticSurface::Sphere(&sphere),
            None,
            AnalyticSurface::Torus(&torus),
            None,
        )
        .into_iter()
        .enumerate()
        {
            let label = format!("tube {minor} sphere {radius} order {order}");
            let curves = result.unwrap_or_else(|e| panic!("{label}: {e:?}"));
            assert_one_loop_each_side_of_y0(
                &curves,
                |p| (p - centre).length() - radius,
                |p| torus_gap(p, origin, major, minor),
                1e-9,
                &label,
            );
            assert_each_loop_winds_the_tube_once(
                &curves,
                origin,
                Vec3::new(0.0, 0.0, 1.0),
                major,
                &label,
            );
        }
    }
}

/// Turns a fitted section curve makes about the z axis (`atan2(y, x)`,
/// unwrapped over 4096 fitted-spline samples), in whole turns.
#[allow(clippy::cast_precision_loss)]
fn axial_winding(curve: &IntersectionCurve) -> f64 {
    let (t0, t1) = curve.curve.domain();
    let angle = |p: Point3| p.y().atan2(p.x());
    let mut previous = angle(curve.curve.evaluate(t0));
    let mut total = 0.0;
    for k in 1..=4096 {
        let t = t0 + (t1 - t0) * f64::from(k) / 4096.0;
        let next = angle(curve.curve.evaluate(t));
        let mut step = next - previous;
        if step > std::f64::consts::PI {
            step -= TAU;
        } else if step < -std::f64::consts::PI {
            step += TAU;
        }
        total += step;
        previous = next;
    }
    total / TAU
}

/// A unit z cylinder through (nearly) the spine of a thin origin torus cuts
/// the tube along its top and bottom, two long gentle loops round the major
/// circle; a band [0.8, 1.2]·r on the cylinder keeps only the top one. The
/// tube's small radius bounds how fast a section may turn round the tube,
/// not how far a gentle one may step along it: tubes 1e-4 to 0.1, the
/// cylinder offset a tenth of the tube along x, return one closed loop
/// winding once round the z axis, inside the band and on both carriers, in
/// both orders.
#[test]
fn a_gentle_loop_along_a_thin_tube_is_not_stepped_at_the_tube_scale() {
    for minor in [0.0001, 0.001, 0.01, 0.1] {
        let offset = 0.1 * minor;
        let band = (0.8 * minor, 1.2 * minor);
        let cylinder =
            CylindricalSurface::new(Point3::new(offset, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap();
        let origin = Point3::new(0.0, 0.0, 0.0);
        let torus = ToroidalSurface::new(origin, 1.0, minor).unwrap();
        for (order, result) in both_orders(
            AnalyticSurface::Cylinder(&cylinder),
            Some(band),
            AnalyticSurface::Torus(&torus),
            None,
        )
        .into_iter()
        .enumerate()
        {
            let label = format!("tube {minor} order {order}");
            let curves = result.unwrap_or_else(|e| panic!("{label}: {e:?}"));
            assert_one_closed_loop(
                &curves,
                |p| (p.x() - offset).hypot(p.y()) - 1.0,
                |p| torus_gap(p, origin, 1.0, minor),
                1e-9,
                &label,
            );
            let winding = axial_winding(&curves[0]);
            assert!(
                (winding.abs() - 1.0).abs() < 1e-6,
                "{label}: loop winds the axis {winding} times"
            );
            for sample in &curves[0].points {
                let z = sample.point.z();
                assert!(
                    z >= band.0 - 1e-9 && z <= band.1 + 1e-9,
                    "{label}: sample at z = {z} outside the band"
                );
            }
        }
    }
}

/// A z cylinder through (nearly) the spine of a thin origin torus, its band
/// spanning the whole tube, cuts it in two gentle loops round the major
/// circle, along the top and bottom of the tube, one tube diameter apart:
/// on R 0.1, r 1.25e-3, a 0.1 cylinder offset 1.25e-4 along x keeps both
/// within |z| in [1.2437e-3, 1.25e-3], 2.5e-3 apart, under the pair's
/// 4e-3 step. Which loop a seed is on is not a matter of step-sized
/// distance: both loops come back, closed, winding once round the z axis
/// on opposite sides of z = 0, in both orders, and so for tubes ten and a
/// hundred times thinner.
#[test]
fn twin_loops_closer_than_a_step_both_survive() {
    for minor in [1.25e-3, 1.25e-4, 1.25e-5] {
        let offset = 0.1 * minor;
        let band = (-1.2 * minor, 1.2 * minor);
        let cylinder =
            CylindricalSurface::new(Point3::new(offset, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 0.1)
                .unwrap();
        let origin = Point3::new(0.0, 0.0, 0.0);
        let torus = ToroidalSurface::new(origin, 0.1, minor).unwrap();
        for (order, result) in both_orders(
            AnalyticSurface::Cylinder(&cylinder),
            Some(band),
            AnalyticSurface::Torus(&torus),
            None,
        )
        .into_iter()
        .enumerate()
        {
            let label = format!("tube {minor} order {order}");
            let curves = result.unwrap_or_else(|e| panic!("{label}: {e:?}"));
            assert_one_loop_each_side_of_z0(
                &curves,
                |p| (p.x() - offset).hypot(p.y()) - 0.1,
                |p| torus_gap(p, origin, 0.1, minor),
                1e-9,
                &label,
            );
            for curve in &curves {
                let winding = axial_winding(curve);
                assert!(
                    (winding.abs() - 1.0).abs() < 1e-6,
                    "{label}: loop winds the axis {winding} times"
                );
                for sample in &curve.points {
                    let z = sample.point.z().abs();
                    assert!(
                        z >= 0.99 * minor && z <= minor + 1e-9,
                        "{label}: sample at |z| = {z} off the tube's top or bottom"
                    );
                }
            }
        }
    }
}

/// Merging nearby seeds costs no corrections. A band of a thin torus tube
/// seeded on a fine grid gives hundreds of corrected seeds on one loop;
/// telling them apart by walking between each pair (as `c3fe3c67` did) ran
/// 13.6 times the corrections of `51e96110` at grid 32 and 17 times at grid
/// 128 for the same loop. The march's work stays within a quarter over that
/// earlier count on both grids.
#[test]
fn merging_nearby_seeds_costs_no_corrections() {
    let cylinder = CylindricalSurface::new(
        Point3::new(0.003_75, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        0.1,
    )
    .unwrap();
    let origin = Point3::new(0.0, 0.0, 0.0);
    let torus = ToroidalSurface::new(origin, 0.1, 0.0125).unwrap();
    // Corrections `51e96110` ran for this loop at each grid.
    for (grid, before) in [(32, 1339_u64), (128, 16_699)] {
        let label = format!("grid {grid}");
        CORRECTOR_CALLS.with(|c| c.set(0));
        let curves = intersect_analytic_analytic_bounded(
            AnalyticSurface::Cylinder(&cylinder),
            AnalyticSurface::Torus(&torus),
            grid,
            Some((0.003_75, 0.015)),
            None,
        )
        .unwrap_or_else(|e| panic!("{label}: {e:?}"));
        let calls = CORRECTOR_CALLS.with(std::cell::Cell::get);
        assert_one_closed_loop(
            &curves,
            |p| (p.x() - 0.003_75).hypot(p.y()) - 0.1,
            |p| torus_gap(p, origin, 0.1, 0.0125),
            1e-9,
            &label,
        );
        assert!(
            calls * 4 <= before * 5,
            "{label}: {calls} corrections, {before} before"
        );
    }
}

/// Two coincident cylinders (one axis, one radius, carriers tangent at
/// every seed) have no transverse section. Their seeds merge by distance,
/// as before branches were told apart, so the march list stays short:
/// keeping every tangent seed (`4f06e3b7`) marched the whole band, 3072
/// corrections at grid 32 and 49152 at grid 128 against 1088 and 16640 on
/// `51e96110`. The work stays within a quarter over that earlier count.
#[test]
fn coincident_bands_merge_their_seeds() {
    let low =
        CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 0.1).unwrap();
    let high = CylindricalSurface::new(Point3::new(0.0, 0.0, 0.001), Vec3::new(0.0, 0.0, 1.0), 0.1)
        .unwrap();
    // Corrections `51e96110` ran at each grid, most of them correcting the
    // grid's seeds.
    for (grid, before) in [(32, 1088_u64), (128, 16_640)] {
        for order in 0..2 {
            let label = format!("grid {grid} order {order}");
            let (a, b, hint_a, hint_b) = if order == 0 {
                (&low, &high, (-5e-6, 5e-6), (-0.001_005, -0.000_995))
            } else {
                (&high, &low, (-0.001_005, -0.000_995), (-5e-6, 5e-6))
            };
            CORRECTOR_CALLS.with(|c| c.set(0));
            let result = intersect_analytic_analytic_bounded(
                AnalyticSurface::Cylinder(a),
                AnalyticSurface::Cylinder(b),
                grid,
                Some(hint_a),
                Some(hint_b),
            );
            let calls = CORRECTOR_CALLS.with(std::cell::Cell::get);
            let curves = result.unwrap_or_else(|e| panic!("{label}: {e:?}"));
            assert!(curves.is_empty(), "{label}: {} sections", curves.len());
            assert!(
                calls * 4 <= before * 5,
                "{label}: {calls} corrections, {before} before"
            );
        }
    }
}
