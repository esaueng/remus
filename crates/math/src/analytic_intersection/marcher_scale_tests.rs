//! The general analytic marcher sizes its step and seed-merge radius from the
//! carriers, so a pair finds the same section loops at every scale. Its old
//! unit-sized floors (a 0.1 characteristic size, a 0.005 step) merged the
//! seeds of both loops of a sub-unit sphere-torus pair into one and marched
//! only that one, and its absolute 1e-9 fit residual left the fitted loop
//! further off a small sphere, relative to its radius, than the
//! holed-hemisphere mesher accepts (B38, seed 1146 at 1e-3).

#![allow(clippy::unwrap_used)]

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
