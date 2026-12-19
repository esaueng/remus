//! An inner contact used to be returned on the outer equator. Check every
//! emitted circle against the two implicit surfaces, independently of the
//! meridian solver, including a pair one representable radius from contact.

#![allow(clippy::unwrap_used, clippy::panic, clippy::expect_used)]

use remus_math::analytic_intersection::{ExactIntersectionCurve, exact_torus_sphere};
use remus_math::surfaces::{SphericalSurface, ToroidalSurface};
use remus_math::vec::{Point3, Vec3};

fn verify(torus: &ToroidalSurface, center: Point3, radius: f64, count: usize) {
    let sphere = SphericalSurface::new(center, radius).unwrap();
    let curves = exact_torus_sphere(torus, &sphere)
        .unwrap()
        .expect("on axis");
    assert_eq!(curves.len(), count, "sphere radius {radius:?}");
    let mut previous = None;
    for curve in curves {
        let ExactIntersectionCurve::Circle(ring) = curve else {
            panic!("expected circle")
        };
        let position = (ring.center(), ring.radius());
        assert_ne!(previous, Some(position), "duplicated a ring");
        previous = Some(position);
        let tolerance = 1e-12 * torus.major_radius();
        for angle in [0.0, 0.75, 1.25, 3.5, 5.25] {
            let point = ring.evaluate(angle);
            let v = point - torus.center();
            let height = v.dot(torus.z_axis());
            let rho = (v - torus.z_axis() * height).length();
            let tube = (rho - torus.major_radius()).hypot(height);
            assert!((tube - torus.minor_radius()).abs() < tolerance);
            assert!(
                ((point - center).length() - radius).abs() < tolerance,
                "ring {position:?} misses sphere of radius {radius:?}"
            );
        }
    }
}

#[test]
fn both_equators_and_their_neighbors() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    for scale in [0.001_f64, 1.0, 1000.0] {
        let torus = ToroidalSurface::new(origin, 6.0 * scale, 2.0 * scale).unwrap();
        let (inner, outer) = (4.0 * scale, 8.0 * scale);
        for (r, count) in [
            (inner, 1),
            (outer, 1),
            (inner.next_down(), 0),
            (inner.next_up(), 2),
            (outer.next_down(), 2),
            (outer.next_up(), 0),
            (3.999 * scale, 0),
            (4.001 * scale, 2),
            (6.0 * scale, 2),
            (7.999 * scale, 2),
            (8.001 * scale, 0),
        ] {
            verify(&torus, origin, r, count);
        }
    }
}

#[test]
fn translated_axial_offset_and_nearly_axial_miss() {
    // A 3-4-5 meridian, so the contact radii are exactly 5 ± 1.
    let origin = Point3::new(100.0, -50.0, 23.5);
    for axis in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(-1.0, 0.0, 0.0)] {
        let torus = ToroidalSurface::with_axis(origin, 3.0, 1.0, axis).unwrap();
        for dz in [4.0, -4.0] {
            let center = origin + axis * dz;
            for (r, n) in [(4.0, 1), (5.0, 2), (6.0, 1)] {
                verify(&torus, center, r, n);
            }
            let sphere = SphericalSurface::new(center + Vec3::new(0.0, 1e-9, 0.0), 4.0).unwrap();
            assert!(exact_torus_sphere(&torus, &sphere).unwrap().is_none());
        }
    }
}
