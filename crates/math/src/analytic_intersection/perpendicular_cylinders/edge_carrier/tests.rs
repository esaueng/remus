#![allow(clippy::unwrap_used)]

use super::super::exact_perpendicular_cylinder_sections;
use super::*;

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);
const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn bits(p: Point3) -> [u64; 3] {
    p.0.map(f64::to_bits)
}

fn vbits(v: Vec3) -> [u64; 3] {
    v.0.map(f64::to_bits)
}

/// Every section of the pair round trips through its data bit for bit, in
/// value, derivatives and (rebuilt from the data alone) a second time.
fn round_trip_pair(run: &CylindricalSurface, branch: &CylindricalSurface) -> usize {
    let sections = exact_perpendicular_cylinder_sections(run, branch)
        .unwrap()
        .unwrap();
    let mut quartic = 0;
    for section in &sections {
        let Some(curve) =
            PerpendicularCylinderSectionCurve::from_section(run, branch, section).unwrap()
        else {
            assert!(section.ellipse().is_some());
            continue;
        };
        quartic += 1;
        let rebuilt = PerpendicularCylinderSectionCurve::new(*curve.data()).unwrap();
        assert!(rebuilt.data().bits_eq(curve.data()));
        assert_eq!(curve.domain(), (0.0, TAU));
        for i in 0..=64 {
            let t = TAU * f64::from(i) / 64.0 - 1.0;
            assert_eq!(bits(curve.evaluate(t)), bits(section.evaluate(t)));
            assert_eq!(bits(rebuilt.evaluate(t)), bits(section.evaluate(t)));
            assert_eq!(vbits(rebuilt.tangent(t)), vbits(section.tangent(t)));
            let (d1, d2) = rebuilt.derivative_pair(t).unwrap();
            let (e1, e2) = section.derivative_pair(t).unwrap();
            assert_eq!((vbits(d1), vbits(d2)), (vbits(e1), vbits(e2)));
            // The angle reads back the parameter on the carrier.
            let a = curve.angle_of(curve.evaluate(t));
            let wrapped = t.rem_euclid(TAU);
            let diff = (a - wrapped).abs();
            assert!(diff.min(TAU - diff) < 1e-12, "{a} vs {wrapped}");
            let bound = curve.coordinate_bound().unwrap();
            for k in 0..3 {
                assert!(curve.evaluate(t).0[k].abs() <= bound[k] * (1.0 + 1e-12));
            }
        }
    }
    quartic
}

#[test]
fn tee_sections_round_trip_through_their_data_in_both_orders() {
    for (r, s) in [
        (15.0, 12.0),
        (12.0, 15.0),
        (1.0, 1e-3),
        (1.0, 1.0_f64.next_down()),
    ] {
        let run = CylindricalSurface::new(Point3::new(-50.0, 0.0, 0.0), X, r).unwrap();
        for axis in [Z, -Z] {
            let branch = CylindricalSurface::new(Point3::new(0.0, 0.0, 7.0), axis, s).unwrap();
            assert_eq!(round_trip_pair(&run, &branch), 2);
            assert_eq!(round_trip_pair(&branch, &run), 2);
        }
    }
}

#[test]
fn rotated_and_translated_pairs_round_trip() {
    let center = Point3::new(11.0, -7.0, 9.0);
    let a = Vec3::new(1.0, 2.0, 2.0).normalize().unwrap();
    let b = Vec3::new(2.0, 1.0, -2.0).normalize().unwrap();
    for (r, s) in [(15.0, 12.0), (12.0, 15.0)] {
        let run = CylindricalSurface::with_ref_dir(center - a * 24.0, a, r, Z).unwrap();
        for direction in [b, -b] {
            let branch =
                CylindricalSurface::with_ref_dir(center + b * 15.0, direction, s, Y).unwrap();
            assert_eq!(round_trip_pair(&run, &branch), 2);
            assert_eq!(round_trip_pair(&branch, &run), 2);
        }
    }
}

#[test]
fn equal_radii_keep_their_ellipses() {
    let run = CylindricalSurface::new(ORIGIN, X, 15.0).unwrap();
    let branch = CylindricalSurface::new(ORIGIN, Z, 15.0).unwrap();
    assert_eq!(round_trip_pair(&run, &branch), 0);
    let data = PerpendicularCylinderSectionData {
        center: ORIGIN,
        small_axis: Z,
        large_axis: X,
        small_radius: 15.0,
        large_radius: 15.0,
        side: PerpendicularSectionSide::Positive,
    };
    assert_eq!(
        PerpendicularCylinderSectionCurve::new(data).unwrap_err(),
        PerpendicularSectionError::EqualRadii { radius: 15.0 }
    );
}

fn tee_data() -> PerpendicularCylinderSectionData {
    PerpendicularCylinderSectionData {
        center: ORIGIN,
        small_axis: Z,
        large_axis: X,
        small_radius: 12.0,
        large_radius: 15.0,
        side: PerpendicularSectionSide::Positive,
    }
}

#[test]
fn sides_are_the_two_loops_of_the_pair() {
    let top = PerpendicularCylinderSectionCurve::new(tee_data()).unwrap();
    let bottom = PerpendicularCylinderSectionCurve::new(PerpendicularCylinderSectionData {
        side: PerpendicularSectionSide::Negative,
        ..tee_data()
    })
    .unwrap();
    // Closed form: x² + y² = 12², y² + z² = 15², z = ±√(81 + x²).
    for (curve, sign) in [(&top, 1.0), (&bottom, -1.0)] {
        assert!((curve.evaluate(0.0) - Point3::new(12.0, 0.0, sign * 15.0)).length() < 1e-12);
        assert!(
            (curve.evaluate(std::f64::consts::FRAC_PI_2) - Point3::new(0.0, 12.0, sign * 9.0))
                .length()
                < 1e-12
        );
        assert!((curve.evaluate(0.0) - curve.evaluate(TAU)).length() < 1e-12);
    }
    assert_eq!(top.section().upper_domain(), Some((0.0, TAU)));
    assert_eq!(bottom.section().upper_domain(), None);
    assert_eq!(
        PerpendicularCylinderSectionCurve::period().to_bits(),
        TAU.to_bits()
    );
}

#[test]
fn side_signs_are_exact() {
    assert_eq!(
        PerpendicularSectionSide::from_sign(1.0),
        Some(PerpendicularSectionSide::Positive)
    );
    assert_eq!(
        PerpendicularSectionSide::from_sign(-1.0),
        Some(PerpendicularSectionSide::Negative)
    );
    for bad in [0.0, -0.0, 1.0_f64.next_up(), 2.0, f64::NAN, f64::INFINITY] {
        assert_eq!(PerpendicularSectionSide::from_sign(bad), None);
    }
    for side in [
        PerpendicularSectionSide::Positive,
        PerpendicularSectionSide::Negative,
    ] {
        assert_eq!(PerpendicularSectionSide::from_sign(side.sign()), Some(side));
    }
}

#[test]
fn invalid_data_is_refused_with_its_reason() {
    use PerpendicularSectionError as E;
    let base = tee_data();
    let cases: [(PerpendicularCylinderSectionData, E); 9] = [
        (
            PerpendicularCylinderSectionData {
                center: Point3::new(f64::NAN, 0.0, 0.0),
                ..base
            },
            E::NonFinite,
        ),
        (
            PerpendicularCylinderSectionData {
                large_radius: f64::INFINITY,
                ..base
            },
            E::NonFinite,
        ),
        (
            PerpendicularCylinderSectionData {
                small_radius: 15.0,
                large_radius: 12.0,
                ..base
            },
            E::RadiusOrder {
                small: 15.0,
                large: 12.0,
            },
        ),
        (
            PerpendicularCylinderSectionData {
                small_radius: -1.0,
                ..base
            },
            E::RadiusOutOfRange { value: -1.0 },
        ),
        (
            PerpendicularCylinderSectionData {
                small_axis: Z * 2.0,
                ..base
            },
            E::AxisNotUnit { length: 2.0 },
        ),
        (
            PerpendicularCylinderSectionData {
                small_axis: Vec3::new(1e-12, 0.0, 1.0),
                ..base
            },
            E::AxesNotPerpendicular,
        ),
        (
            PerpendicularCylinderSectionData {
                small_axis: X,
                ..base
            },
            E::AxesNotPerpendicular,
        ),
        (
            // A centre 2²⁶ small radii out is past the resolvable placement.
            PerpendicularCylinderSectionData {
                center: Point3::new(12.0 * 2.0_f64.powi(27), 0.0, 0.0),
                ..base
            },
            E::Unresolved,
        ),
        (
            PerpendicularCylinderSectionData {
                small_radius: 1.0,
                large_radius: 2.0_f64.powi(27),
                ..base
            },
            E::Unresolved,
        ),
    ];
    for (data, expected) in cases {
        assert_eq!(
            PerpendicularCylinderSectionCurve::new(data).unwrap_err(),
            expected,
            "{data:?}"
        );
    }
}

#[test]
fn a_section_from_another_pair_is_a_mismatch() {
    let run = CylindricalSurface::new(ORIGIN, X, 15.0).unwrap();
    let branch = CylindricalSurface::new(ORIGIN, Z, 12.0).unwrap();
    let other = CylindricalSurface::new(ORIGIN, Y, 12.0).unwrap();
    let [top, _] = exact_perpendicular_cylinder_sections(&run, &branch)
        .unwrap()
        .unwrap();
    assert_eq!(
        PerpendicularCylinderSectionCurve::from_section(&run, &other, &top).unwrap_err(),
        PerpendicularSectionError::Mismatch
    );
    let bigger = CylindricalSurface::new(ORIGIN, X, 16.0).unwrap();
    assert_eq!(
        PerpendicularCylinderSectionCurve::from_section(&bigger, &branch, &top).unwrap_err(),
        PerpendicularSectionError::Mismatch
    );
}

#[test]
fn reversal_traces_the_same_loop_backwards() {
    for side in [
        PerpendicularSectionSide::Positive,
        PerpendicularSectionSide::Negative,
    ] {
        let curve = PerpendicularCylinderSectionCurve::new(PerpendicularCylinderSectionData {
            side,
            ..tee_data()
        })
        .unwrap();
        let reversed = curve.reversed().unwrap();
        assert_eq!(reversed.data().small_axis, -Z);
        assert_ne!(reversed.data().side, side);
        // Reversing twice gives the data back bit for bit.
        assert!(reversed.reversed().unwrap().data().bits_eq(curve.data()));
        for i in 0..=64 {
            let t = TAU * f64::from(i) / 64.0;
            let forward = curve.evaluate(t);
            assert!(
                (reversed.evaluate(-t) - forward).length() < 1e-12,
                "t = {t}"
            );
            // Tangents point opposite ways.
            let (a, b) = (curve.tangent(t), reversed.tangent(-t));
            assert!((a + b).length() <= 1e-12 * a.length().max(1.0), "t = {t}");
            // The angle on the reversed carrier is the negated parameter.
            let angle = reversed.angle_of(forward);
            let diff = (angle - (-t).rem_euclid(TAU)).abs();
            assert!(diff.min(TAU - diff) < 1e-12, "t = {t}");
        }
    }
}

#[test]
fn translation_moves_every_point_and_keeps_parameters() {
    let curve = PerpendicularCylinderSectionCurve::new(tee_data()).unwrap();
    let offset = Vec3::new(3.5, -120.0, 7.25);
    let moved = curve.translated(offset).unwrap();
    for i in 0..=32 {
        let t = TAU * f64::from(i) / 32.0;
        assert!((moved.evaluate(t) - (curve.evaluate(t) + offset)).length() < 1e-12);
    }
    // A move past the resolvable placement is refused, never rounded.
    assert_eq!(
        curve.translated(X * (12.0 * 2.0_f64.powi(27))).unwrap_err(),
        PerpendicularSectionError::Unresolved
    );
}

/// Rotation about `axis` by `angle` (Rodrigues), applied to `v`.
fn rotate(v: Vec3, axis: Vec3, angle: f64) -> Vec3 {
    let (s, c) = angle.sin_cos();
    v * c + axis.cross(v) * s + axis * (axis.dot(v) * (1.0 - c))
}

#[test]
fn similarity_images_are_exact_and_mirrors_are_refused() {
    let tilted = PerpendicularCylinderSectionCurve::new(PerpendicularCylinderSectionData {
        center: Point3::new(1.0, 2.0, 3.0),
        small_axis: Vec3::new(1.0, 2.0, 2.0).normalize().unwrap(),
        large_axis: Vec3::new(2.0, 1.0, -2.0).normalize().unwrap(),
        side: PerpendicularSectionSide::Negative,
        ..tee_data()
    })
    .unwrap();
    for curve in [
        PerpendicularCylinderSectionCurve::new(tee_data()).unwrap(),
        tilted,
    ] {
        let data = *curve.data();
        let normal = data.small_axis.cross(data.large_axis);
        let center = Point3::new(4.0, 5.0, 6.0);
        // A cyclic permutation of the coordinates (a rotation), with
        // power-of-two and other scales.
        let cycle = |v: Vec3| Vec3::new(v.z(), v.x(), v.y());
        for scale in [1.0, 2.0, 0.125] {
            let map = |v: Vec3| cycle(v) * scale;
            let image = curve
                .similarity_image(
                    center,
                    map(data.small_axis),
                    map(data.large_axis),
                    map(normal),
                )
                .unwrap();
            // The axes carry over bit for bit and the radii scale exactly.
            assert_eq!(
                vbits(image.data().small_axis),
                vbits(cycle(data.small_axis))
            );
            assert_eq!(
                vbits(image.data().large_axis),
                vbits(cycle(data.large_axis))
            );
            assert_eq!(
                image.data().small_radius.to_bits(),
                (data.small_radius * scale).to_bits()
            );
            assert_eq!(image.data().side, data.side);
            for i in 0..=32 {
                let t = TAU * f64::from(i) / 32.0;
                let expected = center + map(curve.evaluate(t) - data.center);
                assert!(
                    (image.evaluate(t) - expected).length() < 1e-11 * scale.max(1.0),
                    "scale {scale}, t = {t}"
                );
            }
        }
        // A general rotation rounds the axes off exact orthogonality: the
        // exact construction refuses it rather than approximate.
        let turn = |v: Vec3| rotate(v, Vec3::new(1.0, 2.0, 3.0).normalize().unwrap(), 0.7);
        assert_eq!(
            curve
                .similarity_image(
                    center,
                    turn(data.small_axis),
                    turn(data.large_axis),
                    turn(normal)
                )
                .unwrap_err(),
            PerpendicularSectionError::AxesNotPerpendicular
        );
        // A mirror through the small axis's plane is refused.
        assert_eq!(
            curve
                .similarity_image(center, -data.small_axis, data.large_axis, normal)
                .unwrap_err(),
            PerpendicularSectionError::OrientationReversing
        );
        // A stretch along one axis is not a similarity.
        assert_eq!(
            curve
                .similarity_image(center, data.small_axis * 2.0, data.large_axis, normal)
                .unwrap_err(),
            PerpendicularSectionError::NotSimilarity
        );
        assert_eq!(
            curve
                .similarity_image(center, Vec3::new(0.0, 0.0, 0.0), data.large_axis, normal)
                .unwrap_err(),
            PerpendicularSectionError::NotSimilarity
        );
    }
}

#[test]
fn speed_and_curvature_bounds_hold_over_the_loop() {
    for (small, large) in [(12.0, 15.0), (1.0, 1.001), (1e-3, 1.0)] {
        let curve = PerpendicularCylinderSectionCurve::new(PerpendicularCylinderSectionData {
            small_radius: small,
            large_radius: large,
            ..tee_data()
        })
        .unwrap();
        let speed = curve.speed_bound();
        let radius = curve.curvature_radius_bound();
        assert!(speed.is_finite() && radius > 0.0);
        for i in 0..=1024 {
            let t = TAU * f64::from(i) / 1024.0;
            let (d1, d2) = curve.derivative_pair(t).unwrap();
            let v = d1.length();
            assert!(v <= speed * (1.0 + 1e-12), "speed {v} > {speed}");
            let curvature = d1.cross(d2).length() / (v * v * v);
            assert!(
                curvature * radius <= 1.0 + 1e-9,
                "radius {} < {radius}",
                1.0 / curvature
            );
        }
    }
}

/// Each refusal has a static reason, distinct from every other, for codecs
/// that cannot format the measured values.
#[test]
fn refusal_reasons_are_static_and_distinct() {
    let errors = [
        PerpendicularSectionError::NonFinite,
        PerpendicularSectionError::EqualRadii { radius: 1.0 },
        PerpendicularSectionError::RadiusOrder {
            small: 2.0,
            large: 1.0,
        },
        PerpendicularSectionError::RadiusOutOfRange { value: 0.0 },
        PerpendicularSectionError::AxisNotUnit { length: 2.0 },
        PerpendicularSectionError::AxesNotPerpendicular,
        PerpendicularSectionError::Unresolved,
        PerpendicularSectionError::Mismatch,
        PerpendicularSectionError::NotSimilarity,
        PerpendicularSectionError::OrientationReversing,
    ];
    let reasons: Vec<&str> = errors
        .iter()
        .map(PerpendicularSectionError::reason)
        .collect();
    for (i, a) in reasons.iter().enumerate() {
        assert!(!a.is_empty());
        assert!(reasons[i + 1..].iter().all(|b| a != b), "{a} repeated");
    }
}

/// A shear can keep all three image lengths and a positive determinant: the
/// small and large axes map to themselves while the normal tilts to
/// `(0.6, 0, 0.8)`. Every point at `t = π/2` then moves `0.6 r` along the
/// small axis, which an image built from the axis images alone would drop,
/// so the map is refused as no similarity.
#[test]
fn a_shear_of_the_normal_is_not_a_similarity() {
    let curve = PerpendicularCylinderSectionCurve::new(PerpendicularCylinderSectionData {
        center: ORIGIN,
        small_axis: X,
        large_axis: Y,
        small_radius: 12.0,
        large_radius: 15.0,
        side: PerpendicularSectionSide::Positive,
    })
    .unwrap();
    let sheared = Vec3::new(0.6, 0.0, 0.8);
    assert_eq!(X.cross(Y), Z);
    assert_eq!(sheared.length().to_bits(), 1.0_f64.to_bits());
    assert!(X.cross(Y).dot(sheared) > 0.0);
    // The displacement the shear moves the loop's point at `t = π/2` by.
    let point = curve.evaluate(std::f64::consts::FRAC_PI_2);
    let normal_part = (point - ORIGIN).dot(Z);
    assert!((normal_part - 12.0).abs() < 1e-12);
    assert_eq!(
        curve.similarity_image(ORIGIN, X, Y, sheared).unwrap_err(),
        PerpendicularSectionError::NotSimilarity
    );
    // Shears toward the other axis, and a hair past rounding, too.
    for normal in [
        Vec3::new(0.0, 0.6, 0.8),
        Vec3::new(1e-9, 0.0, 1.0).normalize().unwrap(),
    ] {
        assert_eq!(
            curve.similarity_image(ORIGIN, X, Y, normal).unwrap_err(),
            PerpendicularSectionError::NotSimilarity
        );
    }
    // The true image still passes, and so does a normal image off by one
    // unit in the last place (the rounding of applying a linear map).
    assert!(curve.similarity_image(ORIGIN, X, Y, Z).is_ok());
    let rounded = Vec3::new(f64::EPSILON, -f64::EPSILON, 1.0);
    let image = curve.similarity_image(ORIGIN, X, Y, rounded).unwrap();
    assert!(image.data().bits_eq(curve.data()));
}
