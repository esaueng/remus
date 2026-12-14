//! Recognition of exact-rational cylinder walls (`rational_cylinder_wall`)
//! against nets that carry the converted-wall fingerprint (degree (2, 1),
//! 9×2 poles, quarter-arc knots, `1/√2` weights) but are not a circular
//! cylinder (#2091): nonparallel columns, altered odd poles on either ring,
//! an oblique translation and an elliptic wall from an anisotropic scale.
//! Each must stay unpromoted, while true walls are recognized across
//! placements, scales, orientations and reversed parameterizations.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};

use super::rational_cylinder_wall;

fn wall(
    origin: Point3,
    axis: Vec3,
    radius: f64,
    v0: f64,
    v1: f64,
) -> (CylindricalSurface, NurbsSurface) {
    let cyl = CylindricalSurface::new(origin, axis, radius).unwrap();
    let nurbs = cyl.to_nurbs(v0, v1).unwrap();
    (cyl, nurbs)
}

/// Rebuild `nurbs` with the same degrees, knots and weights and the poles
/// `edit` leaves.
fn with_poles(nurbs: &NurbsSurface, edit: impl FnOnce(&mut Vec<Vec<Point3>>)) -> NurbsSurface {
    let mut cps = nurbs.control_points().to_vec();
    edit(&mut cps);
    NurbsSurface::new(
        2,
        1,
        nurbs.knots_u().to_vec(),
        nurbs.knots_v().to_vec(),
        cps,
        nurbs.weights().to_vec(),
    )
    .unwrap()
}

/// The largest distance from a dense sample of `nurbs` to `cyl`.
fn max_deviation(nurbs: &NurbsSurface, cyl: &CylindricalSurface) -> f64 {
    let mut worst: f64 = 0.0;
    for i in 0..=64 {
        let u = f64::from(i) / 64.0;
        for j in 0..=4 {
            let v = f64::from(j) / 4.0;
            let p = nurbs.evaluate(u, v);
            let offset = p - cyl.origin();
            let axial = cyl.axis().dot(offset);
            let radial = (offset - cyl.axis() * axial).length();
            worst = worst.max((radial - cyl.radius()).abs());
        }
    }
    worst
}

fn assert_recognized(nurbs: &NurbsSurface, truth: &CylindricalSurface, label: &str) {
    let tol = Tolerance::new();
    let Some(found) = rational_cylinder_wall(nurbs, tol) else {
        panic!("{label}: a true cylinder wall was not recognized");
    };
    let scale = truth.radius().max(1.0);
    // The axis tilt moves the wall by at most its extent times the angle:
    // a short wall far from the origin carries its rounding in the angle.
    let extent = nurbs
        .control_points()
        .iter()
        .flatten()
        .map(|p| (*p - nurbs.control_points()[0][0]).length())
        .fold(0.0, f64::max);
    assert!(
        found.axis().cross(truth.axis()).length() * extent <= tol.linear,
        "{label}: axis {:?} vs {:?}",
        found.axis(),
        truth.axis()
    );
    assert!(
        (found.radius() - truth.radius()).abs() <= 1e-9 * scale,
        "{label}: radius {} vs {}",
        found.radius(),
        truth.radius()
    );
    let off = found.origin() - truth.origin();
    let off_axis = (off - truth.axis() * truth.axis().dot(off)).length();
    assert!(
        off_axis <= tol.linear,
        "{label}: origin off the axis by {off_axis}"
    );
    assert!(
        max_deviation(nurbs, &found) <= tol.linear,
        "{label}: the recognized cylinder misses the wall"
    );
}

fn assert_unpromoted(nurbs: &NurbsSurface, label: &str) {
    if let Some(found) = rational_cylinder_wall(nurbs, Tolerance::new()) {
        panic!(
            "{label}: promoted to a cylinder (radius {}, axis {:?}) the net leaves by {}",
            found.radius(),
            found.axis(),
            max_deviation(nurbs, &found)
        );
    }
}

/// Placements and scales the true-wall tests sweep: radius, origin, axis.
fn placements() -> Vec<(f64, Point3, Vec3)> {
    let mut out = Vec::new();
    for radius in [1e-3, 1.0, 37.5, 1e3] {
        for origin in [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(12.5, -3.0, 7.25),
            Point3::new(1e3, 2e3, -1.5e3),
            Point3::new(1e6, -1e6, 5e5),
        ] {
            for axis in [
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.3, -0.5, 0.81),
                Vec3::new(-0.6, 0.0, -0.8),
            ] {
                out.push((radius, origin, axis));
            }
        }
    }
    out
}

#[test]
fn true_walls_are_recognized_across_placements_and_scales() {
    for (radius, origin, axis) in placements() {
        for (v0, v1) in [(0.0, 2.0 * radius), (-5.0 * radius, 0.5 * radius)] {
            let (cyl, nurbs) = wall(origin, axis, radius, v0, v1);
            let label = format!("r={radius} o={origin:?} a={axis:?} v=[{v0},{v1}]");
            assert_recognized(&nurbs, &cyl, &label);
        }
    }
}

#[test]
fn reversed_true_walls_are_recognized() {
    for (radius, origin, axis) in [
        (1.0, Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)),
        (
            250.0,
            Point3::new(1e5, -2e5, 3e4),
            Vec3::new(0.3, -0.5, 0.81),
        ),
    ] {
        let (cyl, nurbs) = wall(origin, axis, radius, 0.0, radius);
        // u reversed: the circle runs the other way round.
        let u_rev = with_poles(&nurbs, |cps| cps.reverse());
        assert_recognized(&u_rev, &cyl, "u reversed");
        // v reversed: the rings swap and every column points down.
        let v_rev = with_poles(&nurbs, |cps| cps.iter_mut().for_each(|row| row.reverse()));
        assert_recognized(&v_rev, &cyl, "v reversed");
    }
}

#[test]
fn rigidly_moved_true_walls_are_recognized() {
    let (cyl, nurbs) = wall(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        4.0,
        0.0,
        9.0,
    );
    let motion = Mat4::translation(3e4, -7.0, 1e3) * Mat4::rotation_x(0.7) * Mat4::rotation_z(-1.1);
    let moved = with_poles(&nurbs, |cps| {
        for row in cps.iter_mut() {
            for p in row.iter_mut() {
                *p = motion.mul_point(*p);
            }
        }
    });
    let origin = motion.mul_point(cyl.origin());
    let tip = motion.mul_point(cyl.origin() + cyl.axis());
    let truth = CylindricalSurface::new(origin, tip - origin, cyl.radius()).unwrap();
    assert_recognized(&moved, &truth, "rigid motion");
}

#[test]
fn nonparallel_columns_stay_unpromoted() {
    for (radius, origin, axis) in [
        (1.0, Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)),
        (
            40.0,
            Point3::new(2e3, -1e3, 5e2),
            Vec3::new(0.3, -0.5, 0.81),
        ),
    ] {
        let (cyl, nurbs) = wall(origin, axis, radius, 0.0, 3.0 * radius);
        let side = cyl.x_axis() * (0.2 * radius);
        // One odd column leans: its top pole slides sideways.
        let lean = with_poles(&nurbs, |cps| cps[3][1] = cps[3][1] + side);
        assert_unpromoted(&lean, "one odd column leaning");
        // One cardinal column leans along the ring.
        let lean_even = with_poles(&nurbs, |cps| {
            cps[4][1] = cps[4][1] + cyl.y_axis() * (0.2 * radius);
        });
        assert_unpromoted(&lean_even, "one cardinal column leaning");
        // Every odd column tilts the same way: the cardinal columns still
        // average to the true axis.
        let tilt_odd = with_poles(&nurbs, |cps| {
            for i in [1, 3, 5, 7] {
                cps[i][1] = cps[i][1] + side;
            }
        });
        assert_unpromoted(&tilt_odd, "odd columns tilted");
        // A cone-like net: the top ring shrinks about the axis.
        let taper = with_poles(&nurbs, |cps| {
            let top_centre = cyl.origin() + cyl.axis() * (3.0 * radius);
            for row in cps.iter_mut() {
                row[1] = top_centre + (row[1] - top_centre) * 0.5;
            }
        });
        assert_unpromoted(&taper, "top ring shrunk (cone)");
        // A column a hair past the linear tolerance.
        let hair = with_poles(&nurbs, |cps| cps[5][1] = cps[5][1] + cyl.x_axis() * 3e-7);
        assert_unpromoted(&hair, "one column 3e-7 off");
    }
}

#[test]
fn altered_odd_poles_stay_unpromoted() {
    for (radius, origin, axis) in [
        (1.0, Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)),
        (
            40.0,
            Point3::new(2e3, -1e3, 5e2),
            Vec3::new(0.3, -0.5, 0.81),
        ),
        (1e-3, Point3::new(1e3, 1e3, 1e3), Vec3::new(-0.6, 0.0, -0.8)),
    ] {
        let (cyl, nurbs) = wall(origin, axis, radius, 0.0, 2.0 * radius);
        for i in [1, 3, 5, 7] {
            let radial = (nurbs.control_points()[i][0] - cyl.origin())
                .normalize()
                .unwrap();
            let out = radial * (0.1 * radius);
            // Both rings' odd pole pushed out: columns stay parallel.
            let both = with_poles(&nurbs, |cps| {
                cps[i][0] = cps[i][0] + out;
                cps[i][1] = cps[i][1] + out;
            });
            assert_unpromoted(&both, &format!("odd pole {i} pushed out on both rings"));
            // The bottom ring alone.
            let bottom = with_poles(&nurbs, |cps| cps[i][0] = cps[i][0] + out);
            assert_unpromoted(
                &bottom,
                &format!("odd pole {i} pushed out on the bottom ring"),
            );
            // The top ring alone, along the axis: the column stays parallel.
            let top = with_poles(&nurbs, |cps| {
                cps[i][1] = cps[i][1] + cyl.axis() * (0.1 * radius);
            });
            assert_unpromoted(&top, &format!("odd pole {i} raised on the top ring"));
            // The top ring alone, radially.
            let top_out = with_poles(&nurbs, |cps| cps[i][1] = cps[i][1] + out);
            assert_unpromoted(
                &top_out,
                &format!("odd pole {i} pushed out on the top ring"),
            );
        }
        // Every odd pole of both rings pulled in: a rounded square, each
        // column parallel to the axis.
        let squashed = with_poles(&nurbs, |cps| {
            for i in [1, 3, 5, 7] {
                let radial = (cps[i][0] - cyl.origin()).normalize().unwrap();
                let radial = radial - cyl.axis() * cyl.axis().dot(radial);
                cps[i][0] = cps[i][0] + radial * (-0.15 * radius);
                cps[i][1] = cps[i][1] + radial * (-0.15 * radius);
            }
        });
        assert_unpromoted(&squashed, "all odd poles pulled in");
        // An odd pole a hair past the linear tolerance.
        let hair = with_poles(&nurbs, |cps| {
            let radial = (cps[7][0] - cyl.origin()).normalize().unwrap();
            cps[7][0] = cps[7][0] + radial * 3e-7;
            cps[7][1] = cps[7][1] + radial * 3e-7;
        });
        assert_unpromoted(&hair, "odd pole 3e-7 out");
    }
}

#[test]
fn oblique_translation_stays_unpromoted() {
    // A circle in z = 0 swept along (0.3, 0.3, 1): every column is the same
    // translation, and the cardinal poles lean equally off the sweep, so
    // their projected radii agree. The wall is an oblique (elliptic) one.
    let (cyl, nurbs) = wall(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        1.0,
        0.0,
        1.0,
    );
    let lean = (cyl.x_axis() + cyl.y_axis()) * 0.3;
    let oblique = with_poles(&nurbs, |cps| {
        for row in cps.iter_mut() {
            row[1] = row[0] + Vec3::new(0.0, 0.0, 1.0) + lean;
        }
    });
    assert_unpromoted(&oblique, "oblique translation");
}

#[test]
fn elliptic_wall_from_an_anisotropic_scale_stays_unpromoted() {
    // `transform_solid` carries a cylinder through a non-uniform scale as
    // its exact wall net mapped by the matrix. Scaled along the bisector of
    // the frame's x and y axes, the four cardinal poles keep one distance
    // from the centre while the wall is an ellipse.
    for (radius, origin, scale) in [
        (1.0, Point3::new(0.0, 0.0, 0.0), 2.0),
        (5.0, Point3::new(1e3, -2e3, 40.0), 1.1),
        (1.0, Point3::new(0.0, 0.0, 0.0), 1.000_001),
    ] {
        let (cyl, nurbs) = wall(origin, Vec3::new(0.0, 0.0, 1.0), radius, 0.0, 3.0);
        let bisector = (cyl.x_axis() + cyl.y_axis()).normalize().unwrap();
        let stretched = with_poles(&nurbs, |cps| {
            for row in cps.iter_mut() {
                for p in row.iter_mut() {
                    let offset = *p - cyl.origin();
                    *p = *p + bisector * ((scale - 1.0) * bisector.dot(offset));
                }
            }
        });
        assert_unpromoted(&stretched, &format!("elliptic wall, scale {scale}"));
    }
}

#[test]
fn non_finite_poles_stay_unpromoted() {
    let (_, nurbs) = wall(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        1.0,
        0.0,
        1.0,
    );
    for value in [f64::NAN, f64::INFINITY] {
        let bad = NurbsSurface::new(
            2,
            1,
            nurbs.knots_u().to_vec(),
            nurbs.knots_v().to_vec(),
            {
                let mut cps = nurbs.control_points().to_vec();
                cps[3][1] = Point3::new(value, 0.0, 1.0);
                cps
            },
            nurbs.weights().to_vec(),
        );
        if let Ok(bad) = bad {
            assert_unpromoted(&bad, "non-finite odd pole");
        }
    }
}

/// `nurbs` with its poles carried by `shift · rotation`, as
/// `transform_solid` maps a converted wall, and the cylinder `truth` carried
/// with them (its axis turned by `rotation` alone, so a far shift does not
/// round it).
fn moved(
    nurbs: &NurbsSurface,
    truth: &CylindricalSurface,
    rotation: Mat4,
    shift: Vec3,
) -> (NurbsSurface, CylindricalSurface) {
    let motion = Mat4::translation(shift.x(), shift.y(), shift.z()) * rotation;
    let net = with_poles(nurbs, |cps| {
        for row in cps.iter_mut() {
            for p in row.iter_mut() {
                *p = motion.mul_point(*p);
            }
        }
    });
    let origin = motion.mul_point(truth.origin());
    let axis =
        rotation.mul_point(Point3::new(0.0, 0.0, 0.0) + truth.axis()) - Point3::new(0.0, 0.0, 0.0);
    let cyl = CylindricalSurface::new(origin, axis, truth.radius()).unwrap();
    (net, cyl)
}

/// `nurbs` with every weight of ring `j` multiplied by `factors[j]`.
fn with_ring_weight_factors(nurbs: &NurbsSurface, factors: [f64; 2]) -> NurbsSurface {
    let weights = nurbs
        .weights()
        .iter()
        .map(|row| vec![row[0] * factors[0], row[1] * factors[1]])
        .collect();
    NurbsSurface::new(
        2,
        1,
        nurbs.knots_u().to_vec(),
        nurbs.knots_v().to_vec(),
        nurbs.control_points().to_vec(),
        weights,
    )
    .unwrap()
}

#[test]
fn short_walls_far_from_the_origin_are_recognized() {
    // A wall far wider than tall, placed far out: its columns' rounded ends
    // tilt them by about 1e-9, which its rim magnifies past the tolerance,
    // so the axis is read from the rings' diameters (review of #2366).
    let motions = [
        (
            Mat4::rotation_x(0.6) * Mat4::rotation_z(-0.3),
            Vec3::new(1e6, -1e6, 5e5),
        ),
        (
            Mat4::rotation_y(1.1) * Mat4::rotation_x(-0.4),
            Vec3::new(-3e5, 2e6, 1e3),
        ),
        (Mat4::identity(), Vec3::new(0.0, 0.0, 0.0)),
    ];
    for (radius, height) in [(1000.0, 0.03), (1000.0, 1.0), (50.0, 3e-3), (1.0, 3.0)] {
        let (cyl, nurbs) = wall(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            radius,
            0.0,
            height,
        );
        for (k, &(rotation, shift)) in motions.iter().enumerate() {
            let (net, truth) = moved(&nurbs, &cyl, rotation, shift);
            assert_recognized(&net, &truth, &format!("r={radius} h={height} motion {k}"));
        }
    }
}

#[test]
fn walls_too_large_for_the_rounded_weights_stay_unpromoted() {
    // The stored `1/√2` is half a unit in its last place from the exact
    // weight; on a wall of radius 1e12 that moves the rational arc 1e-5 off
    // the circle (review of #2366), far past the tolerance.
    for origin in [Point3::new(0.0, 0.0, 0.0), Point3::new(1e12, 0.0, -1e12)] {
        let (_, nurbs) = wall(origin, Vec3::new(0.0, 0.0, 1.0), 1e12, 0.0, 10.0);
        assert_unpromoted(&nurbs, &format!("radius 1e12 at {origin:?}"));
    }
    // Walls whose rounding stays well within it are still recognized.
    for radius in [1e6, 1e7] {
        let (cyl, nurbs) = wall(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            radius,
            0.0,
            10.0,
        );
        assert_recognized(&nurbs, &cyl, &format!("radius {radius}"));
    }
}

#[test]
fn weight_factors_of_a_ring_do_not_count_against_the_wall() {
    // A common factor of a rational curve's weights leaves it unchanged, and
    // the wall's distance from its cylinder does not grow with its height
    // (review of #2366): a unit wall a million long with its weights
    // rescaled by 1 ± 2⁻⁴¹, on both rings or on one, is still the cylinder.
    let (cyl, nurbs) = wall(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        1.0,
        0.0,
        1e6,
    );
    let up = 1.0 + 2f64.powi(-41);
    let down = 1.0 - 2f64.powi(-41);
    for factors in [[up, up], [down, down], [up, 1.0], [1.0, down], [up, down]] {
        let scaled = with_ring_weight_factors(&nurbs, factors);
        assert_recognized(&scaled, &cyl, &format!("weights scaled by {factors:?}"));
    }
    // A departure from the weight pattern itself still counts: one odd
    // weight 5e-13 off (inside the fingerprint's 1e-12) on a wall of radius
    // 1e7 moves its arc by about 1e-6.
    let (wide_cyl, wide) = wall(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        1e7,
        0.0,
        1.0,
    );
    let mut weights = wide.weights().to_vec();
    weights[3][0] += 5e-13;
    weights[3][1] += 5e-13;
    let bent = NurbsSurface::new(
        2,
        1,
        wide.knots_u().to_vec(),
        wide.knots_v().to_vec(),
        wide.control_points().to_vec(),
        weights,
    )
    .unwrap();
    assert!(max_deviation(&bent, &wide_cyl) > 5.0 * Tolerance::new().linear);
    assert_unpromoted(&bent, "one odd weight 5e-13 off at radius 1e7");
}
