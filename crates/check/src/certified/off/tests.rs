#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::super::shape::{Curve, Surface};
use super::surface;
use remus_math::nurbs::NurbsCurve;
use remus_math::surfaces::{ConicalSurface, CylindricalSurface, SphericalSurface, ToroidalSurface};
use remus_math::vec::{Point3, Vec3};
use remus_topology::face::FaceSurface;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2};

const LIMIT: f64 = 1e-7;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The circle of radius `r` about `o` in the plane of `x` and `y`: four
/// exact rational arcs, one inner control point moved by `off`.
fn circle(o: Point3, x: Vec3, y: Vec3, r: f64, off: Vec3) -> Curve {
    let square = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let mut points: Vec<_> = square.map(|(a, b)| o + x * (r * a) + y * (r * b)).to_vec();
    points[4] = points[4] + off;
    let weights = (0..9)
        .map(|i| if i % 2 == 0 { 1.0 } else { FRAC_1_SQRT_2 })
        .collect();
    let mut knots = vec![0.0; 3];
    for t in [1.0, 2.0, 3.0] {
        knots.extend([t; 2]);
    }
    knots.extend([4.0; 3]);
    Curve::Nurbs(Box::new(
        NurbsCurve::new(2, knots, points, weights).unwrap(),
    ))
}

fn read(s: FaceSurface, at: Point3) -> Surface {
    Surface::read(&s, at, at).unwrap()
}

/// What the module says of a curve run over all four of its arcs.
fn standoff(s: &Surface, c: &Curve) -> f64 {
    surface(s, c, 0.0, 4.0, LIMIT)
}

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);
const O: Point3 = Point3::new(0.0, 0.0, 0.0);

/// The seams of a torus whose hole is `2 gap` wide: round the axis at the
/// inner and the outer rim, and round the tube.
fn seams(big: f64, small: f64, off: f64) -> [(&'static str, Curve); 3] {
    // Outwards from the tube at the point moved, whose standoff is `off`.
    [
        ("inner", circle(O, X, Y, big - small, X * off)),
        ("outer", circle(O, X, Y, big + small, X * -off)),
        ("tube", circle(p(big, 0.0, 0.0), X, Z, small, X * -off)),
    ]
}

#[test]
fn a_ring_reads_its_seams_however_small_its_hole() {
    for big in [1e-2, 1.0, 1024.0, 1e5] {
        for power in 1..=9 {
            for share in [1.0, 3.3] {
                let gap = big / (share * 10.0_f64.powi(power));
                // The hole and the tube in turn are the small one.
                for small in [big - gap, gap] {
                    let torus = ToroidalSurface::new(O, big, small).unwrap();
                    let torus = read(FaceSurface::Torus(torus), O);
                    for (name, seam) in seams(big, small, 0.0) {
                        let off = standoff(&torus, &seam);
                        let most = 4e-13 * big + 2e-10;
                        assert!(off <= most, "{name} seam of ({big}, {small}): {off:e}");
                    }
                }
            }
        }
    }
}

/// Balls and rods far from the origin of their numbers, and cones from needles
/// to near planes, right up to the apex, with circles on them and off them.
#[test]
fn balls_rods_and_cones_read_their_circles() {
    let centres = [O, p(300.0, -200.0, 100.0), p(4e4, 7e3, -9e4)];
    for (o, r) in centres
        .into_iter()
        .flat_map(|o| [1e-4, 0.5, 40.0, 1e4].map(|r| (o, r)))
    {
        let far = (o - O).length();
        let ball = SphericalSurface::new(o, r).unwrap();
        let rod = CylindricalSurface::new(o, Z, r).unwrap();
        for step in [0.0, 1e-9, 1e-8, 1e-6, 1e-4] {
            let noise = 4e-14 * (far + r) + 2e-10;
            for (surface, tall) in [
                (FaceSurface::Sphere(ball.clone()), 0.6 * r),
                (FaceSurface::Cylinder(rod.clone()), 3.0 * r),
            ] {
                let across = matches!(surface, FaceSurface::Sphere(_));
                let wide = if across { 0.8 * r } else { r };
                let s = read(surface, O);
                let c = circle(o + Z * tall, X, Y, wide, X * -step);
                let off = farthest(&c, |q| {
                    let w = q - (o - O);
                    let rho = w.x().hypot(w.y());
                    if across {
                        rho.hypot(w.z()) - r
                    } else {
                        rho - r
                    }
                });
                let what = format!("radius {r}, {far} out, {step:e} off, ball {across}");
                check(standoff(&s, &c), off, noise, &what);
            }
        }
    }
    for angle in [1e-6_f64, 1e-3, 0.5, 1.5, FRAC_PI_2 - 1e-3, FRAC_PI_2 - 1e-6] {
        let cone = ConicalSurface::new(O, Z, angle).unwrap();
        let s = read(FaceSurface::Cone(cone), O);
        for wide in [1e-9, 1e-6, 1e-3, 1.0, 1e3] {
            // The angle is to the plane of the circle.
            let (sin, cos) = angle.sin_cos();
            let tall = wide * (sin / cos);
            if tall > 1e6 {
                continue;
            }
            for step in [0.0, 1e-9, 1e-8, 1e-6, 1e-4] {
                let c = circle(O + Z * tall, X, Y, wide, X * -step);
                let off = farthest(&c, |q| (q.x().hypot(q.y()) - wide) * sin);
                let what = format!("cone {angle}, radius {wide}, {step:e} off");
                // The last term: a step as long as the circle is no small one.
                let noise =
                    4e-14 * (tall + wide) + 2e-10 + if step < 0.1 * wide { 0.0 } else { LIMIT };
                check(standoff(&s, &c), off, noise, &what);
            }
        }
    }
}

/// A standoff is never below the true one, nor far above it where it is small.
fn check(got: f64, off: f64, noise: f64, what: &str) {
    assert!(got >= off, "{what}: {got:e} for {off:e}");
    let most = 4.0 * off + noise;
    assert!(got <= most || most >= LIMIT, "{what}: {got:e} for {off:e}");
}

/// The farthest of many points of a curve from a surface, by a distance that
/// loses no digits there.
fn farthest(c: &Curve, distance: impl Fn(Vec3) -> f64) -> f64 {
    (0..=4000)
        .map(|k| distance(c.jet(f64::from(k) / 1000.0).p).abs())
        .fold(0.0, f64::max)
}

#[test]
fn a_seam_moved_off_its_ring_is_seen_moved() {
    for big in [1.0, 1024.0, 1e5] {
        for power in 1..=9 {
            let gap = big / 10.0_f64.powi(power);
            for small in [big - gap, gap] {
                let torus = ToroidalSurface::new(O, big, small).unwrap();
                let torus = read(FaceSurface::Torus(torus), O);
                let hole = big - small;
                for step in [1e-9, 1e-8, 3e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3] {
                    for (name, seam) in seams(big, small, step) {
                        let off = farthest(&seam, |q| {
                            let rho = q.x().hypot(q.y());
                            match name {
                                "inner" => hole - rho,
                                "outer" => rho - (big + small),
                                _ => (q.x() - big).hypot(q.z()) - small,
                            }
                        });
                        let got = standoff(&torus, &seam);
                        let what = format!("{name} seam of ({big}, {small}), {step:e} off");
                        let small = step < 0.1 * small.min(hole);
                        let noise = 4e-13 * big + 2e-10 + if small { 0.0 } else { LIMIT };
                        check(got, off, noise, &what);
                    }
                }
            }
        }
    }
}
