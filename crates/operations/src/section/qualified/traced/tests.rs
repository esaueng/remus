//! The trace against the recognisers, on bodies both read.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_topology::Topology;

use super::super::{Cut, FaceSurface, Point3, SolidId, Vec3};
use super::{Body, Rims};
use crate::OperationsError;
use crate::boolean::{BooleanOp, boolean};
use crate::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
use crate::transform::transform_solid;

const OFFSETS: [f64; 9] = [1e-12, 1e-10, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2];

/// A half space's block, its face through `at` square to the turned z axis.
fn beyond(topo: &mut Topology, turn: Mat4, at: Vec3) -> SolidId {
    let block = make_box(topo, 40., 40., 20.).unwrap();
    let place =
        Mat4::translation(at.x(), at.y(), at.z()) * turn * Mat4::translation(-20., -20., 0.);
    transform_solid(topo, block, &place).unwrap();
    block
}

/// Both readings of a plane agree, or one refuses. Returns whether the trace
/// answered.
fn agree(topo: &Topology, solid: SolidId, at: Point3, n: Vec3) -> bool {
    let cut = Cut::new(at, n).unwrap();
    let traced = match cut.traced_area(topo, solid) {
        Ok(area) => area,
        Err(OperationsError::Unsupported { .. }) => return false,
        Err(e) => panic!("{e}"),
    };
    if let Ok(area) = cut.recognised_area(topo, solid) {
        assert!(
            (traced - area).abs() <= 1e-9 * area.max(1.),
            "{at:?} {n:?}: {traced} against {area}"
        );
    }
    true
}

/// A wall or a ball ending on an oblique rim, with planes beside that rim:
/// the whole curve is on the face on one side, and off it on the other.
#[test]
fn whole_curves_beside_an_oblique_rim() {
    let turn = Mat4::rotation_z(0.6) * Mat4::rotation_x(0.4) * Mat4::rotation_y(0.3);
    let n = turn.mul_point(Point3::new(0., 0., 1.)) - Point3::new(0., 0., 0.);
    let at = Vec3::new(0.1, -0.2, 1.1);
    for kind in 0..3 {
        let mut topo = Topology::new();
        let blank = match kind {
            0 => make_cylinder(&mut topo, 2., 6.),
            1 => make_cone(&mut topo, 2.5, 1.5, 6.),
            _ => make_sphere(&mut topo, 3., 32),
        }
        .unwrap();
        if kind < 2 {
            transform_solid(&mut topo, blank, &Mat4::translation(0., 0., -3.)).unwrap();
        }
        let tool = beyond(&mut topo, turn, at);
        let solid = boolean(&mut topo, BooleanOp::Cut, blank, tool).unwrap();
        let rim = Point3::new(at.x(), at.y(), at.z());
        for offset in OFFSETS {
            // Beyond the rim there is nothing, however near it lies.
            let past = Cut::new(rim + n * offset, n).unwrap();
            if let Ok(area) = past.traced_area(&topo, solid) {
                assert!(area == 0., "{kind} {offset}: {area}");
            } else {
                // A cone or a ball could go on past its rim to close there.
                assert!(kind > 0 || offset < 1e-6, "{kind} {offset}");
            }
            let near = Cut::new(rim - n * offset, n).unwrap();
            if let Ok(area) = near.traced_area(&topo, solid) {
                assert!(area > 6., "{kind} {offset}: {area}");
            }
            agree(&topo, solid, rim - n * offset, n);
        }
    }
}

#[test]
fn the_trace_and_the_recognisers_agree() {
    let mut answered = 0;
    let mut total = 0;
    for kind in 0..6 {
        let mut topo = Topology::new();
        let t = &mut topo;
        let solid = match kind {
            0 => make_box(t, 3., 2., 4.),
            1 => make_cylinder(t, 1.5, 4.),
            2 => make_cone(t, 2., 0., 4.),
            3 => make_cone(t, 2., 1., 4.),
            4 => make_sphere(t, 2.5, 32),
            _ => {
                let block = make_box(t, 4., 4., 4.).unwrap();
                let bore = make_cylinder(t, 0.8, 9.).unwrap();
                transform_solid(t, bore, &Mat4::translation(1.7, 2.1, -2.)).unwrap();
                boolean(t, BooleanOp::Cut, block, bore)
            }
        }
        .unwrap();
        for i in 0..60 {
            let a = f64::from(i);
            let n = Vec3::new((1.7 * a).sin(), (2.3 * a).cos(), (0.9 * a + 0.4).sin());
            let at = Point3::new(
                0.9 + (3.1 * a).sin(),
                0.8 + (1.3 * a).cos(),
                1.6 + 1.5 * (0.7 * a).sin(),
            );
            total += 1;
            answered += usize::from(agree(&topo, solid, at, n));
        }
    }
    assert!(answered * 100 >= total * 95, "{answered} of {total}");
}

/// Points over a drilled, dented cylinder's carriers are placed on its
/// patches as its implicit description places them.
#[test]
fn membership_by_the_nearest_boundary_point() {
    let mut topo = Topology::new();
    let t = &mut topo;
    let mut solid = make_cylinder(t, 2., 6.).unwrap();
    let ball = make_sphere(t, 1.1, 32).unwrap();
    transform_solid(t, ball, &Mat4::translation(1.9, 0.3, 1.7)).unwrap();
    let bore = make_cylinder(t, 0.6, 8.).unwrap();
    let across = Mat4::translation(0.2, 4., 4.3) * Mat4::rotation_x(1.6);
    transform_solid(t, bore, &across).unwrap();
    for tool in [ball, bore] {
        solid = boolean(t, BooleanOp::Cut, solid, tool).unwrap();
    }
    let a = across.mul_point(Point3::new(0., 0., 0.));
    let axis = across.mul_point(Point3::new(0., 0., 1.)) - a;
    let bored = |p: Point3| (p - a).cross(axis).length() - 0.6;
    let dent = |p: Point3| (p - Point3::new(1.9, 0.3, 1.7)).length() - 1.1;
    let blank = |p: Point3| (p.x().hypot(p.y()) - 2.).max(-p.z()).max(p.z() - 6.);
    let cut = Cut::new(Point3::new(0., 0., 3.), Vec3::new(0.3, 0.2, 1.)).unwrap();
    let body = Body::read(&cut, &topo, solid).unwrap();
    let (mut asked, mut decided) = (0, 0);
    for (index, patch) in body.patches.iter().enumerate() {
        let rims = Rims::new(&body, index).unwrap();
        for i in 0..400 {
            let i = f64::from(i);
            let (u, x) = (2.399_963 * i, (i + 0.5) / 400.);
            let p = match &*patch.surface {
                FaceSurface::Cylinder(s) => {
                    let v = if s.radius() > 1. {
                        9. * x - 1.5
                    } else {
                        8. * x
                    };
                    remus_math::traits::ParametricSurface::evaluate(s, u, v)
                }
                FaceSurface::Sphere(s) => {
                    remus_math::traits::ParametricSurface::evaluate(s, u, (2. * x - 1.).asin())
                }
                FaceSurface::Plane { d, normal } => {
                    let r = 2.6 * x.sqrt();
                    Point3::new(r * u.cos(), r * u.sin(), d * normal.z())
                }
                FaceSurface::Cone(_) | FaceSurface::Torus(_) | FaceSurface::Nurbs(_) => {
                    panic!("no such face")
                }
            };
            // Outside every tool and inside the blank, its own carrier apart.
            let level = [blank(p), -bored(p), -dent(p)]
                .into_iter()
                .filter(|level| level.abs() > 1e-9)
                .fold(f64::NEG_INFINITY, f64::max);
            asked += 1;
            if let Some(inside) = rims.contains(p) {
                decided += 1;
                assert_eq!(inside, level < 0., "{} {p:?}", patch.surface.type_tag());
            }
        }
    }
    assert!(decided * 100 >= asked * 97, "{decided} of {asked}");
}

/// `∫ f` over `[0, π/2]` for a smooth `f`.
fn quarter(f: impl Fn(f64) -> f64) -> f64 {
    let half = std::f64::consts::FRAC_PI_4;
    remus_math::quadrature::gauss_legendre_points(20)
        .iter()
        .map(|node| half * node.w * f(half * (1. + node.x)))
        .sum()
}

/// Cuts from just inside a tangency to well inside, along each carrier's own
/// normal there. The depth is exact in `f64`, and so is the truth in terms of
/// it: an area is that, to the last digits a caller is promised, or refused.
#[test]
fn cuts_barely_inside_a_tangency_are_exact_or_refused() {
    let z = Vec3::new(0., 0., 1.);
    let x = Vec3::new(1., 0., 0.);
    let at = |v: Vec3, h: f64| Point3::new(v.x() * h, v.y() * h, v.z() * h);
    // A circle's half chord at a depth below its top.
    let half = |r: f64, d: f64| (d * (2. * r - d)).sqrt();
    let mut lost = Vec::new();
    let mut outlines = 0;
    for size in [1., 1e-3, 1e5] {
        let (big, r) = (6. * size, 2. * size);
        let mut topo = Topology::new();
        let t = &mut topo;
        let ring = make_torus(t, big, r, 32).unwrap();
        let ball = make_sphere(t, r, 32).unwrap();
        let rod = make_cylinder(t, r, big).unwrap();
        let cone = make_cone(t, big, r, big).unwrap();
        // All but a rod: its apex lies 1e5 heights away.
        let slim = big * 1e-5;
        let taper = make_cone(t, big, big - slim, big).unwrap();
        for exponent in 2..52 {
            let step = r * 0.5_f64.powi(exponent);
            let depth = |top: f64| top - (top - step);
            // The outer equator, where the depth left is also the area's.
            let d = depth(big + r);
            // 2∫2√((ρ-h)(ρ+h)) dz with sin(v/2) = √(d/2r) sin t.
            let k = d / (2. * r);
            let outer = quarter(|t| {
                let s = k.sqrt() * t.sin();
                let cos = 1. - 2. * s * s;
                let y = (d * t.cos().powi(2) * (2. * (big + r) - d - 2. * r * s * s)).sqrt();
                let dv = 2. * k.sqrt() * t.cos() / (1. - s * s).sqrt();
                4. * y * r * cos * dv
            });
            let e = depth(r);
            let f = depth(big);
            // Clear of the slant wall: its rim at z = 0 is cut by a hyperbola.
            let slope = (big - r) / big;
            let hyperbola = quarter(|t| {
                // Height w over the base, ρ = big - slope w, ρ² ≥ (big - f)².
                let top = f / slope;
                let w = top * t.cos().powi(2);
                let gap = f - slope * w;
                2. * (gap * (2. * big - f - slope * w)).sqrt() * 2. * top * t.sin() * t.cos()
            });
            // The taper's wall leans too little to leave the plane.
            let k = (big - (big - slim)) / big;
            let open = quarter(|t| {
                let z = big * t.sin();
                let gap = f - k * z;
                2. * (gap * (2. * big - f - k * z)).sqrt() * big * t.cos()
            });
            let pi = std::f64::consts::PI;
            // How far a point of a cut lies from the true curve in the plane,
            // from the curve's equation written in its depth.
            let near = |name: &str, q: Point3| -> f64 {
                let (y, z) = (q.y(), q.z());
                let steep = |g: f64, dy: f64, dz: f64| g.abs() / dy.hypot(dz);
                let wall = |k: f64| {
                    let (a, b) = (f - k * z, 2. * big - f - k * z);
                    let flat = z.min(big - z).abs();
                    steep(y * y - a * b, 2. * y, k * (a + b)).min(flat)
                };
                match name {
                    "ring, side" => {
                        let h = big + r - d;
                        let a = y * y / (h.hypot(y) + h) - d;
                        steep(
                            2. * r * a + a * a + z * z,
                            2. * (r + a) * y / h.hypot(y),
                            2. * z,
                        )
                    }
                    "ring, top" => ((q.x().hypot(y) - big).abs() - half(r, e)).abs(),
                    "ball" => (q.x().hypot(y) - half(r, e)).abs(),
                    "rod" => (y.abs() - half(r, e)).abs().min(z.min(big - z).abs()),
                    "cone" => wall(slope),
                    _ => wall(k),
                }
            };
            for (name, solid, n, h, truth) in [
                ("taper", taper, x, big - step, open),
                ("ring, side", ring, x, big + r - step, outer),
                ("ring, top", ring, z, r - step, 4. * pi * big * half(r, e)),
                ("ball", ball, z, r - step, pi * e * (2. * r - e)),
                ("rod", rod, x, r - step, 2. * big * half(r, e)),
                ("cone", cone, x, big - step, hyperbola),
            ] {
                if name == "taper" && f < 2. * slim {
                    continue;
                }
                let cut = Cut::new(at(n, h), n).unwrap();
                for tolerance in [1e-3 * size, 1e-7 * size, 1e-9 * size] {
                    // A long run at a fine deflection says no more.
                    if tolerance * 1e6 < half(r, e) {
                        continue;
                    }
                    let Ok(pieces) = cut.traced_curves(t, solid, tolerance) else {
                        continue;
                    };
                    outlines += 1;
                    for q in pieces.iter().flatten() {
                        let off = near(name, *q);
                        assert!(
                            off <= tolerance,
                            "{name} {size} 2^-{exponent}: {off:e} past {tolerance:e}"
                        );
                    }
                }
                match cut.traced_area(t, solid) {
                    Ok(area) => {
                        let off = (area - truth).abs() / truth;
                        assert!(off <= 1e-7, "{name} {size} 2^-{exponent}: {off:e} off");
                    }
                    // The taper's far apex leaves its wall that much less sure.
                    Err(OperationsError::Unsupported { .. })
                        if exponent < if name == "taper" { 8 } else { 12 } =>
                    {
                        lost.push((name, size, exponent));
                    }
                    Err(OperationsError::Unsupported { .. }) => {}
                    Err(e) => panic!("{e}"),
                }
            }
        }
    }
    assert!(lost.is_empty(), "{lost:?}");
    assert!(outlines > 300, "{outlines}");
}

/// Tiny balls and frustums moved far along the cutting plane. The depth of
/// the cut is untouched, but the circles' own points round to the places the
/// coordinates leave: an area past the last digits promised is refused.
#[test]
fn whole_circles_far_along_the_plane_are_exact_or_refused() {
    let pi = std::f64::consts::PI;
    let z = Vec3::new(0., 0., 1.);
    let mut answered = 0;
    for (out, r) in [(5e5, 1. / 256.), (4e6, 1. / 256.), (4e6, 1e-3), (1e4, 1e-3)] {
        for i in 0..24 {
            let i = f64::from(i);
            let (sin, cos) = (1.7 * i).sin_cos();
            let mut topo = Topology::new();
            let t = &mut topo;
            let ball = make_sphere(t, r, 32).unwrap();
            let cone = make_cone(t, 2. * r, r, 2. * r).unwrap();
            let h = r * (0.05 + 0.035 * i);
            let at = Point3::new((out + i) * cos, (out + i) * sin, h);
            for (solid, truth) in [
                (ball, pi * (r - h) * (r + h)),
                (cone, pi * (2. * r - 0.5 * h).powi(2)),
            ] {
                let place = Mat4::translation(at.x(), at.y(), 0.);
                transform_solid(t, solid, &place).unwrap();
                match Cut::new(at, z).unwrap().traced_area(t, solid) {
                    Ok(area) => {
                        answered += 1;
                        let off = (area / truth - 1.).abs();
                        assert!(off <= 1e-7, "{out:e} {r:e} {i}: {off:e} off");
                    }
                    Err(OperationsError::Unsupported { .. }) => {
                        assert!(out > 1e6 || h > 0.5 * r, "{out:e} {r:e} {i}");
                    }
                    Err(e) => panic!("{e}"),
                }
            }
        }
    }
    assert!(answered >= 72, "{answered}");
}
