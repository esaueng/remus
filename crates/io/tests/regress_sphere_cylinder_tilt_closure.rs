//! A tilted cylinder through a sphere, as a consumer's combination matrix
//! builds it, fuses, cuts and intersects exactly again (#2374).
//!
//! The operands are the arena documents the consumer captured: a sphere of
//! radius 73.5 at (25.5, -1.5, 0) and a cylinder grown to radius 7, its
//! axis tilted 20 and 10 degrees, from (0, 0, 58), 64.1 long, or 69.1 with
//! its free cap offset by 5. Its lower cap lies inside the sphere and its
//! upper cap outside, so the wall crosses the sphere in one closed loop.
//!
//! Since #2339 a marched loop closes on the step that passes its seed. Here
//! that step stopped 9.3e-5 short of the seed after 0.499 steps, and the
//! fit, which can only split spans, could not qualify the sliver span left
//! at the seed: all four booleans were refused with
//! `exact_only_unattainable`. The marcher now drops a last sample that
//! close to its seed.
//!
//! The volumes are checked against closed forms: the sphere's, the
//! cylinder's, and the part of the cylinder inside the sphere integrated
//! independently over the cylinder's cross-section.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;
use std::path::Path;

use remus_io::arena_io::deserialize_solids;
use remus_math::surfaces::{CylindricalSurface, SphericalSurface};
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::solid_volume;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;
use remus_topology::validation::validate_shell_closed;

/// The captured sphere and cylinder, with the cylinder's span along its
/// axis from its origin.
struct Pair {
    topo: Topology,
    sphere: SolidId,
    cylinder: SolidId,
    ball: SphericalSurface,
    wall: CylindricalSurface,
    span: (f64, f64),
}

fn load(file: &str) -> Pair {
    let bytes = std::fs::read(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data")
            .join(file),
    )
    .unwrap();
    let mut topo = Topology::new();
    let solids = deserialize_solids(&bytes, &mut topo).unwrap();
    let [sphere, cylinder] = solids[..] else {
        panic!(
            "expected the sphere and the cylinder, got {} solids",
            solids.len()
        );
    };
    let mut ball = None;
    for face in solid_faces(&topo, sphere).unwrap() {
        if let FaceSurface::Sphere(s) = topo.face(face).unwrap().surface() {
            ball = Some(s.clone());
        }
    }
    let mut wall = None;
    for face in solid_faces(&topo, cylinder).unwrap() {
        if let FaceSurface::Cylinder(c) = topo.face(face).unwrap().surface() {
            wall = Some(c.clone());
        }
    }
    let (ball, wall) = (ball.unwrap(), wall.unwrap());
    // The caps' circles: every vertex of the cylinder lies on one of them.
    let mut span = (f64::INFINITY, f64::NEG_INFINITY);
    for face in solid_faces(&topo, cylinder).unwrap() {
        let wire = topo.wire(topo.face(face).unwrap().outer_wire()).unwrap();
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge()).unwrap();
            for v in [edge.start(), edge.end()] {
                let t = (topo.vertex(v).unwrap().point() - wall.origin()).dot(wall.axis());
                span = (span.0.min(t), span.1.max(t));
            }
        }
    }
    Pair {
        topo,
        sphere,
        cylinder,
        ball,
        wall,
        span,
    }
}

/// Length of the line `q + t·axis`, `t` in `span`, inside the ball.
fn chord_inside(ball: &SphericalSurface, q: Point3, axis: Vec3, span: (f64, f64)) -> f64 {
    let w = q - ball.center();
    let b = w.dot(axis);
    let disc = b.mul_add(b, -(w.dot(w) - ball.radius() * ball.radius()));
    if disc <= 0.0 {
        return 0.0;
    }
    let root = disc.sqrt();
    let (lo, hi) = ((-b - root).max(span.0), (-b + root).min(span.1));
    (hi - lo).max(0.0)
}

/// Volume of the cylinder inside the sphere: the chord inside the ball of
/// each axis-parallel line, integrated over the cross-section disk by
/// Simpson's rule in the radius and the periodic trapezoid rule round it.
fn cylinder_inside_sphere(pair: &Pair) -> f64 {
    let (wall, ball) = (&pair.wall, &pair.ball);
    let (x, y, r) = (wall.x_axis(), wall.y_axis(), wall.radius());
    let (radial, around) = (400_u32, 512_u32);
    let mut total = 0.0;
    for i in 0..=radial {
        let rho = r * f64::from(i) / f64::from(radial);
        let weight = if i == 0 || i == radial {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        let mut ring = 0.0;
        for j in 0..around {
            let theta = 2.0 * PI * f64::from(j) / f64::from(around);
            let offset = x * (rho * theta.cos()) + y * (rho * theta.sin());
            ring += chord_inside(ball, wall.origin() + offset, wall.axis(), pair.span);
        }
        total += weight * rho * ring * (2.0 * PI / f64::from(around));
    }
    total * r / (3.0 * f64::from(radial))
}

/// Run `op` on a fresh copy of the captured pair and check the result:
/// valid, one closed shell, of volume `expected` to 2e-7 (the kernel measures
/// the sphere's part to about 5e-8).
fn check(file: &str, op: BooleanOp, expected: impl Fn(f64, f64, f64) -> f64) {
    let mut pair = load(file);
    let sphere = 4.0 / 3.0 * PI * pair.ball.radius().powi(3);
    let cylinder = PI * pair.wall.radius().powi(2) * (pair.span.1 - pair.span.0);
    let inside = cylinder_inside_sphere(&pair);
    let want = expected(sphere, cylinder, inside);

    // `boolean` runs exact-only: success is an exact result.
    let result = boolean(&mut pair.topo, op, pair.sphere, pair.cylinder)
        .unwrap_or_else(|e| panic!("{file} {op:?}: refused: {e}"));
    let report = validate_solid(&pair.topo, result).unwrap();
    assert!(report.is_valid(), "{file} {op:?}: {report:?}");
    let solid = pair.topo.solid(result).unwrap();
    assert!(solid.inner_shells().is_empty(), "{file} {op:?}: a cavity");
    let shell = pair.topo.shell(solid.outer_shell()).unwrap();
    assert!(
        validate_shell_closed(shell, &pair.topo).is_ok(),
        "{file} {op:?}: an open shell"
    );
    let got = solid_volume(&pair.topo, result, 1e-6).unwrap();
    assert!(
        (got - want).abs() <= 2e-7 * want,
        "{file} {op:?}: volume {got}, expected {want}"
    );
}

const GROWN: &str = "sphere_cylinder_tilt_grown.bin";
const CAP_OFFSET: &str = "sphere_cylinder_tilt_cap_offset.bin";

#[test]
fn grown_tilted_cylinder_fuses_with_sphere() {
    check(GROWN, BooleanOp::Fuse, |s, c, i| s + c - i);
}

#[test]
fn grown_tilted_cylinder_cuts_sphere() {
    check(GROWN, BooleanOp::Cut, |s, _, i| s - i);
}

#[test]
fn grown_tilted_cylinder_intersects_sphere() {
    check(GROWN, BooleanOp::Intersect, |_, _, i| i);
}

#[test]
fn cap_offset_tilted_cylinder_fuses_with_sphere() {
    check(CAP_OFFSET, BooleanOp::Fuse, |s, c, i| s + c - i);
}

#[test]
fn cap_offset_tilted_cylinder_cuts_and_intersects_sphere() {
    check(CAP_OFFSET, BooleanOp::Cut, |s, _, i| s - i);
    check(CAP_OFFSET, BooleanOp::Intersect, |_, _, i| i);
}

/// The cap-offset cylinder's span is the grown one's lengthened by the
/// offset, and the part inside the sphere is the same.
#[test]
fn cap_offset_lengthens_only_the_outside_part() {
    let grown = load(GROWN);
    let offset = load(CAP_OFFSET);
    assert!((grown.span.0 - offset.span.0).abs() < 1e-9);
    assert!(((offset.span.1 - offset.span.0) - (grown.span.1 - grown.span.0) - 5.0).abs() < 1e-9);
    let (a, b) = (
        cylinder_inside_sphere(&grown),
        cylinder_inside_sphere(&offset),
    );
    assert!((a - b).abs() <= 1e-9 * a, "{a} vs {b}");
}
