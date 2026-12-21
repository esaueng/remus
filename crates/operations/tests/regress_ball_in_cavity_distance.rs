//! Regression: the material distance between a box hollowed by a ball and a
//! ball floating in that cavity (brep-conformance
//! `booleans/sequences/separate-islands`).
//!
//! The boundary search refused the pair: a certified minimum needed complete
//! sphere pairs or straight-edged planar faces, and the hollow box mixes
//! planes with a reversed sphere. A ball inside a complete spherical cavity,
//! with nothing else of the hollow body inside the cavity's ball, is now
//! answered in closed form: the cavity's radius less the ball's reach from
//! its centre, witnessed on the wall and the ball along the line of centres.
//!
//! Every gap is held to that closed form, its witnesses to the two spheres
//! and their distance, in both orders, at three scales, near and far from the
//! origin. A ball crossing the cavity wall or sitting in the box's material
//! never gets a positive gap.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::distance::material_distance;
use remus_operations::primitives::{make_box, make_sphere};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

fn sphere_at(topo: &mut Topology, c: [f64; 3], r: f64) -> SolidId {
    let s = make_sphere(topo, r, 32).unwrap();
    transform_solid(topo, s, &Mat4::translation(c[0], c[1], c[2])).unwrap();
    s
}

/// A cube of side `w` at `lo`, hollowed by a ball of radius `cavity` at its
/// centre.
fn hollow_box(topo: &mut Topology, lo: [f64; 3], w: f64, cavity: f64) -> SolidId {
    let mut ctx = OperationContext::new();
    ctx.fallback = FallbackPolicy::ExactOnly;
    let bx = make_box(topo, w, w, w).unwrap();
    transform_solid(topo, bx, &Mat4::translation(lo[0], lo[1], lo[2])).unwrap();
    let c = [lo[0] + w / 2.0, lo[1] + w / 2.0, lo[2] + w / 2.0];
    let cav = sphere_at(topo, c, cavity);
    boolean_with_context(topo, BooleanOp::Cut, bx, cav, &ctx)
        .unwrap()
        .solid
}

fn p(v: [f64; 3]) -> Point3 {
    Point3::new(v[0], v[1], v[2])
}

/// The suite's rigid motions: none, and a turn about a skew axis with a
/// shift, so the box's planes and the spheres' poles leave the axes.
fn motions(s: f64) -> [Mat4; 2] {
    [
        Mat4::identity(),
        Mat4::translation(17.0 * s, -33.0 * s, 41.0 * s)
            * Mat4::rotation_z(0.7)
            * Mat4::rotation_y(-1.1)
            * Mat4::rotation_x(0.4),
    ]
}

#[test]
fn ball_in_cavity_gap_is_closed_form() {
    for s in [0.01, 1.0, 100.0] {
        for (lo, m) in [[0.0; 3], [-700.0 * s, 300.0 * s, 45.0 * s]]
            .into_iter()
            .flat_map(|lo| motions(s).map(|m| (lo, m)))
        {
            // (cavity fraction, ball fraction, offset fraction, turn), as the
            // suite draws them; the offset fraction 0 is concentric.
            for (cf, rf, ef, turn) in [
                (0.4, 0.2, 0.0, 0.0),
                (0.8, 0.7, 0.8, 1.0),
                (0.6, 0.45, 0.4, 4.0),
                (0.5, 0.3, 0.79, 2.5_f64),
            ] {
                let w = 11.0 * s;
                let c = [lo[0] + w / 2.0, lo[1] + w / 2.0, lo[2] + w / 2.0];
                let cavity = w / 2.0 * cf;
                let rad = cavity * rf;
                let e = (cavity - rad) * ef;
                let at = [c[0] + e * turn.cos(), c[1] + e * turn.sin(), c[2] + e * 0.3];
                let e = (e * e + (e * 0.3) * (e * 0.3)).sqrt();
                let want = cavity - e - rad;
                let what = format!("scale {s} at {lo:?} moved {m:?} {cf}/{rf}/{ef}");
                let mut topo = Topology::new();
                let hollow = hollow_box(&mut topo, lo, w, cavity);
                let ball = sphere_at(&mut topo, at, rad);
                transform_solid(&mut topo, hollow, &m).unwrap();
                transform_solid(&mut topo, ball, &m).unwrap();
                let (c, at) = (m.mul_point(p(c)), m.mul_point(p(at)));
                for (x, y, hollow_first) in [(hollow, ball, true), (ball, hollow, false)] {
                    let got = material_distance(&topo, x, y)
                        .unwrap_or_else(|err| panic!("{what}: {err}"));
                    assert!(
                        (got.distance - want).abs() <= 1e-12 * w,
                        "{what}: gap {} vs {want}",
                        got.distance
                    );
                    let (wall, on_ball) = if hollow_first {
                        (got.point_a, got.point_b)
                    } else {
                        (got.point_b, got.point_a)
                    };
                    assert!(((wall - c).length() - cavity).abs() <= 1e-12 * w, "{what}");
                    assert!(((on_ball - at).length() - rad).abs() <= 1e-12 * w, "{what}");
                    assert!(
                        ((wall - on_ball).length() - want).abs() <= 1e-12 * w,
                        "{what}: witnesses"
                    );
                }
            }
        }
    }
}

/// A ball through the cavity wall, or buried in the box's material, shares
/// material with the hollow box: never a positive gap.
#[test]
fn ball_meeting_the_material_has_no_gap() {
    for (at, r) in [
        ([7.0, 5.0, 5.0], 1.5),
        ([9.0, 9.0, 9.0], 0.8),
        ([1.0, 5.0, 5.0], 0.8),
    ] {
        for m in motions(1.0) {
            let mut topo = Topology::new();
            let hollow = hollow_box(&mut topo, [0.0; 3], 10.0, 3.0);
            let ball = sphere_at(&mut topo, at, r);
            transform_solid(&mut topo, hollow, &m).unwrap();
            transform_solid(&mut topo, ball, &m).unwrap();
            for (x, y) in [(hollow, ball), (ball, hollow)] {
                if let Ok(got) = material_distance(&topo, x, y) {
                    assert!(got.distance == 0.0, "ball at {at:?}: gap {}", got.distance);
                }
            }
        }
    }
}
