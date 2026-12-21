//! A pointed cone whose tip a tilted box face cuts off (the conformance
//! suite's `constructions/cone`, seed 1, case `64aa0ace35a250e4`).
//!
//! The box face meets the cone in one closed ellipse round the apex. The face
//! splitter returned no partition of the cone lateral for it (the wire
//! builder threw a loop away), and the builder kept the whole lateral and
//! classified it by one point: the intersection came back as the whole cone,
//! `34.19` where the closed form gives `30.59`, its display mesh enclosing
//! `15.43`. Such a lateral is now reported to the exact-only gate, so these
//! operations are refused until the splitter cuts a closed section round a
//! cone's apex; a result that is built must match the closed form. A ball
//! resting in a pointed cone touches it along a parallel, a circle about the
//! axis that divides nothing: its union and intersection stay exact.
//!
//! The oracle integrates disc segments over the cone's height (composite
//! Simpson), independently of the kernel.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cone, make_sphere};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

fn context() -> OperationContext {
    let mut context = OperationContext::new();
    context.fallback = FallbackPolicy::ExactOnly;
    context.with_touching_results(true)
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0].mul_add(b[0], a[1].mul_add(b[1], a[2] * b[2]))
}

/// The volume of the cone of base radius `r` and height `h` (base on
/// `z = 0`, apex on `+z`) where `n · p > d`, `n` a unit vector.
fn cone_beyond(r: f64, h: f64, n: [f64; 3], d: f64) -> f64 {
    let m = n[0].hypot(n[1]);
    assert!(m > 1e-6, "the plane is not tilted off the axis");
    let slice = |z: f64| {
        let rho = r * (1.0 - z / h);
        let t = n[2].mul_add(-z, d) / m;
        if t >= rho {
            0.0
        } else if t <= -rho {
            PI * rho * rho
        } else {
            (rho * rho).mul_add((t / rho).acos(), -t * t.mul_add(-t, rho * rho).sqrt())
        }
    };
    let steps = 200_000;
    let dz = h / f64::from(steps);
    let mut sum = slice(0.0) + slice(h);
    for i in 1..steps {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += w * slice(f64::from(i) * dz);
    }
    sum * dz / 3.0
}

/// The placement with columns `x`, `y`, `z` and `origin`.
fn frame(origin: [f64; 3], x: [f64; 3], y: [f64; 3], z: [f64; 3]) -> Mat4 {
    Mat4([
        [x[0], y[0], z[0], origin[0]],
        [x[1], y[1], z[1], origin[1]],
        [x[2], y[2], z[2], origin[2]],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

/// Each operation is refused with the operands untouched, or built valid at
/// its closed-form volume `(a ∪ b, a ∩ b, a ∖ b, b ∖ a)`.
fn check(
    build: &dyn Fn(&mut Topology) -> (SolidId, SolidId),
    cone: f64,
    block: f64,
    tip: f64,
    what: &str,
) {
    let common = cone - tip;
    let cases = [
        (BooleanOp::Fuse, false, cone + block - common),
        (BooleanOp::Intersect, false, common),
        (BooleanOp::Cut, false, tip),
        (BooleanOp::Cut, true, block - common),
    ];
    for (op, swap, want) in cases {
        let what = format!("{what}: {op:?} (swapped: {swap})");
        let mut topo = Topology::new();
        let (a, b) = build(&mut topo);
        let (a, b) = if swap { (b, a) } else { (a, b) };
        match boolean_with_context(&mut topo, op, a, b, &context()) {
            Ok(outcome) => {
                assert!(matches!(outcome.quality, BooleanQuality::Exact), "{what}");
                let report = validate_solid(&topo, outcome.solid).unwrap();
                assert!(
                    report.is_valid(),
                    "{what}: invalid B-rep {:?}",
                    report.issues
                );
                let got = solid_volume(&topo, outcome.solid, 1e-3).unwrap();
                assert!(
                    (got - want).abs() <= 1e-6 * want,
                    "{what}: volume {got} against {want}"
                );
            }
            Err(OperationsError::ExactOnlyUnattainable { .. }) => {
                // The operands are left as they were.
                for (solid, volume) in [
                    (a, if swap { block } else { cone }),
                    (b, if swap { cone } else { block }),
                ] {
                    let got = solid_volume(&topo, solid, 1e-3).unwrap();
                    assert!(
                        (got - volume).abs() <= 1e-6 * volume,
                        "{what}: operand changed"
                    );
                }
            }
            Err(e) => panic!("{what}: unexpected error {e}"),
        }
    }
}

/// The suite's case: the box's `z = 0` face cuts the tip off a cone it
/// otherwise holds.
#[test]
fn suite_case_cone_tip_off_a_tilted_box() {
    let (r, h) = (2.293_376_041_578_137_7, 6.208_207_635_146_829);
    let cone_frame = (
        [
            -2.932_617_374_252_463,
            -2.008_095_257_911_793,
            0.581_335_189_021_275_6,
        ],
        [
            -0.150_651_550_271_118_18,
            0.987_785_726_905_956_8,
            -0.039_792_814_951_685_57,
        ],
        [
            -0.255_379_519_431_672_2,
            6.938_893_903_907_228e-18,
            0.966_840_887_144_750_5,
        ],
        [
            0.955_031_628_510_677_7,
            0.155_818_348_473_054_8,
            0.252_260_244_238_708_3,
        ],
    );
    let box_frame = (
        [
            -4.222_860_228_068_909,
            3.080_258_574_251_432_3,
            -0.337_044_112_164_028_13,
        ],
        [
            0.951_310_413_118_505,
            -0.202_843_218_588_861_76,
            -0.232_084_309_174_081_85,
        ],
        [0.0, -0.752_947_253_750_637_9, 0.658_080_871_222_81],
        [
            -0.308_234_485_241_835_9,
            -0.626_039_185_468_357,
            -0.716_286_563_021_963,
        ],
    );
    let size = 9.173_504_166_312_55;
    // The box's `z = 0` face in the cone's frame: the tip lies where the
    // box's own `z` is negative.
    let (o, x, y, z) = cone_frame;
    let (ob, _, _, zb) = box_frame;
    let n = [-dot(x, zb), -dot(y, zb), -dot(z, zb)];
    let d = -dot([ob[0] - o[0], ob[1] - o[1], ob[2] - o[2]], zb);
    let tip = cone_beyond(r, h, n, d);
    assert!((tip - 3.602_3).abs() < 1e-3, "oracle tip {tip}");
    let build = |topo: &mut Topology| {
        let cone = make_cone(topo, r, 0.0, h).unwrap();
        transform_solid(topo, cone, &frame(o, x, y, z)).unwrap();
        let block = make_box(topo, size, size, size).unwrap();
        let (ob, xb, yb, zb) = box_frame;
        transform_solid(topo, block, &frame(ob, xb, yb, zb)).unwrap();
        (cone, block)
    };
    check(
        &build,
        PI * r * r * h / 3.0,
        size.powi(3),
        tip,
        "suite case",
    );
}

/// A cone of radius 2 and height 6 under a 20-unit box whose top face,
/// tilted by `θ` about `x`, passes through the axis at `z = top`.
#[test]
fn cone_tip_off_a_box_tilted_about_its_axis() {
    let (r, h) = (2.0, 6.0);
    for degrees in [0.0_f64, 10.0, 20.0, 45.0] {
        for top in [4.8, 5.5] {
            let theta = degrees.to_radians();
            // Outside the box: `−y sin θ + z cos θ > top cos θ`.
            let (s, c) = theta.sin_cos();
            let tip = if degrees == 0.0 {
                let rho = r * (1.0 - top / h);
                PI * rho * rho * (h - top) / 3.0
            } else {
                cone_beyond(r, h, [0.0, -s, c], top * c)
            };
            let build = move |topo: &mut Topology| {
                let cone = make_cone(topo, r, 0.0, h).unwrap();
                let block = make_box(topo, 20.0, 20.0, 20.0).unwrap();
                let place = Mat4::translation(0.0, 0.0, top)
                    * Mat4::rotation_x(theta)
                    * Mat4::translation(-10.0, -10.0, -20.0);
                transform_solid(topo, block, &place).unwrap();
                (cone, block)
            };
            let what = format!("tilt {degrees}° top {top}");
            check(&build, PI * r * r * h / 3.0, 8000.0, tip, &what);
        }
    }
}

/// A ball inscribed in a pointed cone (the suite's `solid-inside-solid`,
/// seed 1, case `317fd1c2fbc7c4c3`), touching the lateral along one parallel:
/// the union is the cone and the intersection the ball, both exact. (Balls
/// 30 and 40 in a cone ten times the suite's are refused on an unresolved
/// equator overlap, before and after the cone gate, and are left out.)
#[test]
fn ball_resting_in_a_pointed_cone_stays_exact() {
    let (r, h): (f64, f64) = (14.042_888_509_413_13, 13.954_040_453_759_59);
    let sin = r / r.hypot(h);
    let suite_ball = 2.996_412_407_161_325;
    for (scale, ball) in [
        (0.1, suite_ball),
        (0.1, 1.0),
        (0.1, 4.0),
        (1.0, suite_ball),
        (1.0, 1.0),
        (1.0, 4.0),
        (10.0, 1.0),
    ] {
        let (r, h, ball) = (r * scale, h * scale, ball * scale);
        let centre = ball / sin;
        assert!(centre + ball < h, "the ball fits under the base");
        let cone_volume = PI * r * r * h / 3.0;
        let ball_volume = 4.0 / 3.0 * PI * ball.powi(3);
        for (op, swap, want) in [
            (BooleanOp::Fuse, false, cone_volume),
            (BooleanOp::Intersect, false, ball_volume),
            (BooleanOp::Intersect, true, ball_volume),
        ] {
            let what = format!("scale {scale} ball {ball}: {op:?} (swapped: {swap})");
            let mut topo = Topology::new();
            // Apex at the origin, base on `z = h`.
            let cone = make_cone(&mut topo, 0.0, r, h).unwrap();
            let sphere = make_sphere(&mut topo, ball, 32).unwrap();
            transform_solid(&mut topo, sphere, &Mat4::translation(0.0, 0.0, centre)).unwrap();
            let (a, b) = if swap { (sphere, cone) } else { (cone, sphere) };
            let outcome = boolean_with_context(&mut topo, op, a, b, &context())
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert!(matches!(outcome.quality, BooleanQuality::Exact), "{what}");
            let report = validate_solid(&topo, outcome.solid).unwrap();
            assert!(
                report.is_valid(),
                "{what}: invalid B-rep {:?}",
                report.issues
            );
            let got = solid_volume(&topo, outcome.solid, 1e-3).unwrap();
            assert!(
                (got - want).abs() <= 1e-6 * want,
                "{what}: volume {got} against {want}"
            );
        }
    }
}
