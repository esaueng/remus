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
//! When the box also has a side plane across the cone (`x = 1` on a radius-2
//! cone), the side plane's section splits the lateral, so the splitter
//! returns parts, but the closed ellipse round the apex was still left out
//! of them: the intersection kept the tip, `22.3651` where the closed form
//! gives `22.1608`, and was accepted as exact. A cone lateral whose parts
//! leave out a section across its parallels is now reported to the gate too.
//!
//! The oracles integrate disc slices over the cone's height (composite
//! Simpson), each slice's area in closed form, independently of the kernel.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::measure::{mass_properties, solid_volume};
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

/// Area of the disc of radius `rho` about the origin where `x <= a` and
/// `y >= b`, for `a > 0`, in closed form.
fn disc_corner_area(rho: f64, a: f64, b: f64) -> f64 {
    assert!(a > 0.0);
    let y0 = b.max(-rho);
    if y0 >= rho {
        return 0.0;
    }
    // ∫ √(ρ² − y²) dy.
    let f = |y: f64| {
        let y = y.clamp(-rho, rho);
        0.5 * y.mul_add(
            y.mul_add(-y, rho * rho).max(0.0).sqrt(),
            rho * rho * (y / rho).asin(),
        )
    };
    let g = |lo: f64, hi: f64| if hi > lo { f(hi) - f(lo) } else { 0.0 };
    // The width at height `y` is `min(a, w) + w`, `w = √(ρ² − y²)`; `min`
    // takes `a` where `|y| < c`.
    let c = a.mul_add(-a, rho * rho).max(0.0).sqrt();
    let flat = (c - y0.max(-c)).max(0.0) * a;
    let curved = g(y0.max(c), rho) + g(y0, (-c).min(rho));
    g(y0, rho) + flat + curved
}

/// The volume of the cone of base radius `r` and height `h` (base on
/// `z = 0`, apex on `+z`) where `x <= a` and `-y sin θ + z cos θ <= top
/// cos θ` (`0 <= θ < π/2`): the material a box keeps whose side is `x = a`
/// and whose top, tilted by `θ` about `x`, passes through the axis at `z =
/// top`. A level top (`θ = 0`) ends the integral at `z = top`, where the
/// slice area jumps.
fn cone_kept_by_corner(r: f64, h: f64, a: f64, theta: f64, top: f64) -> f64 {
    let (s, c) = theta.sin_cos();
    let level = theta == 0.0;
    let upper = if level { top.min(h) } else { h };
    let slice = |z: f64| {
        let b = if level {
            f64::NEG_INFINITY
        } else {
            (z - top) * c / s
        };
        disc_corner_area(r * (1.0 - z / h), a, b)
    };
    let steps = 200_000;
    let dz = upper / f64::from(steps);
    let mut sum = slice(0.0) + slice(upper);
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
    let measure = |topo: &mut Topology, solid: SolidId| solid_volume(topo, solid, 1e-3).unwrap();
    check_measured(build, cone, block, tip, what, &measure);
}

/// [`check`] with the result's volume read by `measure`.
fn check_measured(
    build: &dyn Fn(&mut Topology) -> (SolidId, SolidId),
    cone: f64,
    block: f64,
    tip: f64,
    what: &str,
    measure: &dyn Fn(&mut Topology, SolidId) -> f64,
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
                let got = measure(&mut topo, outcome.solid);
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

/// Scales and placements for the side-plane family: the scene is scaled
/// about the origin, then moved.
const SCENES: [(f64, [f64; 3]); 4] = [
    (1.0, [0.0; 3]),
    (0.1, [0.0; 3]),
    (10.0, [0.0; 3]),
    (1.0, [300.0, -200.0, 100.0]),
];

/// A radius-2, height-6 cone and a 20-unit box keeping `x <= a`, its top
/// tilted by `θ` about `x` through the axis at `z = top`, scaled and moved.
fn cone_and_cornered_box(
    topo: &mut Topology,
    a: f64,
    theta: f64,
    top: f64,
    (scale, off): (f64, [f64; 3]),
) -> (SolidId, SolidId) {
    let place = Mat4::translation(off[0], off[1], off[2]) * Mat4::scale(scale, scale, scale);
    let cone = make_cone(topo, 2.0, 0.0, 6.0).unwrap();
    transform_solid(topo, cone, &place).unwrap();
    let block = make_box(topo, 20.0, 20.0, 20.0).unwrap();
    let box_place = place
        * Mat4::translation(0.0, 0.0, top)
        * Mat4::rotation_x(theta)
        * Mat4::translation(a - 20.0, -10.0, -20.0);
    transform_solid(topo, block, &box_place).unwrap();
    (cone, block)
}

/// The volume of a result of [`cone_and_cornered_box`] in `scene`, read by
/// the kernel's mass properties after moving it back to the origin. A cone
/// face trimmed by a plane along its axis is read exactly there, but `1.6e-4`
/// low 300 units out, and `solid_volume` reads it `1.3e-3` low anywhere
/// (both measurement follow-ups; a fine display mesh agrees at both places).
fn mass(topo: &mut Topology, solid: SolidId, (_, off): (f64, [f64; 3])) -> f64 {
    transform_solid(topo, solid, &Mat4::translation(-off[0], -off[1], -off[2])).unwrap();
    mass_properties(topo, solid).unwrap().mass
}

/// A cone of radius 2 and height 6 under a 20-unit box whose top face,
/// tilted by `θ` about `x`, passes through the axis at `z = top`, and whose
/// side `x = a` crosses the cone: the side's section splits the lateral and
/// the top's closed ellipse round the apex must not be left out. The
/// intersection kept the tip (`22.3651` against `22.1608` for the reviewed
/// tilt of 20°, side `x = 1`, top `4.8`); every operation is now refused or
/// correct. At scales `0.1` to `10`, at the origin and far out.
#[test]
fn cone_tip_off_a_tilted_box_beside_its_side_plane() {
    let cone = PI * 4.0 * 6.0 / 3.0;
    // The reviewed case against its quoted closed form.
    let kept = cone_kept_by_corner(2.0, 6.0, 1.0, 20f64.to_radians(), 4.8);
    assert!((kept - 22.1608).abs() < 1e-4, "oracle {kept}");
    for degrees in [10.0_f64, 20.0, 30.0] {
        for a in [0.5, 1.0, 1.5] {
            for top in [4.8, 5.5] {
                let theta = degrees.to_radians();
                let common = cone_kept_by_corner(2.0, 6.0, a, theta, top);
                for scene in SCENES {
                    let build = move |topo: &mut Topology| {
                        cone_and_cornered_box(topo, a, theta, top, scene)
                    };
                    let k = scene.0.powi(3);
                    let what = format!(
                        "tilt {degrees}° side x = {a} top {top} scale {} off {:?}",
                        scene.0, scene.1
                    );
                    let measure =
                        move |topo: &mut Topology, solid: SolidId| mass(topo, solid, scene);
                    check_measured(
                        &build,
                        cone * k,
                        8000.0 * k,
                        (cone - common) * k,
                        &what,
                        &measure,
                    );
                }
            }
        }
    }
}

/// Controls the cone gate must leave alone, each built exact at its closed
/// form: the side plane alone across the cone (its top above the apex for
/// every tilt), whose section splits the lateral and leaves nothing out, and
/// a side plane clear of the cone under a level top, whose circle round the
/// apex is a parallel.
#[test]
fn cone_beside_a_side_plane_controls_stay_exact() {
    let cone = PI * 4.0 * 6.0 / 3.0;
    let mut cases = Vec::new();
    for degrees in [0.0_f64, 20.0] {
        for a in [0.5, 1.0, 1.5] {
            // The side plane alone: the intersection and the box less the cone.
            cases.push((degrees, a, 7.0, BooleanOp::Intersect, false));
            cases.push((degrees, a, 7.0, BooleanOp::Cut, true));
        }
    }
    for op in [BooleanOp::Fuse, BooleanOp::Intersect, BooleanOp::Cut] {
        cases.push((0.0, 2.5, 4.8, op, false));
    }
    cases.push((0.0, 2.5, 4.8, BooleanOp::Cut, true));
    for (degrees, a, top, op, swap) in cases {
        let theta = f64::to_radians(degrees);
        let common = cone_kept_by_corner(2.0, 6.0, a, theta, top);
        for scene in SCENES {
            let k = scene.0.powi(3);
            let want = k * match (op, swap) {
                (BooleanOp::Fuse, _) => cone + 8000.0 - common,
                (BooleanOp::Intersect, _) => common,
                (BooleanOp::Cut, false) => cone - common,
                (BooleanOp::Cut, true) => 8000.0 - common,
            };
            let what = format!(
                "tilt {degrees}° side x = {a} top {top} scale {} off {:?}: {op:?} (swapped: {swap})",
                scene.0, scene.1
            );
            let mut topo = Topology::new();
            let (c, b) = cone_and_cornered_box(&mut topo, a, theta, top, scene);
            let (x, y) = if swap { (b, c) } else { (c, b) };
            let outcome = boolean_with_context(&mut topo, op, x, y, &context())
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            assert!(matches!(outcome.quality, BooleanQuality::Exact), "{what}");
            let report = validate_solid(&topo, outcome.solid).unwrap();
            assert!(
                report.is_valid(),
                "{what}: invalid B-rep {:?}",
                report.issues
            );
            let got = mass(&mut topo, outcome.solid, scene);
            assert!(
                (got - want).abs() <= 1e-6 * want,
                "{what}: volume {got} against {want}"
            );
        }
    }
}
