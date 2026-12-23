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

/// Review of #2828: far from the origin the gap follows the ball's own
/// offset from the cavity's centre, however small beside the coordinates
/// (it once fell back to +x when the offset was under the rounding band,
/// so a ball 5e-4 off at 1e10 read 4.0005 for 3.9995, and 0.05 off at
/// 1e12 was 0.1 out).
#[test]
fn far_ball_in_cavity_gap_follows_its_offset() {
    for x0 in [1e10, 1e12] {
        for off in [
            [-5e-4, 0.0, 0.0],
            [5e-4, 0.0, 0.0],
            [-0.05, 0.0, 0.0],
            [0.0, 0.03, -0.04],
        ] {
            let what = format!("cavity at x = {x0}, ball offset {off:?}");
            let mut topo = Topology::new();
            let hollow = hollow_box(&mut topo, [0.0, -10.0, -10.0], 20.0, 6.0);
            let ball = sphere_at(&mut topo, [10.0 + off[0], off[1], off[2]], 2.0);
            let shift = Mat4::translation(x0 - 10.0, 0.0, 0.0);
            transform_solid(&mut topo, hollow, &shift).unwrap();
            transform_solid(&mut topo, ball, &shift).unwrap();
            let reach = off[0].hypot(off[1]).hypot(off[2]);
            let want = 6.0 - reach - 2.0;
            // A few units in the last place of the coordinates.
            let tol = 8.0 * f64::EPSILON * x0;
            let c = Point3::new(x0, 0.0, 0.0);
            for (x, y, hollow_first) in [(hollow, ball, true), (ball, hollow, false)] {
                let got =
                    material_distance(&topo, x, y).unwrap_or_else(|err| panic!("{what}: {err}"));
                assert!(
                    (got.distance - want).abs() <= tol,
                    "{what}: gap {} vs {want}",
                    got.distance
                );
                let wall = if hollow_first {
                    got.point_a
                } else {
                    got.point_b
                };
                // The wall witness lies on the side the ball is offset to.
                let side = (wall - c).dot(remus_math::vec::Vec3::new(off[0], off[1], off[2]));
                assert!(side > 0.0, "{what}: wall witness {wall:?} on the far side");
            }
        }
    }
}

/// Re-check of #2828: a ball offset from the cavity's centre by a subnormal
/// distance. The reciprocal of the offset's length overflowed, the witness
/// direction became NaN and the pair was refused; the gap is the cavity's
/// radius less the ball's, along the offset (or any line).
#[test]
fn ball_off_centre_by_a_subnormal_offset_has_its_gap() {
    for off in [1e-310, -1e-310, 5e-324, 0.0] {
        let mut topo = Topology::new();
        let hollow = hollow_box(&mut topo, [-10.0; 3], 20.0, 5.0);
        let ball = sphere_at(&mut topo, [off, 0.0, 0.0], 2.0);
        for (x, y) in [(hollow, ball), (ball, hollow)] {
            let got = material_distance(&topo, x, y)
                .unwrap_or_else(|err| panic!("offset {off:e}: {err}"));
            assert!(
                (got.distance - 3.0).abs() <= 1e-12,
                "offset {off:e}: gap {}",
                got.distance
            );
            assert!(
                got.point_a.x().is_finite() && got.point_b.x().is_finite(),
                "offset {off:e}: witnesses"
            );
        }
    }
}

/// Review of #2828: a ball in the cavity of a hollow ball that itself floats
/// in the block's cavity, the block's cavity listed first. The block's
/// cavity holds the hollow ball too, so it is passed over, and the ball is
/// read in its own cavity (the scan once stopped at the first cavity). A
/// ball through the hollow ball's wall still gets no gap.
#[test]
fn ball_in_a_nested_cavity_gap_is_closed_form() {
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;
    let mut ctx = OperationContext::new();
    ctx.fallback = FallbackPolicy::ExactOnly;
    for s in [0.01, 1.0, 100.0] {
        let mut topo = Topology::new();
        let block = hollow_box(&mut topo, [0.0; 3], 20.0 * s, 8.0 * s);
        let outer = sphere_at(&mut topo, [10.0 * s; 3], 5.0 * s);
        let void = sphere_at(&mut topo, [10.0 * s; 3], 3.0 * s);
        let shell_ball = boolean_with_context(&mut topo, BooleanOp::Cut, outer, void, &ctx)
            .unwrap()
            .solid;
        let block_data = topo.solid(block).unwrap().clone();
        let ball_data = topo.solid(shell_ball).unwrap().clone();
        assert_eq!(block_data.inner_shells().len(), 1);
        assert_eq!(ball_data.inner_shells().len(), 1);
        let mut faces = topo
            .shell(block_data.outer_shell())
            .unwrap()
            .faces()
            .to_vec();
        faces.extend_from_slice(topo.shell(ball_data.outer_shell()).unwrap().faces());
        let shell = topo.add_shell(Shell::new(faces).unwrap());
        let inner = vec![block_data.inner_shells()[0], ball_data.inner_shells()[0]];
        let hollow = topo.add_solid(Solid::new(shell, inner));
        let at = [10.4 * s, 10.3 * s, 10.0 * s];
        let ball = sphere_at(&mut topo, at, 1.5 * s);
        let want = 3.0 * s - 0.5 * s - 1.5 * s;
        // A ball through the hollow ball's outer wall shares its material:
        // never a positive gap.
        let across = sphere_at(&mut topo, [14.5 * s, 10.0 * s, 10.0 * s], 1.0 * s);
        for (x, y) in [(hollow, across), (across, hollow)] {
            if let Ok(got) = material_distance(&topo, x, y) {
                assert!(got.distance == 0.0, "scale {s}: gap {}", got.distance);
            }
        }
        for (x, y) in [(hollow, ball), (ball, hollow)] {
            let got =
                material_distance(&topo, x, y).unwrap_or_else(|err| panic!("scale {s}: {err}"));
            assert!(
                (got.distance - want).abs() <= 1e-12 * s,
                "scale {s}: gap {} vs {want}",
                got.distance
            );
        }
    }
}
