//! A drill whose end cap reaches a little way into the bar it crosses.
//!
//! The end cap cuts a lens a few hundredths of a unit across off the bar's
//! wall (conformance `crossing-cylinders-8fe651f3acdd470e`). The boolean lost
//! the lens and bounded the bar's wall by the drill's own end rim, which runs
//! 0.018 off that wall. The result was closed, manifold and passed every
//! check, and the cut came out 0.09 too large. A result whose lines and
//! circles leave the faces they bound is refused now, so each boolean here is
//! right or refused, never closed over a missing face.
//!
//! The overlap is integrated independently: over the bar's disc, the length
//! of each line along the bar inside the drill and between its ends.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{PI, TAU};

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::measure::mass_properties;
use remus_operations::primitives::make_cylinder;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;

const BAR: f64 = 5.660_586_579_401_595_5;
const DRILL: f64 = 5.949_168_582_838_243;
const LENGTH: f64 = 30.0;

/// The drill's frame: where its first end's centre lies, its axis, and the
/// two directions across it.
fn frame(back: f64) -> (Point3, [Vec3; 3]) {
    let axis = Vec3::new(
        0.526_175_175_622_127_3,
        -0.326_535_243_939_613_2,
        -0.785_184_321_687_793_8,
    );
    let x = Vec3::new(0.0, -0.923_337_600_513_050_1, 0.383_989_160_626_706_6);
    let from = Point3::new(
        -2.838_153_795_717_066,
        10.495_971_657_141_283,
        11.906_059_768_077_657,
    );
    (from - axis * back, [x, axis.cross(x), axis])
}

/// The volume both cylinders hold, by 400 rings of 1600 lines.
fn overlap(back: f64) -> f64 {
    let (origin, [.., axis]) = frame(back);
    let (rings, spokes) = (400, 1600);
    let half = 0.5 * LENGTH;
    let mut sum = 0.0;
    for i in 0..rings {
        // Gauss points of each ring, so the disc's rim costs no accuracy.
        for side in [-1.0, 1.0] {
            let ring = BAR / f64::from(rings);
            let r = ring * (f64::from(i) + 0.5 + side * 0.5 / 3.0_f64.sqrt());
            for j in 0..spokes {
                let turn = TAU * (f64::from(j) + 0.5) / f64::from(spokes);
                let q = Point3::new(r * turn.cos(), r * turn.sin(), 0.0) - origin;
                // The line's points inside the drill's wall, then between its
                // ends and the bar's.
                let along = q.dot(axis);
                let a = axis.z().mul_add(-axis.z(), 1.0);
                let b = along.mul_add(-axis.z(), q.z());
                let c = along.mul_add(-along, q.dot(q)) - DRILL * DRILL;
                let root = b.mul_add(b, -a * c);
                if root <= 0.0 {
                    continue;
                }
                let root = root.sqrt();
                let ends = [-along / axis.z(), (LENGTH - along) / axis.z()];
                let low = ((-b - root) / a).max(-half).max(ends[0].min(ends[1]));
                let high = ((-b + root) / a).min(half).min(ends[0].max(ends[1]));
                if high > low {
                    sum += (high - low) * r * 0.5 * ring * TAU / f64::from(spokes);
                }
            }
        }
    }
    sum
}

#[test]
fn a_drill_whose_end_cap_grazes_the_bar_is_cut_right_or_refused() {
    let (bar, drill) = (PI * BAR * BAR * LENGTH, PI * DRILL * DRILL * LENGTH);
    for step in -8..=8 {
        // How far the drill is pulled back along its axis.
        let back = 0.004 * f64::from(step);
        let shared = overlap(back);
        for op in [BooleanOp::Cut, BooleanOp::Fuse, BooleanOp::Intersect] {
            let mut topo = Topology::new();
            let a = make_cylinder(&mut topo, BAR, LENGTH).unwrap();
            transform_solid(&mut topo, a, &Mat4::translation(0.0, 0.0, -0.5 * LENGTH)).unwrap();
            let b = make_cylinder(&mut topo, DRILL, LENGTH).unwrap();
            let (o, [x, y, z]) = frame(back);
            let place = Mat4([
                [x.x(), y.x(), z.x(), o.x()],
                [x.y(), y.y(), z.y(), o.y()],
                [x.z(), y.z(), z.z(), o.z()],
                [0.0, 0.0, 0.0, 1.0],
            ]);
            transform_solid(&mut topo, b, &place).unwrap();
            let exact = OperationContext::default().with_fallback(FallbackPolicy::ExactOnly);
            let Ok(result) = boolean_with_context(&mut topo, op, a, b, &exact) else {
                continue;
            };
            let got = mass_properties(&topo, result.solid).unwrap().mass;
            let want = match op {
                BooleanOp::Cut => bar - shared,
                BooleanOp::Fuse => bar + drill - shared,
                BooleanOp::Intersect => shared,
            };
            assert!(
                (got - want).abs() < 2e-3,
                "{op:?} at {back}: {got}, not {want}"
            );
        }
    }
}
