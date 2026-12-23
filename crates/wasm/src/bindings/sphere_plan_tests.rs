//! Both batch envelopes on the AI CAD demo's sphere plans, step by step as
//! the demo's plan runner sends them (`batch_plan_support`). Tier: core —
//! every boolean writes the live session.
//!
//! The native root causes and oracles are in
//! `crates/operations/tests/regress_concentric_ball_shell.rs` (the bowl)
//! and `regress_sphere_jointed_elbow.rs` (the sphere-jointed
//! pipe elbow). Here each plan must build through `executeBatch` and
//! `executeBatchV2`, validate, mesh watertight, meet its closed form and
//! classify its probes.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use std::f64::consts::PI;

use serde_json::{Value, json};

use super::batch_plan_support::Plan;

/// `turned-bowl-0`: a ball of radius 50 hollowed by one of radius 47, then
/// opened above `z = 10` by a box.
#[test]
fn turned_bowl() {
    let ball = |r: f64, h: f64| PI * (2.0 * r.powi(3) / 3.0 + r * r * h - h.powi(3) / 3.0);
    for v2 in [false, true] {
        let mut plan = Plan::new(v2);
        let shell = plan.run(&[
            ("makeSphere", json!({"radius": 50})),
            ("makeSphere", json!({"radius": 47})),
            ("cut", json!({"solidA": "$0", "solidB": "$1"})),
        ]);
        plan.check(
            "hollow ball",
            &shell,
            4.0 / 3.0 * PI * (50f64.powi(3) - 47f64.powi(3)),
            1e-9,
            &[
                ([48.5, 0.0, 0.0], true),
                ([0.0, 0.0, -48.5], true),
                ([0.0, 0.0, 0.0], false),
                ([0.0, 0.0, 51.0], false),
            ],
        );
        let bowl = plan.run(&[
            ("makeBox", json!({"width": 120, "height": 120, "depth": 70})),
            ("translate", json!({"solid": "$3", "by": [-60, -60, 10]})),
            ("cut", json!({"solidA": "$2", "solidB": "$3"})),
        ]);
        plan.check(
            "bowl",
            &bowl,
            ball(50.0, 10.0) - ball(47.0, 10.0),
            1e-9,
            &[
                ([0.0, 0.0, -48.5], true),
                ([0.0, 48.0, 9.0], true),
                ([0.0, 48.0, 11.0], false),
                ([0.0, 0.0, 0.0], false),
            ],
        );
    }
}

/// The steps of a pipe elbow joined by a ball: pipes of radius `r` along
/// `+z` and `+x`, length 50, and the ball, fused in one call. Step indices
/// start at `base`.
fn sphere_elbow(base: usize, r: f64) -> Vec<(&'static str, Value)> {
    vec![
        ("makeCylinder", json!({"radius": r, "height": 50})),
        ("makeCylinder", json!({"radius": r, "height": 50})),
        (
            "rotate",
            json!({"solid": format!("${}", base + 1), "axis": "y", "degrees": 90}),
        ),
        ("makeSphere", json!({"radius": r})),
        (
            "fuseAll",
            json!({"solids": [format!("${base}"), format!("${}", base + 1), format!("${}", base + 3)]}),
        ),
    ]
}

/// `pipe-elbow-0`: the sphere-jointed elbow bored by the same shape at a
/// smaller radius. Two pipes less the quarter Steinmetz bicylinder they
/// share, plus the quarter ball outside both.
#[test]
fn sphere_jointed_pipe_elbow() {
    let elbow = |r: f64| 2.0 * PI * r * r * 50.0 - 4.0 * r.powi(3) / 3.0 + PI * r.powi(3) / 3.0;
    for v2 in [false, true] {
        let mut plan = Plan::new(v2);
        let mut steps = sphere_elbow(0, 12.5);
        steps.extend(sphere_elbow(5, 10.5));
        steps.push(("cut", json!({"solidA": "$4", "solidB": "$9"})));
        let part = plan.run(&steps);
        plan.check(
            "sphere elbow",
            &part,
            elbow(12.5) - elbow(10.5),
            1e-9,
            &[
                ([11.5, 0.0, 25.0], true),
                ([0.0, 0.0, 25.0], false),
                ([-8.0, -8.0, -1.0], true),
                ([-4.0, 0.0, -4.0], false),
            ],
        );
    }
}
