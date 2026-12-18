//! Both batch envelopes on the AI CAD demo's sphere plans, step by step as
//! the demo's plan runner sends them (`batch_plan_support`). Tier: core —
//! every boolean writes the live session.
//!
//! The native root causes and oracles are in
//! `crates/operations/tests/regress_concentric_ball_shell.rs` (the bowl's
//! hollow ball). Here each plan must build through `executeBatch` and
//! `executeBatchV2`, validate, mesh watertight, meet its closed form and
//! classify its probes.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use std::f64::consts::PI;

use serde_json::json;

use super::batch_plan_support::Plan;

/// `turned-bowl-0`'s first steps: a ball of radius 50 hollowed by one of
/// radius 47.
#[test]
fn hollow_ball() {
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
    }
}
