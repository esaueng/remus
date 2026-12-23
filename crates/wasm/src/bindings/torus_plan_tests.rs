//! Both batch envelopes on the AI CAD demo's torus handle plans, step by
//! step as the demo's plan runner sends them (`batch_plan_support`). Tier:
//! core — every boolean writes the live session.
//!
//! The native root causes and oracles are in
//! `crates/operations/tests/regress_torus_handle_dip.rs` (a ring dipping
//! into a lid or a box top) and `regress_torus_bend_elbow.rs` (a pipe bend's
//! legs on its end discs). Here each plan must build through
//! `executeBatch` and `executeBatchV2`, validate, mesh watertight, meet its
//! independent volume and classify its probes. A torus trimmed by a fitted
//! plane section measures about `1e-5` of its volume high (the fitted
//! curve), so those volumes are held to `5e-5`.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use std::f64::consts::PI;

use serde_json::{Value, json};

use super::batch_plan_support::Plan;

/// The lid (radius 40, height 6) and a standing torus (15, 4) at height
/// `z`: steps 0–3.
fn lid_and_ring(z: f64) -> Vec<(&'static str, Value)> {
    vec![
        ("makeCylinder", json!({"radius": 40, "height": 6})),
        ("makeTorus", json!({"majorRadius": 15, "minorRadius": 4})),
        ("rotate", json!({"solid": "$1", "axis": "x", "degrees": 90})),
        ("translate", json!({"solid": "$1", "by": [0, 0, z]})),
    ]
}

/// The part of the torus (`big`, `small`) beyond a plane parallel to its
/// axis at distance `d ≥ 0` from its centre (as in
/// `regress_torus_handle_dip.rs`), by Simpson's rule over the tube angle.
fn tube_beyond_plane(big: f64, small: f64, d: f64) -> f64 {
    let lo = ((d - big) / small).clamp(-1.0, 1.0).asin();
    let span = PI / 2.0 - lo;
    let n = 2000;
    let h = 1.0 / f64::from(n);
    let f = |w: f64| {
        let t = (span * w).mul_add(w, lo);
        let rho = small.mul_add(t.sin(), big);
        8.0 * rho * small * small * t.cos().powi(2) * (d / rho).min(1.0).acos() * span * w
    };
    let mut sum = f(0.0) + f(1.0);
    for i in 1..n {
        sum += f64::from(if i % 2 == 1 { 4 } else { 2 }) * f(h * f64::from(i));
    }
    sum * h / 3.0
}

const TORUS: f64 = 2.0 * PI * PI * 15.0 * 16.0;
const LID: f64 = PI * 1600.0 * 6.0;
const LIP: f64 = PI * 36.0 * 36.0 * 4.0;

/// `join-handle-loop-2`: a whole ring dipping 3 into the lid top, then the
/// lip fused below (the demo rounds the joint between, which the fillet
/// engine refuses; not covered here).
#[test]
fn ring_handle_on_a_lid() {
    for v2 in [false, true] {
        let mut plan = Plan::new(v2);
        let mut steps = lid_and_ring(22.0);
        steps.push(("fuse", json!({"solidA": "$0", "solidB": "$1"})));
        let top = plan.run(&steps);
        let volume = LID + TORUS - tube_beyond_plane(15.0, 4.0, 16.0);
        plan.check(
            "lid and ring",
            &top,
            volume,
            5e-5,
            &[
                ([0.0, 0.0, 5.0], true),
                ([0.0, 0.0, 37.0], true),
                ([0.0, 0.0, 22.0], false),
            ],
        );
        let part = plan.run(&[
            ("makeCylinder", json!({"radius": 36, "height": 4})),
            ("translate", json!({"solid": "$5", "by": [0, 0, -4]})),
            ("fuse", json!({"solidA": "$4", "solidB": "$5"})),
        ]);
        plan.check(
            "with lip",
            &part,
            volume + LIP,
            5e-5,
            &[([0.0, 0.0, -2.0], true)],
        );
    }
}

/// `join-handle-loop-0` and `-1`: the ring's lower half cut away by a box
/// (an arch standing on its two meridian ends), resting on the lid top or
/// sunk 1 into it, then fused, and the lip fused below.
#[test]
fn arch_handles_on_a_lid() {
    for v2 in [false, true] {
        for (z, sunk) in [
            (6.0, 0.0),
            (
                5.0,
                tube_beyond_plane(15.0, 4.0, 0.0) - tube_beyond_plane(15.0, 4.0, 1.0),
            ),
        ] {
            let mut plan = Plan::new(v2);
            let mut steps = lid_and_ring(z);
            steps.extend([
                ("makeBox", json!({"width": 60, "height": 20, "depth": 25})),
                (
                    "translate",
                    json!({"solid": "$4", "by": [-30, -10, z - 25.0]}),
                ),
                ("cut", json!({"solidA": "$1", "solidB": "$4"})),
                ("fuse", json!({"solidA": "$0", "solidB": "$6"})),
            ]);
            let top = plan.run(&steps);
            let volume = LID + TORUS / 2.0 - sunk;
            plan.check(
                &format!("arch at {z}"),
                &top,
                volume,
                5e-5,
                &[
                    ([0.0, 0.0, z + 15.0], true),
                    ([15.0, 0.0, 6.5], true),
                    ([0.0, 0.0, 7.0], false),
                ],
            );
            let part = plan.run(&[
                ("makeCylinder", json!({"radius": 36, "height": 4})),
                ("translate", json!({"solid": "$8", "by": [0, 0, -4]})),
                ("fuse", json!({"solidA": "$7", "solidB": "$8"})),
            ]);
            plan.check(
                "with lip",
                &part,
                volume + LIP,
                5e-5,
                &[([0.0, 0.0, -2.0], true)],
            );
        }
    }
}

/// `join-box-handle-1`: a box with every edge rounded (R4) and a ring
/// handle dipping 6 into its top (the demo then rounds the joint, which the
/// fillet engine refuses; not covered here).
#[test]
fn ring_handle_on_a_rounded_box() {
    for v2 in [false, true] {
        let mut plan = Plan::new(v2);
        let block = plan.run(&[
            ("makeBox", json!({"width": 80, "height": 50, "depth": 40})),
            ("translate", json!({"solid": "$0", "by": [-40, -25, 0]})),
            ("solidEdges", json!({"solid": "$0"})),
            ("fillet", json!({"solid": "$0", "edges": "$2", "radius": 4})),
        ]);
        let cell = plan.call("massProperties", &json!({"solid": block}));
        let rounded = cell["ok"]["volume"].as_f64().unwrap();
        // The box shrunk by the radius, swept by a ball of that radius: the
        // core, a slab on each face, a quarter cylinder on each edge and an
        // eighth ball at each corner.
        let r = 4.0;
        let (a, b, c) = (80.0 - 2.0 * r, 50.0 - 2.0 * r, 40.0 - 2.0 * r);
        let expected = a * b * c
            + 2.0 * r * (a * b + b * c + a * c)
            + PI * r * r * (a + b + c)
            + 4.0 / 3.0 * PI * r.powi(3);
        assert!(
            (rounded - expected).abs() < 1e-9 * expected,
            "v2={v2}: {rounded} vs {expected}"
        );
        // The ring (14, 4) centred 12 above the top: its part below the top
        // lies beyond a plane 12 from its centre.
        let part = plan.run(&[
            ("makeTorus", json!({"majorRadius": 14, "minorRadius": 4})),
            ("rotate", json!({"solid": "$4", "axis": "x", "degrees": 90})),
            ("translate", json!({"solid": "$4", "by": [0, 0, 52]})),
            ("fuse", json!({"solidA": "$3", "solidB": "$4"})),
        ]);
        let ring = 2.0 * PI * PI * 14.0 * 16.0;
        plan.check(
            "rounded box and ring",
            &part,
            rounded + ring - tube_beyond_plane(14.0, 4.0, 12.0),
            5e-5,
            &[
                ([0.0, 0.0, 39.0], true),
                ([0.0, 0.0, 41.0], true),
                ([0.0, 0.0, 52.0], false),
            ],
        );
    }
}

/// `pipe-elbow-1`: a quarter-torus bend with straight legs on its end discs,
/// fused in one call; then the demo's bore, whose legs reach 1 into its
/// bend and graze the bend's tube, which the kernel refuses.
#[test]
fn torus_bend_pipe_elbow() {
    for v2 in [false, true] {
        let mut plan = Plan::new(v2);
        let outer = plan.run(&[
            ("makeTorus", json!({"majorRadius": 40, "minorRadius": 12.5})),
            ("makeBox", json!({"width": 60, "height": 60, "depth": 40})),
            ("translate", json!({"solid": "$1", "by": [0, 0, -20]})),
            ("intersect", json!({"solidA": "$0", "solidB": "$1"})),
            ("makeCylinder", json!({"radius": 12.5, "height": 20})),
            (
                "rotate",
                json!({"solid": "$4", "axis": "x", "degrees": -90}),
            ),
            ("translate", json!({"solid": "$4", "by": [40, -20, 0]})),
            ("makeCylinder", json!({"radius": 12.5, "height": 20})),
            ("rotate", json!({"solid": "$7", "axis": "y", "degrees": 90})),
            ("translate", json!({"solid": "$7", "by": [-20, 40, 0]})),
            ("fuseAll", json!({"solids": ["$3", "$4", "$7"]})),
        ]);
        let volume = PI * PI * 40.0 * 12.5 * 12.5 / 2.0 + 2.0 * PI * 12.5 * 12.5 * 20.0;
        let probes = [
            ([40.0, -10.0, 11.5], true),
            ([28.3, 28.3, 0.0], true),
            ([15.0, 15.0, 0.0], false),
        ];
        plan.check("torus elbow", &outer, volume, 1e-9, &probes);
        plan.run(&[
            ("makeTorus", json!({"majorRadius": 40, "minorRadius": 10.5})),
            ("makeBox", json!({"width": 60, "height": 60, "depth": 40})),
            ("translate", json!({"solid": "$12", "by": [0, 0, -20]})),
            ("intersect", json!({"solidA": "$11", "solidB": "$12"})),
            ("makeCylinder", json!({"radius": 10.5, "height": 22})),
            (
                "rotate",
                json!({"solid": "$15", "axis": "x", "degrees": -90}),
            ),
            ("translate", json!({"solid": "$15", "by": [40, -21, 0]})),
        ]);
        let (bend, leg) = (
            plan.results[14]["ok"].clone(),
            plan.results[15]["ok"].clone(),
        );
        let refused = plan.call("fuseAll", &json!({"solids": [bend, leg]}));
        assert!(refused.get("ok").is_none(), "v2={v2}: {refused}");
        // The refusal leaves the session as it was.
        plan.check("torus elbow after refusal", &outer, volume, 1e-9, &probes);
        let bend_volume = PI * PI * 40.0 * 10.5 * 10.5 / 2.0;
        plan.check("bore bend after refusal", &bend, bend_volume, 1e-9, &[]);
        let leg_volume = PI * 10.5 * 10.5 * 22.0;
        plan.check("bore leg after refusal", &leg, leg_volume, 1e-9, &[]);
    }
}
