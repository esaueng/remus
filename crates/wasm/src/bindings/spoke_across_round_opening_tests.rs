//! Both batch qualifications of the AI fan-guard plan: a plate with a round
//! opening, a hub, two rings and two crossed spokes fused in one call, then
//! four corner holes (`pattern-fan-guard-0`). Tier: core — the boolean
//! writes the live session.
//!
//! The spokes' straight sections across the plate's faces were traced as a
//! closed loop inside the face though they cross the opening's circle, and
//! the fuse was refused. The native root cause, variants and oracle are in
//! `crates/operations/tests/regress_spoke_across_round_opening.rs`.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use std::collections::BTreeMap;
use std::f64::consts::PI;

use serde_json::{Value, json};

use crate::kernel::RemusKernel;

/// The plan as the AI wrote it.
const PLAN: &str = r#"{"steps": [{"id": "plate", "op": "makeBox", "args": {"width": 40, "height": 40, "depth": 2}}, {"op": "translate", "args": {"solid": "plate", "by": [-20, -20, 0]}}, {"id": "open", "op": "makeCylinder", "args": {"radius": 18, "height": 6}}, {"op": "translate", "args": {"solid": "open", "by": [0, 0, -2]}}, {"id": "frame", "op": "cut", "args": {"solidA": "plate", "solidB": "open"}}, {"id": "hub", "op": "makeCylinder", "args": {"radius": 4.5, "height": 2}}, {"id": "r1o", "op": "makeCylinder", "args": {"radius": 9, "height": 2}}, {"id": "r1i", "op": "makeCylinder", "args": {"radius": 7.5, "height": 6}}, {"op": "translate", "args": {"solid": "r1i", "by": [0, 0, -2]}}, {"id": "ring1", "op": "cut", "args": {"solidA": "r1o", "solidB": "r1i"}}, {"id": "r2o", "op": "makeCylinder", "args": {"radius": 14, "height": 2}}, {"id": "r2i", "op": "makeCylinder", "args": {"radius": 12.5, "height": 6}}, {"op": "translate", "args": {"solid": "r2i", "by": [0, 0, -2]}}, {"id": "ring2", "op": "cut", "args": {"solidA": "r2o", "solidB": "r2i"}}, {"id": "sa", "op": "makeBox", "args": {"width": 37, "height": 1.5, "depth": 2}}, {"op": "translate", "args": {"solid": "sa", "by": [-18.5, -0.75, 0]}}, {"id": "sb", "op": "makeBox", "args": {"width": 1.5, "height": 37, "depth": 2}}, {"op": "translate", "args": {"solid": "sb", "by": [-0.75, -18.5, 0]}}, {"id": "body", "op": "fuseAll", "args": {"solids": ["frame", "hub", "ring1", "ring2", "sa", "sb"]}}, {"id": "h1", "op": "makeCylinder", "args": {"radius": 1.6, "height": 6}}, {"op": "translate", "args": {"solid": "h1", "by": [16, 16, -2]}}, {"id": "h2", "op": "makeCylinder", "args": {"radius": 1.6, "height": 6}}, {"op": "translate", "args": {"solid": "h2", "by": [-16, 16, -2]}}, {"id": "h3", "op": "makeCylinder", "args": {"radius": 1.6, "height": 6}}, {"op": "translate", "args": {"solid": "h3", "by": [16, -16, -2]}}, {"id": "h4", "op": "makeCylinder", "args": {"radius": 1.6, "height": 6}}, {"op": "translate", "args": {"solid": "h4", "by": [-16, -16, -2]}}, {"id": "holes", "op": "fuseAll", "args": {"solids": ["h1", "h2", "h3", "h4"]}}, {"id": "part", "op": "cut", "args": {"solidA": "body", "solidB": "holes"}}], "result": "part"}"#;

/// The frame, hub, rings and the spokes' stretches between them, less four
/// `R1.6` holes, all 2 thick.
fn expected_volume() -> f64 {
    let band = |r: f64| {
        let f = |y: f64| y * r.mul_add(r, -y * y).sqrt() + r * r * (y / r).asin();
        f(0.75) - f(-0.75)
    };
    let cross = |r: f64| 2.0f64.mul_add(band(r), -2.25);
    let area = 1600.0 - PI * 324.0
        + PI * 4.5 * 4.5
        + PI * (81.0 - 56.25)
        + PI * (196.0 - 156.25)
        + cross(18.0)
        - cross(14.0)
        + cross(12.5)
        - cross(9.0)
        + cross(7.5)
        - cross(4.5);
    2.0 * (area - 4.0 * PI * 1.6 * 1.6)
}

const PROBES: [([f64; 3], &str); 7] = [
    ([0.0, 0.0, 1.0], "inside"),
    ([16.0, 0.0, 1.0], "inside"),
    ([0.0, -10.0, 1.0], "inside"),
    ([19.0, 19.0, 1.0], "inside"),
    ([10.0, 10.0, 1.0], "outside"),
    ([16.0, 16.0, 1.0], "outside"),
    ([6.0, 2.0, 1.0], "outside"),
];

/// Replays an AI plan's steps one batch call each, through `executeBatch`
/// or `executeBatchV2`, substituting each step's named results into later
/// arguments. Returns the result's handle, or the failing step and its cell.
fn replay(kernel: &mut RemusKernel, v2: bool, steps: &Value, result: &str) -> Result<u32, String> {
    fn bind(value: &Value, ids: &BTreeMap<String, Value>) -> Value {
        match value {
            Value::String(name) => ids.get(name).cloned().unwrap_or_else(|| value.clone()),
            Value::Array(items) => Value::Array(items.iter().map(|v| bind(v, ids)).collect()),
            Value::Object(map) => {
                Value::Object(map.iter().map(|(k, v)| (k.clone(), bind(v, ids))).collect())
            }
            _ => value.clone(),
        }
    }
    let mut ids = BTreeMap::new();
    for (i, step) in steps.as_array().unwrap().iter().enumerate() {
        let request = json!([{"op": step["op"], "args": bind(&step["args"], &ids)}]).to_string();
        let response = if v2 {
            kernel.execute_batch_v2(&request)
        } else {
            kernel.execute_batch(&request)
        };
        let cells: Vec<Value> = serde_json::from_str(&response).unwrap();
        let Some(ok) = cells[0].get("ok") else {
            return Err(format!("step {} {}: {}", i + 1, step["op"], cells[0]));
        };
        if let Some(id) = step["id"].as_str() {
            ids.insert(id.to_string(), ok.clone());
        }
    }
    Ok(u32::try_from(ids[result].as_u64().unwrap()).unwrap())
}

/// One query cell through the same batch route.
fn query(kernel: &mut RemusKernel, v2: bool, op: &str, args: &Value) -> Value {
    let request = json!([{"op": op, "args": args}]).to_string();
    let response = if v2 {
        kernel.execute_batch_v2(&request)
    } else {
        kernel.execute_batch(&request)
    };
    let cells: Vec<Value> = serde_json::from_str(&response).unwrap();
    cells[0]["ok"].clone()
}

#[test]
fn fan_guard_builds_through_both_batches() {
    let plan: Value = serde_json::from_str(PLAN).unwrap();
    for v2 in [false, true] {
        let mut kernel = RemusKernel::new();
        let part = replay(
            &mut kernel,
            v2,
            &plan["steps"],
            plan["result"].as_str().unwrap(),
        )
        .unwrap_or_else(|e| panic!("v2={v2}: {e}"));
        let solid = json!(part);
        assert_eq!(
            query(&mut kernel, v2, "validateSolid", &json!({"solid": solid})),
            0,
            "v2={v2}: validation"
        );
        let volume = query(
            &mut kernel,
            v2,
            "volume",
            &json!({"solid": solid, "deflection": 0.01}),
        )
        .as_f64()
        .unwrap();
        let expected = expected_volume();
        assert!(
            (volume - expected).abs() <= 1e-9 * expected,
            "v2={v2}: volume {volume} against {expected}"
        );
        for (p, want) in PROBES {
            let got = query(
                &mut kernel,
                v2,
                "classifyPoint",
                &json!({"solid": solid, "x": p[0], "y": p[1], "z": p[2]}),
            );
            assert_eq!(got, want, "v2={v2}: probe {p:?}");
        }
    }
}
