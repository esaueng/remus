//! Both batch qualifications of the AI battery-holder plan: two cradles,
//! each an `R7.5` cylinder with a block on its upper half and an `R2` pin
//! along its axis, fused in one call and cut from a box (`box-battery-0`).
//! Tier: core — the boolean writes the live session.
//!
//! The pin's circle on a cradle's split end face went to the wrong half by
//! box alone, the other half was never cut, and the fuse was refused. The
//! native root cause, variants and oracle are in
//! `crates/operations/tests/regress_pin_through_split_end_face.rs`.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use std::collections::BTreeMap;
use std::f64::consts::PI;

use serde_json::{Value, json};

use crate::kernel::RemusKernel;

/// The plan as the AI wrote it.
const PLAN: &str = r#"{"steps": [{"id": "body", "op": "makeBox", "args": {"width": 34, "height": 58, "depth": 16}}, {"id": "c1", "op": "makeCylinder", "args": {"radius": 7.5, "height": 50}}, {"op": "rotate", "args": {"solid": "c1", "axis": "x", "degrees": -90}}, {"op": "translate", "args": {"solid": "c1", "by": [9, 4, 9]}}, {"id": "c2", "op": "makeCylinder", "args": {"radius": 7.5, "height": 50}}, {"op": "rotate", "args": {"solid": "c2", "axis": "x", "degrees": -90}}, {"op": "translate", "args": {"solid": "c2", "by": [25, 4, 9]}}, {"id": "s1", "op": "makeBox", "args": {"width": 13, "height": 50, "depth": 10}}, {"op": "translate", "args": {"solid": "s1", "by": [2.5, 4, 9]}}, {"id": "s2", "op": "makeBox", "args": {"width": 13, "height": 50, "depth": 10}}, {"op": "translate", "args": {"solid": "s2", "by": [18.5, 4, 9]}}, {"id": "h1", "op": "makeCylinder", "args": {"radius": 2, "height": 70}}, {"op": "rotate", "args": {"solid": "h1", "axis": "x", "degrees": -90}}, {"op": "translate", "args": {"solid": "h1", "by": [9, -6, 9]}}, {"id": "h2", "op": "makeCylinder", "args": {"radius": 2, "height": 70}}, {"op": "rotate", "args": {"solid": "h2", "axis": "x", "degrees": -90}}, {"op": "translate", "args": {"solid": "h2", "by": [25, -6, 9]}}, {"id": "tools", "op": "fuseAll", "args": {"solids": ["c1", "c2", "s1", "s2", "h1", "h2"]}}, {"id": "part", "op": "cut", "args": {"solidA": "body", "solidB": "tools"}}], "result": "part"}"#;

/// The 34 × 58 × 16 box less the two cradles below its top (each cradle's
/// section less the block's 3 above the top, over 50) and the pins' 8 in the
/// box's end walls.
fn expected_volume() -> f64 {
    let r = 7.5f64;
    let f = |x: f64| x * r.mul_add(r, -x * x).sqrt() + r * r * (x / r).asin();
    let cradle = PI * r * r + 130.0 - (f(6.5) - f(-6.5)) / 2.0;
    34.0 * 58.0 * 16.0 - 2.0 * ((cradle - 39.0) * 50.0 + PI * 4.0 * 8.0)
}

const PROBES: [([f64; 3], &str); 7] = [
    ([9.0, 30.0, 9.0], "outside"),
    ([25.0, 30.0, 14.0], "outside"),
    ([9.0, 2.0, 9.0], "outside"),
    ([9.0, 2.0, 12.0], "inside"),
    ([17.0, 30.0, 8.0], "inside"),
    ([1.0, 30.0, 14.0], "inside"),
    ([9.0, 30.0, 0.8], "inside"),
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
fn battery_holder_builds_through_both_batches() {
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
