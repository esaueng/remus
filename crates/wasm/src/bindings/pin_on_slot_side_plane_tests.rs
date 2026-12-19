//! Both batch qualifications of the AI GoPro-style mount plan: a block less
//! a bore, a slot box under its bottom face and two `R3` pins whose axes lie
//! in the slot's side planes, two prongs fused on top and a pin hole cut
//! through them (`vague-mount-0`). Tier: core — the boolean writes the live
//! session.
//!
//! Each pin's circle on the block's bottom face is split into halves by the
//! slot's side line through its centre; the face splitter traced each half
//! into the other's region, the face beside the pin was dropped, and the cut
//! was refused. The native root cause, variants and oracle are in
//! `crates/operations/tests/regress_pin_on_slot_side_plane.rs`.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use std::collections::BTreeMap;
use std::f64::consts::PI;

use serde_json::{Value, json};

use crate::kernel::RemusKernel;

/// The plan as the AI wrote it.
const PLAN: &str = r#"{"steps": [{"id": "body", "op": "makeBox", "args": {"width": 50, "height": 30, "depth": 44}}, {"op": "translate", "args": {"solid": "body", "by": [-25, -15, -22]}}, {"id": "bore", "op": "makeCylinder", "args": {"radius": 16, "height": 40}}, {"op": "rotate", "args": {"solid": "bore", "axis": "x", "degrees": -90}}, {"op": "translate", "args": {"solid": "bore", "by": [0, -20, 0]}}, {"id": "slot", "op": "makeBox", "args": {"width": 40, "height": 40, "depth": 2}}, {"op": "translate", "args": {"solid": "slot", "by": [-20, -20, -24]}}, {"id": "b1", "op": "makeCylinder", "args": {"radius": 3, "height": 60}}, {"op": "translate", "args": {"solid": "b1", "by": [-20, 0, -30]}}, {"id": "b2", "op": "makeCylinder", "args": {"radius": 3, "height": 60}}, {"op": "translate", "args": {"solid": "b2", "by": [20, 0, -30]}}, {"id": "tools", "op": "fuseAll", "args": {"solids": ["bore", "slot", "b1", "b2"]}}, {"id": "clamp", "op": "cut", "args": {"solidA": "body", "solidB": "tools"}}, {"id": "p1", "op": "makeBox", "args": {"width": 3, "height": 20, "depth": 16}}, {"op": "translate", "args": {"solid": "p1", "by": [-4.5, -10, 20]}}, {"id": "p2", "op": "makeBox", "args": {"width": 3, "height": 20, "depth": 16}}, {"op": "translate", "args": {"solid": "p2", "by": [1.5, -10, 20]}}, {"id": "part0", "op": "fuseAll", "args": {"solids": ["clamp", "p1", "p2"]}}, {"id": "pin", "op": "makeCylinder", "args": {"radius": 2.5, "height": 20}}, {"op": "rotate", "args": {"solid": "pin", "axis": "x", "degrees": -90}}, {"op": "translate", "args": {"solid": "pin", "by": [0, -10, 32]}}, {"id": "part", "op": "cut", "args": {"solidA": "part0", "solidB": "pin"}}], "result": "part"}"#;

/// The 50 × 30 × 44 block less the `R16` bore (30 long) and the two `R3`
/// pins (44 long; the slot only touches the block), plus two 3 × 20 × 16
/// prongs (each 2 deep in the block), less the `R2.5` pin's segments
/// `x ∈ [1.5, 2.5]` of the prongs over their 20.
fn expected_volume() -> f64 {
    let (r, d) = (2.5f64, 1.5f64);
    let segment = r.mul_add(r * (d / r).acos(), -d * r.mul_add(r, -d * d).sqrt());
    66000.0 - PI * 256.0 * 30.0 - 2.0 * PI * 9.0 * 44.0 + 2.0 * (960.0 - 120.0)
        - 2.0 * 20.0 * segment
}

const PROBES: [([f64; 3], &str); 8] = [
    ([0.0, 0.0, 0.0], "outside"),
    ([0.0, 0.0, -20.0], "inside"),
    ([-20.0, 0.0, 0.0], "outside"),
    ([-20.0, 10.0, 0.0], "inside"),
    ([24.0, 0.0, -21.0], "inside"),
    ([3.5, 0.0, 26.0], "inside"),
    ([2.0, 0.0, 32.0], "outside"),
    ([0.0, 0.0, 30.0], "outside"),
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
fn gopro_mount_builds_through_both_batches() {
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
