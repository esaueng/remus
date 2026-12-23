//! Both batch qualifications of the AI pipe-clamp plan whose ears are fused
//! flush onto the bottom of a bored ring (`bracket-pipe-clamp-2`). Tier:
//! core — the boolean writes the live session.
//!
//! The ears' bottom edges reach the ring's annular bottom face as coplanar
//! sections crossing its outline once; they were dropped on a holed face and
//! the fuse was refused. The native root cause, variants and oracle are in
//! `crates/operations/tests/regress_ear_flush_on_bored_ring.rs`.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use std::collections::BTreeMap;
use std::f64::consts::PI;

use serde_json::{Value, json};

use crate::kernel::RemusKernel;

/// The plan as the AI wrote it.
const PLAN: &str = r#"{"steps": [{"id": "ring0", "op": "makeCylinder", "args": {"radius": 19.5, "height": 20}}, {"id": "bore", "op": "makeCylinder", "args": {"radius": 12.5, "height": 30}}, {"op": "translate", "args": {"solid": "bore", "by": [0, 0, -5]}}, {"id": "ring", "op": "cut", "args": {"solidA": "ring0", "solidB": "bore"}}, {"id": "e1", "op": "makeBox", "args": {"width": 25, "height": 20, "depth": 6}}, {"op": "translate", "args": {"solid": "e1", "by": [14, -10, 0]}}, {"id": "e2", "op": "makeBox", "args": {"width": 25, "height": 20, "depth": 6}}, {"op": "translate", "args": {"solid": "e2", "by": [-39, -10, 0]}}, {"id": "body", "op": "fuseAll", "args": {"solids": ["ring", "e1", "e2"]}}, {"id": "h1", "op": "makeCylinder", "args": {"radius": 3, "height": 14}}, {"op": "translate", "args": {"solid": "h1", "by": [-29, 0, -4]}}, {"id": "h2", "op": "makeCylinder", "args": {"radius": 3, "height": 14}}, {"op": "translate", "args": {"solid": "h2", "by": [29, 0, -4]}}, {"id": "holes", "op": "fuseAll", "args": {"solids": ["h1", "h2"]}}, {"id": "part", "op": "cut", "args": {"solidA": "body", "solidB": "holes"}}], "result": "part"}"#;

/// Ring `R19.5/R12.5 × 20`, two 25 × 20 × 6 ears from `|x| = 14`, less two
/// `R3` bolt holes through the ears.
fn expected_volume() -> f64 {
    let (r, h) = (19.5f64, 10.0f64);
    let x0 = r.mul_add(r, -h * h).sqrt();
    let f = |x: f64| x * r.mul_add(r, -x * x).max(0.0).sqrt() + r * r * (x / r).asin();
    let footprint = 2.0 * h * (x0 - 14.0) + (f(r) - f(x0));
    let ear = 25.0 * 20.0 * 6.0 - 6.0 * footprint;
    PI * (r * r - 12.5 * 12.5) * 20.0 + 2.0 * ear - 2.0 * PI * 9.0 * 6.0
}

const PROBES: [([f64; 3], &str); 6] = [
    ([36.0, 5.0, 3.0], "inside"),
    ([-36.0, -5.0, 3.0], "inside"),
    ([16.0, 0.0, 10.0], "inside"),
    ([29.0, 0.0, 3.0], "outside"),
    ([0.0, 0.0, 3.0], "outside"),
    ([30.0, 0.0, 10.0], "outside"),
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
fn pipe_clamp_with_flush_ears_builds_through_both_batches() {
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
