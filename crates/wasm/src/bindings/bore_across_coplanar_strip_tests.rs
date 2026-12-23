//! Both batch qualifications of the AI pipe-clamp plan that bores a ring
//! fused with a strip of ears along its bottom (`bracket-pipe-clamp-0`).
//! Tier: core — the boolean writes the live session.
//!
//! The bore's circle crosses the strip's two long edges at four points
//! read as a polygon inscribed in the circle, so the bottom face was never
//! split and the cut was refused. The native root cause, variants and oracle
//! are in `crates/operations/tests/regress_bore_across_coplanar_strip.rs`.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use std::collections::BTreeMap;
use std::f64::consts::PI;

use serde_json::{Value, json};

use crate::kernel::RemusKernel;

/// The plan as the AI wrote it.
const PLAN: &str = r#"{"steps": [{"id": "ring", "op": "makeCylinder", "args": {"radius": 19.5, "height": 20}}, {"id": "ears", "op": "makeBox", "args": {"width": 78, "height": 20, "depth": 6}}, {"op": "translate", "args": {"solid": "ears", "by": [-39, -10, 0]}}, {"id": "body", "op": "fuse", "args": {"solidA": "ring", "solidB": "ears"}}, {"id": "bore", "op": "makeCylinder", "args": {"radius": 12.5, "height": 30}}, {"op": "translate", "args": {"solid": "bore", "by": [0, 0, -5]}}, {"id": "h1", "op": "makeCylinder", "args": {"radius": 3, "height": 14}}, {"op": "translate", "args": {"solid": "h1", "by": [-30, 0, -4]}}, {"id": "h2", "op": "makeCylinder", "args": {"radius": 3, "height": 14}}, {"op": "translate", "args": {"solid": "h2", "by": [30, 0, -4]}}, {"id": "tools", "op": "fuseAll", "args": {"solids": ["bore", "h1", "h2"]}}, {"id": "part", "op": "cut", "args": {"solidA": "body", "solidB": "tools"}}], "result": "part"}"#;

/// `R19.5 × 20` ring ∪ 78 × 20 × 6 strip, less the `R12.5` bore and two
/// `R3` bolt holes through the strip.
fn expected_volume() -> f64 {
    let (r, h) = (19.5f64, 10.0f64);
    let f = |y: f64| y * r.mul_add(r, -y * y).sqrt() + r * r * (y / r).asin();
    PI * r * r * 20.0 + 6.0 * (78.0 * 20.0 - (f(h) - f(-h)))
        - PI * 12.5 * 12.5 * 20.0
        - 2.0 * PI * 9.0 * 6.0
}

const PROBES: [([f64; 3], &str); 6] = [
    ([35.0, 5.0, 3.0], "inside"),
    ([-35.0, -5.0, 3.0], "inside"),
    ([14.0, 0.0, 3.0], "inside"),
    ([30.0, 0.0, 3.0], "outside"),
    ([0.0, 0.0, 3.0], "outside"),
    ([25.0, 0.0, 10.0], "outside"),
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
fn pipe_clamp_bored_across_its_ear_strip_builds_through_both_batches() {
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
