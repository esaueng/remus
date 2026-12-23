//! Both batch qualifications of the AI chess-rook plan: an `R20` base, a
//! cone, a collar and an `R15` top fused, then cut by an `R10` cavity fused
//! with two crossed 6-wide slots.
//! Tier: core — the boolean writes the live session.
//!
//! The top cap's circle crosses the eight rulings where the slots cut the
//! cavity wall; split there, its arcs across the slots' gaps went to the
//! wall, which has no material there, and the cut was refused. The native
//! root cause, variants and oracle are in
//! `crates/operations/tests/regress_rook_slot_rim.rs`.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use std::collections::BTreeMap;
use std::f64::consts::PI;

use serde_json::{Value, json};

use crate::kernel::RemusKernel;

/// The plan as the AI wrote it.
const PLAN: &str = r#"{"steps": [{"id": "base", "op": "makeCylinder", "args": {"radius": 20, "height": 6}}, {"id": "body", "op": "makeCone", "args": {"bottomRadius": 15, "topRadius": 10, "height": 34}}, {"op": "translate", "args": {"solid": "body", "by": [0, 0, 6]}}, {"id": "collar", "op": "makeCylinder", "args": {"radius": 15, "height": 4}}, {"op": "translate", "args": {"solid": "collar", "by": [0, 0, 38]}}, {"id": "top", "op": "makeCylinder", "args": {"radius": 15, "height": 14}}, {"op": "translate", "args": {"solid": "top", "by": [0, 0, 42]}}, {"id": "fused", "op": "fuseAll", "args": {"solids": ["base", "body", "collar", "top"]}}, {"id": "cav", "op": "makeCylinder", "args": {"radius": 10, "height": 10}}, {"op": "translate", "args": {"solid": "cav", "by": [0, 0, 48]}}, {"id": "n1", "op": "makeBox", "args": {"width": 40, "height": 6, "depth": 8}}, {"op": "translate", "args": {"solid": "n1", "by": [-20, -3, 50]}}, {"id": "n2", "op": "makeBox", "args": {"width": 6, "height": 40, "depth": 8}}, {"op": "translate", "args": {"solid": "n2", "by": [-3, -20, 50]}}, {"id": "tools", "op": "fuseAll", "args": {"solids": ["cav", "n1", "n2"]}}, {"id": "rook", "op": "cut", "args": {"solidA": "fused", "solidB": "tools"}}], "result": "rook"}"#;

/// Base, cone to the collar, `R15` to the top, less the cavity and the
/// slots' part in the annulus `10 ≤ r ≤ 15`.
fn expected_volume() -> f64 {
    let strip = |r: f64| {
        let f = |y: f64| y * r.mul_add(r, -y * y).sqrt() + r * r * (y / r).asin();
        f(3.0) - f(-3.0)
    };
    let r2 = 15.0 - 5.0 * 32.0 / 34.0;
    PI * 400.0 * 6.0 + PI * 32.0 / 3.0 * (225.0 + 15.0 * r2 + r2 * r2) + PI * 225.0 * 18.0
        - PI * 100.0 * 8.0
        - 12.0 * (strip(15.0) - strip(10.0))
}

const PROBES: [([f64; 3], &str); 8] = [
    ([12.5, 0.0, 53.0], "outside"),
    ([0.0, -12.5, 53.0], "outside"),
    ([9.0, 9.0, 53.0], "inside"),
    ([-9.0, -9.0, 53.0], "inside"),
    ([0.0, 0.0, 52.0], "outside"),
    ([0.0, 0.0, 47.0], "inside"),
    ([12.5, 0.0, 49.0], "inside"),
    ([17.0, 0.0, 3.0], "inside"),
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
fn rook_cut_by_cavity_and_crossed_slots_builds_through_both_batches() {
    let plan: Value = serde_json::from_str(PLAN).unwrap();
    for v2 in [false, true] {
        let mut kernel = RemusKernel::new();
        let rook = replay(
            &mut kernel,
            v2,
            &plan["steps"],
            plan["result"].as_str().unwrap(),
        )
        .unwrap_or_else(|e| panic!("v2={v2}: {e}"));
        let solid = json!(rook);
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
