//! Both batch qualifications of the AI towel-bar hanger plan: two wall
//! plates, two `R6` posts and an `R8` bar whose ends meet the posts' axes
//! (`join-hanger-bar-0`). Tier: core — the boolean writes the live session.
//!
//! The posts' sections with the bar ended a hair beside the vertex they
//! share with the posts' rulings, the posts' chart rescue declined, and the
//! fuse was refused. The native root cause, variants and oracle are in
//! `crates/operations/tests/regress_post_into_bar_end.rs`. The plan's
//! fillets return new solids it never uses, so the plates fused are sharp.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2, PI};

use serde_json::{Value, json};

use crate::kernel::RemusKernel;

/// The plan as the AI wrote it.
const PLAN: &str = r#"{"steps": [{"id": "p1", "op": "makeBox", "args": {"width": 40, "height": 6, "depth": 40}}, {"op": "translate", "args": {"solid": "p1", "by": [-20, 0, -20]}}, {"id": "e1", "op": "solidEdges", "args": {"solid": "p1"}}, {"op": "fillet", "args": {"solid": "p1", "edges": "e1", "radius": 2}}, {"id": "p2", "op": "makeBox", "args": {"width": 40, "height": 6, "depth": 40}}, {"op": "translate", "args": {"solid": "p2", "by": [280, 0, -20]}}, {"id": "e2", "op": "solidEdges", "args": {"solid": "p2"}}, {"op": "fillet", "args": {"solid": "p2", "edges": "e2", "radius": 2}}, {"id": "s1", "op": "makeCylinder", "args": {"radius": 6, "height": 25}}, {"op": "rotate", "args": {"solid": "s1", "axis": "x", "degrees": -90}}, {"op": "translate", "args": {"solid": "s1", "by": [0, 5, 0]}}, {"id": "s2", "op": "makeCylinder", "args": {"radius": 6, "height": 25}}, {"op": "rotate", "args": {"solid": "s2", "axis": "x", "degrees": -90}}, {"op": "translate", "args": {"solid": "s2", "by": [300, 5, 0]}}, {"id": "bar", "op": "makeCylinder", "args": {"radius": 8, "height": 300}}, {"op": "rotate", "args": {"solid": "bar", "axis": "y", "degrees": 90}}, {"op": "translate", "args": {"solid": "bar", "by": [0, 31, 0]}}, {"id": "part", "op": "fuseAll", "args": {"solids": ["p1", "p2", "s1", "s2", "bar"]}}], "result": "part"}"#;

/// Two 40 × 6 × 40 plates, two posts sunk 1 into them, the bar, less each
/// post's overlap with the bar: `∫ √(36 − z²) (√(64 − z²) − 1) dz`, read by
/// the trapezoid rule on `z = 6 sin θ`.
fn expected_volume() -> f64 {
    let n = 4096;
    let h = PI / f64::from(n);
    let overlap = (0..n)
        .map(|i| {
            let (s, c) = h.mul_add(f64::from(i), -FRAC_PI_2).sin_cos();
            36.0 * c * c * 36.0f64.mul_add(-s * s, 64.0).sqrt()
        })
        .sum::<f64>()
        * h
        - 18.0 * PI;
    2.0 * 9600.0 + 2.0 * PI * 36.0 * 24.0 + PI * 64.0 * 300.0 - 2.0 * overlap
}

const PROBES: [([f64; 3], &str); 7] = [
    ([0.0, 15.0, 0.0], "inside"),
    ([300.0, 15.0, 0.0], "inside"),
    ([150.0, 31.0, 0.0], "inside"),
    ([-3.0, 28.0, 0.0], "inside"),
    ([-3.0, 34.0, 0.0], "outside"),
    ([10.0, 15.0, 0.0], "outside"),
    ([0.0, 3.0, 15.0], "inside"),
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
fn towel_bar_hanger_builds_through_both_batches() {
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
