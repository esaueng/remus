//! A box post fused onto a plate rounds at its foot through `executeBatchV2`
//! and `executeBatch`.
//!
//! This is the joint an AI agent most often asks to round ("a stand with
//! smooth joints"): the post's two foot edges meet at a corner whose
//! vertical edge stays sharp. Every such plan in the AI demo's evaluation was
//! refused as an unsupported vertex blend. The corner now closes with a horn
//! torus about the post's edge, so the added material is the closed form
//! `(1 − π/4) r²` per unit of rounded edge plus `β r³ (5/6 − π/4)` per corner,
//! `β` the corner's exterior angle.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};

use serde_json::{Value, json};

use crate::kernel::RemusKernel;

fn run_v2(kernel: &mut RemusKernel, ops: &Value) -> Vec<Value> {
    serde_json::from_str(&kernel.execute_batch_v2(&ops.to_string())).unwrap()
}

fn ok(out: &Value) -> &Value {
    out.get("ok")
        .unwrap_or_else(|| panic!("expected ok, got {out}"))
}

/// A 60 × 40 × 5 plate with a 10 × 10 × 30 post standing on it at
/// `(px, py)`, fused.
fn post_on_plate(kernel: &mut RemusKernel, px: f64, py: f64) -> u64 {
    let out = run_v2(
        kernel,
        &json!([
            {"op": "makeBox", "args": {"width": 60, "height": 40, "depth": 5}},
            {"op": "makeBox", "args": {"width": 10, "height": 10, "depth": 30}},
            {"op": "translate", "args": {"solid": 1, "by": [px, py, 5]}},
            {"op": "fuse", "args": {"solidA": 0, "solidB": 1}},
        ]),
    );
    ok(&out[3]).as_u64().unwrap()
}

fn concave_edges(kernel: &mut RemusKernel, solid: u64) -> Vec<u64> {
    let out = run_v2(
        kernel,
        &json!([{"op": "solidEdgeRelations", "args": {"solid": solid}}]),
    );
    ok(&out[0])
        .as_array()
        .expect("relations")
        .iter()
        .filter(|row| row["relation"] == "concave")
        .map(|row| row["edge"].as_u64().unwrap())
        .collect()
}

fn volume(kernel: &mut RemusKernel, solid: u64) -> f64 {
    let out = run_v2(kernel, &json!([{"op": "volume", "args": {"solid": solid}}]));
    ok(&out[0]).as_f64().unwrap()
}

/// Material a concave round of radius `r` adds: `length` of rounded edge and
/// `corners` square foot corners.
fn added(r: f64, length: f64, corners: f64) -> f64 {
    (1.0 - FRAC_PI_4) * r * r * length + corners * FRAC_PI_2 * r.powi(3) * (5.0 / 6.0 - FRAC_PI_4)
}

#[test]
fn a_post_foot_rounds_with_its_sharp_corners_closed() {
    // The whole foot (four edges, four corners), and a post at the plate's
    // back edge (three edges, two corners; the other ends run out on the
    // plate's side).
    for (py, count, length, corners) in [(15.0, 4, 40.0, 4.0), (30.0, 3, 30.0, 2.0)] {
        let mut kernel = RemusKernel::new();
        let solid = post_on_plate(&mut kernel, 25.0, py);
        let edges = concave_edges(&mut kernel, solid);
        assert_eq!(edges.len(), count, "foot edges");
        let before = volume(&mut kernel, solid);
        let out = run_v2(
            &mut kernel,
            &json!([{"op": "fillet", "args": {"solid": solid, "edges": edges, "radius": 2}}]),
        );
        let result = ok(&out[0]).as_u64().unwrap();
        assert_ne!(result, solid);
        let valid = run_v2(
            &mut kernel,
            &json!([{"op": "validateSolid", "args": {"solid": result}}]),
        );
        assert_eq!(
            ok(&valid[0]),
            &json!(0),
            "the rounded part validates: {valid:?}"
        );
        let gained = volume(&mut kernel, result) - before;
        let expected = added(2.0, length, corners);
        assert!(
            (gained - expected).abs() < 1e-6,
            "post at y = {py}: added {gained}, closed form {expected}"
        );
        assert!(
            (volume(&mut kernel, solid) - before).abs() < 1e-9,
            "the input is kept"
        );

        // The legacy batch contract builds the same part.
        let json = json!([{"op": "fillet", "args": {"solid": solid, "edges": edges, "radius": 2}}]);
        let legacy: Vec<Value> =
            serde_json::from_str(&kernel.execute_batch(&json.to_string())).unwrap();
        let again = ok(&legacy[0]).as_u64().unwrap();
        assert!((volume(&mut kernel, again) - before - expected).abs() < 1e-6);
    }
}
