//! Direct (`cutDetailed` / `intersectDetailed`) and both batch WASM
//! qualification of the #2375 K10 cross drill, and `booleanRegions` through
//! both batches. Tier: core — the booleans write the live session.
//!
//! A radius-7 drill along Z at `y = 3` touches a radius-10 bar along X from
//! inside at one point. The cut's boundary pinches there and is refused,
//! with the session unchanged, on the region route too; the intersection
//! is exact. The native oracle
//! is in `crates/operations/tests/regress_issue_2375_tangent_cross_drill.rs`.

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

use serde_json::{Value, json};

use crate::kernel::RemusKernel;
use remus_operations::boolean::BooleanOp;

/// Volume shared by the bar and the drill (Simpson, 2e5 intervals).
const SHARED: f64 = 2_684.248_081_022;

/// Row-major placement of the bar: `rotation_y(90°)`, then 30 back along X.
fn bar() -> Vec<f64> {
    vec![
        0.0, 0.0, 1.0, -30.0, //
        0.0, 1.0, 0.0, 0.0, //
        -1.0, 0.0, 0.0, 0.0, //
        0.0, 0.0, 0.0, 1.0,
    ]
}

/// Row-major placement of the drill: its axis at `(0, 3)`, 30 down along Z.
fn drill() -> Vec<f64> {
    vec![
        1.0, 0.0, 0.0, 0.0, //
        0.0, 1.0, 0.0, 3.0, //
        0.0, 0.0, 1.0, -30.0, //
        0.0, 0.0, 0.0, 1.0,
    ]
}

fn place(kernel: &mut RemusKernel) -> (u32, u32) {
    let a = kernel.make_cylinder_solid(10.0, 60.0).unwrap();
    kernel.transform_solid_binding(a, bar()).unwrap();
    let b = kernel.make_cylinder_solid(7.0, 60.0).unwrap();
    kernel.transform_solid_binding(b, drill()).unwrap();
    (a, b)
}

#[test]
fn detailed_cut_refuses_and_intersection_is_exact() {
    let mut kernel = RemusKernel::new();
    let (a, b) = place(&mut kernel);
    let counts = |kernel: &RemusKernel| {
        (
            kernel.topo().num_vertices(),
            kernel.topo().num_edges(),
            kernel.topo().num_faces(),
            kernel.topo().num_solids(),
        )
    };
    let before = counts(&kernel);
    let result =
        serde_json::to_value(kernel.binary_boolean_detailed_impl(BooleanOp::Cut, "cut", a, b))
            .unwrap();
    assert_eq!(result["status"], "error", "{result}");
    assert!(result["code"].is_string(), "{result}");
    assert!(result["value"].is_null(), "{result}");
    assert_eq!(result["details"]["operation"], "cut", "{result}");
    assert_eq!(
        counts(&kernel),
        before,
        "a typed refusal must not mutate topology"
    );

    let result = serde_json::to_value(kernel.binary_boolean_detailed_impl(
        BooleanOp::Intersect,
        "intersect",
        a,
        b,
    ))
    .unwrap();
    assert_eq!(result["status"], "ok", "{result}");
    let solid = u32::try_from(result["value"].as_u64().unwrap()).unwrap();
    assert_eq!(kernel.validate_solid(solid).unwrap(), 0);
    let volume = kernel.volume(solid, 0.01).unwrap();
    assert!(
        (volume - SHARED).abs() <= 1e-9 * SHARED,
        "volume {volume} vs closed form {SHARED}"
    );
}

#[test]
fn both_batches_refuse_the_cut_and_intersect_exactly() {
    for v2 in [false, true] {
        let request = json!([
            {"op": "makeCylinder", "args": {"radius": 10.0, "height": 60.0}},
            {"op": "transform", "args": {"solid": 0, "matrix": bar()}},
            {"op": "makeCylinder", "args": {"radius": 7.0, "height": 60.0}},
            {"op": "transform", "args": {"solid": 1, "matrix": drill()}},
            {"op": "cut", "args": {"solidA": 0, "solidB": 1}},
            {"op": "intersect", "args": {"solidA": 0, "solidB": 1}},
        ])
        .to_string();
        let mut kernel = RemusKernel::new();
        let response = if v2 {
            kernel.execute_batch_v2(&request)
        } else {
            kernel.execute_batch(&request)
        };
        let cells: Vec<Value> = serde_json::from_str(&response).unwrap();
        assert!(cells[4].get("error").is_some(), "v2={v2}: {response}");
        let solid = u32::try_from(cells[5]["ok"].as_u64().unwrap()).unwrap();
        let volume = kernel.volume(solid, 0.01).unwrap();
        assert!(
            (volume - SHARED).abs() <= 1e-9 * SHARED,
            "v2={v2}: volume {volume} vs closed form {SHARED}"
        );
    }
}

#[test]
fn both_batches_refuse_the_regions_cut_and_intersect_exactly() {
    for v2 in [false, true] {
        let request = json!([
            {"op": "makeCylinder", "args": {"radius": 10.0, "height": 60.0}},
            {"op": "transform", "args": {"solid": 0, "matrix": bar()}},
            {"op": "makeCylinder", "args": {"radius": 7.0, "height": 60.0}},
            {"op": "transform", "args": {"solid": 1, "matrix": drill()}},
            {"op": "booleanRegions", "args": {"operation": "cut", "solidA": 0, "solidB": 1}},
            {"op": "booleanRegions", "args": {"operation": "intersect", "solidA": 0, "solidB": 1}},
        ])
        .to_string();
        let mut kernel = RemusKernel::new();
        let response = if v2 {
            kernel.execute_batch_v2(&request)
        } else {
            kernel.execute_batch(&request)
        };
        let cells: Vec<Value> = serde_json::from_str(&response).unwrap();
        assert!(cells[4].get("error").is_some(), "v2={v2}: {response}");
        let compound = u32::try_from(cells[5]["ok"].as_u64().unwrap()).unwrap();
        let solids = kernel.get_compound_solids(compound).unwrap();
        assert_eq!(solids.len(), 1, "v2={v2}: {solids:?}");
        assert_eq!(kernel.validate_solid(solids[0]).unwrap(), 0);
        let volume = kernel.volume(solids[0], 0.01).unwrap();
        assert!(
            (volume - SHARED).abs() <= 1e-9 * SHARED,
            "v2={v2}: volume {volume} vs closed form {SHARED}"
        );
    }
}
