//! Direct (`cutDetailed` / `intersectDetailed`) and both batch WASM
//! qualification of the #2375 K10 cross drill, and `booleanRegions` through
//! both batches. Tier: core — the booleans write the live session.
//!
//! A radius-7 drill along Z at `y = 3` touches a radius-10 bar along X from
//! inside at one point. The cut's boundary pinches there and is refused,
//! with the session unchanged, on the region route too, and with a cube
//! fused to the bar beside the point; the intersection is exact. The
//! native oracle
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

/// `matrix` with its translation scaled by `scale`.
fn scaled(matrix: Vec<f64>, scale: f64) -> Vec<f64> {
    let mut matrix = matrix;
    for row in 0..3 {
        matrix[4 * row + 3] *= scale;
    }
    matrix
}

/// The review of #2383 (round 2, finding 1): at a hundredth of the scale, a
/// 0.004 cube fused to the bar 4e-4 above the contact point, clear of the
/// drill, counted as a second piece and the pinched cut was kept. It is
/// refused directly and through `cut` and `booleanRegions` in both batches;
/// the drill less the bar and cube is still the two bodies touching there.
#[test]
fn a_lump_beside_the_contact_does_not_hide_the_pinch() {
    let cube = vec![
        1.0, 0.0, 0.0, -0.002, //
        0.0, 1.0, 0.0, 0.1004, //
        0.0, 0.0, 1.0, -0.002, //
        0.0, 0.0, 0.0, 1.0,
    ];
    let mut kernel = RemusKernel::new();
    let a = kernel.make_cylinder_solid(0.1, 0.6).unwrap();
    kernel
        .transform_solid_binding(a, scaled(bar(), 0.01))
        .unwrap();
    let b = kernel.make_cylinder_solid(0.07, 0.6).unwrap();
    kernel
        .transform_solid_binding(b, scaled(drill(), 0.01))
        .unwrap();
    let c = kernel.make_box_solid(0.004, 0.004, 0.004).unwrap();
    kernel.transform_solid_binding(c, cube.clone()).unwrap();
    let both =
        serde_json::to_value(kernel.binary_boolean_detailed_impl(BooleanOp::Fuse, "fuse", a, c))
            .unwrap();
    assert_eq!(both["status"], "ok", "{both}");
    let both = u32::try_from(both["value"].as_u64().unwrap()).unwrap();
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
        serde_json::to_value(kernel.binary_boolean_detailed_impl(BooleanOp::Cut, "cut", both, b))
            .unwrap();
    assert_eq!(result["status"], "error", "{result}");
    assert_eq!(
        counts(&kernel),
        before,
        "a typed refusal must not mutate topology"
    );

    for v2 in [false, true] {
        let request = json!([
            {"op": "makeCylinder", "args": {"radius": 0.1, "height": 0.6}},
            {"op": "transform", "args": {"solid": 0, "matrix": scaled(bar(), 0.01)}},
            {"op": "makeCylinder", "args": {"radius": 0.07, "height": 0.6}},
            {"op": "transform", "args": {"solid": 1, "matrix": scaled(drill(), 0.01)}},
            {"op": "makeBox", "args": {"width": 0.004, "height": 0.004, "depth": 0.004}},
            {"op": "transform", "args": {"solid": 2, "matrix": cube}},
            {"op": "fuse", "args": {"solidA": 0, "solidB": 2}},
            {"op": "cut", "args": {"solidA": 3, "solidB": 1}},
            {"op": "booleanRegions", "args": {"operation": "cut", "solidA": 3, "solidB": 1}},
            {"op": "booleanRegions", "args": {"operation": "cut", "solidA": 1, "solidB": 3}},
        ])
        .to_string();
        let mut kernel = RemusKernel::new();
        let response = if v2 {
            kernel.execute_batch_v2(&request)
        } else {
            kernel.execute_batch(&request)
        };
        let cells: Vec<Value> = serde_json::from_str(&response).unwrap();
        assert!(cells[6].get("ok").is_some(), "v2={v2}: {response}");
        assert!(cells[7].get("error").is_some(), "v2={v2}: {response}");
        assert!(cells[8].get("error").is_some(), "v2={v2}: {response}");
        let compound = u32::try_from(cells[9]["ok"].as_u64().unwrap()).unwrap();
        let solids = kernel.get_compound_solids(compound).unwrap();
        assert_eq!(solids.len(), 2, "v2={v2}: {solids:?}");
        for solid in solids {
            assert_eq!(kernel.validate_solid(solid).unwrap(), 0);
            let volume = kernel.volume(solid, 1e-4).unwrap();
            assert!(
                (volume - HALF_REVERSED).abs() <= 1e-6 * HALF_REVERSED,
                "v2={v2}: region volume {volume:e} vs closed form {HALF_REVERSED:e}"
            );
        }
    }
}

/// Each of the two bodies of the drill less the bar at a hundredth of the
/// scale: `(π·49·60 − SHARED) / 2 · 1e-6`.
const HALF_REVERSED: f64 = (std::f64::consts::PI * 49.0 * 60.0 - SHARED) / 2.0 * 1e-6;
