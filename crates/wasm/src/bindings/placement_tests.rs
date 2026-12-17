//! The `rotate` and `translate` batch ops, their direct twins
//! (`rotateSolid`, `translateSolid`), and the hint a `transform` refusal
//! carries when its matrix was meant as a rotation. Tier: core — they move
//! solids in the live session.
//!
//! The AI CAD demo's failing plan: a box filleted on every edge, tilted 20°
//! by a matrix whose `cos`/`sin` the model wrote to four digits. That matrix
//! is a 1e-5 stretch, so the fillet's sphere corners were refused with a
//! message the model could not act on. `rotate` builds the exact matrix.

#![allow(
    clippy::expect_used,
    clippy::panic,
    clippy::unwrap_used,
    clippy::float_cmp
)]

use serde_json::{Value, json};

use crate::kernel::RemusKernel;

fn one(kernel: &mut RemusKernel, op: &str, args: Value) -> Value {
    let out: Value = serde_json::from_str(
        &kernel.execute_batch_v2(&json!([{"op": op, "args": args}]).to_string()),
    )
    .unwrap();
    out[0].clone()
}

fn ok(kernel: &mut RemusKernel, op: &str, args: Value) -> Value {
    let item = one(kernel, op, args.clone());
    assert!(item.get("ok").is_some(), "{op} {args}: {item}");
    item["ok"].clone()
}

fn filleted_plate(kernel: &mut RemusKernel) -> u64 {
    let block = ok(
        kernel,
        "makeBox",
        json!({"width": 80, "height": 8, "depth": 70}),
    );
    let edges = ok(kernel, "solidEdges", json!({"solid": block}));
    ok(
        kernel,
        "fillet",
        json!({"solid": block, "edges": edges, "radius": 3}),
    )
    .as_u64()
    .unwrap()
}

fn volume(kernel: &mut RemusKernel, solid: u64) -> f64 {
    ok(
        kernel,
        "volume",
        json!({"solid": solid, "deflection": 0.05}),
    )
    .as_f64()
    .unwrap()
}

fn bbox(kernel: &mut RemusKernel, solid: u64) -> Vec<f64> {
    serde_json::from_value(ok(kernel, "boundingBox", json!({"solid": solid}))).unwrap()
}

#[test]
fn rotate_tilts_a_filleted_box_the_hand_written_matrix_could_not() {
    let mut k = RemusKernel::new();
    let plate = filleted_plate(&mut k);
    let before = volume(&mut k, plate);

    // The demo's step 11, as the model wrote it: refused, with a hint.
    let typed = json!([
        1, 0, 0, 0, 0, 0.9397, -0.342, 60, 0, 0.342, 0.9397, 4, 0, 0, 0, 1
    ]);
    let refused = one(
        &mut k,
        "transform",
        json!({"solid": plate, "matrix": typed}),
    );
    let error = &refused["error"];
    assert_eq!(error["category"], "invalid_input", "{refused}");
    let message = error["message"].as_str().unwrap();
    assert!(
        message.contains("Hint") && message.contains("rotate"),
        "{message}"
    );
    assert!(
        error["details"]["hint"]
            .as_str()
            .unwrap()
            .contains("degrees"),
        "{refused}"
    );
    assert_eq!(
        volume(&mut k, plate),
        before,
        "a refusal leaves the plate as it was"
    );

    // The same placement through the placement ops.
    let rotated = ok(
        &mut k,
        "rotate",
        json!({"solid": plate, "axis": "x", "degrees": 20}),
    );
    assert_eq!(
        rotated.as_u64(),
        Some(plate),
        "rotate moves the solid in place"
    );
    ok(
        &mut k,
        "translate",
        json!({"solid": plate, "by": [0, 60, 4]}),
    );
    let after = volume(&mut k, plate);
    assert!((after - before).abs() <= 1e-9 * before, "{before} {after}");
    assert_eq!(
        ok(&mut k, "validateSolid", json!({"solid": plate})),
        json!(0)
    );

    // Tilted 20° about x then lifted: the plate's back top edge rises to
    // 8 sin 20° + 70 cos 20° + 4 (its fillets round the corner off by
    // r (1 - cos) at most, so the box reads at most that low).
    let b = bbox(&mut k, plate);
    let (s, c) = 20f64.to_radians().sin_cos();
    let top = 8.0f64.mul_add(s, 70.0 * c) + 4.0;
    assert!(b[5] <= top + 1e-9 && b[5] >= top - 3.0, "{b:?} {top}");
}

#[test]
fn quarter_turns_and_moves_are_exact() {
    let mut k = RemusKernel::new();
    let block = ok(
        &mut k,
        "makeBox",
        json!({"width": 10, "height": 20, "depth": 30}),
    );
    ok(
        &mut k,
        "rotate",
        json!({"solid": block, "axis": "z", "degrees": 90}),
    );
    assert_eq!(
        bbox(&mut k, block.as_u64().unwrap()),
        [-20.0, 0.0, 0.0, 0.0, 10.0, 30.0]
    );
    ok(
        &mut k,
        "rotate",
        json!({"solid": block, "axis": "-z", "degrees": 90, "about": [0, 0, 0]}),
    );
    assert_eq!(
        bbox(&mut k, block.as_u64().unwrap()),
        [0.0, 0.0, 0.0, 10.0, 20.0, 30.0]
    );
    ok(
        &mut k,
        "rotate",
        json!({"solid": block, "axis": [0, 0, 1], "degrees": 180, "about": [5, 10, 0]}),
    );
    assert_eq!(
        bbox(&mut k, block.as_u64().unwrap()),
        [0.0, 0.0, 0.0, 10.0, 20.0, 30.0]
    );
    ok(
        &mut k,
        "translate",
        json!({"solid": block, "by": [1.5, -2, 3]}),
    );
    assert_eq!(
        bbox(&mut k, block.as_u64().unwrap()),
        [1.5, -2.0, 3.0, 11.5, 18.0, 33.0]
    );

    // A cylinder laid along +y with a quarter turn about x keeps its
    // carrier exact: its volume is the closed form.
    let rod = ok(&mut k, "makeCylinder", json!({"radius": 2, "height": 10}));
    ok(
        &mut k,
        "rotate",
        json!({"solid": rod, "axis": "x", "degrees": -90}),
    );
    let v = volume(&mut k, rod.as_u64().unwrap());
    let exact = std::f64::consts::PI * 4.0 * 10.0;
    assert!((v - exact).abs() <= 1e-9 * exact, "{v} {exact}");
    let b = bbox(&mut k, rod.as_u64().unwrap());
    assert!(
        (b[1] - 0.0).abs() < 1e-12 && (b[4] - 10.0).abs() < 1e-12,
        "{b:?}"
    );
}

#[test]
fn bad_placement_arguments_are_refused_and_change_nothing() {
    let mut k = RemusKernel::new();
    let block = ok(
        &mut k,
        "makeBox",
        json!({"width": 1, "height": 2, "depth": 3}),
    );
    let before = bbox(&mut k, block.as_u64().unwrap());
    for (op, args, argument) in [
        (
            "rotate",
            json!({"solid": block, "axis": "w", "degrees": 10}),
            "axis",
        ),
        (
            "rotate",
            json!({"solid": block, "axis": [0, 0], "degrees": 10}),
            "axis",
        ),
        (
            "rotate",
            json!({"solid": block, "axis": "z", "angle": 0.5}),
            "degrees",
        ),
        ("rotate", json!({"solid": block, "axis": "z"}), "degrees"),
        (
            "rotate",
            json!({"solid": block, "axis": "z", "degrees": 10, "about": [1, 2]}),
            "about",
        ),
        ("translate", json!({"solid": block, "by": [1, 2]}), "by"),
        ("translate", json!({"solid": block}), "by"),
    ] {
        let item = one(&mut k, op, args.clone());
        assert_eq!(
            item["error"]["category"], "invalid_input",
            "{op} {args}: {item}"
        );
        assert_eq!(
            item["error"]["details"]["argument"], argument,
            "{op} {args}: {item}"
        );
    }
    let zero = one(
        &mut k,
        "rotate",
        json!({"solid": block, "axis": [0, 0, 0], "degrees": 10}),
    );
    assert_eq!(zero["error"]["category"], "invalid_input", "{zero}");
    assert!(
        zero["error"]["message"].as_str().unwrap().contains("axis"),
        "{zero}"
    );
    assert_eq!(zero["error"]["details"]["argument"], "axis", "{zero}");
    assert_eq!(bbox(&mut k, block.as_u64().unwrap()), before);
}

#[test]
fn transform_refusals_far_from_a_rotation_carry_no_hint() {
    let mut k = RemusKernel::new();
    let plate = filleted_plate(&mut k);
    // A deliberate 1.5× stretch is no near-rotation: whatever the kernel
    // makes of it, a refusal must not tell the caller to use `rotate`.
    let item = one(
        &mut k,
        "transform",
        json!({"solid": plate, "matrix": [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1.5, 0, 0, 0, 0, 1]}),
    );
    if let Some(error) = item.get("error") {
        assert!(error["details"].get("hint").is_none(), "{item}");
    }
    // Nor is a projection whose linear part is the rounded 20° tilt.
    let item = one(
        &mut k,
        "transform",
        json!({"solid": plate, "matrix": [
            1, 0, 0, 0,
            0, 0.9397, -0.342, 60,
            0, 0.342, 0.9397, 4,
            0, 0, 0.5, 1,
        ]}),
    );
    if let Some(error) = item.get("error") {
        assert!(error["details"].get("hint").is_none(), "{item}");
    }
}

#[test]
fn direct_twins_match_the_batch_ops() {
    let mut direct = RemusKernel::new();
    let mut batch = RemusKernel::new();
    let a = direct.make_box_solid(3.0, 4.0, 5.0).unwrap();
    let b = ok(
        &mut batch,
        "makeBox",
        json!({"width": 3, "height": 4, "depth": 5}),
    );
    direct
        .rotate_solid(a, 1.0, 1.0, 0.0, 33.0, 1.0, 2.0, 3.0)
        .unwrap();
    direct.translate_solid(a, -1.0, 0.5, 2.0).unwrap();
    ok(
        &mut batch,
        "rotate",
        json!({"solid": b, "axis": [1, 1, 0], "degrees": 33, "about": [1, 2, 3]}),
    );
    ok(
        &mut batch,
        "translate",
        json!({"solid": b, "by": [-1, 0.5, 2]}),
    );
    assert_eq!(
        direct.bounding_box(a).unwrap(),
        bbox(&mut batch, b.as_u64().unwrap())
    );
}
