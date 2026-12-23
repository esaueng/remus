//! Fillet refusals say where they stopped, through `executeBatchV2` and
//! `executeBatch`.
//!
//! The AI CAD demo's model reads only a refusal's message. "unsupported
//! vertex blend at Id(25): 2 stripes meet" named a handle it had never seen,
//! so it could not tell which joint to change. Both plans here are ones the
//! model wrote for "a box with a handle on top, all smooth":
//!
//! - posts and a crossbar of one radius, fused, every concave edge rounded
//!   R2: the post and bar walls cross at a point where two stripes meet;
//! - a torus handle on a rounded box, its concave joints rounded R2: the
//!   trimming of the box top fails.
//!
//! Each refusal now ends with the entity's place and lists it in
//! `details.sites`: the vertex's position and the selected edges meeting
//! there, the face's surface, box and outward normal.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use serde_json::{Value, json};

use crate::kernel::RemusKernel;

fn run_v2(kernel: &mut RemusKernel, ops: &Value) -> Vec<Value> {
    serde_json::from_str(&kernel.execute_batch_v2(&ops.to_string())).unwrap()
}

fn ok_handle(out: &Value) -> u64 {
    out["ok"]
        .as_u64()
        .unwrap_or_else(|| panic!("expected an ok handle, got {out}"))
}

/// The concave edges of `solid`, as the demo selects them.
fn concave_edges(kernel: &mut RemusKernel, solid: u64) -> Vec<u64> {
    let out = run_v2(
        kernel,
        &json!([{"op": "solidEdgeRelations", "args": {"solid": solid}}]),
    );
    let rows = out[0]["ok"].as_array().expect("relations");
    rows.iter()
        .filter(|row| row["relation"] == "concave")
        .map(|row| row["edge"].as_u64().unwrap())
        .collect()
}

/// Posts at `x = ±20` from the box top up to the crossbar's axis, the bar of
/// the same radius along x: the model's second plan.
fn posts_and_bar(kernel: &mut RemusKernel) -> u64 {
    let out = run_v2(
        kernel,
        &json!([
            {"op": "makeBox", "args": {"width": 80, "height": 50, "depth": 30}},
            {"op": "translate", "args": {"solid": 0, "by": [-40, -25, 0]}},
            {"op": "makeCylinder", "args": {"radius": 5, "height": 20}},
            {"op": "translate", "args": {"solid": 1, "by": [-20, 0, 25]}},
            {"op": "makeCylinder", "args": {"radius": 5, "height": 20}},
            {"op": "translate", "args": {"solid": 2, "by": [20, 0, 25]}},
            {"op": "makeCylinder", "args": {"radius": 5, "height": 50}},
            {"op": "rotate", "args": {"solid": 3, "axis": "y", "degrees": 90}},
            {"op": "translate", "args": {"solid": 3, "by": [-25, 0, 45]}},
            {"op": "fuseAll", "args": {"solids": [0, 1, 2, 3]}},
        ]),
    );
    ok_handle(&out[9])
}

fn close(value: &Value, expected: [f64; 3]) -> bool {
    let point = value.as_array().expect("a point");
    point.len() == 3
        && point
            .iter()
            .zip(expected)
            .all(|(got, want)| (got.as_f64().unwrap() - want).abs() < 1e-9)
}

#[test]
fn a_vertex_blend_refusal_gives_the_vertex_position_and_its_selected_edges() {
    let mut kernel = RemusKernel::new();
    let solid = posts_and_bar(&mut kernel);
    let edges = concave_edges(&mut kernel, solid);
    assert!(!edges.is_empty());
    let before = super::transaction_tests::live_state(kernel.topo());

    let out = run_v2(
        &mut kernel,
        &json!([{"op": "fillet", "args": {"solid": solid, "edges": edges, "radius": 2}}]),
    );
    let error = &out[0]["error"];
    assert_eq!(
        error["details"]["kernelCode"], "unsupported-vertex-blend",
        "{error}"
    );
    let sites = error["details"]["sites"].as_array().expect("sites");
    let [site] = sites.as_slice() else {
        panic!("one site: {error}");
    };
    assert_eq!(site["kind"], "vertex");
    // Where the post wall and the bar wall cross: the post's side at the
    // bar's axis height.
    let position = site["position"].as_array().unwrap();
    let [x, y, z] = [0, 1, 2].map(|i| position[i].as_f64().unwrap());
    assert!(
        (x.abs() - 20.0).abs() < 1e-9 && (y.abs() - 5.0).abs() < 1e-9 && (z - 45.0).abs() < 1e-9,
        "the crossing of a post and the bar: {site}"
    );
    let meeting: Vec<u64> = site["edges"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| e.as_u64().unwrap())
        .collect();
    let chosen: Vec<u64> = site["selectedEdges"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| e.as_u64().unwrap())
        .collect();
    assert!(chosen.len() >= 2, "two stripes meet there: {site}");
    for edge in &chosen {
        assert!(edges.contains(edge) && meeting.contains(edge), "{site}");
    }
    let vertex = site["vertex"].as_u64().unwrap();
    let message = error["message"].as_str().unwrap();
    assert!(
        message.contains(&format!("vertex {vertex} is at (")),
        "the message says where: {message}"
    );
    assert!(message.contains("where selected edges "), "{message}");
    assert!(
        !message.contains("5.000000000000001"),
        "coordinates are short: {message}"
    );

    assert_eq!(
        super::transaction_tests::live_state(kernel.topo()),
        before,
        "the refusal leaves the session unchanged"
    );

    // The legacy batch carries the same message.
    let legacy: Vec<Value> = serde_json::from_str(
        &kernel.execute_batch(
            &json!([{"op": "fillet", "args": {"solid": solid, "edges": edges, "radius": 2}}])
                .to_string(),
        ),
    )
    .unwrap();
    assert_eq!(legacy[0]["error"].as_str(), Some(message));
}

#[test]
fn a_trimming_refusal_gives_the_face_its_box_and_normal() {
    let mut kernel = RemusKernel::new();
    let out = run_v2(
        &mut kernel,
        &json!([
            {"op": "makeBox", "args": {"width": 80, "height": 50, "depth": 30}},
            {"op": "translate", "args": {"solid": 0, "by": [-40, -25, 0]}},
            {"op": "solidEdges", "args": {"solid": 0}},
        ]),
    );
    let all = out[2]["ok"].clone();
    let out = run_v2(
        &mut kernel,
        &json!([
            {"op": "fillet", "args": {"solid": 0, "edges": all, "radius": 4}},
            {"op": "makeTorus", "args": {"majorRadius": 20, "minorRadius": 5, "segments": 32}},
            {"op": "rotate", "args": {"solid": 2, "axis": "x", "degrees": 90}},
            {"op": "translate", "args": {"solid": 2, "by": [0, 0, 30]}},
            {"op": "fuse", "args": {"solidA": 1, "solidB": 2}},
        ]),
    );
    let solid = ok_handle(&out[4]);
    let edges = concave_edges(&mut kernel, solid);
    let out = run_v2(
        &mut kernel,
        &json!([{"op": "fillet", "args": {"solid": solid, "edges": edges, "radius": 2}}]),
    );
    let error = &out[0]["error"];
    assert_eq!(
        error["details"]["kernelCode"], "trimming-failure",
        "{error}"
    );
    let sites = error["details"]["sites"].as_array().expect("sites");
    let [site] = sites.as_slice() else {
        panic!("one site: {error}");
    };
    assert_eq!(site["kind"], "face");
    assert_eq!(site["surface"], "plane");
    // The rounded box's top: inside the 4 mm rounds, at z = 30, facing up.
    assert!(close(&site["min"], [-36.0, -21.0, 30.0]), "{site}");
    assert!(close(&site["max"], [36.0, 21.0, 30.0]), "{site}");
    assert!(close(&site["normal"], [0.0, 0.0, 1.0]), "{site}");
    let face = site["face"].as_u64().unwrap();
    let message = error["message"].as_str().unwrap();
    assert!(
        message.contains(&format!(
            "face {face} is a plane facing (0, 0, 1) spanning (-36, -21, 30) to (36, 21, 30)"
        )),
        "{message}"
    );
}

#[test]
fn a_refusal_naming_no_entity_keeps_its_message() {
    // An empty selection names no edge, vertex or face: the refusal reads as
    // it always did, with no `sites`.
    let mut kernel = RemusKernel::new();
    let out = run_v2(
        &mut kernel,
        &json!([
            {"op": "makeBox", "args": {"width": 1, "height": 1, "depth": 1}},
            {"op": "fillet", "args": {"solid": 0, "edges": [], "radius": 0.1}},
        ]),
    );
    let error = &out[1]["error"];
    assert!(error.is_object(), "{out:?}");
    assert!(error["details"].get("sites").is_none(), "{error}");
    assert!(
        !error["message"].as_str().unwrap().contains(" is at ("),
        "{error}"
    );
}
