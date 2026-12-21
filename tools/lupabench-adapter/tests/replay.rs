//! Replays synthetic `lupabench.history/1` histories (written for these
//! tests, no dataset content) through the adapter's request handler and
//! holds each answer to its closed form.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_lupabench_adapter::handle;
use remus_lupabench_adapter::protocol::{Body, Envelope, Response};
use serde_json::{Value, json};

fn request(op: &Value) -> Response {
    let mut line = op.clone();
    line["protocol"] = json!("lupabench/1");
    handle(serde_json::from_value::<Envelope>(line).unwrap())
}

fn replay(features: &Value) -> Response {
    request(&json!({
        "op": "replay", "id": "synthetic",
        "history": {"format": "lupabench.history/1", "id": "synthetic", "features": features},
        "options": {"deflection": 0.01, "mesh": true}
    }))
}

fn body(response: Response) -> Body {
    match response {
        Response::Ok { body } => *body,
        other => panic!("expected a body, got {other:?}"),
    }
}

const XY: &str = r#"{"origin": [0, 0, 0], "x": [1, 0, 0], "y": [0, 1, 0], "z": [0, 0, 1]}"#;

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Value {
    json!({"segments": [
        {"type": "line", "start": [x0, y0], "end": [x1, y0]},
        {"type": "line", "start": [x1, y0], "end": [x1, y1]},
        {"type": "line", "start": [x1, y1], "end": [x0, y1]},
        {"type": "line", "start": [x0, y1], "end": [x0, y0]}]})
}

fn extrude(outer: &Value, holes: &Value, operation: &str, from: f64, to: f64) -> Value {
    let frame: Value = serde_json::from_str(XY).unwrap();
    json!({"type": "extrude", "name": "e", "operation": operation, "from": from, "to": to,
        "profiles": [{"frame": frame, "profile": {"outer": outer, "holes": holes}}]})
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * b.abs().max(1.0)
}

/// Every triangle's edge used once each way.
fn closed(body: &Body) -> bool {
    let mesh = body.mesh.as_ref().unwrap();
    let key = |i: u32| {
        let i = i as usize * 3;
        [
            mesh.positions[i],
            mesh.positions[i + 1],
            mesh.positions[i + 2],
        ]
        .map(f64::to_bits)
    };
    let mut directed: Vec<_> = mesh
        .indices
        .chunks_exact(3)
        .flat_map(|t| {
            [
                (key(t[0]), key(t[1])),
                (key(t[1]), key(t[2])),
                (key(t[2]), key(t[0])),
            ]
        })
        .collect();
    directed.sort_unstable();
    directed.windows(2).all(|w| w[0] != w[1])
        && directed
            .iter()
            .all(|&(a, b)| directed.binary_search(&(b, a)).is_ok())
}

#[test]
fn hello_names_remus() {
    let Response::Hello { kernel, .. } = request(&json!({"op": "hello"})) else {
        panic!("no hello")
    };
    assert_eq!(kernel, "remus");
}

#[test]
fn a_pocketed_plate_with_a_slot_hole_matches_its_closed_form() {
    // A 40 x 30 plate 10 thick with a slot hole 12 wide (two half circles
    // r = 6 on an 8-long straight run, wound clockwise as a hole is), then
    // a 12 x 20 pocket 4 deep cut from the top.
    let pi = std::f64::consts::PI;
    let slot = json!({"segments": [
        {"type": "line", "start": [8, 11], "end": [8, 19]},
        {"type": "arc", "start": [8, 19], "end": [20, 19], "center": [14, 19], "radius": 6, "ccw": false},
        {"type": "line", "start": [20, 19], "end": [20, 11]},
        {"type": "arc", "start": [20, 11], "end": [8, 11], "center": [14, 11], "radius": 6, "ccw": false}]});
    let features = json!([
        extrude(
            &rect(0.0, 0.0, 40.0, 30.0),
            &json!([slot]),
            "new",
            0.0,
            10.0
        ),
        extrude(&rect(25.0, 5.0, 37.0, 25.0), &json!([]), "cut", 6.0, 10.0),
    ]);
    let body = body(replay(&features));
    let slot_area = 12.0 * 8.0 + pi * 36.0;
    let expected = (1200.0 - slot_area) * 10.0 - 12.0 * 20.0 * 4.0;
    assert!(
        close(body.volume, expected),
        "volume {} expected {expected}",
        body.volume
    );
    for k in 0..3 {
        assert!(close(body.bbox.min[k], 0.0), "{:?}", body.bbox);
        assert!(
            close(body.bbox.max[k], [40.0, 30.0, 10.0][k]),
            "{:?}",
            body.bbox
        );
    }
    assert!(body.valid, "{:?}", body.invalid_reason);
    assert_eq!(body.face_kinds.get("cylinder"), Some(&2));
    assert!(closed(&body));
}

#[test]
fn a_symmetric_disc_on_a_tilted_frame_has_an_exact_box() {
    // A disc r = 10 on the plane through (5, 0, 0) normal to x, extruded
    // 3 each way: its box is exact from the circle edges.
    let frame = json!({"origin": [5, 0, 0], "x": [0, 1, 0], "y": [0, 0, 1], "z": [1, 0, 0]});
    let features = json!([{"type": "extrude", "operation": "new", "from": -3.0, "to": 3.0,
        "profiles": [{"frame": frame, "profile": {"outer": {"segments": [
            {"type": "circle", "center": [0, 0], "radius": 10, "ccw": true}]}}}]}]);
    let body = body(replay(&features));
    assert!(close(body.volume, std::f64::consts::PI * 100.0 * 6.0));
    for k in 0..3 {
        let (lo, hi) = [(2.0, 8.0), (-10.0, 10.0), (-10.0, 10.0)][k];
        assert!(
            close(body.bbox.min[k], lo) && close(body.bbox.max[k], hi),
            "{:?}",
            body.bbox
        );
    }
}

#[test]
fn a_cut_with_no_body_and_unknown_formats_are_unsupported() {
    let features = json!([extrude(
        &rect(0.0, 0.0, 1.0, 1.0),
        &json!([]),
        "cut",
        0.0,
        1.0
    )]);
    assert!(matches!(replay(&features), Response::Unsupported { .. }));
    let other = request(&json!({"op": "replay", "id": "x",
        "history": {"format": "lupabench.history/9", "features": []},
        "options": {"deflection": 0.1, "mesh": false}}));
    assert!(matches!(other, Response::Unsupported { .. }));
}

#[test]
fn a_disjoint_intersection_is_refused_or_empty_never_a_body() {
    let features = json!([
        extrude(&rect(0.0, 0.0, 1.0, 1.0), &json!([]), "new", 0.0, 1.0),
        extrude(&rect(5.0, 5.0, 6.0, 6.0), &json!([]), "intersect", 0.0, 1.0),
    ]);
    match replay(&features) {
        Response::Ok { body } => assert!(body.volume.abs() < 1e-12, "{}", body.volume),
        Response::Refused { .. } => {}
        other => panic!("{other:?}"),
    }
}
