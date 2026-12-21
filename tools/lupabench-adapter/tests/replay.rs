//! Replays synthetic `lupabench.history/1` histories (written for these
//! tests, no dataset content) through the adapter's request handler and
//! holds each answer to its closed form.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::io::Write as _;
use std::process::{Command, Stdio};

use remus_lupabench_adapter::protocol::{Body, Envelope, Response};
use remus_lupabench_adapter::{handle, handle_line};
use serde_json::{Value, json};

fn request(op: &Value) -> Response {
    let mut line = op.clone();
    line["protocol"] = json!("lupabench/1");
    handle(serde_json::from_value::<Envelope>(line).unwrap())
}

fn replay_request(features: &Value) -> Value {
    json!({
        "protocol": "lupabench/1", "op": "replay", "id": "synthetic",
        "history": {"format": "lupabench.history/1", "id": "synthetic", "features": features},
        "options": {"deflection": 0.01, "mesh": true}
    })
}

fn replay(features: &Value) -> Response {
    request(&replay_request(features))
}

/// The adapter binary's answer to one request line, parsed.
fn wire(request: &Value) -> Value {
    let mut child = Command::new(env!("CARGO_BIN_EXE_remus-lupabench-adapter"))
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    writeln!(child.stdin.take().unwrap(), "{request}").unwrap();
    let out = child.wait_with_output().unwrap();
    assert!(out.status.success());
    let line = String::from_utf8(out.stdout).unwrap();
    assert_eq!(line.trim().lines().count(), 1, "{line}");
    serde_json::from_str(line.trim()).unwrap()
}

/// Every number in `v` is finite and nothing is `null`.
fn assert_no_null(v: &Value, path: &str) {
    match v {
        Value::Null => panic!("null at {path}"),
        Value::Number(n) => assert!(n.as_f64().is_some_and(f64::is_finite), "{path}: {n}"),
        Value::Array(items) => {
            for (i, item) in items.iter().enumerate() {
                assert_no_null(item, &format!("{path}[{i}]"));
            }
        }
        Value::Object(map) => {
            for (key, item) in map {
                assert_no_null(item, &format!("{path}.{key}"));
            }
        }
        Value::Bool(_) | Value::String(_) => {}
    }
}

fn refused(response: Response) -> (String, String) {
    match response {
        Response::Refused { stage, reason } => (stage, reason),
        other => panic!("expected a refusal, got {other:?}"),
    }
}

fn unsupported(response: Response) -> String {
    match response {
        Response::Unsupported { feature, .. } => feature,
        other => panic!("expected unsupported, got {other:?}"),
    }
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

/// One extrude of several hole-free profiles on the XY frame.
fn extrude_many(outers: &[Value], operation: &str, from: f64, to: f64) -> Value {
    let frame: Value = serde_json::from_str(XY).unwrap();
    let profiles: Vec<Value> = outers
        .iter()
        .map(|outer| json!({"frame": frame, "profile": {"outer": outer, "holes": []}}))
        .collect();
    json!({"type": "extrude", "name": "e", "operation": operation, "from": from, "to": to,
        "profiles": profiles})
}

fn assert_box(body: &Body, lo: [f64; 3], hi: [f64; 3]) {
    for k in 0..3 {
        assert!(
            close(body.bbox.min[k], lo[k]) && close(body.bbox.max[k], hi[k]),
            "{:?}",
            body.bbox
        );
    }
}

/// A valid body of `volume` with a closed mesh.
fn assert_sound(body: &Body, volume: f64) {
    assert!(body.valid, "{:?}", body.invalid_reason);
    assert!(
        close(body.volume, volume),
        "volume {} expected {volume}",
        body.volume
    );
    assert!(closed(body));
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
fn a_disjoint_intersection_is_refused_at_its_stage_never_a_body() {
    let features = json!([
        extrude(&rect(0.0, 0.0, 1.0, 1.0), &json!([]), "new", 0.0, 1.0),
        extrude(&rect(5.0, 5.0, 6.0, 6.0), &json!([]), "intersect", 0.0, 1.0),
    ]);
    let (stage, reason) = refused(replay(&features));
    assert_eq!(stage, "boolean:intersect", "{reason}");
    assert!(reason.contains("empty"), "{reason}");
    // On the wire: a refusal, with no null box.
    let line = wire(&replay_request(&features));
    assert_eq!(line["status"], "refused", "{line}");
    assert_eq!(line["stage"], "boolean:intersect", "{line}");
    assert_no_null(&line, "");
}

#[test]
fn a_new_body_after_an_empty_intersection_is_that_body() {
    let features = json!([
        extrude(&rect(0.0, 0.0, 1.0, 1.0), &json!([]), "new", 0.0, 1.0),
        extrude(&rect(5.0, 5.0, 6.0, 6.0), &json!([]), "intersect", 0.0, 1.0),
        extrude(&rect(0.0, 0.0, 2.0, 3.0), &json!([]), "new", 0.0, 4.0),
    ]);
    let body = body(replay(&features));
    assert_sound(&body, 24.0);
    assert_box(&body, [0.0; 3], [2.0, 3.0, 4.0]);
}

#[test]
fn every_number_on_the_wire_is_finite_and_present() {
    let features = json!([extrude(
        &rect(0.0, 0.0, 4.0, 3.0),
        &json!([{"segments": [
            {"type": "circle", "center": [2, 1.5], "radius": 1, "ccw": false}]}]),
        "new",
        0.0,
        2.0
    )]);
    let line = wire(&replay_request(&features));
    assert_eq!(line["status"], "ok", "{line}");
    assert_eq!(line["protocol"], "lupabench/1");
    assert_no_null(&line, "");
    let volume = line["body"]["volume"].as_f64().unwrap();
    assert!(
        close(volume, (12.0 - std::f64::consts::PI) * 2.0),
        "{volume}"
    );
}

#[test]
fn a_body_with_a_number_that_is_not_finite_is_never_written() {
    let features = json!([extrude(
        &rect(0.0, 0.0, 1.0, 1.0),
        &json!([]),
        "new",
        0.0,
        1.0
    )]);
    for poison in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let mut b = body(replay(&features));
        b.bbox.max[1] = poison;
        let response = Response::Ok { body: Box::new(b) };
        assert!(response.to_line().is_err(), "{poison} was written");
    }
}

#[test]
fn two_disjoint_profiles_in_one_extrude_are_a_valid_two_lump_body() {
    let features = json!([extrude_many(
        &[rect(0.0, 0.0, 2.0, 2.0), rect(5.0, 0.0, 8.0, 1.0)],
        "new",
        0.0,
        3.0
    )]);
    let body = body(replay(&features));
    assert_sound(&body, (4.0 + 3.0) * 3.0);
    assert_box(&body, [0.0; 3], [8.0, 2.0, 3.0]);
    assert_eq!(body.faces, 12);
}

#[test]
fn two_disjoint_new_features_are_a_valid_two_lump_body() {
    let features = json!([
        extrude(&rect(0.0, 0.0, 2.0, 2.0), &json!([]), "new", 0.0, 1.0),
        extrude(&rect(0.0, 0.0, 3.0, 3.0), &json!([]), "new", 5.0, 7.0),
    ]);
    let body = body(replay(&features));
    assert_sound(&body, 4.0 + 18.0);
    assert_box(&body, [0.0; 3], [3.0, 3.0, 7.0]);
}

#[test]
fn a_cut_that_splits_a_plate_leaves_a_valid_two_lump_body() {
    let features = json!([
        extrude(&rect(0.0, 0.0, 40.0, 10.0), &json!([]), "new", 0.0, 5.0),
        extrude(&rect(18.0, -1.0, 22.0, 11.0), &json!([]), "cut", -1.0, 6.0),
    ]);
    let body = body(replay(&features));
    assert_sound(&body, 36.0 * 10.0 * 5.0);
    assert_box(&body, [0.0; 3], [40.0, 10.0, 5.0]);
    assert_eq!(body.faces, 12);
}

#[test]
fn a_cavity_stays_with_its_lump() {
    // A 10 mm cube with a sealed 4 mm cavity, beside a 5 mm cube.
    let features = json!([
        extrude(&rect(0.0, 0.0, 10.0, 10.0), &json!([]), "new", 0.0, 10.0),
        extrude(&rect(3.0, 3.0, 7.0, 7.0), &json!([]), "cut", 3.0, 7.0),
        extrude(&rect(20.0, 0.0, 25.0, 5.0), &json!([]), "new", 0.0, 5.0),
    ]);
    let body = body(replay(&features));
    assert_sound(&body, 1000.0 - 64.0 + 125.0);
    assert_box(&body, [0.0; 3], [25.0, 10.0, 10.0]);
    // The cavity went to the cube that holds it, not the other one.
    let history = serde_json::from_value(json!({
        "format": "lupabench.history/1", "features": features}))
    .unwrap();
    let mut topo = remus_topology::Topology::new();
    let solid = remus_lupabench_adapter::replay::replay(&mut topo, &history).unwrap();
    let lumps = remus_lupabench_adapter::lumps::lumps(&mut topo, solid).unwrap();
    let mut cavities: Vec<usize> = lumps
        .iter()
        .map(|&l| topo.solid(l).unwrap().inner_shells().len())
        .collect();
    cavities.sort_unstable();
    assert_eq!(cavities, [0, 1]);
}

/// A loop on the XY frame from its segments.
fn one_loop(segments: &Value) -> Value {
    json!([extrude(
        &json!({"segments": segments}),
        &json!([]),
        "new",
        0.0,
        1.0
    )])
}

#[test]
fn an_arc_of_nearly_a_full_turn_is_never_dropped_as_degenerate() {
    // 359.9999997 degrees of r = 10: its chord (5.2e-8) is under the
    // tolerance, its length is not, so it cannot be dropped; its ends are
    // within the tolerance, so it cannot be built either. Closed by a tiny
    // line, and by a spike out to (20, 0) and back (dropping the arc there
    // leaves a two-line loop of no area, another profile).
    let gap = (360.0_f64 - 359.999_999_7).to_radians();
    let end = [10.0 * (-gap).cos(), 10.0 * (-gap).sin()];
    let arc = json!({"type": "arc", "start": [10.0, 0.0], "end": end, "center": [0, 0],
        "radius": 10, "ccw": true});
    for segments in [
        json!([arc, {"type": "line", "start": end, "end": [10.0, 0.0]}]),
        json!([arc,
            {"type": "line", "start": end, "end": [20.0, 0.0]},
            {"type": "line", "start": [20.0, 0.0], "end": [10.0, 0.0]}]),
    ] {
        let (stage, reason) = refused(replay(&one_loop(&segments)));
        assert_eq!(stage, "profile", "{reason}");
    }
}

#[test]
fn an_arc_whose_end_is_off_its_circle_is_refused() {
    // The end lies 1e-4 outside the circle through the start.
    let segments = json!([
        {"type": "line", "start": [0, 0], "end": [10, 0]},
        {"type": "arc", "start": [10, 0], "end": [0, 10.0001], "center": [0, 0], "radius": 10, "ccw": true},
        {"type": "line", "start": [0, 10.0001], "end": [0, 0]}]);
    let (stage, reason) = refused(replay(&one_loop(&segments)));
    assert_eq!(stage, "profile", "{reason}");
    assert!(reason.contains("off the circle"), "{reason}");
}

#[test]
fn a_loop_with_a_gap_is_refused_not_bridged() {
    // The second line starts 1e-3 from where the first ends.
    let segments = json!([
        {"type": "line", "start": [0, 0], "end": [10, 0]},
        {"type": "line", "start": [10, 0.001], "end": [10, 10]},
        {"type": "line", "start": [10, 10], "end": [0, 0]}]);
    let (stage, reason) = refused(replay(&one_loop(&segments)));
    assert_eq!(stage, "profile", "{reason}");
    assert!(reason.contains("open loop"), "{reason}");
}

#[test]
fn a_loop_that_closes_within_the_tolerance_still_builds() {
    let segments = json!([
        {"type": "line", "start": [0, 0], "end": [10, 0]},
        {"type": "line", "start": [10, 0], "end": [10, 1e-8]},
        {"type": "line", "start": [10, 1e-8], "end": [10, 10]},
        {"type": "line", "start": [10, 10], "end": [0, 0]}]);
    assert_sound(&body(replay(&one_loop(&segments))), 50.0);
}

fn line_with(features: &Value) -> Response {
    handle_line(&replay_request(features).to_string())
}

#[test]
fn an_unknown_feature_type_is_unsupported_and_names_it() {
    let features = json!([
        extrude(&rect(0.0, 0.0, 1.0, 1.0), &json!([]), "new", 0.0, 1.0),
        {"type": "revolve", "axis": [0, 0, 1], "angle": 1.0},
        {"type": "fillet", "radius": 1.0}]);
    assert_eq!(unsupported(line_with(&features)), "revolve");
    let line = wire(&replay_request(&features));
    assert_eq!(line["status"], "unsupported", "{line}");
    assert_eq!(line["feature"], "revolve", "{line}");
}

#[test]
fn an_unknown_segment_type_is_unsupported_and_names_it() {
    let features = one_loop(&json!([
        {"type": "line", "start": [0, 0], "end": [10, 0]},
        {"type": "bspline", "poles": [[10, 0], [5, 5], [0, 0]]}]));
    assert_eq!(unsupported(line_with(&features)), "bspline");
}

#[test]
fn a_malformed_request_is_still_an_error() {
    // A feature with no type, an extrude with no extent, and a line that
    // is not JSON.
    for features in [
        json!([{"operation": "new"}]),
        json!([{"type": "extrude", "operation": "new", "profiles": []}]),
    ] {
        assert!(
            matches!(line_with(&features), Response::Error { .. }),
            "{features}"
        );
    }
    assert!(matches!(handle_line("{not json"), Response::Error { .. }));
    let other = handle_line(r#"{"protocol": "lupabench/2", "op": "hello"}"#);
    assert!(matches!(other, Response::Error { .. }));
}
