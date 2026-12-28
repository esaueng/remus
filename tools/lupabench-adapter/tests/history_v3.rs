//! Replays synthetic `lupabench.history/3` histories (written for these
//! tests, no dataset content): patterns, mirrors, shells and edits by faces,
//! each held to its closed form or to the part drawn as it should come out.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{PI, TAU};

use remus_lupabench_adapter::handle_line;
use remus_lupabench_adapter::protocol::{Body, By, Response};
use serde_json::{Value, json};

fn answer_as(format: &str, features: &Value) -> Response {
    let request = json!({"protocol": "lupabench/1", "op": "replay", "id": "synthetic",
        "history": {"format": format, "id": "synthetic", "features": features},
        "options": {"deflection": 0.01, "mesh": true}});
    handle_line(&request.to_string())
}

fn answer(features: &Value) -> Response {
    answer_as("lupabench.history/3", features)
}

/// The valid body that `features` make.
fn body(features: &Value) -> Body {
    match answer(features) {
        Response::Ok { body } => {
            assert!(body.valid, "{features}: {:?}", body.invalid_reason);
            *body
        }
        other => panic!("{features}: expected a body, got {other:?}"),
    }
}

/// The stage of a refusal, and who refused.
fn refused(features: &Value) -> (String, By) {
    match answer(features) {
        Response::Refused { stage, by, .. } => (stage, by),
        other => panic!("{features}: expected a refusal, got {other:?}"),
    }
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-8 * b.abs().max(1.0)
}

fn assert_volume(features: &Value, volume: f64) {
    let found = body(features).volume;
    assert!(
        close(found, volume),
        "{features}: volume {found}, expected {volume}"
    );
}

/// Both histories make the same part, by volume, area, box and face kinds.
fn assert_same(features: &Value, drawn: &Value) {
    let (a, b) = assert_alike(features, drawn);
    assert_eq!(a.face_kinds, b.face_kinds, "{features}");
}

/// Both histories make the same part, whatever pieces its faces are in.
fn assert_alike(features: &Value, drawn: &Value) -> (Body, Body) {
    let (a, b) = (body(features), body(drawn));
    assert!(
        close(a.volume, b.volume) && close(a.area, b.area),
        "{features}: volume {} and area {}, expected {} and {}",
        a.volume,
        a.area,
        b.volume,
        b.area
    );
    for k in 0..3 {
        assert!(
            close(a.bbox.min[k], b.bbox.min[k]) && close(a.bbox.max[k], b.bbox.max[k]),
            "{features}: {:?}, expected {:?}",
            a.bbox,
            b.bbox
        );
    }
    (a, b)
}

/// `outer` on the plane z = 0, extruded from one height to another.
fn extrude(name: &str, operation: &str, outer: &Value, from: f64, to: f64) -> Value {
    let frame = json!({"origin": [0, 0, 0], "x": [1, 0, 0], "y": [0, 1, 0], "z": [0, 0, 1]});
    json!({"type": "extrude", "name": name, "operation": operation, "from": from, "to": to,
        "profiles": [{"frame": frame, "profile": {"outer": outer, "holes": []}}]})
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Value {
    let points = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]];
    let segments: Vec<Value> = (0..4)
        .map(|i| json!({"type": "line", "start": points[i], "end": points[(i + 1) % 4]}))
        .collect();
    json!({"segments": segments})
}

fn circle(x: f64, y: f64, radius: f64) -> Value {
    json!({"segments": [{"type": "circle", "center": [x, y], "radius": radius, "ccw": true}]})
}

/// A block of 40 x 30 mm on the plane z = 0.
fn block(height: f64) -> Value {
    extrude("block", "new", &rect(0.0, 0.0, 40.0, 30.0), 0.0, height)
}

/// A round hole down from above the block, `floor` below zero for one that
/// goes through.
fn hole(name: &str, x: f64, y: f64, radius: f64, floor: f64) -> Value {
    extrude(name, "cut", &circle(x, y, radius), floor, 50.0)
}

fn through(x: f64, y: f64, z: f64) -> Value {
    json!({"type": "through", "point": [x, y, z]})
}

/// A fillet or a chamfer.
fn blend(kind: &str, size: f64, edges: &[Value]) -> Value {
    let what = if kind == "fillet" {
        "radius"
    } else {
        "distance"
    };
    json!({"type": kind, "name": kind, what: size, "edges": edges})
}

fn move_faces(faces: &[Value], by: [f64; 3]) -> Value {
    json!({"type": "move_faces", "name": "move", "faces": faces, "by": by})
}

fn resize(kind: &str, size: f64, faces: &[Value]) -> Value {
    let what = if kind == "resize_chamfer" {
        "distance"
    } else {
        "radius"
    };
    json!({"type": kind, "name": kind, what: size, "faces": faces})
}

fn shell(thickness: f64, open: &[Value]) -> Value {
    json!({"type": "shell", "name": "shell", "thickness": thickness, "open": open})
}

fn row(names: &[&str], along: &Value) -> Value {
    json!({"type": "linear_pattern", "name": "row",
        "of": {"type": "features", "names": names}, "along": along})
}

const BLOCK: f64 = 40.0 * 30.0 * 10.0;

#[test]
fn a_linear_pattern_repeats_a_cut_in_two_directions() {
    let along = json!([{"step": [10, 0, 0], "count": 4}, {"step": [0, 15, 0], "count": 2}]);
    let part = json!([
        block(10.0),
        hole("hole", 5.0, 7.0, 2.0, -1.0),
        row(&["hole"], &along)
    ]);
    assert_volume(&part, BLOCK - 8.0 * 4.0 * PI * 10.0);
    assert_eq!(body(&part).face_kinds["cylinder"], 8);
}

#[test]
fn a_circular_pattern_turns_a_join_and_the_fillet_on_it() {
    // Posts of radius 2 and height 5 with a round of 1 mm on top, five of
    // them about the middle of the block.
    let part = json!([
        block(10.0),
        extrude("post", "join", &circle(30.0, 15.0, 2.0), 5.0, 15.0),
        blend("fillet", 1.0, &[through(32.0, 15.0, 15.0)]),
        {"type": "circular_pattern", "name": "ring", "angle": TAU / 5.0, "count": 5,
            "of": {"type": "features", "names": ["post", "fillet"]},
            "axis": {"origin": [20, 15, 0], "direction": [0, 0, 1]}},
    ]);
    // What the round takes off a square corner, and how far the middle of
    // that is from the wall.
    let corner = 1.0 - PI / 4.0;
    let middle = (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let post = 4.0 * PI * 5.0 - corner * TAU * (2.0 - middle);
    assert_volume(&part, 5.0f64.mul_add(post, BLOCK));
    assert_eq!(body(&part).face_kinds["torus"], 5);
}

#[test]
fn a_mirror_copies_a_feature_or_the_whole_body() {
    let plane = json!({"origin": [20, 0, 0], "normal": [1, 0, 0]});
    let slot = extrude("slot", "cut", &rect(5.0, 5.0, 8.0, 12.0), 6.0, 20.0);
    let part = json!([block(10.0), slot, {"type": "mirror", "name": "other", "plane": plane,
        "of": {"type": "features", "names": ["slot"]}}]);
    assert_same(
        &part,
        &json!([
            block(10.0),
            slot,
            extrude("drawn", "cut", &rect(32.0, 5.0, 35.0, 12.0), 6.0, 20.0)
        ]),
    );
    let half = json!([
        extrude("half", "new", &rect(0.0, 0.0, 20.0, 30.0), 0.0, 10.0),
        hole("hole", 6.0, 7.0, 2.0, -1.0),
        {"type": "mirror", "name": "other", "plane": plane, "of": {"type": "body"}},
    ]);
    assert_alike(
        &half,
        &json!([
            block(10.0),
            hole("one", 6.0, 7.0, 2.0, -1.0),
            hole("two", 34.0, 7.0, 2.0, -1.0)
        ]),
    );
}

#[test]
fn only_a_feature_that_was_carried_out_once_can_be_copied() {
    let step = json!([{"step": [10, 0, 0], "count": 2}]);
    for (first, names) in [
        (hole("hole", 5.0, 7.0, 2.0, -1.0), vec!["nothing"]),
        (hole("hole", 5.0, 7.0, 2.0, -1.0), vec![]),
        // Two of that name.
        (hole("block", 5.0, 7.0, 2.0, -1.0), vec!["block"]),
        (shell(1.0, &[]), vec!["shell"]),
        // Selected by the whole body, not by a point that can be moved.
        (
            blend("fillet", 1.0, &[json!({"type": "all"})]),
            vec!["fillet"],
        ),
    ] {
        let part = json!([block(10.0), first, row(&names, &step)]);
        assert_eq!(
            refused(&part),
            ("linear_pattern".to_owned(), By::Adapter),
            "{part}"
        );
    }
}

#[test]
fn a_shell_leaves_its_wall_inside() {
    let open = through(20.0, 15.0, 10.0);
    let part = json!([block(10.0), shell(2.0, &[open])]);
    assert_volume(&part, BLOCK - 36.0 * 26.0 * 8.0);
    let closed = json!([block(10.0), shell(2.0, &[])]);
    assert_volume(&closed, BLOCK - 36.0 * 26.0 * 6.0);
    // Two walls leave no room; that is for Remus to find.
    let full = json!([block(10.0), shell(5.0, &[])]);
    assert_eq!(refused(&full), ("shell".to_owned(), By::Kernel));
    // An edge names two faces, and a point beside the part none.
    for point in [through(20.0, 0.0, 10.0), through(20.0, 15.0, 11.0)] {
        let part = json!([block(10.0), shell(2.0, &[point])]);
        assert_eq!(refused(&part), ("select".to_owned(), By::Adapter));
    }
}

#[test]
fn a_moved_plane_goes_along_its_normal() {
    let top = through(20.0, 15.0, 10.0);
    // What goes along the plane does nothing.
    let part = json!([block(10.0), move_faces(&[top], [3.0, 2.0, 1.5])]);
    assert_same(&part, &json!([block(11.5)]));
    // A chamfer beside it is a face like any other, and stays.
    let edge = through(20.0, 0.0, 10.0);
    let part = json!([
        block(10.0),
        blend("chamfer", 2.0, &[edge]),
        move_faces(&[through(20.0, 15.0, 10.0)], [0.0, 0.0, 1.0])
    ]);
    let drawn = json!([
        block(11.0),
        blend("chamfer", 3.0, &[through(20.0, 0.0, 11.0)])
    ]);
    assert_same(&part, &drawn);
}

#[test]
fn a_moved_hole_stays_whole() {
    // Its wall alone is all of a hole that goes through, however far along
    // the axis it is asked to go.
    for along in [0.0, 4.0, -30.0] {
        let part = json!([
            block(10.0),
            hole("hole", 10.0, 10.0, 3.0, -1.0),
            move_faces(&[through(13.0, 10.0, 5.0)], [12.0, 5.0, along])
        ]);
        assert_same(
            &part,
            &json!([block(10.0), hole("hole", 22.0, 15.0, 3.0, -1.0)]),
        );
    }
    // The floor of a blind one goes along, also down.
    let wall = through(13.0, 10.0, 8.0);
    let floor = through(10.0, 10.0, 6.0);
    let blind = hole("hole", 10.0, 10.0, 3.0, 6.0);
    let part = json!([
        block(10.0),
        blind,
        move_faces(&[wall.clone(), floor], [12.0, 5.0, -2.0])
    ]);
    assert_same(
        &part,
        &json!([block(10.0), hole("hole", 22.0, 15.0, 3.0, 4.0)]),
    );
    // Not named, it stays at its height.
    let part = json!([block(10.0), blind, move_faces(&[wall], [12.0, 5.0, -2.0])]);
    assert_same(
        &part,
        &json!([block(10.0), hole("hole", 22.0, 15.0, 3.0, 6.0)]),
    );
}

#[test]
fn deleted_faces_leave_no_gap() {
    let part = json!([
        block(10.0),
        hole("hole", 10.0, 10.0, 3.0, 6.0),
        {"type": "delete_faces", "name": "gone",
            "faces": [through(13.0, 10.0, 8.0), through(10.0, 10.0, 6.0)]},
    ]);
    assert_same(&part, &json!([block(10.0)]));
    // The round of an edge, and one beside a hole that goes with it.
    let edge = through(20.0, 0.0, 10.0);
    let part = json!([
        block(10.0),
        blend("fillet", 2.0, &[edge]),
        hole("hole", 10.0, 15.0, 3.0, -1.0),
        blend("fillet", 1.0, &[through(13.0, 15.0, 10.0)]),
        {"type": "delete_faces", "name": "gone",
            "faces": [through(13.0, 15.0, 5.0),
                through(20.0, 2.0 - 2.0f64.sqrt(), 8.0 + 2.0f64.sqrt())]},
    ]);
    assert_same(&part, &json!([block(10.0)]));
}

#[test]
fn holes_get_another_radius() {
    let holes = |radius: f64| {
        json!([
            block(10.0),
            hole("one", 10.0, 10.0, radius, -1.0),
            hole("two", 28.0, 18.0, radius, 4.0)
        ])
    };
    for radius in [2.0, 4.5] {
        let mut part = holes(3.0);
        part.as_array_mut().unwrap().push(resize(
            "resize_hole",
            radius,
            &[through(13.0, 10.0, 5.0), through(31.0, 18.0, 5.0)],
        ));
        assert_same(&part, &holes(radius));
    }
    let flat = json!([
        block(10.0),
        resize("resize_hole", 2.0, &[through(20.0, 15.0, 10.0)])
    ]);
    assert_eq!(refused(&flat), ("resize_hole".to_owned(), By::Adapter));
}

#[test]
fn blends_get_another_size() {
    let edges = [through(20.0, 0.0, 10.0), through(20.0, 30.0, 10.0)];
    for (kind, resized) in [("fillet", "resize_fillet"), ("chamfer", "resize_chamfer")] {
        // The middle of what the blend leaves of a square corner.
        let in_by = if kind == "fillet" {
            2.0 - 2.0f64.sqrt()
        } else {
            1.0
        };
        let faces = [
            through(20.0, in_by, 10.0 - in_by),
            through(20.0, 30.0 - in_by, 10.0 - in_by),
        ];
        for size in [1.0, 3.5] {
            let part = json!([
                block(10.0),
                blend(kind, 2.0, &edges),
                resize(resized, size, &faces)
            ]);
            let drawn = json!([block(10.0), blend(kind, size, &edges)]);
            assert_same(&part, &drawn);
        }
        let flat = json!([
            block(10.0),
            resize(resized, 1.0, &[through(20.0, 15.0, 10.0)])
        ]);
        assert_eq!(refused(&flat), (resized.to_owned(), By::Adapter));
    }
}

/// The edges round the top of the block, and a point on what a blend of
/// `size` leaves of each.
fn rim(kind: &str, size: f64) -> ([Value; 4], [Value; 4]) {
    let half = 0.5f64.sqrt();
    let in_by = size * if kind == "fillet" { 1.0 - half } else { 0.5 };
    (
        [
            through(20.0, 0.0, 10.0),
            through(40.0, 15.0, 10.0),
            through(20.0, 30.0, 10.0),
            through(0.0, 15.0, 10.0),
        ],
        [
            through(20.0, in_by, 10.0 - in_by),
            through(40.0 - in_by, 15.0, 10.0 - in_by),
            through(20.0, 30.0 - in_by, 10.0 - in_by),
            through(in_by, 15.0, 10.0 - in_by),
        ],
    )
}

#[test]
fn a_round_at_a_corner_ball_changes_alone() {
    let (edges, faces) = rim("fillet", 1.0);
    let all = json!({"type": "all"});
    let part = json!([
        block(10.0),
        blend("fillet", 1.0, std::slice::from_ref(&all)),
        resize("resize_fillet", 2.0, &faces[..1])
    ]);
    // The wide one first: then the others run round its ends.
    let drawn = json!([
        block(10.0),
        blend("fillet", 2.0, &edges[..1]),
        blend("fillet", 1.0, &[all])
    ]);
    assert_same(&part, &drawn);
}

#[test]
fn a_round_that_runs_on_into_another_is_not_that_one() {
    let (edges, faces) = rim("fillet", 1.0);
    let four = [block(10.0), blend("fillet", 1.0, &edges)];
    let gone = json!({"type": "delete_faces", "name": "gone", "faces": [faces[0]]});
    let three = json!([block(10.0), blend("fillet", 1.0, &edges[1..])]);
    assert_same(&json!([four[0], four[1], gone]), &three);
    // Remus has no way to make such a corner of two radii, or to make it
    // again with another one.
    for named in [&faces[..1], &faces[..]] {
        for size in [0.5, 2.0] {
            let part = json!([four[0], four[1], resize("resize_fillet", size, named)]);
            assert_eq!(refused(&part), ("resize_fillet".to_owned(), By::Adapter));
        }
        assert_same(
            &json!([four[0], four[1], resize("resize_fillet", 1.0, named)]),
            &json!(four),
        );
    }
}

#[test]
fn a_chamfer_that_meets_another_is_not_that_one() {
    let (edges, faces) = rim("chamfer", 1.0);
    let part = |named: &[Value]| {
        json!([
            block(10.0),
            blend("chamfer", 1.0, &edges[..2]),
            resize("resize_chamfer", 2.0, named)
        ])
    };
    // What each takes off along its edge, less what both do at the corner.
    assert_volume(
        &part(&faces[..1]),
        BLOCK - 2.0 * 40.0 - 0.5 * 30.0 + 5.0 / 6.0,
    );
    assert_volume(
        &part(&faces[..2]),
        BLOCK - 2.0 * 40.0 - 2.0 * 30.0 + 8.0 / 3.0,
    );
}

#[test]
fn a_chamfer_with_a_hole_in_it_gets_another_size() {
    let part = |size: f64| {
        json!([
            block(10.0),
            blend("chamfer", size, &[through(20.0, 0.0, 10.0)]),
            hole("hole", 20.0, 1.0, 0.4, -1.0)
        ])
    };
    for size in [3.0, 4.5] {
        let mut resized = part(2.0);
        let face = through(5.0, 1.0, 9.0);
        resized
            .as_array_mut()
            .unwrap()
            .push(resize("resize_chamfer", size, &[face]));
        assert_same(&resized, &part(size));
    }
    // A top in the same plane as the chamfer is none.
    let slanted = json!({"origin": [60, 1, 9], "x": [1, 0, 0],
        "y": [0, 0.5f64.sqrt(), 0.5f64.sqrt()], "z": [0, -(0.5f64.sqrt()), 0.5f64.sqrt()]});
    let mut beside = extrude("beside", "join", &rect(-2.0, -2.0, 2.0, 2.0), -5.0, 0.0);
    beside["profiles"][0]["frame"] = slanted;
    let mut both = part(2.0);
    let faces = [through(5.0, 1.0, 9.0), through(60.0, 1.0, 9.0)];
    let steps = both.as_array_mut().unwrap();
    steps.push(beside);
    steps.push(resize("resize_chamfer", 3.0, &faces));
    assert_eq!(refused(&both), ("resize_chamfer".to_owned(), By::Adapter));
}

#[test]
fn an_edit_that_changes_nothing_is_refused_or_leaves_the_part() {
    let top = through(20.0, 15.0, 10.0);
    let still = json!([
        block(10.0),
        move_faces(std::slice::from_ref(&top), [0.0, 0.0, 0.0])
    ]);
    assert_eq!(refused(&still), ("move_faces".to_owned(), By::Adapter));
    let slides = json!([block(10.0), move_faces(&[top], [4.0, 0.0, 0.0])]);
    assert_same(&slides, &json!([block(10.0)]));
    let nothing = json!([block(10.0), move_faces(&[], [0.0, 0.0, 1.0])]);
    assert_eq!(refused(&nothing), ("select".to_owned(), By::Adapter));
}

#[test]
fn a_fillet_without_room_is_refused_by_remus() {
    let part = json!([
        block(10.0),
        blend("fillet", 50.0, &[through(20.0, 0.0, 10.0)])
    ]);
    assert_eq!(refused(&part), ("fillet".to_owned(), By::Kernel));
}

#[test]
fn version_2_has_no_version_3_features() {
    for (name, feature) in [
        ("shell", shell(1.0, &[])),
        ("linear_pattern", row(&["block"], &json!([]))),
        ("move_faces", move_faces(&[], [0.0, 0.0, 1.0])),
    ] {
        let part = json!([block(10.0), feature]);
        match answer_as("lupabench.history/2", &part) {
            Response::Unsupported { feature, .. } => assert_eq!(feature, name),
            other => panic!("expected unsupported, got {other:?}"),
        }
    }
}

#[test]
fn an_unknown_selector_is_unsupported_after_a_refusal_too() {
    let refused = shell(5.0, &[]);
    let unknown = json!({"type": "loop"});
    let mut copied = row(&["block"], &json!([{"step": [1, 0, 0], "count": 2}]));
    copied["of"] = unknown.clone();
    for feature in [
        shell(1.0, std::slice::from_ref(&unknown)),
        move_faces(&[unknown], [0.0, 0.0, 1.0]),
        copied,
    ] {
        match answer(&json!([block(10.0), refused, feature])) {
            Response::Unsupported { feature, .. } => assert_eq!(feature, "loop"),
            other => panic!("expected unsupported, got {other:?}"),
        }
    }
}

#[test]
fn hello_names_every_feature_and_request() {
    let hello = handle_line(r#"{"protocol": "lupabench/1", "op": "hello"}"#);
    let Response::Hello {
        capabilities, jobs, ..
    } = hello
    else {
        panic!("no hello")
    };
    assert_eq!(
        capabilities,
        [
            "extrude",
            "revolve",
            "fillet",
            "chamfer",
            "linear_pattern",
            "circular_pattern",
            "mirror",
            "shell",
            "move_faces",
            "delete_faces",
            "resize_hole",
            "resize_fillet",
            "resize_chamfer"
        ]
    );
    if cfg!(feature = "step") {
        assert_eq!(jobs, ["open", "edit", "measure", "export", "cancel"]);
    }
}
