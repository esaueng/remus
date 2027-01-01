//! Replays synthetic `lupabench.history/2` histories (written for these
//! tests, no dataset content): revolve, fillet and chamfer, each held to
//! its closed form, and the edges a selector names.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

use remus_lupabench_adapter::protocol::{Body, EdgeSelector, Envelope, History, Mesh, Response};
use remus_lupabench_adapter::replay::{self, Refusal};
use remus_lupabench_adapter::select::select;
use remus_lupabench_adapter::{handle, handle_line};
use remus_operations::measure::edge_length;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use serde_json::{Value, json};

fn request(format: &str, features: &Value) -> Value {
    json!({"protocol": "lupabench/1", "op": "replay", "id": "synthetic",
        "history": {"format": format, "id": "synthetic", "features": features},
        "options": {"deflection": 0.01, "mesh": true}})
}

fn answer(features: &Value) -> Response {
    handle_line(&request("lupabench.history/2", features).to_string())
}

fn body(features: &Value) -> Body {
    match answer(features) {
        Response::Ok { body } => *body,
        other => panic!("expected a body, got {other:?}"),
    }
}

/// The stage and reason of a refusal.
fn refused(features: &Value) -> (String, String) {
    match answer(features) {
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

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-8 * b.abs().max(1.0)
}

/// A valid body of `volume` inside exactly the box `lo..hi`.
fn assert_body(body: &Body, volume: f64, lo: [f64; 3], hi: [f64; 3]) {
    assert!(body.valid, "{:?}", body.invalid_reason);
    assert!(
        close(body.volume, volume),
        "volume {} expected {volume}",
        body.volume
    );
    for k in 0..3 {
        assert!(
            close(body.bbox.min[k], lo[k]) && close(body.bbox.max[k], hi[k]),
            "{:?} expected {lo:?}..{hi:?}",
            body.bbox
        );
    }
}

/// The sketch plane `y = 0`: sketch `x` runs along model `x`, sketch `y`
/// along model `z`, so a turn about the model `z` axis starts at `+x`.
fn upright() -> Value {
    json!({"origin": [0, 0, 0], "x": [1, 0, 0], "y": [0, 0, 1], "z": [0, -1, 0]})
}

fn flat() -> Value {
    json!({"origin": [0, 0, 0], "x": [1, 0, 0], "y": [0, 1, 0], "z": [0, 0, 1]})
}

fn polygon(points: &[[f64; 2]]) -> Value {
    let segments: Vec<Value> = (0..points.len())
        .map(|i| json!({"type": "line", "start": points[i], "end": points[(i + 1) % points.len()]}))
        .collect();
    json!({"segments": segments})
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Value {
    polygon(&[[x0, y0], [x1, y0], [x1, y1], [x0, y1]])
}

fn circle(x: f64, y: f64, radius: f64) -> Value {
    json!({"segments": [{"type": "circle", "center": [x, y], "radius": radius, "ccw": true}]})
}

/// `outers`, each a region of its own, on `frame`.
fn profiles(frame: &Value, outers: &[Value]) -> Value {
    outers
        .iter()
        .map(|outer| json!({"frame": frame, "profile": {"outer": outer, "holes": []}}))
        .collect()
}

fn extrude(outer: &Value, operation: &str, from: f64, to: f64) -> Value {
    json!({"type": "extrude", "operation": operation, "from": from, "to": to,
        "profiles": profiles(&flat(), std::slice::from_ref(outer))})
}

/// `outers` on the upright plane turned about the model `z` axis.
fn revolve(outers: &[Value], operation: &str, from: f64, to: f64) -> Value {
    json!({"type": "revolve", "operation": operation, "from": from, "to": to,
        "axis": {"origin": [0, 0, 0], "direction": [0, 0, 1]},
        "profiles": profiles(&upright(), outers)})
}

fn fillet(radius: f64, edges: &Value) -> Value {
    json!({"type": "fillet", "radius": radius, "edges": edges})
}

fn chamfer(distance: f64, edges: &Value) -> Value {
    json!({"type": "chamfer", "distance": distance, "edges": edges})
}

/// A 20 x 12 x 8 block with a corner at the origin.
fn block() -> Value {
    extrude(&rect(0.0, 0.0, 20.0, 12.0), "new", 0.0, 8.0)
}

/// What a square corner loses to a fillet of radius 1, per length.
const CORNER: f64 = 1.0 - FRAC_PI_4;

#[test]
fn a_turn_starts_at_the_sketch_plane_and_is_right_handed() {
    let ring = [rect(3.0, 1.0, 5.0, 2.0)];
    let quarter = (25.0 - 9.0) * PI / 4.0;
    // +x to +y, then on from +y to -x, then back from +x to -y.
    for (from, to, lo, hi) in [
        (0.0, FRAC_PI_2, [0.0, 0.0, 1.0], [5.0, 5.0, 2.0]),
        (FRAC_PI_2, PI, [-5.0, 0.0, 1.0], [0.0, 5.0, 2.0]),
        (-FRAC_PI_2, 0.0, [0.0, -5.0, 1.0], [5.0, 0.0, 2.0]),
    ] {
        let body = body(&json!([revolve(&ring, "new", from, to)]));
        assert_body(&body, quarter, lo, hi);
    }
    // About the opposite direction the same angles run the other way.
    let mut back = revolve(&ring, "new", 0.0, FRAC_PI_2);
    back["axis"]["direction"] = json!([0, 0, -1]);
    assert_body(
        &body(&json!([back])),
        quarter,
        [0.0, -5.0, 1.0],
        [5.0, 0.0, 2.0],
    );
}

#[test]
fn an_axis_direction_rounded_from_a_unit_vector_moves_nothing_along_it() {
    // Far along the axis, a rounding error of the direction would lift the
    // turned sketch by 1e-5.
    let mut ring = revolve(&[rect(3.0, 1.0, 5.0, 2.0)], "new", FRAC_PI_2, PI);
    ring["axis"] = json!({"origin": [0, 0, 10_000], "direction": [0, 0, 1.000_000_000_5]});
    assert_body(
        &body(&json!([ring])),
        4.0 * PI,
        [-5.0, 0.0, 1.0],
        [0.0, 5.0, 2.0],
    );
}

#[test]
fn a_full_turn_of_a_half_disc_is_a_ball() {
    let half = json!({"segments": [
        {"type": "arc", "start": [0, -2], "end": [0, 2], "center": [0, 0], "radius": 2, "ccw": true},
        {"type": "line", "start": [0, 2], "end": [0, -2]}]});
    // Written as two angles, a full turn may be rounding past one.
    for (from, to) in [(0.0, TAU), (-1.0, TAU - 1.0 + 4e-16)] {
        let body = body(&json!([revolve(
            std::slice::from_ref(&half),
            "new",
            from,
            to
        )]));
        assert_body(&body, 32.0 * PI / 3.0, [-2.0; 3], [2.0; 3]);
    }
}

/// Mesh edges that are not run once each way, between corners told apart by
/// where they are. A closed mesh has none.
fn open_edges(mesh: &Mesh) -> usize {
    let mut places = HashMap::new();
    let corners: Vec<usize> = mesh
        .positions
        .chunks_exact(3)
        .map(|p| {
            let next = places.len();
            let place = [p[0], p[1], p[2]].map(|c| (c * 1e7).round() as i64);
            *places.entry(place).or_insert(next)
        })
        .collect();
    let mut runs: HashMap<(usize, usize), i32> = HashMap::new();
    for t in mesh.indices.chunks_exact(3) {
        let [a, b, c] = [t[0], t[1], t[2]].map(|i| corners[i as usize]);
        for (from, to) in [(a, b), (b, c), (c, a)] {
            *runs.entry((from.min(to), from.max(to))).or_default() +=
                if from < to { 1 } else { -1 };
        }
    }
    runs.values().filter(|&&n| n != 0).count()
}

#[test]
fn a_part_turn_of_a_profile_with_an_edge_on_the_axis_is_sound() {
    // A bar and a cone, each sketched against the axis. The kernel's default
    // layout keeps faces of no area there, which its validator refuses.
    let bar = (rect(0.0, 0.0, 10.0, 8.0), 800.0 * PI);
    let cone = (polygon(&[[0.0, 0.0], [6.0, 0.0], [0.0, 9.0]]), 108.0 * PI);
    for (outline, full) in [bar, cone] {
        for (from, to) in [(0.0, FRAC_PI_2), (-1.0, 0.0), (0.5, 0.5 + PI), (0.0, 5.0)] {
            let part = body(&json!([revolve(
                std::slice::from_ref(&outline),
                "new",
                from,
                to
            )]));
            assert!(part.valid, "{from}..{to}: {:?}", part.invalid_reason);
            let volume = full * (to - from) / TAU;
            assert!(close(part.volume, volume), "{} for {volume}", part.volume);
            assert_eq!(open_edges(&part.mesh.unwrap()), 0, "{from}..{to}");
        }
    }
}

#[test]
fn a_ring_bulges_past_its_edges_only_where_it_has_material() {
    // Around a tilted axis no edge of the torus reaches its box.
    let tube = 1.0;
    let mut ring = revolve(&[circle(4.0, 0.0, tube)], "new", 0.0, TAU);
    ring["axis"]["direction"] = json!([0.6, 0, 0.8]);
    ring["profiles"][0]["frame"] =
        json!({"origin": [0, 0, 0], "x": [0.8, 0, -0.6], "y": [0.6, 0, 0.8], "z": [0, -1, 0]});
    let volume = TAU * 4.0 * PI * tube * tube;
    let reach = [4.0 * 0.8 + tube, 4.0 + tube, 4.0 * 0.6 + tube];
    assert_body(&body(&json!([ring])), volume, reach.map(|c| -c), reach);
    // Half a turn has nothing on the far side of its caps.
    assert_body(
        &body(&json!([revolve(&[circle(4.0, 0.0, tube)], "new", 0.0, PI)])),
        volume / 2.0,
        [-5.0, 0.0, -1.0],
        [5.0, 5.0, 1.0],
    );
}

#[test]
fn a_huge_ring_that_barely_tilts_has_the_box_of_its_tilt() {
    // Tilted 8e-10 rad, a ring 1e7 across still rises 8e-3 at its far side.
    let (tilt, toward) = (8e-10_f64, PI / 32.0);
    let level = [toward.cos(), toward.sin()];
    let axis = [tilt.sin() * level[0], tilt.sin() * level[1], tilt.cos()];
    let out = [tilt.cos() * level[0], tilt.cos() * level[1], -tilt.sin()];
    let normal = [level[1], -level[0], 0.0];
    let mut ring = revolve(&[circle(1e7, 0.0, 10.0)], "new", 0.0, TAU);
    ring["axis"]["direction"] = json!(axis);
    ring["profiles"][0]["frame"] = json!({"origin": [0, 0, 0], "x": out, "y": axis, "z": normal});
    let mut line = request("lupabench.history/2", &json!([ring]));
    line["options"]["mesh"] = json!(false);
    let Response::Ok { body } = handle_line(&line.to_string()) else {
        panic!("no body")
    };
    let reach = 1e7_f64.mul_add(tilt.sin(), 10.0);
    assert!((body.bbox.max[2] - reach).abs() < 1e-8, "{:?}", body.bbox);
    assert!((body.bbox.min[2] + reach).abs() < 1e-8, "{:?}", body.bbox);
}

#[test]
fn turned_profiles_unite_and_combine_with_the_body() {
    // Two overlapping rings joined to a shaft, then a groove cut by a turn.
    let features = json!([
        extrude(&circle(0.0, 0.0, 2.0), "new", 0.0, 10.0),
        revolve(
            &[rect(1.0, 2.0, 4.0, 4.0), rect(1.0, 3.0, 4.0, 5.0)],
            "join",
            0.0,
            TAU
        ),
        revolve(&[rect(1.0, 7.0, 3.0, 8.0)], "cut", 0.0, TAU),
    ]);
    let volume = PI * (4.0 * 10.0 + (16.0 - 4.0) * 3.0 - (4.0 - 1.0));
    assert_body(
        &body(&features),
        volume,
        [-4.0, -4.0, 0.0],
        [4.0, 4.0, 10.0],
    );
}

#[test]
fn an_extent_that_is_empty_or_past_a_turn_is_refused() {
    let ring = [rect(3.0, 1.0, 5.0, 2.0)];
    for (from, to) in [(1.0, 1.0), (1.0, 0.0), (0.0, 6.3)] {
        let (stage, reason) = refused(&json!([revolve(&ring, "new", from, to)]));
        assert_eq!(stage, "revolve", "{reason}");
    }
}

#[test]
fn one_named_edge_is_rounded_or_bevelled() {
    let hi = [20.0, 12.0, 8.0];
    let whole = 20.0 * 12.0 * 8.0;
    for edges in [
        json!([{"type": "through", "point": [20, 12, 3]}]),
        json!([{"type": "nearest", "point": [21, 13, 4]}]),
        // Naming an edge twice changes nothing.
        json!([{"type": "through", "point": [20, 12, 3]}, {"type": "nearest", "point": [20, 12, 4]}]),
    ] {
        let round = body(&json!([block(), fillet(2.0, &edges)]));
        assert_body(&round, whole - CORNER * 4.0 * 8.0, [0.0; 3], hi);
        assert_eq!(round.face_kinds["cylinder"], 1);
        let bevel = body(&json!([block(), chamfer(2.0, &edges)]));
        assert_body(&bevel, whole - 2.0 * 8.0, [0.0; 3], hi);
        assert_eq!(bevel.faces, 7);
    }
}

#[test]
fn a_direction_names_edges_by_where_they_run_or_lie() {
    let whole = 20.0 * 12.0 * 8.0;
    let hi = [20.0, 12.0, 8.0];
    // The four uprights, whichever way the direction points.
    for z in [1, -1] {
        let edges = json!([{"type": "parallel", "direction": [0, 0, z]}]);
        let round = body(&json!([block(), fillet(1.0, &edges)]));
        assert_body(&round, whole - 4.0 * CORNER * 8.0, [0.0; 3], hi);
    }
    // The four edges of the top, mitred where the bevels meet.
    let top = json!([{"type": "face", "direction": [0, 0, 1]}]);
    let bevel = body(&json!([block(), chamfer(1.5, &top)]));
    let lost = (20.0 + 12.0) * 1.5 * 1.5 - 4.0 / 3.0 * 1.5_f64.powi(3);
    assert_body(&bevel, whole - lost, [0.0; 3], hi);
    // The edges whose centres are farthest along a slanted direction: one.
    let far = json!([{"type": "extreme", "direction": [0.6, 0, 0.8]}]);
    let round = body(&json!([block(), fillet(1.0, &far)]));
    assert_body(&round, whole - CORNER * 12.0, [0.0; 3], hi);
}

#[test]
fn every_edge_of_a_block_rounds_to_a_pebble() {
    let r: f64 = 1.5;
    let body = body(&json!([block(), fillet(r, &json!([{"type": "all"}]))]));
    let [a, b, c] = [20.0, 12.0, 8.0].map(|side| side - 2.0 * r);
    let volume = a * b * c
        + 2.0 * r * (a * b + b * c + c * a)
        + PI * r * r * (a + b + c)
        + 4.0 / 3.0 * PI * r.powi(3);
    assert_body(&body, volume, [0.0; 3], [20.0, 12.0, 8.0]);
    let kinds: Vec<_> = body.face_kinds.iter().map(|(k, &n)| (&**k, n)).collect();
    assert_eq!(kinds, [("cylinder", 12), ("plane", 6), ("sphere", 8)]);
}

#[test]
fn fillets_beside_a_sharp_edge_run_on_until_they_meet() {
    // All four edges of the top: each corner is where two quarter-round
    // grooves cross, not a ball. Across a mitre of two equal runs, a corner
    // takes back twice the first moment of what an edge loses.
    let r: f64 = 1.5;
    let top = json!([{"type": "face", "direction": [0, 0, 1]}]);
    let round = body(&json!([block(), fillet(r, &top)]));
    let spandrel = r.powi(3) * (10.0 - 3.0 * PI) / 12.0;
    let lost = CORNER * r * r * 2.0 * (20.0 + 12.0) - 4.0 * 2.0 * spandrel;
    assert_body(
        &round,
        20.0 * 12.0 * 8.0 - lost,
        [0.0; 3],
        [20.0, 12.0, 8.0],
    );
    let kinds: Vec<_> = round.face_kinds.iter().map(|(k, &n)| (&**k, n)).collect();
    assert_eq!(kinds, [("cylinder", 4), ("plane", 6)]);
    // Such a corner that Remus cannot build is refused, never rounded.
    let wedge = polygon(&[[0.0, 0.0], [20.0, 0.0], [0.0, 12.0]]);
    let (stage, reason) = refused(&json!([extrude(&wedge, "new", 0.0, 8.0), fillet(r, &top)]));
    assert_eq!(stage, "fillet", "{reason}");
}

#[test]
fn an_inside_corner_is_filled() {
    let ell = polygon(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 4.0],
        [4.0, 4.0],
        [4.0, 10.0],
        [0.0, 10.0],
    ]);
    let edges = json!([{"type": "through", "point": [4, 4, 2.5]}]);
    let area = 10.0 * 4.0 + 4.0 * 6.0;
    let box_ = ([0.0; 3], [10.0, 10.0, 5.0]);
    let base = extrude(&ell, "new", 0.0, 5.0);
    let round = body(&json!([base, fillet(2.0, &edges)]));
    assert_body(&round, 5.0 * (area + CORNER * 4.0), box_.0, box_.1);
    let bevel = body(&json!([base, chamfer(2.0, &edges)]));
    assert_body(&bevel, 5.0 * (area + 2.0), box_.0, box_.1);
}

#[test]
fn a_blend_runs_on_around_a_tangent_outline() {
    // A slot 10 long between two half discs of radius 4; one straight edge
    // of its top names the whole outline.
    let slot = json!({"segments": [
        {"type": "line", "start": [0, -4], "end": [10, -4]},
        {"type": "arc", "start": [10, -4], "end": [10, 4], "center": [10, 0], "radius": 4, "ccw": true},
        {"type": "line", "start": [10, 4], "end": [0, 4]},
        {"type": "arc", "start": [0, 4], "end": [0, -4], "center": [0, 0], "radius": 4, "ccw": true}]});
    let edges = json!([{"type": "through", "point": [5, -4, 6]}]);
    let base = extrude(&slot, "new", 0.0, 6.0);
    let whole = (80.0 + 16.0 * PI) * 6.0;
    let (lo, hi) = ([-4.0, -4.0, 0.0], [14.0, 4.0, 6.0]);
    // Pappus: what a corner loses, at its centroid's radius, all the way
    // round, plus the two straights.
    let lost = |area: f64, inset: f64| area * (20.0 + TAU * (4.0 - inset));
    let round = body(&json!([base, fillet(1.0, &edges)]));
    let inset = (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    assert_body(&round, whole - lost(CORNER, inset), lo, hi);
    let bevel = body(&json!([base, chamfer(1.0, &edges)]));
    assert_body(&bevel, whole - lost(0.5, 1.0 / 3.0), lo, hi);
}

/// The edges `selector` names on the body `features` build, with their
/// total length.
fn named(features: &Value, selector: &Value) -> Result<(Vec<EdgeId>, f64), Refusal> {
    let history: History =
        serde_json::from_value(json!({"format": "lupabench.history/2", "features": features}))
            .unwrap();
    let mut topo = Topology::new();
    let solid = replay::replay(&mut topo, &history).unwrap();
    let selector: EdgeSelector = serde_json::from_value(selector.clone()).unwrap();
    let edges = select(&topo, solid, &[selector])?.edges;
    let length = edges.iter().map(|&e| edge_length(&topo, e).unwrap()).sum();
    Ok((edges, length))
}

#[test]
fn an_edge_kept_in_pieces_is_named_by_its_own_centre() {
    // A turn of 2.5 rad: Remus keeps each of its walls and rims in several
    // pieces, and the slanted wall as splines.
    let angle: f64 = 2.5;
    let wedge = polygon(&[[3.0, 0.0], [6.0, 0.0], [5.0, 2.0], [3.0, 2.0]]);
    let part = json!([revolve(&[wedge], "new", 0.0, angle)]);
    for (radius, z) in [(6.0, 0.0), (5.0, 2.0), (3.0, 0.0), (3.0, 2.0)] {
        let half: f64 = angle / 2.0;
        let reach = radius * half.sin() / half;
        let centre = [reach * half.cos(), reach * half.sin(), z];
        let (edges, length) = named(&part, &json!({"type": "nearest", "point": centre})).unwrap();
        assert!(edges.len() > 1, "radius {radius}: {edges:?}");
        assert!((length - radius * angle).abs() < 1e-6, "{length}");
    }
    // The bottom is one face: its two rims and its two straight ends.
    let (_, length) = named(&part, &json!({"type": "face", "direction": [0, 0, -1]})).unwrap();
    assert!((length - (9.0 * angle + 6.0)).abs() < 1e-6, "{length}");
    // No seam between the pieces of a wall is an edge.
    let (_, length) = named(&part, &json!({"type": "all"})).unwrap();
    let outline = 3.0 + 5.0_f64.sqrt() + 2.0 + 2.0;
    assert!(
        (length - (17.0 * angle + 2.0 * outline)).abs() < 1e-6,
        "{length}"
    );
}

#[test]
fn walls_are_one_face_only_as_far_as_they_lie_on_one_surface() {
    // The outline has a point at (100, 100). On a straight run the two walls
    // are one, and so are their top edges. Off it by 5e-5 at the far end,
    // the walls turn by less than any angle told apart at the point itself,
    // but they are two, and the point names two edges.
    let part = |end: f64| json!([extrude(&split_wall(100.0, end), "new", 0.0, 10.0)]);
    let point = json!({"type": "through", "point": [100, 100, 10]});
    let (edges, length) = named(&part(100.0), &point).unwrap();
    assert_eq!(edges.len(), 2);
    assert!((length - 200.0).abs() < 1e-9, "{length}");
    let Err(Refusal::Refused { stage, reason }) = named(&part(100.000_05), &point) else {
        panic!("a bent wall was read as one face")
    };
    assert_eq!(stage, "select");
    assert!(reason.contains("ambiguous"), "{reason}");
    // A piece 10 long that is off the wall by no more than 8e-7 is part of it.
    let (edges, _) = named(
        &json!([extrude(&split_wall(10.0, 100.000_015), "new", 0.0, 10.0)]),
        &json!({"type": "through", "point": [10, 100, 10]}),
    )
    .unwrap();
    assert_eq!(edges.len(), 2);
}

/// `outer` extruded by 10 on a plane at `origin`, turned to `x`, `y`, `z`.
fn placed(outer: &Value, origin: [f64; 3], [x, y, z]: [[f64; 3]; 3]) -> Value {
    let mut part = extrude(outer, "new", 0.0, 10.0);
    part["profiles"][0]["frame"] = json!({"origin": origin, "x": x, "y": y, "z": z});
    json!([part])
}

/// A plate 200 x 100 whose far wall is in two pieces that meet at `at`, the
/// second running on to `end`.
fn split_wall(at: f64, end: f64) -> Value {
    polygon(&[
        [0.0, 0.0],
        [200.0, 0.0],
        [200.0, end],
        [at, 100.0],
        [0.0, 100.0],
    ])
}

const SQUARE: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

/// What `selector` names on `outline` extruded by 10, which must not depend
/// on where the outline starts or which way round it runs: the length, or
/// `None` when it is refused as ambiguous.
fn named_from_anywhere(outline: &[[f64; 2]], selector: &Value) -> Option<f64> {
    let mut answers = Vec::new();
    for back in [false, true] {
        for start in 0..outline.len() {
            let mut outline = outline.to_vec();
            outline.rotate_left(start);
            if back {
                outline.reverse();
            }
            let part = json!([extrude(&polygon(&outline), "new", 0.0, 10.0)]);
            answers.push(match named(&part, selector) {
                Ok((_, length)) => Some(length),
                Err(Refusal::Refused { stage, reason }) => {
                    assert_eq!(stage, "select");
                    assert!(reason.contains("ambiguous"), "{reason}");
                    None
                }
                Err(other) => panic!("{other:?}"),
            });
        }
    }
    let first = answers[0];
    for answer in answers {
        match (first, answer) {
            (Some(a), Some(b)) => assert!((a - b).abs() < 1e-9, "{a} {b} {outline:?}"),
            _ => assert_eq!(first, answer, "{outline:?}"),
        }
    }
    first
}

fn through(x: f64, y: f64) -> Value {
    json!({"type": "through", "point": [x, y, 10]})
}

#[test]
fn a_piece_on_each_of_two_walls_is_refused_whatever_is_named() {
    // Two walls that bend at (101, 100), 5e-5 off each other at the ends. A
    // point 1 before or past the bend cuts a piece off one of them that is
    // within 5e-7 of the other too, so it could belong to either.
    let rise = 0.000_049_5 / 99.0;
    let bend = [101.0, 100.0];
    let past = [102.0, 100.0 + rise];
    // The long edge without the piece is a different nearest edge than with
    // it, which other selectors must not hide.
    let nearest = json!({"type": "nearest", "point": [73, 52, 10]});
    let outline = |wall: &[[f64; 2]]| {
        let mut outline = vec![[0.0, 0.0], [200.0, 0.0], [200.0, 100.000_049_5]];
        outline.extend(wall);
        outline.push([0.0, 100.0]);
        outline
    };
    for wall in [[bend, [100.0, 100.0]], [past, bend]] {
        for selector in [
            through(wall[0][0], wall[0][1]),
            through(wall[1][0], wall[1][1]),
            through(50.0, 100.0),
            through(50.0, 0.0),
            nearest.clone(),
            json!({"type": "all"}),
        ] {
            let length = named_from_anywhere(&outline(&wall), &selector);
            assert_eq!(length, None, "{wall:?} {selector}");
        }
    }
    // Without the piece there are two walls and nothing to doubt but the
    // bend itself.
    let two = outline(&[bend]);
    assert_eq!(named_from_anywhere(&two, &through(101.0, 100.0)), None);
    let length = named_from_anywhere(&two, &through(50.0, 100.0)).unwrap();
    assert!((length - 200.0).abs() < 1e-9, "{length}");
}

#[test]
fn a_wall_is_one_face_when_any_of_its_pieces_holds_them_all() {
    // The last piece lies on y = 0, which holds the other three to 9e-7. No
    // two of those hold each other, so nothing joined pair by pair does.
    let wall = [[200.0, 0.0], [101.0, -9e-7], [100.0, -2e-7]];
    let mut outline = vec![[0.0, -100.0], [300.0, -100.0], [300.0, 0.0]];
    outline.extend(wall);
    outline.push([0.0, 8e-7]);
    for [x, y] in wall {
        let length = named_from_anywhere(&outline, &through(x, y)).unwrap();
        assert!((length - 300.0).abs() < 1e-9, "{length}");
    }
}

/// An outline whose upper wall runs through `wall`, from right to left, and
/// whose lower one is not parallel to anything.
fn under(wall: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let (right, left) = (wall[0][0], wall[wall.len() - 1][0]);
    let mut outline = vec![[left, -2.0 * right], [right, -right]];
    outline.extend(wall);
    outline
}

#[test]
fn an_edge_in_pieces_is_parallel_to_what_all_of_it_is_parallel_to() {
    // All on the line from end to end to 1e-6: that line decides, however
    // the short piece in the middle runs, here at 9e-6.
    let straight = under(&[[300.0, 0.0], [100.1, 9e-7], [100.0, 0.0], [0.0, 0.0]]);
    // Off that line by 1.5e-6, each piece within 7.1e-7 rad of it.
    let bowed = under(&[
        [300.0, 0.0],
        [200.0, 0.0],
        [101.0, -9e-7],
        [100.0, -2e-7],
        [0.0, 8e-7],
    ]);
    // Off it by 1.5e-6 too, each piece more than 1e-6 rad from it.
    let bent = under(&[
        [0.6, 0.0],
        [0.45, 1.5e-6],
        [0.3, 0.5e-6],
        [0.1, 0.25e-6],
        [0.0, 0.0],
    ]);
    for (outline, slope, expected) in [
        (&straight, 0.0, Some(600.0)),
        (&straight, 0.99e-6, Some(600.0)),
        (&bowed, 0.0, Some(600.0)),
        // Some of the pieces, and not the others.
        (&bowed, 0.995e-6, None),
        // None of the pieces, and yet the line from end to end.
        (&bent, 0.0, None),
    ] {
        let (sin, cos) = f64::sin_cos(slope);
        let selector = json!({"type": "parallel", "direction": [cos, sin, 0]});
        let length = named_from_anywhere(outline, &selector);
        match (length, expected) {
            (Some(a), Some(b)) => assert!((a - b).abs() < 1e-9, "{outline:?} {slope}: {a}"),
            _ => assert_eq!(length, expected, "{outline:?} {slope}"),
        }
    }
    // Neither the line nor, off it, any piece.
    for (outline, slope) in [(&straight, 1.01e-6), (&bowed, 2e-6), (&bent, -5e-5)] {
        let (sin, cos) = f64::sin_cos(slope);
        let selector = json!({"type": "parallel", "direction": [cos, sin, 0]});
        for back in [false, true] {
            for start in 0..outline.len() {
                let mut outline = outline.clone();
                outline.rotate_left(start);
                if back {
                    outline.reverse();
                }
                let part = json!([extrude(&polygon(&outline), "new", 0.0, 10.0)]);
                let Err(Refusal::Refused { reason, .. }) = named(&part, &selector) else {
                    panic!("an edge was named from {start} at {slope}")
                };
                assert!(reason.contains("names no sharp edge"), "{slope}: {reason}");
            }
        }
    }
}

#[test]
fn a_bend_at_the_limit_reads_the_same_from_every_start() {
    // Walls whose pieces part by 1e-6 to the last digit. Whether that is one
    // wall is for rounding to say, but not for where the outline starts.
    let slanted = [
        [0.0, -100.0],
        [200.0, 150.0],
        [200.0, 200.0],
        [130.035_4, 130.035_401_414_213_57],
        [130.0, 130.000_000_636_396_1],
        [30.0, 30.000_000_636_396_102],
        [0.0, 0.0],
    ];
    let half = std::f64::consts::FRAC_1_SQRT_2;
    named_from_anywhere(
        &slanted,
        &json!({"type": "parallel", "direction": [half, half, 0]}),
    );
    let start = [[0.0, -40.0], [20.0, -20.0]];
    for wall in [
        [
            [20.0, 1.057_130_575_560_676_6e-6],
            [9.722_280_266_311_73, 0.0],
            [0.0, 0.0],
        ],
        [
            [20.0, 0.0],
            [12.767_049_355_450_773, 0.0],
            [0.0, 1.765_123_250_920_035e-6],
        ],
    ] {
        let outline: Vec<[f64; 2]> = start.into_iter().chain(wall).collect();
        named_from_anywhere(&outline, &through(wall[1][0], 0.0));
    }
}

#[test]
fn a_selector_in_doubt_is_not_hidden_by_others() {
    // The plate has walls of 100 and 40 with a piece of 6 on both. The two
    // points name both edges that could be the nearest.
    let plate = polygon(&[
        [0.0, 0.0],
        [146.0, 0.0],
        [146.0, 100.000_005],
        [106.0, 100.0],
        [100.0, 100.0],
        [0.0, 100.0],
    ]);
    let edges = json!([
        {"type": "nearest", "point": [73, 52, 10]},
        through(73.0, 0.0),
        through(50.0, 100.0),
    ]);
    let (stage, reason) = refused(&json!([
        extrude(&plate, "new", 0.0, 10.0),
        chamfer(1.0, &edges)
    ]));
    assert_eq!(stage, "select");
    assert!(reason.contains("ambiguous"), "{reason}");
}

#[test]
fn a_piece_as_near_to_one_wall_as_to_another_belongs_to_neither() {
    // A facet of 1 between two wings that fall away from it alike.
    let h = -31.0 / f64::from(1 << 23);
    let outline = [
        [-31.5, -100.0],
        [31.5, -100.0],
        [31.5, h],
        [0.5, 0.0],
        [-0.5, 0.0],
        [-31.5, h],
    ];
    for x in [0.5, -0.5] {
        assert_eq!(named_from_anywhere(&outline, &through(x, 0.0)), None);
    }
}

/// The axes turned by 0.2 about `x` and then by 0.7 about `z`.
fn leaning() -> [[f64; 3]; 3] {
    let ((sb, cb), (sa, ca)) = (0.2_f64.sin_cos(), 0.7_f64.sin_cos());
    [
        [ca, sa, 0.0],
        [-sa * cb, ca * cb, sb],
        [sa * sb, -ca * sb, cb],
    ]
}

#[test]
fn a_flat_wall_far_from_the_origin_is_still_one_face() {
    // Close to 1 km out along every axis, however short one of its pieces.
    // The direction of one 2e-3 long is only good to 1e-7 there, 2e-5 across
    // the other.
    let origin = [999_700.123_4, -999_700.567_8, 999_700.9];
    let [x, y, z] = leaning();
    for at in [100.0_f64, 10.0, 0.2, 0.002, 199.998] {
        let point: Vec<f64> = (0..3)
            .map(|k| 10.0_f64.mul_add(z[k], at.mul_add(x[k], 100.0_f64.mul_add(y[k], origin[k]))))
            .collect();
        let (edges, length) = named(
            &placed(&split_wall(at, 100.0), origin, leaning()),
            &json!({"type": "through", "point": point}),
        )
        .unwrap();
        assert_eq!(edges.len(), 2, "{at}");
        assert!((length - 200.0).abs() < 1e-8, "{at}: {length}");
    }
}

#[test]
fn a_slanted_wall_turned_in_two_pieces_is_one_face() {
    // A cone by its generator, 130 long with a point near its foot, turned
    // by 2 rad 900 m out. The start cap has the generator for an edge. Then
    // the same with the short piece's foot off the line of the long one.
    let origin = [900_000.123, -900_000.456, 900_000.789];
    for (short, off, pieces) in [
        (50.0, 0.0, Some(2)),
        (0.002, 0.0, Some(2)),
        (0.000_1, 0.0, Some(2)),
        (50.0, 5e-7, Some(2)),
        (50.0, 5e-6, None),
        (0.002, 5e-6, None),
    ] {
        let along: f64 = short / 130.0;
        let at = [50.0_f64.mul_add(-along, 100.0), 120.0 * along];
        let foot = [100.0 + off * 12.0 / 13.0, off * 5.0 / 13.0];
        let outline = polygon(&[[20.0, 0.0], foot, at, [50.0, 120.0], [20.0, 120.0]]);
        let mut part = revolve(&[outline], "new", 0.0, 2.0);
        part["axis"]["origin"] = json!(origin);
        part["profiles"][0]["frame"]["origin"] = json!(origin);
        let point = [origin[0] + at[0], origin[1], origin[2] + at[1]];
        let found = named(&json!([part]), &json!({"type": "through", "point": point}));
        match (found, pieces) {
            (Ok((edges, length)), Some(pieces)) => {
                assert_eq!(edges.len(), pieces, "{short} {off}");
                assert!((length - 130.0).abs() < 1e-8, "{short} {off}: {length}");
            }
            (Err(Refusal::Refused { reason, .. }), None) => {
                assert!(reason.contains("ambiguous"), "{short} {off}: {reason}");
            }
            (found, _) => panic!("{short} {off}: {found:?}"),
        }
    }
}

#[test]
fn a_bend_is_no_less_a_bend_far_from_the_origin() {
    // Two arcs that carry on from each other at (0, 0), of radii 8e-7 apart:
    // 1.4e-6 apart by the end of the arc.
    let radii = [100.0, 100.000_000_8];
    let half = std::f64::consts::FRAC_1_SQRT_2;
    let ends = [
        [-radii[0] * half, -radii[0] * (1.0 + half)],
        [radii[1] * half, -radii[1] * (1.0 + half)],
    ];
    let round = json!({"segments": [
        {"type": "arc", "start": ends[1], "end": [0, 0], "center": [0, -radii[1]],
            "radius": radii[1], "ccw": true},
        {"type": "arc", "start": [0, 0], "end": ends[0], "center": [0, -radii[0]],
            "radius": radii[0], "ccw": true},
        {"type": "line", "start": ends[0], "end": ends[1]}]});
    let shapes = [
        (split_wall(100.0, 100.000_005), [100.0, 100.0]),
        (split_wall(10.0, 100.000_04), [10.0, 100.0]),
        (round, [0.0, 0.0]),
    ];
    for (outer, at) in &shapes {
        for axis in 0..3 {
            let mut origin = [0.0; 3];
            origin[axis] = 999_000.0;
            let point = [origin[0] + at[0], origin[1] + at[1], origin[2] + 10.0];
            let through = json!({"type": "through", "point": point});
            let Err(Refusal::Refused { stage, reason }) =
                named(&placed(outer, origin, SQUARE), &through)
            else {
                panic!("two faces were read as one at {origin:?}")
            };
            assert_eq!(stage, "select");
            assert!(reason.contains("ambiguous"), "{origin:?}: {reason}");
        }
    }
}

#[test]
fn a_body_too_far_out_to_tell_its_faces_apart_is_refused() {
    let block = rect(0.0, 0.0, 20.0, 20.0);
    let all = json!({"type": "all"});
    for (far, axis) in [
        (999_990.0, 0),
        (-1_000_010.0, 1),
        (4e9, 2),
        (17_179_869_087.0, 1),
    ] {
        let mut origin = [0.0; 3];
        origin[axis] = far;
        let part = placed(&block, origin, SQUARE);
        let Err(Refusal::Refused { stage, reason }) = named(&part, &all) else {
            panic!("edges were named at {origin:?}")
        };
        assert_eq!(stage, "select");
        assert!(reason.contains("from the origin"), "{origin:?}: {reason}");
    }
    // A rim that crosses the limit between its ends and its quarters.
    let turned = [
        [0.5_f64.sqrt(), 0.5_f64.sqrt(), 0.0],
        [-0.5_f64.sqrt(), 0.5_f64.sqrt(), 0.0],
        [0.0, 0.0, 1.0],
    ];
    let rod = placed(&circle(0.0, 0.0, 100.0), [999_910.0, 0.0, 0.0], turned);
    let Err(Refusal::Refused { reason, .. }) = named(&rod, &all) else {
        panic!("a rim past the limit was named")
    };
    assert!(reason.contains("from the origin"), "{reason}");
    // Just inside, and with nothing to name, it is as good as any other.
    let inside = placed(&block, [999_980.0, 0.0, 0.0], SQUARE);
    assert_eq!(named(&inside, &all).unwrap().0.len(), 12);
    assert!(body(&placed(&block, [4e9, 0.0, 0.0], SQUARE)).valid);
}

/// A strip 5 high whose top outline turns by `turn` at (10, 10).
fn bent_strip(turn: f64) -> Value {
    let end = [10.0 + 10.0 * turn.cos(), 10.0 + 10.0 * turn.sin()];
    let outline = polygon(&[[0.0, 0.0], [end[0], 0.0], end, [10.0, 10.0], [0.0, 10.0]]);
    extrude(&outline, "new", 0.0, 5.0)
}

#[test]
fn a_blend_stops_at_a_turn_of_more_than_a_tenth() {
    let edge = json!({"type": "through", "point": [5, 10, 5]});
    let (edges, length) = named(&json!([bent_strip(0.09)]), &edge).unwrap();
    assert_eq!(edges.len(), 2);
    assert!((length - 20.0).abs() < 1e-9, "{length}");
    let (edges, length) = named(&json!([bent_strip(0.15)]), &edge).unwrap();
    assert_eq!(edges.len(), 1);
    assert!((length - 10.0).abs() < 1e-9, "{length}");
    // Remus's own fillet would run on over that turn: a different part.
    let (stage, reason) = refused(&json!([bent_strip(0.15), fillet(1.0, &json!([edge]))]));
    assert_eq!(stage, "fillet", "{reason}");
    assert!(reason.contains("run on"), "{reason}");
    // The upright between them is too shallow to be an edge at 0.09.
    let upright = json!({"type": "through", "point": [10, 10, 2]});
    assert!(named(&json!([bent_strip(0.09)]), &upright).is_err());
    assert!(named(&json!([bent_strip(0.15)]), &upright).is_ok());
}

#[test]
fn a_selector_that_names_nothing_or_could_be_read_two_ways_is_refused() {
    for selector in [
        // Nothing there: inside a face, past the end of an edge, and no edge
        // that way.
        json!({"type": "through", "point": [10, 6, 8]}),
        json!({"type": "through", "point": [20, 12, 8.1]}),
        json!({"type": "parallel", "direction": [0.6, 0, 0.8]}),
        // Not a direction.
        json!({"type": "face", "direction": [0, 0, 2]}),
    ] {
        let (stage, reason) = refused(&json!([block(), fillet(1.0, &json!([selector]))]));
        assert_eq!(stage, "select", "{selector}: {reason}");
        assert!(!reason.contains("ambiguous"), "{selector}: {reason}");
    }
    for selector in [
        // A corner is on three edges, and the middle of the block is as near
        // to several.
        json!({"type": "through", "point": [20, 12, 8]}),
        json!({"type": "nearest", "point": [10, 6, 4]}),
        // Too close to call: 2e-5 between two distances, and between the
        // heights of the edges of a level top along a direction that leans.
        json!({"type": "nearest", "point": [10, 6.000_01, 20]}),
        json!({"type": "extreme", "direction": [1e-6, 0, 1]}),
    ] {
        let (stage, reason) = refused(&json!([block(), chamfer(1.0, &json!([selector]))]));
        assert_eq!(stage, "select", "{selector}: {reason}");
        assert!(reason.contains("ambiguous"), "{selector}: {reason}");
    }
    let (stage, _) = refused(&json!([block(), chamfer(1.0, &json!([]))]));
    assert_eq!(stage, "select");
}

#[test]
fn a_blend_needs_a_body() {
    let edges = json!([{"type": "all"}]);
    for blend in [fillet(1.0, &edges), chamfer(1.0, &edges)] {
        assert!(unsupported(answer(&json!([blend]))).contains("before any body"));
        let emptied = json!([
            block(),
            extrude(&rect(30.0, 0.0, 31.0, 1.0), "intersect", 0.0, 1.0),
            blend
        ]);
        assert_eq!(refused(&emptied).0, "select");
    }
}

#[test]
fn a_size_the_kernel_cannot_blend_is_refused() {
    let edges = json!([{"type": "through", "point": [20, 12, 3]}]);
    for size in [0.0, -1.0, 50.0] {
        let (stage, reason) = refused(&json!([block(), fillet(size, &edges)]));
        assert_eq!(stage, "fillet", "{size}: {reason}");
        let (stage, reason) = refused(&json!([block(), chamfer(size, &edges)]));
        assert_eq!(stage, "chamfer", "{size}: {reason}");
    }
}

#[test]
fn an_unknown_type_is_unsupported_wherever_it_stands() {
    let selector = json!([
        block(),
        fillet(1.0, &json!([{"type": "all"}, {"type": "loop"}]))
    ]);
    assert_eq!(unsupported(answer(&selector)), "loop");
    // After a feature that would be refused, and after a malformed one.
    for first in [
        chamfer(50.0, &json!([{"type": "all"}])),
        json!({"type": "revolve"}),
    ] {
        let features = json!([block(), first, {"type": "shell", "thickness": 1}]);
        assert_eq!(unsupported(answer(&features)), "shell");
    }
    assert!(matches!(
        answer(&json!([block(), {"type": "fillet", "edges": []}])),
        Response::Error { .. }
    ));
    let later = request("lupabench.history/3", &json!([block()]));
    assert_eq!(
        unsupported(handle_line(&later.to_string())),
        "history format lupabench.history/3"
    );
}

#[test]
fn version_1_has_no_version_2_features() {
    let edges = json!([{"type": "all"}]);
    let ring = revolve(&[rect(3.0, 1.0, 5.0, 2.0)], "new", 0.0, 1.0);
    for (kind, feature) in [
        ("revolve", ring),
        ("fillet", fillet(1.0, &edges)),
        ("chamfer", chamfer(1.0, &edges)),
    ] {
        let line = request("lupabench.history/1", &json!([block(), feature]));
        assert_eq!(unsupported(handle_line(&line.to_string())), kind);
        let typed: Envelope = serde_json::from_value(line).unwrap();
        assert_eq!(unsupported(handle(typed)), kind);
    }
    // Extrusions replay alike under either tag.
    let line = request("lupabench.history/1", &json!([block()]));
    assert!(matches!(
        handle_line(&line.to_string()),
        Response::Ok { .. }
    ));
}

#[test]
fn a_field_a_feature_does_not_have_is_ignored() {
    let mut plain = block();
    plain["edges"] = json!([{"type": "future"}]);
    for format in ["lupabench.history/1", "lupabench.history/2"] {
        let line = request(format, &json!([plain]));
        let answer = handle_line(&line.to_string());
        assert!(matches!(answer, Response::Ok { .. }), "{answer:?}");
    }
    let mut round = fillet(1.0, &json!([{"type": "all"}]));
    round["profiles"] = profiles(&flat(), &[json!({"segments": [{"type": "future"}]})]);
    assert!(body(&json!([block(), round])).valid);
}

#[test]
fn hello_names_every_feature() {
    let hello: Envelope =
        serde_json::from_value(json!({"protocol": "lupabench/1", "op": "hello"})).unwrap();
    let Response::Hello { capabilities, .. } = handle(hello) else {
        panic!("no hello")
    };
    assert_eq!(capabilities, ["extrude", "revolve", "fillet", "chamfer"]);
}
