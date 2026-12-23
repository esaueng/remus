//! WASM contract tests for `revolveWithOptions`: the corner layout of a
//! partial turn is the caller's choice, and every other revolve entry point
//! keeps the layout saved projects were built with.
//!
//! The profile is a cone's triangle standing on its axis, as OpenZCAD builds
//! one: a wire of line edges and a planar face.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::f64::consts::PI;

use serde_json::{Value, json};

use crate::kernel::RemusKernel;

/// A triangle in the `xz` plane with a side of 8 on the `z` axis and a foot
/// of 6.
fn triangle(kernel: &mut RemusKernel) -> u32 {
    let corners = [[0.0, 0.0], [6.0, 0.0], [0.0, 8.0]];
    let edges: Vec<_> = (0..3)
        .map(|i| {
            let ([ax, az], [bx, bz]) = (corners[i], corners[(i + 1) % 3]);
            kernel.make_line_edge(ax, 0.0, az, bx, 0.0, bz).unwrap()
        })
        .collect();
    let wire = kernel.make_wire_impl(&edges, true).unwrap();
    kernel.make_planar_face_from_wire(wire).unwrap()
}

/// The answer of a one-op batch, run on a fresh kernel.
fn batch(op: &str, angle: f64, options: Option<Value>, v2: bool) -> (RemusKernel, Value) {
    let mut kernel = RemusKernel::new();
    let face = triangle(&mut kernel);
    let mut args = json!({"face": face, "angle": angle});
    if let Some(options) = options {
        args["options"] = options;
    }
    let ops = json!([{"op": op, "args": args}]).to_string();
    let rows = if v2 {
        kernel.execute_batch_v2(&ops)
    } else {
        kernel.execute_batch(&ops)
    };
    let rows: Value = serde_json::from_str(&rows).unwrap();
    (kernel, rows[0].clone())
}

/// Faces, edges and vertices of a solid, and its exact arena document.
fn body(kernel: &RemusKernel, solid: u32) -> ([usize; 3], Vec<u8>) {
    let counts = [
        kernel.get_solid_faces(solid).unwrap().len(),
        kernel.get_solid_edges(solid).unwrap().len(),
        kernel.get_solid_vertices(solid).unwrap().len(),
    ];
    let document = kernel.serialize_solids(&[solid]).unwrap();
    (counts, document)
}

fn handle(value: &Value) -> u32 {
    u32::try_from(value.as_u64().expect("a solid handle")).unwrap()
}

/// `revolve`, `revolveDetailed` and `revolveWithOptions` without a choice, or
/// with the old layout named, build one body byte for byte; `"shared"` builds
/// the same solid with fewer faces, edges and vertices.
#[test]
fn only_the_shared_layout_changes_what_a_partial_turn_is_made_of() {
    let revolved = |options: Option<&str>| {
        let mut kernel = RemusKernel::new();
        let face = triangle(&mut kernel);
        let solid = match options {
            None => kernel.revolve_face(face, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 180.0),
            Some(options) => {
                kernel.revolve_with_options(face, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 180.0, options)
            }
        };
        (kernel, solid.unwrap())
    };
    let (kernel, solid) = revolved(None);
    let kept = body(&kernel, solid);
    // Two segments of three swept edges and two caps. Each ring has its own
    // three vertices.
    assert_eq!(kept.0, [8, 15, 9]);
    for options in ["{}", r#"{"axisCorners": "perRing"}"#] {
        let (kernel, solid) = revolved(Some(options));
        assert_eq!(body(&kernel, solid), kept, "{options}");
    }
    let (kernel, solid) = revolved(Some(r#"{"axisCorners": "shared"}"#));
    let shared = body(&kernel, solid);
    // The edge along the axis sweeps nothing, and its ends are one vertex
    // each.
    assert_eq!(shared.0, [6, 9, 5]);
    let volume = kernel.volume(solid, 0.05).unwrap();
    let half = PI * 36.0 * 8.0 / 6.0;
    assert!((volume - half).abs() < 1e-9 * half, "{volume}");

    for v2 in [false, true] {
        for (op, options, want) in [
            ("revolve", None, &kept),
            // An entry point that takes no options ignores the argument, as
            // it always has.
            ("revolve", Some(json!({"axisCorners": "shared"})), &kept),
            ("revolveWithOptions", None, &kept),
            ("revolveWithOptions", Some(Value::Null), &kept),
            (
                "revolveWithOptions",
                Some(json!({"axisCorners": "perRing"})),
                &kept,
            ),
            (
                "revolveWithOptions",
                Some(json!({"axisCorners": "shared"})),
                &shared,
            ),
        ] {
            let label = format!("{op} {options:?}, v2 {v2}");
            let (kernel, row) = batch(op, 180.0, options, v2);
            assert_eq!(&body(&kernel, handle(&row["ok"])), want, "{label}");
        }
        let (kernel, row) = batch("revolveDetailed", 180.0, None, v2);
        assert_eq!(body(&kernel, handle(&row["ok"]["value"])), kept);
    }
}

/// A full turn has no corner to lay out: both choices build one body.
#[test]
fn a_full_turn_does_not_depend_on_the_layout() {
    let (kernel, row) = batch("revolve", 360.0, None, true);
    let kept = body(&kernel, handle(&row["ok"]));
    let shared = Some(json!({"axisCorners": "shared"}));
    let (kernel, row) = batch("revolveWithOptions", 360.0, shared, true);
    assert_eq!(body(&kernel, handle(&row["ok"])), kept);
}

/// The refusal of a direct call: its code, and its message.
fn refused(kernel: &mut RemusKernel, face: u32, angle: f64, options: &str) -> (String, String) {
    let up = [0.0, 0.0, 1.0];
    let error = kernel
        .revolve_with_options_text(face, [0.0; 3], up, angle, options)
        .expect_err(options);
    let message = error.message().to_owned();
    (error.into_direct_parts().0, message)
}

/// A direct call refuses with the code its batch gives.
#[test]
fn a_direct_call_names_the_code_of_its_refusal() {
    let mut kernel = RemusKernel::new();
    let face = triangle(&mut kernel);
    let slots = |kernel: &RemusKernel| (kernel.topo().num_vertices(), kernel.topo().num_faces());
    let before = slots(&kernel);
    for (angle, options, code, names) in [
        (
            180.0,
            r#"{"axisCorners": "one"}"#,
            "invalid_argument",
            r#""one""#,
        ),
        (
            180.0,
            r#"{"axis": 1}"#,
            "invalid_argument",
            r#"unknown option "axis""#,
        ),
        (180.0, "[]", "invalid_argument", "must be an object"),
        (180.0, "{", "invalid_json", "invalid JSON"),
        (0.0, "{}", "invalid_argument", "angle_degrees"),
    ] {
        let (got, message) = refused(&mut kernel, face, angle, options);
        assert_eq!(got, code, "{options}: {message}");
        assert!(message.contains(names), "{options}: {message}");
        assert_eq!(slots(&kernel), before, "{options}");
    }
    let (code, _) = refused(&mut kernel, 999, 180.0, "{}");
    assert_eq!(code, "invalid_handle");
}

/// A key given twice is refused, whichever of its values is a known one: a
/// parsed object would show only the last.
#[test]
fn a_repeated_key_is_refused() {
    for options in [
        r#"{"axisCorners":"unknown","axisCorners":"shared"}"#,
        r#"{"axisCorners":"shared","axisCorners":"shared"}"#,
        r#"{"axisCorners":"shared","axis\u0043orners":"shared"}"#,
    ] {
        let mut kernel = RemusKernel::new();
        let face = triangle(&mut kernel);
        let faces = kernel.topo().num_faces();
        let (code, message) = refused(&mut kernel, face, 180.0, options);
        assert_eq!(code, "invalid_argument", "{options}");
        assert!(
            message.contains(r#""axisCorners" is given twice"#),
            "{message}"
        );

        // The other operations of the batch run, and read a repeated key as
        // they always have.
        let ops = format!(
            r#"[{{"op":"revolve","args":{{"face":{face},"angle":90,"angle":180}}}},
                {{"op":"revolveWithOptions","args":{{"face":{face},"angle":180,"options":{options}}}}},
                {{"op":"revolveWithOptions","args":{{"face":{face},"angle":180,"options":{{"axisCorners":"shared"}}}}}}]"#
        );
        for v2 in [false, true] {
            let rows = if v2 {
                kernel.execute_batch_v2(&ops)
            } else {
                kernel.execute_batch(&ops)
            };
            let rows: Value = serde_json::from_str(&rows).unwrap();
            assert_eq!(body(&kernel, handle(&rows[0]["ok"])).0, [8, 15, 9]);
            assert_eq!(body(&kernel, handle(&rows[2]["ok"])).0, [6, 9, 5]);
            let error = &rows[1]["error"];
            let message = if v2 { &error["message"] } else { error };
            assert!(
                message.as_str().unwrap().contains("is given twice"),
                "{rows}"
            );
            if v2 {
                assert_eq!(error["code"], "invalid_argument");
                assert_eq!(error["details"]["argument"], "axisCorners");
            }
        }
        // Two bodies of 8 and 6 faces per batch, and nothing else.
        assert_eq!(kernel.topo().num_faces(), faces + 2 * (8 + 6));
    }
}

/// An option this kernel does not know is refused as an invalid argument, in
/// words that name it, and leaves the session as it was.
#[test]
fn an_unknown_option_is_refused_and_changes_nothing() {
    let untouched = {
        let mut kernel = RemusKernel::new();
        triangle(&mut kernel);
        [
            kernel.topo().num_vertices(),
            kernel.topo().num_edges(),
            kernel.topo().num_faces(),
            kernel.topo().num_solids(),
        ]
    };
    for (options, names) in [
        (json!({"axisCorners": "one"}), r#""perRing" or "shared""#),
        (json!({"axisCorners": true}), r#""perRing" or "shared""#),
        (json!({"axisCorners": null}), r#""perRing" or "shared""#),
        (
            json!({"axisCorner": "shared"}),
            r#"unknown option "axisCorner""#,
        ),
        (json!("shared"), "must be an object"),
        (json!([]), "must be an object"),
    ] {
        let (kernel, row) = batch("revolveWithOptions", 180.0, Some(options.clone()), true);
        assert_eq!(row["error"]["code"], "invalid_argument", "{options}: {row}");
        let message = row["error"]["message"].as_str().unwrap();
        assert!(message.contains(names), "{options}: {message}");
        let counts = [
            kernel.topo().num_vertices(),
            kernel.topo().num_edges(),
            kernel.topo().num_faces(),
            kernel.topo().num_solids(),
        ];
        assert_eq!(counts, untouched, "{options}");
        let (_, row) = batch("revolveWithOptions", 180.0, Some(options.clone()), false);
        let message = row["error"].as_str().unwrap();
        assert!(message.contains(names), "{options}: {message}");
    }
}
