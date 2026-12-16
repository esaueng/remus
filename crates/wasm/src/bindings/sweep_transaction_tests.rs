//! Sweep bindings refuse atomically (kernel review WASM-6).
//!
//! `multiSectionSweep`, `helicalSweep` and `guidedSweep` called their
//! operation on the live topology, so a refusal after the operation had
//! placed profile copies left them in the session. The direct methods return
//! `JsError`, so the refusal runs through their natively callable `_impl`
//! bodies; the `executeBatch` arm (already rolled back per op) is checked for
//! the same outcome.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use remus_math::vec::Point3;

use crate::handles::face_id_to_u32;
use crate::kernel::RemusKernel;

fn counts(kernel: &RemusKernel) -> [usize; 6] {
    let t = kernel.topo();
    [
        t.num_vertices(),
        t.num_edges(),
        t.num_wires(),
        t.num_faces(),
        t.num_shells(),
        t.num_solids(),
    ]
}

fn square(kernel: &mut RemusKernel) -> u32 {
    let points = [
        Point3::new(-1.0, -1.0, 0.0),
        Point3::new(1.0, -1.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(-1.0, 1.0, 0.0),
    ];
    face_id_to_u32(kernel.make_planar_face(&points).unwrap())
}

const SPINE_KNOTS: [f64; 4] = [0.0, 0.0, 1.0, 1.0];
const SPINE_POINTS: [f64; 6] = [0.0, 0.0, 0.0, 0.0, 0.0, 10.0];

/// Two sections at the same spine parameter: the loft between the placed
/// copies fails after both copies exist (8 vertices and 2 faces leaked).
#[test]
fn refused_multi_section_sweep_leaves_the_session_unchanged() {
    let mut kernel = RemusKernel::new();
    let (a, b) = (square(&mut kernel), square(&mut kernel));
    let before = counts(&kernel);
    let refused = kernel.multi_section_sweep_impl(
        &[a, b],
        &[0.5, 0.5],
        1,
        SPINE_KNOTS.to_vec(),
        &SPINE_POINTS,
        vec![1.0, 1.0],
        true,
    );
    assert!(refused.is_err());
    assert_eq!(counts(&kernel), before);

    // The same sections at distinct parameters still sweep.
    kernel
        .multi_section_sweep_impl(
            &[a, b],
            &[0.0, 1.0],
            1,
            SPINE_KNOTS.to_vec(),
            &SPINE_POINTS,
            vec![1.0, 1.0],
            true,
        )
        .unwrap();
    assert_eq!(counts(&kernel)[5], before[5] + 1);
}

#[test]
fn batch_multi_section_sweep_refusal_matches_the_direct_path() {
    let mut kernel = RemusKernel::new();
    let (a, b) = (square(&mut kernel), square(&mut kernel));
    let spine: Vec<serde_json::Value> = serde_json::from_str(&kernel.execute_batch(
        &serde_json::json!([{"op": "makeNurbsEdge", "args": {
            "startX": 0.0, "startY": 0.0, "startZ": 0.0,
            "endX": 0.0, "endY": 0.0, "endZ": 10.0,
            "degree": 1, "knots": SPINE_KNOTS, "controlPoints": SPINE_POINTS, "weights": [1.0, 1.0]
        }}])
        .to_string(),
    ))
    .unwrap();
    let spine = spine[0]["ok"].as_u64().expect("spine edge");
    let before = counts(&kernel);
    let out: Vec<serde_json::Value> = serde_json::from_str(
        &kernel.execute_batch(
            &serde_json::json!([{"op": "multiSectionSweep", "args": {
                "faces": [a, b], "params": [0.5, 0.5], "spineEdge": spine, "ruled": true
            }}])
            .to_string(),
        ),
    )
    .unwrap();
    assert!(out[0].get("error").is_some(), "{out:?}");
    assert_eq!(counts(&kernel), before);
}

/// `helicalSweepInPlace` refuses overlapping coils (a 2-tall square, pitch
/// 1.5, two turns) without touching the session, directly and in a batch;
/// a clear pitch sweeps.
#[test]
fn refused_helical_sweep_in_place_leaves_the_session_unchanged() {
    let mut kernel = RemusKernel::new();
    let profile = square(&mut kernel);
    let before = counts(&kernel);
    let axis_origin = [4.0, 0.0, 0.0];
    let axis_dir = [0.0, 1.0, 0.0];
    let refused = kernel.helical_sweep_in_place_impl(profile, axis_origin, axis_dir, 1.5, 2.0);
    assert!(refused.is_err());
    assert_eq!(counts(&kernel), before);

    let out: Vec<serde_json::Value> = serde_json::from_str(
        &kernel.execute_batch(
            &serde_json::json!([{"op": "helicalSweepInPlace", "args": {
                "profile": profile,
                "axisOriginX": 4.0, "axisOriginY": 0.0, "axisOriginZ": 0.0,
                "axisDirX": 0.0, "axisDirY": 1.0, "axisDirZ": 0.0,
                "pitch": 1.5, "turns": 2.0
            }}])
            .to_string(),
        ),
    )
    .unwrap();
    assert!(out[0].get("error").is_some(), "{out:?}");
    assert_eq!(counts(&kernel), before);

    kernel
        .helical_sweep_in_place_impl(profile, axis_origin, axis_dir, 2.5, 2.0)
        .unwrap();
    assert_eq!(counts(&kernel)[5], before[5] + 1);
}

/// #2032: a diameter-three circle whose axial extrema fall between samples.
/// The session snapshot includes handle slots and journal history.
#[test]
fn helical_clearance_matches_direct_and_batch_and_preserves_handles() {
    let mut kernel = RemusKernel::new();
    let (s, c) = 0.09_f64.sin_cos();
    let circle = kernel
        .make_circle_edge(12. * c, 0., -12. * s, 0., -1., 0., 1.5)
        .unwrap();
    let wire = kernel.make_wire_impl(&[circle], true).unwrap();
    let profile = kernel.make_face_from_wire(wire).unwrap();
    let before = kernel.snapshot_impl().unwrap();
    let result = kernel.helical_sweep_in_place_impl(profile, [0.; 3], [s, 0., c], 2.997, 1.);
    assert!(result.unwrap_err().to_string().contains("overlap"));
    assert_eq!(kernel.snapshot_impl().unwrap(), before);
    let batch = |kernel: &mut RemusKernel, face: u32, x: f64, z: f64, pitch: f64| {
        let out: Vec<serde_json::Value> = serde_json::from_str(
            &kernel.execute_batch(
                &serde_json::json!([{"op":"helicalSweepInPlace", "args":{
                    "profile":face, "axisOriginX":0., "axisOriginY":0., "axisOriginZ":0.,
                    "axisDirX":x, "axisDirY":0., "axisDirZ":z, "pitch":pitch, "turns":1.
                }}])
                .to_string(),
            ),
        )
        .unwrap();
        out[0].clone()
    };
    let error = batch(&mut kernel, profile, s, c, -2.997);
    assert!(error["error"].to_string().contains("overlap"), "{error}");
    assert_eq!(kernel.snapshot_impl().unwrap(), before);
    kernel.resolve_face(profile).unwrap();
    let (s, c) = 0.75_f64.sin_cos();
    let ellipse = kernel
        .make_ellipse_edge_with_ref(12., 0., 0., 0., -1., 0., 4., 0.5, c, 0., s)
        .unwrap();
    let wire = kernel.make_wire_impl(&[ellipse], true).unwrap();
    let face = kernel.make_face_from_wire(wire).unwrap();
    let solid = kernel
        .helical_sweep_in_place_impl(face, [0.; 3], [0., 0., 1.], 3., 2.)
        .unwrap();
    kernel.resolve_solid(solid).unwrap();
    let ok = batch(&mut kernel, face, 0., 1., -3.);
    kernel
        .resolve_solid(u32::try_from(ok["ok"].as_u64().unwrap()).unwrap())
        .unwrap();
}

#[test]
fn review_coil_near_turn_refuses_atomically_in_both_routes() {
    let mut kernel = RemusKernel::new();
    let x = 1e6;
    let face = kernel
        .make_polygon(vec![
            x + 2.,
            0.,
            0.,
            x + 3.,
            0.,
            0.,
            x + 3.,
            -3.2e-12,
            4.,
            x + 2.,
            -3.2e-12,
            4.,
        ])
        .unwrap();
    let before = kernel.snapshot_impl().unwrap();
    let turns = 1. - 1e-13;
    let axis = [0., 0., 1.];
    let error = kernel
        .helical_sweep_in_place_impl(face, [x, 0., 0.], axis, 2., turns)
        .unwrap_err();
    assert!(error.to_string().contains("overlap"));
    assert_eq!(kernel.snapshot_impl().unwrap(), before);
    let batch = |kernel: &mut RemusKernel, turns: f64| {
        let out: Vec<serde_json::Value> = serde_json::from_str(
            &kernel.execute_batch(
                &serde_json::json!([{"op":"helicalSweepInPlace", "args":{
                    "profile":face,"axisOriginX":x,"axisOriginY":0.,"axisOriginZ":0.,
                    "axisDirX":0.,"axisDirY":0.,"axisDirZ":1.,"pitch":2.,"turns":turns
                }}])
                .to_string(),
            ),
        )
        .unwrap();
        out[0].clone()
    };
    let result = batch(&mut kernel, turns);
    assert!(result["error"].to_string().contains("overlap"), "{result}");
    assert_eq!(kernel.snapshot_impl().unwrap(), before);
    kernel.resolve_face(face).unwrap();
    kernel
        .helical_sweep_in_place_impl(face, [x, 0., 0.], axis, 6., turns)
        .unwrap();
    assert!(batch(&mut kernel, 0.75)["ok"].is_number());
}

#[test]
fn recheck_coil_rounded_caps_refuse_atomically_in_both_routes() {
    let mut kernel = RemusKernel::new();
    let y = 1e6;
    let face = kernel
        .make_polygon(vec![
            0., y, 0., 0.5, y, 0., 0.5, y, 4., -0.5, y, 4., -0.5, y, 0.,
        ])
        .unwrap();
    let before = kernel.snapshot_impl().unwrap();
    let turns = 1. - 1e-13;
    let origin = [-2.5, y, 0.];
    let axis = [0., 0., 1.];
    let error = kernel
        .helical_sweep_in_place_impl(face, origin, axis, 2., turns)
        .unwrap_err();
    assert!(error.to_string().contains("overlap"));
    assert_eq!(kernel.snapshot_impl().unwrap(), before);
    let batch = |kernel: &mut RemusKernel, pitch: f64| {
        let request = serde_json::json!([{"op":"helicalSweepInPlace", "args":{
            "profile":face,"axisOriginX":-2.5,"axisOriginY":y,"axisOriginZ":0.,
            "axisDirX":0.,"axisDirY":0.,"axisDirZ":1.,"pitch":pitch,"turns":turns
        }}]);
        let result: Vec<serde_json::Value> =
            serde_json::from_str(&kernel.execute_batch(&request.to_string())).unwrap();
        result[0].clone()
    };
    let error = batch(&mut kernel, -2.);
    assert!(error["error"].to_string().contains("overlap"), "{error}");
    assert_eq!(kernel.snapshot_impl().unwrap(), before);
    kernel.resolve_face(face).unwrap();
    kernel
        .helical_sweep_in_place_impl(face, origin, axis, 2., 0.25)
        .unwrap();
    assert!(batch(&mut kernel, 5.)["ok"].is_number());
}

#[test]
fn round3_coil_construction_limit_precedes_geometry_and_preserves_session() {
    // Eight short edges, 24 rail and side columns. The axis crosses
    // the profile so a missing preflight still cannot construct the net.
    let mut kernel = RemusKernel::new();
    let face = kernel
        .make_polygon(vec![
            -1., 0., 0., 0., 0., 0., 1., 0., 0., 1., 0., 1., 1., 0., 2., 0., 0., 2., -1., 0., 2.,
            -1., 0., 1.,
        ])
        .unwrap();
    let before = kernel.snapshot_impl().unwrap();
    let error = kernel
        .helical_sweep_in_place_impl(face, [0.; 3], [0., 0., 1.], 3., 1350.)
        .unwrap_err();
    assert!(error.to_string().contains("construction"), "{error}");
    assert_eq!(kernel.snapshot_impl().unwrap(), before);
    let request = serde_json::json!([{"op":"helicalSweepInPlace","args":{
        "profile":face, "axisOriginX":0., "axisOriginY":0., "axisOriginZ":0.,
        "axisDirX":0., "axisDirY":0., "axisDirZ":1., "pitch":3., "turns":1350.
    }}]);
    let result: Vec<serde_json::Value> =
        serde_json::from_str(&kernel.execute_batch(&request.to_string())).unwrap();
    assert!(
        result[0]["error"].to_string().contains("construction"),
        "{result:?}"
    );
    assert_eq!(kernel.snapshot_impl().unwrap(), before);
    kernel.resolve_face(face).unwrap();
    kernel
        .helical_sweep_in_place_impl(face, [-4., 0., 0.], [0., 0., 1.], 3., 0.25)
        .unwrap();
}
