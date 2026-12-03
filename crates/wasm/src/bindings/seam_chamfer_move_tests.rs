//! Face moves over a seam chamfer joining a block face to a corner boss
//! lying across the move (esaueng/remus#2119), through the WASM twins: the
//! qualifier's seed 199 repro (a 56 × 40 × 21 block, an r10 boss at
//! (62, 43), 0.5 seam chamfers without history).
//!
//! - The single, multi-face and prepared moves of `y_max` refuse with
//!   `ambiguous_rim_chamfer`, also when the selection holds the block top
//!   the band stands on (review of #2121, finding 1), directly and through
//!   `executeBatch`.
//! - A limit the move proves with the band re-limited wins on the multi-face
//!   twin as on the single one (finding 4).
//! - No refusal grows the session's arena (finding 3).

#![allow(clippy::unwrap_used, clippy::expect_used)]

use remus_math::vec::Vec3;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;

use crate::handles::face_id_to_u32;
use crate::kernel::RemusKernel;

/// The seed 199 body and its `y_max`, block top and `x_min` faces.
fn fixture(kernel: &mut RemusKernel) -> (u32, u32, u32, u32) {
    let solid = kernel
        .deserialize_solid(include_bytes!(
            "../../../io/tests/data/edit_qualify_corner_boss_seam_chamfer_199.arena"
        ))
        .unwrap();
    let id = kernel.resolve_solid(solid).unwrap();
    let face_on = |outward: Vec3, offset: f64| {
        let faces: Vec<_> = solid_faces(kernel.topo(), id)
            .unwrap()
            .into_iter()
            .filter(|&face| {
                let data = kernel.topo().face(face).unwrap();
                let FaceSurface::Plane { normal, d } = data.surface() else {
                    return false;
                };
                let sign = if data.is_reversed() { -1.0 } else { 1.0 };
                let length = normal.length();
                (*normal * (sign / length)).dot(outward) > 1.0 - 1e-9
                    && (sign * d / length - offset).abs() < 1e-6
            })
            .collect();
        assert_eq!(faces.len(), 1, "{outward:?} at {offset}");
        face_id_to_u32(faces[0])
    };
    (
        solid,
        face_on(Vec3::new(0.0, 1.0, 0.0), 40.0),
        face_on(Vec3::new(0.0, 0.0, 1.0), 21.0),
        face_on(Vec3::new(-1.0, 0.0, 0.0), 0.0),
    )
}

fn batch(kernel: &mut RemusKernel, op: &str, args: &serde_json::Value) -> serde_json::Value {
    let input = serde_json::json!([{"op": op, "args": args}]);
    let output: serde_json::Value =
        serde_json::from_str(&kernel.execute_batch(&input.to_string())).unwrap();
    output[0]["ok"].clone()
}

fn assert_ambiguous(result: &serde_json::Value, cap: u32) {
    assert_eq!(result["status"], "error", "{result}");
    assert_eq!(result["code"], "ambiguous_rim_chamfer", "{result}");
    assert_eq!(result["details"]["cap"], cap, "{result}");
}

#[test]
fn every_twin_refuses_on_the_seam_band() {
    let mut kernel = RemusKernel::new();
    let (solid, y_max, top, _) = fixture(&mut kernel);
    let before = kernel.serialize_solids(&[solid]).unwrap();
    let slots = kernel.topo().allocated_slot_count();

    let single =
        serde_json::to_value(kernel.move_faces_detailed_impl(solid, &[y_max], -4.0)).unwrap();
    assert_ambiguous(&single, y_max);
    let multi = serde_json::to_value(kernel.move_faces_multi_detailed_with_options_impl(
        solid,
        &[y_max, top],
        &[-4.0, 0.1],
        "{}",
    ))
    .unwrap();
    assert_ambiguous(&multi, y_max);
    let prepared = kernel
        .prepare_move_faces_multi_impl(solid, &[y_max, top], &[-4.0, 0.1])
        .unwrap();
    let error = kernel.move_faces_prepared_impl(prepared, 1.0).unwrap_err();
    assert!(error.to_string().contains("ambiguous rim band"), "{error}");
    assert_eq!(kernel.serialize_solids(&[solid]).unwrap(), before);
    assert_eq!(kernel.topo().allocated_slot_count(), slots);

    let args = serde_json::json!({
        "solid": solid, "faces": [y_max, top], "distances": [-4.0, 0.1], "options": {},
    });
    let batched = batch(&mut kernel, "moveFacesMultiDetailedWithOptions", &args);
    assert_eq!(batched, multi);
    let args = serde_json::json!({"solid": solid, "faces": [y_max], "distance": -4.0});
    let batched = batch(&mut kernel, "moveFacesDetailedWithOptions", &args);
    assert_eq!(batched, single);
    assert_eq!(kernel.serialize_solids(&[solid]).unwrap(), before);
}

#[test]
fn a_proven_limit_wins_on_the_multi_face_twin() {
    let mut kernel = RemusKernel::new();
    let (solid, y_max, _, x_min) = fixture(&mut kernel);
    let single =
        serde_json::to_value(kernel.move_faces_detailed_impl(solid, &[y_max], -10.0)).unwrap();
    assert_eq!(single["status"], "error", "{single}");
    assert_eq!(single["details"]["refusalKind"], "limit", "{single}");

    let slots = kernel.topo().allocated_slot_count();
    let multi = serde_json::to_value(kernel.move_faces_multi_detailed_with_options_impl(
        solid,
        &[y_max, x_min],
        &[-10.0, 0.1],
        "{}",
    ))
    .unwrap();
    assert_eq!(multi["status"], "error", "{multi}");
    assert_eq!(multi["details"]["refusalKind"], "limit", "{multi}");
    assert_eq!(multi["code"], single["code"], "{multi}");
    assert_eq!(kernel.topo().allocated_slot_count(), slots);
    let args = serde_json::json!({
        "solid": solid, "faces": [y_max, x_min], "distances": [-10.0, 0.1], "options": {},
    });
    assert_eq!(
        batch(&mut kernel, "moveFacesMultiDetailedWithOptions", &args),
        multi
    );
}
