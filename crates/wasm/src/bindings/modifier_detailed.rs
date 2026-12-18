//! O4.7 typed direct-method results for the modifier family.
//!
//! `filletDetailed`, `chamferDetailed`, `shellDetailed` and `offsetDetailed`
//! are additive twins of `fillet`, `chamfer`, `shell` and `offsetSolid`; the
//! blend variants `filletV2Detailed`, `chamferV2Detailed`,
//! `chamferDistanceAngleDetailed` and `filletVariableDetailed` twin
//! `filletV2`, `chamferV2`, `chamferDistanceAngle` and `filletVariable`;
//! `resizeCylindricalFaceDetailed` twins the direct edit
//! `resizeCylindricalFace`. Each
//! runs the same engine path as its legacy method and returns the typed
//! [`SolidOperationDetailedResult`] the boolean twins return, never throwing
//! on a refusal:
//!
//! - **exact**: `status: "ok"`, `details.quality: "exact"`;
//! - **approximate, disclosed**: `status: "ok"`, `details.quality:
//!   "approximate"`, plus what was approximated;
//! - **refused**: `status: "error"` with the kernel diagnostic `code` and
//!   `category`, and the topology rolled back to its pre-call state.
//!
//! An exact-only request never publishes an approximate result. For offset
//! and every blend twin, `exactOnly: true` refuses with category
//! `quality_refused` and code `exact_only_unattainable`. Shell, like its
//! legacy method, is exact-only unless `approximationSpacing` is given; it
//! keeps that method's refusal of a kept NURBS face, which today projects as
//! `operation_failed` / `internal` because the kernel's `Unsupported` error
//! has no registry code yet (the same code `executeBatchV2` reports for
//! `shell`).
//!
//! The same bodies back the `executeBatch`/`executeBatchV2` ops of the same
//! names, whose `ok` value is this envelope, so direct and batch results are
//! identical by construction.

#![allow(clippy::missing_errors_doc)]

use std::collections::HashSet;

use remus_math::compact_sort::CompactSort;
use serde_json::{Map, Value};
use tsify::Tsify as _;
use wasm_bindgen::prelude::*;

use remus_operations::blend_ops::BlendEngine;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::transaction::RollbackSnapshot;

use remus_operations::OperationsError;
use remus_operations::blend_ops::BlendResult;
use remus_topology::edge::EdgeId;

use super::move_faces_multi::MoveInput;
use super::operations::{parse_variable_fillet_specs, variable_fillet_corners};
use crate::error::{
    StructuredWasmError, WasmError, validate_finite, validate_positive, validate_work_count,
};
use crate::handles::{edge_id_to_u32, face_id_to_u32, solid_id_to_u32};
use crate::helpers::panic_message;
use crate::kernel::RemusKernel;
use crate::types::SolidOperationDetailedResult;

/// Quality label of an exact result.
const QUALITY_EXACT: &str = "exact";
/// Quality label of a disclosed approximate result.
const QUALITY_APPROXIMATE: &str = "approximate";

pub(super) fn face_move_stations_arg(args: &Value) -> Result<Option<u32>, StructuredWasmError> {
    if args.get("cornerStations").is_none_or(Value::is_null) {
        Ok(None)
    } else {
        crate::helpers::get_u32(args, "cornerStations").map(Some)
    }
}

pub(super) fn face_move_permission(
    stations: Option<u32>,
) -> Result<Option<remus_operations::face_move_quality::FaceMoveApproximation>, StructuredWasmError>
{
    stations
        .map(|stations| {
            if !(16..=2048).contains(&stations) {
                return Err(StructuredWasmError::from(WasmError::InvalidInput {
                    reason: "cap reconstruction requires 16..=2048 stations".into(),
                }));
            }
            Ok(remus_operations::face_move_quality::FaceMoveApproximation {
                stations: stations as usize,
            })
        })
        .transpose()
}

pub(super) fn face_move_quality_json(
    quality: remus_operations::face_move_quality::FaceMoveQuality,
) -> Value {
    use remus_operations::face_move_quality::FaceMoveQuality;
    match quality {
        FaceMoveQuality::Exact => serde_json::json!({"quality": "exact"}),
        FaceMoveQuality::SampledCapJoin { stations } => serde_json::json!({
            "quality": "approximate", "construction": "sampledCapJoin", "cornerStations": stations,
        }),
    }
}

pub(super) fn face_move_evolution_json(map: &remus_operations::evolution::EvolutionMap) -> Value {
    let mut deleted: Vec<_> = map.deleted.iter().copied().collect();
    deleted.compact_sort_unstable();
    serde_json::json!({
        "origin": map.origin.as_str(),
        "modified": map.modified,
        "generated": map.generated,
        "deleted": deleted,
        "unresolved": map.unresolved,
    })
}

#[wasm_bindgen]
impl RemusKernel {
    /// Move faces with explicit permission for sampled cap-corner reconstruction.
    ///
    /// Omitting `cornerStations` preserves exact-only behavior. Supplying a
    /// 16..=2048 station budget permits a validated approximate cap join;
    /// `details.quality` and `details.cornerStations` disclose its construction.
    #[wasm_bindgen(js_name = "moveFacesWithQualityDetailed")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn move_faces_with_quality_detailed(
        &mut self,
        solid: u32,
        faces: Vec<u32>,
        distance: f64,
        corner_stations: Option<u32>,
    ) -> Result<tsify::Ts<SolidOperationDetailedResult>, JsError> {
        Ok(self
            .move_faces_with_quality_detailed_impl(solid, &faces, distance, corner_stations)
            .into_ts()?)
    }

    /// Move selected faces and return an exact result or a typed refusal.
    ///
    /// Additive twin of [`moveFaces`](Self::move_faces_binding), with the same
    /// supported geometry and work limits. Distances are relative to `solid`
    /// and `faces`; a drag should keep those source handles fixed. Replace
    /// the displayed preview only on `status: "ok"`. A refusal returns no
    /// solid and preserves both the source and earlier successful previews,
    /// so the caller can retain its last valid frame and try another distance.
    #[wasm_bindgen(js_name = "moveFacesDetailed")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn move_faces_detailed(
        &mut self,
        solid: u32,
        faces: Vec<u32>,
        distance: f64,
    ) -> Result<tsify::Ts<SolidOperationDetailedResult>, JsError> {
        Ok(self
            .move_faces_detailed_impl(solid, &faces, distance)
            .into_ts()?)
    }

    /// [`moveFacesDetailed`](Self::move_faces_detailed) with caller options.
    ///
    /// `options` is a JSON object. `ambiguousRim` (`"refuse"`, the default,
    /// `"chamfer"` or `"draft"`) says how to read a sloped band on a planar
    /// cap's rim that could be a chamfer or a draft and has no journal
    /// history to tell which (an imported body, or one edited without the
    /// journal): `moveFacesDetailed` refuses such a move with
    /// `details.kernelCode: "ambiguous_rim_chamfer"`, naming the band's
    /// `face`, `wall`, `cap` and cap `edge` and its `capSetback` and
    /// `wallSetback`. `"chamfer"` carries the band with the face; `"draft"`
    /// re-limits it against the moved face. A band the journal records is
    /// read by its record for all three choices. `details` echoes
    /// the `ambiguousRim` used. An unknown key or value is an
    /// `invalid_argument` refusal.
    /// For saved moves from before rim-band recognition, `"legacyReplay"`
    /// uses the original planar move and riding-chamfer rules.
    #[wasm_bindgen(js_name = "moveFacesDetailedWithOptions")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn move_faces_detailed_with_options(
        &mut self,
        solid: u32,
        faces: Vec<u32>,
        distance: f64,
        options: &str,
    ) -> Result<tsify::Ts<SolidOperationDetailedResult>, JsError> {
        Ok(self
            .move_faces_detailed_with_options_impl(solid, &faces, distance, options)
            .into_ts()?)
    }

    /// Move several planar faces together, each along its own outward
    /// normal, and return an exact result or a typed refusal.
    ///
    /// Additive twin of [`moveFacesMulti`](Self::move_faces_multi_binding).
    /// `details` carries `quality: "exact"`, the `distances` and the total
    /// `faceEvolution`. A refusal (`topology_change` naming the face that
    /// collapses or folds) returns no solid and leaves the topology as it
    /// was.
    #[wasm_bindgen(js_name = "moveFacesMultiDetailed")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn move_faces_multi_detailed(
        &mut self,
        solid: u32,
        faces: Vec<u32>,
        distances: Vec<f64>,
    ) -> Result<tsify::Ts<SolidOperationDetailedResult>, JsError> {
        Ok(self
            .move_faces_multi_detailed_impl(solid, &faces, &distances)
            .into_ts()?)
    }

    /// [`moveFacesMultiDetailed`](Self::move_faces_multi_detailed) with
    /// caller options: the JSON object `moveFacesDetailedWithOptions` takes.
    /// A multi-face move only re-limits the faces it does not move, so
    /// `ambiguousRim: "draft"` lets it proceed over a history-free rim band,
    /// while a band read as a chamfer (`"chamfer"`, or its journal history)
    /// refuses as `unsupported`.
    #[wasm_bindgen(js_name = "moveFacesMultiDetailedWithOptions")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn move_faces_multi_detailed_with_options(
        &mut self,
        solid: u32,
        faces: Vec<u32>,
        distances: Vec<f64>,
        options: &str,
    ) -> Result<tsify::Ts<SolidOperationDetailedResult>, JsError> {
        Ok(self
            .move_faces_multi_detailed_with_options_impl(solid, &faces, &distances, options)
            .into_ts()?)
    }

    /// Fillet edges and return exact, disclosed-approximate, or refused
    /// results as typed data.
    ///
    /// Additive twin of [`fillet`](Self::fillet_solid): the same engine
    /// cascade and whole-selection rule, with the legacy method's return
    /// value and thrown errors unchanged. On success `details.engine` names
    /// the blend engine (`walking`, `rollingBall`, or `mixed`). A result
    /// that introduces a NURBS face approximating its surface — a sampled,
    /// fitted or lofted blend wall with no closed form — reports `quality:
    /// "approximate"` and lists those faces under `approximateFaces`. A
    /// NURBS face its engine built as an exact closed form (the elliptic
    /// cone a chamfer lays over a leaning round) is exact and not listed.
    /// With `exactOnly: true` an approximate result is rolled back and
    /// refused (`quality_refused` / `exact_only_unattainable`).
    #[wasm_bindgen(js_name = "filletDetailed")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn fillet_detailed(
        &mut self,
        solid: u32,
        edge_handles: Vec<u32>,
        radius: f64,
        exact_only: Option<bool>,
    ) -> Result<tsify::Ts<SolidOperationDetailedResult>, JsError> {
        Ok(self
            .fillet_detailed_impl(solid, &edge_handles, radius, exact_only.unwrap_or(false))
            .into_ts()?)
    }

    /// Chamfer edges and return exact, disclosed-approximate, or refused
    /// results as typed data.
    ///
    /// Additive twin of [`chamfer`](Self::chamfer_solid): the planar bevel
    /// first, then the walking builder, with the legacy method unchanged.
    /// `details.engine` is `planarBevel`, `walking`, or `mixed`; quality and
    /// `exactOnly` follow [`filletDetailed`](Self::fillet_detailed).
    #[wasm_bindgen(js_name = "chamferDetailed")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn chamfer_detailed(
        &mut self,
        solid: u32,
        edge_handles: Vec<u32>,
        distance: f64,
        exact_only: Option<bool>,
    ) -> Result<tsify::Ts<SolidOperationDetailedResult>, JsError> {
        Ok(self
            .chamfer_detailed_impl(solid, &edge_handles, distance, exact_only.unwrap_or(false))
            .into_ts()?)
    }

    /// Hollow a solid and return exact, disclosed-approximate, or refused
    /// results as typed data.
    ///
    /// Additive twin of [`shell`](Self::shell_solid). Like the legacy method
    /// it is exact-only by default: a kept NURBS face is refused with the
    /// legacy refusal (`operation_failed` / `internal`, message naming the
    /// NURBS face) and the topology rolled back. A positive finite
    /// `approximation_spacing` opts into the sampled NURBS inner skin, which
    /// is then disclosed as `quality: "approximate"` with the model-unit
    /// `deflection` and the `sampledFaces` handles of the input solid.
    #[wasm_bindgen(js_name = "shellDetailed")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn shell_detailed(
        &mut self,
        solid: u32,
        thickness: f64,
        open_faces: Vec<u32>,
        approximation_spacing: Option<f64>,
    ) -> Result<tsify::Ts<SolidOperationDetailedResult>, JsError> {
        Ok(self
            .shell_detailed_impl(solid, thickness, &open_faces, approximation_spacing)
            .into_ts()?)
    }

    /// Offset every face of a solid and return exact, disclosed-approximate,
    /// or refused results as typed data.
    ///
    /// Additive twin of [`offsetSolid`](Self::offset_solid), on the same
    /// engine. Analytic faces offset exactly. A NURBS input face would be
    /// offset by a sampled refit, so a result reports `quality:
    /// "approximate"` and lists those input faces under `sampledFaces`; with
    /// `exactOnly: true` the call refuses before touching topology
    /// (`quality_refused` / `exact_only_unattainable`). The offset
    /// intersector does not yet join a NURBS face to any neighbour, so a
    /// permissive NURBS offset currently ends in that engine's own refusal.
    #[wasm_bindgen(js_name = "offsetDetailed")]
    pub fn offset_detailed(
        &mut self,
        solid: u32,
        distance: f64,
        exact_only: Option<bool>,
    ) -> Result<tsify::Ts<SolidOperationDetailedResult>, JsError> {
        Ok(self
            .offset_detailed_impl(solid, distance, exact_only.unwrap_or(false))
            .into_ts()?)
    }
}

#[wasm_bindgen]
impl RemusKernel {
    /// Fillet edges on the v2 walking engine alone and return exact,
    /// disclosed-approximate, or refused results as typed data.
    ///
    /// Additive twin of [`filletV2`](Self::fillet_v2), unchanged. Quality,
    /// `details.engine` and `exactOnly` follow
    /// [`filletDetailed`](Self::fillet_detailed).
    #[wasm_bindgen(js_name = "filletV2Detailed")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn fillet_v2_detailed(
        &mut self,
        solid: u32,
        edge_handles: Vec<u32>,
        radius: f64,
        exact_only: Option<bool>,
    ) -> Result<tsify::Ts<SolidOperationDetailedResult>, JsError> {
        Ok(self
            .fillet_v2_detailed_impl(solid, &edge_handles, radius, exact_only.unwrap_or(false))
            .into_ts()?)
    }

    /// Two-distance chamfer on the v2 blend engine, as typed data.
    ///
    /// Additive twin of [`chamferV2`](Self::chamfer_v2), unchanged. Quality,
    /// `details.engine` and `exactOnly` follow
    /// [`filletDetailed`](Self::fillet_detailed). A requested edge with no
    /// dihedral to bevel (a closed face's seam, a tangent join) is left out
    /// and listed in `details.skippedEdges` as `{ edge, reason }`, `reason`
    /// being `"seam"` or `"tangent"`; the key is absent when none was.
    #[wasm_bindgen(js_name = "chamferV2Detailed")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn chamfer_v2_detailed(
        &mut self,
        solid: u32,
        edge_handles: Vec<u32>,
        d1: f64,
        d2: f64,
        exact_only: Option<bool>,
    ) -> Result<tsify::Ts<SolidOperationDetailedResult>, JsError> {
        Ok(self
            .chamfer_v2_detailed_impl(solid, &edge_handles, d1, d2, exact_only.unwrap_or(false))
            .into_ts()?)
    }

    /// Distance-angle chamfer on the v2 blend engine, as typed data.
    ///
    /// Additive twin of [`chamferDistanceAngle`](Self::chamfer_distance_angle),
    /// unchanged; `angle` is in radians, inside `(0, π/2)`. Quality,
    /// `details.engine` and `exactOnly` follow
    /// [`filletDetailed`](Self::fillet_detailed), and skipped edges
    /// [`chamferV2Detailed`](Self::chamfer_v2_detailed).
    #[wasm_bindgen(js_name = "chamferDistanceAngleDetailed")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn chamfer_distance_angle_detailed(
        &mut self,
        solid: u32,
        edge_handles: Vec<u32>,
        distance: f64,
        angle: f64,
        exact_only: Option<bool>,
    ) -> Result<tsify::Ts<SolidOperationDetailedResult>, JsError> {
        Ok(self
            .chamfer_distance_angle_detailed_impl(
                solid,
                &edge_handles,
                distance,
                angle,
                exact_only.unwrap_or(false),
            )
            .into_ts()?)
    }

    /// Variable-radius fillet, as typed data.
    ///
    /// Additive twin of [`filletVariable`](Self::fillet_variable), unchanged:
    /// `json` is the same spec array. That engine carries no engine tag, so
    /// success details hold `quality` (and `approximateFaces`) but no
    /// `engine`; `exactOnly` follows
    /// [`filletDetailed`](Self::fillet_detailed). Malformed JSON is an
    /// `invalid_argument` refusal, not a thrown error.
    #[wasm_bindgen(js_name = "filletVariableDetailed")]
    pub fn fillet_variable_detailed(
        &mut self,
        solid: u32,
        json: &str,
        exact_only: Option<bool>,
    ) -> Result<tsify::Ts<SolidOperationDetailedResult>, JsError> {
        let specs =
            serde_json::from_str::<Vec<Value>>(json).map_err(|error| WasmError::InvalidInput {
                reason: format!("invalid JSON: {error}"),
            });
        let result = match specs {
            Ok(specs) => {
                self.fillet_variable_detailed_impl(solid, &specs, exact_only.unwrap_or(false))
            }
            Err(error) => SolidOperationDetailedResult::error(
                StructuredWasmError::from(error).with_direct_operation("filletVariable"),
            ),
        };
        Ok(result.into_ts()?)
    }
}

#[wasm_bindgen]
impl RemusKernel {
    /// Change the radius of a cylindrical face and return an exact or
    /// disclosed-approximate result or a typed refusal.
    ///
    /// Additive twin of [`resizeCylindricalFace`](Self::resize_cylindrical_face_binding)
    /// on the same engine path, which is unchanged. A refusal never throws
    /// and leaves the topology as it was. A configuration outside the
    /// qualified move-face/replace-surface cells refuses with category
    /// `unsupported` and code `unsupported_move_face`; `details.reason` is
    /// `partial_reversed_wall` (a partial inward wall, such as a blind bore
    /// segment), `unsupported_neighbor` (the wall borders a face the move
    /// cannot re-intersect: `details.neighborSurfaceType` names its surface
    /// type and `details.neighborFace` its handle) or a more specific cause, and
    /// `details.surfaceType` is the selected face's surface type.
    ///
    /// A full-turn wall whose seam with a sphere carries a rolling-ball
    /// fillet takes the fillet along: the band is removed to the exact sharp
    /// seam, the wall is resized, and the measured ball radius is rolled back
    /// onto the new seam in one transaction. `details.reblend` then holds
    /// `radius`, `sourceBand` (the input band handles) and, for a freeform
    /// band, `sourceDeviation`/`resultDeviation` (each band's measured
    /// distance from its rolling-ball envelope, model units). An exact
    /// (torus) band is rebuilt exactly or refused. A freeform (NURBS) band
    /// has no exact form; it is rebuilt at the same approximate quality only
    /// with `allowApproximate: true`, and the result reports
    /// `quality: "approximate"` with `approximateFaces`. Without the
    /// permission such a wall refuses with category `quality_refused`
    /// (`exact_only_unattainable`, `details.reason:
    /// "approximate_reblend_not_permitted"`).
    ///
    /// A wall resized through the blend group it supports (the group is
    /// removed to sharp, the sharp wall resized, the group re-filleted) that
    /// cannot reach the diameter refuses with `details.kernelCode:
    /// "cylinder-diameter-unbuildable"` and `details.requestedDiameter`.
    /// `details.reason` names the step: `wall_meets_face` when the sharp-wall
    /// step refused (see `details.refusalKind` for the evidence), or
    /// `group_reblend_failed` when the group's blends do not re-fillet on the
    /// resized body, which can hold at every diameter.
    #[wasm_bindgen(js_name = "resizeCylindricalFaceDetailed")]
    pub fn resize_cylindrical_face_detailed(
        &mut self,
        solid: u32,
        face: u32,
        radius: f64,
        allow_approximate: Option<bool>,
    ) -> Result<tsify::Ts<SolidOperationDetailedResult>, JsError> {
        Ok(self
            .resize_cylindrical_face_reblend_detailed_impl(
                solid,
                face,
                radius,
                allow_approximate.unwrap_or(false),
            )
            .into_ts()?)
    }
}

/// Natively-testable bodies shared by the direct twins and the batch ops.
impl RemusKernel {
    pub(crate) fn move_faces_multi_detailed_impl(
        &mut self,
        solid: u32,
        faces: &[u32],
        distances: &[f64],
    ) -> SolidOperationDetailedResult {
        self.run_modifier_detailed("moveFacesMulti", "Move faces", |kernel| {
            kernel.move_faces_multi_detailed_body(solid, faces, distances)
        })
    }

    /// [`Self::move_faces_multi_detailed_impl`] under the caller options in
    /// `options` ([`parse_move_faces_options`]).
    pub(crate) fn move_faces_multi_detailed_with_options_impl(
        &mut self,
        solid: u32,
        faces: &[u32],
        distances: &[f64],
        options: &str,
    ) -> SolidOperationDetailedResult {
        self.run_modifier_detailed("moveFacesMulti", "Move faces", |kernel| {
            let options = parse_move_faces_options(options)?;
            let (solid, mut details) =
                remus_operations::push_pull::with_move_options(options, || {
                    kernel.move_faces_multi_detailed_body(solid, faces, distances)
                })?;
            details.insert(
                "ambiguousRim".into(),
                Value::from(options.ambiguous_rim.code()),
            );
            Ok((solid, details))
        })
    }

    fn move_faces_multi_detailed_body(
        &mut self,
        solid: u32,
        faces: &[u32],
        distances: &[f64],
    ) -> Result<(u32, Map<String, Value>), StructuredWasmError> {
        let (solid_id, face_ids) = self.resolve_multi_move(solid, faces, distances)?;
        let input = MoveInput::capture(self.topo(), solid_id)?;
        let result = remus_operations::multi_move::move_faces_multi_with_evolution(
            self.topo_mut(),
            solid_id,
            &face_ids,
            distances,
        )
        .map_err(|error| input.refusal(error))?;
        let mut details = Map::new();
        details.insert("quality".into(), Value::from("exact"));
        details.insert("distances".into(), Value::from(distances.to_vec()));
        details.insert(
            "faceEvolution".into(),
            face_move_evolution_json(&result.evolution),
        );
        Ok((solid_id_to_u32(result.solid), details))
    }

    pub(crate) fn move_faces_detailed_impl(
        &mut self,
        solid: u32,
        faces: &[u32],
        distance: f64,
    ) -> SolidOperationDetailedResult {
        self.move_faces_with_quality_detailed_impl(solid, faces, distance, None)
    }

    pub(crate) fn move_faces_with_quality_detailed_impl(
        &mut self,
        solid: u32,
        faces: &[u32],
        distance: f64,
        corner_stations: Option<u32>,
    ) -> SolidOperationDetailedResult {
        self.run_modifier_detailed("moveFaces", "Move faces", |kernel| {
            kernel.move_faces_detailed_body(solid, faces, distance, corner_stations)
        })
    }

    /// [`Self::move_faces_detailed_impl`] under the caller options in
    /// `options` ([`parse_move_faces_options`]).
    pub(crate) fn move_faces_detailed_with_options_impl(
        &mut self,
        solid: u32,
        faces: &[u32],
        distance: f64,
        options: &str,
    ) -> SolidOperationDetailedResult {
        self.run_modifier_detailed("moveFaces", "Move faces", |kernel| {
            let options = parse_move_faces_options(options)?;
            let (solid, mut details) =
                remus_operations::push_pull::with_move_options(options, || {
                    kernel.move_faces_detailed_body(solid, faces, distance, None)
                })?;
            details.insert(
                "ambiguousRim".into(),
                Value::from(options.ambiguous_rim.code()),
            );
            Ok((solid, details))
        })
    }

    fn move_faces_detailed_body(
        &mut self,
        solid: u32,
        faces: &[u32],
        distance: f64,
        corner_stations: Option<u32>,
    ) -> Result<(u32, Map<String, Value>), StructuredWasmError> {
        validate_finite(distance, "distance")?;
        let permission = face_move_permission(corner_stations)?;
        validate_work_count(u32::try_from(faces.len()).unwrap_or(u32::MAX), "faces")?;
        let solid_id = self.resolve_solid(solid)?;
        let face_ids = faces
            .iter()
            .map(|&face| self.resolve_face(face))
            .collect::<Result<Vec<_>, _>>()?;
        super::operations::validate_move_faces_topology_work(self.topo(), solid_id, &face_ids)?;
        let input = MoveInput::capture(self.topo(), solid_id)?;
        let result = remus_operations::face_move_quality::move_faces_with_quality(
            self.topo_mut(),
            solid_id,
            &face_ids,
            distance,
            permission,
        )
        .map_err(|error| input.refusal(error))?;
        let mut details = face_move_quality_json(result.quality)
            .as_object()
            .cloned()
            .unwrap_or_default();
        details.insert("distance".into(), Value::from(distance));
        Ok((solid_id_to_u32(result.result.solid), details))
    }

    pub(crate) fn fillet_detailed_impl(
        &mut self,
        solid: u32,
        edge_handles: &[u32],
        radius: f64,
        exact_only: bool,
    ) -> SolidOperationDetailedResult {
        self.run_modifier_detailed("fillet", "Fillet", |kernel| {
            validate_positive(radius, "radius")?;
            let solid_id = kernel.resolve_solid(solid)?;
            let edge_ids = edge_handles
                .iter()
                .map(|&handle| kernel.resolve_edge(handle))
                .collect::<Result<Vec<_>, _>>()?;
            let input_faces = face_set(kernel.topo(), solid_id)?;
            let result = crate::helpers::fillet_whole_selection_result(
                kernel.topo_mut(),
                solid_id,
                &edge_ids,
                radius,
            )
            .map_err(|error| {
                StructuredWasmError::blend_failure_at(error, kernel.topo(), solid_id, &edge_ids)
            })?;
            blend_outcome(
                kernel.topo(),
                "fillet",
                &input_faces,
                result.solid,
                Some(result.engine),
                exact_only,
            )
        })
    }

    pub(crate) fn chamfer_detailed_impl(
        &mut self,
        solid: u32,
        edge_handles: &[u32],
        distance: f64,
        exact_only: bool,
    ) -> SolidOperationDetailedResult {
        self.run_modifier_detailed("chamfer", "Chamfer", |kernel| {
            validate_positive(distance, "distance")?;
            let solid_id = kernel.resolve_solid(solid)?;
            let edge_ids = edge_handles
                .iter()
                .map(|&handle| kernel.resolve_edge(handle))
                .collect::<Result<Vec<_>, _>>()?;
            let input_faces = face_set(kernel.topo(), solid_id)?;
            let (result, _, engine) = crate::helpers::try_chamfer_with_engine(
                kernel.topo_mut(),
                solid_id,
                &edge_ids,
                distance,
            )
            .map_err(|error| {
                StructuredWasmError::blend_failure_at(error, kernel.topo(), solid_id, &edge_ids)
            })?;
            blend_outcome(
                kernel.topo(),
                "chamfer",
                &input_faces,
                result,
                Some(engine),
                exact_only,
            )
        })
    }

    pub(crate) fn shell_detailed_impl(
        &mut self,
        solid: u32,
        thickness: f64,
        open_faces: &[u32],
        approximation_spacing: Option<f64>,
    ) -> SolidOperationDetailedResult {
        use remus_operations::shell_op::{ShellQuality, shell_outcome_with_evolution};

        self.run_modifier_detailed("shell", "Shell", |kernel| {
            validate_positive(thickness, "thickness")?;
            if let Some(spacing) = approximation_spacing {
                validate_positive(spacing, "approximationSpacing")?;
            }
            let solid_id = kernel.resolve_solid(solid)?;
            let open_face_ids = open_faces
                .iter()
                .map(|&handle| kernel.resolve_face(handle))
                .collect::<Result<Vec<_>, _>>()?;
            let outcome = shell_outcome_with_evolution(
                kernel.topo_mut(),
                solid_id,
                thickness,
                &open_face_ids,
                approximation_spacing,
            )?
            .outcome;
            let mut details = Map::new();
            match outcome.quality {
                ShellQuality::Exact => {
                    details.insert("quality".into(), Value::from(QUALITY_EXACT));
                }
                ShellQuality::Approximate {
                    deflection,
                    sampled_faces,
                } => {
                    details.insert("quality".into(), Value::from(QUALITY_APPROXIMATE));
                    details.insert("deflection".into(), Value::from(deflection));
                    details.insert("sampledFaces".into(), Value::from(sampled_faces));
                }
            }
            Ok((solid_id_to_u32(outcome.solid), details))
        })
    }

    pub(crate) fn offset_detailed_impl(
        &mut self,
        solid: u32,
        distance: f64,
        exact_only: bool,
    ) -> SolidOperationDetailedResult {
        self.run_modifier_detailed("offset", "Offset", |kernel| {
            validate_finite(distance, "distance")?;
            let solid_id = kernel.resolve_solid(solid)?;
            // The offset engine refits every NURBS face from a sample grid
            // (`remus_offset::offset`); every analytic face offsets exactly.
            // That is known before the engine runs, so an exact-only request
            // is refused without touching topology.
            let mut sampled = Vec::new();
            for face in solid_faces(kernel.topo(), solid_id)? {
                if matches!(kernel.topo().face(face)?.surface(), FaceSurface::Nurbs(_)) {
                    sampled.push(face_id_to_u32(face));
                }
            }
            if exact_only && !sampled.is_empty() {
                return Err(StructuredWasmError::exact_only_unattainable(format!(
                    "exact-only policy: offset would refit {} NURBS face(s) from samples; \
                     the approximate offset was declined",
                    sampled.len()
                ))
                .with_detail("sampledFaces", sampled));
            }
            let result = remus_operations::offset_v2::offset_solid_v2(
                kernel.topo_mut(),
                solid_id,
                distance,
            )?;
            let mut details = Map::new();
            if sampled.is_empty() {
                details.insert("quality".into(), Value::from(QUALITY_EXACT));
            } else {
                details.insert("quality".into(), Value::from(QUALITY_APPROXIMATE));
                details.insert("sampledFaces".into(), Value::from(sampled));
            }
            Ok((solid_id_to_u32(result), details))
        })
    }

    pub(crate) fn fillet_v2_detailed_impl(
        &mut self,
        solid: u32,
        edge_handles: &[u32],
        radius: f64,
        exact_only: bool,
    ) -> SolidOperationDetailedResult {
        self.walking_blend_detailed(
            "filletV2",
            || validate_positive(radius, "radius"),
            solid,
            edge_handles,
            exact_only,
            |topo, solid, edges| remus_operations::blend_ops::fillet_v2(topo, solid, edges, radius),
        )
    }

    pub(crate) fn chamfer_v2_detailed_impl(
        &mut self,
        solid: u32,
        edge_handles: &[u32],
        d1: f64,
        d2: f64,
        exact_only: bool,
    ) -> SolidOperationDetailedResult {
        self.walking_blend_detailed(
            "chamferV2",
            || {
                validate_positive(d1, "d1")?;
                validate_positive(d2, "d2")
            },
            solid,
            edge_handles,
            exact_only,
            |topo, solid, edges| {
                remus_operations::blend_ops::chamfer_v2(topo, solid, edges, d1, d2)
            },
        )
    }

    pub(crate) fn chamfer_distance_angle_detailed_impl(
        &mut self,
        solid: u32,
        edge_handles: &[u32],
        distance: f64,
        angle: f64,
        exact_only: bool,
    ) -> SolidOperationDetailedResult {
        self.walking_blend_detailed(
            "chamferDistanceAngle",
            || {
                validate_positive(distance, "distance")?;
                validate_positive(angle, "angle")?;
                if angle >= std::f64::consts::FRAC_PI_2 {
                    return Err(WasmError::InvalidInput {
                        reason: "angle must be less than π/2".into(),
                    });
                }
                Ok(())
            },
            solid,
            edge_handles,
            exact_only,
            |topo, solid, edges| {
                remus_operations::blend_ops::chamfer_distance_angle(
                    topo, solid, edges, distance, angle,
                )
            },
        )
    }

    pub(crate) fn fillet_variable_detailed_impl(
        &mut self,
        solid: u32,
        specs: &[Value],
        exact_only: bool,
    ) -> SolidOperationDetailedResult {
        self.run_modifier_detailed("filletVariable", "Variable fillet", |kernel| {
            let solid_id = kernel.resolve_solid(solid)?;
            let edge_specs = parse_variable_fillet_specs(kernel, specs)?;
            let corners = variable_fillet_corners(specs)?;
            let input_faces = face_set(kernel.topo(), solid_id)?;
            let result = remus_operations::fillet::fillet_variable_with_corners(
                kernel.topo_mut(),
                solid_id,
                &edge_specs,
                corners,
            )
            .map_err(|error| {
                let edges: Vec<_> = edge_specs.iter().map(|spec| spec.edge).collect();
                StructuredWasmError::blend_failure_at(error, kernel.topo(), solid_id, &edges)
            })?;
            blend_outcome(
                kernel.topo(),
                "variable fillet",
                &input_faces,
                result,
                None,
                exact_only,
            )
        })
    }

    /// The default (exact-only) form of the resize twin, used by tests.
    #[cfg(test)]
    pub(crate) fn resize_cylindrical_face_detailed_impl(
        &mut self,
        solid: u32,
        face: u32,
        radius: f64,
    ) -> SolidOperationDetailedResult {
        self.resize_cylindrical_face_reblend_detailed_impl(solid, face, radius, false)
    }

    pub(crate) fn resize_cylindrical_face_reblend_detailed_impl(
        &mut self,
        solid: u32,
        face: u32,
        radius: f64,
        allow_approximate: bool,
    ) -> SolidOperationDetailedResult {
        use remus_operations::resize_blend::{
            ReblendPolicy, ReblendQuality, resize_cylindrical_face_reblended,
        };
        self.run_modifier_detailed(
            "resizeCylindricalFace",
            "Resize cylindrical face",
            |kernel| {
                crate::error::validate_resize_radius(radius, "radius")?;
                let solid_id = kernel.resolve_solid(solid)?;
                let face_id = kernel.resolve_face(face)?;
                let input_faces = face_set(kernel.topo(), solid_id)?;
                let policy = if allow_approximate {
                    ReblendPolicy::AllowApproximate
                } else {
                    ReblendPolicy::ExactOnly
                };
                match resize_cylindrical_face_reblended(
                    kernel.topo_mut(),
                    solid_id,
                    face_id,
                    radius,
                    policy,
                ) {
                    Ok(Some(reblended)) => {
                        let (handle, mut details) = blend_outcome(
                            kernel.topo(),
                            "cylindrical resize",
                            &input_faces,
                            reblended.solid,
                            None,
                            false,
                        )?;
                        details.insert("radius".into(), Value::from(radius));
                        let mut reblend = Map::new();
                        reblend.insert("radius".into(), Value::from(reblended.blend_radius));
                        reblend.insert(
                            "sourceBand".into(),
                            Value::from(
                                reblended
                                    .source_band
                                    .iter()
                                    .map(|&band| face_id_to_u32(band))
                                    .collect::<Vec<_>>(),
                            ),
                        );
                        if let ReblendQuality::Approximate {
                            source_deviation,
                            result_deviation,
                            ..
                        } = reblended.quality
                        {
                            reblend.insert("sourceDeviation".into(), Value::from(source_deviation));
                            reblend.insert("resultDeviation".into(), Value::from(result_deviation));
                        }
                        details.insert("reblend".into(), Value::Object(reblend));
                        return Ok((handle, details));
                    }
                    Ok(None) => {}
                    Err(OperationsError::ExactOnlyUnattainable) => {
                        return Err(StructuredWasmError::exact_only_unattainable(
                            "the wall's seam fillet is a freeform (NURBS) rolling-ball band with \
                             no exact form; rebuilding it on the resized wall needs \
                             allowApproximate: true",
                        )
                        .with_detail("reason", "approximate_reblend_not_permitted"));
                    }
                    Err(error) => return Err(resize_refusal(error, &input_faces)),
                }
                let result = remus_operations::push_pull::resize_cylindrical_face(
                    kernel.topo_mut(),
                    solid_id,
                    face_id,
                    radius,
                )
                .map_err(|error| resize_refusal(error, &input_faces))?;
                let (handle, mut details) = blend_outcome(
                    kernel.topo(),
                    "cylindrical resize",
                    &input_faces,
                    result,
                    None,
                    false,
                )?;
                details.insert("radius".into(), Value::from(radius));
                Ok((handle, details))
            },
        )
    }

    /// Shared body of the single-engine walking-blend twins: argument checks,
    /// handle resolution, the engine call, then quality classification.
    fn walking_blend_detailed(
        &mut self,
        operation: &'static str,
        validate: impl FnOnce() -> Result<(), WasmError>,
        solid: u32,
        edge_handles: &[u32],
        exact_only: bool,
        engine: impl FnOnce(&mut Topology, SolidId, &[EdgeId]) -> Result<BlendResult, OperationsError>,
    ) -> SolidOperationDetailedResult {
        self.run_modifier_detailed(operation, operation, |kernel| {
            validate()?;
            let solid_id = kernel.resolve_solid(solid)?;
            let edge_ids = edge_handles
                .iter()
                .map(|&handle| kernel.resolve_edge(handle))
                .collect::<Result<Vec<_>, _>>()?;
            let input_faces = face_set(kernel.topo(), solid_id)?;
            let result = engine(kernel.topo_mut(), solid_id, &edge_ids).map_err(|error| {
                StructuredWasmError::blend_failure_at(error, kernel.topo(), solid_id, &edge_ids)
            })?;
            let (handle, mut details) = blend_outcome(
                kernel.topo(),
                operation,
                &input_faces,
                result.solid,
                Some(result.engine),
                exact_only,
            )?;
            // Requested edges with no dihedral (a closed face's seam, a
            // tangent join) are left out of the blend; name them so the
            // caller can account for every edge it asked for. Absent when
            // nothing was skipped.
            if !result.skipped.is_empty() {
                let skipped = result
                    .skipped
                    .iter()
                    .map(|&(edge, reason)| {
                        serde_json::json!({
                            "edge": edge_id_to_u32(edge),
                            "reason": reason.as_str(),
                        })
                    })
                    .collect::<Vec<_>>();
                details.insert("skippedEdges".into(), Value::from(skipped));
            }
            Ok((handle, details))
        })
    }

    /// Shared envelope discipline for the modifier twins.
    ///
    /// Refuses on a poisoned kernel, opens a mutation-local rollback scope,
    /// commits it on success and rewinds it on any refusal: the refused call
    /// was never observed, so its allocations *and* retirements are undone
    /// and every live entity is exactly as it was (as the full-copy
    /// `restore_for_rollback` this replaced left it). Handles the attempt
    /// allocated stay permanently invalid (slots are never reused). The
    /// unwind guard only helps native hosts (wasm32 aborts on panic;
    /// `panics.rs` records the message there); a caught panic poisons the
    /// kernel exactly as the legacy `fillet` binding does, after the same
    /// rewind (every write is recorded before it lands).
    fn run_modifier_detailed(
        &mut self,
        operation: &'static str,
        panic_label: &str,
        body: impl FnOnce(&mut Self) -> Result<(u32, Map<String, Value>), StructuredWasmError>,
    ) -> SolidOperationDetailedResult {
        if self.poisoned {
            return SolidOperationDetailedResult::error(
                StructuredWasmError::operation_failed(
                    "Kernel poisoned after panic. Create a new RemusKernel instance.",
                )
                .with_direct_operation(operation),
            );
        }
        #[cfg(test)]
        if envelope_oracle_tests::LEGACY_ENVELOPE.get() {
            return self.legacy_run_modifier_detailed(operation, panic_label, body);
        }
        let snapshot = RollbackSnapshot::capture(self.topo_mut());
        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| body(self)));
        self.debug_assert_scope_held(&snapshot);
        match outcome {
            Ok(Ok((value, details))) => {
                snapshot.commit(self.topo_mut());
                SolidOperationDetailedResult::success_with_details(value, details)
            }
            Ok(Err(error)) => {
                snapshot.restore_like_copy(self.topo_mut());
                SolidOperationDetailedResult::error(error.with_direct_operation(operation))
            }
            Err(panic_info) => {
                self.poisoned = true;
                snapshot.restore_like_copy(self.topo_mut());
                SolidOperationDetailedResult::error(
                    StructuredWasmError::operation_failed(panic_message(&panic_info, panic_label))
                        .with_direct_operation(operation),
                )
            }
        }
    }
}

/// Face set of a solid before a modifier runs.
fn face_set(
    topo: &Topology,
    solid: SolidId,
) -> Result<HashSet<FaceId>, remus_topology::TopologyError> {
    Ok(solid_faces(topo, solid)?.into_iter().collect())
}

/// Project a cylindrical-resize failure, adding the blocking neighbour's
/// handle to an `unsupported_neighbor` refusal when that face belongs to the
/// input solid (and so stays live after the rollback). A neighbour on an
/// intermediate solid the attempt built is reported by surface type only.
fn resize_refusal(error: OperationsError, input_faces: &HashSet<FaceId>) -> StructuredWasmError {
    let neighbor = match &error {
        OperationsError::Offset(remus_offset::OffsetError::UnsupportedMoveFace {
            face,
            cause: remus_offset::UnsupportedMoveCause::UnsupportedNeighbor { .. },
            ..
        }) if input_faces.contains(face) => Some(face_id_to_u32(*face)),
        _ => None,
    };
    let structured = StructuredWasmError::from_edit(error);
    match neighbor {
        Some(handle) => structured.with_detail("neighborFace", handle),
        None => structured,
    }
}

/// Stable wire name of a blend engine.
const fn engine_name(engine: BlendEngine) -> &'static str {
    match engine {
        BlendEngine::Walking => "walking",
        BlendEngine::RollingBall => "rollingBall",
        BlendEngine::PlanarBevel => "planarBevel",
        BlendEngine::AnalyticCut => "analyticCut",
        BlendEngine::Mixed => "mixed",
    }
}

/// Whether a result face of a blend is approximate: a NURBS surface whose
/// constructing engine recorded no exact closed form for it.
///
/// Exactness is provenance, never read off the net: a rational surface is
/// exact only when the engine that built it said so
/// ([`NurbsSurface::with_exact_form`](remus_math::nurbs::surface::NurbsSurface::with_exact_form)),
/// as the chamfer floor chain does for its elliptic cone bands. A fitted,
/// sampled, lofted or walked surface records none, however close it is.
fn is_approximate_surface(surface: &FaceSurface) -> bool {
    match surface {
        FaceSurface::Nurbs(nurbs) => nurbs.exact_form().is_none(),
        FaceSurface::Plane { .. }
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => false,
    }
}

/// Classify a committed blend result and apply the exact-only policy.
///
/// A result face that is not an input face and carries a NURBS surface with
/// no recorded exact form ([`is_approximate_surface`]) is a blend wall (or a
/// re-minted neighbour) with no certified closed form, so the result is
/// disclosed as approximate. This errs toward disclosure: a re-minted input
/// NURBS face is also listed unless its surface records an exact form.
/// Analytic walls (the rolling ball's cylinders, the walking builder's
/// analytic fast paths, the planar bevel) and NURBS surfaces built exactly
/// (the chamfer floor chain's elliptic cones) are exact.
fn blend_outcome(
    topo: &Topology,
    operation: &str,
    input_faces: &HashSet<FaceId>,
    result: SolidId,
    engine: Option<BlendEngine>,
    exact_only: bool,
) -> Result<(u32, Map<String, Value>), StructuredWasmError> {
    let mut approximate = Vec::new();
    for face in solid_faces(topo, result)? {
        if !input_faces.contains(&face) && is_approximate_surface(topo.face(face)?.surface()) {
            approximate.push(face_id_to_u32(face));
        }
    }
    if exact_only && !approximate.is_empty() {
        let mut refusal = StructuredWasmError::exact_only_unattainable(format!(
            "exact-only policy: the {operation} produced {} NURBS face(s) with no exact \
             form; the approximate result was declined",
            approximate.len()
        ))
        .with_detail("approximateFaceCount", approximate.len());
        if let Some(engine) = engine {
            refusal = refusal.with_detail("engine", engine_name(engine));
        }
        return Err(refusal);
    }
    let mut details = Map::new();
    if let Some(engine) = engine {
        details.insert("engine".into(), Value::from(engine_name(engine)));
    }
    if approximate.is_empty() {
        details.insert("quality".into(), Value::from(QUALITY_EXACT));
    } else {
        details.insert("quality".into(), Value::from(QUALITY_APPROXIMATE));
        details.insert("approximateFaces".into(), Value::from(approximate));
    }
    Ok((solid_id_to_u32(result), details))
}

mod governed;

#[cfg(test)]
mod tests;

#[cfg(test)]
#[path = "modifier_detailed/envelope_oracle_tests.rs"]
mod envelope_oracle_tests;

#[cfg(test)]
mod exact_nurbs_tests;

/// The face-move options of a JSON object: `ambiguousRim` (`"refuse"`,
/// `"chamfer"` or `"draft"`). An absent key keeps its default; anything else
/// is refused.
pub fn parse_move_faces_options(
    options: &str,
) -> Result<remus_operations::push_pull::MoveFacesOptions, StructuredWasmError> {
    use remus_operations::push_pull::{AmbiguousRimResolution, MoveFacesOptions};
    let invalid = |reason: String| StructuredWasmError::invalid_argument(reason, Some("options"));
    let value: Value = serde_json::from_str(options)
        .map_err(|error| invalid(format!("moveFaces options: {error}")))?;
    let Value::Object(map) = value else {
        return Err(invalid("moveFaces options must be a JSON object".into()));
    };
    let mut parsed = MoveFacesOptions::new();
    for (key, value) in map {
        match key.as_str() {
            "ambiguousRim" => {
                let resolution = value
                    .as_str()
                    .and_then(AmbiguousRimResolution::from_code)
                    .ok_or_else(|| {
                        invalid(format!(
                            "moveFaces options: ambiguousRim must be \"refuse\", \"chamfer\", \"legacyReplay\" or \
                             \"draft\", not {value}"
                        ))
                    })?;
                parsed = parsed.with_ambiguous_rim(resolution);
            }
            _ => {
                return Err(invalid(format!(
                    "moveFaces options: unknown option \"{key}\""
                )));
            }
        }
    }
    Ok(parsed)
}
