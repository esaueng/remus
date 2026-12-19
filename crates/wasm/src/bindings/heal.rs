// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Shape healing, validation, and feature recognition bindings.

#![allow(clippy::missing_errors_doc)]

use wasm_bindgen::prelude::*;

use remus_topology::face::Face;

use crate::error::validate_finite;
use crate::handles::{edge_id_to_u32, face_id_to_u32, solid_id_to_u32};
use crate::helpers::{TOL, serialize_feature};
use crate::kernel::RemusKernel;

fn healing_repairs(
    report: &remus_operations::heal::HealingReport,
) -> Vec<crate::types::HealRepairDisclosure> {
    report
        .changes()
        .into_iter()
        .map(|change| crate::types::HealRepairDisclosure {
            kind: change.kind.code().to_string(),
            #[allow(clippy::cast_possible_truncation)]
            count: change.count as u32,
        })
        .collect()
}

fn fixer_repairs(result: &remus_heal::fix::FixResult) -> Vec<crate::types::HealRepairDisclosure> {
    result
        .actions
        .iter()
        .map(|action| crate::types::HealRepairDisclosure {
            kind: action.kind.code().to_string(),
            #[allow(clippy::cast_possible_truncation)]
            count: action.count as u32,
        })
        .collect()
}

#[wasm_bindgen]
impl RemusKernel {
    // -- Sewing ----------------------------------------------------------------

    /// Sew loose faces into a connected solid.
    ///
    /// `face_handles` is an array of face handles. Returns a solid handle.
    ///
    /// # Errors
    ///
    /// Returns an error if fewer than 2 faces or sewing fails.
    #[wasm_bindgen(js_name = "sewFaces")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn sew_faces(&mut self, face_handles: Vec<u32>, tolerance: f64) -> Result<u32, JsError> {
        validate_finite(tolerance, "tolerance")?;
        let face_ids: Vec<remus_topology::face::FaceId> = face_handles
            .iter()
            .map(|&h| self.resolve_face(h))
            .collect::<Result<_, _>>()?;
        let solid = remus_operations::sew::sew_faces(self.topo_mut(), &face_ids, tolerance)?;
        Ok(solid_id_to_u32(solid))
    }

    /// Create a solid from a set of faces by sewing them together.
    ///
    /// Alias for `sewFaces` with a default tolerance. This is the equivalent
    /// of sewing faces into a closed shell and building a solid.
    #[wasm_bindgen(js_name = "makeSolid")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn make_solid_from_faces(&mut self, face_handles: Vec<u32>) -> Result<u32, JsError> {
        let face_ids: Vec<remus_topology::face::FaceId> = face_handles
            .iter()
            .map(|&h| self.resolve_face(h))
            .collect::<Result<_, _>>()?;
        let tolerance = remus_math::tolerance::Tolerance::new().linear;
        let solid = remus_operations::sew::sew_faces(self.topo_mut(), &face_ids, tolerance)?;
        Ok(solid_id_to_u32(solid))
    }

    /// Remove all holes from a face, returning a new face with only the outer wire.
    #[wasm_bindgen(js_name = "removeHolesFromFace")]
    pub fn remove_holes_from_face(&mut self, face: u32) -> Result<u32, JsError> {
        let face_id = self.resolve_face(face)?;
        let face_data = self.topo.face(face_id)?;
        let outer_wire = face_data.outer_wire();
        let surface = face_data.surface().clone();
        let new_face = Face::new(outer_wire, vec![], surface);
        let fid = self.topo_mut().add_face(new_face);
        Ok(face_id_to_u32(fid))
    }

    /// Weld shells and faces into a single solid by sewing.
    ///
    /// Accepts an array of face handles from potentially different shells.
    /// Sews all faces together into a single solid.
    #[wasm_bindgen(js_name = "weldShellsAndFaces")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn weld_shells_and_faces(
        &mut self,
        face_handles: Vec<u32>,
        tolerance: f64,
    ) -> Result<u32, JsError> {
        validate_finite(tolerance, "tolerance")?;
        let face_ids: Vec<remus_topology::face::FaceId> = face_handles
            .iter()
            .map(|&h| self.resolve_face(h))
            .collect::<Result<_, _>>()?;
        let tol = if tolerance > 0.0 {
            tolerance
        } else {
            remus_math::tolerance::Tolerance::new().linear
        };
        let solid = remus_operations::sew::sew_faces(self.topo_mut(), &face_ids, tol)?;
        Ok(solid_id_to_u32(solid))
    }

    // -- Healing ---------------------------------------------------------------

    /// Unify adjacent faces that lie on the same geometric surface.
    ///
    /// Merges co-surface face fragments (produced by boolean operations)
    /// back into single faces, reducing face count and improving topology.
    /// Returns the number of faces removed.
    #[wasm_bindgen(js_name = "unifyFaces")]
    pub fn unify_faces(&mut self, solid: u32) -> Result<u32, JsError> {
        let solid_id = self.resolve_solid(solid)?;
        let removed = remus_operations::heal::unify_faces(self.topo_mut(), solid_id)?;
        #[allow(clippy::cast_possible_truncation)]
        Ok(removed as u32)
    }

    /// Merge co-surface faces only if the candidate passes strict validation.
    /// Returns the number of faces removed, or zero for a declined merge.
    #[wasm_bindgen(js_name = "unifyFacesIfStrict")]
    pub fn unify_faces_if_strict(&mut self, solid: u32) -> Result<u32, JsError> {
        let solid_id = self.resolve_solid(solid)?;
        let removed = remus_operations::heal::unify_faces_if_strict(self.topo_mut(), solid_id)?;
        #[allow(clippy::cast_possible_truncation)]
        Ok(removed as u32)
    }

    /// `unifyFaces` that also reports the strict validations it performs.
    ///
    /// Same merge, acceptance rule and tolerances as `unifyFaces`. Returns a
    /// JSON string of `UnifyFacesDetailedResult`: `facesMerged`,
    /// `inputErrors` (strict error count before), `resultErrors` (strict
    /// error count of the solid the caller now holds) and `reverted`. A
    /// caller that would otherwise validate the raw and the unified solid
    /// again can read both verdicts here instead.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid or topology lookups
    /// fail.
    #[wasm_bindgen(js_name = "unifyFacesChecked")]
    pub fn unify_faces_checked(&mut self, solid: u32) -> Result<JsValue, JsError> {
        let result = self.unify_faces_checked_impl(solid)?;
        Ok(serde_json::to_string(&result)
            .map_err(|error| JsError::new(&error.to_string()))?
            .into())
    }

    /// Convert all analytic geometry in a solid to NURBS representation.
    ///
    /// Replaces planes, cylinders, cones, spheres, tori with NURBS surfaces and
    /// lines, circles, ellipses with NURBS curves. NURBS surfaces and curves
    /// already in the model are left untouched. Returns the number of entities
    /// converted.
    ///
    /// Converts every analytic surface and curve to a NURBS representation.
    /// Stored pcurves are dropped during conversion — callers that depend on
    /// pcurves should recompute them afterwards.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid or conversion fails.
    #[wasm_bindgen(js_name = "convertToBspline")]
    pub fn convert_to_bspline(&mut self, solid: u32) -> Result<u32, JsError> {
        let solid_id = self.resolve_solid(solid)?;
        let count = remus_operations::heal::convert_to_bspline(self.topo_mut(), solid_id)?;
        #[allow(clippy::cast_possible_truncation)]
        Ok(count as u32)
    }

    /// Recognize and replace NURBS faces and edges with their analytic
    /// (elementary) forms wherever possible (Plane/Cylinder/Sphere/
    /// Cone/Torus surfaces; Line/Circle/Ellipse edges).
    ///
    /// Inverse of `convertToBspline`: useful after STEP/IGES import
    /// to recover analytic types from B-spline-only exports.
    /// Returns the total number of faces and edges converted.
    ///
    /// # Errors
    ///
    /// Returns an error if topology lookups fail.
    #[wasm_bindgen(js_name = "convertToElementary")]
    pub fn convert_to_elementary(&mut self, solid: u32) -> Result<u32, JsError> {
        let solid_id = self.resolve_solid(solid)?;
        let count = remus_operations::heal::convert_to_elementary(self.topo_mut(), solid_id, TOL)?;
        #[allow(clippy::cast_possible_truncation)]
        Ok(count as u32)
    }

    /// Rewrite the NURBS faces and edges of a solid that are planes,
    /// cylinders, cones, spheres, tori, lines or conics as those exact
    /// carriers, all or nothing, with each face's measured deviation.
    ///
    /// `tolerance` defaults to `max(1e-6, 1e-5 · size)` of the solid. Every
    /// handle is kept. Returns JSON `{"solid", "tolerance", "size", "faces":
    /// [{"face", "carrier", "maxDeviation", "bound", "samples", "flipped"}],
    /// "edges", "declinedFaces", "pcurvesRebuilt", "pcurvesDropped"}`;
    /// `bound` is `"controlNet"` (a bound over the whole face) or `"sampled"`
    /// (the largest of `samples` measurements on every knot span).
    ///
    /// # Errors
    ///
    /// Refuses a tolerance that is negative or not finite, and a rebuilt
    /// pcurve that fails its SameParameter check; nothing changes then.
    #[wasm_bindgen(js_name = "normalizeToElementary")]
    pub fn normalize_to_elementary(
        &mut self,
        solid: u32,
        tolerance: Option<f64>,
    ) -> Result<String, JsError> {
        self.normalize_to_elementary_json(solid, tolerance, false)
            .map(|value| value.to_string())
            .map_err(|error| JsError::new(error.message()))
    }

    /// [`Self::normalize_to_elementary`] with construction history: the
    /// report plus `op`, the journal entry (kind `normalize_to_elementary`)
    /// that records every face, edge and vertex as modified into itself, so
    /// persistent references resolve across it.
    ///
    /// # Errors
    ///
    /// As `normalizeToElementary`; topology and journal roll back together.
    #[wasm_bindgen(js_name = "normalizeToElementaryJournaled")]
    pub fn normalize_to_elementary_journaled(
        &mut self,
        solid: u32,
        tolerance: Option<f64>,
    ) -> Result<String, JsError> {
        self.normalize_to_elementary_json(solid, tolerance, true)
            .map(|value| value.to_string())
            .map_err(|error| JsError::new(error.message()))
    }

    /// Heal a solid topology.
    ///
    /// Returns the number of issues fixed.
    #[wasm_bindgen(js_name = "healSolid")]
    pub fn heal_solid(&mut self, solid: u32) -> Result<u32, JsError> {
        let solid_id = self.resolve_solid(solid)?;
        let report = remus_operations::heal::heal_solid(self.topo_mut(), solid_id, TOL)?;
        #[allow(clippy::cast_possible_truncation)]
        Ok((report.vertices_merged
            + report.degenerate_edges_removed
            + report.orientations_fixed
            + report.wire_gaps_closed
            + report.small_faces_removed
            + report.duplicate_faces_removed) as u32)
    }

    /// Heal a solid and return exact repair categories plus a verified-valid
    /// postcondition. Invalid or unverifiable results are rolled back and
    /// returned as typed errors.
    #[wasm_bindgen(js_name = "healSolidDetailed")]
    pub fn heal_solid_detailed(&mut self, solid: u32) -> Result<JsValue, JsError> {
        let result = self.heal_solid_detailed_impl(solid)?;
        Ok(serde_json::to_string(&result)
            .map_err(|error| JsError::new(&error.to_string()))?
            .into())
    }

    /// Validate, heal, and re-validate a solid in one pass.
    ///
    /// Returns the number of remaining validation errors after repair.
    /// A return value of 0 means the solid is valid after repair.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid.
    #[wasm_bindgen(js_name = "repairSolid")]
    pub fn repair_solid(&mut self, solid: u32) -> Result<u32, JsError> {
        let solid_id = self.resolve_solid(solid)?;
        let report = remus_operations::heal::repair_solid(self.topo_mut(), solid_id, TOL)?;
        #[allow(clippy::cast_possible_truncation)]
        Ok(report.after.error_count() as u32)
    }

    /// Validate, heal, and re-validate a solid with exact repair disclosure.
    /// Success always means both independent validators accepted the result.
    #[wasm_bindgen(js_name = "repairSolidDetailed")]
    pub fn repair_solid_detailed(&mut self, solid: u32) -> Result<JsValue, JsError> {
        let result = self.repair_solid_detailed_impl(solid)?;
        Ok(serde_json::to_string(&result)
            .map_err(|error| JsError::new(&error.to_string()))?
            .into())
    }

    /// Remove degenerate (zero-length) edges from a solid.
    ///
    /// Returns the number of edges removed.
    #[wasm_bindgen(js_name = "removeDegenerateEdges")]
    pub fn remove_degenerate_edges(&mut self, solid: u32, tolerance: f64) -> Result<u32, JsError> {
        validate_finite(tolerance, "tolerance")?;
        let solid_id = self.resolve_solid(solid)?;
        let count =
            remus_operations::heal::remove_degenerate_edges(self.topo_mut(), solid_id, tolerance)?;
        #[allow(clippy::cast_possible_truncation)]
        Ok(count as u32)
    }

    /// Fix face orientations to ensure consistent outward normals.
    ///
    /// Returns the number of faces fixed.
    #[wasm_bindgen(js_name = "fixFaceOrientations")]
    pub fn fix_face_orientations(&mut self, solid: u32) -> Result<u32, JsError> {
        let solid_id = self.resolve_solid(solid)?;
        let count = remus_operations::heal::fix_face_orientations(self.topo_mut(), solid_id)?;
        #[allow(clippy::cast_possible_truncation)]
        Ok(count as u32)
    }

    // -- Defeaturing & Feature Recognition -------------------------------------

    /// Remove specified faces from a solid (defeaturing).
    ///
    /// `face_handles` is an array of face handles to remove.
    /// Returns a new solid handle.
    #[wasm_bindgen(js_name = "defeature")]
    #[allow(clippy::needless_pass_by_value)]
    pub fn defeature(&mut self, solid: u32, face_handles: Vec<u32>) -> Result<u32, JsError> {
        super::operations::validate_defeature_face_count(face_handles.len())?;
        let solid_id = self.resolve_solid(solid)?;
        let face_ids: Vec<_> = face_handles
            .iter()
            .map(|&h| self.resolve_face(h))
            .collect::<Result<Vec<_>, _>>()?;
        let result = remus_operations::defeature::defeature(self.topo_mut(), solid_id, &face_ids)?;
        Ok(solid_id_to_u32(result))
    }

    /// Detect small features (faces below an area threshold).
    ///
    /// Returns an array of face handles.
    #[wasm_bindgen(js_name = "detectSmallFeatures")]
    pub fn detect_small_features(
        &self,
        solid: u32,
        area_threshold: f64,
        deflection: f64,
    ) -> Result<Vec<u32>, JsError> {
        validate_finite(area_threshold, "area_threshold")?;
        validate_finite(deflection, "deflection")?;
        let solid_id = self.resolve_solid(solid)?;
        let faces = remus_operations::defeature::detect_small_features(
            &self.topo,
            solid_id,
            area_threshold,
            deflection,
        )?;
        Ok(faces.iter().map(|f| face_id_to_u32(*f)).collect())
    }

    /// Recognize geometric features in a solid.
    ///
    /// Returns a JSON string describing the recognized features.
    #[wasm_bindgen(js_name = "recognizeFeatures")]
    pub fn recognize_features(&self, solid: u32, deflection: f64) -> Result<String, JsError> {
        validate_finite(deflection, "deflection")?;
        let solid_id = self.resolve_solid(solid)?;
        let features = remus_operations::feature_recognition::recognize_features(
            &self.topo, solid_id, deflection,
        )?;
        let json_features: Vec<serde_json::Value> =
            features.iter().map(serialize_feature).collect();
        Ok(serde_json::Value::Array(json_features).to_string())
    }
}

impl RemusKernel {
    /// The normalization report as JSON, journaled or not.
    pub(crate) fn normalize_to_elementary_json(
        &mut self,
        solid: u32,
        tolerance: Option<f64>,
        journaled: bool,
    ) -> Result<serde_json::Value, crate::error::StructuredWasmError> {
        use crate::error::StructuredWasmError;
        use remus_heal::custom::normalize::{DeviationBound, NormalizeOptions};

        if let Some(value) = tolerance
            && !(value.is_finite() && value >= 0.0)
        {
            return Err(StructuredWasmError::invalid_argument(
                "'tolerance' must be finite and not negative",
                Some("tolerance"),
            ));
        }
        let solid_id = self
            .resolve_solid(solid)
            .map_err(StructuredWasmError::from)?;
        let options = NormalizeOptions { tolerance };
        let (report, op) = if journaled {
            let result = remus_operations::journal_ops::normalize_to_elementary_journaled(
                self.topo_mut(),
                solid_id,
                options,
            )
            .map_err(StructuredWasmError::from)?;
            (result.report, Some(result.op))
        } else {
            let report =
                remus_operations::heal::normalize_to_elementary(self.topo_mut(), solid_id, options)
                    .map_err(StructuredWasmError::from)?;
            (report, None)
        };
        let faces: Vec<serde_json::Value> = report
            .faces
            .iter()
            .map(|face| {
                let (bound, samples) = match face.bound {
                    DeviationBound::ControlNet => ("controlNet", None),
                    DeviationBound::Sampled(samples) => ("sampled", Some(samples)),
                };
                serde_json::json!({
                    "face": face_id_to_u32(face.face),
                    "carrier": face.carrier,
                    "maxDeviation": face.max_deviation,
                    "bound": bound,
                    "samples": samples,
                    "flipped": face.flipped,
                })
            })
            .collect();
        let mut value = serde_json::json!({
            "solid": solid_id_to_u32(solid_id),
            "tolerance": report.tolerance,
            "size": report.size,
            "faces": faces,
            "edges": report.edges.iter().map(|edge| edge_id_to_u32(*edge)).collect::<Vec<_>>(),
            "declinedFaces": report
                .declined_faces
                .iter()
                .map(|face| face_id_to_u32(*face))
                .collect::<Vec<_>>(),
            "pcurvesRebuilt": report.pcurves_rebuilt,
            "pcurvesDropped": report.pcurves_dropped,
            "tolerancesRaised": report.tolerances_raised,
        });
        if let Some(op) = op {
            value["op"] = serde_json::json!(op.value());
        }
        Ok(value)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use crate::kernel::RemusKernel;

    #[test]
    fn unify_faces_checked_reports_merge_and_validations() {
        let mut k = RemusKernel::new();
        // L-shaped fuse of two corner-sharing boxes leaves coplanar z-face
        // fragments that unify (see operations::heal tests).
        let r = k.execute_batch(
            r#"[
                {"op": "makeBox", "args": {"width": 3, "height": 1, "depth": 1}},
                {"op": "makeBox", "args": {"width": 1, "height": 3, "depth": 1}},
                {"op": "fuseWithOptions", "args": {"solidA": 0, "solidB": 1, "unifyFaces": false}}
            ]"#,
        );
        let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
        assert!(parsed[2]["ok"].is_u64(), "fuse failed: {r}");
        let fused = parsed[2]["ok"].as_u64().unwrap();
        #[allow(clippy::cast_possible_truncation)]
        let fused = fused as u32;
        let faces_before = k.get_solid_faces(fused).unwrap().len();

        let report = k.unify_faces_checked_impl(fused).unwrap();
        let faces_after = k.get_solid_faces(fused).unwrap().len();

        assert!(report.faces_merged > 0, "expected a merge: {report:?}");
        assert_eq!(faces_before - faces_after, report.faces_merged as usize);
        assert_eq!(report.input_errors, 0);
        assert_eq!(report.result_errors, 0);
        assert!(!report.reverted);
        assert_eq!(k.validate_solid(fused).unwrap(), report.result_errors);
        assert!(k.unify_faces_checked_impl(9_999).is_err());
    }

    #[test]
    fn convert_to_bspline_returns_count_and_solid() {
        let mut k = RemusKernel::new();
        let r = k.execute_batch(
            r#"[
                {"op": "makeCylinder", "args": {"radius": 1, "height": 2}},
                {"op": "convertToBspline", "args": {"solid": 0}}
            ]"#,
        );
        let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
        let ok = parsed[1]["ok"].as_object().expect("expected ok object");
        assert!(ok.get("solid").is_some(), "missing 'solid' field");
        let converted = ok["converted"].as_u64().expect("expected 'converted' u64");
        // Cylinder has 3 faces (lateral + 2 caps) and 3 edges (2 circles + 1 seam)
        // → 6 conversions on first run.
        assert!(converted >= 5, "expected >=5 conversions, got {converted}");
    }

    #[test]
    fn convert_to_bspline_invalid_handle_errors() {
        let mut k = RemusKernel::new();
        let r = k.execute_batch(r#"[{"op": "convertToBspline", "args": {"solid": 999}}]"#);
        let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
        assert!(
            parsed[0]["error"].is_string(),
            "expected error for invalid handle, got: {}",
            parsed[0]
        );
    }

    #[test]
    fn convert_to_bspline_idempotent_second_call_is_zero() {
        let mut k = RemusKernel::new();
        let r = k.execute_batch(
            r#"[
                {"op": "makeBox", "args": {"width": 1, "height": 1, "depth": 1}},
                {"op": "convertToBspline", "args": {"solid": 0}},
                {"op": "convertToBspline", "args": {"solid": 0}}
            ]"#,
        );
        let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
        let first = parsed[1]["ok"]["converted"].as_u64().unwrap();
        let second = parsed[2]["ok"]["converted"].as_u64().unwrap();
        assert!(first > 0);
        assert_eq!(second, 0, "second pass should convert nothing");
    }

    #[test]
    fn convert_to_elementary_via_batch_round_trip() {
        // Round-trip a cylinder through the batch dispatch: NURBS-ify
        // it, then recognize back. The convertToElementary entry was
        // missing from `dispatch_op` before this PR, so prior to the
        // fix this test would have hit the catch-all "unknown
        // operation" arm.
        let mut k = RemusKernel::new();
        let r = k.execute_batch(
            r#"[
                {"op": "makeCylinder", "args": {"radius": 1, "height": 2}},
                {"op": "convertToBspline", "args": {"solid": 0}},
                {"op": "convertToElementary", "args": {"solid": 0}}
            ]"#,
        );
        let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
        // convertToElementary must reach the dispatch arm — not the
        // catch-all — so the result is `ok`, not `error`.
        let ok = parsed[2]["ok"]
            .as_object()
            .expect("convertToElementary should be dispatched, got error");
        assert!(ok.get("solid").is_some(), "missing 'solid' field");
        let converted = ok["converted"].as_u64().expect("expected 'converted' u64");
        assert!(
            converted > 0,
            "expected >=1 recognition (the cylinder lateral face at minimum), got {converted}"
        );
    }

    #[test]
    fn normalize_to_elementary_via_batch_reports_every_face() {
        for (op, journaled) in [
            ("normalizeToElementary", false),
            ("normalizeToElementaryJournaled", true),
        ] {
            let mut k = RemusKernel::new();
            let r = k.execute_batch(&format!(
                r#"[
                    {{"op": "makeCylinder", "args": {{"radius": 1.5, "height": 4}}}},
                    {{"op": "convertToBspline", "args": {{"solid": 0}}}},
                    {{"op": "{op}", "args": {{"solid": 0}}}},
                    {{"op": "volume", "args": {{"solid": 0}}}}
                ]"#
            ));
            let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
            let ok = &parsed[2]["ok"];
            assert!(ok["faces"].is_array(), "{op}: {parsed}");
            let faces = ok["faces"].as_array().unwrap();
            let mut carriers: Vec<_> = faces
                .iter()
                .map(|face| face["carrier"].as_str().unwrap())
                .collect();
            remus_math::compact_sort::CompactSort::compact_sort_unstable(&mut carriers[..]);
            assert_eq!(carriers, ["cylinder", "plane", "plane"], "{op}");
            for face in faces {
                assert!(
                    face["maxDeviation"].as_f64().unwrap() <= ok["tolerance"].as_f64().unwrap()
                );
                assert!(matches!(
                    face["bound"].as_str(),
                    Some("controlNet" | "sampled")
                ));
                assert!(face["flipped"].is_boolean());
            }
            assert!(!ok["edges"].as_array().unwrap().is_empty(), "{op}");
            assert!(ok["declinedFaces"].as_array().unwrap().is_empty(), "{op}");
            assert_eq!(ok["op"].is_u64(), journaled, "{op}: {ok}");
            let volume = parsed[3]["ok"].as_f64().unwrap();
            let exact = std::f64::consts::PI * 1.5 * 1.5 * 4.0;
            assert!((volume - exact).abs() < 1e-9 * exact, "{op}: {volume}");
        }
    }

    #[test]
    fn normalize_to_elementary_refusals_leave_the_session_unchanged() {
        for op in ["normalizeToElementary", "normalizeToElementaryJournaled"] {
            for (args, field) in [
                (r#"{"solid": 0, "tolerance": -1}"#, "tolerance"),
                (r#"{"solid": 0, "tolerance": -0.5}"#, "tolerance"),
                (r#"{"solid": 999}"#, "solid"),
            ] {
                let mut k = RemusKernel::new();
                let r = k.execute_batch(&format!(
                    r#"[
                        {{"op": "makeBox", "args": {{"width": 1, "height": 2, "depth": 3}}}},
                        {{"op": "convertToBspline", "args": {{"solid": 0}}}},
                        {{"op": "{op}", "args": {args}}},
                        {{"op": "convertToBspline", "args": {{"solid": 0}}}}
                    ]"#
                ));
                let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
                assert!(parsed[2]["error"].is_string(), "{op} {field}: {parsed}");
                // Nothing was converted back, so there is nothing left to
                // turn into B-splines.
                assert_eq!(
                    parsed[3]["ok"]["converted"].as_u64(),
                    Some(0),
                    "{op} {field}"
                );
            }
        }
    }

    #[test]
    fn convert_to_elementary_via_batch_invalid_handle_errors() {
        let mut k = RemusKernel::new();
        let r = k.execute_batch(r#"[{"op": "convertToElementary", "args": {"solid": 999}}]"#);
        let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
        assert!(
            parsed[0]["error"].is_string(),
            "expected error for invalid handle, got: {}",
            parsed[0]
        );
    }
}

// ── Configurable healing ────────────────────────────────────────────────

/// Parse a `{tolerance?, fixes?}` JSON object into a [`FixConfig`] plus an
/// optional tolerance override.
///
/// `fixes` maps camelCase fix names to `"off" | "auto" | "on"`. Unknown fix
/// names and unknown mode strings are errors — a typo must not silently run
/// with defaults.
fn parse_heal_config(
    json: &str,
) -> Result<(remus_heal::fix::config::FixConfig, Option<f64>), crate::error::WasmError> {
    use remus_heal::fix::config::{FixConfig, FixMode};

    use crate::error::WasmError;

    let val: serde_json::Value =
        serde_json::from_str(json).map_err(|e| WasmError::InvalidInput {
            reason: format!("invalid heal config JSON: {e}"),
        })?;

    let tolerance = match val.get("tolerance") {
        None | Some(serde_json::Value::Null) => None,
        Some(t) => {
            let t = t.as_f64().ok_or_else(|| WasmError::InvalidInput {
                reason: "heal config 'tolerance' must be a number".into(),
            })?;
            if !(t.is_finite() && t > 0.0) {
                return Err(WasmError::InvalidInput {
                    reason: format!("heal config 'tolerance' must be positive and finite, got {t}"),
                });
            }
            Some(t)
        }
    };

    let mut config = FixConfig::default();
    if let Some(fixes) = val.get("fixes") {
        let map = fixes.as_object().ok_or_else(|| WasmError::InvalidInput {
            reason: "heal config 'fixes' must be an object".into(),
        })?;
        for (name, mode_val) in map {
            let mode = match mode_val.as_str() {
                Some("off") => FixMode::Off,
                Some("auto") => FixMode::Auto,
                Some("on") => FixMode::On,
                _ => {
                    return Err(WasmError::InvalidInput {
                        reason: format!(
                            "fix '{name}' mode must be \"off\", \"auto\", or \"on\", got {mode_val}"
                        ),
                    });
                }
            };
            let slot: &mut FixMode = match name.as_str() {
                "reorder" => &mut config.fix_reorder,
                "connectivity" => &mut config.fix_connectivity,
                "closure" => &mut config.fix_closure,
                "smallEdges" => &mut config.fix_small_edges,
                "selfIntersection" => &mut config.fix_self_intersection,
                "degenerateEdges" => &mut config.fix_degenerate_edges,
                "gaps2d" => &mut config.fix_gaps_2d,
                "gaps3d" => &mut config.fix_gaps_3d,
                "lacking" => &mut config.fix_lacking,
                "notched" => &mut config.fix_notched,
                "tail" => &mut config.fix_tail,
                "intersectingEdges" => &mut config.fix_intersecting_edges,
                "wireOrientation" => &mut config.fix_wire_orientation,
                "addNaturalBound" => &mut config.fix_add_natural_bound,
                "missingSeam" => &mut config.fix_missing_seam,
                "smallArea" => &mut config.fix_small_area,
                "duplicateFaces" => &mut config.fix_duplicate_faces,
                "intersectingWires" => &mut config.fix_intersecting_wires,
                "orientation" => &mut config.fix_orientation,
                "sameParameter" => &mut config.fix_same_parameter,
                "vertexTolerance" => &mut config.fix_vertex_tolerance,
                "pcurve" => &mut config.fix_pcurve,
                "coincidentVertices" => &mut config.fix_coincident_vertices,
                "wireframe" => &mut config.fix_wireframe,
                "splitCommonVertex" => &mut config.fix_split_common_vertex,
                "smallFaces" => &mut config.fix_small_faces,
                other => {
                    return Err(WasmError::InvalidInput {
                        reason: format!("unknown fix name: '{other}'"),
                    });
                }
            };
            *slot = mode;
        }
    }
    Ok((config, tolerance))
}

/// Natively-testable implementations (`JsError` cannot be constructed on
/// non-wasm targets).
impl RemusKernel {
    pub(crate) fn heal_solid_detailed_impl(
        &mut self,
        solid: u32,
    ) -> Result<crate::types::HealDetailedResult, crate::error::WasmError> {
        let solid_id =
            self.resolve_solid(solid)
                .map_err(|_| crate::error::WasmError::InvalidHandle {
                    entity: "solid",
                    index: solid as usize,
                })?;
        let report = remus_operations::heal::heal_solid(self.topo_mut(), solid_id, TOL)?;
        #[allow(clippy::cast_possible_truncation)]
        Ok(crate::types::HealDetailedResult {
            solid,
            repairs: healing_repairs(&report),
            total_repairs: report.total() as u32,
            verified: true,
        })
    }

    pub(crate) fn unify_faces_checked_impl(
        &mut self,
        solid: u32,
    ) -> Result<crate::types::UnifyFacesDetailedResult, crate::error::WasmError> {
        let solid_id =
            self.resolve_solid(solid)
                .map_err(|_| crate::error::WasmError::InvalidHandle {
                    entity: "solid",
                    index: solid as usize,
                })?;
        let report = remus_operations::heal::unify_faces_checked(self.topo_mut(), solid_id)?;
        #[allow(clippy::cast_possible_truncation)]
        Ok(crate::types::UnifyFacesDetailedResult {
            faces_merged: report.faces_merged as u32,
            input_errors: report.input_errors as u32,
            result_errors: report.result_errors as u32,
            reverted: report.reverted,
        })
    }

    pub(crate) fn repair_solid_detailed_impl(
        &mut self,
        solid: u32,
    ) -> Result<crate::types::RepairDetailedResult, crate::error::WasmError> {
        let solid_id =
            self.resolve_solid(solid)
                .map_err(|_| crate::error::WasmError::InvalidHandle {
                    entity: "solid",
                    index: solid as usize,
                })?;
        let report = remus_operations::heal::repair_solid(self.topo_mut(), solid_id, TOL)?;
        #[allow(clippy::cast_possible_truncation)]
        Ok(crate::types::RepairDetailedResult {
            solid,
            errors_before: report.before.error_count() as u32,
            repairs: healing_repairs(&report.healing),
            total_repairs: report.total_repairs() as u32,
            errors_after: (report.after.error_count() + report.check_after.error_count()) as u32,
            verified: report.is_valid_after(),
        })
    }

    pub(crate) fn fix_shape_with_config_impl(
        &mut self,
        solid: u32,
        config_json: &str,
    ) -> Result<crate::types::HealFixResult, crate::error::WasmError> {
        self.fix_shape_report_impl(solid, config_json, false)
            .map(|(report, _)| report)
    }

    pub(crate) fn fix_shape_report_impl(
        &mut self,
        solid: u32,
        config_json: &str,
        journaled: bool,
    ) -> Result<
        (
            crate::types::HealFixResult,
            Option<remus_topology::journal::OpId>,
        ),
        crate::error::WasmError,
    > {
        let (config, tolerance) = parse_heal_config(config_json)?;
        let solid_id =
            self.resolve_solid(solid)
                .map_err(|_| crate::error::WasmError::InvalidHandle {
                    entity: "solid",
                    index: solid as usize,
                })?;
        let (report, op) = if journaled {
            let result = remus_operations::journal_ops::fix_shape_journaled(
                self.topo_mut(),
                solid_id,
                &config,
                tolerance,
            )?;
            (result.result, Some(result.op))
        } else {
            (
                remus_operations::heal::fix_shape_verified(
                    self.topo_mut(),
                    solid_id,
                    &config,
                    tolerance,
                )?,
                None,
            )
        };
        #[allow(clippy::cast_possible_truncation)]
        Ok((
            crate::types::HealFixResult {
                solid: solid_id_to_u32(report.solid),
                actions_taken: report.fixing.actions_taken as u32,
                done: report.fixing.status.is_done(),
                failed: false,
                repairs: fixer_repairs(&report.fixing),
                verified: report.is_valid_after(),
            },
            op,
        ))
    }

    #[allow(clippy::needless_pass_by_value)]
    pub(crate) fn run_heal_pipeline_impl(
        &mut self,
        solid: u32,
        steps: Vec<String>,
    ) -> Result<crate::types::HealPipelineResult, crate::error::WasmError> {
        self.heal_pipeline_report_impl(solid, steps, false)
            .map(|(report, _)| report)
    }

    #[allow(clippy::needless_pass_by_value)]
    pub(crate) fn heal_pipeline_report_impl(
        &mut self,
        solid: u32,
        steps: Vec<String>,
        journaled: bool,
    ) -> Result<
        (
            crate::types::HealPipelineResult,
            Option<remus_topology::journal::OpId>,
        ),
        crate::error::WasmError,
    > {
        const MAX_HEAL_PIPELINE_STEPS: usize = 32;
        if steps.is_empty() {
            return Err(crate::error::WasmError::InvalidInput {
                reason: "heal pipeline needs at least one step".into(),
            });
        }
        if steps.len() > MAX_HEAL_PIPELINE_STEPS {
            return Err(crate::error::WasmError::InvalidInput {
                reason: format!("heal pipeline accepts at most {MAX_HEAL_PIPELINE_STEPS} steps"),
            });
        }
        let solid_id =
            self.resolve_solid(solid)
                .map_err(|_| crate::error::WasmError::InvalidHandle {
                    entity: "solid",
                    index: solid as usize,
                })?;
        let mut process = remus_heal::pipeline::process::HealProcess::new();
        let valid_steps: std::collections::HashSet<&str> =
            process.registry_mut().names().into_iter().collect();
        if let Some(step) = steps
            .iter()
            .find(|step| !valid_steps.contains(step.as_str()))
        {
            return Err(crate::error::WasmError::InvalidInput {
                reason: format!("heal pipeline: unknown operator: {step}"),
            });
        }
        for step in &steps {
            process.add_step(step);
        }
        let (report, op) = if journaled {
            let result = remus_operations::journal_ops::heal_pipeline_journaled(
                self.topo_mut(),
                solid_id,
                &process,
            )?;
            (result.result, Some(result.op))
        } else {
            (
                remus_operations::heal::run_heal_pipeline_verified(
                    self.topo_mut(),
                    solid_id,
                    &process,
                )?,
                None,
            )
        };
        #[allow(clippy::cast_possible_truncation)]
        Ok((
            crate::types::HealPipelineResult {
                solid: solid_id_to_u32(report.solid),
                steps: steps
                    .iter()
                    .zip(report.steps.iter())
                    .map(|(name, r)| crate::types::HealStepResult {
                        step: name.clone(),
                        actions_taken: r.actions_taken as u32,
                        done: r.status.is_done(),
                        failed: false,
                        repairs: fixer_repairs(r),
                    })
                    .collect(),
                verified: report.is_valid_after(),
            },
            op,
        ))
    }
}

#[wasm_bindgen]
impl RemusKernel {
    /// Heal a solid with a per-fix configuration instead of the fixed
    /// [`healSolid`](Self::heal_solid) recipe.
    ///
    /// `configJson` is `{ "tolerance"?: number, "fixes"?: { <name>: mode } }`
    /// where every mode is `"off"`, `"auto"` (apply when analysis detects the
    /// issue — the default), or `"on"` (always attempt). Unknown fix names
    /// error rather than silently running with defaults. Fix names:
    /// `reorder`, `connectivity`, `closure`, `smallEdges`, `selfIntersection`,
    /// `degenerateEdges`, `gaps2d`, `gaps3d`, `lacking`, `notched`, `tail`,
    /// `intersectingEdges`, `wireOrientation`, `addNaturalBound`,
    /// `missingSeam`, `smallArea`, `duplicateFaces`, `intersectingWires`,
    /// `orientation`, `sameParameter`, `vertexTolerance`, `pcurve`,
    /// `coincidentVertices`, `wireframe`, `splitCommonVertex`, `smallFaces`.
    ///
    /// Returns a JSON string `{ solid, actionsTaken, done, failed, repairs,
    /// verified }` (see the `HealFixResult` TypeScript type); `solid` is the
    /// healed solid's handle and may differ from the input. Success is
    /// committed only after both validators accept the result.
    #[wasm_bindgen(js_name = "fixShapeWithConfig")]
    pub fn fix_shape_with_config(
        &mut self,
        solid: u32,
        config_json: &str,
    ) -> Result<JsValue, JsError> {
        let result = self.fix_shape_with_config_impl(solid, config_json)?;
        Ok(serde_json::to_string(&result)
            .map_err(|e| JsError::new(&e.to_string()))?
            .into())
    }

    /// Run a custom sequence of healing operators on a solid.
    ///
    /// `steps` names built-in operators, executed in order: `fix_shape`,
    /// `unify_same_domain`, `direct_faces`, `same_parameter`,
    /// `merge_vertices`, `drop_small_edges`, `drop_small_faces`,
    /// `remove_internal_wires`, `sew_shells`, `split_common_vertex`,
    /// `convert_to_bspline`, `convert_to_elementary`, `fix_wireframe`
    /// (see [`heal_pipeline_steps`](Self::heal_pipeline_steps)). An unknown
    /// step name fails the whole run before any mutation of later steps.
    ///
    /// Returns a JSON string `{ solid, steps: [{step, actionsTaken, done,
    /// failed, repairs}], verified }` (see the `HealPipelineResult`
    /// TypeScript type). Success is committed only after both validators
    /// accept the result.
    #[wasm_bindgen(js_name = "runHealPipeline")]
    pub fn run_heal_pipeline(
        &mut self,
        solid: u32,
        steps: Vec<String>,
    ) -> Result<JsValue, JsError> {
        let result = self.run_heal_pipeline_impl(solid, steps)?;
        Ok(serde_json::to_string(&result)
            .map_err(|e| JsError::new(&e.to_string()))?
            .into())
    }

    /// Names of the built-in healing pipeline operators accepted by
    /// [`run_heal_pipeline`](Self::run_heal_pipeline).
    #[wasm_bindgen(js_name = "healPipelineSteps")]
    #[must_use]
    #[allow(clippy::unused_self)] // instance method so JS finds it on the kernel
    pub fn heal_pipeline_steps(&self) -> Vec<String> {
        let mut process = remus_heal::pipeline::process::HealProcess::new();
        process
            .registry_mut()
            .names()
            .into_iter()
            .map(String::from)
            .collect()
    }
}

#[cfg(test)]
mod heal_config_tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use crate::kernel::RemusKernel;

    fn make_box(k: &mut RemusKernel) -> u32 {
        k.make_box_solid(2.0, 2.0, 2.0).unwrap()
    }

    #[test]
    fn fix_with_default_config_keeps_valid_box_intact() {
        let mut k = RemusKernel::new();
        let solid = make_box(&mut k);
        let r = k
            .fix_shape_with_config_impl(solid, r#"{"tolerance": 1e-6}"#)
            .unwrap();
        assert!(!r.failed, "healing a valid box must not fail: {r:?}");
        // The healed solid still resolves and keeps its volume.
        let vol = k.volume(r.solid, 0.01).unwrap();
        assert!((vol - 8.0).abs() < 0.05, "volume after heal = {vol}");
    }

    #[test]
    fn detailed_healing_reports_verified_success_and_typed_refusal() {
        let mut k = RemusKernel::new();
        let solid = make_box(&mut k);
        let success = k.repair_solid_detailed_impl(solid).unwrap();
        assert!(success.verified);
        assert_eq!(success.errors_after, 0);
        assert_eq!(success.total_repairs, 0);
        assert!(success.repairs.is_empty());

        let invalid = k.topo_mut().add_empty_solid();
        let invalid_handle = crate::handles::solid_id_to_u32(invalid);
        let error = k
            .heal_solid_detailed_impl(invalid_handle)
            .expect_err("invalid healed result must be refused");
        assert!(matches!(
            error,
            crate::error::WasmError::Operations(
                remus_operations::OperationsError::HealingValidationFailed { .. }
            )
        ));
        assert!(k.topo().solid(invalid).is_ok());
    }

    #[test]
    fn fix_with_default_config_preserves_single_face_full_torus() {
        let mut k = RemusKernel::new();
        let solid = k.make_torus_solid(3.0, 1.0, 32).unwrap();
        let original_volume = k.volume(solid, 0.001).unwrap();

        let r = k.fix_shape_with_config_impl(solid, "{}").unwrap();

        let faces = k.get_solid_faces(r.solid).unwrap();
        assert_eq!(faces.len(), 1, "full torus must keep its periodic face");
        assert_eq!(k.get_surface_type(faces[0]).unwrap(), "torus");
        let healed_volume = k.volume(r.solid, 0.001).unwrap();
        assert!(
            (healed_volume - original_volume).abs() <= 1e-10 * original_volume,
            "WASM heal changed full-torus volume {original_volume} -> {healed_volume}"
        );
    }

    #[test]
    fn fix_config_all_off_takes_no_actions() {
        let mut k = RemusKernel::new();
        let solid = make_box(&mut k);
        let all_off: Vec<String> = [
            "reorder",
            "connectivity",
            "closure",
            "smallEdges",
            "selfIntersection",
            "degenerateEdges",
            "gaps2d",
            "gaps3d",
            "lacking",
            "notched",
            "tail",
            "intersectingEdges",
            "wireOrientation",
            "addNaturalBound",
            "missingSeam",
            "smallArea",
            "duplicateFaces",
            "intersectingWires",
            "orientation",
            "sameParameter",
            "vertexTolerance",
            "pcurve",
            "coincidentVertices",
            "wireframe",
            "splitCommonVertex",
            "smallFaces",
        ]
        .iter()
        .map(|n| format!(r#""{n}": "off""#))
        .collect();
        let json = format!(r#"{{"fixes": {{{}}}}}"#, all_off.join(","));
        let r = k.fix_shape_with_config_impl(solid, &json).unwrap();
        assert_eq!(r.actions_taken, 0, "all-off config must take no actions");
        assert!(!r.done);
    }

    #[test]
    fn unknown_fix_name_and_bad_mode_error() {
        let mut k = RemusKernel::new();
        let solid = make_box(&mut k);
        assert!(
            k.fix_shape_with_config_impl(solid, r#"{"fixes": {"warpDrive": "on"}}"#)
                .is_err()
        );
        assert!(
            k.fix_shape_with_config_impl(solid, r#"{"fixes": {"reorder": "sometimes"}}"#)
                .is_err()
        );
        assert!(
            k.fix_shape_with_config_impl(solid, r#"{"tolerance": -1.0}"#)
                .is_err()
        );
    }

    #[test]
    fn pipeline_runs_steps_in_order_and_reports_each() {
        let mut k = RemusKernel::new();
        let solid = make_box(&mut k);
        let r = k
            .run_heal_pipeline_impl(
                solid,
                vec!["merge_vertices".into(), "drop_small_edges".into()],
            )
            .unwrap();
        assert_eq!(r.steps.len(), 2);
        assert_eq!(r.steps[0].step, "merge_vertices");
        assert_eq!(r.steps[1].step, "drop_small_edges");
        let vol = k.volume(r.solid, 0.01).unwrap();
        assert!((vol - 8.0).abs() < 0.05);
    }

    #[test]
    fn pipeline_rejects_unknown_step_and_empty_list() {
        let mut k = RemusKernel::new();
        let solid = make_box(&mut k);
        assert!(
            k.run_heal_pipeline_impl(solid, vec!["definitely_not_an_op".into()])
                .is_err()
        );
        assert!(k.run_heal_pipeline_impl(solid, vec![]).is_err());
        assert!(
            k.run_heal_pipeline_impl(solid, vec!["merge_vertices".into(); 33])
                .is_err()
        );
    }

    #[test]
    fn pipeline_step_names_are_exposed() {
        let k = RemusKernel::new();
        let names = k.heal_pipeline_steps();
        assert!(names.iter().any(|n| n == "fix_shape"));
        assert!(names.iter().any(|n| n == "unify_same_domain"));
        assert!(names.len() >= 13, "expected ≥13 builtins, got {names:?}");
    }
}
