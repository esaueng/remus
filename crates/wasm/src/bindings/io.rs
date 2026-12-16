// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! File I/O (import/export) bindings.

#![cfg(feature = "io")]
#![allow(clippy::missing_errors_doc)]

use wasm_bindgen::prelude::*;

use remus_math::diagnostic::{DetailValue, ToDiagnostic};

use crate::error::{WasmError, validate_positive};
use crate::handles::{shell_id_to_u32, solid_id_to_u32};
use crate::helpers::TOL;
use crate::kernel::RemusKernel;

/// Build [`remus_io::ImportLimits`] from optional JS overrides.
///
/// `max_input_bytes` bounds the encoded input size; `max_entities` bounds
/// format-specific model records (vertices, faces, triangles, STEP entities).
/// Absent values keep the production defaults (256 MiB / 3,000,000).
/// Overrides must be positive integer counts no greater than those defaults.
pub(super) fn import_limits_from(
    max_input_bytes: Option<f64>,
    max_entities: Option<f64>,
) -> Result<remus_io::ImportLimits, WasmError> {
    remus_io::ImportLimits::with_restricted_overrides(max_input_bytes, max_entities).map_err(
        |error| WasmError::InvalidInput {
            reason: error.to_string(),
        },
    )
}

/// Parse optional JSON metadata for STEP export.
fn step_write_options_from_json(
    options: Option<&str>,
) -> Result<remus_io::step::StepWriteOptions, WasmError> {
    match options {
        None => Ok(remus_io::step::StepWriteOptions::default()),
        Some(json) => serde_json::from_str(json).map_err(|error| WasmError::InvalidInput {
            reason: format!("invalid STEP write options JSON: {error}"),
        }),
    }
}

#[derive(serde::Serialize)]
#[serde(rename_all = "camelCase")]
struct StepImportResult {
    solids: Vec<u32>,
    diagnostics: Vec<StepImportDiagnostic>,
}

#[derive(serde::Serialize)]
#[serde(rename_all = "camelCase")]
struct StepImportDiagnostic {
    code: &'static str,
    category: &'static str,
    message: String,
    details: serde_json::Map<String, serde_json::Value>,
}

impl From<&remus_io::step::StepImportDiagnostic> for StepImportDiagnostic {
    fn from(source: &remus_io::step::StepImportDiagnostic) -> Self {
        let diagnostic = source.diagnostic();
        let details = diagnostic
            .details()
            .iter()
            .map(|(key, value)| {
                let value = match value {
                    DetailValue::Int(value) => serde_json::Value::from(*value),
                    DetailValue::Float(value) => serde_json::Value::from(*value),
                    DetailValue::Text(value) => serde_json::Value::from(value.clone()),
                };
                ((*key).to_owned(), value)
            })
            .collect();
        Self {
            code: diagnostic.code(),
            category: diagnostic.category().as_str(),
            message: diagnostic.message().to_owned(),
            details,
        }
    }
}

/// Parse optional JSON bounds for the STEP validation-property checker.
fn step_validation_options_from_json(
    options: Option<&str>,
) -> Result<remus_io::step::StepValidationOptions, WasmError> {
    match options {
        None => Ok(remus_io::step::StepValidationOptions::default()),
        Some(json) => serde_json::from_str(json).map_err(|error| WasmError::InvalidInput {
            reason: format!("invalid STEP validation options JSON: {error}"),
        }),
    }
}

pub(super) fn step_validation_result_json(
    result: remus_io::step::StepReadResult,
) -> serde_json::Value {
    let diagnostics = result
        .diagnostics()
        .iter()
        .map(StepImportDiagnostic::from)
        .collect::<Vec<_>>();
    serde_json::json!({
        "solids": result.solids().iter().copied().map(solid_id_to_u32).collect::<Vec<_>>(),
        "diagnostics": diagnostics,
        "validation": result.validation(),
    })
}

pub(super) fn step_body_result_json(result: &remus_io::step::StepReadResult) -> serde_json::Value {
    serde_json::json!({
        "solids": result.solids().iter().copied().map(solid_id_to_u32).collect::<Vec<_>>(),
        "sheets": result.sheets().iter().copied().map(shell_id_to_u32).collect::<Vec<_>>(),
        "diagnostics": result
            .diagnostics()
            .iter()
            .map(StepImportDiagnostic::from)
            .collect::<Vec<_>>(),
    })
}

#[wasm_bindgen]
impl RemusKernel {
    // ── Export ─────────────────────────────────────────────────────

    /// Export a solid to 3MF format (ZIP archive as bytes).
    ///
    /// Returns a `Uint8Array` in JavaScript containing the `.3mf` file.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid or export fails.
    #[wasm_bindgen(js_name = "export3mf")]
    pub fn export_3mf(&self, solid: u32, deflection: f64) -> Result<Vec<u8>, JsError> {
        validate_positive(deflection, "deflection")?;
        let solid_id = self.resolve_solid(solid)?;
        let bytes = remus_io::threemf::write_threemf(&self.topo, &[solid_id], deflection)?;
        Ok(bytes)
    }

    /// Export a solid to binary STL format.
    ///
    /// Returns a `Uint8Array` containing the `.stl` file.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid or export fails.
    #[wasm_bindgen(js_name = "exportStl")]
    pub fn export_stl(&self, solid: u32, deflection: f64) -> Result<Vec<u8>, JsError> {
        validate_positive(deflection, "deflection")?;
        let solid_id = self.resolve_solid(solid)?;
        let bytes = remus_io::stl::writer::write_stl(
            &self.topo,
            &[solid_id],
            deflection,
            remus_io::stl::writer::StlFormat::Binary,
        )?;
        Ok(bytes)
    }

    /// Export a solid to STL ASCII format.
    ///
    /// Returns the ASCII STL as UTF-8 bytes.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid or export fails.
    #[wasm_bindgen(js_name = "exportStlAscii")]
    pub fn export_stl_ascii(&self, solid: u32, deflection: f64) -> Result<Vec<u8>, JsError> {
        validate_positive(deflection, "deflection")?;
        let solid_id = self.resolve_solid(solid)?;
        let bytes = remus_io::stl::writer::write_stl(
            &self.topo,
            &[solid_id],
            deflection,
            remus_io::stl::writer::StlFormat::Ascii,
        )?;
        Ok(bytes)
    }

    /// Export several solids into one 3MF package.
    ///
    /// The writer already supports multiple objects per package; this is the
    /// multi-solid twin of [`export3mf`](Self::export_3mf), mirroring
    /// [`exportStepMulti`](Self::export_step_multi) so a multi-body model
    /// exports as one file instead of forcing the caller to fuse first.
    ///
    /// # Errors
    ///
    /// Returns an error if `solids` is empty, a handle is invalid, the
    /// deflection is non-positive, or export fails.
    #[wasm_bindgen(js_name = "export3mfMulti")]
    pub fn export_3mf_multi(&self, solids: &[u32], deflection: f64) -> Result<Vec<u8>, JsError> {
        validate_positive(deflection, "deflection")?;
        let solid_ids = solids
            .iter()
            .map(|&handle| self.resolve_solid(handle))
            .collect::<Result<Vec<_>, _>>()?;
        let bytes = remus_io::threemf::write_threemf(&self.topo, &solid_ids, deflection)?;
        Ok(bytes)
    }

    /// Export several solids into one binary STL file.
    ///
    /// The multi-solid twin of [`exportStl`](Self::export_stl): meshes are
    /// merged into a single facet stream, which is what slicers expect from
    /// a one-part-per-file workflow with multiple bodies.
    ///
    /// # Errors
    ///
    /// Returns an error if `solids` is empty, a handle is invalid, the
    /// deflection is non-positive, or export fails.
    #[wasm_bindgen(js_name = "exportStlMulti")]
    pub fn export_stl_multi(&self, solids: &[u32], deflection: f64) -> Result<Vec<u8>, JsError> {
        validate_positive(deflection, "deflection")?;
        let solid_ids = solids
            .iter()
            .map(|&handle| self.resolve_solid(handle))
            .collect::<Result<Vec<_>, _>>()?;
        let bytes = remus_io::stl::writer::write_stl(
            &self.topo,
            &solid_ids,
            deflection,
            remus_io::stl::writer::StlFormat::Binary,
        )?;
        Ok(bytes)
    }

    /// Export a solid to OBJ format (UTF-8 string as bytes).
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid or tessellation fails.
    #[wasm_bindgen(js_name = "exportObj")]
    pub fn export_obj(&self, solid: u32, deflection: f64) -> Result<Vec<u8>, JsError> {
        validate_positive(deflection, "deflection")?;
        let solid_id = self.resolve_solid(solid)?;
        let obj_str = remus_io::obj::write_obj(&self.topo, &[solid_id], deflection)?;
        Ok(obj_str.into_bytes())
    }

    /// Export a solid to glTF binary (.glb) format.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid or tessellation fails.
    #[wasm_bindgen(js_name = "exportGlb")]
    pub fn export_glb(&self, solid: u32, deflection: f64) -> Result<Vec<u8>, JsError> {
        validate_positive(deflection, "deflection")?;
        let solid_id = self.resolve_solid(solid)?;
        let glb = remus_io::gltf::write_glb(&self.topo, &[solid_id], deflection)?;
        Ok(glb)
    }

    /// Export several solids into one OBJ file.
    ///
    /// The multi-solid twin of [`exportObj`](Self::export_obj), completing
    /// the set [`export3mfMulti`](Self::export_3mf_multi) started: every
    /// solid's facets merge into one vertex stream, which is what OBJ
    /// consumers expect from a single-file export.
    ///
    /// # Errors
    ///
    /// Returns an error if `solids` is empty, a handle is invalid, the
    /// deflection is non-positive, or export fails.
    #[wasm_bindgen(js_name = "exportObjMulti")]
    pub fn export_obj_multi(&self, solids: &[u32], deflection: f64) -> Result<Vec<u8>, JsError> {
        validate_positive(deflection, "deflection")?;
        if solids.is_empty() {
            return Err(WasmError::InvalidInput {
                reason: "exportObjMulti requires at least one solid".to_string(),
            }
            .into());
        }
        let solid_ids = solids
            .iter()
            .map(|&handle| self.resolve_solid(handle))
            .collect::<Result<Vec<_>, _>>()?;
        let obj_str = remus_io::obj::write_obj(&self.topo, &solid_ids, deflection)?;
        Ok(obj_str.into_bytes())
    }

    /// Export several solids into one glTF binary (.glb) file.
    ///
    /// The multi-solid twin of [`exportGlb`](Self::export_glb): every
    /// solid's facets merge into one mesh in a single GLB.
    ///
    /// # Errors
    ///
    /// Returns an error if `solids` is empty, a handle is invalid, the
    /// deflection is non-positive, or export fails.
    #[wasm_bindgen(js_name = "exportGlbMulti")]
    pub fn export_glb_multi(&self, solids: &[u32], deflection: f64) -> Result<Vec<u8>, JsError> {
        validate_positive(deflection, "deflection")?;
        if solids.is_empty() {
            return Err(WasmError::InvalidInput {
                reason: "exportGlbMulti requires at least one solid".to_string(),
            }
            .into());
        }
        let solid_ids = solids
            .iter()
            .map(|&handle| self.resolve_solid(handle))
            .collect::<Result<Vec<_>, _>>()?;
        let glb = remus_io::gltf::write_glb(&self.topo, &solid_ids, deflection)?;
        Ok(glb)
    }

    /// Export a solid to PLY format (binary little-endian).
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid or tessellation fails.
    #[wasm_bindgen(js_name = "exportPly")]
    pub fn export_ply(&self, solid: u32, deflection: f64) -> Result<Vec<u8>, JsError> {
        validate_positive(deflection, "deflection")?;
        let solid_id = self.resolve_solid(solid)?;
        let ply = remus_io::ply::write_ply(
            &self.topo,
            &[solid_id],
            deflection,
            remus_io::ply::writer::PlyFormat::BinaryLittleEndian,
        )?;
        Ok(ply)
    }

    // ── Import ──────────────────────────────────────────────────────

    /// Import an OBJ file and return a solid handle.
    ///
    /// `maxInputBytes` / `maxEntities` optionally tighten the hostile-input
    /// resource budgets below the production defaults (256 MiB / 3,000,000
    /// model entities); exceeding a budget returns an error before large
    /// allocations.
    ///
    /// # Errors
    ///
    /// Returns an error if the file is malformed, exceeds a resource limit,
    /// or mesh import fails.
    #[wasm_bindgen(js_name = "importObj")]
    pub fn import_obj(
        &mut self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<u32, JsError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let text = std::str::from_utf8(data).map_err(|e| WasmError::InvalidInput {
            reason: format!("OBJ must be valid UTF-8: {e}"),
        })?;
        let mesh = remus_io::obj::read_obj_with_limits(text, limits)?;
        let solid_id = remus_io::stl::import::import_mesh(self.topo_mut(), &mesh, 1e-7)?;
        #[allow(clippy::cast_possible_truncation)]
        Ok(solid_id.index() as u32)
    }

    /// Import a GLB (glTF binary) file and return a solid handle.
    ///
    /// `maxInputBytes` / `maxEntities` optionally tighten the hostile-input
    /// resource budgets (see [`import_obj`](Self::import_obj)).
    ///
    /// # Errors
    ///
    /// Returns an error if the file is malformed, exceeds a resource limit,
    /// or mesh import fails.
    #[wasm_bindgen(js_name = "importGlb")]
    pub fn import_glb(
        &mut self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<u32, JsError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let mesh = remus_io::gltf::read_glb_with_limits(data, limits)?;
        let solid_id = remus_io::stl::import::import_mesh(self.topo_mut(), &mesh, 1e-7)?;
        #[allow(clippy::cast_possible_truncation)]
        Ok(solid_id.index() as u32)
    }

    /// Import an STL file (binary or ASCII) and return a solid handle.
    ///
    /// The mesh triangles are converted to planar B-Rep faces with
    /// vertex merging. `maxInputBytes` / `maxEntities` optionally tighten
    /// the hostile-input resource budgets (see
    /// [`import_obj`](Self::import_obj)).
    ///
    /// # Errors
    ///
    /// Returns an error if the STL data is malformed, exceeds a resource
    /// limit, or is empty.
    #[wasm_bindgen(js_name = "importStl")]
    pub fn import_stl(
        &mut self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<u32, JsError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let mesh = remus_io::stl::reader::read_stl_with_limits(data, limits)?;
        let solid_id = remus_io::stl::import::import_mesh(self.topo_mut(), &mesh, TOL)?;
        Ok(solid_id_to_u32(solid_id))
    }

    /// Import a PLY file (ASCII or binary little-endian) and return a solid handle.
    ///
    /// Polygon faces are triangulated by the PLY reader, then converted to
    /// planar B-Rep faces with vertex merging. `maxInputBytes` /
    /// `maxEntities` optionally tighten the hostile-input resource budgets
    /// (see [`import_obj`](Self::import_obj)).
    ///
    /// # Errors
    ///
    /// Returns an error if the PLY data is malformed, empty, exceeds a
    /// resource limit, or cannot form a mesh-backed solid.
    #[wasm_bindgen(js_name = "importPly")]
    pub fn import_ply(
        &mut self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<u32, JsError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let mesh = remus_io::ply::read_ply_with_limits(data, limits)?;
        let solid_id = remus_io::stl::import::import_mesh(self.topo_mut(), &mesh, TOL)?;
        Ok(solid_id_to_u32(solid_id))
    }

    /// Import a 3MF file and return solid handles.
    ///
    /// Returns one handle per build item, in build order and placed by its
    /// item transform (an object listed twice gives two solids). Without
    /// build items, every object no component references is imported.
    /// `maxInputBytes` / `maxEntities` optionally tighten the hostile-input
    /// resource budgets (see [`import_obj`](Self::import_obj)).
    ///
    /// # Errors
    ///
    /// Returns an error if the 3MF data is malformed or exceeds a resource
    /// limit.
    #[wasm_bindgen(js_name = "import3mf")]
    pub fn import_3mf(
        &mut self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u32>, JsError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let meshes = remus_io::threemf::reader::read_threemf_with_limits(data, limits)?;
        let mut handles = Vec::new();
        for mesh in &meshes {
            let solid_id = remus_io::stl::import::import_mesh(self.topo_mut(), mesh, TOL)?;
            handles.push(solid_id_to_u32(solid_id));
        }
        Ok(handles)
    }

    /// Import a triangle mesh from flat vertex/index arrays.
    ///
    /// `positions` is a flat `[x0,y0,z0, x1,y1,z1, ...]` array.
    /// `indices` is a flat `[i0,i1,i2, i3,i4,i5, ...]` array of triangle
    /// vertex indices. Returns a solid handle.
    ///
    /// # Errors
    ///
    /// Returns an error if the arrays are malformed or mesh import fails.
    #[wasm_bindgen(js_name = "importIndexedMesh")]
    pub fn import_indexed_mesh(
        &mut self,
        positions: &[f64],
        indices: &[u32],
    ) -> Result<u32, JsError> {
        Ok(self.import_indexed_mesh_impl(positions, indices)?)
    }

    /// Export a solid to STEP AP203 format.
    ///
    /// Returns the STEP file as a UTF-8 encoded byte vector.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid or export fails.
    #[wasm_bindgen(js_name = "exportStep")]
    pub fn export_step(&self, solid: u32) -> Result<Vec<u8>, JsError> {
        let solid_id = self.resolve_solid(solid)?;
        let step_str = remus_io::step::writer::write_step(&self.topo, &[solid_id])?;
        Ok(step_str.into_bytes())
    }

    /// Export a solid to STEP AP203 with optional header metadata.
    ///
    /// `options` is an optional JSON string with `productName`, `fileName`,
    /// `timestamp`, and `validationProperties` fields. Missing fields retain
    /// the defaults used by [`exportStep`](Self::export_step).
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid, the options JSON is
    /// malformed, or export fails.
    #[wasm_bindgen(js_name = "exportStepWithOptions")]
    pub fn export_step_with_options(
        &self,
        solid: u32,
        options: Option<String>,
    ) -> Result<Vec<u8>, JsError> {
        let solid_id = self.resolve_solid(solid)?;
        let options = step_write_options_from_json(options.as_deref())?;
        let step =
            remus_io::step::writer::write_step_with_options(&self.topo, &[solid_id], &options)?;
        Ok(step.into_bytes())
    }

    /// Export several solids into one STEP AP203 file.
    ///
    /// The solids stay distinct in the output — they become separate
    /// `MANIFOLD_SOLID_BREP` items of a single
    /// `ADVANCED_BREP_SHAPE_REPRESENTATION`, so a reader recovers exactly the
    /// bodies that went in. `solids` is a JS `Uint32Array` or array of solid
    /// handles.
    ///
    /// # Errors
    ///
    /// Returns an error if `solids` is empty, if any handle is invalid, or if
    /// export fails.
    #[wasm_bindgen(js_name = "exportStepMulti")]
    pub fn export_step_multi(&self, solids: &[u32]) -> Result<Vec<u8>, JsError> {
        let solid_ids = solids
            .iter()
            .map(|&handle| self.resolve_solid(handle))
            .collect::<Result<Vec<_>, _>>()?;
        let step_str = remus_io::step::writer::write_step(&self.topo, &solid_ids)?;
        Ok(step_str.into_bytes())
    }

    /// Export several solids into one STEP AP203 file with optional metadata.
    ///
    /// The JSON shape and defaults match
    /// [`exportStepWithOptions`](Self::export_step_with_options).
    ///
    /// # Errors
    ///
    /// Returns an error if `solids` is empty, a handle is invalid, the options
    /// JSON is malformed, or export fails.
    #[wasm_bindgen(js_name = "exportStepMultiWithOptions")]
    pub fn export_step_multi_with_options(
        &self,
        solids: &[u32],
        options: Option<String>,
    ) -> Result<Vec<u8>, JsError> {
        let solid_ids = solids
            .iter()
            .map(|&handle| self.resolve_solid(handle))
            .collect::<Result<Vec<_>, _>>()?;
        let options = step_write_options_from_json(options.as_deref())?;
        let step =
            remus_io::step::writer::write_step_with_options(&self.topo, &solid_ids, &options)?;
        Ok(step.into_bytes())
    }

    /// Export one first-class sheet body as a STEP shell-based surface model.
    ///
    /// `options` accepts the same optional metadata JSON as
    /// [`exportStepWithOptions`](Self::export_step_with_options). Validation
    /// properties are refused because their current contract is solid-only.
    ///
    /// # Errors
    ///
    /// Returns an error if the handle is invalid, does not name a sheet body,
    /// the options JSON is malformed, or export fails.
    #[wasm_bindgen(js_name = "exportStepSheet")]
    pub fn export_step_sheet(
        &self,
        sheet: u32,
        options: Option<String>,
    ) -> Result<Vec<u8>, JsError> {
        let sheet_id = self.resolve_shell(sheet)?;
        let options = step_write_options_from_json(options.as_deref())?;
        let step =
            remus_io::step::write_step_bodies_with_options(&self.topo, &[], &[sheet_id], &options)?;
        Ok(step.into_bytes())
    }

    /// Import a STEP file and return solid handles.
    ///
    /// Returns handles for each solid found in the STEP file.
    /// `maxInputBytes` / `maxEntities` optionally tighten the hostile-input
    /// resource budgets (see [`import_obj`](Self::import_obj)).
    ///
    /// # Errors
    ///
    /// Returns an error if the STEP data is malformed or exceeds a resource
    /// limit.
    #[wasm_bindgen(js_name = "importStep")]
    pub fn import_step(
        &mut self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u32>, JsError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let text = std::str::from_utf8(data)
            .map_err(|e| JsError::new(&format!("STEP data is not valid UTF-8: {e}")))?;
        let solid_ids =
            remus_io::step::reader::read_step_with_limits(text, self.topo_mut(), limits)?;
        Ok(solid_ids.iter().map(|id| solid_id_to_u32(*id)).collect())
    }

    /// Import every supported STEP body root.
    ///
    /// Returns JSON with distinct `solids`, `sheets`, and bounded-healing
    /// `diagnostics` arrays so overlapping arena indices cannot blur handle
    /// classes.
    ///
    /// # Errors
    ///
    /// Returns an error if the STEP data is malformed or exceeds a resource
    /// limit.
    #[wasm_bindgen(js_name = "importStepBodies")]
    pub fn import_step_bodies(
        &mut self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<String, JsError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let text = std::str::from_utf8(data)
            .map_err(|error| JsError::new(&format!("STEP data is not valid UTF-8: {error}")))?;
        let result = remus_io::step::read_step_bodies_with_limits(text, self.topo_mut(), limits)?;
        Ok(serde_json::to_string(&step_body_result_json(&result))?)
    }

    /// Import a STEP file and return solid handles plus bounded-healing diagnostics.
    ///
    /// The returned JavaScript string is JSON with shape
    /// `{ solids, diagnostics }`. Existing callers that only need handles can
    /// continue to use [`importStep`](Self::import_step).
    ///
    /// # Errors
    ///
    /// Returns an error if the STEP data is malformed or exceeds a resource
    /// limit.
    #[wasm_bindgen(js_name = "importStepWithReport")]
    pub fn import_step_with_report(
        &mut self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<JsValue, JsError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let text = std::str::from_utf8(data)
            .map_err(|error| JsError::new(&format!("STEP data is not valid UTF-8: {error}")))?;
        let result =
            remus_io::step::read_step_with_limits_and_report(text, self.topo_mut(), limits)?;
        let result = StepImportResult {
            solids: result
                .solids()
                .iter()
                .map(|solid| solid_id_to_u32(*solid))
                .collect(),
            diagnostics: result
                .diagnostics()
                .iter()
                .map(StepImportDiagnostic::from)
                .collect(),
        };
        Ok(serde_json::to_string(&result)
            .map_err(|error| JsError::new(&error.to_string()))?
            .into())
    }

    /// Import STEP and opt in to CAx-IF geometric validation-property checks.
    ///
    /// Returns JSON with `solids`, bounded-healing `diagnostics`, and one
    /// `validation` report per solid.
    /// Deviations are diagnostics and do not discard valid imported geometry;
    /// malformed declarations fail transactionally. `options` accepts the
    /// camelCase fields of [`remus_io::step::StepValidationOptions`].
    ///
    /// # Errors
    ///
    /// Returns an error for malformed UTF-8, STEP, option JSON, validation
    /// declarations, or hostile-input limit violations.
    #[wasm_bindgen(js_name = "importStepWithValidation")]
    pub fn import_step_with_validation(
        &mut self,
        data: &[u8],
        options: Option<String>,
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<String, JsError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let options = step_validation_options_from_json(options.as_deref())?;
        let text = std::str::from_utf8(data)
            .map_err(|e| JsError::new(&format!("STEP data is not valid UTF-8: {e}")))?;
        let result =
            remus_io::step::read_step_with_validation(text, self.topo_mut(), limits, options)?;
        Ok(serde_json::to_string(&step_validation_result_json(result))?)
    }

    // ── IGES Import/Export ────────────────────────────────────────

    /// Export a solid to IGES format.
    ///
    /// Returns the IGES file as a UTF-8 encoded byte vector.
    ///
    /// # Errors
    ///
    /// Returns an error if the solid handle is invalid or export fails.
    #[wasm_bindgen(js_name = "exportIges")]
    pub fn export_iges(&self, solid: u32) -> Result<Vec<u8>, JsError> {
        let solid_id = self.resolve_solid(solid)?;
        let iges_str = remus_io::iges::writer::write_iges(&self.topo, &[solid_id])?;
        Ok(iges_str.into_bytes())
    }

    /// Import an IGES file and return solid handles.
    ///
    /// `maxInputBytes` / `maxEntities` optionally tighten the hostile-input
    /// resource budgets (see [`import_obj`](Self::import_obj)).
    ///
    /// # Errors
    ///
    /// Returns an error if the IGES data is malformed or exceeds a resource
    /// limit.
    #[wasm_bindgen(js_name = "importIges")]
    pub fn import_iges(
        &mut self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u32>, JsError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let text = std::str::from_utf8(data)
            .map_err(|e| JsError::new(&format!("IGES data is not valid UTF-8: {e}")))?;
        let solid_ids =
            remus_io::iges::reader::read_iges_with_limits(text, self.topo_mut(), limits)?;
        Ok(solid_ids.iter().map(|id| solid_id_to_u32(*id)).collect())
    }
}

#[derive(Debug, thiserror::Error)]
enum IndexedMeshError {
    #[error(transparent)]
    Input(#[from] WasmError),
    #[error(transparent)]
    Io(#[from] remus_io::IoError),
}

impl RemusKernel {
    fn import_indexed_mesh_impl(
        &mut self,
        positions: &[f64],
        indices: &[u32],
    ) -> Result<u32, IndexedMeshError> {
        self.import_indexed_mesh_with_limits_impl(
            positions,
            indices,
            remus_io::ImportLimits::default(),
        )
    }

    fn import_indexed_mesh_with_limits_impl(
        &mut self,
        positions: &[f64],
        indices: &[u32],
        limits: remus_io::ImportLimits,
    ) -> Result<u32, IndexedMeshError> {
        use remus_math::vec::Point3;

        if !positions.len().is_multiple_of(3) {
            return Err(WasmError::InvalidInput {
                reason: format!(
                    "positions length {} is not a multiple of 3",
                    positions.len()
                ),
            }
            .into());
        }
        if !indices.len().is_multiple_of(3) {
            return Err(WasmError::InvalidInput {
                reason: format!("indices length {} is not a multiple of 3", indices.len()),
            }
            .into());
        }

        remus_io::validate_indexed_mesh_sizes(positions.len(), indices.len(), limits)?;

        let verts: Vec<Point3> = positions
            .chunks_exact(3)
            .map(|c| Point3::new(c[0], c[1], c[2]))
            .collect();
        let normals = Vec::new();

        let mesh = remus_operations::tessellate::TriangleMesh {
            positions: verts,
            normals,
            indices: indices.to_vec(),
        };

        // Refused input must not consume session slots, including tombstones:
        // rollback deliberately preserves handle slots. Validate the complete
        // mesh, boundary authority, carriers and encoding budget in scratch.
        let mut scratch = remus_topology::Topology::new();
        let solid_id = remus_io::stl::import::import_mesh(&mut scratch, &mesh, TOL)?;
        let document = remus_io::arena_io::serialize_solid_with_limits(&scratch, solid_id, limits)?;
        drop(document);
        drop(mesh);

        // Keep only reachable welded vertices, as the arena bridge did. Taking
        // them from scratch preserves an unused input point that was selected
        // as the earliest welding representative of a referenced position.
        let mut positions = Vec::new();
        let mut indices = Vec::new();
        let mut vertices = std::collections::HashMap::new();
        for face in remus_topology::explorer::solid_faces(&scratch, solid_id)
            .map_err(remus_io::IoError::from)?
        {
            let face = scratch.face(face).map_err(remus_io::IoError::from)?;
            let wire = scratch
                .wire(face.outer_wire())
                .map_err(remus_io::IoError::from)?;
            for oriented in wire.edges() {
                let edge = scratch
                    .edge(oriented.edge())
                    .map_err(remus_io::IoError::from)?;
                let vertex = if oriented.is_forward() {
                    edge.start()
                } else {
                    edge.end()
                };
                let index = match vertices.entry(vertex) {
                    std::collections::hash_map::Entry::Occupied(entry) => *entry.get(),
                    std::collections::hash_map::Entry::Vacant(entry) => {
                        let index = positions.len() as u32;
                        positions.push(
                            scratch
                                .vertex(vertex)
                                .map_err(remus_io::IoError::from)?
                                .point(),
                        );
                        entry.insert(index);
                        index
                    }
                };
                indices.push(index);
            }
        }
        let mesh = remus_operations::tessellate::TriangleMesh {
            // Winding is already validated/oriented. Explicit neutral normals
            // prevent a second origin-relative winding guess on open meshes.
            normals: vec![remus_math::vec::Vec3::new(0.0, 0.0, 0.0); positions.len()],
            positions,
            indices,
        };
        drop(vertices);
        drop(scratch);

        // The importer welds only the supplied positions and reads only its
        // freshly appended entities. Scratch success proves its fallible
        // construction checks independently of destination geometry. Append
        // directly instead of arena replay, which clones the entire session.
        let topo = self.topo_mut();
        let _ = topo.journal_begin("arena_import");
        let history = (!topo.journal().is_empty()).then(|| topo.journal().clone());
        let solid_id = remus_io::stl::import::import_mesh(topo, &mesh, TOL)?;
        if let Some(history) = history {
            // Preserve genuine preceding gaps, while independent new geometry
            // must not sever references to unrelated destination entities.
            topo.load_journal(history);
        }
        Ok(solid_id_to_u32(solid_id))
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    fn import_tetrahedron(kernel: &mut RemusKernel) -> u32 {
        kernel
            .import_indexed_mesh_impl(
                &[0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0],
                &[0, 2, 1, 0, 1, 3, 1, 2, 3, 2, 0, 3],
            )
            .unwrap()
    }

    #[test]
    fn indexed_mesh_append_retains_only_reachable_welded_vertices() {
        for (indices, expected_vertices) in [
            (vec![1, 3, 2, 1, 2, 4, 2, 3, 4, 3, 1, 4, 5, 5, 5], 4),
            (vec![1, 2, 4, 5, 5, 5], 3),
        ] {
            // Position zero is unused as an index but wins welding for point
            // one. The rest include unused vertices and a skipped degenerate.
            let mut positions = vec![
                1e-8, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0,
            ];
            positions.extend((0..100).flat_map(|i| [100.0 + f64::from(i), 0.0, 0.0]));
            let input = remus_operations::tessellate::TriangleMesh {
                positions: positions
                    .chunks_exact(3)
                    .map(|p| remus_math::vec::Point3::new(p[0], p[1], p[2]))
                    .collect(),
                normals: Vec::new(),
                indices: indices.clone(),
            };
            let mut scratch = remus_topology::Topology::new();
            let solid = remus_io::stl::import::import_mesh(&mut scratch, &input, TOL).unwrap();
            let expected = remus_io::arena_io::serialize_solid(&scratch, solid).unwrap();
            let mut compact = remus_topology::Topology::new();
            remus_io::arena_io::deserialize_solid(&expected, &mut compact).unwrap();
            let mut kernel = RemusKernel::new();
            let checkpoint = kernel.checkpoint().unwrap();
            let imported = kernel
                .import_indexed_mesh_impl(&positions, &indices)
                .unwrap();
            let id = kernel.resolve_solid(imported).unwrap();
            assert_eq!(kernel.topo().vertices().len(), expected_vertices);
            assert_eq!(
                kernel.topo().allocated_slot_count(),
                compact.allocated_slot_count()
            );
            assert_eq!(
                remus_io::arena_io::serialize_solid(kernel.topo(), id).unwrap(),
                expected
            );
            kernel.restore(checkpoint).unwrap();
            assert!(kernel.topo().vertices().is_empty());
            assert_eq!(
                kernel.topo().allocated_slot_count(),
                compact.allocated_slot_count()
            );
        }
    }

    #[test]
    fn indexed_mesh_append_preserves_history_and_checkpoint() {
        use remus_topology::journal::EntityKind;
        use remus_topology::naming::{PersistentRef, Resolution, resolve};

        let mut kernel = RemusKernel::new();
        let outer = kernel.make_box_solid(2.0, 3.0, 4.0).unwrap();
        let inner = kernel.make_box_solid(1.0, 1.0, 1.0).unwrap();
        let outer_id = kernel.resolve_solid(outer).unwrap();
        let inner_id = kernel.resolve_solid(inner).unwrap();
        let result = remus_operations::journal_ops::boolean_journaled(
            kernel.topo_mut(),
            remus_algo::bop::BooleanOp::Fuse,
            outer_id,
            inner_id,
        )
        .unwrap();
        let reference = PersistentRef::operation_output(result.op, EntityKind::Face, 0);
        let bound = resolve(kernel.topo(), &reference);
        assert!(matches!(bound, Resolution::Bound { .. }));
        let history = kernel.topo().journal().snapshot();
        let shape = remus_io::arena_io::serialize_solid(kernel.topo(), result.solid).unwrap();
        let checkpoint = kernel.checkpoint().unwrap();
        let imported = import_tetrahedron(&mut kernel);
        assert_eq!(kernel.topo().journal().snapshot(), history);
        assert_eq!(resolve(kernel.topo(), &reference), bound);
        assert_eq!(
            remus_io::arena_io::serialize_solid(kernel.topo(), result.solid).unwrap(),
            shape
        );
        let pending = kernel.topo_mut().journal_begin("after_indexed_import");
        kernel
            .topo_mut()
            .journal_record_barrier(pending, Vec::new());
        assert_eq!(resolve(kernel.topo(), &reference), bound);
        kernel.restore(checkpoint).unwrap();
        assert!(kernel.resolve_solid(imported).is_err());
        assert_eq!(resolve(kernel.topo(), &reference), bound);
        let restored_history = kernel.topo().journal().snapshot();
        assert_eq!(restored_history.entries, history.entries);
        assert!(restored_history.next_op > history.next_op);
        // Restore retains issued operation IDs; geometry and references return
        // exactly, while the retired journal counter deliberately stays ahead.
        let mut expected: serde_json::Value = serde_json::from_slice(&shape).unwrap();
        let mut restored: serde_json::Value = serde_json::from_slice(
            &remus_io::arena_io::serialize_solid(kernel.topo(), result.solid).unwrap(),
        )
        .unwrap();
        expected.as_object_mut().unwrap().remove("journal");
        restored.as_object_mut().unwrap().remove("journal");
        assert_eq!(restored, expected);
    }

    #[test]
    fn indexed_mesh_append_preserves_genuine_preceding_gaps() {
        let mut kernel = RemusKernel::new();
        let body = kernel.make_box_solid(2.0, 3.0, 4.0).unwrap();
        let pending = kernel.topo_mut().journal_begin("existing_geometry");
        kernel
            .topo_mut()
            .journal_record_barrier(pending, Vec::new());
        let id = kernel.resolve_solid(body).unwrap();
        let face = remus_topology::explorer::solid_faces(kernel.topo(), id).unwrap()[0];
        let _ = kernel.topo_mut().face_mut(face).unwrap();
        let before = kernel.topo().journal().len();
        import_tetrahedron(&mut kernel);
        assert_eq!(kernel.topo().journal().len(), before + 1);
        assert_eq!(
            kernel.topo().journal().entries().last().unwrap().kind(),
            remus_topology::journal::UNJOURNALED_MUTATIONS
        );
        let pending = kernel.topo_mut().journal_begin("after_indexed_import");
        kernel
            .topo_mut()
            .journal_record_barrier(pending, Vec::new());
        assert_eq!(kernel.topo().journal().len(), before + 2);
    }

    #[test]
    fn indexed_mesh_append_keeps_empty_journal_reserved_counters() {
        let mut kernel = RemusKernel::new();
        let checkpoint = kernel.checkpoint().unwrap();
        let pending = kernel.topo_mut().journal_begin("retired_history");
        let retired = kernel
            .topo_mut()
            .journal_record_barrier(pending, Vec::new());
        kernel.restore(checkpoint).unwrap();
        let reserved = kernel.topo().journal().snapshot();
        assert!(reserved.entries.is_empty());
        assert!(reserved.next_op > retired.value());
        import_tetrahedron(&mut kernel);
        assert_eq!(kernel.topo().journal().snapshot(), reserved);
        let pending = kernel.topo_mut().journal_begin("after_indexed_import");
        let fresh = kernel
            .topo_mut()
            .journal_record_barrier(pending, Vec::new());
        assert!(fresh.value() > retired.value());
    }

    #[test]
    fn indexed_mesh_expanded_document_stops_at_the_encoding_budget() {
        let mut kernel = RemusKernel::new();
        let existing = kernel.make_box_solid(2.0, 3.0, 4.0).unwrap();
        let before = format!("{:?}", kernel.topo());
        let id = kernel.resolve_solid(existing).unwrap();
        let shape = remus_io::arena_io::serialize_solid(kernel.topo(), id).unwrap();
        let positions = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
        let indices = [0, 2, 1, 0, 1, 3, 1, 2, 3, 2, 0, 3];
        let limits = remus_io::ImportLimits {
            max_input_bytes: positions.len() * size_of::<f64>() + indices.len() * size_of::<u32>(),
            ..remus_io::ImportLimits::default()
        };
        remus_io::validate_indexed_mesh_sizes(positions.len(), indices.len(), limits).unwrap();
        let _checkpoint = kernel.checkpoint().unwrap();
        let shared = std::rc::Rc::as_ptr(&kernel.topo);
        let error = kernel
            .import_indexed_mesh_with_limits_impl(&positions, &indices, limits)
            .unwrap_err();
        // This must be the bounded writer's refusal, not a deserializer refusal
        // after an unlimited encoded document has already been allocated.
        assert!(matches!(
            error,
            IndexedMeshError::Io(remus_io::IoError::LimitExceeded {
                resource: "arena document bytes",
                ..
            })
        ));
        assert_eq!(std::rc::Rc::as_ptr(&kernel.topo), shared);
        assert_eq!(format!("{:?}", kernel.topo()), before);
        assert_eq!(
            remus_io::arena_io::serialize_solid(kernel.topo(), id).unwrap(),
            shape
        );
    }

    #[test]
    fn indexed_mesh_refusals_do_not_retain_allocations() {
        let mut kernel = RemusKernel::new();
        let existing = kernel.make_box_solid(2.0, 3.0, 4.0).unwrap();
        let before = format!("{:?}", kernel.topo());
        let solid_id = kernel.resolve_solid(existing).unwrap();
        let shape = remus_io::arena_io::serialize_solid(kernel.topo(), solid_id).unwrap();
        let positions: Vec<f64> = (0..100).flat_map(|i| [f64::from(i), 0.0, 0.0]).collect();
        for _ in 0..3 {
            assert!(
                kernel
                    .import_indexed_mesh_impl(&positions, &[0, 0, 0])
                    .is_err()
            );
            assert_eq!(format!("{:?}", kernel.topo()), before);
            assert_eq!(
                remus_io::arena_io::serialize_solid(kernel.topo(), solid_id).unwrap(),
                shape
            );
        }
        let lineage = kernel.topo().cache_identity().lineage;
        let imported = kernel
            .import_indexed_mesh_impl(
                &[0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0],
                &[0, 2, 1, 0, 1, 3, 1, 2, 3, 2, 0, 3],
            )
            .unwrap();
        assert_eq!(kernel.topo().cache_identity().lineage, lineage);
        let imported_id = kernel.resolve_solid(imported).unwrap();
        let volume =
            remus_operations::measure::solid_volume(kernel.topo(), imported_id, 0.1).unwrap();
        assert!((volume - 1.0 / 6.0).abs() < 1e-9);
        assert_eq!(
            remus_topology::explorer::solid_faces(kernel.topo(), imported_id)
                .unwrap()
                .len(),
            4
        );
    }

    #[test]
    fn import_budget_overrides_reject_saturation_and_fractional_counts() {
        for bad in [1e30, f64::MAX, 0.5, 1.5, f64::NAN, f64::INFINITY] {
            assert!(import_limits_from(Some(bad), None).is_err());
            assert!(import_limits_from(None, Some(bad)).is_err());
        }
        assert_eq!(
            import_limits_from(None, None).unwrap(),
            remus_io::ImportLimits::default()
        );
        assert_eq!(
            import_limits_from(Some(1024.0), Some(10.0))
                .unwrap()
                .max_model_entities,
            10
        );
    }

    #[test]
    fn step_options_json_is_optional_and_supports_partial_overrides() {
        assert_eq!(
            step_write_options_from_json(None).unwrap(),
            remus_io::step::StepWriteOptions::default()
        );
        let options = step_write_options_from_json(Some(
            r#"{"productName":"Custom part","fileName":"part.step"}"#,
        ))
        .unwrap();
        assert_eq!(options.product_name, "Custom part");
        assert_eq!(options.file_name, "part.step");
        assert_eq!(options.timestamp, "2024-01-01T00:00:00");
        assert!(!options.validation_properties);
    }

    #[test]
    fn step_validation_options_json_is_optional_and_supports_partial_overrides() {
        assert_eq!(
            step_validation_options_from_json(None).unwrap(),
            remus_io::step::StepValidationOptions::default()
        );
        let options = step_validation_options_from_json(Some(
            r#"{"volumeRelativeTolerance":0.001,"centroidAbsoluteTolerance":0.01}"#,
        ))
        .unwrap();
        assert!((options.volume_relative - 0.001).abs() < f64::EPSILON);
        assert!((options.surface_area_relative - 0.005).abs() < f64::EPSILON);
        assert!((options.centroid_absolute - 0.01).abs() < f64::EPSILON);
    }

    #[test]
    fn direct_step_validation_binding_returns_typed_report() {
        let mut source = RemusKernel::new();
        let solid = source.make_box_solid(2.0, 3.0, 4.0).unwrap();
        let step = source
            .export_step_with_options(solid, Some(r#"{"validationProperties":true}"#.to_string()))
            .unwrap();
        assert!(String::from_utf8_lossy(&step).contains("geometric validation property"));

        let mut imported = RemusKernel::new();
        let json = imported
            .import_step_with_validation(&step, None, None, None)
            .unwrap();
        let result: serde_json::Value = serde_json::from_str(&json).unwrap();
        assert_eq!(result["solids"].as_array().unwrap().len(), 1);
        assert!(result["diagnostics"].as_array().unwrap().is_empty());
        assert!(
            (result["validation"][0]["declared"]["volume"]
                .as_f64()
                .unwrap()
                - 24.0)
                .abs()
                < 1e-9
        );
        assert!(
            (result["validation"][0]["recomputed"]["surfaceArea"]
                .as_f64()
                .unwrap()
                - 52.0)
                .abs()
                < 1e-9
        );
        assert!(
            result["validation"][0]["diagnostics"]
                .as_array()
                .unwrap()
                .is_empty()
        );
    }

    #[test]
    fn step_options_binding_writes_custom_metadata() {
        let mut kernel = RemusKernel::new();
        let solid = kernel.make_box_solid(2.0, 3.0, 4.0).unwrap();
        let bytes = kernel
            .export_step_with_options(
                solid,
                Some(
                    r#"{"productName":"Custom part","fileName":"part.step","timestamp":"2026-08-03T00:00:00"}"#
                        .to_string(),
                ),
            )
            .unwrap();
        let step = String::from_utf8(bytes).unwrap();
        assert!(step.contains("PRODUCT('Custom part', 'Custom part'"));
        assert!(step.contains("FILE_NAME('part.step', '2026-08-03T00:00:00'"));
    }

    #[test]
    fn multi_body_3mf_packages_every_solid() {
        let mut kernel = RemusKernel::new();
        let a = kernel.make_box_solid(1.0, 1.0, 1.0).unwrap();
        let b = kernel.make_box_solid(2.0, 2.0, 2.0).unwrap();
        let bytes = kernel.export_3mf_multi(&[a, b], 0.1).unwrap();
        // A 3MF is a zip package (PK magic), and the two-body export must be
        // strictly larger than either single-body export.
        assert_eq!(&bytes[0..2], b"PK");
        let single = kernel.export_3mf(a, 0.1).unwrap();
        assert!(bytes.len() > single.len());
    }

    #[test]
    fn multi_body_binary_stl_merges_facets() {
        let mut kernel = RemusKernel::new();
        let a = kernel.make_box_solid(1.0, 1.0, 1.0).unwrap();
        let b = kernel.make_box_solid(2.0, 2.0, 2.0).unwrap();
        let merged = kernel.export_stl_multi(&[a, b], 0.1).unwrap();
        let single = kernel.export_stl(a, 0.1).unwrap();
        // Binary STL: bytes 80..84 hold the little-endian facet count. Two
        // boxes carry exactly twice one box's facets.
        let count = |bytes: &[u8]| u32::from_le_bytes([bytes[80], bytes[81], bytes[82], bytes[83]]);
        assert_eq!(count(&merged), 2 * count(&single));
    }

    #[test]
    fn multi_body_obj_merges_vertex_streams() {
        let mut kernel = RemusKernel::new();
        let a = kernel.make_box_solid(1.0, 1.0, 1.0).unwrap();
        let b = kernel.make_box_solid(2.0, 2.0, 2.0).unwrap();
        let merged = String::from_utf8(kernel.export_obj_multi(&[a, b], 0.1).unwrap()).unwrap();
        let single = String::from_utf8(kernel.export_obj(a, 0.1).unwrap()).unwrap();
        // Two boxes carry exactly twice one box's vertex lines.
        let vertex_lines = |obj: &str| obj.lines().filter(|line| line.starts_with("v ")).count();
        assert_eq!(vertex_lines(&merged), 2 * vertex_lines(&single));
    }

    #[test]
    fn multi_body_glb_is_one_valid_container() {
        let mut kernel = RemusKernel::new();
        let a = kernel.make_box_solid(1.0, 1.0, 1.0).unwrap();
        let b = kernel.make_box_solid(2.0, 2.0, 2.0).unwrap();
        let merged = kernel.export_glb_multi(&[a, b], 0.1).unwrap();
        // GLB header: magic "glTF", then version 2, then the total length.
        assert_eq!(&merged[0..4], b"glTF");
        assert_eq!(
            u32::from_le_bytes([merged[4], merged[5], merged[6], merged[7]]),
            2
        );
        assert_eq!(
            u32::from_le_bytes([merged[8], merged[9], merged[10], merged[11]]) as usize,
            merged.len()
        );
        let single = kernel.export_glb(a, 0.1).unwrap();
        assert!(merged.len() > single.len());
    }

    #[test]
    fn imports_ascii_ply_tetrahedron() {
        let ply = b"ply\nformat ascii 1.0\nelement vertex 4\nproperty float x\nproperty float y\nproperty float z\nelement face 4\nproperty list uchar int vertex_indices\nend_header\n0 0 0\n1 0 0\n0 1 0\n0 0 1\n3 0 2 1\n3 0 1 3\n3 1 2 3\n3 2 0 3\n";
        let mut kernel = RemusKernel::new();

        let solid = kernel.import_ply(ply, None, None).unwrap();
        let solid_id = kernel.resolve_solid(solid).unwrap();
        let faces = remus_topology::explorer::solid_faces(kernel.topo(), solid_id).unwrap();

        assert_eq!(faces.len(), 4);
    }

    #[test]
    fn ply_round_trip_preserves_mesh() {
        // Happy-path direct calls are safe under native `cargo test` because
        // `JsError` is only constructed on error paths.
        let mut k = RemusKernel::new();
        let solid = {
            let r = k.execute_batch(
                r#"[{"op": "makeBox", "args": {"width": 2, "height": 3, "depth": 4}}]"#,
            );
            let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
            u32::try_from(parsed[0]["ok"].as_u64().unwrap()).unwrap()
        };

        let ply = k.export_ply(solid, 0.1).unwrap();
        assert!(!ply.is_empty(), "PLY export produced no bytes");

        let imported = k.import_ply(&ply, None, None).unwrap();
        let r = k.execute_batch(&format!(
            r#"[{{"op": "volume", "args": {{"solid": {imported}}}}}]"#
        ));
        let parsed: serde_json::Value = serde_json::from_str(&r).unwrap();
        let vol = parsed[0]["ok"].as_f64().unwrap();
        assert!(
            (vol - 24.0).abs() < 0.1,
            "round-tripped box volume should be ~24, got {vol}"
        );
    }

    #[test]
    fn import_limit_violation_reports_limit_error() {
        // Exceeding maxInputBytes must fail before parsing. Route through the
        // io crate's typed error (constructing a JsError would panic on the
        // native test target).
        let limits = remus_io::ImportLimits {
            max_input_bytes: 4,
            ..Default::default()
        };
        let data = b"solid tiny\nendsolid tiny\n";
        let result = remus_io::stl::reader::read_stl_with_limits(data, limits);
        assert!(
            matches!(result, Err(remus_io::IoError::LimitExceeded { .. })),
            "expected LimitExceeded, got {result:?}"
        );
    }

    #[test]
    fn sheet_step_bindings_preserve_distinct_body_class_and_open_boundary() {
        let mut source = RemusKernel::new();
        let face = remus_topology::builder::make_rectangle_face(source.topo_mut(), 2.0, 1.0, 1e-7)
            .unwrap();
        let surface = remus_math::nurbs::NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![
                    remus_math::vec::Point3::new(-1.0, -0.5, 0.0),
                    remus_math::vec::Point3::new(1.0, -0.5, 0.0),
                ],
                vec![
                    remus_math::vec::Point3::new(-1.0, 0.5, 0.0),
                    remus_math::vec::Point3::new(1.0, 0.5, 0.0),
                ],
            ],
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .unwrap();
        source
            .topo_mut()
            .face_mut(face)
            .unwrap()
            .set_surface(remus_topology::face::FaceSurface::Nurbs(surface));
        let sheet_id = remus_operations::sew::make_sheet_body(source.topo_mut(), &[face]).unwrap();
        let sheet = shell_id_to_u32(sheet_id);

        let step = source.export_step_sheet(sheet, None).unwrap();
        let text = String::from_utf8(step.clone()).unwrap();
        assert!(text.contains("SHELL_BASED_SURFACE_MODEL("));
        assert!(text.contains("OPEN_SHELL("));
        assert!(text.contains("B_SPLINE_SURFACE_WITH_KNOTS("));

        let mut destination = RemusKernel::new();
        let json = destination.import_step_bodies(&step, None, None).unwrap();
        let result: serde_json::Value = serde_json::from_str(&json).unwrap();
        assert!(result["solids"].as_array().unwrap().is_empty());
        let restored = result["sheets"][0].as_u64().unwrap() as u32;
        assert_eq!(
            destination
                .topo()
                .shell(destination.resolve_shell(restored).unwrap())
                .unwrap()
                .body_class(),
            remus_topology::BodyClass::Sheet
        );
        let restored_id = destination.resolve_shell(restored).unwrap();
        let report = remus_check::validate::validate_sheet_body(
            destination.topo(),
            restored_id,
            &remus_check::validate::ValidateOptions::default(),
        )
        .unwrap();
        assert_eq!(report.error_count(), 0);
        assert!(report.warning_count() > 0);
    }
}
