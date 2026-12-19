//! # remus-wasm-io
//!
//! File-format translators for remus as a WebAssembly module of their own.
//!
//! The kernel module (`remus-wasm`) owns the live topology; this module never
//! sees it. Bodies cross the boundary as exact arena documents: the kernel's
//! `serializeSolids` / `serializeSheets` produce the bytes an export method
//! here consumes, and every import method here returns bytes the kernel's
//! `deserializeSolids` / `deserializeSheets` restore. That codec is
//! byte-exact for `f64` geometry (no re-derivation, no tolerance
//! normalisation), so the extra hop adds no approximation.
//!
//! Consumers load this module only when a file is read or written, which
//! keeps the translators out of the kernel module's size budget.

#![allow(clippy::missing_errors_doc)]

pub mod error;

use remus_io::arena_io::{self, DeserializedDocument};
use remus_io::step::{StepEditOptions, StepReadResult, StepValidationOptions, StepWriteOptions};
use remus_io::{ImportLimits, IoError};
use remus_math::diagnostic::{DetailValue, ToDiagnostic};
use remus_topology::Topology;
use remus_topology::solid::SolidId;
use wasm_bindgen::prelude::*;

use crate::error::{IoWasmError, validate_positive};

/// Vertex-merge tolerance for mesh imports; matches the kernel's `TOL`.
const MESH_TOL: f64 = 1e-7;

/// The translator. Stateless: every call works in a fresh scratch topology.
#[wasm_bindgen]
#[derive(Default)]
pub struct RemusIo {}

/// A native BREP import attempt with an explicit unsupported-geometry verdict.
///
/// Malformed input, exceeded budgets and invalid topology still return errors.
/// Only an unsupported carrier or layout permits a consumer's format fallback.
/// An unsupported result does not certify the input; the alternate converter
/// must independently validate its input and result.
#[wasm_bindgen]
pub struct BrepImportResult {
    solids: Vec<u8>,
    unsupported_reason: Option<String>,
}

#[wasm_bindgen]
impl BrepImportResult {
    /// Whether the native reader imported and strictly validated every root.
    #[wasm_bindgen(getter)]
    #[must_use]
    pub fn supported(&self) -> bool {
        self.unsupported_reason.is_none()
    }

    /// Exact arena document, or empty bytes when `supported` is false.
    #[wasm_bindgen(getter)]
    #[must_use]
    pub fn solids(&self) -> Vec<u8> {
        self.solids.clone()
    }

    /// Human-readable support boundary. Use `supported` to choose a fallback;
    /// this text is diagnostic, not a stable machine-readable contract.
    #[wasm_bindgen(getter, js_name = "unsupportedReason")]
    #[must_use]
    pub fn unsupported_reason(&self) -> Option<String> {
        self.unsupported_reason.clone()
    }
}

/// Bodies restored from a STEP file, plus the reader's report.
#[wasm_bindgen]
pub struct StepImportResult {
    solids: Vec<u8>,
    sheets: Vec<u8>,
    report: String,
}

#[wasm_bindgen]
impl StepImportResult {
    /// Solid roots as an arena document for `RemusKernel.deserializeSolids`.
    /// Empty when the file held no solids.
    #[wasm_bindgen(getter)]
    #[must_use]
    pub fn solids(&self) -> Vec<u8> {
        self.solids.clone()
    }

    /// Sheet roots as an arena document for `RemusKernel.deserializeSheets`.
    /// Empty when the file held no sheets.
    #[wasm_bindgen(getter)]
    #[must_use]
    pub fn sheets(&self) -> Vec<u8> {
        self.sheets.clone()
    }

    /// JSON: `solidCount`, `sheetCount`, `diagnostics`, and `validation`
    /// when validation properties were requested.
    #[wasm_bindgen(getter)]
    #[must_use]
    pub fn report(&self) -> String {
        self.report.clone()
    }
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

#[derive(serde::Serialize)]
#[serde(rename_all = "camelCase")]
struct StepReport<V> {
    solid_count: usize,
    sheet_count: usize,
    diagnostics: Vec<StepImportDiagnostic>,
    #[serde(skip_serializing_if = "Option::is_none")]
    validation: Option<V>,
}

/// `importStepStructure`'s report: the flat report's counts plus the
/// product tree, each solid's node, name and colours, and the presentation
/// pass's counts.
#[derive(serde::Serialize)]
#[serde(rename_all = "camelCase")]
struct StepStructureReport {
    solid_count: usize,
    sheet_count: usize,
    diagnostics: Vec<StepImportDiagnostic>,
    structure: StepStructureJson,
}

#[derive(serde::Serialize)]
#[serde(rename_all = "camelCase")]
struct StepStructureJson {
    nodes: Vec<StepNodeJson>,
    solids: Vec<StepSolidJson>,
    presentation: StepPresentationJson,
}

#[derive(serde::Serialize)]
#[serde(rename_all = "camelCase")]
struct StepNodeJson {
    name: String,
    parent: Option<usize>,
}

#[derive(serde::Serialize)]
#[serde(rename_all = "camelCase")]
struct StepSolidJson {
    /// Index into `nodes`; `null` for a solid no product reaches.
    node: Option<usize>,
    /// The solid's own `MANIFOLD_SOLID_BREP` name, when the file gives one.
    name: Option<String>,
    /// The solid's surface colour, sRGB channels in `[0, 1]`.
    color: Option<[f64; 3]>,
    /// The one colour every face carries explicitly, when they all agree.
    face_color: Option<[f64; 3]>,
    /// Faces with an explicit colour of their own.
    colored_faces: usize,
}

#[derive(serde::Serialize)]
#[serde(rename_all = "camelCase")]
struct StepPresentationJson {
    solid_colors: usize,
    face_colors: usize,
    unapplied_styles: usize,
    conflicting_styles: usize,
    invalid_colors: usize,
}

fn channels(color: remus_topology::attributes::ColorRgb) -> [f64; 3] {
    [color.r(), color.g(), color.b()]
}

fn step_structure_result(
    topo: &Topology,
    result: &remus_io::step::StepStructureReadResult,
    limits: ImportLimits,
) -> Result<StepImportResult, IoWasmError> {
    let mut solids = Vec::with_capacity(result.solids.len());
    for (&solid, &node) in result.solids.iter().zip(&result.solid_nodes) {
        let attributes = topo.attributes().solid(solid);
        let faces = remus_topology::explorer::solid_faces(topo, solid).map_err(IoError::from)?;
        let face_colors: Vec<_> = faces
            .iter()
            .filter_map(|&face| topo.attributes().face(face).and_then(|a| a.color))
            .collect();
        let face_color = (face_colors.len() == faces.len())
            .then(|| face_colors.first().copied())
            .flatten()
            .filter(|first| face_colors.iter().all(|color| color == first))
            .map(channels);
        solids.push(StepSolidJson {
            node,
            name: attributes.and_then(|a| a.name.clone()),
            color: attributes.and_then(|a| a.color).map(channels),
            face_color,
            colored_faces: face_colors.len(),
        });
    }
    let presentation = result.presentation;
    let report = StepStructureReport {
        solid_count: result.solids.len(),
        sheet_count: 0,
        diagnostics: result
            .diagnostics
            .iter()
            .map(StepImportDiagnostic::from)
            .collect(),
        structure: StepStructureJson {
            nodes: result
                .nodes
                .iter()
                .map(|node| StepNodeJson {
                    name: node.name.clone(),
                    parent: node.parent,
                })
                .collect(),
            solids,
            presentation: StepPresentationJson {
                solid_colors: presentation.solid_colours,
                face_colors: presentation.face_colours,
                unapplied_styles: presentation.unapplied_styles,
                conflicting_styles: presentation.conflicting_styles,
                invalid_colors: presentation.invalid_colours,
            },
        },
    };
    Ok(StepImportResult {
        solids: solids_document_with_limits(topo, &result.solids, limits)?,
        sheets: Vec::new(),
        report: step_report_json(&report, limits)?,
    })
}

// ── Shared helpers ─────────────────────────────────────────────────

/// Bytes a STEP import report may take beyond the input-size cap. A report
/// grows with the file's diagnostics, each a few hundred bytes of message,
/// so capping it at the input size alone refused a small file with one
/// diagnostic at a tight `maxInputBytes`. The allowance is fixed, so the
/// report stays bounded whatever the caller sets.
const STEP_REPORT_BYTE_ALLOWANCE: usize = 64 * 1024;

/// A STEP import report as JSON, within the input-size cap plus
/// [`STEP_REPORT_BYTE_ALLOWANCE`].
fn step_report_json<T: serde::Serialize>(
    report: &T,
    limits: ImportLimits,
) -> Result<String, IoWasmError> {
    let limit = limits
        .max_input_bytes
        .saturating_add(STEP_REPORT_BYTE_ALLOWANCE);
    String::from_utf8(arena_io::serialize_json_with_limit(report, limit)?)
        .map_err(|error| IoWasmError::invalid(format!("STEP report encoding failed: {error}")))
}

/// Build [`ImportLimits`] from optional JS overrides.
///
/// `max_input_bytes` bounds the encoded input size; `max_entities` bounds
/// format-specific model records. Absent values keep the production
/// defaults (256 MiB / 3,000,000).
/// Overrides must be positive integer counts no greater than those defaults.
fn import_limits_from(
    max_input_bytes: Option<f64>,
    max_entities: Option<f64>,
) -> Result<ImportLimits, IoWasmError> {
    ImportLimits::with_restricted_overrides(max_input_bytes, max_entities).map_err(|error| {
        IoWasmError::InvalidInput {
            reason: error.to_string(),
        }
    })
}

fn step_write_options_from_json(options: Option<&str>) -> Result<StepWriteOptions, IoWasmError> {
    match options {
        None => Ok(StepWriteOptions::default()),
        Some(json) => serde_json::from_str(json).map_err(|error| {
            IoWasmError::invalid(format!("invalid STEP write options JSON: {error}"))
        }),
    }
}

fn step_edit_options_from_json(options: Option<&str>) -> Result<StepEditOptions, IoWasmError> {
    match options {
        None => Ok(StepEditOptions::default()),
        Some(json) => serde_json::from_str(json).map_err(|error| {
            IoWasmError::invalid(format!("invalid STEP edit options JSON: {error}"))
        }),
    }
}

fn step_validation_options_from_json(
    options: Option<&str>,
) -> Result<StepValidationOptions, IoWasmError> {
    match options {
        None => Ok(StepValidationOptions::default()),
        Some(json) => serde_json::from_str(json).map_err(|error| {
            IoWasmError::invalid(format!("invalid STEP validation options JSON: {error}"))
        }),
    }
}

fn utf8<'a>(data: &'a [u8], format: &str) -> Result<&'a str, IoWasmError> {
    std::str::from_utf8(data)
        .map_err(|error| IoWasmError::invalid(format!("{format} data is not valid UTF-8: {error}")))
}

/// Restore an arena document into a scratch topology.
fn load_document(bytes: &[u8]) -> Result<(Topology, DeserializedDocument), IoWasmError> {
    if bytes.is_empty() {
        return Err(IoWasmError::invalid(
            "body document is empty (serialize bodies with RemusKernel first)",
        ));
    }
    let mut topo = Topology::new();
    let document = arena_io::deserialize_document(bytes, &mut topo)?;
    Ok((topo, document))
}

/// Restore a document and require solid roots, which every mesh writer needs.
fn load_solids(bytes: &[u8]) -> Result<(Topology, Vec<SolidId>), IoWasmError> {
    let (topo, document) = load_document(bytes)?;
    if document.solids.is_empty() {
        return Err(IoWasmError::invalid("body document holds no solids"));
    }
    Ok((topo, document.solids))
}

/// Solid roots as a document, or no bytes at all when there are none.
fn solids_document_with_limits(
    topo: &Topology,
    solids: &[SolidId],
    limits: ImportLimits,
) -> Result<Vec<u8>, IoError> {
    if solids.is_empty() {
        return Ok(Vec::new());
    }
    arena_io::serialize_solids_with_limits(topo, solids, limits)
}

fn sheets_document(
    topo: &Topology,
    sheets: &[remus_topology::shell::ShellId],
    limits: ImportLimits,
) -> Result<Vec<u8>, IoError> {
    if sheets.is_empty() {
        return Ok(Vec::new());
    }
    arena_io::serialize_sheets_with_limits(topo, sheets, limits)
}

fn step_result(
    topo: &Topology,
    result: &StepReadResult,
    with_validation: bool,
    limits: ImportLimits,
) -> Result<StepImportResult, IoWasmError> {
    let report = StepReport {
        solid_count: result.solids().len(),
        sheet_count: result.sheets().len(),
        diagnostics: result
            .diagnostics()
            .iter()
            .map(StepImportDiagnostic::from)
            .collect(),
        validation: with_validation.then(|| result.validation()),
    };
    Ok(StepImportResult {
        solids: solids_document_with_limits(topo, result.solids(), limits)?,
        sheets: sheets_document(topo, result.sheets(), limits)?,
        report: step_report_json(&report, limits)?,
    })
}

fn mesh_solid_document(
    mesh: &remus_operations::tessellate::TriangleMesh,
    limits: ImportLimits,
) -> Result<Vec<u8>, IoWasmError> {
    // import_mesh creates at most one vertex per position and, per triangle,
    // three edges, three coedges, one wire, one face, and one loop. Refuse the
    // expansion before constructing the scratch topology.
    let generated_entities = mesh_generated_entity_bound(mesh).ok_or(IoError::LimitExceeded {
        resource: "generated arena entities",
        limit: limits.max_model_entities,
        actual: usize::MAX,
    })?;
    if generated_entities > limits.max_model_entities {
        return Err(IoError::LimitExceeded {
            resource: "generated arena entities",
            limit: limits.max_model_entities,
            actual: generated_entities,
        }
        .into());
    }
    let mut topo = Topology::new();
    let solid = remus_io::stl::import::import_mesh(&mut topo, mesh, MESH_TOL)?;
    Ok(arena_io::serialize_solid_with_limits(&topo, solid, limits)?)
}

fn mesh_generated_entity_bound(mesh: &remus_operations::tessellate::TriangleMesh) -> Option<usize> {
    (mesh.indices.len() / 3)
        .checked_mul(9)
        .and_then(|count| count.checked_add(mesh.positions.len()))
        .and_then(|count| count.checked_add(2))
}

// ── Native implementation (testable without a JS runtime) ─────────

impl RemusIo {
    fn export_step_impl(bodies: &[u8], options: Option<&str>) -> Result<Vec<u8>, IoWasmError> {
        let (topo, document) = load_document(bodies)?;
        let options = step_write_options_from_json(options)?;
        let step = remus_io::step::write_step_bodies_with_options(
            &topo,
            &document.solids,
            &document.sheets,
            &options,
        )?;
        Ok(step.into_bytes())
    }

    fn export_iges_brep_impl(bodies: &[u8], options: Option<&str>) -> Result<Vec<u8>, IoWasmError> {
        let (topo, solids) = load_solids(bodies)?;
        let options: remus_io::iges::IgesWriteOptions = match options {
            None => remus_io::iges::IgesWriteOptions::default(),
            Some(json) => serde_json::from_str(json).map_err(|error| {
                IoWasmError::invalid(format!("invalid IGES write options JSON: {error}"))
            })?,
        };
        Ok(remus_io::iges::write_iges_brep(&topo, &solids, &options)?.into_bytes())
    }

    fn import_iges_brep_impl(
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u8>, IoWasmError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let text = utf8(data, "IGES")?;
        let mut topo = Topology::new();
        let result = remus_io::iges::read_iges_brep(text, &mut topo, limits)?;
        Ok(solids_document_with_limits(&topo, &result.solids, limits)?)
    }

    fn iges_brep_as_step_impl(
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u8>, IoWasmError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let text = utf8(data, "IGES")?;
        Ok(remus_io::iges::iges_brep_as_step(text, limits)?.into_bytes())
    }

    fn export_iges_impl(bodies: &[u8]) -> Result<Vec<u8>, IoWasmError> {
        let (topo, solids) = load_solids(bodies)?;
        Ok(remus_io::iges::writer::write_iges(&topo, &solids)?.into_bytes())
    }

    fn export_3mf_impl(bodies: &[u8], deflection: f64) -> Result<Vec<u8>, IoWasmError> {
        validate_positive(deflection, "deflection")?;
        let (topo, solids) = load_solids(bodies)?;
        Ok(remus_io::threemf::write_threemf(
            &topo, &solids, deflection,
        )?)
    }

    fn export_stl_impl(
        bodies: &[u8],
        deflection: f64,
        angular_tolerance: Option<f64>,
        format: remus_io::stl::writer::StlFormat,
    ) -> Result<Vec<u8>, IoWasmError> {
        validate_positive(deflection, "deflection")?;
        let angular_tol = match angular_tolerance {
            Some(angle) => {
                validate_positive(angle, "angularTolerance")?;
                if angle > remus_io::stl::writer::MAX_ANGULAR_TOL {
                    return Err(IoWasmError::invalid(format!(
                        "angularTolerance must be at most {} radians (90 degrees), got {angle}",
                        remus_io::stl::writer::MAX_ANGULAR_TOL
                    )));
                }
                angle
            }
            None => remus_math::chord::DEFAULT_ANGULAR_TOL,
        };
        let (topo, solids) = load_solids(bodies)?;
        Ok(remus_io::stl::writer::write_stl_with_tolerance(
            &topo,
            &solids,
            deflection,
            angular_tol,
            format,
        )?)
    }

    fn export_obj_impl(bodies: &[u8], deflection: f64) -> Result<Vec<u8>, IoWasmError> {
        validate_positive(deflection, "deflection")?;
        let (topo, solids) = load_solids(bodies)?;
        Ok(remus_io::obj::write_obj(&topo, &solids, deflection)?.into_bytes())
    }

    fn export_glb_impl(bodies: &[u8], deflection: f64) -> Result<Vec<u8>, IoWasmError> {
        validate_positive(deflection, "deflection")?;
        let (topo, solids) = load_solids(bodies)?;
        Ok(remus_io::gltf::write_glb(&topo, &solids, deflection)?)
    }

    fn export_ply_impl(bodies: &[u8], deflection: f64) -> Result<Vec<u8>, IoWasmError> {
        validate_positive(deflection, "deflection")?;
        let (topo, solids) = load_solids(bodies)?;
        Ok(remus_io::ply::write_ply(
            &topo,
            &solids,
            deflection,
            remus_io::ply::writer::PlyFormat::BinaryLittleEndian,
        )?)
    }

    fn import_brep_impl(
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u8>, IoWasmError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let text = utf8(data, "BREP")?;
        let mut topo = Topology::new();
        let solids = remus_io::brep::read_brep_with_limits(text, &mut topo, limits)?;
        Ok(solids_document_with_limits(&topo, &solids, limits)?)
    }

    fn try_import_brep_impl(
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<BrepImportResult, IoWasmError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let text = utf8(data, "BREP")?;
        let mut topo = Topology::new();
        match remus_io::brep::read_brep_with_limits(text, &mut topo, limits) {
            Ok(solids) => Ok(BrepImportResult {
                solids: solids_document_with_limits(&topo, &solids, limits)?,
                unsupported_reason: None,
            }),
            Err(IoError::UnsupportedEntity { entity }) => Ok(BrepImportResult {
                solids: Vec::new(),
                unsupported_reason: Some(entity),
            }),
            Err(error) => Err(error.into()),
        }
    }

    fn import_step_impl(
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u8>, IoWasmError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let text = utf8(data, "STEP")?;
        let mut topo = Topology::new();
        let solids = remus_io::step::reader::read_step_with_limits(text, &mut topo, limits)?;
        Ok(solids_document_with_limits(&topo, &solids, limits)?)
    }

    fn import_step_bodies_impl(
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<StepImportResult, IoWasmError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let text = utf8(data, "STEP")?;
        let mut topo = Topology::new();
        let result = remus_io::step::read_step_bodies_with_limits(text, &mut topo, limits)?;
        step_result(&topo, &result, false, limits)
    }

    fn import_step_with_report_impl(
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<StepImportResult, IoWasmError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let text = utf8(data, "STEP")?;
        let mut topo = Topology::new();
        let result = remus_io::step::read_step_with_limits_and_report(text, &mut topo, limits)?;
        step_result(&topo, &result, false, limits)
    }

    fn import_step_structure_impl(
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<StepImportResult, IoWasmError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let text = utf8(data, "STEP")?;
        let mut topo = Topology::new();
        let result = remus_io::step::read_step_structure_with_limits(text, &mut topo, limits)?;
        step_structure_result(&topo, &result, limits)
    }

    fn import_step_for_editing_impl(
        data: &[u8],
        options: Option<&str>,
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<StepImportResult, IoWasmError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let options = step_edit_options_from_json(options)?;
        let text = utf8(data, "STEP")?;
        let mut topo = Topology::new();
        let result =
            remus_io::step::read_step_structure_for_editing(text, &mut topo, limits, options)?;
        step_structure_result(&topo, &result, limits)
    }

    fn import_step_with_validation_impl(
        data: &[u8],
        options: Option<&str>,
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<StepImportResult, IoWasmError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let options = step_validation_options_from_json(options)?;
        let text = utf8(data, "STEP")?;
        let mut topo = Topology::new();
        let result = remus_io::step::read_step_with_validation(text, &mut topo, limits, options)?;
        step_result(&topo, &result, true, limits)
    }

    fn import_iges_impl(
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u8>, IoWasmError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let text = utf8(data, "IGES")?;
        let mut topo = Topology::new();
        let solids = remus_io::iges::reader::read_iges_with_limits(text, &mut topo, limits)?;
        Ok(solids_document_with_limits(&topo, &solids, limits)?)
    }

    fn import_stl_impl(
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u8>, IoWasmError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let mesh = remus_io::stl::reader::read_stl_with_limits(data, limits)?;
        mesh_solid_document(&mesh, limits)
    }

    fn import_obj_impl(
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u8>, IoWasmError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let text = utf8(data, "OBJ")?;
        let mesh = remus_io::obj::read_obj_with_limits(text, limits)?;
        mesh_solid_document(&mesh, limits)
    }

    fn import_glb_impl(
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u8>, IoWasmError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let mesh = remus_io::gltf::read_glb_with_limits(data, limits)?;
        mesh_solid_document(&mesh, limits)
    }

    fn import_ply_impl(
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u8>, IoWasmError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let mesh = remus_io::ply::read_ply_with_limits(data, limits)?;
        mesh_solid_document(&mesh, limits)
    }

    fn import_3mf_impl(
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u8>, IoWasmError> {
        let limits = import_limits_from(max_input_bytes, max_entities)?;
        let meshes = remus_io::threemf::reader::read_threemf_with_limits(data, limits)?;
        let generated_entities = meshes.iter().try_fold(0usize, |total, mesh| {
            mesh_generated_entity_bound(mesh).and_then(|count| total.checked_add(count))
        });
        let generated_entities = generated_entities.ok_or(IoError::LimitExceeded {
            resource: "generated arena entities",
            limit: limits.max_model_entities,
            actual: usize::MAX,
        })?;
        if generated_entities > limits.max_model_entities {
            return Err(IoError::LimitExceeded {
                resource: "generated arena entities",
                limit: limits.max_model_entities,
                actual: generated_entities,
            }
            .into());
        }
        let mut topo = Topology::new();
        let mut solids = Vec::with_capacity(meshes.len());
        for mesh in &meshes {
            solids.push(remus_io::stl::import::import_mesh(
                &mut topo, mesh, MESH_TOL,
            )?);
        }
        Ok(solids_document_with_limits(&topo, &solids, limits)?)
    }

    fn import_indexed_mesh_impl(
        positions: &[f64],
        indices: &[u32],
    ) -> Result<Vec<u8>, IoWasmError> {
        if !positions.len().is_multiple_of(3) {
            return Err(IoWasmError::invalid(format!(
                "positions length {} is not a multiple of 3",
                positions.len()
            )));
        }
        if !indices.len().is_multiple_of(3) {
            return Err(IoWasmError::invalid(format!(
                "indices length {} is not a multiple of 3",
                indices.len()
            )));
        }
        remus_io::validate_indexed_mesh_sizes(
            positions.len(),
            indices.len(),
            ImportLimits::default(),
        )?;
        let mesh = remus_operations::tessellate::TriangleMesh {
            positions: positions
                .chunks_exact(3)
                .map(|c| remus_math::vec::Point3::new(c[0], c[1], c[2]))
                .collect(),
            normals: Vec::new(),
            indices: indices.to_vec(),
        };
        mesh_solid_document(&mesh, ImportLimits::default())
    }
}

// ── JavaScript surface ─────────────────────────────────────────────

// `&self` is what makes these JavaScript instance methods; the translator
// itself carries no state.
#[allow(clippy::unused_self)]
#[wasm_bindgen]
impl RemusIo {
    /// Create a translator.
    #[wasm_bindgen(constructor)]
    #[must_use]
    pub fn new() -> Self {
        Self {}
    }

    // ── Export: `bodies` is an arena document from the kernel ──────

    /// Write the bodies of an arena document as STEP AP203 (UTF-8 bytes).
    ///
    /// Accepts solid documents (`serializeSolids`) and sheet documents
    /// (`serializeSheets`); several roots become distinct bodies in one file.
    #[wasm_bindgen(js_name = "exportStep")]
    pub fn export_step(&self, bodies: &[u8]) -> Result<Vec<u8>, JsError> {
        Ok(Self::export_step_impl(bodies, None)?)
    }

    /// [`exportStep`](Self::export_step) with optional header metadata.
    ///
    /// `options` is a JSON string with `productName`, `fileName`,
    /// `timestamp`, and `validationProperties` fields; missing fields keep
    /// their defaults.
    #[wasm_bindgen(js_name = "exportStepWithOptions")]
    pub fn export_step_with_options(
        &self,
        bodies: &[u8],
        options: Option<String>,
    ) -> Result<Vec<u8>, JsError> {
        Ok(Self::export_step_impl(bodies, options.as_deref())?)
    }

    /// Write the solids of an arena document as IGES (UTF-8 bytes).
    #[wasm_bindgen(js_name = "exportIges")]
    pub fn export_iges(&self, bodies: &[u8]) -> Result<Vec<u8>, JsError> {
        Ok(Self::export_iges_impl(bodies)?)
    }

    /// Tessellate the solids of an arena document into one 3MF package.
    #[wasm_bindgen(js_name = "export3mf")]
    pub fn export_3mf(&self, bodies: &[u8], deflection: f64) -> Result<Vec<u8>, JsError> {
        Ok(Self::export_3mf_impl(bodies, deflection)?)
    }

    /// Tessellate the solids of an arena document into one binary STL.
    ///
    /// `deflection` caps the chord height and the optional
    /// `angularTolerance` caps, in radians, the tangent turn along one
    /// segment, within `(0, π/2]`. Without it the default cap of 0.35 rad
    /// applies. Rust callers keep [`export_stl`](Self::export_stl).
    #[wasm_bindgen(js_name = "exportStl")]
    pub fn export_stl_with_tolerance(
        &self,
        bodies: &[u8],
        deflection: f64,
        angular_tolerance: Option<f64>,
    ) -> Result<Vec<u8>, JsError> {
        Ok(Self::export_stl_impl(
            bodies,
            deflection,
            angular_tolerance,
            remus_io::stl::writer::StlFormat::Binary,
        )?)
    }

    /// Tessellate the solids of an arena document into one ASCII STL, with
    /// the tolerances of [`export_stl_with_tolerance`](Self::export_stl_with_tolerance).
    /// Rust callers keep [`export_stl_ascii`](Self::export_stl_ascii).
    #[wasm_bindgen(js_name = "exportStlAscii")]
    pub fn export_stl_ascii_with_tolerance(
        &self,
        bodies: &[u8],
        deflection: f64,
        angular_tolerance: Option<f64>,
    ) -> Result<Vec<u8>, JsError> {
        Ok(Self::export_stl_impl(
            bodies,
            deflection,
            angular_tolerance,
            remus_io::stl::writer::StlFormat::Ascii,
        )?)
    }

    /// Tessellate the solids of an arena document into one OBJ (UTF-8 bytes).
    #[wasm_bindgen(js_name = "exportObj")]
    pub fn export_obj(&self, bodies: &[u8], deflection: f64) -> Result<Vec<u8>, JsError> {
        Ok(Self::export_obj_impl(bodies, deflection)?)
    }

    /// Tessellate the solids of an arena document into one glTF binary.
    #[wasm_bindgen(js_name = "exportGlb")]
    pub fn export_glb(&self, bodies: &[u8], deflection: f64) -> Result<Vec<u8>, JsError> {
        Ok(Self::export_glb_impl(bodies, deflection)?)
    }

    /// Tessellate the solids of an arena document into one binary PLY.
    #[wasm_bindgen(js_name = "exportPly")]
    pub fn export_ply(&self, bodies: &[u8], deflection: f64) -> Result<Vec<u8>, JsError> {
        Ok(Self::export_ply_impl(bodies, deflection)?)
    }

    // ── Import: returns an arena document for the kernel ───────────

    /// Read qualified planar/cylindrical ASCII BREP saved solids in millimetres.
    /// Returns an exact solid document for `deserializeSolids`.
    /// Unsupported geometry or placements refuse the whole call.
    /// Optional budgets only tighten production limits; this first reader
    /// also caps aggregate records/references at 16,384.
    #[wasm_bindgen(js_name = "importBrep")]
    pub fn import_brep(
        &self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u8>, JsError> {
        Ok(Self::import_brep_impl(data, max_input_bytes, max_entities)?)
    }

    /// Try native BREP import without interpreting diagnostic text.
    /// `supported=false` permits a separate format converter; malformed input,
    /// invalid geometry and exceeded limits remain errors, with no result.
    /// Budgets and strict validation are identical to `importBrep`.
    #[wasm_bindgen(js_name = "tryImportBrep")]
    pub fn try_import_brep(
        &self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<BrepImportResult, JsError> {
        Ok(Self::try_import_brep_impl(
            data,
            max_input_bytes,
            max_entities,
        )?)
    }

    /// Read a STEP file; returns a solid document for `deserializeSolids`,
    /// or no bytes when the file holds no solids.
    ///
    /// `maxInputBytes` / `maxEntities` optionally tighten the hostile-input
    /// resource budgets below the production defaults (256 MiB / 3,000,000).
    #[wasm_bindgen(js_name = "importStep")]
    pub fn import_step(
        &self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u8>, JsError> {
        Ok(Self::import_step_impl(data, max_input_bytes, max_entities)?)
    }

    /// Read every supported STEP body root: solids and sheets, each as its
    /// own document, with bounded-healing diagnostics in the report.
    #[wasm_bindgen(js_name = "importStepBodies")]
    pub fn import_step_bodies(
        &self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<StepImportResult, JsError> {
        Ok(Self::import_step_bodies_impl(
            data,
            max_input_bytes,
            max_entities,
        )?)
    }

    /// Read a STEP file's solids with their product structure.
    ///
    /// Every product occurrence is a node of `report.structure.nodes`
    /// (`name`, `parent`), parents first. Every placed occurrence of a solid
    /// is its own root of `solids`, moved by its composed placement, so a
    /// repeated part comes back once per occurrence. `report.structure.solids`
    /// gives each root's `node`, its own `name`, and its surface `color` and
    /// uniform `faceColor` (sRGB, `[0, 1]`); the colours also travel as
    /// attributes in the arena document. Styles it cannot apply are counted in
    /// `report.structure.presentation`, never refused. Unlike the flat readers,
    /// an assembly's parts come back where the assembly places them.
    #[wasm_bindgen(js_name = "importStepStructure")]
    pub fn import_step_structure(
        &self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<StepImportResult, JsError> {
        Ok(Self::import_step_structure_impl(
            data,
            max_input_bytes,
            max_entities,
        )?)
    }

    /// Read a STEP file's solids for editing: `importStepStructure`'s solids,
    /// product structure and presentation, with every solid's NURBS faces
    /// and edges that are planes, cylinders, cones, spheres or tori (within
    /// `max(1e-6, 1e-5 · size)` of the solid) rewritten as those carriers,
    /// so recognition and direct edits read exact geometry.
    ///
    /// `options` is JSON `{"normalize": bool}` (default `true`; `false`
    /// reads as `importStepStructure`). Each solid is normalized all or
    /// nothing: `report.diagnostics` carries one
    /// `step_elementary_normalized` entry per solid that changed (faces,
    /// sampled faces, edges, the largest measured deviation and the
    /// tolerance, in millimetres) and one
    /// `step_elementary_normalization_refused` per solid left as read.
    #[wasm_bindgen(js_name = "importStepForEditing")]
    pub fn import_step_for_editing(
        &self,
        data: &[u8],
        options: Option<String>,
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<StepImportResult, JsError> {
        Ok(Self::import_step_for_editing_impl(
            data,
            options.as_deref(),
            max_input_bytes,
            max_entities,
        )?)
    }

    /// Read a STEP file's solids with bounded-healing diagnostics.
    #[wasm_bindgen(js_name = "importStepWithReport")]
    pub fn import_step_with_report(
        &self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<StepImportResult, JsError> {
        Ok(Self::import_step_with_report_impl(
            data,
            max_input_bytes,
            max_entities,
        )?)
    }

    /// Read STEP and check CAx-IF geometric validation properties.
    ///
    /// The report carries one `validation` entry per solid. `options` accepts
    /// the camelCase fields of the STEP validation options.
    #[wasm_bindgen(js_name = "importStepWithValidation")]
    pub fn import_step_with_validation(
        &self,
        data: &[u8],
        options: Option<String>,
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<StepImportResult, JsError> {
        Ok(Self::import_step_with_validation_impl(
            data,
            options.as_deref(),
            max_input_bytes,
            max_entities,
        )?)
    }

    /// Read every IGES 5.3 manifold solid B-rep object (type 186) as an
    /// exact solid; returns a solid document for `deserializeSolids`.
    ///
    /// The qualified IGES path (`importIges` remains a lossy preview). Reads
    /// planes, cylinders, cones, spheres, tori (190–198) and B-spline
    /// surfaces (128) with 110/100/104/126 edges, rigid 124 frames and the
    /// declared unit, and builds them through the strict STEP body reader.
    /// A surface model (trimmed surfaces with no 186 solid), other entity
    /// types and non-rigid frames are refused by name.
    #[wasm_bindgen(js_name = "importIgesBrep")]
    pub fn import_iges_brep(
        &self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u8>, JsError> {
        Ok(Self::import_iges_brep_impl(
            data,
            max_input_bytes,
            max_entities,
        )?)
    }

    /// Restate an IGES file's 186 solids as ISO 10303-21 text in millimetres
    /// (UTF-8 bytes): exactly what `importIgesBrep` builds its solids from.
    /// A consumer that stores STEP sources can keep this as an IGES import's
    /// replayable source; `importStepBodies` on it gives `importIgesBrep`'s
    /// solids. Refuses what `importIgesBrep` refuses before any geometry.
    #[wasm_bindgen(js_name = "igesBrepAsStep")]
    pub fn iges_brep_as_step(
        &self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u8>, JsError> {
        Ok(Self::iges_brep_as_step_impl(
            data,
            max_input_bytes,
            max_entities,
        )?)
    }

    /// Write the solids of an arena document as exact IGES 5.3 manifold
    /// solid B-rep objects (UTF-8 bytes), in millimetres.
    ///
    /// `options` is a JSON string with `fileName`, `productName`,
    /// `timestamp` (`YYYYMMDD.HHMMSS`) and `unit` (`MM`, `CM`, `M` or `IN`:
    /// the unit the geometry is already in, stated, not applied) fields;
    /// missing fields keep their defaults. Carriers keep their exact class; a closed edge with no
    /// carrier is refused.
    #[wasm_bindgen(js_name = "exportIgesBrep")]
    pub fn export_iges_brep(
        &self,
        bodies: &[u8],
        options: Option<String>,
    ) -> Result<Vec<u8>, JsError> {
        Ok(Self::export_iges_brep_impl(bodies, options.as_deref())?)
    }

    /// Read an IGES file; returns a solid document, or no bytes when empty.
    #[wasm_bindgen(js_name = "importIges")]
    pub fn import_iges(
        &self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u8>, JsError> {
        Ok(Self::import_iges_impl(data, max_input_bytes, max_entities)?)
    }

    /// Read an STL file (binary or ASCII) into one mesh-backed solid document.
    #[wasm_bindgen(js_name = "importStl")]
    pub fn import_stl(
        &self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u8>, JsError> {
        Ok(Self::import_stl_impl(data, max_input_bytes, max_entities)?)
    }

    /// Read an OBJ file into one mesh-backed solid document.
    #[wasm_bindgen(js_name = "importObj")]
    pub fn import_obj(
        &self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u8>, JsError> {
        Ok(Self::import_obj_impl(data, max_input_bytes, max_entities)?)
    }

    /// Read a glTF binary into one mesh-backed solid document.
    #[wasm_bindgen(js_name = "importGlb")]
    pub fn import_glb(
        &self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u8>, JsError> {
        Ok(Self::import_glb_impl(data, max_input_bytes, max_entities)?)
    }

    /// Read a PLY file into one mesh-backed solid document.
    #[wasm_bindgen(js_name = "importPly")]
    pub fn import_ply(
        &self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u8>, JsError> {
        Ok(Self::import_ply_impl(data, max_input_bytes, max_entities)?)
    }

    /// Read a 3MF package; every build item becomes a solid root of one
    /// document, in build order and placed by its item transform (an object
    /// listed twice gives two solids). Without build items, every object no
    /// component references is a root.
    #[wasm_bindgen(js_name = "import3mf")]
    pub fn import_3mf(
        &self,
        data: &[u8],
        max_input_bytes: Option<f64>,
        max_entities: Option<f64>,
    ) -> Result<Vec<u8>, JsError> {
        Ok(Self::import_3mf_impl(data, max_input_bytes, max_entities)?)
    }

    /// Build a mesh-backed solid document from flat `[x,y,z,...]` positions
    /// and `[i0,i1,i2,...]` triangle indices.
    #[wasm_bindgen(js_name = "importIndexedMesh")]
    pub fn import_indexed_mesh(
        &self,
        positions: &[f64],
        indices: &[u32],
    ) -> Result<Vec<u8>, JsError> {
        Ok(Self::import_indexed_mesh_impl(positions, indices)?)
    }
}

/// The Rust signatures of the STL writers, unchanged by the optional angle
/// the JavaScript methods take.
impl RemusIo {
    /// Tessellate the solids of an arena document into one binary STL, with
    /// the default angular tolerance.
    ///
    /// # Errors
    ///
    /// As [`export_stl_with_tolerance`](Self::export_stl_with_tolerance).
    pub fn export_stl(&self, bodies: &[u8], deflection: f64) -> Result<Vec<u8>, JsError> {
        self.export_stl_with_tolerance(bodies, deflection, None)
    }

    /// Tessellate the solids of an arena document into one ASCII STL, with
    /// the default angular tolerance.
    ///
    /// # Errors
    ///
    /// As [`export_stl_ascii_with_tolerance`](Self::export_stl_ascii_with_tolerance).
    pub fn export_stl_ascii(&self, bodies: &[u8], deflection: f64) -> Result<Vec<u8>, JsError> {
        self.export_stl_ascii_with_tolerance(bodies, deflection, None)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use remus_operations::measure::solid_volume;
    use remus_operations::primitives::make_box;

    #[test]
    fn step_structure_translator_reports_nodes_placements_names_and_colours() {
        let input = include_bytes!("../../io/tests/data/step_structure/nested_assembly_ap214.step");
        let result = RemusIo::import_step_structure_impl(input, None, None).unwrap();
        let report: serde_json::Value = serde_json::from_str(&result.report()).unwrap();
        assert_eq!(report["solidCount"], 5);
        let nodes = report["structure"]["nodes"].as_array().unwrap();
        assert_eq!(nodes.len(), 8);
        assert_eq!(nodes[0]["name"], "Fixture");
        assert!(nodes[0]["parent"].is_null());
        assert_eq!(nodes[2]["name"], "Pin pair");
        assert_eq!(nodes[2]["parent"], 0);
        let solids = report["structure"]["solids"].as_array().unwrap();
        assert_eq!(solids.len(), 5);
        assert_eq!(solids[0]["node"], 1);
        assert!(solids[0]["name"].is_null());
        let plate = solids[0]["color"].as_array().unwrap();
        assert!((plate[0].as_f64().unwrap() - 0.484_529_207_832).abs() < 1e-12);
        assert_eq!(report["structure"]["presentation"]["solidColors"], 2);
        // Every occurrence is its own placed root; the document carries the
        // colours as attributes too.
        let document = result.solids();
        let actual = volumes(&document);
        assert_eq!(actual.len(), 5);
        assert!((actual[0] - 6000.).abs() < 1e-6);
        let mut topo = Topology::new();
        let roots = arena_io::deserialize_solids(&document, &mut topo).unwrap();
        assert!(topo.attributes().solid(roots[4]).unwrap().color.is_some());
        assert!(RemusIo::import_step_structure_impl(input, Some(10.), None).is_err());
        assert!(RemusIo::import_step_structure_impl(&[0xff], None, None).is_err());
    }

    /// `importStepForEditing` reads the SolidWorks rational half cylinder
    /// as an exact cylinder and says so; `{"normalize": false}` is the
    /// structure import; malformed options are refused.
    #[test]
    fn step_import_for_editing_normalizes_by_default() {
        let input = include_bytes!("../../io/tests/data/complex_rational_half_cylinder.step");
        let kinds = |document: &[u8]| {
            let mut topo = Topology::new();
            let roots = arena_io::deserialize_solids(document, &mut topo).unwrap();
            remus_topology::explorer::solid_faces(&topo, roots[0])
                .unwrap()
                .iter()
                .map(|&face| topo.face(face).unwrap().surface().type_tag())
                .collect::<Vec<_>>()
        };

        let edit = RemusIo::import_step_for_editing_impl(input, None, None, None).unwrap();
        let report: serde_json::Value = serde_json::from_str(&edit.report()).unwrap();
        let normalized: Vec<_> = report["diagnostics"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|diagnostic| diagnostic["code"] == "step_elementary_normalized")
            .collect();
        assert_eq!(normalized.len(), 1, "{report}");
        assert_eq!(normalized[0]["details"]["faces"], 1, "{report}");
        assert!(kinds(&edit.solids()).contains(&"cylinder"));
        assert!(!kinds(&edit.solids()).contains(&"nurbs"));
        let volume = volumes(&edit.solids())[0];
        assert!(
            (volume - 6.0 * std::f64::consts::PI).abs() < 1e-9,
            "{volume}"
        );

        let viewing = RemusIo::import_step_for_editing_impl(
            input,
            Some(r#"{"normalize":false}"#),
            None,
            None,
        )
        .unwrap();
        let structure = RemusIo::import_step_structure_impl(input, None, None).unwrap();
        assert_eq!(viewing.solids(), structure.solids());
        assert_eq!(viewing.report(), structure.report());
        assert!(kinds(&viewing.solids()).contains(&"nurbs"));

        for bad in [r#"{"normalise":false}"#, r#"{"normalize":1}"#, "not json"] {
            assert!(
                RemusIo::import_step_for_editing_impl(input, Some(bad), None, None).is_err(),
                "{bad}"
            );
        }
    }

    /// A small file whose report carries one diagnostic imports at a
    /// `maxInputBytes` just over its own size: the report has a fixed
    /// allowance past the input cap, and stays bounded by it.
    #[test]
    fn a_small_step_report_with_a_diagnostic_fits_a_tight_input_cap() {
        let input = b"ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n\
#1=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)));\n\
#2=TRIANGULATED_SURFACE_SET('',#1,0,(),$,(),((1,2,3)));\n\
ENDSEC;\nEND-ISO-10303-21;\n";
        let cap = Some(input.len() as f64);
        for result in [
            RemusIo::import_step_with_report_impl(input, cap, None).unwrap(),
            RemusIo::import_step_bodies_impl(input, cap, None).unwrap(),
            RemusIo::import_step_structure_impl(input, cap, None).unwrap(),
        ] {
            let report = result.report();
            assert!(report.len() > input.len(), "{report}");
            let report: serde_json::Value = serde_json::from_str(&report).unwrap();
            assert_eq!(report["solidCount"], 0);
            assert_eq!(
                report["diagnostics"][0]["code"],
                "step_tessellated_bodies_only"
            );
        }
        let large = vec![0_u8; 200];
        let bounded = step_report_json(&large, ImportLimits::default());
        assert!(bounded.is_ok());
        let tight = ImportLimits {
            max_input_bytes: 0,
            ..ImportLimits::default()
        };
        let past = vec![0_u8; STEP_REPORT_BYTE_ALLOWANCE];
        assert!(matches!(
            step_report_json(&past, tight),
            Err(IoWasmError::Io(IoError::LimitExceeded { .. }))
        ));
    }

    #[test]
    fn step_structure_translator_reports_a_uniform_face_colour() {
        let input =
            include_bytes!("../../io/tests/data/step_structure/part_solid_and_face_colours.step");
        let result = RemusIo::import_step_structure_impl(input, None, None).unwrap();
        let report: serde_json::Value = serde_json::from_str(&result.report()).unwrap();
        let solids = report["structure"]["solids"].as_array().unwrap();
        assert_eq!(solids[0]["coloredFaces"], 1);
        assert!(solids[0]["faceColor"].is_null());
        assert!(solids[1]["color"].is_null());
        assert_eq!(report["structure"]["nodes"][0]["name"], "Bracket");
    }

    /// #2141: a Shapr3D export maps every product's shape in a draughting
    /// model; the structure translator reads it with its product tree.
    #[test]
    fn step_structure_translator_reads_shapr3d_presentation_mapped_items() {
        let input = include_bytes!("../../io/tests/data/shapr3d_hammer_holder.step");
        let result = RemusIo::import_step_structure_impl(input, None, None).unwrap();
        let report: serde_json::Value = serde_json::from_str(&result.report()).unwrap();
        assert_eq!(report["solidCount"], 1);
        let nodes = report["structure"]["nodes"].as_array().unwrap();
        assert_eq!(nodes.len(), 2);
        assert_eq!(nodes[0]["name"], "root");
        assert_eq!(nodes[1]["name"], "Hammer Holder 46mm v4.step");
        assert_eq!(nodes[1]["parent"], 0);
        assert_eq!(report["structure"]["solids"][0]["node"], 1);
        let actual = volumes(&result.solids());
        assert!((actual[0] - 50_240.482_8).abs() < 50_240.482_8 * 1e-3);
    }

    #[test]
    fn iges_brep_translator_round_trips_exact_solids() {
        let input = include_bytes!("../../io/tests/data/iges_brep/cavity_brep_in.igs");
        let document = RemusIo::import_iges_brep_impl(input, None, None).unwrap();
        let actual = volumes(&document);
        assert_eq!(actual.len(), 1);
        assert!((actual[0] - 24_855.339_415).abs() < 1e-3);
        let written = RemusIo::export_iges_brep_impl(
            &document,
            Some(r#"{"fileName":"cavity.igs","productName":"Cavity"}"#),
        )
        .unwrap();
        let text = String::from_utf8(written.clone()).unwrap();
        assert!(text.contains("10Hcavity.igs"));
        let again = RemusIo::import_iges_brep_impl(&written, None, None).unwrap();
        assert!((volumes(&again)[0] - actual[0]).abs() < 1e-6);
        // The restated STEP reads to the same solid.
        let step = RemusIo::iges_brep_as_step_impl(input, None, None).unwrap();
        let bodies = RemusIo::import_step_bodies_impl(&step, None, None).unwrap();
        assert!((volumes(&bodies.solids())[0] - actual[0]).abs() < 1e-6);
        // A stated unit scales nothing: the same solid read as inches.
        let inches = RemusIo::export_iges_brep_impl(&document, Some(r#"{"unit":"IN"}"#)).unwrap();
        let read = volumes(&RemusIo::import_iges_brep_impl(&inches, None, None).unwrap())[0];
        assert!((read - actual[0] * 25.4f64.powi(3)).abs() < 1e-3 * read);
        assert!(RemusIo::export_iges_brep_impl(&document, Some(r#"{"unit":"FT"}"#)).is_err());
        let surfaces = include_bytes!("../../io/tests/data/iges_brep/holed_plate_faces_mm.igs");
        assert!(RemusIo::import_iges_brep_impl(surfaces, None, None).is_err());
        assert!(RemusIo::export_iges_brep_impl(&document, Some("{")).is_err());
    }

    #[test]
    fn brep_translator_returns_exact_arena_and_enforces_api_limits() {
        let input = include_bytes!("../../io/tests/data/brep/freecad-box-v1.brep");
        let document = RemusIo::import_brep_impl(input, None, None).unwrap();
        let actual = volumes(&document);
        assert_eq!(actual.len(), 1);
        assert!((actual[0] - 1000.).abs() < 1e-8);
        assert!(RemusIo::import_brep_impl(input, Some(1.), None).is_err());
        assert!(RemusIo::import_brep_impl(input, None, Some(10.)).is_err());
        assert!(RemusIo::import_brep_impl(input, Some(f64::NAN), None).is_err());
        assert!(RemusIo::import_brep_impl(&[0xff], None, None).is_err());
    }

    #[test]
    fn brep_translator_preserves_circles_tubes_and_saved_placements() {
        for (source, volume) in [
            (
                include_str!("../../io/tests/data/brep/freecad-placed-box-v1.brep"),
                1_232_000.,
            ),
            (
                include_str!("../../io/tests/data/brep/freecad-cylinder-v1.brep"),
                68750. * std::f64::consts::PI,
            ),
            (
                include_str!("../../io/tests/data/brep/tube-v2.brep"),
                252. * std::f64::consts::PI,
            ),
        ] {
            let result = RemusIo::try_import_brep_impl(source.as_bytes(), None, None).unwrap();
            assert!(result.supported());
            assert!(result.unsupported_reason().is_none());
            let actual = volumes(&result.solids());
            assert_eq!(actual.len(), 1);
            assert!((actual[0] - volume).abs() < 1e-8);
        }
        let cylinder = include_str!("../../io/tests/data/brep/freecad-cylinder-v1.brep");
        let invalid = cylinder.replacen("3  1 2CN", "3  1 1CN", 1);
        assert!(matches!(
            RemusIo::try_import_brep_impl(invalid.as_bytes(), None, None),
            Err(IoWasmError::Io(IoError::ParseError { .. }))
        ));
    }

    #[test]
    fn brep_translator_preserves_planar_holes_and_rejects_invalid_winding() {
        let input = include_str!("../../io/tests/data/brep/two-holes-v1.brep");
        let result = RemusIo::try_import_brep_impl(input.as_bytes(), None, None).unwrap();
        assert!(result.supported());
        let document = result.solids();
        let actual = volumes(&document);
        assert_eq!(actual.len(), 1);
        assert!((actual[0] - 864.).abs() < 1e-8);
        let mut topo = Topology::new();
        let solids = arena_io::deserialize_solids(&document, &mut topo).unwrap();
        let holes: usize = remus_topology::explorer::solid_faces(&topo, solids[0])
            .unwrap()
            .iter()
            .map(|&face| topo.face(face).unwrap().inner_wires().len())
            .sum();
        assert_eq!(holes, 4);
        let first_face = input.find("\nFa\n").unwrap();
        let first_hole = first_face + input[first_face..].find('+').unwrap();
        let mut invalid = input.to_owned();
        invalid.replace_range(first_hole..=first_hole, "-");
        assert!(matches!(
            RemusIo::try_import_brep_impl(invalid.as_bytes(), None, None),
            Err(IoWasmError::Io(IoError::ParseError { .. }))
        ));
        let touching = include_bytes!("../../io/tests/data/brep/touching-hole-zero-v1.brep");
        assert!(matches!(
            RemusIo::try_import_brep_impl(touching, None, None),
            Err(IoWasmError::Io(IoError::ParseError { .. }))
        ));
    }

    #[test]
    fn brep_attempt_distinguishes_imported_and_unsupported_geometry() {
        let input = include_str!("../../io/tests/data/brep/box-v3.brep");
        let imported = RemusIo::try_import_brep_impl(input.as_bytes(), None, None).unwrap();
        assert!(imported.supported());
        assert!(imported.unsupported_reason().is_none());
        assert_eq!(
            imported.solids(),
            RemusIo::import_brep_impl(input.as_bytes(), None, None).unwrap()
        );
        let actual = volumes(&imported.solids());
        assert_eq!(actual.len(), 1);
        assert!((actual[0] - 6000.).abs() < 1e-8);

        let curved = input.replacen("Surfaces 6\n1 ", "Surfaces 6\n3 ", 1);
        let unsupported = RemusIo::try_import_brep_impl(curved.as_bytes(), None, None).unwrap();
        assert!(!unsupported.supported());
        assert!(unsupported.solids().is_empty());
        assert!(unsupported.unsupported_reason().is_some());
        assert!(RemusIo::import_brep_impl(curved.as_bytes(), None, None).is_err());

        for flags in ["0 1 0", "1 0 0", "1 1 1"] {
            let unqualified = input.replacen("1e-07 1 1 0", &format!("1e-07 {flags}"), 1);
            assert_ne!(input, unqualified);
            let result = RemusIo::try_import_brep_impl(unqualified.as_bytes(), None, None).unwrap();
            assert!(!result.supported());
            assert!(result.solids().is_empty());
        }
    }

    #[test]
    fn brep_attempt_never_converts_invalid_or_over_budget_input_to_fallback() {
        let input = include_bytes!("../../io/tests/data/brep/freecad-box-v1.brep");
        assert!(matches!(
            RemusIo::try_import_brep_impl(input, Some(1.), None),
            Err(IoWasmError::Io(IoError::LimitExceeded { .. }))
        ));
        assert!(matches!(
            RemusIo::try_import_brep_impl(input, None, Some(10.)),
            Err(IoWasmError::Io(IoError::LimitExceeded { .. }))
        ));
        assert!(matches!(
            RemusIo::try_import_brep_impl(input, Some(f64::NAN), None),
            Err(IoWasmError::InvalidInput { .. })
        ));
        assert!(RemusIo::try_import_brep_impl(&[0xff], None, None).is_err());
        assert!(matches!(
            RemusIo::try_import_brep_impl(&input[..input.len() / 2], None, None),
            Err(IoWasmError::Io(IoError::ParseError { .. }))
        ));

        let text = std::str::from_utf8(input).unwrap();
        let invalid = text.replacen(
            "Curve2ds 24\n1 0.00000000000000000",
            "Curve2ds 24\n1 2.00000000000000000",
            1,
        );
        assert_ne!(text, invalid);
        assert!(matches!(
            RemusIo::try_import_brep_impl(invalid.as_bytes(), None, None),
            Err(IoWasmError::Io(IoError::ParseError { .. }))
        ));

        let inverted = text.replacen("\n+1 1", "\n-1 1", 1);
        assert_ne!(inverted, text);
        assert!(matches!(
            RemusIo::try_import_brep_impl(inverted.as_bytes(), None, None),
            Err(IoWasmError::Io(IoError::InvalidTopology { .. }))
        ));
    }

    fn box_document() -> Vec<u8> {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();
        arena_io::serialize_solids(&topo, &[solid]).unwrap()
    }

    fn volumes(document: &[u8]) -> Vec<f64> {
        let mut topo = Topology::new();
        let solids = arena_io::deserialize_solids(document, &mut topo).unwrap();
        solids
            .into_iter()
            .map(|solid| solid_volume(&topo, solid, 0.1).unwrap())
            .collect()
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
    fn step_bridge_refuses_document_expansion_under_small_input_budget() {
        let mut source = Topology::new();
        let solid = make_box(&mut source, 2.0, 3.0, 4.0).unwrap();
        let shell = source.solid(solid).unwrap().outer_shell();
        let mut roots = vec![solid];
        for _ in 0..15 {
            roots.push(source.add_solid(remus_topology::solid::Solid::new(shell, Vec::new())));
        }
        let document = arena_io::serialize_solids(&source, &roots).unwrap();
        let step = RemusIo::export_step_impl(&document, None).unwrap();
        let input_limit = step.len() as f64;
        // Shared input topology is reconstructed under each body's context;
        // the resulting exact arena document exceeds the encoded STEP budget.
        for result in [
            RemusIo::import_step_impl(&step, Some(input_limit), None).map(|_| ()),
            RemusIo::import_step_bodies_impl(&step, Some(input_limit), None).map(|_| ()),
            RemusIo::import_step_with_report_impl(&step, Some(input_limit), None).map(|_| ()),
            RemusIo::import_step_with_validation_impl(&step, None, Some(input_limit), None)
                .map(|_| ()),
        ] {
            assert!(
                matches!(
                    result,
                    Err(IoWasmError::Io(IoError::LimitExceeded {
                        resource: "arena document bytes",
                        ..
                    }))
                ),
                "{result:?}"
            );
        }
    }

    #[test]
    fn step_round_trip_through_arena_documents_is_exact() {
        let step = RemusIo::export_step_impl(&box_document(), None).unwrap();
        assert!(String::from_utf8_lossy(&step).contains("MANIFOLD_SOLID_BREP"));

        let restored = RemusIo::import_step_impl(&step, None, None).unwrap();
        let volumes = volumes(&restored);
        assert_eq!(volumes.len(), 1);
        assert!((volumes[0] - 24.0).abs() < 1e-9, "volume {}", volumes[0]);
    }

    #[test]
    fn conical_step_pcurves_cross_the_arena_document_bridge() {
        let input = include_bytes!("../../io/tests/data/iso_cone_lower_nappe.step");
        let imported = RemusIo::import_step_with_report_impl(input, None, None).unwrap();
        let report: serde_json::Value = serde_json::from_str(&imported.report()).unwrap();
        assert_eq!(report["solidCount"], 1);
        assert_eq!(report["diagnostics"], serde_json::json!([]));
        let exported = RemusIo::export_step_impl(&imported.solids(), None).unwrap();
        assert_eq!(
            String::from_utf8_lossy(&exported)
                .matches(" = PCURVE(")
                .count(),
            3
        );
        let restored = RemusIo::import_step_impl(&exported, None, None).unwrap();
        let volumes = volumes(&restored);
        assert_eq!(volumes.len(), 1);
        assert!((volumes[0] - 16.0 * std::f64::consts::PI).abs() < 1e-6);
    }

    #[test]
    fn step_options_and_validation_flow_through_the_report() {
        let step = RemusIo::export_step_impl(
            &box_document(),
            Some(r#"{"productName":"Custom part","validationProperties":true}"#),
        )
        .unwrap();
        let text = String::from_utf8(step.clone()).unwrap();
        assert!(text.contains("PRODUCT('Custom part', 'Custom part'"));

        let result = RemusIo::import_step_with_validation_impl(&step, None, None, None).unwrap();
        let report: serde_json::Value = serde_json::from_str(&result.report()).unwrap();
        assert_eq!(report["solidCount"], 1);
        assert_eq!(report["sheetCount"], 0);
        assert!(report["diagnostics"].as_array().unwrap().is_empty());
        assert!(
            (report["validation"][0]["declared"]["volume"]
                .as_f64()
                .unwrap()
                - 24.0)
                .abs()
                < 1e-9
        );
        assert!(result.sheets().is_empty());
        assert_eq!(volumes(&result.solids()), vec![24.0]);

        let plain = RemusIo::import_step_with_report_impl(&step, None, None).unwrap();
        let report: serde_json::Value = serde_json::from_str(&plain.report()).unwrap();
        assert!(report.get("validation").is_none());
    }

    #[test]
    fn sheet_documents_export_and_come_back_as_sheets() {
        let mut topo = Topology::new();
        let face = remus_topology::builder::make_rectangle_face(&mut topo, 2.0, 1.0, 1e-7).unwrap();
        let sheet = remus_operations::sew::make_sheet_body(&mut topo, &[face]).unwrap();
        let document = arena_io::serialize_sheets(&topo, &[sheet]).unwrap();

        let step = RemusIo::export_step_impl(&document, None).unwrap();
        assert!(String::from_utf8_lossy(&step).contains("SHELL_BASED_SURFACE_MODEL("));

        let result = RemusIo::import_step_bodies_impl(&step, None, None).unwrap();
        assert!(result.solids().is_empty());
        let mut restored = Topology::new();
        let sheets = arena_io::deserialize_sheets(&result.sheets(), &mut restored).unwrap();
        assert_eq!(sheets.len(), 1);
        let report: serde_json::Value = serde_json::from_str(&result.report()).unwrap();
        assert_eq!(report["sheetCount"], 1);

        // Mesh writers need solids; a sheet-only document is a typed refusal.
        assert!(matches!(
            RemusIo::export_stl_impl(
                &document,
                0.1,
                None,
                remus_io::stl::writer::StlFormat::Binary
            ),
            Err(IoWasmError::InvalidInput { .. })
        ));
    }

    #[test]
    fn mesh_formats_round_trip_a_box() {
        let document = box_document();
        let stl = RemusIo::export_stl_impl(
            &document,
            0.1,
            None,
            remus_io::stl::writer::StlFormat::Binary,
        )
        .unwrap();
        assert_eq!(
            volumes(&RemusIo::import_stl_impl(&stl, None, None).unwrap()).len(),
            1
        );
        let ply = RemusIo::export_ply_impl(&document, 0.1).unwrap();
        let restored = volumes(&RemusIo::import_ply_impl(&ply, None, None).unwrap());
        assert!(
            (restored[0] - 24.0).abs() < 1e-6,
            "ply volume {}",
            restored[0]
        );
        let threemf = RemusIo::export_3mf_impl(&document, 0.1).unwrap();
        assert_eq!(&threemf[0..2], b"PK");
        assert_eq!(
            volumes(&RemusIo::import_3mf_impl(&threemf, None, None).unwrap()).len(),
            1
        );
        let glb = RemusIo::export_glb_impl(&document, 0.1).unwrap();
        assert_eq!(&glb[0..4], b"glTF");
        assert_eq!(
            volumes(&RemusIo::import_glb_impl(&glb, None, None).unwrap()).len(),
            1
        );
        let obj = RemusIo::export_obj_impl(&document, 0.1).unwrap();
        assert_eq!(
            volumes(&RemusIo::import_obj_impl(&obj, None, None).unwrap()).len(),
            1
        );
        let iges = RemusIo::export_iges_impl(&document).unwrap();
        assert!(!iges.is_empty());
    }

    /// The Rust STL writers keep the two-argument signatures callers compile
    /// against; the optional angle is a separate method.
    #[test]
    fn rust_stl_writers_keep_their_signatures() {
        type TwoArguments = fn(&RemusIo, &[u8], f64) -> Result<Vec<u8>, JsError>;
        type WithAngle = fn(&RemusIo, &[u8], f64, Option<f64>) -> Result<Vec<u8>, JsError>;
        let plain: [TwoArguments; 2] = [RemusIo::export_stl, RemusIo::export_stl_ascii];
        let with_angle: [WithAngle; 2] = [
            RemusIo::export_stl_with_tolerance,
            RemusIo::export_stl_ascii_with_tolerance,
        ];
        let io = RemusIo::new();
        let document = box_document();
        for (two, three) in plain.into_iter().zip(with_angle) {
            let bytes = two(&io, &document, 0.1).ok();
            assert!(bytes.as_ref().is_some_and(|b| !b.is_empty()));
            assert_eq!(bytes, three(&io, &document, 0.1, None).ok());
        }
    }

    #[test]
    fn invalid_arguments_are_typed_refusals() {
        assert!(matches!(
            RemusIo::export_stl_impl(&[], 0.1, None, remus_io::stl::writer::StlFormat::Binary),
            Err(IoWasmError::InvalidInput { .. })
        ));
        assert!(matches!(
            RemusIo::export_stl_impl(
                &box_document(),
                0.0,
                None,
                remus_io::stl::writer::StlFormat::Binary
            ),
            Err(IoWasmError::InvalidInput { .. })
        ));
        for angle in [0.0, -0.1, f64::NAN, f64::INFINITY, 1.6, 1e9] {
            assert!(matches!(
                RemusIo::export_stl_impl(
                    &box_document(),
                    0.1,
                    Some(angle),
                    remus_io::stl::writer::StlFormat::Binary
                ),
                Err(IoWasmError::InvalidInput { .. })
            ));
        }
        assert!(matches!(
            RemusIo::import_indexed_mesh_impl(&[0.0, 0.0], &[0, 1, 2]),
            Err(IoWasmError::InvalidInput { .. })
        ));
        assert!(matches!(
            RemusIo::import_step_impl(b"not step", Some(4.0), None),
            Err(IoWasmError::Io(IoError::LimitExceeded { .. }))
        ));
        assert!(matches!(
            RemusIo::export_step_impl(&box_document(), Some("{bad json")),
            Err(IoWasmError::InvalidInput { .. })
        ));
    }

    #[test]
    fn indexed_mesh_becomes_a_solid_document() {
        let positions = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
        let indices = [0, 2, 1, 0, 1, 3, 1, 2, 3, 2, 0, 3];
        let document = RemusIo::import_indexed_mesh_impl(&positions, &indices).unwrap();
        let volumes = volumes(&document);
        assert!((volumes[0] - 1.0 / 6.0).abs() < 1e-9);
    }

    #[test]
    fn mesh_bridge_enforces_generated_entity_and_document_byte_budgets() {
        let mesh = remus_operations::tessellate::TriangleMesh {
            positions: vec![
                remus_math::vec::Point3::new(0.0, 0.0, 0.0),
                remus_math::vec::Point3::new(1.0, 0.0, 0.0),
                remus_math::vec::Point3::new(0.0, 1.0, 0.0),
            ],
            normals: Vec::new(),
            indices: vec![0, 1, 2],
        };
        let entity_limited = ImportLimits {
            max_model_entities: 13,
            ..ImportLimits::default()
        };
        assert!(matches!(
            mesh_solid_document(&mesh, entity_limited),
            Err(IoWasmError::Io(IoError::LimitExceeded {
                resource: "generated arena entities",
                limit: 13,
                actual: 14,
            }))
        ));

        let byte_limited = ImportLimits {
            max_input_bytes: 16,
            max_model_entities: 100,
            ..ImportLimits::default()
        };
        assert!(matches!(
            mesh_solid_document(&mesh, byte_limited),
            Err(IoWasmError::Io(IoError::LimitExceeded {
                resource: "arena document bytes",
                limit: 16,
                actual: 17,
            }))
        ));
    }

    /// Mesh exports must carry only finite, nonzero-area facets: an exact
    /// zero-area record reads back as an open mesh (its two identical
    /// directed edges cancel in a closure count). Regression for the
    /// collapsed-seam facets the Tiny-Fox complete-history replay exposed.
    #[test]
    fn mesh_exports_carry_no_zero_area_facets() {
        let document = box_document();
        let stl = RemusIo::export_stl_impl(
            &document,
            0.05,
            None,
            remus_io::stl::writer::StlFormat::Binary,
        )
        .unwrap();
        let stl_mesh = remus_io::stl::read_stl(&stl).unwrap();
        assert_eq!(stl_mesh.indices.len() % 3, 0);
        for tri in stl_mesh.indices.chunks_exact(3) {
            let a = stl_mesh.positions[tri[0] as usize];
            let b = stl_mesh.positions[tri[1] as usize];
            let c = stl_mesh.positions[tri[2] as usize];
            assert!(
                a != b && b != c && a != c,
                "binary STL export serialized a coincident-vertex facet"
            );
            let cross = (b - a).cross(c - a);
            assert!(
                cross.length_squared() > 0.0 && cross.length_squared().is_finite(),
                "binary STL export serialized a zero-area facet"
            );
        }

        let threemf = RemusIo::export_3mf_impl(&document, 0.05).unwrap();
        let meshes = remus_io::threemf::read_threemf(&threemf).unwrap();
        assert_eq!(meshes.len(), 1);
        for tri in meshes[0].indices.chunks_exact(3) {
            let a = meshes[0].positions[tri[0] as usize];
            let b = meshes[0].positions[tri[1] as usize];
            let c = meshes[0].positions[tri[2] as usize];
            assert!(
                a != b && b != c && a != c,
                "3MF export serialized a coincident-vertex facet"
            );
            let cross = (b - a).cross(c - a);
            assert!(
                cross.length_squared() > 0.0 && cross.length_squared().is_finite(),
                "3MF export serialized a zero-area facet"
            );
        }
        #[allow(clippy::float_cmp)]
        {
            let volume = volumes(&RemusIo::import_3mf_impl(&threemf, None, None).unwrap())[0];
            assert_eq!(
                volume, 24.0,
                "3MF round trip must preserve the exact box volume"
            );
        }
    }

    /// IO-4: an object built only from components imports as one solid; it
    /// used to reach `import_mesh` as an empty mesh and fail the whole file.
    #[test]
    fn component_only_3mf_object_imports() {
        use std::fmt::Write as _;
        use std::io::Write as _;

        let corners = "<vertex x=\"0\" y=\"0\" z=\"0\"/><vertex x=\"1\" y=\"0\" z=\"0\"/>\
            <vertex x=\"1\" y=\"1\" z=\"0\"/><vertex x=\"0\" y=\"1\" z=\"0\"/>\
            <vertex x=\"0\" y=\"0\" z=\"1\"/><vertex x=\"1\" y=\"0\" z=\"1\"/>\
            <vertex x=\"1\" y=\"1\" z=\"1\"/><vertex x=\"0\" y=\"1\" z=\"1\"/>";
        let mut triangles = String::new();
        for [a, b, c] in [
            [0, 2, 1],
            [0, 3, 2],
            [4, 5, 6],
            [4, 6, 7],
            [0, 1, 5],
            [0, 5, 4],
            [2, 3, 7],
            [2, 7, 6],
            [0, 4, 7],
            [0, 7, 3],
            [1, 2, 6],
            [1, 6, 5],
        ] {
            write!(triangles, "<triangle v1=\"{a}\" v2=\"{b}\" v3=\"{c}\"/>").unwrap();
        }
        let xml = format!(
            "<model unit=\"millimeter\"><resources>\
             <object id=\"1\"><mesh><vertices>{corners}</vertices>\
             <triangles>{triangles}</triangles></mesh></object>\
             <object id=\"2\"><components>\
             <component objectid=\"1\" transform=\"1 0 0 0 1 0 0 0 1 5 0 0\"/>\
             <component objectid=\"1\" transform=\"2 0 0 0 2 0 0 0 2 -5 0 0\"/>\
             </components></object></resources>\
             <build><item objectid=\"2\"/></build></model>"
        );
        let mut zip = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
        zip.start_file("3D/3dmodel.model", zip::write::SimpleFileOptions::default())
            .unwrap();
        zip.write_all(xml.as_bytes()).unwrap();
        let data = zip.finish().unwrap().into_inner();

        let restored = volumes(&RemusIo::import_3mf_impl(&data, None, None).unwrap());
        assert_eq!(restored.len(), 1, "one top-level object");
        // A unit cube plus a cube scaled by two.
        assert!((restored[0] - 9.0).abs() < 1e-9, "volume {}", restored[0]);
    }
}
