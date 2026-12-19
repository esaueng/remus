//! Normalization of imported solids for editing: NURBS faces and edges that
//! are elementary carriers rewritten as those carriers (imported feature
//! editing, Layer 1).
//!
//! Plain viewing imports leave the bodies as the file describes them; an
//! editable import ([`read_step_structure_for_editing`]) runs the
//! normalization by default, because every recognition and edit path reads
//! exact carriers.

use remus_operations::heal::{DeviationBound, NormalizeOptions};
use remus_topology::Topology;
use remus_topology::solid::SolidId;

use super::reader::StepImportDiagnostic;
use super::reader::structure::{StepStructureReadResult, read_step_structure_with_limits};
use crate::IoError;
use crate::limits::ImportLimits;

/// Options of an editable STEP import, read from JSON as
/// `{"normalize": bool}` (absent fields keep their defaults, unknown fields
/// are refused).
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(default, deny_unknown_fields, rename_all = "camelCase")]
pub struct StepEditOptions {
    /// Rewrite the NURBS faces and edges of every solid that are elementary
    /// carriers as those carriers ([`normalize_step_solids`]). On by default.
    pub normalize: bool,
}

impl Default for StepEditOptions {
    fn default() -> Self {
        Self { normalize: true }
    }
}

/// Normalizes each solid to elementary carriers, each all or nothing.
///
/// Each solid runs at the default tolerance (`max(1e-6, 1e-5 · size)` of
/// that solid). One diagnostic per solid that changed or refused, none for
/// a solid with nothing to rewrite. A refused solid is rolled back and left
/// as read.
pub fn normalize_step_solids(topo: &mut Topology, solids: &[SolidId]) -> Vec<StepImportDiagnostic> {
    let mut diagnostics = Vec::new();
    for (solid_index, &solid) in solids.iter().enumerate() {
        match remus_operations::heal::normalize_to_elementary(
            topo,
            solid,
            NormalizeOptions::default(),
        ) {
            Ok(report) if report.converted() > 0 => {
                diagnostics.push(StepImportDiagnostic::ElementaryNormalized {
                    solid_index,
                    faces: report.faces.len(),
                    sampled_faces: report
                        .faces
                        .iter()
                        .filter(|face| matches!(face.bound, DeviationBound::Sampled(_)))
                        .count(),
                    edges: report.edges.len(),
                    edge_tolerances_raised: report.tolerances_raised,
                    max_deviation_mm: report.max_deviation(),
                    tolerance_mm: report.tolerance,
                });
            }
            Ok(_) => {}
            Err(error) => diagnostics.push(StepImportDiagnostic::ElementaryNormalizationRefused {
                solid_index,
                reason: error.to_string(),
            }),
        }
    }
    diagnostics
}

/// [`read_step_structure_with_limits`] for editing.
///
/// The same solids, product structure and presentation, with every solid
/// normalized to elementary carriers when `options.normalize` is set, and
/// the normalization's diagnostics appended to the import's.
///
/// # Errors
///
/// Returns [`IoError`] when the STEP data is invalid or exceeds a resource
/// limit. A normalization that is refused is a diagnostic, never an error.
pub fn read_step_structure_for_editing(
    input: &str,
    topo: &mut Topology,
    limits: ImportLimits,
    options: StepEditOptions,
) -> Result<StepStructureReadResult, IoError> {
    let mut result = read_step_structure_with_limits(input, topo, limits)?;
    if options.normalize {
        let diagnostics = normalize_step_solids(topo, &result.solids);
        result.diagnostics.extend(diagnostics);
    }
    Ok(result)
}
