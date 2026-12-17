//! Edge carriers the exchange formats cannot state exactly.
//!
//! An exact perpendicular cylinder section
//! ([`EdgeCurve::PerpendicularCylinderSection`]) is a quartic space curve.
//! STEP AP203/AP214, IGES and the current arena and snapshot formats have no
//! entity that names it exactly, and every ordinary writer refuses it rather
//! than approximating it. The refusal comes from one scan of the export's
//! roots, run before any output is produced, so a refused export returns no
//! partial file.
//!
//! The opt-in compatibility STEP export and the arena and snapshot encodings
//! that do carry the carrier are separate entry points; this module only
//! decides whether the strict writers may proceed.

use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{face_edges, solid_faces};
use remus_topology::shell::ShellId;
use remus_topology::solid::SolidId;

use crate::IoError;

/// The first edge, in root and face order, that a strict writer cannot state
/// exactly.
///
/// That is a perpendicular cylinder section edge. `None` when every edge of
/// the solids (outer and cavity shells) and sheets has an exact encoding.
///
/// # Errors
///
/// Returns [`IoError::Topology`] when a root, face or edge handle is stale.
pub fn first_perpendicular_section_edge(
    topo: &Topology,
    solids: &[SolidId],
    sheets: &[ShellId],
) -> Result<Option<EdgeId>, IoError> {
    let mut faces = Vec::new();
    for &solid in solids {
        faces.extend(solid_faces(topo, solid)?);
    }
    for &sheet in sheets {
        faces.extend_from_slice(topo.shell(sheet)?.faces());
    }
    for face in faces {
        for edge in face_edges(topo, face)? {
            match topo.edge(edge)?.curve() {
                EdgeCurve::PerpendicularCylinderSection(_) => return Ok(Some(edge)),
                EdgeCurve::Line
                | EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::NurbsCurve(_) => {}
            }
        }
    }
    Ok(None)
}

/// Refuse an export to `format` holding a perpendicular cylinder section
/// edge, before anything is written.
///
/// # Errors
///
/// [`IoError::UnsupportedEdgeCurve`] naming the first such edge, or
/// [`IoError::Topology`] for a stale handle.
#[cfg(feature = "formats")]
pub(crate) fn refuse_perpendicular_section_edges(
    topo: &Topology,
    solids: &[SolidId],
    sheets: &[ShellId],
    format: &'static str,
) -> Result<(), IoError> {
    match first_perpendicular_section_edge(topo, solids, sheets)? {
        Some(edge) => Err(perpendicular_section_refusal(format, edge.index())),
        None => Ok(()),
    }
}

/// The typed refusal for a perpendicular cylinder section edge in `format`.
pub(crate) const fn perpendicular_section_refusal(format: &'static str, edge: usize) -> IoError {
    IoError::UnsupportedEdgeCurve {
        format,
        curve: "perpendicular_cylinder_section",
        edge,
    }
}
