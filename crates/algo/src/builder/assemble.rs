// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Assemble selected faces into shells and solids.
//!
//! Delegates to [`builder_solid::build_solid`] for 4-phase
//! shell assembly with edge connectivity, dihedral angle selection,
//! and Growth/Hole classification.

use remus_topology::Topology;
use remus_topology::solid::SolidId;

use crate::bop::SelectedFace;
use crate::error::AlgoError;

pub use super::builder_solid::CapPlane;

/// Assemble selected faces into a solid.
///
/// Delegates to [`builder_solid::build_solid`], which implements the
/// BuilderSolid assembly:
/// 1. Build shells via edge-connectivity flood-fill (with dihedral
///    angle selection at non-manifold edges)
/// 2. Classify shells as Growth/Hole via signed volume
/// 3. Assemble into Solid with inner shells
///
/// Note: Phase 1 (free-edge removal) is currently disabled pending
/// full edge-identity sharing via CommonBlocks.
///
/// # Errors
///
/// Returns `AlgoError::AssemblyFailed` if no faces are selected or
/// shell construction fails.
pub fn assemble_solid(
    topo: &mut Topology,
    selected: &[SelectedFace],
    cap_planes: &[CapPlane],
    lineage: &mut super::split_types::EdgeLineageLog,
) -> Result<SolidId, AlgoError> {
    super::builder_solid::build_solid(topo, selected, cap_planes, lineage)
}

/// Like [`assemble_solid`], but also returns each result face's input-source
/// provenance (store-local face IDs). See
/// [`builder_solid::build_solid_with_origins`](super::builder_solid::build_solid_with_origins).
///
/// # Errors
///
/// Returns `AlgoError::AssemblyFailed` if no faces are selected or shell
/// construction fails.
pub fn assemble_solid_with_origins(
    topo: &mut Topology,
    selected: &[SelectedFace],
    cap_planes: &[CapPlane],
    lineage: &mut super::split_types::EdgeLineageLog,
) -> Result<(SolidId, super::FaceProvenance), AlgoError> {
    super::builder_solid::build_solid_with_origins(topo, selected, cap_planes, lineage)
}

/// Assemble every disconnected growth region as its own solid and return
/// provenance total over all regions.
///
/// # Errors
///
/// Returns `AlgoError::AssemblyFailed` if no region can be assembled or a
/// cavity cannot be assigned to one region deterministically.
pub fn assemble_solids_with_origins(
    topo: &mut Topology,
    selected: &[SelectedFace],
    cap_planes: &[CapPlane],
    lineage: &mut super::split_types::EdgeLineageLog,
) -> Result<(Vec<SolidId>, super::FaceProvenance), AlgoError> {
    super::builder_solid::build_solids_with_origins(topo, selected, cap_planes, lineage)
}
