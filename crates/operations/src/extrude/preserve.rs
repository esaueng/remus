//! Planar extrusion without spline recognition or chordal edge splitting.
use super::{
    EdgeCurve, Face, FaceId, FaceSurface, SolidId, SplinePolicy, Tolerance, Topology, Vec3,
    extrude_with_policy,
};
use crate::OperationsError;

/// Extrude a planar profile by `direction * distance`, preserving its spline carriers.
///
/// Like [`super::extrude`], this builds shared cap edges and translated top
/// edges. Each open NURBS span generates a ruled surface using its original
/// knots, poles and weights, even if the span fits a line or circle within
/// recognition tolerance. Supply periodic splines as open pieces, e.g. with
/// [`remus_math::nurbs::decompose::curve_to_bezier_segments`]. A full circle
/// may instead be supplied as a single analytic circle edge.
///
/// # Errors
///
/// Returns the construction errors of [`super::extrude`] or
/// [`OperationsError::Unsupported`] for nonplanar carriers, an offset that
/// does not clear the profile plane, or closed edges other than standalone
/// circles. A refusal leaves the topology unchanged.
pub fn extrude_preserving_curves(
    topo: &mut Topology,
    face: FaceId,
    direction: Vec3,
    distance: f64,
) -> Result<SolidId, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        extrude_with_policy(topo, face, direction, distance, SplinePolicy::Preserve)
            .map(|(solid, _)| solid)
    })
}

pub(super) fn check_profile(
    topo: &Topology,
    face: &Face,
    offset: Vec3,
) -> Result<(), OperationsError> {
    let unsupported = |reason: &str| OperationsError::Unsupported {
        operation: "extrude_preserving_curves",
        reason: reason.into(),
    };
    let FaceSurface::Plane { normal, .. } = face.surface() else {
        return Err(unsupported("profile must be planar"));
    };
    let height = normal.dot(offset);
    if !height.is_finite() || height.abs() <= Tolerance::new().linear {
        return Err(unsupported("sweep must clear the profile plane"));
    }
    // Only a standalone analytic circle has an unsplit wall path on
    // both outer and inner wires. Refuse all other closed edges before
    // the shared builder can enter its chordal split.
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        let edges = topo.wire(wire)?.edges();
        for oe in edges {
            let edge = topo.edge(oe.edge())?;
            if edge.is_closed()
                && !(edges.len() == 1 && matches!(edge.curve(), EdgeCurve::Circle(_)))
            {
                return Err(unsupported(
                    "closed curves must be supplied as open spans or a single circle",
                ));
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests;
