//! Regularized intersection for the material query.

use super::{BooleanOp, boolean};
use crate::OperationsError;
use crate::copy::copy_solid_between;
use crate::distance::direct_interference;
use crate::measure::qualified_face_integral_volume;
use remus_topology::{SolidId, Topology};

#[cfg(test)]
mod tests;

/// Shared volume and minimum material gap, in that order (native only).
///
/// Inputs must be valid, oriented, closed solids. Contact alone returns
/// `(0, 0)`. For straight-edged polyhedra at zero boundary distance, a
/// separating coordinate plane or a plane through three stored vertices
/// certifies contact. The latter uses exact orientation signs. For larger
/// bodies the additional search tries at most eight vertices per body,
/// checking each candidate plane against all vertices.
/// Rounding a rotated placement can leave a thin overlap. Without a
/// separation proof the operation attempts an exact intersection. When that
/// is empty and the certified material distance is positive, the operands
/// are apart and that distance is the gap. An empty intersection at zero
/// distance is no proof of contact (the boolean reads material thinner than
/// its tolerance as empty), so it returns an error, as does an uncertified
/// distance. A solid contained in material contributes its entire volume.
/// Inside a void, clearance is measured to the nearest material boundary.
///
/// Supports straight-edged polyhedra and complete balls. Other intersections
/// require a shared material witness, an exact boolean and qualified face
/// integration, subject to the integrator's quadrature and trim accuracy.
///
/// # Errors
/// Returns an error for invalid handles, unresolved separation, unsupported
/// construction or measurement, or a nonrepresentable result.
pub fn solid_interference(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
) -> Result<(f64, f64), OperationsError> {
    // Keep construction and floating point summation independent of call order.
    let (a, b) = (a.min(b), a.max(b));
    if let Some(reading) = direct_interference(topo, a, b)? {
        return Ok(reading);
    }
    if a == b {
        return measured(topo, a);
    }

    let mut scratch = Topology::new();
    let first = copy_solid_between(topo, &mut scratch, a)?;
    let second = copy_solid_between(topo, &mut scratch, b)?;
    let shared = match boolean(&mut scratch, BooleanOp::Intersect, first, second) {
        Ok(shared) if !scratch.is_empty_solid(shared) => shared,
        Ok(_) | Err(OperationsError::EmptyResult { .. }) => return empty_reading(topo, a, b),
        Err(error) => return Err(error),
    };
    measured(&scratch, shared)
}

/// The reading of a pair whose regularized intersection is empty: no shared
/// volume, and the certified material distance as the gap when it is
/// positive. At zero distance the operands touch or share material too thin
/// for the boolean to keep, which nothing here tells apart, so the pair is
/// refused, as is one whose distance the query cannot certify.
fn empty_reading(topo: &Topology, a: SolidId, b: SolidId) -> Result<(f64, f64), OperationsError> {
    let cause = match crate::distance::material_distance(topo, a, b) {
        Ok(gap) if gap.distance > 0.0 => return Ok((0.0, gap.distance)),
        Ok(_) => "the intersection is empty but the operands meet: contact is not certified".into(),
        Err(error) => format!("the intersection is empty but the gap is not certified: {error}"),
    };
    Err(OperationsError::ExactOnlyUnattainable { cause: Some(cause) })
}

fn measured(topo: &Topology, id: SolidId) -> Result<(f64, f64), OperationsError> {
    let volume = qualified_face_integral_volume(topo, id)?
        .ok_or(OperationsError::ExactOnlyUnattainable { cause: None })?;
    Ok((volume, 0.0))
}
