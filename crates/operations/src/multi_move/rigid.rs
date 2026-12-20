//! A placement acts on supports. The boundary is their new intersection.

mod bore;
mod planar;

use remus_math::mat::Mat4;
use remus_math::vec::Vec3;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use crate::OperationsError;

fn unsupported(reason: &str) -> OperationsError {
    OperationsError::Unsupported {
        operation: "move_faces_rigid",
        reason: reason.into(),
    }
}

fn invalid(reason: &str) -> OperationsError {
    OperationsError::InvalidInput {
        reason: reason.into(),
    }
}

fn rotate(m: &Mat4, v: Vec3) -> Vec3 {
    let component = |[x, y, z, _]: [f64; 4]| Vec3::new(x, y, z).dot(v);
    Vec3::new(component(m.0[0]), component(m.0[1]), component(m.0[2]))
}

fn translation(m: &Mat4) -> Vec3 {
    Vec3::new(m.0[0][3], m.0[1][3], m.0[2][3])
}

// In a change of orthonormal basis a translation may arrive with
// R·Rᵀ instead of I. A symmetric matrix this close to I has polar
// rotation I. An explicitly computed inverse may leave up to one unit
// roundoff of skew. Check the effect of all residuals on the actual
// solid before replacing the matrix with a pure translation.
fn translation_form(
    topo: &Topology,
    faces: &[FaceId],
    placement: &Mat4,
) -> Result<Option<Mat4>, OperationsError> {
    let delta = translation(placement);
    let shift = Mat4::translation(delta.x(), delta.y(), delta.z());
    if placement.0[..3] == shift.0[..3] {
        return Ok(Some(shift));
    }
    let mut error = 0.0_f64;
    for i in 0..3 {
        for j in 0..3 {
            if (placement.0[i][j] - placement.0[j][i]).abs() > f64::EPSILON {
                return Ok(None);
            }
            error = error.max((placement.0[i][j] - shift.0[i][j]).abs());
        }
    }
    if error > 16. * f64::EPSILON {
        return Ok(None);
    }
    // Three products per component and three components give an
    // Euclidean displacement bound of 3√3 times error times extent.
    // Round that factor up and reserve half the linear budget.
    for &id in faces {
        let face = topo.face(id)?;
        // A plane reaches each coordinate extremum on its boundary.
        // On a cylinder the axial extrema are there too. At an
        // intermediate height allow a full diameter of radial motion
        // from the segment joining the two axial extrema.
        let extra = match face.surface() {
            FaceSurface::Plane { .. } => 0.,
            FaceSurface::Cylinder(c) => 2. * c.radius(),
            FaceSurface::Nurbs(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Cone(_) => return Err(unsupported("unbounded translation residual")),
        };
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wire)?.edges() {
                let bound = remus_check::distance::face_bounds::edge_span_bound(topo, oe.edge())?;
                if !bound.is_prunable() {
                    return Err(unsupported("unbounded translation residual"));
                }
                for p in [bound.aabb().min, bound.aabb().max] {
                    let extent = extra + p.x().abs().max(p.y().abs()).max(p.z().abs());
                    if !extent.is_finite()
                        || 12. * error * extent > remus_math::tolerance::Tolerance::new().linear
                    {
                        return Err(unsupported("basis residual exceeds translation precision"));
                    }
                }
            }
        }
    }
    Ok(Some(shift))
}

/// Move selected supports by the world-space proper rigid map `p ↦ R p + t`.
///
/// Translates planar supports together on a straight-edged, three-faces-per-
/// corner shell, or turns a single plane on a convex such shell. Tangential
/// translation leaves a plane in place. A lateral translation of a circular
/// through-hole moves its whole cylindrical wall, including seam splits, on
/// stock with two caps normal to the bore and clear planar sides.
///
/// Returns a new solid, leaving the source intact.
///
/// # Errors
///
/// Refuses invalid placements or selections, unsupported geometry, changes
/// of incidence and moves whose clearance cannot be established. A refusal
/// leaves the live topology unchanged.
pub fn move_faces_rigid(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    placement: &Mat4,
) -> Result<SolidId, OperationsError> {
    if faces.is_empty() || faces.len() > remus_offset::MAX_MULTI_MOVE_FACES {
        return Err(invalid(
            "expected a nonempty selection within the multi-face limit",
        ));
    }
    crate::transform::reject_degenerate_transform(placement)?;
    let det = crate::transform::linear_determinant(placement);
    // Similarity permits uniform scaling. Check the three unit lengths
    // at the same arithmetic precision as the similarity test. A model
    // angular tolerance would admit measurable dilation on tall parts.
    let unit_columns = (0..3).all(|j| {
        let m = &placement.0;
        (Vec3::new(m[0][j], m[1][j], m[2][j]).length() - 1.).abs() <= 16. * f64::EPSILON
    });
    if !unit_columns || !crate::transform::is_similarity(placement) || !det.is_finite() || det <= 0.
    {
        return Err(invalid("expected a finite proper rigid placement"));
    }
    let all = solid_faces(topo, solid)?;
    for (i, id) in faces.iter().enumerate() {
        if !all.contains(id) || faces[..i].contains(id) {
            return Err(invalid("select distinct faces of the supplied solid"));
        }
    }
    if !topo.solid(solid)?.inner_shells().is_empty() {
        return Err(unsupported("cannot certify clearance to cavity shells"));
    }
    let shift = translation_form(topo, &all, placement)?;
    let translating = shift.is_some();
    let placement = shift.as_ref().unwrap_or(placement);
    remus_topology::transaction::run_transacted(topo, |topo| {
        let copy = crate::copy::copy_solid_with_entity_map(topo, solid)?;
        let selected = faces
            .iter()
            .map(|id| {
                copy.face_map
                    .get(&id.index())
                    .copied()
                    .ok_or_else(|| unsupported("missing copied face"))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let all = solid_faces(topo, copy.solid)?;
        if matches!(topo.face(selected[0])?.surface(), FaceSurface::Cylinder(_)) {
            if !translating {
                return Err(unsupported("a bore needs a lateral translation"));
            }
            bore::relocate(topo, &all, &selected, placement)?;
        } else {
            planar::retrim(topo, copy.solid, &all, &selected, placement, translating)?;
        }
        if !crate::validate::validate_solid(topo, copy.solid)?.is_valid() {
            return Err(unsupported("the re-trimmed shell failed strict validation"));
        }
        Ok(copy.solid)
    })
}

// The old parameter curves of a re-trimmed plane no longer describe its
// edge uses. Plane charts can always project the new analytic edges.
fn clear_plane_trims(topo: &mut Topology, face: FaceId) -> Result<(), OperationsError> {
    let uses: Vec<_> = topo
        .pcurves_for_face(face)
        .into_iter()
        .map(|(edge, forward, _)| (edge, forward))
        .collect();
    for (edge, forward) in uses {
        topo.remove_pcurve_oriented(edge, face, forward)?;
    }
    Ok(())
}
