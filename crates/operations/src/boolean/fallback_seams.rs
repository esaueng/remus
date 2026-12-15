//! Operand meshes for the boolean mesh fallback with a ruling of samples
//! where a cylinder wall reaches furthest past a plane of the other operand.
//!
//! A full-turn cylinder wall is meshed as an inscribed prism: its rulings of
//! samples start at the wall's seam and step round it, so between rulings
//! the mesh lies inside the wall by up to the deflection. Where a plane of
//! the other operand runs along the axis within that sagitta of the wall (a
//! cross drill breaking 1e-3 through a puck's floor, #2375), whether the
//! mesh crosses the plane depends on where the seam happens to lie: with a
//! ruling at the wall's extreme the mesh breaks through, as the solid does;
//! turned a little, the mesh stays short of the plane and the fallback's
//! result has the wrong connectivity (a closed tunnel for an open slot).
//!
//! [`tessellate_operand`] meshes an operand as
//! [`crate::tessellate::tessellate_solid_for_boolean`] does, except that a
//! seamed cylinder wall within the deflection of such a plane (and outside
//! the tangency band and the linear tolerance, so a zero-thickness contact
//! keeps the reading `tangent_contact` gives it) is meshed from a private copy whose
//! seam is moved onto the ruling nearest the plane. The seam carries no
//! geometry, so the operand's point set is unchanged; only where its mesh
//! samples the wall is. Operands with no such wall are meshed as before,
//! bit for bit.

use remus_math::aabb::Aabb3;
use remus_math::compact_sort::CompactSort;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use crate::tessellate::TriangleMesh;

use super::tangent_contact::{PARALLEL, TANGENT_BAND};

/// A planar face of the other operand: its unit normal, the signed offset
/// along it, and its box.
struct PlaneFace {
    normal: Vec3,
    offset: f64,
    bounds: Aabb3,
}

/// Mesh `solid` for the mesh fallback against `other` at `deflection`, with
/// a ruling of samples on every seamed cylinder wall where it reaches
/// furthest past (or comes nearest to) a plane of `other` along its axis
/// within the deflection.
pub(super) fn tessellate_operand(
    topo: &Topology,
    solid: SolidId,
    other: SolidId,
    deflection: f64,
    tol: Tolerance,
) -> Result<TriangleMesh, crate::OperationsError> {
    let moves = seam_moves(topo, solid, other, deflection, tol)?;
    if moves.is_empty() {
        return crate::tessellate::tessellate_solid_for_boolean(topo, solid, deflection, 0.0);
    }
    let mut scratch = Topology::new();
    let copied = crate::copy::copy_solid_between_with_entity_map(topo, &mut scratch, solid)?;
    let mut moved = 0usize;
    for (face, toward) in moves {
        let Some(&copy) = copied.face_map.get(&face.index()) else {
            continue;
        };
        if crate::seam_relocation::relocate_seam_toward(&mut scratch, copied.solid, copy, toward)? {
            moved += 1;
        }
    }
    if moved == 0 {
        return crate::tessellate::tessellate_solid_for_boolean(topo, solid, deflection, 0.0);
    }
    log::debug!(
        "mesh fallback: {moved} cylinder seam(s) moved onto the ruling nearest a plane of the \
         other operand"
    );
    crate::tessellate::tessellate_solid_for_boolean(&scratch, copied.solid, deflection, 0.0)
}

/// Each cylinder wall of `solid` lying along a plane of `other` within the
/// deflection, with a point on its ruling nearest that plane (the plane
/// nearest the wall when several qualify).
fn seam_moves(
    topo: &Topology,
    solid: SolidId,
    other: SolidId,
    deflection: f64,
    tol: Tolerance,
) -> Result<Vec<(FaceId, Point3)>, crate::OperationsError> {
    let mut planes = Vec::new();
    for face in remus_topology::explorer::solid_faces(topo, other)? {
        if let FaceSurface::Plane { normal, d } = topo.face(face)?.surface() {
            let length = normal.length();
            if !(length.is_finite() && length > 0.0 && d.is_finite()) {
                continue;
            }
            planes.push(PlaneFace {
                normal: *normal * (1.0 / length),
                offset: d / length,
                bounds: crate::measure::face_bounding_box(topo, face)?,
            });
        }
    }
    let mut moves = Vec::new();
    if planes.is_empty() {
        return Ok(moves);
    }
    for face in remus_topology::explorer::solid_faces(topo, solid)? {
        let FaceSurface::Cylinder(cylinder) = topo.face(face)?.surface() else {
            continue;
        };
        let wall = crate::measure::face_bounding_box(topo, face)?.expanded(deflection);
        let (axis, origin, radius) = (cylinder.axis(), cylinder.origin(), cylinder.radius());
        let mut nearest: Vec<(f64, Point3)> = Vec::new();
        for plane in &planes {
            if axis.dot(plane.normal).abs() > PARALLEL || !wall.intersects(plane.bounds) {
                continue;
            }
            // The axis's signed distance from the plane, and how far the
            // wall's nearest ruling stands off it (negative: through it).
            let along = plane
                .normal
                .dot(Vec3::new(origin.x(), origin.y(), origin.z()))
                - plane.offset;
            let gap = along.abs() - radius;
            // Within the tangency band the contact is zero thickness, which
            // `tangent_contact` reads from the operands; leave its mesh be.
            let band = tol.linear.max(TANGENT_BAND * radius);
            if gap.abs() <= band || gap.abs() > deflection || along == 0.0 {
                continue;
            }
            let toward = origin + plane.normal * (-along.signum() * radius);
            nearest.push((gap.abs(), toward));
        }
        nearest.compact_sort_by(|x, y| x.0.total_cmp(&y.0));
        if let Some(&(_, toward)) = nearest.first() {
            moves.push((face, toward));
        }
    }
    Ok(moves)
}
