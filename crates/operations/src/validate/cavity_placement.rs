//! Cavity shells proven to lie outside the material their outer shell bounds.
//!
//! A cavity (inner) shell removes material from the region its solid's outer
//! shell encloses, so every point of it lies in that region's closure. A
//! cavity with a point outside that closure bounds no void of the solid: the
//! shells together describe no valid solid (a `BREP_WITH_VOIDS` whose void
//! lies beside its box reads as a box of volume zero). Every count, closure
//! and orientation check passes such a body, since each shell is sound alone.
//!
//! The reading proves, never samples. The outer shell's region lies inside
//! the box of its boundary, and that box is taken as the union of certain
//! face bounds ([`remus_check::distance::face_bounds::face_bound`]: planes by
//! their edges' exact spans, spheres and tori by their carriers, NURBS by
//! their control hulls). A face it cannot bound certainly (a cylinder or cone,
//! whose patch can reach past its edges) leaves the solid unread. A cavity is
//! then reported only where one of its vertices, a point on the cavity within
//! the vertex's tolerance, lies farther outside that box than every stated
//! tolerance of the outer shell, the vertex's own, the linear tolerance and
//! the rounding of the coordinates allow. A cavity inside the box but outside the material
//! (in a notch of an L-shaped part) is left unread.

use remus_check::distance::face_bounds::face_bound;
use remus_math::aabb::Aabb3;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::face::FaceId;
use remus_topology::shell::ShellId;
use remus_topology::solid::SolidId;

/// A cavity shell proven to reach outside its solid's outer shell.
#[derive(Debug, Clone, Copy)]
pub(super) struct CavityOutside {
    /// The cavity shell.
    pub(super) shell: ShellId,
    /// A cavity vertex outside the outer shell's region.
    pub(super) point: Point3,
    /// How far that point lies outside the outer shell's certain box.
    pub(super) gap: f64,
    /// The margin the gap passed.
    pub(super) margin: f64,
}

/// Every cavity shell of `solid` proven to reach outside its outer shell.
///
/// Empty when the solid has no cavity shell or when the outer shell has a face
/// with no certain bound.
pub(super) fn cavities_outside(
    topo: &Topology,
    solid: SolidId,
    linear: f64,
) -> Result<Vec<CavityOutside>, crate::OperationsError> {
    let solid_data = topo.solid(solid)?;
    if solid_data.inner_shells().is_empty() {
        return Ok(Vec::new());
    }
    let outer_faces = topo.shell(solid_data.outer_shell())?.faces();
    let Some(outer_box) = certain_box(topo, outer_faces)? else {
        return Ok(Vec::new());
    };
    let outer_slack = linear + max_stated_tolerance(topo, outer_faces)?;

    let mut found = Vec::new();
    for &shell in solid_data.inner_shells() {
        let faces = topo.shell(shell)?.faces();
        let mut vertices = Vec::new();
        for &face_id in faces {
            let face = topo.face(face_id)?;
            for wire_id in
                std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                for oe in topo.wire(wire_id)?.edges() {
                    let edge = topo.edge(oe.edge())?;
                    vertices.push(edge.start());
                    vertices.push(edge.end());
                }
            }
        }

        let mut farthest: Option<CavityOutside> = None;
        for vertex_id in vertices {
            let vertex = topo.vertex(vertex_id)?;
            let point = vertex.point();
            if !finite(point) {
                continue;
            }
            let gap = outer_box.distance_squared_to_point(point).sqrt();
            let margin = outer_slack + vertex.tolerance().max(0.0) + rounding(&outer_box, point);
            if gap > margin && farthest.is_none_or(|f| gap - margin > f.gap - f.margin) {
                farthest = Some(CavityOutside {
                    shell,
                    point,
                    gap,
                    margin,
                });
            }
        }
        found.extend(farthest);
    }
    Ok(found)
}

/// The union of the faces' certain bounds, `None` when any face has none.
fn certain_box(topo: &Topology, faces: &[FaceId]) -> Result<Option<Aabb3>, crate::OperationsError> {
    let mut union: Option<Aabb3> = None;
    for &face in faces {
        let bound = face_bound(topo, face).map_err(|e| crate::OperationsError::InvalidInput {
            reason: e.to_string(),
        })?;
        if !bound.prunable || !finite(bound.aabb.min) || !finite(bound.aabb.max) {
            return Ok(None);
        }
        union = Some(union.map_or(bound.aabb, |u| u.union(bound.aabb)));
    }
    Ok(union)
}

/// The largest tolerance an edge or vertex of the faces states.
fn max_stated_tolerance(topo: &Topology, faces: &[FaceId]) -> Result<f64, crate::OperationsError> {
    let mut largest = 0.0_f64;
    for &face_id in faces {
        let face = topo.face(face_id)?;
        for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
        {
            for oe in topo.wire(wire_id)?.edges() {
                let edge = topo.edge(oe.edge())?;
                if let Some(t) = edge.tolerance() {
                    largest = largest.max(t);
                }
                largest = largest
                    .max(topo.vertex(edge.start())?.tolerance())
                    .max(topo.vertex(edge.end())?.tolerance());
            }
        }
    }
    // A non-finite stated tolerance proves nothing apart.
    Ok(if largest.is_finite() {
        largest
    } else {
        f64::INFINITY
    })
}

/// A bound on the rounding of the boxes and points compared: 64 units in the
/// last place of the largest coordinate involved.
fn rounding(outer: &Aabb3, point: Point3) -> f64 {
    let largest = [outer.min, outer.max, point]
        .iter()
        .flat_map(|p| [p.x().abs(), p.y().abs(), p.z().abs()])
        .fold(0.0_f64, f64::max);
    64.0 * f64::EPSILON * largest
}

fn finite(p: Point3) -> bool {
    p.x().is_finite() && p.y().is_finite() && p.z().is_finite()
}

#[cfg(test)]
mod tests;
