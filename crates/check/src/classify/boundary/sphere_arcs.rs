//! Trim membership of a point on a sphere face bounded by circular arcs that
//! lie on the sphere, whatever the number of supporting circles (RFC 0008 F2).
//!
//! The cap, great-circle and two-plane paths each take a restricted family; a
//! patch cut by three or more circles, which need not be convex (a sphere
//! protruding through several faces of a box), fell through to a chorded 3D
//! polygon projected onto one plane, which does not bound a strongly curved
//! patch.
//!
//! The face lies on one side of every one of its loops: the left for boolean
//! results, the right for some analytic shortcuts (the box-sphere octant),
//! since no rule fixes a winding. A consistently oriented shell has one side
//! throughout, so the side is measured exactly on a planar face sharing an
//! edge, where the loop's Newell normal against the plane normal gives it.
//! With no planar neighbour any planar face of the same shell tells it. A
//! shell with none (a cluster of balls, a lens of two) is read on the left,
//! the side every producer winds: its loops alone fit either side, and the
//! chorded polygon it fell to put points of strongly curved patches on the
//! wrong one. A face of no shell declines.
//!
//! Sides are read the way the shell validator reads orientation: a reversed
//! face traverses each loop edge the other way and turns its normal over, and
//! the two flips cancel. So the side a face lies on is the same on its stored
//! loop looking down its stored surface normal (the outward sphere normal, a
//! plane's stored normal) whether or not it is reversed. Reading the
//! neighbour's loop against its effective normal and flipping the sphere's
//! side for a reversed face, as this did first, turned the side over whenever
//! exactly one of the two faces was reversed: every patch of a sphere cut out
//! of a box read inside out, and a point in the cut-away ball read as
//! material (remus#2305).
//!
//! From the query point, walk a great circle and find the first boundary arc
//! it crosses: the point is inside exactly when the walk leaves the face
//! there. Every crossing is a closed-form circle-circle event on the sphere,
//! so no chord approximates the boundary. A walk that meets a vertex, touches
//! an arc tangentially or starts on the boundary proves nothing and the next
//! direction is tried; when every direction fails the test declines and the
//! caller keeps its previous path.

use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::sphere_trim::SphereTrim;
use remus_topology::wire::WireId;

use crate::CheckError;

#[derive(Debug, Clone)]
pub(super) struct SphereArcTrim(SphereTrim);

impl SphereArcTrim {
    pub(super) fn build(
        topo: &Topology,
        face_id: FaceId,
        sphere: &SphericalSurface,
    ) -> Result<Option<Self>, CheckError> {
        let face = topo.face(face_id)?;
        // Only look for a neighbouring plane after qualifying every arc.
        let Some(trim) = SphereTrim::build(topo, face, sphere, true)? else {
            return Ok(None);
        };
        let mut edges = Vec::new();
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            edges.extend(
                topo.wire(wire)?
                    .edges()
                    .iter()
                    .map(remus_topology::OrientedEdge::edge),
            );
        }
        let Some(left) = shell_winds_left(topo, face_id, &edges)? else {
            return Ok(None);
        };
        Ok(Some(Self(trim.with_shell_side(left))))
    }

    pub(super) fn contains(&self, point: Point3) -> Option<bool> {
        self.0.contains(point)
    }
}

/// Whether faces around `face_id` lie left of their stored loops looking down
/// their stored surface normals, read off the first planar face that shares
/// one of `edges`: its stored loop's Newell normal points along its stored
/// plane normal exactly when an outer loop winds the face on its left (an
/// inner loop the other way). The stored normal, not the effective one: a
/// reversed plane traverses its loop the other way too (see the module
/// documentation). With no such face, read off any planar face of the shell,
/// and on the left in a shell without one; `None` for a face of no shell.
fn shell_winds_left(
    topo: &Topology,
    face_id: FaceId,
    edges: &[EdgeId],
) -> Result<Option<bool>, CheckError> {
    for (other, face) in topo.faces().iter() {
        if other == face_id {
            continue;
        }
        let FaceSurface::Plane { normal, .. } = face.surface() else {
            continue;
        };
        for (k, wire) in std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .enumerate()
        {
            if topo
                .wire(wire)?
                .edges()
                .iter()
                .any(|oriented| edges.contains(&oriented.edge()))
                && let Some(left) = planar_loop_side(topo, wire, k == 0, *normal)?
            {
                return Ok(Some(left));
            }
        }
    }
    let Some((_, shell)) = topo
        .shells()
        .iter()
        .find(|(_, shell)| shell.faces().contains(&face_id))
    else {
        return Ok(None);
    };
    for &other in shell.faces() {
        let face = topo.face(other)?;
        let FaceSurface::Plane { normal, .. } = face.surface() else {
            continue;
        };
        for (k, wire) in std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .enumerate()
        {
            if let Some(left) = planar_loop_side(topo, wire, k == 0, *normal)? {
                return Ok(Some(left));
            }
        }
    }
    Ok(Some(true))
}

/// Whether a planar face lies left of one of its loops looking down its
/// stored `normal`; `None` for a loop with no extent.
fn planar_loop_side(
    topo: &Topology,
    wire: WireId,
    outer: bool,
    normal: Vec3,
) -> Result<Option<bool>, CheckError> {
    let along = crate::util::polygon_normal(&crate::util::wire_polygon(topo, wire)?).dot(normal);
    // A degenerate loop's Newell normal is a placeholder.
    Ok((along.abs() >= 0.5).then_some((along > 0.0) == outer))
}
