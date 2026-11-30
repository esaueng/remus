//! Limit-typed topology changes whose failing support is a blend.
//!
//! The planar face move and the partial-wall resize keep every face they do
//! not edit on its carrier. Two of their refusals are typed `limit` because,
//! read that way, the edit has no topology-preserving result:
//!
//! - a move that turns a straight source edge around (its ends pass each
//!   other, so the faces it bounds fold over), and
//! - a resize after which the wall no longer cuts a plane its side lies on.
//!
//! When the face that folds, or the side plane the wall leaves, is a chamfer
//! or round (a seam chamfer between a block side and a boss wall, a fillet
//! band, a chamfer's end cap), that reading is not the only one: the same
//! part with the blend re-solved at the edited parameters may keep its
//! topology. The kernel cannot build that here, and it has not proved that
//! no result exists, so the refusal is `unproven`, not `limit`. The reason
//! text and code are unchanged.

use remus_math::vec::{Point3, Vec3};
use remus_offset::{OffsetError, RefusalKind};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use crate::OperationsError;
use crate::blend_cluster::recognize_blend_cluster;

/// `error`, retyped `unproven` when it is one of the two limits above
/// ([`OffsetError::limit_assumes_fixed_supports`]) and its named face, or a
/// face of its named edge, is a blend support. Any other error is returned
/// unchanged.
///
/// Reads `solid` as it stands: call it with the source intact.
pub(super) fn unproven_when_blend_support(
    topo: &Topology,
    solid: SolidId,
    error: OperationsError,
) -> OperationsError {
    let OperationsError::Offset(offset) = &error else {
        return error;
    };
    if !offset.limit_assumes_fixed_supports() {
        return error;
    }
    let OperationsError::Offset(OffsetError::TopologyChange {
        face, edge, reason, ..
    }) = error
    else {
        return error;
    };
    let limit = |reason| {
        OperationsError::Offset(OffsetError::TopologyChange {
            kind: RefusalKind::Limit,
            face,
            edge,
            reason,
        })
    };
    let Ok(adjacency) = AdjacencyIndex::build(topo, solid) else {
        return limit(reason);
    };
    let mut candidates: Vec<FaceId> = face.into_iter().collect();
    if let Some(edge) = edge {
        candidates.extend(adjacency.faces_for_edge(edge).iter().copied());
    }
    let blended = candidates
        .iter()
        .any(|&candidate| is_blend_support(topo, solid, &adjacency, candidate));
    if blended {
        OperationsError::Offset(OffsetError::TopologyChange {
            kind: RefusalKind::Unproven,
            face,
            edge,
            reason,
        })
    } else {
        limit(reason)
    }
}

/// Whether `face` is a blend: a recognized band or chamfer stripe, the end
/// cap a recognized stripe was closed with, or a seam chamfer between a
/// plane and a cylinder (which recognition does not read).
fn is_blend_support(
    topo: &Topology,
    solid: SolidId,
    adjacency: &AdjacencyIndex,
    face: FaceId,
) -> bool {
    if recognize_blend_cluster(topo, solid, face).is_ok_and(|cluster| cluster.seed_is_member) {
        return true;
    }
    is_stripe_end_cap(topo, solid, adjacency, face) || is_seam_chamfer(topo, adjacency, face)
}

/// The face's vertex positions.
fn face_points(topo: &Topology, face: FaceId) -> Option<Vec<Point3>> {
    let data = topo.face(face).ok()?;
    let mut points = Vec::new();
    for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
        for oriented in topo.wire(wire).ok()?.edges() {
            let edge = topo.edge(oriented.edge()).ok()?;
            points.push(topo.vertex(edge.start()).ok()?.point());
        }
    }
    Some(points)
}

/// The face's edges, with the faces across each.
fn face_edges<'a>(
    topo: &Topology,
    adjacency: &'a AdjacencyIndex,
    face: FaceId,
) -> Option<Vec<(remus_topology::edge::EdgeId, &'a [FaceId])>> {
    let data = topo.face(face).ok()?;
    let mut edges = Vec::new();
    for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
        for oriented in topo.wire(wire).ok()?.edges() {
            edges.push((oriented.edge(), adjacency.faces_for_edge(oriented.edge())));
        }
    }
    Some(edges)
}

/// A face a recognized blend stripe ends on that is no part of the body
/// beyond the stripe's end: a boundary face of the neighbour's cluster with
/// every vertex within two blend sizes of one predicted sharp vertex (a
/// chamfer closed against a boss wall by a small planar cap).
fn is_stripe_end_cap(
    topo: &Topology,
    solid: SolidId,
    adjacency: &AdjacencyIndex,
    face: FaceId,
) -> bool {
    let Some(points) = face_points(topo, face) else {
        return false;
    };
    let Some(edges) = face_edges(topo, adjacency, face) else {
        return false;
    };
    let mut neighbours: Vec<FaceId> = edges
        .iter()
        .flat_map(|(_, faces)| faces.iter().copied())
        .filter(|&other| other != face)
        .collect();
    neighbours.dedup();
    neighbours.iter().any(|&neighbour| {
        let Ok(cluster) = recognize_blend_cluster(topo, solid, neighbour) else {
            return false;
        };
        if !cluster.seed_is_member || !cluster.boundary_faces.contains(&face) {
            return false;
        }
        let size = cluster
            .members
            .iter()
            .map(|member| member.radius)
            .fold(0.0_f64, f64::max);
        size > 0.0
            && cluster.sharp_vertices.iter().any(|vertex| {
                points
                    .iter()
                    .all(|&point| (point - vertex.point).length() <= 2.0 * size)
            })
    })
}

/// Relative agreement of a seam chamfer's two setbacks.
const SETBACK_TOLERANCE: f64 = 1e-9;
/// How far from square or parallel to the plane it cuts off a seam chamfer's
/// plane must be, as a cosine.
const OBLIQUE_MARGIN: f64 = 1e-6;

/// An equal-distance chamfer of the seam between a cylinder and a plane: a
/// plane strip parallel to the cylinder's axis, oblique to the plane, with
/// one axial line edge on the cylinder and one on the plane along the same
/// stretch of the axis, both within half the radius of the line where the
/// plane meets the cylinder, and set back from that line by one distance:
/// the strip's edge on the plane lies that distance along it, and its edge
/// on the cylinder an arc of that length round it (its chord
/// `2 r sin(d / 2r)`), as the chamfer engine cuts it. A block side left as
/// a narrow strip between its corner and the seam meets its neighbour
/// square, and a sharp oblique side has no reason to share those setbacks.
fn is_seam_chamfer(topo: &Topology, adjacency: &AdjacencyIndex, face: FaceId) -> bool {
    let Ok(data) = topo.face(face) else {
        return false;
    };
    let FaceSurface::Plane { normal, .. } = data.surface() else {
        return false;
    };
    let Ok(normal) = normal.normalize() else {
        return false;
    };
    let Some(edges) = face_edges(topo, adjacency, face) else {
        return false;
    };
    let across = |faces: &[FaceId]| faces.iter().copied().find(|&other| other != face);
    // Axial line edges of the strip, with the face across each.
    let mut on_cylinder = Vec::new();
    let mut on_plane = Vec::new();
    for (edge_id, faces) in &edges {
        let Ok(edge) = topo.edge(*edge_id) else {
            continue;
        };
        if !matches!(edge.curve(), EdgeCurve::Line) {
            continue;
        }
        let (Ok(start), Ok(end)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
            continue;
        };
        let (start, end) = (start.point(), end.point());
        let Some(other) = across(faces) else {
            continue;
        };
        let Ok(other_data) = topo.face(other) else {
            continue;
        };
        match other_data.surface() {
            FaceSurface::Cylinder(cylinder) => on_cylinder.push((start, end, cylinder.clone())),
            FaceSurface::Plane { normal: stored, d } => {
                // The carrier's `d` is stated for its stored normal.
                if let Ok(unit) = stored.normalize() {
                    on_plane.push((start, end, unit, *d / stored.length()));
                }
            }
            FaceSurface::Nurbs(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => {}
        }
    }
    on_cylinder.iter().any(|(a0, a1, cylinder)| {
        let (a0, a1) = (*a0, *a1);
        let Ok(axis) = cylinder.axis().normalize() else {
            return false;
        };
        let parallel =
            |direction: Vec3| direction.cross(axis).length() <= 1e-9 * direction.length();
        if normal.dot(axis).abs() > 1e-9 || !parallel(a1 - a0) {
            return false;
        }
        let radius = cylinder.radius();
        let origin = cylinder.origin();
        // Positions in the plane normal to the axis, about the axis.
        let flat = |point: Point3| {
            let offset = point - origin;
            offset - axis * offset.dot(axis)
        };
        let a = flat(a0);
        on_plane.iter().any(|&(b0, b1, plane_normal, d)| {
            // A chamfer is oblique to the plane it cuts off: a block side
            // meets its neighbour square, or continues it.
            let cosine = plane_normal.dot(normal).abs();
            if !parallel(b1 - b0)
                || plane_normal.dot(axis).abs() > 1e-9
                || cosine <= OBLIQUE_MARGIN
                || cosine >= 1.0 - OBLIQUE_MARGIN
            {
                return false;
            }
            // A strip's two sides run along the same stretch of the axis;
            // a block side's edge on the wall and its corner above or below
            // a short boss do not.
            let span = |p: Point3, q: Point3| {
                let (p, q) = ((p - origin).dot(axis), (q - origin).dot(axis));
                (p.min(q), p.max(q))
            };
            let (a_lo, a_hi) = span(a0, a1);
            let (b_lo, b_hi) = span(b0, b1);
            let overlap = a_hi.min(b_hi) - a_lo.max(b_lo);
            if overlap <= 0.5 * (a_hi - a_lo).min(b_hi - b_lo) {
                return false;
            }
            let b = flat(b0);
            // Where the plane's line meets the circle: the foot of the axis
            // on it, then along it either way.
            let foot_distance = d - plane_normal.dot(origin - Point3::new(0.0, 0.0, 0.0));
            let half_chord_squared = radius.mul_add(radius, -(foot_distance * foot_distance));
            if half_chord_squared <= 0.0 {
                return false;
            }
            let foot = plane_normal * foot_distance;
            let along = axis.cross(plane_normal) * half_chord_squared.sqrt();
            [foot + along, foot - along].into_iter().any(|seam| {
                let on_wall = (seam - a).length();
                let on_plane = (seam - b).length();
                // An equal-distance chamfer of the seam: its setback along the
                // plane and its setback along the wall (an arc) are one
                // distance, so the wall contact is that arc's chord.
                let chord = 2.0 * radius * (on_plane / (2.0 * radius)).sin();
                let equal = (on_wall - chord).abs() <= SETBACK_TOLERANCE * radius.max(1.0);
                on_plane > 0.0 && on_plane <= 0.5 * radius && on_wall <= 0.5 * radius && equal
            })
        })
    })
}
