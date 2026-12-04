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
//!
//! Whether a face is a blend is read from the journal first, as for a rim
//! chamfer (#1957), since geometry cannot tell a chamfer from a side
//! sketched in its exact shape. A recorded blend origin identifies a blend.
//! A construction origin (extrusion, revolve, boolean or split) identifies a
//! shaped face only when every entry in its lineage is a known construction.
//! Geometry decides when the origin is unknown or the construction-origin
//! lineage includes an unrecognized kind or a blend.

use remus_math::vec::{Point3, Vec3};
use remus_offset::{OffsetError, RefusalKind};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::journal::{EntityEvent, EntityKey};
use remus_topology::solid::SolidId;

use crate::OperationsError;
use crate::blend_cluster::recognize_blend_cluster;

/// `error`, retyped `unproven` when it is one of the two limits above
/// ([`OffsetError::limit_assumes_fixed_supports`]) and its named face, or a
/// face of its named edge, is a blend support. Any other error is returned
/// unchanged.
///
/// Reads `solid` as it stands: call it with the source intact.
pub fn unproven_when_blend_support(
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

/// `error`, retyped `unproven` when it is a partial-wall resize's
/// block-corner limit ([`OffsetError::is_wall_corner_limit`]) whose corner
/// may stand on a blend: its named face, or a planar neighbour of the
/// resized `wall` that shares a neighbouring face with the named one (the
/// cap a block corner's planes and the wall all border), is a blend support.
/// Any other error is returned unchanged.
///
/// The corner is the crossing of the named face's plane with one other
/// plane that borders the wall or a face that does, and that shares a cap
/// with the wall. Every such partner that borders the wall is read here, so
/// a corner a seam chamfer's plane makes with a block side (seed 766) is
/// unproven: re-solving the chamfer at the new radius moves its plane and
/// the corner with it. The partners read may include planes that make no
/// corner with the named face, so a limit may be retyped that a fresh part
/// would also meet; that only weakens it, never claims a result.
///
/// Reads `solid` as it stands: call it with the source intact.
pub fn unproven_when_corner_blend(
    topo: &Topology,
    solid: SolidId,
    wall: FaceId,
    error: OperationsError,
) -> OperationsError {
    let OperationsError::Offset(offset) = &error else {
        return error;
    };
    if !offset.is_wall_corner_limit() {
        return error;
    }
    let OperationsError::Offset(OffsetError::TopologyChange {
        face: Some(named),
        edge,
        reason,
        ..
    }) = error
    else {
        return error;
    };
    let refusal = |kind| {
        OperationsError::Offset(OffsetError::TopologyChange {
            kind,
            face: Some(named),
            edge,
            reason: reason.clone(),
        })
    };
    let Ok(adjacency) = AdjacencyIndex::build(topo, solid) else {
        return refusal(RefusalKind::Limit);
    };
    let around = |face: FaceId| -> Vec<FaceId> {
        face_edges(topo, &adjacency, face)
            .into_iter()
            .flatten()
            .flat_map(|(_, faces)| faces.iter().copied())
            .filter(|&other| other != face)
            .collect()
    };
    let named_around = around(named);
    let partners = around(wall).into_iter().filter(|&partner| {
        partner != named
            && topo
                .face(partner)
                .is_ok_and(|data| matches!(data.surface(), FaceSurface::Plane { .. }))
            && around(partner)
                .iter()
                .any(|shared| *shared != wall && named_around.contains(shared))
    });
    let blended = std::iter::once(named)
        .chain(partners)
        .any(|candidate| is_blend_support(topo, solid, &adjacency, candidate));
    refusal(if blended {
        RefusalKind::Unproven
    } else {
        RefusalKind::Limit
    })
}

/// Whether `face` is a blend. When the journal does not decide, it is a
/// blend when shaped like one: a recognized band or chamfer stripe, the
/// end cap a recognized stripe was closed with, or a seam chamfer between a
/// plane and a cylinder (which cluster recognition does not read).
pub(super) fn is_blend_support(
    topo: &Topology,
    solid: SolidId,
    adjacency: &AdjacencyIndex,
    face: FaceId,
) -> bool {
    // History first, as for a rim chamfer (#1957): geometry cannot tell a
    // chamfer from a side sketched in its shape.
    match history(topo, face) {
        History::Blend => return true,
        History::Shaped => return false,
        History::Unknown => {}
    }
    // Use geometry when the origin is unknown or a construction-origin
    // lineage includes an unrecognized kind or a blend that touched the face.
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

/// What a face's journal record says about it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum History {
    /// A blend entry made it.
    Blend,
    /// Only constructions that never make blends are in its lineage.
    Shaped,
    /// No record decides.
    Unknown,
}

/// How many journal links a face's lineage may be followed through.
const MAX_LINEAGE_STEPS: usize = 4096;

/// A blend origin decides as long as the journal can trace it through the
/// later edits. A construction origin also requires every entry in the
/// lineage to be a known construction.
pub fn history(topo: &Topology, face: FaceId) -> History {
    let Some(origin) = crate::resize_blend::rim_chamfer::journal_origin_kind(topo, face) else {
        return History::Unknown;
    };
    if BLEND_ENTRIES.contains(&origin.as_str()) {
        return History::Blend;
    }
    if !SHAPING_ENTRIES.contains(&origin.as_str()) {
        return History::Unknown;
    }
    let journal = topo.journal();
    let Some(mut ordinal) = journal.ordinal_of(EntityKey::face(face.index())) else {
        return History::Unknown;
    };
    for _ in 0..MAX_LINEAGE_STEPS {
        let events = journal.events_for(ordinal);
        // An unrecognized entry may have rebuilt the face, even with a
        // known origin. A blend may also have reshaped a construction face.
        let construction_only = events.iter().all(|(op, _)| {
            journal
                .entries()
                .iter()
                .find(|entry| entry.op() == *op)
                .is_some_and(|entry| SHAPING_ENTRIES.contains(&entry.kind()))
        });
        if !construction_only {
            return History::Unknown;
        }
        let earlier = events.iter().find_map(|(_, event)| match event {
            EntityEvent::Preserved { from } | EntityEvent::Modified { from }
                if *from != ordinal =>
            {
                Some(*from)
            }
            _ => None,
        });
        match earlier {
            Some(from) => ordinal = from,
            None => return History::Shaped,
        }
    }
    History::Unknown
}

/// Journal entries whose new faces are blends.
const BLEND_ENTRIES: &[&str] = &["fillet", "chamfer", "resize_blend"];
/// Journal entries whose new faces are never blends: sketched or primitive
/// construction and booleans of it (a boolean's pieces of a blend trace back
/// through it to the blend).
const SHAPING_ENTRIES: &[&str] = &[
    "extrude",
    "revolve",
    "boolean_fuse",
    "boolean_cut",
    "boolean_intersect",
    "split",
];

/// Agreement of a seam chamfer's two setbacks, relative to the part's scale
/// (the larger of the radius and the axis origin's distance from the world
/// origin), so the reading does not change when the part is scaled.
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
                let scale = radius.max((origin - Point3::new(0.0, 0.0, 0.0)).length());
                let equal = (on_wall - chord).abs() <= SETBACK_TOLERANCE * scale;
                on_plane > 0.0 && on_plane <= 0.5 * radius && on_wall <= 0.5 * radius && equal
            })
        })
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use crate::journal_ops::{boolean_journaled, chamfer_journaled, extrude_journaled};
    use remus_algo::bop::BooleanOp;
    use remus_math::mat::Mat4;
    use remus_topology::builder::make_planar_face;
    use remus_topology::explorer::solid_faces;

    /// A 64 × 62 × 23 block extruded through the journal, one top edge
    /// chamfered 2 through the journal.
    fn journaled_box_chamfer() -> (Topology, SolidId) {
        let mut topo = Topology::new();
        let outline = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(64.0, 0.0, 0.0),
            Point3::new(64.0, 62.0, 0.0),
            Point3::new(0.0, 62.0, 0.0),
        ];
        let profile = make_planar_face(&mut topo, &outline, 1e-7).unwrap();
        let solid = extrude_journaled(&mut topo, profile, Vec3::new(0.0, 0.0, 1.0), 23.0)
            .unwrap()
            .solid;
        // The top edge along y = 0.
        let edge = remus_topology::explorer::solid_edges(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&edge| {
                let data = topo.edge(edge).unwrap();
                [data.start(), data.end()].into_iter().all(|vertex| {
                    let point = topo.vertex(vertex).unwrap().point();
                    point.y().abs() < 1e-9 && (point.z() - 23.0).abs() < 1e-9
                })
            })
            .expect("top edge");
        let solid = chamfer_journaled(&mut topo, solid, &[edge], 2.0, 2.0)
            .unwrap()
            .result
            .solid;
        (topo, solid)
    }

    /// A chamfer's plane is a blend by its record. A seam chamfer records
    /// its plane as modified from the block side it replaces, so that
    /// lineage runs back to the extrusion: a lineage a chamfer touched never
    /// reads as shaped by it (the box side it trimmed stands for that case).
    #[test]
    fn a_journaled_chamfer_traced_to_an_extrusion_is_a_blend() {
        let (topo, solid) = journaled_box_chamfer();
        let adjacency = AdjacencyIndex::build(&topo, solid).unwrap();
        let mut chamfers = 0;
        for face in solid_faces(&topo, solid).unwrap() {
            let FaceSurface::Plane { normal, .. } = topo.face(face).unwrap().surface() else {
                continue;
            };
            let unit = normal.normalize().unwrap();
            // Block sides and caps are axis-aligned; the chamfers are not.
            if [unit.x(), unit.y(), unit.z()]
                .iter()
                .any(|component| (component.abs() - 1.0).abs() < 1e-9)
            {
                continue;
            }
            chamfers += 1;
            assert!(
                !matches!(history(&topo, face), History::Shaped),
                "face {} read as shaped",
                face.index()
            );
            assert!(
                is_blend_support(&topo, solid, &adjacency, face),
                "face {}",
                face.index()
            );
        }
        assert!(chamfers > 0, "no chamfer plane");
        // The `y = 0` side: made by the extrusion, modified by the chamfer
        // (as a seam chamfer's own plane is recorded). Its record does not
        // decide.
        let side = solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&face| {
                matches!(topo.face(face).unwrap().surface(),
                    FaceSurface::Plane { normal, d } if normal.y().abs() > 0.5 && d.abs() < 1e-9)
            })
            .expect("y = 0 side");
        assert!(matches!(history(&topo, side), History::Unknown));
    }

    /// A block side made by the extrusion and only carried by the fuse is
    /// shaped by it: its history decides it is no blend.
    #[test]
    fn an_extruded_side_no_blend_touched_is_shaped() {
        let mut topo = Topology::new();
        let boss = crate::primitives::make_cylinder(&mut topo, 8.0, 32.0).unwrap();
        crate::transform::transform_solid(&mut topo, boss, &Mat4::translation(3.0, 60.0, 0.0))
            .unwrap();
        let outline = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(64.0, 0.0, 0.0),
            Point3::new(64.0, 62.0, 0.0),
            Point3::new(0.0, 62.0, 0.0),
        ];
        let profile = make_planar_face(&mut topo, &outline, 1e-7).unwrap();
        let block = extrude_journaled(&mut topo, profile, Vec3::new(0.0, 0.0, 1.0), 23.0)
            .unwrap()
            .solid;
        let solid = boolean_journaled(&mut topo, BooleanOp::Fuse, block, boss)
            .unwrap()
            .solid;
        let side = solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&face| {
                matches!(topo.face(face).unwrap().surface(),
                    FaceSurface::Plane { normal, d } if normal.x() > 0.5 && (*d - 64.0).abs() < 1e-9)
            })
            .expect("x = 64 side");
        assert!(matches!(history(&topo, side), History::Shaped));
    }
}
