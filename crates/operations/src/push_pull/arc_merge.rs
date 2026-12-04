//! Rim arcs split by a vertex that carries no geometry, joined so a planar
//! face move can slide a corner past it.
//!
//! A fused block and boss often leave the boss's rim on the block top as
//! several arcs of one circle, cut at vertices that meet nothing else: two
//! arcs, one carrier, the same two faces either side. Moving a block side
//! slides the corner where the side meets the rim along that circle. Once it
//! passes such a vertex, the arc between the corner and the vertex has no
//! length left, and the topology-preserving move
//! ([`remus_offset::move_faces_with_entity_map`]) refuses `unproven`
//! ("rebuilt analytic edge lost its source trim branch"), although the body
//! without the vertex moves exactly.
//!
//! [`merge_at`] joins the two arcs at such a vertex into one edge. The arcs
//! must lie on the same circle up to a few roundings (centre, normal, radius
//! and parameter frame), follow each other along it (one ends at the vertex
//! where the other starts, at the same parameter up to one turn and a few
//! roundings), span less than a turn together, and bound the same two faces,
//! one after the other in each face's wire. The joined edge is the first
//! arc's circle over the union of the two trims, and it must still meet both
//! far vertices within its tolerance: the same points up to those roundings,
//! so the body is unchanged and only the vertex goes. Anything else is left
//! alone.

use remus_math::compact_sort::CompactSort;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;

use remus_math::curves::Circle3D;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

use crate::OperationsError;

/// Two parameters name one point of a circle when they differ by at most
/// this many roundings of the larger (after a whole number of turns).
const PARAMETER_ULPS: f64 = 16.0;

/// The refusal of a rebuilt rim arc whose end slid past its other end.
const LOST_TRIM_BRANCH: &str = "rebuilt analytic edge lost its source trim branch";

/// Joins (and seam re-cuts) at most this many times before giving up.
const MAX_JOINS: usize = 16;

/// The source edge a rebuild refused with [`LOST_TRIM_BRANCH`], or `None`
/// for any other refusal.
pub(super) fn lost_trim_edge(error: &remus_offset::OffsetError) -> Option<EdgeId> {
    match error {
        remus_offset::OffsetError::TopologyChange {
            edge: Some(edge),
            reason,
            ..
        } if reason == LOST_TRIM_BRANCH => Some(*edge),
        _ => None,
    }
}

/// [`lost_trim_edge`] of an operations-level refusal.
pub(super) fn lost_trim_edge_of(error: &OperationsError) -> Option<EdgeId> {
    match error {
        OperationsError::Offset(error) => lost_trim_edge(error),
        _ => None,
    }
}

/// Source edges that have no one-to-one image in a rebuild on a copy, each
/// with an edge of the result it went into: an arc joined with another maps
/// to the joined edge's image, a rim arc a seam re-cut split maps to both
/// pieces' images.
pub(super) type CarriedEdges = Vec<(usize, EdgeId)>;

/// Run `rebuild` (a topology-preserving move or wall replacement of
/// `faces`) on a copy of `solid` where the rim arc it could not rebuild,
/// `refused` (a source edge, which it refused with [`LOST_TRIM_BRANCH`]),
/// is first joined with the arc beyond its far end ([`merge_at`]). When that
/// end is the foot of a cylinder's seam, the seam is first re-cut at a clear
/// ruling ([`crate::seam_relocation::relocate_seam_at`]), so the arcs either
/// side of the foot meet at a vertex that carries nothing else. The rebuild
/// runs again after each join, on the arc it names next, and the first
/// build is kept, with its maps read from `solid` and the source edges
/// without a one-to-one image in [`CarriedEdges`].
///
/// Joining two arcs of one circle and re-cutting a seam leave every surface
/// and every point of the body where it was, so the rebuild on the copy
/// moves the same body under its own certificates. `None` (with the arena
/// as it was) when an arc's end cannot be joined, the rebuild refuses
/// anything else, or [`MAX_JOINS`] are spent: the caller keeps its refusal.
pub(super) fn rebuild_with_merged_arcs(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    refused: EdgeId,
    rebuild: impl Fn(
        &mut Topology,
        SolidId,
        &[FaceId],
    ) -> Result<remus_offset::MoveFacesEntityResult, OperationsError>,
) -> Option<(remus_offset::MoveFacesEntityResult, CarriedEdges)> {
    let snapshot = remus_topology::transaction::RollbackSnapshot::capture(topo);
    let attempt = (|| -> Result<Option<(remus_offset::MoveFacesEntityResult, CarriedEdges)>, OperationsError> {
        let copy = crate::copy::copy_solid_with_entity_map(topo, solid)?;
        let on_copy: Vec<FaceId> = faces
            .iter()
            .filter_map(|face| copy.face_map.get(&face.index()).copied())
            .collect();
        if on_copy.len() != faces.len() {
            return Ok(None);
        }
        let mut moving = BTreeSet::new();
        for &face in &on_copy {
            for oriented in topo.face_oriented_edges(face)? {
                let edge = topo.edge(oriented.edge())?;
                moving.insert(edge.start());
                moving.insert(edge.end());
            }
        }
        let source_of: BTreeMap<usize, usize> = copy
            .edge_map
            .iter()
            .map(|(&source, copied)| (copied.index(), source))
            .collect();
        // Copy edges that carry source edges other than their own copy's.
        let mut carried: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        let Some(&first) = copy.edge_map.get(&refused.index()) else {
            return Ok(None);
        };
        let mut failing = first;
        for _ in 0..MAX_JOINS {
            let edge = topo.edge(failing)?;
            let Some(joined) =
                join_past(topo, copy.solid, [edge.start(), edge.end()], &moving, &mut carried, &source_of)?
            else {
                return Ok(None);
            };
            let mut sources = Vec::new();
            for piece in joined.sources {
                sources.extend(carried_sources(&mut carried, &source_of, piece));
            }
            sources.compact_sort_unstable();
            sources.dedup();
            carried.insert(joined.edge.index(), sources);
            match rebuild(topo, copy.solid, &on_copy) {
                Ok(rebuilt) => {
                    let mut edges = Vec::new();
                    for (copied, sources) in &carried {
                        let Some(&result) = rebuilt.edge_map.get(copied) else {
                            return Ok(None);
                        };
                        edges.extend(sources.iter().map(|&source| (source, result)));
                    }
                    edges.compact_sort_unstable_by_key(|&(source, piece)| (source, piece.index()));
                    let result = remus_offset::MoveFacesEntityResult {
                        solid: rebuilt.solid,
                        face_map: super::through_copy(&copy.face_map, &rebuilt.face_map, |face| {
                            face.index()
                        }),
                        edge_map: super::through_copy(&copy.edge_map, &rebuilt.edge_map, |edge| {
                            edge.index()
                        }),
                        vertex_map: super::through_copy(
                            &copy.vertex_map,
                            &rebuilt.vertex_map,
                            |vertex| vertex.index(),
                        ),
                    };
                    return Ok(Some((result, edges)));
                }
                Err(error) => match lost_trim_edge_of(&error) {
                    Some(next) => failing = next,
                    None => return Ok(None),
                },
            }
        }
        Ok(None)
    })();
    if let Ok(Some(rebuilt)) = attempt {
        snapshot.commit(topo);
        Some(rebuilt)
    } else {
        snapshot.restore(topo);
        None
    }
}

/// Join the arc ending at one of `ends` that does not move with the arc
/// beyond it, re-cutting a seam whose foot is there first.
fn join_past(
    topo: &mut Topology,
    solid: SolidId,
    ends: [VertexId; 2],
    moving: &BTreeSet<VertexId>,
    carried: &mut BTreeMap<usize, Vec<usize>>,
    source_of: &BTreeMap<usize, usize>,
) -> Result<Option<Merged>, OperationsError> {
    for vertex in ends {
        if let Some(joined) = merge_at(topo, solid, vertex)? {
            return Ok(Some(joined));
        }
        if moving.contains(&vertex) {
            continue;
        }
        let Some(splits) = crate::seam_relocation::relocate_seam_at(topo, solid, vertex, moving)?
        else {
            continue;
        };
        for (arc, pieces) in splits {
            let sources = carried_sources(carried, source_of, arc);
            for piece in pieces {
                carried.insert(piece.index(), sources.clone());
            }
        }
        if let Some(joined) = merge_at(topo, solid, vertex)? {
            return Ok(Some(joined));
        }
    }
    Ok(None)
}

/// The source edges copy edge `edge` carries: those recorded for it in
/// `carried` (a joined or split edge, taken out), else its own source.
fn carried_sources(
    carried: &mut BTreeMap<usize, Vec<usize>>,
    source_of: &BTreeMap<usize, usize>,
    edge: EdgeId,
) -> Vec<usize> {
    carried.remove(&edge.index()).unwrap_or_else(|| {
        source_of
            .get(&edge.index())
            .map_or_else(Vec::new, |&source| vec![source])
    })
}

/// The joined arc and the two it replaces, in order along the circle.
#[derive(Debug, Clone, Copy)]
pub(super) struct Merged {
    pub edge: EdgeId,
    pub sources: [EdgeId; 2],
}

/// Join the two arcs of `solid` that meet at `vertex` into one edge, when
/// they are provably one arc cut by a vertex that carries nothing else (see
/// the module docs). `Ok(None)` leaves the topology untouched.
///
/// # Errors
///
/// Topology read and wire replacement errors.
pub(super) fn merge_at(
    topo: &mut Topology,
    solid: SolidId,
    vertex: VertexId,
) -> Result<Option<Merged>, OperationsError> {
    // Every wire use of every edge at `vertex`, by face.
    let mut incident: BTreeSet<usize> = BTreeSet::new();
    let mut uses: Vec<(FaceId, WireId, Vec<OrientedEdge>)> = Vec::new();
    for face in solid_faces(topo, solid)? {
        let data = topo.face(face)?;
        let mut wires = vec![data.outer_wire()];
        wires.extend(data.inner_wires().iter().copied());
        for wire in wires {
            let edges = topo.wire(wire)?.edges().to_vec();
            let mut touches = false;
            for oriented in &edges {
                let edge = topo.edge(oriented.edge())?;
                if edge.start() == vertex || edge.end() == vertex {
                    incident.insert(oriented.edge().index());
                    touches = true;
                }
            }
            if touches {
                uses.push((face, wire, edges));
            }
        }
    }
    let [first_index, second_index] = incident.iter().copied().collect::<Vec<_>>()[..] else {
        return Ok(None);
    };
    let (Some(a), Some(b)) = (
        topo.edge_id_from_index(first_index),
        topo.edge_id_from_index(second_index),
    ) else {
        return Ok(None);
    };
    // `first` ends at the vertex and `second` starts there.
    let (first, second) = {
        let (ea, eb) = (topo.edge(a)?, topo.edge(b)?);
        if ea.end() == vertex && eb.start() == vertex {
            (a, b)
        } else if eb.end() == vertex && ea.start() == vertex {
            (b, a)
        } else {
            return Ok(None);
        }
    };
    let Some(replacement) = joined_edge(topo, first, second)? else {
        return Ok(None);
    };

    // Each face using the arcs uses both, one after the other, the same way.
    let mut faces: BTreeSet<usize> = BTreeSet::new();
    let mut rewrites = Vec::with_capacity(uses.len());
    for (face, wire, edges) in &uses {
        let Some(rewritten) = rewritten_wire(edges, first, second) else {
            return Ok(None);
        };
        if !faces.insert(face.index()) {
            return Ok(None);
        }
        rewrites.push((*wire, rewritten));
    }
    if faces.len() != 2 {
        return Ok(None);
    }

    let edge = topo.add_edge(replacement);
    for (wire, (edges, forward, at)) in rewrites {
        let closed = topo.wire(wire)?.is_closed();
        let mut edges = edges;
        edges.insert(at, OrientedEdge::new(edge, forward));
        topo.replace_boundary_wire(wire, Wire::new(edges, closed)?)?;
    }
    Ok(Some(Merged {
        edge,
        sources: [first, second],
    }))
}

/// The one edge `first` then `second` make, or `None` when they are not two
/// pieces of one circle in order.
fn joined_edge(
    topo: &Topology,
    first: EdgeId,
    second: EdgeId,
) -> Result<Option<Edge>, OperationsError> {
    let (ea, eb) = (topo.edge(first)?, topo.edge(second)?);
    let (EdgeCurve::Circle(circle), EdgeCurve::Circle(other)) = (ea.curve(), eb.curve()) else {
        return Ok(None);
    };
    if !same_circle(circle, other) || ea.start() == eb.end() || ea.is_closed() || eb.is_closed() {
        return Ok(None);
    }
    let (Ok((a0, a1)), Ok((b0, b1))) = (ea.strict_domain(), eb.strict_domain()) else {
        return Ok(None);
    };
    if a0 >= a1 || b0 >= b1 {
        return Ok(None);
    }
    let turns = ((a1 - b0) / TAU).round();
    let (b0, b1) = (turns.mul_add(TAU, b0), turns.mul_add(TAU, b1));
    let roundings = PARAMETER_ULPS * f64::EPSILON * a1.abs().max(b0.abs()).max(TAU);
    if !b1.is_finite() || (a1 - b0).abs() > roundings || b1 - a0 >= TAU - roundings {
        return Ok(None);
    }
    let tolerance = match (ea.tolerance(), eb.tolerance()) {
        (None, None) => None,
        (first, second) => Some(first.unwrap_or(0.0).max(second.unwrap_or(0.0))),
    };
    let mut edge = Edge::with_tolerance(
        ea.start(),
        eb.end(),
        EdgeCurve::Circle(circle.clone()),
        tolerance,
    );
    edge.set_trim(Some((a0, b1)));
    if edge.strict_domain().is_err() {
        return Ok(None);
    }
    // The joined arc still meets both far vertices where the pieces did.
    for (vertex, parameter) in [(ea.start(), a0), (eb.end(), b1)] {
        let vertex = topo.vertex(vertex)?;
        let miss = (circle.evaluate(parameter) - vertex.point()).length();
        if !miss.is_finite() || miss > edge.effective_tolerance(vertex.tolerance()) {
            return Ok(None);
        }
    }
    Ok(Some(edge))
}

/// The same circle up to rounding: centres, radii and the parameter frames
/// (normal and both in-plane axes) agree within [`PARAMETER_ULPS`] roundings
/// of the circles' magnitude (unit vectors: of one). Two pieces cut from one
/// carrier, each rebuilt by its own arithmetic, differ that much (a centre a
/// few roundings off its plane, a signed zero in a normal) and no more. Each
/// point of the second circle then lies within a few roundings of the point
/// of the first at the same parameter, so the joined edge reads the second
/// arc's parameters on the first arc's circle.
fn same_circle(a: &Circle3D, b: &Circle3D) -> bool {
    let scale = [a.center().0, b.center().0]
        .iter()
        .flatten()
        .fold(a.radius().max(b.radius()).max(1.0), |scale, value| {
            scale.max(value.abs())
        });
    let length = PARAMETER_ULPS * f64::EPSILON * scale;
    let unit = PARAMETER_ULPS * f64::EPSILON;
    let close =
        |p: [f64; 3], q: [f64; 3], bound: f64| p.iter().zip(q).all(|(x, y)| (x - y).abs() <= bound);
    let vector = |v: remus_math::vec::Vec3| [v.x(), v.y(), v.z()];
    close(a.center().0, b.center().0, length)
        && (a.radius() - b.radius()).abs() <= length
        && close(vector(a.normal()), vector(b.normal()), unit)
        && close(vector(a.u_axis()), vector(b.u_axis()), unit)
        && close(vector(a.v_axis()), vector(b.v_axis()), unit)
}

/// `edges` without `first` and `second`, the orientation the joined edge
/// takes and where it goes, when the wire uses them once each, one after
/// the other along their own direction (`first`, `second` forward, or
/// `second`, `first` reversed, cyclically).
fn rewritten_wire(
    edges: &[OrientedEdge],
    first: EdgeId,
    second: EdgeId,
) -> Option<(Vec<OrientedEdge>, bool, usize)> {
    let at_first: Vec<usize> = (0..edges.len())
        .filter(|&i| edges[i].edge() == first)
        .collect();
    let at_second: Vec<usize> = (0..edges.len())
        .filter(|&i| edges[i].edge() == second)
        .collect();
    let ([i], [j]) = (at_first.as_slice(), at_second.as_slice()) else {
        return None;
    };
    let (i, j) = (*i, *j);
    let forward = edges[i].is_forward();
    if edges[j].is_forward() != forward || edges.len() < 3 {
        return None;
    }
    let n = edges.len();
    // Forward: `first` then `second`. Reversed: `second` then `first`.
    let (lead, follow) = if forward { (i, j) } else { (j, i) };
    if (lead + 1) % n != follow {
        return None;
    }
    let mut rest: Vec<OrientedEdge> = Vec::with_capacity(n - 1);
    let mut at = 0;
    for (k, oriented) in edges.iter().enumerate() {
        if k == lead {
            at = rest.len();
        } else if k != follow {
            rest.push(*oriented);
        }
    }
    Some((rest, forward, at))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use remus_topology::edge::EdgeCurve;

    fn oriented(edges: &[(usize, bool)], ids: &[EdgeId]) -> Vec<OrientedEdge> {
        edges
            .iter()
            .map(|&(k, forward)| OrientedEdge::new(ids[k], forward))
            .collect()
    }

    fn ids(topo: &mut Topology, count: usize) -> Vec<EdgeId> {
        let v = topo.add_vertex(remus_topology::vertex::Vertex::new(
            remus_math::vec::Point3::new(0.0, 0.0, 0.0),
            1e-7,
        ));
        (0..count)
            .map(|_| topo.add_edge(Edge::new(v, v, EdgeCurve::Line)))
            .collect()
    }

    #[test]
    fn a_forward_pair_is_replaced_in_place() {
        let mut topo = Topology::new();
        let e = ids(&mut topo, 4);
        let wire = oriented(&[(0, true), (1, true), (2, true), (3, true)], &e);
        let (rest, forward, at) = rewritten_wire(&wire, e[1], e[2]).unwrap();
        assert!(forward);
        assert_eq!(at, 1);
        assert_eq!(rest.len(), 2);
    }

    #[test]
    fn a_reversed_pair_and_a_wrapped_pair_are_replaced() {
        let mut topo = Topology::new();
        let e = ids(&mut topo, 4);
        let wire = oriented(&[(2, false), (1, false), (0, true), (3, true)], &e);
        let (_, forward, at) = rewritten_wire(&wire, e[1], e[2]).unwrap();
        assert!(!forward);
        assert_eq!(at, 0);
        let wire = oriented(&[(2, true), (0, true), (3, true), (1, true)], &e);
        let (rest, forward, at) = rewritten_wire(&wire, e[1], e[2]).unwrap();
        assert!(forward);
        assert_eq!((at, rest.len()), (2, 2));
    }

    #[test]
    fn pairs_out_of_order_or_mixed_are_left() {
        let mut topo = Topology::new();
        let e = ids(&mut topo, 4);
        // `second` before `first` going forward.
        let wire = oriented(&[(2, true), (1, true), (0, true), (3, true)], &e);
        assert!(rewritten_wire(&wire, e[1], e[2]).is_none());
        // Not adjacent.
        let wire = oriented(&[(1, true), (0, true), (2, true), (3, true)], &e);
        assert!(rewritten_wire(&wire, e[1], e[2]).is_none());
        // Mixed orientation.
        let wire = oriented(&[(1, true), (2, false), (0, true)], &e);
        assert!(rewritten_wire(&wire, e[1], e[2]).is_none());
    }
}
