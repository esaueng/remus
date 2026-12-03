//! One boundary walk for a face whose wires touch its outer wire.
//!
//! Chart readers (the tessellator's CDT, the classifier's trim polygons)
//! read a face as one outer loop and strictly interior hole loops. A
//! periodic face can hold the same region as several closed wires that meet
//! at vertices instead. Face unification after a Boolean merges faces split
//! along a carrier's seam and closes each cycle wherever a trace returns to
//! its start:
//!
//! - on a torus, the two band boundaries each wind the tube period, and the
//!   seam segments that joined them become zero-area slits (one edge
//!   traversed both ways) touching those loops at their shared vertices;
//! - on a cylinder wall that stands partly outside a block and
//!   rises above its top (a boss whose axis lies outside the block's
//!   footprint), the lower part, the seam slit below the block top and the
//!   full ring above it come out as three cycles through the seam's
//!   vertices.
//!
//! Every piece is valid topology, but no single one is a chart polygon: a
//! loop winding a period cannot lie inside the outer one, and a slit has no
//! interior.
//!
//! A cycle that shares a vertex with the outer boundary is not a hole in the
//! chart sense: a hole polygon must lie strictly inside the outer one, and
//! that vertex is on it. Two closed walks through a common vertex join into
//! one closed walk over the same oriented edges, so the material on their
//! left is unchanged. Splicing each touching cycle into the outer wire at
//! the vertex it shares therefore describes the same face as one boundary
//! walk; on the merged face that walk is the cut-open chart's polygon, the
//! walk the faces had before they were merged (the seam traversed once each
//! way, as on a primitive cylinder's wall). A caller that lifts the walk
//! into a chart must still refuse it unless the lift closes, so a cycle that
//! genuinely winds a period and touches nothing keeps its original reading.

use crate::face::Face;
use crate::vertex::VertexId;
use crate::wire::OrientedEdge;
use crate::{Topology, TopologyError};

/// A face's boundary as one outer walk and the holes that touch nothing.
#[derive(Debug, Clone)]
pub struct ChartWalks {
    /// The outer walk, with every touching cycle spliced in.
    pub outer: Vec<OrientedEdge>,
    /// The cycles that share no vertex with the outer walk, in face order.
    pub holes: Vec<Vec<OrientedEdge>>,
    /// Whether any cycle was spliced into the outer walk.
    pub spliced: bool,
}

/// Reads `face`'s wires, splicing inner cycles that share a vertex with the
/// outer walk into it when `splice` is set; otherwise the wires are returned
/// exactly as stored.
///
/// Each splice inserts the touching cycle, rotated to start at the shared
/// vertex, before the outer edge that starts there, so the walk stays a
/// head-to-tail chain of the stored oriented edges. Only stored wire edges
/// are scanned; nothing is sampled. With `splice` set and no inner cycle
/// touching the outer walk, the result equals the stored wires.
///
/// # Errors
///
/// Returns an error if a wire or edge of the face is missing.
pub fn chart_walks(
    topo: &Topology,
    face: &Face,
    splice: bool,
) -> Result<ChartWalks, TopologyError> {
    let mut outer = topo.wire(face.outer_wire())?.edges().to_vec();
    let mut holes = face
        .inner_wires()
        .iter()
        .map(|&wire| Ok(topo.wire(wire)?.edges().to_vec()))
        .collect::<Result<Vec<_>, TopologyError>>()?;
    let mut spliced = false;
    if splice {
        // Each pass removes one hole, so the loop is bounded by the hole
        // count.
        while let Some((hole_index, outer_at, hole_at)) = touching(topo, &outer, &holes)? {
            let mut cycle = holes.remove(hole_index);
            cycle.rotate_left(hole_at);
            outer.splice(outer_at..outer_at, cycle);
            spliced = true;
        }
    }
    Ok(ChartWalks {
        outer,
        holes,
        spliced,
    })
}

/// The first hole (in face order) with an edge starting at a vertex where an
/// outer edge starts: `(hole, outer edge index, hole edge index)`. The hole
/// rotated to that edge is a closed walk from the vertex the preceding outer
/// edge ends at, so it can be inserted before that outer edge.
fn touching(
    topo: &Topology,
    outer: &[OrientedEdge],
    holes: &[Vec<OrientedEdge>],
) -> Result<Option<(usize, usize, usize)>, TopologyError> {
    let outer_starts = starts(topo, outer)?;
    for (hole_index, hole) in holes.iter().enumerate() {
        for (hole_at, vertex) in starts(topo, hole)?.into_iter().enumerate() {
            if let Some(outer_at) = outer_starts.iter().position(|&start| start == vertex) {
                return Ok(Some((hole_index, outer_at, hole_at)));
            }
        }
    }
    Ok(None)
}

fn starts(topo: &Topology, wire: &[OrientedEdge]) -> Result<Vec<VertexId>, TopologyError> {
    wire.iter()
        .map(|oriented| Ok(oriented.oriented_start(topo.edge(oriented.edge())?)))
        .collect()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use super::*;
    use crate::edge::{Edge, EdgeCurve};
    use crate::face::FaceSurface;
    use crate::vertex::Vertex;
    use crate::wire::Wire;
    use remus_math::vec::{Point3, Vec3};

    fn vertex(topo: &mut Topology, x: f64, y: f64) -> VertexId {
        topo.add_vertex(Vertex::new(Point3::new(x, y, 0.0), 1e-7))
    }

    fn line(topo: &mut Topology, a: VertexId, b: VertexId) -> crate::edge::EdgeId {
        topo.add_edge(Edge::new(a, b, EdgeCurve::Line))
    }

    fn wire(topo: &mut Topology, edges: &[(crate::edge::EdgeId, bool)]) -> crate::wire::WireId {
        let edges = edges
            .iter()
            .map(|&(edge, forward)| OrientedEdge::new(edge, forward))
            .collect();
        topo.add_wire(Wire::new(edges, true).unwrap())
    }

    fn plane() -> FaceSurface {
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        }
    }

    /// The chain property every walk must keep: each edge starts where the
    /// previous one ends, and the last ends where the first starts.
    fn assert_chained(topo: &Topology, walk: &[OrientedEdge]) {
        for (index, oriented) in walk.iter().enumerate() {
            let next = walk[(index + 1) % walk.len()];
            let end = oriented.oriented_end(topo.edge(oriented.edge()).unwrap());
            let start = next.oriented_start(topo.edge(next.edge()).unwrap());
            assert_eq!(end, start, "walk breaks after edge {index}");
        }
    }

    /// A square outer loop, a slit (one edge both ways) hanging off its
    /// corner `b`, and a triangle hanging off the slit's far end `s`: the
    /// three cycles join into one walk over the same oriented edges.
    #[test]
    fn touching_cycles_splice_into_one_chained_walk() {
        let mut topo = Topology::new();
        let a = vertex(&mut topo, 0.0, 0.0);
        let b = vertex(&mut topo, 4.0, 0.0);
        let c = vertex(&mut topo, 4.0, 4.0);
        let d = vertex(&mut topo, 0.0, 4.0);
        let s = vertex(&mut topo, 2.0, 1.0);
        let t = vertex(&mut topo, 3.0, 2.0);
        let ab = line(&mut topo, a, b);
        let bc = line(&mut topo, b, c);
        let cd = line(&mut topo, c, d);
        let da = line(&mut topo, d, a);
        let bs = line(&mut topo, b, s);
        let st = line(&mut topo, s, t);
        let tb = line(&mut topo, t, s);
        let outer = wire(&mut topo, &[(ab, true), (bc, true), (cd, true), (da, true)]);
        let slit = wire(&mut topo, &[(bs, false), (bs, true)]);
        let triangle = wire(&mut topo, &[(st, true), (tb, true)]);
        let face = topo.add_face(Face::new(outer, vec![slit, triangle], plane()));
        let face = topo.face(face).unwrap().clone();

        let stored = chart_walks(&topo, &face, false).unwrap();
        assert!(!stored.spliced);
        assert_eq!(stored.outer.len(), 4);
        assert_eq!(stored.holes.len(), 2);

        let walks = chart_walks(&topo, &face, true).unwrap();
        assert!(walks.spliced);
        assert!(walks.holes.is_empty());
        assert_eq!(walks.outer.len(), 8);
        assert_chained(&topo, &walks.outer);
        // Every stored oriented edge appears exactly as often as before.
        let mut stored_edges: Vec<_> = stored
            .outer
            .iter()
            .chain(stored.holes.iter().flatten())
            .map(|o| (o.edge().index(), o.is_forward()))
            .collect();
        let mut walk_edges: Vec<_> = walks
            .outer
            .iter()
            .map(|o| (o.edge().index(), o.is_forward()))
            .collect();
        stored_edges.sort_unstable();
        walk_edges.sort_unstable();
        assert_eq!(stored_edges, walk_edges);
    }

    /// A hole that touches nothing stays a hole, spliced or not.
    #[test]
    fn disjoint_hole_is_kept() {
        let mut topo = Topology::new();
        let a = vertex(&mut topo, 0.0, 0.0);
        let b = vertex(&mut topo, 4.0, 0.0);
        let c = vertex(&mut topo, 0.0, 4.0);
        let p = vertex(&mut topo, 1.0, 1.0);
        let q = vertex(&mut topo, 2.0, 1.0);
        let r = vertex(&mut topo, 1.0, 2.0);
        let ab = line(&mut topo, a, b);
        let bc = line(&mut topo, b, c);
        let ca = line(&mut topo, c, a);
        let pr = line(&mut topo, p, r);
        let rq = line(&mut topo, r, q);
        let qp = line(&mut topo, q, p);
        let outer = wire(&mut topo, &[(ab, true), (bc, true), (ca, true)]);
        let hole = wire(&mut topo, &[(pr, true), (rq, true), (qp, true)]);
        let face = topo.add_face(Face::new(outer, vec![hole], plane()));
        let face = topo.face(face).unwrap().clone();
        let walks = chart_walks(&topo, &face, true).unwrap();
        assert!(!walks.spliced);
        let stored = chart_walks(&topo, &face, false).unwrap();
        assert_eq!(keys(&walks.outer), keys(&stored.outer));
        assert_eq!(walks.holes.len(), 1);
        assert_eq!(keys(&walks.holes[0]), keys(&stored.holes[0]));
    }

    fn keys(walk: &[OrientedEdge]) -> Vec<(usize, bool)> {
        walk.iter()
            .map(|o| (o.edge().index(), o.is_forward()))
            .collect()
    }
}
