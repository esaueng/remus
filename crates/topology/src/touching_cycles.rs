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
/// head-to-tail chain of the stored oriented edges. When the outer walk
/// passes the shared vertex more than once (a vertex on a doubled seam,
/// once on each side of the cut-open chart), the cycle goes into the visit
/// whose corner holds it: the one whose material sector, read from the edge
/// tangents in the surface's tangent plane, contains the directions the
/// cycle leaves and enters the vertex by (see [`choose_visit`]). The choice
/// does not depend on where the stored outer wire starts. With `splice` set
/// and no inner cycle touching the outer walk, the result equals the stored
/// wires.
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
        while let Some((hole_index, outer_at, hole_at)) = touching(topo, face, &outer, &holes)? {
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
/// edge ends at, so it can be inserted before that outer edge. Where the
/// outer walk starts at that vertex more than once, [`choose_visit`] picks
/// the visit.
fn touching(
    topo: &Topology,
    face: &Face,
    outer: &[OrientedEdge],
    holes: &[Vec<OrientedEdge>],
) -> Result<Option<(usize, usize, usize)>, TopologyError> {
    let outer_starts = starts(topo, outer)?;
    for (hole_index, hole) in holes.iter().enumerate() {
        for (hole_at, vertex) in starts(topo, hole)?.into_iter().enumerate() {
            let visits: Vec<usize> = outer_starts
                .iter()
                .enumerate()
                .filter(|&(_, &start)| start == vertex)
                .map(|(at, _)| at)
                .collect();
            match visits.as_slice() {
                [] => {}
                [only] => return Ok(Some((hole_index, *only, hole_at))),
                _ => {
                    let outer_at = choose_visit(topo, face, outer, &visits, hole, hole_at)?;
                    return Ok(Some((hole_index, outer_at, hole_at)));
                }
            }
        }
    }
    Ok(None)
}

/// Angles closer than this (radians) count as the same direction.
const ANGLE_EPS: f64 = 1e-9;

/// Of the outer walk's `visits` to the vertex where `hole[hole_at]` starts,
/// the one whose corner holds the hole.
///
/// Each visit is a corner of the boundary: the outer edge leaving the vertex
/// and the one arriving there. Every direction is read as an angle in the
/// surface's parameter chart at the vertex (the edge tangent solved against
/// `∂S/∂u`, `∂S/∂v`; a linear map keeps the rays' cyclic order, so no
/// period wraps in). The material sector of a corner is swept from the
/// leaving ray to the reversed arriving ray in the boundary's sense. That
/// sense is read from the visits themselves: the material sectors at one
/// vertex are disjoint, so their sum is at most a full turn, while the
/// complementary sweeps sum to more (two visits of a doubled seam give a
/// quarter turn each one way and three quarters the other). The visit whose
/// sector holds the directions the hole leaves and enters the vertex by
/// wins. A ray on a sector's edge counts for neither visit, and when no
/// visit is preferred (or a tangent cannot be read) the visit whose leaving
/// edge has the smallest `(edge index, forward)` key wins, a choice that does
/// not depend on where the outer walk starts either.
fn choose_visit(
    topo: &Topology,
    face: &Face,
    outer: &[OrientedEdge],
    visits: &[usize],
    hole: &[OrientedEdge],
    hole_at: usize,
) -> Result<usize, TopologyError> {
    let key = |at: usize| (outer[at].edge().index(), outer[at].is_forward());
    let fallback = visits.iter().copied().min_by_key(|&at| key(at));
    let Some(fallback) = fallback else {
        return Ok(0);
    };
    let vertex = topo.vertex(hole[hole_at].oriented_start(topo.edge(hole[hole_at].edge())?))?;
    let Some(chart) = ChartFrame::at(face, vertex.point()) else {
        return Ok(fallback);
    };
    let n = outer.len();
    let mut corners = Vec::with_capacity(visits.len());
    for &at in visits {
        let leaving = chart.ray(topo, outer[at], true)?;
        let arriving = chart.ray(topo, outer[(at + n - 1) % n], false)?;
        let (Some(leaving), Some(arriving)) = (leaving, arriving) else {
            return Ok(fallback);
        };
        corners.push((at, leaving, arriving));
    }
    let total = |sense: f64| -> f64 {
        corners
            .iter()
            .map(|&(_, leaving, arriving)| sector(leaving, arriving, sense))
            .sum()
    };
    let (ccw, cw) = (total(1.0), total(-1.0));
    let sense = if cw < ccw - ANGLE_EPS { -1.0 } else { 1.0 };
    let m = hole.len();
    let hole_rays = [
        chart.ray(topo, hole[hole_at], true)?,
        chart.ray(topo, hole[(hole_at + m - 1) % m], false)?,
    ];
    let score = |leaving: f64, arriving: f64| -> i32 {
        let width = sector(leaving, arriving, sense);
        hole_rays
            .iter()
            .flatten()
            .map(|&ray| {
                let offset = sweep(leaving, ray, sense);
                if offset > ANGLE_EPS && offset < width - ANGLE_EPS {
                    1
                } else if offset > width + ANGLE_EPS && offset < std::f64::consts::TAU - ANGLE_EPS {
                    -2
                } else {
                    0
                }
            })
            .sum()
    };
    Ok(corners
        .iter()
        .max_by_key(|&&(at, leaving, arriving)| {
            (score(leaving, arriving), std::cmp::Reverse(key(at)))
        })
        .map_or(fallback, |&(at, _, _)| at))
}

/// The angle swept from `from` to `to` in `sense` (+1 counterclockwise in
/// the chart, −1 clockwise), in `[0, 2π)`.
fn sweep(from: f64, to: f64, sense: f64) -> f64 {
    (sense * (to - from)).rem_euclid(std::f64::consts::TAU)
}

/// The material sector of a corner, swept from its leaving ray to its
/// reversed arriving ray: a corner whose two rays coincide (the tip of a
/// slit) holds everything around it.
fn sector(leaving: f64, arriving: f64, sense: f64) -> f64 {
    let width = sweep(leaving, arriving, sense);
    if width <= ANGLE_EPS || width >= std::f64::consts::TAU - ANGLE_EPS {
        std::f64::consts::TAU
    } else {
        width
    }
}

/// The surface's first derivatives at one point, for reading edge tangents
/// as chart directions.
struct ChartFrame {
    du: remus_math::vec::Vec3,
    dv: remus_math::vec::Vec3,
}

impl ChartFrame {
    fn at(face: &Face, point: remus_math::vec::Point3) -> Option<Self> {
        let surface = face.surface();
        let (u, v) = surface.project_point(point)?;
        let du = surface.partial_u(u, v)?;
        let dv = surface.partial_v(u, v)?;
        let normal = du.cross(dv);
        (normal.length() > 1e-12 * du.length() * dv.length()).then_some(Self { du, dv })
    }

    /// The chart angle of the direction `oriented` leaves its start by
    /// (`leaving`), or leaves its end by walking back along it.
    fn ray(
        &self,
        topo: &Topology,
        oriented: OrientedEdge,
        leaving: bool,
    ) -> Result<Option<f64>, TopologyError> {
        let edge = topo.edge(oriented.edge())?;
        let start = topo.vertex(edge.start())?.point();
        let end = topo.vertex(edge.end())?.point();
        // An edge without parameter authority gives no ray; the caller then
        // keeps its start-independent tie-break.
        let Ok((t0, t1)) = edge.strict_domain() else {
            return Ok(None);
        };
        // The edge's own direction at the oriented start or end, then
        // pointed away from the vertex.
        let at_start_of_edge = leaving == oriented.is_forward();
        let t = if at_start_of_edge { t0 } else { t1 };
        let tangent = edge.curve().tangent_with_endpoints(t, start, end);
        let away = if at_start_of_edge { tangent } else { -tangent };
        let (guu, guv, gvv) = (
            self.du.dot(self.du),
            self.du.dot(self.dv),
            self.dv.dot(self.dv),
        );
        let det = guu.mul_add(gvv, -(guv * guv));
        if !(det.is_finite() && det > 0.0) {
            return Ok(None);
        }
        let (bu, bv) = (self.du.dot(away), self.dv.dot(away));
        let a = gvv.mul_add(bu, -(guv * bv)) / det;
        let b = guu.mul_add(bv, -(guv * bu)) / det;
        let in_plane = self.du * a + self.dv * b;
        let length = away.length();
        if !(length.is_finite() && length > 0.0) || in_plane.length() <= 1e-6 * length {
            return Ok(None);
        }
        Ok(Some(b.atan2(a)))
    }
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

    /// A hole pinched to a doubled cylinder seam goes into the visit of the
    /// seam vertex on its own side of the cut-open chart, whichever edge the
    /// stored outer wire starts from: the walk is the same cycle for every
    /// start, and the hole sits between the bottom circle and the seam going
    /// up (the `u = 2π` corner), or between the seam coming down and the
    /// bottom circle (the `u = 0` corner) when mirrored.
    #[cfg(feature = "test-utils")]
    #[test]
    fn pinched_hole_takes_its_own_side_of_a_doubled_seam() {
        use crate::test_utils::{SeamPinchedCylinder, make_seam_pinched_cylinder_face};

        for mirrored in [false, true] {
            let mut cycles: Vec<Vec<(usize, bool)>> = Vec::new();
            for outer_start in 0..4 {
                let mut topo = Topology::new();
                let fixture = make_seam_pinched_cylinder_face(&mut topo, outer_start, mirrored);
                let face = topo.face(fixture.face).unwrap();
                // The fixture's `(du, v)` is the carrier's own chart.
                for (u, v) in [(0.3, 1.0), (5.9, 2.5)] {
                    let on = face.surface().evaluate(u, v).unwrap();
                    assert!((on - SeamPinchedCylinder::point(u, v)).length() < 1e-12);
                }
                let walks = chart_walks(&topo, face, true).unwrap();
                assert!(walks.spliced && walks.holes.is_empty());
                assert_eq!(walks.outer.len(), 7);
                assert_chained(&topo, &walks.outer);

                let n = walks.outer.len();
                let first = walks
                    .outer
                    .iter()
                    .position(|o| o.edge() == fixture.hole_edges[0])
                    .unwrap();
                let before = walks.outer[(first + n - 1) % n];
                let after = walks.outer[(first + 3) % n];
                let canonical = |o: &OrientedEdge| {
                    fixture
                        .outer_edges
                        .iter()
                        .find(|stored| {
                            stored.edge() == o.edge() && stored.is_forward() == o.is_forward()
                        })
                        .copied()
                        .unwrap()
                };
                let (before, after) = (canonical(&before), canonical(&after));
                let bottom = |o: OrientedEdge| matches!(topo.edge(o.edge()).unwrap().curve(), EdgeCurve::Circle(c) if c.center().z().abs() < 1e-12);
                let seam = |o: OrientedEdge| {
                    matches!(topo.edge(o.edge()).unwrap().curve(), EdgeCurve::Line)
                };
                if mirrored {
                    assert!(
                        seam(before) && !before.is_forward(),
                        "start {outer_start}: after the seam down"
                    );
                    assert!(
                        bottom(after) && after.is_forward(),
                        "start {outer_start}: before the bottom"
                    );
                } else {
                    assert!(
                        bottom(before) && before.is_forward(),
                        "start {outer_start}: after the bottom"
                    );
                    assert!(
                        seam(after) && after.is_forward(),
                        "start {outer_start}: before the seam up"
                    );
                }

                // The cycle read from the hole's first edge, by edge role.
                let role = |o: &OrientedEdge| -> (usize, bool) {
                    let index = fixture
                        .hole_edges
                        .iter()
                        .position(|&e| e == o.edge())
                        .unwrap_or_else(|| {
                            10 + fixture
                                .outer_edges
                                .iter()
                                .position(|s| {
                                    s.edge() == o.edge() && s.is_forward() == o.is_forward()
                                })
                                .map(|i| (i + outer_start) % 4)
                                .unwrap()
                        });
                    (index, o.is_forward())
                };
                cycles.push(
                    (0..n)
                        .map(|k| role(&walks.outer[(first + k) % n]))
                        .collect(),
                );
            }
            assert!(
                cycles.windows(2).all(|pair| pair[0] == pair[1]),
                "mirrored {mirrored}: {cycles:?}"
            );
        }
    }
}
