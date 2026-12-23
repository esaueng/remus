//! Edges of a result that run where one of the bodies has no face.

use remus_math::aabb::Aabb3;
use remus_math::bvh::Bvh;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;

use super::body::{Body, EdgeG, Trim};
use super::pierce::PLAIN;

/// A body's edges and faces, found by where they lie.
struct Placed<'a> {
    body: &'a Body,
    edges: Bvh,
    faces: Bvh,
    trims: Vec<Trim<'a>>,
}

impl<'a> Placed<'a> {
    fn of(topo: &'a Topology, body: &'a Body, reach: f64) -> Self {
        let edges: Vec<(usize, Aabb3)> = body
            .edges
            .iter()
            .map(|edge| edge.round().grown(reach))
            .enumerate()
            .collect();
        let faces: Vec<(usize, Aabb3)> = body
            .faces
            .iter()
            .map(|face| face.round().grown(reach))
            .enumerate()
            .collect();
        Self {
            body,
            edges: Bvh::build(&edges),
            faces: Bvh::build(&faces),
            trims: body
                .faces
                .iter()
                .map(|face| Trim::new(topo, face.id))
                .collect(),
        }
    }

    fn has_edge(&self, x: Point3, reach: f64) -> bool {
        let near = self.edges.query_overlap(&Aabb3 { min: x, max: x });
        near.iter()
            .any(|&edge| self.body.edges[edge].is_beside(x, reach))
    }

    /// Whether a point may lie on a face that runs there across `normal`: on
    /// one that is not known to be elsewhere, or to run another way.
    fn has_face(&self, x: Point3, normal: Vec3, reach: f64) -> bool {
        let near = self.faces.query_overlap(&Aabb3 { min: x, max: x });
        near.iter().any(|&face| {
            let data = &self.body.faces[face];
            let Some((foot, across)) = data.foot(x) else {
                return true;
            };
            if (foot - x).length() > reach || across.cross(normal).length() > PLAIN {
                return false;
            }
            let Some(uv) = data.chart(foot) else {
                return true;
            };
            let on = self.body.on_face(face, &self.trims[face], foot, uv, reach);
            !matches!(on, Ok(false))
        })
    }
}

/// A point of an edge of a result beside which one of the result's faces runs
/// where neither body has a face that way.
///
/// Every face a boolean makes is a part of a face of one of the bodies, up to
/// its edges. One that is not has a section among its edges that was kept past
/// the face it was cut from. A section kept past the other body's face may
/// still cut a face in two that runs on as one, which is no harm.
pub(super) fn found(
    topo: &Topology,
    bodies: [&Body; 2],
    made: &[&Body],
    reach: f64,
) -> Option<Point3> {
    let placed = bodies.map(|body| Placed::of(topo, body, reach));
    let strays = |body: &Body, edge: &EdgeG| {
        let around = (edge.points[1] - edge.points[0]).length() <= reach;
        let shares: &[f64] = if around { &[0.17, 0.5, 0.83] } else { &[0.5] };
        shares.iter().map(|&s| edge.point(s)).find(|&x| {
            !placed.iter().any(|body| body.has_edge(x, reach))
                && edge.uses.iter().any(|side| {
                    let normal = body.faces[side.face].foot(x).map(|(_, normal)| normal);
                    normal.is_some_and(|n| !placed.iter().any(|body| body.has_face(x, n, reach)))
                })
        })
    };
    let mut edges = made
        .iter()
        .flat_map(|body| body.edges.iter().map(move |edge| (body, edge)));
    edges.find_map(|(body, edge)| strays(body, edge))
}
