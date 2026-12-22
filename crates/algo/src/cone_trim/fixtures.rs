//! Cone faces trimmed by chart rectangles, for this module's tests and the
//! ray classifier's.
#![allow(clippy::unwrap_used)]

use std::f64::consts::TAU;

use remus_math::curves::Circle3D;
use remus_math::surfaces::ConicalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire, WireId};

const TOL: f64 = 1e-7;

/// A chart rectangle `u ∈ (a, b)`, `v ∈ (c, d)`.
pub type Cell = ((f64, f64), (f64, f64));

/// The cone opening up the z axis from `apex`, its generators 1 rad off the
/// base plane.
pub fn cone(apex: Point3) -> ConicalSurface {
    ConicalSurface::new(apex, Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap()
}

fn arc(
    topo: &mut Topology,
    cone: &ConicalSurface,
    v: f64,
    (from, a): (VertexId, f64),
    (to, b): (VertexId, f64),
) -> EdgeId {
    let centre = cone.apex() + cone.axis() * (v * cone.half_angle().sin());
    let radius = (v * cone.half_angle().cos()).abs();
    let circle =
        Circle3D::new_with_ref(centre, cone.axis(), radius, cone.evaluate(0.0, v) - centre)
            .unwrap();
    let mut edge = Edge::new(from, to, EdgeCurve::Circle(circle));
    edge.set_trim(Some((a, b)));
    topo.add_edge(edge)
}

fn vertex(topo: &mut Topology, cone: &ConicalSurface, u: f64, v: f64) -> VertexId {
    topo.add_vertex(Vertex::new(cone.evaluate(u, v), TOL))
}

/// The wire round `cell`.
pub fn cell_wire(topo: &mut Topology, cone: &ConicalSurface, ((u0, u1), (v0, v1)): Cell) -> WireId {
    let [a, b, c, d] =
        [(u0, v0), (u1, v0), (u1, v1), (u0, v1)].map(|(u, v)| vertex(topo, cone, u, v));
    let bottom = arc(topo, cone, v0, (a, u0), (b, u1));
    let right = topo.add_edge(Edge::new(b, c, EdgeCurve::Line));
    let top = arc(topo, cone, v1, (d, u0), (c, u1));
    let left = topo.add_edge(Edge::new(a, d, EdgeCurve::Line));
    let uses = vec![
        OrientedEdge::new(bottom, true),
        OrientedEdge::new(right, true),
        OrientedEdge::new(top, false),
        OrientedEdge::new(left, false),
    ];
    topo.add_wire(Wire::new(uses, true).unwrap())
}

/// The whole turn between the parallels `v0` and `v1`, cut along the seam at
/// `u = 0`; with `v0 = 0`, the pointed lateral from the apex.
pub fn turn_wire(topo: &mut Topology, cone: &ConicalSurface, v0: f64, v1: f64) -> WireId {
    let (low, high) = (vertex(topo, cone, 0.0, v0), vertex(topo, cone, 0.0, v1));
    let seam = topo.add_edge(Edge::new(low, high, EdgeCurve::Line));
    let top = arc(topo, cone, v1, (high, 0.0), (high, TAU));
    let mut uses = vec![
        OrientedEdge::new(seam, true),
        OrientedEdge::new(top, false),
        OrientedEdge::new(seam, false),
    ];
    if v0.abs() > 0.0 {
        let bottom = arc(topo, cone, v0, (low, 0.0), (low, TAU));
        uses.insert(0, OrientedEdge::new(bottom, true));
    }
    topo.add_wire(Wire::new(uses, true).unwrap())
}

/// One rim alone, winding the axis with no seam.
pub fn rim_wire(topo: &mut Topology, cone: &ConicalSurface, v: f64) -> WireId {
    let start = vertex(topo, cone, 0.0, v);
    let rim = arc(topo, cone, v, (start, 0.0), (start, TAU));
    topo.add_wire(Wire::new(vec![OrientedEdge::new(rim, true)], true).unwrap())
}

/// The face bounded by `outer` with `holes` cut out of it.
pub fn face(topo: &mut Topology, cone: &ConicalSurface, outer: WireId, holes: &[Cell]) -> FaceId {
    let inner = holes
        .iter()
        .map(|&hole| cell_wire(topo, cone, hole))
        .collect();
    topo.add_face(Face::new(outer, inner, FaceSurface::Cone(cone.clone())))
}

/// Moves the circle of `wire`'s first edge `off` along the cone's axis,
/// leaving its vertices where they are.
pub fn lift_first_arc(topo: &mut Topology, wire: WireId, cone: &ConicalSurface, off: f64) {
    let id = topo.wire(wire).unwrap().edges()[0].edge();
    let edge = topo.edge(id).unwrap();
    let domain = edge.strict_domain().unwrap();
    let EdgeCurve::Circle(circle) = edge.curve() else {
        return;
    };
    let centre = circle.center() + cone.axis() * off;
    let lifted =
        Circle3D::new_with_ref(centre, circle.normal(), circle.radius(), circle.u_axis()).unwrap();
    let edge = topo.edge_mut(id).unwrap();
    edge.set_curve(EdgeCurve::Circle(lifted));
    edge.set_trim(Some(domain));
}
