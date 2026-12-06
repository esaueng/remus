//! A cylinder wall whose wavy rim is split into a piece a fraction of a
//! nanoradian long still takes the structured revolution band (review of
//! esaueng/remus#2188).
//!
//! The boss-seam fix declines a wavy rim that stands still in angle (a
//! fillet's contact climbing the wall along a ruling). A per-step angle floor
//! read a legitimately short piece the same way: on a radius-1000 wall, a
//! bottom rim split at `u = 5e-10` advanced by less than the floor, the wall
//! was declined, and the chart fallback meshed it open (455 boundary edges,
//! a third of the volume, at deflection 0.1). The stall test now weighs a
//! step's climb along the axis against the arc it sweeps round it, and a
//! declined wall keeps the band whenever the fallback does not close.
//!
//! The solid: a cylinder of radius 1000 whose top cap is the plane `z = 200`
//! and whose bottom cap is the plane `z = 0.1 x`. The wall has two separate
//! rim wires and no seam edge (the two-ring layout); the bottom rim is a
//! chain of exact rational quadratic arcs of the ellipse the bottom plane
//! cuts, split at `u = 0, 5e-10, π/2, π, 3π/2`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::curves::Circle3D;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::tessellate::{
    TriangleMesh, boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

const RADIUS: f64 = 1000.0;
const TOP: f64 = 200.0;
const SLOPE: f64 = 0.1;

/// The bottom rim: `P(u) = a cos u + b sin u` on the cylinder and the plane
/// `z = SLOPE x`.
fn rim(u: f64) -> Point3 {
    Point3::new(RADIUS * u.cos(), RADIUS * u.sin(), SLOPE * RADIUS * u.cos())
}

/// The exact rational quadratic arc of the bottom rim over `[u0, u1]`: the
/// circle's arc carried by the affine map onto the ellipse.
fn rim_arc(u0: f64, u1: f64) -> NurbsCurve {
    let half = 0.5 * (u1 - u0);
    let mid = 0.5 * (u0 + u1);
    let m = rim(mid);
    let middle = Point3::new(m.x() / half.cos(), m.y() / half.cos(), m.z() / half.cos());
    NurbsCurve::new(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![rim(u0), middle, rim(u1)],
        vec![1.0, half.cos(), 1.0],
    )
    .unwrap()
}

fn build(topo: &mut Topology) -> SolidId {
    let splits = [0.0, 5e-10, FRAC_PI_2, PI, 3.0 * FRAC_PI_2];
    let bottom: Vec<_> = splits
        .iter()
        .map(|&u| topo.add_vertex(Vertex::new(rim(u), 1e-7)))
        .collect();
    let bottom_edges: Vec<_> = (0..splits.len())
        .map(|i| {
            let next = (i + 1) % splits.len();
            let u1 = if next == 0 { TAU } else { splits[next] };
            let mut edge = Edge::new(
                bottom[i],
                bottom[next],
                EdgeCurve::NurbsCurve(rim_arc(splits[i], u1)),
            );
            edge.set_trim(Some((0.0, 1.0)));
            topo.add_edge(edge)
        })
        .collect();

    let v_top = topo.add_vertex(Vertex::new(Point3::new(RADIUS, 0.0, TOP), 1e-7));
    let top_circle =
        Circle3D::new(Point3::new(0.0, 0.0, TOP), Vec3::new(0.0, 0.0, 1.0), RADIUS).unwrap();
    let mut top_edge = Edge::new(v_top, v_top, EdgeCurve::Circle(top_circle.clone()));
    let start = top_circle.project(Point3::new(RADIUS, 0.0, TOP));
    top_edge.set_trim(Some((start, start + TAU)));
    let e_top = topo.add_edge(top_edge);

    // Wall: the bottom chain as the outer wire, the top rim wound opposite as
    // the inner wire, no seam edge.
    let wall_outer = topo.add_wire(
        Wire::new(
            bottom_edges
                .iter()
                .map(|&e| OrientedEdge::new(e, true))
                .collect(),
            true,
        )
        .unwrap(),
    );
    let wall_inner = topo.add_wire(Wire::new(vec![OrientedEdge::new(e_top, false)], true).unwrap());
    let wall = topo.add_face(Face::new(
        wall_outer,
        vec![wall_inner],
        FaceSurface::Cylinder(
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), RADIUS)
                .unwrap(),
        ),
    ));

    // The bottom cap runs the chain backwards; its outward normal points down.
    let bottom_wire = topo.add_wire(
        Wire::new(
            bottom_edges
                .iter()
                .rev()
                .map(|&e| OrientedEdge::new(e, false))
                .collect(),
            true,
        )
        .unwrap(),
    );
    let down = Vec3::new(SLOPE, 0.0, -1.0);
    let bottom_cap = topo.add_face(Face::new(
        bottom_wire,
        vec![],
        FaceSurface::Plane {
            normal: down * (1.0 / down.length()),
            d: 0.0,
        },
    ));
    let top_wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(e_top, true)], true).unwrap());
    let top_cap = topo.add_face(Face::new(
        top_wire,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: TOP,
        },
    ));

    let shell = topo.add_shell(Shell::new(vec![wall, bottom_cap, top_cap]).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

fn mesh_volume_and_area(mesh: &TriangleMesh) -> (f64, f64) {
    let (mut volume, mut area) = (0.0, 0.0);
    for t in mesh.indices.chunks_exact(3) {
        let a = mesh.positions[t[0] as usize];
        let b = mesh.positions[t[1] as usize];
        let c = mesh.positions[t[2] as usize];
        let (a, b, c) = (
            Vec3::new(a.x(), a.y(), a.z()),
            Vec3::new(b.x(), b.y(), b.z()),
            Vec3::new(c.x(), c.y(), c.z()),
        );
        volume += a.dot(b.cross(c)) / 6.0;
        area += 0.5 * (b - a).cross(c - a).length();
    }
    (volume, area)
}

#[test]
fn short_rim_piece_keeps_the_band_closed() {
    let mut topo = Topology::new();
    let solid = build(&mut topo);
    let report = validate_solid(&topo, solid).unwrap();
    assert_eq!(report.error_count(), 0, "B-rep invalid: {report:?}");

    // The bottom plane passes through the axis at z = 0, so the solid is
    // the disc times the top height: 200 π R².
    let exact = TOP * PI * RADIUS * RADIUS;
    for deflection in [0.1, 0.5, 1.0] {
        let mesh = tessellate_solid(&topo, solid, deflection).unwrap();
        assert_eq!(
            boundary_edge_count(&mesh),
            0,
            "open display mesh at {deflection}"
        );
        assert_eq!(
            non_manifold_edge_count(&mesh),
            0,
            "non-manifold display mesh at {deflection}"
        );
        let (volume, area) = mesh_volume_and_area(&mesh);
        assert!(
            (volume - exact).abs() <= deflection * area,
            "mesh volume {volume} vs exact {exact} at {deflection} (slab {})",
            deflection * area
        );
    }
}
