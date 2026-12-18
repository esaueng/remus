//! Which cylinder and cone faces phase FF reads as rim bands (`BandProof::Rims`).
//!
//! Only a whole band between two circles square to the axis, closed by a
//! seam used once each way, proves its rims; a hole, a partial turn or an
//! apex keeps the band unproved, so the marcher never moves an exit onto a
//! band edge that is not the face's boundary there.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::f64::consts::{PI, TAU};

use remus_math::curves::Circle3D;
use remus_math::surfaces::{ConicalSurface, CylindricalSurface};
use remus_topology::edge::Edge;
use remus_topology::face::Face;
use remus_topology::test_utils::{SeamCylinderSpec, SeamHole, make_seam_cylinder_face};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

use super::super::{BandProof, face_v_band};
use super::*;

const TOL: f64 = 1e-7;

fn proof(topo: &Topology, face: FaceId) -> BandProof {
    let surface = topo.face(face).unwrap().surface().clone();
    face_v_band(topo, face, &surface, Tolerance::default())
        .unwrap()
        .proof
}

/// A circle about `z` at height `z`, starting on `+x`, trimmed over `sweep`.
fn rim(topo: &mut Topology, from: VertexId, to: VertexId, z: f64, r: f64, sweep: f64) -> EdgeId {
    let circle = Circle3D::new_with_ref(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        r,
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let mut edge = Edge::new(from, to, EdgeCurve::Circle(circle));
    edge.set_trim(Some((0.0, sweep)));
    topo.add_edge(edge)
}

fn vertex(topo: &mut Topology, x: f64, y: f64, z: f64) -> VertexId {
    topo.add_vertex(Vertex::new(Point3::new(x, y, z), TOL))
}

fn face(topo: &mut Topology, edges: Vec<OrientedEdge>, surface: FaceSurface) -> FaceId {
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    topo.add_face(Face::new(wire, Vec::new(), surface))
}

/// The cone of a frustum standing on `z = 0`: radius 1 there, narrowing to
/// its apex at `(0, 0, 2)`.
fn frustum_cone() -> FaceSurface {
    FaceSurface::Cone(
        ConicalSurface::new(
            Point3::new(0.0, 0.0, 2.0),
            Vec3::new(0.0, 0.0, -1.0),
            2.0_f64.atan(),
        )
        .unwrap(),
    )
}

/// The frustum's side between `z = 0` (radius 1) and `z = top`, or up to
/// the apex when `top` is 2, closed by one seam on `+x`.
fn cone_side(top: f64) -> (Topology, FaceId) {
    let mut topo = Topology::new();
    let bottom = vertex(&mut topo, 1.0, 0.0, 0.0);
    let r_top = 1.0 - 0.5 * top;
    let upper = vertex(&mut topo, r_top, 0.0, top);
    let seam = topo.add_edge(Edge::new(bottom, upper, EdgeCurve::Line));
    let mut edges = vec![
        OrientedEdge::new(rim(&mut topo, bottom, bottom, 0.0, 1.0, TAU), true),
        OrientedEdge::new(seam, true),
    ];
    if r_top > 0.0 {
        edges.push(OrientedEdge::new(
            rim(&mut topo, upper, upper, top, r_top, TAU),
            false,
        ));
    }
    edges.push(OrientedEdge::new(seam, false));
    let face = face(&mut topo, edges, frustum_cone());
    (topo, face)
}

#[test]
fn whole_cylinder_and_frustum_sides_prove_their_rims() {
    for (splits, descending_rims, outer_start) in [
        (&[][..], false, 0),
        (&[1.5][..], false, 2),
        (&[][..], true, 1),
    ] {
        let mut topo = Topology::new();
        let wall = make_seam_cylinder_face(
            &mut topo,
            &SeamCylinderSpec {
                seam_splits: splits,
                holes: &[],
                outer_start,
                descending_rims,
            },
        );
        assert_eq!(
            proof(&topo, wall.face),
            BandProof::Rims,
            "splits {splits:?}, descending {descending_rims}"
        );
    }
    let (topo, frustum) = cone_side(1.0);
    assert_eq!(proof(&topo, frustum), BandProof::Rims);
}

#[test]
fn holed_partial_and_pointed_bands_prove_nothing() {
    // A hole in the wall: a section can leave the face through it.
    let mut topo = Topology::new();
    let corners = [(1.0, 1.0), (2.0, 1.0), (2.0, 2.0), (1.0, 2.0)];
    let holed = make_seam_cylinder_face(
        &mut topo,
        &SeamCylinderSpec {
            seam_splits: &[],
            holes: &[SeamHole {
                corners: &corners,
                seam_tangent: false,
            }],
            outer_start: 0,
            descending_rims: false,
        },
    );
    assert_ne!(proof(&topo, holed.face), BandProof::Rims, "holed wall");

    // Half a turn: its rims end at two rulings that are the face's sides.
    let mut half = Topology::new();
    let v = [
        vertex(&mut half, 1.0, 0.0, 0.0),
        vertex(&mut half, -1.0, 0.0, 0.0),
        vertex(&mut half, 1.0, 0.0, 4.0),
        vertex(&mut half, -1.0, 0.0, 4.0),
    ];
    let bottom = rim(&mut half, v[0], v[1], 0.0, 1.0, PI);
    let top = rim(&mut half, v[2], v[3], 4.0, 1.0, PI);
    let left = half.add_edge(Edge::new(v[1], v[3], EdgeCurve::Line));
    let right = half.add_edge(Edge::new(v[2], v[0], EdgeCurve::Line));
    let cylinder = FaceSurface::Cylinder(
        CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap(),
    );
    let half_face = face(
        &mut half,
        vec![
            OrientedEdge::new(bottom, true),
            OrientedEdge::new(left, true),
            OrientedEdge::new(top, false),
            OrientedEdge::new(right, true),
        ],
        cylinder,
    );
    assert_eq!(proof(&half, half_face), BandProof::Bounded, "half turn");

    // A pointed cone: its apex end is no rim.
    let (topo, pointed) = cone_side(2.0);
    assert_eq!(proof(&topo, pointed), BandProof::Bounded, "pointed cone");
}

/// A radius-10 wall from `z = 0` to `z = 4` whose bottom rim is turned by
/// `tilt` about `x` (its `+x` point stays at `z = 0`), every edge stating
/// `edge_tolerance`.
fn wall_with_tilted_rim(tilt: f64, edge_tolerance: f64) -> (Topology, FaceId) {
    let mut topo = Topology::new();
    let bottom_v = vertex(&mut topo, 10.0, 0.0, 0.0);
    let top_v = vertex(&mut topo, 10.0, 0.0, 4.0);
    let (sin_t, cos_t) = tilt.sin_cos();
    let tilted = Circle3D::new_with_ref(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -sin_t, cos_t),
        10.0,
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let mut bottom = Edge::new(bottom_v, bottom_v, EdgeCurve::Circle(tilted));
    bottom.set_trim(Some((0.0, TAU)));
    let bottom = topo.add_edge(bottom);
    let top = rim(&mut topo, top_v, top_v, 4.0, 10.0, TAU);
    let seam = topo.add_edge(Edge::new(bottom_v, top_v, EdgeCurve::Line));
    for edge in [bottom, top, seam] {
        topo.edge_mut(edge)
            .unwrap()
            .set_tolerance(Some(edge_tolerance))
            .unwrap();
    }
    let cylinder = FaceSurface::Cylinder(
        CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 10.0)
            .unwrap(),
    );
    let wall = face(
        &mut topo,
        vec![
            OrientedEdge::new(bottom, true),
            OrientedEdge::new(seam, true),
            OrientedEdge::new(top, false),
            OrientedEdge::new(seam, false),
        ],
        cylinder,
    );
    (topo, wall)
}

#[test]
fn a_rim_off_its_parallel_within_a_loose_edge_tolerance_proves_nothing() {
    // Tilted 1e-3: the rim strays 0.01 from z = 0, inside the 0.011 its
    // edges state. Its sampled band edge is not the face's boundary, so
    // exits must not be moved onto it.
    let (topo, wall) = wall_with_tilted_rim(1e-3, 0.011);
    assert_eq!(proof(&topo, wall), BandProof::Bounded, "tilted rim");
    // The same loose tolerance on level rims takes nothing away.
    let (topo, wall) = wall_with_tilted_rim(0.0, 0.011);
    assert_eq!(proof(&topo, wall), BandProof::Rims, "level rims");
}
