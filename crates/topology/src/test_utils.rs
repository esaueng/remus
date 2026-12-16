// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Test helper functions for building common topological shapes.
//!
//! Gated behind the `test-utils` feature so production builds don't include them.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use remus_math::vec::{Point3, Vec3};

use crate::edge::{Edge, EdgeCurve, EdgeId};
use crate::face::{Face, FaceId, FaceSurface};
use crate::shell::Shell;
use crate::solid::{Solid, SolidId};
use crate::topology::Topology;
use crate::vertex::{Vertex, VertexId};
use crate::wire::{OrientedEdge, Wire};

/// Tolerance used by test helpers.
const TOL: f64 = 1e-7;

/// Creates a unit square face on the XY plane (z=0).
///
/// Vertices: (0,0,0), (1,0,0), (1,1,0), (0,1,0)
/// Normal: +Z
///
/// # Panics
///
/// Panics if wire creation fails (should never happen with valid input).
#[must_use]
pub fn make_unit_square_face(topo: &mut Topology) -> FaceId {
    let v0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), TOL));
    let v1 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), TOL));
    let v2 = topo.add_vertex(Vertex::new(Point3::new(1.0, 1.0, 0.0), TOL));
    let v3 = topo.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 0.0), TOL));

    let e0 = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
    let e1 = topo.add_edge(Edge::new(v1, v2, EdgeCurve::Line));
    let e2 = topo.add_edge(Edge::new(v2, v3, EdgeCurve::Line));
    let e3 = topo.add_edge(Edge::new(v3, v0, EdgeCurve::Line));

    let wire = Wire::new(
        vec![
            OrientedEdge::new(e0, true),
            OrientedEdge::new(e1, true),
            OrientedEdge::new(e2, true),
            OrientedEdge::new(e3, true),
        ],
        true,
    )
    .expect("test wire creation should not fail");

    let wid = topo.add_wire(wire);

    topo.add_face(Face::new(
        wid,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        },
    ))
}

/// Creates a unit triangle face on the XY plane (z=0).
///
/// Vertices: (0,0,0), (1,0,0), (0,1,0)
/// Normal: +Z
///
/// # Panics
///
/// Panics if wire creation fails.
#[must_use]
pub fn make_unit_triangle_face(topo: &mut Topology) -> FaceId {
    let v0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), TOL));
    let v1 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), TOL));
    let v2 = topo.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 0.0), TOL));

    let e0 = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
    let e1 = topo.add_edge(Edge::new(v1, v2, EdgeCurve::Line));
    let e2 = topo.add_edge(Edge::new(v2, v0, EdgeCurve::Line));

    let wire = Wire::new(
        vec![
            OrientedEdge::new(e0, true),
            OrientedEdge::new(e1, true),
            OrientedEdge::new(e2, true),
        ],
        true,
    )
    .expect("test wire creation should not fail");

    let wid = topo.add_wire(wire);

    topo.add_face(Face::new(
        wid,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        },
    ))
}

/// Creates a CW-wound unit square face on the XY plane (z=0).
///
/// Same geometry as [`make_unit_square_face`] but with reversed winding:
/// vertices traverse (0,0)→(0,1)→(1,1)→(1,0) (clockwise from +Z).
/// The stored normal is -Z (consistent with the CW winding via Newell's method).
///
/// This simulates the common case where external callers (e.g. brepjs)
/// provide CW-wound profiles.
///
/// # Panics
///
/// Panics if wire creation fails.
#[must_use]
pub fn make_cw_unit_square_face(topo: &mut Topology) -> FaceId {
    let v0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), TOL));
    let v1 = topo.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 0.0), TOL));
    let v2 = topo.add_vertex(Vertex::new(Point3::new(1.0, 1.0, 0.0), TOL));
    let v3 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), TOL));

    let e0 = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
    let e1 = topo.add_edge(Edge::new(v1, v2, EdgeCurve::Line));
    let e2 = topo.add_edge(Edge::new(v2, v3, EdgeCurve::Line));
    let e3 = topo.add_edge(Edge::new(v3, v0, EdgeCurve::Line));

    let wire = Wire::new(
        vec![
            OrientedEdge::new(e0, true),
            OrientedEdge::new(e1, true),
            OrientedEdge::new(e2, true),
            OrientedEdge::new(e3, true),
        ],
        true,
    )
    .expect("test wire creation should not fail");

    let wid = topo.add_wire(wire);

    // Newell normal of CW winding → -Z
    topo.add_face(Face::new(
        wid,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, -1.0),
            d: 0.0,
        },
    ))
}

/// Creates an offset unit cube solid with vertices at `(ox,oy,oz)` to
/// `(ox+1, oy+1, oz+1)`, using manifold shared edges.
///
/// Every edge is referenced by exactly two faces with opposing orientations,
/// making the shell a valid 2-manifold.
///
/// # Panics
///
/// Panics if any topology construction fails.
#[must_use]
#[allow(clippy::similar_names)]
pub fn make_unit_cube_manifold_at(topo: &mut Topology, ox: f64, oy: f64, oz: f64) -> SolidId {
    // 8 vertices
    let v: [VertexId; 8] = [
        topo.add_vertex(Vertex::new(Point3::new(ox, oy, oz), TOL)), // 0: 000
        topo.add_vertex(Vertex::new(Point3::new(ox + 1.0, oy, oz), TOL)), // 1: 100
        topo.add_vertex(Vertex::new(Point3::new(ox + 1.0, oy + 1.0, oz), TOL)), // 2: 110
        topo.add_vertex(Vertex::new(Point3::new(ox, oy + 1.0, oz), TOL)), // 3: 010
        topo.add_vertex(Vertex::new(Point3::new(ox, oy, oz + 1.0), TOL)), // 4: 001
        topo.add_vertex(Vertex::new(Point3::new(ox + 1.0, oy, oz + 1.0), TOL)), // 5: 101
        topo.add_vertex(Vertex::new(Point3::new(ox + 1.0, oy + 1.0, oz + 1.0), TOL)), // 6: 111
        topo.add_vertex(Vertex::new(Point3::new(ox, oy + 1.0, oz + 1.0), TOL)), // 7: 011
    ];

    // 12 edges of a cube (each shared by exactly 2 faces).
    // Bottom ring (z=oz)
    let e_b0 = topo.add_edge(Edge::new(v[0], v[1], EdgeCurve::Line)); // 0→1
    let e_b1 = topo.add_edge(Edge::new(v[1], v[2], EdgeCurve::Line)); // 1→2
    let e_b2 = topo.add_edge(Edge::new(v[2], v[3], EdgeCurve::Line)); // 2→3
    let e_b3 = topo.add_edge(Edge::new(v[3], v[0], EdgeCurve::Line)); // 3→0
    // Top ring (z=oz+1)
    let e_t0 = topo.add_edge(Edge::new(v[4], v[5], EdgeCurve::Line)); // 4→5
    let e_t1 = topo.add_edge(Edge::new(v[5], v[6], EdgeCurve::Line)); // 5→6
    let e_t2 = topo.add_edge(Edge::new(v[6], v[7], EdgeCurve::Line)); // 6→7
    let e_t3 = topo.add_edge(Edge::new(v[7], v[4], EdgeCurve::Line)); // 7→4
    // Verticals
    let e_v0 = topo.add_edge(Edge::new(v[0], v[4], EdgeCurve::Line)); // 0→4
    let e_v1 = topo.add_edge(Edge::new(v[1], v[5], EdgeCurve::Line)); // 1→5
    let e_v2 = topo.add_edge(Edge::new(v[2], v[6], EdgeCurve::Line)); // 2→6
    let e_v3 = topo.add_edge(Edge::new(v[3], v[7], EdgeCurve::Line)); // 3→7

    // Helper to build a face from 4 oriented edges.
    let mk = |topo: &mut Topology, edges: [(EdgeId, bool); 4], normal: Vec3, d: f64| -> FaceId {
        let wire = Wire::new(
            edges
                .iter()
                .map(|&(eid, fwd)| OrientedEdge::new(eid, fwd))
                .collect(),
            true,
        )
        .expect("test wire");
        let wid = topo.add_wire(wire);
        topo.add_face(Face::new(wid, vec![], FaceSurface::Plane { normal, d }))
    };

    // Each face is CCW when viewed from outside (along its outward normal).
    // Each of the 12 edges must appear once forward and once reversed.
    //
    // Edge definitions (forward direction):
    //   b0: 0→1, b1: 1→2, b2: 2→3, b3: 3→0
    //   t0: 4→5, t1: 5→6, t2: 6→7, t3: 7→4
    //   v0: 0→4, v1: 1→5, v2: 2→6, v3: 3→7
    //
    // Edge usage per face (F=forward, R=reversed):
    //   Bottom (-Z): b0R b3R b2R b1R  → traversal: 1→0→3→2→1
    //   Top    (+Z): t0F t1F t2F t3F  → traversal: 4→5→6→7→4
    //   Front  (-Y): b0F v1F t0R v0R  → traversal: 0→1→5→4→0
    //   Back   (+Y): b2F v3F t2R v2R  → traversal: 2→3→7→6→2
    //   Left   (-X): b3F v0F t3R v3R  → traversal: 3→0→4→7→3
    //   Right  (+X): b1F v2F t1R v1R  → traversal: 1→2→6→5→1

    let bottom = mk(
        topo,
        [(e_b0, false), (e_b3, false), (e_b2, false), (e_b1, false)],
        Vec3::new(0.0, 0.0, -1.0),
        -oz,
    );

    let top = mk(
        topo,
        [(e_t0, true), (e_t1, true), (e_t2, true), (e_t3, true)],
        Vec3::new(0.0, 0.0, 1.0),
        oz + 1.0,
    );

    let front = mk(
        topo,
        [(e_b0, true), (e_v1, true), (e_t0, false), (e_v0, false)],
        Vec3::new(0.0, -1.0, 0.0),
        -oy,
    );

    let back = mk(
        topo,
        [(e_b2, true), (e_v3, true), (e_t2, false), (e_v2, false)],
        Vec3::new(0.0, 1.0, 0.0),
        oy + 1.0,
    );

    let left = mk(
        topo,
        [(e_b3, true), (e_v0, true), (e_t3, false), (e_v3, false)],
        Vec3::new(-1.0, 0.0, 0.0),
        -ox,
    );

    let right = mk(
        topo,
        [(e_b1, true), (e_v2, true), (e_t1, false), (e_v1, false)],
        Vec3::new(1.0, 0.0, 0.0),
        ox + 1.0,
    );

    let shell = Shell::new(vec![bottom, top, front, back, left, right]).expect("test shell");
    let shell_id = topo.add_shell(shell);
    topo.add_solid(Solid::new(shell_id, vec![]))
}

/// Creates a unit cube solid at the origin with manifold shared edges.
///
/// Equivalent to `make_unit_cube_manifold_at(topo, 0.0, 0.0, 0.0)`.
///
/// # Panics
///
/// Panics if any topology construction fails.
#[must_use]
pub fn make_unit_cube_manifold(topo: &mut Topology) -> SolidId {
    make_unit_cube_manifold_at(topo, 0.0, 0.0, 0.0)
}

/// Helper: create a rectangular face from 4 vertex IDs on a given plane.
fn make_quad_face(
    topo: &mut Topology,
    v0: VertexId,
    v1: VertexId,
    v2: VertexId,
    v3: VertexId,
    normal: Vec3,
    d: f64,
) -> FaceId {
    let e0 = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
    let e1 = topo.add_edge(Edge::new(v1, v2, EdgeCurve::Line));
    let e2 = topo.add_edge(Edge::new(v2, v3, EdgeCurve::Line));
    let e3 = topo.add_edge(Edge::new(v3, v0, EdgeCurve::Line));

    let wire = Wire::new(
        vec![
            OrientedEdge::new(e0, true),
            OrientedEdge::new(e1, true),
            OrientedEdge::new(e2, true),
            OrientedEdge::new(e3, true),
        ],
        true,
    )
    .expect("test wire creation should not fail");

    let wid = topo.add_wire(wire);
    topo.add_face(Face::new(wid, vec![], FaceSurface::Plane { normal, d }))
}

/// Creates a unit cube solid with vertices at (0,0,0) to (1,1,1).
///
/// **Non-manifold**: The cube has 8 vertices, 24 edges (4 per face, not shared
/// — simplified construction for testing), 6 faces, 1 shell, and 1 solid.
/// For a manifold cube with shared edges, use [`make_unit_cube_manifold`].
///
/// # Panics
///
/// Panics if any topology construction fails.
#[must_use]
pub fn make_unit_cube_non_manifold(topo: &mut Topology) -> SolidId {
    // 8 vertices of the unit cube.
    let v000 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), TOL));
    let v100 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), TOL));
    let v110 = topo.add_vertex(Vertex::new(Point3::new(1.0, 1.0, 0.0), TOL));
    let v010 = topo.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 0.0), TOL));
    let v001 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 1.0), TOL));
    let v101 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 1.0), TOL));
    let v111 = topo.add_vertex(Vertex::new(Point3::new(1.0, 1.0, 1.0), TOL));
    let v011 = topo.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 1.0), TOL));

    // 6 faces (each has its own edges — simplified for testing).
    // Bottom (z=0): v000, v100, v110, v010  normal -Z
    let bottom = make_quad_face(topo, v000, v010, v110, v100, Vec3::new(0.0, 0.0, -1.0), 0.0);
    // Top (z=1): v001, v101, v111, v011  normal +Z
    let top = make_quad_face(topo, v001, v101, v111, v011, Vec3::new(0.0, 0.0, 1.0), 1.0);
    // Front (y=0): v000, v100, v101, v001  normal -Y
    let front = make_quad_face(topo, v000, v100, v101, v001, Vec3::new(0.0, -1.0, 0.0), 0.0);
    // Back (y=1): v010, v110, v111, v011  normal +Y
    let back = make_quad_face(topo, v010, v110, v111, v011, Vec3::new(0.0, 1.0, 0.0), 1.0);
    // Left (x=0): v000, v010, v011, v001  normal -X
    let left = make_quad_face(topo, v000, v010, v011, v001, Vec3::new(-1.0, 0.0, 0.0), 0.0);
    // Right (x=1): v100, v110, v111, v101  normal +X
    let right = make_quad_face(topo, v100, v110, v111, v101, Vec3::new(1.0, 0.0, 0.0), 1.0);

    let shell = Shell::new(vec![bottom, top, front, back, left, right])
        .expect("test shell creation should not fail");
    let shell_id = topo.add_shell(shell);

    topo.add_solid(Solid::new(shell_id, vec![]))
}

/// The unit cylinder about +Z with its `u = 0` ruling along +X, the carrier
/// of the seam fixtures below ([`make_seam_cylinder_face`],
/// [`make_ringed_cylinder_face`]).
fn unit_cylinder() -> FaceSurface {
    use remus_math::surfaces::CylindricalSurface;
    FaceSurface::Cylinder(
        CylindricalSurface::with_ref_dir(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    )
}

/// The point of the unit cylinder `du` round from its `u = 0` ruling
/// (wrapped into one turn) at height `v`.
#[must_use]
pub fn unit_cylinder_point(du: f64, v: f64) -> Point3 {
    let u = du.rem_euclid(std::f64::consts::TAU);
    Point3::new(u.cos(), u.sin(), v)
}

/// An arc of the unit cylinder's circle at height `z` from `from` to `to`
/// (both on that circle), turning `+sweep` round +Z from angle `start`.
/// Stored from `from` to `to` with an ascending trim, or from `to` back to
/// `from` with a descending trim (the same arc, the opposite stored sense)
/// when `descending`: the caller uses the edge forward for the `+Z` turn in
/// the first case, reversed in the second.
fn unit_circle_arc(
    topo: &mut Topology,
    z: f64,
    from: VertexId,
    to: VertexId,
    start: f64,
    sweep: f64,
    descending: bool,
) -> EdgeId {
    use remus_math::curves::Circle3D;
    let circle = Circle3D::new_with_ref(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        1.0,
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let edge = if descending {
        // The same circle, its trim running from the far end back.
        let mut edge = Edge::new(to, from, EdgeCurve::Circle(circle));
        edge.set_trim(Some((start + sweep, start)));
        edge
    } else {
        let mut edge = Edge::new(from, to, EdgeCurve::Circle(circle));
        edge.set_trim(Some((start, start + sweep)));
        edge
    };
    topo.add_edge(edge)
}

/// One hole of a [`SeamCylinderSpec`]: its corners in the `(du, v)` chart
/// (in wire order), joined by straight chart paths.
#[derive(Debug, Clone, Copy)]
pub struct SeamHole<'a> {
    /// The corners, `du` measured from the seam.
    pub corners: &'a [(f64, f64)],
    /// Whether the paths leaving and arriving at a corner on the seam
    /// (`du = 0`) start and end tangent to it.
    pub seam_tangent: bool,
}

/// A cylinder wall with holes touching its doubled seam, for
/// [`make_seam_cylinder_face`].
#[derive(Debug, Clone, Copy)]
pub struct SeamCylinderSpec<'a> {
    /// Heights strictly between 0 and [`SeamCylinder::HEIGHT`] where the
    /// seam is split into separate edges (each a vertex a hole can share).
    pub seam_splits: &'a [f64],
    /// The holes, in the face's inner-wire order.
    pub holes: &'a [SeamHole<'a>],
    /// The edge the stored outer wire starts from.
    pub outer_start: usize,
    /// Store both rims with descending trims and use them reversed: the
    /// same face, the opposite stored sense.
    pub descending_rims: bool,
}

/// A face from [`make_seam_cylinder_face`].
#[derive(Debug, Clone)]
pub struct SeamCylinder {
    /// The face.
    pub face: FaceId,
    /// The outer wire's edges in their stored order.
    pub outer_edges: Vec<OrientedEdge>,
    /// Each hole's edges, in wire order.
    pub hole_edges: Vec<Vec<EdgeId>>,
}

impl SeamCylinder {
    /// The wall's height.
    pub const HEIGHT: f64 = 4.0;
}

/// The unit cylinder wall about +Z from `z = 0` to `z = 4` with holes
/// touching its doubled seam.
///
/// The outer wire is the usual doubled seam (bottom circle, seam up, top
/// circle back, seam down, the seam split at `spec.seam_splits`); hole
/// corners may lie on the seam's vertices (`du = 0` at the bottom, a split
/// or the top). The outer walk passes every seam vertex twice, once on each
/// side of the cut-open chart.
///
/// Each hole path is a degree-two B-spline whose control points lie on the
/// wall along the straight chart path; with `seam_tangent`, the control
/// point next to a seam corner is moved onto the seam, so the path leaves
/// (or arrives) along it.
///
/// # Panics
///
/// Panics if construction fails (it does not for corners on the wall).
#[must_use]
pub fn make_seam_cylinder_face(topo: &mut Topology, spec: &SeamCylinderSpec<'_>) -> SeamCylinder {
    use remus_math::nurbs::curve::NurbsCurve;
    use std::f64::consts::TAU;

    let point = unit_cylinder_point;
    let height = SeamCylinder::HEIGHT;
    let mut levels = vec![0.0];
    levels.extend_from_slice(spec.seam_splits);
    levels.push(height);
    let seam_vertices: Vec<VertexId> = levels
        .iter()
        .map(|&v| topo.add_vertex(Vertex::new(point(0.0, v), TOL)))
        .collect();
    let (bottom_v, top_v) = (seam_vertices[0], seam_vertices[levels.len() - 1]);
    let descending = spec.descending_rims;
    let bottom = unit_circle_arc(topo, 0.0, bottom_v, bottom_v, 0.0, TAU, descending);
    let top = unit_circle_arc(topo, height, top_v, top_v, 0.0, TAU, descending);
    let seams: Vec<EdgeId> = seam_vertices
        .windows(2)
        .map(|pair| topo.add_edge(Edge::new(pair[0], pair[1], EdgeCurve::Line)))
        .collect();

    let mut outer_edges = vec![OrientedEdge::new(bottom, !descending)];
    outer_edges.extend(seams.iter().map(|&seam| OrientedEdge::new(seam, true)));
    outer_edges.push(OrientedEdge::new(top, descending));
    outer_edges.extend(
        seams
            .iter()
            .rev()
            .map(|&seam| OrientedEdge::new(seam, false)),
    );
    let len = outer_edges.len();
    outer_edges.rotate_left(spec.outer_start % len);
    let outer = topo.add_wire(Wire::new(outer_edges.clone(), true).unwrap());

    // Corners name seam vertices by their exact chart coordinates.
    #[allow(clippy::float_cmp)]
    let seam_level = |corner: (f64, f64)| -> Option<usize> {
        (corner.0 == 0.0)
            .then(|| levels.iter().position(|&v| v == corner.1))
            .flatten()
    };
    let mut hole_edges = Vec::new();
    let mut inner = Vec::new();
    for hole in spec.holes {
        let vertices: Vec<VertexId> = hole
            .corners
            .iter()
            .map(|&corner| {
                seam_level(corner).map_or_else(
                    || topo.add_vertex(Vertex::new(point(corner.0, corner.1), TOL)),
                    |level| seam_vertices[level],
                )
            })
            .collect();
        let n = hole.corners.len();
        let mut edges = Vec::with_capacity(n);
        for i in 0..n {
            let (a, b) = (hole.corners[i], hole.corners[(i + 1) % n]);
            let count = 33_u32;
            let span = f64::from(count - 1);
            let mut points: Vec<Point3> = (0..count)
                .map(|k| {
                    let s = f64::from(k) / span;
                    point((b.0 - a.0).mul_add(s, a.0), (b.1 - a.1).mul_add(s, a.1))
                })
                .collect();
            if hole.seam_tangent {
                let along = |s: f64, du: f64| point(du, (b.1 - a.1).mul_add(s, a.1));
                if seam_level(a).is_some() {
                    points[1] = along(1.0 / span, a.0);
                }
                if seam_level(b).is_some() {
                    points[count as usize - 2] = along((span - 1.0) / span, b.0);
                }
            }
            let interior = count as usize - 3;
            let mut knots = vec![0.0; 3];
            #[allow(clippy::cast_precision_loss)]
            knots.extend((1..=interior).map(|k| k as f64 / (interior + 1) as f64));
            knots.extend([1.0; 3]);
            let weights = vec![1.0; points.len()];
            let curve = NurbsCurve::new(2, knots, points, weights).unwrap();
            let mut edge = Edge::new(
                vertices[i],
                vertices[(i + 1) % n],
                EdgeCurve::NurbsCurve(curve),
            );
            edge.set_trim(Some((0.0, 1.0)));
            edges.push(topo.add_edge(edge));
        }
        inner.push(
            topo.add_wire(
                Wire::new(
                    edges.iter().map(|&e| OrientedEdge::new(e, true)).collect(),
                    true,
                )
                .unwrap(),
            ),
        );
        hole_edges.push(edges);
    }
    let face = topo.add_face(Face::new(outer, inner, unit_cylinder()));
    SeamCylinder {
        face,
        outer_edges,
        hole_edges,
    }
}

/// A boss-wall-like cylinder face for [`make_ringed_cylinder_face`].
///
/// The outer wire is the bottom rim alone, and the slit up the seam and the
/// top rim are separate inner cycles touching it, as face unification leaves
/// a boss wall's lower part, seam slit and upper ring.
#[derive(Debug, Clone, Copy)]
#[allow(clippy::struct_excessive_bools)]
pub struct RingedCylinderSpec {
    /// Arcs the bottom rim (the outer wire) is split into, `≥ 1`.
    pub outer_arcs: usize,
    /// The edge the stored outer wire starts from.
    pub outer_start: usize,
    /// Arcs the top rim is split into, `≥ 1`.
    pub ring_arcs: usize,
    /// The edge the stored ring starts from.
    pub ring_start: usize,
    /// Reach the ring along a ruling from the slit's tip at `z = 2` (the
    /// slit then ends there), as a boss wall's ring is reached; otherwise
    /// the slit runs to the top and the ring is the bare rim.
    pub tail: bool,
    /// Store every rim arc with a descending trim and use it reversed.
    pub descending_rims: bool,
    /// Turn the ring the same way round the axis as the outer wire (so the
    /// joined walk winds twice and bounds no chart region).
    pub ring_winds_with_outer: bool,
    /// Store the ring before the slit among the inner wires.
    pub ring_first: bool,
    /// Store the bottom rim (the outer wire) as one exact rational NURBS
    /// circle, its four quarter spans at `t` in `[0, 0.002]`, `[0.002,
    /// 0.004]`, `[0.004, 0.006]` and `[0.006, 1]`, instead of arcs.
    pub outer_nurbs: bool,
    /// Raise the top rim's `k`-th arc (its circle and its start vertex) by
    /// `k × ring_lift`, so consecutive arcs differ by `ring_lift` in height
    /// and the first and last by `(ring_arcs − 1) × ring_lift`.
    pub ring_lift: f64,
    /// With `outer_nurbs`, store the bottom rim's NURBS circle reversed
    /// (control points and weights in reverse order, knots mirrored to
    /// `1 − t`) with the descending trim `(1, 0)`, so the edge still runs
    /// the same way round the axis: the same rim in another encoding.
    pub outer_nurbs_descending: bool,
    /// Add a second doubled ruling at `u = π/2` from the bottom rim to the
    /// top rim, stored at this position among the inner wires. The bottom
    /// rim must be arcs and both rims split into a multiple of four arcs,
    /// with no `ring_lift`, so both have a vertex there.
    pub second_slit: Option<usize>,
}

/// A face from [`make_ringed_cylinder_face`].
#[derive(Debug, Clone)]
pub struct RingedCylinder {
    /// The face: the unit cylinder wall about +Z from `z = 0` to `z = 4`.
    pub face: FaceId,
    /// The slit's ruling edge.
    pub slit: EdgeId,
    /// The ring's tail ruling, when it has one.
    pub tail: Option<EdgeId>,
}

impl RingedCylinder {
    /// The wall's height.
    pub const HEIGHT: f64 = 4.0;
}

/// See [`RingedCylinderSpec`].
///
/// # Panics
///
/// Panics if construction fails (it does not for counts `≥ 1`).
#[must_use]
pub fn make_ringed_cylinder_face(topo: &mut Topology, spec: &RingedCylinderSpec) -> RingedCylinder {
    use std::f64::consts::TAU;

    let point = unit_cylinder_point;
    let height = RingedCylinder::HEIGHT;
    let descending = spec.descending_rims;
    // A closed chain of `count` arcs at height `z` from the seam vertex
    // `seam`, turning +Z, as oriented edges; arc `k` raised by `k × lift`.
    let rim = |topo: &mut Topology, z: f64, seam: VertexId, count: usize, lift: f64| {
        #[allow(clippy::cast_precision_loss)]
        let step = TAU / count as f64;
        #[allow(clippy::cast_precision_loss)]
        let level = |k: usize| lift.mul_add(k as f64, z);
        let vertices: Vec<VertexId> = (0..count)
            .map(|k| {
                if k == 0 {
                    seam
                } else {
                    #[allow(clippy::cast_precision_loss)]
                    let du = step * k as f64;
                    topo.add_vertex(Vertex::new(point(du, level(k)), TOL))
                }
            })
            .collect();
        (0..count)
            .map(|k| {
                #[allow(clippy::cast_precision_loss)]
                let start = step * k as f64;
                let (from, to) = (vertices[k], vertices[(k + 1) % count]);
                let edge = unit_circle_arc(topo, level(k), from, to, start, step, descending);
                OrientedEdge::new(edge, !descending)
            })
            .collect::<Vec<_>>()
    };
    let reverse = |walk: Vec<OrientedEdge>| -> Vec<OrientedEdge> {
        walk.into_iter()
            .rev()
            .map(|oriented| OrientedEdge::new(oriented.edge(), !oriented.is_forward()))
            .collect()
    };

    let bottom_v = topo.add_vertex(Vertex::new(point(0.0, 0.0), TOL));
    let slit_top = if spec.tail { 2.0 } else { height };
    let slit_v = topo.add_vertex(Vertex::new(point(0.0, slit_top), TOL));
    let top_v = if spec.tail {
        topo.add_vertex(Vertex::new(point(0.0, height), TOL))
    } else {
        slit_v
    };

    let mut outer_edges = if spec.outer_nurbs {
        vec![OrientedEdge::new(
            nurbs_unit_circle(topo, bottom_v, spec.outer_nurbs_descending),
            true,
        )]
    } else {
        rim(topo, 0.0, bottom_v, spec.outer_arcs.max(1), 0.0)
    };
    // The vertex at `u = π/2` of a rim of `count` arcs (a multiple of four).
    let quarter_vertex = |topo: &Topology, edges: &[OrientedEdge]| {
        assert!(
            edges.len().is_multiple_of(4),
            "a second slit needs rims of 4k arcs"
        );
        let oriented = edges[edges.len() / 4];
        oriented.oriented_start(topo.edge(oriented.edge()).unwrap())
    };
    let bottom_quarter = spec.second_slit.map(|_| quarter_vertex(topo, &outer_edges));
    let len = outer_edges.len();
    outer_edges.rotate_left(spec.outer_start % len);
    let outer = topo.add_wire(Wire::new(outer_edges, true).unwrap());

    let slit = topo.add_edge(Edge::new(bottom_v, slit_v, EdgeCurve::Line));
    let slit_wire = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(slit, true),
                OrientedEdge::new(slit, false),
            ],
            true,
        )
        .unwrap(),
    );

    // The top rim is walked against +Z, as a primitive wall's top is.
    let top = rim(topo, height, top_v, spec.ring_arcs.max(1), spec.ring_lift);
    let second_slit = spec.second_slit.map(|position| {
        let top_quarter = quarter_vertex(topo, &top);
        let ruling = topo.add_edge(Edge::new(
            bottom_quarter.unwrap(),
            top_quarter,
            EdgeCurve::Line,
        ));
        let wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(ruling, true),
                    OrientedEdge::new(ruling, false),
                ],
                true,
            )
            .unwrap(),
        );
        (position, wire)
    });
    let mut top = if spec.ring_winds_with_outer {
        top
    } else {
        reverse(top)
    };
    let tail = spec
        .tail
        .then(|| topo.add_edge(Edge::new(slit_v, top_v, EdgeCurve::Line)));
    if let Some(tail) = tail {
        // The reversed rim starts and ends at the top seam vertex already.
        let mut ring = vec![OrientedEdge::new(tail, true)];
        ring.append(&mut top);
        ring.push(OrientedEdge::new(tail, false));
        top = ring;
    }
    let len = top.len();
    top.rotate_left(spec.ring_start % len);
    let ring_wire = topo.add_wire(Wire::new(top, true).unwrap());
    let mut inner = if spec.ring_first {
        vec![ring_wire, slit_wire]
    } else {
        vec![slit_wire, ring_wire]
    };
    if let Some((position, wire)) = second_slit {
        inner.insert(position.min(inner.len()), wire);
    }
    let face = topo.add_face(Face::new(outer, inner, unit_cylinder()));
    RingedCylinder { face, slit, tail }
}

/// The unit circle at `z = 0` from and back to `vertex` (on its `u = 0`
/// ruling), turning +Z, as one exact rational quadratic NURBS edge whose
/// first three quarter spans lie in `t ∈ [0, 0.006]`; or, `descending`,
/// that curve reversed (its last three quarter spans in `t ∈ [0.994, 1]`)
/// under the trim `(1, 0)`, which runs it the same way round.
fn nurbs_unit_circle(topo: &mut Topology, vertex: VertexId, descending: bool) -> EdgeId {
    use remus_math::nurbs::curve::NurbsCurve;
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let points = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ]
    .map(|(x, y)| Point3::new(x, y, 0.0))
    .to_vec();
    let weights = vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0];
    let knots = vec![
        0.0, 0.0, 0.0, 0.002, 0.002, 0.004, 0.004, 0.006, 0.006, 1.0, 1.0, 1.0,
    ];
    let (knots, points, weights, trim) = if descending {
        (
            knots.iter().rev().map(|t| 1.0 - t).collect(),
            points.into_iter().rev().collect(),
            weights.into_iter().rev().collect(),
            (1.0, 0.0),
        )
    } else {
        (knots, points, weights, (0.0, 1.0))
    };
    let curve = NurbsCurve::new(2, knots, points, weights).unwrap();
    let mut edge = Edge::new(vertex, vertex, EdgeCurve::NurbsCurve(curve));
    edge.set_trim(Some(trim));
    topo.add_edge(edge)
}

/// A partial cylinder wall (no periodic seam) with a doubled ruling, for
/// [`make_off_seam_slit_face`].
#[derive(Debug, Clone, Copy)]
pub struct OffSeamSlitSpec {
    /// The edge the stored outer wire (5 edges) starts from.
    pub outer_start: usize,
    /// The edge the stored slit (2 edges) starts from.
    pub slit_start: usize,
    /// The edge the stored pocket (4 edges) starts from.
    pub pocket_start: usize,
    /// Store the pocket before the slit among the inner wires.
    pub pocket_first: bool,
}

/// A partial unit cylinder wall about +Z over `u ∈ [0, 2]`, `z ∈ [0, 4]`,
/// with a slit and a separate pocket.
///
/// The bottom rim is split at `u = 1`, and a doubled ruling runs up from
/// there to `z = 1.5`: a slit touching the outer wire, on a wall whose
/// outer wire winds zero times round the axis, so it has no periodic seam
/// for the slit to lie on. The pocket covers `u ∈ [1.3, 1.7]`,
/// `z ∈ [2, 3]`.
///
/// # Panics
///
/// Panics if construction fails (it does not).
#[must_use]
pub fn make_off_seam_slit_face(topo: &mut Topology, spec: &OffSeamSlitSpec) -> FaceId {
    let vertex = |topo: &mut Topology, du: f64, v: f64| {
        topo.add_vertex(Vertex::new(unit_cylinder_point(du, v), TOL))
    };
    let a = vertex(topo, 0.0, 0.0);
    let b = vertex(topo, 1.0, 0.0);
    let c = vertex(topo, 2.0, 0.0);
    let d = vertex(topo, 2.0, 4.0);
    let e = vertex(topo, 0.0, 4.0);
    let tip = vertex(topo, 1.0, 1.5);
    let p1 = vertex(topo, 1.3, 2.0);
    let p2 = vertex(topo, 1.3, 3.0);
    let p3 = vertex(topo, 1.7, 3.0);
    let p4 = vertex(topo, 1.7, 2.0);
    let line = |topo: &mut Topology, from, to| topo.add_edge(Edge::new(from, to, EdgeCurve::Line));

    let ab = unit_circle_arc(topo, 0.0, a, b, 0.0, 1.0, false);
    let bc = unit_circle_arc(topo, 0.0, b, c, 1.0, 1.0, false);
    let cd = line(topo, c, d);
    let ed = unit_circle_arc(topo, 4.0, e, d, 0.0, 2.0, false);
    let ea = line(topo, e, a);
    let mut outer = vec![
        OrientedEdge::new(ab, true),
        OrientedEdge::new(bc, true),
        OrientedEdge::new(cd, true),
        OrientedEdge::new(ed, false),
        OrientedEdge::new(ea, true),
    ];
    let len = outer.len();
    outer.rotate_left(spec.outer_start % len);

    let slit_edge = line(topo, b, tip);
    let mut slit = vec![
        OrientedEdge::new(slit_edge, true),
        OrientedEdge::new(slit_edge, false),
    ];
    slit.rotate_left(spec.slit_start % 2);

    // Clockwise in the `(u, v)` chart, as a hole of the outer wire.
    let left = line(topo, p1, p2);
    let top = unit_circle_arc(topo, 3.0, p2, p3, 1.3, 0.4, false);
    let right = line(topo, p3, p4);
    let bottom = unit_circle_arc(topo, 2.0, p1, p4, 1.3, 0.4, false);
    let mut pocket = vec![
        OrientedEdge::new(left, true),
        OrientedEdge::new(top, true),
        OrientedEdge::new(right, true),
        OrientedEdge::new(bottom, false),
    ];
    pocket.rotate_left(spec.pocket_start % 4);

    let outer = topo.add_wire(Wire::new(outer, true).unwrap());
    let slit = topo.add_wire(Wire::new(slit, true).unwrap());
    let pocket = topo.add_wire(Wire::new(pocket, true).unwrap());
    let inner = if spec.pocket_first {
        vec![pocket, slit]
    } else {
        vec![slit, pocket]
    };
    topo.add_face(Face::new(outer, inner, unit_cylinder()))
}
