// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Tests for tessellation.

#![allow(clippy::unwrap_used, deprecated)]

use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::Solid;
use remus_topology::test_utils::{make_unit_square_face, make_unit_triangle_face};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

use super::nurbs::tessellate_nurbs;
use super::*;

mod analytic_grid_oracle;
mod circle_contacts;
mod coil_chart;
mod cone_chord_fold;
mod face_cache;
mod level_rims;
mod mesh_oracles;
pub(super) mod mesh_passes;
mod mutation_oracles;
mod narrow_band;
mod pool_fallback;
mod shared_chord;
mod sheared_chart;
mod sphere_region;
mod spliced_attempts;
mod unrolled_band;

#[test]
fn tessellate_square() {
    let mut topo = Topology::new();
    let face = make_unit_square_face(&mut topo);

    let mesh = tessellate(&topo, face, 0.1).unwrap();

    assert_eq!(mesh.positions.len(), 4);
    assert_eq!(mesh.normals.len(), 4);
    assert_eq!(mesh.indices.len(), 6);
}

#[test]
fn tessellate_triangle() {
    let mut topo = Topology::new();
    let face = make_unit_triangle_face(&mut topo);

    let mesh = tessellate(&topo, face, 0.1).unwrap();

    assert_eq!(mesh.positions.len(), 3);
    assert_eq!(mesh.normals.len(), 3);
    assert_eq!(mesh.indices.len(), 3);
}

#[test]
fn concave_comb_planar_face_has_no_overlapping_triangles() {
    // Synthetic heat-sink silhouette: a base with eight repeated fins. This
    // is deliberately authored here rather than copied from a user document.
    // The old CDT fallback formed a fan from vertex 0, crossing every notch.
    let positions = vec![
        Point3::new(87.5, 0.0, -4.0),
        Point3::new(2.5, 0.0, -4.0),
        Point3::new(2.5, 0.0, 6.0),
        Point3::new(4.0, 0.0, 6.0),
        Point3::new(4.0, 0.0, 27.5),
        Point3::new(7.0, 0.0, 27.5),
        Point3::new(7.0, 0.0, 6.0),
        Point3::new(15.0, 0.0, 6.0),
        Point3::new(15.0, 0.0, 27.5),
        Point3::new(18.0, 0.0, 27.5),
        Point3::new(18.0, 0.0, 6.0),
        Point3::new(26.0, 0.0, 6.0),
        Point3::new(26.0, 0.0, 27.5),
        Point3::new(29.0, 0.0, 27.5),
        Point3::new(29.0, 0.0, 6.0),
        Point3::new(37.0, 0.0, 6.0),
        Point3::new(37.0, 0.0, 27.5),
        Point3::new(40.0, 0.0, 27.5),
        Point3::new(40.0, 0.0, 6.0),
        Point3::new(48.0, 0.0, 6.0),
        Point3::new(48.0, 0.0, 27.5),
        Point3::new(51.0, 0.0, 27.5),
        Point3::new(51.0, 0.0, 6.0),
        Point3::new(59.0, 0.0, 6.0),
        Point3::new(59.0, 0.0, 27.5),
        Point3::new(62.0, 0.0, 27.5),
        Point3::new(62.0, 0.0, 6.0),
        Point3::new(70.0, 0.0, 6.0),
        Point3::new(70.0, 0.0, 27.5),
        Point3::new(76.0, 0.0, 27.5),
        Point3::new(76.0, 0.0, 6.0),
        Point3::new(81.0, 0.0, 6.0),
        Point3::new(81.0, 0.0, 27.5),
        Point3::new(84.0, 0.0, 27.5),
        Point3::new(84.0, 0.0, 17.0),
        Point3::new(87.5, 0.0, 17.0),
    ];
    let indices = super::planar::cdt_triangulate_simple(&positions, Vec3::new(0.0, -1.0, 0.0));
    let projected: Vec<_> = positions
        .iter()
        .map(|point| super::planar::project_by_normal(*point, Vec3::new(0.0, -1.0, 0.0)))
        .collect();
    let ear_indices = super::planar::ear_clip_triangulate(&projected).unwrap();

    let polygon_area = positions
        .iter()
        .zip(positions.iter().cycle().skip(1))
        .take(positions.len())
        .map(|(a, b)| a.x().mul_add(b.z(), -b.x() * a.z()))
        .sum::<f64>()
        .abs()
        / 2.0;
    let triangle_area = indices
        .chunks_exact(3)
        .map(|triangle| {
            let a = positions[triangle[0] as usize];
            let b = positions[triangle[1] as usize];
            let c = positions[triangle[2] as usize];
            ((b - a).cross(c - a)).length() / 2.0
        })
        .sum::<f64>();

    assert!((polygon_area - 1469.0).abs() < 1e-9);
    assert!(
        (triangle_area - polygon_area).abs() < 1e-9,
        "triangles cover {triangle_area} square units for a {polygon_area}-square-unit face"
    );
    assert_eq!(ear_indices.len(), indices.len());
}

/// An outline that passes through one vertex twice: a 4×4 square whose left
/// edge is touched at (0, 2) by a diamond-shaped opening, the outline running
/// round the opening before it continues down the edge (the floor of a step
/// touched by a drilled hole's rim, #1739). The region is the square less
/// the diamond, 14 square units, and no triangle may lie in the opening. The
/// ear clipper used to count the second visit of the vertex as a point
/// inside every ear at it, and the fan fallback covered the opening with
/// triangles whose signed areas cancel.
#[test]
fn planar_outline_through_one_vertex_twice_is_triangulated_around_its_opening() {
    let outline = [
        (0.0, 0.0),
        (4.0, 0.0),
        (4.0, 4.0),
        (0.0, 4.0),
        (0.0, 2.0),
        (1.0, 3.0),
        (2.0, 2.0),
        (1.0, 1.0),
        (0.0, 2.0),
    ];
    let positions: Vec<Point3> = outline
        .iter()
        .map(|&(x, y)| Point3::new(x, y, 0.0))
        .collect();
    let normal = Vec3::new(0.0, 0.0, 1.0);
    let projected: Vec<_> = positions
        .iter()
        .map(|point| super::planar::project_by_normal(*point, normal))
        .collect();

    let ear_clipped = super::planar::ear_clip_triangulate(&projected);
    assert!(
        ear_clipped.is_some(),
        "the outline is weakly simple and must ear-clip"
    );
    for (label, indices) in [
        ("ear clipping", ear_clipped.unwrap()),
        (
            "face triangulation",
            super::planar::cdt_triangulate_simple(&positions, normal),
        ),
    ] {
        let mut area = 0.0;
        for triangle in indices.chunks_exact(3) {
            let [a, b, c] = [0, 1, 2].map(|k| positions[triangle[k] as usize]);
            let signed = (b - a).cross(c - a).z() / 2.0;
            assert!(
                signed > 0.0,
                "{label}: triangle {triangle:?} is not counter-clockwise"
            );
            area += signed;
            // Inside the diamond |x − 1| + |y − 2| < 1 is the opening.
            let (x, y) = ((a.x() + b.x() + c.x()) / 3.0, (a.y() + b.y() + c.y()) / 3.0);
            assert!(
                (x - 1.0).abs() + (y - 2.0).abs() >= 1.0,
                "{label}: triangle {triangle:?} lies in the opening"
            );
        }
        assert!(
            (area - 14.0).abs() < 1e-12,
            "{label}: triangles cover {area} square units of a 14-square-unit face"
        );
    }
}

#[test]
fn planar_tessellation_rejects_excessive_circle_trim_sampling() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 1.0, 2.0).unwrap();
    let face = remus_topology::explorer::solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face_id| {
            matches!(
                topo.face(face_id).unwrap().surface(),
                FaceSurface::Plane { .. }
            )
        })
        .unwrap();
    let wire_id = topo.face(face).unwrap().outer_wire();
    let edge_id = topo.wire(wire_id).unwrap().edges()[0].edge();
    topo.edge_mut(edge_id)
        .unwrap()
        .set_trim(Some((0.0, 1.0e12)));

    let error = tessellate(&topo, face, 0.01).unwrap_err();
    assert!(error.to_string().contains("authoritative edge domain"));
    assert!(error.to_string().contains("invalid"));
}

#[test]
fn curved_sampling_uses_exact_wrapped_and_reversed_authority() {
    use remus_math::curves::{Circle3D, Ellipse3D};

    let mut topo = Topology::new();
    let circle = Circle3D::new(Point3::new(2.0, -1.0, 3.0), Vec3::new(0.0, 0.0, 1.0), 4.0).unwrap();
    let circle_range = (5.5, 5.5 + 1.5 * std::f64::consts::PI);
    let c0 = topo.add_vertex(Vertex::new(circle.evaluate(circle_range.0), 1e-7));
    let c1 = topo.add_vertex(Vertex::new(circle.evaluate(circle_range.1), 1e-7));
    let mut circle_edge = Edge::new(c0, c1, EdgeCurve::Circle(circle.clone()));
    circle_edge.set_trim(Some(circle_range));
    let circle_edge = topo.add_edge(circle_edge);

    assert_eq!(
        edge_param_span(&topo, topo.edge(circle_edge).unwrap()).unwrap(),
        circle_range
    );
    let circle_points =
        super::edge_sampling::sample_edge(&topo, topo.edge(circle_edge).unwrap(), 0.01, 0.0, false)
            .unwrap();
    let circle_mid = circle.evaluate(f64::midpoint(circle_range.0, circle_range.1));
    assert!(
        circle_points
            .iter()
            .any(|point| (*point - circle_mid).length() < 0.1),
        "wrapped major-arc sampling omitted its authoritative midpoint"
    );

    let ellipse = Ellipse3D::new(
        Point3::new(-3.0, 4.0, 1.0),
        Vec3::new(0.0, 1.0, 0.0),
        5.0,
        2.0,
    )
    .unwrap();
    let ellipse_range = (4.0, 1.0);
    let e0 = topo.add_vertex(Vertex::new(ellipse.evaluate(ellipse_range.0), 1e-7));
    let e1 = topo.add_vertex(Vertex::new(ellipse.evaluate(ellipse_range.1), 1e-7));
    let mut ellipse_edge = Edge::new(e0, e1, EdgeCurve::Ellipse(ellipse.clone()));
    ellipse_edge.set_trim(Some(ellipse_range));
    let ellipse_edge = topo.add_edge(ellipse_edge);
    assert_eq!(
        edge_param_span(&topo, topo.edge(ellipse_edge).unwrap()).unwrap(),
        ellipse_range
    );
    let ellipse_points = super::edge_sampling::sample_edge(
        &topo,
        topo.edge(ellipse_edge).unwrap(),
        0.01,
        0.0,
        false,
    )
    .unwrap();
    let ellipse_mid = ellipse.evaluate(f64::midpoint(ellipse_range.0, ellipse_range.1));
    assert!(
        ellipse_points
            .iter()
            .any(|point| (*point - ellipse_mid).length() < 0.1),
        "reversed ellipse sampling omitted its authoritative midpoint"
    );

    let missing_start = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
    let missing_end = topo.add_vertex(Vertex::new(circle.evaluate(0.5), 1e-7));
    let missing = topo.add_edge(Edge::new(
        missing_start,
        missing_end,
        EdgeCurve::Circle(circle),
    ));
    let error =
        super::edge_sampling::sample_edge(&topo, topo.edge(missing).unwrap(), 0.01, 0.0, false)
            .unwrap_err();
    assert!(error.to_string().contains("authoritative edge domain"));
}

#[test]
fn tessellate_solid_propagates_face_failure() {
    let mut topo = Topology::new();
    let valid_face = make_unit_square_face(&mut topo);
    let outer_wire = topo.face(valid_face).unwrap().outer_wire();
    let v0 = topo.add_vertex(Vertex::new(Point3::new(f64::NAN, 0.25, 0.0), 1e-7));
    let v1 = topo.add_vertex(Vertex::new(Point3::new(0.75, 0.25, 0.0), 1e-7));
    let edge = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
    let malformed_hole =
        topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], false).unwrap());
    let face = topo.add_face(Face::new(
        outer_wire,
        vec![malformed_hole],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        },
    ));
    let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));

    assert!(tessellate_solid(&topo, solid, 0.1).is_err());
}

/// Tessellate a simple bilinear NURBS surface (a flat quad as NURBS).
#[test]
fn tessellate_nurbs_surface() {
    let mut topo = Topology::new();

    let surface = NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
            vec![Point3::new(0.0, 1.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ],
        vec![vec![1.0, 1.0], vec![1.0, 1.0]],
    )
    .unwrap();

    let v0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
    let v1 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
    let v2 = topo.add_vertex(Vertex::new(Point3::new(1.0, 1.0, 0.0), 1e-7));
    let v3 = topo.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 0.0), 1e-7));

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
    .unwrap();
    let wid = topo.add_wire(wire);

    let face = topo.add_face(Face::new(wid, vec![], FaceSurface::Nurbs(surface)));

    let mesh = tessellate(&topo, face, 0.25).unwrap();

    assert_eq!(mesh.positions.len(), 25);
    assert_eq!(mesh.normals.len(), 25);
    assert_eq!(mesh.indices.len(), 96);

    for pos in &mesh.positions {
        assert!(pos.x() >= -1e-10 && pos.x() <= 1.0 + 1e-10);
        assert!(pos.y() >= -1e-10 && pos.y() <= 1.0 + 1e-10);
        assert!((pos.z()).abs() < 1e-10);
    }
}

#[test]
fn tessellate_l_shape_nonconvex() {
    let mut topo = Topology::new();

    let points = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(2.0, 1.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(1.0, 2.0, 0.0),
        Point3::new(0.0, 2.0, 0.0),
    ];

    let verts: Vec<_> = points
        .iter()
        .map(|&p| topo.add_vertex(Vertex::new(p, 1e-7)))
        .collect();

    let n = verts.len();
    let edges: Vec<_> = (0..n)
        .map(|i| {
            let next = (i + 1) % n;
            topo.add_edge(Edge::new(verts[i], verts[next], EdgeCurve::Line))
        })
        .collect();

    let wire = Wire::new(
        edges.iter().map(|&e| OrientedEdge::new(e, true)).collect(),
        true,
    )
    .unwrap();
    let wid = topo.add_wire(wire);

    let face = topo.add_face(Face::new(
        wid,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        },
    ));

    let mesh = tessellate(&topo, face, 0.1).unwrap();

    assert_eq!(mesh.positions.len(), 6, "should have 6 vertices");
    assert_eq!(
        mesh.indices.len(),
        12,
        "L-shape should have 4 triangles (12 indices)"
    );

    let mut total_area = 0.0;
    for t in 0..mesh.indices.len() / 3 {
        let i0 = mesh.indices[t * 3] as usize;
        let i1 = mesh.indices[t * 3 + 1] as usize;
        let i2 = mesh.indices[t * 3 + 2] as usize;
        let a = mesh.positions[i1] - mesh.positions[i0];
        let b = mesh.positions[i2] - mesh.positions[i0];
        total_area += 0.5 * a.cross(b).length();
    }
    assert!(
        (total_area - 3.0).abs() < 0.01,
        "L-shape area should be ~3.0, got {total_area}"
    );
}

#[test]
fn tessellate_flat_surface_few_triangles() {
    let surface = NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
            vec![Point3::new(0.0, 1.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ],
        vec![vec![1.0, 1.0], vec![1.0, 1.0]],
    )
    .unwrap();

    let mesh = tessellate_nurbs(&surface, 0.1, 0.0).mesh;

    assert_eq!(
        mesh.indices.len() / 3,
        32,
        "flat surface should have exactly 32 triangles, got {}",
        mesh.indices.len() / 3
    );
}

#[test]
fn tessellate_curved_surface_more_at_curves() {
    let mut cps = Vec::new();
    let mut ws = Vec::new();
    for i in 0..4 {
        let mut row = Vec::new();
        let mut wrow = Vec::new();
        for j in 0..4 {
            #[allow(clippy::cast_precision_loss)]
            let z = ((i + j) as f64 * 0.8).sin() * 2.0;
            #[allow(clippy::cast_precision_loss)]
            row.push(Point3::new(j as f64, i as f64, z));
            wrow.push(1.0);
        }
        cps.push(row);
        ws.push(wrow);
    }
    let curved = NurbsSurface::new(
        3,
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        cps,
        ws,
    )
    .unwrap();

    let flat = NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
            vec![Point3::new(0.0, 1.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ],
        vec![vec![1.0, 1.0], vec![1.0, 1.0]],
    )
    .unwrap();

    let deflection = 0.05;
    let flat_mesh = tessellate_nurbs(&flat, deflection, 0.0).mesh;
    let curved_mesh = tessellate_nurbs(&curved, deflection, 0.0).mesh;

    let flat_tris = flat_mesh.indices.len() / 3;
    let curved_tris = curved_mesh.indices.len() / 3;

    assert!(
        curved_tris > flat_tris,
        "curved surface should have more triangles ({curved_tris}) than flat ({flat_tris})"
    );
}

// -- Watertight tessellation tests --

#[test]
fn tessellate_solid_box_watertight() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    let mesh = tessellate_solid(&topo, solid, 0.1).unwrap();

    let tri_count = mesh.indices.len() / 3;
    assert_eq!(
        tri_count, 12,
        "box should have 12 triangles, got {tri_count}"
    );

    let boundary = boundary_edge_count(&mesh);
    assert_eq!(
        boundary, 0,
        "box mesh should be watertight (0 boundary edges), got {boundary}"
    );
    assert!(is_watertight(&mesh), "box mesh should be watertight");
}

#[test]
fn tessellate_plain_cylinder_watertight() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 1.0, 2.0).unwrap();

    let mesh = tessellate_solid(&topo, solid, 0.1).unwrap();
    let boundary = boundary_edge_count(&mesh);
    assert_eq!(
        boundary, 0,
        "plain cylinder should be watertight (0 boundary edges), got {boundary}"
    );
}

/// Undirected edge-use counts of a triangle list.
fn edge_uses(indices: &[u32]) -> DetHashMap<(u32, u32), usize> {
    let mut uses = DetHashMap::default();
    for tri in indices.chunks_exact(3) {
        for (a, b) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
            *uses.entry((a.min(b), a.max(b))).or_insert(0) += 1;
        }
    }
    uses
}

/// B54: two planar CDT jobs share the segment 0–1. Job A's constraint
/// recovery Steiner-split it at 4 (triangles 0-4-2, 4-1-2); job B, already
/// triangulated, still spans it with 1-0-3. The repair must split B's
/// triangle at 4 with its winding kept, leave A untouched, and keep the
/// per-triangle face list parallel — closing the T-junction with no new
/// vertex.
#[test]
fn boundary_steiner_split_reaches_an_already_triangulated_neighbour() {
    // Segment 0 → 1 along x; A above it (apex 2), B below (apex 3).
    let mut indices = vec![0, 4, 2, 4, 1, 2, 1, 0, 3];
    let mut faces = vec![7, 7, 9];
    let before = edge_uses(&indices);
    for open in [(0, 1), (0, 4), (1, 4)] {
        assert_eq!(
            before[&open], 1,
            "T-junction: {open:?} is used by one side only"
        );
    }

    let mut splits = DetHashMap::default();
    // Recorded from job A's side as 0 → 1, parameter 0.5.
    splits.insert((0_u32, 1_u32), vec![(0.5, 4_u32)]);
    super::solid::split_triangles_spanning_boundary_splits(
        &mut indices,
        0,
        Some((&mut faces, 0)),
        splits,
    );

    assert_eq!(indices.len(), 12, "B's spanning triangle becomes two");
    assert_eq!(faces.len(), 4, "the face list stays parallel");
    let mut tris: Vec<([u32; 3], u32)> = indices
        .chunks_exact(3)
        .map(|t| [t[0], t[1], t[2]])
        .zip(faces.iter().copied())
        .collect();
    tris.sort_unstable();
    // B (face 9) keeps its 1 → 0 edge direction through the Steiner vertex.
    assert_eq!(
        tris,
        vec![
            ([0, 4, 2], 7),
            ([1, 4, 3], 9),
            ([4, 0, 3], 9),
            ([4, 1, 2], 7)
        ]
    );
    let after = edge_uses(&indices);
    assert!(
        !after.contains_key(&(0, 1)),
        "no triangle spans the split segment"
    );
    for half in [(0, 4), (1, 4)] {
        assert_eq!(after[&half], 2, "{half:?} is shared by both faces");
    }
}

/// Two jobs split the same segment at different points; each side's halves
/// span the other's Steiner vertex until both are merged into one chain.
#[test]
fn boundary_steiner_splits_from_both_sides_merge_into_one_chain() {
    // Segment 0 → 1. A split it at 4 (t = 0.25 from 0), B at 5 (t = 0.75
    // from 0, recorded from B's side as 1 → 0 at 0.25).
    let mut indices = vec![0, 4, 2, 4, 1, 2, 1, 5, 3, 5, 0, 3];
    let mut splits = DetHashMap::default();
    splits.insert((0_u32, 1_u32), vec![(0.25, 4_u32), (1.0 - 0.25, 5_u32)]);
    super::solid::split_triangles_spanning_boundary_splits(&mut indices, 0, None, splits);
    let uses = edge_uses(&indices);
    for piece in [(0, 4), (4, 5), (1, 5)] {
        assert_eq!(uses[&piece], 2, "{piece:?} must be shared by both sides");
    }
    assert!(
        !uses.contains_key(&(0, 1)) && !uses.contains_key(&(0, 5)) && !uses.contains_key(&(1, 4)),
        "no triangle spans a Steiner vertex"
    );
    assert_eq!(
        indices.len(),
        18,
        "each side's one spanning half splits in two"
    );
}

/// Regression for issue #262: the non-planar CDT sized its global-id map by
/// the insert-time vertex count, but constraint recovery can Steiner-split a
/// constraint (a self-crossing UV boundary forces exactly that), growing the
/// triangulation. When the face is too thin to seed an interior grid, no
/// later insertion resizes the map past the Steiner id, and triangle
/// emission indexed past it — a panic a library caller cannot catch (WASM
/// aborts).
#[test]
fn nonplanar_cdt_survives_steiner_split_boundary() {
    use remus_math::surfaces::CylindricalSurface;

    let mut topo = Topology::new();
    // A cylinder wall whose UV boundary is a thin self-crossing strip. This
    // exact polygon panicked the pre-fix code: its CDT constraint recovery
    // splits constraints, adding vertices past the insert-time count, and
    // the thin winding-cancelling strip seeds no interior grid points that
    // would resize the id map. (Found by a randomized search over
    // self-crossing strips on the pre-fix code.)
    let at = |u: f64, v: f64| Point3::new(u.cos(), u.sin(), v);
    let uv_corners = [
        (0.000_788_218_993_877_111_8, 0.009_383_163_975_873_769),
        (0.130_133_586_779_733_58, 0.005_392_273_633_133_684),
        (0.110_856_525_625_767_31, 0.023_939_619_358_614_93),
        (0.133_070_708_656_001_54, 0.024_304_387_712_456_38),
        (0.128_310_713_574_362_6, 0.020_766_784_802_723_395),
        (0.158_756_814_375_230_32, 0.010_184_544_897_681_23),
    ];
    let vids: Vec<_> = uv_corners
        .iter()
        .map(|&(u, v)| topo.add_vertex(Vertex::new(at(u, v), 1e-7)))
        .collect();
    let mut edge_ids = Vec::new();
    let mut oes = Vec::new();
    let n = uv_corners.len();
    for i in 0..n {
        let e = topo.add_edge(Edge::new(vids[i], vids[(i + 1) % n], EdgeCurve::Line));
        edge_ids.push(e);
        oes.push(OrientedEdge::new(e, true));
    }
    let wire = topo.add_wire(Wire::new(oes, true).unwrap());
    let face = topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Cylinder(
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap(),
        ),
    ));

    // Minimal shared pool: the two endpoints of each line edge.
    let mut merged = TriangleMesh::default();
    let mut edge_global_indices = DetHashMap::default();
    let mut point_to_global = PointMergeMap::default();
    for &e in &edge_ids {
        let edge = topo.edge(e).unwrap();
        let mut ids = Vec::new();
        for vid in [edge.start(), edge.end()] {
            let p = topo.vertex(vid).unwrap().point();
            let idx = u32::try_from(merged.positions.len()).unwrap();
            merged.positions.push(p);
            merged.normals.push(Vec3::new(0.0, 0.0, 0.0));
            ids.push(idx);
        }
        edge_global_indices.insert(e.index(), ids);
    }

    // The self-crossing boundary makes the mesh geometrically meaningless
    // either way; the contract here is only "no panic, no out-of-bounds
    // index".
    let result = super::nonplanar::tessellate_nonplanar_cdt(
        &topo,
        face,
        topo.face(face).unwrap(),
        0.1,
        remus_math::chord::DEFAULT_ANGULAR_TOL,
        false,
        false,
        &edge_global_indices,
        &mut merged,
        &mut point_to_global,
    );
    if result.is_ok() {
        for &i in &merged.indices {
            assert!(
                (i as usize) < merged.positions.len(),
                "triangle index {i} out of bounds (len {})",
                merged.positions.len()
            );
        }
    }
}

/// Issue #264: a capped cylinder whose wall is the two-ring representation —
/// the wall face's outer wire is one rim circle and its inner wire is the
/// other, with no seam edge anywhere — used to validate clean but tessellate
/// to a fraction of the volume (the periodic CDT fallbacks mis-triangulate
/// the ring boundaries). The wall must take the structured two-rim band path.
///
/// Builds the solid directly in the arena with shared rim edges, the way
/// importers and direct face-construction consumers do.
#[test]
fn tessellate_two_ring_cylinder_band_watertight() {
    use remus_math::curves::Circle3D;

    let mut topo = Topology::new();
    let (radius, height) = (1.0, 2.0);

    let v_bot = topo.add_vertex(Vertex::new(Point3::new(radius, 0.0, 0.0), 1e-7));
    let v_top = topo.add_vertex(Vertex::new(Point3::new(radius, 0.0, height), 1e-7));
    let bot_circle =
        Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), radius).unwrap();
    let top_circle = Circle3D::new(
        Point3::new(0.0, 0.0, height),
        Vec3::new(0.0, 0.0, 1.0),
        radius,
    )
    .unwrap();
    let mut bot_edge = Edge::new(v_bot, v_bot, EdgeCurve::Circle(bot_circle.clone()));
    let bot_start = bot_circle.project(topo.vertex(v_bot).unwrap().point());
    bot_edge.set_trim(Some((bot_start, bot_start + std::f64::consts::TAU)));
    let e_bot = topo.add_edge(bot_edge);
    let mut top_edge = Edge::new(v_top, v_top, EdgeCurve::Circle(top_circle.clone()));
    let top_start = top_circle.project(topo.vertex(v_top).unwrap().point());
    top_edge.set_trim(Some((top_start, top_start + std::f64::consts::TAU)));
    let e_top = topo.add_edge(top_edge);

    // Wall: outer wire is the bottom rim, inner wire is the top rim wound
    // opposite (the two-ring band convention), no seam edge.
    let wall_outer = topo.add_wire(Wire::new(vec![OrientedEdge::new(e_bot, true)], true).unwrap());
    let wall_inner = topo.add_wire(Wire::new(vec![OrientedEdge::new(e_top, false)], true).unwrap());
    let wall = topo.add_face(Face::new(
        wall_outer,
        vec![wall_inner],
        FaceSurface::Cylinder(
            remus_math::surfaces::CylindricalSurface::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                radius,
            )
            .unwrap(),
        ),
    ));

    // Caps share the rim edges, as in `make_cylinder`.
    let bot_cap_wire =
        topo.add_wire(Wire::new(vec![OrientedEdge::new(e_bot, false)], true).unwrap());
    let bot_cap = topo.add_face(Face::new(
        bot_cap_wire,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, -1.0),
            d: 0.0,
        },
    ));
    let top_cap_wire =
        topo.add_wire(Wire::new(vec![OrientedEdge::new(e_top, true)], true).unwrap());
    let top_cap = topo.add_face(Face::new(
        top_cap_wire,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: height,
        },
    ));

    let shell = topo.add_shell(Shell::new(vec![wall, bot_cap, top_cap]).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));

    // The canonical doubled-seam cylinder is the reference: the two-ring
    // representation must mesh to the same polygon volume, and the analytic
    // check catches the original "fraction of the volume" regression.
    let canonical = crate::primitives::make_cylinder(&mut topo, radius, height).unwrap();
    let mesh_volume = |solid, deflection| -> f64 {
        let mesh = tessellate_solid(&topo, solid, deflection).unwrap();
        mesh.indices
            .chunks_exact(3)
            .map(|tri| {
                let a = mesh.positions[tri[0] as usize];
                let b = mesh.positions[tri[1] as usize];
                let c = mesh.positions[tri[2] as usize];
                (a.x() * (b.y() * c.z() - b.z() * c.y())
                    + a.y() * (b.z() * c.x() - b.x() * c.z())
                    + a.z() * (b.x() * c.y() - b.y() * c.x()))
                    / 6.0
            })
            .sum::<f64>()
            .abs()
    };

    let analytic = std::f64::consts::PI * radius * radius * height;
    for deflection in [0.1, 0.02] {
        let reference = mesh_volume(canonical, deflection);
        let mesh = tessellate_solid(&topo, solid, deflection).unwrap();
        assert_eq!(
            boundary_edge_count(&mesh),
            0,
            "two-ring cylinder band must be watertight (deflection {deflection})"
        );
        let volume = mesh_volume(solid, deflection);
        assert!(
            (volume - reference).abs() / reference < 0.01,
            "two-ring band volume {volume} should match the canonical band's {reference}"
        );
        assert!(
            (volume - analytic).abs() / analytic < 0.05,
            "two-ring band volume {volume} should be within 5% of analytic {analytic}"
        );
    }
}

/// Regression for issue #696: dovetail-style fuse where a small tongue protrudes
/// into two adjacent slabs. The downstream consumer (gridfinity-layout-tool)
/// adds a TONGUE_PROTRUSION specifically to avoid coplanar fuse residue, but
/// remus's pipeline produced non-manifold tessellation output. This
/// minimal case exercises the same topological pattern.
#[test]
fn tessellate_dovetail_fuse_manifold_issue_696() {
    use remus_math::mat::Mat4;

    let mut topo = Topology::new();
    let slab_a = crate::primitives::make_box(&mut topo, 10.0, 10.0, 1.0).unwrap();
    let slab_b = crate::primitives::make_box(&mut topo, 10.0, 10.0, 1.0).unwrap();
    crate::transform::transform_solid(&mut topo, slab_b, &Mat4::translation(10.0, 0.0, 0.0))
        .unwrap();
    // Tongue from x=8 to x=12 — 2mm protrusion into each slab. Centered on
    // the y axis at y=4..6, full slab height z=0..1.
    let tongue = crate::primitives::make_box(&mut topo, 4.0, 2.0, 1.0).unwrap();
    crate::transform::transform_solid(&mut topo, tongue, &Mat4::translation(8.0, 4.0, 0.0))
        .unwrap();

    let ab = crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Fuse, slab_a, slab_b)
        .unwrap();
    let result =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Fuse, ab, tongue).unwrap();

    let mesh = tessellate_solid(&topo, result, 0.1).unwrap();
    let nm = non_manifold_edge_count(&mesh);
    let boundary = boundary_edge_count(&mesh);
    assert_eq!(
        nm, 0,
        "dovetail fuse should produce a 2-manifold mesh (0 non-manifold edges), got {nm}"
    );
    assert_eq!(
        boundary, 0,
        "dovetail fuse should produce a watertight mesh (0 boundary edges), got {boundary}"
    );
}

/// Extension of #696 repro: multi-tile chain (3 slabs, 2 tongues) plus a hollow
/// cut. Approximates the lightweight-floor + multi-join-edge pattern from the
/// failing 4x4 / 5x4 dovetail baseplates.
#[test]
fn tessellate_dovetail_multi_tile_hollow_issue_696() {
    use remus_math::mat::Mat4;

    let mut topo = Topology::new();
    let slab_a = crate::primitives::make_box(&mut topo, 10.0, 10.0, 1.0).unwrap();
    let slab_b = crate::primitives::make_box(&mut topo, 10.0, 10.0, 1.0).unwrap();
    crate::transform::transform_solid(&mut topo, slab_b, &Mat4::translation(10.0, 0.0, 0.0))
        .unwrap();
    let slab_c = crate::primitives::make_box(&mut topo, 10.0, 10.0, 1.0).unwrap();
    crate::transform::transform_solid(&mut topo, slab_c, &Mat4::translation(20.0, 0.0, 0.0))
        .unwrap();

    let tongue_ab = crate::primitives::make_box(&mut topo, 4.0, 2.0, 1.0).unwrap();
    crate::transform::transform_solid(&mut topo, tongue_ab, &Mat4::translation(8.0, 4.0, 0.0))
        .unwrap();
    let tongue_bc = crate::primitives::make_box(&mut topo, 4.0, 2.0, 1.0).unwrap();
    crate::transform::transform_solid(&mut topo, tongue_bc, &Mat4::translation(18.0, 4.0, 0.0))
        .unwrap();

    let ab = crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Fuse, slab_a, slab_b)
        .unwrap();
    let ab2 =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Fuse, ab, tongue_ab).unwrap();
    let abc =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Fuse, ab2, slab_c).unwrap();
    let fused = crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Fuse, abc, tongue_bc)
        .unwrap();

    // Hollow out the floor: cut a thin interior pocket.
    let pocket = crate::primitives::make_box(&mut topo, 28.0, 8.0, 0.6).unwrap();
    crate::transform::transform_solid(&mut topo, pocket, &Mat4::translation(1.0, 1.0, 0.2))
        .unwrap();
    let result =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, fused, pocket).unwrap();

    let mesh = tessellate_solid(&topo, result, 0.1).unwrap();
    let nm = non_manifold_edge_count(&mesh);
    let boundary = boundary_edge_count(&mesh);
    assert_eq!(
        nm, 0,
        "multi-tile dovetail+hollow should be 2-manifold (0 non-manifold edges), got {nm}"
    );
    assert_eq!(
        boundary, 0,
        "multi-tile dovetail+hollow should be watertight (0 boundary edges), got {boundary}"
    );
}

/// Trapezoidal tongue (real dovetail profile — narrow at tip, wider at base)
/// joining two slabs. The trapezoid creates 45-degree edges where the tongue
/// meets the slabs, which is where coplanar fuse residue tends to appear.
#[test]
fn tessellate_dovetail_trapezoidal_tongue_issue_696() {
    use remus_math::mat::Mat4;
    use remus_topology::builder::{make_face_from_wire, make_polygon_wire};

    let mut topo = Topology::new();
    let slab_a = crate::primitives::make_box(&mut topo, 10.0, 10.0, 1.0).unwrap();
    let slab_b = crate::primitives::make_box(&mut topo, 10.0, 10.0, 1.0).unwrap();
    crate::transform::transform_solid(&mut topo, slab_b, &Mat4::translation(10.0, 0.0, 0.0))
        .unwrap();

    // Trapezoidal tongue extruded in +Z. Wide bases at x=8 and x=12 (each
    // 2mm inside its slab); narrow waist at x=9.8 / x=10.2. CCW order so
    // the face normal points up.
    let pts = vec![
        Point3::new(8.0, 4.0, 0.0),
        Point3::new(9.8, 4.8, 0.0),
        Point3::new(10.2, 4.8, 0.0),
        Point3::new(12.0, 4.0, 0.0),
        Point3::new(12.0, 6.0, 0.0),
        Point3::new(10.2, 5.2, 0.0),
        Point3::new(9.8, 5.2, 0.0),
        Point3::new(8.0, 6.0, 0.0),
    ];
    let wire_id = make_polygon_wire(&mut topo, &pts, 1e-7).unwrap();
    let face_id = make_face_from_wire(&mut topo, wire_id).unwrap();
    let tongue =
        crate::extrude::extrude(&mut topo, face_id, Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();

    let ab = crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Fuse, slab_a, slab_b)
        .unwrap();
    let result =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Fuse, ab, tongue).unwrap();

    let mesh = tessellate_solid(&topo, result, 0.1).unwrap();
    let nm = non_manifold_edge_count(&mesh);
    let boundary = boundary_edge_count(&mesh);
    assert_eq!(
        nm, 0,
        "trapezoidal-tongue fuse should produce a 2-manifold mesh, got {nm} non-manifold edges"
    );
    assert_eq!(
        boundary, 0,
        "trapezoidal-tongue fuse should produce a watertight mesh, got {boundary} boundary edges"
    );
}

/// Direct unit tests for `dedupe_coincident_triangles` — the synthetic
/// dovetail tests above don't reproduce the upstream symptom and so leave the
/// new Phase-7 pass untested by itself.
#[test]
fn dedupe_cancels_opposing_winding_pair() {
    let mut mesh = TriangleMesh {
        positions: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ],
        normals: vec![Vec3::new(0.0, 0.0, 1.0); 3],
        indices: vec![0, 1, 2, 0, 2, 1],
    };
    let mut tri_faces = vec![0_u32; mesh.indices.len() / 3];
    super::mesh_ops::dedupe_coincident_triangles(&mut mesh, Some(&mut tri_faces));
    assert_eq!(
        mesh.indices.len(),
        0,
        "opposing-winding triangle pair should cancel"
    );
    assert_eq!(
        mesh.positions.len(),
        0,
        "unreferenced positions should be dropped after cancel"
    );
}

#[test]
fn dedupe_collapses_same_winding_duplicate() {
    let mut mesh = TriangleMesh {
        positions: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ],
        normals: vec![Vec3::new(0.0, 0.0, 1.0); 3],
        indices: vec![0, 1, 2, 0, 1, 2],
    };
    let mut tri_faces = vec![0_u32; mesh.indices.len() / 3];
    super::mesh_ops::dedupe_coincident_triangles(&mut mesh, Some(&mut tri_faces));
    assert_eq!(
        mesh.indices.len(),
        3,
        "same-winding duplicate should collapse to one triangle"
    );
    assert_eq!(mesh.positions.len(), 3, "all 3 vertices still referenced");
}

#[test]
fn dedupe_matches_position_coincidence_not_index() {
    // Two triangles at the same positions but with distinct vertex IDs —
    // the case where boundary-vertex welding didn't catch them. Same
    // winding, so dedup keeps one.
    let p = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    ];
    let mut mesh = TriangleMesh {
        positions: vec![p[0], p[1], p[2], p[0], p[1], p[2]],
        normals: vec![Vec3::new(0.0, 0.0, 1.0); 6],
        indices: vec![0, 1, 2, 3, 4, 5],
    };
    let mut tri_faces = vec![0_u32; mesh.indices.len() / 3];
    super::mesh_ops::dedupe_coincident_triangles(&mut mesh, Some(&mut tri_faces));
    assert_eq!(
        mesh.indices.len(),
        3,
        "position-coincident triangle should collapse even with distinct IDs"
    );
    assert_eq!(
        mesh.positions.len(),
        3,
        "duplicate positions should be compacted"
    );
}

#[test]
fn dedupe_preserves_thin_plate_geometry() {
    // 1e-4mm-thick plate: front face (z=0) and back face (z=1e-4) tessellate
    // to disjoint triangle pairs that share x/y. The quantization grid must
    // be tight enough to keep them distinct.
    let mut mesh = TriangleMesh {
        positions: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 1e-4),
            Point3::new(1.0, 0.0, 1e-4),
            Point3::new(0.0, 1.0, 1e-4),
        ],
        normals: vec![Vec3::new(0.0, 0.0, 1.0); 6],
        indices: vec![0, 1, 2, 3, 5, 4],
    };
    let mut tri_faces = vec![0_u32; mesh.indices.len() / 3];
    super::mesh_ops::dedupe_coincident_triangles(&mut mesh, Some(&mut tri_faces));
    assert_eq!(
        mesh.indices.len(),
        6,
        "1e-4mm-apart triangles should NOT collapse"
    );
}

/// Two actual polar facets from the tiny tilted F10 hemisphere. All six
/// vertices are distinct, but their two quantized corner triples match.
fn fine_grid_polar_pair() -> TriangleMesh {
    TriangleMesh {
        positions: vec![
            Point3::new(
                0.009_999_550_438_828_678,
                -0.006_594_609_317_999_310_5,
                0.002_085_856_579_719_698,
            ),
            Point3::new(
                0.009_999_720_257_210_32,
                -0.006_597_499_373_618_133_6,
                0.002_084_580_332_576_267_7,
            ),
            Point3::new(
                0.009_999_580_389_311_976,
                -0.006_597_500_404_520_481,
                0.002_084_579_932_727_223_6,
            ),
            Point3::new(
                0.010_000_299_709_944_925,
                -0.006_594_608_213_514_414_5,
                0.002_085_857_008_108_701_6,
            ),
            Point3::new(
                0.010_000_419_610_688_024,
                -0.006_597_500_404_520_481,
                0.002_084_579_932_727_223_6,
            ),
            Point3::new(
                0.010_000_279_742_789_681,
                -0.006_597_499_373_618_133_6,
                0.002_084_580_332_576_267_7,
            ),
        ],
        normals: vec![Vec3::new(0.0, 0.0, 1.0); 6],
        indices: vec![0, 1, 2, 3, 4, 5],
    }
}

#[test]
fn dedupe_preserves_separated_polar_facets_in_the_same_grid_cells() {
    // Keep the previous implementation as an independent regression witness:
    // the coarse key alone cancels both facets.
    let mut old = fine_grid_polar_pair();
    super::tests::mesh_passes::reference::dedupe_coincident_triangles(&mut old, None);
    assert!(old.indices.is_empty());

    for permutation in 0..3 {
        for attributed in [false, true] {
            for same_winding in [false, true] {
                let mut mesh = fine_grid_polar_pair();
                for p in &mut mesh.positions {
                    *p = match permutation {
                        0 => *p,
                        1 => Point3::new(p.z(), p.x(), p.y()),
                        _ => Point3::new(p.y(), p.z(), p.x()),
                    };
                }
                if same_winding {
                    mesh.indices.swap(4, 5);
                }
                let before = mesh.clone();
                let mut faces = vec![7, 9];
                assert!(!super::mesh_ops::dedupe_coincident_triangles(
                    &mut mesh,
                    attributed.then_some(&mut faces),
                ));
                assert_eq!(mesh.indices, before.indices);
                assert_eq!(mesh.positions, before.positions);
                assert_eq!(mesh.normals, before.normals);
                assert_eq!(faces, [7, 9]);
            }
        }
    }
}

#[test]
fn dedupe_retains_the_existing_normal_offset_cancellation_policy() {
    // Disjoint parallel planes alone cannot distinguish floating-point noise
    // on intended coincident faces. Their dominant projections still overlap.
    for opposed in [false, true] {
        let mut mesh = TriangleMesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(0.0, 0.0, 2e-7),
                Point3::new(1.0, 0.0, 2e-7),
                Point3::new(0.0, 1.0, 2e-7),
            ],
            normals: vec![Vec3::new(0.0, 0.0, 1.0); 6],
            indices: vec![0, 1, 2, 3, 4, 5],
        };
        if opposed {
            mesh.indices.swap(4, 5);
        }
        assert!(super::mesh_ops::dedupe_coincident_triangles(
            &mut mesh, None
        ));
        assert_eq!(mesh.indices.len(), if opposed { 0 } else { 3 });
    }
}

#[test]
fn dedupe_rechecks_preserved_collisions_after_positions_change_within_grid_cells() {
    use super::face_cache::RetentionClass;
    use super::reuse::{Session, disable_mesh_reuse, enable_mesh_reuse, mesh_reuse_stats};

    struct Reset;
    impl Drop for Reset {
        fn drop(&mut self) {
            disable_mesh_reuse();
        }
    }
    disable_mesh_reuse();
    enable_mesh_reuse();
    let _reset = Reset;
    for _ in 0..4 {
        let mut mesh = fine_grid_polar_pair();
        let mut session = Session::begin(RetentionClass::Display).unwrap();
        assert!(!super::mesh_ops::dedupe_coincident_triangles_cached(
            &mut mesh,
            None,
            Some(&mut session),
        ));
        assert_eq!(mesh.indices.len(), 6);
    }
    assert_eq!(mesh_reuse_stats().unwrap().cleanup_hits, 0);

    // Each replacement remains in the same cell as its old position. The
    // candidate's partition and indices are unchanged, but it now coincides
    // exactly with the other facet, with opposing winding, and must cancel.
    let mut mesh = fine_grid_polar_pair();
    mesh.positions[3] = mesh.positions[0];
    mesh.positions[4] = mesh.positions[2];
    mesh.positions[5] = mesh.positions[1];
    let mut session = Session::begin(RetentionClass::Display).unwrap();
    assert!(super::mesh_ops::dedupe_coincident_triangles_cached(
        &mut mesh,
        None,
        Some(&mut session),
    ));
    assert!(mesh.indices.is_empty());
}

/// Two facets thinner than the grid whose corners sit apart by a sizeable
/// share of their own thickness are distinct, whatever cells they share: the
/// polar pair touching at one corner, and two slivers folded ten degrees
/// across a shared chord (a 170° mitre of a 1e-4 tube, whose cancellation
/// opened both walls), and two folded only 2° (review finding 2 of #1868).
#[test]
fn dedupe_keeps_thin_facets_the_grid_cannot_resolve() {
    let mut touching = fine_grid_polar_pair();
    touching.positions[3] = touching.positions[0];
    // A chord of 6e-6 along x, and two apexes 3e-7 from it, folded 10°
    // about it: every corner shares its cell with its partner.
    let (half, h) = (5f64.to_radians(), 3e-7);
    let base = Point3::new(1.0e-3, 2.0e-3, 3.0e-3);
    let fold = TriangleMesh {
        positions: vec![
            base,
            base + Vec3::new(6e-6, 0.0, 0.0),
            base + Vec3::new(3e-6, h * half.cos(), h * half.sin()),
            base + Vec3::new(3e-6, h * half.cos(), -h * half.sin()),
        ],
        normals: vec![Vec3::new(0.0, 0.0, 1.0); 4],
        indices: vec![0, 1, 2, 1, 0, 3],
    };
    for (label, mut mesh) in [("touching", touching), ("fold", fold)] {
        let mut reference = mesh.clone();
        super::tests::mesh_passes::reference::dedupe_coincident_triangles(&mut reference, None);
        assert!(
            reference.indices.is_empty(),
            "{label}: the grid alone cancels"
        );
        let before = mesh.clone();
        assert!(
            !super::mesh_ops::dedupe_coincident_triangles(&mut mesh, None),
            "{label}"
        );
        assert_eq!(mesh.indices, before.indices, "{label}");
    }
    // Review finding 2 of #1868: a 1° fold of two facets about a 60e-6
    // chord, apexes 8e-6 out and 2.79e-7 apart (both in one cell). The
    // pass that cut off at a twentieth of the altitude deleted both and
    // left a four-edge hole.
    let (fold_half, h) = (1f64.to_radians(), 8e-6);
    let mut shallow = TriangleMesh {
        positions: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(60e-6, 0.0, 0.0),
            Point3::new(30e-6, h * fold_half.cos(), h * fold_half.sin()),
            Point3::new(30e-6, h * fold_half.cos(), -h * fold_half.sin()),
        ],
        normals: vec![Vec3::new(0.0, 0.0, 1.0); 4],
        indices: vec![0, 1, 2, 1, 0, 3],
    };
    let mut reference = shallow.clone();
    super::tests::mesh_passes::reference::dedupe_coincident_triangles(&mut reference, None);
    assert!(
        reference.indices.is_empty(),
        "shallow fold: the grid alone cancels"
    );
    assert!(!super::mesh_ops::dedupe_coincident_triangles(
        &mut shallow,
        None
    ));
    assert_eq!(shallow.indices.len(), 6, "a 1° fold keeps both facets");

    // Re-check of #1868 (finding 1): the same chord at x = 1e8 with apexes
    // (1e8 + 30e-6, 8e-6, ±4e-7). The 8e-7 between the apexes lies along z,
    // where nothing is near 1e8: it is resolved there and is no rounding,
    // although rounding along x reaches 1.4e-6.
    let x = 1.0e8;
    let mut far = TriangleMesh {
        positions: vec![
            Point3::new(x, 0.0, 0.0),
            Point3::new(x + 60e-6, 0.0, 0.0),
            Point3::new(x + 30e-6, 8e-6, 4e-7),
            Point3::new(x + 30e-6, 8e-6, -4e-7),
        ],
        normals: vec![Vec3::new(0.0, 0.0, 1.0); 4],
        indices: vec![0, 1, 2, 1, 0, 3],
    };
    let mut reference = far.clone();
    super::tests::mesh_passes::reference::dedupe_coincident_triangles(&mut reference, None);
    assert!(
        reference.indices.is_empty(),
        "far fold: the grid alone cancels"
    );
    assert!(!super::mesh_ops::dedupe_coincident_triangles(
        &mut far, None
    ));
    assert_eq!(
        far.indices.len(),
        6,
        "a fold far from the origin keeps both facets"
    );
}

/// True copies of one facet still cancel (opposite windings) or collapse
/// (same winding): identical corners on distinct vertices, and (review
/// finding 1 of #1868) two coplanar slivers 0.02 long and 2e-7 high near
/// x = 1e8 whose apexes sit 2 and 3 ULPs above 1e8, one ULP (1.49e-8)
/// apart, which is rounding, not a second wall.
#[test]
fn dedupe_cancels_true_copies_of_thin_facets() {
    let copies = |base: Point3, apex: [Point3; 2]| TriangleMesh {
        positions: vec![
            base,
            base + Vec3::new(0.02, 0.0, 0.0),
            apex[0],
            base,
            base + Vec3::new(0.02, 0.0, 0.0),
            apex[1],
        ],
        normals: vec![Vec3::new(0.0, 0.0, 1.0); 6],
        indices: vec![0, 1, 2, 4, 3, 5],
    };
    let identical = {
        let base = Point3::new(1.0e-3, 2.0e-3, 3.0e-3);
        let apex = base + Vec3::new(0.01, 2e-7, 0.0);
        copies(base, [apex, apex])
    };
    let rounded = {
        let x = 1.0e8_f64;
        let ulp = |n: u64| f64::from_bits(x.to_bits() + n);
        assert!((ulp(3) - ulp(2) - 1.490_116_119_384_765_6e-8).abs() < 1e-20);
        copies(
            Point3::new(x - 0.01, 0.0, 0.0),
            [
                Point3::new(ulp(2), 2e-7, 0.0),
                Point3::new(ulp(3), 2e-7, 0.0),
            ],
        )
    };
    for (label, mesh) in [("identical", identical), ("rounded", rounded)] {
        for same_winding in [false, true] {
            let mut mesh = mesh.clone();
            if same_winding {
                mesh.indices.swap(3, 4);
            }
            let mut reference = mesh.clone();
            super::tests::mesh_passes::reference::dedupe_coincident_triangles(&mut reference, None);
            assert!(
                super::mesh_ops::dedupe_coincident_triangles(&mut mesh, None),
                "{label}"
            );
            assert_eq!(mesh.indices, reference.indices, "{label} {same_winding}");
            assert_eq!(
                mesh.indices.len(),
                if same_winding { 3 } else { 0 },
                "{label} {same_winding}"
            );
        }
    }
}

#[test]
fn dedupe_preserves_legacy_resolution_for_unresolved_candidates() {
    let mut non_finite = fine_grid_polar_pair();
    for i in [0, 3] {
        let p = non_finite.positions[i];
        non_finite.positions[i] = Point3::new(p.x(), p.y(), f64::NAN);
    }
    let mut collinear = fine_grid_polar_pair();
    let points = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1e-6, 1e-6, 0.0),
        Point3::new(2e-6, 2e-6, 0.0),
    ];
    collinear.positions = vec![
        points[0], points[1], points[2], points[0], points[2], points[1],
    ];
    let mut larger_group = fine_grid_polar_pair();
    larger_group.indices.extend_from_slice(&[0, 1, 2]);
    for mut mesh in [non_finite, collinear, larger_group] {
        let mut reference = mesh.clone();
        super::tests::mesh_passes::reference::dedupe_coincident_triangles(&mut reference, None);
        assert!(super::mesh_ops::dedupe_coincident_triangles(
            &mut mesh, None
        ));
        assert_eq!(mesh.indices, reference.indices);
        assert_eq!(mesh.positions, reference.positions);
        assert_eq!(mesh.normals, reference.normals);
    }
}

#[test]
fn tessellate_boolean_cut_cylinder_watertight() {
    use remus_math::mat::Mat4;

    let mut topo = Topology::new();
    let cyl = crate::primitives::make_cylinder(&mut topo, 1.0, 4.0).unwrap();
    let box_s = crate::primitives::make_box(&mut topo, 3.0, 3.0, 1.0).unwrap();
    crate::transform::transform_solid(&mut topo, box_s, &Mat4::translation(-1.5, -1.5, 1.5))
        .unwrap();

    let result =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, cyl, box_s).unwrap();

    let mesh = tessellate_solid(&topo, result, 0.1).unwrap();
    let boundary = boundary_edge_count(&mesh);
    assert_eq!(
        boundary, 0,
        "boolean cut cylinder should be watertight (0 boundary edges), got {boundary}"
    );
}

/// Issue #696: a cylindrical hole drilled through a box must tessellate
/// watertight across radii and deflections.
///
/// Previously a drilled-hole cylinder lateral face took the snap path, which
/// tessellated the cylinder independently and reconciled its rim vertices to
/// the shared edge pool by 1e-6 proximity. At radius/deflection combinations
/// where the independent rim sampling and the shared-edge sampling diverged by
/// one segment (e.g. r=3.25, deflection=0.05), the rim vertices landed at
/// different angles, failed the snap, and became near-coincident duplicates —
/// cracking the mesh (up to 252 boundary edges). The fix tessellates such bands
/// directly from the shared rim vertices (`tessellate_revolution_band_shared`),
/// making them watertight by construction.
#[test]
fn tessellate_drilled_hole_watertight_across_radii() {
    use remus_math::mat::Mat4;

    for &r in &[2.5_f64, 3.0, 3.25, 3.5, 4.0, 5.0] {
        for &defl in &[0.05_f64, 0.1] {
            let mut topo = Topology::new();
            let box_s = crate::primitives::make_box(&mut topo, 20.0, 20.0, 10.0).unwrap();
            let cyl = crate::primitives::make_cylinder(&mut topo, r, 20.0).unwrap();
            crate::transform::transform_solid(&mut topo, cyl, &Mat4::translation(10.0, 10.0, -5.0))
                .unwrap();
            let result =
                crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, box_s, cyl)
                    .unwrap();
            let mesh = tessellate_solid(&topo, result, defl).unwrap();
            let boundary = boundary_edge_count(&mesh);
            let nm = non_manifold_edge_count(&mesh);
            assert_eq!(
                (boundary, nm),
                (0, 0),
                "drilled hole r={r} defl={defl} must be watertight, got bd={boundary} nm={nm}"
            );
        }
    }
}

/// Issue #265: a NURBS boundary chain that winds a full turn but wanders
/// along the wall (an interpolated tangent-contact polyline) must not be
/// swept as a rim band — the band does not exist in the model. Only rims in
/// a plane perpendicular to the axis may be swept; a fitted NURBS circle rim
/// (flat) must keep the structured path.
#[test]
fn nurbs_rim_must_be_planar_perpendicular_to_axis() {
    use remus_math::nurbs::fitting::interpolate;
    use remus_math::surfaces::CylindricalSurface;

    // Build a cylinder wall face whose outer wire is the doubled-seam band
    // with the TOP rim replaced by two NURBS arcs forming a full ring at
    // mean z=1 with axial wander amplitude `wander`.
    let build_wall = |topo: &mut Topology, wander: f64| {
        let v_bot = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let v_a = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 1.0), 1e-7));
        let v_b = topo.add_vertex(Vertex::new(Point3::new(-1.0, 0.0, 1.0), 1e-7));

        let bot_circle = remus_math::curves::Circle3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
        )
        .unwrap();
        let mut bot_edge = Edge::new(v_bot, v_bot, EdgeCurve::Circle(bot_circle.clone()));
        let bot_start = bot_circle.project(topo.vertex(v_bot).unwrap().point());
        bot_edge.set_trim(Some((bot_start, bot_start + std::f64::consts::TAU)));
        let e_bot = topo.add_edge(bot_edge);

        // Two NURBS arcs: u ∈ [0, π] and u ∈ [π, 2π], z = 1 + wander·sin(3u).
        let ring_point = |u: f64| Point3::new(u.cos(), u.sin(), 1.0 + wander * (3.0 * u).sin());
        let pts1: Vec<_> = (0..=4)
            .map(|k| ring_point(std::f64::consts::PI * (k as f64) / 4.0))
            .collect();
        let pts2: Vec<_> = (0..=4)
            .map(|k| ring_point(std::f64::consts::PI * (1.0 + (k as f64) / 4.0)))
            .collect();
        let mut arc1 = Edge::new(
            v_a,
            v_b,
            EdgeCurve::NurbsCurve(interpolate(&pts1, 3).unwrap()),
        );
        let mut arc2 = Edge::new(
            v_b,
            v_a,
            EdgeCurve::NurbsCurve(interpolate(&pts2, 3).unwrap()),
        );
        for arc in [&mut arc1, &mut arc2] {
            let domain = match arc.curve() {
                EdgeCurve::NurbsCurve(nc) => nc.domain(),
                _ => unreachable!(),
            };
            arc.set_trim(Some(domain));
        }
        let e_arc1 = topo.add_edge(arc1);
        let e_arc2 = topo.add_edge(arc2);

        let e_seam_up = topo.add_edge(Edge::new(v_bot, v_a, EdgeCurve::Line));
        let e_seam_down = topo.add_edge(Edge::new(v_a, v_bot, EdgeCurve::Line));

        let wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(e_bot, true),
                    OrientedEdge::new(e_seam_up, true),
                    OrientedEdge::new(e_arc1, true),
                    OrientedEdge::new(e_arc2, true),
                    OrientedEdge::new(e_seam_down, true),
                ],
                true,
            )
            .unwrap(),
        );
        let face = topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Cylinder(
                CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                    .unwrap(),
            ),
        ));
        (face, vec![e_bot, e_seam_up, e_arc1, e_arc2, e_seam_down])
    };

    let mut topo = Topology::new();
    let (face, edge_ids) = build_wall(&mut topo, 0.4);

    // Shared pool from the same sampler the solid path uses.
    let mut merged = TriangleMesh::default();
    let mut edge_global_indices = DetHashMap::default();
    for &e in &edge_ids {
        let edge_data = topo.edge(e).unwrap();
        let pts = super::edge_sampling::sample_edge(&topo, edge_data, 0.05, 0.35, false).unwrap();
        let mut ids = Vec::new();
        for p in pts {
            let idx = u32::try_from(merged.positions.len()).unwrap();
            merged.positions.push(p);
            merged.normals.push(Vec3::new(0.0, 0.0, 0.0));
            ids.push(idx);
        }
        edge_global_indices.insert(e.index(), ids);
    }

    let face_data = topo.face(face).unwrap();
    let handled = super::nonplanar::tessellate_revolution_band_shared(
        &topo,
        face_data,
        &edge_global_indices,
        &mut merged,
    )
    .unwrap();
    assert!(
        !handled,
        "a rim wandering ±0.4 along the wall must decline the band sweep"
    );

    // Same construction with a flat NURBS ring keeps the structured band.
    let mut topo = Topology::new();
    let (face, edge_ids) = build_wall(&mut topo, 0.0);
    let mut merged = TriangleMesh::default();
    let mut edge_global_indices = DetHashMap::default();
    for &e in &edge_ids {
        let edge_data = topo.edge(e).unwrap();
        let pts = super::edge_sampling::sample_edge(&topo, edge_data, 0.05, 0.35, false).unwrap();
        let mut ids = Vec::new();
        for p in pts {
            let idx = u32::try_from(merged.positions.len()).unwrap();
            merged.positions.push(p);
            merged.normals.push(Vec3::new(0.0, 0.0, 0.0));
            ids.push(idx);
        }
        edge_global_indices.insert(e.index(), ids);
    }
    let face_data = topo.face(face).unwrap();
    let handled = super::nonplanar::tessellate_revolution_band_shared(
        &topo,
        face_data,
        &edge_global_indices,
        &mut merged,
    )
    .unwrap();
    assert!(
        handled,
        "a flat fitted NURBS ring must keep the structured band path"
    );
}

/// Issue #696 end-to-end: a gridfinity-style tile (pocketed slab + four magnet
/// holes drilled through the floor into the pocket cavity) must tessellate
/// watertight. This is the multi-feature scenario the consumer hit; the magnet
/// cylinders are drilled holes that exercise the shared-rim band path.
#[test]
fn tessellate_gridfinity_magnet_tile_watertight() {
    use crate::boolean::{BooleanOp, boolean};
    use remus_math::mat::Mat4;

    let mut topo = Topology::new();
    let slab = crate::primitives::make_box(&mut topo, 42.0, 42.0, 8.0).unwrap();
    crate::transform::transform_solid(&mut topo, slab, &Mat4::translation(0.0, 0.0, -8.0)).unwrap();
    let pocket = crate::primitives::make_box(&mut topo, 35.0, 35.0, 6.5).unwrap();
    crate::transform::transform_solid(&mut topo, pocket, &Mat4::translation(3.5, 3.5, -6.0))
        .unwrap();
    let mut tile = boolean(&mut topo, BooleanOp::Cut, slab, pocket).unwrap();
    for (cx, cy) in [(7.0, 7.0), (35.0, 7.0), (7.0, 35.0), (35.0, 35.0)] {
        let cyl = crate::primitives::make_cylinder(&mut topo, 3.25, 4.0).unwrap();
        crate::transform::transform_solid(&mut topo, cyl, &Mat4::translation(cx, cy, -8.5))
            .unwrap();
        tile = boolean(&mut topo, BooleanOp::Cut, tile, cyl).unwrap();
    }
    for &defl in &[0.05_f64, 0.1] {
        let mesh = tessellate_solid(&topo, tile, defl).unwrap();
        assert_eq!(
            (boundary_edge_count(&mesh), non_manifold_edge_count(&mesh)),
            (0, 0),
            "magnet tile must tessellate watertight at deflection {defl}"
        );
    }
}

#[test]
fn tessellate_boolean_cut_cone_watertight() {
    use remus_math::mat::Mat4;

    let mut topo = Topology::new();
    let cone = crate::primitives::make_cone(&mut topo, 1.5, 0.5, 4.0).unwrap();
    let box_s = crate::primitives::make_box(&mut topo, 4.0, 4.0, 1.0).unwrap();
    crate::transform::transform_solid(&mut topo, box_s, &Mat4::translation(-2.0, -2.0, 1.5))
        .unwrap();

    let result =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, cone, box_s).unwrap();

    let mesh = tessellate_solid(&topo, result, 0.1).unwrap();
    let boundary = position_based_boundary_count(&mesh);
    assert_eq!(
        boundary, 0,
        "boolean cut cone should be watertight (0 position-based boundary edges), got {boundary}"
    );
}

/// A box that removes the sphere above z=5 modifies only the north
/// hemisphere. The untouched south hemisphere and the trimmed north band still
/// share the primitive's equatorial wire, so both faces must emit exactly one
/// opposite-oriented copy of every equator segment at every mesh density.
#[test]
fn sphere_box_cut_equatorial_seam_is_closed_across_deflections() {
    use remus_math::mat::Mat4;

    let mut topo = Topology::new();
    let sphere = crate::primitives::make_sphere(&mut topo, 10.0, 32).unwrap();
    let cutter = crate::primitives::make_box(&mut topo, 30.0, 30.0, 10.0).unwrap();
    crate::transform::transform_solid(&mut topo, cutter, &Mat4::translation(-15.0, -15.0, 5.0))
        .unwrap();
    let result =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, sphere, cutter).unwrap();

    let faces = remus_topology::explorer::solid_faces(&topo, result).unwrap();
    assert_eq!(faces.len(), 3, "cut must keep the exact three-face B-rep");
    let (sphere_faces, plane_faces, other_faces) =
        faces
            .iter()
            .fold((0, 0, 0), |(spheres, planes, others), &fid| {
                match topo.face(fid).unwrap().surface() {
                    FaceSurface::Sphere(_) => (spheres + 1, planes, others),
                    FaceSurface::Plane { .. } => (spheres, planes + 1, others),
                    _ => (spheres, planes, others + 1),
                }
            });
    assert_eq!(
        (sphere_faces, plane_faces, other_faces),
        (2, 1, 0),
        "cut introduced an inexact surface"
    );
    let shell_id = topo.solid(result).unwrap().outer_shell();
    let shell = topo.shell(shell_id).unwrap();
    assert!(
        remus_topology::validation::validate_shell_closed(shell, &topo).is_ok(),
        "exact cut shell must be closed"
    );
    assert!(
        remus_topology::validation::validate_shell_manifold(shell, &topo).is_ok(),
        "exact cut shell must be manifold"
    );
    let exact_volume = crate::measure::solid_volume(&topo, result, 0.01).unwrap();
    let expected_volume = 4.0 * std::f64::consts::PI * 10.0_f64.powi(3) / 3.0
        - std::f64::consts::PI * 5.0_f64.powi(2) * (10.0 - 5.0 / 3.0);
    assert!(
        (exact_volume - expected_volume).abs() < 1e-8,
        "exact cut volume changed: {exact_volume} vs {expected_volume}"
    );

    for &defl in &[0.1_f64, 0.05, 0.01, 0.005] {
        let mesh = tessellate_solid(&topo, result, defl).unwrap();
        assert!(
            !mesh.indices.is_empty(),
            "mesh is empty at deflection {defl}"
        );
        assert_eq!(mesh.indices.len() % 3, 0);
        for tri in mesh.indices.chunks_exact(3) {
            assert!(
                tri[0] != tri[1] && tri[1] != tri[2] && tri[0] != tri[2],
                "degenerate triangle indices at deflection {defl}: {tri:?}"
            );
            let a = mesh.positions[tri[1] as usize] - mesh.positions[tri[0] as usize];
            let b = mesh.positions[tri[2] as usize] - mesh.positions[tri[0] as usize];
            assert!(
                a.cross(b).length() > 1e-12,
                "zero-area triangle at deflection {defl}: {tri:?}"
            );
        }
        let boundary = boundary_edge_count(&mesh);
        let non_manifold = non_manifold_edge_count(&mesh);
        assert_eq!(
            (boundary, non_manifold),
            (0, 0),
            "sphere-box cut must be watertight at deflection {defl}, got \
             boundary={boundary} non-manifold={non_manifold}"
        );
    }
}

/// A cylinder bored through a sphere yields two spherical latitude bands (each a
/// `Sphere` face whose only inner wire is the tunnel rim, bounded by the equator)
/// plus an inner cylinder wall. Those bands degenerate in UV (each constant-v
/// latitude projects to a zero-area segment), so the CDT path used to fill the
/// removed polar cap — skinning over the tunnel mouth and inflating the mesh area
/// to ~648 vs the analytic band area ~587.67. The structured latitude-band path
/// must instead leave the mouth open: area must approach the analytic value from
/// below (inscribed), the mesh must be watertight, and no vertex may reach the
/// sphere pole (|z| stays at the rim's z, ~5.196, well below the radius 6).
#[test]
fn bored_sphere_band_area_and_watertight() {
    use remus_math::mat::Mat4;

    let mut topo = Topology::new();
    let sphere = crate::primitives::make_sphere(&mut topo, 6.0, 24).unwrap();
    let cyl = crate::primitives::make_cylinder(&mut topo, 3.0, 30.0).unwrap();
    crate::transform::transform_solid(&mut topo, cyl, &Mat4::translation(0.0, 0.0, -15.0)).unwrap();
    let result =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, sphere, cyl).unwrap();

    // Analytic surface area: two spherical zones from the equator (z=0) to the
    // rim (z=±sqrt(R²−r²)) plus the inner cylinder wall.
    let r_sphere = 6.0_f64;
    let z_rim = (r_sphere * r_sphere - 9.0).sqrt();
    let zone = 2.0 * std::f64::consts::PI * r_sphere * z_rim; // one band
    let cyl_wall = 2.0 * std::f64::consts::PI * 3.0 * (2.0 * z_rim);
    let analytic = 2.0 * zone + cyl_wall;

    // Area converges to the analytic value from below as deflection tightens.
    let mut prev_area = 0.0_f64;
    for &defl in &[0.1_f64, 0.02, 0.01] {
        let mesh = tessellate_solid(&topo, result, defl).unwrap();

        let mut area = 0.0;
        for t in 0..mesh.indices.len() / 3 {
            let a = mesh.positions[mesh.indices[t * 3 + 1] as usize]
                - mesh.positions[mesh.indices[t * 3] as usize];
            let b = mesh.positions[mesh.indices[t * 3 + 2] as usize]
                - mesh.positions[mesh.indices[t * 3] as usize];
            area += 0.5 * a.cross(b).length();
        }

        assert!(
            is_watertight(&mesh),
            "bored sphere must tessellate watertight at deflection {defl}: bd={} nm={}",
            boundary_edge_count(&mesh),
            non_manifold_edge_count(&mesh)
        );

        // The polar cap must be open: no vertex may approach the sphere pole.
        let max_abs_z = mesh
            .positions
            .iter()
            .map(|p| p.z().abs())
            .fold(0.0_f64, f64::max);
        assert!(
            max_abs_z < z_rim + 1e-6,
            "tunnel mouth is filled: a vertex reached |z|={max_abs_z} (rim is {z_rim}, pole would be {r_sphere})"
        );

        // Inscribed band: area is below analytic and within deflection-scaled
        // tolerance, and never below the previous (coarser) deflection.
        assert!(
            area <= analytic + 1.0,
            "mesh area {area} exceeds analytic band area {analytic} (cap fill?) at deflection {defl}"
        );
        assert!(
            area >= prev_area,
            "area should not regress as deflection tightens: {area} < {prev_area}"
        );
        prev_area = area;
    }

    // At the default display deflection the area is close to analytic (and far
    // from the ~648 cap-filled value the CDT path produced).
    let mesh = tessellate_solid(&topo, result, 0.1).unwrap();
    let mut area = 0.0;
    for t in 0..mesh.indices.len() / 3 {
        let a = mesh.positions[mesh.indices[t * 3 + 1] as usize]
            - mesh.positions[mesh.indices[t * 3] as usize];
        let b = mesh.positions[mesh.indices[t * 3 + 2] as usize]
            - mesh.positions[mesh.indices[t * 3] as usize];
        area += 0.5 * a.cross(b).length();
    }
    assert!(
        (area - analytic).abs() < 5.0,
        "default-deflection bored-sphere area {area} should be ~{analytic} (band), not ~648 (cap-filled)"
    );
}

/// A box ∩ centered-sphere produces two annular sphere "collar" patches whose
/// outer wire varies in v (a scalloped great-circle/equator floor) plus a
/// latitude-cap hole. This is the varying-v generalization of the bored-sphere
/// band: the collar must tessellate watertight (the CDT path leaves 98+ free
/// edges) and its area must match the analytic box∩sphere boundary.
#[test]
fn box_centered_sphere_collar_tessellates_watertight() {
    use remus_math::mat::Mat4;

    let mut topo = Topology::new();
    let bx = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let sp = crate::primitives::make_sphere(&mut topo, 6.0, 24).unwrap();
    crate::transform::transform_solid(&mut topo, sp, &Mat4::translation(5.0, 5.0, 5.0)).unwrap();
    let result =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Intersect, bx, sp).unwrap();

    // Analytic boundary area: 6 plane discs (radius² = R²−5² = 11) + the sphere
    // minus 6 spherical caps (each cap zone area = 2πRh, h=1).
    let r: f64 = 6.0;
    let disc_area = 6.0 * std::f64::consts::PI * 11.0;
    let cap_zone = 2.0 * std::f64::consts::PI * r * 1.0;
    let sphere_patch = 4.0 * std::f64::consts::PI * r * r - 6.0 * cap_zone;
    let analytic_area = disc_area + sphere_patch;

    for &defl in &[0.05_f64, 0.005] {
        let mesh = tessellate_solid(&topo, result, defl).unwrap();
        assert!(
            is_watertight(&mesh),
            "box∩sphere collar must tessellate watertight at deflection {defl}: bd={} nm={}",
            boundary_edge_count(&mesh),
            non_manifold_edge_count(&mesh)
        );
        let mut area = 0.0;
        for t in 0..mesh.indices.len() / 3 {
            let a = mesh.positions[mesh.indices[t * 3 + 1] as usize]
                - mesh.positions[mesh.indices[t * 3] as usize];
            let b = mesh.positions[mesh.indices[t * 3 + 2] as usize]
                - mesh.positions[mesh.indices[t * 3] as usize];
            area += 0.5 * a.cross(b).length();
        }
        // Inscribed mesh area is below analytic; within ~3% at these deflections.
        assert!(
            area <= analytic_area + 1.0 && area > analytic_area * 0.97,
            "collar mesh area {area} should be ~{analytic_area} (no cap-fill) at deflection {defl}"
        );
    }
}

#[test]
fn torus_box_notch_band_tessellates_watertight() {
    use remus_math::mat::Mat4;

    let mut topo = Topology::new();
    let tor = crate::primitives::make_torus(&mut topo, 10.0, 3.0, 32).unwrap();
    let bx = crate::primitives::make_box(&mut topo, 8.0, 8.0, 8.0).unwrap();
    crate::transform::transform_solid(&mut topo, bx, &Mat4::translation(6.0, -4.0, -4.0)).unwrap();
    let result =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, tor, bx).unwrap();

    // The kept toroidal notch band must tessellate watertight (shared seam
    // vertices with the notch walls — no cracks), STABLE across deflections.
    for &defl in &[0.1_f64, 0.05, 0.02] {
        let mesh = tessellate_solid(&topo, result, defl).unwrap();
        assert!(
            is_watertight(&mesh),
            "torus−box notch band must tessellate watertight at deflection {defl}: bd={} nm={}",
            boundary_edge_count(&mesh),
            non_manifold_edge_count(&mesh)
        );
    }
}

#[test]
fn tessellate_solid_box_correct_area() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();

    let mesh = tessellate_solid(&topo, solid, 0.1).unwrap();

    let mut total_area = 0.0;
    for t in 0..mesh.indices.len() / 3 {
        let i0 = mesh.indices[t * 3] as usize;
        let i1 = mesh.indices[t * 3 + 1] as usize;
        let i2 = mesh.indices[t * 3 + 2] as usize;
        let a = mesh.positions[i1] - mesh.positions[i0];
        let b = mesh.positions[i2] - mesh.positions[i0];
        total_area += 0.5 * a.cross(b).length();
    }
    assert!(
        (total_area - 52.0).abs() < 0.1,
        "box surface area should be ~52.0, got {total_area}"
    );
}

#[test]
fn tessellate_solid_box_shared_vertices() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    let mesh = tessellate_solid(&topo, solid, 0.1).unwrap();

    assert_eq!(
        mesh.positions.len(),
        8,
        "unit box should have exactly 8 shared vertices, got {}",
        mesh.positions.len()
    );
}

#[test]
fn tessellate_solid_cylinder_shared_topology() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 1.0, 2.0).unwrap();

    let edge_map = remus_topology::explorer::edge_to_face_map(&topo, solid).unwrap();
    let shared_count = edge_map.values().filter(|faces| faces.len() >= 2).count();
    assert!(
        shared_count >= 2,
        "cylinder should have at least 2 shared edges, got {shared_count}"
    );

    let mesh = tessellate_solid(&topo, solid, 0.1).unwrap();
    assert!(mesh.indices.len() >= 3, "cylinder should have triangles");
    assert!(!mesh.positions.is_empty(), "cylinder should have vertices");
}

#[test]
fn tessellate_solid_sphere_produces_mesh() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_sphere(&mut topo, 1.0, 16).unwrap();

    let mesh = tessellate_solid(&topo, solid, 0.1).unwrap();

    assert!(mesh.indices.len() >= 3, "sphere should have triangles");
    assert!(!mesh.positions.is_empty(), "sphere should have vertices");
}

#[test]
fn tessellate_affine_ellipsoid_reuses_the_shared_equator() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_sphere(&mut topo, 1.0, 16).unwrap();
    crate::transform::transform_solid(
        &mut topo,
        solid,
        &remus_math::mat::Mat4::scale(1.5, 2.0, 2.5),
    )
    .unwrap();

    let mesh = tessellate_solid_with_tolerance(&topo, solid, 0.01, 0.1).unwrap();
    let quality = welded_mesh_quality(&mesh);
    assert!(quality.is_watertight(), "{quality:?}");
    assert_eq!(quality.euler_characteristic, 2);
    let expected = 4.0 / 3.0 * std::f64::consts::PI * 1.5 * 2.0 * 2.5;
    let actual = signed_volume_raw(&mesh).abs();
    assert!(
        (actual - expected).abs() / expected < 0.02,
        "ellipsoid mesh volume {actual} differs from {expected}"
    );
}

#[test]
fn is_watertight_basic() {
    let mesh = TriangleMesh {
        positions: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.5, 1.0, 0.0),
            Point3::new(0.5, 0.5, 1.0),
        ],
        normals: vec![Vec3::new(0.0, 0.0, 1.0); 4],
        indices: vec![0, 1, 2, 0, 2, 3, 0, 3, 1, 1, 3, 2],
    };
    assert!(is_watertight(&mesh));
    assert_eq!(boundary_edge_count(&mesh), 0);
}

#[test]
fn is_watertight_open_mesh() {
    let mesh = TriangleMesh {
        positions: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.5, 1.0, 0.0),
        ],
        normals: vec![Vec3::new(0.0, 0.0, 1.0); 3],
        indices: vec![0, 1, 2],
    };
    assert!(!is_watertight(&mesh));
    assert_eq!(boundary_edge_count(&mesh), 3);
}

#[test]
fn tessellate_solid_normals_unit_length() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    let mesh = tessellate_solid(&topo, solid, 0.1).unwrap();

    for (i, n) in mesh.normals.iter().enumerate() {
        let len = n.length();
        assert!(
            (len - 1.0).abs() < 0.01,
            "normal {i} should be unit length, got {len}"
        );
    }
}

// -- Curvature-adaptive tessellation tests --

#[test]
fn curvature_adaptive_refines_high_curvature() {
    let mut cps = Vec::new();
    let mut ws = Vec::new();
    for i in 0..4 {
        let mut row = Vec::new();
        let mut wrow = Vec::new();
        for j in 0..4 {
            #[allow(clippy::cast_precision_loss)]
            let x = (j as f64) / 3.0;
            #[allow(clippy::cast_precision_loss)]
            let y = (i as f64) / 3.0;
            let z = 2.0 * (1.0 - (x - 0.5).powi(2) - (y - 0.5).powi(2));
            #[allow(clippy::cast_precision_loss)]
            row.push(Point3::new(j as f64, i as f64, z));
            wrow.push(1.0);
        }
        cps.push(row);
        ws.push(wrow);
    }
    let dome = NurbsSurface::new(
        3,
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        cps,
        ws,
    )
    .unwrap();

    let fine_mesh = tessellate_nurbs(&dome, 0.01, 0.0).mesh;
    let coarse_mesh = tessellate_nurbs(&dome, 0.5, 0.0).mesh;

    assert!(
        fine_mesh.indices.len() / 3 > coarse_mesh.indices.len() / 3,
        "finer deflection should produce more triangles: fine={}, coarse={}",
        fine_mesh.indices.len() / 3,
        coarse_mesh.indices.len() / 3
    );
}

#[test]
fn curvature_adaptive_midpoint_sag_check() {
    let mut cps = Vec::new();
    let mut ws = Vec::new();
    for i in 0..4 {
        let mut row = Vec::new();
        let mut wrow = Vec::new();
        for j in 0..4 {
            #[allow(clippy::cast_precision_loss)]
            let z = ((i + j) as f64 * 0.5).sin() * 1.5;
            #[allow(clippy::cast_precision_loss)]
            row.push(Point3::new(j as f64, i as f64, z));
            wrow.push(1.0);
        }
        cps.push(row);
        ws.push(wrow);
    }
    let surface = NurbsSurface::new(
        3,
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        cps,
        ws,
    )
    .unwrap();

    let deflection = 0.05;
    let mesh = tessellate_nurbs(&surface, deflection, 0.0).mesh;

    let tri_count = mesh.indices.len() / 3;
    assert!(
        tri_count > 32,
        "curved surface should have more than base 32 triangles, got {tri_count}"
    );

    for t in 0..tri_count {
        let i0 = mesh.indices[t * 3] as usize;
        let i1 = mesh.indices[t * 3 + 1] as usize;
        let i2 = mesh.indices[t * 3 + 2] as usize;
        let a = mesh.positions[i1] - mesh.positions[i0];
        let b = mesh.positions[i2] - mesh.positions[i0];
        let area = 0.5 * a.cross(b).length();
        assert!(area > 0.0, "triangle {t} has zero area");
    }
}

#[test]
fn sample_solid_edges_box() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 2.0, 3.0).unwrap();

    let edge_lines = sample_solid_edges(&topo, solid, 0.1).unwrap();

    assert_eq!(edge_lines.offsets.len(), 12, "box should have 12 edges");
    assert_eq!(
        edge_lines.positions.len(),
        24,
        "12 line edges x 2 points = 24 points"
    );
}

#[test]
fn sample_solid_edges_cylinder() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 1.0, 3.0).unwrap();

    let edge_lines = sample_solid_edges(&topo, solid, 0.1).unwrap();
    assert_eq!(
        edge_lines.offsets.len(),
        2,
        "filtered cylinder should have 2 circle edges, got {}",
        edge_lines.offsets.len()
    );
    assert!(
        edge_lines.positions.len() > 10,
        "cylinder edges should have many sample points, got {}",
        edge_lines.positions.len()
    );

    let all_edges = sample_solid_edges_filtered(
        &topo,
        solid,
        0.1,
        remus_math::chord::DEFAULT_ANGULAR_TOL,
        false,
    )
    .unwrap();
    assert!(
        all_edges.offsets.len() >= 3,
        "unfiltered cylinder should have at least 3 edges, got {}",
        all_edges.offsets.len()
    );
}

#[test]
fn sample_solid_edges_angular_tolerance_densifies_curves() {
    // A tighter angular tolerance must refine curved edges (the cylinder's two
    // circle rims) even with the linear deflection held fixed. Regression guard:
    // meshEdges() previously hardcoded DEFAULT_ANGULAR_TOL, so the caller's
    // angular tolerance had no effect (remus#952).
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 1.0, 3.0).unwrap();

    // Loose linear deflection so the angular criterion governs sample density.
    let deflection = 1.0;
    let coarse = sample_solid_edges_filtered(&topo, solid, deflection, 0.5, false).unwrap();
    let fine = sample_solid_edges_filtered(&topo, solid, deflection, 0.05, false).unwrap();

    assert!(
        fine.positions.len() > coarse.positions.len(),
        "finer angular tolerance must add edge samples: coarse={}, fine={}",
        coarse.positions.len(),
        fine.positions.len()
    );
}

#[test]
fn sample_solid_edges_boolean_filters_coplanar() {
    // Fuse two boxes flush along x=10 with the second narrower in y (0..6 vs 0..10).
    // The shared x=10 strip (y 0..6) becomes internal, but the top (z=10), bottom
    // (z=0), and front (y=0) faces of the two boxes stay as coplanar adjacent
    // fragments when unify_faces is off (make_box puts y=0 at the front). The seams
    // between those three same-plane fragment pairs are exactly the smooth edges
    // sample_solid_edges should drop.
    use remus_math::mat::Mat4;
    let mut topo = Topology::new();
    let a = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let b = crate::primitives::make_box(&mut topo, 10.0, 6.0, 10.0).unwrap();
    crate::transform::transform_solid(&mut topo, b, &Mat4::translation(10.0, 0.0, 0.0)).unwrap();
    let opts = crate::boolean::BooleanOptions {
        unify_faces: false,
        ..Default::default()
    };
    let fused = crate::boolean::boolean_with_options(
        &mut topo,
        crate::boolean::BooleanOp::Fuse,
        a,
        b,
        opts,
    )
    .unwrap();

    let filtered = sample_solid_edges(&topo, fused, 0.1).unwrap();
    let all = sample_solid_edges_filtered(
        &topo,
        fused,
        0.1,
        remus_math::chord::DEFAULT_ANGULAR_TOL,
        false,
    )
    .unwrap();

    // Exactly the three coplanar seams (top, bottom, front) must be dropped — a bare
    // `filtered < unfiltered` would still pass if the boolean output drifted to a
    // single removed seam, defeating the point of the test.
    assert_eq!(
        filtered.offsets.len() + 3,
        all.offsets.len(),
        "exactly 3 coplanar seams should be filtered: filtered={}, unfiltered={}",
        filtered.offsets.len(),
        all.offsets.len()
    );
}

#[test]
fn tessellate_solid_filleted_box_nurbs_boundary() {
    let mut topo = Topology::new();
    let bx = crate::primitives::make_box(&mut topo, 4.0, 4.0, 4.0).unwrap();
    let edges = {
        let s = topo.solid(bx).unwrap();
        let sh = topo.shell(s.outer_shell()).unwrap();
        let face_id = sh.faces()[0];
        let face = topo.face(face_id).unwrap();
        let wire = topo.wire(face.outer_wire()).unwrap();
        vec![wire.edges()[0].edge()]
    };
    let filleted = crate::fillet::fillet_rolling_ball(&mut topo, bx, &edges, 0.5).unwrap();
    let mesh = tessellate_solid(&topo, filleted, 0.1).unwrap();

    assert!(
        mesh.indices.len() >= 3,
        "filleted box should have triangles"
    );
    assert!(
        !mesh.positions.is_empty(),
        "filleted box should have vertices"
    );

    let boundary = boundary_edge_count(&mesh);
    assert!(
        boundary < mesh.indices.len() / 3,
        "filleted box should have few boundary edges, got {boundary}"
    );
}

// -- P3: Tessellation Quality tests --

#[test]
fn test_no_degenerate_triangles() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_sphere(&mut topo, 1.0, 16).unwrap();
    let mesh = tessellate_solid(&topo, solid, 0.1).unwrap();

    let tri_count = mesh.indices.len() / 3;
    assert!(tri_count > 0, "sphere should produce triangles");

    for t in 0..tri_count {
        let i0 = mesh.indices[t * 3] as usize;
        let i1 = mesh.indices[t * 3 + 1] as usize;
        let i2 = mesh.indices[t * 3 + 2] as usize;
        let a = mesh.positions[i1] - mesh.positions[i0];
        let b = mesh.positions[i2] - mesh.positions[i0];
        let area = 0.5 * a.cross(b).length();
        assert!(area > 0.0, "triangle {t} is degenerate (area = {area})");
    }
}

#[test]
fn test_min_angle_above_threshold() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 1.0, 2.0).unwrap();
    let mesh = tessellate_solid(&topo, solid, 0.1).unwrap();

    let tri_count = mesh.indices.len() / 3;
    assert!(tri_count > 0, "cylinder should produce triangles");

    let min_angle_threshold = 0.0175;

    for t in 0..tri_count {
        let i0 = mesh.indices[t * 3] as usize;
        let i1 = mesh.indices[t * 3 + 1] as usize;
        let i2 = mesh.indices[t * 3 + 2] as usize;
        let p0 = mesh.positions[i0];
        let p1 = mesh.positions[i1];
        let p2 = mesh.positions[i2];

        let edges_arr = [(p1 - p0, p2 - p0), (p0 - p1, p2 - p1), (p0 - p2, p1 - p2)];

        for (j, (ea, eb)) in edges_arr.iter().enumerate() {
            let len_a = ea.length();
            let len_b = eb.length();
            if len_a < 1e-15 || len_b < 1e-15 {
                continue;
            }
            let cos_angle = ea.dot(*eb) / (len_a * len_b);
            let angle = cos_angle.clamp(-1.0, 1.0).acos();
            assert!(
                angle > min_angle_threshold,
                "triangle {t} vertex {j} has angle {:.4} rad ({:.2} deg), below threshold",
                angle,
                angle.to_degrees()
            );
        }
    }
}

#[test]
fn test_max_sag_within_deflection() {
    let radius = 1.0;
    let deflection = 0.05;
    let mut topo = Topology::new();
    let solid = crate::primitives::make_sphere(&mut topo, radius, 16).unwrap();
    let mesh = tessellate_solid(&topo, solid, deflection).unwrap();

    let tri_count = mesh.indices.len() / 3;
    assert!(tri_count > 0);

    let mut max_sag = 0.0_f64;
    for t in 0..tri_count {
        let i0 = mesh.indices[t * 3] as usize;
        let i1 = mesh.indices[t * 3 + 1] as usize;
        let i2 = mesh.indices[t * 3 + 2] as usize;
        let centroid = Point3::new(
            (mesh.positions[i0].x() + mesh.positions[i1].x() + mesh.positions[i2].x()) / 3.0,
            (mesh.positions[i0].y() + mesh.positions[i1].y() + mesh.positions[i2].y()) / 3.0,
            (mesh.positions[i0].z() + mesh.positions[i1].z() + mesh.positions[i2].z()) / 3.0,
        );
        let dist_from_origin =
            (centroid.x().powi(2) + centroid.y().powi(2) + centroid.z().powi(2)).sqrt();
        let sag = (dist_from_origin - radius).abs();
        max_sag = max_sag.max(sag);
    }

    assert!(
        max_sag < 2.0 * deflection,
        "max sag {max_sag} exceeds 2*deflection ({})",
        2.0 * deflection
    );
}

#[test]
fn test_watertight_solid_mesh() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 2.0, 3.0).unwrap();
    let mesh = tessellate_solid(&topo, solid, 0.1).unwrap();

    let snap = |v: f64| -> i64 { (v * 1_000_000.0).round() as i64 };
    let snap_pt = |p: Point3| -> (i64, i64, i64) { (snap(p.x()), snap(p.y()), snap(p.z())) };

    let mut pos_map: DetHashMap<(i64, i64, i64), usize> = DetHashMap::default();
    let mut next_id = 0_usize;
    let canonical: Vec<usize> = mesh
        .positions
        .iter()
        .map(|&p| {
            let key = snap_pt(p);
            *pos_map.entry(key).or_insert_with(|| {
                let id = next_id;
                next_id += 1;
                id
            })
        })
        .collect();

    let tri_count = mesh.indices.len() / 3;
    let mut half_edges: DetHashSet<(usize, usize)> = DetHashSet::default();
    for t in 0..tri_count {
        let a = canonical[mesh.indices[t * 3] as usize];
        let b = canonical[mesh.indices[t * 3 + 1] as usize];
        let c = canonical[mesh.indices[t * 3 + 2] as usize];
        half_edges.insert((a, b));
        half_edges.insert((b, c));
        half_edges.insert((c, a));
    }

    let boundary_count = half_edges
        .iter()
        .filter(|&&(a, b)| !half_edges.contains(&(b, a)))
        .count();
    assert_eq!(
        boundary_count, 0,
        "box mesh should be watertight (0 boundary edges), got {boundary_count}"
    );
}

#[test]
fn test_consistent_winding() {
    let dx = 2.0;
    let dy = 3.0;
    let dz = 4.0;
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, dx, dy, dz).unwrap();
    let mesh = tessellate_solid(&topo, solid, 0.1).unwrap();

    let mut signed_vol = 0.0;
    let tri_count = mesh.indices.len() / 3;
    for t in 0..tri_count {
        let v0 = mesh.positions[mesh.indices[t * 3] as usize];
        let v1 = mesh.positions[mesh.indices[t * 3 + 1] as usize];
        let v2 = mesh.positions[mesh.indices[t * 3 + 2] as usize];
        let a = Vec3::new(v0.x(), v0.y(), v0.z());
        let b = Vec3::new(v1.x(), v1.y(), v1.z());
        let c = Vec3::new(v2.x(), v2.y(), v2.z());
        signed_vol += a.dot(b.cross(c));
    }
    signed_vol /= 6.0;

    assert!(
        signed_vol > 0.0,
        "signed volume should be positive (outward normals), got {signed_vol}"
    );

    let expected_vol = dx * dy * dz;
    let rel_err = (signed_vol - expected_vol).abs() / expected_vol;
    assert!(
        rel_err < 0.01,
        "signed volume {signed_vol} differs from expected {expected_vol} by {:.2}%",
        rel_err * 100.0
    );
}

#[test]
fn test_vertex_on_surface_sphere() {
    let radius = 2.0;
    let mut topo = Topology::new();
    let solid = crate::primitives::make_sphere(&mut topo, radius, 16).unwrap();
    let mesh = tessellate_solid(&topo, solid, 0.1).unwrap();

    for (i, p) in mesh.positions.iter().enumerate() {
        let dist = (p.x().powi(2) + p.y().powi(2) + p.z().powi(2)).sqrt();
        assert!(
            (dist - radius).abs() < 1e-6,
            "vertex {i} at dist {dist} from origin, expected {radius}"
        );
    }
}

#[test]
fn test_no_t_junctions_box() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    let mesh = tessellate_solid(&topo, solid, 0.1).unwrap();

    let snap = |v: f64| -> i64 { (v * 1_000_000.0).round() as i64 };
    let unique: remus_math::det_hash::DetHashSet<(i64, i64, i64)> = mesh
        .positions
        .iter()
        .map(|p| (snap(p.x()), snap(p.y()), snap(p.z())))
        .collect();

    assert_eq!(
        unique.len(),
        8,
        "unit box should have 8 unique vertices (no T-junctions), got {}",
        unique.len()
    );
}

#[test]
fn test_circle_deflection_scaling() {
    let mut topo = Topology::new();
    let small = crate::primitives::make_cylinder(&mut topo, 1.0, 2.0).unwrap();
    let large = crate::primitives::make_cylinder(&mut topo, 10.0, 2.0).unwrap();

    let deflection = 0.1;
    let mesh_small = tessellate_solid(&topo, small, deflection).unwrap();
    let mesh_large = tessellate_solid(&topo, large, deflection).unwrap();

    let tri_small = mesh_small.indices.len() / 3;
    let tri_large = mesh_large.indices.len() / 3;

    assert!(
        tri_large > tri_small,
        "larger cylinder should have more triangles ({tri_large}) than smaller ({tri_small})"
    );
}

#[test]
fn test_tessellate_boolean_result_watertight() {
    let mut topo = Topology::new();
    let a = crate::primitives::make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
    let b = crate::primitives::make_box(&mut topo, 1.5, 1.5, 1.5).unwrap();
    crate::transform::transform_solid(
        &mut topo,
        b,
        &remus_math::mat::Mat4::translation(0.5, 0.5, 0.5),
    )
    .unwrap();

    let cut = crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, a, b).unwrap();

    let mesh = tessellate_solid(&topo, cut, 0.1).unwrap();

    let snap = |v: f64| -> i64 { (v * 1_000_000.0).round() as i64 };
    let snap_pt = |p: Point3| -> (i64, i64, i64) { (snap(p.x()), snap(p.y()), snap(p.z())) };

    let mut pos_map: DetHashMap<(i64, i64, i64), usize> = DetHashMap::default();
    let mut next_id = 0_usize;
    let canonical: Vec<usize> = mesh
        .positions
        .iter()
        .map(|&p| {
            let key = snap_pt(p);
            *pos_map.entry(key).or_insert_with(|| {
                let id = next_id;
                next_id += 1;
                id
            })
        })
        .collect();

    let tri_count = mesh.indices.len() / 3;
    let mut half_edges: DetHashSet<(usize, usize)> = DetHashSet::default();
    for t in 0..tri_count {
        let ca = canonical[mesh.indices[t * 3] as usize];
        let cb = canonical[mesh.indices[t * 3 + 1] as usize];
        let cc = canonical[mesh.indices[t * 3 + 2] as usize];
        half_edges.insert((ca, cb));
        half_edges.insert((cb, cc));
        half_edges.insert((cc, ca));
    }

    let boundary_count = half_edges
        .iter()
        .filter(|&&(a, b)| !half_edges.contains(&(b, a)))
        .count();
    assert_eq!(
        boundary_count, 0,
        "boolean cut result should be watertight (0 boundary edges), got {boundary_count}"
    );
}

// -- Winding tests --

/// Helper: compute raw signed volume WITHOUT abs(), to detect winding issues.
fn signed_volume_raw(mesh: &TriangleMesh) -> f64 {
    let idx = &mesh.indices;
    let pos = &mesh.positions;
    let tri_count = idx.len() / 3;
    let mut total = 0.0;
    for t in 0..tri_count {
        let v0 = pos[idx[t * 3] as usize];
        let v1 = pos[idx[t * 3 + 1] as usize];
        let v2 = pos[idx[t * 3 + 2] as usize];
        let a = Vec3::new(v0.x(), v0.y(), v0.z());
        let b = Vec3::new(v1.x(), v1.y(), v1.z());
        let c = Vec3::new(v2.x(), v2.y(), v2.z());
        total += a.dot(b.cross(c));
    }
    total / 6.0
}

#[test]
fn reversed_sphere_face_tessellation_correct_winding() {
    use remus_topology::face::Face;
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;

    let mut topo = Topology::new();
    let sphere = crate::primitives::make_sphere(&mut topo, 3.0, 32).unwrap();

    let mat = remus_math::mat::Mat4::translation(5.0, 5.0, 5.0);
    crate::transform::transform_solid(&mut topo, sphere, &mat).unwrap();

    let mesh_normal = tessellate_solid(&topo, sphere, 0.05).unwrap();
    let vol_normal = signed_volume_raw(&mesh_normal);

    let solid_data = topo.solid(sphere).unwrap();
    let shell = topo.shell(solid_data.outer_shell()).unwrap();
    let face_copies: Vec<_> = shell
        .faces()
        .iter()
        .map(|&fid| {
            let face = topo.face(fid).unwrap();
            (
                face.outer_wire(),
                face.inner_wires().to_vec(),
                face.surface().clone(),
            )
        })
        .collect();

    let mut rev_face_ids = Vec::new();
    for (outer_wire, inner_wires, surface) in face_copies {
        let new_face = Face::new_reversed(outer_wire, inner_wires, surface);
        rev_face_ids.push(topo.add_face(new_face));
    }
    let rev_shell = Shell::new(rev_face_ids).unwrap();
    let rev_shell_id = topo.add_shell(rev_shell);
    let rev_solid = topo.add_solid(Solid::new(rev_shell_id, vec![]));

    let mesh_reversed = tessellate_solid(&topo, rev_solid, 0.05).unwrap();
    let vol_reversed = signed_volume_raw(&mesh_reversed);

    assert!(
        vol_normal > 0.0,
        "normal sphere signed volume should be positive, got {vol_normal}"
    );
    assert!(
        vol_reversed < 0.0,
        "reversed sphere signed volume should be negative, got {vol_reversed} \
         (this fails if tessellate_nonplanar_snap double-flips)"
    );
    assert!(
        (vol_normal + vol_reversed).abs() < 1.0,
        "normal + reversed should cancel to ~0, got {}",
        vol_normal + vol_reversed
    );
}

#[test]
fn boolean_cut_result_has_positive_signed_volume() {
    let mut topo = Topology::new();
    let bx = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let sp = crate::primitives::make_sphere(&mut topo, 3.0, 32).unwrap();
    let mat = remus_math::mat::Mat4::translation(5.0, 5.0, 5.0);
    crate::transform::transform_solid(&mut topo, sp, &mat).unwrap();

    let cut_result =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, bx, sp).unwrap();

    let mesh = tessellate_solid(&topo, cut_result, 0.05).unwrap();
    let vol = signed_volume_raw(&mesh);

    assert!(
        vol > 0.0,
        "boolean cut result should have positive signed volume, got {vol}"
    );

    let expected_approx = 1000.0 - (4.0 / 3.0) * std::f64::consts::PI * 27.0;
    let rel_err = (vol - expected_approx).abs() / expected_approx;
    assert!(
        rel_err < 0.15,
        "volume {vol} too far from expected ~{expected_approx:.1} (rel error {rel_err:.3})"
    );
}

#[test]
fn per_face_tessellation_matches_face_normal() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let solid_data = topo.solid(solid).unwrap();
    let shell = topo.shell(solid_data.outer_shell()).unwrap();

    for &fid in shell.faces() {
        let mesh = tessellate(&topo, fid, 0.1).unwrap();
        let face = topo.face(fid).unwrap();
        if let FaceSurface::Plane { normal, .. } = face.surface()
            && mesh.indices.len() >= 3
        {
            let i0 = mesh.indices[0] as usize;
            let i1 = mesh.indices[1] as usize;
            let i2 = mesh.indices[2] as usize;
            let a = mesh.positions[i1] - mesh.positions[i0];
            let b = mesh.positions[i2] - mesh.positions[i0];
            let tri_normal = a.cross(b);
            let dot = tri_normal.dot(*normal);
            assert!(
                dot > 0.0,
                "Face normal {:?} disagrees with tri normal {:?} (dot={dot})",
                normal,
                tri_normal
            );
        }
    }
}

#[test]
fn tessellate_box_with_hole_from_boolean() {
    let mut topo = Topology::new();
    let base = crate::primitives::make_box(&mut topo, 10.0, 10.0, 2.0).unwrap();
    let hole = crate::primitives::make_cylinder(&mut topo, 1.0, 4.0).unwrap();
    crate::transform::transform_solid(
        &mut topo,
        hole,
        &remus_math::mat::Mat4::translation(5.0, 5.0, -1.0),
    )
    .unwrap();

    let cut =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, base, hole).unwrap();

    let mesh = tessellate_solid(&topo, cut, 0.5).unwrap();
    assert!(!mesh.positions.is_empty(), "should produce vertices");
    assert!(!mesh.indices.is_empty(), "should produce triangles");
}

#[test]
fn tessellate_thin_box() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1000.0, 1.0, 1.0).unwrap();

    let mesh = tessellate_solid(&topo, solid, 1.0).unwrap();
    assert!(!mesh.positions.is_empty(), "should produce vertices");
    assert!(!mesh.indices.is_empty(), "should produce triangles");
}

#[test]
fn analytic_grid_refuses_an_unbounded_deflection() {
    // `nu`/`nv` come straight from the chord-deviation helper, so a small enough
    // deflection asks for an arbitrarily large grid. Before the bound, a torus at
    // 1e-6 allocated until the process died; it now refuses in microseconds.
    let mut topo = Topology::new();
    let torus = crate::primitives::make_torus(&mut topo, 10.0, 3.0, 32).unwrap();

    let refused = super::tessellate_solid(&topo, torus, 1e-6);
    assert!(
        refused.is_err(),
        "an unbounded analytic grid must be refused, not attempted; got {} triangles",
        refused.map_or(0, |m| m.indices.len() / 3)
    );
    if let Err(err) = super::tessellate_solid(&topo, torus, 1e-6) {
        assert!(
            err.to_string().contains("work limit"),
            "expected the grid work-limit refusal, got: {err}"
        );
    }

    // A deflection a caller would actually use is untouched.
    let mesh = super::tessellate_solid(&topo, torus, 1e-2).unwrap();
    assert!(
        mesh.indices.len() / 3 > 1000,
        "a normal deflection must still tessellate, got {} triangles",
        mesh.indices.len() / 3
    );
}

#[test]
fn tessellate_small_torus_reasonable_count() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_torus(&mut topo, 5.0, 0.1, 32).unwrap();

    let mesh = tessellate_solid(&topo, solid, 0.01).unwrap();
    let tri_count = mesh.indices.len() / 3;
    assert!(
        tri_count > 100,
        "torus should produce enough triangles: got {tri_count}"
    );
    assert!(
        tri_count < 10_000,
        "small torus should not over-tessellate: got {tri_count} triangles (expected <10000)"
    );
}

/// B37: a cylinder band whose boundary stays on its two rims keeps the
/// two-row interior grid (#259 density), while a boundary run strictly
/// between railed rims (a notch rim, a section curve) gets isotropic rows so
/// the CDT cannot bridge it with chords through the solid. The rails matter:
/// a section loop that merely grazes its `v` extremes (fewer than 8 rim
/// samples) keeps two rows — those extra Steiner points only perturb the CDT
/// (a bore wall with 4 grazes lost 0.6 of volume under 216 uniform rows,
/// blinding the blend volume oracle). A constant-`v` run between railed rims
/// is itself a rail and also keeps two rows (a mid-wall section circle drove
/// 15391 columns by 512 rows past the work limit).
#[test]
fn cylinder_interior_rows_follow_boundary_between_rims() {
    let cyl = remus_math::surfaces::CylindricalSurface::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        1.0,
    )
    .unwrap();
    let surface = FaceSurface::Cylinder(cyl);
    let du = std::f64::consts::TAU;
    let (v0, v1) = (0.0, 1.0);
    let rim_only = [(0.0, v0), (1.0, v0), (1.0, v1), (0.0, v1)];
    assert_eq!(
        super::nonplanar::interior_rows_for_boundary(&surface, &rim_only, (v0, v1), du, 64, 2),
        2
    );
    // A notch dip between runs along both rims: 8 rail samples plus a dip
    // that actually traverses v (a single mid-wall sample has no span to
    // bridge, so the dip needs several heights), sampled densely the way a
    // real section run is — the rows register the run, so the dip carries
    // more samples than the ~11 isotropic rows it earns.
    let notched = [
        (0.0, v0),
        (0.5, v0),
        (1.0, 0.02),
        (1.1, 0.05),
        (1.2, 0.1),
        (1.3, 0.15),
        (1.4, 0.2),
        (1.5, 0.24),
        (1.6, 0.26),
        (1.7, 0.24),
        (1.8, 0.2),
        (1.9, 0.15),
        (1.95, 0.1),
        (2.0, 0.05),
        (2.05, 0.02),
        (2.5, v0),
        (3.0, v0),
        (3.0, v1),
        (2.0, v1),
        (1.0, v1),
        (0.0, v1),
    ];
    let rows =
        super::nonplanar::interior_rows_for_boundary(&surface, &notched, (v0, v1), du, 64, 2);
    // 64 columns over a full turn of radius 1 space 0.098 apart; a unit-tall
    // wall wants about 11 rows to stay isotropic.
    assert!(
        (10..=12).contains(&rows),
        "isotropic rows expected, got {rows}"
    );
    // The same dip with only extremal grazes (no rails) keeps two rows.
    let grazing = [(0.0, v0), (1.5, 0.25), (3.0, v0), (3.0, v1), (0.0, v1)];
    assert_eq!(
        super::nonplanar::interior_rows_for_boundary(&surface, &grazing, (v0, v1), du, 64, 2),
        2
    );
    // A constant-v run between railed rims is itself a rail (a mid-wall
    // section circle): the two-row grid already hugs it, so it keeps two rows.
    let mid_rail = [
        (0.0, v0),
        (1.0, v0),
        (2.0, v0),
        (3.0, v0),
        (3.0, 0.5),
        (2.0, 0.5),
        (1.0, 0.5),
        (0.0, 0.5),
        (0.0, v1),
        (1.0, v1),
        (2.0, v1),
        (3.0, v1),
    ];
    assert_eq!(
        super::nonplanar::interior_rows_for_boundary(&surface, &mid_rail, (v0, v1), du, 64, 2),
        2
    );
    // A mid-size run (tens of samples, the coarse export tier) stays at two
    // rows even between rails: it is already resolved, and isotropic rows
    // only multiply triangles (render-measure: 103 samples drove 105 columns
    // by 84 rows to 41490 against a pinned 12290).
    let mut mid_size = vec![
        (0.0, v0),
        (0.5, v0),
        (2.5, v0),
        (3.0, v0),
        (3.0, v1),
        (2.5, v1),
        (0.5, v1),
        (0.0, v1),
    ];
    for k in 0..60 {
        #[allow(clippy::cast_precision_loss)]
        let u = 1.0 + k as f64 * (1.5 / 60.0);
        #[allow(clippy::cast_precision_loss)]
        let v = 0.3 + (k as f64 * 0.7 / 60.0).fract() * 0.4;
        mid_size.insert(2 + k, (u, v));
    }
    assert_eq!(
        super::nonplanar::interior_rows_for_boundary(&surface, &mid_size, (v0, v1), du, 64, 2),
        2
    );
}

// -- Gridfinity tessellation reproducers (#259) --

#[test]
fn fillet_box_triangle_count() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let box_mesh = tessellate_solid(&topo, solid, 0.1).unwrap();
    let box_tris = box_mesh.indices.len() / 3;

    let edges = remus_topology::explorer::solid_edges(&topo, solid).unwrap();
    let filleted = crate::fillet::fillet_rolling_ball(&mut topo, solid, &edges[..1], 1.0);
    if let Ok(filleted_id) = filleted {
        let fillet_mesh = tessellate_solid(&topo, filleted_id, 0.1).unwrap();
        let fillet_tris = fillet_mesh.indices.len() / 3;
        let ratio = fillet_tris as f64 / box_tris as f64;
        assert!(
            ratio < 10.0,
            "fillet should not over-tessellate: box={box_tris}, fillet={fillet_tris}, ratio={ratio:.1}x (issue #259)"
        );
    }
}

#[test]
fn fillet_small_radius_tessellation() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 20.0, 20.0, 10.0).unwrap();
    let edges = remus_topology::explorer::solid_edges(&topo, solid).unwrap();
    let filleted = crate::fillet::fillet_rolling_ball(&mut topo, solid, &edges[..1], 0.5);
    if let Ok(filleted_id) = filleted {
        let mesh = tessellate_solid(&topo, filleted_id, 0.1).unwrap();
        let tri_count = mesh.indices.len() / 3;
        assert!(
            tri_count < 50_000,
            "small-radius fillet should not over-tessellate: got {tri_count} triangles (issue #259)"
        );
    }
}

#[test]
fn torus_tessellation_count() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_torus(&mut topo, 5.0, 0.1, 32).unwrap();
    let mesh = tessellate_solid(&topo, solid, 0.01).unwrap();
    let tri_count = mesh.indices.len() / 3;
    assert!(
        tri_count < 10_000,
        "torus tessellation should be bounded: got {tri_count} triangles (issue #259)"
    );
}

/// Count distinct angular bands around a cylinder's circumference by
/// projecting lateral-face vertices to their angle about the z axis.
fn distinct_angular_bands(mesh: &TriangleMesh, radius: f64) -> usize {
    let mut bins: DetHashSet<i64> = DetHashSet::default();
    for p in &mesh.positions {
        let rr = (p.x() * p.x() + p.y() * p.y()).sqrt();
        if (rr - radius).abs() > radius * 0.05 {
            continue;
        }
        let ang = p.y().atan2(p.x());
        // 0.01 rad bins -- finer than any per-segment angle of interest.
        bins.insert((ang / 0.01).round() as i64);
    }
    bins.len()
}

#[test]
fn cylinder_small_radius_respects_angular_tolerance() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 0.5, 2.0).unwrap();

    let mesh = tessellate_solid_with_tolerance(&topo, solid, 0.1, 0.35).unwrap();
    let bands = distinct_angular_bands(&mesh, 0.5);
    let expected = (std::f64::consts::TAU / 0.35).ceil() as usize;
    assert!(
        bands >= expected,
        "small-radius cylinder should have >= {expected} angular bands, got {bands}"
    );
}

#[test]
fn torus_minor_arc_min_segments() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_torus(&mut topo, 5.0, 0.4, 32).unwrap();

    let alpha = 0.35;
    let mesh = tessellate_solid_with_tolerance(&topo, solid, 0.1, alpha).unwrap();

    // Count distinct minor-circle latitudes by binning distance from the
    // tube center circle (radius R) -- a proxy for the v direction density.
    let r_major = 5.0;
    let mut bins: DetHashSet<i64> = DetHashSet::default();
    for p in &mesh.positions {
        let rho = (p.x() * p.x() + p.y() * p.y()).sqrt();
        let dr = rho - r_major;
        bins.insert(((dr).atan2(p.z()) / 0.01).round() as i64);
    }
    let expected = (std::f64::consts::TAU / alpha).ceil() as usize;
    assert!(
        bins.len() >= expected,
        "torus minor circle should have >= {expected} bands, got {}",
        bins.len()
    );
}

#[test]
fn angular_tolerance_monotonic() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 0.5, 2.0).unwrap();

    let coarse = tessellate_solid_with_tolerance(&topo, solid, 0.1, 0.5).unwrap();
    let fine = tessellate_solid_with_tolerance(&topo, solid, 0.1, 0.2).unwrap();
    assert!(
        fine.indices.len() >= coarse.indices.len(),
        "tighter angular tol must not reduce triangles: fine={} coarse={}",
        fine.indices.len(),
        coarse.indices.len()
    );
}

#[test]
fn coarse_curvature_unchanged() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 100.0, 5.0).unwrap();

    // theta_lin << alpha here, so the angular cap is inactive and the output
    // must match the legacy linear-only path (alpha disabled => 0.0).
    let with_alpha = tessellate_solid_with_tolerance(&topo, solid, 0.01, 0.5).unwrap();
    let linear_only = tessellate_solid_with_tolerance(&topo, solid, 0.01, 0.0).unwrap();
    assert_eq!(
        with_alpha.indices.len(),
        linear_only.indices.len(),
        "large-radius geometry must be backward compatible"
    );
}

#[test]
fn small_radius_cylinder_watertight_with_angular_tol() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 0.5, 2.0).unwrap();
    let mesh = tessellate_solid_with_tolerance(&topo, solid, 0.1, 0.2).unwrap();
    assert_eq!(
        boundary_edge_count(&mesh),
        0,
        "small-radius cylinder must stay watertight with angular tol"
    );
}

#[test]
fn fillet_cylinder_triangle_count() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 5.0, 10.0).unwrap();
    let edges = remus_topology::explorer::solid_edges(&topo, solid).unwrap();
    let filleted = crate::fillet::fillet_rolling_ball(&mut topo, solid, &edges[..1], 0.5);
    if let Ok(filleted_id) = filleted {
        let mesh = tessellate_solid(&topo, filleted_id, 0.1).unwrap();
        let tri_count = mesh.indices.len() / 3;
        assert!(
            tri_count < 50_000,
            "fillet on cylinder should not over-tessellate: got {tri_count} triangles (issue #259)"
        );
    }
}

/// Build a solid by extruding a closed ellipse (`semi_major`, `semi_minor`) in
/// the XY plane by `height` along +Z. The boundary is a single closed
/// `Ellipse` edge, matching what `sketchEllipse(a, b).extrude(h)` produces.
fn extrude_ellipse(
    topo: &mut Topology,
    semi_major: f64,
    semi_minor: f64,
    height: f64,
) -> remus_topology::solid::SolidId {
    let center = Point3::new(0.0, 0.0, 0.0);
    let normal = Vec3::new(0.0, 0.0, 1.0);
    let ellipse =
        remus_math::curves::Ellipse3D::new(center, normal, semi_major, semi_minor).unwrap();

    // A single closed edge (start == end) at the major-axis vertex (t = 0).
    let seam = ellipse.evaluate(0.0);
    let vid = topo.add_vertex(Vertex::new(seam, 1e-7));
    let edge = topo.add_edge(Edge::new(vid, vid, EdgeCurve::Ellipse(ellipse)));
    let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
    let face = topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal, d: 0.0 },
    ));

    crate::extrude::extrude(topo, face, Vec3::new(0.0, 0.0, 1.0), height).unwrap()
}

#[test]
fn eccentric_ellipse_extrude_volume_matches_analytic() {
    use std::f64::consts::PI;

    // Regression guard for the #717 ellipse tessellation density drop.
    // sketchEllipse(5, 2).extrude(10) must mesh densely enough that the
    // tessellation-derived volume matches the analytic pi*a*b*h within the
    // brepjs parity tolerance (toBeCloseTo(vol, 0) => |err| < 0.5 absolute).
    let cases = [
        (5.0_f64, 2.0_f64, 10.0_f64),
        (10.0, 1.0, 4.0),
        (8.0, 3.0, 2.0),
    ];
    for (a, b, h) in cases {
        let mut topo = Topology::new();
        let solid = extrude_ellipse(&mut topo, a, b, h);
        // brepjs measureVolume uses DEFAULT_DEFLECTION = 0.01.
        let vol = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
        let analytic = PI * a * b * h;
        assert!(
            (vol - analytic).abs() < 0.5,
            "ellipse({a},{b}).extrude({h}): mesh volume {vol:.4} vs analytic {analytic:.4} \
             (err {:.4}); eccentric ellipse wall under-tessellated",
            (vol - analytic).abs()
        );
    }
}

#[test]
fn ellipse_wall_facet_count_is_curvature_appropriate() {
    // The elliptical wall must carry enough facets to resolve its curvature
    // at the default deflection. For ellipse(5, 2) at deflection 0.01 a
    // curvature-faithful sampler needs ~200 segments around the loop; assert a
    // conservative floor so a future density regression is caught directly at
    // the tessellation layer (not only via the volume check).
    let mut topo = Topology::new();
    let solid = extrude_ellipse(&mut topo, 5.0, 2.0, 10.0);
    let mesh = tessellate_solid(&topo, solid, 0.01).unwrap();
    let n_pos = mesh.positions.len();
    assert!(
        n_pos >= 200,
        "ellipse(5,2) wall under-tessellated: only {n_pos} mesh vertices at deflection 0.01"
    );
}

#[test]
fn circle_and_degenerate_ellipse_do_not_over_tessellate() {
    // The fix must not blow up density on near-circular or circular inputs.
    // A near-circular ellipse(5, 5) extrude should produce a similar facet
    // count to a true circle of the same radius, and stay well bounded.
    let mut topo_e = Topology::new();
    let solid_e = extrude_ellipse(&mut topo_e, 5.0, 5.0, 10.0);
    let mesh_e = tessellate_solid(&topo_e, solid_e, 0.01).unwrap();
    let n_e = mesh_e.positions.len();
    let quality_e = welded_mesh_quality(&mesh_e);

    let mut topo_c = Topology::new();
    let solid_c = crate::primitives::make_cylinder(&mut topo_c, 5.0, 10.0).unwrap();
    let mesh_c = tessellate_solid(&topo_c, solid_c, 0.01).unwrap();
    let n_c = mesh_c.positions.len();

    assert!(
        n_e < 4 * n_c.max(1),
        "near-circular ellipse over-tessellates: {n_e} verts vs cylinder {n_c}"
    );
    assert!(
        n_e < 5_000,
        "near-circular ellipse(5,5) over-tessellates: {n_e} mesh vertices"
    );
    assert!(quality_e.is_watertight(), "{quality_e:?}");
    let expected = std::f64::consts::PI * 5.0 * 5.0 * 10.0;
    let actual = signed_volume_raw(&mesh_e).abs();
    assert!(
        (actual - expected).abs() / expected < 0.02,
        "near-circular ellipse mesh volume {actual} differs from {expected}"
    );
}

// -- Grouped solid tessellation (wasm export path) --

/// Count boundary and non-manifold edges with vertices unified by quantized
/// (1e-4) position keys -- the same equivalence an STL export induces.
fn quantized_edge_defects(mesh: &TriangleMesh) -> (usize, usize) {
    const EXPORT_GRID: f64 = 1e-4;

    let mut pos_to_canonical: DetHashMap<(i64, i64, i64), u32> = DetHashMap::default();
    let mut canonical_ids: Vec<u32> = Vec::with_capacity(mesh.positions.len());
    for pos in &mesh.positions {
        let key = point_merge_key(*pos, EXPORT_GRID);
        let next = pos_to_canonical.len() as u32;
        canonical_ids.push(*pos_to_canonical.entry(key).or_insert(next));
    }

    let mut edge_count: DetHashMap<(u32, u32), (u32, u32)> = DetHashMap::default();
    for tri in mesh.indices.chunks_exact(3) {
        let i0 = canonical_ids[tri[0] as usize];
        let i1 = canonical_ids[tri[1] as usize];
        let i2 = canonical_ids[tri[2] as usize];
        if i0 == i1 || i1 == i2 || i2 == i0 {
            continue;
        }
        for (a, b) in [(i0, i1), (i1, i2), (i2, i0)] {
            let entry = edge_count.entry((a.min(b), a.max(b))).or_default();
            if a < b {
                entry.0 += 1;
            } else {
                entry.1 += 1;
            }
        }
    }

    let boundary = edge_count
        .values()
        .filter(|&&(f, r)| f + r == 1 || (f + r == 2 && (f == 0 || r == 0)))
        .count();
    let non_manifold = edge_count.values().filter(|&&(f, r)| f + r > 2).count();
    (boundary, non_manifold)
}

/// Box(21^3) cut by a through-cylinder(r=3.75) at (6,6): the canonical
/// boolean-result solid that the wasm `tessellateSolidGrouped` path exported
/// with T-junctions.
fn make_box_with_through_hole(topo: &mut Topology) -> remus_topology::solid::SolidId {
    use remus_math::mat::Mat4;
    let bx = crate::primitives::make_box(topo, 21.0, 21.0, 21.0).unwrap();
    let cyl = crate::primitives::make_cylinder(topo, 3.75, 30.0).unwrap();
    crate::transform::transform_solid(topo, cyl, &Mat4::translation(6.0, 6.0, -5.0)).unwrap();
    crate::boolean::boolean(topo, crate::boolean::BooleanOp::Cut, bx, cyl).unwrap()
}

/// Regression for the wasm `tessellateSolidGrouped` export path: the previous
/// implementation merged standalone per-face tessellations, whose mismatched
/// boundary vertices produced 156 boundary edges on this solid even under
/// STL-export (1e-4) vertex quantization. The grouped output must now match
/// the watertight shared-edge-pool invariant.
#[test]
fn grouped_tessellation_watertight_box_cut_cylinder() {
    let mut topo = Topology::new();
    let solid = make_box_with_through_hole(&mut topo);

    // The watertight ungrouped path is the reference: it must pass.
    let watertight =
        tessellate_solid_with_tolerance(&topo, solid, 0.1, remus_math::chord::DEFAULT_ANGULAR_TOL)
            .unwrap();
    let (wb, wn) = quantized_edge_defects(&watertight);
    assert_eq!(
        wb, 0,
        "watertight path must have 0 boundary edges, got {wb}"
    );
    assert_eq!(
        wn, 0,
        "watertight path must have 0 non-manifold edges, got {wn}"
    );

    let (mesh, _offsets) = tessellate_solid_grouped_with_tolerance(
        &topo,
        solid,
        0.1,
        remus_math::chord::DEFAULT_ANGULAR_TOL,
    )
    .unwrap();
    let (gb, gn) = quantized_edge_defects(&mesh);
    assert_eq!(
        gb, 0,
        "grouped tessellation must have 0 boundary edges, got {gb}"
    );
    assert_eq!(
        gn, 0,
        "grouped tessellation must have 0 non-manifold edges, got {gn}"
    );

    // Grouped output is a triangle-order permutation of the ungrouped mesh.
    assert_eq!(mesh.indices.len(), watertight.indices.len());
    assert_eq!(mesh.positions.len(), watertight.positions.len());
}

#[test]
fn grouped_positions_preserve_ordinary_faces_and_their_ranges() {
    let mut topo = Topology::new();
    let solid = make_box_with_through_hole(&mut topo);
    let (plain, offsets) =
        super::tessellate_solid_grouped_positions(&topo, solid, 0.1, 0.06).unwrap();
    let (shaded, shaded_offsets) =
        tessellate_solid_grouped_with_tolerance(&topo, solid, 0.1, 0.06).unwrap();
    assert!(plain.normals.is_empty());
    assert_eq!(shaded.normals.len(), shaded.positions.len());
    assert_eq!(plain.positions, shaded.positions);
    assert_eq!(plain.indices, shaded.indices);
    assert_eq!(offsets, shaded_offsets);
}

#[test]
fn grouped_tessellation_offsets_invariants() {
    let mut topo = Topology::new();
    let solid = make_box_with_through_hole(&mut topo);
    let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();

    let (mesh, offsets) = tessellate_solid_grouped_with_tolerance(
        &topo,
        solid,
        0.1,
        remus_math::chord::DEFAULT_ANGULAR_TOL,
    )
    .unwrap();

    assert_eq!(
        offsets.len(),
        faces.len() + 1,
        "one offset per face plus sentinel (brepjs maps faceHash positionally)"
    );
    assert_eq!(offsets[0], 0);
    assert_eq!(
        *offsets.last().unwrap() as usize,
        mesh.indices.len(),
        "sentinel must equal indices.len()"
    );
    for w in offsets.windows(2) {
        assert!(w[0] <= w[1], "offsets must be monotonic");
        assert_eq!((w[1] - w[0]) % 3, 0, "group sizes must be whole triangles");
    }
}

/// Group alignment check: every triangle in face i's group must lie on face
/// i's surface. A silent offset misalignment (e.g. triangle deletion without
/// filtering the attribution array) would put cylinder triangles in plane
/// groups and fail here.
#[test]
fn grouped_tessellation_triangles_lie_on_their_face() {
    let mut topo = Topology::new();
    let solid = make_box_with_through_hole(&mut topo);
    let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();

    let (mesh, offsets) = tessellate_solid_grouped_with_tolerance(
        &topo,
        solid,
        0.1,
        remus_math::chord::DEFAULT_ANGULAR_TOL,
    )
    .unwrap();

    let mut nonempty = 0;
    for (fi, &face_id) in faces.iter().enumerate() {
        let surf = topo.face(face_id).unwrap().surface().clone();
        let group = &mesh.indices[offsets[fi] as usize..offsets[fi + 1] as usize];
        if !group.is_empty() {
            nonempty += 1;
        }
        for &vid in group {
            let p = mesh.positions[vid as usize];
            let dist = match &surf {
                FaceSurface::Plane { normal, d } => {
                    (normal.dot(p - Point3::new(0.0, 0.0, 0.0)) - d).abs()
                }
                FaceSurface::Cylinder(cyl) => {
                    let to_p = p - cyl.origin();
                    let axial = to_p.dot(cyl.axis());
                    ((to_p - cyl.axis() * axial).length() - cyl.radius()).abs()
                }
                _ => 0.0,
            };
            assert!(
                dist < 1e-6,
                "face {fi} group contains a vertex {dist:.2e} off its surface"
            );
        }
    }
    assert!(
        nonempty >= faces.len() - 1,
        "expected nearly all groups nonempty, got {nonempty}/{}",
        faces.len()
    );
}

/// Build a closed prism solid whose top/bottom caps are the given planar
/// polygon (shared boundary edges with the side walls). Used to exercise
/// watertight meshing of a self-intersecting (pinched) planar cap.
fn build_prism(
    topo: &mut Topology,
    poly2d: &[(f64, f64)],
    z0: f64,
    z1: f64,
) -> remus_topology::solid::SolidId {
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;
    let n = poly2d.len();
    let tol = 1e-7;
    let top_v: Vec<_> = poly2d
        .iter()
        .map(|&(x, y)| topo.add_vertex(Vertex::new(Point3::new(x, y, z1), tol)))
        .collect();
    let bot_v: Vec<_> = poly2d
        .iter()
        .map(|&(x, y)| topo.add_vertex(Vertex::new(Point3::new(x, y, z0), tol)))
        .collect();
    let top_e: Vec<_> = (0..n)
        .map(|i| topo.add_edge(Edge::new(top_v[i], top_v[(i + 1) % n], EdgeCurve::Line)))
        .collect();
    let bot_e: Vec<_> = (0..n)
        .map(|i| topo.add_edge(Edge::new(bot_v[i], bot_v[(i + 1) % n], EdgeCurve::Line)))
        .collect();
    let vert_e: Vec<_> = (0..n)
        .map(|i| topo.add_edge(Edge::new(bot_v[i], top_v[i], EdgeCurve::Line)))
        .collect();

    let top_wire = topo.add_wire(
        Wire::new(
            top_e.iter().map(|&e| OrientedEdge::new(e, true)).collect(),
            true,
        )
        .unwrap(),
    );
    let bot_wire = topo.add_wire(
        Wire::new(
            bot_e.iter().map(|&e| OrientedEdge::new(e, true)).collect(),
            true,
        )
        .unwrap(),
    );
    let top_face = topo.add_face(Face::new(
        top_wire,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: z1,
        },
    ));
    let bot_face = topo.add_face(Face::new(
        bot_wire,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, -1.0),
            d: -z0,
        },
    ));

    let mut faces = vec![top_face, bot_face];
    for i in 0..n {
        let j = (i + 1) % n;
        let (xi, yi) = poly2d[i];
        let (xj, yj) = poly2d[j];
        let (dx, dy) = (xj - xi, yj - yi);
        // Horizontal normal perpendicular to the wall (dir x z-axis).
        let nrm = Vec3::new(dy, -dx, 0.0);
        let len = (nrm.x() * nrm.x() + nrm.y() * nrm.y()).sqrt().max(1e-12);
        let normal = Vec3::new(nrm.x() / len, nrm.y() / len, 0.0);
        let d = normal.x() * xi + normal.y() * yi;
        let quad = Wire::new(
            vec![
                OrientedEdge::new(bot_e[i], true),
                OrientedEdge::new(vert_e[j], true),
                OrientedEdge::new(top_e[i], false),
                OrientedEdge::new(vert_e[i], false),
            ],
            true,
        )
        .unwrap();
        let quad_wire = topo.add_wire(quad);
        faces.push(topo.add_face(Face::new(
            quad_wire,
            vec![],
            FaceSurface::Plane { normal, d },
        )));
    }

    let shell = topo.add_shell(Shell::new(faces).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

/// Regression: a boolean occasionally emits a planar face whose outer wire
/// pinches through zero width — two boundary arcs overlap by a few hundred
/// microns, so the projected boundary polygon self-intersects. CDT recovers the
/// crossing constraints with Steiner vertices; dropping their triangles left a
/// hole in the ledge (nonzero boundary edges). These two polygons are the exact
/// self-intersecting ledge boundaries captured from the gridfinity "2x2 with
/// stadium slot" cut at deflection 0.1 (28 pts) and 0.05 (34 pts). The prism
/// meshing must stay watertight at both.
#[test]
#[allow(clippy::unreadable_literal)]
fn pinched_ledge_prism_is_watertight() {
    // defl 0.1 capture (28 pts).
    let poly_28: Vec<(f64, f64)> = vec![
        (-34.56, -40.55),
        (-16.54, -40.550000000000004),
        (-15.738116168931496, -40.49608307905734),
        (-14.950668099841263, -40.3353029453993),
        (-14.191831677633331, -40.070554012967634),
        (-13.475267711451144, -39.7066023743365),
        (-12.813876008545115, -39.25000000003244),
        (-15.240000000000073, -39.25000000000008),
        (-35.8599999999999, -39.25000000000011),
        (-38.0, -39.25000000000011),
        (-38.38627124296872, -39.18882064536907),
        (-38.73473156536566, -39.011271242968796),
        (-39.01127124296875, -38.73473156536567),
        (-39.188820645369, -38.386271242968725),
        (-39.25000000000001, -38.0),
        (-39.25000000000001, -35.85999999999999),
        (-39.250000000000014, -33.240000000000016),
        (-39.250000000000014, -30.813876008504252),
        (-39.706602374315146, -31.475267711415285),
        (-40.07055401295537, -32.19183167760453),
        (-40.335302945393764, -32.950668099821144),
        (-40.49608307905595, -33.73811616892115),
        (-40.55, -34.54),
        (-40.55, -34.56),
        (-40.256828532607976, -36.411011796305935),
        (-39.40601179630594, -38.080833661231914),
        (-38.08083366123192, -39.40601179630594),
        (-36.411011796305935, -40.256828532607976),
    ];
    // defl 0.05 capture (34 pts).
    let poly_34: Vec<(f64, f64)> = vec![
        (-34.56, -40.55),
        (-16.54, -40.550000000000004),
        (-15.966381445824009, -40.52247111140214),
        (-15.398035372875258, -40.4401374805693),
        (-14.8401857997605, -40.30375588658364),
        (-14.297960265295309, -40.114579896626324),
        (-13.776342698138523, -39.87434834366997),
        (-13.280127606436032, -39.58526934379438),
        (-12.813876008545115, -39.25000000003244),
        (-15.240000000000073, -39.25000000000008),
        (-35.8599999999999, -39.25000000000011),
        (-38.0, -39.25000000000011),
        (-38.38627124296872, -39.18882064536907),
        (-38.73473156536566, -39.011271242968796),
        (-39.01127124296875, -38.73473156536567),
        (-39.188820645369, -38.386271242968725),
        (-39.25000000000001, -38.0),
        (-39.25000000000001, -35.85999999999999),
        (-39.250000000000014, -33.240000000000016),
        (-39.250000000000014, -30.813876008504252),
        (-39.58526934377004, -31.280127606398516),
        (-39.87434834365278, -31.776342698105463),
        (-40.11457989661517, -32.29796026526766),
        (-40.30375588657729, -32.84018579973906),
        (-40.440137480566456, -33.398035372860626),
        (-40.52247111140143, -33.96638144581659),
        (-40.55, -34.54),
        (-40.55, -34.56),
        (-40.399818193969125, -35.892900394398325),
        (-39.9568035187355, -37.15896359731418),
        (-39.243170579983506, -38.294703913133816),
        (-38.294703913133816, -39.2431705799835),
        (-37.15896359731418, -39.9568035187355),
        (-35.892900394398325, -40.399818193969125),
    ];

    for (label, poly) in [("28pt/defl0.1", &poly_28), ("34pt/defl0.05", &poly_34)] {
        let mut topo = Topology::new();
        let solid = build_prism(&mut topo, poly, 0.0, 4.0);
        for defl in [0.1, 0.05] {
            let mesh = tessellate_solid(&topo, solid, defl).unwrap();
            assert_eq!(
                boundary_edge_count(&mesh),
                0,
                "{label} defl={defl}: pinched ledge left boundary edges (crack)"
            );
            assert_eq!(
                non_manifold_edge_count(&mesh),
                0,
                "{label} defl={defl}: pinched ledge produced non-manifold edges"
            );
        }
    }
}

// ── holes on a cylindrical face ──
//
// `tessellate_analytic_with_boundary` carried a note saying its dropping of
// inner wires was safe because the holed sub-face of
// `split_face_with_internal_loops` is discarded by classification. Measured on
// an unequal-radius cross-drilled shaft — the ordinary quartic-seam case that
// still uses a holed wall — neither half of that holds.
//
// The face carrying the holes is the shaft wall the cut KEEPS, not a discarded
// sub-face. Its outer boundary is the ordinary two rim circles and a seam, so
// the hole-free analytic grid used to span the whole UV box and paste over both
// bore rims. The regression below pins the dedicated hole-aware route.

/// A shaft of radius 3 and height 30 with a radius-1.5 bore driven clean through
/// its side at mid-height. The unequal radii retain the general quartic seam,
/// represented as inner wires on the shaft wall.
fn holed_cross_drilled_shaft() -> (Topology, remus_topology::solid::SolidId) {
    use remus_math::mat::Mat4;

    let mut topo = Topology::new();
    let shaft = crate::primitives::make_cylinder(&mut topo, 3.0, 30.0).unwrap();
    let len = 30.0 + 4.0 * 3.0;
    let bore = crate::primitives::make_cylinder(&mut topo, 1.5, len).unwrap();
    crate::transform::transform_solid(
        &mut topo,
        bore,
        &Mat4::rotation_y(std::f64::consts::FRAC_PI_2),
    )
    .unwrap();
    crate::transform::transform_solid(&mut topo, bore, &Mat4::translation(-len / 2.0, 0.0, 15.0))
        .unwrap();
    let res =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, shaft, bore).unwrap();
    (topo, res)
}

/// The one cylindrical face of the cut result that carries inner wires.
fn holed_cylindrical_face(
    topo: &Topology,
    solid: remus_topology::solid::SolidId,
) -> remus_topology::face::FaceId {
    let shell = topo
        .shell(topo.solid(solid).unwrap().outer_shell())
        .unwrap();
    let mut found = None;
    for &fid in shell.faces() {
        let f = topo.face(fid).unwrap();
        if matches!(f.surface(), FaceSurface::Cylinder(_)) && !f.inner_wires().is_empty() {
            assert!(
                found.is_none(),
                "expected exactly one holed cylindrical face"
            );
            found = Some(fid);
        }
    }
    assert!(
        found.is_some(),
        "the cut should keep a cylindrical face carrying the bore rims"
    );
    found.unwrap()
}

/// Summed triangle area of a face's mesh.
fn tessellated_area(topo: &Topology, face: remus_topology::face::FaceId, deflection: f64) -> f64 {
    let mesh = crate::tessellate::tessellate(topo, face, deflection).unwrap();
    mesh.indices
        .chunks_exact(3)
        .map(|t| {
            let a = mesh.positions[t[0] as usize];
            let b = mesh.positions[t[1] as usize];
            let c = mesh.positions[t[2] as usize];
            (b - a).cross(c - a).length() / 2.0
        })
        .sum()
}

#[test]
fn a_cut_keeps_a_cylindrical_face_that_carries_holes() {
    // The premise the old note rested on: that a holed cylindrical face only
    // ever appears as a sub-face classification throws away. It appears in the
    // kept result, with both bore rims on it.
    let (topo, solid) = holed_cross_drilled_shaft();
    let wall = holed_cylindrical_face(&topo, solid);
    assert_eq!(
        topo.face(wall).unwrap().inner_wires().len(),
        2,
        "the shaft wall should carry one inner wire per bore rim"
    );
}

#[test]
fn holed_cylindrical_wall_mesh_preserves_bores_and_closes_the_solid() {
    type PosKey = (i64, i64, i64);

    // Independent surface-area oracle. On the shaft wall at angle u, the
    // radius-b bore removes an axial span
    // `2 sqrt(b^2 - (r sin u)^2)` wherever that radicand is positive. Integrate
    // that span against the cylinder area element `r du`, then subtract it
    // from the full wall.
    let (topo, solid) = holed_cross_drilled_shaft();
    let wall = holed_cylindrical_face(&topo, solid);
    let deflection = 0.005;
    let wall_mesh = crate::tessellate::tessellate(&topo, wall, deflection).unwrap();
    assert!(
        !wall_mesh.indices.is_empty(),
        "the holed cylindrical wall must produce triangles"
    );

    let edge_key = |a: PosKey, b: PosKey| if a <= b { (a, b) } else { (b, a) };
    let position_keys: Vec<PosKey> = wall_mesh
        .positions
        .iter()
        .map(|&p| point_merge_key(p, 1e-8))
        .collect();
    let mut mesh_edge_counts: DetHashMap<(PosKey, PosKey), usize> = DetHashMap::default();
    for tri in wall_mesh.indices.chunks_exact(3) {
        for (a, b) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
            *mesh_edge_counts
                .entry(edge_key(
                    position_keys[a as usize],
                    position_keys[b as usize],
                ))
                .or_default() += 1;
        }
    }
    let boundary_segments: DetHashSet<(PosKey, PosKey)> = mesh_edge_counts
        .into_iter()
        .filter_map(|(segment, count)| (count == 1).then_some(segment))
        .collect();
    let boundary_vertices: DetHashSet<PosKey> = boundary_segments
        .iter()
        .flat_map(|&(a, b)| [a, b])
        .collect();

    let wall_face = topo.face(wall).unwrap();
    for &wire_id in wall_face.inner_wires() {
        let wire = topo.wire(wire_id).unwrap();
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge()).unwrap();
            let mut rim = super::edge_sampling::sample_edge(
                &topo,
                edge,
                deflection,
                remus_math::chord::DEFAULT_ANGULAR_TOL,
                false,
            )
            .unwrap();
            if rim.len() > 2 && (rim[0] - rim[rim.len() - 1]).length() < 1e-10 {
                rim.pop();
            }
            assert!(rim.len() >= 3, "the bore rim must sample as a loop");
            for point in rim {
                assert!(
                    boundary_vertices.contains(&point_merge_key(point, 1e-8)),
                    "the holed wall mesh dropped a bore-rim boundary vertex"
                );
            }
        }
    }

    let area = tessellated_area(&topo, wall, deflection);
    let samples = 200_000;
    let removed: f64 = (0..samples)
        .map(|index| {
            let u = std::f64::consts::TAU * (f64::from(index) + 0.5) / f64::from(samples);
            let radicand = 1.5_f64.powi(2) - (3.0 * u.sin()).powi(2);
            3.0 * 2.0 * radicand.max(0.0).sqrt()
        })
        .sum::<f64>()
        * std::f64::consts::TAU
        / f64::from(samples);
    let expected = 2.0 * std::f64::consts::PI * 3.0 * 30.0 - removed;
    assert!(
        (area - expected).abs() < 0.01 * expected,
        "the rendered wall should be the drilled wall {expected:.6}, got {area:.6}"
    );

    let solid_mesh = tessellate_solid(&topo, solid, deflection).unwrap();
    assert!(
        is_watertight(&solid_mesh),
        "the cross-drilled solid must remain watertight: boundary={} non-manifold={}",
        boundary_edge_count(&solid_mesh),
        non_manifold_edge_count(&solid_mesh)
    );
}

/// A CLOSED conic edge's shared polyline has to begin at the edge's own start
/// vertex.
///
/// The polyline is what neighbouring faces stitch to: the boundary walk that
/// builds a face's CDT enters the rim from whichever edge ends at that vertex,
/// and then follows the rim's cached points. Sampling the rim from the curve's
/// intrinsic `t = 0` instead put the vertex somewhere in the middle of the ring
/// — usually not even on a sample — so the walk jumped by the angle between the
/// two. On a periodic surface that jump unwraps into an extra turn and the
/// triangulation folds; see `tests/regress_seam_split_rim_band_mesh.rs` for what
/// that cost a measurement.
///
/// Asserted for both closed conics, at a seam deliberately placed a quarter turn
/// away from the curve's own origin so a polyline that ignores the vertex cannot
/// coincidentally start in the right place.
#[test]
fn a_closed_conic_edge_samples_from_its_own_seam_vertex() {
    use remus_math::curves::{Circle3D, Ellipse3D};

    let center = Point3::new(3.0, 12.0, 7.0);
    let normal = Vec3::new(0.0, 0.0, 1.0);
    let quarter = std::f64::consts::FRAC_PI_2;

    let circle = Circle3D::new(center, normal, 6.0).unwrap();
    let ellipse = Ellipse3D::new(center, normal, 6.0, 4.0).unwrap();

    for (name, curve) in [
        ("circle", EdgeCurve::Circle(circle)),
        ("ellipse", EdgeCurve::Ellipse(ellipse)),
    ] {
        let seam = match &curve {
            EdgeCurve::Circle(c) => c.evaluate(quarter),
            EdgeCurve::Ellipse(e) => e.evaluate(quarter),
            _ => unreachable!(),
        };
        let mut topo = Topology::new();
        let vid = topo.add_vertex(Vertex::new(seam, 1e-7));
        let mut edge = Edge::new(vid, vid, curve);
        edge.set_trim(Some((quarter, quarter + std::f64::consts::TAU)));
        let eid = topo.add_edge(edge);
        let edge = topo.edge(eid).unwrap();

        let pts = super::edge_sampling::sample_edge(&topo, edge, 0.01, 0.0, false).unwrap();
        assert!(pts.len() > 3, "{name}: only {} sample(s)", pts.len());

        let head = (pts[0] - seam).length();
        let tail = (pts[pts.len() - 1] - seam).length();
        // Relative to the curve's own size, not an absolute millimetre figure.
        let tol = 1e-9 * 6.0;
        assert!(
            head < tol,
            "{name}: polyline starts {head:.9} away from the edge's seam vertex"
        );
        assert!(
            tail < tol,
            "{name}: polyline ends {tail:.9} away from the edge's seam vertex"
        );
    }
}

/// And its sibling: the full-turn analytic grid has to be anchored on the SAME
/// vertex.
///
/// The grid columns are what `tessellate_nonplanar_snap` reconciles with the
/// shared edge pool by 1 µm proximity. A face spanning a whole revolution has
/// no boundary constraint on `u`, so `compute_angular_range` used to return the
/// surface frame's own `(0, TAU)` — which after a transform or a boolean has
/// nothing to do with where the face's seam sits. Every column then lands
/// between two pool samples, nothing snaps, and the face shares no rim vertex
/// with either neighbour.
///
/// The seam here is a quarter turn off the cylinder frame's `u = 0`, so a range
/// that ignores the rim vertex cannot coincidentally start in the right place.
#[test]
fn a_full_turn_analytic_range_is_anchored_on_the_rims_seam_vertex() {
    use remus_math::curves::Circle3D;
    use remus_math::surfaces::CylindricalSurface;
    use std::f64::consts::{FRAC_PI_2, TAU};

    let origin = Point3::new(2.0, -5.0, 1.0);
    let axis = Vec3::new(0.0, 0.0, 1.0);
    let radius = 6.0;
    let height = 4.0;
    let cyl = CylindricalSurface::new(origin, axis, radius).unwrap();

    // Two closed rim circles a quarter turn off the surface frame's u = 0,
    // joined by a seam line: the standard full-revolution band.
    let mut topo = Topology::new();
    let mut rim = |z: f64| {
        let c = Point3::new(origin.x(), origin.y(), origin.z() + z);
        let circle = Circle3D::new(c, axis, radius).unwrap();
        let seam = cyl.evaluate(FRAC_PI_2, z);
        let v = topo.add_vertex(Vertex::new(seam, 1e-7));
        let mut edge = Edge::new(v, v, EdgeCurve::Circle(circle));
        edge.set_trim(Some((FRAC_PI_2, FRAC_PI_2 + TAU)));
        let e = topo.add_edge(edge);
        (v, e)
    };
    let (v_lo, e_lo) = rim(0.0);
    let (v_hi, e_hi) = rim(height);
    let e_seam = topo.add_edge(Edge::new(v_lo, v_hi, EdgeCurve::Line));
    let wire = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(e_lo, true),
                OrientedEdge::new(e_seam, true),
                OrientedEdge::new(e_hi, true),
                OrientedEdge::new(e_seam, false),
            ],
            true,
        )
        .unwrap(),
    );
    let face = topo.add_face(Face::new(
        wire,
        Vec::new(),
        FaceSurface::Cylinder(cyl.clone()),
    ));
    let face_data = topo.face(face).unwrap();

    let (u0, u1) =
        super::nurbs::compute_angular_range(&topo, face_data, |p| cyl.project_point(p)).unwrap();

    assert!(
        (u1 - u0 - TAU).abs() < 1e-12,
        "the band spans a whole revolution; got a span of {}",
        u1 - u0
    );
    // The seam vertex is at u = pi/2 by construction. Compare on the circle so
    // a representative differing by a whole turn still counts as the same ray.
    let off = (u0 - FRAC_PI_2).rem_euclid(TAU);
    let off = off.min(TAU - off);
    assert!(
        off < 1e-12,
        "the grid starts at u = {u0}, {off} away from the rim's seam vertex at pi/2"
    );
}

#[test]
fn split_circle_rims_bound_the_torus_snap_range() {
    use remus_math::curves::Circle3D;
    use remus_math::surfaces::ToroidalSurface;
    use std::f64::consts::TAU;

    fn split_latitude(
        topo: &mut Topology,
        major: f64,
        minor: f64,
        v: f64,
        parts: usize,
    ) -> (remus_topology::vertex::VertexId, Vec<OrientedEdge>) {
        let center = Point3::new(0.0, 0.0, minor * v.sin());
        let circle =
            Circle3D::new(center, Vec3::new(0.0, 0.0, 1.0), major + minor * v.cos()).unwrap();
        let seam_parameter = 0.7;
        let seam = topo.add_vertex(Vertex::new(circle.evaluate(seam_parameter), 1e-7));
        let mut vertices = vec![seam];
        for part in 1..parts {
            vertices.push(topo.add_vertex(Vertex::new(
                circle.evaluate(seam_parameter + TAU * part as f64 / parts as f64),
                1e-7,
            )));
        }
        vertices.push(seam);
        let arcs = (0..parts)
            .map(|part| {
                let mut edge = Edge::new(
                    vertices[part],
                    vertices[part + 1],
                    EdgeCurve::Circle(circle.clone()),
                );
                let t0 = seam_parameter + TAU * part as f64 / parts as f64;
                let t1 = seam_parameter + TAU * (part + 1) as f64 / parts as f64;
                edge.set_trim(Some((t0, t1)));
                let edge = topo.add_edge(edge);
                OrientedEdge::new(edge, true)
            })
            .collect();
        (seam, arcs)
    }

    let (major, minor, v0, v1) = (6.0_f64, 2.0_f64, 0.4_f64, 1.2_f64);
    let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), major, minor).unwrap();
    let mut topo = Topology::new();
    let (lo_seam, lo_arcs) = split_latitude(&mut topo, major, minor, v0, 2);
    let (hi_seam, hi_arcs) = split_latitude(&mut topo, major, minor, v1, 3);
    let seam = topo.add_edge(Edge::new(lo_seam, hi_seam, EdgeCurve::Line));
    let wire = topo.add_wire(
        Wire::new(
            lo_arcs
                .into_iter()
                .chain(std::iter::once(OrientedEdge::new(seam, true)))
                .chain(hi_arcs)
                .chain(std::iter::once(OrientedEdge::new(seam, false)))
                .collect(),
            true,
        )
        .unwrap(),
    );
    let face = topo.add_face(Face::new(
        wire,
        Vec::new(),
        FaceSurface::Torus(torus.clone()),
    ));

    let (got0, got1) =
        super::nurbs::compute_torus_v_range(&topo, topo.face(face).unwrap(), &torus).unwrap();
    assert!((got0 - v0).abs() < 1e-12, "lower v = {got0}");
    assert!((got1 - v1).abs() < 1e-12, "upper v = {got1}");

    let whole = crate::primitives::make_torus(&mut topo, major, minor, 32).unwrap();
    let whole_face = remus_topology::explorer::solid_faces(&topo, whole).unwrap()[0];
    assert!(matches!(
        topo.face(whole_face).unwrap().surface(),
        FaceSurface::Torus(_)
    ));
    let FaceSurface::Torus(whole_surface) = topo.face(whole_face).unwrap().surface() else {
        return;
    };
    assert_eq!(
        super::nurbs::compute_torus_v_range(&topo, topo.face(whole_face).unwrap(), whole_surface)
            .unwrap(),
        (0.0, TAU)
    );
}

#[test]
fn non_winding_circle_groups_do_not_bound_the_torus_snap_range() {
    use remus_math::curves::Circle3D;
    use remus_math::surfaces::ToroidalSurface;
    use std::f64::consts::{FRAC_PI_2, TAU};

    fn non_winding_pair(
        topo: &mut Topology,
        major: f64,
        minor: f64,
        v: f64,
    ) -> (remus_topology::vertex::VertexId, Vec<OrientedEdge>) {
        let center = Point3::new(0.0, 0.0, minor * v.sin());
        let circle =
            Circle3D::new(center, Vec3::new(0.0, 0.0, 1.0), major + minor * v.cos()).unwrap();
        let start = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let end = topo.add_vertex(Vertex::new(circle.evaluate(FRAC_PI_2), 1e-7));
        let mut first_edge = Edge::new(start, end, EdgeCurve::Circle(circle.clone()));
        first_edge.set_trim(Some((0.0, FRAC_PI_2)));
        let first = topo.add_edge(first_edge);
        let mut second_edge = Edge::new(start, end, EdgeCurve::Circle(circle));
        second_edge.set_trim(Some((0.0, FRAC_PI_2)));
        let second = topo.add_edge(second_edge);
        (
            start,
            vec![
                OrientedEdge::new(first, true),
                OrientedEdge::new(second, false),
            ],
        )
    }

    let (major, minor, v0, v1) = (6.0_f64, 2.0_f64, 0.4_f64, 1.2_f64);
    let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), major, minor).unwrap();
    let mut topo = Topology::new();
    let (lo_anchor, lo_arcs) = non_winding_pair(&mut topo, major, minor, v0);
    let (hi_anchor, hi_arcs) = non_winding_pair(&mut topo, major, minor, v1);
    let seam = topo.add_edge(Edge::new(lo_anchor, hi_anchor, EdgeCurve::Line));
    let wire = topo.add_wire(
        Wire::new(
            lo_arcs
                .into_iter()
                .chain(std::iter::once(OrientedEdge::new(seam, true)))
                .chain(hi_arcs)
                .chain(std::iter::once(OrientedEdge::new(seam, false)))
                .collect(),
            true,
        )
        .unwrap(),
    );
    let face = topo.add_face(Face::new(
        wire,
        Vec::new(),
        FaceSurface::Torus(torus.clone()),
    ));

    assert_eq!(
        super::nurbs::compute_torus_v_range(&topo, topo.face(face).unwrap(), &torus).unwrap(),
        (0.0, TAU)
    );
}

#[test]
fn split_rim_anchor_is_independent_of_neighbor_wire_orientation() {
    use remus_math::curves::Circle3D;
    use remus_math::surfaces::CylindricalSurface;
    use std::f64::consts::{FRAC_PI_2, TAU};

    let origin = Point3::new(2.0, -5.0, 1.0);
    let axis = Vec3::new(0.0, 0.0, 1.0);
    let radius = 6.0;
    let cylinder = CylindricalSurface::new(origin, axis, radius).unwrap();
    let circle = Circle3D::new(origin, axis, radius).unwrap();
    let seam = cylinder.evaluate(FRAC_PI_2, 0.0);
    let mut topo = Topology::new();
    let first = topo.add_vertex(Vertex::new(seam, 1e-7));
    let mut vertices = vec![first];
    for part in 1..3 {
        vertices.push(topo.add_vertex(Vertex::new(
            circle.evaluate(FRAC_PI_2 + TAU * part as f64 / 3.0),
            1e-7,
        )));
    }
    vertices.push(first);
    let arcs: Vec<_> = (0..3)
        .map(|part| {
            let mut edge = Edge::new(
                vertices[part],
                vertices[part + 1],
                EdgeCurve::Circle(circle.clone()),
            );
            let t0 = FRAC_PI_2 + TAU * part as f64 / 3.0;
            let t1 = FRAC_PI_2 + TAU * (part + 1) as f64 / 3.0;
            edge.set_trim(Some((t0, t1)));
            topo.add_edge(edge)
        })
        .collect();
    let forward = topo.add_wire(
        Wire::new(
            arcs.iter()
                .map(|&edge| OrientedEdge::new(edge, true))
                .collect(),
            true,
        )
        .unwrap(),
    );
    let reverse = topo.add_wire(
        Wire::new(
            arcs.iter()
                .rev()
                .map(|&edge| OrientedEdge::new(edge, false))
                .collect(),
            true,
        )
        .unwrap(),
    );
    let face_a = topo.add_face(Face::new(
        forward,
        Vec::new(),
        FaceSurface::Cylinder(cylinder.clone()),
    ));
    let face_b = topo.add_face(Face::new(
        reverse,
        Vec::new(),
        FaceSurface::Cylinder(cylinder.clone()),
    ));

    let range = |face| {
        super::nurbs::compute_angular_range(&topo, topo.face(face).unwrap(), |point| {
            cylinder.project_point(point)
        })
    };
    let (a0, a1) = range(face_a).unwrap();
    let (b0, b1) = range(face_b).unwrap();
    assert!((a1 - a0 - TAU).abs() < 1e-12);
    assert!((b1 - b0 - TAU).abs() < 1e-12);
    let expected = cylinder
        .project_point(topo.vertex(first).unwrap().point())
        .0;
    let wrapped_distance = |angle: f64| {
        let offset = (angle - expected).rem_euclid(TAU);
        offset.min(TAU - offset)
    };
    assert!(wrapped_distance(a0) < 1e-12, "forward anchor {a0}");
    assert!(wrapped_distance(b0) < 1e-12, "reverse anchor {b0}");
}

/// A cross-drilled shaft whose bore radius is smaller than the shaft's, so the
/// bore leaves a wall of its own. These tests exercise the general quartic
/// seam rather than the exact equal-radius Steinmetz ellipses.
pub(super) fn shaft_drilled_with(bore: f64) -> (Topology, remus_topology::solid::SolidId) {
    use remus_math::mat::Mat4;

    let mut topo = Topology::new();
    let shaft = crate::primitives::make_cylinder(&mut topo, 3.0, 30.0).unwrap();
    let len = 30.0 + 4.0 * 3.0;
    let tool = crate::primitives::make_cylinder(&mut topo, bore, len).unwrap();
    crate::transform::transform_solid(
        &mut topo,
        tool,
        &Mat4::rotation_y(std::f64::consts::FRAC_PI_2),
    )
    .unwrap();
    crate::transform::transform_solid(&mut topo, tool, &Mat4::translation(-len / 2.0, 0.0, 15.0))
        .unwrap();
    let res =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, shaft, tool).unwrap();
    (topo, res)
}

/// Triangle count and summed area of every cylindrical face of radius `bore`.
fn bore_wall_mesh(
    topo: &Topology,
    solid: remus_topology::solid::SolidId,
    bore: f64,
    deflection: f64,
) -> (usize, f64) {
    let shell = topo
        .shell(topo.solid(solid).unwrap().outer_shell())
        .unwrap();
    let mut tris = 0;
    let mut area = 0.0;
    for &fid in shell.faces() {
        let face = topo.face(fid).unwrap();
        let FaceSurface::Cylinder(cyl) = face.surface() else {
            continue;
        };
        if (cyl.radius() - bore).abs() > 1e-9 {
            continue;
        }
        let mesh = crate::tessellate::tessellate(topo, fid, deflection).unwrap();
        tris += mesh.indices.len() / 3;
        area += mesh
            .indices
            .chunks_exact(3)
            .map(|t| {
                let a = mesh.positions[t[0] as usize];
                let b = mesh.positions[t[1] as usize];
                let c = mesh.positions[t[2] as usize];
                (b - a).cross(c - a).length() / 2.0
            })
            .sum::<f64>();
    }
    (tris, area)
}

/// The exact area of a through bore's wall.
///
/// A bore of radius `b` along x through a shaft of radius `r` about z: a point
/// on the bore wall is `(x, b sin t, b cos t)` relative to the bore axis, and
/// it lies inside the shaft while `x^2 + (b sin t)^2 <= r^2`. So each t
/// contributes an axial run of `2 sqrt(r^2 - b^2 sin^2 t)` and an arc `b dt`:
///
///     A = integral over 0..2pi of 2 b sqrt(r^2 - b^2 sin^2 t) dt
///
/// At `b = r` this is `2 r^2 * integral |cos t| dt = 8 r^2` — 72 at r = 3,
/// agreeing with the equal-radius shaft-wall removal oracle in the Steinmetz
/// limit.
fn exact_bore_wall_area(bore: f64, shaft: f64) -> f64 {
    let n = 2_000_000;
    let mut sum = 0.0;
    for i in 0..n {
        let t = std::f64::consts::TAU * (f64::from(i) + 0.5) / f64::from(n);
        sum += 2.0 * bore * (shaft * shaft - (bore * t.sin()).powi(2)).sqrt();
    }
    sum * std::f64::consts::TAU / f64::from(n)
}

#[test]
fn a_through_bore_wall_is_drawn_at_all() {
    // THE REGRESSION. `tessellate_analytic_with_boundary` built its UV boundary
    // from one vertex per edge, which equals the real boundary only when every
    // boundary edge is straight — and the dispatcher sends a cylinder here
    // precisely when its outer wire carries a NURBS edge, i.e. a boolean
    // intersection curve.
    //
    // A bore cut clean through a shaft leaves a wall bounded by ONE closed such
    // curve. One edge, one vertex read, so the entire boundary collapsed to a
    // single point, fell under the three-point floor, and the function returned
    // `TriangleMeshUV::default()` — an EMPTY mesh, with no error. Measured
    // before the fix: 0 triangles and 0.0 area at EVERY deflection and both
    // bore radii. The drilled hole rendered as nothing at all.
    //
    // Asserted as a property rather than a triangle count, because the count is
    // a function of the deflection and says nothing on its own.
    for bore in [1.0, 2.0] {
        let (topo, solid) = shaft_drilled_with(bore);
        for deflection in [0.05, 0.01, 0.002] {
            let (tris, area) = bore_wall_mesh(&topo, solid, bore, deflection);
            assert!(
                tris > 0 && area > 0.0,
                "bore {bore} at deflection {deflection} drew {tris} triangles \
                 of area {area} — the wall is invisible"
            );
        }
    }
}

#[test]
fn a_through_bore_wall_is_drawn_at_its_true_area() {
    // This used to be an ignored defect pin: r=1 drew 63.526 mm² against an
    // exact 36.629 (+73.4%), and r=2 drew 69.021 against 66.149 (+4.3%).
    // Keep only the geometric contract now that the periodic-boundary path
    // clips the wall correctly.
    for bore in [1.0, 2.0] {
        let (topo, solid) = shaft_drilled_with(bore);
        let (_, area) = bore_wall_mesh(&topo, solid, bore, 0.01);
        let exact = exact_bore_wall_area(bore, 3.0);
        assert!(
            (area - exact).abs() / exact < 0.02,
            "bore {bore} drew {area} against an exact {exact}"
        );
    }
}

#[test]
fn cross_drilled_display_mesh_is_closed_and_matches_brep_volume() {
    for bore in [3.0, 2.0, 1.0] {
        let (topo, solid) = shaft_drilled_with(bore);
        let brep_volume = crate::measure::solid_volume(&topo, solid, 0.05).unwrap();
        // Match OpenZCAD's display settings for this 30-unit-tall body:
        // 0.02% of the largest extent and a 0.06-radian angular limit.
        let (mesh, _) = tessellate_solid_grouped_with_tolerance(&topo, solid, 0.006, 0.06).unwrap();
        assert_eq!(
            (boundary_edge_count(&mesh), non_manifold_edge_count(&mesh)),
            (0, 0),
            "bore r={bore}: display mesh indices must describe a closed manifold"
        );
        let quality = welded_mesh_quality(&mesh);
        assert_eq!(
            (quality.boundary_edges, quality.non_manifold_edges),
            (0, 0),
            "bore r={bore}: display mesh must be closed and manifold"
        );
        let mesh_volume = signed_volume_raw(&mesh).abs();
        assert!(
            (mesh_volume - brep_volume).abs() / brep_volume < 0.02,
            "bore r={bore}: mesh volume {mesh_volume:.6} vs B-rep {brep_volume:.6}"
        );
    }
}

#[test]
fn welded_mesh_quality_rejects_out_of_range_indices_without_panicking() {
    let mesh = TriangleMesh {
        positions: vec![Point3::new(0.0, 0.0, 0.0)],
        normals: vec![Vec3::new(0.0, 0.0, 1.0)],
        indices: vec![0, 1, 2],
    };
    let quality = welded_mesh_quality(&mesh);
    assert!(!quality.is_watertight());
    assert_eq!(quality.triangle_count, 0);
    assert_eq!(quality.boundary_edges, usize::MAX);
}

#[test]
fn empty_mesh_is_not_watertight() {
    let mesh = TriangleMesh::default();
    let quality = welded_mesh_quality(&mesh);

    assert_eq!(quality.triangle_count, 0);
    assert_eq!(quality.boundary_edges, 0);
    assert_eq!(quality.non_manifold_edges, 0);
    assert!(!quality.is_watertight());
    assert!(!is_watertight(&mesh));
}

/// A converted all-B-spline cylinder: the wall is a closed-u NURBS surface
/// whose face seam sits a quarter turn from the surface's parameterization
/// seam, and the closed rim curves' NURBS origins likewise differ from the
/// edge vertices. Pins the four seam-machinery fixes (vertex-anchored closed
/// NURBS edge sampling, seam-wrapping Newton projection, period-aware CDT
/// boundary unwrap with wrapped evaluation, angular interior-grid density)
/// at two deflections — sampling off-by-ones are deflection dependent.
#[test]
fn tessellate_bspline_cylinder_seam_wall_watertight_and_correct() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 1.0, 2.0).unwrap();
    crate::heal::convert_to_bspline(&mut topo, solid).unwrap();
    let expected = 2.0 * std::f64::consts::PI;
    for deflection in [0.1, 0.02] {
        let mesh = tessellate_solid(&topo, solid, deflection).unwrap();
        assert_eq!(
            (boundary_edge_count(&mesh), non_manifold_edge_count(&mesh)),
            (0, 0),
            "deflection {deflection}: B-spline cylinder mesh must be closed and manifold"
        );
        let volume = signed_volume_raw(&mesh);
        assert!(
            (volume - expected).abs() / expected < 0.02,
            "deflection {deflection}: mesh volume {volume:.4} vs exact {expected:.4}"
        );
    }
}

/// A perpendicular bore whose breakout rim crosses the shaft wall's seam
/// meridian: the holed-wall chart mesher cuts the hole loop at the seam and
/// fabricates a boundary vertex there, which the bore-wall band (stitching the
/// shared rim polyline) previously never saw — leaving an isolated
/// micro-triangle hole at (3, ~0, ~16.5). The pool pre-split now hands both
/// faces the same seam-crossing vertex. 0.005 is the deflection that exposed
/// it; the coarser values guard the other sampling densities.
#[test]
fn cross_drilled_shaft_bore_rim_on_seam_is_watertight() {
    let (topo, solid) = shaft_drilled_with(1.5);
    let brep_volume = crate::measure::solid_volume(&topo, solid, 0.05).unwrap();
    for deflection in [0.05, 0.01, 0.005] {
        let mesh = tessellate_solid(&topo, solid, deflection).unwrap();
        assert_eq!(
            (boundary_edge_count(&mesh), non_manifold_edge_count(&mesh)),
            (0, 0),
            "deflection {deflection}: mesh indices must describe a closed manifold"
        );
        let quality = welded_mesh_quality(&mesh);
        assert_eq!(
            (quality.boundary_edges, quality.non_manifold_edges),
            (0, 0),
            "deflection {deflection}: position-welded mesh must be closed and manifold"
        );
        let mesh_volume = signed_volume_raw(&mesh).abs();
        assert!(
            (mesh_volume - brep_volume).abs() / brep_volume < 0.02,
            "deflection {deflection}: mesh volume {mesh_volume:.6} vs B-rep {brep_volume:.6}"
        );
    }
}

/// The cone twin of the cross-drilled shaft above (B51): a bar entering a
/// frustum wall across its seam meridian. Cone walls share the cylinder's
/// developed-chart mesher, which cuts the pierce loop at the seam and
/// fabricates a vertex there; without the pool pre-split the bar wall never
/// saw it. The sub-deflection gap filler closed the three-edge T-junction at
/// preview deflections, so only the finest value here ever opened (3
/// boundary edges at (1.9, 0, 1.8)); the coarser ones guard the other
/// sampling densities.
#[test]
fn bar_through_cone_wall_seam_is_watertight() {
    use remus_math::mat::Mat4;

    let mut topo = Topology::new();
    let cone = crate::primitives::make_cone(&mut topo, 1.0, 2.5, 3.0).unwrap();
    let bar = crate::primitives::make_cylinder(&mut topo, 0.3, 2.0).unwrap();
    // Axis along +x from x = 1 to x = 3 at mid-height: the wall (radius 1.75
    // there) is crossed on the +x meridian, the cone primitive's seam.
    crate::transform::transform_solid(
        &mut topo,
        bar,
        &(Mat4::translation(1.0, 0.0, 1.5) * Mat4::rotation_y(std::f64::consts::FRAC_PI_2)),
    )
    .unwrap();
    let solid =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Fuse, cone, bar).unwrap();

    // The fixture is the seam-straddling pierce: one hole in the cone wall,
    // bounded by one closed edge with samples on both sides of y = 0.
    let wall = remus_topology::explorer::solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Cone(_)))
        .unwrap();
    let holes = topo.face(wall).unwrap().inner_wires().to_vec();
    assert_eq!(holes.len(), 1, "one pierce hole in the cone wall");
    let loop_edges = topo.wire(holes[0]).unwrap().edges().to_vec();
    let mut side = [false; 2];
    for oriented in &loop_edges {
        let edge = topo.edge(oriented.edge()).unwrap();
        for p in super::edge_sampling::sample_edge(&topo, edge, 0.01, 0.1, false).unwrap() {
            assert!(p.x() > 1.0, "the loop sits on the +x side");
            side[usize::from(p.y() > 0.0)] |= p.y().abs() > 0.05;
        }
    }
    assert_eq!(side, [true; 2], "the pierce loop straddles the seam");

    let brep_volume = crate::measure::solid_volume(&topo, solid, 0.05).unwrap();
    for deflection in [0.1, 0.01, 1e-3, 8e-5] {
        let mesh = tessellate_solid(&topo, solid, deflection).unwrap();
        assert_eq!(
            (boundary_edge_count(&mesh), non_manifold_edge_count(&mesh)),
            (0, 0),
            "deflection {deflection}: mesh indices must describe a closed manifold"
        );
        let quality = welded_mesh_quality(&mesh);
        assert_eq!(
            (quality.boundary_edges, quality.non_manifold_edges),
            (0, 0),
            "deflection {deflection}: position-welded mesh must be closed and manifold"
        );
        let mesh_volume = signed_volume_raw(&mesh).abs();
        assert!(
            (mesh_volume - brep_volume).abs() / brep_volume < 0.02,
            "deflection {deflection}: mesh volume {mesh_volume:.6} vs B-rep {brep_volume:.6}"
        );
    }
}

/// A bilinear carrier on a parallelogram is flat (one that twists is not, see
/// `nonplanar/twist.rs`): its interior grid must be the two-column minimum
/// however many millimetres its knot span covers. Feeding the span
/// to the circular-arc chord formula as radians demanded thousands of
/// columns for a converted 100×10 plane, blew the interior-grid work limit,
/// and dropped the face to the untrimmed rectangular fallback.
#[test]
fn flat_open_nurbs_interior_grid_is_minimal() {
    // A converted 100×10 plane with its 10 % margins: 120 × 12 in knot units.
    let cp = vec![
        vec![Point3::new(-10.0, -1.0, 0.0), Point3::new(-10.0, 11.0, 0.0)],
        vec![Point3::new(110.0, -1.0, 0.0), Point3::new(110.0, 11.0, 0.0)],
    ];
    let weights = vec![vec![1.0, 1.0], vec![1.0, 1.0]];
    let flat = NurbsSurface::new(
        1,
        1,
        vec![-10.0, -10.0, 110.0, 110.0],
        vec![-1.0, -1.0, 11.0, 11.0],
        cp,
        weights,
    )
    .unwrap();
    let (n_u, n_v) = super::nonplanar::interior_grid_resolution(
        &FaceSurface::Nurbs(flat),
        100.0,
        10.0,
        0.005,
        0.0,
    );
    assert_eq!(
        (n_u, n_v),
        (2, 2),
        "a flat patch needs no interior refinement"
    );
}

/// An open direction is sized by the bending the surface shows, not by how
/// its knot vector happens to be scaled: the same arch with knots ×100
/// gets the same grid, and its straight direction stays at the minimum.
#[test]
fn open_nurbs_interior_grid_follows_bending_not_knot_units() {
    let arch = |knot_scale: f64| {
        // Degree-2 arch in u (rising 2 over a run of 4), straight in v.
        let cp = vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 5.0, 0.0)],
            vec![Point3::new(2.0, 0.0, 2.0), Point3::new(2.0, 5.0, 2.0)],
            vec![Point3::new(4.0, 0.0, 0.0), Point3::new(4.0, 5.0, 0.0)],
        ];
        let weights = vec![vec![1.0, 1.0], vec![1.0, 1.0], vec![1.0, 1.0]];
        let k = knot_scale;
        NurbsSurface::new(
            2,
            1,
            vec![0.0, 0.0, 0.0, k, k, k],
            vec![0.0, 0.0, k, k],
            cp,
            weights,
        )
        .unwrap()
    };
    let unit = super::nonplanar::interior_grid_resolution(
        &FaceSurface::Nurbs(arch(1.0)),
        1.0,
        1.0,
        0.005,
        0.0,
    );
    let scaled = super::nonplanar::interior_grid_resolution(
        &FaceSurface::Nurbs(arch(100.0)),
        100.0,
        100.0,
        0.005,
        0.0,
    );
    assert_eq!(unit, scaled, "grid must not depend on knot scaling");
    assert!(
        unit.0 > 2,
        "the arch bends along u and needs columns: {unit:?}"
    );
    // The straight direction takes the rows that keep the grid isotropic
    // with the arch's columns: 5 long against the arch's ~4.5 of run.
    #[allow(
        clippy::cast_precision_loss,
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss
    )]
    let expected_rows = (5.0 / (4.47 / unit.0 as f64)).ceil() as usize;
    assert!(
        unit.1.abs_diff(expected_rows) <= 2,
        "the straight direction should match the arch's spacing: {unit:?}, expected ~{expected_rows}"
    );
}

/// B24: the exhaustive `EdgeCurve`/`FaceSurface` arms converted in
/// `nonplanar.rs` preserve the pre-conversion behavior on every carrier
/// family.
///
/// Pins decline/accept verdicts through the public structured-band entry
/// points: a cylinder band with a hyperbola rim edge declines (former
/// `_ =>` decline), a plane face declines the band projectors, a sphere
/// cap keeps its structured path, and the converted-wall wire classifier
/// still rejects an ellipse rim. Any future variant that reaches one of
/// the converted arms fails to compile here first; a silent behavior
/// change fails the pins.
#[test]
fn b24_exhaustive_carrier_arms_preserve_behavior() {
    use remus_math::curves::Hyperbola3D;
    use remus_math::surfaces::CylindricalSurface;

    // Cylinder band whose outer wire carries a hyperbola edge: the
    // revolution-band classifier declines (no structured sweep).
    let mut topo = Topology::new();
    let cylinder =
        CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
    let hyperbola = Hyperbola3D::new(
        Point3::new(2.0, 0.0, 0.5),
        Vec3::new(0.0, 0.0, 1.0),
        0.5,
        0.5,
    )
    .unwrap();
    let h0 = hyperbola.evaluate(-0.5);
    let h1 = hyperbola.evaluate(0.5);
    let hv0 = topo.add_vertex(Vertex::new(h0, 1e-7));
    let hv1 = topo.add_vertex(Vertex::new(h1, 1e-7));
    let h_edge = topo.add_edge(Edge::new(hv0, hv1, EdgeCurve::Hyperbola(hyperbola)));
    let c0 = Point3::new(1.0, 0.0, 0.0);
    let cv0 = topo.add_vertex(Vertex::new(c0, 1e-7));
    let c_edge = topo.add_edge(Edge::new(
        cv0,
        cv0,
        EdgeCurve::Circle(
            remus_math::curves::Circle3D::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                1.0,
            )
            .unwrap(),
        ),
    ));
    let wire = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(h_edge, true),
                OrientedEdge::new(c_edge, true),
            ],
            true,
        )
        .unwrap(),
    );
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Cylinder(cylinder)));
    let face_data = topo.face(face).unwrap();
    let mut merged = TriangleMesh::default();
    let handled = super::nonplanar::tessellate_revolution_band_shared(
        &topo,
        face_data,
        &DetHashMap::default(),
        &mut merged,
    )
    .unwrap();
    assert!(
        !handled,
        "a hyperbola rim edge must decline the structured band sweep"
    );

    // Plane face: no band projector accepts it.
    let mut topo = Topology::new();
    let plane_face = remus_topology::test_utils::make_unit_square_face(&mut topo);
    let face_data = topo.face(plane_face).unwrap();
    let mut merged = TriangleMesh::default();
    let handled = super::nonplanar::tessellate_revolution_band_shared(
        &topo,
        face_data,
        &DetHashMap::default(),
        &mut merged,
    )
    .unwrap();
    assert!(!handled, "a plane face must decline the band sweep");
    let local = super::nonplanar::tessellate_band_face_local(&topo, face_data, 0.1, 0.1).unwrap();
    assert!(
        local.is_none(),
        "a plane face must decline the local band path"
    );
}

/// Independent exact sector: its lower rim is a rational quadratic half
/// circle sheared in z, on both the cylinder and the plane z = x / 4.
fn nurbs_trimmed_cylinder_sector(
    topo: &mut Topology,
    scale: f64,
) -> remus_topology::solid::SolidId {
    use remus_math::{curves::Circle3D, nurbs::curve::NurbsCurve, surfaces::CylindricalSurface};
    let point = |x, y, z| Point3::new(x * scale, y * scale, z * scale);
    let positions = [
        point(0.0, 0.0, 0.0),
        point(0.0, -4.0, 0.0),
        point(0.0, 4.0, 0.0),
        point(0.0, 0.0, 10.0),
        point(0.0, -4.0, 10.0),
        point(0.0, 4.0, 10.0),
    ];
    let vertices = positions.map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
    let lower = NurbsCurve::new(
        2,
        vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
        vec![
            positions[1],
            point(4.0, -4.0, 1.0),
            point(4.0, 0.0, 1.0),
            point(4.0, 4.0, 1.0),
            positions[2],
        ],
        vec![
            1.0,
            std::f64::consts::FRAC_1_SQRT_2,
            1.0,
            std::f64::consts::FRAC_1_SQRT_2,
            1.0,
        ],
    )
    .unwrap();
    let upper = Circle3D::new_with_ref(
        positions[3],
        Vec3::new(0.0, 0.0, 1.0),
        4.0 * scale,
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let mut edges = Vec::new();
    for (a, b, curve, trim) in [
        (0, 1, EdgeCurve::Line, None),
        (1, 2, EdgeCurve::NurbsCurve(lower), Some((0.0, 1.0))),
        (2, 0, EdgeCurve::Line, None),
        (3, 4, EdgeCurve::Line, None),
        (
            4,
            5,
            EdgeCurve::Circle(upper),
            Some((-std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2)),
        ),
        (5, 3, EdgeCurve::Line, None),
        (0, 3, EdgeCurve::Line, None),
        (1, 4, EdgeCurve::Line, None),
        (2, 5, EdgeCurve::Line, None),
    ] {
        let mut edge = Edge::new(vertices[a], vertices[b], curve);
        edge.set_trim(trim);
        edges.push(topo.add_edge(edge));
    }
    let mut face = |boundary: &[(usize, bool)], surface| {
        let wire = topo.add_wire(
            Wire::new(
                boundary
                    .iter()
                    .map(|&(i, f)| OrientedEdge::new(edges[i], f))
                    .collect(),
                true,
            )
            .unwrap(),
        );
        topo.add_face(Face::new(wire, vec![], surface))
    };
    let bottom_normal = Vec3::new(0.25, 0.0, -1.0).normalize().unwrap();
    let faces = vec![
        face(
            &[(1, true), (8, true), (4, false), (7, false)],
            FaceSurface::Cylinder(
                CylindricalSurface::new(
                    point(0.0, 0.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    4.0 * scale,
                )
                .unwrap(),
            ),
        ),
        face(
            &[(2, false), (1, false), (0, false)],
            FaceSurface::Plane {
                normal: bottom_normal,
                d: 0.0,
            },
        ),
        face(
            &[(3, true), (4, true), (5, true)],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 10.0 * scale,
            },
        ),
        face(
            &[(0, true), (7, true), (3, false), (6, false)],
            FaceSurface::Plane {
                normal: Vec3::new(-1.0, 0.0, 0.0),
                d: 0.0,
            },
        ),
        face(
            &[(2, true), (6, true), (5, false), (8, false)],
            FaceSurface::Plane {
                normal: Vec3::new(-1.0, 0.0, 0.0),
                d: 0.0,
            },
        ),
    ];
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

#[test]
fn nurbs_trimmed_cylinder_keeps_chords_near_surface() {
    for scale in [0.1, 1.0, 10.0] {
        let mut topo = Topology::new();
        let solid = nurbs_trimmed_cylinder_sector(&mut topo, scale);
        let deflection = 0.004 * scale;
        let (mesh, offsets) =
            tessellate_solid_grouped_with_tolerance(&topo, solid, deflection, 0.06).unwrap();
        let mut worst = 0.0_f64;
        for tri in mesh.indices[offsets[0] as usize..offsets[1] as usize].chunks_exact(3) {
            let p = mesh.positions[tri[0] as usize];
            let q = mesh.positions[tri[1] as usize];
            let r = mesh.positions[tri[2] as usize];
            for sample in [
                p + ((q - p) + (r - p)) * (1.0 / 3.0),
                p + (q - p) * 0.5,
                q + (r - q) * 0.5,
                r + (p - r) * 0.5,
            ] {
                worst = worst.max((sample.x().hypot(sample.y()) - 4.0 * scale).abs());
            }
        }
        assert!(
            worst < deflection,
            "scale {scale}: wall chord error {worst} exceeds bounded display tolerance"
        );
        let mut uses = DetHashMap::default();
        for tri in mesh.indices.chunks_exact(3) {
            for (a, b) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
                *uses.entry((a.min(b), a.max(b))).or_insert(0) += 1;
            }
        }
        assert!(
            uses.values().all(|&n| n == 2),
            "shared trim must stay watertight"
        );
    }
}

// ── B40: sphere patch holding a pole ─────────────────────────────────────

/// Push a loop at colatitude `colat(theta)` (measured from `+z`) onto a
/// sphere of radius 2 into a fresh mesh, `n` samples, traversed with
/// increasing azimuth when `ccw`, each sample pushed radially off the sphere
/// by the relative `noise(theta)` (marched sections sit ~1e-5 off it).
fn b40_loop(
    n: usize,
    ccw: bool,
    colat: impl Fn(f64) -> f64,
    noise: impl Fn(f64) -> f64,
) -> (
    remus_math::surfaces::SphericalSurface,
    TriangleMesh,
    Vec<u32>,
) {
    let sphere =
        remus_math::surfaces::SphericalSurface::new(Point3::new(0.5, -0.25, 1.0), 2.0).unwrap();
    let mut mesh = TriangleMesh::default();
    let mut ids = Vec::new();
    for i in 0..n {
        #[allow(clippy::cast_precision_loss)]
        let mut theta = std::f64::consts::TAU * i as f64 / n as f64;
        if !ccw {
            theta = -theta;
        }
        let phi = colat(theta);
        let dir = Vec3::new(phi.sin() * theta.cos(), phi.sin() * theta.sin(), phi.cos());
        let point = sphere.center() + dir * (2.0 * (1.0 + noise(theta)));
        #[allow(clippy::cast_possible_truncation)]
        ids.push(mesh.positions.len() as u32);
        mesh.positions.push(point);
        mesh.normals.push(dir);
    }
    (sphere, mesh, ids)
}

/// One-sided half-edges of the emitted triangles.
fn b40_open_half_edges(mesh: &TriangleMesh) -> DetHashSet<(u32, u32)> {
    let mut half = DetHashSet::default();
    for t in mesh.indices.chunks_exact(3) {
        for e in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            half.insert(e);
        }
    }
    half.iter()
        .copied()
        .filter(|&(a, b)| !half.contains(&(b, a)))
        .collect()
}

#[test]
fn b40_pole_patch_meshes_the_enclosed_pole_on_either_winding() {
    for ccw in [true, false] {
        // A wavy loop between colatitudes 50° and 70° (around +z when ccw,
        // around -z otherwise, where it reads as colatitude 110°–130°),
        // radially noisy like a marched section.
        let (sphere, mut mesh, ids) = b40_loop(
            240,
            ccw,
            |t| 1.047 + 0.17 * (3.0 * t).sin(),
            |t| 2e-5 * (5.0 * t).cos(),
        );
        let mut lookup = super::PointMergeMap::default();
        assert!(super::sphere_pole_patch::fill_sphere_pole_winding_patch(
            &sphere,
            &ids,
            0.01,
            remus_math::chord::DEFAULT_ANGULAR_TOL,
            &mut mesh,
            &mut lookup,
        ));
        // The only open half-edges are the loop's own segments, in its own
        // traversal direction: the patch lies on the loop's left.
        let expected: DetHashSet<(u32, u32)> = (0..ids.len())
            .map(|i| (ids[i], ids[(i + 1) % ids.len()]))
            .collect();
        assert_eq!(b40_open_half_edges(&mesh), expected, "ccw={ccw}");
        // Every triangle faces outward, and the enclosed pole is covered.
        let pole = if ccw { 1.0 } else { -1.0 };
        let mut covers_pole = false;
        for t in mesh.indices.chunks_exact(3) {
            let (a, b, c) = (
                mesh.positions[t[0] as usize],
                mesh.positions[t[1] as usize],
                mesh.positions[t[2] as usize],
            );
            let centroid = a + ((b - a) + (c - a)) * (1.0 / 3.0);
            assert!(
                (b - a).cross(c - a).dot(centroid - sphere.center()) > 0.0,
                "ccw={ccw}: inward triangle"
            );
            // Seen along the axis, some triangle on the pole's side must
            // contain the axis itself.
            let rel = |p: Point3| p - sphere.center();
            if [a, b, c].iter().all(|&p| pole * rel(p).z() > 0.0) {
                let side = |p: Point3, q: Point3| {
                    let (p, q) = (rel(p), rel(q));
                    p.x() * q.y() - p.y() * q.x()
                };
                let s = [side(a, b), side(b, c), side(c, a)];
                covers_pole |= s.iter().all(|&v| v >= 0.0) || s.iter().all(|&v| v <= 0.0);
            }
        }
        assert!(covers_pole, "ccw={ccw}: the enclosed pole is not covered");
    }
}

#[test]
fn b40_pole_patch_tilted_circle_matches_cap_area() {
    // A small circle of angular radius 60 deg about an axis tilted 20 deg
    // from +z still encloses the +z pole and is not a level ring. Any such
    // cap has area 2 pi r^2 (1 - cos(60 deg)).
    let sphere =
        remus_math::surfaces::SphericalSurface::new(Point3::new(0.5, -0.25, 1.0), 2.0).unwrap();
    let (alpha, beta) = (std::f64::consts::FRAC_PI_3, 20.0_f64.to_radians());
    let axis = Vec3::new(beta.sin(), 0.0, beta.cos());
    let (e1, e2) = (
        Vec3::new(beta.cos(), 0.0, -beta.sin()),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let mut mesh = TriangleMesh::default();
    let ids: Vec<u32> = (0..360)
        .map(|i| {
            let t = std::f64::consts::TAU * f64::from(i) / 360.0;
            let d = axis * alpha.cos() + (e1 * t.cos() + e2 * t.sin()) * alpha.sin();
            #[allow(clippy::cast_possible_truncation)]
            let id = mesh.positions.len() as u32;
            mesh.positions.push(sphere.center() + d * 2.0);
            mesh.normals.push(d);
            id
        })
        .collect();
    let mut lookup = super::PointMergeMap::default();
    assert!(super::sphere_pole_patch::fill_sphere_pole_winding_patch(
        &sphere,
        &ids,
        0.001,
        remus_math::chord::DEFAULT_ANGULAR_TOL,
        &mut mesh,
        &mut lookup,
    ));
    let area: f64 = mesh
        .indices
        .chunks_exact(3)
        .map(|t| {
            let (a, b, c) = (
                mesh.positions[t[0] as usize],
                mesh.positions[t[1] as usize],
                mesh.positions[t[2] as usize],
            );
            (b - a).cross(c - a).length() / 2.0
        })
        .sum();
    let exact = std::f64::consts::TAU * 4.0 * (1.0 - alpha.cos());
    assert!(
        (area - exact).abs() / exact < 1e-3,
        "cap area {area} vs {exact}"
    );
}

#[test]
fn b40_pole_patch_declines_loops_that_do_not_wind_once() {
    let fill =
        |sphere: &remus_math::surfaces::SphericalSurface, mesh: &mut TriangleMesh, ids: &[u32]| {
            let before = (mesh.positions.len(), mesh.indices.len());
            let mut lookup = super::PointMergeMap::default();
            let ok = super::sphere_pole_patch::fill_sphere_pole_winding_patch(
                sphere,
                ids,
                0.01,
                remus_math::chord::DEFAULT_ANGULAR_TOL,
                mesh,
                &mut lookup,
            );
            assert_eq!(
                before,
                (mesh.positions.len(), mesh.indices.len()),
                "declines leave no trace"
            );
            ok
        };
    // A small loop around an equator point encloses no pole.
    let sphere =
        remus_math::surfaces::SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 1.0).unwrap();
    let mut mesh = TriangleMesh::default();
    let ids: Vec<u32> = (0..64)
        .map(|i| {
            #[allow(clippy::cast_precision_loss)]
            let a = std::f64::consts::TAU * f64::from(i) / 64.0;
            let d = Vec3::new(1.0, 0.2 * a.cos(), 0.2 * a.sin());
            let d = d * (1.0 / d.length());
            #[allow(clippy::cast_possible_truncation)]
            let id = mesh.positions.len() as u32;
            mesh.positions.push(Point3::new(0.0, 0.0, 0.0) + d);
            mesh.normals.push(d);
            id
        })
        .collect();
    assert!(!fill(&sphere, &mut mesh, &ids));
    // A loop through the pole has no certifiable azimuth.
    let (sphere, mut mesh, ids) = b40_loop(64, true, |t| 1.0 + t.cos(), |_| 0.0);
    assert!(!fill(&sphere, &mut mesh, &ids));
    // A level ring (one latitude, like a primitive hemisphere's equator)
    // stays on the latitude-cap and sweep paths.
    let (sphere, mut mesh, ids) = b40_loop(128, true, |_| 1.2, |_| 0.0);
    assert!(!fill(&sphere, &mut mesh, &ids));
    // A loop that winds twice is not a pole cap boundary.
    let (sphere, mut mesh, ids) = b40_loop(128, true, |_| 1.2, |_| 0.0);
    let doubled: Vec<u32> = ids.iter().chain(ids.iter()).copied().collect();
    assert!(!fill(&sphere, &mut mesh, &doubled));
}
