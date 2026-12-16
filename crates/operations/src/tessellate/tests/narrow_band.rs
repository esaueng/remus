//! The narrow ruled band ladder (`nonplanar/narrow_band.rs`) is taken only
//! where it meshes the face (#2423 fifth recheck): a concave trim, a face
//! reversed with its wire unchanged, and a twisted band at a fine deflection
//! were meshed wrongly by the ladder before; each now meshes its face.

#![allow(clippy::unwrap_used, clippy::print_stdout)]

use remus_math::nurbs::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};
use remus_topology::{BodyClass, Topology};

use crate::tessellate::{TriangleMesh, tessellate_sheet};

/// A sheet of one face on `surface` bounded by straight edges through
/// `corners` in order, reversed or not, meshed at `deflection`.
fn mesh_face(
    surface: NurbsSurface,
    corners: &[Point3],
    reversed: bool,
    deflection: f64,
) -> TriangleMesh {
    let mut topo = Topology::new();
    let vertices: Vec<_> = corners
        .iter()
        .map(|&p| topo.add_vertex(Vertex::new(p, 1e-9)))
        .collect();
    let uses = (0..vertices.len())
        .map(|k| {
            let edge = Edge::new(
                vertices[k],
                vertices[(k + 1) % vertices.len()],
                EdgeCurve::Line,
            );
            OrientedEdge::new(topo.add_edge(edge), true)
        })
        .collect();
    let wire = topo.add_wire(Wire::new(uses, true).unwrap());
    let mut face = Face::new(wire, vec![], FaceSurface::Nurbs(surface));
    face.set_reversed(reversed);
    let face = topo.add_face(face);
    let shell = topo.add_shell(remus_topology::shell::Shell::new(vec![face]).unwrap());
    topo.set_shell_body_class(shell, BodyClass::Sheet).unwrap();
    tessellate_sheet(&topo, shell, deflection).unwrap()
}

/// Each triangle's area signed about +z.
fn signed_areas(mesh: &TriangleMesh) -> Vec<f64> {
    mesh.indices
        .chunks(3)
        .map(|t| {
            let [a, b, c] = [t[0], t[1], t[2]].map(|i| mesh.positions[i as usize]);
            0.5 * (b - a).cross(c - a).dot(Vec3::new(0.0, 0.0, 1.0))
        })
        .collect()
}

/// A flat degree-(2, 1) sheet over `[0, width] × [0, height]` in `z = 0`.
fn flat_sheet(width: f64, height: f64) -> NurbsSurface {
    let poles = [0.0, 0.5 * width, width]
        .iter()
        .map(|&x| vec![Point3::new(x, 0.0, 0.0), Point3::new(x, height, 0.0)])
        .collect();
    NurbsSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        poles,
        vec![vec![1.0; 2]; 3],
    )
    .unwrap()
}

/// A quadrilateral trim with a reflex corner at `(13, 1.5)` nm on a flat
/// 20 × 9 nm sheet: the ladder's diagonal `(20, 0)`–`(0, 9)` runs outside it
/// (triangles of +90 and −16.5 nm²). Every triangle must face +z and they
/// must sum to the trim's 73.5 nm².
#[test]
fn a_concave_trim_is_not_laddered_outside_itself() {
    let nm = 1e-6;
    let corners = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(20.0 * nm, 0.0, 0.0),
        Point3::new(13.0 * nm, 1.5 * nm, 0.0),
        Point3::new(0.0, 9.0 * nm, 0.0),
    ];
    for deflection in [0.01, 1e-3] {
        let mesh = mesh_face(flat_sheet(20.0 * nm, 9.0 * nm), &corners, false, deflection);
        let areas = signed_areas(&mesh);
        assert!(!areas.is_empty(), "deflection {deflection}: empty mesh");
        assert!(
            areas.iter().all(|&a| a > 0.0),
            "deflection {deflection}: a triangle turned over: {areas:?}"
        );
        let total: f64 = areas.iter().sum();
        assert!(
            (total - 73.5 * nm * nm).abs() < 1e-9 * nm * nm,
            "deflection {deflection}: area {total}"
        );
    }
}

/// A 1 × 9e-6 flat sheet meshed with its face reversed or not and its wire
/// run either way round: the mesh faces the way the face does (+z unless
/// reversed), whatever the wire, and covers the sheet once. A reversed face
/// with its wire unchanged was flipped twice (once by the ladder, once by
/// the caller) and kept facing +z.
#[test]
fn the_ladder_faces_the_way_the_face_does_whatever_its_wire() {
    let height = 9e-6;
    let anticlockwise = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, height, 0.0),
        Point3::new(0.0, height, 0.0),
    ];
    let mut clockwise = anticlockwise;
    clockwise.reverse();
    for (wire, corners) in [("anticlockwise", anticlockwise), ("clockwise", clockwise)] {
        for reversed in [false, true] {
            let mesh = mesh_face(flat_sheet(1.0, height), &corners, reversed, 0.01);
            let areas = signed_areas(&mesh);
            let sign = if reversed { -1.0 } else { 1.0 };
            let label = format!("{wire} wire, reversed {reversed}");
            assert!(!areas.is_empty(), "{label}: empty mesh");
            assert!(
                areas.iter().all(|&a| a * sign > 0.0),
                "{label}: a triangle faces the wrong way: {areas:?}"
            );
            let total: f64 = areas.iter().sum();
            assert!(
                (total - sign * height).abs() < 1e-9 * height,
                "{label}: area {total}"
            );
        }
    }
}

/// The twisted band `S(u, v) = (u, 7e-6 v, 6e-6 v (2u − 1))` over the unit
/// square, its narrow direction listed as either parameter, meshed at a
/// deflection of 1e-6: every triangle's centroid and edge midpoints lie
/// within the deflection of the surface (vertically, against its closed form
/// `z = 6e-6 (y / 7e-6) (2x − 1)`). The ladder's two triangles put the middle
/// of their diagonal 3e-6 off it.
#[test]
fn a_twisted_band_is_meshed_within_its_deflection() {
    let deflection = 1e-6;
    let corners = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 7e-6, 6e-6),
        Point3::new(0.0, 7e-6, -6e-6),
    ];
    let pole = |u: f64, v: f64| Point3::new(u, 7e-6 * v, 6e-6 * v * 2.0f64.mul_add(u, -1.0));
    let along_u = (0..2)
        .map(|i| (0..2).map(|j| pole(f64::from(i), f64::from(j))).collect())
        .collect();
    let along_v = (0..2)
        .map(|j| (0..2).map(|i| pole(f64::from(i), f64::from(j))).collect())
        .collect();
    for (name, poles, corners) in [
        ("narrow in v", along_u, corners.to_vec()),
        (
            "narrow in u",
            along_v,
            corners.iter().rev().copied().collect(),
        ),
    ] {
        let knots = vec![0.0, 0.0, 1.0, 1.0];
        let surface =
            NurbsSurface::new(1, 1, knots.clone(), knots, poles, vec![vec![1.0; 2]; 2]).unwrap();
        let mesh = mesh_face(surface, &corners, false, deflection);
        assert!(!mesh.indices.is_empty(), "{name}: empty mesh");
        let mut worst = 0.0_f64;
        for t in mesh.indices.chunks(3) {
            let [a, b, c] = [t[0], t[1], t[2]].map(|i| mesh.positions[i as usize]);
            let mid = |p: Point3, q: Point3| p + (q - p) * 0.5;
            for point in [
                mid(a, b),
                mid(b, c),
                mid(c, a),
                a + ((b - a) + (c - a)) * (1.0 / 3.0),
            ] {
                let v = point.y() / 7e-6;
                let z = 6e-6 * v * 2.0f64.mul_add(point.x(), -1.0);
                worst = worst.max((point.z() - z).abs());
            }
        }
        println!(
            "{name}: {} triangles, worst {worst:e}",
            mesh.indices.len() / 3
        );
        assert!(worst <= deflection, "{name}: {worst:e} off the band");
    }
}
