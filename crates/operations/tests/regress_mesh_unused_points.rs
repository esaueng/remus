//! Regression: a mesh holds the vertices its triangles use, and no others.
//!
//! The mesher of a cylinder or cone wall with holes sent out every vertex of
//! its triangulation: the three corners of the triangle the triangulation
//! starts from, hundreds of units off the body, and the grid points inside
//! the holes. So did the mesher of a lone cylinder wall trimmed by a fitted
//! curve. No triangle used them, but a view framed on `positions`, or culled
//! by them, was wrong.
//!
//! Every body is held to its own box, known in closed form.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::{make_cone, make_cylinder};
use remus_operations::tessellate::{
    TriangleMesh, boundary_edge_count, non_manifold_edge_count, tessellate_solid,
    tessellate_with_uvs,
};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;

/// A box given by its lowest and highest corner.
type Bounds = ([f64; 3], [f64; 3]);

/// Vertices no triangle uses, leaving out copies of a used one: a full-turn
/// grid closes on its first column and keeps its last one beside it.
fn stray_points(mesh: &TriangleMesh) -> Vec<Point3> {
    let mut used = vec![false; mesh.positions.len()];
    for &index in &mesh.indices {
        used[index as usize] = true;
    }
    let is_copy = |point: Point3| {
        let mut kept = mesh.positions.iter().zip(&used).filter(|(_, used)| **used);
        kept.any(|(other, _)| (*other - point).length() < 1e-9)
    };
    let unused = mesh.positions.iter().zip(&used).filter(|(_, used)| !**used);
    unused
        .map(|(point, _)| *point)
        .filter(|point| !is_copy(*point))
        .collect()
}

fn check_mesh(what: &str, mesh: &TriangleMesh, (low, high): &Bounds) {
    assert!(!mesh.indices.is_empty(), "{what}: empty mesh");
    assert_eq!(
        mesh.positions.len(),
        mesh.normals.len(),
        "{what}: a normal each"
    );
    assert_eq!(mesh.indices.len() % 3, 0, "{what}: whole triangles");
    let strays = stray_points(mesh);
    assert!(strays.is_empty(), "{what}: unused vertices {strays:?}");
    for point in &mesh.positions {
        for (axis, value) in [point.x(), point.y(), point.z()].into_iter().enumerate() {
            assert!(
                value > low[axis] - 1e-6 && value < high[axis] + 1e-6,
                "{what}: {point:?} lies outside the body's box"
            );
        }
    }
}

/// The body's mesh and every face's own, with its chart coordinates.
fn check(what: &str, topo: &Topology, solid: SolidId, bounds: &Bounds) {
    for deflection in [0.2, 0.05, 0.01] {
        let what = format!("{what} at {deflection}");
        let mesh = tessellate_solid(topo, solid, deflection).unwrap();
        check_mesh(&what, &mesh, bounds);
        let used: std::collections::BTreeSet<u32> = mesh.indices.iter().copied().collect();
        assert_eq!(used.len(), mesh.positions.len(), "{what}: vertices in use");
        assert_eq!(boundary_edge_count(&mesh), 0, "{what}: closed");
        assert_eq!(non_manifold_edge_count(&mesh), 0, "{what}: manifold");
        for (index, face) in faces(topo, solid).into_iter().enumerate() {
            let what = format!("{what}, face {index}");
            let face_mesh = tessellate_with_uvs(topo, face, deflection).unwrap();
            check_mesh(&what, &face_mesh.mesh, bounds);
            assert_eq!(
                face_mesh.uvs.len(),
                face_mesh.mesh.positions.len(),
                "{what}: chart coordinates each"
            );
        }
    }
}

fn faces(topo: &Topology, solid: SolidId) -> Vec<FaceId> {
    solid_faces(topo, solid).unwrap()
}

/// A drill of radius `radius` along `x`, from the axis outwards, at `height`.
fn side_drill(topo: &mut Topology, radius: f64, height: f64) -> SolidId {
    let drill = make_cylinder(topo, radius, 50.0).unwrap();
    let turn = Mat4::rotation_y(std::f64::consts::FRAC_PI_2);
    let place = Mat4::rotation_z(0.7) * Mat4::translation(0.0, 0.0, height) * turn;
    transform_solid(topo, drill, &place).unwrap();
    drill
}

/// A wall with a hole. Its bore is a lone cylinder wall trimmed by a fitted
/// curve, the other mesher that sent out every vertex.
#[test]
fn drilled_cylinder() {
    let mut topo = Topology::new();
    let bar = make_cylinder(&mut topo, 10.0, 40.0).unwrap();
    let drill = side_drill(&mut topo, 3.0, 18.0);
    let body = boolean(&mut topo, BooleanOp::Cut, bar, drill).unwrap();
    let bounds = ([-10.0, -10.0, 0.0], [10.0, 10.0, 40.0]);
    check("drilled cylinder", &topo, body, &bounds);
}

#[test]
fn drilled_cone() {
    for (top, what) in [(4.0, "drilled frustum"), (0.0, "drilled pointed cone")] {
        let mut topo = Topology::new();
        let cone = make_cone(&mut topo, 10.0, top, 40.0).unwrap();
        let drill = side_drill(&mut topo, 2.0, 12.0);
        let body = boolean(&mut topo, BooleanOp::Cut, cone, drill).unwrap();
        let bounds = ([-10.0, -10.0, 0.0], [10.0, 10.0, 40.0]);
        check(what, &topo, body, &bounds);
    }
}
