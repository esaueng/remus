//! Mesh check shared by the tests of revolved bodies.

use std::collections::BTreeMap;

use remus_math::vec::Point3;
use remus_operations::tessellate::{TriangleMesh, edge_census};
use remus_topology::Topology;
use remus_topology::explorer::solid_vertices;
use remus_topology::solid::SolidId;

/// The open edges of a body's mesh, and those more than two triangles share.
///
/// A partial turn that stands on its axis has a corner there on each ring, and
/// bands of no width between them, so its mesh has edges on top of each other
/// along the axis. Those alone are not counted: both ends must lie on the line
/// through points where the body has several corners.
pub fn mesh_faults(topo: &Topology, body: SolidId, mesh: &TriangleMesh) -> (usize, usize) {
    let census = edge_census(mesh);
    if census.non_manifold_edges == 0 {
        return (census.boundary_edges, 0);
    }
    let corners: Vec<Point3> = solid_vertices(topo, body)
        .unwrap()
        .into_iter()
        .map(|v| topo.vertex(v).unwrap().point())
        .collect();
    let stacked: Vec<Point3> = corners
        .iter()
        .enumerate()
        .filter(|&(i, p)| corners[..i].iter().any(|q| (*p - *q).length() < 1e-9))
        .map(|(_, p)| *p)
        .collect();
    let line = stacked.first().and_then(|&from| {
        let far = |p: &&Point3| (**p - from).length();
        let to = stacked.iter().max_by(|p, q| far(p).total_cmp(&far(q)))?;
        Some((from, (*to - from).normalize().ok()?))
    });
    let on_line =
        |p: Point3| line.is_some_and(|(from, along)| (p - from).cross(along).length() < 1e-9);
    let mut uses: BTreeMap<(u32, u32), usize> = BTreeMap::new();
    for t in mesh.indices.chunks_exact(3) {
        for (i, j) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            *uses.entry((i.min(j), i.max(j))).or_default() += 1;
        }
    }
    let crowded = uses.iter().filter(|&(&(i, j), &n)| {
        n > 2 && !(on_line(mesh.positions[i as usize]) && on_line(mesh.positions[j as usize]))
    });
    (census.boundary_edges, crowded.count())
}
