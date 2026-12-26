//! The sparse display mesh of imported cylinder walls whose trim crosses the
//! rulings or steps along them.
//!
//! Holes that cross each other, elliptic mouths and stepped rims are filled by
//! default with as many rows of points as the wall has columns: up to 160
//! times the triangles another mesher makes of the same file at the same chord
//! and angle. `reference` below is that mesher's count, read once and written
//! down here; the sparse display mesh may have four times as many, must be
//! closed, must lie on the walls within the chord and must face out of the
//! material.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::vec::Point3;
use remus_operations::measure::solid_bounding_box;
use remus_operations::tessellate::{edge_census, tessellate_solid_grouped_sparse_display};
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;

const ANGULAR: f64 = 0.12;

fn check(name: &str, step: &str, reference: usize) {
    let mut topo = Topology::new();
    let solids = remus_io::step::read_step(step, &mut topo).unwrap();
    let mut total = 0;
    for solid in solids {
        let bounds = solid_bounding_box(&topo, solid).unwrap();
        let size = bounds.max - bounds.min;
        let chord = 1e-4 * (size.x() + size.y() + size.z()) / 3.0;
        let (mesh, offsets) =
            tessellate_solid_grouped_sparse_display(&topo, solid, chord, ANGULAR).unwrap();
        let census = edge_census(&mesh);
        assert_eq!(
            (census.boundary_edges, census.non_manifold_edges),
            (0, 0),
            "{name}: {census:?}"
        );
        let mut off = 0.0_f64;
        for (i, &face) in solid_faces(&topo, solid).unwrap().iter().enumerate() {
            let FaceSurface::Cylinder(wall) = topo.face(face).unwrap().surface().clone() else {
                continue;
            };
            let outward = if topo.face(face).unwrap().is_reversed() {
                -1.0
            } else {
                1.0
            };
            let triangles = &mesh.indices[offsets[i] as usize..offsets[i + 1] as usize];
            for t in triangles.chunks_exact(3) {
                let [a, b, c] = [t[0], t[1], t[2]].map(|v| mesh.positions[v as usize]);
                let radial = |p: Point3| {
                    let from = p - wall.origin();
                    from - wall.axis() * wall.axis().dot(from)
                };
                let centre = a + ((b - a) + (c - a)) * (1.0 / 3.0);
                let facing = (b - a).cross(c - a).dot(radial(centre)) * outward;
                assert!(facing > 0.0, "{name}: a triangle of wall {i} faces in");
                let middle = |p: Point3, q: Point3| p + (q - p) * 0.5;
                for p in [middle(a, b), middle(b, c), middle(c, a), centre] {
                    off = off.max((radial(p).length() - wall.radius()).abs());
                }
            }
        }
        assert!(off <= 1.01 * chord, "{name}: {off} off a wall for {chord}");
        total += mesh.indices.len() / 3;
    }
    assert!(
        total <= 4 * reference,
        "{name}: {total} triangles, reference {reference}"
    );
}

#[test]
fn equal_diameter_tee() {
    check("pipe-tee", include_str!("data/pipe-tee.step"), 2394);
}

/// Thirty of its walls are cut by curved neighbours. The rest of its triangles
/// lie on spline faces, which are meshed as by default.
#[test]
fn hammer_holder() {
    check(
        "shapr3d_hammer_holder",
        include_str!("data/shapr3d_hammer_holder.step"),
        52_724,
    );
}

#[test]
fn elliptic_mouths() {
    check(
        "ellipse_edges",
        include_str!("data/iges_brep/ellipse_edges.step"),
        860,
    );
}

#[test]
fn stepped_rims() {
    check("Gentle-Gecko", include_str!("data/Gentle-Gecko.step"), 572);
    check(
        "stepped_rim_seam_vertices_wall",
        include_str!("../../operations/tests/data/stepped_rim_seam_vertices_wall.step"),
        818,
    );
}
