//! The sparse display mesh (`tessellate_solid_grouped_sparse_display`).
//!
//! A cylinder bends one way only, so a wall needs triangles for its curvature
//! around the axis and none along it. By default a wall cut by another
//! cylinder is filled with as many rows of points as it has columns: that is
//! what measuring wants, and tens of thousands of triangles to draw. The
//! sparse mesh lays such a wall out along its rulings.
//!
//! Checked against closed forms, never against the default mesh: the wall's
//! own distance from its axis, its outward normal, and the drilled volume. The
//! default mesh is compared only where the two have to be the same.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{
    TriangleMesh, disable_face_mesh_cache, edge_census, enable_face_mesh_cache,
    face_mesh_cache_stats, tessellate_solid_grouped_sparse_display,
    tessellate_solid_grouped_with_tolerance,
};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

/// Half the volume two crossed cylinders share, the smaller through the
/// larger's axis, by the midpoint rule across the smaller.
fn half_shared(large: f64, small: f64) -> f64 {
    let steps = 200_000;
    (0..steps)
        .map(|i| {
            let y = small * (2.0 * (f64::from(i) + 0.5) / f64::from(steps) - 1.0);
            2.0 * (small * small - y * y).sqrt() * (large * large - y * y).sqrt()
        })
        .sum::<f64>()
        * 2.0
        * small
        / f64::from(steps)
}

/// A shaft of radius 3 and length 30, drilled across at mid length, and its volume.
fn drilled_shaft(bore: f64) -> (Topology, SolidId, f64) {
    let mut topo = Topology::new();
    let shaft = make_cylinder(&mut topo, 3.0, 30.0).unwrap();
    let tool = make_cylinder(&mut topo, bore, 42.0).unwrap();
    transform_solid(
        &mut topo,
        tool,
        &(Mat4::translation(-21.0, 0.0, 15.0) * Mat4::rotation_y(0.5 * PI)),
    )
    .unwrap();
    let drilled = boolean(&mut topo, BooleanOp::Cut, shaft, tool).unwrap();
    let volume = PI * 9.0 * 30.0 - 2.0 * half_shared(3.0, bore);
    (topo, drilled, volume)
}

/// A block with a bore of radius 8 right through, drilled into from above by
/// one of radius 5, and its volume.
fn cross_drilled_block() -> (Topology, SolidId, f64) {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 40.0, 30.0, 30.0).unwrap();
    let long = make_cylinder(&mut topo, 8.0, 60.0).unwrap();
    transform_solid(
        &mut topo,
        long,
        &(Mat4::translation(-10.0, 15.0, 15.0) * Mat4::rotation_y(0.5 * PI)),
    )
    .unwrap();
    let cross = make_cylinder(&mut topo, 5.0, 20.0).unwrap();
    transform_solid(&mut topo, cross, &Mat4::translation(20.0, 15.0, 15.0)).unwrap();
    let bored = boolean(&mut topo, BooleanOp::Cut, block, long).unwrap();
    let body = boolean(&mut topo, BooleanOp::Cut, bored, cross).unwrap();
    let volume = 40.0 * 30.0 * 30.0 - PI * 64.0 * 40.0 - (PI * 25.0 * 15.0 - half_shared(8.0, 5.0));
    (topo, body, volume)
}

fn mesh_volume(mesh: &TriangleMesh) -> f64 {
    let origin = Point3::new(0.0, 0.0, 0.0);
    mesh.indices
        .chunks_exact(3)
        .map(|t| {
            let [a, b, c] = [t[0], t[1], t[2]].map(|v| mesh.positions[v as usize] - origin);
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
}

/// Triangles on the walls of `radius`, each checked for its distance and for
/// facing out of the material.
fn check_walls(
    topo: &Topology,
    solid: SolidId,
    (mesh, offsets): &(TriangleMesh, Vec<u32>),
    radius: f64,
    deflection: f64,
) -> usize {
    let mut count = 0;
    let mut off = 0.0_f64;
    for (i, &id) in solid_faces(topo, solid).unwrap().iter().enumerate() {
        let face = topo.face(id).unwrap();
        let FaceSurface::Cylinder(wall) = face.surface() else {
            continue;
        };
        if (wall.radius() - radius).abs() > 1e-9 {
            continue;
        }
        let radial = |p: Point3| -> Vec3 {
            let from = p - wall.origin();
            from - wall.axis() * wall.axis().dot(from)
        };
        let outward = if face.is_reversed() { -1.0 } else { 1.0 };
        for t in mesh.indices[offsets[i] as usize..offsets[i + 1] as usize].chunks_exact(3) {
            let [a, b, c] = [t[0], t[1], t[2]].map(|v| mesh.positions[v as usize]);
            let middle = |p: Point3, q: Point3| p + (q - p) * 0.5;
            let centre = a + ((b - a) + (c - a)) * (1.0 / 3.0);
            for p in [middle(a, b), middle(b, c), middle(c, a), centre] {
                off = off.max((radial(p).length() - radius).abs());
            }
            let normal = (b - a).cross(c - a);
            let along = normal.dot(radial(centre)) * outward;
            assert!(
                along >= 0.9 * normal.length() * radial(centre).length(),
                "a triangle of the radius {radius} wall faces {along} of {}",
                normal.length()
            );
            count += 1;
        }
    }
    assert!(count > 0, "no wall of radius {radius}");
    assert!(
        off <= 1.01 * deflection,
        "{off} off the wall for {deflection}"
    );
    count
}

fn assert_closed(mesh: &TriangleMesh) {
    let census = edge_census(mesh);
    assert_eq!(
        (census.boundary_edges, census.non_manifold_edges),
        (0, 0),
        "{census:?}"
    );
}

type Bits = (Vec<[u64; 3]>, Vec<[u64; 3]>, Vec<u32>, Vec<u32>);

fn bits((mesh, offsets): &(TriangleMesh, Vec<u32>)) -> Bits {
    (
        mesh.positions
            .iter()
            .map(|p| [p.x(), p.y(), p.z()].map(f64::to_bits))
            .collect(),
        mesh.normals
            .iter()
            .map(|n| [n.x(), n.y(), n.z()].map(f64::to_bits))
            .collect(),
        mesh.indices.clone(),
        offsets.clone(),
    )
}

#[test]
fn a_drilled_shafts_bore_takes_triangles_for_its_curvature_only() {
    for bore in [1.0, 2.0] {
        let (topo, solid, volume) = drilled_shaft(bore);
        for (deflection, angular) in [(0.05, 0.06), (0.0014, 0.12)] {
            let got =
                tessellate_solid_grouped_sparse_display(&topo, solid, deflection, angular).unwrap();
            assert_closed(&got.0);
            let wall = check_walls(&topo, solid, &got, bore, deflection);
            assert!(wall <= 1500, "bore {bore}, {deflection}: {wall} triangles");
            let area = 2.0 * PI * (3.0 * 33.0 + bore * 6.0);
            let error = (mesh_volume(&got.0) - volume).abs();
            assert!(error <= deflection * area, "bore {bore}: {error} off");
        }
    }
}

#[test]
fn a_cross_drilled_wall_takes_triangles_for_its_curvature_only() {
    let (topo, solid, volume) = cross_drilled_block();
    for (deflection, most) in [(0.01, 1000), (0.0025, 1500)] {
        let got = tessellate_solid_grouped_sparse_display(&topo, solid, deflection, 0.12).unwrap();
        assert_closed(&got.0);
        let wall = check_walls(&topo, solid, &got, 5.0, deflection);
        assert!(wall <= most, "{deflection}: {wall} triangles");
        let area = 2.0 * PI * (8.0 * 40.0 + 5.0 * 15.0);
        let error = (mesh_volume(&got.0) - volume).abs();
        assert!(error <= deflection * area, "{deflection}: {error} off");
    }
}

/// Only the walls it is for change: a body without one is meshed bit for bit
/// as by default, and so is every other face of a drilled one.
#[test]
fn other_faces_are_meshed_as_by_default() {
    let mut topo = Topology::new();
    let plain = make_cylinder(&mut topo, 3.0, 30.0).unwrap();
    let default = tessellate_solid_grouped_with_tolerance(&topo, plain, 0.01, 0.06).unwrap();
    let sparse = tessellate_solid_grouped_sparse_display(&topo, plain, 0.01, 0.06).unwrap();
    assert!(bits(&default) == bits(&sparse), "a plain cylinder differs");

    let (topo, solid, _) = drilled_shaft(2.0);
    let default = tessellate_solid_grouped_with_tolerance(&topo, solid, 0.05, 0.06).unwrap();
    let sparse = tessellate_solid_grouped_sparse_display(&topo, solid, 0.05, 0.06).unwrap();
    let corners = |(mesh, offsets): &(TriangleMesh, Vec<u32>), i: usize| -> Vec<[u64; 3]> {
        mesh.indices[offsets[i] as usize..offsets[i + 1] as usize]
            .iter()
            .map(|&v| mesh.positions[v as usize])
            .map(|p| [p.x(), p.y(), p.z()].map(f64::to_bits))
            .collect()
    };
    for (i, &face) in solid_faces(&topo, solid).unwrap().iter().enumerate() {
        let bore = matches!(topo.face(face).unwrap().surface(),
            FaceSurface::Cylinder(wall) if (wall.radius() - 2.0).abs() < 1e-9);
        let (a, b) = (corners(&default, i), corners(&sparse, i));
        if bore {
            assert!(a.len() > 10 * b.len(), "{} and {}", a.len(), b.len());
        } else {
            assert!(a == b, "face {i} differs");
        }
    }
}

/// The two fills of one wall never answer for each other in the face mesh
/// cache, whichever came first, and each is still found again.
#[test]
fn the_two_fills_do_not_share_a_cache_entry() {
    let (topo, solid, _) = drilled_shaft(2.0);
    disable_face_mesh_cache();
    let default = || tessellate_solid_grouped_with_tolerance(&topo, solid, 0.05, 0.06).unwrap();
    let sparse = || tessellate_solid_grouped_sparse_display(&topo, solid, 0.05, 0.06).unwrap();
    let fresh = [bits(&default()), bits(&sparse())];
    for first in [0, 1] {
        enable_face_mesh_cache();
        for turn in 0..4 {
            let which = (first + turn) % 2;
            let before = face_mesh_cache_stats().unwrap().exact_hits;
            let got = if which == 0 { default() } else { sparse() };
            let after = face_mesh_cache_stats().unwrap().exact_hits;
            assert!(bits(&got) == fresh[which], "first {first}, turn {turn}");
            if turn < 2 {
                assert_eq!(after, before, "first {first}, turn {turn}");
            } else {
                assert!(after > before, "first {first}, turn {turn}");
            }
        }
        disable_face_mesh_cache();
    }
}
