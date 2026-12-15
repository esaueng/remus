//! The shared interior chord split (#2375): the work it does and the meshes
//! it changes, with the pass on and off (`shared_chord::test_hooks`).
//!
//! The K10 cut, a radius-7 drill along `z` through a radius-10 bar along `x`
//! with its axis at `y = 3 + dy`, leaves a sliver at most microns thick
//! between the bar wall and the drill wall near `(0, 10, 0)`: a tongue
//! between the two section stretches when the drill breaks through the
//! wall (`dy > 0`), a bridge over the drill when it does not (`dy < 0`).
//! Each case meshes the same solid with the pass off (the mesh before the
//! fix) and on, and checks:
//!
//! - work: the pass returns exactly two more triangles and one more vertex
//!   per chord it split, and splits at most one chord per pair of uses of
//!   the pool edges it found used more than twice;
//! - size: the final mesh gains at most those triangles plus the triangles
//!   on the over-used chords, the only ones the coincident-triangle pass
//!   could cancel without the split;
//! - result: closed, every half-edge once with its reverse (welded on the
//!   1 µm grid), Euler characteristic of the solid (2 for the slot, 0 for
//!   the tunnel under the bridge), volume within the chord slab;
//! - and with no split, the mesh is the one before the fix bit for bit.
//!
//! Most meshes before the fix fail the result checks (the test requires one
//! to, and prints which).
//!
//! Bodies with no such sliver mesh bit for bit as with the pass off, with no
//! split. Each case prints its counts (`--nocapture`).
//!
//! Hand-built meshes on a unit cylinder's wall hold the pass to the review of
//! #2391: a split that would turn a triangle over (its split point outside
//! the triangle's side of the chord) is declined on a face and on its
//! reversed copy, a sound one is made, and grouping a chord's uses by owning
//! face takes `n log n` steps however many faces draw the chord.

#![allow(
    clippy::print_stdout,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic
)]

use std::collections::BTreeMap;
use std::f64::consts::FRAC_PI_2;

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use crate::boolean::{BooleanOp, boolean};
use crate::measure::{solid_surface_area, solid_volume};
use crate::primitives::{make_box, make_cylinder, make_sphere, make_torus};
use crate::tessellate::shared_chord::test_hooks::{Record, with_pass};
use crate::tessellate::shared_chord::{FaceTriangles, split_shared_interior_chords};
use crate::tessellate::{TriangleMesh, edge_census, tessellate_solid, welded_mesh_quality};
use crate::transform::transform_solid;

fn place(topo: &mut Topology, solid: SolidId, steps: &[Mat4]) {
    for step in steps {
        transform_solid(topo, solid, step).unwrap();
    }
}

/// The K10 bar less the drill at `y = 3 + dy`, each turned about its own
/// axis by `spin`.
fn k10_cut(topo: &mut Topology, dy: f64, spin: [f64; 2]) -> SolidId {
    let bar = make_cylinder(topo, 10.0, 60.0).unwrap();
    place(
        topo,
        bar,
        &[
            Mat4::rotation_z(spin[0]),
            Mat4::rotation_y(FRAC_PI_2),
            Mat4::translation(-30.0, 0.0, 0.0),
        ],
    );
    let drill = make_cylinder(topo, 7.0, 60.0).unwrap();
    place(
        topo,
        drill,
        &[
            Mat4::rotation_z(spin[1]),
            Mat4::translation(0.0, 3.0 + dy, -30.0),
        ],
    );
    boolean(topo, BooleanOp::Cut, bar, drill).unwrap()
}

/// Signed volume enclosed by `mesh` (divergence theorem).
fn mesh_volume(mesh: &TriangleMesh) -> f64 {
    mesh.indices
        .chunks_exact(3)
        .map(|t| {
            let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[t[k] as usize]);
            (a.x() * (b.y() * c.z() - b.z() * c.y()) - a.y() * (b.x() * c.z() - b.z() * c.x())
                + a.z() * (b.x() * c.y() - b.y() * c.x()))
                / 6.0
        })
        .sum()
}

/// Whether every half-edge, welded on the 1 µm grid, runs once and has its
/// reverse (degenerate welded triangles skipped).
fn consistently_wound(mesh: &TriangleMesh) -> bool {
    #[allow(clippy::cast_possible_truncation)]
    let key = |i: u32| {
        let p = mesh.positions[i as usize];
        [p.x(), p.y(), p.z()].map(|c| (c * 1e6).round() as i64)
    };
    let mut half_edges: BTreeMap<([i64; 3], [i64; 3]), u32> = BTreeMap::new();
    for t in mesh.indices.chunks_exact(3) {
        let k = [key(t[0]), key(t[1]), key(t[2])];
        if k[0] == k[1] || k[1] == k[2] || k[2] == k[0] {
            continue;
        }
        for (a, b) in [(k[0], k[1]), (k[1], k[2]), (k[2], k[0])] {
            *half_edges.entry((a, b)).or_default() += 1;
        }
    }
    half_edges
        .iter()
        .all(|(&(a, b), &n)| n == 1 && half_edges.contains_key(&(b, a)))
}

/// Whether `mesh` is closed, consistently wound, of Euler characteristic
/// `euler` and encloses `volume` within the slab `slab`.
fn sound(mesh: &TriangleMesh, euler: i64, volume: f64, slab: f64) -> bool {
    let quality = welded_mesh_quality(mesh);
    let census = edge_census(mesh);
    quality.is_watertight()
        && census.boundary_edges == 0
        && census.non_manifold_edges == 0
        && quality.euler_characteristic == euler
        && consistently_wound(mesh)
        && (mesh_volume(mesh) - volume).abs() <= slab
}

fn total(records: &[Record]) -> (usize, usize) {
    records
        .iter()
        .fold((0, 0), |(s, u), r| (s + r.splits, u + r.overused_uses))
}

#[test]
fn k10_slivers_mesh_as_the_solid_with_bounded_work() {
    let mut fixed = 0;
    for spin in [[0.0, 0.0], [0.7, 0.0], [0.0, 1.3], [2.0, 2.5]] {
        for dy in [-2e-7, -5e-8, -3e-8, 3e-8, 5e-8, 2e-7] {
            let mut topo = Topology::new();
            let solid = k10_cut(&mut topo, dy, spin);
            // The B-rep's own volume and area: the mesh must hold the volume
            // within the chord slab `deflection × area`.
            let volume = solid_volume(&topo, solid, 1e-3).unwrap();
            let area = solid_surface_area(&topo, solid, 1e-3).unwrap();
            let euler = if dy > 0.0 { 2 } else { 0 };
            for d in [0.5, 0.05, 0.01] {
                let label = format!("spin {spin:?}, dy {dy}, deflection {d}");
                let (before, off) = with_pass(false, || tessellate_solid(&topo, solid, d).unwrap());
                assert!(off.is_empty(), "{label}: the pass ran while off");
                let (after, records) =
                    with_pass(true, || tessellate_solid(&topo, solid, d).unwrap());
                assert_eq!(records.len(), 1, "{label}: one pass per mesh");
                let r = records[0];
                // Work: two triangles and one vertex per split, at most one
                // split per pair of over-used uses.
                assert_eq!(
                    r.triangles_out,
                    r.triangles_in + 2 * r.splits,
                    "{label}: {r:?}"
                );
                assert_eq!(r.vertices_out, r.vertices_in + r.splits, "{label}: {r:?}");
                assert!(2 * r.splits <= r.overused_uses, "{label}: {r:?}");
                let (splits, overused) = total(&records);
                let (n_before, n_after) = (before.indices.len() / 3, after.indices.len() / 3);
                assert!(
                    n_after <= n_before + 2 * splits + overused,
                    "{label}: {n_before} -> {n_after} triangles, {splits} splits, {overused} over-used uses"
                );
                assert!(
                    sound(&after, euler, volume, d * area),
                    "{label}: after {:?}, wound {}, volume {} vs {volume}",
                    welded_mesh_quality(&after),
                    consistently_wound(&after),
                    mesh_volume(&after)
                );
                let was_sound = sound(&before, euler, volume, d * area);
                if splits == 0 {
                    assert_eq!(
                        before.indices, after.indices,
                        "{label}: no split, other mesh"
                    );
                }
                if !was_sound {
                    fixed += 1;
                }
                println!(
                    "{label}: triangles {n_before} -> {n_after}, splits {splits}, over-used uses {overused}, before {:?} sound {was_sound}",
                    welded_mesh_quality(&before)
                );
            }
        }
    }
    assert!(fixed > 0);
}

#[test]
fn bodies_without_slivers_mesh_unchanged() {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 4.0, 3.0, 2.0).unwrap();
    let rod = make_cylinder(&mut topo, 1.0, 5.0).unwrap();
    let ball = make_sphere(&mut topo, 2.0, 16).unwrap();
    let ring = make_torus(&mut topo, 3.0, 1.0, 16).unwrap();
    // The K10 drill clear of the wall, and moved well past it.
    let inside = k10_cut(&mut topo, -1.0, [0.0, 0.0]);
    let through = k10_cut(&mut topo, 1.0, [0.0, 0.0]);
    for (name, solid) in [
        ("box", block),
        ("cylinder", rod),
        ("sphere", ball),
        ("torus", ring),
        ("drill inside", inside),
        ("drill through", through),
    ] {
        for d in [0.5, 0.05] {
            let (before, _) = with_pass(false, || tessellate_solid(&topo, solid, d).unwrap());
            let (after, records) = with_pass(true, || tessellate_solid(&topo, solid, d).unwrap());
            assert_eq!(total(&records).0, 0, "{name} at {d}: {records:?}");
            assert_eq!(before.indices, after.indices, "{name} at {d}");
            assert_eq!(before.positions, after.positions, "{name} at {d}");
            assert_eq!(before.normals, after.normals, "{name} at {d}");
        }
    }
}

/// A unit cylinder's wall (axis `z` through the origin), reversed if asked.
fn unit_cylinder_wall(topo: &mut Topology, reversed: bool) -> FaceId {
    let rod = make_cylinder(topo, 1.0, 4.0).unwrap();
    let wall = solid_faces(topo, rod)
        .unwrap()
        .into_iter()
        .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Cylinder(_)))
        .unwrap();
    topo.face_mut(wall).unwrap().set_reversed(reversed);
    wall
}

/// The point of the unit cylinder's wall at angle `u` from `x` and height
/// `z`.
fn wall_point([u, z]: [f64; 2]) -> Point3 {
    Point3::new(u.cos(), u.sin(), z)
}

/// The component of triangle `t`'s area vector (twice its area) along the
/// wall's outward normal at its centroid (the radial direction there), as
/// the face faces (`reversed` turns it over).
fn outward_area(mesh: &TriangleMesh, t: &[u32], reversed: bool) -> f64 {
    let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[t[k] as usize]);
    let area = (b - a).cross(c - a);
    let centroid = Vec3::new(
        (a.x() + b.x() + c.x()) / 3.0,
        (a.y() + b.y() + c.y()) / 3.0,
        0.0,
    );
    let outward = centroid.normalize().unwrap();
    let dot = area.dot(outward);
    if reversed { -dot } else { dot }
}

/// Chord `A–B` of the wall, `A = (-0.2, 1)` and `B = (0.2, 3)` in `(u, z)`,
/// drawn by the wall's two triangles `A B C` and `B A D` (wound to face out
/// of the face, reversed or not) and by two triangles of no curved face
/// (`B A E`, `A B F`), so the edge has four uses and the wall's two are
/// split. Only `A` and `B` are in the shared pool.
fn review_chord(topo: &Topology, wall: FaceId, c: [f64; 2], d: [f64; 2]) -> TriangleMesh {
    let reversed = topo.face(wall).unwrap().is_reversed();
    let positions = vec![
        wall_point([-0.2, 1.0]),
        wall_point([0.2, 3.0]),
        wall_point(c),
        wall_point(d),
        Point3::new(2.0, 0.0, 2.0),
        Point3::new(3.0, 0.0, 2.0),
    ];
    let wall_tris: [u32; 6] = if reversed {
        [0, 2, 1, 0, 1, 3]
    } else {
        [0, 1, 2, 1, 0, 3]
    };
    let mut indices = wall_tris.to_vec();
    indices.extend_from_slice(&[1, 0, 4, 0, 1, 5]);
    TriangleMesh {
        normals: vec![Vec3::new(0.0, 0.0, 1.0); positions.len()],
        positions,
        indices,
    }
}

#[test]
fn a_split_that_turns_a_triangle_over_is_declined() {
    for reversed in [false, true] {
        let mut topo = Topology::new();
        let wall = unit_cylinder_wall(&mut topo, reversed);
        // `C` lies 1e-6 in `(u, z)` on `A B C`'s side of the chord, so the
        // triangle faces out by the wall's curvature alone; the wall point
        // nearest the chord's middle, `P = (1, 0, 2)`, lies past `C`'s side.
        let mut mesh = review_chord(&topo, wall, [0.1, 2.500_001], [-0.1, 1.499]);
        let before = mesh.clone();
        let p = wall_point([0.0, 2.0]);
        assert!((p - Point3::new(1.0, 0.0, 2.0)).length() < 1e-12);
        let first = &mesh.indices[0..3];
        assert!(
            outward_area(&mesh, first, reversed) > 0.0,
            "reversed {reversed}: the wall's triangle faces out"
        );
        // The split's triangle `A P C` would face in.
        let mut probe = mesh.clone();
        probe.positions.push(p);
        let apc: [u32; 3] = if reversed { [0, 2, 6] } else { [0, 6, 2] };
        assert!(
            outward_area(&probe, &apc, reversed) < 0.0,
            "reversed {reversed}: A P C faces in"
        );
        let ranges = [FaceTriangles {
            face: wall,
            face_index: 0,
            start: 0,
            end: 2,
        }];
        let splits = split_shared_interior_chords(&topo, &mut mesh, 2, &ranges, None).unwrap();
        assert_eq!(splits, 0, "reversed {reversed}");
        assert_eq!(mesh.indices, before.indices, "reversed {reversed}");
        assert_eq!(mesh.positions, before.positions, "reversed {reversed}");
        assert_eq!(mesh.normals, before.normals, "reversed {reversed}");
    }
}

#[test]
fn a_sound_split_keeps_every_triangle_facing_out() {
    for reversed in [false, true] {
        let mut topo = Topology::new();
        let wall = unit_cylinder_wall(&mut topo, reversed);
        let mut mesh = review_chord(&topo, wall, [-0.3, 2.5], [0.3, 1.5]);
        let ranges = [FaceTriangles {
            face: wall,
            face_index: 0,
            start: 0,
            end: 2,
        }];
        let mut tri_faces = vec![0_u32, 0, 9, 9];
        let splits =
            split_shared_interior_chords(&topo, &mut mesh, 2, &ranges, Some(&mut tri_faces))
                .unwrap();
        assert_eq!(splits, 1, "reversed {reversed}");
        assert_eq!(mesh.indices.len(), 18, "reversed {reversed}");
        assert_eq!(tri_faces, [0, 0, 9, 9, 0, 0], "reversed {reversed}");
        let p = *mesh.positions.last().unwrap();
        assert!((p - Point3::new(1.0, 0.0, 2.0)).length() < 1e-12);
        // The split vertex's normal is the face's outward normal there.
        let n = *mesh.normals.last().unwrap();
        let expected = if reversed { -1.0 } else { 1.0 };
        assert!((n - Vec3::new(expected, 0.0, 0.0)).length() < 1e-12);
        // Every wall triangle faces out of the face, and `A–B` is used
        // only by the two others.
        for (t, tri) in mesh.indices.chunks_exact(3).enumerate() {
            if tri_faces[t] == 0 {
                assert!(
                    outward_area(&mesh, tri, reversed) > 0.0,
                    "reversed {reversed}: triangle {tri:?}"
                );
            }
        }
        let ab_uses = mesh
            .indices
            .chunks_exact(3)
            .filter(|t| t.contains(&0) && t.contains(&1))
            .count();
        assert_eq!(ab_uses, 2, "reversed {reversed}");
    }
}

/// Chord `A–B` drawn by `faces` faces, each with its own pair `A B C`,
/// `B A D` (sound to split), with no other use: the pass keeps one face's
/// chord and splits the rest.
fn crowded_chord(faces: usize) -> (u64, usize, usize) {
    let mut topo = Topology::new();
    let wall = unit_cylinder_wall(&mut topo, false);
    let one = review_chord(&topo, wall, [-0.3, 2.5], [0.3, 1.5]);
    let mut mesh = TriangleMesh {
        positions: one.positions.clone(),
        normals: one.normals.clone(),
        indices: Vec::with_capacity(6 * faces),
    };
    let mut ranges = Vec::with_capacity(faces);
    for f in 0..faces {
        mesh.indices.extend_from_slice(&one.indices[0..6]);
        ranges.push(FaceTriangles {
            face: wall,
            face_index: u32::try_from(f).unwrap(),
            start: 2 * f,
            end: 2 * f + 2,
        });
    }
    let (splits, records) = with_pass(true, || {
        split_shared_interior_chords(&topo, &mut mesh, 2, &ranges, None).unwrap()
    });
    assert_eq!(records.len(), 1);
    (records[0].owner_steps, records[0].overused_uses, splits)
}

#[test]
fn scaling_owner_grouping_takes_n_log_n_steps() {
    // The review's witness: 8192 faces each drawing the chord twice gave
    // 8192² = 67 108 864 steps when each use searched the faces seen so far.
    for faces in [1024, 8192] {
        let (steps, uses, splits) = crowded_chord(faces);
        assert_eq!(uses, 2 * faces);
        assert_eq!(splits, faces - 1);
        let n = u64::try_from(uses).unwrap();
        let log = u64::from(n.ilog2()) + 1;
        println!("{faces} faces: {steps} owner steps for {n} uses");
        assert!(
            steps <= 4 * n * log,
            "{faces} faces: {steps} steps for {n} uses, over 4 n log n = {}",
            4 * n * log
        );
    }
}
