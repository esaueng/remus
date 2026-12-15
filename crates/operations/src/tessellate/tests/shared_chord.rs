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

#![allow(
    clippy::print_stdout,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic
)]

use std::collections::BTreeMap;
use std::f64::consts::FRAC_PI_2;

use remus_math::mat::Mat4;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

use crate::boolean::{BooleanOp, boolean};
use crate::measure::{solid_surface_area, solid_volume};
use crate::primitives::{make_box, make_cylinder, make_sphere, make_torus};
use crate::tessellate::shared_chord::test_hooks::{Record, with_pass};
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
