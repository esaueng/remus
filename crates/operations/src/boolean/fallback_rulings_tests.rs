#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, TAU};

use remus_math::aabb::Aabb3;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};

use super::{Plane, RulingWork, Wall, refine, rulings};
use crate::tessellate::TriangleMesh;

const SPACING: f64 = 10.0;
const SEGMENTS: usize = 12;
const DEFLECTION: f64 = 0.1;

/// Wall `k`: radius 1 along `x ∈ [−5, 5]`, its axis at `y = 10k`,
/// `z = 1 + dz` (so it breaks `−dz` through the floor `z = 0` when
/// `dz < 0`).
fn wall(k: usize, dz: f64) -> Wall {
    let y = SPACING * k as f64;
    let z = 1.0 + dz;
    Wall {
        axis: Vec3::new(1.0, 0.0, 0.0),
        origin: Point3::new(0.0, y, z),
        radius: 1.0,
        bounds: Aabb3 {
            min: Point3::new(-5.0, y - 1.0, z - 1.0),
            max: Point3::new(5.0, y + 1.0, z + 1.0),
        },
    }
}

/// The floor under wall `k` (outward normal `−z`), and a far plane with no
/// wall near it.
fn floor(k: usize) -> Plane {
    let y = SPACING * k as f64;
    Plane {
        normal: Vec3::new(0.0, 0.0, -1.0),
        offset: 0.0,
        bounds: Aabb3 {
            min: Point3::new(-6.0, y - 2.0, 0.0),
            max: Point3::new(6.0, y + 2.0, 0.0),
        },
    }
}

fn far_plane(k: usize) -> Plane {
    let y = SPACING * k as f64;
    Plane {
        normal: Vec3::new(0.0, 0.0, 1.0),
        offset: 1000.0,
        bounds: Aabb3 {
            min: Point3::new(-6.0, y - 2.0, 1000.0),
            max: Point3::new(6.0, y + 2.0, 1000.0),
        },
    }
}

/// The open prism inscribed in each wall, its rulings starting `seam`
/// round from the bottom.
fn prisms(walls: &[Wall], seam: f64) -> TriangleMesh {
    let mut mesh = TriangleMesh::default();
    for wall in walls {
        let base = u32::try_from(mesh.positions.len()).unwrap();
        for k in 0..SEGMENTS {
            let angle = -FRAC_PI_2 + seam + TAU * k as f64 / SEGMENTS as f64;
            let (sin, cos) = angle.sin_cos();
            for x in [-5.0, 5.0] {
                mesh.positions
                    .push(Point3::new(x, wall.origin.y() + cos, wall.origin.z() + sin));
                mesh.normals.push(Vec3::new(0.0, cos, sin));
            }
        }
        let n = u32::try_from(SEGMENTS).unwrap();
        for k in 0..n {
            let (a, b) = (base + 2 * k, base + 2 * ((k + 1) % n));
            mesh.indices
                .extend_from_slice(&[a, b, a + 1, b, b + 1, a + 1]);
        }
    }
    mesh
}

fn run(count: usize, distant: usize, dz: f64, seam: f64) -> (TriangleMesh, RulingWork) {
    let walls: Vec<Wall> = (0..count).map(|k| wall(k, dz)).collect();
    let mut planes: Vec<Plane> = (0..count).map(floor).collect();
    planes.extend((0..distant).map(far_plane));
    let mut work = RulingWork::default();
    let found = rulings(&walls, &planes, DEFLECTION, Tolerance::new(), &mut work);
    let mut mesh = prisms(&walls, seam);
    refine(&mut mesh, &found, &mut work);
    (mesh, work)
}

/// Each wall's lowest mesh point.
fn lowest(mesh: &TriangleMesh, count: usize) -> Vec<f64> {
    let mut low = vec![f64::INFINITY; count];
    for point in &mesh.positions {
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let k = (point.y() / SPACING).round() as usize;
        low[k] = low[k].min(point.z());
    }
    low
}

/// Wall/plane pairing and refinement read only what meets: doubling the
/// walls doubles every count, and ten times as many far planes add none
/// (#2392 review: a split scanned every face of the solid).
#[test]
fn scaling_work_follows_the_walls_that_meet_a_plane() {
    let (_, small) = run(500, 5_000, -1e-3, 0.3);
    let (_, large) = run(1_000, 10_000, -1e-3, 0.3);
    assert_eq!(small.pairs, 500, "{small:?}");
    assert_eq!(small.rulings, 500, "{small:?}");
    // The ruling crosses each wall's strip through one quad: its two rim
    // edges are split, and the quad is cut along the ruling (its diagonal
    // is not split).
    assert_eq!(small.splits, 2 * 500, "{small:?}");
    assert!(small.triangles <= 2 * SEGMENTS * 500, "{small:?}");
    assert_eq!(large.pairs, 2 * small.pairs, "{large:?}");
    assert_eq!(large.rulings, 2 * small.rulings, "{large:?}");
    assert_eq!(large.splits, 2 * small.splits, "{large:?}");
    assert_eq!(large.triangles, 2 * small.triangles, "{large:?}");
}

/// With the seam 0.3 off the floor every wall's mesh reaches the floor
/// only once refined, at its true depth.
#[test]
fn refined_walls_reach_their_breakthrough() {
    let unrefined = prisms(&[wall(0, -1e-3)], 0.3);
    assert!(lowest(&unrefined, 1)[0] > 0.0);
    let (mesh, _) = run(50, 0, -1e-3, 0.3);
    for (k, low) in lowest(&mesh, 50).into_iter().enumerate() {
        assert!((low + 1e-3).abs() < 1e-12, "wall {k}: {low}");
    }
}

/// A seam a hair off the deepest ruling already reaches it: nothing is
/// split, so no sliver is made.
#[test]
fn a_seam_a_hair_off_the_ruling_splits_nothing() {
    for seam in [1e-6, -1e-6, 1e-5, -1e-5, 0.0] {
        let (mesh, work) = run(3, 0, -1e-3, seam);
        assert_eq!(work.rulings, 3, "seam {seam}");
        assert_eq!(work.splits, 0, "seam {seam}");
        assert_eq!(
            mesh.positions,
            prisms(&[wall(0, -1e-3), wall(1, -1e-3), wall(2, -1e-3)], seam).positions
        );
    }
}

/// A wall standing off the floor, or touching it within the tangency band
/// (zero thickness, read by `tangent_contact`), or breaking through it by
/// more than the deflection, gets no ruling.
#[test]
fn only_shallow_breakthroughs_get_a_ruling() {
    for dz in [1e-3, 1e-5, 1e-8, -1e-8, -1e-10, -0.2] {
        let (_, work) = run(3, 0, dz, 0.3);
        assert_eq!(work.rulings, 0, "dz {dz}: {work:?}");
        assert_eq!(work.splits, 0, "dz {dz}: {work:?}");
    }
    for dz in [-1e-6, -1e-3, -0.05] {
        let (_, work) = run(3, 0, dz, 0.3);
        assert_eq!(work.rulings, 3, "dz {dz}: {work:?}");
    }
}

/// The drill of the short-slot repro, refined against a block it breaks
/// 1e-3 through: its mesh stays closed and manifold, and reaches the floor.
#[test]
fn refined_operand_meshes_stay_closed() {
    use remus_math::mat::Mat4;
    use remus_topology::Topology;

    for spin in [0.0, 0.3, 2.5, 1e-5] {
        for length in [10.0, 40.0] {
            let mut topo = Topology::new();
            let block = crate::primitives::make_box(&mut topo, 20.0, 20.0, 5.0).unwrap();
            crate::transform::transform_solid(
                &mut topo,
                block,
                &Mat4::translation(-10.0, -10.0, 0.0),
            )
            .unwrap();
            let drill = crate::primitives::make_cylinder(&mut topo, 2.0, length).unwrap();
            for step in [
                Mat4::rotation_z(spin),
                Mat4::rotation_y(FRAC_PI_2),
                Mat4::translation(-length / 2.0, 0.0, 1.999),
            ] {
                crate::transform::transform_solid(&mut topo, drill, &step).unwrap();
            }
            let mesh = super::tessellate_operand(&topo, drill, block, DEFLECTION, Tolerance::new())
                .unwrap();
            let quality = crate::tessellate::welded_mesh_quality(&mesh);
            let low = mesh
                .positions
                .iter()
                .map(|p| p.z())
                .fold(f64::INFINITY, f64::min);
            assert!(
                quality.is_watertight(),
                "spin {spin} length {length}: {quality:?}"
            );
            assert_eq!(
                quality.euler_characteristic, 2,
                "spin {spin} length {length}"
            );
            assert!(low < -9e-4, "spin {spin} length {length}: lowest {low}");
            // No fold: an end cap's chord between rim samples either side of
            // the ruling is left whole, so no two vertices coincide and no
            // triangle collapses (a lifted chord put a second vertex on the
            // rim's and folded the cap, which the boolean could not close).
            let mut seen = std::collections::BTreeMap::new();
            for (index, p) in mesh.positions.iter().enumerate() {
                let bits = [p.x(), p.y(), p.z()].map(f64::to_bits);
                if let Some(other) = seen.insert(bits, index) {
                    panic!("spin {spin} length {length}: vertices {other} and {index} coincide");
                }
            }
            for t in mesh.indices.chunks_exact(3) {
                let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[t[k] as usize]);
                let area = (b - a).cross(c - a).length();
                assert!(
                    area > 1e-9,
                    "spin {spin} length {length}: triangle {t:?} collapses"
                );
            }
        }
    }
}
