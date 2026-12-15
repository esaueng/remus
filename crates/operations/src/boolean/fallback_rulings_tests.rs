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
        face: u32::try_from(k).unwrap(),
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

/// Each triangle's face in a mesh of [`prisms`]: its wall's.
fn prism_faces(walls: &[Wall]) -> Vec<u32> {
    walls
        .iter()
        .flat_map(|wall| std::iter::repeat_n(wall.face, 2 * SEGMENTS))
        .collect()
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
    let mut faces = prism_faces(&walls);
    refine(&mut mesh, &mut faces, &found, &mut work);
    assert_eq!(faces.len() * 3, mesh.indices.len());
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

/// Half the length of the long wall of the segment tests.
const HALF: f64 = 32.0;

/// A wall of radius 1 along `x ∈ [−HALF, HALF]`, its axis at `z = 1 + dz`.
fn long_wall(dz: f64) -> Wall {
    let z = 1.0 + dz;
    Wall {
        face: 0,
        axis: Vec3::new(1.0, 0.0, 0.0),
        origin: Point3::new(0.0, 0.0, z),
        radius: 1.0,
        bounds: Aabb3 {
            min: Point3::new(-HALF, -1.0, z - 1.0),
            max: Point3::new(HALF, 1.0, z + 1.0),
        },
    }
}

/// The floor `z = 0` over `x ∈ [from, to]` as `segments` coplanar faces
/// whose boxes tile it end to end, `y` running over `[y − 2, y + 2]`.
fn floor_segments(segments: usize, from: f64, to: f64, y: f64) -> Vec<Plane> {
    let step = (to - from) / segments as f64;
    (0..segments)
        .map(|i| Plane {
            normal: Vec3::new(0.0, 0.0, -1.0),
            offset: 0.0,
            bounds: Aabb3 {
                min: Point3::new(from + step * i as f64, y - 2.0, 0.0),
                max: Point3::new(from + step * (i + 1) as f64, y + 2.0, 0.0),
            },
        })
        .collect()
}

/// The open prism inscribed in `wall`, its rulings starting `seam` round
/// from the bottom, cut into `rows` rows along the axis; every triangle is
/// face 0, but with `trim` those of the quads across the wall's bottom line,
/// which are face 1: a flat face trimming the wall along their chords.
fn long_prism(wall: &Wall, seam: f64, rows: usize, trim: bool) -> (TriangleMesh, Vec<u32>) {
    let mut mesh = TriangleMesh::default();
    for k in 0..SEGMENTS {
        let angle = -FRAC_PI_2 + seam + TAU * k as f64 / SEGMENTS as f64;
        let (sin, cos) = angle.sin_cos();
        for r in 0..=rows {
            let x = -HALF + 2.0 * HALF * r as f64 / rows as f64;
            mesh.positions
                .push(Point3::new(x, wall.origin.y() + cos, wall.origin.z() + sin));
            mesh.normals.push(Vec3::new(0.0, cos, sin));
        }
    }
    let (n, m) = (
        u32::try_from(SEGMENTS).unwrap(),
        u32::try_from(rows + 1).unwrap(),
    );
    let mut faces = Vec::new();
    for k in 0..n {
        for r in 0..m - 1 {
            let (a, b) = (k * m + r, ((k + 1) % n) * m + r);
            mesh.indices
                .extend_from_slice(&[a, b, a + 1, b, b + 1, a + 1]);
            let start = seam + TAU * f64::from(k) / SEGMENTS as f64;
            let across_bottom = (-start).rem_euclid(TAU) < TAU / SEGMENTS as f64;
            let face = u32::from(trim && across_bottom);
            faces.extend([face, face]);
        }
    }
    (mesh, faces)
}

struct LongRun {
    mesh: TriangleMesh,
    faces: Vec<u32>,
    work: RulingWork,
}

fn long_run(wall: Wall, planes: &[Plane], seam: f64, rows: usize, trim: bool) -> LongRun {
    let mut work = RulingWork::default();
    let found = rulings(&[wall], planes, DEFLECTION, Tolerance::new(), &mut work);
    let (mut mesh, mut faces) = long_prism(&wall, seam, rows, trim);
    refine(&mut mesh, &mut faces, &found, &mut work);
    assert_eq!(faces.len() * 3, mesh.indices.len());
    LongRun { mesh, faces, work }
}

fn lowest_z(mesh: &TriangleMesh) -> f64 {
    mesh.positions
        .iter()
        .map(|p| p.z())
        .fold(f64::INFINITY, f64::min)
}

/// One plane cut into many coplanar faces along a long wall is one ruling:
/// the line is read once, so the triangles read grow with the wall's rows
/// and not with the faces, and the refined mesh is the one a single face
/// gives, bit for bit (#2392 review: 32, 64 and 128 coplanar faces over
/// 256, 512 and 1024 rows read 48 128, 194 560 and 782 336 triangles, every
/// face's ruling reading the whole line again after the first had split
/// it).
#[test]
fn scaling_coplanar_faces_along_a_wall_are_one_ruling() {
    let wall = long_wall(-1e-3);
    for seam in [0.2, -0.2, 0.3] {
        let mut per_row = None;
        for (segments, rows) in [(32, 256), (64, 512), (128, 1024)] {
            let one = long_run(
                wall,
                &floor_segments(1, -HALF, HALF, 0.0),
                seam,
                rows,
                false,
            );
            let many = long_run(
                wall,
                &floor_segments(segments, -HALF, HALF, 0.0),
                seam,
                rows,
                false,
            );
            let context = format!(
                "seam {seam} segments {segments} rows {rows}: {:?}",
                many.work
            );
            assert_eq!(many.work.pairs, segments, "{context}");
            assert_eq!(many.work.rulings, 1, "{context}");
            // Every crossed edge of the strip is split (each row's rim and
            // diagonal: in a strip of rows, a rim is shared by two triangles
            // crossing twice too, so no quad is re-cut).
            assert_eq!(many.work.splits, 2 * rows + 1, "{context}");
            assert_eq!(many.work.triangles, one.work.triangles, "{context}");
            assert_eq!(many.work.splits, one.work.splits, "{context}");
            assert!(many.work.triangles <= 2 * rows, "{context}");
            // Linear in the rows: the same count per row at every size.
            let (triangles, at) = *per_row.get_or_insert((many.work.triangles, rows));
            assert_eq!(many.work.triangles * at, triangles * rows, "{context}");
            assert_eq!(many.mesh.positions, one.mesh.positions, "{context}");
            assert_eq!(many.mesh.indices, one.mesh.indices, "{context}");
            assert_eq!(many.faces, one.faces, "{context}");
            assert!((lowest_z(&many.mesh) + 1e-3).abs() < 1e-12, "{context}");
        }
    }
}

/// Coplanar faces under part of a wall, or clear of it, are read on their
/// own boxes: faces under one half refine the wall as one face there does,
/// and faces whose boxes meet the wall's but not its deepest line add no
/// ruling and read no triangle.
#[test]
fn coplanar_faces_keep_their_finite_boxes() {
    let wall = long_wall(-1e-3);
    let half = long_run(wall, &floor_segments(1, 0.0, HALF, 0.0), 0.3, 64, false);
    let halves = long_run(wall, &floor_segments(16, 0.0, HALF, 0.0), 0.3, 64, false);
    assert_eq!(halves.work.rulings, 1, "{:?}", halves.work);
    assert_eq!(halves.work.splits, half.work.splits);
    assert_eq!(halves.mesh.positions, half.mesh.positions);
    assert_eq!(halves.mesh.indices, half.mesh.indices);
    assert!((lowest_z(&halves.mesh) + 1e-3).abs() < 1e-12);

    // Boxes over y ∈ [0.95, 4.95] meet the wall's box (y ∈ [−1, 1]) but
    // not its deepest line (y = 0), even widened by the deflection; boxes
    // over y ∈ [2, 6] miss the wall's box.
    for y in [2.95, 4.0] {
        let beside = long_run(wall, &floor_segments(64, -HALF, HALF, y), 0.3, 64, false);
        assert_eq!(
            beside.work.pairs,
            if y < 3.0 { 64 } else { 0 },
            "{:?}",
            beside.work
        );
        assert_eq!(beside.work.rulings, 0, "{:?}", beside.work);
        assert_eq!(beside.work.triangles, 0, "{:?}", beside.work);
        assert!(lowest_z(&beside.mesh) > 0.0);
    }
}

/// Distinct planes keep their own rulings: a floor and a ceiling a wall
/// breaks through both get one each, and parallel floors on the same side
/// share one, read at the deeper.
#[test]
fn distinct_planes_keep_their_rulings() {
    let wall = long_wall(-1e-3);
    let mut planes = floor_segments(8, -HALF, HALF, 0.0);
    // The ceiling z = 2 − 2e-3 (outward normal +z), which the wall's top
    // breaks 1e-3 through.
    planes.extend((0..8).map(|i| {
        let step = 2.0 * HALF / 8.0;
        Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            offset: 2.0 - 2e-3,
            bounds: Aabb3 {
                min: Point3::new(-HALF + step * f64::from(i), -2.0, 2.0 - 2e-3),
                max: Point3::new(-HALF + step * f64::from(i + 1), 2.0, 2.0 - 2e-3),
            },
        }
    }));
    let both = long_run(wall, &planes, 0.3, 64, false);
    assert_eq!(both.work.pairs, 16, "{:?}", both.work);
    assert_eq!(both.work.rulings, 2, "{:?}", both.work);
    assert_eq!(both.work.splits, 2 * 129, "{:?}", both.work);
    let high = both
        .mesh
        .positions
        .iter()
        .map(|p| p.z())
        .fold(f64::NEG_INFINITY, f64::max);
    assert!((lowest_z(&both.mesh) + 1e-3).abs() < 1e-12);
    assert!((high - (2.0 - 1e-3)).abs() < 1e-12, "{high}");

    // A second floor 5e-4 below the first: one line, one ruling.
    let mut stacked = floor_segments(4, -HALF, HALF, 0.0);
    stacked.extend(
        floor_segments(4, -HALF, HALF, 0.0)
            .into_iter()
            .map(|mut plane| {
                plane.offset = 5e-4;
                plane.bounds.min = Point3::new(plane.bounds.min.x(), plane.bounds.min.y(), -5e-4);
                plane.bounds.max = Point3::new(plane.bounds.max.x(), plane.bounds.max.y(), -5e-4);
                plane
            }),
    );
    let stack = long_run(wall, &stacked, 0.3, 64, false);
    assert_eq!(stack.work.rulings, 1, "{:?}", stack.work);
    assert_eq!(stack.work.splits, 129, "{:?}", stack.work);
}

/// Only the wall face's own triangles are split: where a flat face trims
/// the wall along the chord across its bottom (a drill shaved short of the
/// floor), the chord is another face's and is left whole, so the mesh keeps
/// the trim; a wall whose bottom quads are its own is still refined.
#[test]
fn a_flat_trim_across_the_ruling_is_not_refined() {
    let wall = long_wall(-1e-3);
    let floor = floor_segments(1, -HALF, HALF, 0.0);
    for seam in [0.3, -0.3, 0.2] {
        let (raw, raw_faces) = long_prism(&wall, seam, 16, true);
        let trimmed = long_run(wall, &floor, seam, 16, true);
        assert_eq!(trimmed.work.rulings, 1, "{:?}", trimmed.work);
        assert_eq!(trimmed.work.splits, 0, "seam {seam}: {:?}", trimmed.work);
        assert_eq!(trimmed.mesh.positions, raw.positions);
        assert_eq!(trimmed.mesh.indices, raw.indices);
        assert_eq!(trimmed.faces, raw_faces);
        assert!(lowest_z(&trimmed.mesh) > 0.0);

        let whole = long_run(wall, &floor, seam, 16, false);
        assert_eq!(whole.work.splits, 33, "seam {seam}: {:?}", whole.work);
        assert!((lowest_z(&whole.mesh) + 1e-3).abs() < 1e-12);
    }
}

/// Tracking each triangle's face changes nothing in the boolean mesh: an
/// operand with no ruling is meshed as before, bit for bit, and every
/// triangle names a face of the solid.
#[test]
fn face_tracking_leaves_the_boolean_mesh_unchanged() {
    use remus_math::mat::Mat4;
    use remus_topology::Topology;

    let mut topo = Topology::new();
    let block = crate::primitives::make_box(&mut topo, 20.0, 20.0, 5.0).unwrap();
    let drill = crate::primitives::make_cylinder(&mut topo, 2.0, 40.0).unwrap();
    for step in [
        Mat4::rotation_z(0.3),
        Mat4::rotation_y(FRAC_PI_2),
        Mat4::translation(-20.0, 10.0, 1.999),
    ] {
        crate::transform::transform_solid(&mut topo, drill, &step).unwrap();
    }
    let shaver = crate::primitives::make_box(&mut topo, 42.0, 6.0, 2.0005).unwrap();
    crate::transform::transform_solid(&mut topo, shaver, &Mat4::translation(-21.0, 7.0, -2.0))
        .unwrap();
    let shaved =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, drill, shaver).unwrap();
    let drilled =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, block, shaved).unwrap();
    let sphere = crate::primitives::make_sphere(&mut topo, 3.0, 16).unwrap();
    for solid in [block, drill, shaved, drilled, sphere] {
        for deflection in [0.1, 0.01] {
            let plain =
                crate::tessellate::tessellate_solid_for_boolean(&topo, solid, deflection, 0.0)
                    .unwrap();
            let (tracked, faces) = crate::tessellate::tessellate_solid_for_boolean_with_faces(
                &topo, solid, deflection, 0.0,
            )
            .unwrap();
            let bits = |mesh: &TriangleMesh| {
                (
                    mesh.positions
                        .iter()
                        .map(|p| [p.x(), p.y(), p.z()].map(f64::to_bits))
                        .collect::<Vec<_>>(),
                    mesh.normals
                        .iter()
                        .map(|n| [n.x(), n.y(), n.z()].map(f64::to_bits))
                        .collect::<Vec<_>>(),
                    mesh.indices.clone(),
                )
            };
            assert_eq!(
                bits(&tracked),
                bits(&plain),
                "solid {solid:?} at {deflection}"
            );
            let count = remus_topology::explorer::solid_faces(&topo, solid)
                .unwrap()
                .len();
            assert_eq!(faces.len() * 3, tracked.indices.len());
            assert!(faces.iter().all(|&f| (f as usize) < count));
        }
    }
}
