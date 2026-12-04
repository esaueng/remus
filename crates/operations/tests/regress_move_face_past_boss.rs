//! Regression: a block face moved outward past a boss wall it used to cut,
//! through the public `push_pull::move_faces`.
//!
//! The topology-preserving planar move keeps every face, edge and vertex, so
//! it refuses `unproven` when the moved plane no longer meets the boss
//! ("support-surface intersection produced 1 records and 0 replacement
//! edges"), though a part built fresh with the face at its new place has a
//! result. The edit-qualify generator counted 192 such gaps on the
//! block-and-corner-boss family. The verify-after rung of the plain move
//! (`push_pull/move_boolean.rs`) builds them by fusing the slab the move
//! fills and accepts the result only when it matches the edit's reading
//! point by point. Cases from the generator, at its placements:
//!
//! - a boss as tall as the block, which the move swallows whole (seed 89,
//!   rung 4): the result is a box, with a closed-form volume;
//! - a boss taller than the block whose wall the fuse splits along two
//!   rulings (seed 148, rung 5): merged back into one wall with a seam;
//! - a boss standing outside a block side, moved past by the side behind it
//!   (seed 938's history step), whose wall keeps one seam as well.
//!
//! Each result matches a twin built fresh (block at the moved extents fused
//! with the boss and unified): the same faces and the same edges up to rim
//! arcs left split where the source had a vertex, the same volume, strict validation, a watertight mesh and ray-cast probes in
//! the slab and past it. A move beside a chamfer along an edge the move
//! extends (seed 221, rung 5) is declined: the refusal is the rebuild's
//! own, and the source is unchanged.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::move_faces;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use PointClassification::{Inside, Outside};

/// A block with its corner at `min` and a boss standing on the block's
/// bottom plane, fused and unified the way a fresh part is built.
fn block_with_boss(
    topo: &mut Topology,
    min: [f64; 2],
    size: [f64; 3],
    centre: [f64; 2],
    radius: f64,
    height: f64,
) -> SolidId {
    let block = make_box(topo, size[0], size[1], size[2]).unwrap();
    transform_solid(topo, block, &Mat4::translation(min[0], min[1], 0.0)).unwrap();
    let boss = make_cylinder(topo, radius, height).unwrap();
    transform_solid(topo, boss, &Mat4::translation(centre[0], centre[1], 0.0)).unwrap();
    let body = remus_operations::compound_ops::fuse_solids(topo, &[block, boss]).unwrap();
    remus_operations::heal::unify_faces_checked(topo, body).unwrap();
    body
}

/// The planar faces of `solid` on `axis = level` (`axis` 0 for x, 1 for y):
/// the block side the generator names, in as many pieces as the boss cuts
/// it into.
fn side_faces(topo: &Topology, solid: SolidId, axis: usize, level: f64) -> Vec<FaceId> {
    let faces: Vec<FaceId> = explorer::solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| match topo.face(face).unwrap().surface() {
            FaceSurface::Plane { normal, d } => {
                let along = [normal.x(), normal.y(), normal.z()][axis];
                (along.abs() - normal.length()).abs() < 1e-12 && (d / along - level).abs() < 1e-9
            }
            _ => false,
        })
        .collect();
    assert!(!faces.is_empty(), "a face on axis {axis} = {level}");
    faces
}

/// `solid` is strictly valid, meshes watertight and classifies `probes` as
/// given.
fn assert_sound(
    topo: &Topology,
    solid: SolidId,
    probes: &[([f64; 3], PointClassification)],
    label: &str,
) {
    let report = remus_operations::validate::validate_solid(topo, solid).unwrap();
    assert!(
        report.is_valid(),
        "{label}: strict validation: {:?}",
        report.issues
    );
    let bounds = remus_operations::measure::solid_bounding_box(topo, solid).unwrap();
    let deflection = 1e-3 * (bounds.max - bounds.min).length();
    let mesh = remus_operations::tessellate::tessellate_solid(topo, solid, deflection).unwrap();
    assert!(
        remus_operations::tessellate::welded_mesh_quality(&mesh).is_watertight(),
        "{label}: mesh is not watertight"
    );
    let options = ClassifyOptions::default();
    for &([x, y, z], want) in probes {
        let got = classify_point(topo, solid, Point3::new(x, y, z), &options).unwrap();
        assert_eq!(got, want, "{label}: probe ({x}, {y}, {z})");
    }
}

/// The face of `source` on `axis = level`, moved by `distance`, matches the
/// `twin`: same entity counts and volume, sound, with `probes` as given.
/// Returns the moved body's volume.
#[allow(clippy::too_many_arguments)]
fn move_case(
    (min, size, centre, radius, height): ([f64; 2], [f64; 3], [f64; 2], f64, f64),
    (axis, level, distance): (usize, f64, f64),
    (twin_min, twin_size): ([f64; 2], [f64; 3]),
    probes: &[([f64; 3], PointClassification)],
    label: &str,
) -> f64 {
    let mut topo = Topology::new();
    let body = block_with_boss(&mut topo, min, size, centre, radius, height);
    let faces = side_faces(&topo, body, axis, level);
    let moved = move_faces(&mut topo, body, &faces, distance)
        .unwrap_or_else(|error| panic!("{label}: move refused: {error}"));

    let mut twin_topo = Topology::new();
    let twin = block_with_boss(&mut twin_topo, twin_min, twin_size, centre, radius, height);

    // The same faces; edges may stay split where the source had a vertex
    // (a rim arc ending where the moved face met it), each split adding one
    // edge and one vertex.
    let (faces, edges, vertices) = explorer::solid_entity_counts(&topo, moved).unwrap();
    let (twin_faces, twin_edges, twin_vertices) =
        explorer::solid_entity_counts(&twin_topo, twin).unwrap();
    assert_eq!(faces, twin_faces, "{label}: face count against the twin");
    assert!(
        edges >= twin_edges && edges - twin_edges == vertices - twin_vertices,
        "{label}: {edges} edges and {vertices} vertices, twin {twin_edges} and {twin_vertices}"
    );
    let volume = remus_operations::measure::solid_volume(&topo, moved, 1e-4).unwrap();
    let twin_volume = remus_operations::measure::solid_volume(&twin_topo, twin, 1e-4).unwrap();
    assert!(
        (volume - twin_volume).abs() <= 1e-9 * twin_volume,
        "{label}: volume {volume}, twin {twin_volume}"
    );
    assert_sound(&topo, moved, probes, label);
    assert_sound(&twin_topo, twin, probes, &format!("{label} (twin)"));
    volume
}

/// Seed 89, rung 4: the block's `x_max` face at 46 moves by 5.25 past the
/// boss (r8.25 at x = 42, as tall as the block and tangent to its `y_max`
/// side), which the block then holds whole: the result is a box.
#[test]
fn block_side_swallows_a_boss_as_tall_as_the_block() {
    let volume = move_case(
        ([-7.0, -3.0], [53.0, 69.0, 26.0], [42.0, 57.75], 8.25, 26.0),
        (0, 46.0, 5.25),
        ([-7.0, -3.0], [58.25, 69.0, 26.0]),
        &[
            // In the slab, beside the boss and past it.
            ([48.0, 10.0, 13.0], Inside),
            ([51.0, 40.0, 1.0], Inside),
            ([50.75, 57.75, 25.0], Inside),
            // Past the moved face.
            ([51.5, 10.0, 13.0], Outside),
            ([51.5, 57.75, 13.0], Outside),
        ],
        "seed 89",
    );
    let exact = 58.25 * 69.0 * 26.0;
    assert!(
        (volume - exact).abs() <= 1e-9 * exact,
        "seed 89: volume {volume}, box {exact}"
    );
}

/// Re-check of #2157, finding 4: seed 89 placed 5e8 along x, its `x_max`
/// face moved out by 5.25. The rung's edge bounds read rounding from the
/// part, not from its coordinates, so the move builds as it does at the
/// generator's placement: the same entity counts, and moved back to the
/// origin (every coordinate exact), the closed-form box, sound.
#[test]
fn block_side_swallows_a_boss_far_from_the_origin() {
    let far = 5e8;
    let mut near_topo = Topology::new();
    let near = block_with_boss(
        &mut near_topo,
        [-7.0, -3.0],
        [53.0, 69.0, 26.0],
        [42.0, 57.75],
        8.25,
        26.0,
    );
    let faces = side_faces(&near_topo, near, 0, 46.0);
    let near_moved = move_faces(&mut near_topo, near, &faces, 5.25).unwrap();

    let mut topo = Topology::new();
    let body = block_with_boss(
        &mut topo,
        [far - 7.0, -3.0],
        [53.0, 69.0, 26.0],
        [far + 42.0, 57.75],
        8.25,
        26.0,
    );
    let faces = side_faces(&topo, body, 0, far + 46.0);
    let moved = move_faces(&mut topo, body, &faces, 5.25)
        .unwrap_or_else(|error| panic!("seed 89 at 5e8: move refused: {error}"));
    assert_eq!(
        explorer::solid_entity_counts(&topo, moved).unwrap(),
        explorer::solid_entity_counts(&near_topo, near_moved).unwrap(),
        "seed 89 at 5e8: entity counts against the move at the origin"
    );
    let report = remus_operations::validate::validate_solid(&topo, moved).unwrap();
    assert!(report.is_valid(), "seed 89 at 5e8: {:?}", report.issues);
    transform_solid(&mut topo, moved, &Mat4::translation(-far, 0.0, 0.0)).unwrap();
    let volume = remus_operations::measure::solid_volume(&topo, moved, 1e-4).unwrap();
    let exact = 58.25 * 69.0 * 26.0;
    assert!(
        (volume - exact).abs() <= 1e-9 * exact,
        "seed 89 at 5e8: volume {volume}, box {exact}"
    );
    assert_sound(
        &topo,
        moved,
        &[
            ([48.0, 10.0, 13.0], Inside),
            ([50.75, 57.75, 25.0], Inside),
            ([51.5, 10.0, 13.0], Outside),
        ],
        "seed 89 at 5e8, moved back",
    );
}

/// Seed 148, rung 5: the block's `y_min` face at −24.5 moves by 11 past the
/// boss (r6.25 at (75, −22.25), standing over the block's `x_max` side and
/// above its top). The fuse splits the boss wall along two rulings; the
/// result keeps one of them as the wall's seam, as the twin does.
#[test]
fn block_side_passes_a_boss_taller_than_the_block() {
    move_case(
        (
            [31.5, -24.5],
            [42.0, 36.5, 23.5],
            [75.0, -22.25],
            6.25,
            44.5,
        ),
        (1, -24.5, 11.0),
        ([31.5, -35.5], [42.0, 47.5, 23.5]),
        &[
            ([50.0, -30.0, 12.0], Inside),
            ([72.0, -35.0, 1.0], Inside),
            ([75.0, -22.25, 40.0], Inside),
            ([79.0, -22.25, 12.0], Inside),
            ([50.0, -36.0, 12.0], Outside),
            ([75.0, -30.0, 12.0], Outside),
            ([50.0, -30.0, 24.0], Outside),
        ],
        "seed 148",
    );
}

/// Seed 938's history step: the block's `x_min` face at 0.5 moves by 6 past
/// the boss (r7 at (3.25, 43.5), standing over the block's `x_min` and
/// `y_max` sides and above its top). The block then holds all of the boss
/// but the part past `y_max`.
#[test]
fn block_side_passes_a_boss_standing_outside_it() {
    move_case(
        ([0.5, -30.0], [48.5, 76.0, 29.0], [3.25, 43.5], 7.0, 49.0),
        (0, 0.5, 6.0),
        ([-5.5, -30.0], [54.5, 76.0, 29.0]),
        &[
            ([-3.0, 0.0, 14.0], Inside),
            ([-5.0, 45.0, 1.0], Inside),
            ([3.25, 49.0, 14.0], Inside),
            ([3.25, 43.5, 45.0], Inside),
            ([-6.0, 0.0, 14.0], Outside),
            ([-5.0, 47.0, 14.0], Outside),
            ([-3.0, 0.0, 30.0], Outside),
        ],
        "seed 938",
    );
}

/// The line edges of `solid` along x at `y`, `z`: the block's top edge on
/// its `y_max` side, beside the boss.
fn top_edges_at(topo: &Topology, solid: SolidId, y: f64, z: f64) -> Vec<EdgeId> {
    explorer::solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let data = topo.edge(edge).unwrap();
            let a = topo.vertex(data.start()).unwrap().point();
            let b = topo.vertex(data.end()).unwrap().point();
            matches!(data.curve(), EdgeCurve::Line)
                && [a, b]
                    .iter()
                    .all(|p| (p.y() - y).abs() < 1e-9 && (p.z() - z).abs() < 1e-9)
        })
        .collect()
}

/// Seed 221, rung 5: the block's `x_max` face at 47.5 moves by 15.75 past the
/// boss (r11.25 at (47.5, 83), as tall as the block and centred on its
/// `y_max` side), with the block's top `y_max` edge chamfered 1.5. A fresh
/// part chamfers that edge over its new length; the union would leave a
/// sharp corner there, so the rung declines and the rebuild's refusal
/// stands, with the source unchanged.
#[test]
fn move_beside_a_chamfer_it_extends_is_declined() {
    let mut topo = Topology::new();
    let body = block_with_boss(
        &mut topo,
        [-5.0, 31.5],
        [52.5, 51.5, 28.0],
        [47.5, 83.0],
        11.25,
        28.0,
    );
    let edges = top_edges_at(&topo, body, 83.0, 28.0);
    assert!(!edges.is_empty(), "the block's top y_max edge");
    // The generator's chamfer: the planar construction, else the walking one.
    let snapshot = topo.clone();
    let chamfered = if let Ok((solid, _)) =
        remus_operations::blend_ops::planar_chamfer_with_origins(&mut topo, body, &edges, 1.5)
    {
        solid
    } else {
        topo.restore_preserving_handle_slots(&snapshot);
        remus_operations::blend_ops::chamfer_v2(&mut topo, body, &edges, 1.5, 1.5)
            .unwrap()
            .solid
    };
    let faces = side_faces(&topo, chamfered, 0, 47.5);
    let counts = explorer::solid_entity_counts(&topo, chamfered).unwrap();
    let all_faces = explorer::solid_faces(&topo, chamfered).unwrap();
    let volume = remus_operations::measure::solid_volume(&topo, chamfered, 1e-4).unwrap();

    let error = move_faces(&mut topo, chamfered, &faces, 15.75)
        .expect_err("the move beside the chamfer is declined");
    let message = error.to_string();
    assert!(
        message.contains("support-surface intersection produced"),
        "the rebuild's refusal stands: {message}"
    );
    assert_eq!(
        explorer::solid_entity_counts(&topo, chamfered).unwrap(),
        counts
    );
    assert_eq!(explorer::solid_faces(&topo, chamfered).unwrap(), all_faces);
    assert_eq!(
        remus_operations::measure::solid_volume(&topo, chamfered, 1e-4)
            .unwrap()
            .to_bits(),
        volume.to_bits(),
        "the source is unchanged"
    );
}

/// The source's faces, entity counts and volume, to check a declined move
/// left it unchanged.
fn snapshot(topo: &Topology, solid: SolidId) -> (Vec<FaceId>, (usize, usize, usize), u64) {
    (
        explorer::solid_faces(topo, solid).unwrap(),
        explorer::solid_entity_counts(topo, solid).unwrap(),
        remus_operations::measure::solid_volume(topo, solid, 1e-4)
            .unwrap()
            .to_bits(),
    )
}

/// Review of #2133: a block with two coaxial bosses (r8.25 at (42, 64),
/// 8 tall, from z = 0 and from z = 18) and a 20×8×3 notch from
/// (42, 61, 11) between them, its `x_max` face at 46 moved by 5.25. The
/// selection leaves out the bosses' chords and the notch's mouth; the notch
/// is no material, so the slab is not what the move adds (a fresh part has
/// the notch through the grown block: (48, 64, 12) is outside it). The rung
/// declines, the rebuild's refusal stands and the source is unchanged.
#[test]
fn move_over_a_notch_between_two_bosses_is_declined() {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 53.0, 69.0, 26.0).unwrap();
    transform_solid(&mut topo, block, &Mat4::translation(-7.0, -3.0, 0.0)).unwrap();
    let low = make_cylinder(&mut topo, 8.25, 8.0).unwrap();
    transform_solid(&mut topo, low, &Mat4::translation(42.0, 64.0, 0.0)).unwrap();
    let high = make_cylinder(&mut topo, 8.25, 8.0).unwrap();
    transform_solid(&mut topo, high, &Mat4::translation(42.0, 64.0, 18.0)).unwrap();
    let body = remus_operations::compound_ops::fuse_solids(&mut topo, &[block, low, high]).unwrap();
    remus_operations::heal::unify_faces_checked(&mut topo, body).unwrap();
    let notch = make_box(&mut topo, 20.0, 8.0, 3.0).unwrap();
    transform_solid(&mut topo, notch, &Mat4::translation(42.0, 61.0, 11.0)).unwrap();
    let body = remus_operations::boolean::boolean(
        &mut topo,
        remus_operations::boolean::BooleanOp::Cut,
        body,
        notch,
    )
    .unwrap();
    remus_operations::heal::unify_faces_checked(&mut topo, body).unwrap();
    let options = ClassifyOptions::default();
    assert_eq!(
        classify_point(&topo, body, Point3::new(45.0, 64.0, 12.0), &options).unwrap(),
        Outside,
        "the notch is open"
    );

    let faces = side_faces(&topo, body, 0, 46.0);
    let before = snapshot(&topo, body);
    match move_faces(&mut topo, body, &faces, 5.25) {
        Err(error) => assert!(
            error
                .to_string()
                .contains("support-surface intersection produced"),
            "the rebuild's refusal stands: {error}"
        ),
        Ok(moved) => assert_eq!(
            classify_point(&topo, moved, Point3::new(48.0, 64.0, 12.0), &options).unwrap(),
            Outside,
            "the notch runs on through the grown block"
        ),
    }
    assert_eq!(snapshot(&topo, body), before, "the source is unchanged");
}

/// Review of #2133: seed 89 with a square y, z ∈ [10, 14] imprinted on its
/// `x_min` wall at −7, the `x_max` face moved by 5.25. The fuse keeps the
/// imprint's two faces; unifying the result merges only faces that come from
/// one source face, so the imprint survives the move.
#[test]
fn move_keeps_an_imprint_on_the_opposite_wall() {
    let mut topo = Topology::new();
    let body = block_with_boss(
        &mut topo,
        [-7.0, -3.0],
        [53.0, 69.0, 26.0],
        [42.0, 57.75],
        8.25,
        26.0,
    );
    let wall = side_faces(&topo, body, 0, -7.0);
    assert_eq!(wall.len(), 1);
    let square = [[10.0, 10.0], [14.0, 10.0], [14.0, 14.0], [10.0, 14.0]]
        .map(|[y, z]| Point3::new(-7.0, y, z));
    let body = remus_operations::imprint::imprint_planar_polygon(&mut topo, body, wall[0], &square)
        .unwrap()
        .solid;
    assert_eq!(side_faces(&topo, body, 0, -7.0).len(), 2, "the imprint");

    let faces = side_faces(&topo, body, 0, 46.0);
    let moved = move_faces(&mut topo, body, &faces, 5.25).unwrap();
    let wall = side_faces(&topo, moved, 0, -7.0);
    assert_eq!(wall.len(), 2, "the imprint survives the move");
    let [a, b] = [wall[0], wall[1]]
        .map(|face| remus_operations::measure::face_area(&topo, face, 1e-4).unwrap());
    let areas = [a.min(b), a.max(b)];
    assert!((areas[0] - 16.0).abs() < 1e-9, "imprint area {}", areas[0]);
    assert!(
        (areas[1] - (69.0 * 26.0 - 16.0)).abs() < 1e-9,
        "wall area {}",
        areas[1]
    );
    let volume = remus_operations::measure::solid_volume(&topo, moved, 1e-4).unwrap();
    let exact = 58.25 * 69.0 * 26.0;
    assert!((volume - exact).abs() <= 1e-9 * exact, "volume {volume}");
    assert_sound(
        &topo,
        moved,
        &[([48.0, 10.0, 13.0], Inside), ([51.5, 10.0, 13.0], Outside)],
        "imprinted seed 89",
    );
}

/// Review of #2133: seed 89's `y_min` side on the carrier
/// `y = −3 + 9e-13·(x + 7)`, the `x_max` face moved out by 300 000. A prism
/// with a square side would drop the slope (1.05 mm³ against the closed
/// form); the side's lean over the move is past the tolerance, so the rung
/// declines and the rebuild's refusal stands.
#[test]
fn move_beside_a_side_leaning_off_square_is_declined() {
    let mut topo = Topology::new();
    let body = block_with_boss(
        &mut topo,
        [-7.0, -3.0],
        [53.0, 69.0, 26.0],
        [42.0, 57.75],
        8.25,
        26.0,
    );
    let y_min = side_faces(&topo, body, 1, -3.0);
    assert_eq!(y_min.len(), 1);
    let FaceSurface::Plane { normal, .. } = topo.face(y_min[0]).unwrap().surface().clone() else {
        panic!("y_min is a plane")
    };
    let ny = normal.y();
    topo.face_mut(y_min[0])
        .unwrap()
        .set_surface(FaceSurface::Plane {
            normal: remus_math::vec::Vec3::new(-ny * 9e-13, ny, 0.0),
            d: ny * (-3.0 + 9e-13 * 7.0),
        });
    let faces = side_faces(&topo, body, 0, 46.0);
    let before = snapshot(&topo, body);
    let error = move_faces(&mut topo, body, &faces, 300_000.0)
        .expect_err("the move beside the leaning side is declined");
    assert!(
        error
            .to_string()
            .contains("support-surface intersection produced"),
        "the rebuild's refusal stands: {error}"
    );
    assert_eq!(snapshot(&topo, body), before, "the source is unchanged");
}

/// Whether a face of `solid` on `x = level` has an edge along `y = 20`
/// (both ends there).
fn has_seam_at_y_20(topo: &Topology, solid: SolidId, level: f64) -> bool {
    side_faces(topo, solid, 0, level).into_iter().any(|face| {
        explorer::face_edges(topo, face)
            .unwrap()
            .into_iter()
            .any(|edge| {
                let data = topo.edge(edge).unwrap();
                [data.start(), data.end()]
                    .into_iter()
                    .all(|vertex| (topo.vertex(vertex).unwrap().point().y() - 20.0).abs() < 1e-9)
            })
    })
}

/// Re-check of #2133: seed 89 split at `y = 20` and its halves fused without
/// unifying, so the `x_max` side at 46 is three faces with an edge between
/// two of them along `y = 20`. Moving all three keeps that partition: a
/// 0.25 move (the topology-preserving rebuild) keeps the edge, and the 5.25
/// move past the boss, whose slab would have one cap, either keeps it or
/// refuses with the source unchanged.
#[test]
fn move_keeps_a_partition_of_the_selected_faces() {
    let mut topo = Topology::new();
    let body = block_with_boss(
        &mut topo,
        [-7.0, -3.0],
        [53.0, 69.0, 26.0],
        [42.0, 57.75],
        8.25,
        26.0,
    );
    let halves = remus_operations::split::split(
        &mut topo,
        body,
        Point3::new(0.0, 20.0, 0.0),
        remus_math::vec::Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let body =
        remus_operations::compound_ops::fuse_solids(&mut topo, &[halves.negative, halves.positive])
            .unwrap();
    let faces = side_faces(&topo, body, 0, 46.0);
    assert_eq!(faces.len(), 3, "the side in three faces");
    assert!(has_seam_at_y_20(&topo, body, 46.0), "the partition");

    let mut control = topo.clone();
    let moved = move_faces(&mut control, body, &faces, 0.25).unwrap();
    assert!(
        has_seam_at_y_20(&control, moved, 46.25),
        "the rebuild keeps the partition"
    );

    let before = snapshot(&topo, body);
    match move_faces(&mut topo, body, &faces, 5.25) {
        Ok(moved) => assert!(
            has_seam_at_y_20(&topo, moved, 51.25),
            "the move keeps the partition"
        ),
        Err(error) => {
            assert!(
                error
                    .to_string()
                    .contains("support-surface intersection produced"),
                "the rebuild's refusal stands: {error}"
            );
            assert_eq!(snapshot(&topo, body), before, "the source is unchanged");
        }
    }
}
