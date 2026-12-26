//! Regression: a block face moved into the body past a boss it used to
//! bury, or moved either way past a boss tangent to it, through the public
//! `push_pull::move_faces`.
//!
//! The topology-preserving planar move keeps every face, so it refuses
//! `unproven` when the move uncovers a boss's hidden part ("swept face
//! reaches nonadjacent face … before completing the move"), when the boss
//! is tangent to the moved face or a side ("moved source vertex … does not
//! lie on every rebuilt incident edge") or when an outward move leaves a
//! tangent boss behind ("support-surface intersection produced …"), though
//! a part built fresh with the face at its new place has a result. The
//! verify-after rung of the plain move (`push_pull/move_boolean.rs`, and
//! `push_pull/move_boolean/inward.rs` for a move into the body) builds them
//! with the boolean engine and accepts the result only when it matches the
//! edit's reading point by point and a witness built another way. Cases from
//! the edit-qualify generator, at its placements:
//!
//! - the block's top lowered below a corner boss's top (seed 0, rung 0);
//! - a side moved in past a boss tangent to it and centred on another side
//!   (seed 744, rung 0), and with the block's top lowered first (seed 335,
//!   rung 1);
//! - a side moved in by less than the boss's reach past it, the boss tangent
//!   to the side's old plane (seed 231's history step), which the rung
//!   builds with the prism grown past that plane;
//! - a side moved in past a boss tangent to the next side (seed 405's
//!   history step), and past one tangent to its old plane with its caps on
//!   the block's top and bottom (seed 58's history step);
//! - a side moved out past a boss tangent to it (seed 744, rung 4) and past a
//!   boss tangent to two sides and taller than the block (seed 3, rung 4).
//!
//! Each result matches a twin built fresh (block at the moved extents fused
//! with the boss and unified): the same faces, the same edges up to edges
//! left split where the source had a vertex, the same volume (and the
//! closed form where it is short), strict validation, a watertight mesh and
//! ray-cast probes. One move is declined with the source byte-identical: a
//! boss buried in the block below its top (seed 3, rung 0), whose hidden part
//! the source does not bound.
//!
//! From the review of #2157: two coaxial bosses with a gap between their
//! levels build as a fresh part does (the gap emptied), and a split the
//! caller placed on an untouched edge survives the move.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::move_faces;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::explorer;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use PointClassification::{Inside, Outside};

/// A block with its corner at `min` (on the plane `z = 0`) and a boss
/// standing on the block's bottom plane, fused and unified the way a fresh
/// part is built.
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

/// The planar faces of `solid` on `axis = level` (`axis` 0, 1 or 2 for x, y
/// or z): the block face the generator names, in as many pieces as the boss
/// cuts it into.
fn planar_faces(topo: &Topology, solid: SolidId, axis: usize, level: f64) -> Vec<FaceId> {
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

/// A block and boss: the block's corner, size, the boss's centre, radius
/// and height.
type Part = ([f64; 2], [f64; 3], [f64; 2], f64, f64);

/// The face of `source` on `axis = level`, moved by `distance`, matches the
/// twin built with the block at `twin`: same faces, edges up to splits, and
/// volume, sound, with `probes` as given. Returns the moved body's volume.
fn move_case(
    source: Part,
    edit: (usize, f64, f64),
    twin: ([f64; 2], [f64; 3]),
    probes: &[([f64; 3], PointClassification)],
    label: &str,
) -> f64 {
    move_case_split(source, edit, twin, probes, 0, label)
}

/// [`move_case`], with the moved body holding `split` more planar faces
/// than the twin: pieces of one twin face that came from different source
/// faces, which the rung never joins.
fn move_case_split(
    source: Part,
    (axis, level, distance): (usize, f64, f64),
    twin: ([f64; 2], [f64; 3]),
    probes: &[([f64; 3], PointClassification)],
    split: usize,
    label: &str,
) -> f64 {
    let (min, size, centre, radius, height) = source;
    let mut topo = Topology::new();
    let body = block_with_boss(&mut topo, min, size, centre, radius, height);
    let faces = planar_faces(&topo, body, axis, level);
    let moved = move_faces(&mut topo, body, &faces, distance)
        .unwrap_or_else(|error| panic!("{label}: move refused: {error}"));

    let mut twin_topo = Topology::new();
    let twin = block_with_boss(&mut twin_topo, twin.0, twin.1, centre, radius, height);

    let (faces, edges, vertices) = explorer::solid_entity_counts(&topo, moved).unwrap();
    let (twin_faces, twin_edges, twin_vertices) =
        explorer::solid_entity_counts(&twin_topo, twin).unwrap();
    assert_eq!(
        faces,
        twin_faces + split,
        "{label}: face count against the twin"
    );
    // Same genus: a rim the fuse split at a vertex the fresh part does not
    // have (or the other way round) adds as many edges as vertices, and a
    // face split in two adds one edge more than vertices.
    let count = |n: usize| i64::try_from(n).unwrap();
    assert_eq!(
        (count(edges) - count(vertices)) - (count(twin_edges) - count(twin_vertices)),
        count(split),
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

/// The area of the disc of `radius` about the origin beyond the chord
/// `distance` from its centre (`0 ≤ distance ≤ radius`).
fn segment(radius: f64, distance: f64) -> f64 {
    radius * radius * (distance / radius).acos()
        - distance * radius.mul_add(radius, -distance * distance).sqrt()
}

/// Seed 0, rung 0: the block's top at 27.5 lowered by 8.25, below the top of
/// a corner boss (r9 at (20, −1.75), 20 tall, centred on the block's `x_min`
/// side): the boss now stands 0.75 above the moved top.
#[test]
fn top_lowered_below_a_corner_boss() {
    let volume = move_case(
        ([20.0, -5.5], [57.5, 63.5, 27.5], [20.0, -1.75], 9.0, 20.0),
        (2, 27.5, -8.25),
        ([20.0, -5.5], [57.5, 63.5, 19.25]),
        &[
            ([21.0, -1.75, 19.6], Inside),
            ([50.0, 30.0, 19.0], Inside),
            ([50.0, 30.0, 19.5], Outside),
            ([21.0, -1.75, 20.5], Outside),
        ],
        "seed 0",
    );
    // The boss's disc inside the block's footprint: half the disc less half
    // the segment below `y = −5.5`, 3.75 below its centre.
    let r = 9.0_f64;
    let inside = 0.5 * std::f64::consts::PI * r * r - 0.5 * segment(r, 3.75);
    let exact = 57.5 * 63.5 * 19.25 + std::f64::consts::PI * r * r * 20.0 - inside * 19.25;
    assert!(
        (volume - exact).abs() <= 1e-9 * exact,
        "seed 0: volume {volume}, closed form {exact}"
    );
}

/// Seed 744, rung 0: the block's `x_max` face at 61.5 moved in by 12 past a
/// boss (r10 at (51.5, 25.5), 11.5 tall) tangent to it and centred on the
/// block's `y_min` side.
#[test]
fn side_moved_in_past_a_boss_tangent_to_it() {
    let volume = move_case(
        ([21.5, 25.5], [40.0, 71.5, 14.5], [51.5, 25.5], 10.0, 11.5),
        (0, 61.5, -12.0),
        ([21.5, 25.5], [28.0, 71.5, 14.5]),
        &[
            ([55.0, 27.0, 5.0], Inside),
            ([45.0, 50.0, 5.0], Inside),
            ([55.0, 50.0, 5.0], Outside),
            ([55.0, 27.0, 12.0], Outside),
        ],
        "seed 744",
    );
    // The boss's disc inside the block's footprint: the half above
    // `y = 25.5` less its part past `x = 49.5`, 2 short of its centre.
    let r = 10.0_f64;
    let inside =
        0.5 * std::f64::consts::PI * r * r - 0.5 * (std::f64::consts::PI * r * r - segment(r, 2.0));
    let exact = 28.0 * 71.5 * 14.5 + std::f64::consts::PI * r * r * 11.5 - inside * 11.5;
    assert!(
        (volume - exact).abs() <= 1e-9 * exact,
        "seed 744: volume {volume}, closed form {exact}"
    );
}

/// Seed 335, rung 1: the block's top lowered to 14.5 first, its `y_max` face
/// at 19.5 then moved in by 6 past a boss (r15.5 at (38, 4), 10.5 tall)
/// tangent to it and centred on the block's `x_min` side. The fuse of the
/// tool's floor with the block's bottom once left a chord where the boss's
/// foot circle belongs; the rung reads every edge on its faces.
#[test]
fn side_moved_in_past_a_tangent_boss_below_a_lowered_top() {
    let volume = move_case(
        ([38.0, -40.0], [68.0, 59.5, 14.5], [38.0, 4.0], 15.5, 10.5),
        (1, 19.5, -6.0),
        ([38.0, -40.0], [68.0, 53.5, 14.5]),
        &[
            ([40.0, 18.0, 5.0], Inside),
            ([60.0, 10.0, 12.0], Inside),
            ([60.0, 18.0, 5.0], Outside),
            ([40.0, 18.0, 12.0], Outside),
        ],
        "seed 335",
    );
    // The boss's disc inside the block's footprint: the half past
    // `x = 38` less its part past `y = 13.5`, 9.5 from its centre.
    let r = 15.5_f64;
    let inside = 0.5 * std::f64::consts::PI * r * r - 0.5 * segment(r, 9.5);
    let exact = 68.0 * 53.5 * 14.5 + std::f64::consts::PI * r * r * 10.5 - inside * 10.5;
    assert!(
        (volume - exact).abs() <= 1e-9 * exact,
        "seed 335: volume {volume}, closed form {exact}"
    );
}

/// Seed 231's history step: the block's `y_max` face at 43 moved in by 1.5
/// past a boss (r10 at (5.75, 33), 23.5 tall) tangent to the face's old
/// plane and crossing the block's `x_min` side. The tool's cylinder meets
/// that plane along a line, which the exact pipeline does not cut; the rung
/// grows the prism past it, where the source holds nothing.
#[test]
fn side_moved_in_short_of_a_boss_tangent_to_its_old_plane() {
    move_case(
        ([2.5, -34.5], [56.0, 77.5, 32.5], [5.75, 33.0], 10.0, 23.5),
        (1, 43.0, -1.5),
        ([2.5, -34.5], [56.0, 76.0, 32.5]),
        &[
            ([5.75, 42.5, 10.0], Inside),
            ([30.0, 41.0, 10.0], Inside),
            ([30.0, 42.0, 10.0], Outside),
            ([5.75, 42.5, 30.0], Outside),
        ],
        "seed 231",
    );
}

/// Seed 405's history step: the block's `y_max` face at 51 moved in by 3
/// past a boss (r12.75 at (−5.75, 51), 22.5 tall, above the block's top)
/// centred on it and tangent to the block's `x_min` side.
#[test]
fn side_moved_in_past_a_boss_tangent_to_the_next_side() {
    move_case(
        ([-18.5, 4.0], [69.0, 47.0, 14.0], [-5.75, 51.0], 12.75, 22.5),
        (1, 51.0, -3.0),
        ([-18.5, 4.0], [69.0, 44.0, 14.0]),
        &[
            ([-5.75, 50.0, 5.0], Inside),
            ([30.0, 47.0, 5.0], Inside),
            ([-5.75, 60.0, 20.0], Inside),
            ([30.0, 50.0, 5.0], Outside),
        ],
        "seed 405",
    );
}

/// Seed 744, rung 4: the block's `x_max` face at 61.5 moved out by 4 past
/// the boss tangent to it.
#[test]
fn side_moved_out_past_a_boss_tangent_to_it() {
    move_case(
        ([21.5, 25.5], [40.0, 71.5, 14.5], [51.5, 25.5], 10.0, 11.5),
        (0, 61.5, 4.0),
        ([21.5, 25.5], [44.0, 71.5, 14.5]),
        &[
            ([63.0, 50.0, 5.0], Inside),
            ([55.0, 20.0, 5.0], Inside),
            ([66.0, 50.0, 5.0], Outside),
        ],
        "seed 744 out",
    );
}

/// Seed 3, rung 4: the block's `y_min` face at 17 moved out by 3 past a boss
/// (r6.5 at (−2.5, 23.5), 33.5 tall) tangent to it and to the block's
/// `x_min` side, rising above the block's top. The boss pinches the source's
/// top into two faces (the corner between the boss and the two sides is its
/// own face); the moved top keeps that corner and the slab's top as their
/// own coplanar pieces, three more faces than the fresh part's one top.
#[test]
fn side_moved_out_past_a_boss_tangent_to_two_sides() {
    move_case_split(
        ([-9.0, 17.0], [56.5, 31.0, 20.5], [-2.5, 23.5], 6.5, 33.5),
        (1, 17.0, 3.0),
        ([-9.0, 14.0], [56.5, 34.0, 20.5]),
        &[
            ([20.0, 15.0, 10.0], Inside),
            ([-2.5, 23.5, 30.0], Inside),
            ([20.0, 13.5, 10.0], Outside),
            ([-2.5, 16.5, 25.0], Outside),
            ([-8.0, 15.0, 20.0], Inside),
            ([-8.0, 15.0, 21.0], Outside),
        ],
        3,
        "seed 3 out",
    );
}

/// The face of `source` on `axis = level` moved by `distance` is declined:
/// the rebuild's refusal stands (its message holds `refusal`) and the arena
/// is byte-identical.
fn declined_case(source: Part, (axis, level, distance): (usize, f64, f64), refusal: &str) {
    let (min, size, centre, radius, height) = source;
    let mut topo = Topology::new();
    let body = block_with_boss(&mut topo, min, size, centre, radius, height);
    let faces = planar_faces(&topo, body, axis, level);
    // The topology-preserving rebuild alone, on a copy: the arena its
    // refusal leaves is the one the declined rung must leave too.
    let mut plain = topo.clone();
    let plain_error =
        remus_operations::push_pull::move_faces_with_evolution(&mut plain, body, &faces, distance)
            .expect_err("the rebuild refuses");
    let error = move_faces(&mut topo, body, &faces, distance).expect_err("the move is declined");
    assert!(
        error.to_string().contains(refusal),
        "the rebuild's refusal stands: {error}"
    );
    assert_eq!(
        error.to_string(),
        plain_error.to_string(),
        "the refusal is the rebuild's"
    );
    assert_eq!(
        format!("{:?}", topo.to_image()),
        format!("{:?}", plain.to_image()),
        "the arena is byte-identical to the one the rebuild's refusal leaves"
    );
}

/// Seed 3, rung 0: the block's `y_min` face at 17 moved in by 9.25. The boss
/// tangent to it rises out of the block's top: below 20.5 it is buried, and
/// the source does not bound it there. A fresh part has the boss whole and
/// poking out of the moved face; the source alone cannot say so, so the rung
/// declines.
#[test]
fn move_uncovering_a_buried_boss_is_declined() {
    declined_case(
        ([-9.0, 17.0], [56.5, 31.0, 20.5], [-2.5, 23.5], 6.5, 33.5),
        (1, 17.0, -9.25),
        "does not lie on every rebuilt incident edge",
    );
}

/// Seed 58's history step: the block's `x_min` face at 25.5 moved in by 7
/// past a boss (r7.5 at (33, 31.25)) tangent to its old plane, crossing the
/// block's `y_min` side and as tall as the block, so its caps lie on the
/// block's top and bottom.
#[test]
fn side_moved_in_past_a_tangent_boss_flush_with_the_block() {
    let volume = move_case(
        ([25.5, 29.5], [56.5, 41.0, 33.0], [33.0, 31.25], 7.5, 33.0),
        (0, 25.5, -7.0),
        ([32.5, 29.5], [49.5, 41.0, 33.0]),
        &[
            ([26.0, 31.25, 16.0], Inside),
            ([33.0, 24.0, 32.5], Inside),
            ([33.0, 31.25, 16.0], Inside),
            ([60.0, 50.0, 16.0], Inside),
            ([26.0, 60.0, 16.0], Outside),
            ([26.0, 24.5, 16.0], Outside),
            ([33.0, 31.25, 33.5], Outside),
        ],
        "seed 58",
    );
    // The boss's disc inside the block's footprint: a quarter, and beside it
    // what the disc has within 0.5 left of its centre and 1.75 below it.
    let r = 7.5_f64;
    let beside = |d: f64| 0.25 * (std::f64::consts::PI * r * r - 2.0 * segment(r, d));
    let quarter = 0.25 * std::f64::consts::PI * r * r;
    let inside = quarter + beside(0.5) + beside(1.75) + 0.5 * 1.75;
    let exact = 33.0 * (49.5 * 41.0 + std::f64::consts::PI * r * r - inside);
    assert!(
        (volume - exact).abs() <= 1e-9 * exact,
        "seed 58: volume {volume}, closed form {exact}"
    );
}

/// Review of #2157, finding 1: two coaxial bosses (r10 at (51.5, 25.5), one
/// over `z ∈ [0, 4.5]`, one over `z ∈ [8, 11.5]`) on the seed 744 block,
/// the `x_max` face at 61.5 moved in by 12. The bosses share a carrier but
/// not their levels: the gap between them is block material the move
/// empties, as a fresh part has it. The rung reads each run of walls as its
/// own boss and builds the part a fresh build gives; it never keeps the gap.
#[test]
fn side_moved_in_past_two_coaxial_bosses_with_a_gap() {
    let build = |topo: &mut Topology, width: f64| {
        let block = make_box(topo, width, 71.5, 14.5).unwrap();
        transform_solid(topo, block, &Mat4::translation(21.5, 25.5, 0.0)).unwrap();
        let low = make_cylinder(topo, 10.0, 4.5).unwrap();
        transform_solid(topo, low, &Mat4::translation(51.5, 25.5, 0.0)).unwrap();
        let high = make_cylinder(topo, 10.0, 3.5).unwrap();
        transform_solid(topo, high, &Mat4::translation(51.5, 25.5, 8.0)).unwrap();
        let body = remus_operations::compound_ops::fuse_solids(topo, &[block, low, high]).unwrap();
        remus_operations::heal::unify_faces_checked(topo, body).unwrap();
        body
    };
    let mut topo = Topology::new();
    let body = build(&mut topo, 40.0);
    let faces = planar_faces(&topo, body, 0, 61.5);
    let probes = [
        ([55.0, 27.0, 2.0], Inside),
        ([55.0, 27.0, 6.0], Outside),
        ([55.0, 27.0, 10.0], Inside),
        ([45.0, 50.0, 6.0], Inside),
        ([55.0, 50.0, 6.0], Outside),
    ];
    let moved = move_faces(&mut topo, body, &faces, -12.0)
        .unwrap_or_else(|error| panic!("two bosses: move refused: {error}"));
    let mut twin_topo = Topology::new();
    let twin = build(&mut twin_topo, 28.0);
    let volume = remus_operations::measure::solid_volume(&topo, moved, 1e-4).unwrap();
    let twin_volume = remus_operations::measure::solid_volume(&twin_topo, twin, 1e-4).unwrap();
    // As seed 744, with the bosses 8 tall in all.
    let r = 10.0_f64;
    let inside =
        0.5 * std::f64::consts::PI * r * r - 0.5 * (std::f64::consts::PI * r * r - segment(r, 2.0));
    let exact = 28.0 * 71.5 * 14.5 + std::f64::consts::PI * r * r * 8.0 - inside * 8.0;
    assert!(
        (twin_volume - exact).abs() <= 1e-9 * exact,
        "twin volume {twin_volume}, closed form {exact}"
    );
    assert!(
        (volume - exact).abs() <= 1e-9 * exact,
        "volume {volume}, closed form {exact}"
    );
    assert_sound(&topo, moved, &probes, "two bosses");
    assert_sound(&twin_topo, twin, &probes, "two bosses (twin)");
}

/// Review of #2157, finding 2: the seed 744 block with its untouched
/// vertical edge at `(21.5, 97)` split at `z = 7.25` (a vertex the caller
/// placed), its `x_max` face moved in by 12. The rung joins only the
/// straight edges the boolean split, never at a source vertex the move does
/// not touch: the split survives, and the body otherwise matches the
/// unsplit move.
#[test]
fn side_moved_in_keeps_a_split_on_an_untouched_edge() {
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let source = ([21.5, 25.5], [40.0, 71.5, 14.5], [51.5, 25.5], 10.0, 11.5);
    let (min, size, centre, radius, height) = source;
    let mut topo = Topology::new();
    let body = block_with_boss(&mut topo, min, size, centre, radius, height);
    let split = Point3::new(21.5, 97.0, 7.25);
    let target = explorer::solid_edges(&topo, body)
        .unwrap()
        .into_iter()
        .find(|&edge| {
            let data = topo.edge(edge).unwrap();
            let start = topo.vertex(data.start()).unwrap().point();
            let end = topo.vertex(data.end()).unwrap().point();
            matches!(data.curve(), EdgeCurve::Line)
                && [start, end]
                    .iter()
                    .all(|p| (p.x() - 21.5).abs() < 1e-9 && (p.y() - 97.0).abs() < 1e-9)
        })
        .expect("the vertical edge at (21.5, 97)");
    let data = topo.edge(target).unwrap();
    let (start, end) = (data.start(), data.end());
    let middle = topo.add_vertex(Vertex::new(split, 1e-7));
    let first = topo.add_edge(Edge::new(start, middle, EdgeCurve::Line));
    let second = topo.add_edge(Edge::new(middle, end, EdgeCurve::Line));
    for face in explorer::solid_faces(&topo, body).unwrap() {
        let wire_id = topo.face(face).unwrap().outer_wire();
        let old = topo.wire(wire_id).unwrap().clone();
        if !old.edges().iter().any(|edge| edge.edge() == target) {
            continue;
        }
        let mut replacement = Vec::new();
        for edge in old.edges() {
            if edge.edge() != target {
                replacement.push(*edge);
            } else if edge.is_forward() {
                replacement.push(OrientedEdge::new(first, true));
                replacement.push(OrientedEdge::new(second, true));
            } else {
                replacement.push(OrientedEdge::new(second, false));
                replacement.push(OrientedEdge::new(first, false));
            }
        }
        topo.replace_boundary_wire(wire_id, Wire::new(replacement, old.is_closed()).unwrap())
            .unwrap();
    }
    let report = remus_operations::validate::validate_solid(&topo, body).unwrap();
    assert!(report.is_valid(), "split source: {:?}", report.issues);

    let faces = planar_faces(&topo, body, 0, 61.5);
    let moved = move_faces(&mut topo, body, &faces, -12.0)
        .unwrap_or_else(|error| panic!("split source: move refused: {error}"));
    let kept = explorer::solid_vertices(&topo, moved)
        .unwrap()
        .into_iter()
        .any(|vertex| (topo.vertex(vertex).unwrap().point() - split).length() <= 1e-9);
    assert!(
        kept,
        "the caller's split at (21.5, 97, 7.25) survives the move"
    );

    // The same move on the unsplit part: one vertex and one edge fewer, the
    // same volume.
    let mut plain_topo = Topology::new();
    let plain = block_with_boss(&mut plain_topo, min, size, centre, radius, height);
    let plain_faces = planar_faces(&plain_topo, plain, 0, 61.5);
    let plain_moved = move_faces(&mut plain_topo, plain, &plain_faces, -12.0).unwrap();
    let (f, e, v) = explorer::solid_entity_counts(&topo, moved).unwrap();
    let (pf, pe, pv) = explorer::solid_entity_counts(&plain_topo, plain_moved).unwrap();
    assert_eq!(
        (f, e, v),
        (pf, pe + 1, pv + 1),
        "one split more than the plain move"
    );
    let volume = remus_operations::measure::solid_volume(&topo, moved, 1e-4).unwrap();
    let plain_volume =
        remus_operations::measure::solid_volume(&plain_topo, plain_moved, 1e-4).unwrap();
    assert!(
        (volume - plain_volume).abs() <= 1e-9 * plain_volume,
        "volume {volume}, unsplit {plain_volume}"
    );
    assert_sound(
        &topo,
        moved,
        &[([55.0, 27.0, 5.0], Inside), ([55.0, 50.0, 5.0], Outside)],
        "split source",
    );
}
