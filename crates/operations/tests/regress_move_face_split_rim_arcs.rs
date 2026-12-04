//! Regression: block faces moved, and boss walls resized, past the vertex
//! that splits the boss's rim circle into two arcs.
//!
//! Fusing a block with a boss standing over one of its sides splits the
//! boss's foot circle (and, for a boss no taller than the block, its top
//! circle) where the block's side meets it: one circle, two arcs, joined at a
//! vertex the block's side no longer reaches once it moves inward, or the
//! wall shrinks. The topology-preserving rebuild keeps every edge, so the arc
//! whose fixed end is that vertex has no trim on the moved geometry, and the
//! edit refused `unproven` ("rebuilt analytic edge lost its source trim
//! branch"). The edit-qualify generator counted 131 `move_face` and 9
//! `boss_radius` such gaps on the block-and-corner-boss family.
//!
//! The move now joins the two arcs into one on a private copy (the same
//! circle up to rounding, contiguous parameters, under a full turn) and, when
//! the slide also passes the wall's seam foot, re-cuts the seam clear of it
//! first; then runs the same rebuild (`push_pull/arc_merge.rs`). Each result
//! matches a twin built fresh at the edited extents: the same faces, the
//! same volume, strict validation, a watertight mesh and ray-cast probes. A
//! move that changes the topology (a side brought tangent to the boss)
//! still refuses with the same message, the source unchanged.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::journal_ops::{move_faces_journaled, resize_cylindrical_face_journaled};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::{move_faces, resize_cylindrical_face};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::journal::EntityKind;
use remus_topology::naming::{PersistentRef, Resolution, resolve};
use remus_topology::solid::SolidId;

use PointClassification::{Inside, Outside};

/// A block, its corner at `min`, and a boss on the block's bottom plane,
/// fused and unified the way the generator builds them.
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

/// The planar faces of `solid` on `axis = level` (`axis` 0 for x, 1 for y).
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

/// The boss wall: the one cylinder face of `solid`.
fn boss_wall(topo: &Topology, solid: SolidId) -> FaceId {
    let walls: Vec<FaceId> = explorer::solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
        .collect();
    assert_eq!(walls.len(), 1, "one boss wall");
    walls[0]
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

/// The edited body matches `twin`: the same face count and volume, both
/// sound, with `probes` as given.
fn assert_matches_twin(
    (topo, edited): (&Topology, SolidId),
    (twin_topo, twin): (&Topology, SolidId),
    probes: &[([f64; 3], PointClassification)],
    label: &str,
) {
    let (faces, _, _) = explorer::solid_entity_counts(topo, edited).unwrap();
    let (twin_faces, _, _) = explorer::solid_entity_counts(twin_topo, twin).unwrap();
    assert_eq!(faces, twin_faces, "{label}: face count against the twin");
    let volume = remus_operations::measure::solid_volume(topo, edited, 1e-4).unwrap();
    let twin_volume = remus_operations::measure::solid_volume(twin_topo, twin, 1e-4).unwrap();
    assert!(
        (volume - twin_volume).abs() <= 1e-9 * twin_volume,
        "{label}: volume {volume}, twin {twin_volume}"
    );
    assert_sound(topo, edited, probes, label);
    assert_sound(twin_topo, twin, probes, &format!("{label} (twin)"));
}

/// The block's face on `axis = level` moved by `distance` matches the twin
/// with the block at `twin` extents.
fn move_case(
    (min, size, centre, radius, height): ([f64; 2], [f64; 3], [f64; 2], f64, f64),
    (axis, level, distance): (usize, f64, f64),
    (twin_min, twin_size): ([f64; 2], [f64; 3]),
    probes: &[([f64; 3], PointClassification)],
    label: &str,
) {
    let mut topo = Topology::new();
    let body = block_with_boss(&mut topo, min, size, centre, radius, height);
    let faces = side_faces(&topo, body, axis, level);
    let moved = move_faces(&mut topo, body, &faces, distance)
        .unwrap_or_else(|error| panic!("{label}: move refused: {error}"));
    let mut twin_topo = Topology::new();
    let twin = block_with_boss(&mut twin_topo, twin_min, twin_size, centre, radius, height);
    assert_matches_twin((&topo, moved), (&twin_topo, twin), probes, label);
}

/// Seed 25, rung 1: the block's `y_max` face at 106 moves by −7.25 under a
/// boss (r9.25 at (8.5, 100.5), taller than the block) standing over its
/// `x_min` side. The block's `x_min` side slides along the boss wall past
/// the foot vertex that split the rim and past the wall's seam foot.
#[test]
fn block_side_slides_past_a_split_foot_rim() {
    move_case(
        ([11.5, 34.5], [38.0, 71.5, 23.0], [8.5, 100.5], 9.25, 36.5),
        (1, 106.0, -7.25),
        ([11.5, 34.5], [38.0, 64.25, 23.0]),
        &[
            ([30.0, 98.0, 12.0], Inside),
            ([8.5, 100.5, 30.0], Inside),
            ([14.0, 105.0, 12.0], Inside),
            ([30.0, 100.0, 12.0], Outside),
            ([30.0, 98.0, 24.0], Outside),
        ],
        "seed 25",
    );
}

/// Seed 719, rung 0: the block's `x_max` face at 85.5 moves by −20.25 through
/// a boss (r22 at (85.5, 46.5), taller than the block) centred on that side.
#[test]
fn block_side_moves_in_through_a_boss_centred_on_it() {
    move_case(
        ([18.0, -26.5], [67.5, 73.0, 19.5], [85.5, 46.5], 22.0, 33.0),
        (0, 85.5, -20.25),
        ([18.0, -26.5], [47.25, 73.0, 19.5]),
        &[
            ([60.0, 0.0, 10.0], Inside),
            ([85.5, 46.5, 30.0], Inside),
            ([100.0, 46.5, 10.0], Inside),
            ([70.0, 0.0, 10.0], Outside),
            ([60.0, 0.0, 20.0], Outside),
        ],
        "seed 719 in",
    );
}

/// Seed 719, rung 5: the same face moved out by 20.25, past the boss axis.
#[test]
fn block_side_moves_out_through_a_boss_centred_on_it() {
    move_case(
        ([18.0, -26.5], [67.5, 73.0, 19.5], [85.5, 46.5], 22.0, 33.0),
        (0, 85.5, 20.25),
        ([18.0, -26.5], [87.75, 73.0, 19.5]),
        &[
            ([100.0, 0.0, 10.0], Inside),
            ([85.5, 46.5, 30.0], Inside),
            ([105.5, -20.0, 10.0], Inside),
            ([106.0, -20.0, 10.0], Outside),
            ([100.0, 0.0, 20.0], Outside),
        ],
        "seed 719 out",
    );
}

/// The boss wall of the generator's body resized to `radius` matches the
/// body built fresh with that radius.
fn resize_case(
    (min, size, centre, radius, height): ([f64; 2], [f64; 3], [f64; 2], f64, f64),
    new_radius: f64,
    probes: &[([f64; 3], PointClassification)],
    label: &str,
) {
    let mut topo = Topology::new();
    let body = block_with_boss(&mut topo, min, size, centre, radius, height);
    let wall = boss_wall(&topo, body);
    let resized = resize_cylindrical_face(&mut topo, body, wall, new_radius)
        .unwrap_or_else(|error| panic!("{label}: resize refused: {error}"));
    let mut twin_topo = Topology::new();
    let twin = block_with_boss(&mut twin_topo, min, size, centre, new_radius, height);
    assert_matches_twin((&topo, resized), (&twin_topo, twin), probes, label);
}

/// Seed 139, rung 0: a boss r6.25 at (20.5, 49.25), standing over the
/// block's `x_max` and `y_max` corner, shrunk to 3.75.
#[test]
fn corner_boss_shrinks_past_its_split_rims() {
    resize_case(
        ([-27.5, 16.5], [45.5, 30.0, 19.5], [20.5, 49.25], 6.25, 35.5),
        3.75,
        &[
            ([20.5, 49.25, 30.0], Inside),
            ([10.0, 30.0, 10.0], Inside),
            ([20.5, 49.25 + 4.0, 30.0], Outside),
            ([20.5 + 4.0, 49.25, 10.0], Outside),
        ],
        "seed 139",
    );
}

/// Seed 738, rung 0: a boss r10.5 at (23.75, 48.75) over the block's
/// `x_max` and `y_max` corner, shrunk to 6.25.
#[test]
fn corner_boss_shrinks_well_past_its_split_rims() {
    resize_case(
        (
            [-17.5, -21.5],
            [38.0, 65.0, 30.5],
            [23.75, 48.75],
            10.5,
            50.0,
        ),
        6.25,
        &[
            ([23.75, 48.75, 45.0], Inside),
            ([0.0, 0.0, 15.0], Inside),
            ([23.75, 48.75 + 7.0, 45.0], Outside),
            ([23.75 + 7.0, 48.75, 15.0], Outside),
        ],
        "seed 738",
    );
}

/// Seed 206, rung 1: the block's `y_min` face at −34 moves by −3.25 to
/// −37.25, tangent to a boss (r4.25 at (−29.75, −33)): the boss's foot no
/// longer crosses the side, a topology change the rebuild does not make.
/// The refusal is the one before the arc join, and the source is unchanged.
#[test]
fn side_brought_tangent_to_the_boss_still_refuses() {
    let mut topo = Topology::new();
    let body = block_with_boss(
        &mut topo,
        [-34.0, -34.0],
        [44.5, 31.5, 22.5],
        [-29.75, -33.0],
        4.25,
        40.0,
    );
    let faces = side_faces(&topo, body, 1, -34.0);
    let all_faces = explorer::solid_faces(&topo, body).unwrap();
    let counts = explorer::solid_entity_counts(&topo, body).unwrap();
    let volume = remus_operations::measure::solid_volume(&topo, body, 1e-4).unwrap();

    let error = move_faces(&mut topo, body, &faces, -3.25).expect_err("the tangent move refuses");
    assert!(
        error
            .to_string()
            .contains("rebuilt analytic edge lost its source trim branch"),
        "the rebuild's refusal stands: {error}"
    );
    assert_eq!(
        error.refusal_kind(),
        remus_operations::RefusalKind::Unproven
    );
    assert_eq!(explorer::solid_faces(&topo, body).unwrap(), all_faces);
    assert_eq!(explorer::solid_entity_counts(&topo, body).unwrap(), counts);
    assert_eq!(
        remus_operations::measure::solid_volume(&topo, body, 1e-4)
            .unwrap()
            .to_bits(),
        volume.to_bits(),
        "the source is unchanged"
    );
}

/// The rim arcs of `solid` on the circle of `radius` about the vertical axis
/// through `centre`: its non-closed circle edges there.
fn rim_arcs(topo: &Topology, solid: SolidId, centre: [f64; 2], radius: f64) -> Vec<EdgeId> {
    explorer::solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let data = topo.edge(edge).unwrap();
            let EdgeCurve::Circle(circle) = data.curve() else {
                return false;
            };
            let c = circle.center();
            !data.is_closed()
                && (circle.radius() - radius).abs() < 1e-9
                && (c.x() - centre[0]).abs() < 1e-9
                && (c.y() - centre[1]).abs() < 1e-9
        })
        .collect()
}

/// Review of #2144: the journaled resize of seed 139's boss (r6.25 shrunk to
/// 3.75) joins the split rim arcs before it rebuilds; both source arcs'
/// history goes to the joined edge, so a persistent reference to either
/// still resolves, to a rim arc of the resized wall. A journaled move of the
/// block's far `x_min` side, away from the boss, records the references.
#[test]
fn journaled_resize_keeps_references_to_both_joined_arcs() {
    let centre = [20.5, 49.25];
    let mut topo = Topology::new();
    let body = block_with_boss(
        &mut topo,
        [-27.5, 16.5],
        [45.5, 30.0, 19.5],
        centre,
        6.25,
        35.5,
    );
    let x_min = side_faces(&topo, body, 0, -27.5);
    let anchor = move_faces_journaled(&mut topo, body, &x_min, 1.0).unwrap();
    let arcs = rim_arcs(&topo, anchor.solid, centre, 6.25);
    assert!(arcs.len() >= 2, "the boss's split rims: {arcs:?}");
    let references: Vec<(EdgeId, PersistentRef)> = arcs
        .iter()
        .map(|&arc| {
            let reference = (0..usize::MAX)
                .map(|index| PersistentRef::operation_output(anchor.op, EntityKind::Edge, index))
                .take_while(|reference| {
                    !matches!(resolve(&topo, reference), Resolution::NoMatch { .. })
                })
                .find(|reference| {
                    matches!(resolve(&topo, reference), Resolution::Bound { entity, .. }
                        if entity.index == arc.index())
                })
                .expect("the move records the arc");
            (arc, reference)
        })
        .collect();

    let wall = boss_wall(&topo, anchor.solid);
    let resized = resize_cylindrical_face_journaled(&mut topo, anchor.solid, wall, 3.75).unwrap();
    let resized_arcs = rim_arcs(&topo, resized.solid, centre, 3.75);
    assert!(
        resized_arcs.len() < arcs.len(),
        "some arcs were joined: {} -> {}",
        arcs.len(),
        resized_arcs.len()
    );
    let mut images = Vec::new();
    for (arc, reference) in &references {
        match resolve(&topo, reference) {
            Resolution::Bound { entity, .. } => {
                let image = topo.edge_id_from_index(entity.index).unwrap();
                assert!(
                    resized_arcs.contains(&image),
                    "arc {arc:?} resolves to {image:?}, not a rim arc of the resized wall"
                );
                images.push(image);
            }
            other => panic!("the reference to rim arc {arc:?}: {other:?}"),
        }
    }
    let distinct: std::collections::BTreeSet<usize> =
        images.iter().map(|edge| edge.index()).collect();
    assert!(
        distinct.len() < images.len(),
        "two source arcs resolve to the joined edge"
    );
}
