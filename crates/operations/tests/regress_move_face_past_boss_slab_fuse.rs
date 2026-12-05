//! Regression: block faces moved outward past a boss wall through the plain
//! `push_pull::move_faces`, built by the move's verify-after boolean rung
//! (`push_pull/move_boolean.rs`), which fuses the slab the move fills.
//!
//! The topology-preserving move refuses these `unproven` ("support-surface
//! intersection produced 1 records and 0 replacement edges"). Two causes
//! kept the rung from building them, each fixed here:
//!
//! - the slab fuse failed its exact-only gate: the face splitter's chart
//!   rescues refused straight sections (a plane cut along a line, a cylinder
//!   wall along a ruling) and a plain partial-turn wall, so a split the
//!   established path got wrong had no certified partition (seeds 592 and
//!   280, rung 5);
//! - the rung declined any blend beside a face the move extends. A blend is
//!   now kept when its recognized group is clear of the slab: every sharp
//!   edge it stands for misses the closed slab, and every member face's box
//!   does too (seed 28, rung 4: an R1 round on the far top edge). A round
//!   along an edge the move extends still declines, since a fresh part
//!   rounds that edge over its new length (seed 756, rung 4).
//!
//! Each built result is checked against its closed-form volume and the twin
//! built fresh at the moved extents, with strict validation, a watertight
//! mesh and ray-cast probes in the slab and past it. Cases from the
//! edit-qualify generator, at its placements.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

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
use remus_topology::image::{ArenaImage, TopologyImage};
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

/// The straight edges of `solid` lying on the line `axis = level`, `z = top`
/// (`axis` 0 for x, 1 for y): a block top edge the generator rounds.
fn top_edges(topo: &Topology, solid: SolidId, axis: usize, level: f64, top: f64) -> Vec<EdgeId> {
    let edges: Vec<EdgeId> = explorer::solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let data = topo.edge(edge).unwrap();
            if !matches!(data.curve(), EdgeCurve::Line) {
                return false;
            }
            let a = topo.vertex(data.start()).unwrap().point();
            let b = topo.vertex(data.end()).unwrap().point();
            [a, b].iter().all(|p| {
                let on = [p.x(), p.y()][axis];
                (on - level).abs() < 1e-9 && (p.z() - top).abs() < 1e-9
            })
        })
        .collect();
    assert!(!edges.is_empty(), "a top edge on axis {axis} = {level}");
    edges
}

/// `solid` rounded along `edges` by the generator's route.
fn round(topo: &mut Topology, solid: SolidId, edges: &[EdgeId], radius: f64) -> SolidId {
    let edges = remus_operations::query::filter_filletable_edges(topo, solid, edges).unwrap();
    remus_operations::blend_ops::fillet_cascade(topo, solid, &edges, radius)
        .unwrap()
        .solid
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

/// The area of the part of a disc of radius `r` beyond a chord `d` from its
/// centre (`0 ≤ d ≤ r`).
fn segment(r: f64, d: f64) -> f64 {
    r * r * (d / r).acos() - d * (r * r - d * d).sqrt()
}

/// `moved` has volume `expected`, matches `twin`'s volume, and both are sound
/// with `probes` as given.
fn assert_matches(
    (topo, moved): (&Topology, SolidId),
    (twin_topo, twin): (&Topology, SolidId),
    expected: f64,
    probes: &[([f64; 3], PointClassification)],
    label: &str,
) {
    let volume = remus_operations::measure::solid_volume(topo, moved, 1e-4).unwrap();
    let twin_volume = remus_operations::measure::solid_volume(twin_topo, twin, 1e-4).unwrap();
    assert!(
        (volume - expected).abs() <= 1e-9 * expected,
        "{label}: volume {volume}, closed form {expected}"
    );
    assert!(
        (volume - twin_volume).abs() <= 1e-9 * expected,
        "{label}: volume {volume}, twin {twin_volume}"
    );
    assert_sound(topo, moved, probes, label);
    assert_sound(twin_topo, twin, probes, &format!("{label} (twin)"));
}

/// Seed 592, rung 5: the block x[-30.5, 21] y[-11, 58] z[0, 32] with a boss
/// r6.5 at (21, -8.5), 14 tall, standing over the `y_min` side on the
/// `x_max` face. Moving `x_max` by 15.5 to 36.5 takes the boss's wall into
/// the block but for the segment below `y = -11`: the slab fuse cuts the
/// boss cap and wall along straight sections, which the plane and cylinder
/// charts now place.
#[test]
fn block_side_swallows_a_boss_but_its_overhang() {
    let (centre, r, h) = ([21.0, -8.5], 6.5, 14.0);
    let mut topo = Topology::new();
    let body = block_with_boss(&mut topo, [-30.5, -11.0], [51.5, 69.0, 32.0], centre, r, h);
    let faces = side_faces(&topo, body, 0, 21.0);
    let moved = move_faces(&mut topo, body, &faces, 15.5)
        .unwrap_or_else(|error| panic!("move refused: {error}"));

    let mut twin_topo = Topology::new();
    let twin = block_with_boss(
        &mut twin_topo,
        [-30.5, -11.0],
        [67.0, 69.0, 32.0],
        centre,
        r,
        h,
    );

    let expected = 67.0 * 69.0 * 32.0 + segment(r, 2.5) * h;
    let probes = [
        ([30.0, 0.0, 20.0], Inside),
        ([36.0, 57.0, 31.0], Inside),
        ([21.0, -14.0, 7.0], Inside),
        ([21.0, -14.0, 15.0], Outside),
        ([37.0, 0.0, 10.0], Outside),
        ([30.0, -12.0, 10.0], Outside),
    ];
    assert_matches(
        (&topo, moved),
        (&twin_topo, twin),
        expected,
        &probes,
        "seed 592",
    );
}

/// Seed 280, rung 5: the block x[17.5, 71] y[-34.5, 16.5] z[0, 30] with a
/// boss r4.5 at (73.75, -36), as tall as the block, standing over its
/// `x_max` and `y_min` corner. Moving `y_min` by 15.25 to -49.75 takes the
/// boss in but for the part past `x = 71`: the fuse splits the boss wall
/// along two rulings into a partial-turn wall, which the trimmed-cylinder
/// chart now partitions.
#[test]
fn block_side_passes_a_corner_boss_standing_out_of_its_far_side() {
    let (centre, r, h) = ([73.75, -36.0], 4.5, 30.0);
    let mut topo = Topology::new();
    let body = block_with_boss(&mut topo, [17.5, -34.5], [53.5, 51.0, 30.0], centre, r, h);
    let faces = side_faces(&topo, body, 1, -34.5);
    let moved = move_faces(&mut topo, body, &faces, 15.25)
        .unwrap_or_else(|error| panic!("move refused: {error}"));

    let mut twin_topo = Topology::new();
    let twin = block_with_boss(
        &mut twin_topo,
        [17.5, -49.75],
        [53.5, 66.25, 30.0],
        centre,
        r,
        h,
    );

    let expected = 53.5 * 66.25 * 30.0 + (PI * r * r - segment(r, 2.75)) * h;
    let probes = [
        ([40.0, -45.0, 15.0], Inside),
        ([18.0, -49.0, 29.0], Inside),
        ([75.0, -36.0, 15.0], Inside),
        ([72.0, -45.0, 15.0], Outside),
        ([40.0, -50.5, 15.0], Outside),
        ([75.0, -36.0, 30.5], Outside),
    ];
    assert_matches(
        (&topo, moved),
        (&twin_topo, twin),
        expected,
        &probes,
        "seed 280",
    );
}

/// Seed 28, rung 4: the block x[21.5, 91.5] y[-11.5, 32.5] z[0, 20.5] with a
/// boss r4.5 at (92, 32.5) as tall as it, the block's top `x_min` edge
/// rounded R1. Moving `x_max` by 7 to 98.5 swallows the boss but for the
/// half standing past `y_max`. The round is 70 from the slab, so the rung
/// keeps it: the result is the box with the half disc, less the round's
/// prismatic slab, `(1 - π/4) R²` over the 44 long edge.
#[test]
fn block_side_moves_past_a_boss_with_a_round_far_from_the_slab() {
    let (centre, r, h) = ([92.0, 32.5], 4.5, 20.5);
    let mut topo = Topology::new();
    let body = block_with_boss(&mut topo, [21.5, -11.5], [70.0, 44.0, 20.5], centre, r, h);
    let edges = top_edges(&topo, body, 0, 21.5, 20.5);
    let rounded = round(&mut topo, body, &edges, 1.0);
    let faces = side_faces(&topo, rounded, 0, 91.5);
    let moved = move_faces(&mut topo, rounded, &faces, 7.0)
        .unwrap_or_else(|error| panic!("move refused: {error}"));

    let mut twin_topo = Topology::new();
    let twin_body = block_with_boss(
        &mut twin_topo,
        [21.5, -11.5],
        [77.0, 44.0, 20.5],
        centre,
        r,
        h,
    );
    let twin_edges = top_edges(&twin_topo, twin_body, 0, 21.5, 20.5);
    let twin = round(&mut twin_topo, twin_body, &twin_edges, 1.0);

    let expected = 77.0 * 44.0 * 20.5 + PI * r * r / 2.0 * h - (1.0 - PI / 4.0) * 44.0;
    let probes = [
        ([95.0, 0.0, 10.0], Inside),
        ([92.0, 35.0, 10.0], Inside),
        ([98.0, 32.0, 20.0], Inside),
        ([21.6, 0.0, 20.4], Outside),
        ([99.0, 0.0, 10.0], Outside),
        ([97.5, 34.0, 10.0], Outside),
    ];
    assert_matches(
        (&topo, moved),
        (&twin_topo, twin),
        expected,
        &probes,
        "seed 28",
    );
}

/// Every slot of every arena in `before` is byte for byte the same in
/// `after`, item and liveness alike, and so are the attributes and the
/// journal: a refusal may only retire slots it allocated past them.
fn assert_slots_kept(before: &TopologyImage, after: &TopologyImage) {
    fn kept<T: std::fmt::Debug>(name: &str, before: &ArenaImage<T>, after: &ArenaImage<T>) {
        assert!(
            after.items.len() >= before.items.len(),
            "{name}: slots were removed"
        );
        assert_eq!(
            after.live.len(),
            after.items.len(),
            "{name}: liveness per slot"
        );
        for (slot, (was, is)) in before.items.iter().zip(&after.items).enumerate() {
            assert_eq!(
                format!("{was:?}"),
                format!("{is:?}"),
                "{name} slot {slot} changed"
            );
            assert_eq!(
                before.live[slot], after.live[slot],
                "{name} slot {slot} liveness changed"
            );
        }
    }
    kept("vertex", &before.vertices, &after.vertices);
    kept("edge", &before.edges, &after.edges);
    kept("wire", &before.wires, &after.wires);
    kept("face", &before.faces, &after.faces);
    kept("shell", &before.shells, &after.shells);
    kept("solid", &before.solids, &after.solids);
    kept("compound", &before.compounds, &after.compounds);
    kept("compsolid", &before.compsolids, &after.compsolids);
    kept("loop", &before.loops, &after.loops);
    kept("coedge", &before.coedges, &after.coedges);
    assert_eq!(
        format!("{:?}", before.solid_attributes),
        format!("{:?}", after.solid_attributes)
    );
    assert_eq!(
        format!("{:?}", before.face_attributes),
        format!("{:?}", after.face_attributes)
    );
    assert_eq!(
        format!("{:?}", before.journal),
        format!("{:?}", after.journal)
    );
}

/// Seed 756, rung 4: the block x[-14, 59.5] y[35.5, 104.5] z[0, 32] with a
/// boss r4.5 at (60.5, 33.75), 18.5 tall, the block's top `y_min` edge
/// rounded R3. Moving `x_max` by 7.25 extends that edge, which a fresh part
/// rounds over its new length; the slab fuse would leave it sharp, so the
/// rung declines and the rebuild's refusal stands. The live source is
/// unchanged, and the whole arena image matches the one the rebuild's own
/// refusal leaves (its rollback retires the slots it allocated).
#[test]
fn move_extending_a_rounded_edge_is_declined() {
    let mut topo = Topology::new();
    let body = block_with_boss(
        &mut topo,
        [-14.0, 35.5],
        [73.5, 69.0, 32.0],
        [60.5, 33.75],
        4.5,
        18.5,
    );
    let edges = top_edges(&topo, body, 1, 35.5, 32.0);
    let rounded = round(&mut topo, body, &edges, 3.0);
    let faces = side_faces(&topo, rounded, 0, 59.5);
    let counts = explorer::solid_entity_counts(&topo, rounded).unwrap();
    let all_faces = explorer::solid_faces(&topo, rounded).unwrap();
    let volume = remus_operations::measure::solid_volume(&topo, rounded, 1e-4).unwrap();
    // The topology-preserving rebuild alone, on a copy: its rollback retires
    // the slots it allocated (never reused), and the declined rung must
    // leave the arena exactly as that refusal does.
    let mut plain = topo.clone();
    let plain_error =
        remus_operations::push_pull::move_faces_with_evolution(&mut plain, rounded, &faces, 7.25)
            .expect_err("the rebuild refuses");
    let before = topo.to_image();

    let error = move_faces(&mut topo, rounded, &faces, 7.25)
        .expect_err("the move extending the round is declined");
    let message = error.to_string();
    assert!(
        message.contains("support-surface intersection produced"),
        "the rebuild's refusal stands: {message}"
    );
    assert_eq!(
        message,
        plain_error.to_string(),
        "the refusal is the rebuild's"
    );
    assert_eq!(
        format!("{:?}", topo.to_image()),
        format!("{:?}", plain.to_image()),
        "every slot, attribute and journal entry is as the rebuild's refusal leaves it"
    );
    assert_slots_kept(&before, &topo.to_image());
    assert_eq!(
        explorer::solid_entity_counts(&topo, rounded).unwrap(),
        counts
    );
    assert_eq!(explorer::solid_faces(&topo, rounded).unwrap(), all_faces);
    assert_eq!(
        remus_operations::measure::solid_volume(&topo, rounded, 1e-4)
            .unwrap()
            .to_bits(),
        volume.to_bits(),
        "the source is unchanged"
    );
}
