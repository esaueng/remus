//! Regression: a block face moved along a boss whose foot ring is rounded.
//!
//! The topology-preserving planar move reads planes, cylinders and axial
//! cones beside the moved face. A boss's foot round (a torus on the block
//! top, ending on the block side the move slides along) is neither, so the
//! move refused as `unsupported_neighbor`, though a part built fresh with
//! the face at its new place has a result. The edit-qualify generator
//! counted 143 such gaps on the block-and-corner-boss family (foot rounds,
//! foot chamfers and walked seam rounds). The blend-aware move did not reach
//! them: it reads only bands the moved face seeds.
//!
//! The refusal now goes on to the blend group of the neighbour it names
//! (`blend_cluster::move_faces_through_neighbor_group`): recognized from that
//! blend face, removed to the sharp body, the selected faces moved exactly
//! there, and the group re-filleted at its recorded radii. Each result
//! matches a twin built fresh (block at the moved extents, fused with the
//! boss, rounded by the same fillet): the same faces by surface type, the
//! same volume, strict validation, a watertight mesh and ray-cast probes. A
//! foot ring chamfered instead (a filling bevel, which recognition does not
//! read as a group) still refuses as before, the source unchanged.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeMap;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::journal_ops::move_faces_journaled;
use remus_operations::prepared_move::PreparedFaceMove;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::move_faces;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::journal::{EntityKind, OpId};
use remus_topology::naming::{PersistentRef, Resolution, resolve};
use remus_topology::solid::SolidId;

use PointClassification::{Inside, Outside};

/// The generator's block-and-boss body: block corner `min`, boss at `centre`.
#[derive(Clone, Copy)]
struct Part {
    min: [f64; 2],
    size: [f64; 3],
    centre: [f64; 2],
    radius: f64,
    height: f64,
}

/// What the generator rounds or bevels before the edit.
#[derive(Clone, Copy)]
enum Feature {
    /// Round the boss's foot ring (its circle on the block top).
    FootRound(f64),
    /// Bevel the boss's foot ring by an equal-distance chamfer.
    FootChamfer(f64),
}

/// The block and boss, fused and unified, with `feature` applied to the
/// boss's foot ring the way the generator applies it.
fn build(topo: &mut Topology, part: Part, feature: Feature) -> SolidId {
    let block = make_box(topo, part.size[0], part.size[1], part.size[2]).unwrap();
    transform_solid(
        topo,
        block,
        &Mat4::translation(part.min[0], part.min[1], 0.0),
    )
    .unwrap();
    let boss = make_cylinder(topo, part.radius, part.height).unwrap();
    transform_solid(
        topo,
        boss,
        &Mat4::translation(part.centre[0], part.centre[1], 0.0),
    )
    .unwrap();
    let body = remus_operations::compound_ops::fuse_solids(topo, &[block, boss]).unwrap();
    remus_operations::heal::unify_faces_checked(topo, body).unwrap();
    let near = |a: f64, b: f64| (a - b).abs() <= 1e-6;
    let edges: Vec<EdgeId> = explorer::solid_edges(topo, body)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let data = topo.edge(edge).unwrap();
            let EdgeCurve::Circle(circle) = data.curve() else {
                return false;
            };
            let c = circle.center();
            near(circle.radius(), part.radius)
                && near(c.x(), part.centre[0])
                && near(c.y(), part.centre[1])
                && near(c.z(), part.size[2])
        })
        .collect();
    assert!(!edges.is_empty(), "the foot ring's edges");
    match feature {
        Feature::FootRound(radius) => {
            let edges =
                remus_operations::query::filter_filletable_edges(topo, body, &edges).unwrap();
            remus_operations::blend_ops::fillet_cascade(topo, body, &edges, radius)
                .unwrap()
                .solid
        }
        Feature::FootChamfer(distance) => {
            remus_operations::blend_ops::chamfer_v2(topo, body, &edges, distance, distance)
                .unwrap()
                .solid
        }
    }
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

/// The faces of `solid` counted by surface type.
fn census(topo: &Topology, solid: SolidId) -> BTreeMap<&'static str, usize> {
    let mut census = BTreeMap::new();
    for face in explorer::solid_faces(topo, solid).unwrap() {
        *census
            .entry(topo.face(face).unwrap().surface().type_tag())
            .or_default() += 1;
    }
    census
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

/// The block face on `axis = level` of `part` with `feature`, moved by
/// `distance`, matches the twin built with the block at `twin`'s extents.
fn move_case(
    part: Part,
    feature: Feature,
    (axis, level, distance): (usize, f64, f64),
    twin: Part,
    probes: &[([f64; 3], PointClassification)],
    label: &str,
) {
    let mut topo = Topology::new();
    let body = build(&mut topo, part, feature);
    let faces = side_faces(&topo, body, axis, level);
    let moved = move_faces(&mut topo, body, &faces, distance)
        .unwrap_or_else(|error| panic!("{label}: move refused: {error}"));
    let mut twin_topo = Topology::new();
    let twin = build(&mut twin_topo, twin, feature);
    assert_eq!(
        census(&topo, moved),
        census(&twin_topo, twin),
        "{label}: face census against the twin"
    );
    let volume = remus_operations::measure::solid_volume(&topo, moved, 1e-4).unwrap();
    let twin_volume = remus_operations::measure::solid_volume(&twin_topo, twin, 1e-4).unwrap();
    assert!(
        (volume - twin_volume).abs() <= 1e-9 * twin_volume,
        "{label}: volume {volume}, twin {twin_volume}"
    );
    assert_sound(&topo, moved, probes, label);
    assert_sound(&twin_topo, twin, probes, &format!("{label} (twin)"));
}

/// Seed 137: a boss r7 at the block's `(x_min, y_min)` corner, taller than
/// the block, its foot ring rounded R1.5.
const SEED_137: Part = Part {
    min: [-7.5, 29.5],
    size: [53.5, 34.0, 17.0],
    centre: [-7.5, 29.5],
    radius: 7.0,
    height: 25.0,
};

/// Seed 137, rung 1: `x_min` moved in by 5.25, the boss still over it.
#[test]
fn block_side_moves_in_beside_a_rounded_foot_ring() {
    move_case(
        SEED_137,
        Feature::FootRound(1.5),
        (0, -7.5, -5.25),
        Part {
            min: [-2.25, 29.5],
            size: [48.25, 34.0, 17.0],
            ..SEED_137
        },
        &[
            ([0.0, 40.0, 10.0], Inside),
            ([-7.5, 29.5, 22.0], Inside),
            ([-3.0, 40.0, 10.0], Outside),
            ([0.0, 40.0, 18.0], Outside),
        ],
        "seed 137 in",
    );
}

/// Seed 137, rung 4: `x_min` moved out by 5.25, past the boss axis.
#[test]
fn block_side_moves_out_beside_a_rounded_foot_ring() {
    move_case(
        SEED_137,
        Feature::FootRound(1.5),
        (0, -7.5, 5.25),
        Part {
            min: [-12.75, 29.5],
            size: [58.75, 34.0, 17.0],
            ..SEED_137
        },
        &[
            ([-12.0, 40.0, 10.0], Inside),
            ([-7.5, 29.5, 22.0], Inside),
            ([-13.0, 40.0, 10.0], Outside),
            ([-12.0, 40.0, 18.0], Outside),
        ],
        "seed 137 out",
    );
}

/// Seed 866, rung 1: a boss r21 centred on the block's `y_min` side (its
/// foot ring rounded R1), the side moved in by 7.75.
#[test]
fn block_side_moves_in_through_a_boss_with_a_rounded_foot() {
    let part = Part {
        min: [-10.5, 36.5],
        size: [76.0, 77.5, 30.0],
        centre: [-18.25, 36.5],
        radius: 21.0,
        height: 39.0,
    };
    move_case(
        part,
        Feature::FootRound(1.0),
        (1, 36.5, -7.75),
        Part {
            min: [-10.5, 44.25],
            size: [76.0, 69.75, 30.0],
            ..part
        },
        &[
            ([30.0, 50.0, 15.0], Inside),
            ([-18.25, 36.5, 35.0], Inside),
            ([30.0, 43.0, 15.0], Outside),
            ([30.0, 50.0, 31.0], Outside),
        ],
        "seed 866",
    );
}

/// Seed 112's body with only its foot ring chamfered 1.5: the chamfer is a
/// filling bevel along a concave edge, which blend recognition does not read
/// as a group. The move keeps its refusal and leaves the source unchanged.
#[test]
fn move_beside_a_chamfered_foot_ring_still_refuses() {
    let part = Part {
        min: [-0.5, 5.5],
        size: [71.5, 67.0, 34.5],
        centre: [8.0, 12.25],
        radius: 14.25,
        height: 54.5,
    };
    let mut topo = Topology::new();
    let body = build(&mut topo, part, Feature::FootChamfer(1.5));
    let faces = side_faces(&topo, body, 0, -0.5);
    let all_faces = explorer::solid_faces(&topo, body).unwrap();
    let counts = explorer::solid_entity_counts(&topo, body).unwrap();
    let volume = remus_operations::measure::solid_volume(&topo, body, 1e-4).unwrap();
    let error = move_faces(&mut topo, body, &faces, -7.25).expect_err("the move refuses");
    let message = error.to_string();
    assert!(
        message.contains("(cone): face is adjacent to selected move boundary edge"),
        "the unsupported-neighbour refusal stands: {message}"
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

/// Review of #2144: a prepared move (plain and journaled) of seed 137's
/// `x_min` side builds what the unprepared move builds, through the same
/// neighbour-group fallback: the same face census, entity counts and volume
/// bit for bit, both sound.
#[test]
fn prepared_moves_beside_a_rounded_foot_ring_match_the_unprepared_move() {
    let distance = -5.25;
    let build_and_select = |topo: &mut Topology| {
        let body = build(topo, SEED_137, Feature::FootRound(1.5));
        let faces = side_faces(topo, body, 0, -7.5);
        (body, faces)
    };
    let mut topo = Topology::new();
    let (body, faces) = build_and_select(&mut topo);
    let plain = move_faces(&mut topo, body, &faces, distance).unwrap();
    let plain_journaled = {
        let mut topo = Topology::new();
        let (body, faces) = build_and_select(&mut topo);
        let moved = move_faces_journaled(&mut topo, body, &faces, distance).unwrap();
        (topo, moved.solid)
    };

    let mut prepared_topo = Topology::new();
    let (body, faces) = build_and_select(&mut prepared_topo);
    let mut prepared = PreparedFaceMove::prepare(&prepared_topo, body, &faces).unwrap();
    let prepared_solid = prepared
        .move_faces(&mut prepared_topo, distance)
        .unwrap_or_else(|error| panic!("prepared move refused: {error}"))
        .solid;
    let mut journaled_topo = Topology::new();
    let (body, faces) = build_and_select(&mut journaled_topo);
    let mut journaled = PreparedFaceMove::prepare(&journaled_topo, body, &faces).unwrap();
    let journaled_solid = journaled
        .move_faces_journaled(&mut journaled_topo, distance)
        .unwrap_or_else(|error| panic!("prepared journaled move refused: {error}"))
        .solid;

    let signature = |topo: &Topology, solid: SolidId| {
        (
            census(topo, solid),
            explorer::solid_entity_counts(topo, solid).unwrap(),
            remus_operations::measure::solid_volume(topo, solid, 1e-4)
                .unwrap()
                .to_bits(),
        )
    };
    let want = signature(&topo, plain);
    assert_eq!(
        signature(&plain_journaled.0, plain_journaled.1),
        want,
        "journaled"
    );
    assert_eq!(signature(&prepared_topo, prepared_solid), want, "prepared");
    assert_eq!(
        signature(&journaled_topo, journaled_solid),
        want,
        "prepared journaled"
    );
    let probes = [([0.0, 40.0, 10.0], Inside), ([-3.0, 40.0, 10.0], Outside)];
    assert_sound(&prepared_topo, prepared_solid, &probes, "prepared");
    assert_sound(
        &journaled_topo,
        journaled_solid,
        &probes,
        "prepared journaled",
    );
}

/// An entity of `kind` recorded by operation `op` that resolves to `index`.
fn reference_to(topo: &Topology, op: OpId, kind: EntityKind, index: usize) -> PersistentRef {
    (0..usize::MAX)
        .map(|at| PersistentRef::operation_output(op, kind, at))
        .take_while(|reference| !matches!(resolve(topo, reference), Resolution::NoMatch { .. }))
        .find(|reference| {
            matches!(resolve(topo, reference), Resolution::Bound { entity, .. }
                if entity.index == index)
        })
        .unwrap_or_else(|| panic!("operation {op:?} records {kind:?} {index}"))
}

/// Review of #2152: a journaled move through the neighbour's group keeps
/// the edge and vertex history the move through a face's own group keeps.
/// On seed 137, the block's vertical `(x_max, y_max)` edge, recorded by an
/// earlier journaled move of `x_max`, is not touched by moving `x_min` in
/// beside the rounded foot ring: references to it and to its bottom vertex
/// still resolve to them, plain and prepared, and every result edge and
/// vertex is an output of the move. On main the route recorded no edge or
/// vertex claim at all.
#[test]
fn a_journaled_neighbour_group_move_claims_every_edge_and_vertex() {
    let part = SEED_137;
    let x_max = part.min[0] + part.size[0] + 0.25;
    let y_max = part.min[1] + part.size[1];
    let (bottom, top) = (
        Point3::new(x_max, y_max, 0.0),
        Point3::new(x_max, y_max, part.size[2]),
    );
    let edge_at = |topo: &Topology, solid: SolidId| -> (EdgeId, usize) {
        let at = |p: Point3, q: Point3| (p - q).length() < 1e-9;
        explorer::solid_edges(topo, solid)
            .unwrap()
            .into_iter()
            .find_map(|edge| {
                let data = topo.edge(edge).unwrap();
                let start = topo.vertex(data.start()).unwrap().point();
                let end = topo.vertex(data.end()).unwrap().point();
                if at(start, bottom) && at(end, top) {
                    Some((edge, data.start().index()))
                } else if at(start, top) && at(end, bottom) {
                    Some((edge, data.end().index()))
                } else {
                    None
                }
            })
            .expect("the block's vertical (x_max, y_max) edge")
    };
    for prepared in [false, true] {
        let label = if prepared { "prepared" } else { "plain" };
        let mut topo = Topology::new();
        let body = build(&mut topo, part, Feature::FootRound(1.5));
        let x_max_faces = side_faces(&topo, body, 0, part.min[0] + part.size[0]);
        let anchor = move_faces_journaled(&mut topo, body, &x_max_faces, 0.25).unwrap();
        let (edge, vertex) = edge_at(&topo, anchor.solid);
        let edge_ref = reference_to(&topo, anchor.op, EntityKind::Edge, edge.index());
        let vertex_ref = reference_to(&topo, anchor.op, EntityKind::Vertex, vertex);

        let faces = side_faces(&topo, anchor.solid, 0, part.min[0]);
        let moved = if prepared {
            PreparedFaceMove::prepare(&topo, anchor.solid, &faces)
                .unwrap()
                .move_faces_journaled(&mut topo, -5.25)
        } else {
            move_faces_journaled(&mut topo, anchor.solid, &faces, -5.25)
        }
        .unwrap_or_else(|error| panic!("{label}: {error}"));
        let (after, after_vertex) = edge_at(&topo, moved.solid);
        match resolve(&topo, &edge_ref) {
            Resolution::Bound { entity, .. } => assert_eq!(entity.index, after.index(), "{label}"),
            other => panic!("{label}: the reference to the untouched edge: {other:?}"),
        }
        match resolve(&topo, &vertex_ref) {
            Resolution::Bound { entity, .. } => assert_eq!(entity.index, after_vertex, "{label}"),
            other => panic!("{label}: the reference to the untouched vertex: {other:?}"),
        }
        for edge in explorer::solid_edges(&topo, moved.solid).unwrap() {
            reference_to(&topo, moved.op, EntityKind::Edge, edge.index());
        }
        for vertex in explorer::solid_vertices(&topo, moved.solid).unwrap() {
            reference_to(&topo, moved.op, EntityKind::Vertex, vertex.index());
        }
    }
}
