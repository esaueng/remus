//! Face-set delete (`delete_faces`) on native parts against closed forms.
//!
//! Every part is a 100 × 60 × 20 block with one feature cut into it or
//! standing on it. Deleting the feature's faces must give back the block:
//! its closed-form volume, six faces each one rectangle (the two top faces
//! either side of a slot merged into one), strict validation, a closed
//! manifold mesh and material where the feature was. The through slot is
//! also read off-centre, turned and moved a million units out. Refusals
//! (an empty selection, a face of another solid, every face, a cavity face)
//! are typed and leave the arena as it was.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::delete_faces::{
    DeleteFacesError, DeleteFacesResult, DeleteRoute, WitnessVerdict, delete_faces,
};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::explorer::{face_vertices, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

const BLOCK: [f64; 3] = [100.0, 60.0, 20.0];
const BLOCK_VOLUME: f64 = 100.0 * 60.0 * 20.0;

fn block(topo: &mut Topology) -> SolidId {
    make_box(topo, BLOCK[0], BLOCK[1], BLOCK[2]).unwrap()
}

/// A box from `lo` to `hi`.
fn tool(topo: &mut Topology, lo: [f64; 3], hi: [f64; 3]) -> SolidId {
    let solid = make_box(topo, hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]).unwrap();
    transform_solid(topo, solid, &Mat4::translation(lo[0], lo[1], lo[2])).unwrap();
    solid
}

/// A z-axis cylinder of `radius` at `(x, y)` from `z0` to `z1`.
fn post(topo: &mut Topology, x: f64, y: f64, radius: f64, z0: f64, z1: f64) -> SolidId {
    let solid = make_cylinder(topo, radius, z1 - z0).unwrap();
    transform_solid(topo, solid, &Mat4::translation(x, y, z0)).unwrap();
    solid
}

/// The faces of `solid` whose vertices all lie in the box `lo`..`hi`.
fn faces_in(topo: &Topology, solid: SolidId, lo: [f64; 3], hi: [f64; 3]) -> Vec<FaceId> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            face_vertices(topo, face).unwrap().into_iter().all(|v| {
                let p = topo.vertex(v).unwrap().point();
                (0..3).all(|i| {
                    let c = [p.x(), p.y(), p.z()][i];
                    c >= lo[i] && c <= hi[i]
                })
            })
        })
        .collect()
}

fn classify(topo: &Topology, solid: SolidId, p: Point3) -> PointClassification {
    let options = ClassifyOptions {
        tolerance: 1e-7,
        ..Default::default()
    };
    classify_point(topo, solid, p, &options).unwrap()
}

/// A placement of the part: the matrix and its action on a point.
#[derive(Clone, Copy)]
struct Placement(Mat4);

impl Placement {
    fn identity() -> Self {
        Self(Mat4::identity())
    }

    fn point(self, x: f64, y: f64, z: f64) -> Point3 {
        self.0.mul_point(Point3::new(x, y, z))
    }
}

/// Hold `result` to the plain block placed by `placement`, with material at
/// each of `probes` (in the block's own frame).
fn assert_block(
    topo: &Topology,
    source: SolidId,
    result: &DeleteFacesResult,
    placement: Placement,
    probes: &[[f64; 3]],
    label: &str,
) {
    let solid = result.solid;
    assert_eq!(result.route, DeleteRoute::Closure, "{label}: route");
    assert_eq!(result.witness, WitnessVerdict::Agreed, "{label}: witness");
    let report = remus_operations::validate::validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let strict = remus_check::validate::validate_solid(
        topo,
        solid,
        &remus_check::validate::ValidateOptions::default(),
    )
    .unwrap();
    assert!(strict.is_valid(), "{label}: strict: {strict:?}");

    let volume = solid_volume(topo, solid, 0.01).unwrap();
    assert!(
        (volume - BLOCK_VOLUME).abs() <= 1e-6 * BLOCK_VOLUME,
        "{label}: volume {volume}, expected {BLOCK_VOLUME}"
    );

    let faces = solid_faces(topo, solid).unwrap();
    assert_eq!(faces.len(), 6, "{label}: face count");
    for &face in &faces {
        let data = topo.face(face).unwrap();
        assert!(
            matches!(data.surface(), FaceSurface::Plane { .. }),
            "{label}: face {} is not a plane",
            face.index()
        );
        assert!(
            data.inner_wires().is_empty(),
            "{label}: face {} keeps a hole",
            face.index()
        );
        assert_eq!(
            face_vertices(topo, face).unwrap().len(),
            4,
            "{label}: face {} is not a rectangle",
            face.index()
        );
    }

    let mesh = tessellate_solid(topo, solid, 0.05).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{label}: open mesh");
    assert_eq!(
        non_manifold_edge_count(&mesh),
        0,
        "{label}: non-manifold mesh"
    );

    for probe in probes {
        let p = placement.point(probe[0], probe[1], probe[2]);
        assert_eq!(
            classify(topo, solid, p),
            PointClassification::Inside,
            "{label}: probe {probe:?} is not material"
        );
    }
    let outside = placement.point(50.0, 30.0, 21.0);
    assert_eq!(
        classify(topo, solid, outside),
        PointClassification::Outside,
        "{label}: a point above the block is material"
    );

    // History: every source face accounted for; every source edge and
    // vertex recorded once, its target an entity of the result.
    assert!(
        result.evolution.is_complete(),
        "{label}: evolution incomplete"
    );
    let source_edges = remus_topology::explorer::solid_edges(topo, source).unwrap();
    let source_vertices = remus_topology::explorer::solid_vertices(topo, source).unwrap();
    let result_edges: std::collections::BTreeSet<usize> =
        remus_topology::explorer::solid_edges(topo, solid)
            .unwrap()
            .iter()
            .map(|e| e.index())
            .collect();
    let result_vertices: std::collections::BTreeSet<usize> =
        remus_topology::explorer::solid_vertices(topo, solid)
            .unwrap()
            .iter()
            .map(|v| v.index())
            .collect();
    let sources: std::collections::BTreeSet<_> = result
        .boundary_history
        .iter()
        .map(|(key, _)| *key)
        .collect();
    assert_eq!(
        sources.len(),
        result.boundary_history.len(),
        "{label}: a source recorded twice"
    );
    assert_eq!(
        sources.len(),
        source_edges.len() + source_vertices.len(),
        "{label}: history does not cover the source"
    );
    for (key, target) in &result.boundary_history {
        let Some(target) = target else { continue };
        assert_eq!(key.kind, target.kind, "{label}: {key:?} -> {target:?}");
        let held = match target.kind {
            remus_topology::journal::EntityKind::Edge => result_edges.contains(&target.index),
            remus_topology::journal::EntityKind::Vertex => result_vertices.contains(&target.index),
            remus_topology::journal::EntityKind::Face => false,
        };
        assert!(held, "{label}: {key:?} -> {target:?} is not in the result");
    }
}

/// A through slot `x0..x1` wide, 10 deep, across the block along y.
fn slotted(topo: &mut Topology, x0: f64, x1: f64) -> (SolidId, Vec<FaceId>) {
    let blank = block(topo);
    let cutter = tool(topo, [x0, -1.0, 10.0], [x1, 61.0, 21.0]);
    let solid = boolean(topo, BooleanOp::Cut, blank, cutter).unwrap();
    let faces = faces_in(topo, solid, [x0 - 0.1, -0.1, 9.9], [x1 + 0.1, 60.1, 20.1]);
    assert_eq!(faces.len(), 3, "slot faces");
    (solid, faces)
}

fn slot_case(x0: f64, x1: f64, placement: Placement, label: &str) {
    let mut topo = Topology::new();
    let (solid, faces) = slotted(&mut topo, x0, x1);
    transform_solid(&mut topo, solid, &placement.0).unwrap();
    let result =
        delete_faces(&mut topo, solid, &faces).unwrap_or_else(|e| panic!("{label}: refused: {e}"));
    assert_eq!(result.route, DeleteRoute::Closure, "{label}: route");
    let middle = 0.5 * (x0 + x1);
    assert_block(
        &topo,
        solid,
        &result,
        placement,
        &[
            [middle, 30.0, 15.0],
            [middle, 1.0, 19.0],
            [middle, 59.0, 11.0],
        ],
        label,
    );
    // The two top faces either side of the slot merge into one.
    let merged: Vec<usize> = result
        .evolution
        .modified
        .iter()
        .filter(|(_, outputs)| !outputs.is_empty())
        .map(|(_, outputs)| outputs[0])
        .collect();
    let mut seen = std::collections::BTreeMap::new();
    for output in merged {
        *seen.entry(output).or_insert(0usize) += 1;
    }
    assert_eq!(
        seen.values().filter(|&&n| n == 2).count(),
        1,
        "{label}: exactly one result face merges two source faces"
    );
}

#[test]
fn through_slot_deletes_to_the_block() {
    slot_case(40.0, 60.0, Placement::identity(), "centred slot");
}

#[test]
fn off_centre_slot_deletes_to_the_block() {
    slot_case(10.0, 25.0, Placement::identity(), "off-centre slot");
}

#[test]
fn turned_slot_deletes_to_the_block() {
    let turn = Mat4::rotation_z(0.3) * Mat4::rotation_x(0.2);
    slot_case(40.0, 60.0, Placement(turn), "turned slot");
}

#[test]
fn far_slot_deletes_to_the_block() {
    let far = Mat4::translation(1e6, -1e6, 1e6);
    slot_case(40.0, 60.0, Placement(far), "slot 1e6 out");
}

#[test]
fn pocket_deletes_to_the_block() {
    let mut topo = Topology::new();
    let blank = block(&mut topo);
    let cutter = tool(&mut topo, [30.0, 20.0, 10.0], [70.0, 40.0, 21.0]);
    let solid = boolean(&mut topo, BooleanOp::Cut, blank, cutter).unwrap();
    let faces = faces_in(&topo, solid, [29.9, 19.9, 9.9], [70.1, 40.1, 20.1]);
    assert_eq!(faces.len(), 5, "pocket faces");
    let result = delete_faces(&mut topo, solid, &faces).unwrap();
    assert_block(
        &topo,
        solid,
        &result,
        Placement::identity(),
        &[[50.0, 30.0, 15.0]],
        "pocket",
    );
}

#[test]
fn pad_deletes_to_the_block() {
    let mut topo = Topology::new();
    let blank = block(&mut topo);
    let pad = tool(&mut topo, [30.0, 20.0, 20.0], [70.0, 40.0, 30.0]);
    let solid = boolean(&mut topo, BooleanOp::Fuse, blank, pad).unwrap();
    let faces = faces_in(&topo, solid, [29.9, 19.9, 19.9], [70.1, 40.1, 30.1]);
    assert_eq!(faces.len(), 5, "pad faces");
    let result = delete_faces(&mut topo, solid, &faces).unwrap();
    assert_block(
        &topo,
        solid,
        &result,
        Placement::identity(),
        &[[50.0, 30.0, 10.0]],
        "pad",
    );
    assert_eq!(
        classify(&topo, result.solid, Point3::new(50.0, 30.0, 25.0)),
        PointClassification::Outside,
        "pad: the pad's material survives"
    );
}

/// A pad on the block with a sealed box void at `lo`..`hi`, and the pad's
/// five outer faces.
fn pad_with_void(topo: &mut Topology, lo: [f64; 3], hi: [f64; 3]) -> (SolidId, Vec<FaceId>) {
    let blank = block(topo);
    let pad = tool(topo, [30.0, 20.0, 20.0], [70.0, 40.0, 30.0]);
    let padded = boolean(topo, BooleanOp::Fuse, blank, pad).unwrap();
    let void = tool(topo, lo, hi);
    let solid = boolean(topo, BooleanOp::Cut, padded, void).unwrap();
    let inner = topo.solid(solid).unwrap().inner_shells().to_vec();
    assert_eq!(inner.len(), 1, "the void is a cavity");
    let cavity: Vec<FaceId> = topo.shell(inner[0]).unwrap().faces().to_vec();
    let faces: Vec<FaceId> = faces_in(topo, solid, [29.9, 19.9, 19.9], [70.1, 40.1, 30.1])
        .into_iter()
        .filter(|face| !cavity.contains(face))
        .collect();
    assert_eq!(faces.len(), 5, "pad faces");
    (solid, faces)
}

#[test]
fn pad_holding_a_cavity_is_refused_unchanged() {
    // Deleting the pad pulls the top back to z = 20, which would leave the
    // void (z 23..27) outside the body while it still subtracts from it.
    let mut topo = Topology::new();
    let (solid, faces) = pad_with_void(&mut topo, [45.0, 25.0, 23.0], [55.0, 35.0, 27.0]);
    let before = fingerprint(&topo, solid);
    let error = refusal(delete_faces(&mut topo, solid, &faces));
    assert!(
        !matches!(error, DeleteFacesError::InvalidSelection { .. }),
        "{error}"
    );
    assert_eq!(fingerprint(&topo, solid), before);
}

#[test]
fn pad_over_a_cavity_crossing_its_foot_is_refused_unchanged() {
    // The void runs from inside the block (z 19) up into the pad (z 20.005):
    // restoring the top at z = 20 would leave it poking through, with only
    // its lower vertices inside the body.
    let mut topo = Topology::new();
    let (solid, faces) = pad_with_void(&mut topo, [45.0, 25.0, 19.0], [55.0, 35.0, 20.005]);
    let before = fingerprint(&topo, solid);
    let error = refusal(delete_faces(&mut topo, solid, &faces));
    assert!(
        !matches!(error, DeleteFacesError::InvalidSelection { .. }),
        "{error}"
    );
    assert_eq!(fingerprint(&topo, solid), before);
}

#[test]
fn pad_deletes_keeping_a_cavity_in_the_block() {
    let mut topo = Topology::new();
    let (solid, faces) = pad_with_void(&mut topo, [45.0, 25.0, 5.0], [55.0, 35.0, 15.0]);
    let result = delete_faces(&mut topo, solid, &faces).unwrap();
    assert_eq!(result.route, DeleteRoute::Closure);
    assert_eq!(
        topo.solid(result.solid).unwrap().inner_shells().len(),
        1,
        "the cavity is kept"
    );
    let volume = solid_volume(&topo, result.solid, 0.05).unwrap();
    let expected = BLOCK_VOLUME - 10.0 * 10.0 * 10.0;
    assert!(
        (volume - expected).abs() < 1e-6 * expected,
        "volume {volume}, expected {expected}"
    );
    assert_eq!(
        classify(&topo, result.solid, Point3::new(50.0, 30.0, 10.0)),
        PointClassification::Outside,
        "the void stays empty"
    );
    assert_eq!(
        classify(&topo, result.solid, Point3::new(50.0, 30.0, 18.0)),
        PointClassification::Inside,
        "material over the void"
    );
    assert_eq!(
        classify(&topo, result.solid, Point3::new(50.0, 30.0, 25.0)),
        PointClassification::Outside,
        "the pad is gone"
    );
}

#[test]
fn through_hole_deletes_to_the_block() {
    let mut topo = Topology::new();
    let blank = block(&mut topo);
    let drill = post(&mut topo, 50.0, 30.0, 5.0, -1.0, 21.0);
    let solid = boolean(&mut topo, BooleanOp::Cut, blank, drill).unwrap();
    let faces = faces_in(&topo, solid, [44.9, 24.9, -0.1], [55.1, 35.1, 20.1]);
    assert!(!faces.is_empty(), "hole faces");
    let result = delete_faces(&mut topo, solid, &faces).unwrap();
    assert_block(
        &topo,
        solid,
        &result,
        Placement::identity(),
        &[[50.0, 30.0, 10.0]],
        "through hole",
    );
}

#[test]
fn blind_hole_deletes_to_the_block() {
    let mut topo = Topology::new();
    let blank = block(&mut topo);
    let drill = post(&mut topo, 50.0, 30.0, 5.0, 8.0, 21.0);
    let solid = boolean(&mut topo, BooleanOp::Cut, blank, drill).unwrap();
    let faces = faces_in(&topo, solid, [44.9, 24.9, 7.9], [55.1, 35.1, 20.1]);
    assert!(faces.len() >= 2, "hole faces");
    let result = delete_faces(&mut topo, solid, &faces).unwrap();
    assert_block(
        &topo,
        solid,
        &result,
        Placement::identity(),
        &[[50.0, 30.0, 12.0]],
        "blind hole",
    );
}

#[test]
fn chamfer_deletes_to_the_block() {
    let mut topo = Topology::new();
    let blank = block(&mut topo);
    // The top front edge: y = 0, z = 20.
    let edge = remus_topology::explorer::solid_edges(&topo, blank)
        .unwrap()
        .into_iter()
        .find(|&e| {
            let data = topo.edge(e).unwrap();
            let (a, b) = (
                topo.vertex(data.start()).unwrap().point(),
                topo.vertex(data.end()).unwrap().point(),
            );
            a.y().abs() < 1e-9 && b.y().abs() < 1e-9 && a.z() > 19.9 && b.z() > 19.9
        })
        .unwrap();
    let solid = remus_operations::chamfer::chamfer(&mut topo, blank, &[edge], 3.0).unwrap();
    let faces = faces_in(&topo, solid, [-0.1, -0.1, 16.9], [100.1, 3.1, 20.1]);
    assert_eq!(faces.len(), 1, "chamfer face");
    let result = delete_faces(&mut topo, solid, &faces).unwrap();
    assert_eq!(result.route, DeleteRoute::Closure, "chamfer route");
    assert_block(
        &topo,
        solid,
        &result,
        Placement::identity(),
        &[[50.0, 0.5, 19.5]],
        "chamfer",
    );
}

/// What a refusal must leave alone: every live entity of the arena and the
/// source solid's STEP text. (The allocated slot count is a high-water mark
/// that rises even across a rolled-back attempt, so it is not compared.)
fn fingerprint(topo: &Topology, solid: SolidId) -> (String, String) {
    (
        remus_io::step::writer::write_step(topo, &[solid]).unwrap(),
        remus_topology::topology::live_state(topo),
    )
}

fn refusal(result: Result<DeleteFacesResult, OperationsError>) -> DeleteFacesError {
    match result {
        Err(OperationsError::DeleteFaces(error)) => error,
        Err(other) => panic!("expected a typed delete refusal, got {other}"),
        Ok(result) => panic!("expected a refusal, got solid {}", result.solid.index()),
    }
}

#[test]
fn empty_selection_is_refused() {
    let mut topo = Topology::new();
    let (solid, _) = slotted(&mut topo, 40.0, 60.0);
    let before = fingerprint(&topo, solid);
    let error = refusal(delete_faces(&mut topo, solid, &[]));
    assert!(
        matches!(error, DeleteFacesError::InvalidSelection { .. }),
        "{error}"
    );
    assert_eq!(error.code(), "delete_faces:invalid_selection");
    assert_eq!(fingerprint(&topo, solid), before);
}

#[test]
fn face_of_another_solid_is_refused() {
    let mut topo = Topology::new();
    let (solid, _) = slotted(&mut topo, 40.0, 60.0);
    let other = block(&mut topo);
    let foreign = solid_faces(&topo, other).unwrap()[0];
    let before = fingerprint(&topo, solid);
    let error = refusal(delete_faces(&mut topo, solid, &[foreign]));
    assert!(
        matches!(error, DeleteFacesError::InvalidSelection { .. }),
        "{error}"
    );
    assert_eq!(fingerprint(&topo, solid), before);
}

#[test]
fn every_face_is_refused() {
    let mut topo = Topology::new();
    let (solid, _) = slotted(&mut topo, 40.0, 60.0);
    let all = solid_faces(&topo, solid).unwrap();
    let before = fingerprint(&topo, solid);
    let error = refusal(delete_faces(&mut topo, solid, &all));
    assert!(
        matches!(error, DeleteFacesError::InvalidSelection { .. }),
        "{error}"
    );
    assert_eq!(fingerprint(&topo, solid), before);
}

#[test]
fn cavity_face_is_refused() {
    let mut topo = Topology::new();
    let blank = block(&mut topo);
    let void = tool(&mut topo, [40.0, 20.0, 5.0], [60.0, 40.0, 15.0]);
    let solid = boolean(&mut topo, BooleanOp::Cut, blank, void).unwrap();
    let inner = topo.solid(solid).unwrap().inner_shells().to_vec();
    assert_eq!(inner.len(), 1, "the void is a cavity");
    let face = topo.shell(inner[0]).unwrap().faces()[0];
    let before = fingerprint(&topo, solid);
    let error = refusal(delete_faces(&mut topo, solid, &[face]));
    assert!(
        matches!(error, DeleteFacesError::InvalidSelection { .. }),
        "{error}"
    );
    assert_eq!(fingerprint(&topo, solid), before);
}

#[test]
fn a_selection_no_route_closes_is_refused_unchanged() {
    // One slot wall alone: the floor and the other wall stay, so the gap's
    // boundary cannot be closed by growing planes.
    let mut topo = Topology::new();
    let (solid, faces) = slotted(&mut topo, 40.0, 60.0);
    let wall = faces
        .into_iter()
        .find(|&f| {
            face_vertices(&topo, f)
                .unwrap()
                .into_iter()
                .all(|v| (topo.vertex(v).unwrap().point().x() - 40.0).abs() < 1e-9)
        })
        .unwrap();
    let before = fingerprint(&topo, solid);
    let result = delete_faces(&mut topo, solid, &[wall]);
    let error = refusal(result);
    assert!(
        !matches!(error, DeleteFacesError::InvalidSelection { .. }),
        "{error}"
    );
    assert_eq!(fingerprint(&topo, solid), before);
}

/// The back face's four edges rounded R4: four cylinder bands, four sphere
/// corners and four quarter-square planes where each corner's ball cuts the
/// side edge short. The deleted faces form a ring round the back face, so
/// the gap has two loops: the sides close it on the back face's plane, which
/// only the other loop holds.
#[test]
fn rounded_back_face_deletes_to_the_block() {
    let mut topo = Topology::new();
    let blank = block(&mut topo);
    let back: Vec<_> = remus_topology::explorer::solid_edges(&topo, blank)
        .unwrap()
        .into_iter()
        .filter(|&e| {
            let data = topo.edge(e).unwrap();
            [data.start(), data.end()]
                .iter()
                .all(|&v| topo.vertex(v).unwrap().point().y() > 59.9)
        })
        .collect();
    let back = remus_operations::query::filter_filletable_edges(&topo, blank, &back).unwrap();
    let solid = remus_operations::blend_ops::fillet_cascade(&mut topo, blank, &back, 4.0)
        .unwrap()
        .solid;
    // Every face the round made: within 4 of the back, not on it.
    let feature: Vec<FaceId> = faces_in(&topo, solid, [-0.1, 55.9, -0.1], [100.1, 60.1, 20.1])
        .into_iter()
        .filter(|&f| {
            !face_vertices(&topo, f)
                .unwrap()
                .into_iter()
                .all(|v| topo.vertex(v).unwrap().point().y() > 59.9)
        })
        .collect();
    assert_eq!(feature.len(), 12, "round faces");
    let result = delete_faces(&mut topo, solid, &feature).unwrap();
    assert_block(
        &topo,
        solid,
        &result,
        Placement::identity(),
        &[[0.5, 59.5, 0.5], [99.5, 59.5, 19.5], [50.0, 59.5, 19.5]],
        "rounded back face",
    );
}
