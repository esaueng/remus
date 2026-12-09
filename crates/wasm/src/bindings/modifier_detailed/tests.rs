//! Contract tests for the O4.7 modifier twins.
//!
//! The direct side runs the natively-testable `*_detailed_impl` bodies (a
//! `JsError` cannot be built off-wasm); the batch side goes through
//! `execute_batch` / `execute_batch_v2`. Every refusal is checked against the
//! legacy op's `executeBatchV2` code and category and for a byte-for-byte
//! unchanged topology.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::HashSet;

use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};
use serde_json::{Value, json};

use crate::handles::{edge_id_to_u32, face_id_to_u32, solid_id_to_u32};
use crate::kernel::RemusKernel;
use crate::types::SolidOperationDetailedResult;

type Counts = (usize, usize, usize, usize, usize);

fn counts(kernel: &RemusKernel) -> Counts {
    let topo = kernel.topo();
    (
        topo.num_vertices(),
        topo.num_edges(),
        topo.num_faces(),
        topo.num_solids(),
        topo.allocated_slot_count(),
    )
}

/// Live entity counts, without the handle high-water mark: a rollback after
/// an attempt that allocated keeps those slots retired so no stale handle
/// can alias a later entity.
fn live_counts(kernel: &RemusKernel) -> (usize, usize, usize, usize) {
    let (vertices, edges, faces, solids, _) = counts(kernel);
    (vertices, edges, faces, solids)
}

fn envelope(result: SolidOperationDetailedResult) -> Value {
    serde_json::to_value(result).unwrap()
}

fn batch_v2(kernel: &mut RemusKernel, ops: &Value) -> Value {
    serde_json::from_str(&kernel.execute_batch_v2(&ops.to_string())).unwrap()
}

fn batch_legacy(kernel: &mut RemusKernel, ops: &Value) -> Value {
    serde_json::from_str(&kernel.execute_batch(&ops.to_string())).unwrap()
}

/// Native code a legacy `executeBatchV2` error projects: `kernelCode` when
/// present, the wire code otherwise (the O4.7 direct-result rule).
fn v2_code(error: &Value) -> &str {
    error["details"]["kernelCode"]
        .as_str()
        .or_else(|| error["code"].as_str())
        .unwrap()
}

fn volume(kernel: &RemusKernel, solid: u32) -> f64 {
    kernel.volume(solid, 0.1).unwrap()
}

fn handle(value: &Value) -> u32 {
    u32::try_from(value.as_u64().unwrap()).unwrap()
}

/// The four modifier twins, their legacy batch ops, and the argument shapes
/// both take, over a 10³ box whose first edge and first face are selected.
#[derive(Clone, Copy, Debug)]
enum Twin {
    Fillet,
    Chamfer,
    Shell,
    Offset,
}

impl Twin {
    const ALL: [Self; 4] = [Self::Fillet, Self::Chamfer, Self::Shell, Self::Offset];

    const fn detailed_op(self) -> &'static str {
        match self {
            Self::Fillet => "filletDetailed",
            Self::Chamfer => "chamferDetailed",
            Self::Shell => "shellDetailed",
            Self::Offset => "offsetDetailed",
        }
    }

    const fn legacy_op(self) -> &'static str {
        match self {
            Self::Fillet => "fillet",
            Self::Chamfer => "chamfer",
            Self::Shell => "shell",
            Self::Offset => "offsetSolid",
        }
    }

    const fn operation(self) -> &'static str {
        match self {
            Self::Fillet => "fillet",
            Self::Chamfer => "chamfer",
            Self::Shell => "shell",
            Self::Offset => "offset",
        }
    }

    fn args(self, solid: u32, edge: u32, face: u32) -> Value {
        match self {
            Self::Fillet => json!({"solid": solid, "edges": [edge], "radius": 1.0}),
            Self::Chamfer => json!({"solid": solid, "edges": [edge], "distance": 1.0}),
            Self::Shell => json!({"solid": solid, "thickness": 1.0, "faces": [face]}),
            Self::Offset => json!({"solid": solid, "distance": 1.0}),
        }
    }

    fn direct(self, kernel: &mut RemusKernel, solid: u32, edge: u32, face: u32) -> Value {
        envelope(match self {
            Self::Fillet => kernel.fillet_detailed_impl(solid, &[edge], 1.0, false),
            Self::Chamfer => kernel.chamfer_detailed_impl(solid, &[edge], 1.0, false),
            Self::Shell => kernel.shell_detailed_impl(solid, 1.0, &[face], None),
            Self::Offset => kernel.offset_detailed_impl(solid, 1.0, false),
        })
    }

    /// Closed-form volume of the twin applied to the 10³ box.
    fn expected_volume(self) -> f64 {
        match self {
            Self::Fillet => (1.0 - std::f64::consts::FRAC_PI_4).mul_add(-10.0, 1000.0),
            Self::Chamfer => 995.0,
            Self::Shell => 1000.0 - 8.0 * 8.0 * 9.0,
            Self::Offset => 1728.0,
        }
    }
}

/// A fresh kernel holding one 10³ box and its first edge and face.
fn box_kernel() -> (RemusKernel, u32, u32, u32) {
    let mut kernel = RemusKernel::new();
    let solid = kernel.make_box_solid(10.0, 10.0, 10.0).unwrap();
    let solid_id = kernel.resolve_solid(solid).unwrap();
    let edge =
        edge_id_to_u32(remus_topology::explorer::solid_edges(kernel.topo(), solid_id).unwrap()[0]);
    let face =
        face_id_to_u32(remus_topology::explorer::solid_faces(kernel.topo(), solid_id).unwrap()[0]);
    (kernel, solid, edge, face)
}

#[test]
fn exact_twins_match_both_batch_contracts_and_the_legacy_geometry() {
    for twin in Twin::ALL {
        let (mut direct_kernel, solid, edge, face) = box_kernel();
        let direct = twin.direct(&mut direct_kernel, solid, edge, face);
        assert_eq!(direct["status"], "ok", "{twin:?}: {direct}");
        assert!(direct["code"].is_null());
        assert!(direct["category"].is_null());
        assert_eq!(direct["details"]["quality"], "exact", "{twin:?}: {direct}");
        let expected_engine = match twin {
            Twin::Fillet => Some("rollingBall"),
            Twin::Chamfer => Some("planarBevel"),
            Twin::Shell | Twin::Offset => None,
        };
        assert_eq!(
            direct["details"]["engine"].as_str(),
            expected_engine,
            "{twin:?}: {direct}"
        );
        let result = handle(&direct["value"]);
        let direct_volume = volume(&direct_kernel, result);
        assert!(
            (direct_volume - twin.expected_volume()).abs() < 1e-6,
            "{twin:?}: volume {direct_volume} vs closed form {}",
            twin.expected_volume()
        );

        // The batch op of the same name carries the identical envelope as
        // its `ok` value under both batch contracts.
        let ops = json!([
            {"op": "makeBox", "args": {"width": 10, "height": 10, "depth": 10}},
            {"op": twin.detailed_op(), "args": twin.args(solid, edge, face)},
        ]);
        let mut v2_kernel = RemusKernel::new();
        let v2 = batch_v2(&mut v2_kernel, &ops);
        assert_eq!(
            v2[1]["ok"], direct,
            "{twin:?}: direct/executeBatchV2 parity"
        );
        let legacy = batch_legacy(&mut RemusKernel::new(), &ops);
        assert_eq!(
            legacy[1]["ok"], direct,
            "{twin:?}: direct/executeBatch parity"
        );

        // Same engine path as the legacy op: identical committed geometry.
        let (mut legacy_kernel, ..) = box_kernel();
        let legacy = batch_v2(
            &mut legacy_kernel,
            &json!([{"op": twin.legacy_op(), "args": twin.args(solid, edge, face)}]),
        );
        let legacy_solid = handle(&legacy[0]["ok"]);
        assert_eq!(legacy_solid, result, "{twin:?}: same handle allocation");
        assert!(
            (volume(&legacy_kernel, legacy_solid) - direct_volume).abs() < 1e-9,
            "{twin:?}: legacy and detailed geometry diverge"
        );
    }
}

#[test]
fn invalid_handle_refusals_match_legacy_batch_v2_and_mutate_nothing() {
    for twin in Twin::ALL {
        let (mut kernel, solid, edge, face) = box_kernel();
        let invalid = u32::MAX;
        // An invalid solid for every twin, plus an invalid selected entity.
        let mut cases = vec![("solid", invalid, edge, face)];
        match twin {
            Twin::Fillet | Twin::Chamfer => cases.push(("edge", solid, invalid, face)),
            Twin::Shell => cases.push(("face", solid, edge, invalid)),
            Twin::Offset => {}
        }
        for (entity, s, e, f) in cases {
            let before = counts(&kernel);
            let direct = twin.direct(&mut kernel, s, e, f);
            assert_eq!(direct["status"], "error", "{twin:?}/{entity}: {direct}");
            assert_eq!(direct["code"], "invalid_handle");
            assert_eq!(direct["category"], "invalid_input");
            assert!(direct["value"].is_null());
            assert_eq!(direct["details"]["operation"], twin.operation());
            assert_eq!(direct["details"]["entity"], entity);
            assert_eq!(direct["details"]["index"], u64::from(invalid));
            assert!(direct["details"]["message"].is_string());
            assert_eq!(counts(&kernel), before, "{twin:?}/{entity}: mutated");

            let legacy = batch_v2(
                &mut kernel,
                &json!([{"op": twin.legacy_op(), "args": twin.args(s, e, f)}]),
            );
            let legacy_error = &legacy[0]["error"];
            assert_eq!(direct["code"].as_str().unwrap(), v2_code(legacy_error));
            assert_eq!(direct["category"], legacy_error["category"]);

            let batch = batch_v2(
                &mut kernel,
                &json!([{"op": twin.detailed_op(), "args": twin.args(s, e, f)}]),
            );
            assert_eq!(
                batch[0]["ok"], direct,
                "{twin:?}/{entity}: batch twin parity"
            );
            assert_eq!(counts(&kernel), before, "{twin:?}/{entity}: batch mutated");
        }
    }
}

#[test]
fn blend_engine_refusals_match_legacy_batch_v2_and_roll_back() {
    for (twin, op, size_key) in [
        (Twin::Fillet, "fillet", "radius"),
        (Twin::Chamfer, "chamfer", "distance"),
    ] {
        let (mut kernel, solid, edge, _) = box_kernel();
        let before = counts(&kernel);
        let before_volume = volume(&kernel, solid);
        // Larger than the box: every engine refuses.
        let direct = envelope(match twin {
            Twin::Fillet => kernel.fillet_detailed_impl(solid, &[edge], 20.0, false),
            _ => kernel.chamfer_detailed_impl(solid, &[edge], 20.0, false),
        });
        assert_eq!(direct["status"], "error", "{op}: {direct}");
        assert!(direct["value"].is_null());
        assert_eq!(direct["details"]["operation"], op);
        assert_eq!(counts(&kernel), before, "{op}: refusal must roll back");
        assert!((volume(&kernel, solid) - before_volume).abs() < 1e-12);

        let args = json!({"solid": solid, "edges": [edge], size_key: 20.0});
        let legacy = batch_v2(&mut kernel, &json!([{"op": op, "args": args}]));
        let legacy_error = &legacy[0]["error"];
        assert_eq!(
            direct["code"].as_str().unwrap(),
            v2_code(legacy_error),
            "{op}: direct={direct} legacy={legacy_error}"
        );
        assert_eq!(direct["category"], legacy_error["category"]);

        let batch = batch_v2(
            &mut kernel,
            &json!([{"op": twin.detailed_op(), "args": args}]),
        );
        assert_eq!(batch[0]["ok"], direct, "{op}: batch twin parity");
        assert_eq!(counts(&kernel), before);
    }
}

#[test]
fn argument_refusals_are_typed_data() {
    let (mut kernel, solid, edge, face) = box_kernel();
    let before = counts(&kernel);
    for (label, direct) in [
        (
            "fillet radius",
            envelope(kernel.fillet_detailed_impl(solid, &[edge], 0.0, false)),
        ),
        (
            "chamfer distance",
            envelope(kernel.chamfer_detailed_impl(solid, &[edge], -1.0, false)),
        ),
        (
            "shell thickness",
            envelope(kernel.shell_detailed_impl(solid, f64::NAN, &[face], None)),
        ),
        (
            "shell spacing",
            envelope(kernel.shell_detailed_impl(solid, 1.0, &[face], Some(0.0))),
        ),
        (
            "offset distance",
            envelope(kernel.offset_detailed_impl(solid, f64::INFINITY, false)),
        ),
    ] {
        assert_eq!(direct["status"], "error", "{label}: {direct}");
        assert_eq!(direct["code"], "invalid_argument", "{label}: {direct}");
        assert_eq!(direct["category"], "invalid_input", "{label}: {direct}");
    }
    assert_eq!(counts(&kernel), before);

    // Batch argument parsing refuses a mistyped option before dispatch.
    let response = batch_v2(
        &mut kernel,
        &json!([{"op": "offsetDetailed", "args": {"solid": solid, "distance": 1, "exactOnly": "yes"}}]),
    );
    assert_eq!(response[0]["error"]["code"], "invalid_argument");
    assert_eq!(response[0]["error"]["details"]["argument"], "exactOnly");
    let response = batch_v2(
        &mut kernel,
        &json!([{"op": "shellDetailed", "args": {"solid": solid, "thickness": 1, "approximationSpacing": "fine"}}]),
    );
    assert_eq!(response[0]["error"]["code"], "invalid_argument");
    assert_eq!(
        response[0]["error"]["details"]["argument"],
        "approximationSpacing"
    );
    assert_eq!(counts(&kernel), before);
}

#[test]
fn poisoned_kernel_refuses_every_twin_as_data() {
    let (mut kernel, solid, edge, face) = box_kernel();
    kernel.poisoned = true;
    let before = counts(&kernel);
    for twin in Twin::ALL {
        let direct = twin.direct(&mut kernel, solid, edge, face);
        assert_eq!(direct["status"], "error", "{twin:?}: {direct}");
        assert_eq!(direct["code"], "operation_failed");
        assert_eq!(direct["category"], "internal");
        assert!(
            direct["details"]["message"]
                .as_str()
                .unwrap()
                .contains("poisoned")
        );
    }
    assert_eq!(counts(&kernel), before);
}

// ── Approximation: disclosure and exact-only refusal ─────────────────────

/// Two crossed cylinders (radii 3 and 2, so the saddle is a simple loop, not
/// the equal-radius figure eight). Rounding the saddle intersection needs a
/// walking-engine NURBS wall with no closed form.
fn crossed_cylinders(kernel: &mut RemusKernel) -> (u32, u32) {
    let response = batch_v2(
        kernel,
        &json!([
            {"op": "makeCylinder", "args": {"radius": 3, "height": 10}},
            {"op": "makeCylinder", "args": {"radius": 2, "height": 16}},
            {"op": "transform", "args": {"solid": 1, "matrix": [
                1, 0, 0, 0,
                0, 0, -1, 8,
                0, 1, 0, 5,
                0, 0, 0, 1
            ]}},
            {"op": "fuse", "args": {"solidA": 0, "solidB": 1}},
        ]),
    );
    let solid = handle(&response[3]["ok"]);
    let solid_id = kernel.resolve_solid(solid).unwrap();
    let topo = kernel.topo();
    let saddle = remus_topology::explorer::solid_edges(topo, solid_id)
        .unwrap()
        .into_iter()
        .find(|&edge| matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::NurbsCurve(_)))
        .expect("the fused cylinders carry a NURBS saddle edge");
    (solid, edge_id_to_u32(saddle))
}

#[test]
fn saddle_fillet_discloses_its_nurbs_wall_and_exact_only_refuses_it() {
    let mut kernel = RemusKernel::new();
    let (solid, saddle) = crossed_cylinders(&mut kernel);
    let solid_id = kernel.resolve_solid(solid).unwrap();
    let input_faces: HashSet<FaceId> =
        remus_topology::explorer::solid_faces(kernel.topo(), solid_id)
            .unwrap()
            .into_iter()
            .collect();

    // Exact-only: the NURBS wall is built, found, rolled back and refused.
    let before = live_counts(&kernel);
    let before_faces = remus_topology::explorer::solid_faces(kernel.topo(), solid_id).unwrap();
    let before_volume = volume(&kernel, solid);
    let refused = envelope(kernel.fillet_detailed_impl(solid, &[saddle], 0.5, true));
    assert_eq!(refused["status"], "error", "{refused}");
    assert_eq!(refused["code"], "exact_only_unattainable");
    assert_eq!(refused["category"], "quality_refused");
    assert_eq!(refused["details"]["operation"], "fillet");
    assert_eq!(refused["details"]["engine"], "walking");
    assert!(refused["details"]["approximateFaceCount"].as_u64().unwrap() >= 1);
    assert!(refused["value"].is_null());
    assert_eq!(
        live_counts(&kernel),
        before,
        "exact-only refusal must roll back"
    );
    assert_eq!(
        remus_topology::explorer::solid_faces(kernel.topo(), solid_id).unwrap(),
        before_faces,
        "the input solid keeps its exact face list"
    );
    assert!((volume(&kernel, solid) - before_volume).abs() < 1e-12);

    // Permissive: the same call commits and names every new NURBS face.
    let disclosed = envelope(kernel.fillet_detailed_impl(solid, &[saddle], 0.5, false));
    assert_eq!(disclosed["status"], "ok", "{disclosed}");
    assert_eq!(disclosed["details"]["quality"], "approximate");
    assert_eq!(disclosed["details"]["engine"], "walking");
    let result = kernel.resolve_solid(handle(&disclosed["value"])).unwrap();
    let approximate: HashSet<u32> = disclosed["details"]["approximateFaces"]
        .as_array()
        .unwrap()
        .iter()
        .map(handle)
        .collect();
    let new_nurbs: HashSet<u32> = remus_topology::explorer::solid_faces(kernel.topo(), result)
        .unwrap()
        .into_iter()
        .filter(|face| {
            !input_faces.contains(face)
                && matches!(
                    kernel.topo().face(*face).unwrap().surface(),
                    FaceSurface::Nurbs(_)
                )
        })
        .map(face_id_to_u32)
        .collect();
    assert!(!approximate.is_empty());
    assert_eq!(approximate, new_nurbs, "every new NURBS face is disclosed");

    // The batch twin, replayed on an identical kernel, is the same envelope.
    let mut batch_kernel = RemusKernel::new();
    let (batch_solid, batch_saddle) = crossed_cylinders(&mut batch_kernel);
    assert_eq!((batch_solid, batch_saddle), (solid, saddle));
    let batch = batch_v2(
        &mut batch_kernel,
        &json!([
            {"op": "filletDetailed", "args": {"solid": solid, "edges": [saddle], "radius": 0.5, "exactOnly": true}},
            {"op": "filletDetailed", "args": {"solid": solid, "edges": [saddle], "radius": 0.5}},
        ]),
    );
    assert_eq!(batch[0]["ok"], refused);
    assert_eq!(batch[1]["ok"], disclosed);
}

/// A `loft_smooth` solid with four curved NURBS side walls and planar caps
/// (the fixture `shell_op`'s own NURBS-policy test uses).
fn nurbs_loft(kernel: &mut RemusKernel) -> u32 {
    fn square_at(topo: &mut Topology, size: f64, z: f64) -> FaceId {
        let half = size / 2.0;
        let vertices: Vec<_> = [(-half, -half), (half, -half), (half, half), (-half, half)]
            .iter()
            .map(|&(x, y)| topo.add_vertex(Vertex::new(Point3::new(x, y, z), 1e-7)))
            .collect();
        let edges: Vec<_> = (0..4)
            .map(|i| {
                topo.add_edge(Edge::new(
                    vertices[i],
                    vertices[(i + 1) % 4],
                    EdgeCurve::Line,
                ))
            })
            .collect();
        let wire = topo.add_wire(
            Wire::new(
                edges
                    .iter()
                    .map(|&edge| OrientedEdge::new(edge, true))
                    .collect(),
                true,
            )
            .unwrap(),
        );
        topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: z,
            },
        ))
    }

    let topo = kernel.topo_mut();
    let profiles = [
        square_at(topo, 6.0, 0.0),
        square_at(topo, 3.0, 5.0),
        square_at(topo, 6.0, 10.0),
    ];
    solid_id_to_u32(remus_operations::loft::loft_smooth(topo, &profiles).unwrap())
}

fn nurbs_face_handles(kernel: &RemusKernel, solid: u32) -> Vec<u32> {
    let solid_id = kernel.resolve_solid(solid).unwrap();
    remus_topology::explorer::solid_faces(kernel.topo(), solid_id)
        .unwrap()
        .into_iter()
        .filter(|face| {
            matches!(
                kernel.topo().face(*face).unwrap().surface(),
                FaceSurface::Nurbs(_)
            )
        })
        .map(face_id_to_u32)
        .collect()
}

#[test]
fn shell_twin_keeps_the_legacy_exact_only_refusal_and_discloses_opt_in() {
    let mut kernel = RemusKernel::new();
    let solid = nurbs_loft(&mut kernel);
    let nurbs = nurbs_face_handles(&kernel, solid);
    assert_eq!(nurbs.len(), 4);

    // Exact-only by default, like `shell`: the same refusal, rolled back.
    let before = counts(&kernel);
    let refused = envelope(kernel.shell_detailed_impl(solid, 0.3, &[], None));
    assert_eq!(refused["status"], "error", "{refused}");
    assert!(
        refused["details"]["message"]
            .as_str()
            .unwrap()
            .contains("NURBS")
    );
    assert_eq!(counts(&kernel), before);
    let legacy = batch_v2(
        &mut kernel,
        &json!([{"op": "shell", "args": {"solid": solid, "thickness": 0.3}}]),
    );
    let legacy_error = &legacy[0]["error"];
    assert_eq!(refused["code"].as_str().unwrap(), v2_code(legacy_error));
    assert_eq!(refused["category"], legacy_error["category"]);

    // Opt-in spacing commits the sampled inner skin and discloses it.
    let disclosed = envelope(kernel.shell_detailed_impl(solid, 0.3, &[], Some(0.1)));
    assert_eq!(disclosed["status"], "ok", "{disclosed}");
    assert_eq!(disclosed["details"]["quality"], "approximate");
    assert_eq!(disclosed["details"]["deflection"], 0.1);
    let sampled: Vec<u32> = disclosed["details"]["sampledFaces"]
        .as_array()
        .unwrap()
        .iter()
        .map(handle)
        .collect();
    assert_eq!(
        sampled, nurbs,
        "sampledFaces are the input NURBS face handles"
    );

    let mut batch_kernel = RemusKernel::new();
    assert_eq!(nurbs_loft(&mut batch_kernel), solid);
    let batch = batch_v2(
        &mut batch_kernel,
        &json!([
            {"op": "shellDetailed", "args": {"solid": solid, "thickness": 0.3}},
            {"op": "shellDetailed", "args": {"solid": solid, "thickness": 0.3, "approximationSpacing": 0.1}},
        ]),
    );
    assert_eq!(batch[0]["ok"], refused);
    assert_eq!(batch[1]["ok"], disclosed);
}

/// A 10 x 10 x 6 box with a blind r1.5 pocket from its top (floor at 3.25)
/// and one from its bottom (roof at 2.75), 0.5 apart (B369).
fn opposed_pockets(kernel: &mut RemusKernel) -> u32 {
    use remus_math::mat::Mat4;
    use remus_operations::boolean::{BooleanOp, boolean};
    use remus_operations::primitives::{make_box, make_cylinder};
    use remus_operations::transform::transform_solid;

    let topo = kernel.topo_mut();
    let stock = make_box(topo, 10.0, 10.0, 6.0).unwrap();
    let top = make_cylinder(topo, 1.5, 3.75).unwrap();
    transform_solid(topo, top, &Mat4::translation(4.75, 5.0, 3.25)).unwrap();
    let body = boolean(topo, BooleanOp::Cut, stock, top).unwrap();
    let bottom = make_cylinder(topo, 1.5, 3.75).unwrap();
    transform_solid(topo, bottom, &Mat4::translation(5.25, 5.0, -1.0)).unwrap();
    solid_id_to_u32(boolean(topo, BooleanOp::Cut, body, bottom).unwrap())
}

/// Past half the web the pockets' widened skins cross: the shell twin, the
/// legacy batch op and the batch twin all refuse alike and roll back, while
/// a legal thickness still hollows.
#[test]
fn shell_twin_refuses_a_crossing_cavity_skin_like_the_legacy_op() {
    let mut kernel = RemusKernel::new();
    let solid = opposed_pockets(&mut kernel);
    let before = live_counts(&kernel);

    let refused = envelope(kernel.shell_detailed_impl(solid, 0.4, &[], None));
    assert_eq!(refused["status"], "error", "{refused}");
    assert!(
        refused["details"]["message"]
            .as_str()
            .unwrap()
            .contains("cavity skin crosses itself"),
        "{refused}"
    );
    assert_eq!(live_counts(&kernel), before);
    let legacy = batch_v2(
        &mut kernel,
        &json!([{"op": "shell", "args": {"solid": solid, "thickness": 0.4}}]),
    );
    let legacy_error = &legacy[0]["error"];
    assert_eq!(refused["code"].as_str().unwrap(), v2_code(legacy_error));
    assert_eq!(refused["category"], legacy_error["category"]);
    assert_eq!(live_counts(&kernel), before);

    let batch = batch_v2(
        &mut kernel,
        &json!([{"op": "shellDetailed", "args": {"solid": solid, "thickness": 0.4}}]),
    );
    assert_eq!(batch[0]["ok"], refused);
    assert_eq!(live_counts(&kernel), before);

    let built = envelope(kernel.shell_detailed_impl(solid, 0.2, &[], None));
    assert_eq!(built["status"], "ok", "{built}");
}

#[test]
fn offset_exact_only_refuses_sampled_nurbs_before_touching_topology() {
    let mut kernel = RemusKernel::new();
    let solid = nurbs_loft(&mut kernel);
    let nurbs = nurbs_face_handles(&kernel, solid);
    let before = counts(&kernel);

    let refused = envelope(kernel.offset_detailed_impl(solid, 0.3, true));
    assert_eq!(refused["status"], "error", "{refused}");
    assert_eq!(refused["code"], "exact_only_unattainable");
    assert_eq!(refused["category"], "quality_refused");
    assert_eq!(refused["details"]["operation"], "offset");
    let sampled: Vec<u32> = refused["details"]["sampledFaces"]
        .as_array()
        .unwrap()
        .iter()
        .map(handle)
        .collect();
    assert_eq!(sampled, nurbs);
    assert_eq!(counts(&kernel), before);

    // Without exactOnly the engine runs and refuses on its own terms (the
    // offset intersector has no NURBS pair yet); that refusal is the legacy
    // op's and is rolled back too.
    let engine = envelope(kernel.offset_detailed_impl(solid, 0.3, false));
    assert_eq!(engine["status"], "error", "{engine}");
    assert_eq!(counts(&kernel), before);
    let legacy = batch_v2(
        &mut kernel,
        &json!([{"op": "offsetSolid", "args": {"solid": solid, "distance": 0.3}}]),
    );
    let legacy_error = &legacy[0]["error"];
    assert_eq!(engine["code"].as_str().unwrap(), v2_code(legacy_error));
    assert_eq!(engine["category"], legacy_error["category"]);

    let batch = batch_v2(
        &mut kernel,
        &json!([
            {"op": "offsetDetailed", "args": {"solid": solid, "distance": 0.3, "exactOnly": true}},
            {"op": "offsetDetailed", "args": {"solid": solid, "distance": 0.3}},
        ]),
    );
    assert_eq!(batch[0]["ok"], refused);
    assert_eq!(batch[1]["ok"], engine);
    assert_eq!(counts(&kernel), before);
}

// ── Blend variants: filletV2, chamferV2, chamferDistanceAngle, filletVariable ──

/// The walking-engine blend variants over the 10³ box's first edge.
#[derive(Clone, Copy, Debug)]
enum Variant {
    FilletV2,
    ChamferV2,
    ChamferDistanceAngle,
}

impl Variant {
    const ALL: [Self; 3] = [Self::FilletV2, Self::ChamferV2, Self::ChamferDistanceAngle];
    const ANGLE: f64 = 0.5;

    const fn detailed_op(self) -> &'static str {
        match self {
            Self::FilletV2 => "filletV2Detailed",
            Self::ChamferV2 => "chamferV2Detailed",
            Self::ChamferDistanceAngle => "chamferDistanceAngleDetailed",
        }
    }

    const fn legacy_op(self) -> &'static str {
        match self {
            Self::FilletV2 => "filletV2",
            Self::ChamferV2 => "chamferV2",
            Self::ChamferDistanceAngle => "chamferDistanceAngle",
        }
    }

    fn args(self, solid: u32, edge: u32) -> Value {
        match self {
            Self::FilletV2 => json!({"solid": solid, "edges": [edge], "radius": 1.0}),
            Self::ChamferV2 => json!({"solid": solid, "edges": [edge], "d1": 1.0, "d2": 2.0}),
            Self::ChamferDistanceAngle => {
                json!({"solid": solid, "edges": [edge], "distance": 1.0, "angle": Self::ANGLE})
            }
        }
    }

    fn direct(self, kernel: &mut RemusKernel, solid: u32, edge: u32, exact_only: bool) -> Value {
        envelope(match self {
            Self::FilletV2 => kernel.fillet_v2_detailed_impl(solid, &[edge], 1.0, exact_only),
            Self::ChamferV2 => {
                kernel.chamfer_v2_detailed_impl(solid, &[edge], 1.0, 2.0, exact_only)
            }
            Self::ChamferDistanceAngle => kernel.chamfer_distance_angle_detailed_impl(
                solid,
                &[edge],
                1.0,
                Self::ANGLE,
                exact_only,
            ),
        })
    }

    const fn engine(self) -> &'static str {
        match self {
            Self::FilletV2 => "rollingBall",
            Self::ChamferV2 | Self::ChamferDistanceAngle => "planarBevel",
        }
    }

    /// Closed-form volume on the 10³ box.
    fn expected_volume(self) -> f64 {
        match self {
            Self::FilletV2 => (1.0 - std::f64::consts::FRAC_PI_4).mul_add(-10.0, 1000.0),
            Self::ChamferV2 => 1000.0 - 0.5 * 1.0 * 2.0 * 10.0,
            Self::ChamferDistanceAngle => 1000.0 - 0.5 * Self::ANGLE.tan() * 10.0,
        }
    }
}

#[test]
fn exact_blend_variants_match_both_batch_contracts_and_the_legacy_geometry() {
    for variant in Variant::ALL {
        for exact_only in [false, true] {
            let (mut kernel, solid, edge, _) = box_kernel();
            let direct = variant.direct(&mut kernel, solid, edge, exact_only);
            assert_eq!(direct["status"], "ok", "{variant:?}: {direct}");
            assert!(direct["code"].is_null());
            assert_eq!(
                direct["details"]["quality"], "exact",
                "{variant:?}: {direct}"
            );
            assert_eq!(direct["details"]["engine"], variant.engine(), "{variant:?}");
            let result = handle(&direct["value"]);
            let direct_volume = volume(&kernel, result);
            assert!(
                (direct_volume - variant.expected_volume()).abs() < 1e-6,
                "{variant:?}: volume {direct_volume} vs {}",
                variant.expected_volume()
            );

            let mut args = variant.args(solid, edge);
            if exact_only {
                args["exactOnly"] = json!(true);
            }
            let ops = json!([
                {"op": "makeBox", "args": {"width": 10, "height": 10, "depth": 10}},
                {"op": variant.detailed_op(), "args": args},
            ]);
            let v2 = batch_v2(&mut RemusKernel::new(), &ops);
            assert_eq!(
                v2[1]["ok"], direct,
                "{variant:?}: direct/executeBatchV2 parity"
            );
            let legacy = batch_legacy(&mut RemusKernel::new(), &ops);
            assert_eq!(
                legacy[1]["ok"], direct,
                "{variant:?}: direct/executeBatch parity"
            );

            let (mut legacy_kernel, ..) = box_kernel();
            let legacy = batch_v2(
                &mut legacy_kernel,
                &json!([{"op": variant.legacy_op(), "args": variant.args(solid, edge)}]),
            );
            let legacy_solid = handle(&legacy[0]["ok"]);
            assert_eq!(legacy_solid, result, "{variant:?}: same handle allocation");
            assert!((volume(&legacy_kernel, legacy_solid) - direct_volume).abs() < 1e-9);
        }
    }
}

#[test]
fn blend_variant_refusals_match_legacy_batch_v2_and_mutate_nothing() {
    for variant in Variant::ALL {
        let (mut kernel, solid, edge, _) = box_kernel();
        let mut cases = vec![
            ("invalid solid", variant.args(u32::MAX, edge)),
            ("invalid edge", variant.args(solid, u32::MAX)),
            ("oversized", {
                let mut args = variant.args(solid, edge);
                for key in ["radius", "d1", "d2", "distance"] {
                    if args.get(key).is_some() {
                        args[key] = json!(20.0);
                    }
                }
                args
            }),
        ];
        if matches!(variant, Variant::ChamferDistanceAngle) {
            let mut args = variant.args(solid, edge);
            args["angle"] = json!(std::f64::consts::FRAC_PI_2);
            cases.push(("right angle", args));
        }
        for (label, args) in cases {
            let before = counts(&kernel);
            let batch = batch_v2(
                &mut kernel,
                &json!([{"op": variant.detailed_op(), "args": args}]),
            );
            let direct = &batch[0]["ok"];
            assert_eq!(direct["status"], "error", "{variant:?}/{label}: {batch}");
            assert!(direct["value"].is_null());
            assert_eq!(direct["details"]["operation"], variant.legacy_op());
            assert_eq!(counts(&kernel), before, "{variant:?}/{label}: mutated");

            let legacy = batch_v2(
                &mut kernel,
                &json!([{"op": variant.legacy_op(), "args": args}]),
            );
            let legacy_error = &legacy[0]["error"];
            assert_eq!(
                direct["code"].as_str().unwrap(),
                v2_code(legacy_error),
                "{variant:?}/{label}: detailed={direct} legacy={legacy_error}"
            );
            assert_eq!(
                direct["category"], legacy_error["category"],
                "{variant:?}/{label}"
            );
            assert_eq!(counts(&kernel), before);
        }
    }
}

#[test]
fn walking_variant_exact_only_refuses_the_saddle_wall_with_rollback() {
    let mut kernel = RemusKernel::new();
    let (solid, saddle) = crossed_cylinders(&mut kernel);
    let solid_id = kernel.resolve_solid(solid).unwrap();
    let before = live_counts(&kernel);
    let before_faces = remus_topology::explorer::solid_faces(kernel.topo(), solid_id).unwrap();
    let refused = envelope(kernel.fillet_v2_detailed_impl(solid, &[saddle], 0.5, true));
    assert_eq!(refused["status"], "error", "{refused}");
    assert_eq!(refused["code"], "exact_only_unattainable");
    assert_eq!(refused["category"], "quality_refused");
    assert_eq!(refused["details"]["operation"], "filletV2");
    assert_eq!(refused["details"]["engine"], "walking");
    assert_eq!(live_counts(&kernel), before);
    assert_eq!(
        remus_topology::explorer::solid_faces(kernel.topo(), solid_id).unwrap(),
        before_faces
    );
}

/// A constant-law variable fillet runs the variable engine. Its wall is a
/// NURBS net, recorded as the exact rolling ball it is
/// (`ExactForm::VariableRollingBall`).
fn variable_spec(edge: u32) -> Value {
    json!({"edge": edge, "law": "constant", "start": 1.0, "end": 1.0})
}

#[test]
fn variable_fillet_reports_its_exact_wall_and_exact_only_accepts_it() {
    let (mut kernel, solid, edge, _) = box_kernel();
    let solid_id = kernel.resolve_solid(solid).unwrap();
    let input_faces: HashSet<FaceId> =
        remus_topology::explorer::solid_faces(kernel.topo(), solid_id)
            .unwrap()
            .into_iter()
            .collect();

    let exact_only =
        envelope(kernel.fillet_variable_detailed_impl(solid, &[variable_spec(edge)], true));
    assert_eq!(exact_only["status"], "ok", "{exact_only}");
    assert_eq!(exact_only["details"]["quality"], "exact", "{exact_only}");
    assert!(
        exact_only["details"]["approximateFaces"]
            .as_array()
            .is_none_or(Vec::is_empty),
        "{exact_only}"
    );
    assert!(exact_only["details"].get("engine").is_none());
    let result = kernel.resolve_solid(handle(&exact_only["value"])).unwrap();
    let walls: Vec<_> = remus_topology::explorer::solid_faces(kernel.topo(), result)
        .unwrap()
        .into_iter()
        .filter(|face| !input_faces.contains(face))
        .filter_map(|face| match kernel.topo().face(face).unwrap().surface() {
            FaceSurface::Nurbs(surface) => Some(surface.exact_form()),
            _ => None,
        })
        .collect();
    assert_eq!(
        walls,
        vec![Some(
            remus_math::nurbs::surface::ExactForm::VariableRollingBall
        )]
    );
    // The rounded box's closed form: a 10-long edge loses (1 − π/4)·r².
    let exact = (1.0 - std::f64::consts::FRAC_PI_4).mul_add(-10.0, 1000.0);
    assert!((volume(&kernel, handle(&exact_only["value"])) - exact).abs() < 1e-6);

    // The same body behind the batch op, and the same solid as legacy
    // `filletVariable` when replayed on identical kernels.
    let (mut disclosed_kernel, ..) = box_kernel();
    let disclosed = envelope(disclosed_kernel.fillet_variable_detailed_impl(
        solid,
        &[variable_spec(edge)],
        false,
    ));
    assert_eq!(disclosed["details"]["quality"], "exact", "{disclosed}");
    let (mut batch_kernel, ..) = box_kernel();
    let batch = batch_v2(
        &mut batch_kernel,
        &json!([
            {"op": "filletVariableDetailed", "args": {"solid": solid, "specs": [variable_spec(edge)], "exactOnly": true}},
        ]),
    );
    assert_eq!(batch[0]["ok"], exact_only);

    let (mut fresh, ..) = box_kernel();
    let fresh_result =
        envelope(fresh.fillet_variable_detailed_impl(solid, &[variable_spec(edge)], false));
    let (mut legacy_kernel, ..) = box_kernel();
    let legacy = batch_v2(
        &mut legacy_kernel,
        &json!([{"op": "filletVariable", "args": {"solid": solid, "specs": [variable_spec(edge)]}}]),
    );
    let legacy_solid = handle(&legacy[0]["ok"]);
    assert_eq!(legacy_solid, handle(&fresh_result["value"]));
    assert!((volume(&legacy_kernel, legacy_solid) - volume(&fresh, legacy_solid)).abs() < 1e-9);
}

#[test]
fn variable_fillet_spec_refusals_match_legacy_batch_v2() {
    let (mut kernel, solid, edge, _) = box_kernel();
    for (label, specs) in [
        (
            "missing edge",
            json!([{"law": "constant", "start": 1.0, "end": 1.0}]),
        ),
        ("invalid edge", json!([variable_spec(u32::MAX)])),
        (
            "malformed setback",
            json!([{"edge": edge, "law": "constant", "start": 1.0, "end": 1.0, "startSetback": "far"}]),
        ),
        // B63 closed: the variable engine now refuses a radius wider than
        // its support faces with the walking engine's cliff diagnostic.
        (
            "oversized radius",
            json!([{"edge": edge, "law": "constant", "start": 20.0, "end": 20.0}]),
        ),
    ] {
        let before = counts(&kernel);
        let direct =
            envelope(kernel.fillet_variable_detailed_impl(solid, specs.as_array().unwrap(), false));
        assert_eq!(direct["status"], "error", "{label}: {direct}");
        if label == "oversized radius" {
            assert_eq!(direct["code"], "cliff-encountered", "{direct}");
            // A support-face overflow is a capability boundary, not a fault.
            assert_eq!(direct["category"], "unsupported", "{direct}");
            // The measured limit travels as data beside the sentence.
            assert_eq!(
                direct["details"]["kernelCode"], "cliff-encountered",
                "{direct}"
            );
            assert_eq!(direct["details"]["requestedRadius"], 20.0, "{direct}");
            assert!(
                (direct["details"]["availableRadius"].as_f64().unwrap() - 10.0).abs() < 1e-9,
                "{direct}"
            );
        }
        assert_eq!(counts(&kernel), before, "{label}: mutated");
        let legacy = batch_v2(
            &mut kernel,
            &json!([{"op": "filletVariable", "args": {"solid": solid, "specs": specs}}]),
        );
        let legacy_error = &legacy[0]["error"];
        assert_eq!(
            direct["code"].as_str().unwrap(),
            v2_code(legacy_error),
            "{label}"
        );
        assert_eq!(direct["category"], legacy_error["category"], "{label}");
        let batch = batch_v2(
            &mut kernel,
            &json!([{"op": "filletVariableDetailed", "args": {"solid": solid, "specs": specs}}]),
        );
        assert_eq!(batch[0]["ok"], direct, "{label}: batch twin parity");
    }
    // A missing spec array is a batch argument error, like the legacy op.
    let response = batch_v2(
        &mut kernel,
        &json!([{"op": "filletVariableDetailed", "args": {"solid": solid}}]),
    );
    assert_eq!(response[0]["error"]["code"], "invalid_argument");
}

/// The consumer's sphere (r 73.5, centred at (25.5, −1.5, 0)) combined by
/// `op` with an r 6 cylinder rising from z = 58 off the sphere's polar axis:
/// `fuse` leaves a protruding boss, `cut` a blind bore. Returns the solid and
/// its cylindrical wall.
fn sphere_with_cylinder(kernel: &mut RemusKernel, op: &str) -> (u32, u32) {
    sphere_with_cylinder_at(kernel, op, 73.5, [25.5, -1.5], [35.5, 3.5, 58.0], 64.1)
}

fn sphere_with_cylinder_at(
    kernel: &mut RemusKernel,
    op: &str,
    sphere_radius: f64,
    sphere_center: [f64; 2],
    cylinder_base: [f64; 3],
    cylinder_height: f64,
) -> (u32, u32) {
    let response = batch_v2(
        kernel,
        &json!([
            {"op": "makeSphere", "args": {"radius": sphere_radius}},
            {"op": "transform", "args": {"solid": 0, "matrix": [
                1, 0, 0, sphere_center[0],
                0, 1, 0, sphere_center[1],
                0, 0, 1, 0,
                0, 0, 0, 1
            ]}},
            {"op": "makeCylinder", "args": {"radius": 6, "height": cylinder_height}},
            {"op": "transform", "args": {"solid": 1, "matrix": [
                1, 0, 0, cylinder_base[0],
                0, 1, 0, cylinder_base[1],
                0, 0, 1, cylinder_base[2],
                0, 0, 0, 1
            ]}},
            {"op": op, "args": {"solidA": 0, "solidB": 1}},
        ]),
    );
    let solid = handle(&response[4]["ok"]);
    let solid_id = kernel.resolve_solid(solid).unwrap();
    let topo = kernel.topo();
    let walls: Vec<_> = remus_topology::explorer::solid_faces(topo, solid_id)
        .unwrap()
        .into_iter()
        .filter(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
        .collect();
    assert_eq!(walls.len(), 1, "{op}: one cylindrical wall");
    (solid, face_id_to_u32(walls[0]))
}

fn solid_face_handles(kernel: &RemusKernel, solid: u32) -> Vec<u32> {
    let solid_id = kernel.resolve_solid(solid).unwrap();
    remus_topology::explorer::solid_faces(kernel.topo(), solid_id)
        .unwrap()
        .into_iter()
        .map(face_id_to_u32)
        .collect()
}

/// Shared assertions for an `unsupported_move_face` resize refusal: the
/// direct twin returns it as data with the topology unchanged, both batch
/// contracts' twin op return the identical envelope, and the legacy op's
/// `executeBatchV2` error carries the same code, category and typed cause.
fn assert_typed_resize_refusal(
    build: fn(&mut RemusKernel) -> (u32, u32),
    radii: [f64; 2],
    reason: &str,
    neighbor: Option<&str>,
) {
    for radius in radii {
        let mut kernel = RemusKernel::new();
        let (solid, wall) = build(&mut kernel);
        let op = "witness";
        let before = counts(&kernel);
        let faces = solid_face_handles(&kernel, solid);
        let source_volume = volume(&kernel, solid);

        let direct = envelope(kernel.resize_cylindrical_face_detailed_impl(solid, wall, radius));
        let context = format!("{op} r{radius}: {direct}");
        assert_eq!(direct["status"], "error", "{context}");
        assert!(direct["value"].is_null(), "{context}");
        assert_eq!(direct["code"], "unsupported_move_face", "{context}");
        assert_eq!(direct["category"], "unsupported", "{context}");
        let details = &direct["details"];
        assert_eq!(details["kernelCode"], "unsupported_move_face", "{context}");
        assert_eq!(details["reason"], reason, "{context}");
        assert_eq!(details["surfaceType"], "cylinder", "{context}");
        assert_eq!(details["operation"], "resizeCylindricalFace", "{context}");
        if let Some(surface) = neighbor {
            assert_eq!(details["neighborSurfaceType"], surface, "{context}");
            let face = handle(&details["neighborFace"]);
            assert!(
                faces.contains(&face),
                "{context}: neighbour is an input face"
            );
            let face_id = kernel.resolve_face(face).unwrap();
            assert_eq!(
                kernel.topo().face(face_id).unwrap().surface().type_tag(),
                surface,
                "{context}"
            );
        } else {
            assert!(details["neighborSurfaceType"].is_null(), "{context}");
            assert!(details["neighborFace"].is_null(), "{context}");
        }

        // The refusal left the input exactly as it was.
        assert_eq!(counts(&kernel), before, "{context}: topology changed");
        assert_eq!(solid_face_handles(&kernel, solid), faces, "{context}");
        assert!(
            (volume(&kernel, solid) - source_volume).abs() < 1e-9,
            "{context}: source volume changed"
        );

        // Both batch contracts return the identical envelope.
        let args = json!({"solid": solid, "face": wall, "radius": radius});
        let v2 = batch_v2(
            &mut kernel,
            &json!([{"op": "resizeCylindricalFaceDetailed", "args": args}]),
        );
        assert_eq!(v2[0]["ok"], direct, "{context}: executeBatchV2 parity");
        let legacy = batch_legacy(
            &mut kernel,
            &json!([{"op": "resizeCylindricalFaceDetailed", "args": args}]),
        );
        assert_eq!(legacy[0]["ok"], direct, "{context}: executeBatch parity");
        assert_eq!(counts(&kernel), before, "{context}: batch twin mutated");

        // The legacy op projects the same typed refusal on executeBatchV2
        // (surface types only: it has no input-face check for handles).
        let legacy_v2 = batch_v2(
            &mut kernel,
            &json!([{"op": "resizeCylindricalFace", "args": args}]),
        );
        let error = &legacy_v2[0]["error"];
        assert_eq!(error["code"], "operation_failed", "{context}: {error}");
        assert_eq!(error["category"], "unsupported", "{context}: {error}");
        assert_eq!(v2_code(error), "unsupported_move_face", "{context}");
        assert_eq!(error["details"]["reason"], reason, "{context}");
        assert_eq!(error["details"]["surfaceType"], "cylinder", "{context}");
        assert_eq!(
            error["details"]["neighborSurfaceType"].as_str(),
            neighbor,
            "{context}"
        );
        assert_eq!(error["details"]["message"], Value::Null, "{context}");
        assert_eq!(error["message"], details["message"], "{context}");
    }
}

/// The sphere boss after an r 2 fillet on its seam: one sampled (NURBS)
/// rolling-ball band with no exact form.
fn blended_sphere_boss(kernel: &mut RemusKernel) -> (u32, u32) {
    let (solid, _) = sphere_with_cylinder(kernel, "fuse");
    let solid_id = kernel.resolve_solid(solid).unwrap();
    let topo = kernel.topo();
    let seam: Vec<u32> = remus_topology::explorer::edge_to_face_map(topo, solid_id)
        .unwrap()
        .iter()
        .filter(|(_, faces)| {
            let tags: Vec<_> = faces
                .iter()
                .map(|&face| topo.face(face).unwrap().surface().type_tag())
                .collect();
            tags.contains(&"cylinder") && tags.contains(&"sphere")
        })
        .map(|(&edge, _)| edge_id_to_u32(topo.edge_id_from_index(edge).unwrap()))
        .collect();
    let response = batch_v2(
        kernel,
        &json!([{"op": "fillet", "args": {"solid": solid, "radius": 2.0, "edges": seam}}]),
    );
    let blended = handle(&response[0]["ok"]);
    (blended, only_cylinder(kernel, blended))
}

/// A 40×40×10 plate whose origin corner is cut by an r 10 cylinder: a
/// concave quarter wall (partial and facing into the material).
fn corner_notched_plate(kernel: &mut RemusKernel) -> (u32, u32) {
    let response = batch_v2(
        kernel,
        &json!([
            {"op": "makeBox", "args": {"width": 40, "height": 40, "depth": 10}},
            {"op": "makeCylinder", "args": {"radius": 10, "height": 10}},
            {"op": "cut", "args": {"solidA": 0, "solidB": 1}},
        ]),
    );
    let solid = handle(&response[2]["ok"]);
    (solid, only_cylinder(kernel, solid))
}

fn only_cylinder(kernel: &RemusKernel, solid: u32) -> u32 {
    let solid_id = kernel.resolve_solid(solid).unwrap();
    let topo = kernel.topo();
    let walls: Vec<_> = remus_topology::explorer::solid_faces(topo, solid_id)
        .unwrap()
        .into_iter()
        .filter(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
        .collect();
    assert_eq!(walls.len(), 1, "one cylindrical wall");
    face_id_to_u32(walls[0])
}

/// Without `allowApproximate` the twin refuses the freeform seam band as a
/// quality decision (it could only be rebuilt approximately), leaves the
/// input untouched, and both batch contracts agree; the legacy op keeps its
/// established typed neighbour refusal.
#[test]
fn resize_twin_refuses_the_approximate_seam_reblend_without_permission() {
    for radius in [5.0, 7.0] {
        let mut kernel = RemusKernel::new();
        let (solid, wall) = blended_sphere_boss(&mut kernel);
        let before = counts(&kernel);
        let faces = solid_face_handles(&kernel, solid);
        let direct = envelope(kernel.resize_cylindrical_face_detailed_impl(solid, wall, radius));
        let context = format!("r{radius}: {direct}");
        assert_eq!(direct["status"], "error", "{context}");
        assert!(direct["value"].is_null(), "{context}");
        assert_eq!(direct["category"], "quality_refused", "{context}");
        let details = &direct["details"];
        assert_eq!(
            details["kernelCode"], "exact_only_unattainable",
            "{context}"
        );
        assert_eq!(
            details["reason"], "approximate_reblend_not_permitted",
            "{context}"
        );
        assert_eq!(details["operation"], "resizeCylindricalFace", "{context}");
        assert_eq!(counts(&kernel), before, "{context}: topology changed");
        assert_eq!(solid_face_handles(&kernel, solid), faces, "{context}");

        let args = json!({"solid": solid, "face": wall, "radius": radius});
        let ops = json!([{"op": "resizeCylindricalFaceDetailed", "args": args}]);
        assert_eq!(
            batch_v2(&mut kernel, &ops)[0]["ok"],
            direct,
            "{context}: v2 parity"
        );
        assert_eq!(
            batch_legacy(&mut kernel, &ops)[0]["ok"],
            direct,
            "{context}: legacy parity"
        );
        let legacy = batch_v2(
            &mut kernel,
            &json!([{"op": "resizeCylindricalFace", "args": args}]),
        );
        let error = &legacy[0]["error"];
        assert_eq!(error["category"], "unsupported", "{context}: {error}");
        assert_eq!(v2_code(error), "unsupported_move_face", "{context}");
        assert_eq!(
            error["details"]["reason"], "unsupported_neighbor",
            "{context}"
        );
        assert_eq!(
            error["details"]["neighborSurfaceType"], "nurbs",
            "{context}"
        );
        assert_eq!(counts(&kernel), before, "{context}: batch mutated");
    }
}

/// With `allowApproximate: true` the wall resizes and the r 2 seam band is
/// rolled back on at the source band's quality, disclosed as approximate.
///
/// Oracles: the sharp body is the closed-form sphere plus the chord-
/// integrated boss sleeve ([`sphere_body_volume`]); the band's fill is held
/// to a BOUNDED INTERVAL around the quarter-round Pappus section
/// `2π·ρ·r²(1 − π/4)` at the wall radius, within a factor of three either
/// way (the seam's dihedral departs from 90° by up to ~20° here). The
/// native suite `reblend_cylinder_sphere_seam` holds the band to a direct
/// rolling-ball integral instead.
#[test]
fn resize_twin_reblends_the_sphere_boss_seam_fillet_with_permission() {
    for radius in [5.0, 7.0] {
        let mut kernel = RemusKernel::new();
        let (solid, wall) = blended_sphere_boss(&mut kernel);
        let band = solid_face_handles(&kernel, solid)
            .into_iter()
            .filter(|&face| {
                let face = kernel.resolve_face(face).unwrap();
                matches!(
                    kernel.topo().face(face).unwrap().surface(),
                    FaceSurface::Nurbs(_)
                )
            })
            .collect::<Vec<_>>();
        assert_eq!(band.len(), 1, "one source band");
        let before = counts(&kernel);
        let source_volume = volume(&kernel, solid);
        let direct = envelope(
            kernel.resize_cylindrical_face_reblend_detailed_impl(solid, wall, radius, true),
        );
        let context = format!("r{radius}: {direct}");
        assert_eq!(direct["status"], "ok", "{context}");
        let details = &direct["details"];
        assert_eq!(details["quality"], "approximate", "{context}");
        assert_eq!(details["radius"], radius, "{context}");
        assert_eq!(
            details["approximateFaces"].as_array().map(Vec::len),
            Some(1),
            "{context}"
        );
        let reblend = &details["reblend"];
        assert!(
            (reblend["radius"].as_f64().unwrap() - 2.0).abs() < 1e-6,
            "{context}"
        );
        assert_eq!(reblend["sourceBand"], json!(band), "{context}");
        let source_deviation = reblend["sourceDeviation"].as_f64().unwrap();
        let result_deviation = reblend["resultDeviation"].as_f64().unwrap();
        assert!((0.0..0.04).contains(&source_deviation), "{context}");
        assert!((0.0..0.04).contains(&result_deviation), "{context}");

        let result = handle(&direct["value"]);
        let result_id = kernel.resolve_solid(result).unwrap();
        assert!(
            remus_operations::validate::validate_solid(kernel.topo(), result_id)
                .unwrap()
                .is_valid(),
            "{context}"
        );
        let resized = kernel.resolve_face(only_cylinder(&kernel, result)).unwrap();
        let FaceSurface::Cylinder(cylinder) = kernel.topo().face(resized).unwrap().surface() else {
            unreachable!()
        };
        assert!((cylinder.radius() - radius).abs() < 1e-12, "{context}");
        // The source is untouched and still measures the same.
        assert!(
            (volume(&kernel, solid) - source_volume).abs() < 1e-9,
            "{context}"
        );

        let fill = volume(&kernel, result) - sphere_body_volume("fuse", radius);
        let pappus = std::f64::consts::TAU * radius * 4.0 * (1.0 - std::f64::consts::FRAC_PI_4);
        assert!(
            fill > pappus / 3.0 && fill < 3.0 * pappus,
            "{context}: band fill {fill} outside [{}, {}]",
            pappus / 3.0,
            3.0 * pappus
        );

        let args =
            json!({"solid": solid, "face": wall, "radius": radius, "allowApproximate": true});
        for contract in ["v2", "legacy"] {
            let mut batch_kernel = RemusKernel::new();
            blended_sphere_boss(&mut batch_kernel);
            let ops = json!([{"op": "resizeCylindricalFaceDetailed", "args": args}]);
            let response = if contract == "v2" {
                batch_v2(&mut batch_kernel, &ops)
            } else {
                batch_legacy(&mut batch_kernel, &ops)
            };
            assert_eq!(
                response[0]["ok"], direct,
                "{context}: {contract} batch parity"
            );
        }
        assert_ne!(counts(&kernel), before, "{context}: result committed");
    }
}

#[test]
fn resize_twin_types_the_partial_inward_wall_refusal() {
    assert_typed_resize_refusal(
        corner_notched_plate,
        [8.0, 12.0],
        "partial_reversed_wall",
        None,
    );
}

/// The journaled resize reaches the same reversed-partial refusal through
/// its entity-evolution path and projects the same typed cause.
#[test]
fn journaled_resize_projects_the_partial_inward_wall_refusal() {
    let mut kernel = RemusKernel::new();
    let (solid, wall) = corner_notched_plate(&mut kernel);
    let response = batch_v2(
        &mut kernel,
        &json!([{"op": "resizeCylindricalFaceJournaled", "args": {
            "solid": solid, "face": wall, "radius": 12.0
        }}]),
    );
    let error = &response[0]["error"];
    assert_eq!(error["category"], "unsupported", "{response}");
    assert_eq!(v2_code(error), "unsupported_move_face", "{response}");
    assert_eq!(
        error["details"]["reason"], "partial_reversed_wall",
        "{response}"
    );
    assert_eq!(error["details"]["surfaceType"], "cylinder", "{response}");
}

/// Closed-form volume of the consumer body with wall radius `radius`: the
/// sphere plus (boss) or minus (bore) `∫∫ (t_top − t_bottom) dA` over the
/// wall's disk, by composite Simpson in ρ and the trapezoid rule in θ.
fn sphere_body_volume(op: &str, radius: f64) -> f64 {
    let top = |x: f64, y: f64| (73.5_f64.powi(2) - (x - 25.5).powi(2) - (y + 1.5).powi(2)).sqrt();
    let (panels, steps) = (400_u32, 720_u32);
    let h = radius / f64::from(panels);
    let mut integral = 0.0;
    for k in 0..steps {
        let (sin, cos) = (std::f64::consts::TAU * f64::from(k) / f64::from(steps)).sin_cos();
        let mut radial = 0.0;
        for i in 0..=panels {
            let rho = h * f64::from(i);
            let weight = if i == 0 || i == panels {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            let (x, y) = (35.5 + rho * cos, 3.5 + rho * sin);
            let height = if op == "fuse" {
                122.1 - top(x, y)
            } else {
                top(x, y) - 58.0
            };
            radial += weight * height * rho;
        }
        integral += radial * h / 3.0;
    }
    integral *= std::f64::consts::TAU / f64::from(steps);
    let sphere = 4.0 / 3.0 * std::f64::consts::PI * 73.5_f64.powi(3);
    if op == "fuse" {
        sphere + integral
    } else {
        sphere - integral
    }
}

/// The sphere boss and the blind bore resize both ways through the direct
/// twin, both batch contracts, the legacy op and the journaled op, all
/// agreeing with each other and with the closed-form volume.
#[test]
fn resize_twin_resizes_sphere_rimmed_walls_on_every_surface() {
    for op in ["fuse", "cut"] {
        for radius in [5.0, 7.0] {
            let context = format!("{op} r{radius}");
            let mut kernel = RemusKernel::new();
            let (solid, wall) = sphere_with_cylinder(&mut kernel, op);
            let before = solid_face_handles(&kernel, solid);
            let direct =
                envelope(kernel.resize_cylindrical_face_detailed_impl(solid, wall, radius));
            assert_eq!(direct["status"], "ok", "{context}: {direct}");
            assert_eq!(direct["details"]["quality"], "exact", "{context}: {direct}");
            assert_eq!(direct["details"]["radius"], radius, "{context}");
            let result = handle(&direct["value"]);
            assert_eq!(
                solid_face_handles(&kernel, solid),
                before,
                "{context}: input kept"
            );
            let result_volume = kernel.volume(result, 0.002).unwrap();
            let expected = sphere_body_volume(op, radius);
            assert!(
                (result_volume - expected).abs() <= 1e-4 * expected,
                "{context}: volume {result_volume} vs closed form {expected}"
            );
            let resized = kernel.resolve_face(only_cylinder(&kernel, result)).unwrap();
            let FaceSurface::Cylinder(cylinder) = kernel.topo().face(resized).unwrap().surface()
            else {
                unreachable!()
            };
            assert!((cylinder.radius() - radius).abs() < 1e-12, "{context}");

            let args = json!({"solid": solid, "face": wall, "radius": radius});
            for contract in ["v2", "legacy"] {
                let mut batch_kernel = RemusKernel::new();
                sphere_with_cylinder(&mut batch_kernel, op);
                let ops = json!([{"op": "resizeCylindricalFaceDetailed", "args": args}]);
                let response = if contract == "v2" {
                    batch_v2(&mut batch_kernel, &ops)
                } else {
                    batch_legacy(&mut batch_kernel, &ops)
                };
                assert_eq!(
                    response[0]["ok"], direct,
                    "{context}: {contract} batch parity"
                );
            }
            let mut legacy_kernel = RemusKernel::new();
            sphere_with_cylinder(&mut legacy_kernel, op);
            let legacy = batch_v2(
                &mut legacy_kernel,
                &json!([{"op": "resizeCylindricalFace", "args": args}]),
            );
            let legacy_result = handle(&legacy[0]["ok"]);
            assert_eq!(legacy_result, result, "{context}: same handle allocation");
            assert!(
                (volume(&legacy_kernel, legacy_result) - result_volume).abs() < 1e-9,
                "{context}: legacy geometry diverges"
            );

            let mut journal_kernel = RemusKernel::new();
            sphere_with_cylinder(&mut journal_kernel, op);
            let journaled = batch_v2(
                &mut journal_kernel,
                &json!([{"op": "resizeCylindricalFaceJournaled", "args": args}]),
            );
            assert!(journaled[0]["error"].is_null(), "{context}: {journaled}");
            let journaled_solid = handle(&journaled[0]["ok"]["solid"]);
            assert!(
                (volume(&journal_kernel, journaled_solid) - result_volume).abs() < 1e-9,
                "{context}: journaled geometry diverges: {journaled}"
            );
        }
    }
}

/// A 40×40×10 plate with an r 3 through bore at (20, 20), and the bore wall.
fn bored_plate(kernel: &mut RemusKernel) -> (u32, u32) {
    let response = batch_v2(
        kernel,
        &json!([
            {"op": "makeBox", "args": {"width": 40, "height": 40, "depth": 10}},
            {"op": "makeCylinder", "args": {"radius": 3, "height": 10}},
            {"op": "transform", "args": {"solid": 1, "matrix": [
                1, 0, 0, 20,
                0, 1, 0, 20,
                0, 0, 1, 0,
                0, 0, 0, 1
            ]}},
            {"op": "cut", "args": {"solidA": 0, "solidB": 1}},
        ]),
    );
    let solid = handle(&response[3]["ok"]);
    let solid_id = kernel.resolve_solid(solid).unwrap();
    let topo = kernel.topo();
    let bore = remus_topology::explorer::solid_faces(topo, solid_id)
        .unwrap()
        .into_iter()
        .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
        .expect("bore wall");
    (solid, face_id_to_u32(bore))
}

#[test]
fn resize_twin_matches_the_legacy_bore_resize_and_both_batches() {
    let expected = 40.0_f64.mul_add(400.0, -std::f64::consts::PI * 25.0 * 10.0);
    let mut kernel = RemusKernel::new();
    let (solid, bore) = bored_plate(&mut kernel);
    let direct = envelope(kernel.resize_cylindrical_face_detailed_impl(solid, bore, 5.0));
    assert_eq!(direct["status"], "ok", "{direct}");
    assert!(direct["code"].is_null(), "{direct}");
    assert_eq!(direct["details"]["quality"], "exact", "{direct}");
    assert_eq!(direct["details"]["radius"], 5.0, "{direct}");
    let result = handle(&direct["value"]);
    let direct_volume = volume(&kernel, result);
    assert!(
        (direct_volume - expected).abs() < 5.0,
        "volume {direct_volume} vs closed form {expected}"
    );

    // Same engine path as the legacy op: same handle, same geometry.
    let mut legacy_kernel = RemusKernel::new();
    let (legacy_solid, legacy_bore) = bored_plate(&mut legacy_kernel);
    assert_eq!((legacy_solid, legacy_bore), (solid, bore));
    let legacy = batch_v2(
        &mut legacy_kernel,
        &json!([{"op": "resizeCylindricalFace", "args": {
            "solid": solid, "face": bore, "radius": 5.0
        }}]),
    );
    let legacy_result = handle(&legacy[0]["ok"]);
    assert_eq!(legacy_result, result, "same handle allocation");
    assert!(
        (volume(&legacy_kernel, legacy_result) - direct_volume).abs() < 1e-9,
        "legacy and detailed geometry diverge"
    );
    assert_eq!(
        solid_face_handles(&legacy_kernel, legacy_result),
        solid_face_handles(&kernel, result)
    );

    // The batch twin returns the identical envelope under both contracts.
    for contract in ["v2", "legacy"] {
        let mut batch_kernel = RemusKernel::new();
        bored_plate(&mut batch_kernel);
        let ops = json!([{"op": "resizeCylindricalFaceDetailed", "args": {
            "solid": solid, "face": bore, "radius": 5.0
        }}]);
        let response = if contract == "v2" {
            batch_v2(&mut batch_kernel, &ops)
        } else {
            batch_legacy(&mut batch_kernel, &ops)
        };
        assert_eq!(response[0]["ok"], direct, "{contract}: batch twin parity");
    }
}

#[test]
fn resize_twin_argument_and_handle_refusals_are_data() {
    let mut kernel = RemusKernel::new();
    let (solid, bore) = bored_plate(&mut kernel);
    let before = counts(&kernel);
    for (radius, face, code) in [
        (0.0, bore, "invalid_argument"),
        (f64::NAN, bore, "invalid_argument"),
        (5.0, u32::MAX, "invalid_handle"),
    ] {
        let direct = envelope(kernel.resize_cylindrical_face_detailed_impl(solid, face, radius));
        assert_eq!(direct["status"], "error", "{direct}");
        assert_eq!(direct["code"], code, "{direct}");
        assert_eq!(direct["category"], "invalid_input", "{direct}");
        assert_eq!(direct["details"]["operation"], "resizeCylindricalFace");
        assert_eq!(counts(&kernel), before, "{direct}: mutated");
    }
}

/// Issue #1746, the reported JS sequence: a block with a boss on its corner
/// edge, an R2 fillet of the joint and the two block top edges into it, R1
/// on the boss rim and three more block edges one fillet each, then
/// `resizeCylindricalFaceDetailed(…, allowApproximate: true)` on the boss
/// wall. Every diameter resizes: the wall is at the new radius and the body
/// is valid and watertight.
#[test]
fn issue_1746_filleted_boss_resizes_through_its_blend_group() {
    use remus_operations::tessellate::{
        boundary_edge_count, non_manifold_edge_count, tessellate_solid,
    };

    let mut kernel = RemusKernel::new();
    let made = batch_v2(
        &mut kernel,
        &json!([
            {"op": "makeBox", "args": {"width": 50.0, "height": 36.0, "depth": 12.5}},
            {"op": "makeCylinder", "args": {"radius": 6.0, "height": 28.0}},
            {"op": "fuse", "args": {"solidA": 0, "solidB": 1}},
        ]),
    );
    let mut solid = handle(&made[2]["ok"]);
    let near = |a: f64, b: f64| (a - b).abs() < 1e-6;
    // Edges of one kind (circle or not) whose both endpoints satisfy `on`,
    // as the operations regression (`regress_issue_1746_boss_reblend`) picks
    // the repro's edges.
    let edges_where =
        |kernel: &RemusKernel, solid: u32, circle: bool, on: &dyn Fn(Point3) -> bool| {
            let id = kernel.resolve_solid(solid).unwrap();
            let topo = kernel.topo();
            let handles: Vec<u32> = remus_topology::explorer::solid_edges(topo, id)
                .unwrap()
                .into_iter()
                .filter(|&edge| {
                    let data = topo.edge(edge).unwrap();
                    let start = topo.vertex(data.start()).unwrap().point();
                    let end = topo.vertex(data.end()).unwrap().point();
                    matches!(data.curve(), EdgeCurve::Circle(_)) == circle && on(start) && on(end)
                })
                .map(edge_id_to_u32)
                .collect();
            assert!(!handles.is_empty(), "no edge");
            handles
        };
    let fillet = |kernel: &mut RemusKernel, solid: u32, edges: &[u32], r: f64| match kernel
        .fillet_detailed_impl(solid, edges, r, false)
    {
        SolidOperationDetailedResult::Ok { value, .. } => value,
        refused @ SolidOperationDetailedResult::Error { .. } => {
            panic!("R{r} fillet of {edges:?}: {}", envelope(refused))
        }
    };
    // R2: the joint (its arc on the block top and its two vertical seams)
    // and the two block top edges that run into it.
    let mut joint = edges_where(&kernel, solid, true, &|p| near(p.z(), 12.5));
    joint.extend(edges_where(&kernel, solid, false, &|p| {
        (near(p.x(), 6.0) && near(p.y(), 0.0)) || (near(p.x(), 0.0) && near(p.y(), 6.0))
    }));
    joint.extend(edges_where(&kernel, solid, false, &|p| {
        near(p.z(), 12.5) && (near(p.y(), 0.0) || near(p.x(), 0.0))
    }));
    solid = fillet(&mut kernel, solid, &joint, 2.0);
    // R1: the boss rim, then three block edges, one fillet each.
    let rim = edges_where(&kernel, solid, true, &|p| near(p.z(), 28.0));
    solid = fillet(&mut kernel, solid, &rim, 1.0);
    let block_edges: [&dyn Fn(Point3) -> bool; 3] = [
        &|p| near(p.x(), 50.0) && near(p.z(), 12.5),
        &|p| near(p.y(), 36.0) && near(p.z(), 12.5),
        &|p| near(p.y(), 0.0) && near(p.z(), 0.0) && p.x() > 6.0,
    ];
    for on in block_edges {
        let edges = edges_where(&kernel, solid, false, on);
        solid = fillet(&mut kernel, solid, &edges, 1.0);
    }
    assert_eq!(kernel.validate_solid(solid).unwrap(), 0);

    let wall_of = |kernel: &RemusKernel, solid: u32, radius: f64| -> Vec<FaceId> {
        let id = kernel.resolve_solid(solid).unwrap();
        remus_topology::explorer::solid_faces(kernel.topo(), id)
            .unwrap()
            .into_iter()
            .filter(|&face| {
                matches!(kernel.topo().face(face).unwrap().surface(), FaceSurface::Cylinder(c)
                    if (c.radius() - radius).abs() < 1e-6
                        && c.origin().x().abs() < 1e-9
                        && c.origin().y().abs() < 1e-9)
            })
            .collect()
    };
    let [wall] = wall_of(&kernel, solid, 6.0)[..] else {
        panic!("one boss wall");
    };
    let wall = face_id_to_u32(wall);
    for radius in [6.2, 5.5, 7.0, 14.0] {
        let resized =
            match kernel.resize_cylindrical_face_reblend_detailed_impl(solid, wall, radius, true) {
                SolidOperationDetailedResult::Ok { value, .. } => value,
                refused @ SolidOperationDetailedResult::Error { .. } => {
                    panic!("R{radius}: {}", envelope(refused))
                }
            };
        assert_eq!(wall_of(&kernel, resized, radius).len(), 1, "R{radius}");
        assert_eq!(kernel.validate_solid(resized).unwrap(), 0, "R{radius}");
        let mesh =
            tessellate_solid(kernel.topo(), kernel.resolve_solid(resized).unwrap(), 0.01).unwrap();
        assert_eq!(boundary_edge_count(&mesh), 0, "R{radius}");
        assert_eq!(non_manifold_edge_count(&mesh), 0, "R{radius}");
    }
}

/// B290: a cylinder's seam has no dihedral, so `chamferV2Detailed` on both
/// rims and the seam bevels the rims and names the seam in
/// `details.skippedEdges`; the batch twins report the same envelope, and a
/// rims-only request carries no `skippedEdges` key.
#[test]
fn chamfer_v2_twin_names_the_cylinder_seam_it_skips() {
    let mut kernel = RemusKernel::new();
    let solid = kernel.make_cylinder_solid(6.0, 6.0).unwrap();
    let solid_id = kernel.resolve_solid(solid).unwrap();
    let edges = remus_topology::explorer::solid_edges(kernel.topo(), solid_id).unwrap();
    let seam = edges
        .iter()
        .copied()
        .find(|&e| matches!(kernel.topo().edge(e).unwrap().curve(), EdgeCurve::Line))
        .unwrap();
    let all: Vec<u32> = edges.iter().copied().map(edge_id_to_u32).collect();
    let rims: Vec<u32> = edges
        .iter()
        .copied()
        .filter(|&e| e != seam)
        .map(edge_id_to_u32)
        .collect();

    let direct = envelope(kernel.chamfer_v2_detailed_impl(solid, &all, 0.05, 0.05, true));
    assert_eq!(direct["status"], "ok", "{direct}");
    assert_eq!(direct["details"]["quality"], "exact", "{direct}");
    assert_eq!(
        direct["details"]["skippedEdges"],
        json!([{"edge": edge_id_to_u32(seam), "reason": "seam"}]),
        "{direct}"
    );
    let (r, h, d) = (6.0_f64, 6.0_f64, 0.05_f64);
    let expected = std::f64::consts::PI * r.mul_add(r * h, -2.0 * d * d * (r - d / 3.0));
    let got = volume(&kernel, handle(&direct["value"]));
    assert!(
        (got - expected).abs() < 1e-9 * expected,
        "{got} vs {expected}"
    );

    let ops = json!([
        {"op": "makeCylinder", "args": {"radius": 6, "height": 6}},
        {"op": "chamferV2Detailed",
         "args": {"solid": solid, "edges": all, "d1": 0.05, "d2": 0.05, "exactOnly": true}},
    ]);
    assert_eq!(batch_v2(&mut RemusKernel::new(), &ops)[1]["ok"], direct);
    assert_eq!(batch_legacy(&mut RemusKernel::new(), &ops)[1]["ok"], direct);

    let mut kernel = RemusKernel::new();
    let solid = kernel.make_cylinder_solid(6.0, 6.0).unwrap();
    let rims_only = envelope(kernel.chamfer_v2_detailed_impl(solid, &rims, 0.05, 0.05, true));
    assert_eq!(rims_only["status"], "ok", "{rims_only}");
    assert!(
        rims_only["details"].get("skippedEdges").is_none(),
        "{rims_only}"
    );

    // The distance-angle twin goes through the same selection: 0.05 at 45°
    // is the same chamfer, and it names the same seam on every route.
    let angle = std::f64::consts::FRAC_PI_4;
    let mut kernel = RemusKernel::new();
    let solid = kernel.make_cylinder_solid(6.0, 6.0).unwrap();
    let direct =
        envelope(kernel.chamfer_distance_angle_detailed_impl(solid, &all, 0.05, angle, true));
    assert_eq!(direct["status"], "ok", "{direct}");
    assert_eq!(
        direct["details"]["skippedEdges"],
        json!([{"edge": edge_id_to_u32(seam), "reason": "seam"}]),
        "{direct}"
    );
    let got = volume(&kernel, handle(&direct["value"]));
    assert!(
        (got - expected).abs() < 1e-9 * expected,
        "{got} vs {expected}"
    );
    let ops = json!([
        {"op": "makeCylinder", "args": {"radius": 6, "height": 6}},
        {"op": "chamferDistanceAngleDetailed",
         "args": {"solid": solid, "edges": all, "distance": 0.05, "angle": angle,
                  "exactOnly": true}},
    ]);
    assert_eq!(batch_v2(&mut RemusKernel::new(), &ops)[1]["ok"], direct);
    assert_eq!(batch_legacy(&mut RemusKernel::new(), &ops)[1]["ok"], direct);
}

/// A block whose front face misses the tall boss's axis. The optional post
/// puts a source edge inside the full annular sweep enclosure.
fn refusal_taxonomy_boss(kernel: &mut RemusKernel, post: bool) -> (u32, u32) {
    use remus_math::mat::Mat4;
    use remus_operations::compound_ops::fuse_solids;
    use remus_operations::heal::unify_faces_checked;
    use remus_operations::primitives::{make_box, make_cylinder};
    use remus_operations::transform::transform_solid;
    use remus_topology::explorer::solid_faces;

    let topo = kernel.topo_mut();
    let boss = make_cylinder(topo, 31.0, 56.0).unwrap();
    transform_solid(topo, boss, &Mat4::translation(0.0, 0.0, -12.0)).unwrap();
    let block = make_box(topo, 62.0, 56.0, 34.5).unwrap();
    transform_solid(topo, block, &Mat4::translation(0.0, -10.0, -12.0)).unwrap();
    let mut parts = vec![boss, block];
    if post {
        let post = make_box(topo, 2.0, 2.0, 8.0).unwrap();
        transform_solid(topo, post, &Mat4::translation(32.0, 3.0, 22.5)).unwrap();
        parts.push(post);
    }
    let solid = fuse_solids(topo, &parts).unwrap();
    unify_faces_checked(topo, solid).unwrap();
    let wall = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
        .unwrap();
    (solid_id_to_u32(solid), face_id_to_u32(wall))
}

#[test]
fn direct_edit_refusal_taxonomy_distinguishes_limit_from_possible_contact() {
    // `plain_builds`: the plain resize's boolean rung builds the edit the
    // certificate refused `unproven` (a wall still cutting its side plane by
    // 1e-7, within tolerance of leaving it), while the journaled resize,
    // which has no such rung, keeps the refusal.
    for (post, radius, kind, message, plain_builds) in [
        (
            false,
            9.0,
            "limit",
            "resized partial wall no longer cuts its side plane",
            false,
        ),
        (
            false,
            10.000_000_1,
            "unproven",
            "resized partial wall no longer cuts its side plane",
            true,
        ),
        (
            true,
            35.0,
            "unproven",
            "partial-wall sweep may contact a source edge",
            false,
        ),
    ] {
        let mut kernel = RemusKernel::new();
        let (solid, face) = refusal_taxonomy_boss(&mut kernel, post);
        let before = kernel.serialize_solids(&[solid]).unwrap();
        let args = json!({"solid": solid, "face": face, "radius": radius});
        let batch = json!([
            {"op": "resizeCylindricalFaceDetailed", "args": args},
            {"op": "resizeCylindricalFace", "args": args},
            {"op": "resizeCylindricalFaceJournaled", "args": args}
        ]);
        let output: Value =
            serde_json::from_str(&kernel.execute_batch_v2(&batch.to_string())).unwrap();
        let detailed = &output[0]["ok"];
        if plain_builds {
            assert_eq!(detailed["status"], "ok", "{output}");
            assert_eq!(detailed["details"]["quality"], "exact", "{output}");
            assert!(output[1]["ok"].is_u64(), "{output}");
        } else {
            assert_eq!(detailed["category"], "unsupported", "{output}");
            assert_eq!(detailed["code"], "topology_change", "{output}");
            assert_eq!(detailed["details"]["refusalKind"], kind, "{output}");
            assert!(
                detailed["details"]["message"]
                    .as_str()
                    .unwrap()
                    .contains(message),
                "{output}"
            );
            assert!(detailed["details"].get("reason").is_none(), "{output}");
        }
        let refusals: &[&Value] = if plain_builds {
            &[&output[2]["error"]]
        } else {
            &[&output[1]["error"], &output[2]["error"]]
        };
        for &refusal in refusals {
            assert_eq!(refusal["code"], "operation_failed", "{output}");
            assert_eq!(refusal["category"], "unsupported", "{output}");
            assert_eq!(
                refusal["details"]["kernelCode"], "topology_change",
                "{output}"
            );
            assert_eq!(refusal["details"]["refusalKind"], kind, "{output}");
        }
        assert_eq!(kernel.serialize_solids(&[solid]).unwrap(), before);
    }
}

#[test]
fn direct_edit_refusal_taxonomy_reports_unsupported_and_invalid_input() {
    use remus_operations::primitives::make_sphere;
    use remus_topology::explorer::solid_faces;

    let mut kernel = RemusKernel::new();
    let topo = kernel.topo_mut();
    let solid = make_sphere(topo, 5.0, 8).unwrap();
    let face = solid_faces(topo, solid).unwrap()[0];
    let args =
        json!({"solid": solid_id_to_u32(solid), "faces": [face_id_to_u32(face)], "distance": 1.0});
    let batch = json!([
        {"op": "moveFacesDetailed", "args": args},
        {"op": "moveFacesDetailed", "args": {"solid": solid_id_to_u32(solid), "distance": 1.0}}
    ]);
    let output: Value = serde_json::from_str(&kernel.execute_batch(&batch.to_string())).unwrap();
    let unsupported = &output[0]["ok"];
    assert_eq!(unsupported["code"], "unsupported_move_face", "{output}");
    assert_eq!(unsupported["category"], "unsupported");
    assert_eq!(unsupported["details"]["reason"], "non_planar_selection");
    assert_eq!(unsupported["details"]["refusalKind"], "unsupported");
    let invalid = &output[1]["ok"];
    assert_eq!(invalid["category"], "invalid_input", "{output}");
    assert_eq!(invalid["details"]["refusalKind"], "invalid_input");
}

#[test]
fn sphere_bore_rim_crossing_reports_a_limit() {
    let mut kernel = RemusKernel::new();
    let (solid, face) = sphere_with_cylinder(&mut kernel, "cut");
    for radius in [40.0, 37.961_865_780_812_3] {
        assert_sphere_rim_refusal(&mut kernel, solid, face, radius, "limit");
    }
}

#[test]
fn sphere_bore_rim_roundoff_and_exact_contact_are_unproven() {
    for (sphere_radius, floor, radius, kind) in [
        (30.0, 15.0, 15.980_762_113_533_158, "unproven"),
        (30.0, 15.0, 16.0, "limit"),
        (65.0, 56.0, 23.0, "unproven"),
    ] {
        let mut kernel = RemusKernel::new();
        let (solid, face) = sphere_with_cylinder_at(
            &mut kernel,
            "cut",
            sphere_radius,
            [0.0, 0.0],
            [10.0, 0.0, floor],
            sphere_radius,
        );
        assert_sphere_rim_refusal(&mut kernel, solid, face, radius, kind);
    }
}

#[test]
fn sphere_bore_rim_labels_read_the_wall_frame() {
    use remus_math::mat::Mat4;
    use remus_math::surfaces::SphericalSurface;
    use remus_operations::transform::transform_solid;

    // The r30 sphere over an r6 bore, carried 1e7 along X: the outward
    // sample at r16.3 reverses from +10.377 to -0.567 wherever it sits.
    for offset in [0.0, 10_000_000.0] {
        let mut kernel = RemusKernel::new();
        let (solid, face) = sphere_with_cylinder_at(
            &mut kernel,
            "cut",
            30.0,
            [0.0, 0.0],
            [10.0, 0.0, 15.0],
            30.0,
        );
        let solid_id = kernel.resolve_solid(solid).unwrap();
        transform_solid(
            kernel.topo_mut(),
            solid_id,
            &Mat4::translation(offset, 0.0, 0.0),
        )
        .unwrap();
        assert_sphere_rim_refusal(&mut kernel, solid, face, 16.3, "limit");
    }

    // The R = 1e8 sphere at (-99_999_990, 0, -316.2267482) over a blind bore
    // on the Z axis with its floor at z = 0 (carrier swapped onto a bore
    // built at model scale): the station rounds a +0.0010178 gap at r9.9995
    // to -0.0010178, inside its rounding bound.
    let mut kernel = RemusKernel::new();
    let (solid, face) = sphere_with_cylinder_at(
        &mut kernel,
        "cut",
        30.0,
        [-20.0, 0.0],
        [0.0, 0.0, 10.0],
        40.0,
    );
    let solid_id = kernel.resolve_solid(solid).unwrap();
    let topo = kernel.topo_mut();
    transform_solid(topo, solid_id, &Mat4::translation(0.0, 0.0, -10.0)).unwrap();
    let huge = SphericalSurface::new(Point3::new(-99_999_990.0, 0.0, -316.226_748_2), 1e8).unwrap();
    for sphere_face in remus_topology::explorer::solid_faces(topo, solid_id).unwrap() {
        if matches!(
            topo.face(sphere_face).unwrap().surface(),
            FaceSurface::Sphere(_)
        ) {
            topo.face_mut(sphere_face)
                .unwrap()
                .set_surface(FaceSurface::Sphere(huge.clone()));
        }
    }
    assert_sphere_rim_refusal(&mut kernel, solid, face, 9.9995, "unproven");
}

fn assert_sphere_rim_refusal(
    kernel: &mut RemusKernel,
    solid: u32,
    face: u32,
    radius: f64,
    kind: &str,
) {
    let before = kernel.serialize_solids(&[solid]).unwrap();
    let response = batch_v2(
        kernel,
        &json!([{
            "op": "resizeCylindricalFaceDetailed",
            "args": {"solid": solid, "face": face, "radius": radius}
        }]),
    );
    let result = &response[0]["ok"];
    assert_eq!(result["category"], "unsupported", "{response}");
    assert_eq!(result["code"], "topology_change", "{response}");
    assert_eq!(result["details"]["refusalKind"], kind, "{response}");
    assert!(result["details"].get("reason").is_none(), "{response}");
    assert!(
        result["details"]["message"]
            .as_str()
            .unwrap()
            .ends_with("resized wall collapses between its rims")
    );
    assert_eq!(kernel.serialize_solids(&[solid]).unwrap(), before);
}

#[test]
fn conical_cap_apex_margin_and_crossing_have_distinct_kinds() {
    let mut kernel = RemusKernel::new();
    let solid = remus_operations::primitives::make_cone(kernel.topo_mut(), 10.0, 5.0, 5.0).unwrap();
    let face = remus_topology::explorer::solid_faces(kernel.topo(), solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            kernel
                .topo()
                .face(face)
                .unwrap()
                .effective_plane_normal()
                .is_some_and(|n| n.z() > 0.99)
        })
        .unwrap();
    let (solid, face) = (solid_id_to_u32(solid), face_id_to_u32(face));
    let before = kernel.serialize_solids(&[solid]).unwrap();
    for (distance, kind) in [(5.0 - 5e-8, "unproven"), (5.01, "limit")] {
        let response = batch_v2(
            &mut kernel,
            &json!([{
                "op": "moveFacesDetailed",
                "args": {"solid": solid, "faces": [face], "distance": distance}
            }]),
        );
        let result = &response[0]["ok"];
        assert_eq!(result["code"], "topology_change", "{response}");
        assert_eq!(result["details"]["refusalKind"], kind, "{response}");
        assert_eq!(kernel.serialize_solids(&[solid]).unwrap(), before);
    }
}

#[test]
fn cap_rim_fillet_margin_and_exhaustion_have_distinct_structured_kinds() {
    use remus_topology::explorer::solid_edges;

    let mut kernel = RemusKernel::new();
    let solid = remus_operations::primitives::make_cylinder(kernel.topo_mut(), 10.0, 20.0).unwrap();
    let rim = solid_edges(kernel.topo(), solid)
        .unwrap()
        .into_iter()
        .find(|&edge| {
            matches!(
                kernel.topo().edge(edge).unwrap().curve(),
                EdgeCurve::Circle(_)
            )
        })
        .unwrap();
    let (solid, rim) = (solid_id_to_u32(solid), edge_id_to_u32(rim));
    let before = kernel.serialize_solids(&[solid]).unwrap();
    for (radius, kind) in [(10.0 - 5e-8, "unproven"), (10.0, "limit")] {
        let response = batch_v2(
            &mut kernel,
            &json!([{
                "op": "filletV2",
                "args": {"solid": solid, "edges": [rim], "radius": radius}
            }]),
        );
        let error = &response[0]["error"];
        assert_eq!(
            error["details"]["kernelCode"], "cliff-encountered",
            "{response}"
        );
        assert_eq!(error["details"]["refusalKind"], kind, "{response}");
        assert!(
            error["details"]["availableRadius"].as_f64().unwrap() < 10.0,
            "{response}"
        );
        assert_eq!(kernel.serialize_solids(&[solid]).unwrap(), before);
    }
}
