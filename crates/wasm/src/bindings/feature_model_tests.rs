//! Contract tests for `featureAt`, `deleteFaces` and `editFeature`, direct
//! and through `executeBatch` and `executeBatchV2`.
//!
//! Each fixture is built the same way in a fresh kernel per route, so the
//! three routes see the same handles and must return the same JSON. Results
//! are held to closed-form volumes; journal entries to their kind, origin
//! and, for deletes, a claim on every source face, edge and vertex.
//! Refusals carry their `kernelCode`, `refusalKind` and locators, and leave
//! the arena and the journal exactly as they were.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::mat::Mat4;
use remus_math::vec::Vec3;
use remus_operations::OperationsError;
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::delete_faces::DeleteFacesError;
use remus_operations::feature_model::{FeatureEditError, NotEditableReason, Parameter};
use remus_operations::primitives::{make_box, make_cone, make_cylinder};
use remus_operations::query::filter_filletable_edges;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::{face_vertices, solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::journal::{EntityEvent, EntityKey, EntryPayload, RecordedOrigin};
use remus_topology::solid::SolidId;
use serde_json::{Value, json};

use crate::error::StructuredWasmError;
use crate::kernel::RemusKernel;

// ── Fixtures ──────────────────────────────────────────────────────

const BLOCK: f64 = 100.0 * 60.0 * 20.0;

fn bx(t: &mut Topology, lo: [f64; 3], hi: [f64; 3]) -> SolidId {
    let s = make_box(t, hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]).unwrap();
    transform_solid(t, s, &Mat4::translation(lo[0], lo[1], lo[2])).unwrap();
    s
}

fn cyl(t: &mut Topology, x: f64, y: f64, z0: f64, z1: f64, r: f64) -> SolidId {
    let s = make_cylinder(t, r, z1 - z0).unwrap();
    transform_solid(t, s, &Mat4::translation(x, y, z0)).unwrap();
    s
}

fn block(t: &mut Topology) -> SolidId {
    bx(t, [0.0, 0.0, 0.0], [100.0, 60.0, 20.0])
}

fn cut(t: &mut Topology, a: SolidId, b: SolidId) -> SolidId {
    boolean(t, BooleanOp::Cut, a, b).unwrap()
}

fn fuse(t: &mut Topology, a: SolidId, b: SolidId) -> SolidId {
    boolean(t, BooleanOp::Fuse, a, b).unwrap()
}

/// The parts the tests read and edit.
#[derive(Clone, Copy, Debug)]
enum Part {
    /// R5 through hole at (30, 30).
    ThroughHole,
    /// R5 hole at (30, 30), 8 deep.
    BlindHole,
    /// R4 through hole with an R7 stage 5 deep.
    Counterbore,
    /// R4 through hole with a cone from R8 at the top to R4 4 down.
    Countersink,
    /// R8 boss 10 tall at (70, 30).
    Boss,
    /// 30 × 20 pocket 6 deep.
    Pocket,
    /// 10 wide slot 10 deep along x.
    Slot,
    /// 20 × 20 pad 8 tall.
    Pad,
    /// The block with its top front edge rounded R3.
    Fillet,
    /// The block with its top front edge chamfered 2.
    Chamfer,
    /// A plain block.
    Plain,
}

fn build(t: &mut Topology, part: Part) -> SolidId {
    match part {
        Part::ThroughHole => {
            let (b, c) = (block(t), cyl(t, 30.0, 30.0, -1.0, 21.0, 5.0));
            cut(t, b, c)
        }
        Part::BlindHole => {
            let (b, c) = (block(t), cyl(t, 30.0, 30.0, 12.0, 21.0, 5.0));
            cut(t, b, c)
        }
        Part::Counterbore => {
            let (b, c) = (block(t), cyl(t, 30.0, 30.0, -1.0, 21.0, 4.0));
            let s = cut(t, b, c);
            let c = cyl(t, 30.0, 30.0, 15.0, 21.0, 7.0);
            cut(t, s, c)
        }
        Part::Countersink => {
            let (b, c) = (block(t), cyl(t, 30.0, 30.0, -1.0, 21.0, 4.0));
            let s = cut(t, b, c);
            let cone = make_cone(t, 4.0, 9.0, 5.0).unwrap();
            transform_solid(t, cone, &Mat4::translation(30.0, 30.0, 16.0)).unwrap();
            cut(t, s, cone)
        }
        Part::Boss => {
            let (b, c) = (block(t), cyl(t, 70.0, 30.0, 20.0, 30.0, 8.0));
            fuse(t, b, c)
        }
        Part::Pocket => {
            let (b, p) = (block(t), bx(t, [35.0, 20.0, 14.0], [65.0, 40.0, 21.0]));
            cut(t, b, p)
        }
        Part::Slot => {
            let (b, p) = (block(t), bx(t, [-1.0, 25.0, 10.0], [101.0, 35.0, 21.0]));
            cut(t, b, p)
        }
        Part::Pad => {
            let (b, p) = (block(t), bx(t, [40.0, 20.0, 20.0], [60.0, 40.0, 28.0]));
            fuse(t, b, p)
        }
        Part::Fillet | Part::Chamfer => {
            let b = block(t);
            let edges = top_front_edges(t, b);
            if matches!(part, Part::Fillet) {
                let edges = filter_filletable_edges(t, b, &edges).unwrap();
                fillet_cascade(t, b, &edges, 3.0).unwrap().solid
            } else {
                remus_operations::chamfer::chamfer(t, b, &edges, 2.0).unwrap_or_else(|_| {
                    remus_operations::blend_ops::chamfer_v2(t, b, &edges, 2.0, 2.0)
                        .unwrap()
                        .solid
                })
            }
        }
        Part::Plain => block(t),
    }
}

/// The block's edges along x at y = 0, z = 20.
fn top_front_edges(t: &Topology, s: SolidId) -> Vec<EdgeId> {
    solid_edges(t, s)
        .unwrap()
        .into_iter()
        .filter(|&e| {
            let edge = t.edge(e).unwrap();
            [edge.start(), edge.end()].iter().all(|&v| {
                let p = t.vertex(v).unwrap().point();
                p.y().abs() < 0.1 && (p.z() - 20.0).abs() < 0.1
            })
        })
        .collect()
}

/// The face of `part` the tests read: the feature's wall, floor or band.
fn seed(t: &Topology, s: SolidId, part: Part) -> FaceId {
    let faces = solid_faces(t, s).unwrap();
    let cylinder = |x: f64, y: f64, r: f64| {
        faces
            .iter()
            .copied()
            .find(|&f| {
                matches!(t.face(f).unwrap().surface(), FaceSurface::Cylinder(c)
                    if (c.radius() - r).abs() < 1e-7
                        && (c.origin().x() - x).abs() < 1e-6
                        && (c.origin().y() - y).abs() < 1e-6)
            })
            .unwrap_or_else(|| panic!("{part:?}: no cylinder of radius {r}"))
    };
    // The planar face facing `n` whose vertices all lie at height `z`
    // (or, for a slanted face, between `z` and the top).
    let plane = |n: Vec3, z: f64| {
        faces
            .iter()
            .copied()
            .find(|&f| {
                t.face(f)
                    .unwrap()
                    .effective_plane_normal()
                    .is_some_and(|normal| normal.dot(n) > 1.0 - 1e-9)
                    && face_vertices(t, f).unwrap().into_iter().all(|v| {
                        let p = t.vertex(v).unwrap().point();
                        p.z() > z - 1e-6 && (n.z() < 1.0 - 1e-9 || p.z() < z + 1e-6)
                    })
            })
            .unwrap_or_else(|| panic!("{part:?}: no plane facing {n:?}"))
    };
    let up = Vec3::new(0.0, 0.0, 1.0);
    match part {
        Part::ThroughHole | Part::BlindHole => cylinder(30.0, 30.0, 5.0),
        Part::Counterbore | Part::Countersink => cylinder(30.0, 30.0, 4.0),
        Part::Boss => cylinder(70.0, 30.0, 8.0),
        Part::Pocket => plane(up, 14.0),
        Part::Slot => plane(up, 10.0),
        Part::Pad => plane(up, 28.0),
        Part::Fillet => faces
            .iter()
            .copied()
            .find(|&f| matches!(t.face(f).unwrap().surface(), FaceSurface::Cylinder(_)))
            .expect("fillet band"),
        Part::Chamfer => plane(Vec3::new(0.0, -1.0, 1.0).normalize().unwrap(), 17.9),
        Part::Plain => plane(up, 20.0),
    }
}

struct Fixture {
    kernel: RemusKernel,
    solid: u32,
    face: u32,
}

fn fixture(part: Part) -> Fixture {
    let mut kernel = RemusKernel::new();
    let s = build(kernel.topo_mut(), part);
    let face = seed(kernel.topo(), s, part);
    Fixture {
        kernel,
        solid: u32::try_from(s.index()).unwrap(),
        face: u32::try_from(face.index()).unwrap(),
    }
}

// ── Routes ────────────────────────────────────────────────────────

#[derive(Clone, Copy, Debug)]
enum Route {
    Direct,
    V1,
    V2,
}

const ROUTES: [Route; 3] = [Route::Direct, Route::V1, Route::V2];

/// One batch item through `route`; `Ok` value or the error (a message for
/// v1, the structured error for v2).
fn batch(kernel: &mut RemusKernel, route: Route, op: &str, args: &Value) -> Result<Value, Value> {
    let request = json!([{ "op": op, "args": args }]).to_string();
    let response = match route {
        Route::V1 => kernel.execute_batch(&request),
        _ => kernel.execute_batch_v2(&request),
    };
    let mut cells: Vec<Value> = serde_json::from_str(&response).unwrap();
    let cell = cells.remove(0);
    match cell.get("error") {
        Some(error) => Err(error.clone()),
        None => Ok(cell["ok"].clone()),
    }
}

fn structured(error: StructuredWasmError) -> Value {
    serde_json::to_value(&error).unwrap()
}

/// `featureAt` through `route`.
fn feature_at(f: &mut Fixture, route: Route) -> Value {
    match route {
        Route::Direct => f.kernel.feature_at_json(f.solid, f.face).unwrap(),
        _ => batch(
            &mut f.kernel,
            route,
            "featureAt",
            &json!({"solid": f.solid, "face": f.face}),
        )
        .unwrap(),
    }
}

/// `editFeature` through `route`; the error as v2 serializes it (direct
/// errors are projected the same way; v1 errors are bare messages).
fn edit(f: &mut Fixture, route: Route, expect: &Value, edit: &Value) -> Result<Value, Value> {
    match route {
        Route::Direct => {
            let spec = json!({"face": f.face, "expect": expect, "edit": edit});
            f.kernel
                .edit_feature_json(f.solid, &spec, false)
                .map_err(structured)
        }
        _ => batch(
            &mut f.kernel,
            route,
            "editFeature",
            &json!({"solid": f.solid, "face": f.face, "expect": expect, "edit": edit}),
        ),
    }
}

fn delete(
    f: &mut Fixture,
    route: Route,
    faces: &[u32],
    options: Option<Value>,
) -> Result<Value, Value> {
    if matches!(route, Route::Direct) {
        return f
            .kernel
            .delete_faces_json(f.solid, faces, options.as_ref())
            .map_err(structured);
    }
    let mut args = json!({"solid": f.solid, "faces": faces});
    if let Some(options) = options {
        args["options"] = options;
    }
    batch(&mut f.kernel, route, "deleteFaces", &args)
}

fn volume(kernel: &RemusKernel, solid: &Value) -> f64 {
    let id = kernel
        .resolve_solid(u32::try_from(solid.as_u64().unwrap()).unwrap())
        .unwrap();
    remus_operations::measure::solid_volume(kernel.topo(), id, 0.01).unwrap()
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-6 * b.abs().max(1.0)
}

/// The arena and journal, for exact rollback checks.
fn state(kernel: &RemusKernel) -> (String, usize) {
    (
        super::super::transaction_tests::live_state(kernel.topo()),
        kernel.topo().journal().len(),
    )
}

// ── featureAt ─────────────────────────────────────────────────────

fn parameter<'v>(reading: &'v Value, name: &str, stage: Option<u64>) -> &'v Value {
    reading["parameters"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["name"] == name && p["stage"].as_u64() == stage)
        .unwrap_or_else(|| panic!("parameter {name} {stage:?} in {reading}"))
}

#[test]
fn feature_at_reads_every_kind_alike_on_every_route() {
    let cases: [(Part, &str); 11] = [
        (Part::ThroughHole, "through_hole"),
        (Part::BlindHole, "blind_hole"),
        (Part::Counterbore, "counterbore"),
        (Part::Countersink, "countersink"),
        (Part::Boss, "boss"),
        (Part::Pocket, "pocket"),
        (Part::Slot, "through_slot"),
        (Part::Pad, "pad"),
        (Part::Fillet, "fillet"),
        (Part::Chamfer, "chamfer"),
        (Part::Plain, "faces"),
    ];
    for (part, kind) in cases {
        let mut f = fixture(part);
        let before = state(&f.kernel);
        let readings: Vec<Value> = ROUTES.iter().map(|&r| feature_at(&mut f, r)).collect();
        assert_eq!(readings[0], readings[1], "{part:?}");
        assert_eq!(readings[0], readings[2], "{part:?}");
        assert_eq!(state(&f.kernel), before, "{part:?}: featureAt is read-only");
        let reading = &readings[0];
        assert_eq!(reading["kind"], kind, "{part:?}: {reading}");
        assert_eq!(reading["seed"], f.face);
        assert!(
            reading["faces"]
                .as_array()
                .unwrap()
                .contains(&json!(f.face))
        );
        assert_eq!(reading["expect"]["kind"], kind);
        assert_eq!(
            reading["expect"]["parameters"].as_array().unwrap().len(),
            reading["parameters"].as_array().unwrap().len()
        );
        match part {
            Part::ThroughHole => {
                assert!(close(
                    parameter(reading, "radius", None)["value"]
                        .as_f64()
                        .unwrap(),
                    5.0
                ));
                assert!(close(reading["volume"].as_f64().unwrap(), PI * 25.0 * 20.0));
                assert_eq!(reading["detail"]["sense"], "remove");
                assert_eq!(reading["detail"]["through"], true);
                assert_eq!(reading["quality"], json!({"kind": "exact"}));
                assert_eq!(reading["deletable"], true);
                assert!(
                    reading["editableParameters"]
                        .as_array()
                        .unwrap()
                        .contains(&json!({"name": "radius"}))
                );
            }
            Part::BlindHole => {
                assert!(close(
                    parameter(reading, "depth", None)["value"].as_f64().unwrap(),
                    8.0
                ));
            }
            Part::Counterbore => {
                assert!(close(
                    parameter(reading, "stage_radius", Some(0))["value"]
                        .as_f64()
                        .unwrap(),
                    7.0
                ));
                assert!(close(
                    parameter(reading, "stage_depth", Some(0))["value"]
                        .as_f64()
                        .unwrap(),
                    5.0
                ));
                assert_eq!(reading["detail"]["stages"].as_array().unwrap().len(), 2);
            }
            Part::Countersink => {
                let cone = parameter(reading, "stage_radius", Some(0));
                assert_eq!(cone["editable"], false, "{reading}");
                assert!(cone["reason"].as_str().unwrap().contains("cone"));
                assert_eq!(reading["detail"]["stages"][0]["form"], "cone");
            }
            Part::Boss => {
                assert!(close(
                    parameter(reading, "height", None)["value"]
                        .as_f64()
                        .unwrap(),
                    10.0
                ));
                assert_eq!(reading["detail"]["sense"], "add");
            }
            Part::Pocket => {
                assert!(close(
                    parameter(reading, "length", None)["value"]
                        .as_f64()
                        .unwrap(),
                    30.0
                ));
                assert!(close(
                    parameter(reading, "width", None)["value"].as_f64().unwrap(),
                    20.0
                ));
                assert_eq!(reading["detail"]["profile"]["kind"], "rectangle");
                assert_eq!(reading["faces"].as_array().unwrap().len(), 5);
            }
            Part::Slot => {
                assert!(close(
                    parameter(reading, "width", None)["value"].as_f64().unwrap(),
                    10.0
                ));
                assert_eq!(reading["detail"]["openSides"].as_array().unwrap().len(), 2);
            }
            Part::Pad => {
                assert!(close(
                    parameter(reading, "height", None)["value"]
                        .as_f64()
                        .unwrap(),
                    8.0
                ));
            }
            Part::Fillet => {
                assert!(close(
                    parameter(reading, "radius", None)["value"]
                        .as_f64()
                        .unwrap(),
                    3.0
                ));
                assert_eq!(reading["detail"]["convexity"], "convex");
                assert_eq!(reading["detail"]["chamfer"], false);
            }
            Part::Chamfer => {
                assert!(close(
                    parameter(reading, "distance", None)["value"]
                        .as_f64()
                        .unwrap(),
                    2.0
                ));
                assert_eq!(reading["detail"]["chamfer"], true);
            }
            Part::Plain => {
                assert!(reading["parameters"].as_array().unwrap().is_empty());
                assert!(!reading["detail"]["declines"].as_array().unwrap().is_empty());
            }
        }
    }
}

#[test]
fn feature_at_refuses_foreign_faces_and_bad_handles() {
    let mut f = fixture(Part::ThroughHole);
    let other = block(f.kernel.topo_mut());
    let foreign = solid_faces(f.kernel.topo(), other).unwrap()[0];
    let foreign = u32::try_from(foreign.index()).unwrap();
    let error = batch(
        &mut f.kernel,
        Route::V2,
        "featureAt",
        &json!({"solid": f.solid, "face": foreign}),
    )
    .unwrap_err();
    let details = &error["details"];
    assert_eq!(details["kernelCode"], "feature:foreign_face", "{error}");
    assert_eq!(details["refusalKind"], "invalid_input");
    assert_eq!(details["face"], foreign);
    assert_eq!(details["solid"], f.solid);
    let error = batch(
        &mut f.kernel,
        Route::V2,
        "featureAt",
        &json!({"solid": f.solid, "face": 1_000_000}),
    )
    .unwrap_err();
    assert_eq!(error["code"], "invalid_handle", "{error}");
}

// ── deleteFaces ───────────────────────────────────────────────────

/// Every source face, edge and vertex the last journal entry claims.
fn claims_every_source(kernel: &RemusKernel, source: SolidId, kind: &str) {
    let topo = kernel.topo();
    let journal = topo.journal();
    let entry = journal.entries().last().unwrap();
    assert_eq!(entry.kind(), kind);
    let EntryPayload::Evolution { origin, events, .. } = entry.payload() else {
        panic!("not an evolution entry");
    };
    assert_eq!(*origin, RecordedOrigin::Construction);
    let key = |ordinal| journal.key_of(ordinal).unwrap();
    let mut claimed = std::collections::BTreeSet::new();
    for (subject, event) in events {
        match event {
            EntityEvent::Deleted => {
                claimed.insert(key(*subject));
            }
            EntityEvent::Preserved { from } | EntityEvent::Modified { from } => {
                claimed.insert(key(*from));
            }
            EntityEvent::Merged { from } => claimed.extend(from.iter().map(|&o| key(o))),
            EntityEvent::Generated { sources } => {
                claimed.extend(sources.iter().map(|&o| key(o)));
            }
            EntityEvent::Unresolved { .. } => {}
        }
    }
    let mut sources: Vec<EntityKey> = solid_faces(topo, source)
        .unwrap()
        .into_iter()
        .map(|f| EntityKey::face(f.index()))
        .collect();
    sources.extend(
        solid_edges(topo, source)
            .unwrap()
            .into_iter()
            .map(|e| EntityKey::edge(e.index())),
    );
    sources.extend(
        solid_vertices(topo, source)
            .unwrap()
            .into_iter()
            .map(|v| EntityKey::vertex(v.index())),
    );
    for source in sources {
        assert!(claimed.contains(&source), "{source:?} unclaimed by {kind}");
    }
}

#[test]
fn delete_faces_closes_a_hole_on_every_route_with_full_history() {
    let mut results = Vec::new();
    for route in ROUTES {
        let mut f = fixture(Part::ThroughHole);
        let face = f.face;
        let entries = f.kernel.topo().journal().len();
        let options = matches!(route, Route::V2).then(|| json!({}));
        let out = delete(&mut f, route, &[face], options).unwrap();
        assert_eq!(out["route"], "closure", "{route:?}: {out}");
        assert_eq!(out["witness"]["kind"], "agreed", "{out}");
        assert!(close(volume(&f.kernel, &out["solid"]), BLOCK));
        assert_eq!(f.kernel.topo().journal().len(), entries + 1);
        let source = f.kernel.resolve_solid(f.solid).unwrap();
        claims_every_source(&f.kernel, source, "delete_faces");
        results.push(out);
    }
    assert_eq!(results[0], results[1]);
    assert_eq!(results[0], results[2]);
}

#[test]
fn delete_faces_refusals_are_typed_and_roll_back() {
    for route in [Route::Direct, Route::V2] {
        let mut f = fixture(Part::ThroughHole);
        let face = f.face;
        let before = state(&f.kernel);
        let error = delete(&mut f, route, &[], None).unwrap_err();
        assert_eq!(
            error["details"]["kernelCode"], "delete_faces:invalid_selection",
            "{error}"
        );
        assert_eq!(error["details"]["refusalKind"], "invalid_input");
        assert_eq!(error["code"], "invalid_argument");
        assert_eq!(state(&f.kernel), before, "{route:?}");

        // Every face but the hole's is no feature to remove: the whole
        // solid.
        let all: Vec<u32> = solid_faces(f.kernel.topo(), f.kernel.resolve_solid(f.solid).unwrap())
            .unwrap()
            .into_iter()
            .map(|face| u32::try_from(face.index()).unwrap())
            .collect();
        let error = delete(&mut f, route, &all, None).unwrap_err();
        assert_eq!(
            error["details"]["kernelCode"], "delete_faces:invalid_selection",
            "{error}"
        );
        assert_eq!(state(&f.kernel), before, "{route:?}");

        // Unknown options are refused before anything runs.
        let error = delete(&mut f, route, &[face], Some(json!({"tolerance": 1e-3}))).unwrap_err();
        assert_eq!(error["code"], "invalid_argument", "{error}");
        assert!(error["message"].as_str().unwrap().contains("tolerance"));
        let error = delete(&mut f, route, &[face], Some(json!(3))).unwrap_err();
        assert_eq!(error["code"], "invalid_argument", "{error}");
        assert_eq!(state(&f.kernel), before, "{route:?}");
    }
    // v1 keeps the message and rolls back too.
    let mut f = fixture(Part::ThroughHole);
    let before = state(&f.kernel);
    let error = delete(&mut f, Route::V1, &[], None).unwrap_err();
    assert!(
        error.as_str().unwrap().contains("invalid face selection"),
        "{error}"
    );
    assert_eq!(state(&f.kernel), before);
}

#[test]
fn delete_faces_and_feature_refusals_carry_their_locators() {
    let project = |error: OperationsError| structured(StructuredWasmError::from(error));
    let cases = [
        (
            OperationsError::from(DeleteFacesError::UnsupportedNeighbour {
                face: 12,
                surface: "NURBS",
                detail: "no closed form".into(),
            }),
            "delete_faces:unsupported_neighbour",
            "unsupported",
            json!({"face": 12, "surface": "NURBS"}),
        ),
        (
            DeleteFacesError::BlendConsumedFace {
                faces: vec![3, 4],
                reason: "consumed".into(),
            }
            .into(),
            "delete_faces:blend_consumed_face",
            "limit",
            json!({"faces": [3, 4]}),
        ),
        (
            DeleteFacesError::AmbiguousClosure {
                closures: 2,
                reason: "two arcs".into(),
            }
            .into(),
            "delete_faces:ambiguous_closure",
            "unproven",
            json!({"closures": 2}),
        ),
        (
            DeleteFacesError::CheckFailed {
                route: "closure",
                reason: "open mesh".into(),
            }
            .into(),
            "delete_faces:check_failed",
            "unproven",
            json!({"route": "closure"}),
        ),
        (
            FeatureEditError::Stale {
                expected: "pocket".into(),
                found: "faces".into(),
            }
            .into(),
            "feature:stale",
            "invalid_input",
            json!({"expected": "pocket", "found": "faces"}),
        ),
        (
            FeatureEditError::UnknownParameter {
                kind: "boss",
                parameter: Parameter::StageDepth(1),
            }
            .into(),
            "feature:unknown_parameter",
            "invalid_input",
            json!({"kind": "boss", "parameter": "stage_depth", "stage": 1}),
        ),
        (
            FeatureEditError::NotEditable {
                kind: "countersink",
                parameter: Parameter::StageRadius(0),
                reason: NotEditableReason::ConeStage { stage: 0 },
            }
            .into(),
            "feature:not_editable",
            "unsupported",
            json!({"kind": "countersink", "parameter": "stage_radius", "stage": 0}),
        ),
        (
            FeatureEditError::NotDeletable {
                kind: "faces",
                reason: NotEditableReason::CavityFace,
            }
            .into(),
            "feature:not_deletable",
            "unsupported",
            json!({"kind": "faces"}),
        ),
        (
            FeatureEditError::UnsupportedEdit {
                kind: "fillet",
                edit: "move",
                reason: "blend".into(),
            }
            .into(),
            "feature:unsupported_edit",
            "unsupported",
            json!({"kind": "fillet", "edit": "move"}),
        ),
        (
            FeatureEditError::InvalidValue {
                what: "translation",
                reason: "zero".into(),
            }
            .into(),
            "feature:invalid_value",
            "invalid_input",
            json!({"what": "translation"}),
        ),
        (
            FeatureEditError::Collision {
                kind: "through_hole",
                instance: 2,
                reason: "volume".into(),
            }
            .into(),
            "feature:collision",
            "limit",
            json!({"kind": "through_hole", "instance": 2}),
        ),
        (
            FeatureEditError::CheckFailed {
                edit: "move",
                reason: "open".into(),
            }
            .into(),
            "feature:check_failed",
            "unproven",
            json!({"edit": "move"}),
        ),
    ];
    for (error, code, kind, locators) in cases {
        let value = project(error);
        let details = &value["details"];
        assert_eq!(details["kernelCode"], code, "{value}");
        assert_eq!(details["refusalKind"], kind, "{value}");
        for (key, expected) in locators.as_object().unwrap() {
            assert_eq!(&details[key], expected, "{code}.{key}: {value}");
        }
        let expected_code = match kind {
            "invalid_input" => "invalid_argument",
            _ => "operation_failed",
        };
        assert_eq!(value["code"], expected_code, "{value}");
        if kind == "unsupported" {
            assert_eq!(value["category"], "unsupported", "{value}");
        }
    }
    let value = project(
        FeatureEditError::NotEditable {
            kind: "counterbore",
            parameter: Parameter::StageRadius(1),
            reason: NotEditableReason::SplitStage { stage: 1, faces: 2 },
        }
        .into(),
    );
    assert!(
        value["details"]["reason"]
            .as_str()
            .unwrap()
            .contains("2 faces")
    );
}

// ── editFeature ───────────────────────────────────────────────────

/// Read `part`'s feature, then edit it through every route on a fresh
/// copy; the three results must agree. Returns the v2 fixture and result.
fn edit_everywhere(part: Part, edit_json: &Value) -> (Fixture, Value) {
    let mut out = Vec::new();
    let mut last = None;
    for route in ROUTES {
        let mut f = fixture(part);
        let expect = feature_at(&mut f, Route::V2)["expect"].clone();
        let entries = f.kernel.topo().journal().len();
        let result = edit(&mut f, route, &expect, edit_json)
            .unwrap_or_else(|error| panic!("{part:?} {route:?} {edit_json}: {error}"));
        assert_eq!(
            f.kernel.topo().journal().len(),
            entries + 1,
            "{part:?} {route:?}"
        );
        assert_eq!(
            f.kernel.topo().journal().entries().last().unwrap().kind(),
            "edit_feature"
        );
        out.push(result.clone());
        last = Some((f, result));
    }
    assert_eq!(out[0], out[1], "{part:?} {edit_json}");
    assert_eq!(out[0], out[2], "{part:?} {edit_json}");
    last.unwrap()
}

fn set(name: &str, value: f64) -> Value {
    json!({"kind": "set_parameter", "parameter": name, "value": value})
}

#[test]
fn edit_feature_deletes_and_resizes_on_every_route() {
    let (f, out) = edit_everywhere(Part::ThroughHole, &json!({"kind": "delete"}));
    assert_eq!(out["route"], "delete_faces");
    assert_eq!(out["deleteRoute"], "closure");
    assert_eq!(out["quality"], json!({"kind": "exact"}));
    assert!(close(volume(&f.kernel, &out["solid"]), BLOCK));
    let source = f.kernel.resolve_solid(f.solid).unwrap();
    claims_every_source(&f.kernel, source, "edit_feature");

    let (f, out) = edit_everywhere(Part::ThroughHole, &set("radius", 7.0));
    assert_eq!(out["route"], "resize_cylindrical_face");
    assert!(close(
        volume(&f.kernel, &out["solid"]),
        BLOCK - PI * 49.0 * 20.0
    ));

    let (f, out) = edit_everywhere(Part::Pocket, &set("depth", 8.0));
    assert_eq!(out["route"], "move_faces");
    assert!(close(
        volume(&f.kernel, &out["solid"]),
        BLOCK - 30.0 * 20.0 * 8.0
    ));
    let (f, out) = edit_everywhere(Part::Pocket, &set("width", 25.0));
    assert!(close(
        volume(&f.kernel, &out["solid"]),
        BLOCK - 30.0 * 25.0 * 6.0
    ));

    // A fillet R3 → R2 on the 100-long edge: a round leaves off
    // (1 − π/4) r² per unit length.
    let (f, out) = edit_everywhere(Part::Fillet, &set("radius", 2.0));
    assert_eq!(out["route"], "resize_blend");
    let expected = BLOCK - (1.0 - PI / 4.0) * 4.0 * 100.0;
    assert!(close(volume(&f.kernel, &out["solid"]), expected));
    // A chamfer 2 → 3 removes d²/2 per unit length.
    let (f, out) = edit_everywhere(Part::Chamfer, &set("distance", 3.0));
    assert_eq!(out["route"], "resize_blend");
    assert!(close(volume(&f.kernel, &out["solid"]), BLOCK - 4.5 * 100.0));
}

#[test]
fn edit_feature_moves_copies_and_patterns_on_every_route() {
    use remus_operations::classify::PointClassification::{Inside, Outside};

    let hole = PI * 25.0 * 20.0;
    let probe = |f: &Fixture, out: &Value, points: &[[f64; 3]]| {
        let id = f
            .kernel
            .resolve_solid(u32::try_from(out["solid"].as_u64().unwrap()).unwrap())
            .unwrap();
        let points: Vec<_> = points
            .iter()
            .map(|p| remus_math::vec::Point3::new(p[0], p[1], p[2]))
            .collect();
        remus_operations::classify::classify_points(f.kernel.topo(), id, &points, 0.01, 1e-7)
            .unwrap()
    };

    let (f, out) = edit_everywhere(
        Part::ThroughHole,
        &json!({"kind": "move", "translation": [20.0, 0.0, 0.0]}),
    );
    assert_eq!(out["route"], "boolean");
    assert!(close(volume(&f.kernel, &out["solid"]), BLOCK - hole));
    assert_eq!(
        probe(&f, &out, &[[30.0, 30.0, 10.0], [50.0, 30.0, 10.0]]),
        vec![Inside, Outside]
    );

    let (f, out) = edit_everywhere(
        Part::Pocket,
        &json!({"kind": "move", "translation": [-20.0, 0.0, 0.0]}),
    );
    assert!(close(
        volume(&f.kernel, &out["solid"]),
        BLOCK - 30.0 * 20.0 * 6.0
    ));
    assert_eq!(
        probe(&f, &out, &[[60.0, 30.0, 17.0], [40.0, 30.0, 17.0]]),
        vec![Inside, Outside]
    );

    let (f, out) = edit_everywhere(
        Part::ThroughHole,
        &json!({"kind": "copy", "translation": [40.0, 0.0, 0.0]}),
    );
    assert!(close(volume(&f.kernel, &out["solid"]), BLOCK - 2.0 * hole));
    assert_eq!(
        probe(&f, &out, &[[30.0, 30.0, 10.0], [70.0, 30.0, 10.0]]),
        vec![Outside, Outside]
    );

    let boss = PI * 64.0 * 10.0;
    let (f, out) = edit_everywhere(
        Part::Boss,
        &json!({"kind": "copy", "translation": [-40.0, 0.0, 0.0]}),
    );
    assert!(close(volume(&f.kernel, &out["solid"]), BLOCK + 2.0 * boss));
    assert_eq!(
        probe(&f, &out, &[[70.0, 30.0, 25.0], [30.0, 30.0, 25.0]]),
        vec![Inside, Inside]
    );

    let (f, out) = edit_everywhere(
        Part::ThroughHole,
        &json!({"kind": "pattern", "translations": [[20.0, 0.0, 0.0], [40.0, 0.0, 0.0]]}),
    );
    assert!(close(volume(&f.kernel, &out["solid"]), BLOCK - 3.0 * hole));
    assert_eq!(
        probe(
            &f,
            &out,
            &[[30.0, 30.0, 10.0], [50.0, 30.0, 10.0], [70.0, 30.0, 10.0]]
        ),
        vec![Outside, Outside, Outside]
    );

    let pad = 20.0 * 20.0 * 8.0;
    let (f, out) = edit_everywhere(
        Part::Pad,
        &json!({"kind": "pattern", "translations": [[-30.0, 0.0, 0.0], [30.0, 0.0, 0.0]]}),
    );
    assert!(close(volume(&f.kernel, &out["solid"]), BLOCK + 3.0 * pad));
    assert_eq!(
        probe(
            &f,
            &out,
            &[[50.0, 30.0, 24.0], [20.0, 30.0, 24.0], [80.0, 30.0, 24.0]]
        ),
        vec![Inside, Inside, Inside]
    );
}

/// `editFeature` through every route refuses with `code` and leaves the
/// arena and journal unchanged; returns the v2 error.
fn refuse_everywhere(part: Part, expect: Option<&Value>, edit_json: &Value, code: &str) -> Value {
    let mut v2 = Value::Null;
    for route in ROUTES {
        let mut f = fixture(part);
        let reading = feature_at(&mut f, Route::V2);
        let expect = expect.cloned().unwrap_or_else(|| reading["expect"].clone());
        let before = state(&f.kernel);
        let error = edit(&mut f, route, &expect, edit_json).unwrap_err();
        assert_eq!(state(&f.kernel), before, "{part:?} {route:?}: {error}");
        if matches!(route, Route::V1) {
            assert!(error.is_string(), "{error}");
        } else {
            assert_eq!(error["details"]["kernelCode"], code, "{route:?}: {error}");
            v2 = error;
        }
    }
    v2
}

#[test]
fn edit_feature_refusals_are_typed_and_roll_back() {
    let stale = json!({"kind": "through_hole", "parameters": [{"name": "radius", "value": 6.0}]});
    let error = refuse_everywhere(
        Part::ThroughHole,
        Some(&stale),
        &json!({"kind": "delete"}),
        "feature:stale",
    );
    assert_eq!(error["details"]["refusalKind"], "invalid_input");
    assert_eq!(error["details"]["expected"], "radius = 6");
    assert!(
        error["details"]["found"]
            .as_str()
            .unwrap()
            .starts_with("radius = 5"),
        "{error}"
    );

    let wrong_kind = json!({"kind": "pocket"});
    let error = refuse_everywhere(
        Part::ThroughHole,
        Some(&wrong_kind),
        &json!({"kind": "delete"}),
        "feature:stale",
    );
    assert_eq!(error["details"]["found"], "through_hole");

    let error = refuse_everywhere(
        Part::Countersink,
        None,
        &json!({"kind": "set_parameter", "parameter": "stage_radius", "stage": 0, "value": 9.0}),
        "feature:not_editable",
    );
    assert_eq!(error["details"]["refusalKind"], "unsupported");
    assert_eq!(error["details"]["parameter"], "stage_radius");
    assert_eq!(error["details"]["stage"], 0);
    assert_eq!(error["category"], "unsupported");

    let error = refuse_everywhere(
        Part::Fillet,
        None,
        &json!({"kind": "move", "translation": [5.0, 0.0, 0.0]}),
        "feature:unsupported_edit",
    );
    assert_eq!(error["details"]["kind"], "fillet");
    assert_eq!(error["details"]["edit"], "move");

    let error = refuse_everywhere(
        Part::ThroughHole,
        None,
        &json!({"kind": "copy", "translation": [75.0, 0.0, 0.0]}),
        "feature:collision",
    );
    assert_eq!(error["details"]["refusalKind"], "limit");
    assert_eq!(error["details"]["instance"], 1);

    let error = refuse_everywhere(
        Part::ThroughHole,
        None,
        &set("depth", 4.0),
        "feature:unknown_parameter",
    );
    assert_eq!(error["details"]["parameter"], "depth");
}

#[test]
fn edit_feature_rejects_malformed_specs_before_running() {
    let mut f = fixture(Part::ThroughHole);
    let expect = feature_at(&mut f, Route::V2)["expect"].clone();
    let before = state(&f.kernel);
    let bad_edits = [
        json!({"kind": "delete", "extra": 1}),
        json!({"kind": "teleport"}),
        json!({"kind": "move", "translation": [1.0, 2.0]}),
        json!({"kind": "move", "translation": [1.0, 2.0, "x"]}),
        json!({"kind": "set_parameter", "parameter": "radius"}),
        json!({"kind": "set_parameter", "parameter": "stage_radius", "value": 3.0}),
        json!({"kind": "set_parameter", "parameter": "radius", "stage": 0, "value": 3.0}),
        json!({"kind": "set_parameter", "parameter": "diameter", "value": 3.0}),
        json!({"kind": "pattern", "translations": 3}),
    ];
    for bad in bad_edits {
        for route in [Route::Direct, Route::V2] {
            let error = edit(&mut f, route, &expect, &bad).unwrap_err();
            assert_eq!(error["code"], "invalid_argument", "{bad}: {error}");
            assert_eq!(state(&f.kernel), before, "{bad}");
        }
    }
    let bad_expects = [
        json!({"kind": "hole"}),
        json!({"kind": "through_hole", "parameters": [{"name": "radius"}]}),
        json!({"kind": "through_hole", "parameters": [{"name": "radius", "value": 5.0, "editable": true}]}),
        json!({"parameters": []}),
    ];
    for bad in bad_expects {
        let error = edit(&mut f, Route::V2, &bad, &json!({"kind": "delete"})).unwrap_err();
        assert_eq!(error["code"], "invalid_argument", "{bad}: {error}");
    }
    // An unknown top-level batch field is refused; so is `solid` inside the
    // direct spec.
    let error = batch(
        &mut f.kernel,
        Route::V2,
        "editFeature",
        &json!({"solid": f.solid, "face": f.face, "expect": expect, "edit": {"kind": "delete"}, "dryRun": true}),
    )
    .unwrap_err();
    assert_eq!(error["code"], "invalid_argument", "{error}");
    // So is one on the other two batch ops, on both envelopes, before they
    // run (the first envelope reports the message as a string).
    let refused = |error: &Value| {
        error.to_string().contains("unknown field")
            && (error.is_string() || error["code"] == "invalid_argument")
    };
    for route in [Route::V1, Route::V2] {
        let error = batch(
            &mut f.kernel,
            route,
            "featureAt",
            &json!({"solid": f.solid, "face": f.face, "extra": true}),
        )
        .unwrap_err();
        assert!(refused(&error), "{error}");
        let error = batch(
            &mut f.kernel,
            route,
            "deleteFaces",
            &json!({"solid": f.solid, "faces": [f.face], "option": {}}),
        )
        .unwrap_err();
        assert!(refused(&error), "{error}");
    }
    let spec =
        json!({"solid": f.solid, "face": f.face, "expect": expect, "edit": {"kind": "delete"}});
    let error = structured(
        f.kernel
            .edit_feature_json(f.solid, &spec, false)
            .unwrap_err(),
    );
    assert_eq!(error["code"], "invalid_argument", "{error}");
    assert_eq!(state(&f.kernel), before);
}
