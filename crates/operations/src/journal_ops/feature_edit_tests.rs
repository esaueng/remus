//! Journaled face-set deletes and feature edits
//! ([`super::delete_faces_journaled`], [`super::edit_feature_journaled`]).
//!
//! A through hole is deleted back to its block and edited (radius, move,
//! copy); each entry is checked for its kind, its origin, and that every
//! source face, edge and vertex is claimed (carried or deleted) on the
//! delete. Refusals leave the arena and the journal as they were.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeSet;

use remus_math::mat::Mat4;
use remus_math::vec::Vec3;
use remus_topology::Topology;
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::journal::{EntityEvent, EntityKey, EntryPayload, OpId, RecordedOrigin};
use remus_topology::solid::SolidId;

use super::{delete_faces_journaled, edit_feature_journaled};
use crate::OperationsError;
use crate::boolean::{BooleanOp, boolean};
use crate::delete_faces::{DeleteFacesError, DeleteRoute};
use crate::feature_model::{
    FeatureEdit, FeatureEditError, FeatureEditRoute, FeatureEditSpec, FeatureExpectation,
    FeatureQuality, Parameter, feature_at,
};
use crate::primitives::{make_box, make_cylinder};
use crate::transform::transform_solid;

/// A 100 × 60 × 20 block with a radius-5 through hole at (30, 30).
fn holed(t: &mut Topology) -> (SolidId, FaceId) {
    let block = make_box(t, 100.0, 60.0, 20.0).unwrap();
    let tool = make_cylinder(t, 5.0, 22.0).unwrap();
    transform_solid(t, tool, &Mat4::translation(30.0, 30.0, -1.0)).unwrap();
    let solid = boolean(t, BooleanOp::Cut, block, tool).unwrap();
    let wall = solid_faces(t, solid)
        .unwrap()
        .into_iter()
        .find(|&f| matches!(t.face(f).unwrap().surface(), FaceSurface::Cylinder(_)))
        .unwrap();
    (solid, wall)
}

fn volume(t: &Topology, s: SolidId) -> f64 {
    crate::measure::solid_volume(t, s, 0.01).unwrap()
}

/// The entry `op` names: its kind, origin and events.
fn entry(t: &Topology, op: OpId) -> (String, RecordedOrigin, Vec<(EntityKey, EntityEvent)>) {
    let journal = t.journal();
    let entry = journal
        .entries()
        .iter()
        .find(|entry| entry.op() == op)
        .expect("journal entry");
    let EntryPayload::Evolution { origin, events, .. } = entry.payload() else {
        panic!("not an evolution entry");
    };
    let events = events
        .iter()
        .map(|(ordinal, event)| (journal.key_of(*ordinal).unwrap(), event.clone()))
        .collect();
    (entry.kind().to_owned(), *origin, events)
}

/// Every source key the entry's events claim (deleted, or named as an
/// input).
fn claimed(t: &Topology, events: &[(EntityKey, EntityEvent)]) -> BTreeSet<EntityKey> {
    let journal = t.journal();
    let key = |ordinal| journal.key_of(ordinal).unwrap();
    let mut out = BTreeSet::new();
    for (subject, event) in events {
        match event {
            EntityEvent::Deleted => {
                out.insert(*subject);
            }
            EntityEvent::Preserved { from } | EntityEvent::Modified { from } => {
                out.insert(key(*from));
            }
            EntityEvent::Merged { from } => out.extend(from.iter().map(|&o| key(o))),
            EntityEvent::Generated { sources } => out.extend(sources.iter().map(|&o| key(o))),
            EntityEvent::Unresolved { .. } => {}
        }
    }
    out
}

fn source_keys(t: &Topology, s: SolidId) -> Vec<EntityKey> {
    let mut keys: Vec<EntityKey> = solid_faces(t, s)
        .unwrap()
        .into_iter()
        .map(|f| EntityKey::face(f.index()))
        .collect();
    keys.extend(
        solid_edges(t, s)
            .unwrap()
            .into_iter()
            .map(|e| EntityKey::edge(e.index())),
    );
    keys.extend(
        solid_vertices(t, s)
            .unwrap()
            .into_iter()
            .map(|v| EntityKey::vertex(v.index())),
    );
    keys
}

#[test]
fn delete_faces_journaled_claims_every_face_edge_and_vertex() {
    let mut t = Topology::new();
    let (solid, wall) = holed(&mut t);
    let sources = source_keys(&t, solid);
    let entries = t.journal().len();
    let deleted = delete_faces_journaled(&mut t, solid, &[wall]).unwrap();
    assert_eq!(deleted.route, DeleteRoute::Closure);
    assert_eq!(deleted.witness.as_str(), "agreed");
    assert!((volume(&t, deleted.solid) - 100.0 * 60.0 * 20.0).abs() < 1e-6);
    assert_eq!(t.journal().len(), entries + 1);
    assert!(deleted.map.deleted.contains(&wall.index()));

    let (kind, origin, events) = entry(&t, deleted.op);
    assert_eq!(kind, "delete_faces");
    assert_eq!(origin, RecordedOrigin::Construction);
    let claims = claimed(&t, &events);
    for key in &sources {
        assert!(claims.contains(key), "source {key:?} is not claimed");
    }
    // The hole's rims and seam are gone; the block's edges carried.
    assert!(
        events
            .iter()
            .any(|(k, e)| k.kind == remus_topology::journal::EntityKind::Edge
                && matches!(e, EntityEvent::Deleted))
    );
}

#[test]
fn delete_faces_journaled_refusal_leaves_arena_and_journal() {
    let mut t = Topology::new();
    let (solid, _) = holed(&mut t);
    let slots = t.allocated_slot_count();
    let entries = t.journal().len();
    let error = delete_faces_journaled(&mut t, solid, &[]).unwrap_err();
    assert!(
        matches!(
            error,
            OperationsError::DeleteFaces(DeleteFacesError::InvalidSelection { .. })
        ),
        "{error}"
    );
    assert_eq!(t.allocated_slot_count(), slots);
    assert_eq!(t.journal().len(), entries);
}

#[test]
fn edit_feature_journaled_records_each_route() {
    let mut t = Topology::new();
    let (solid, wall) = holed(&mut t);
    let reading = feature_at(&t, solid, wall).unwrap();
    let expect = FeatureExpectation::of(&reading);
    let v0 = volume(&t, solid);
    let hole = std::f64::consts::PI * 25.0 * 20.0;
    let spec = |edit| FeatureEditSpec {
        face: wall,
        expect: expect.clone(),
        edit,
    };

    // Delete: construction history on faces, edges and vertices.
    let sources = source_keys(&t, solid);
    let deleted = edit_feature_journaled(&mut t, solid, &spec(FeatureEdit::Delete)).unwrap();
    assert_eq!(
        deleted.route,
        FeatureEditRoute::DeleteFaces(DeleteRoute::Closure)
    );
    assert_eq!(deleted.quality, FeatureQuality::Exact);
    assert!((volume(&t, deleted.solid) - (v0 + hole)).abs() < 1e-6 * v0);
    let (kind, origin, events) = entry(&t, deleted.op);
    assert_eq!(kind, "edit_feature");
    assert_eq!(origin, RecordedOrigin::Construction);
    let claims = claimed(&t, &events);
    for key in &sources {
        assert!(claims.contains(key), "source {key:?} is not claimed");
    }

    // Radius: no route history, so the entry is inferred from geometry and
    // still names the block's faces.
    let resized = edit_feature_journaled(
        &mut t,
        solid,
        &spec(FeatureEdit::SetParameter {
            parameter: Parameter::Radius,
            value: 7.0,
        }),
    )
    .unwrap();
    assert_eq!(resized.route, FeatureEditRoute::ResizeCylindricalFace);
    let expected = v0 - std::f64::consts::PI * (49.0 - 25.0) * 20.0;
    assert!((volume(&t, resized.solid) - expected).abs() < 1e-6 * v0);
    let (kind, origin, events) = entry(&t, resized.op);
    assert_eq!(kind, "edit_feature");
    assert_eq!(origin, RecordedOrigin::Geometry);
    assert!(!resized.map.modified.is_empty());
    assert!(!events.is_empty());

    // Copy keeps the original and records an entry.
    let copied = edit_feature_journaled(
        &mut t,
        solid,
        &spec(FeatureEdit::Copy {
            translation: Vec3::new(30.0, 0.0, 0.0),
        }),
    )
    .unwrap();
    assert_eq!(copied.route, FeatureEditRoute::Boolean);
    assert!((volume(&t, copied.solid) - (v0 - hole)).abs() < 1e-6 * v0);
    assert_eq!(entry(&t, copied.op).0, "edit_feature");
}

#[test]
fn edit_feature_journaled_refusal_leaves_arena_and_journal() {
    let mut t = Topology::new();
    let (solid, wall) = holed(&mut t);
    let reading = feature_at(&t, solid, wall).unwrap();
    let mut stale = FeatureExpectation::of(&reading);
    stale.parameters[0].1 = 6.0;
    let slots = t.allocated_slot_count();
    let entries = t.journal().len();
    let error = edit_feature_journaled(
        &mut t,
        solid,
        &FeatureEditSpec {
            face: wall,
            expect: stale,
            edit: FeatureEdit::Delete,
        },
    )
    .unwrap_err();
    assert!(
        matches!(
            error,
            OperationsError::FeatureEdit(FeatureEditError::Stale { .. })
        ),
        "{error}"
    );
    assert_eq!(t.allocated_slot_count(), slots);
    assert_eq!(t.journal().len(), entries);

    // A collision after the work started also rolls back.
    let error = edit_feature_journaled(
        &mut t,
        solid,
        &FeatureEditSpec {
            face: wall,
            expect: FeatureExpectation::of(&reading),
            edit: FeatureEdit::Copy {
                translation: Vec3::new(75.0, 0.0, 0.0),
            },
        },
    )
    .unwrap_err();
    assert!(
        matches!(
            error,
            OperationsError::FeatureEdit(FeatureEditError::Collision { .. })
        ),
        "{error}"
    );
    assert_eq!(t.allocated_slot_count(), slots);
    assert_eq!(t.journal().len(), entries);
}
