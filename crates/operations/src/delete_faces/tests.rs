//! Unit tests for the face-set delete's routing and checks.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::collections::BTreeSet;

use remus_topology::Topology;
use remus_topology::explorer::{face_vertices, solid_faces};
use remus_topology::face::FaceId;

use super::checks::{Expected, expected_change};
use super::{DeleteFacesError, DeleteRoute, delete_faces};
use crate::OperationsError;
use crate::primitives::make_box;

fn top_face(topo: &Topology, solid: remus_topology::solid::SolidId, z: f64) -> FaceId {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            face_vertices(topo, face)
                .unwrap()
                .into_iter()
                .all(|v| (topo.vertex(v).unwrap().point().z() - z).abs() < 1e-9)
        })
        .unwrap()
}

#[test]
fn route_names_are_stable() {
    assert_eq!(DeleteRoute::Closure.as_str(), "closure");
    assert_eq!(DeleteRoute::BlendCluster.as_str(), "blend_cluster");
    assert_eq!(DeleteRoute::RemoveBlends.as_str(), "remove_blends");
    assert_eq!(DeleteRoute::Defeature.as_str(), "defeature");
}

#[test]
fn a_box_face_bounds_a_growth() {
    // Every edge of a box's top is convex: deleting it would add material
    // (were there anything to close it with).
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();
    let top = top_face(&topo, solid, 4.0);
    let selected: BTreeSet<FaceId> = std::iter::once(top).collect();
    assert_eq!(expected_change(&topo, solid, &selected), Expected::Grows);
}

#[test]
fn a_box_top_is_refused_unchanged() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();
    let top = top_face(&topo, solid, 4.0);
    let slots = topo.allocated_slot_count();
    let error = delete_faces(&mut topo, solid, &[top]).err().unwrap();
    assert!(
        matches!(
            error,
            OperationsError::DeleteFaces(DeleteFacesError::AmbiguousClosure { .. })
        ),
        "{error}"
    );
    assert_eq!(topo.allocated_slot_count(), slots);
}

#[test]
fn error_codes_and_kinds() {
    let cases = [
        (
            DeleteFacesError::InvalidSelection {
                reason: String::new(),
            },
            "delete_faces:invalid_selection",
        ),
        (
            DeleteFacesError::AmbiguousClosure {
                closures: 2,
                reason: String::new(),
            },
            "delete_faces:ambiguous_closure",
        ),
        (
            DeleteFacesError::UnsupportedNeighbour {
                face: 0,
                surface: "cylinder",
                detail: String::new(),
            },
            "delete_faces:unsupported_neighbour",
        ),
        (
            DeleteFacesError::BlendConsumedFace {
                faces: vec![1],
                reason: String::new(),
            },
            "delete_faces:blend_consumed_face",
        ),
        (
            DeleteFacesError::CheckFailed {
                route: "closure",
                reason: String::new(),
            },
            "delete_faces:check_failed",
        ),
    ];
    for (error, code) in cases {
        assert_eq!(error.code(), code);
        let wrapped: OperationsError = error.into();
        assert!(wrapped.to_string().starts_with("delete faces: "));
    }
}
