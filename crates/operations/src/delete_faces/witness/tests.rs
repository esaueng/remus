//! Unit tests for the witness: its cells and material against closed
//! forms, its verdicts, and its refusal of a wrong closure.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeSet;

use remus_math::aabb::Aabb3;
use remus_math::mat::Mat4;
use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::explorer::{face_vertices, solid_faces};
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;
use remus_topology::topology::live_state;

use super::cells::{BUDGET, cover};
use super::sides::{material, region};
use super::{Mode, WitnessVerdict, judge, mode, neighbours};
use crate::OperationsError;
use crate::boolean::{BooleanOp, boolean};
use crate::delete_faces::carrier::{Carrier, Curved, Plane};
use crate::delete_faces::checks::{Expected, expected_change};
use crate::delete_faces::{DeleteFacesError, DeleteRoute, SUBSTITUTE, delete_faces};
use crate::primitives::make_box;

const EPS: f64 = 1e-9;

fn placed_box(topo: &mut Topology, min: [f64; 3], max: [f64; 3]) -> SolidId {
    let solid = make_box(topo, max[0] - min[0], max[1] - min[1], max[2] - min[2]).unwrap();
    crate::transform::transform_solid(topo, solid, &Mat4::translation(min[0], min[1], min[2]))
        .unwrap();
    solid
}

/// A 100 × 60 × 20 block with a slot across y, between x = 40 and x = 60,
/// from `floor` to the top; and the slot's three faces.
fn slotted(topo: &mut Topology, floor: f64) -> (SolidId, BTreeSet<FaceId>) {
    let block = placed_box(topo, [0.0; 3], [100.0, 60.0, 20.0]);
    let cutter = placed_box(topo, [40.0, -10.0, floor], [60.0, 70.0, 30.0]);
    let solid = boolean(topo, BooleanOp::Cut, block, cutter).unwrap();
    let slot = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            let points: Vec<Point3> = face_vertices(topo, face)
                .unwrap()
                .into_iter()
                .map(|v| topo.vertex(v).unwrap().point())
                .collect();
            let all = |f: &dyn Fn(Point3) -> bool| points.iter().all(|&p| f(p));
            all(&|p| (p.x() - 40.0).abs() < EPS)
                || all(&|p| (p.x() - 60.0).abs() < EPS)
                || all(&|p| (p.z() - floor).abs() < EPS)
        })
        .collect();
    (solid, slot)
}

fn volume(topo: &Topology, solid: SolidId) -> f64 {
    crate::measure::solid_volume(topo, solid, 1e-3).unwrap()
}

fn cell_volume(cell: Aabb3, within: Aabb3) -> f64 {
    let d = |lo: f64, hi: f64, a: f64, b: f64| (hi.min(b) - lo.max(a)).max(0.0);
    d(cell.min.x(), cell.max.x(), within.min.x(), within.max.x())
        * d(cell.min.y(), cell.max.y(), within.min.y(), within.max.y())
        * d(cell.min.z(), cell.max.z(), within.min.z(), within.max.z())
}

#[test]
fn verdict_names_are_stable() {
    assert_eq!(WitnessVerdict::Agreed.as_str(), "agreed");
    assert_eq!(WitnessVerdict::Declined(String::new()).as_str(), "declined");
    assert_eq!(WitnessVerdict::NotRun.as_str(), "not_run");
}

#[test]
fn a_slot_is_covered_by_one_clean_cell_of_the_block() {
    let mut topo = Topology::new();
    let (solid, slot) = slotted(&mut topo, 10.0);
    assert_eq!(slot.len(), 3);
    let reading = neighbours(&topo, solid, &slot, EPS).unwrap();
    // Three carriers: the top (in two pieces, either side of the slot),
    // and the front and the back (each one face, notched by the slot).
    assert_eq!(reading.classes.len(), 3);
    assert_eq!(reading.class_of.len(), 4);
    let expected = expected_change(&topo, solid, &slot);
    assert_eq!(expected, Expected::Grows);
    let mode = mode(&topo, &reading, expected, 1e-6).unwrap();
    assert_eq!(mode, Mode::Intersection);
    let cover = cover(&topo, solid, &slot, &reading, mode, 120.0).unwrap();
    assert_eq!(cover.cells.len(), 1);
    let cell = cover.cells[0];
    // It holds the slot with room, and meets neither the bottom nor the
    // block's ends.
    assert!(cell.min.x() < 40.0 && cell.max.x() > 60.0, "{cell:?}");
    assert!(cell.min.y() < 0.0 && cell.max.y() > 60.0, "{cell:?}");
    assert!(cell.min.z() < 10.0 && cell.max.z() > 20.0, "{cell:?}");
    assert!(cell.min.z() > 0.0 && cell.min.x() > 0.0 && cell.max.x() < 100.0);

    // `M ∩ B` is the block within the cell.
    let b = region(&mut topo, &cover).unwrap();
    let m = material(&mut topo, b, cell, &reading.classes, mode).unwrap();
    let block = Aabb3 {
        min: Point3::new(0.0, 0.0, 0.0),
        max: Point3::new(100.0, 60.0, 20.0),
    };
    let expected = cell_volume(cell, block);
    assert!((volume(&topo, m) - expected).abs() < 1e-9 * expected);
}

fn floor_plane() -> Carrier {
    Carrier::Plane(Plane {
        normal: Vec3::new(0.0, 0.0, 1.0),
        anchor: Point3::new(0.0, 0.0, 0.0),
    })
}

fn post(reversed: bool) -> Carrier {
    Carrier::Curved {
        surface: Curved::Cylinder(
            CylindricalSurface::new(Point3::new(0.0, 0.0, -5.0), Vec3::new(0.0, 0.0, 1.0), 2.0)
                .unwrap(),
        ),
        reversed,
    }
}

fn one_cell(topo: &mut Topology) -> (SolidId, Aabb3) {
    let cell = Aabb3 {
        min: Point3::new(-3.0, -3.0, -1.0),
        max: Point3::new(3.0, 3.0, 1.5),
    };
    let cover = super::cells::Cover {
        cells: vec![cell],
        margin: 0.1,
    };
    (region(topo, &cover).unwrap(), cell)
}

#[test]
fn a_union_of_sides_is_a_post_on_its_floor() {
    // Material below z = 0, or inside the post: the cell holds 36 below the
    // floor and the post's 1.5 high piece above it.
    let mut topo = Topology::new();
    let (b, cell) = one_cell(&mut topo);
    let m = material(
        &mut topo,
        b,
        cell,
        &[floor_plane(), post(false)],
        Mode::Union,
    )
    .unwrap();
    let expected = 36.0 + std::f64::consts::PI * 4.0 * 1.5;
    assert!((volume(&topo, m) - expected).abs() < 1e-9 * expected);
}

#[test]
fn an_intersection_of_sides_is_a_bored_floor() {
    // Material below z = 0 and outside a bore of radius 2.
    let mut topo = Topology::new();
    let (b, cell) = one_cell(&mut topo);
    let m = material(
        &mut topo,
        b,
        cell,
        &[floor_plane(), post(true)],
        Mode::Intersection,
    )
    .unwrap();
    let expected = 36.0 - std::f64::consts::PI * 4.0;
    assert!((volume(&topo, m) - expected).abs() < 1e-9 * expected);
}

#[test]
fn the_material_reads_points_by_the_sides() {
    let classes = [floor_plane(), post(false)];
    let at = |x, z| Point3::new(x, 0.0, z);
    assert_eq!(
        super::material(&classes, Mode::Union, at(2.5, 0.5), 1e-6),
        Some(false)
    );
    assert_eq!(
        super::material(&classes, Mode::Union, at(1.0, 0.5), 1e-6),
        Some(true)
    );
    assert_eq!(
        super::material(&classes, Mode::Intersection, at(1.0, 0.5), 1e-6),
        Some(false)
    );
    assert_eq!(
        super::material(&classes, Mode::Intersection, at(1.0, -0.5), 1e-6),
        Some(true)
    );
    // On a carrier, a side cannot tell.
    assert_eq!(
        super::material(&classes, Mode::Intersection, at(2.0, -0.5), 1e-6),
        None
    );
}

#[test]
fn the_witness_agrees_with_a_closed_slot() {
    let mut topo = Topology::new();
    let (solid, slot) = slotted(&mut topo, 10.0);
    let faces: Vec<FaceId> = slot.into_iter().collect();
    let result = delete_faces(&mut topo, solid, &faces).unwrap();
    assert_eq!(result.route, DeleteRoute::Closure);
    assert_eq!(result.witness, WitnessVerdict::Agreed);
}

#[test]
fn a_wrong_closure_reads_another_solid() {
    // A slot "closed" only halfway: sound, grown, and wrong.
    let mut topo = Topology::new();
    let (solid, slot) = slotted(&mut topo, 10.0);
    let (wrong, _) = slotted(&mut topo, 15.0);
    let expected = expected_change(&topo, solid, &slot);
    let error = judge(&topo, solid, &slot, wrong, &[], expected).unwrap_err();
    assert!(
        matches!(
            error,
            OperationsError::DeleteFaces(DeleteFacesError::WitnessDisagrees { .. })
        ),
        "{error}"
    );
    assert_eq!(
        DeleteFacesError::WitnessDisagrees {
            reason: String::new()
        }
        .code(),
        "delete_faces:witness_disagrees"
    );
}

#[test]
fn a_wrong_closure_is_never_returned() {
    // Through the test seam the closure's result is a half-closed slot. Its
    // checks pass; the witness refuses it, in the closure's transaction.
    let mut topo = Topology::new();
    let (solid, slot) = slotted(&mut topo, 10.0);
    let faces: Vec<FaceId> = slot.into_iter().collect();
    let before = (
        live_state(&topo),
        remus_io::step::writer::write_step(&topo, &[solid]).unwrap(),
    );
    SUBSTITUTE.with(|s| {
        *s.borrow_mut() = Some(Box::new(|topo: &mut Topology, _| Ok(slotted(topo, 15.0).0)));
    });
    let outcome = delete_faces(&mut topo, solid, &faces);
    SUBSTITUTE.with(|s| s.borrow_mut().take());
    match outcome {
        Err(error) => {
            assert!(
                matches!(
                    error,
                    OperationsError::DeleteFaces(DeleteFacesError::WitnessDisagrees { .. })
                ),
                "{error}"
            );
            assert_eq!(
                (
                    live_state(&topo),
                    remus_io::step::writer::write_step(&topo, &[solid]).unwrap(),
                ),
                before
            );
        }
        // A fallback route may close the slot on its own.
        Ok(result) => assert_ne!(result.route, DeleteRoute::Closure),
    }
}

#[test]
fn an_exhausted_budget_declines_and_keeps_the_result() {
    let mut topo = Topology::new();
    let (solid, slot) = slotted(&mut topo, 10.0);
    let faces: Vec<FaceId> = slot.into_iter().collect();
    BUDGET.with(|b| b.set(Some(0)));
    let result = delete_faces(&mut topo, solid, &faces);
    BUDGET.with(|b| b.set(None));
    let result = result.unwrap();
    assert_eq!(result.route, DeleteRoute::Closure);
    match &result.witness {
        WitnessVerdict::Declined(reason) => assert!(reason.contains("cells"), "{reason}"),
        other => panic!("expected a decline, got {other:?}"),
    }
}
