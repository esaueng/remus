//! Strict exports refuse exact perpendicular cylinder section edges.
//!
//! A pipe tee's seam between cylinders of unequal radii is a quartic space
//! curve (`EdgeCurve::PerpendicularCylinderSection`). STEP AP203/AP214,
//! IGES and the current arena and snapshot formats have no entity that
//! states it exactly, so every ordinary writer refuses a body holding one,
//! naming the edge, before producing any output, rather than approximating
//! it. A body without such an edge writes exactly as before, even when a
//! refused body shares its arena.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::FRAC_PI_2;

use remus_io::IoError;
use remus_io::exact_edges::first_perpendicular_section_edge;
use remus_io::snapshot::{SnapshotError, write_snapshot};
use remus_math::analytic_intersection::{
    PerpendicularCylinderSectionCurve, PerpendicularCylinderSectionData, PerpendicularSectionSide,
};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::assembly::Assembly;
use remus_operations::primitives::make_box;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::solid_edges;
use remus_topology::solid::SolidId;

fn section() -> EdgeCurve {
    let curve = PerpendicularCylinderSectionCurve::new(PerpendicularCylinderSectionData {
        center: Point3::new(0.0, 0.0, 0.0),
        small_axis: Vec3::new(0.0, 0.0, 1.0),
        large_axis: Vec3::new(1.0, 0.0, 0.0),
        small_radius: 12.0,
        large_radius: 15.0,
        side: PerpendicularSectionSide::Positive,
    })
    .unwrap();
    EdgeCurve::PerpendicularCylinderSection(Box::new(curve))
}

/// Two boxes in one arena; the second gets one edge whose carrier is a
/// perpendicular cylinder section. The body is not meant to be valid: the
/// refusal must come before anything reads its geometry.
fn arena_with_a_section_edge() -> (Topology, SolidId, SolidId, EdgeId) {
    let mut topo = Topology::new();
    let clean = make_box(&mut topo, 10.0, 20.0, 30.0).unwrap();
    let tainted = make_box(&mut topo, 4.0, 5.0, 6.0).unwrap();
    let edge = solid_edges(&topo, tainted).unwrap()[3];
    let data = topo.edge_mut(edge).unwrap();
    data.set_curve(section());
    data.set_trim(Some((0.0, FRAC_PI_2)));
    (topo, clean, tainted, edge)
}

fn assert_refused(result: Result<String, IoError>, format: &str, edge: EdgeId) {
    match result {
        Err(IoError::UnsupportedEdgeCurve {
            format: f,
            curve,
            edge: e,
        }) => {
            assert_eq!(f, format);
            assert_eq!(curve, "perpendicular_cylinder_section");
            assert_eq!(e, edge.index());
        }
        Err(other) => panic!("{format}: wrong refusal {other}"),
        Ok(text) => panic!("{format}: wrote {} bytes", text.len()),
    }
}

#[test]
fn the_scan_finds_the_section_edge_only_in_its_body() {
    let (topo, clean, tainted, edge) = arena_with_a_section_edge();
    assert_eq!(
        first_perpendicular_section_edge(&topo, &[clean], &[]).unwrap(),
        None
    );
    assert_eq!(
        first_perpendicular_section_edge(&topo, &[tainted], &[]).unwrap(),
        Some(edge)
    );
    assert_eq!(
        first_perpendicular_section_edge(&topo, &[clean, tainted], &[]).unwrap(),
        Some(edge)
    );
    let sheet = topo.solid(tainted).unwrap().outer_shell();
    assert_eq!(
        first_perpendicular_section_edge(&topo, &[], &[sheet]).unwrap(),
        Some(edge)
    );
}

#[test]
fn strict_step_refuses_before_writing_anything() {
    let (topo, clean, tainted, edge) = arena_with_a_section_edge();
    assert_refused(remus_io::step::write_step(&topo, &[tainted]), "STEP", edge);
    // A clean body listed first does not get written on its own.
    assert_refused(
        remus_io::step::write_step(&topo, &[clean, tainted]),
        "STEP",
        edge,
    );
    let sheet = topo.solid(tainted).unwrap().outer_shell();
    assert_refused(
        remus_io::step::write_step_sheets(&topo, &[sheet]),
        "STEP",
        edge,
    );
    assert_refused(
        remus_io::step::write_step_bodies(&topo, &[clean], &[sheet]),
        "STEP",
        edge,
    );

    let mut assembly = Assembly::new("tee");
    assembly.add_root_component("clean", clean, Mat4::identity());
    assembly.add_root_component("seam", tainted, Mat4::identity());
    assert_refused(
        remus_io::step::write_step_assembly(&topo, &assembly),
        "STEP",
        edge,
    );
}

#[test]
fn iges_refuses_before_writing_anything() {
    let (topo, clean, tainted, edge) = arena_with_a_section_edge();
    assert_refused(
        remus_io::iges::write_iges(&topo, &[clean, tainted]),
        "IGES",
        edge,
    );
    assert_refused(
        remus_io::iges::write_iges_brep(
            &topo,
            &[clean, tainted],
            &remus_io::iges::IgesWriteOptions::default(),
        ),
        "IGES",
        edge,
    );
}

#[test]
fn the_arena_and_snapshot_formats_refuse_with_typed_errors() {
    let (topo, clean, tainted, edge) = arena_with_a_section_edge();
    match remus_io::arena_io::serialize_solids(&topo, &[clean, tainted]) {
        Err(IoError::UnsupportedEdgeCurve {
            format,
            curve,
            edge: e,
        }) => {
            assert_eq!(
                (format, curve, e),
                ("arena", "perpendicular_cylinder_section", edge.index())
            );
        }
        Err(other) => panic!("arena: wrong refusal {other}"),
        Ok(bytes) => panic!("arena: wrote {} bytes", bytes.len()),
    }
    match write_snapshot(&topo, "test-build", &[], remus_io::ImportLimits::default()) {
        Err(SnapshotError::InvalidRequest { reason }) => {
            assert!(
                reason.contains("perpendicular cylinder section"),
                "{reason}"
            );
        }
        Err(other) => panic!("snapshot: wrong refusal {other}"),
        Ok(bytes) => panic!("snapshot: wrote {} bytes", bytes.len()),
    }
}

#[test]
fn bodies_without_the_carrier_write_as_before() {
    let mut reference = Topology::new();
    let alone = make_box(&mut reference, 10.0, 20.0, 30.0).unwrap();
    let (topo, clean, _, _) = arena_with_a_section_edge();
    // Same handles (the clean box is built first in both arenas), so the
    // files must agree byte for byte.
    assert_eq!(alone.index(), clean.index());
    let expected = remus_io::step::write_step(&reference, &[alone]).unwrap();
    assert_eq!(
        remus_io::step::write_step(&topo, &[clean]).unwrap(),
        expected
    );
    assert_eq!(
        remus_io::iges::write_iges(&topo, &[clean]).unwrap(),
        remus_io::iges::write_iges(&reference, &[alone]).unwrap()
    );
    assert_eq!(
        remus_io::arena_io::serialize_solids(&topo, &[clean]).unwrap(),
        remus_io::arena_io::serialize_solids(&reference, &[alone]).unwrap()
    );
}
