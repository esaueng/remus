//! Strict exports refuse exact perpendicular cylinder section edges.
//!
//! A pipe tee's seam between cylinders of unequal radii is a quartic space
//! curve (`EdgeCurve::PerpendicularCylinderSection`). STEP AP203/AP214 and
//! IGES have no entity that states it exactly, so their writers refuse a
//! body holding one, naming the edge, before producing any output, rather
//! than approximating it. Remus's own formats state it exactly (arena
//! format 6, snapshot format 3). A body without such an edge writes exactly
//! as before, even when a refused body shares its arena.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::FRAC_PI_2;

use remus_io::IoError;
use remus_io::exact_edges::first_perpendicular_section_edge;
use remus_io::snapshot::{read_snapshot, write_snapshot};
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

/// Remus's own formats carry the carrier: the arena writes version 6 and
/// the snapshot format 3. Both writers, like their readers, certify a live
/// section edge's trim against its vertices, which this deliberately broken
/// body's are not on, so they refuse it, naming the edge, before writing
/// anything. With the edge's vertices moved onto its trim's ends, the arena
/// document and the snapshot are written and read back as written.
#[test]
fn the_arena_and_snapshot_formats_carry_the_carrier() {
    let (mut topo, clean, tainted, edge) = arena_with_a_section_edge();
    let limits = remus_io::ImportLimits::default();
    match remus_io::arena_io::serialize_solids(&topo, &[clean, tainted]) {
        Err(IoError::InvalidTopology { reason }) => {
            assert!(reason.contains("trim start lies"), "{reason}");
        }
        other => panic!("wrote a section edge off its vertices: {other:?}"),
    }
    match write_snapshot(&topo, "test-build", &[], limits) {
        Err(remus_io::snapshot::SnapshotError::InvalidRequest { reason }) => assert!(
            reason.starts_with(&format!("edge slot {}: ", edge.index()))
                && reason.contains("trim start lies"),
            "{reason}"
        ),
        other => panic!("snapshotted a section edge off its vertices: {other:?}"),
    }

    let (start, end) = {
        let data = topo.edge(edge).unwrap();
        (data.start(), data.end())
    };
    let origin = Point3::new(0.0, 0.0, 0.0);
    for (vertex, parameter) in [(start, 0.0), (end, FRAC_PI_2)] {
        let point = section().evaluate_with_endpoints(parameter, origin, origin);
        topo.vertex_mut(vertex).unwrap().set_point(point);
    }
    let bytes = remus_io::arena_io::serialize_solids(&topo, &[clean, tainted]).unwrap();
    assert!(bytes.starts_with(b"{\"version\":6,"));
    let mut target = Topology::new();
    let solids = remus_io::arena_io::deserialize_solids(&bytes, &mut target).unwrap();
    assert_eq!(
        remus_io::arena_io::serialize_solids(&target, &solids).unwrap(),
        bytes
    );

    let snapshot = write_snapshot(&topo, "test-build", &[], limits).unwrap();
    assert_eq!(u32::from_le_bytes(snapshot[8..12].try_into().unwrap()), 3);
    let restored = read_snapshot(&snapshot, "test-build", limits)
        .unwrap()
        .topology;
    assert_eq!(
        write_snapshot(&restored, "test-build", &[], limits).unwrap(),
        snapshot
    );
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
