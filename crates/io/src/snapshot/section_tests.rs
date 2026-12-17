//! Snapshot format 3: live perpendicular cylinder section edges.
//!
//! A session holding a section edge is written as format 3 and read back
//! with its carriers and trims bit for bit; a session without one is still
//! written as format 2. The writer refuses a section edge whose trim the
//! reader would refuse, and the reader refuses, before building anything,
//! re-sealed snapshots whose section carrier, side, tag, trim or frame
//! version is wrong.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::TAU;

use remus_math::analytic_intersection::PerpendicularCylinderSectionData;
use remus_math::vec::Point3;
use remus_operations::primitives::make_box;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

use super::*;
use crate::perpendicular_section::SNAPSHOT_SECTION_EDGE_TAG;
use crate::perpendicular_section::test_support::{edge_curve, tee, tilted};

const BUILD: &str = "remus-test/section";

/// The open trim the tests store: unusual values, so their bits are easy
/// to find in the payload.
const OPEN: (f64, f64) = (0.3125, 2.0625);

/// The closed trim: one whole loop, unwrapped past the seam.
const CLOSED: (f64, f64) = (-0.5, TAU - 0.5);

/// Adds a section edge on `data` with `trim`, its vertices placed where
/// the trim's ends evaluate (one vertex for a closed loop, either way
/// round).
fn add_section(
    topo: &mut Topology,
    data: PerpendicularCylinderSectionData,
    trim: (f64, f64),
) -> EdgeId {
    let curve = edge_curve(data);
    let origin = Point3::new(0.0, 0.0, 0.0);
    let start_point = curve.evaluate_with_endpoints(trim.0, origin, origin);
    let start = topo.add_vertex(Vertex::new(start_point, 1e-7));
    let closed = ((trim.1 - trim.0).abs() - TAU).abs() < 1e-12;
    let end = if closed {
        start
    } else {
        let end_point = curve.evaluate_with_endpoints(trim.1, origin, origin);
        topo.add_vertex(Vertex::new(end_point, 1e-7))
    };
    let mut edge = Edge::new(start, end, curve);
    edge.set_trim(Some(trim));
    topo.add_edge(edge)
}

/// A box solid beside section edges of both sides on both carriers, open
/// and closed, two of them in a wire.
fn section_session() -> (Topology, Vec<EdgeId>) {
    let mut topo = Topology::new();
    make_box(&mut topo, 1.0, 2.0, 3.0).unwrap();
    let mut sections = Vec::new();
    for data in [tee(1), tee(-1), tilted(1), tilted(-1)] {
        sections.push(add_section(&mut topo, data, OPEN));
        sections.push(add_section(&mut topo, data, CLOSED));
    }
    let loop_edge = sections[1];
    topo.add_wire(Wire::new(vec![OrientedEdge::new(loop_edge, true)], true).unwrap());
    (topo, sections)
}

/// A session with one open section edge on the tilted carrier.
fn one_section() -> Topology {
    let mut topo = Topology::new();
    add_section(&mut topo, tilted(-1), OPEN);
    topo
}

fn write(topo: &Topology) -> Result<Vec<u8>, SnapshotError> {
    write_snapshot(topo, BUILD, &[7, 11], ImportLimits::default())
}

fn read(bytes: &[u8]) -> Result<SessionSnapshot, SnapshotError> {
    read_snapshot(bytes, BUILD, ImportLimits::default())
}

fn version_of(bytes: &[u8]) -> u32 {
    u32::from_le_bytes(bytes[8..12].try_into().unwrap())
}

fn payload_length_at(bytes: &[u8]) -> usize {
    13 + usize::from(bytes[12])
}

/// Re-seals edited bytes with a valid digest and payload length, as a
/// hostile writer would.
fn reseal(mut bytes: Vec<u8>) -> Vec<u8> {
    let at = payload_length_at(&bytes);
    let payload = bytes.len() - at - 8 - DIGEST_BYTES;
    bytes[at..at + 8].copy_from_slice(&(payload as u64).to_le_bytes());
    let content = bytes.len() - DIGEST_BYTES;
    let digest = digest_of(&bytes[..content]);
    bytes[content..content + 8].copy_from_slice(&digest.0[0].to_le_bytes());
    bytes[content + 8..].copy_from_slice(&digest.0[1].to_le_bytes());
    bytes
}

/// Where the tilted carrier's tag 7 sits in `bytes` (its centre follows).
fn section_tag(bytes: &[u8]) -> usize {
    let mut needle = vec![SNAPSHOT_SECTION_EDGE_TAG];
    needle.extend_from_slice(&tilted(1).center.0[0].to_le_bytes());
    let found: Vec<usize> = bytes
        .windows(needle.len())
        .enumerate()
        .filter_map(|(at, window)| (window == needle.as_slice()).then_some(at))
        .collect();
    assert_eq!(found.len(), 1, "one tilted section carrier");
    found[0]
}

/// Offsets after the tag of an edge whose tolerance is unset.
const SIDE: usize = 89;
const TRIM_FLAG: usize = 91;
const TRIM_START: usize = 92;
const TRIM_END: usize = 100;

fn refusal(bytes: Vec<u8>) -> String {
    match read(&reseal(bytes)) {
        Err(error) => error.to_string(),
        Ok(_) => panic!("a malformed section snapshot was read"),
    }
}

#[test]
fn section_sessions_round_trip_as_format_3() {
    let (topo, sections) = section_session();
    let bytes = write(&topo).unwrap();
    assert_eq!(version_of(&bytes), NEWEST_SNAPSHOT_FORMAT_VERSION);
    assert_eq!(version_of(&bytes), 3);
    assert_eq!(bytes, write(&topo).unwrap(), "writes are deterministic");

    let restored = read(&bytes).unwrap();
    assert_eq!(restored.session, vec![7, 11]);
    // The restored session writes the same bytes: every slot came back.
    assert_eq!(write(&restored.topology).unwrap(), bytes);
    for id in sections {
        let (before, after) = (topo.edge(id).unwrap(), restored.topology.edge(id).unwrap());
        let (
            EdgeCurve::PerpendicularCylinderSection(a),
            EdgeCurve::PerpendicularCylinderSection(b),
        ) = (before.curve(), after.curve())
        else {
            panic!("edge {id:?} lost its section carrier");
        };
        assert!(
            a.data().bits_eq(b.data()),
            "{:?} vs {:?}",
            a.data(),
            b.data()
        );
        let (t0, t1) = before.trim().unwrap();
        let (u0, u1) = after.trim().unwrap();
        assert_eq!((t0.to_bits(), t1.to_bits()), (u0.to_bits(), u1.to_bits()));
        assert_eq!(after.strict_domain().unwrap(), (t0, t1));
        for t in [t0, f64::midpoint(t0, t1), t1] {
            let o = Point3::new(0.0, 0.0, 0.0);
            let (p, q) = (
                before.curve().evaluate_with_endpoints(t, o, o),
                after.curve().evaluate_with_endpoints(t, o, o),
            );
            assert_eq!(p.0.map(f64::to_bits), q.0.map(f64::to_bits));
        }
    }
}

#[test]
fn sessions_without_sections_are_still_format_2() {
    let mut topo = Topology::new();
    make_box(&mut topo, 1.0, 2.0, 3.0).unwrap();
    let bytes = write(&topo).unwrap();
    assert_eq!(version_of(&bytes), SNAPSHOT_FORMAT_VERSION);
    assert_eq!(version_of(&bytes), 2);
    let restored = read(&bytes).unwrap();
    assert_eq!(write(&restored.topology).unwrap(), bytes);
    // The same session with a section edge added needs format 3.
    let mut with_section = topo.clone();
    add_section(&mut with_section, tee(1), OPEN);
    assert_eq!(version_of(&write(&with_section).unwrap()), 3);
}

#[test]
fn the_writer_refuses_trims_the_reader_would() {
    let cases = [
        (None, "needs an explicit trim"),
        // `Edge::set_trim` never stores a non-finite trim: it is cleared.
        (Some((0.0, f64::NAN)), "needs an explicit trim"),
        (Some((2.0, 2.0)), "empty trim"),
        (Some((0.0, 7.0)), "no authority on its loop"),
    ];
    for (trim, defect) in cases {
        let mut topo = Topology::new();
        make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        let edge = add_section(&mut topo, tee(1), OPEN);
        topo.edge_mut(edge).unwrap().set_trim(trim);
        let slot = edge.index();
        match write(&topo) {
            Err(SnapshotError::InvalidRequest { reason }) => assert!(
                reason.starts_with(&format!("edge slot {slot}: ")) && reason.contains(defect),
                "{defect}: {reason}"
            ),
            other => panic!("{defect}: expected a refusal, got {other:?}"),
        }
    }
    // A closed loop's trim must span exactly one period.
    let mut topo = Topology::new();
    let edge = add_section(&mut topo, tee(-1), CLOSED);
    topo.edge_mut(edge).unwrap().set_trim(Some(OPEN));
    assert!(matches!(
        write(&topo),
        Err(SnapshotError::InvalidRequest { .. })
    ));
}

#[test]
fn malformed_section_trims_are_refused_on_read() {
    let bytes = write(&one_section()).unwrap();
    let tag = section_tag(&bytes);
    assert_eq!(bytes[tag + TRIM_FLAG - 1], 0, "no edge tolerance");
    assert_eq!(bytes[tag + TRIM_FLAG], 1, "an explicit trim");
    assert_eq!(
        bytes[tag + TRIM_START..tag + TRIM_END],
        OPEN.0.to_le_bytes()
    );
    assert_eq!(
        bytes[tag + TRIM_END..tag + TRIM_END + 8],
        OPEN.1.to_le_bytes()
    );
    let set_end = |value: f64| {
        let mut edited = bytes.clone();
        edited[tag + TRIM_END..tag + TRIM_END + 8].copy_from_slice(&value.to_le_bytes());
        edited
    };
    for (edited, defect) in [
        (set_end(f64::NAN), "non-finite trim"),
        (set_end(OPEN.0), "empty trim"),
        (set_end(OPEN.0 + 7.0), "no authority on its loop"),
    ] {
        let reason = refusal(edited);
        assert!(reason.contains(defect), "{defect}: {reason}");
    }
    // The trim left out: the flag cleared and its sixteen bytes removed.
    let mut missing = bytes.clone();
    missing[tag + TRIM_FLAG] = 0;
    missing.drain(tag + TRIM_START..tag + TRIM_END + 8);
    let reason = refusal(missing);
    assert!(reason.contains("needs an explicit trim"), "{reason}");
}

#[test]
fn malformed_section_carriers_tags_and_frames_are_refused() {
    let bytes = write(&one_section()).unwrap();
    assert!(read(&bytes).is_ok());
    let tag = section_tag(&bytes);

    let mut side = bytes.clone();
    side[tag + SIDE] = 2;
    assert!(refusal(side).contains("invalid section side"));

    // The smaller axis's x component moved off unit length.
    let mut axis = bytes.clone();
    axis[tag + 25..tag + 33].copy_from_slice(&0.61_f64.to_le_bytes());
    assert!(refusal(axis).contains("invalid perpendicular cylinder section"));

    // Equal radii are an ellipse, not a section.
    let mut radii = bytes.clone();
    let small = radii[tag + 73..tag + 81].to_vec();
    radii[tag + 81..tag + 89].copy_from_slice(&small);
    assert!(refusal(radii).contains("invalid perpendicular cylinder section"));

    // An unknown tag where the carrier's is.
    let mut unknown = bytes.clone();
    unknown[tag] = 8;
    assert!(refusal(unknown).contains("invalid edge curve"));

    // A format 2 or 1 frame cannot hold tag 7.
    for old in [1_u32, 2] {
        let mut frame = bytes.clone();
        frame[8..12].copy_from_slice(&old.to_le_bytes());
        assert!(
            refusal(frame).contains("invalid edge curve"),
            "format {old}"
        );
    }
    // A format past 3 is not read at all.
    let mut newer = bytes;
    newer[8..12].copy_from_slice(&4_u32.to_le_bytes());
    assert_eq!(
        read(&reseal(newer)).err(),
        Some(SnapshotError::UnsupportedFormat {
            found: 4,
            expected: 3
        })
    );
}

#[test]
fn section_snapshots_are_held_to_the_budgets() {
    let (topo, _) = section_session();
    let bytes = write(&topo).unwrap();
    let tight = ImportLimits {
        max_input_bytes: bytes.len() - 1,
        ..ImportLimits::default()
    };
    assert!(matches!(
        write_snapshot(&topo, BUILD, &[7, 11], tight),
        Err(SnapshotError::LimitExceeded { .. })
    ));
    assert!(matches!(
        read_snapshot(&bytes, BUILD, tight),
        Err(SnapshotError::LimitExceeded { .. })
    ));
    let few = ImportLimits {
        max_model_entities: 4,
        ..ImportLimits::default()
    };
    assert!(matches!(
        read_snapshot(&bytes, BUILD, few),
        Err(SnapshotError::LimitExceeded { .. })
    ));
    // Truncated inside the carrier: refused as corrupt, nothing built.
    let tag = section_tag(&write(&one_section()).unwrap());
    let mut truncated = write(&one_section()).unwrap();
    truncated.truncate(tag + 40);
    truncated.extend_from_slice(&[0; DIGEST_BYTES]);
    assert!(matches!(
        read(&reseal(truncated)),
        Err(SnapshotError::Corrupt { .. })
    ));
}

/// A session with one closed section loop on the tilted carrier.
fn one_loop() -> Topology {
    let mut topo = Topology::new();
    add_section(&mut topo, tilted(1), CLOSED);
    topo
}

fn invalid(bytes: Vec<u8>) -> String {
    match read(&reseal(bytes)) {
        Err(SnapshotError::Invalid { reason }) => reason,
        other => panic!("expected an invalid snapshot, got {other:?}"),
    }
}

fn set_real(bytes: &mut [u8], at: usize, value: f64) {
    bytes[at..at + 8].copy_from_slice(&value.to_le_bytes());
}

/// A re-sealed snapshot whose section trim is still a valid trim on its
/// loop (finite, nonempty, within one period) but no longer runs between
/// the edge's vertices is refused before anything is built: shifted along
/// an open arc or a closed loop, reversed on an open arc, read on the other
/// side's carrier, or between swapped or other vertices.
#[test]
fn section_trims_off_their_vertices_are_refused_on_read() {
    let mut topo = one_section();
    topo.add_vertex(Vertex::new(Point3::new(100.0, 0.0, 0.0), 1e-7));
    let bytes = write(&topo).unwrap();
    assert!(read(&bytes).is_ok());
    let tag = section_tag(&bytes);
    assert_eq!(&bytes[tag - 2..tag], &[0, 1], "start and end vertex slots");

    let mut shifted = bytes.clone();
    set_real(&mut shifted, tag + TRIM_START, OPEN.0 + 0.25);
    set_real(&mut shifted, tag + TRIM_END, OPEN.1 + 0.25);
    let mut reversed = bytes.clone();
    set_real(&mut reversed, tag + TRIM_START, OPEN.1);
    set_real(&mut reversed, tag + TRIM_END, OPEN.0);
    let mut flipped = bytes.clone();
    assert_eq!(flipped[tag + SIDE], 1, "side -1");
    flipped[tag + SIDE] = 0;
    let mut swapped = bytes.clone();
    swapped[tag - 2..tag].copy_from_slice(&[1, 0]);
    let mut other = bytes;
    other[tag - 1] = 2;
    for (edited, defect) in [
        (shifted, "trim start lies"),
        (reversed, "trim start lies"),
        (flipped, "trim start lies"),
        (swapped, "trim start lies"),
        (other, "trim end lies"),
    ] {
        let reason = invalid(edited);
        assert!(
            reason.starts_with("live edge 0: ") && reason.contains(defect),
            "{defect}: {reason}"
        );
    }

    // A closed loop shifted by a quarter, still exactly one period.
    let bytes = write(&one_loop()).unwrap();
    assert!(read(&bytes).is_ok());
    let tag = section_tag(&bytes);
    let mut shifted = bytes;
    set_real(&mut shifted, tag + TRIM_START, CLOSED.0 + 0.25);
    set_real(&mut shifted, tag + TRIM_END, CLOSED.1 + 0.25);
    assert!(invalid(shifted).contains("trim start lies"));
}

/// The vertex and edge tolerances a section edge is certified with are
/// finite, non-negative and within the arena's entity bound, on read.
#[test]
fn section_tolerances_are_bounded_on_read() {
    let mut topo = Topology::new();
    let edge = add_section(&mut topo, tilted(-1), OPEN);
    topo.edge_mut(edge)
        .unwrap()
        .set_tolerance(Some(1e-6))
        .unwrap();
    let bytes = write(&topo).unwrap();
    assert!(read(&bytes).is_ok());
    let tag = section_tag(&bytes);
    // With an edge tolerance the trim moves eight bytes on.
    assert_eq!(bytes[tag + SIDE + 1], 1, "an edge tolerance");
    assert_eq!(
        bytes[tag + SIDE + 2..tag + SIDE + 10],
        1e-6_f64.to_le_bytes()
    );
    let start = topo.edge(edge).unwrap().start();
    let point = topo.vertex(start).unwrap().point();
    let mut needle: Vec<u8> = point.0.iter().flat_map(|v| v.to_le_bytes()).collect();
    needle.extend_from_slice(&1e-7_f64.to_le_bytes());
    let vertex = bytes
        .windows(needle.len())
        .position(|window| window == needle.as_slice())
        .expect("the start vertex in the payload");
    for value in [f64::NAN, f64::INFINITY, -1e-7, 1.0] {
        let mut edited = bytes.clone();
        set_real(&mut edited, vertex + 24, value);
        assert!(
            invalid(edited).contains("start vertex tolerance"),
            "{value}"
        );
        let mut edited = bytes.clone();
        set_real(&mut edited, tag + SIDE + 2, value);
        assert!(invalid(edited).contains("own tolerance"), "{value}");
    }
}

/// The writer refuses a live section edge whose trim no longer runs
/// between its vertices, or whose tolerances the reader would refuse,
/// naming the edge slot: the reader never sees what it would refuse.
#[test]
fn the_writer_refuses_section_ends_the_reader_would() {
    type Edit = fn(&mut Topology, EdgeId);
    let cases: [(&str, Edit); 5] = [
        ("trim start lies", |topo, edge| {
            let start = topo.edge(edge).unwrap().start();
            topo.vertex_mut(start)
                .unwrap()
                .set_point(Point3::new(0.0, 0.0, 0.0));
        }),
        ("trim end lies", |topo, edge| {
            let edge = topo.edge_mut(edge).unwrap();
            edge.set_trim(Some((OPEN.0, OPEN.1 + 0.25)));
        }),
        ("trim start lies", |topo, edge| {
            topo.edge_mut(edge)
                .unwrap()
                .set_trim(Some((OPEN.1, OPEN.0)));
        }),
        ("start vertex tolerance", |topo, edge| {
            let start = topo.edge(edge).unwrap().start();
            topo.vertex_mut(start).unwrap().set_tolerance(1.0).unwrap();
        }),
        ("own tolerance", |topo, edge| {
            topo.edge_mut(edge)
                .unwrap()
                .set_tolerance(Some(1.0))
                .unwrap();
        }),
    ];
    for (defect, change) in cases {
        let mut topo = Topology::new();
        make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        let edge = add_section(&mut topo, tee(1), OPEN);
        change(&mut topo, edge);
        let slot = edge.index();
        match write(&topo) {
            Err(SnapshotError::InvalidRequest { reason }) => assert!(
                reason.starts_with(&format!("edge slot {slot}: ")) && reason.contains(defect),
                "{defect}: {reason}"
            ),
            other => panic!("{defect}: expected a refusal, got {other:?}"),
        }
    }
}

/// Section edges either way round between their own vertices, open and
/// closed, one used reversed by a wire, round-trip bit for bit.
#[test]
fn genuinely_reversed_sections_round_trip() {
    let mut topo = Topology::new();
    let mut edges = Vec::new();
    for data in [tee(1), tilted(-1)] {
        edges.push(add_section(&mut topo, data, (OPEN.1, OPEN.0)));
        edges.push(add_section(&mut topo, data, (CLOSED.1, CLOSED.0)));
    }
    for &edge in &[edges[1], edges[3]] {
        assert!(topo.edge(edge).unwrap().is_closed(), "a closed loop");
    }
    topo.add_wire(Wire::new(vec![OrientedEdge::new(edges[0], false)], false).unwrap());
    let bytes = write(&topo).unwrap();
    assert_eq!(version_of(&bytes), 3);
    let restored = read(&bytes).unwrap();
    assert_eq!(write(&restored.topology).unwrap(), bytes);
    for edge in edges {
        let (a, b) = (
            topo.edge(edge).unwrap().trim().unwrap(),
            restored.topology.edge(edge).unwrap().trim().unwrap(),
        );
        assert_eq!(
            (a.0.to_bits(), a.1.to_bits()),
            (b.0.to_bits(), b.1.to_bits())
        );
    }
}

/// A retired section edge (a tombstone) is written and read without
/// certifying its ends, which a vertex it shared moved away from after it
/// was retired, and it stays retired: its handle is still refused.
#[test]
fn section_tombstones_round_trip_without_reviving() {
    let mut topo = Topology::new();
    make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    let curve = edge_curve(tee(1));
    let origin = Point3::new(0.0, 0.0, 0.0);
    let start = topo.add_vertex(Vertex::new(
        curve.evaluate_with_endpoints(OPEN.0, origin, origin),
        1e-7,
    ));
    let end = topo.add_vertex(Vertex::new(
        curve.evaluate_with_endpoints(OPEN.1, origin, origin),
        1e-7,
    ));
    let checkpoint = topo.clone();
    let mut edge = Edge::new(start, end, curve);
    edge.set_trim(Some(OPEN));
    let edge = topo.add_edge(edge);
    topo.restore_preserving_handle_slots(&checkpoint);
    topo.vertex_mut(start)
        .unwrap()
        .set_point(Point3::new(-50.0, 0.0, 0.0));
    assert!(topo.edge(edge).is_err());

    let bytes = write(&topo).unwrap();
    assert_eq!(version_of(&bytes), 3, "the tombstone's carrier is written");
    let restored = read(&bytes).unwrap();
    assert!(restored.topology.edge(edge).is_err(), "still retired");
    assert!(
        restored
            .topology
            .edges()
            .id_from_index(edge.index())
            .is_none()
    );
    assert_eq!(write(&restored.topology).unwrap(), bytes);
}
