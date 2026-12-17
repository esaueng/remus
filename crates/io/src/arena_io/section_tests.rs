//! Arena format 6: live perpendicular cylinder section edges.
//!
//! A document holding a section edge is written as version 6 and read back
//! through the public reader with its carriers and trims bit for bit and
//! every root class; a document without one keeps its version and bytes.
//! Formats 1–5 refuse the variant name, malformed carriers and trims are
//! refused on both sides, and replay certifies each trim against its
//! vertices before anything enters the caller's topology.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::TAU;

use remus_math::analytic_intersection::PerpendicularCylinderSectionData;
use remus_math::nurbs::surface::NurbsSurface;
use remus_operations::primitives::make_box;
use remus_operations::sew::make_sheet_body;
use remus_topology::edge::{Edge, EdgeId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

use super::*;
use crate::perpendicular_section::ARENA_SECTION_FORMAT_VERSION;
use crate::perpendicular_section::test_support::{edge_curve, tee, tilted};

/// The open trim the tests store.
const OPEN: (f64, f64) = (0.3125, 2.0625);

/// The closed trim: one whole loop, unwrapped past the seam.
const CLOSED: (f64, f64) = (-0.5, TAU - 0.5);

/// Adds a section edge on `data` with `trim`, its vertices placed where
/// the trim's ends evaluate (one vertex for a closed loop).
fn add_section(
    topo: &mut Topology,
    data: PerpendicularCylinderSectionData,
    trim: (f64, f64),
) -> EdgeId {
    let curve = edge_curve(data);
    let origin = Point3::new(0.0, 0.0, 0.0);
    let start_point = curve.evaluate_with_endpoints(trim.0, origin, origin);
    let start = topo.add_vertex(Vertex::new(start_point, 1e-7));
    let closed = (trim.1 - trim.0 - TAU).abs() < 1e-12;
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

/// The roots of one document: a box solid, a one-face NURBS sheet, an open
/// polygon wire, a closed section loop and an open section arc, and a
/// compound of the solid.
struct Bodies {
    topo: Topology,
    solid: SolidId,
    sheet: ShellId,
    wires: Vec<WireId>,
    compound: CompoundId,
    sections: Vec<EdgeId>,
}

fn bodies(
    loop_data: PerpendicularCylinderSectionData,
    arc_data: PerpendicularCylinderSectionData,
) -> Bodies {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 1.0, 2.0, 3.0).unwrap();
    let surface = NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        vec![
            vec![Point3::new(-1.0, -1.0, 0.0), Point3::new(1.0, -1.0, 0.0)],
            vec![Point3::new(-1.0, 1.0, 0.0), Point3::new(1.0, 1.0, 0.25)],
        ],
        vec![vec![1.0, 1.0], vec![1.0, 1.0]],
    )
    .unwrap();
    let face = remus_topology::builder::make_nurbs_face(&mut topo, surface, 1e-7).unwrap();
    let sheet = make_sheet_body(&mut topo, &[face]).unwrap();
    let polygon = remus_topology::builder::make_polygon_wire(
        &mut topo,
        &[
            Point3::new(-1.0, -0.5, 4.0),
            Point3::new(1.0, -0.5, 4.0),
            Point3::new(1.0, 0.5, 4.5),
        ],
        1e-7,
    )
    .unwrap();
    let loop_edge = add_section(&mut topo, loop_data, CLOSED);
    let arc_edge = add_section(&mut topo, arc_data, OPEN);
    let section_loop =
        topo.add_wire(Wire::new(vec![OrientedEdge::new(loop_edge, true)], true).unwrap());
    let section_arc =
        topo.add_wire(Wire::new(vec![OrientedEdge::new(arc_edge, false)], false).unwrap());
    let compound = topo.add_compound(Compound::new(vec![solid]));
    Bodies {
        topo,
        solid,
        sheet,
        wires: vec![polygon, section_loop, section_arc],
        compound,
        sections: vec![loop_edge, arc_edge],
    }
}

impl Bodies {
    fn write(&self) -> Result<Vec<u8>, IoError> {
        serialize_body_document_with_wires(
            &self.topo,
            &[self.solid],
            &[self.sheet],
            &self.wires,
            &[self.compound],
        )
    }

    fn view(&self) -> SerializedDocumentV5View<'_> {
        document_v5_view(
            &self.topo,
            &[self.solid],
            &[self.sheet],
            &self.wires,
            &[self.compound],
        )
        .unwrap()
    }
}

fn section_curve_of(topo: &Topology, edge: EdgeId) -> PerpendicularCylinderSectionData {
    match topo.edge(edge).unwrap().curve() {
        EdgeCurve::PerpendicularCylinderSection(section) => *section.data(),
        other => panic!("expected a section carrier, got {other:?}"),
    }
}

fn parse_reason(result: Result<ParsedDocument, IoError>) -> String {
    match result {
        Err(IoError::ParseError { reason }) => reason,
        other => panic!("expected a parse error, got {other:?}"),
    }
}

/// Reads `bytes` into a topology already holding a box, and checks that a
/// refusal leaves that topology exactly as it was.
fn refused_into_existing(bytes: &[u8]) -> String {
    let mut topo = Topology::new();
    make_box(&mut topo, 4.0, 5.0, 6.0).unwrap();
    let before = format!("{topo:?}");
    let reason = match deserialize_document(bytes, &mut topo) {
        Err(error) => error.to_string(),
        Ok(roots) => panic!("read a malformed section document: {roots:?}"),
    };
    assert_eq!(
        format!("{topo:?}"),
        before,
        "a refusal changed the topology"
    );
    reason
}

#[test]
fn legacy_documents_keep_their_version_and_bytes() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 1.0, 2.0, 3.0).unwrap();
    let v3 = serialize_document(&topo, &[solid], &[]).unwrap();
    assert!(v3.starts_with(b"{\"version\":3,"));
    // The derived `serde_json` encoding is the independent oracle for the
    // hand-written bytes of a document without a section edge.
    let view = document_v3_view(&topo, &[solid], &[], None).unwrap();
    assert_eq!(
        String::from_utf8(v3).unwrap(),
        serde_json::to_string(&view).unwrap()
    );

    let with_sections = bodies(tee(1), tilted(-1));
    let clean = &with_sections.wires[..1];
    let v5 = serialize_body_document_with_wires(
        &with_sections.topo,
        &[with_sections.solid],
        &[with_sections.sheet],
        clean,
        &[],
    )
    .unwrap();
    assert!(v5.starts_with(b"{\"version\":5,"));
    let view = document_v5_view(
        &with_sections.topo,
        &[with_sections.solid],
        &[with_sections.sheet],
        clean,
        &[],
    )
    .unwrap();
    assert_eq!(
        String::from_utf8(v5).unwrap(),
        serde_json::to_string(&view).unwrap()
    );
}

#[test]
fn section_documents_round_trip_through_the_public_reader() {
    for (loop_data, arc_data) in [(tee(1), tilted(-1)), (tilted(1), tee(-1))] {
        let source = bodies(loop_data, arc_data);
        let bytes = source.write().unwrap();
        assert!(bytes.starts_with(b"{\"version\":6,"));
        // The derived encoding at version 6 is the oracle for the bytes.
        let mut view = source.view();
        view.version = ARENA_SECTION_FORMAT_VERSION;
        assert_eq!(
            std::str::from_utf8(&bytes).unwrap(),
            serde_json::to_string(&view).unwrap()
        );

        let mut topo = Topology::new();
        let roots = deserialize_document(&bytes, &mut topo).unwrap();
        assert_eq!(
            (
                roots.solids.len(),
                roots.sheets.len(),
                roots.wires.len(),
                roots.compounds.len()
            ),
            (1, 1, 3, 1)
        );
        // Each section wire's one edge keeps its carrier and trim bit for
        // bit, and evaluates the same.
        for (wire, &original) in roots.wires[1..].iter().zip(&source.sections) {
            let restored = topo.wire(*wire).unwrap().edges()[0].edge();
            assert!(
                section_curve_of(&topo, restored)
                    .bits_eq(&section_curve_of(&source.topo, original))
            );
            let (before, after) = (
                source.topo.edge(original).unwrap(),
                topo.edge(restored).unwrap(),
            );
            let (t0, t1) = before.trim().unwrap();
            let (u0, u1) = after.trim().unwrap();
            assert_eq!((t0.to_bits(), t1.to_bits()), (u0.to_bits(), u1.to_bits()));
            assert_eq!(after.is_closed(), before.is_closed());
            let o = Point3::new(0.0, 0.0, 0.0);
            for t in [t0, f64::midpoint(t0, t1), t1] {
                assert_eq!(
                    before
                        .curve()
                        .evaluate_with_endpoints(t, o, o)
                        .0
                        .map(f64::to_bits),
                    after
                        .curve()
                        .evaluate_with_endpoints(t, o, o)
                        .0
                        .map(f64::to_bits)
                );
            }
        }
        // Writing the restored roots gives the same document.
        let again = serialize_body_document_with_wires(
            &topo,
            &roots.solids,
            &roots.sheets,
            &roots.wires,
            &roots.compounds,
        )
        .unwrap();
        assert_eq!(again, bytes);
    }
}

#[test]
fn section_wires_alone_and_compaction_round_trip() {
    let source = bodies(tilted(-1), tee(1));
    let bytes = serialize_wires(&source.topo, &source.wires[1..]).unwrap();
    assert!(bytes.starts_with(b"{\"version\":6,"));
    let mut topo = Topology::new();
    let wires = deserialize_wires(&bytes, &mut topo).unwrap();
    assert_eq!(serialize_wires(&topo, &wires).unwrap(), bytes);

    let compacted = compact_document(
        &source.topo,
        CompactionRoots {
            solids: &[source.solid],
            sheets: &[source.sheet],
            wires: &source.wires,
            compounds: &[source.compound],
        },
    )
    .unwrap();
    let roots = &compacted.roots;
    assert_eq!(
        serialize_body_document_with_wires(
            &compacted.topology,
            &roots.solids,
            &roots.sheets,
            &roots.wires,
            &roots.compounds,
        )
        .unwrap(),
        source.write().unwrap()
    );
}

/// A version 3 request holding a section edge is promoted to version 6 with
/// empty sheet and wire roots. The writer certifies the trim against the
/// edge's vertices first (a box edge's are not on it), and replay certifies
/// it again: a trim edited off its vertices afterwards is refused.
#[test]
fn a_promoted_document_is_still_certified_on_replay() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 1.0, 2.0, 3.0).unwrap();
    let section = edge_curve(tilted(-1));
    let mut view = document_v3_view(&topo, &[solid, solid], &[], None).unwrap();
    let EdgeCurve::PerpendicularCylinderSection(curve) = &section else {
        unreachable!()
    };
    view.edges[0].curve = SerEdgeCurveView::PerpendicularCylinderSection(curve);
    view.edges[0].trim = Some(OPEN);
    match codec::encode_document(&view.parts(), None) {
        Err(IoError::InvalidTopology { reason }) => assert!(
            reason.starts_with("arena edge 0: ") && reason.contains("trim start lies"),
            "{reason}"
        ),
        other => panic!("wrote a section edge off its vertices: {other:?}"),
    }
    let origin = Point3::new(0.0, 0.0, 0.0);
    let (start, end) = (view.edges[0].start, view.edges[0].end);
    view.vertices[start].point = section.evaluate_with_endpoints(OPEN.0, origin, origin);
    view.vertices[end].point = section.evaluate_with_endpoints(OPEN.1, origin, origin);
    let bytes = codec::encode_document(&view.parts(), None).unwrap();
    let text = std::str::from_utf8(&bytes).unwrap();
    assert!(text.starts_with("{\"version\":6,"));
    assert!(text.contains(",\"sheet_roots\":[],\"wire_roots\":[],"));
    let document = parse_document(&bytes, ImportLimits::default()).unwrap();
    assert_eq!(document.solid_roots, vec![0, 0]);
    let open_trim = format!(",\"trim\":[{:?},{:?}]", OPEN.0, OPEN.1);
    let shifted = text.replacen(
        &open_trim,
        &format!(",\"trim\":[{:?},{:?}]", OPEN.0 + 0.25, OPEN.1 + 0.25),
        1,
    );
    assert_ne!(shifted, text);
    let reason = refused_into_existing(shifted.as_bytes());
    assert!(reason.contains("residual"), "{reason}");
}

#[test]
fn version_7_and_older_formats_naming_the_variant_are_refused() {
    let bytes = bodies(tee(1), tilted(1)).write().unwrap();
    let text = String::from_utf8(bytes).unwrap();
    let seven = text.replacen("{\"version\":6,", "{\"version\":7,", 1);
    assert_eq!(
        parse_reason(parse_document(seven.as_bytes(), ImportLimits::default())),
        "unsupported arena dump version 7 (supported: 1, 2, 3, 4, 5, 6)"
    );
    let five = text.replacen("{\"version\":6,", "{\"version\":5,", 1);
    let reason = parse_reason(parse_document(five.as_bytes(), ImportLimits::default()));
    assert!(
        reason.starts_with("arena v5 deserialization failed") && reason.contains("unknown variant"),
        "{reason}"
    );
    assert!(refused_into_existing(five.as_bytes()).contains("unknown variant"));
}

#[test]
fn malformed_carriers_and_trims_are_refused_on_read() {
    let source = bodies(tee(1), tilted(-1));
    let text = String::from_utf8(source.write().unwrap()).unwrap();
    let record = "{\"PerpendicularCylinderSection\":{\"center\":[0.0,0.0,0.0],\
                  \"small_axis\":[0.0,0.0,1.0],\"large_axis\":[1.0,0.0,0.0],\
                  \"small_radius\":12.0,\"large_radius\":15.0,\"side\":1}}";
    assert!(text.contains(record), "{text}");
    let trim = format!(",\"trim\":[{:?},{:?}]", CLOSED.0, CLOSED.1);
    assert!(text.contains(&trim), "{text}");
    let open_trim = format!(",\"trim\":[{:?},{:?}]", OPEN.0, OPEN.1);
    assert!(text.contains(&open_trim), "{text}");
    let cases: Vec<(String, &str)> = vec![
        (
            text.replacen("\"side\":1}", "\"side\":0}", 1),
            "side is not +1 or -1",
        ),
        (
            text.replacen("\"side\":1}", "\"side\":300}", 1),
            "side is not +1 or -1",
        ),
        (
            text.replacen("\"side\":1}", "\"side\":1.0}", 1),
            "invalid type",
        ),
        (
            text.replacen("\"large_radius\":15.0", "\"large_radius\":12.0", 1),
            "equal radii give elliptic sections",
        ),
        (
            text.replacen("\"large_radius\":15.0", "\"large_radius\":9.0", 1),
            "small radius is not below large radius",
        ),
        (
            text.replacen(
                "\"large_axis\":[1.0,0.0,0.0]",
                "\"large_axis\":[1.0,0.0,1e-3]",
                1,
            ),
            "axis is not unit length",
        ),
        (
            text.replacen(
                "\"large_axis\":[1.0,0.0,0.0]",
                "\"large_axis\":[0.6,0.0,0.8]",
                1,
            ),
            "axes are not exactly perpendicular",
        ),
        (text.replacen(",\"side\":1}", "}", 1), "missing field"),
        (
            text.replacen("\"side\":1}", "\"side\":1,\"side\":1}", 1),
            "duplicate field",
        ),
        (
            text.replacen(&trim, "", 1),
            "a perpendicular cylinder section edge needs an explicit trim",
        ),
        (
            text.replacen(&trim, ",\"trim\":null", 1),
            "a perpendicular cylinder section edge needs an explicit trim",
        ),
        (
            text.replacen(&trim, ",\"trim\":[1.0,1.0]", 1),
            "a perpendicular cylinder section edge has an empty trim",
        ),
        // A closed loop's trim must span exactly one period.
        (
            text.replacen(&trim, ",\"trim\":[0.0,3.0]", 1),
            "trim is no authority on its loop",
        ),
        (
            text.replacen(&open_trim, ",\"trim\":[0.0,7.0]", 1),
            "trim is no authority on its loop",
        ),
    ];
    for (document, defect) in cases {
        assert_ne!(document, text, "{defect}: the mutation did not apply");
        let reason = parse_reason(parse_document(document.as_bytes(), ImportLimits::default()));
        assert!(
            reason.starts_with("arena v6 deserialization failed") && reason.contains(defect),
            "{defect}: {reason}"
        );
        assert!(refused_into_existing(document.as_bytes()).contains(defect));
    }
}

/// A trim the parser accepts but whose ends are not where its vertices are
/// (reversed, or moved along the loop) is refused on replay, before the
/// caller's topology changes.
#[test]
fn trims_off_their_vertices_are_refused_on_replay() {
    let source = bodies(tee(1), tilted(-1));
    let text = String::from_utf8(source.write().unwrap()).unwrap();
    let open_trim = format!(",\"trim\":[{:?},{:?}]", OPEN.0, OPEN.1);
    for edited in [
        format!(",\"trim\":[{:?},{:?}]", OPEN.1, OPEN.0),
        format!(",\"trim\":[{:?},{:?}]", OPEN.0 + 0.25, OPEN.1),
        format!(",\"trim\":[{:?},{:?}]", OPEN.0 + TAU, OPEN.1 + TAU + 0.5),
    ] {
        let document = text.replacen(&open_trim, &edited, 1);
        assert_ne!(document, text);
        assert!(parse_document(document.as_bytes(), ImportLimits::default()).is_ok());
        let reason = refused_into_existing(document.as_bytes());
        assert!(reason.contains("residual"), "{edited}: {reason}");
    }
    // A whole period later is the same point: read as written.
    let shifted = text.replacen(
        &open_trim,
        &format!(",\"trim\":[{:?},{:?}]", OPEN.0 + TAU, OPEN.1 + TAU),
        1,
    );
    let mut topo = Topology::new();
    assert!(deserialize_document(shifted.as_bytes(), &mut topo).is_ok());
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
        let mut source = bodies(tee(1), tilted(-1));
        let arc = source.sections[1];
        source.topo.edge_mut(arc).unwrap().set_trim(trim);
        match source.write() {
            Err(IoError::InvalidTopology { reason }) => assert!(
                reason.starts_with("arena edge ") && reason.contains(defect),
                "{defect}: {reason}"
            ),
            other => panic!("{defect}: expected a refusal, got {other:?}"),
        }
    }
}

#[test]
fn version_6_documents_are_held_to_the_import_budgets() {
    let bytes = bodies(tilted(1), tee(-1)).write().unwrap();
    let parsed = parse_document(&bytes, ImportLimits::default()).unwrap();
    let total = parsed.vertices.len() + parsed.edges.len() + parsed.faces.len();
    let read = |limits: ImportLimits| {
        let mut topo = Topology::new();
        deserialize_document_with_limits(&bytes, &mut topo, limits).map(|_| ())
    };
    assert!(matches!(
        read(ImportLimits {
            max_input_bytes: bytes.len() - 1,
            ..ImportLimits::default()
        }),
        Err(IoError::LimitExceeded { .. })
    ));
    assert!(matches!(
        read(ImportLimits {
            max_model_entities: total / 2,
            ..ImportLimits::default()
        }),
        Err(IoError::LimitExceeded { .. })
    ));
    assert!(
        read(ImportLimits {
            max_input_bytes: bytes.len(),
            ..ImportLimits::default()
        })
        .is_ok()
    );
    // The writer's byte limit applies to version 6 output too.
    let source = bodies(tilted(1), tee(-1));
    let view = source.view();
    assert!(matches!(
        codec::encode_document(&view.parts(), Some(bytes.len() - 1)),
        Err(IoError::LimitExceeded { .. })
    ));
    assert_eq!(
        codec::encode_document(&view.parts(), Some(bytes.len())).unwrap(),
        bytes
    );
}

/// The writer refuses a section edge whose trim no longer runs between its
/// vertices (shifted along an open arc or a closed loop, reversed, on the
/// other side's carrier, or at a moved vertex) or whose tolerances replay
/// would refuse, naming the edge, before writing anything.
#[test]
fn the_writer_refuses_section_ends_replay_would() {
    type Edit = fn(&mut Bodies);
    let cases: [(&str, Edit); 5] = [
        ("trim start lies", |b| {
            let arc = b.sections[1];
            b.topo
                .edge_mut(arc)
                .unwrap()
                .set_trim(Some((OPEN.0 + 0.25, OPEN.1 + 0.25)));
        }),
        ("trim start lies", |b| {
            let lap = b.sections[0];
            b.topo
                .edge_mut(lap)
                .unwrap()
                .set_trim(Some((CLOSED.0 + 0.25, CLOSED.1 + 0.25)));
        }),
        ("trim start lies", |b| {
            let arc = b.sections[1];
            b.topo
                .edge_mut(arc)
                .unwrap()
                .set_trim(Some((OPEN.1, OPEN.0)));
        }),
        ("trim start lies", |b| {
            let arc = b.sections[1];
            let edge = b.topo.edge_mut(arc).unwrap();
            edge.set_curve(edge_curve(tilted(1)));
            edge.set_trim(Some(OPEN));
        }),
        ("trim end lies", |b| {
            let arc = b.sections[1];
            let end = b.topo.edge(arc).unwrap().end();
            b.topo
                .vertex_mut(end)
                .unwrap()
                .set_point(Point3::new(0.0, 0.0, 0.0));
        }),
    ];
    for (defect, change) in cases {
        let mut source = bodies(tee(1), tilted(-1));
        change(&mut source);
        match source.write() {
            Err(IoError::InvalidTopology { reason }) => assert!(
                reason.starts_with("arena edge ") && reason.contains(defect),
                "{defect}: {reason}"
            ),
            other => panic!("{defect}: expected a refusal, got {other:?}"),
        }
    }
    // A tolerance past the entity bound is refused by the writer's check of
    // every vertex, before the section edge's own certificate reads it.
    let mut source = bodies(tee(1), tilted(-1));
    let start = source.topo.edge(source.sections[1]).unwrap().start();
    source
        .topo
        .vertex_mut(start)
        .unwrap()
        .set_tolerance(1.0)
        .unwrap();
    match source.write() {
        Err(IoError::ParseError { reason }) => {
            assert!(reason.contains("invalid tolerance"), "{reason}");
        }
        other => panic!("wrote a section edge with an unbounded tolerance: {other:?}"),
    }
}

/// Section edges either way round between their own vertices, open and
/// closed, round-trip through the writer and replay bit for bit.
#[test]
fn descending_section_trims_round_trip() {
    let mut topo = Topology::new();
    let lap = add_section(&mut topo, tee(-1), CLOSED);
    topo.edge_mut(lap)
        .unwrap()
        .set_trim(Some((CLOSED.1, CLOSED.0)));
    let arc = add_section(&mut topo, tilted(1), (OPEN.1, OPEN.0));
    let wires = [
        topo.add_wire(Wire::new(vec![OrientedEdge::new(lap, false)], true).unwrap()),
        topo.add_wire(Wire::new(vec![OrientedEdge::new(arc, true)], false).unwrap()),
    ];
    let bytes = serialize_body_document_with_wires(&topo, &[], &[], &wires, &[]).unwrap();
    assert!(bytes.starts_with(b"{\"version\":6,"));
    let mut restored = Topology::new();
    let roots = deserialize_document(&bytes, &mut restored).unwrap();
    for (wire, original) in roots.wires.iter().zip([lap, arc]) {
        let edge = restored.wire(*wire).unwrap().edges()[0].edge();
        let (a, b) = (
            topo.edge(original).unwrap().trim().unwrap(),
            restored.edge(edge).unwrap().trim().unwrap(),
        );
        assert_eq!(
            (a.0.to_bits(), a.1.to_bits()),
            (b.0.to_bits(), b.1.to_bits())
        );
    }
    let again = serialize_body_document_with_wires(&restored, &[], &[], &roots.wires, &[]).unwrap();
    assert_eq!(again, bytes);
}

/// A representable displacement need not have a representable square.
#[test]
fn zero_tolerance_refuses_a_section_gap_whose_square_underflows() {
    use crate::snapshot::{SnapshotError, write_snapshot};
    let mut topo = Topology::new();
    let edge = add_section(&mut topo, tee(1), (0.0, 1.0));
    let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], false).unwrap());
    let start = topo.edge(edge).unwrap().start();
    let end = topo.edge(edge).unwrap().end();
    for id in [start, end] {
        topo.vertex_mut(id).unwrap().set_tolerance(0.0).unwrap();
    }
    let limits = ImportLimits::default();
    let bytes = serialize_wires(&topo, &[wire]).unwrap();
    write_snapshot(&topo, "test", &[], limits).unwrap();
    let point = topo.vertex(start).unwrap().point();
    assert_eq!(point.y().abs().to_bits(), 0);
    topo.vertex_mut(start)
        .unwrap()
        .set_point(Point3::new(point.x(), 1e-200, point.z()));
    let arena = serialize_wires(&topo, &[wire]);
    let snapshot = write_snapshot(&topo, "test", &[], limits);
    let image = Topology::from_image(topo.to_image());
    assert!(
        matches!(arena, Err(IoError::InvalidTopology { reason }) if reason.contains("trim start lies"))
    );
    assert!(
        matches!(snapshot, Err(SnapshotError::InvalidRequest { reason }) if reason.contains("trim start lies"))
    );
    assert!(image.is_err());

    let mut doc: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
    doc["vertices"][0]["point"][1] = serde_json::json!(1e-200);
    let reason = refused_into_existing(&serde_json::to_vec(&doc).unwrap());
    assert!(reason.contains("start residual"), "{reason}");
}
