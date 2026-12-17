//! Arena format 6 (perpendicular cylinder section edges), staged.
//!
//! No live edge carries a section record yet, so these tests put one into a
//! gathered document view by hand and drive the codec directly: the writer
//! must emit version 6 only for a document holding one (legacy documents
//! keep their version and bytes), the staged reader must return the record
//! bit for bit with its trim and every root class, the public reader must
//! keep refusing version 6, formats 1–5 must refuse the variant name, and
//! malformed records, trims and budgets must be refused on both sides.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::nurbs::surface::NurbsSurface;
use remus_operations::primitives::make_box;
use remus_operations::sew::make_sheet_body;

use super::*;
use crate::perpendicular_section::test_support::{tee, tilted};
use crate::perpendicular_section::{ARENA_SECTION_FORMAT_VERSION, same_bits};

/// The trim a section edge stores: unwrapped past the seam, as an edge uses
/// it.
const TRIM: (f64, f64) = (-0.5, std::f64::consts::TAU - 0.25);

/// A topology with a box solid, a one-face NURBS sheet and an open wire.
fn bodies() -> (Topology, SolidId, ShellId, WireId) {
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
    let wire = remus_topology::builder::make_polygon_wire(
        &mut topo,
        &[
            Point3::new(-1.0, -0.5, 4.0),
            Point3::new(1.0, -0.5, 4.0),
            Point3::new(1.0, 0.5, 4.5),
        ],
        1e-7,
    )
    .unwrap();
    (topo, solid, sheet, wire)
}

/// Puts `record` on the view's first edge with `trim`.
fn with_section(
    edges: &mut [SerEdgeView<'_>],
    record: PerpendicularSectionRecord,
    trim: Option<(f64, f64)>,
) {
    edges[0].curve = SerEdgeCurveView::PerpendicularCylinderSection(record);
    edges[0].trim = trim;
}

fn read_v6(bytes: &[u8]) -> Result<ParsedDocument, IoError> {
    codec::parse_document_up_to(bytes, ImportLimits::default(), ARENA_SECTION_FORMAT_VERSION)
}

fn section_of(edge: &SerEdge) -> PerpendicularSectionRecord {
    match &edge.curve {
        SerEdgeCurve::PerpendicularCylinderSection(record) => *record,
        other => panic!("expected a section carrier, got {other:?}"),
    }
}

fn parse_reason(result: Result<ParsedDocument, IoError>) -> String {
    match result {
        Err(IoError::ParseError { reason }) => reason,
        other => panic!("expected a parse error, got {other:?}"),
    }
}

/// A version 5 document with every root class and one section edge.
fn mixed_v6(record: PerpendicularSectionRecord, trim: Option<(f64, f64)>) -> Vec<u8> {
    let (mut topo, solid, sheet, wire) = bodies();
    let compound = topo.add_compound(Compound::new(vec![solid]));
    let mut view = document_v5_view(&topo, &[solid], &[sheet], &[wire], &[compound]).unwrap();
    with_section(&mut view.edges, record, trim);
    codec::encode_document(&view.parts(), None).unwrap()
}

#[test]
fn legacy_documents_keep_their_version_and_bytes() {
    let (topo, solid, sheet, wire) = bodies();
    let v3 = serialize_document(&topo, &[solid], &[]).unwrap();
    assert!(v3.starts_with(b"{\"version\":3,"));
    let v5 = serialize_body_document_with_wires(&topo, &[solid], &[sheet], &[wire], &[]).unwrap();
    assert!(v5.starts_with(b"{\"version\":5,"));
    // The same views encoded through the codec are byte-identical: the
    // section scan never changes a document without a section edge.
    let view = document_v5_view(&topo, &[solid], &[sheet], &[wire], &[]).unwrap();
    assert_eq!(codec::encode_document(&view.parts(), None).unwrap(), v5);
    let view = document_v3_view(&topo, &[solid], &[], None).unwrap();
    assert_eq!(codec::encode_document(&view.parts(), None).unwrap(), v3);
}

#[test]
fn section_edges_are_written_as_version_6_matching_the_derived_encoding() {
    let (topo, solid, sheet, wire) = bodies();
    for record in [tee(1), tee(-1), tilted(1), tilted(-1)] {
        let mut view = document_v5_view(&topo, &[solid], &[sheet], &[wire], &[]).unwrap();
        with_section(&mut view.edges, record, Some(TRIM));
        let bytes = codec::encode_document(&view.parts(), None).unwrap();
        assert!(bytes.starts_with(b"{\"version\":6,"));
        // `serde_json` on the derived view, at version 6, is the oracle for
        // the hand-written bytes (the record's derive names its fields).
        view.version = ARENA_SECTION_FORMAT_VERSION;
        assert_eq!(
            String::from_utf8(bytes).unwrap(),
            serde_json::to_string(&view).unwrap()
        );
    }
}

#[test]
fn version_6_round_trips_records_trims_and_every_root_class() {
    for record in [tee(1), tee(-1), tilted(1), tilted(-1)] {
        let bytes = mixed_v6(record, Some(TRIM));
        let document = read_v6(&bytes).unwrap();
        let decoded = section_of(&document.edges[0]);
        assert!(same_bits(&decoded, &record), "{decoded:?} vs {record:?}");
        let trim = document.edges[0].trim.unwrap();
        assert_eq!(trim.0.to_bits(), TRIM.0.to_bits());
        assert_eq!(trim.1.to_bits(), TRIM.1.to_bits());
        assert_eq!(document.solid_roots.len(), 1);
        assert_eq!(document.sheet_roots.len(), 1);
        assert_eq!(document.wire_roots.len(), 1);
        assert_eq!(document.compounds.len(), 1);
        // Every other edge is read as written.
        assert!(
            document.edges[1..]
                .iter()
                .all(|edge| !matches!(edge.curve, SerEdgeCurve::PerpendicularCylinderSection(_)))
        );
    }
}

/// A version 3 request holding a section edge is promoted to version 6 with
/// empty sheet and wire roots, and its solid roots read back unchanged.
#[test]
fn a_version_3_view_with_a_section_edge_is_promoted() {
    let (topo, solid, _, _) = bodies();
    let mut view = document_v3_view(&topo, &[solid, solid], &[], None).unwrap();
    with_section(&mut view.edges, tilted(-1), Some(TRIM));
    let bytes = codec::encode_document(&view.parts(), None).unwrap();
    let text = std::str::from_utf8(&bytes).unwrap();
    assert!(text.starts_with("{\"version\":6,"));
    assert!(text.contains(",\"sheet_roots\":[],\"wire_roots\":[],"));
    let document = read_v6(&bytes).unwrap();
    assert_eq!(document.solid_roots, vec![0, 0]);
    assert!(document.sheet_roots.is_empty() && document.wire_roots.is_empty());
    assert!(same_bits(&section_of(&document.edges[0]), &tilted(-1)));
}

#[test]
fn the_public_reader_still_refuses_version_6() {
    let bytes = mixed_v6(tee(1), Some(TRIM));
    let reason = parse_reason(parse_document(&bytes, ImportLimits::default()));
    assert_eq!(
        reason,
        "unsupported arena dump version 6 (supported: 1, 2, 3, 4, 5)"
    );
    let mut topo = Topology::new();
    assert!(deserialize_document(&bytes, &mut topo).is_err());
    // A version past 6 is refused by the staged reader too, naming 6.
    let seven = String::from_utf8(bytes)
        .unwrap()
        .replacen("{\"version\":6,", "{\"version\":7,", 1);
    assert_eq!(
        parse_reason(read_v6(seven.as_bytes())),
        "unsupported arena dump version 7 (supported: 1, 2, 3, 4, 5, 6)"
    );
}

/// Formats 1–5 know no section variant: a version 5 document naming it is
/// refused, by the public and the staged reader alike.
#[test]
fn older_formats_refuse_the_variant_name() {
    let bytes = mixed_v6(tee(1), Some(TRIM));
    let v5 = String::from_utf8(bytes)
        .unwrap()
        .replacen("{\"version\":6,", "{\"version\":5,", 1);
    for result in [
        parse_document(v5.as_bytes(), ImportLimits::default()),
        read_v6(v5.as_bytes()),
    ] {
        let reason = parse_reason(result);
        assert!(
            reason.starts_with("arena v5 deserialization failed"),
            "{reason}"
        );
        assert!(reason.contains("unknown variant"), "{reason}");
    }
}

#[test]
fn malformed_records_and_trims_are_refused_on_read() {
    let text = String::from_utf8(mixed_v6(tee(1), Some(TRIM))).unwrap();
    let record = "{\"PerpendicularCylinderSection\":{\"center\":[0.0,0.0,0.0],\
                  \"small_axis\":[0.0,0.0,1.0],\"large_axis\":[1.0,0.0,0.0],\
                  \"small_radius\":12.0,\"large_radius\":15.0,\"side\":1}}";
    assert!(text.contains(record), "{text}");
    let trim = format!(",\"trim\":[{:?},{:?}]", TRIM.0, TRIM.1);
    assert!(text.contains(&trim), "{text}");
    let cases: Vec<(String, &str)> = vec![
        (
            text.replacen("\"side\":1}", "\"side\":0}", 1),
            "side is not +1 or -1",
        ),
        (
            text.replacen("\"side\":1}", "\"side\":300}", 1),
            "invalid value: expected i8",
        ),
        (
            text.replacen("\"large_radius\":15.0", "\"large_radius\":12.0", 1),
            "equal radii are stored as ellipse edges",
        ),
        (
            text.replacen(
                "\"large_axis\":[1.0,0.0,0.0]",
                "\"large_axis\":[1.0,0.0,1e-3]",
                1,
            ),
            "large axis is not a finite unit vector",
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
    ];
    for (document, defect) in cases {
        assert_ne!(document, text, "{defect}: the mutation did not apply");
        let reason = parse_reason(read_v6(document.as_bytes()));
        assert!(
            reason.starts_with("arena v6 deserialization failed") && reason.contains(defect),
            "{defect}: {reason}"
        );
    }
}

#[test]
fn the_writer_refuses_what_the_reader_would() {
    let (topo, solid, _, _) = bodies();
    let mut equal = tee(1);
    equal.large_radius = equal.small_radius;
    let cases = [
        (tee(1), None, "needs an explicit trim"),
        (tee(1), Some((0.0, f64::NAN)), "non-finite trim"),
        (tee(1), Some((2.0, 2.0)), "empty trim"),
        (equal, Some(TRIM), "equal radii are stored as ellipse edges"),
        (
            PerpendicularSectionRecord { side: 0, ..tee(1) },
            Some(TRIM),
            "side is not +1 or -1",
        ),
    ];
    for (record, trim, defect) in cases {
        let mut view = document_v3_view(&topo, &[solid], &[], None).unwrap();
        with_section(&mut view.edges, record, trim);
        match codec::encode_document(&view.parts(), None) {
            Err(IoError::InvalidTopology { reason }) => {
                assert!(
                    reason.starts_with("arena edge 0: ") && reason.contains(defect),
                    "{reason}"
                );
            }
            other => panic!("{defect}: expected a refusal, got {other:?}"),
        }
    }
}

#[test]
fn version_6_documents_are_held_to_the_import_budgets() {
    let bytes = mixed_v6(tilted(1), Some(TRIM));
    let entities = read_v6(&bytes).unwrap();
    let total = entities.vertices.len() + entities.edges.len() + entities.faces.len();
    let tight = |limits: ImportLimits| {
        codec::parse_document_up_to(&bytes, limits, ARENA_SECTION_FORMAT_VERSION)
    };
    assert!(matches!(
        tight(ImportLimits {
            max_input_bytes: bytes.len() - 1,
            ..ImportLimits::default()
        }),
        Err(IoError::LimitExceeded { .. })
    ));
    assert!(matches!(
        tight(ImportLimits {
            max_model_entities: total / 2,
            ..ImportLimits::default()
        }),
        Err(IoError::LimitExceeded { .. })
    ));
    assert!(
        tight(ImportLimits {
            max_input_bytes: bytes.len(),
            ..ImportLimits::default()
        })
        .is_ok()
    );
    // The writer's byte limit applies to version 6 output too.
    let (topo, solid, _, _) = bodies();
    let mut view = document_v3_view(&topo, &[solid], &[], None).unwrap();
    with_section(&mut view.edges, tilted(1), Some(TRIM));
    let full = codec::encode_document(&view.parts(), None).unwrap();
    assert!(matches!(
        codec::encode_document(&view.parts(), Some(full.len() - 1)),
        Err(IoError::LimitExceeded { .. })
    ));
    assert_eq!(
        codec::encode_document(&view.parts(), Some(full.len())).unwrap(),
        full
    );
}

/// The staged reader parses a section edge, but replay never substitutes a
/// carrier: with no live variant it refuses, leaving the topology unchanged.
#[test]
fn replay_refuses_section_edges_without_a_live_variant() {
    let document = read_v6(&mixed_v6(tee(-1), Some(TRIM))).unwrap();
    let mut topo = Topology::new();
    let before = topo.clone();
    match replay_document(document, &mut topo, ImportLimits::default()) {
        Err(error) => assert!(
            error
                .to_string()
                .contains("perpendicular cylinder section carriers have no topology variant"),
            "{error}"
        ),
        Ok(restored) => panic!("replayed a section edge: {restored:?}"),
    }
    assert_eq!(format!("{topo:?}"), format!("{before:?}"));
}
