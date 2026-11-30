//! Complex (multi-part) instances of rational B-spline curves and surfaces,
//! spelt the way SolidWorks writes them.
//!
//! SolidWorks 2024 (SwSTEP 2.0, AP214) writes every rational B-spline as a
//! Part 21 complex instance with whitespace between each partial-entity name
//! and its `(`:
//!
//! ```text
//! #9 =( BOUNDED_CURVE ( )  B_SPLINE_CURVE ( 2, ( #1, ... ), .UNSPECIFIED., .F., .F. )
//!  B_SPLINE_CURVE_WITH_KNOTS ( ( 3, 2, 2, 2, 3 ), ( 0.0, ... ), .UNSPECIFIED. )
//!  CURVE ( )  GEOMETRIC_REPRESENTATION_ITEM ( )  RATIONAL_B_SPLINE_CURVE ( ( 1.0, ... ) )
//!  REPRESENTATION_ITEM ( '' )  );
//! ```
//!
//! The component lookup required `NAME(` with no space, so it found none of
//! the components: the curve was refused with `B_SPLINE_CURVE #n could not
//! parse attributes`, and the whole file failed to import. The rational
//! marker was looked up the same way, so the weights would have gone unread
//! too.
//!
//! The fixture is hand-written: a radius-2, height-3 half cylinder whose wall
//! and both arc edges are exact rational semicircles (four 45-degree
//! degree-2 spans, middle weights `cos 22.5°`).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_io::ImportLimits;
use remus_io::step::reader::{read_step, read_step_with_limits};
use remus_math::nurbs::{NurbsCurve, NurbsSurface};
use remus_operations::measure::solid_volume;
use remus_operations::tessellate::{boundary_edge_count, is_watertight, tessellate_solid};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

const FIXTURE: &str = include_str!("data/complex_rational_half_cylinder.step");

const RADIUS: f64 = 2.0;
const HEIGHT: f64 = 3.0;
const EXPECTED_VOLUME: f64 = std::f64::consts::PI * RADIUS * RADIUS * HEIGHT / 2.0;

/// Knot vector of each semicircle: `(0, .25, .5, .75, 1)`, multiplicities
/// `(3, 2, 2, 2, 3)`.
const ARC_KNOTS: [f64; 12] = [
    0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
];

fn arc_weights() -> [f64; 9] {
    let middle = 22.5_f64.to_radians().cos();
    std::array::from_fn(|k| if k % 2 == 0 { 1.0 } else { middle })
}

fn assert_weights(actual: &[f64], context: &str) {
    let expected = arc_weights();
    assert_eq!(actual.len(), expected.len(), "{context}: weight count");
    for (k, (&a, &e)) in actual.iter().zip(&expected).enumerate() {
        assert!(
            (a - e).abs() <= 1e-15,
            "{context}: weight {k} is {a}, expected {e}"
        );
    }
}

/// The same file with the whitespace before every `(` removed: the compact
/// spelling other writers use, which must read identically.
fn compact_spelling(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut pending = String::new();
    for ch in text.chars() {
        if ch == ' ' {
            pending.push(ch);
            continue;
        }
        let after_identifier = out
            .chars()
            .last()
            .is_some_and(|last| last.is_ascii_alphanumeric() || last == '_');
        if !(ch == '(' && after_identifier) {
            out.push_str(&pending);
        }
        pending.clear();
        out.push(ch);
    }
    out.push_str(&pending);
    out
}

fn import(text: &str) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let solids = read_step(text, &mut topo).expect("the complex rational fixture must import");
    assert_eq!(solids.len(), 1, "expected exactly one solid");
    (topo, solids[0])
}

fn nurbs_edges(topo: &Topology, solid: SolidId) -> Vec<NurbsCurve> {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter_map(|id| match topo.edge(id).unwrap().curve() {
            EdgeCurve::NurbsCurve(curve) => Some(curve.clone()),
            _ => None,
        })
        .collect()
}

fn nurbs_wall(topo: &Topology, solid: SolidId) -> NurbsSurface {
    let walls: Vec<NurbsSurface> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter_map(|id| match topo.face(id).unwrap().surface() {
            FaceSurface::Nurbs(surface) => Some(surface.clone()),
            _ => None,
        })
        .collect();
    assert_eq!(walls.len(), 1, "one NURBS wall, three planes");
    walls.into_iter().next().unwrap()
}

#[test]
fn the_fixture_keeps_the_solidworks_spelling() {
    for spelling in [
        "B_SPLINE_CURVE ( 2,",
        "B_SPLINE_CURVE_WITH_KNOTS ( ( 3, 2, 2, 2, 3 )",
        "RATIONAL_B_SPLINE_CURVE ( (",
        "B_SPLINE_SURFACE ( 1, 2,",
        "B_SPLINE_SURFACE_WITH_KNOTS ( ( 2, 2 )",
        "RATIONAL_B_SPLINE_SURFACE ( (",
    ] {
        assert!(FIXTURE.contains(spelling), "fixture lost `{spelling}`");
    }
}

#[test]
fn complex_rational_arcs_read_their_weights_and_knots_exactly() {
    let (topo, solid) = import(FIXTURE);
    let arcs = nurbs_edges(&topo, solid);
    assert_eq!(arcs.len(), 2, "the two semicircles stay rational NURBS");

    let mut heights = Vec::new();
    for arc in &arcs {
        assert_eq!(arc.degree(), 2);
        assert!(arc.is_rational());
        assert_eq!(arc.knots(), ARC_KNOTS);
        assert_weights(arc.weights(), "arc");

        // The exact circle: every point, not just the control points' ends,
        // lies on x^2 + y^2 = R^2 at the arc's height, on the y >= 0 side.
        let z = arc.evaluate(0.0).z();
        heights.push(z);
        for i in 0..=400 {
            let t = f64::from(i) / 400.0;
            let p = arc.evaluate(t);
            let radius = p.x().hypot(p.y());
            assert!(
                (radius - RADIUS).abs() < 1e-12,
                "t = {t}: radius {radius} is off the circle"
            );
            assert!((p.z() - z).abs() < 1e-15, "t = {t}: arc leaves its plane");
            assert!(p.y() > -1e-12, "t = {t}: arc crosses to y < 0");
        }
        // Each knot is a 45-degree mark: the rational weights are what put
        // it there (a polynomial curve through the same net would not).
        for (k, t) in [0.0, 0.25, 0.5, 0.75, 1.0].into_iter().enumerate() {
            let p = arc.evaluate(t);
            let angle = p.y().atan2(p.x()).to_degrees();
            let expected = 45.0 * f64::from(u8::try_from(k).unwrap());
            assert!(
                (angle - expected).abs() < 1e-9,
                "knot {t} lands at {angle} degrees, expected {expected}"
            );
        }
    }
    heights.sort_by(f64::total_cmp);
    assert_eq!(heights, [0.0, HEIGHT]);
}

#[test]
fn complex_rational_wall_reads_its_weight_grid_and_knots_exactly() {
    let (topo, solid) = import(FIXTURE);
    let wall = nurbs_wall(&topo, solid);
    assert!(wall.is_rational());
    assert_eq!(wall.degree_u(), 1);
    assert_eq!(wall.degree_v(), 2);
    assert_eq!(wall.knots_u(), [0.0, 0.0, 1.0, 1.0]);
    assert_eq!(wall.knots_v(), ARC_KNOTS);
    assert_eq!(wall.weights().len(), 2, "two weight rows");
    for row in wall.weights() {
        assert_weights(row, "wall row");
    }

    for i in 0..=20 {
        for j in 0..=200 {
            let (u, v) = (f64::from(i) / 20.0, f64::from(j) / 200.0);
            let p = wall.evaluate(u, v);
            let radius = p.x().hypot(p.y());
            assert!(
                (radius - RADIUS).abs() < 1e-12,
                "({u}, {v}): radius {radius} is off the cylinder"
            );
            assert!((-1e-12..=HEIGHT + 1e-12).contains(&p.z()));
        }
    }
}

#[test]
fn complex_rational_half_cylinder_is_a_valid_closed_solid() {
    let (topo, solid) = import(FIXTURE);
    assert_eq!(solid_faces(&topo, solid).unwrap().len(), 4);

    let report = validate_solid(&topo, solid).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);

    let volume = solid_volume(&topo, solid, 0.001).unwrap();
    let rel_error = (volume - EXPECTED_VOLUME).abs() / EXPECTED_VOLUME;
    assert!(
        rel_error < 1e-5,
        "volume {volume} differs from 6 pi = {EXPECTED_VOLUME} (rel {rel_error})"
    );

    let mesh = tessellate_solid(&topo, solid, 0.01).unwrap();
    assert!(is_watertight(&mesh), "the mesh must be closed");
    assert_eq!(boundary_edge_count(&mesh), 0);
    let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
    for p in &mesh.positions {
        for (k, value) in [p.x(), p.y(), p.z()].into_iter().enumerate() {
            lo[k] = lo[k].min(value);
            hi[k] = hi[k].max(value);
        }
        // Every mesh vertex lies inside the exact half cylinder.
        assert!(p.x().hypot(p.y()) <= RADIUS + 1e-9);
    }
    let expected_lo = [-RADIUS, 0.0, 0.0];
    let expected_hi = [RADIUS, RADIUS, HEIGHT];
    for k in 0..3 {
        assert!((lo[k] - expected_lo[k]).abs() < 1e-9, "bbox min {lo:?}");
        assert!((hi[k] - expected_hi[k]).abs() < 1e-9, "bbox max {hi:?}");
    }
}

/// The browser translator reads through the limited entry point; it must
/// accept the same file.
#[test]
fn complex_rational_half_cylinder_imports_under_translator_limits() {
    let limits = ImportLimits::with_restricted_overrides(None, None).unwrap();
    let mut topo = Topology::new();
    let solids = read_step_with_limits(FIXTURE, &mut topo, limits).unwrap();
    assert_eq!(solids.len(), 1);
}

/// With and without whitespace before `(`, the file is the same file.
#[test]
fn compact_and_spaced_spellings_read_the_same_geometry() {
    let compact = compact_spelling(FIXTURE);
    assert!(compact.contains("RATIONAL_B_SPLINE_CURVE( ("));
    assert!(!compact.contains("RATIONAL_B_SPLINE_CURVE ("));

    let (spaced_topo, spaced) = import(FIXTURE);
    let (compact_topo, compact) = import(&compact);

    let spaced_wall = nurbs_wall(&spaced_topo, spaced);
    let compact_wall = nurbs_wall(&compact_topo, compact);
    assert_eq!(spaced_wall.weights(), compact_wall.weights());
    assert_eq!(spaced_wall.knots_v(), compact_wall.knots_v());
    assert_eq!(spaced_wall.control_points(), compact_wall.control_points());

    let key = |c: &NurbsCurve| c.evaluate(0.0).z();
    let mut spaced_arcs = nurbs_edges(&spaced_topo, spaced);
    let mut compact_arcs = nurbs_edges(&compact_topo, compact);
    spaced_arcs.sort_by(|a, b| key(a).total_cmp(&key(b)));
    compact_arcs.sort_by(|a, b| key(a).total_cmp(&key(b)));
    assert_eq!(spaced_arcs.len(), compact_arcs.len());
    for (a, b) in spaced_arcs.iter().zip(&compact_arcs) {
        assert_eq!(a.weights(), b.weights());
        assert_eq!(a.knots(), b.knots());
        assert_eq!(a.control_points(), b.control_points());
    }
}

/// Insert extra records just before the end of the fixture's data section.
fn with_records(text: &str, records: &str) -> String {
    let end = text
        .rfind("ENDSEC;")
        .expect("the fixture has a data section");
    format!("{}{records}\n{}", &text[..end], &text[end..])
}

/// A user-defined entity (`!NAME`, ISO 10303-21 §6.3) is not a standard
/// one, and a partial entity nested inside another partial entity's
/// parameters is not a component of the complex instance. Neither
/// `!MANIFOLD_SOLID_BREP` nor a nested `MANIFOLD_SOLID_BREP` makes the
/// record a solid root, in either spelling.
#[test]
fn user_defined_and_nested_components_are_not_solid_roots() {
    for base in [FIXTURE.to_string(), compact_spelling(FIXTURE)] {
        for record in [
            "#10001=( !VENDOR_PACKET ( !MANIFOLD_SOLID_BREP ( #114 ) ) );",
            "#10001=(!VENDOR_PACKET(!MANIFOLD_SOLID_BREP(#114)));",
            "#10001=( !MANIFOLD_SOLID_BREP ( 'x', #114 ) REPRESENTATION_ITEM ( 'x' ) );",
            "#10001=( !VENDOR_PACKET ( MANIFOLD_SOLID_BREP ( 'x', #114 ) ) );",
        ] {
            let text = with_records(&base, record);
            let mut topo = Topology::new();
            let solids =
                read_step(&text, &mut topo).unwrap_or_else(|error| panic!("{record}: {error}"));
            assert_eq!(solids.len(), 1, "{record}: only #115 is a solid root");
        }
    }
}

/// An unreferenced malformed complex record whose groups never close, with
/// thousands of would-be components, leaves the import's answer unchanged.
/// (Its scan cost is pinned by the reader's linear-work unit test.)
#[test]
fn unclosed_component_groups_leave_the_import_unchanged() {
    let hostile = format!(
        "#10002=( REPRESENTATION_ITEM ( '' ) {} );",
        "MANIFOLD_SOLID_BREP ( ".repeat(4096)
    );
    let text = with_records(&compact_spelling(FIXTURE), &hostile);
    let mut topo = Topology::new();
    let solids = read_step(&text, &mut topo).unwrap();
    assert_eq!(solids.len(), 1);
}

/// Part 21 readers ignore line breaks and other control characters outside
/// strings. A `!` followed by a line break still prefixes its name, so
/// `!<LF>MANIFOLD_SOLID_BREP` is a user keyword, not a solid root.
#[test]
fn a_line_break_does_not_detach_a_user_keyword_prefix() {
    for base in [FIXTURE.to_string(), compact_spelling(FIXTURE)] {
        for record in [
            "#10001=( !\nMANIFOLD_SOLID_BREP ( #114 ) );",
            "#10001=(!\r\nMANIFOLD_SOLID_BREP(#114));",
            "#10001=( !\x0BMANIFOLD_SOLID_BREP ( 'x', #114 ) REPRESENTATION_ITEM ( 'x' ) );",
        ] {
            let text = with_records(&base, record);
            let mut topo = Topology::new();
            let solids =
                read_step(&text, &mut topo).unwrap_or_else(|error| panic!("{record:?}: {error}"));
            assert_eq!(solids.len(), 1, "{record:?}: only #115 is a solid root");
        }
    }
}

/// A vertical tab, form feed or other ignored control character between a
/// partial entity's name and its `(` leaves the component readable, with
/// its weights.
#[test]
fn ignored_control_characters_before_the_paren_keep_components_readable() {
    for separator in ["\x0B", "\x0C", "\x01", "\r\n"] {
        let spaced = FIXTURE
            .replace("B_SPLINE_CURVE (", &format!("B_SPLINE_CURVE{separator}("))
            .replace(
                "RATIONAL_B_SPLINE_SURFACE (",
                &format!("RATIONAL_B_SPLINE_SURFACE{separator}("),
            );
        let compact = compact_spelling(FIXTURE)
            .replace("B_SPLINE_CURVE(", &format!("B_SPLINE_CURVE{separator}("))
            .replace(
                "RATIONAL_B_SPLINE_SURFACE(",
                &format!("RATIONAL_B_SPLINE_SURFACE{separator}("),
            );
        for text in [spaced, compact] {
            assert!(text.contains(&format!("B_SPLINE_CURVE{separator}(")));
            let (topo, solid) = import(&text);
            let arcs = nurbs_edges(&topo, solid);
            assert_eq!(arcs.len(), 2, "{separator:?}");
            for arc in &arcs {
                assert_weights(arc.weights(), "arc");
            }
            for row in nurbs_wall(&topo, solid).weights() {
                assert_weights(row, "wall row");
            }
        }
    }
}

/// A comment whose opener or closer a line break splits is still a
/// comment: its text, here a wrapped `MANIFOLD_SOLID_BREP` record, is never
/// read as a component of the instance it sits in.
#[test]
fn comments_with_split_delimiters_are_never_read_as_components() {
    for (open, close) in [("/\n*", "*/"), ("/*", "*\n/"), ("/\n*", "*\n/")] {
        let comment = format!("{open} MANIFOLD_\nSOLID_BREP ( 'x', #114 ) {close}");
        for base in [FIXTURE.to_string(), compact_spelling(FIXTURE)] {
            assert!(
                base.contains("#23 = ("),
                "the fixture's #23 is a complex arc"
            );
            let text = base.replacen("#23 = (", &format!("#23 = ({comment}"), 1);
            let mut topo = Topology::new();
            let solids =
                read_step(&text, &mut topo).unwrap_or_else(|error| panic!("{comment:?}: {error}"));
            assert_eq!(solids.len(), 1, "{comment:?}: only #115 is a solid root");
            assert_eq!(nurbs_edges(&topo, solids[0]).len(), 2, "{comment:?}");
        }
    }
}

/// Edition 3 (`'4;1'`) with an ANCHOR section whose URIs a line feed wraps
/// between `/` and `*`, or between `*` and `/`: the URIs are opaque tokens,
/// so neither opens or closes a comment, and the DATA section is read.
#[test]
fn edition_three_uris_never_open_or_close_comments() {
    for anchors in [
        "<reference_photo> = <https://example.org/assets/\n*photo.jpg>;",
        "<reference_photo> = <https://example.org/assets*\n/photo.jpg>;",
        "<a> = <https://example.org/x/\n*y>; <b> = <https://example.org/z*\n/w>;",
        "<a> = <https://example.org/x>; /* a real comment ; ENDSEC; */ <b> = <https://example.org/y>;",
    ] {
        for base in [FIXTURE.to_string(), compact_spelling(FIXTURE)] {
            assert!(base.contains("'2;1'") && base.contains("ENDSEC;\n\nDATA;"));
            let text = base.replacen("'2;1'", "'4;1'", 1).replacen(
                "ENDSEC;\n\nDATA;",
                &format!("ENDSEC;\nANCHOR;\n{anchors}\nENDSEC;\n\nDATA;"),
                1,
            );
            let mut topo = Topology::new();
            let solids =
                read_step(&text, &mut topo).unwrap_or_else(|error| panic!("{anchors:?}: {error}"));
            assert_eq!(solids.len(), 1, "{anchors:?}");
            assert_eq!(nurbs_edges(&topo, solids[0]).len(), 2, "{anchors:?}");
        }
    }
}
