//! The opt-in STEP compatibility export of perpendicular cylinder section
//! edges, through the public writer and reader, on a closed bicylinder.
//!
//! The bicylinder of two crossing cylinders of radii `r < R` is built as
//! topology, as a kernel would: the two support cylinders first, then each
//! section loop as the live edge the math crate's qualified section gives
//! for them. The smaller cylinder's band runs between the two loops (joined
//! by a seam ruling used once each way) and the larger one's two caps are
//! each bounded by one loop; every loop is a closed
//! `EdgeCurve::PerpendicularCylinderSection` edge used once each way.
//!
//! The strict writers refuse it. The compatibility writer writes each loop
//! as a disclosed, certified cubic B-spline with a Remus record, and the
//! reader recovers the exact loops only once the record verifies against
//! what the file states; every edit of the emitted text that breaks the
//! record keeps the spline (or refuses the file) and never builds an exact
//! edge.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::struct_excessive_bools
)]

use std::f64::consts::TAU;

use remus_io::IoError;
use remus_io::step::compatibility::{
    LengthUnit, Refusal, SectionRecoveryFailure, SectionRefusal, StepCompatibilityError,
    StepCompatibilityOptions,
};
use remus_io::step::{
    StepImportDiagnostic, StepWriteOptions, read_step_with_report, write_step,
    write_step_bodies_compatible,
};
use remus_math::analytic_intersection::{
    PerpendicularCylinderSectionCurve, exact_perpendicular_cylinder_sections,
};
use remus_math::surfaces::CylindricalSurface;
use remus_math::traits::ParametricCurve;
use remus_math::vec::{Point3, Vec3};
use remus_operations::primitives::make_box;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// One bicylinder: where it lies, its axes and radii, where its loops'
/// seam stands (the section's parameter), whether its loops are stored with
/// descending trims or in the reversed chart (small axis and side negated),
/// and whether either cylinder's stored axis is flipped.
#[derive(Debug, Clone, Copy)]
struct Spec {
    center: Point3,
    small_axis: Vec3,
    large_axis: Vec3,
    small: f64,
    large: f64,
    seam: f64,
    descending: bool,
    reversed_chart: bool,
    flip_small: bool,
    flip_large: bool,
}

impl Spec {
    fn new(center: Point3, (small_axis, large_axis): (Vec3, Vec3), small: f64, large: f64) -> Self {
        Self {
            center,
            small_axis,
            large_axis,
            small,
            large,
            seam: 0.3,
            descending: false,
            reversed_chart: false,
            flip_small: false,
            flip_large: false,
        }
    }

    fn cylinder(&self, axis: Vec3, radius: f64, seam_from: Vec3, flip: bool) -> CylindricalSurface {
        CylindricalSurface::with_ref_dir(
            self.center,
            if flip { -axis } else { axis },
            radius,
            seam_from,
        )
        .unwrap()
    }
}

fn aligned() -> Spec {
    Spec::new(Point3::new(0.0, 0.0, 0.0), (Z, X), 12.0, 15.0)
}

/// The bicylinder as topology, added to `topo`. Returns the solid and its
/// two loops (above, below).
fn build_into(topo: &mut Topology, spec: &Spec) -> (SolidId, [EdgeId; 2]) {
    let small = spec.cylinder(
        spec.small_axis,
        spec.small,
        spec.large_axis,
        spec.flip_small,
    );
    let large = spec.cylinder(
        spec.large_axis,
        spec.large,
        spec.small_axis,
        spec.flip_large,
    );
    let [positive, negative] = exact_perpendicular_cylinder_sections(&large, &small)
        .unwrap()
        .unwrap();
    let carrier = |section| {
        PerpendicularCylinderSectionCurve::from_section(&large, &small, section)
            .unwrap()
            .unwrap()
    };
    // "Above" is along the smaller cylinder's stored axis.
    let (above, below) = (carrier(&positive), carrier(&negative));
    let a = topo.add_vertex(Vertex::new(above.section().evaluate(spec.seam), 1e-7));
    let b = topo.add_vertex(Vertex::new(below.section().evaluate(spec.seam), 1e-7));
    let trim = if spec.descending {
        (spec.seam + TAU, spec.seam)
    } else {
        (spec.seam, spec.seam + TAU)
    };
    let mut add_loop = |vertex, carrier: PerpendicularCylinderSectionCurve| {
        let (carrier, trim) = if spec.reversed_chart {
            (carrier.reversed().unwrap(), (-trim.0, -trim.1))
        } else {
            (carrier, trim)
        };
        let mut edge = Edge::new(
            vertex,
            vertex,
            EdgeCurve::PerpendicularCylinderSection(Box::new(carrier)),
        );
        edge.set_trim(Some(trim));
        topo.add_edge(edge)
    };
    let (upper, lower) = (add_loop(a, above), add_loop(b, below));
    let seam = topo.add_edge(Edge::new(b, a, EdgeCurve::Line));
    // The band runs the lower loop with the smaller cylinder's `u` (in its
    // stored chart, whichever way its axis points); a descending trim turns
    // the edge, the reversed chart does not.
    let up = !spec.descending;
    let mut face = |edges: Vec<OrientedEdge>, surface: CylindricalSurface| {
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        topo.add_face(Face::new(wire, vec![], FaceSurface::Cylinder(surface)))
    };
    let band = face(
        vec![
            OrientedEdge::new(lower, up),
            OrientedEdge::new(seam, true),
            OrientedEdge::new(upper, !up),
            OrientedEdge::new(seam, false),
        ],
        small,
    );
    let caps = [
        face(vec![OrientedEdge::new(upper, up)], large.clone()),
        face(vec![OrientedEdge::new(lower, !up)], large),
    ];
    let shell = topo.add_shell(Shell::new(vec![band, caps[0], caps[1]]).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));
    (solid, [upper, lower])
}

fn build(spec: &Spec) -> (Topology, SolidId, [EdgeId; 2]) {
    let mut topo = Topology::new();
    let (solid, loops) = build_into(&mut topo, spec);
    (topo, solid, loops)
}

const TOLERANCE: f64 = 1e-6;

fn compatible(topo: &Topology, solids: &[SolidId]) -> Result<String, StepCompatibilityError> {
    write_step_bodies_compatible(
        topo,
        solids,
        &[],
        &StepWriteOptions::default(),
        &StepCompatibilityOptions::millimetres(TOLERANCE),
    )
}

/// The section edges of `solid`, with their trims.
fn sections(
    topo: &Topology,
    solid: SolidId,
) -> Vec<(PerpendicularCylinderSectionCurve, (f64, f64))> {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter_map(|edge| {
            let edge = topo.edge(edge).unwrap();
            match edge.curve() {
                EdgeCurve::PerpendicularCylinderSection(curve) => {
                    Some(((**curve).clone(), edge.strict_domain().unwrap()))
                }
                _ => None,
            }
        })
        .collect()
}

fn nurbs_edges(topo: &Topology, solid: SolidId) -> usize {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::NurbsCurve(_)))
        .count()
}

fn recovered(diagnostics: &[StepImportDiagnostic]) -> usize {
    diagnostics
        .iter()
        .filter(|d| {
            matches!(
                d,
                StepImportDiagnostic::PerpendicularSectionRecovered { .. }
            )
        })
        .count()
}

fn kept(diagnostics: &[StepImportDiagnostic]) -> Vec<SectionRecoveryFailure> {
    diagnostics
        .iter()
        .filter_map(|d| match d {
            StepImportDiagnostic::PerpendicularSectionKeptApproximate { reason, .. } => {
                Some(*reason)
            }
            _ => None,
        })
        .collect()
}

/// Every point of the loop `curve` over `trim` (sampled) lies on `other`'s
/// point set within `tolerance`.
fn same_loop(
    curve: &PerpendicularCylinderSectionCurve,
    trim: (f64, f64),
    other: &PerpendicularCylinderSectionCurve,
    tolerance: f64,
) -> bool {
    (0..=64).all(|i| {
        let t = trim.0 + (trim.1 - trim.0) * f64::from(i) / 64.0;
        let point = curve.section().evaluate(t);
        let foot = other.section().evaluate(other.angle_of(point));
        (foot - point).length() <= tolerance
    })
}

#[test]
fn the_strict_writer_still_refuses_the_bicylinder() {
    let (topo, solid, [upper, lower]) = build(&aligned());
    match write_step(&topo, &[solid]) {
        Err(IoError::UnsupportedEdgeCurve { curve, edge, .. }) => {
            assert_eq!(curve, "perpendicular_cylinder_section");
            assert!(edge == upper.index() || edge == lower.index());
        }
        other => panic!("strict STEP wrote or failed otherwise: {other:?}"),
    }
}

#[test]
fn the_aligned_bicylinder_round_trips_exactly() {
    let spec = aligned();
    let (topo, solid, _) = build(&spec);
    let text = compatible(&topo, &[solid]).unwrap();
    assert_eq!(
        text.matches("B_SPLINE_CURVE_WITH_KNOTS('Remus approximate perpendicular cylinder section: cubic B-spline within ")
            .count(),
        2,
        "{text}"
    );
    assert_eq!(
        text.matches("PROPERTY_DEFINITION('remus perpendicular cylinder section', 'v2 ")
            .count(),
        2
    );
    assert!(!text.contains("PCURVE"));

    let mut read = Topology::new();
    let report = read_step_with_report(&text, &mut read).unwrap();
    assert_eq!(report.solids().len(), 1, "{:?}", report.diagnostics());
    assert_eq!(
        recovered(report.diagnostics()),
        2,
        "{:?}",
        report.diagnostics()
    );
    assert!(kept(report.diagnostics()).is_empty());
    let back = report.solids()[0];
    assert_eq!(nurbs_edges(&read, back), 0);
    let written = sections(&topo, solid);
    let imported = sections(&read, back);
    assert_eq!(imported.len(), 2);
    for (curve, trim) in &imported {
        assert!(
            written.iter().any(|(original, original_trim)| {
                original.data().bits_eq(curve.data())
                    && original_trim.0.to_bits() == trim.0.to_bits()
                    && original_trim.1.to_bits() == trim.1.to_bits()
            }),
            "{curve:?} {trim:?} is not one of {written:?}"
        );
    }
    assert_eq!(solid_faces(&read, back).unwrap().len(), 3);
}

fn rotated_axes() -> (Vec3, Vec3) {
    (
        Vec3::new(2.0, 1.0, -2.0).normalize().unwrap(),
        Vec3::new(1.0, 2.0, 2.0).normalize().unwrap(),
    )
}

/// How one export and import went.
#[derive(Debug, PartialEq)]
enum Outcome {
    /// Both loops recovered exactly.
    Exact,
    /// Both loops kept as their disclosed splines, for these reasons.
    Kept(Vec<SectionRecoveryFailure>),
}

/// Export `spec` in compatibility mode, read it back and check whatever
/// came back is honest: recovered loops are the written loops (bit for bit
/// in the stored chart, as point sets otherwise) and kept loops are splines
/// with a reason, never a mixture.
fn round_trip(spec: &Spec) -> Outcome {
    let (topo, solid, _) = build(spec);
    let text = compatible(&topo, &[solid]).unwrap_or_else(|e| panic!("{spec:?}: {e}"));
    let mut read = Topology::new();
    let report =
        read_step_with_report(&text, &mut read).unwrap_or_else(|e| panic!("{spec:?}: read: {e}"));
    assert_eq!(report.solids().len(), 1, "{spec:?}");
    let back = report.solids()[0];
    let imported = sections(&read, back);
    let written = sections(&topo, solid);
    let scale = spec
        .large
        .max(spec.center.0.iter().fold(0.0_f64, |m, x| m.max(x.abs())));
    let reasons = kept(report.diagnostics());
    if imported.is_empty() {
        assert_eq!(nurbs_edges(&read, back), 2, "{spec:?}");
        assert_eq!(reasons.len(), 2, "{spec:?}: {:?}", report.diagnostics());
        assert_eq!(recovered(report.diagnostics()), 0);
        return Outcome::Kept(reasons);
    }
    assert_eq!(imported.len(), 2, "{spec:?}");
    assert_eq!(nurbs_edges(&read, back), 0, "{spec:?}");
    assert_eq!(recovered(report.diagnostics()), 2, "{spec:?}");
    assert!(reasons.is_empty(), "{spec:?}: {reasons:?}");
    for (curve, trim) in &imported {
        // A loop in its supports' own chart comes back with the same defining
        // numbers and trim (a negative zero, which STEP writes as `0.`,
        // reads back as a positive one); a loop stored in the reversed chart
        // comes back in the supports' chart, as the same point set.
        let matched = written.iter().any(|(original, original_trim)| {
            if spec.reversed_chart {
                same_loop(curve, *trim, original, 1e-12 * scale)
                    && same_loop(original, *original_trim, curve, 1e-12 * scale)
            } else {
                original.data() == curve.data() && original_trim == trim
            }
        });
        assert!(matched, "{spec:?}: {curve:?} {trim:?} is not written");
    }
    Outcome::Exact
}

/// Every placement, radius pair and storage of the loops: aligned and
/// off-origin placements recover both signed sections exactly, whether
/// the loops are stored ascending, descending or in the reversed chart and
/// either cylinder's axis is flipped.
#[test]
fn axis_aligned_bicylinders_recover_both_sections_exactly() {
    let placements = [
        (Point3::new(0.0, 0.0, 0.0), (Z, X)),
        (Point3::new(-4.0, 6.0, 2.5), (-X, Y)),
        (Point3::new(2e4, -3e4, 1e4), (Y, Z)),
    ];
    for (center, axes) in placements {
        for (small, large) in [(12.0, 15.0), (7.3, 10.0), (1.0, 40.0)] {
            for variant in 0..5 {
                let mut spec = Spec::new(center, axes, small, large);
                match variant {
                    1 => spec.descending = true,
                    2 => spec.reversed_chart = true,
                    3 => spec.flip_small = true,
                    4 => {
                        spec.flip_large = true;
                        spec.descending = true;
                        spec.seam = -2.0;
                    }
                    _ => {}
                }
                assert_eq!(round_trip(&spec), Outcome::Exact, "{spec:?}");
            }
        }
    }
}

/// A rotated pair whose axes the math crate qualifies as exactly
/// orthogonal writes its supports' rotated axes losslessly, so both loops
/// come back exact, near the origin and far from it.
#[test]
fn rotated_bicylinders_recover_exactly() {
    for center in [Point3::new(11.0, -7.0, 9.0), Point3::new(2e4, -3e4, 1e4)] {
        for (small, large) in [(12.0, 15.0), (7.3, 10.0)] {
            let spec = Spec::new(center, rotated_axes(), small, large);
            assert_eq!(round_trip(&spec), Outcome::Exact, "{spec:?}");
        }
    }
}

#[test]
fn requests_the_certificate_cannot_meet_are_refused_before_writing() {
    let (topo, solid, _) = build(&aligned());
    let write = |options: StepCompatibilityOptions| {
        write_step_bodies_compatible(&topo, &[solid], &[], &StepWriteOptions::default(), &options)
    };
    for tolerance in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            write(StepCompatibilityOptions::millimetres(tolerance)),
            Err(StepCompatibilityError::InvalidRequest(
                Refusal::InvalidTolerance
            ))
        ));
    }
    assert!(matches!(
        write(StepCompatibilityOptions::millimetres(
            f64::MIN_POSITIVE / 4.0
        )),
        Err(StepCompatibilityError::InvalidRequest(
            Refusal::ToleranceBelowRoundingFloor
        ))
    ));
    for max_spans in [0, remus_io::step::compatibility::MAX_SPANS + 1] {
        assert!(matches!(
            write(StepCompatibilityOptions {
                max_spans,
                ..StepCompatibilityOptions::millimetres(TOLERANCE)
            }),
            Err(StepCompatibilityError::InvalidRequest(
                Refusal::InvalidBudget
            ))
        ));
    }
    match write(StepCompatibilityOptions {
        length_unit: LengthUnit::INCH,
        ..StepCompatibilityOptions::millimetres(TOLERANCE)
    }) {
        Err(StepCompatibilityError::UnitMismatch {
            requested_scale_to_mm,
            file_scale_to_mm,
        }) => {
            assert_eq!(requested_scale_to_mm, 25.4);
            assert_eq!(file_scale_to_mm, 1.0);
        }
        other => panic!("{other:?}"),
    }
    // Below what rounding alone guarantees at this scale, and too few spans.
    assert!(matches!(
        write(StepCompatibilityOptions::millimetres(1e-15)),
        Err(StepCompatibilityError::Section {
            reason: SectionRefusal::Certificate(Refusal::ToleranceBelowRoundingFloor),
            ..
        })
    ));
    assert!(matches!(
        write(StepCompatibilityOptions {
            max_spans: 2,
            ..StepCompatibilityOptions::millimetres(TOLERANCE)
        }),
        Err(StepCompatibilityError::Section {
            reason: SectionRefusal::Certificate(Refusal::BudgetExceeded),
            ..
        })
    ));
}

/// A loop used by only one exported face, and a loop whose carrier is not
/// a section of its faces' stored cylinders, are refused naming the edge.
#[test]
fn edges_the_plan_cannot_bind_to_their_supports_are_refused() {
    let spec = aligned();
    let (mut topo, solid, [upper, _]) = build(&spec);
    let shell = topo.solid(solid).unwrap().outer_shell();
    let faces = topo.shell(shell).unwrap().faces().to_vec();
    let open = topo.add_shell(Shell::new(faces[..2].to_vec()).unwrap());
    let open_solid = topo.add_solid(Solid::new(open, vec![]));
    match compatible(&topo, &[open_solid]) {
        Err(StepCompatibilityError::Section {
            reason: SectionRefusal::Uses { count: 1 },
            ..
        }) => {}
        other => panic!("{other:?}"),
    }

    // The upper loop moved off its supports along the small axis.
    let EdgeCurve::PerpendicularCylinderSection(curve) = topo.edge(upper).unwrap().curve() else {
        unreachable!()
    };
    let moved = curve.translated(Vec3::new(0.0, 0.0, 1e-3)).unwrap();
    topo.edge_mut(upper)
        .unwrap()
        .set_curve(EdgeCurve::PerpendicularCylinderSection(Box::new(moved)));
    match compatible(&topo, &[solid]) {
        Err(StepCompatibilityError::Section {
            edge,
            reason: SectionRefusal::NotSupportSection,
        }) => assert_eq!(edge, upper.index()),
        other => panic!("{other:?}"),
    }
}

/// A box beside the bicylinder: both come back, the box as before, the
/// loops exact; and a document without a section edge is written byte for
/// byte as the strict writer writes it.
#[test]
fn mixed_roots_and_section_free_documents() {
    let mut topo = Topology::new();
    let boxed = make_box(&mut topo, 10.0, 20.0, 30.0).unwrap();
    let (bicylinder, _) = build_into(&mut topo, &aligned());
    let text = compatible(&topo, &[boxed, bicylinder]).unwrap();
    let mut read = Topology::new();
    let report = read_step_with_report(&text, &mut read).unwrap();
    assert_eq!(report.solids().len(), 2);
    assert_eq!(recovered(report.diagnostics()), 2);
    let planar = |solid| {
        solid_faces(&read, solid)
            .unwrap()
            .iter()
            .filter(|&&f| matches!(read.face(f).unwrap().surface(), FaceSurface::Plane { .. }))
            .count()
    };
    assert_eq!(planar(report.solids()[0]), 6);
    assert_eq!(sections(&read, report.solids()[1]).len(), 2);

    for options in [
        StepWriteOptions::default(),
        StepWriteOptions {
            validation_properties: true,
            ..StepWriteOptions::default()
        },
    ] {
        assert_eq!(
            write_step_bodies_compatible(
                &topo,
                &[boxed],
                &[],
                &options,
                &StepCompatibilityOptions::millimetres(TOLERANCE)
            )
            .unwrap(),
            remus_io::step::write_step_with_options(&topo, &[boxed], &options).unwrap()
        );
    }
}

/// The numbered entity line `#id = ...;` of `text`.
fn line(text: &str, id: u64) -> &str {
    let prefix = format!("#{id} = ");
    text.lines()
        .find(|line| line.starts_with(&prefix))
        .unwrap_or_else(|| panic!("no #{id}"))
}

fn refs(text: &str) -> Vec<u64> {
    text.split('#')
        .skip(1)
        .filter_map(|piece| {
            let digits: String = piece.chars().take_while(char::is_ascii_digit).collect();
            digits.parse().ok()
        })
        .collect()
}

/// The section edges' `EDGE_CURVE` lines.
fn section_edge_lines(text: &str) -> Vec<&str> {
    let splines: Vec<u64> = text
        .lines()
        .filter(|line| line.contains("B_SPLINE_CURVE_WITH_KNOTS('Remus approximate"))
        .map(|line| refs(line)[0])
        .collect();
    text.lines()
        .filter(|line| line.contains("EDGE_CURVE(") && splines.iter().any(|s| refs(line)[3] == *s))
        .collect()
}

/// `point` line with its x coordinate moved by `offset`.
fn moved_point(point_line: &str, offset: f64) -> String {
    let open = point_line.find(", (").unwrap() + 3;
    let comma = open + point_line[open..].find(',').unwrap();
    let x: f64 = point_line[open..comma].trim().parse().unwrap();
    format!(
        "{}{:.17E}{}",
        &point_line[..open],
        x + offset,
        &point_line[comma..]
    )
}

/// Read edited text: either refused, or imported with an exact section
/// edge only where a record verified, every other disclosed spline kept
/// with its reason. Returns the reasons and the exact edges.
fn read_tampered(text: &str) -> Option<(Vec<SectionRecoveryFailure>, usize)> {
    let mut read = Topology::new();
    let report = read_step_with_report(text, &mut read).ok()?;
    let exact: usize = report
        .solids()
        .iter()
        .map(|&solid| sections(&read, solid).len())
        .sum();
    assert_eq!(exact, recovered(report.diagnostics()));
    let reasons = kept(report.diagnostics());
    let splines: usize = report
        .solids()
        .iter()
        .map(|&solid| nurbs_edges(&read, solid))
        .sum();
    assert_eq!(splines, reasons.len());
    assert_eq!(exact + splines, 2);
    Some((reasons, exact))
}

/// An edit of one loop's record or geometry: that loop keeps its spline
/// for `expected`, the other is still recovered.
fn one_kept(text: &str, expected: &[SectionRecoveryFailure]) {
    let (reasons, exact) = read_tampered(text).expect("the edited file still reads");
    assert_eq!((reasons.len(), exact), (1, 1), "{reasons:?}");
    assert!(
        expected.contains(&reasons[0]),
        "{reasons:?} not in {expected:?}"
    );
}

#[test]
fn edited_files_never_build_exact_sections() {
    let (topo, solid, _) = build(&aligned());
    let text = compatible(&topo, &[solid]).unwrap();
    let edges = section_edge_lines(&text);
    assert_eq!(edges.len(), 2);
    let payloads: Vec<&str> = text
        .lines()
        .filter(|line| line.contains("PROPERTY_DEFINITION('remus perpendicular cylinder section'"))
        .collect();
    assert_eq!(payloads.len(), 2);

    let only = |text: &str, expected: &[SectionRecoveryFailure]| {
        let (reasons, exact) = read_tampered(text).expect("the edited file still reads");
        assert_eq!((reasons.len(), exact), (2, 0), "{reasons:?}");
        for reason in reasons {
            assert!(expected.contains(&reason), "{reason:?} not in {expected:?}");
        }
    };

    // A stripped record: the payload property deleted.
    let stripped = text.replace(&format!("{}\n", payloads[0]), "");
    one_kept(&stripped, &[SectionRecoveryFailure::MissingRecord]);
    // Both stripped: every spline still discloses itself.
    let stripped = stripped.replace(&format!("{}\n", payloads[1]), "");
    only(&stripped, &[SectionRecoveryFailure::MissingRecord]);

    // A tampered payload: one hexadecimal digit of a number changed, or the
    // version word.
    let tamper = |from: &str, to: &str| {
        text.replace(payloads[0], &payloads[0].replacen(from, to, 1))
            .replace(payloads[1], &payloads[1].replacen(from, to, 1))
    };
    // The last hexadecimal digit of the record's fourth number.
    let digit = payloads[0].find("'v2 ").unwrap() + 4 + 3 * 17 + 15;
    let original = &payloads[0][digit..=digit];
    let swapped = if original == "0" { "1" } else { "0" };
    let tampered = text.replace(
        payloads[0],
        &format!(
            "{}{swapped}{}",
            &payloads[0][..digit],
            &payloads[0][digit + 1..]
        ),
    );
    let (reasons, exact) = read_tampered(&tampered).unwrap();
    assert_eq!((reasons.len(), exact), (1, 1), "{reasons:?}");
    assert!(
        matches!(reasons[0], SectionRecoveryFailure::Record(_)),
        "{reasons:?} at {:?}",
        &payloads[0][digit - 8..digit + 8]
    );
    only(
        &tamper("'v2 ", "'v3 "),
        &[SectionRecoveryFailure::Record(Refusal::MalformedRecord)],
    );

    // A prototype v1 record had the same first 35 fields but no face flags.
    let mut prototype = text.clone();
    for payload in &payloads {
        let (_, rest) = payload.split_once("'v2 ").unwrap();
        let (fields, _) = rest.split_once('\'').unwrap();
        let legacy = fields.split(' ').take(35).collect::<Vec<_>>().join(" ");
        let old = payload.replace(fields, &legacy).replace("'v2 ", "'v1 ");
        prototype = prototype.replace(payload, &old);
    }
    only(
        &prototype,
        &[SectionRecoveryFailure::Record(Refusal::MalformedRecord)],
    );

    // A duplicated declaration makes the record ambiguous.
    let duplicate_id = text
        .lines()
        .filter_map(|line| line.strip_prefix('#'))
        .filter_map(|rest| rest.split(' ').next()?.parse::<u64>().ok())
        .max()
        .unwrap()
        + 1;
    let copy = payloads[0].replacen(
        &format!("#{}", refs(payloads[0])[0]),
        &format!("#{duplicate_id}"),
        1,
    );
    let duplicated = text.replace("ENDSEC;\nEND-ISO", &format!("{copy}\nENDSEC;\nEND-ISO"));
    one_kept(&duplicated, &[SectionRecoveryFailure::MissingRecord]);

    // A control point of a spline moved by 1e-9 mm: within any tolerance,
    // but not the canonical spline.
    let spline = text
        .lines()
        .find(|line| line.contains("B_SPLINE_CURVE_WITH_KNOTS('Remus approximate"))
        .unwrap();
    let control = refs(spline)[3];
    let point = line(&text, control);
    let moved = text.replace(point, &moved_point(point, 1e-9));
    one_kept(
        &moved,
        &[SectionRecoveryFailure::Record(Refusal::SplineMismatch)],
    );

    // A vertex of a loop moved by 1e-9 mm.
    let vertex = refs(edges[0])[1];
    let vertex_point = refs(line(&text, vertex))[1];
    let point = line(&text, vertex_point);
    let moved = text.replace(point, &moved_point(point, 1e-9));
    one_kept(
        &moved,
        &[SectionRecoveryFailure::Record(Refusal::EndpointMismatch)],
    );

    // An edge's sense turned: the record's edge sense no longer holds.
    let turned_edge = if edges[0].ends_with(".T.);") {
        edges[0].replace(".T.);", ".F.);")
    } else {
        edges[0].replace(".F.);", ".T.);")
    };
    // (The import may refuse the turned edge outright; it never builds it
    // exact.)
    if let Some((reasons, exact)) = read_tampered(&text.replace(edges[0], &turned_edge)) {
        assert_eq!((reasons.len(), exact), (1, 1), "{reasons:?}");
        assert_eq!(
            reasons[0],
            SectionRecoveryFailure::Record(Refusal::SupportMismatch)
        );
    }

    // A support's radius changed in its last digit.
    let cylinder = text
        .lines()
        .find(|line| {
            line.contains("CYLINDRICAL_SURFACE(") && line.contains("1.20000000000000000E1")
        })
        .unwrap();
    let nudged = cylinder.replace("1.20000000000000000E1", "1.20000000000000018E1");
    only(
        &text.replace(cylinder, &nudged),
        &[SectionRecoveryFailure::Record(Refusal::SupportMismatch)],
    );

    // The file declared in inches: every length is 25.4 times larger, and
    // the record, written in millimetres, no longer applies.
    let unit = text
        .lines()
        .find(|line| line.contains("SI_UNIT(.MILLI.,.METRE.)"))
        .unwrap();
    let unit_id = refs(unit)[0];
    let (inch, measure) = (duplicate_id, duplicate_id + 1);
    let inch_file = text
        .replace(
            unit,
            &format!(
                "#{unit_id} = ( CONVERSION_BASED_UNIT('INCH',#{measure}) LENGTH_UNIT() NAMED_UNIT(#{inch}) );"
            ),
        )
        .replace(
            "ENDSEC;\nEND-ISO",
            &format!(
                "#{inch} = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
                 #{measure} = LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#{inch});\n\
                 ENDSEC;\nEND-ISO"
            ),
        );
    only(
        &inch_file,
        &[SectionRecoveryFailure::Record(Refusal::UnitMismatch)],
    );
}

#[test]
fn repeated_section_roots_are_refused_before_writing() {
    let (mut topo, solid, [upper, _]) = build(&aligned());
    let shell = topo.solid(solid).unwrap().outer_shell();
    let twin = topo.add_solid(Solid::new(shell, vec![]));
    let faces = topo.shell(shell).unwrap().faces().to_vec();
    let sheet = remus_operations::sew::make_sheet_body(&mut topo, &faces).unwrap();
    for (solids, sheets) in [
        (vec![solid, solid], vec![]),
        (vec![solid, twin], vec![]),
        (vec![solid], vec![sheet]),
        (vec![], vec![sheet, sheet]),
    ] {
        let result = write_step_bodies_compatible(
            &topo,
            &solids,
            &sheets,
            &StepWriteOptions::default(),
            &StepCompatibilityOptions::millimetres(TOLERANCE),
        );
        match result.unwrap_err() {
            StepCompatibilityError::Section {
                edge,
                reason: SectionRefusal::Uses { count: 4 },
            } => assert_eq!(edge, upper.index()),
            other => panic!("{solids:?} {sheets:?} {other:?}"),
        }
    }
    let boxed = make_box(&mut topo, 10.0, 20.0, 30.0).unwrap();
    assert_eq!(
        compatible(&topo, &[boxed, boxed]).unwrap(),
        write_step(&topo, &[boxed, boxed]).unwrap()
    );
}

#[test]
fn section_recovery_checks_advanced_face_sense() {
    let (mut topo, solid, _) = build(&aligned());
    for reversed in [false, true] {
        for face in solid_faces(&topo, solid).unwrap() {
            topo.face_mut(face).unwrap().set_reversed(reversed);
        }
        let text = compatible(&topo, &[solid]).unwrap();
        assert_eq!(read_tampered(&text), Some((vec![], 2)));
        let (before, after) = if reversed {
            (".F.);", ".T.);")
        } else {
            (".T.);", ".F.);")
        };
        let faces: Vec<_> = text
            .lines()
            .filter(|line| line.contains("ADVANCED_FACE("))
            .collect();
        assert_eq!(faces.len(), 3);
        // The band bounds both sections. Each cap bounds only its own section.
        for (face, affected) in faces.into_iter().zip([2, 1, 1]) {
            assert!(face.ends_with(before));
            let edited = text.replace(face, &face.replace(before, after));
            let (reasons, exact) = read_tampered(&edited).expect("edited file should still read");
            assert_eq!(exact, 2 - affected);
            assert_eq!(
                reasons,
                vec![SectionRecoveryFailure::Record(Refusal::SupportMismatch); affected]
            );
        }
    }
}
