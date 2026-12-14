//! Opt-in diagnostic: do edge uses with no pcurve lie on their face's carrier?
//!
//! Strict SameParameter (`check_same_parameter_strict`) returns `Ok(None)`
//! for an edge use with no pcurve, so default validation never asks whether
//! such an edge lies on the face at all. `edge_surface_consistency` asks it
//! at sampled edge points with certified distance brackets (see its module
//! docs for what is and is not claimed). The motivating file is the OpenZCAD
//! `e-nurbs-fillet-plate`: each cap's corner chord is shared with a parabolic
//! band that it does not lie on, which is why its volume has no single
//! reading (see `openzcad_step_validity.rs`).

#![allow(clippy::expect_used, clippy::panic, clippy::unwrap_used)]

mod edge_surface_consistency;

use edge_surface_consistency::{
    Options, UseReport, UseVerdict, check_edge_on_surface, check_solid,
};
use remus_io::step::reader::read_step;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::surfaces::{ConicalSurface, CylindricalSurface, SphericalSurface, ToroidalSurface};
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;
use remus_topology::validation::check_same_parameter_strict;
use remus_topology::vertex::Vertex;

const NURBS_PLATE: &str = include_str!("data/openzcad_e_nurbs_fillet_plate.step");
const ANALYTIC_PLATE: &str = include_str!("data/openzcad_e_analytic_fillet_plate.step");

/// 0.75·√2: from the chord's midpoint to the parabola's (its nearest point).
const CHORD_GAP: f64 = 1.060_660_171_779_821_2;

fn import_one(step: &str) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let solids = read_step(step, &mut topo).expect("import STEP fixture");
    assert_eq!(solids.len(), 1, "fixture must contain exactly one solid");
    (topo, solids[0])
}

fn ends(topo: &Topology, edge: EdgeId) -> (Point3, Point3) {
    let edge = topo.edge(edge).unwrap();
    (
        topo.vertex(edge.start()).unwrap().point(),
        topo.vertex(edge.end()).unwrap().point(),
    )
}

fn near(a: Point3, b: Point3) -> bool {
    (a - b).length() < 1e-9
}

fn is_nurbs_face(topo: &Topology, report: &UseReport) -> bool {
    matches!(
        topo.face(report.face).unwrap().surface(),
        FaceSurface::Nurbs(_)
    )
}

/// Edge `#69`: the bottom chord of band `#257`, from (40, 3, 0) to (37, 0, 0).
fn is_chord_69(topo: &Topology, edge: EdgeId) -> bool {
    let (start, end) = ends(topo, edge);
    near(start, Point3::new(40.0, 3.0, 0.0)) && near(end, Point3::new(37.0, 0.0, 0.0))
}

fn mismatches(reports: &[UseReport]) -> Vec<&UseReport> {
    reports
        .iter()
        .filter(|r| matches!(r.verdict, UseVerdict::Mismatch { .. }))
        .collect()
}

fn assert_no_undecided(reports: &[UseReport]) {
    for report in reports {
        assert!(
            !matches!(
                report.verdict,
                UseVerdict::Inconclusive { .. } | UseVerdict::Unsupported { .. }
            ),
            "undecided use {report:?}"
        );
    }
}

#[test]
fn nurbs_plate_chords_are_certified_off_their_parabolic_bands() {
    let (topo, solid) = import_one(NURBS_PLATE);
    let reports = check_solid(&topo, solid, Options::default());
    assert_no_undecided(&reports);

    // The premise: no use in this file carries a pcurve, so strict
    // SameParameter has nothing to compare and answers `None` for each.
    assert!(
        reports
            .iter()
            .all(|r| !matches!(r.verdict, UseVerdict::HasPcurve)),
        "fixture gained pcurves; strict SameParameter now covers it"
    );

    // Exactly the eight cap chords (top and bottom of four bands) fail, and
    // only in their band use; every plane use, and every band use of a
    // straight band side, stays on its carrier at every sample.
    let off = mismatches(&reports);
    assert_eq!(off.len(), 8, "mismatched uses: {off:#?}");
    for report in &off {
        assert!(is_nurbs_face(&topo, report), "{report:?}");
        assert!(matches!(
            topo.edge(report.edge).unwrap().curve(),
            EdgeCurve::Line
        ));
        let UseVerdict::Mismatch {
            witness,
            off_samples,
            samples,
        } = report.verdict
        else {
            unreachable!()
        };
        // The gap peaks mid-chord: the sample there is the witness, and its
        // certified bracket holds the closed-form distance.
        assert!((witness.t - 0.5).abs() < 1e-12, "{witness:?}");
        assert!(
            witness.lower <= CHORD_GAP && CHORD_GAP <= witness.upper,
            "{witness:?}"
        );
        assert!(witness.lower > 1.06, "{witness:?}");
        // Both ends are shared vertices on the band; everything between is off.
        assert_eq!(off_samples, samples - 2, "{report:?}");
        let (start, end) = ends(&topo, report.edge);
        assert!(((start - end).length() - 18.0_f64.sqrt()).abs() < 1e-9);
    }

    // Each chord's other use, on its cap plane, is on its carrier.
    for report in &off {
        let others: Vec<_> = reports
            .iter()
            .filter(|r| r.edge == report.edge && r.face != report.face)
            .collect();
        assert_eq!(others.len(), 1);
        assert!(!is_nurbs_face(&topo, others[0]));
        assert!(matches!(
            others[0].verdict,
            UseVerdict::NoMismatchAtSamples { .. }
        ));
    }

    // Chord `#69` on band `#257` is among them, and strict SameParameter
    // cannot see it.
    let chord = off
        .iter()
        .find(|r| is_chord_69(&topo, r.edge))
        .expect("chord #69 band use");
    assert_eq!(
        check_same_parameter_strict(&topo, chord.edge, chord.face, chord.forward, 16)
            .expect("strict same parameter"),
        None
    );
}

/// The same file with chord `#69` written as the band's own parabola (the
/// control polygon (40, 3) → (40, 0) → (37, 0)): that use is no longer
/// flagged, the other seven still are. Not a fixture edit: the corpus file
/// stays as recorded.
#[test]
fn nurbs_plate_chord_replaced_by_its_parabola_lies_on_the_band() {
    let repaired = NURBS_PLATE.replacen(
        "#68 = LINE('', #65, #67);",
        "#901 = CARTESIAN_POINT('', (4.000000000000000E1, 0., 0.));\n\
         #68 = B_SPLINE_CURVE_WITH_KNOTS('', 2, (#65, #901, #63), .UNSPECIFIED., .F., .F., \
         (3, 3), (0., 1.000000000000000E0), .UNSPECIFIED.);",
        1,
    );
    assert_ne!(repaired, NURBS_PLATE, "fixture no longer has chord #68");
    let (topo, solid) = import_one(&repaired);
    let reports = check_solid(&topo, solid, Options::default());
    assert_no_undecided(&reports);

    let repaired_uses: Vec<_> = reports
        .iter()
        .filter(|r| is_chord_69(&topo, r.edge))
        .collect();
    assert_eq!(repaired_uses.len(), 2);
    for report in &repaired_uses {
        assert!(matches!(
            topo.edge(report.edge).unwrap().curve(),
            EdgeCurve::NurbsCurve(_)
        ));
        assert!(
            matches!(report.verdict, UseVerdict::NoMismatchAtSamples { .. }),
            "{report:?}"
        );
    }
    let off = mismatches(&reports);
    assert_eq!(off.len(), 7, "mismatched uses: {off:#?}");
    assert!(off.iter().all(|r| !is_chord_69(&topo, r.edge)));
}

/// The analytic plate keeps its STEP pcurves (out of this check's scope);
/// stripped of them, every plane and cylinder use is on its carrier.
#[test]
fn analytic_plate_uses_lie_on_their_planes_and_cylinders() {
    let (mut topo, solid) = import_one(ANALYTIC_PLATE);
    let reports = check_solid(&topo, solid, Options::default());
    assert!(
        reports
            .iter()
            .all(|r| matches!(r.verdict, UseVerdict::HasPcurve)),
        "analytic plate lost a pcurve: {reports:#?}"
    );

    for report in &reports {
        topo.remove_pcurve_oriented(report.edge, report.face, report.forward)
            .unwrap();
    }
    let stripped = check_solid(&topo, solid, Options::default());
    assert_eq!(stripped.len(), reports.len());
    // Every stripped use is checked and on its carrier: none keeps a pcurve,
    // none is undecided, unsupported or off.
    for report in &stripped {
        assert!(
            matches!(report.verdict, UseVerdict::NoMismatchAtSamples { .. }),
            "stripped use not on its carrier at every sample: {report:?}"
        );
    }
    let (mut plane_uses, mut cylinder_uses) = (0, 0);
    for face in solid_faces(&topo, solid).unwrap() {
        let uses = stripped.iter().filter(|r| r.face == face).count();
        match topo.face(face).unwrap().surface() {
            FaceSurface::Plane { .. } => plane_uses += uses,
            FaceSurface::Cylinder(_) => cylinder_uses += uses,
            other => panic!("unexpected carrier {}", other.type_tag()),
        }
    }
    assert_eq!(plane_uses + cylinder_uses, stripped.len());
    assert!(plane_uses >= 16, "plane uses checked: {plane_uses}");
    assert!(
        cylinder_uses >= 16,
        "cylinder uses checked: {cylinder_uses}"
    );
}

fn line_edge(topo: &mut Topology, a: Point3, b: Point3) -> EdgeId {
    let start = topo.add_vertex(Vertex::new(a, 1e-7));
    let end = topo.add_vertex(Vertex::new(b, 1e-7));
    topo.add_edge(Edge::new(start, end, EdgeCurve::Line))
}

fn band_257(topo: &Topology, solid: SolidId) -> NurbsSurface {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find_map(|face| match topo.face(face).unwrap().surface() {
            FaceSurface::Nurbs(surface)
                if surface
                    .control_points()
                    .iter()
                    .flatten()
                    .any(|p| near(*p, Point3::new(37.0, 0.0, 0.0))) =>
            {
                Some(surface.clone())
            }
            _ => None,
        })
        .expect("band #257")
}

/// Offsets either side of the tolerance (1e-7) along the carrier's normal:
/// within it, no mismatch; past it, a mismatch whose bracket holds the offset.
#[test]
fn offsets_within_tolerance_pass_and_past_it_are_certified() {
    let (plate, solid) = import_one(NURBS_PLATE);
    let band = FaceSurface::Nurbs(band_257(&plate, solid));
    let plane = FaceSurface::Plane {
        normal: Vec3::new(0.0, 0.0, 1.0),
        d: 0.0,
    };
    // A vertical line through the parabola's vertex (39.25, 0.75), pushed
    // along the band's normal there, (1, −1, 0)/√2 toward the corner (its
    // tangent is (1, 1, 0)); a horizontal line above the plane z = 0.
    let n = Vec3::new(1.0, -1.0, 0.0) * std::f64::consts::FRAC_1_SQRT_2;
    let vertex = Point3::new(39.25, 0.75, 0.0);
    for (offset, should_pass) in [(0.0, true), (5e-8, true), (2e-7, false), (1e-3, false)] {
        let mut topo = Topology::new();
        let on_band = line_edge(
            &mut topo,
            vertex + n * offset + Vec3::new(0.0, 0.0, 2.0),
            vertex + n * offset + Vec3::new(0.0, 0.0, 8.0),
        );
        let on_plane = line_edge(
            &mut topo,
            Point3::new(1.0, 2.0, offset),
            Point3::new(30.0, 20.0, offset),
        );
        for (edge, surface) in [(on_band, &band), (on_plane, &plane)] {
            let verdict = check_edge_on_surface(&topo, edge, surface, Options::default());
            match verdict {
                UseVerdict::NoMismatchAtSamples { max_upper, .. } if should_pass => {
                    assert!(max_upper <= 1e-7, "{offset}: {max_upper}");
                }
                UseVerdict::Mismatch {
                    witness,
                    off_samples,
                    samples,
                } if !should_pass => {
                    assert_eq!(off_samples, samples, "{offset}");
                    assert!(
                        witness.lower <= offset * (1.0 + 1e-12) + 1e-12
                            && offset <= witness.upper + 1e-12
                            && witness.lower > 1e-7,
                        "{offset}: {witness:?}"
                    );
                }
                other => panic!("offset {offset} on {}: {other:?}", surface.type_tag()),
            }
        }
    }
}

/// Undecided outcomes are reported apart from both answers: a work budget
/// too small to separate the chord from its band is inconclusive, and cone
/// and torus carriers are unsupported rather than guessed.
#[test]
fn undecided_and_unsupported_uses_are_reported_separately() {
    let (topo, solid) = import_one(NURBS_PLATE);
    let reports = check_solid(
        &topo,
        solid,
        Options {
            max_expansions: 0,
            ..Options::default()
        },
    );
    let chord = reports
        .iter()
        .find(|r| is_chord_69(&topo, r.edge) && is_nurbs_face(&topo, r))
        .expect("chord #69 band use");
    let UseVerdict::Inconclusive { reason, bracket } = chord.verdict else {
        panic!("a zero budget must not decide the chord: {chord:?}");
    };
    assert_eq!(reason, "budget_exhausted");
    assert!(bracket.lower <= 1e-7 && bracket.upper > 1e-7, "{bracket:?}");

    let mut topo = Topology::new();
    let edge = line_edge(
        &mut topo,
        Point3::new(1.0, 0.0, 1.0),
        Point3::new(2.0, 0.0, 2.0),
    );
    let cone = FaceSurface::Cone(
        ConicalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            std::f64::consts::FRAC_PI_4,
        )
        .unwrap(),
    );
    let torus =
        FaceSurface::Torus(ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 2.0, 0.5).unwrap());
    for surface in [cone, torus] {
        assert!(matches!(
            check_edge_on_surface(&topo, edge, &surface, Options::default()),
            UseVerdict::Unsupported {
                reason: "carrier_without_certified_distance"
            }
        ));
    }
}

/// An edge within tolerance that the check cannot separate from it: never
/// a mismatch, and inconclusive for `reason` (any reason when `None`).
fn assert_inconclusive(verdict: &UseVerdict, reason: Option<&str>, context: &str) {
    assert!(
        !matches!(verdict, UseVerdict::Mismatch { .. }),
        "{context}: an edge within tolerance was reported off its carrier: {verdict:?}"
    );
    match verdict {
        UseVerdict::Inconclusive { reason: got, .. } if reason.is_none_or(|r| r == *got) => {}
        other => panic!("{context}: expected inconclusive ({reason:?}), got {other:?}"),
    }
}

/// A mismatch whose certified bracket holds the true distance `gap`.
fn assert_mismatch_holding(verdict: &UseVerdict, gap: f64, context: &str) {
    let UseVerdict::Mismatch { witness, .. } = verdict else {
        panic!("{context}: expected a mismatch, got {verdict:?}");
    };
    assert!(
        witness.lower > witness.tolerance
            && witness.lower <= gap * (1.0 + 1e-12)
            && gap * (1.0 - 1e-12) <= witness.upper,
        "{context}: {witness:?}"
    );
}

/// The quadratic profile `(0, 0), (0, 4), (4, 4), (4, 4), (5, 4)` over the
/// U knots `0, 0, 0, a, 2a, 1, 1, 1`, extruded along Z from 0 to 1. At
/// `u = a/2` it holds (0.5, 3, z) with tangent (2, 4), whatever `a`.
fn close_knot_band(a: f64) -> NurbsSurface {
    let profile = [(0.0, 0.0), (0.0, 4.0), (4.0, 4.0), (4.0, 4.0), (5.0, 4.0)];
    NurbsSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, a, 2.0 * a, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        profile
            .iter()
            .map(|&(x, y)| vec![Point3::new(x, y, 0.0), Point3::new(x, y, 1.0)])
            .collect(),
        vec![vec![1.0; 2]; 5],
    )
    .unwrap()
}

/// A vertical line through `foot + n·gap`, from `z = 0.2` to `z = 0.8`.
fn vertical_edge(topo: &mut Topology, foot: Point3, n: Vec3, gap: f64) -> EdgeId {
    let base = foot + n * gap;
    line_edge(
        topo,
        Point3::new(base.x(), base.y(), 0.2),
        Point3::new(base.x(), base.y(), 0.8),
    )
}

/// Two distinct interior knots closer than the Bézier decomposition's knot
/// comparison resolves (`2⁻⁵⁰` and `2⁻⁴⁹`, 8.9e-16 apart) are read there as
/// one double knot: the span between them goes missing and the first span's
/// extracted net is not its Bézier net. The original surface holds
/// (0.5, 3, z) at `u = 2⁻⁵¹` (the profile's tangent there is (2, 4)), so a
/// vertical edge 1e-7 − 1e-14 from it, on either side, lies within
/// tolerance and must never be reported off the carrier.
#[test]
fn knots_closer_than_the_decomposition_resolves_never_report_a_mismatch() {
    let n = Vec3::new(2.0, -1.0, 0.0) * (1.0 / 5.0_f64.sqrt());
    let a = 2.0_f64.powi(-50);
    let surface = close_knot_band(a);
    let foot = surface.evaluate(0.5 * a, 0.0);
    assert!(near(foot, Point3::new(0.5, 3.0, 0.0)), "{foot:?}");
    let carrier = FaceSurface::Nurbs(surface);
    for side in [1.0, -1.0] {
        let mut topo = Topology::new();
        let edge = vertical_edge(&mut topo, foot, n * side, 1e-7 - 1e-14);
        let verdict = check_edge_on_surface(&topo, edge, &carrier, Options::default());
        assert_inconclusive(
            &verdict,
            Some("knot_spacing_below_decomposition_resolution"),
            &format!("side {side}"),
        );
    }

    // Control: the same band with its knots resolved (a = 0.25) is decided
    // either side of the tolerance, on both sides of the profile.
    let surface = close_knot_band(0.25);
    let foot = surface.evaluate(0.125, 0.0);
    assert!(near(foot, Point3::new(0.5, 3.0, 0.0)), "{foot:?}");
    let carrier = FaceSurface::Nurbs(surface);
    for side in [1.0, -1.0] {
        for gap in [5e-8, 2e-7] {
            let mut topo = Topology::new();
            let edge = vertical_edge(&mut topo, foot, n * side, gap);
            let verdict = check_edge_on_surface(&topo, edge, &carrier, Options::default());
            let context = format!("resolved knots, side {side}, gap {gap}");
            if gap < 1e-7 {
                assert!(
                    matches!(verdict, UseVerdict::NoMismatchAtSamples { max_upper, .. } if max_upper <= 1e-7),
                    "{context}: {verdict:?}"
                );
            } else {
                assert_mismatch_holding(&verdict, gap, &context);
            }
        }
    }
}

/// Weights of the smallest subnormal (`f64::from_bits(1)`) on the plane
/// patch `x = 0.25`: forming `w·x` underflows to zero, so homogeneous
/// arithmetic would put the patch at `x = 0`. An interior edge
/// 1e-7 − 1e-14 off the plane must never be reported off it.
#[test]
fn subnormal_weights_never_collapse_the_carrier_into_a_mismatch() {
    let w = f64::from_bits(1);
    let plane_patch = |w: f64| {
        NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![Point3::new(0.25, 0.0, 0.0), Point3::new(0.25, 0.0, 1.0)],
                vec![Point3::new(0.25, 1.0, 0.0), Point3::new(0.25, 1.0, 1.0)],
            ],
            vec![vec![w; 2]; 2],
        )
        .unwrap()
    };
    let carrier = FaceSurface::Nurbs(plane_patch(w));
    let edge_at = |topo: &mut Topology, x: f64| {
        line_edge(topo, Point3::new(x, 0.25, 0.25), Point3::new(x, 0.75, 0.75))
    };
    let mut topo = Topology::new();
    let edge = edge_at(&mut topo, 0.25 + (1e-7 - 1e-14));
    let verdict = check_edge_on_surface(&topo, edge, &carrier, Options::default());
    // The rounding allowance (about 1e-13 here) is wider than the 1e-14
    // margin, so this edge is undecided, never off.
    assert_inconclusive(&verdict, None, "subnormal weights");

    // Controls: the weights are rescaled exactly, so the patch stays at
    // x = 0.25. An edge on it passes and one 1e-3 off is certified off.
    let on = edge_at(&mut topo, 0.25);
    let off = edge_at(&mut topo, 0.251);
    let verdict = check_edge_on_surface(&topo, on, &carrier, Options::default());
    assert!(
        matches!(verdict, UseVerdict::NoMismatchAtSamples { max_upper, .. } if max_upper <= 1e-7),
        "{verdict:?}"
    );
    let verdict = check_edge_on_surface(&topo, off, &carrier, Options::default());
    assert_mismatch_holding(&verdict, 0.251 - 0.25, "subnormal weights, 1e-3 off");
}

/// Carriers whose closed-form distance overflows when formed naively: a
/// sphere and a cylinder of radius 2⁶⁰⁰ about the origin, and an edge on
/// each. `|p|² = 2¹²⁰⁰` is not finite, so an unscaled norm reads an
/// infinite distance; the edge must never be reported off its carrier.
#[test]
fn closed_form_overflow_never_reports_a_mismatch() {
    let r = 2.0_f64.powi(600);
    let sphere = FaceSurface::Sphere(SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), r).unwrap());
    let cylinder = FaceSurface::Cylinder(
        CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), r).unwrap(),
    );
    let mut topo = Topology::new();
    let on_sphere = line_edge(
        &mut topo,
        Point3::new(r, 0.0, 0.0),
        Point3::new(r, 1.0, 0.0),
    );
    let on_cylinder = line_edge(
        &mut topo,
        Point3::new(r, 0.0, 0.0),
        Point3::new(r, 0.0, 1.0),
    );
    for (edge, carrier) in [(on_sphere, &sphere), (on_cylinder, &cylinder)] {
        let verdict = check_edge_on_surface(&topo, edge, carrier, Options::default());
        // Scaled lengths read the distance as about 0, but the rounding
        // allowance at 2⁶⁰⁰ dwarfs the tolerance: undecided, never off.
        assert_inconclusive(
            &verdict,
            Some("rounding_exceeds_tolerance"),
            carrier.type_tag(),
        );
    }

    // Control: at twice the radius the edge is certified off by r.
    let off_sphere = line_edge(
        &mut topo,
        Point3::new(2.0 * r, 0.0, 0.0),
        Point3::new(2.0 * r, 0.0, 1.0),
    );
    for carrier in [&sphere, &cylinder] {
        let verdict = check_edge_on_surface(&topo, off_sphere, carrier, Options::default());
        let UseVerdict::Mismatch { witness, .. } = verdict else {
            panic!(
                "{}: expected a mismatch, got {verdict:?}",
                carrier.type_tag()
            );
        };
        assert!(
            witness.lower.is_finite() && witness.lower <= r && r <= witness.upper,
            "{}: {witness:?}",
            carrier.type_tag()
        );
    }
}
