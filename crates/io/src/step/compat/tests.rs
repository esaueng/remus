#![allow(clippy::unwrap_used, clippy::expect_used, clippy::float_cmp)]

use std::f64::consts::{FRAC_PI_2, TAU};

use proptest::prelude::*;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::surfaces::CylindricalSurface;
use remus_math::traits::ParametricCurve;
use remus_math::vec::{Point3, Vec3};

use super::certify::{MAX_SPANS, breaks_of};
use super::record::{ImportedEdge, SectionRecord, decode, encode, recover};
use super::*;

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);
const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// A run along x through `(-50, 0, 0)` and a branch along z through the
/// origin: the math crate's tee.
fn tee(run: f64, branch: f64) -> (CylindricalSurface, CylindricalSurface) {
    (
        CylindricalSurface::new(Point3::new(-50.0, 0.0, 0.0), X, run).unwrap(),
        CylindricalSurface::new(ORIGIN, Z, branch).unwrap(),
    )
}

const fn request(tolerance: f64) -> CompatibilityRequest {
    CompatibilityRequest {
        tolerance,
        max_spans: 4096,
    }
}

fn distance_to_axis(p: Point3, cylinder: &CylindricalSurface) -> f64 {
    let d = p - cylinder.origin();
    let axis = cylinder.axis();
    (d - axis * d.dot(axis)).length()
}

/// Cross-check a certificate by dense sampling (never used to certify):
/// the spline stays within the certified bound of the qualified section
/// and of both cylinders, and the bound is within the tolerance. Returns
/// the largest sampled deviation.
fn cross_check(
    approximation: &Approximation,
    run: &CylindricalSurface,
    branch: &CylindricalSurface,
) -> f64 {
    let spline = &approximation.spline;
    let certificate = spline.certificate;
    assert!(
        certificate.total <= certificate.tolerance,
        "{certificate:?}"
    );
    let slack = approximation.carrier.point_error;
    let mut worst = 0.0_f64;
    let mut check = |t: f64| {
        let p = spline.curve.evaluate(t);
        let exact = approximation.section.evaluate(t);
        let error = (p - exact).length();
        worst = worst.max(error);
        assert!(
            error <= certificate.total + slack,
            "t={t} error={error} {certificate:?}"
        );
        for cylinder in [run, branch] {
            let residual = (distance_to_axis(p, cylinder) - cylinder.radius()).abs();
            assert!(
                residual <= certificate.total + slack,
                "t={t} residual={residual}"
            );
        }
    };
    for pair in spline.breaks.windows(2) {
        for i in 0..=16 {
            check(pair[0] + (pair[1] - pair[0]) * f64::from(i) / 16.0);
        }
    }
    let (start, end) = (spline.breaks[0], spline.breaks[spline.breaks.len() - 1]);
    for i in 0..=4096 {
        check(start + (end - start) * f64::from(i) / 4096.0);
    }
    worst
}

#[test]
fn a_smaller_branch_upper_loop_closes_and_certifies() {
    let (run, branch) = tee(15.0, 12.0);
    let approximation =
        approximate_section(&run, &branch, Side::Positive, None, &request(1e-6)).unwrap();
    let spline = &approximation.spline;
    assert_eq!(spline.breaks[0], 0.0);
    assert_eq!(spline.breaks[spline.breaks.len() - 1], TAU);
    assert!(spline.closed);
    let points = spline.curve.control_points();
    assert_eq!(points[0], points[points.len() - 1]);
    assert!((points[0] - Point3::new(12.0, 0.0, 15.0)).length() < 1e-12);
    cross_check(&approximation, &run, &branch);
}

#[test]
fn the_lower_loop_needs_an_explicit_trim() {
    let (run, branch) = tee(15.0, 12.0);
    assert_eq!(
        approximate_section(&run, &branch, Side::Negative, None, &request(1e-6)).unwrap_err(),
        Refusal::MissingTrim
    );
    let approximation = approximate_section(
        &run,
        &branch,
        Side::Negative,
        Some((0.0, TAU)),
        &request(1e-6),
    )
    .unwrap();
    let start = approximation.spline.curve.evaluate(0.0);
    assert!((start - Point3::new(12.0, 0.0, -15.0)).length() < 1e-12);
    cross_check(&approximation, &run, &branch);
}

/// A smaller run's front halves cross the seam (`[-π/2, π/2]`) on both
/// sides, and an arbitrary seam-crossing arc certifies too.
#[test]
fn seam_crossing_trims_certify_on_both_signed_sides() {
    let (run, branch) = tee(12.0, 15.0);
    for side in [Side::Positive, Side::Negative] {
        let approximation = approximate_section(&run, &branch, side, None, &request(1e-7)).unwrap();
        assert_eq!(approximation.spline.breaks[0], -FRAC_PI_2);
        assert!(!approximation.spline.closed);
        cross_check(&approximation, &run, &branch);
        // The side displaces the loop along the smaller (run) axis: at
        // t = 0 the point is c + r L + σ R S = (σ 15, 0, 12).
        let p = approximation.spline.curve.evaluate(0.0);
        assert!(
            (p - Point3::new(side.sign() * 15.0, 0.0, 12.0)).length() < 1e-9,
            "{p:?}"
        );

        let arc =
            approximate_section(&run, &branch, side, Some((-2.5, 0.75)), &request(1e-7)).unwrap();
        cross_check(&arc, &run, &branch);
    }
}

#[test]
fn rotated_translated_supports_certify_for_both_branch_directions() {
    let center = Point3::new(11.0, -7.0, 9.0);
    let a = Vec3::new(1.0, 2.0, 2.0).normalize().unwrap();
    let b = Vec3::new(2.0, 1.0, -2.0).normalize().unwrap();
    let mut certified = 0;
    for (r, s) in [(15.0, 12.0), (12.0, 15.0)] {
        let run = CylindricalSurface::with_ref_dir(center - a * 24.0, a, r, Z).unwrap();
        for direction in [b, -b] {
            let branch =
                CylindricalSurface::with_ref_dir(center + b * 15.0, direction, s, Y).unwrap();
            for side in [Side::Positive, Side::Negative] {
                let trim = Some((-1.0, 2.0));
                match approximate_section(&run, &branch, side, trim, &request(1e-6)) {
                    Ok(approximation) => {
                        cross_check(&approximation, &run, &branch);
                        certified += 1;
                    }
                    // Rotated unit axes need not be exactly orthogonal in
                    // f64; the math crate then declines the pair.
                    Err(refusal) => assert_eq!(refusal, Refusal::Unqualified),
                }
            }
        }
    }
    assert!(certified > 0, "no rotated pair qualified");
}

/// Near-equal radii pinch the section; the certificate still covers the
/// pinch with more spans, until the budget or the math crate declines.
#[test]
fn near_equal_radii_certify_with_more_spans_or_refuse() {
    let mut spans = Vec::new();
    for relative in [1e-1, 1e-3, 1e-6, 1e-9] {
        // A smaller branch: its upper loop is the full period, through both
        // pinch points.
        let (run, branch) = tee(12.0 * (1.0 + relative), 12.0);
        let approximation =
            approximate_section(&run, &branch, Side::Positive, None, &request(1e-6)).unwrap();
        let worst = cross_check(&approximation, &run, &branch);
        // Sample densely across one pinch, where the curve turns fastest.
        let spline = &approximation.spline;
        let gap = approximation.carrier.gap / 12.0;
        for i in -2000..=2000 {
            let t = FRAC_PI_2 + gap.min(1.0) * f64::from(i) / 2000.0;
            let (start, end) = (spline.breaks[0], spline.breaks[spline.breaks.len() - 1]);
            if !(start..=end).contains(&t) {
                continue;
            }
            let error = (spline.curve.evaluate(t) - approximation.section.evaluate(t)).length();
            assert!(
                error <= spline.certificate.total + 1e-12,
                "{relative} {t} {error}"
            );
        }
        assert!(worst <= spline.certificate.total + 1e-12);
        spans.push(spline.certificate.spans);
    }
    assert!(spans.windows(2).all(|pair| pair[0] <= pair[1]), "{spans:?}");

    // One ulp apart the gap is still resolved: the pinch needs many more
    // spans, but the certificate still covers it.
    let (run, branch) = tee(12.0, 12.0_f64.next_up());
    let approximation =
        approximate_section(&run, &branch, Side::Positive, None, &request(1e-6)).unwrap();
    cross_check(&approximation, &run, &branch);
    assert!(approximation.spline.certificate.spans > spans[0]);
    // A close pair that does qualify, under a budget it cannot meet.
    let (run, branch) = tee(12.0, 12.0 * (1.0 + 1e-9));
    let tight = CompatibilityRequest {
        tolerance: 1e-9,
        max_spans: 16,
    };
    assert_eq!(
        approximate_section(&run, &branch, Side::Positive, None, &tight).unwrap_err(),
        Refusal::BudgetExceeded
    );
}

#[test]
fn equal_radii_keep_the_exact_conic() {
    let (run, branch) = tee(12.0, 12.0);
    assert_eq!(
        approximate_section(&run, &branch, Side::Positive, None, &request(1e-6)).unwrap_err(),
        Refusal::ExactConicAvailable
    );
}

#[test]
fn pairs_the_math_crate_does_not_qualify_are_refused() {
    let run = CylindricalSurface::new(ORIGIN, X, 15.0).unwrap();
    // Skew axes, and axes that are not perpendicular.
    let skew = CylindricalSurface::new(Point3::new(0.0, 1.0, 0.0), Z, 12.0).unwrap();
    let oblique = CylindricalSurface::new(ORIGIN, Vec3::new(1.0, 0.0, 1.0), 12.0).unwrap();
    for branch in [skew, oblique] {
        assert_eq!(
            approximate_section(
                &run,
                &branch,
                Side::Positive,
                Some((0.0, 1.0)),
                &request(1e-6)
            )
            .unwrap_err(),
            Refusal::Unqualified
        );
    }
}

#[test]
fn invalid_tolerances_budgets_and_trims_are_refused() {
    let (run, branch) = tee(15.0, 12.0);
    let attempt = |tolerance: f64, max_spans: usize, trim: Option<(f64, f64)>| {
        let request = CompatibilityRequest {
            tolerance,
            max_spans,
        };
        approximate_section(&run, &branch, Side::Positive, trim, &request).unwrap_err()
    };
    for tolerance in [0.0, -0.0, -1e-6, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(attempt(tolerance, 64, None), Refusal::InvalidTolerance);
    }
    // Below what rounding alone guarantees at this scale.
    assert_eq!(
        attempt(1e-14, 64, None),
        Refusal::ToleranceBelowRoundingFloor
    );
    assert_eq!(attempt(1e-6, 0, None), Refusal::InvalidBudget);
    assert_eq!(attempt(1e-6, MAX_SPANS + 1, None), Refusal::InvalidBudget);
    assert_eq!(attempt(1e-9, 8, None), Refusal::BudgetExceeded);
    for trim in [
        (1.0, 1.0),
        (1.0, 0.5),
        (f64::NAN, 1.0),
        (0.0, f64::INFINITY),
        (0.0, TAU + 1e-9),
        (-20.0, -19.0),
    ] {
        assert_eq!(
            attempt(1e-6, 64, Some(trim)),
            Refusal::InvalidTrim,
            "{trim:?}"
        );
    }
}

#[test]
fn the_spline_entity_discloses_the_approximation_and_reads_back_exactly() {
    let (run, branch) = tee(12.0, 15.0);
    let approximation =
        approximate_section(&run, &branch, Side::Positive, None, &request(1e-6)).unwrap();
    let (text, id) = certify::step_instances(&approximation.spline, 100);
    let last = text.lines().last().unwrap();
    assert!(last.starts_with(&format!(
        "#{id} = B_SPLINE_CURVE_WITH_KNOTS('Remus approximate"
    )));
    assert!(last.contains(&format_real(approximation.spline.certificate.total)));
    let read = parse_spline(&text);
    assert_eq!(read.knots(), approximation.spline.curve.knots());
    assert_eq!(
        read.control_points(),
        approximation.spline.curve.control_points()
    );
    assert_eq!(breaks_of(&read).unwrap(), approximation.spline.breaks);
}

/// A minimal stand-in for a generic reader: the control points and knots
/// of the instances [`certify::step_instances`] wrote.
fn parse_spline(text: &str) -> NurbsCurve {
    let numbers = |list: &str| -> Vec<f64> {
        list.split(',')
            .map(|word| word.trim().parse::<f64>().unwrap())
            .collect()
    };
    let mut points = Vec::new();
    let mut knots = Vec::new();
    for line in text.lines() {
        if let Some(rest) = line.split("CARTESIAN_POINT('', (").nth(1) {
            let p = numbers(rest.trim_end_matches("));"));
            points.push(Point3::new(p[0], p[1], p[2]));
        } else if line.contains("B_SPLINE_CURVE_WITH_KNOTS") {
            let lists: Vec<&str> = line
                .split('(')
                .filter_map(|part| part.split(')').next())
                .collect();
            let multiplicities: Vec<usize> = lists[lists.len() - 2]
                .split(',')
                .map(|word| word.trim().parse().unwrap())
                .collect();
            let values = numbers(lists[lists.len() - 1]);
            for (value, count) in values.iter().zip(multiplicities) {
                knots.extend(std::iter::repeat_n(*value, count));
            }
        }
    }
    let weights = vec![1.0; points.len()];
    NurbsCurve::new(3, knots, points, weights).unwrap()
}

/// Everything a writer would emit for one edge, and the edge a reader
/// would import from it.
struct Exported {
    run: CylindricalSurface,
    branch: CylindricalSurface,
    payload: String,
    curve: NurbsCurve,
    tolerance: f64,
}

fn export(run_radius: f64, branch_radius: f64, side: Side, trim: Option<(f64, f64)>) -> Exported {
    let (run, branch) = tee(run_radius, branch_radius);
    let approximation = approximate_section(&run, &branch, side, trim, &request(1e-6)).unwrap();
    let record = SectionRecord::issue(
        &approximation.carrier,
        &approximation.spline,
        (&run, &branch),
        (true, false, true),
        1.0,
    );
    let (text, _) = certify::step_instances(&approximation.spline, 1);
    Exported {
        payload: encode(&record),
        curve: parse_spline(&text),
        run,
        branch,
        tolerance: 1e-6,
    }
}

impl Exported {
    fn edge(&self) -> ImportedEdge<'_> {
        ImportedEdge {
            run: &self.run,
            branch: &self.branch,
            run_sense: true,
            branch_sense: false,
            edge_sense: true,
            curve: &self.curve,
            length_scale_to_mm: 1.0,
        }
    }
}

#[test]
fn records_recover_the_exact_section_on_both_sides_and_across_the_seam() {
    for (run, branch, side, trim) in [
        (15.0, 12.0, Side::Positive, None),
        (15.0, 12.0, Side::Negative, Some((0.0, TAU))),
        (12.0, 15.0, Side::Positive, None),
        (12.0, 15.0, Side::Negative, None),
        (12.0, 15.0, Side::Negative, Some((-2.5, 0.75))),
        (12.0, 12.0 * (1.0 + 1e-6), Side::Positive, None),
    ] {
        let exported = export(run, branch, side, trim);
        let recovered = recover(&exported.payload, &exported.edge()).unwrap();
        assert_eq!(recovered.side, side);
        assert!(recovered.edge_sense);
        assert!(recovered.deviation <= exported.tolerance);
        let (start, end) = recovered.trim;
        for i in 0..=64 {
            let t = start + (end - start) * f64::from(i) / 64.0;
            let error = (exported.curve.evaluate(t) - recovered.section.evaluate(t)).length();
            assert!(error <= recovered.deviation + 1e-12);
        }
    }
}

/// Every way a record or its edge can disagree is refused, never
/// recovered.
#[test]
fn tampered_records_and_edges_are_refused() {
    let exported = export(12.0, 15.0, Side::Positive, None);
    let record = decode(&exported.payload).unwrap();
    let tampered = |change: &dyn Fn(&mut SectionRecord)| {
        let mut copy = record.clone();
        change(&mut copy);
        recover(&encode(&copy), &exported.edge()).unwrap_err()
    };

    assert_eq!(
        tampered(&|r| r.length_scale_to_mm = 25.4),
        Refusal::UnitMismatch
    );
    assert_eq!(tampered(&|r| r.run_sense = false), Refusal::SupportMismatch);
    assert_eq!(
        tampered(&|r| r.edge_sense = false),
        Refusal::SupportMismatch
    );
    assert_eq!(tampered(&|r| r.run.radius = 12.5), Refusal::SupportMismatch);
    assert_eq!(
        tampered(&|r| r.branch.origin = Point3::new(0.0, 1e-9, 0.0)),
        Refusal::SupportMismatch
    );
    assert_eq!(
        tampered(&|r| r.branch.axis = Vec3::new(0.0, 1e-9, 1.0)),
        Refusal::SupportMismatch
    );
    assert_eq!(
        tampered(&|r| r.center = Point3::new(0.0, 0.0, 1e-6)),
        Refusal::RecordMismatch
    );
    assert_eq!(tampered(&|r| r.small = -r.small), Refusal::RecordMismatch);
    assert_eq!(tampered(&|r| r.radius = 11.0), Refusal::RecordMismatch);
    // The other side rederives a carrier the spline does not follow.
    assert_eq!(
        tampered(&|r| r.side = Side::Negative),
        Refusal::SplineMismatch
    );
    assert_eq!(tampered(&|r| r.spans += 1), Refusal::SplineMismatch);
    assert_eq!(tampered(&|r| r.trim.0 = -1.5), Refusal::SplineMismatch);
    // A tolerance below the recorded bound is not a well-formed record.
    assert_eq!(tampered(&|r| r.tolerance = 1e-9), Refusal::MalformedRecord);
    assert_eq!(tampered(&|r| r.bound /= 4.0), Refusal::BoundUnderstated);

    // A record on the wrong file: unit, swapped faces, senses.
    let edge = exported.edge();
    for (wrong, refusal) in [
        (
            ImportedEdge {
                length_scale_to_mm: 25.4,
                ..edge
            },
            Refusal::UnitMismatch,
        ),
        (
            ImportedEdge {
                run: edge.branch,
                branch: edge.run,
                ..edge
            },
            Refusal::SupportMismatch,
        ),
        (
            ImportedEdge {
                branch_sense: true,
                ..edge
            },
            Refusal::SupportMismatch,
        ),
    ] {
        assert_eq!(recover(&exported.payload, &wrong).unwrap_err(), refusal);
    }

    // An edited spline: one control point moved past the tolerance, a
    // knot moved, a weight changed.
    let curve = &exported.curve;
    let mut points = curve.control_points().to_vec();
    points[3] = points[3] + Vec3::new(0.0, 0.0, 1e-5);
    let mut knots = curve.knots().to_vec();
    knots[6] += 1e-3;
    knots[7] += 1e-3;
    let mut weights = curve.weights().to_vec();
    weights[2] = 2.0;
    for edited in [
        NurbsCurve::new(3, curve.knots().to_vec(), points, curve.weights().to_vec()).unwrap(),
        NurbsCurve::new(
            3,
            knots,
            curve.control_points().to_vec(),
            curve.weights().to_vec(),
        )
        .unwrap(),
        NurbsCurve::new(
            3,
            curve.knots().to_vec(),
            curve.control_points().to_vec(),
            weights,
        )
        .unwrap(),
    ] {
        let edge = ImportedEdge {
            curve: &edited,
            ..exported.edge()
        };
        assert_eq!(
            recover(&exported.payload, &edge).unwrap_err(),
            Refusal::SplineMismatch
        );
    }

    // A support the math crate no longer qualifies.
    let skew = CylindricalSurface::new(Point3::new(0.0, 1.0, 0.0), Z, 15.0).unwrap();
    let mut moved = record.clone();
    moved.branch = record::Support::of(&skew);
    let edge = ImportedEdge {
        branch: &skew,
        ..exported.edge()
    };
    assert_eq!(
        recover(&encode(&moved), &edge).unwrap_err(),
        Refusal::Unqualified
    );
}

#[test]
fn record_payloads_round_trip_and_malformed_ones_are_refused() {
    let exported = export(15.0, 12.0, Side::Negative, Some((0.0, TAU)));
    let record = decode(&exported.payload).unwrap();
    assert!(decode(&encode(&record)).unwrap().same_bits(&record));
    assert_ne!(
        record::PROPERTY_NAME,
        crate::step::generator_record::PROPERTY_NAME
    );
    assert_eq!(encode(&record), exported.payload);

    let good = exported.payload;
    let words: Vec<&str> = good.split(' ').collect();
    let with = |at: usize, word: &str| {
        let mut words = words.clone();
        words[at] = word;
        words.join(" ")
    };
    let hex = |value: f64| format!("{:016x}", value.to_bits());
    for bad in [
        String::new(),
        "v1".to_string(),
        good.replacen("v1", "v2", 1),
        good.replacen("v1 ", "v1  ", 1),
        format!(" {good}"),
        format!("{good} "),
        good.to_uppercase(),
        good[..good.len() - 1].to_string(),
        format!("{good} {}", hex(1.0)),
        words[..words.len() - 1].join(" "),
        // Unit, side, radii order, a NaN centre, a sense, the trim, the
        // tolerance below the bound, a fractional or zero span count.
        with(1, &hex(0.0)),
        with(2, &hex(0.5)),
        with(3, &hex(15.0)),
        with(5, "7ff8000000000000"),
        with(29, &hex(0.0)),
        with(31, &hex(-1.0)),
        with(33, &hex(record.bound * 1e-3)),
        with(35, &hex(1.5)),
        with(35, &hex(0.0)),
    ] {
        assert!(decode(&bad).is_none(), "{bad:?}");
    }
}

proptest! {
    /// The reader accepts only the writer's own spelling of a record.
    #[test]
    fn edited_payloads_read_only_when_canonical(
        at in any::<prop::sample::Index>(),
        edit in 0u8..3,
        character in prop::char::range(' ', '~'),
    ) {
        let mut text = export(15.0, 12.0, Side::Positive, None).payload;
        let at = at.index(text.len() + 1);
        match edit {
            0 => text.insert(at, character),
            1 if at < text.len() => {
                text.remove(at);
            }
            _ if at < text.len() => text.replace_range(at..=at, &character.to_string()),
            _ => text.push(character),
        }
        if let Some(read) = decode(&text) {
            prop_assert_eq!(encode(&read), text);
        }
    }
}

#[test]
fn the_certificate_bounds_the_parts_that_subdivision_cannot_reduce() {
    let (run, branch) = tee(12.0, 15.0);
    let approximation =
        approximate_section(&run, &branch, Side::Positive, None, &request(1e-6)).unwrap();
    let certificate = approximation.spline.certificate;
    assert!(certificate.approximation <= 0.5e-6);
    assert!(certificate.carrier > 0.0 && certificate.carrier < 1e-11);
    assert!(certificate.rounding > 0.0 && certificate.rounding < 1e-11);
    assert_eq!(certificate.serialization, 0.0);
    let sum = certificate.approximation
        + certificate.rounding
        + certificate.carrier
        + certificate.serialization;
    assert!(certificate.total >= sum);
    // Halving the tolerance never needs fewer spans.
    let finer = approximate_section(&run, &branch, Side::Positive, None, &request(0.5e-6))
        .unwrap()
        .spline
        .certificate;
    assert!(finer.spans >= certificate.spans);
}
