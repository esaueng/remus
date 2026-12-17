#![allow(clippy::unwrap_used, clippy::expect_used, clippy::float_cmp)]

use std::f64::consts::{FRAC_PI_2, PI, SQRT_2, TAU};

use proptest::prelude::*;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::surfaces::CylindricalSurface;
use remus_math::traits::ParametricCurve;
use remus_math::vec::{Point3, Vec3};

use super::certify::{MAX_SPANS, breaks_of};
use super::interval::{exponent, pow2};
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

/// Both axes through the origin: a run along x and a branch along z.
fn crossing_at_zero(run: f64, branch: f64) -> (CylindricalSurface, CylindricalSurface) {
    (
        CylindricalSurface::new(ORIGIN, X, run).unwrap(),
        CylindricalSurface::new(ORIGIN, Z, branch).unwrap(),
    )
}

const fn request(tolerance: f64) -> CompatibilityRequest {
    CompatibilityRequest {
        tolerance,
        max_spans: 4096,
        unit: LengthUnit::MILLIMETRE,
    }
}

fn scale3(p: Point3, s: f64) -> [f64; 3] {
    [p.x() * s, p.y() * s, p.z() * s]
}

fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn len3(a: [f64; 3]) -> f64 {
    dot3(a, a).sqrt()
}

fn unit3(v: Vec3) -> [f64; 3] {
    let v = [v.x(), v.y(), v.z()];
    let n = len3(v);
    [v[0] / n, v[1] / n, v[2] / n]
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// An independent oracle for the exact section, evaluated in normalized
/// units (the model divided by `2^e`, `e` the binary exponent of `R`) so
/// that no model-scale length is ever squared: `c + x L̂ + y (Ŝ × L̂) + z Ŝ`
/// with `x = r cos t`, `y = r sin t` and `z = σ sqrt((R − y)(R + y))`, the
/// larger cylinder's own equation rather than the carrier's `h`, with the
/// small factor formed without cancellation near a pinch as
/// `(R − r) + r cos² t / (1 ± sin t)`. Its axes
/// are normalized with libm and its crossing is the foot of the branch
/// origin on the run axis, all in plain `f64`; it is only accurate to a few
/// ulps of the normalized scale, which the checks allow for.
struct Oracle {
    down: f64,
    center: [f64; 3],
    large: [f64; 3],
    normal: [f64; 3],
    small: [f64; 3],
    r: f64,
    big: f64,
    sign: f64,
    slack: f64,
    cylinders: [([f64; 3], [f64; 3], f64); 2],
}

impl Oracle {
    fn new(run: &CylindricalSurface, branch: &CylindricalSurface, side: Side) -> Self {
        let big = run.radius().max(branch.radius());
        let down = pow2(-exponent(big));
        let (small, large) = if branch.radius() < run.radius() {
            (branch.axis(), run.axis())
        } else {
            (run.axis(), branch.axis())
        };
        let (small, large) = (unit3(small), unit3(large));
        let o = scale3(run.origin(), down);
        let a = unit3(run.axis());
        let along = dot3(sub3(scale3(branch.origin(), down), o), a);
        let center = [
            o[0] + a[0] * along,
            o[1] + a[1] * along,
            o[2] + a[2] * along,
        ];
        let scale = center
            .iter()
            .fold(big * down, |s, x| s.max(x.abs()))
            .max(1.0);
        let cylinder =
            |c: &CylindricalSurface| (scale3(c.origin(), down), unit3(c.axis()), c.radius() * down);
        Self {
            down,
            center,
            large,
            normal: cross3(small, large),
            small,
            r: run.radius().min(branch.radius()) * down,
            big: big * down,
            sign: side.sign(),
            slack: 64.0 * f64::EPSILON * scale,
            cylinders: [cylinder(run), cylinder(branch)],
        }
    }

    fn at(&self, t: f64) -> [f64; 3] {
        let (s, c) = t.sin_cos();
        let (x, y) = (self.r * c, self.r * s);
        let gap = self.big - self.r;
        let near = gap + self.r * c * (c / (1.0 + s.abs()));
        let far = self.big + self.r * s.abs();
        let z = self.sign * (near * far).sqrt();
        std::array::from_fn(|k| {
            self.center[k] + x * self.large[k] + y * self.normal[k] + z * self.small[k]
        })
    }

    /// The largest distance from `p` (normalized) to either cylinder.
    fn residual(&self, p: [f64; 3]) -> f64 {
        self.cylinders
            .iter()
            .map(|(o, a, radius)| {
                let d = sub3(p, *o);
                let along = dot3(d, *a);
                (len3(sub3(d, [a[0] * along, a[1] * along, a[2] * along])) - radius).abs()
            })
            .fold(0.0, f64::max)
    }

    /// The spline with its control points in normalized units.
    fn normalize(&self, curve: &NurbsCurve) -> NurbsCurve {
        let points = curve
            .control_points()
            .iter()
            .map(|p| {
                let q = scale3(*p, self.down);
                Point3::new(q[0], q[1], q[2])
            })
            .collect();
        NurbsCurve::new(3, curve.knots().to_vec(), points, curve.weights().to_vec()).unwrap()
    }

    /// The sampled distance of a model-unit spline from the exact section
    /// at `t`, in normalized units.
    fn error(&self, normalized: &NurbsCurve, t: f64) -> f64 {
        let p = normalized.evaluate(t);
        len3(sub3([p.x(), p.y(), p.z()], self.at(t)))
    }
}

/// Cross-check a certificate by dense sampling against the independent
/// oracle (never used to certify): the spline stays within the certified
/// bound of the exact section and of both cylinders, and the bound is
/// within the tolerance. Returns the largest sampled deviation and the
/// bound, both in normalized units.
fn cross_check(
    approximation: &Approximation,
    run: &CylindricalSurface,
    branch: &CylindricalSurface,
) -> (f64, f64) {
    let spline = &approximation.spline;
    let certificate = spline.certificate;
    assert!(
        certificate.total <= certificate.tolerance,
        "{certificate:?}"
    );
    let oracle = Oracle::new(run, branch, approximation.carrier.side);
    let normalized = oracle.normalize(&spline.curve);
    let total = certificate.total * oracle.down;
    let mut worst = 0.0_f64;
    let mut check = |t: f64| {
        let error = oracle.error(&normalized, t);
        worst = worst.max(error);
        assert!(
            error <= total + oracle.slack,
            "t={t} error={error} total={total} {certificate:?}"
        );
        let p = normalized.evaluate(t);
        let residual = oracle.residual([p.x(), p.y(), p.z()]);
        assert!(
            residual <= total + oracle.slack,
            "t={t} residual={residual}"
        );
        // The qualified section handed out with the spline is the oracle's.
        let q = scale3(approximation.section.evaluate(t), oracle.down);
        assert!(len3(sub3(q, oracle.at(t))) <= oracle.slack, "t={t}");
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
    (worst, total)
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
        let (worst, total) = cross_check(&approximation, &run, &branch);
        // Sample densely across one pinch, where the curve turns fastest.
        let spline = &approximation.spline;
        let oracle = Oracle::new(&run, &branch, Side::Positive);
        let normalized = oracle.normalize(&spline.curve);
        let gap = (relative * 2.0).sqrt();
        for i in -2000..=2000 {
            let t = FRAC_PI_2 + gap.min(1.0) * f64::from(i) / 2000.0;
            let error = oracle.error(&normalized, t);
            assert!(error <= total + oracle.slack, "{relative} {t} {error}");
        }
        assert!(worst <= total + oracle.slack);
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
        unit: LengthUnit::MILLIMETRE,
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
fn invalid_tolerances_budgets_units_and_trims_are_refused() {
    let (run, branch) = tee(15.0, 12.0);
    let attempt = |tolerance: f64, max_spans: usize, trim: Option<(f64, f64)>| {
        let request = CompatibilityRequest {
            tolerance,
            max_spans,
            unit: LengthUnit::MILLIMETRE,
        };
        approximate_section(&run, &branch, Side::Positive, trim, &request).unwrap_err()
    };
    for tolerance in [0.0, -0.0, -1e-6, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(attempt(tolerance, 64, None), Refusal::InvalidTolerance);
    }
    // Below what rounding alone guarantees at this scale, and subnormal.
    for tolerance in [1e-14, f64::MIN_POSITIVE / 2.0, f64::from_bits(1)] {
        assert_eq!(
            attempt(tolerance, 64, None),
            Refusal::ToleranceBelowRoundingFloor
        );
    }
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
    for scale in [0.0, -25.4, f64::NAN, f64::INFINITY, f64::MIN_POSITIVE / 2.0] {
        assert_eq!(
            LengthUnit::from_scale_to_mm(scale).unwrap_err(),
            Refusal::InvalidUnit
        );
        let request = CompatibilityRequest {
            tolerance: 1e-6,
            max_spans: 64,
            unit: LengthUnit { scale_to_mm: scale },
        };
        assert_eq!(
            approximate_section(&run, &branch, Side::Positive, None, &request).unwrap_err(),
            Refusal::InvalidUnit
        );
    }
}

/// The disclosed number, parsed back from the entity name.
fn disclosed_bound(name: &str) -> f64 {
    name.split("within ")
        .nth(1)
        .and_then(|rest| rest.split(' ').next())
        .unwrap()
        .parse()
        .unwrap()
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
    let total = approximation.spline.certificate.total;
    let disclosed = disclosed_bound(last);
    assert!(disclosed >= total && disclosed <= total * 1.02, "{last}");
    assert!(
        last.contains(&format!("{disclosed:.2E} mm of the exact curve")),
        "{last}"
    );
    let read = parse_spline(&text);
    assert_eq!(read.knots(), approximation.spline.curve.knots());
    assert_eq!(
        read.control_points(),
        approximation.spline.curve.control_points()
    );
    assert_eq!(breaks_of(&read).unwrap(), approximation.spline.breaks);
}

/// OpenZCAD-style output scales the solids and the tolerance to the file's
/// unit: the same tee in inches discloses its bound in inches and says so.
#[test]
fn the_disclosure_names_the_file_unit() {
    let inches = CompatibilityRequest {
        tolerance: 1e-6 / 25.4,
        max_spans: 4096,
        unit: LengthUnit::INCH,
    };
    let (run, branch) = tee(12.0 / 25.4, 15.0 / 25.4);
    let approximation = approximate_section(&run, &branch, Side::Positive, None, &inches).unwrap();
    cross_check(&approximation, &run, &branch);
    let (text, _) = certify::step_instances(&approximation.spline, 1);
    let name = text.lines().last().unwrap();
    assert!(
        name.contains(" in (1 in = 25.4 mm) of the exact curve"),
        "{name}"
    );
    assert!(!name.contains(" mm of the exact curve"), "{name}");
    assert!(disclosed_bound(name) >= approximation.spline.certificate.total);

    let (run, branch) = tee(12.0, 15.0);
    let millimetres =
        approximate_section(&run, &branch, Side::Positive, None, &request(1e-6)).unwrap();
    let (text, _) = certify::step_instances(&millimetres.spline, 1);
    assert!(text.contains(" mm of the exact curve"));
    assert!(!text.contains(" in ("));

    // A unit with no conventional symbol is stated as file units.
    let odd = LengthUnit::from_scale_to_mm(2.0).unwrap();
    assert_eq!(odd.describe(), "file length units (1 unit = 2 mm)");
    assert_eq!(LengthUnit::INCH.symbol(), Some("in"));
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
    unit: LengthUnit,
}

fn export_pair(
    run: CylindricalSurface,
    branch: CylindricalSurface,
    side: Side,
    trim: Option<(f64, f64)>,
    request: &CompatibilityRequest,
) -> Exported {
    let approximation = approximate_section(&run, &branch, side, trim, request).unwrap();
    let record = SectionRecord::issue(
        &approximation.carrier,
        &approximation.spline,
        (&run, &branch),
        (true, false, true),
        [true, false],
    );
    let (text, _) = certify::step_instances(&approximation.spline, 1);
    Exported {
        payload: encode(&record),
        curve: parse_spline(&text),
        run,
        branch,
        tolerance: request.tolerance,
        unit: request.unit,
    }
}

fn export(run_radius: f64, branch_radius: f64, side: Side, trim: Option<(f64, f64)>) -> Exported {
    let (run, branch) = tee(run_radius, branch_radius);
    export_pair(run, branch, side, trim, &request(1e-6))
}

impl Exported {
    fn edge(&self) -> ImportedEdge<'_> {
        self.edge_with(&self.curve)
    }

    /// The edge carrying `curve`, with vertices at its own ends.
    fn edge_with<'a>(&'a self, curve: &'a NurbsCurve) -> ImportedEdge<'a> {
        let points = curve.control_points();
        ImportedEdge {
            run: &self.run,
            branch: &self.branch,
            run_sense: true,
            branch_sense: false,
            face_senses: [true, false],
            edge_sense: true,
            curve,
            start: points[0],
            end: points[points.len() - 1],
            length_scale_to_mm: self.unit.scale_to_mm(),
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
        let oracle = Oracle::new(&exported.run, &exported.branch, side);
        let normalized = oracle.normalize(&exported.curve);
        for i in 0..=64 {
            let t = start + (end - start) * f64::from(i) / 64.0;
            let error = oracle.error(&normalized, t);
            assert!(error <= recovered.deviation * oracle.down + oracle.slack);
            // The recovered section is the oracle's curve.
            let q = recovered.section.evaluate(t);
            let q = scale3(q, oracle.down);
            assert!(len3(sub3(q, oracle.at(t))) <= oracle.slack);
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
        tampered(&|r| r.face_senses.swap(0, 1)),
        Refusal::SupportMismatch
    );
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
    // Even a one-ulp axis change: the rebuild is reproducible only from
    // identical supports.
    assert_eq!(
        tampered(&|r| r.branch.axis = Vec3::new(0.0, 0.0, 1.0_f64.next_down())),
        Refusal::SupportMismatch
    );
    assert_eq!(
        tampered(&|r| r.center = Point3::new(0.0, 0.0, 1e-6)),
        Refusal::RecordMismatch
    );
    assert_eq!(
        tampered(&|r| r.center = Point3::new(0.0, 0.0, f64::MIN_POSITIVE)),
        Refusal::RecordMismatch
    );
    assert_eq!(tampered(&|r| r.small = -r.small), Refusal::RecordMismatch);
    assert_eq!(tampered(&|r| r.radius = 11.0), Refusal::RecordMismatch);
    // The other side rebuilds a spline the imported one does not follow.
    assert_eq!(
        tampered(&|r| r.side = Side::Negative),
        Refusal::SplineMismatch
    );
    assert_eq!(tampered(&|r| r.spans += 1), Refusal::SplineMismatch);
    assert_eq!(tampered(&|r| r.trim.0 = -1.5), Refusal::SplineMismatch);
    // A tolerance below the recorded bound is not a well-formed record.
    assert_eq!(tampered(&|r| r.tolerance = 1e-9), Refusal::MalformedRecord);
    assert_eq!(tampered(&|r| r.bound /= 4.0), Refusal::BoundMismatch);
    assert_eq!(
        tampered(&|r| r.bound = r.bound.next_up()),
        Refusal::BoundMismatch
    );
    // A smaller tolerance needs more spans than the record has.
    assert_eq!(
        tampered(&|r| {
            r.tolerance = r.bound;
            r.bound = r.bound.next_down();
        }),
        Refusal::SplineMismatch
    );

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
                length_scale_to_mm: 0.0,
                ..edge
            },
            Refusal::UnitMismatch,
        ),
        (
            ImportedEdge {
                length_scale_to_mm: f64::MIN_POSITIVE / 2.0,
                ..edge
            },
            Refusal::UnitMismatch,
        ),
        (
            ImportedEdge {
                end: Point3::new(f64::NAN, 0.0, 0.0),
                ..edge
            },
            Refusal::EndpointMismatch,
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

/// A record's own tolerance and bound never authorize a spline: a record
/// that names the wrong side, with its tolerance and bound inflated
/// together far past the distance between the sides, is refused, as are a
/// wrong-side spline and an unrelated spline under an inflated record.
#[test]
fn inflated_tolerances_never_authorize_a_wrong_or_unrelated_spline() {
    let inflate = |r: &mut SectionRecord| {
        r.tolerance = 1e3;
        r.bound = 1e3;
    };
    let exported = export(12.0, 15.0, Side::Positive, None);
    let mut wrong_side = decode(&exported.payload).unwrap();
    wrong_side.side = Side::Negative;
    inflate(&mut wrong_side);
    assert!(recover(&encode(&wrong_side), &exported.edge()).is_err());

    // The right side with only the tolerance and bound inflated: the
    // canonical spline for that tolerance has other knots.
    let mut loose = decode(&exported.payload).unwrap();
    inflate(&mut loose);
    assert_eq!(
        recover(&encode(&loose), &exported.edge()).unwrap_err(),
        Refusal::SplineMismatch
    );

    // The negative side's spline under the positive side's record,
    // inflated or not.
    let negative = export(12.0, 15.0, Side::Negative, None);
    let honest = decode(&exported.payload).unwrap();
    for record in [honest.clone(), {
        let mut r = honest.clone();
        inflate(&mut r);
        r
    }] {
        let edge = exported.edge_with(&negative.curve);
        assert!(recover(&encode(&record), &edge).is_err());
    }

    // An unrelated spline: another pair's section with the same structure.
    let unrelated = export(12.0, 16.0, Side::Positive, None);
    let edge = exported.edge_with(&unrelated.curve);
    for record in [honest.clone(), {
        let mut r = honest;
        inflate(&mut r);
        r
    }] {
        assert!(recover(&encode(&record), &edge).is_err());
    }
}

/// The imported control points must be the canonical ones within a budget
/// of a few ulps, independent of the tolerance: a drift a thousand times
/// smaller than the tolerance is refused, a one-ulp change is not.
#[test]
fn control_point_drift_beyond_rounding_is_refused() {
    let exported = export(12.0, 15.0, Side::Positive, None);
    let curve = &exported.curve;
    let moved = |delta: Vec3, at: usize| {
        let mut points = curve.control_points().to_vec();
        points[at] = points[at] + delta;
        NurbsCurve::new(3, curve.knots().to_vec(), points, curve.weights().to_vec()).unwrap()
    };
    // Also with the record's bound raised to its tolerance, which the
    // prototype let absorb the drift.
    let mut loose = decode(&exported.payload).unwrap();
    loose.bound = loose.tolerance;
    for at in [0, 3, curve.control_points().len() - 1] {
        let drifted = moved(Vec3::new(0.0, 0.0, 1e-3 * exported.tolerance), at);
        let edge = ImportedEdge {
            curve: &drifted,
            ..exported.edge()
        };
        for payload in [exported.payload.clone(), encode(&loose)] {
            assert_eq!(
                recover(&payload, &edge).unwrap_err(),
                Refusal::SplineMismatch,
                "{at}"
            );
        }
    }
    // One ulp on one coordinate of an interior control point is within
    // the rounding budget, and the deviation accounts for it.
    let mut points = curve.control_points().to_vec();
    points[3] = Point3::new(points[3].x().next_up(), points[3].y(), points[3].z());
    let ulp = NurbsCurve::new(3, curve.knots().to_vec(), points, curve.weights().to_vec()).unwrap();
    let edge = ImportedEdge {
        curve: &ulp,
        ..exported.edge()
    };
    let recovered = recover(&exported.payload, &edge).unwrap();
    let exact = recover(&exported.payload, &exported.edge()).unwrap();
    assert!(recovered.deviation > exact.deviation);
}

/// The edge's vertices must be the spline's ends in the edge's
/// orientation.
#[test]
fn endpoints_and_orientation_are_verified() {
    let exported = export(12.0, 15.0, Side::Negative, Some((-2.5, 0.75)));
    let edge = exported.edge();
    assert!(recover(&exported.payload, &edge).is_ok());
    let reversed = ImportedEdge {
        start: edge.end,
        end: edge.start,
        ..edge
    };
    assert_eq!(
        recover(&exported.payload, &reversed).unwrap_err(),
        Refusal::EndpointMismatch
    );
    let off = ImportedEdge {
        end: edge.end + Vec3::new(1e-9, 0.0, 0.0),
        ..edge
    };
    assert_eq!(
        recover(&exported.payload, &off).unwrap_err(),
        Refusal::EndpointMismatch
    );
    // Flipping the edge sense in both the record and the edge, without
    // reversing the vertices, is caught by the vertices.
    let mut record = decode(&exported.payload).unwrap();
    record.edge_sense = false;
    let flipped = ImportedEdge {
        edge_sense: false,
        ..edge
    };
    assert_eq!(
        recover(&encode(&record), &flipped).unwrap_err(),
        Refusal::EndpointMismatch
    );
    // A consistently reversed edge recovers.
    let reversed = ImportedEdge {
        start: edge.end,
        end: edge.start,
        edge_sense: false,
        ..edge
    };
    let recovered = recover(&encode(&record), &reversed).unwrap();
    assert!(!recovered.edge_sense);
}

/// Inches and millimetres: the record carries the file unit, and a
/// tampered or mismatched unit is refused.
#[test]
fn records_carry_the_file_unit_and_refuse_a_tampered_one() {
    let inches = CompatibilityRequest {
        tolerance: 1e-6 / 25.4,
        max_spans: 4096,
        unit: LengthUnit::INCH,
    };
    let (run, branch) = tee(12.0 / 25.4, 15.0 / 25.4);
    let exported = export_pair(run, branch, Side::Positive, None, &inches);
    let record = decode(&exported.payload).unwrap();
    assert_eq!(record.length_scale_to_mm, 25.4);
    assert!(recover(&exported.payload, &exported.edge()).is_ok());

    let as_mm = ImportedEdge {
        length_scale_to_mm: 1.0,
        ..exported.edge()
    };
    assert_eq!(
        recover(&exported.payload, &as_mm).unwrap_err(),
        Refusal::UnitMismatch
    );
    let mut tampered = record;
    tampered.length_scale_to_mm = 1.0;
    assert_eq!(
        recover(&encode(&tampered), &exported.edge()).unwrap_err(),
        Refusal::UnitMismatch
    );
    for scale in [0.0, -25.4, f64::MIN_POSITIVE / 2.0] {
        tampered.length_scale_to_mm = scale;
        assert_eq!(
            recover(&encode(&tampered), &exported.edge()).unwrap_err(),
            Refusal::MalformedRecord
        );
    }

    // The millimetre file refuses an inch reading the same way.
    let millimetres = export(12.0, 15.0, Side::Positive, None);
    assert_eq!(
        decode(&millimetres.payload).unwrap().length_scale_to_mm,
        1.0
    );
    let as_inches = ImportedEdge {
        length_scale_to_mm: 25.4,
        ..millimetres.edge()
    };
    assert_eq!(
        recover(&millimetres.payload, &as_inches).unwrap_err(),
        Refusal::UnitMismatch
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
    let subnormal = f64::MIN_POSITIVE / 4.0;
    for bad in [
        String::new(),
        "v2".to_string(),
        good.replacen("v2", "v1", 1),
        good.replacen("v2 ", "v2  ", 1),
        format!(" {good}"),
        format!("{good} "),
        good.to_uppercase(),
        good[..good.len() - 1].to_string(),
        format!("{good} {}", hex(1.0)),
        words[..words.len() - 1].join(" "),
        // An oversized payload is refused before it is split.
        format!("{good}{}", " 0".repeat(1 << 16)),
        // Unit, side, radii order, a NaN centre, a sense, the trim, the
        // tolerance below the bound, a fractional, zero or oversized span
        // count, and subnormal radius, tolerance, bound and unit.
        with(1, &hex(0.0)),
        with(2, &hex(0.5)),
        with(3, &hex(15.0)),
        with(5, "7ff8000000000000"),
        with(29, &hex(0.0)),
        with(31, &hex(-1.0)),
        with(33, &hex(record.bound * 1e-3)),
        with(35, &hex(1.5)),
        with(35, &hex(0.0)),
        with(35, &hex((MAX_SPANS + 1) as f64)),
        with(35, &hex(1e300)),
        with(36, &hex(0.0)),
        with(37, &hex(2.0)),
        with(1, &hex(subnormal)),
        with(3, &hex(subnormal)),
        with(33, &hex(subnormal)),
        with(34, &hex(subnormal)),
        with(14, &hex(subnormal)),
        with(34, &hex(f64::INFINITY)),
    ] {
        assert!(decode(&bad).is_none(), "{bad:.80}");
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
        // Only the edit varies. Build the certified source spline once.
        static PAYLOAD: std::sync::LazyLock<String> =
            std::sync::LazyLock::new(|| export(15.0, 12.0, Side::Positive, None).payload);
        let mut text = PAYLOAD.clone();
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
    assert!(certificate.enclosure > 0.0 && certificate.enclosure < 1e-12);
    assert!(certificate.serialization > 0.0 && certificate.serialization < 1e-14);
    let sum = certificate.approximation + certificate.enclosure + certificate.serialization;
    assert!(certificate.total >= certificate.approximation);
    assert!(certificate.total <= sum * (1.0 + 1e-12));
    // Halving the tolerance never needs fewer spans.
    let finer = approximate_section(&run, &branch, Side::Positive, None, &request(0.5e-6))
        .unwrap()
        .spline
        .certificate;
    assert!(finer.spans >= certificate.spans);
    // The construction uses no libm, so it reproduces bit for bit.
    let again = approximate_section(&run, &branch, Side::Positive, None, &request(1e-6)).unwrap();
    assert_eq!(again.spline.certificate, certificate);
    assert_eq!(
        again.spline.curve.control_points(),
        approximation.spline.curve.control_points()
    );
}

/// The prototype certified this quarter with one span: `r²` underflowed,
/// so `|u|`, `|v|` and the `h⁗` bound all came out zero, while the
/// midpoint of a single cubic Hermite span over a quarter circle is off
/// radially by `(1 − √2 (1/2 + π/16)) r`, about 15 213 tolerances. In the
/// normalized frame nothing underflows, and the certificate covers the
/// exact section by the independent oracle.
#[test]
fn a_tiny_scale_quarter_certifies_honestly() {
    let (r, big) = (pow2(-540), pow2(-520));
    let tolerance = 1e-6 * r;
    let single_span = (1.0 - SQRT_2 * (0.5 + PI / 16.0)) * r / tolerance;
    assert!((15_000.0..15_500.0).contains(&single_span), "{single_span}");

    let (run, branch) = crossing_at_zero(big, r);
    for side in [Side::Positive, Side::Negative] {
        let approximation = approximate_section(
            &run,
            &branch,
            side,
            Some((0.0, FRAC_PI_2)),
            &request(tolerance),
        )
        .unwrap();
        let certificate = approximation.spline.certificate;
        assert!(certificate.spans > 1, "{certificate:?}");
        assert!(certificate.approximation > 0.0);
        let (worst, total) = cross_check(&approximation, &run, &branch);
        assert!(worst <= total);
        // The midpoint of the quarter is where one span would fail.
        let oracle = Oracle::new(&run, &branch, side);
        let normalized = oracle.normalize(&approximation.spline.curve);
        assert!(oracle.error(&normalized, FRAC_PI_2 / 2.0) <= total + oracle.slack);
    }
}

/// The supported dynamic range: from the least normal radius to radii
/// whose squares overflow, with model coordinates in the subnormal range,
/// every certificate is checked against the oracle; records recover and a
/// wrong side is refused at every scale.
#[test]
fn certificates_hold_across_the_dynamic_range() {
    for (r_exp, big_exp) in [(-540, -520), (-1000, -990), (500, 520), (1000, 1010)] {
        let (r, big) = (pow2(r_exp) * 1.5, pow2(big_exp) * 1.25);
        let tolerance = 1e-6 * r;
        // An offset crossing, so coordinates are not all zero.
        let run = CylindricalSurface::new(Point3::new(-3.0 * big, 0.0, 0.0), X, big).unwrap();
        let branch = CylindricalSurface::new(Point3::new(0.0, 0.0, -2.0 * big), Z, r).unwrap();
        let approximation = approximate_section(
            &run,
            &branch,
            Side::Positive,
            Some((0.25, 2.0)),
            &request(tolerance),
        );
        assert!(approximation.is_ok(), "2^{r_exp}: {approximation:?}");
        let approximation = approximation.unwrap();
        cross_check(&approximation, &run, &branch);

        let exported = export_pair(
            run,
            branch,
            Side::Positive,
            Some((0.25, 2.0)),
            &request(tolerance),
        );
        let recovered = recover(&exported.payload, &exported.edge()).unwrap();
        assert!(recovered.deviation <= tolerance);
        let mut wrong = decode(&exported.payload).unwrap();
        wrong.side = Side::Negative;
        wrong.tolerance = big;
        wrong.bound = big;
        assert!(recover(&encode(&wrong), &exported.edge()).is_err());
    }
}

/// Inputs the certificate cannot cover are refused, never mis-certified:
/// origins so far from the crossing that its enclosure swamps the
/// tolerance, and a model so large that the tolerance is below the
/// normalized rounding.
#[test]
fn uncertifiable_inputs_are_refused() {
    let far = CylindricalSurface::new(Point3::new(-pow2(900), 0.0, 0.0), X, 15.0).unwrap();
    let branch = CylindricalSurface::new(ORIGIN, Z, 12.0).unwrap();
    let refused = |run: &CylindricalSurface, branch: &CylindricalSurface, tolerance: f64| {
        let result = approximate_section(
            run,
            branch,
            Side::Positive,
            Some((0.0, 1.0)),
            &request(tolerance),
        );
        assert!(
            matches!(
                result,
                Err(Refusal::ToleranceBelowRoundingFloor | Refusal::Unqualified)
            ),
            "{result:?}"
        );
    };
    refused(&far, &branch, 1e-6);
    // A tiny pair whose run origin overflows when normalized: the
    // non-finite enclosure refuses it.
    let (r, big) = (pow2(-540), pow2(-520));
    let run = CylindricalSurface::new(Point3::new(-pow2(600), 0.0, 0.0), X, big).unwrap();
    let branch = CylindricalSurface::new(ORIGIN, Z, r).unwrap();
    refused(&run, &branch, 1e-6 * r);
    // At the least normal radius a relative tolerance of 1e-6 is
    // subnormal: below every certifiable scale.
    let (run, branch) = crossing_at_zero(pow2(-1000), pow2(-1022) * 1.5);
    assert_eq!(
        approximate_section(
            &run,
            &branch,
            Side::Positive,
            Some((0.0, 1.0)),
            &request(1e-6 * pow2(-1022) * 1.5)
        )
        .unwrap_err(),
        Refusal::ToleranceBelowRoundingFloor
    );
    let (run, branch) = crossing_at_zero(pow2(1000), pow2(999));
    assert_eq!(
        approximate_section(
            &run,
            &branch,
            Side::Positive,
            Some((0.0, 1.0)),
            &request(1.0)
        )
        .unwrap_err(),
        Refusal::ToleranceBelowRoundingFloor
    );
}

#[test]
fn the_disclosed_decimal_bounds_even_the_smallest_subnormal() {
    // Parsing 4.94E-324 as f64 rounds it back to the least subnormal,
    // masking the understatement. Compare the significand instead.
    assert_eq!(certify::format_bound(0.0), "0.00E0");
    assert_eq!(certify::format_bound(f64::MAX), "1.80E308");
    let text = certify::format_bound(f64::from_bits(1));
    let (digits, exponent) = text.split_once('E').unwrap();
    assert_eq!(exponent, "-324");
    assert!(
        digits.parse::<f64>().unwrap() > 4.940_656_458_412_466,
        "{text}"
    );
}

#[test]
fn a_subnormal_error_budget_round_trips_through_a_normal_record_bound() {
    let r = f64::MIN_POSITIVE;
    let (run, branch) = crossing_at_zero(2.0 * r, r);
    let exported = export_pair(run, branch, Side::Positive, Some((0.0, 1e-10)), &request(r));
    let record = decode(&exported.payload).expect("the writer must issue a readable record");
    assert_eq!(record.bound, r);
    let recovered = recover(&exported.payload, &exported.edge()).unwrap();
    assert!(recovered.deviation <= exported.tolerance);
}

#[test]
fn signed_zero_trim_ends_recover_from_the_emitted_step_numbers() {
    for trim in [(-0.0, 0.5), (-0.5, -0.0)] {
        let exported = export(15.0, 12.0, Side::Positive, Some(trim));
        let recovered = recover(&exported.payload, &exported.edge()).unwrap();
        assert_eq!(recovered.trim, trim);
        let record = decode(&exported.payload).unwrap();
        assert_eq!(record.trim.0.to_bits(), exported.curve.knots()[0].to_bits());
        assert_eq!(
            record.trim.1.to_bits(),
            exported.curve.knots().last().unwrap().to_bits()
        );
    }
}
