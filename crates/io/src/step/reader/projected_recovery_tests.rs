//! Untrimmed NURBS endpoint recovery refines each coarse seed once.
//!
//! [`StepBuilder::projected_nurbs_domain`] shares one coarse sweep and one
//! Newton refinement per seed between its exact-anchor scan and its
//! uniqueness sweep. These tests pin that it still returns exactly what the
//! two-pass form returned (bits, refusals and error text), and that the
//! refinement count stays at one per distinct seed, so the import-time win
//! cannot silently regress to refining every seed twice.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::cell::Cell;
use std::collections::HashSet;

use remus_math::nurbs::NurbsCurve;

use super::*;

thread_local! {
    static REFINEMENTS: Cell<usize> = const { Cell::new(0) };
}

/// Called by [`UntrimmedRecoverySeeds`] for every Newton refinement it runs.
pub(super) fn record_untrimmed_refinement() {
    REFINEMENTS.with(|count| count.set(count.get() + 1));
}

fn counted<T>(run: impl FnOnce() -> T) -> (T, usize) {
    REFINEMENTS.with(|count| count.set(0));
    let value = run();
    (value, REFINEMENTS.with(Cell::get))
}

/// The pre-sharing form of [`StepBuilder::projected_nurbs_domain`],
/// verbatim: a separate coarse sweep and a full refinement pass for the
/// exact-anchor scan, then another sweep and refinement pass for the
/// uniqueness gate. The helpers it calls are unchanged.
fn two_pass_projected_nurbs_domain(
    ec_ref: u64,
    limits: &ImportLimits,
    curve: &NurbsCurve,
    start: Point3,
    end: Point3,
    tolerance_cap: f64,
) -> Result<Option<(f64, f64)>, IoError> {
    ensure_limit(
        "control points per untrimmed NURBS domain recovery",
        curve.control_points().len(),
        MAX_UNTRIMMED_NURBS_RECOVERY_CONTROL_POINTS,
    )?;
    if curve.degree() == 0 {
        return Ok(None);
    }
    StepBuilder::ensure_projected_nurbs_recovery_budget(curve, limits)?;
    let (domain_start, domain_end) = curve.domain();
    if !(domain_start.is_finite() && domain_end.is_finite() && domain_end > domain_start) {
        return Ok(None);
    }
    let Some(first_weight) = curve.weights().first().copied() else {
        return Ok(None);
    };
    if !first_weight.is_finite()
        || first_weight <= 0.0
        || curve
            .weights()
            .iter()
            .any(|weight| weight.to_bits() != first_weight.to_bits())
    {
        return Ok(None);
    }

    let exact_carrier_parameter = |point: Point3| -> Option<f64> {
        let mut best: Option<(f64, f64)> = None;
        for seed in remus_math::nurbs::curve_coarse_seeds_public(curve, point) {
            let (refined, _) = remus_math::nurbs::curve_newton_refine_public(
                curve,
                point,
                seed,
                domain_start,
                domain_end,
                tolerance_cap,
            );
            let distance = (curve.evaluate(refined) - point).length();
            if distance.is_finite() && distance <= tolerance_cap {
                let replace = best.is_none_or(|(_, best_distance)| distance < best_distance);
                if replace {
                    best = Some((refined, distance));
                }
                if distance == 0.0 {
                    break;
                }
            }
        }
        let (parameter, distance) = best?;
        let scale = point
            .x()
            .abs()
            .max(point.y().abs())
            .max(point.z().abs())
            .max(1.0);
        (distance <= 1024.0 * f64::EPSILON * scale).then_some(parameter)
    };

    let parameter_for = |label: &str, point: Point3| -> Result<Option<f64>, IoError> {
        let projected = remus_math::nurbs::project_point_to_curve(curve, point, tolerance_cap)
            .map_err(|error| IoError::ParseError {
                reason: format!("untrimmed NURBS endpoint projection failed: {error}"),
            })?;
        if !projected.distance.is_finite() || projected.distance > tolerance_cap {
            return Err(IoError::ParseError {
                reason: format!(
                    "EDGE_CURVE #{ec_ref} {label} endpoint misses its carrier by \
                         {distance:.6e} mm (local recovery cap {tolerance_cap:.6e} mm)",
                    distance = projected.distance,
                ),
            });
        }
        let anchor = exact_carrier_parameter(point).unwrap_or(projected.parameter);
        let separation = StepBuilder::projected_foot_separation(curve, anchor, tolerance_cap);
        let keep_out = ((domain_end - domain_start) * UNTRIMMED_RECOVERY_FOOT_SEPARATION_FRACTION)
            .max(separation)
            .max(domain_start.abs().max(domain_end.abs()).max(1.0) * f64::EPSILON);
        let seeds = remus_math::nurbs::curve_coarse_seeds_public(curve, point);
        ensure_limit(
            "coarse seeds per untrimmed NURBS uniqueness sweep",
            seeds.len(),
            limits.max_model_entities,
        )?;
        for seed in seeds
            .into_iter()
            .filter(|seed| (seed - anchor).abs() >= keep_out)
        {
            let (refined, _) = remus_math::nurbs::curve_newton_refine_public(
                curve,
                point,
                seed,
                domain_start,
                domain_end,
                tolerance_cap,
            );
            if (refined - anchor).abs() < keep_out {
                continue;
            }
            let distance = (curve.evaluate(refined) - point).length();
            if distance.is_finite() && distance <= tolerance_cap {
                return Ok(None);
            }
        }
        Ok(Some(anchor))
    };

    Ok(parameter_for("start", start)?
        .zip(parameter_for("end", end)?)
        .filter(|(start_parameter, end_parameter)| {
            (end_parameter - start_parameter).abs() > 1.0e-6 * (domain_end - domain_start)
        })
        .or_else(|| {
            StepBuilder::closed_seam_nurbs_domain(
                curve,
                start,
                end,
                tolerance_cap,
                domain_start,
                domain_end,
            )
        }))
}

/// Results compared by bits (and refusals by their text), so a change in
/// the last place of a recovered parameter fails.
fn fingerprint(result: &Result<Option<(f64, f64)>, IoError>) -> String {
    match result {
        Ok(Some((start, end))) => format!("Some({:#x}, {:#x})", start.to_bits(), end.to_bits()),
        Ok(None) => "None".to_owned(),
        Err(error) => format!("Err({error})"),
    }
}

/// A wavy cubic over `spans` non-uniform spans with every weight `weight`.
#[allow(clippy::cast_precision_loss)]
fn wavy_cubic(spans: usize, weight: f64) -> NurbsCurve {
    let count = spans + 3;
    let control_points = (0..count)
        .map(|index| {
            let t = index as f64;
            Point3::new(t, 3.0 * (0.7 * t).sin(), 2.0 * (0.4 * t).cos())
        })
        .collect();
    let mut knots = vec![0.0; 4];
    knots.extend((1..spans).map(|index| {
        let t = index as f64;
        t + 0.3 * (1.7 * t).sin()
    }));
    knots.extend([spans as f64; 4]);
    NurbsCurve::new(3, knots, control_points, vec![weight; count]).unwrap()
}

/// A cubic that runs out along the x axis and folds back over itself, so
/// every interior point has two feet.
fn folded_cubic() -> NurbsCurve {
    let control_points = [0.0, 1.0, 2.0, 3.0, 2.0, 1.0, 0.25]
        .into_iter()
        .enumerate()
        .map(|(index, x)| {
            #[allow(clippy::cast_precision_loss)]
            let y = 1.0e-9 * index as f64;
            Point3::new(x, y, 0.0)
        })
        .collect();
    NurbsCurve::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0, 4.0, 4.0],
        control_points,
        vec![1.0; 7],
    )
    .unwrap()
}

/// A closed cubic loop (first and last control points coincide).
fn closed_cubic() -> NurbsCurve {
    let control_points = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(2.0, -1.0, 0.0),
        Point3::new(4.0, 1.0, 0.5),
        Point3::new(3.0, 4.0, 1.0),
        Point3::new(0.0, 5.0, 0.5),
        Point3::new(-2.0, 2.0, 0.0),
        Point3::new(0.0, 0.0, 0.0),
    ];
    NurbsCurve::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.5, 2.0, 3.0, 3.0, 3.0, 3.0],
        control_points,
        vec![1.0; 7],
    )
    .unwrap()
}

/// A point `offset` from `curve(t)` along a fixed direction off the curve.
fn near(curve: &NurbsCurve, t: f64, offset: f64) -> Point3 {
    let point = curve.evaluate(t);
    Point3::new(point.x(), point.y(), point.z() + offset)
}

#[test]
fn shared_sweep_recovery_matches_the_two_pass_form_bit_for_bit() {
    let limits = ImportLimits::default();
    let curves = [
        wavy_cubic(40, 1.0),
        wavy_cubic(7, 2.5),
        folded_cubic(),
        closed_cubic(),
    ];
    let mut compared = 0;
    let mut outcomes = HashSet::new();
    for curve in &curves {
        let (lo, hi) = curve.domain();
        let span = hi - lo;
        // Interior parameters, knots shared by two spans, and the ends.
        let parameters = [
            lo,
            lo + 0.013 * span,
            lo + 0.25 * span,
            lo + 0.5 * span,
            curve.knots()[5],
            curve.knots()[6],
            lo + 0.77 * span,
            hi - 0.001 * span,
            hi,
        ];
        for tolerance in [MAX_PROJECTED_NURBS_RECOVERY_TOLERANCE_MM, 1.0e-4] {
            for offset in [0.0, 0.3 * tolerance, 3.0 * tolerance] {
                for &t0 in &parameters {
                    for &t1 in &parameters {
                        let start = near(curve, t0, offset);
                        let end = near(curve, t1, -offset);
                        let shared = StepBuilder::projected_nurbs_domain(
                            7, &limits, curve, start, end, tolerance,
                        );
                        let two_pass = two_pass_projected_nurbs_domain(
                            7, &limits, curve, start, end, tolerance,
                        );
                        let (shared, two_pass) = (fingerprint(&shared), fingerprint(&two_pass));
                        assert_eq!(
                            shared, two_pass,
                            "t0={t0} t1={t1} offset={offset} tolerance={tolerance}"
                        );
                        outcomes.insert(shared.split('(').next().unwrap().to_owned());
                        compared += 1;
                    }
                }
            }
        }
    }
    assert_eq!(compared, 4 * 2 * 3 * 9 * 9);
    // The cases reach every outcome: recovered, ambiguous and refused.
    for outcome in ["Some", "None", "Err"] {
        assert!(
            outcomes.contains(outcome),
            "no {outcome} case in {outcomes:?}"
        );
    }
}

#[test]
fn an_infinite_coarse_sample_is_kept_out_of_the_uniqueness_sweep_as_before() {
    // Finite knots whose width overflows: the last coarse sample rounds to
    // +inf, so its distance to an infinite anchor is NaN. The two-pass form
    // filtered seeds with `>= keep_out`, which drops a NaN distance; the
    // shared sweep must drop it too, or it reports ambiguity instead of the
    // two-pass outcome.
    let lo = 3.0 * 2.0_f64.powi(970);
    let curve = NurbsCurve::new(
        1,
        vec![lo, lo, f64::MAX, f64::MAX],
        vec![Point3::new(1.0e160, 0.0, 0.0), Point3::new(0.0, 0.0, 0.0)],
        vec![2.0, 2.0],
    )
    .unwrap();
    let start = Point3::new(5.0e159, 0.0, 0.0);
    let end = Point3::new(0.0, 0.0, 0.0);
    let limits = ImportLimits::default();
    for tolerance in [MAX_PROJECTED_NURBS_RECOVERY_TOLERANCE_MM, 1.0e-4] {
        for (a, b) in [(start, end), (end, start)] {
            let shared = StepBuilder::projected_nurbs_domain(7, &limits, &curve, a, b, tolerance);
            let two_pass = two_pass_projected_nurbs_domain(7, &limits, &curve, a, b, tolerance);
            assert_eq!(fingerprint(&shared), fingerprint(&two_pass));
        }
    }
}

#[test]
fn recovery_refines_each_distinct_seed_at_most_once() {
    let limits = ImportLimits::default();
    let curve = wavy_cubic(200, 1.0);
    let (lo, hi) = curve.domain();
    let start = curve.evaluate(lo + 0.31 * (hi - lo));
    let end = curve.evaluate(lo + 0.62 * (hi - lo));

    let distinct = |point: Point3| {
        remus_math::nurbs::curve_coarse_seeds_public(&curve, point)
            .into_iter()
            .map(f64::to_bits)
            .collect::<HashSet<_>>()
            .len()
    };
    let budget = distinct(start) + distinct(end);
    let seeds = remus_math::nurbs::curve_coarse_seeds_public(&curve, start).len();
    // 200 spans of a cubic sample 11 points each; a knot shared by two
    // spans is sampled twice.
    assert_eq!(seeds, 200 * 11);
    assert!(budget < 2 * seeds, "shared knots must repeat a seed");

    let (result, refinements) =
        counted(|| StepBuilder::projected_nurbs_domain(7, &limits, &curve, start, end, 1.0e-6));
    assert!(result.unwrap().is_some(), "a unique recovered domain");
    assert!(refinements > 0);
    // The two-pass form refined up to every seed twice per endpoint.
    assert!(
        refinements <= budget,
        "{refinements} Newton refinements for {budget} distinct seeds"
    );
}
