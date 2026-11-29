//! Projection onto a band whose parameter speed jumps between knot spans.
//!
//! A walked blend band is a rational quadratic arc across and degree one
//! along its rail, with stations as unevenly spaced as the walk took them.
//! Undamped Gauss–Newton sized its step from one span's partial and landed
//! spans past the foot, then as far back: points lying on the band's rail
//! cycled between iterates millimetres off and came back as convergence
//! failures, so the volume integrator read the band's own boundary edge as
//! standing infinitely off it and measured the solid on its mesh instead.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::cast_precision_loss
)]

use super::*;
use crate::vec::Vec3;

/// Stations along the band: alternately 1e-3 and 5e-2 apart.
const STATIONS: usize = 137;

/// A quarter-round band of radius 2 between a rail on `y = 2.5` and a rail on
/// `y = 0.5` (the `u = 1` edge), swept along a gently bending path whose
/// stations sit at uniform knots but uneven arc lengths.
fn uneven_band() -> NurbsSurface {
    let mut s = vec![0.0_f64];
    for k in 0..STATIONS {
        s.push(s[k] + if k % 2 == 0 { 1e-3 } else { 5e-2 });
    }
    let mut rows = [vec![], vec![], vec![]];
    let mut weights = [vec![], vec![], vec![]];
    for &t in &s {
        let (x, z) = (11.5 - t, (0.02 * t).mul_add(t, 12.5));
        rows[0].push(Point3::new(x, 2.5, z + 2.0));
        rows[1].push(Point3::new(x, 0.5, z + 2.0));
        rows[2].push(Point3::new(x, 0.5, z));
        weights[0].push(1.0);
        weights[1].push(std::f64::consts::FRAC_1_SQRT_2);
        weights[2].push(1.0);
    }
    let mut knots_v = vec![0.0, 0.0];
    knots_v.extend((1..STATIONS).map(|k| k as f64 / STATIONS as f64));
    knots_v.extend([1.0, 1.0]);
    NurbsSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        knots_v,
        rows.to_vec(),
        weights.to_vec(),
    )
    .unwrap()
}

#[test]
fn rail_points_of_an_uneven_band_project_onto_it() {
    let surface = uneven_band();
    let spans = SurfaceSeedGrid::for_surface_spans(&surface);
    let mut cycled = 0;
    for i in 0..=2000 {
        let v = f64::from(i) / 2000.0;
        let p = surface.evaluate(1.0, v);
        // The case: the undamped iteration from the coarse seed fails here.
        if refine_from(
            &surface,
            p,
            1e-9,
            surface.seed_grid().nearest(p),
            MAX_ITERATIONS,
        )
        .is_err()
        {
            cycled += 1;
        }
        for found in [
            project_point_to_surface(&surface, p, 1e-9),
            project_point_to_surface_with_grid(&surface, p, 1e-9, &spans),
        ] {
            let found = found.unwrap_or_else(|e| panic!("v = {v}: {e:?}"));
            assert!(found.distance < 1e-9, "v = {v}: {}", found.distance);
        }
    }
    assert!(
        cycled > 500,
        "undamped Newton failed on only {cycled} points"
    );
}

#[test]
fn points_off_an_uneven_band_get_no_false_foot() {
    // Off the surface the retry cannot reach the point, so it never answers:
    // plain Newton's results stand, its failures stay failures for the
    // caller's reseed, and no answer is a least distance in another basin.
    let surface = uneven_band();
    let h = 0.05;
    let mut failed = 0;
    for i in 1..400 {
        let v = f64::from(i) / 400.0;
        for u in [0.25, 0.5, 0.75] {
            // Along the normal either side, well inside the radius-2 arc:
            // the foot is (u, v), at distance `h`.
            let foot = surface.evaluate(u, v);
            let n = surface.normal(u, v).unwrap();
            for point in [foot + n * h, foot - n * h] {
                let seed = surface.seed_grid().nearest(point);
                let plain = refine_from(&surface, point, 1e-9, seed, MAX_ITERATIONS);
                let found = project_point_to_surface(&surface, point, 1e-9);
                match (&plain, &found) {
                    (Ok(plain), Ok(found)) => assert_eq!(
                        (found.u.to_bits(), found.v.to_bits()),
                        (plain.u.to_bits(), plain.v.to_bits())
                    ),
                    (Err(plain), Err(found)) => {
                        assert_eq!(format!("{found:?}"), format!("{plain:?}"), "({u}, {v})");
                        failed += 1;
                    }
                    _ => panic!("({u}, {v}): {plain:?} became {found:?}"),
                }
            }
        }
    }
    assert!(failed > 500, "plain Newton failed on only {failed} points");
}

#[test]
fn converged_projections_are_unchanged_bit_for_bit() {
    let surface = uneven_band();
    let mut compared = 0;
    for i in 0..=2000 {
        let v = f64::from(i) / 2000.0;
        for u in [0.0, 0.5, 1.0] {
            let p = surface.evaluate(u, v) + Vec3::new(1e-3, -2e-3, 3e-3);
            let seed = surface.seed_grid().nearest(p);
            let Ok(plain) = refine_from(&surface, p, 1e-9, seed, MAX_ITERATIONS) else {
                continue;
            };
            let found = project_point_to_surface(&surface, p, 1e-9).unwrap();
            assert_eq!(
                (
                    found.u.to_bits(),
                    found.v.to_bits(),
                    found.distance.to_bits()
                ),
                (
                    plain.u.to_bits(),
                    plain.v.to_bits(),
                    plain.distance.to_bits()
                ),
                "({u}, {v})"
            );
            compared += 1;
        }
    }
    assert!(
        compared > 1000,
        "only {compared} converged projections compared"
    );
}

/// A bilinear-in-`u`, piecewise-linear-in-`v` patch `S(u, v) = rail(v) +
/// u·offset` on `[0, 1]²`, unit weights, with the rail's control points at
/// the given parameters (degree one along `v`, so the parameters are the
/// knots).
fn ruled_patch(params: &[f64], rail: &[(f64, f64)], offset: Vec3) -> NurbsSurface {
    let mut knots_v = vec![params[0]];
    knots_v.extend_from_slice(params);
    knots_v.push(params[params.len() - 1]);
    let row = |shift: Vec3| {
        rail.iter()
            .map(|&(x, y)| Point3::new(x, y, 0.0) + shift)
            .collect::<Vec<_>>()
    };
    NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        knots_v,
        vec![row(Vec3::new(0.0, 0.0, 0.0)), row(offset)],
        vec![vec![1.0; rail.len()]; 2],
    )
    .unwrap()
}

/// A failed projection must stay a failure, or reach the point: a caller's
/// own fallback runs only on `Err`.
fn assert_no_false_success(surface: &NurbsSurface, point: Point3, foot: (f64, f64)) {
    let tolerance = 1e-6;
    let seed = surface.seed_grid().nearest(point);
    assert!(
        refine_from(surface, point, tolerance, seed, MAX_ITERATIONS).is_err(),
        "the witness no longer makes plain Newton cycle"
    );
    let at_foot = surface.evaluate(foot.0, foot.1);
    assert!((at_foot - point).length() < 1e-8, "the witness's foot");
    match project_point_to_surface(surface, point, tolerance) {
        Ok(found) => assert!(
            found.distance < tolerance
                && (surface.evaluate(found.u, found.v) - point).length() < tolerance,
            "Ok at ({}, {}) with distance {}",
            found.u,
            found.v,
            found.distance
        ),
        Err(error) => assert!(
            matches!(error, MathError::ConvergenceFailure { .. }),
            "{error:?}"
        ),
    }
}

/// Review witness: plain Newton cycles between (0, 0.125) and (0, 0.875);
/// clamping took the retry step's `u` component away, the rest of the step
/// rose, and the retry stopped at (0, 0.125) 1.002 off and called it a foot,
/// though decreasing `v` along the same edge descends. Holding `u` on its
/// edge, the descent reaches (0, 0.075) at distance 1: a least distance on
/// that edge, but not the foot, (0, 0.5625), so the call must still fail.
#[test]
fn a_stalled_search_on_a_clamped_edge_is_not_a_foot() {
    let surface = ruled_patch(
        &[0.0, 0.25, 0.5, 0.5625, 0.625, 0.75, 1.0],
        &[
            (-0.09375, 0.0),
            (0.21875, 0.0),
            (0.875, 0.0),
            (0.0, -1.0),
            (1.390_625, 0.0),
            (1.78125, 0.0),
            (2.09375, 0.0),
        ],
        Vec3::new(1.0, 1.0, 0.0),
    );
    assert_no_false_success(&surface, Point3::new(0.0, -1.0, 0.0), (0.0, 0.5625));
}

/// Review witness: plain Newton cycles between (0.5, 0.125) and
/// (0.5, 0.875); the retry crossed a knot into a span 2⁻²⁴ wide on a step
/// the pre-crossing partial sized at 8.9e-8 while the surface moved 0.875,
/// and returned the far side 0.125 off as a foot. The span-aligned grid,
/// the fallback callers run on a failure, reaches it.
#[test]
fn a_step_across_a_knot_is_not_trusted_as_negligible() {
    let h = 2.0_f64.powi(-24);
    let surface = ruled_patch(
        &[0.0, 0.125 + h, 0.125 + 2.0 * h, 0.75, 1.0],
        &[(-0.125, 0.0), (h, 0.0), (1.75, 0.0), (2.0, 0.0), (2.5, 0.0)],
        Vec3::new(0.0, 1.0, 0.0),
    );
    let point = Point3::new(0.75, 0.5, 0.0);
    // x runs from h to 1.75 across the narrow span: 0.75 lies 0.75 − h along.
    let foot_v = (0.125 + h) + h * (0.75 - h) / (1.75 - h);
    assert_no_false_success(&surface, point, (0.5, foot_v));
    let spans = SurfaceSeedGrid::for_surface_spans(&surface);
    let found = project_point_to_surface_with_grid(&surface, point, 1e-6, &spans).unwrap();
    assert!(found.distance < 1e-6, "span grid: {}", found.distance);
}

/// A degree-(1, 1) patch with rows `(x, 0, z)` and `(x, 1, z)` over clamped
/// `v` breakpoints, each row weighted alike.
fn strip_patch(params: &[f64], xs: &[f64], z: f64, weights: &[f64]) -> NurbsSurface {
    let mut knots_v = vec![params[0]];
    knots_v.extend_from_slice(params);
    knots_v.push(params[params.len() - 1]);
    let row = |y: f64| xs.iter().map(|&x| Point3::new(x, y, z)).collect::<Vec<_>>();
    NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        knots_v,
        vec![row(0.0), row(1.0)],
        vec![weights.to_vec(), weights.to_vec()],
    )
    .unwrap()
}

/// Review witness: weights spanning 408 decades. Plain Newton cycles from
/// (0.5, 0.125); the first halved trial of the retry reached v = 0.5, where
/// both active weights underflow to zero once divided by the largest, and
/// the derivative solve's denominator assertion fired (a panic in debug
/// builds). The trial must be rejected unread; the call fails as on `main`
/// or reaches the point.
#[test]
fn a_trial_whose_weights_underflow_is_never_evaluated() {
    let surface = strip_patch(
        &[0.0, 0.1875, 0.25, 0.375, 0.625, 0.75, 1.0],
        &[-0.875, -0.6875, -1.0, 2.0, 3.0, 1.25, 1.75],
        0.0,
        &[1e308, 1e308, 1e308, 1e-100, 1e-100, 1e308, 1e308],
    );
    let point = Point3::new(0.0, 0.5, 0.0);
    assert!(
        refine_from(&surface, point, 1e-6, (0.5, 0.125), MAX_ITERATIONS).is_err(),
        "the witness no longer makes plain Newton cycle"
    );
    assert!(!weights_resolve(&surface, 0.5, 0.5), "the witness's trial");
    let answers = [
        descend_from(&surface, point, 1e-6, (0.5, 0.125), MAX_ITERATIONS),
        project_point_to_surface(&surface, point, 1e-6).ok(),
    ];
    for found in answers.into_iter().flatten() {
        assert!(
            (surface.evaluate(found.u, found.v) - point).length() < 1e-6,
            "Ok at ({}, {}) with distance {}",
            found.u,
            found.v,
            found.distance
        );
    }
}

/// Review witness: far from the origin the derivative solve rounded the
/// height `1e9` up to the query's `1e9.next_up()`, and the retry reported a
/// foot 1.15e-15 off where the public `evaluate` at the same parameters is
/// 1.19e-7 off, past the 1e-8 tolerance. Success is read on `evaluate`.
#[test]
fn a_foot_is_measured_on_the_public_evaluator() {
    let surface = strip_patch(
        &[
            0.0,
            0.1875,
            0.25,
            0.5,
            0.507_812_5,
            0.523_437_5,
            0.625,
            0.75,
            1.0,
        ],
        &[-0.875, -0.6875, -1.0, -1.0, -1.0, 1.0625, 2.0, 1.25, 1.75],
        1e9,
        &[1.0; 9],
    );
    let point = Point3::new(0.020_04, 0.1875, 1e9_f64.next_up());
    let tolerance = 1e-8;
    let answers = [
        descend_from(&surface, point, tolerance, (0.25, 0.125), MAX_ITERATIONS),
        project_point_to_surface(&surface, point, tolerance).ok(),
    ];
    for found in answers.into_iter().flatten() {
        let at = surface.evaluate(found.u, found.v);
        assert!(
            (at - point).length() < tolerance && found.point == at,
            "Ok at ({}, {}) reporting {} where evaluate is {} off",
            found.u,
            found.v,
            found.distance,
            (at - point).length()
        );
    }
}
