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
fn points_off_an_uneven_band_reach_their_foot() {
    let surface = uneven_band();
    let h = 0.05;
    for i in 1..400 {
        let v = f64::from(i) / 400.0;
        for u in [0.25, 0.5, 0.75] {
            // Along the normal either side, well inside the radius-2 arc:
            // the foot is (u, v), at distance `h`.
            let foot = surface.evaluate(u, v);
            let n = surface.normal(u, v).unwrap();
            for (point, side) in [(foot + n * h, "plus"), (foot - n * h, "minus")] {
                let found = project_point_to_surface(&surface, point, 1e-9)
                    .unwrap_or_else(|e| panic!("({u}, {v}) {side}: {e:?}"));
                assert!(
                    (found.distance - h).abs() < 1e-7,
                    "({u}, {v}) {side}: distance {}",
                    found.distance
                );
            }
        }
    }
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
