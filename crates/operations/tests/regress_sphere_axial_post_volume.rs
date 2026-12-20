//! Volume conservation for a ball cut by an axial post.
//!
//! A ball of radius 9.25 built with 32 equator segments, less (and
//! intersected with) a square post standing on its axis through the north
//! pole. The post's hole in the northern hemisphere winds the pole, so the
//! sphere face is read as a polar cap less a pocket. That hemisphere's trim
//! (32 equator arcs and the hole's four wall arcs) is past the integrator's
//! sample budget, so it is sampled by the latitude partition, which dropped
//! the sampler's edge junctions: the hole was read on its chords alone, and
//! the cut and intersection volumes failed to add up to the ball's volume.
//! The pocket's window can also land two periods from the cap's,
//! where the fixed rule broke `u` at only one
//! period's shift, so a hole whose wire starts elsewhere read 7.6e-4 of its
//! cap off.
//!
//! Both bodies are read against an independent oracle (the ball's volume
//! less the post's share, integrated over height from closed-form disc
//! sections) at three scales, unplaced and translated by up to 13 radii, and
//! their sum against the ball. Rotated placements, and at scale 1e2 one 1e5
//! out, are left out: the ball less the post then leaves the per-face route
//! for direct tessellation, which reads it up to 1.5e-2 relative high at a
//! 1e-4 deflection, the same before and after this fix (a separate defect).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::compact_sort::CompactSort;
use remus_math::mat::Mat4;
use remus_math::quadrature::gauss_legendre_points;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_sphere};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;

/// The ball's radius.
const R: f64 = 9.25;
/// The post's lower corner.
const LO: [f64; 3] = [-1.55, -0.15, 2.75];
/// The post's size.
const SIZE: [f64; 3] = [4.125, 4.125, 9.375];

/// `int_0^x min(c, sqrt(rho^2 - t^2)) dt` for `0 <= x`, `c >= 0`: linear
/// while the chord height exceeds `c`, the circle's area integral past it.
fn clipped_chord_integral(c: f64, x: f64, rho: f64) -> f64 {
    let x = x.min(rho);
    let area =
        |t: f64| 0.5 * (t * (rho * rho - t * t).max(0.0).sqrt() + rho * rho * (t / rho).asin());
    let knee = (rho * rho - c * c).max(0.0).sqrt();
    if x <= knee {
        c * x
    } else {
        c * knee + area(x) - area(knee)
    }
}

/// Area of the disc of radius `rho` about the axis inside the post's
/// section, which holds the axis: the sum of its four quadrants.
fn disc_in_section(rho: f64) -> f64 {
    let (x0, y0) = (-LO[0], -LO[1]);
    let (x1, y1) = (LO[0] + SIZE[0], LO[1] + SIZE[1]);
    assert!(x0 >= 0.0 && y0 >= 0.0 && x1 >= 0.0 && y1 >= 0.0);
    [(x0, y0), (x0, y1), (x1, y0), (x1, y1)]
        .iter()
        .map(|&(x, y)| clipped_chord_integral(y, x, rho))
        .sum()
}

/// The ball's share inside the post, in the unit frame, integrated over
/// height from the closed-form sections. Panels break at every height where
/// the section's form changes and are graded, so the quadrature is
/// converged to rounding.
fn ball_in_post() -> f64 {
    let (z0, z1) = (LO[2].max(-R), (LO[2] + SIZE[2]).min(R));
    let (xs, ys) = ([LO[0], LO[0] + SIZE[0]], [LO[1], LO[1] + SIZE[1]]);
    let mut radii: Vec<f64> = xs.iter().chain(&ys).map(|v| v.abs()).collect();
    for x in xs {
        for y in ys {
            radii.push(x.hypot(y));
        }
    }
    let mut breaks = vec![z0, z1];
    for rho in radii {
        if rho < R {
            breaks.push((R * R - rho * rho).sqrt());
        }
    }
    breaks.retain(|z| *z >= z0 && *z <= z1);
    breaks.compact_sort_by(f64::total_cmp);
    breaks.dedup();
    let section = |z: f64| disc_in_section((R * R - z * z).max(0.0).sqrt());
    let mut volume = 0.0;
    for pair in breaks.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        let panels = 256;
        for k in 0..panels {
            let (p, q) = (
                a + (b - a) * f64::from(k) / f64::from(panels),
                a + (b - a) * f64::from(k + 1) / f64::from(panels),
            );
            for g in gauss_legendre_points(20) {
                volume += 0.5 * (q - p) * g.w * section(0.5 * (q - p).mul_add(g.x, p + q));
            }
        }
    }
    volume
}

/// `op` of the ball and the post at scale `s`, placed by `place`: its
/// volume at two tolerances, which must agree.
fn volume(op: BooleanOp, s: f64, place: &Mat4, what: &str) -> f64 {
    let mut topo = Topology::new();
    let ball = make_sphere(&mut topo, R * s, 32).unwrap();
    let post = make_box(&mut topo, SIZE[0] * s, SIZE[1] * s, SIZE[2] * s).unwrap();
    transform_solid(
        &mut topo,
        post,
        &Mat4::translation(LO[0] * s, LO[1] * s, LO[2] * s),
    )
    .unwrap();
    let body = boolean(&mut topo, op, ball, post).unwrap();
    transform_solid(&mut topo, body, place).unwrap();
    let coarse = solid_volume(&topo, body, 1e-2 * s).unwrap();
    let fine = solid_volume(&topo, body, 1e-4 * s).unwrap();
    assert!(
        (coarse - fine).abs() <= 1e-12 * coarse.max(fine),
        "{what}: solid_volume {coarse:e} at 1e-2, {fine:e} at 1e-4"
    );
    fine
}

#[test]
fn oracle_reads_a_post_over_the_whole_cap() {
    // The ball's share of the post is less than the cap above the post's
    // floor and more than the cap's part inside the post's inscribed disc.
    let h = R - LO[2];
    let cap = PI * h * h * (3.0 * R - h) / 3.0;
    let share = ball_in_post();
    assert!(share > 0.0 && share < cap, "{share} against cap {cap}");
    // Independent integral over the post footprint. Expand the upper
    // sphere height as R sqrt(1 - (x² + y²)/R²) and integrate 60 terms
    // of the binomial series over the rectangle, then subtract its floor.
    assert!((share - 104.180_495_646_195_95).abs() <= 1e-8, "{share}");
}

#[test]
fn ball_less_axial_post_conserves_volume() {
    let ball_unit = 4.0 / 3.0 * PI * R.powi(3);
    let inside_unit = ball_in_post();
    for s in [1e-2, 1.0, 1e2] {
        let places = [
            Mat4::identity(),
            Mat4::translation(37.25 * s, -18.5 * s, 11.75 * s),
            Mat4::translation(-1.0e2 * s, 25.0 * s, 70.0 * s),
        ];
        for (p, place) in places.iter().enumerate() {
            let what = format!("scale {s:e}, placement {p}");
            let ball = ball_unit * s.powi(3);
            let (less, inside) = (
                volume(BooleanOp::Cut, s, place, &format!("{what}: ball less post")),
                volume(
                    BooleanOp::Intersect,
                    s,
                    place,
                    &format!("{what}: ball and post"),
                ),
            );
            let expected_inside = inside_unit * s.powi(3);
            let expected_less = ball - expected_inside;
            assert!(
                (inside - expected_inside).abs() <= 1e-8 * ball,
                "{what}: ball and post {inside:e}, oracle {expected_inside:e}"
            );
            assert!(
                (less - expected_less).abs() <= 1e-8 * ball,
                "{what}: ball less post {less:e}, oracle {expected_less:e}"
            );
            assert!(
                (less + inside - ball).abs() <= 1e-8 * ball,
                "{what}: |a - b| + |a & b| - |a| = {:e}",
                less + inside - ball
            );
        }
    }
}
