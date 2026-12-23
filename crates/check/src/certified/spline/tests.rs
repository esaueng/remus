#![allow(clippy::unwrap_used)]

use super::super::off;
use super::super::shape::{Curve, Frame, ZERO};
use super::Chart;
use remus_math::nurbs::{NurbsCurve, NurbsSurface};
use remus_math::vec::{Point3, Vec3};
use std::cell::Cell;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, TAU};

std::thread_local! {
    /// Points looked for over the whole patch.
    pub(super) static SEARCHES: Cell<usize> = const { Cell::new(0) };
}

/// The farthest an edge may stand off, as for the rays.
const LIMIT: f64 = 1e-5;
const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const ROUND: [f64; 12] = [
    0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
];

/// The control points of a unit circle from the angle `turn`, with weights.
fn unit_circle(turn: f64) -> Vec<([f64; 2], f64)> {
    (0..9)
        .map(|k| {
            let (sin, cos) = (f64::from(k) * TAU / 8.0 + turn).sin_cos();
            let w = if k % 2 == 0 { 1.0 } else { FRAC_1_SQRT_2 };
            ([cos / w, sin / w], w)
        })
        .collect()
}

/// A round wall about `z` of `spans` equal spans in height, its seam at
/// `turn`.
fn wall(turn: f64, radius: f64, heights: (f64, f64), spans: i32) -> Chart {
    loose_wall(turn, radius, heights, spans, [0.0; 2])
}

/// The same with sides that run up at paces that differ by `skew`, and `open`
/// apart, one within and one without the radius.
fn loose_wall(
    turn: f64,
    radius: f64,
    (low, high): (f64, f64),
    spans: i32,
    [skew, open]: [f64; 2],
) -> Chart {
    let circle = unit_circle(turn);
    let heights: Vec<f64> = (0..=spans)
        .map(|k| low + (high - low) * f64::from(k) / f64::from(spans))
        .collect();
    let mut knots: Vec<f64> = (0..=spans).map(f64::from).collect();
    knots.insert(0, 0.0);
    knots.push(f64::from(spans));
    let row = |(k, &([x, y], _)): (usize, &([f64; 2], f64))| {
        let r = match k {
            0 => radius - 0.5 * open,
            8 => radius + 0.5 * open,
            _ => radius,
        };
        // Nothing at either end, and the most half way up.
        let bent = |z: f64| {
            let share = (z - low) / (high - low);
            #[allow(clippy::cast_precision_loss)]
            let side = k as f64 / 8.0 - 0.5;
            4.0 * share * (1.0 - share) * skew * side
        };
        let at = |&z: &f64| Point3::new(r * x, r * y, z + bent(z));
        heights.iter().map(at).collect()
    };
    let patch = NurbsSurface::new(
        2,
        1,
        ROUND.to_vec(),
        knots,
        circle.iter().enumerate().map(row).collect(),
        circle.iter().map(|c| vec![c.1; heights.len()]).collect(),
    );
    Chart::over(&patch.unwrap()).unwrap()
}

/// A whole circle of radius `r` about `o` in the plane of `x` and `y`.
fn circle(o: Vec3, x: Vec3, y: Vec3, r: f64) -> Curve {
    let z = x.cross(y);
    Curve::Ellipse {
        frame: Frame { o, x, y, z },
        a: r,
        b: r,
    }
}

/// What the chart says of a whole curve, and how often it had to look over
/// the whole patch for that.
fn standoff(chart: &Chart, curve: &Curve, (lo, hi): (f64, f64)) -> (f64, usize) {
    SEARCHES.with(|n| n.set(0));
    let off = chart.standoff(off::arcs(curve, lo, hi).unwrap(), LIMIT);
    (off, SEARCHES.with(Cell::get))
}

/// The first point of an edge is looked for, the others follow it: over the
/// seam, and though the wall ends a little above its rim.
#[test]
fn a_rim_is_followed_from_its_first_point() {
    let rim = circle(ZERO, X, Y, 2.0);
    for spans in [1, 64] {
        for turn in [0.0, 0.31, -1e-9, 1e-6, FRAC_PI_2, 2.9] {
            for gap in [0.0, 1e-7, 3e-6, 9e-6] {
                let chart = wall(turn, 2.0, (gap, 5.5), spans);
                let (off, searches) = standoff(&chart, &rim, (0.0, TAU));
                let what = format!("{spans} spans, seam at {turn}, {gap} off: {off}");
                assert!(off >= gap && off <= LIMIT, "{what}");
                assert!(searches <= 1, "{what}, {searches} searches");
            }
            let chart = wall(turn, 2.0, (2e-5, 5.5), spans);
            assert!(standoff(&chart, &rim, (0.0, TAU)).0 > LIMIT);
        }
    }
}

/// Which way the sides of a seam run along it, and whether they quite meet,
/// is not asked of them.
#[test]
fn a_rim_goes_over_a_seam_whose_sides_differ() {
    let rim = circle(ZERO, X, Y, 2.0);
    for turn in [0.0, 0.31, -1e-9, 1e-6, FRAC_PI_2, 2.9] {
        for skew in [0.0, 0.1, -2.0] {
            for open in [0.0, 3e-6, 1.2e-5, 1.7e-5] {
                let chart = loose_wall(turn, 2.0, (-0.5, 5.5), 64, [skew, open]);
                let (off, searches) = standoff(&chart, &rim, (0.0, TAU));
                let what = format!("seam at {turn}, skew {skew}, {open} open: {off}");
                assert!(off <= LIMIT, "{what}");
                assert!(searches <= 4, "{what}, {searches} searches");
            }
        }
    }
}

/// An edge along the seam, the wall a little wider: either side is as near.
#[test]
fn a_ruling_along_the_seam_is_followed_from_its_first_point() {
    let line = Curve::Line(X * 2.0, X * 2.0 + X.cross(Y) * 5.0);
    for bit in [0.0, 1e-7, 3e-6, 9e-6] {
        let chart = wall(0.0, 2.0 + bit, (0.0, 5.0), 64);
        let (off, searches) = standoff(&chart, &line, (0.0, 1.0));
        assert!((off - bit).abs() < 1e-9, "{bit}: {off}");
        assert!(searches <= 1, "{bit}: {searches} searches");
    }
}

/// A circle over a ring that goes round both ways at once, through the point
/// where both seams cross.
#[test]
fn a_circle_through_both_seams_of_a_ring_is_on_it() {
    let (big, small) = (5.0, 1.5);
    let (around, tube) = (unit_circle(FRAC_PI_2), unit_circle(0.0));
    let row = |&([x, y], _): &([f64; 2], f64)| {
        tube.iter()
            .map(|&([a, b], _)| {
                let out = big + small * a;
                Point3::new(out * x, out * y, small * b)
            })
            .collect()
    };
    let weights = |c: &([f64; 2], f64)| tube.iter().map(|t| c.1 * t.1).collect();
    let ring = NurbsSurface::new(
        2,
        2,
        ROUND.to_vec(),
        ROUND.to_vec(),
        around.iter().map(row).collect(),
        around.iter().map(weights).collect(),
    );
    let chart = Chart::over(&ring.unwrap()).unwrap();
    let lean = (small / big).asin();
    let across = Vec3::new(lean.cos(), 0.0, lean.sin());
    let circle = circle(Y * small, across, Y, big);
    let (off, searches) = standoff(&chart, &circle, (0.0, TAU));
    assert!(off <= 1e-6, "{off}");
    assert!(searches <= 1, "{searches} searches");
}

/// A closed patch whose knots run on past its ends: its outer control points
/// do not meet at the seam.
#[test]
fn a_rim_goes_over_the_seam_of_an_unclamped_patch() {
    let knots: Vec<f64> = (0..15).map(f64::from).collect();
    let point = |k: usize, z: f64| {
        #[allow(clippy::cast_precision_loss)]
        let (sin, cos) = ((k % 8) as f64 * TAU / 8.0).sin_cos();
        Point3::new(2.0 * cos, 3.0 * sin, z)
    };
    let net = (0..11).map(|k| [-0.5, 5.5].map(|z| point(k, z)).to_vec());
    let ends = vec![0.0, 0.0, 1.0, 1.0];
    let weights = vec![vec![1.0; 2]; 11];
    let patch = NurbsSurface::new(3, 1, knots.clone(), ends, net.collect(), weights);
    let chart = Chart::over(&patch.unwrap()).unwrap();
    for start in 0..8 {
        let poles = (0..11).map(|k| point(k + start, 1.0)).collect();
        let rim = NurbsCurve::new(3, knots.clone(), poles, vec![1.0; 11]).unwrap();
        let (off, searches) = standoff(&chart, &Curve::Nurbs(Box::new(rim)), (3.0, 11.0));
        assert!(off <= 1e-6, "from {start}: {off}");
        assert!(searches <= 1, "from {start}: {searches} searches");
    }
}
