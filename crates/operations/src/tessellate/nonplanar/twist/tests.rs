//! Grids of twisted and untwisted patches.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::Point3;
use remus_topology::face::FaceSurface;

use super::super::sheared_chart::ShearedChart;
use super::{Cells, GridLines, Limits, Reader, Twist, chord_twists, grid_lines};

/// The bilinear patch on four corners, over knots `[0, k]`.
fn patch([a, b, c, d]: [[f64; 3]; 4], k: f64) -> NurbsSurface {
    let [a, b, c, d] = [a, b, c, d].map(|[x, y, z]| Point3::new(x, y, z));
    let knots = vec![0.0, 0.0, k, k];
    NurbsSurface::new(
        1,
        1,
        knots.clone(),
        knots,
        vec![vec![a, c], vec![b, d]],
        vec![vec![1.0; 2]; 2],
    )
    .unwrap()
}

/// A strip `height` tall between two segments of length 2 about the Z axis, the
/// upper turned by `turn`: its normal turns by as much along the axis, about it.
fn strip(turn: f64, height: f64, scale: f64, k: f64) -> NurbsSurface {
    let (s, c) = turn.sin_cos();
    let place = |x: f64, y: f64, z: f64| [x * scale, y * scale, z * scale];
    patch(
        [
            place(-1.0, 0.0, 0.0),
            place(1.0, 0.0, 0.0),
            place(-c, -s, height),
            place(c, s, height),
        ],
        k,
    )
}

fn grid(surface: &NurbsSurface, deflection: f64, turn: f64) -> Option<GridLines> {
    let ((u0, u1), (v0, v1)) = (surface.domain_u(), surface.domain_v());
    match grid_lines(surface, (u0, u1, v0, v1), (2, 2), deflection, turn) {
        Twist::Lines(lines) => Some(lines),
        Twist::Close | Twist::Slight => None,
    }
}

#[test]
fn a_patch_that_does_not_twist_keeps_its_grid() {
    // A square, a trapezium with a side leaning over, and a parallelogram.
    for corners in [
        [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [1., 1., 0.]],
        [[0., 0., 0.], [4., 0., 0.], [1., 1., 0.], [2., 1., 0.]],
        [[0., 0., 0.], [1., 0., 1.], [3., 1., 0.], [4., 1., 1.]],
    ] {
        assert!(grid(&patch(corners, 1.0), 1e-6, 1e-3).is_none());
    }
}

/// Lines of curvature bend and do not twist: a rational quarter cylinder and an
/// eighth of a ball, on the least grid, are left to the rules for bending.
#[test]
fn lines_of_curvature_do_not_twist() {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let arc = [([1.0, 0.0], 1.0), ([1.0, 1.0], w), ([0.0, 1.0], 1.0)];
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let row = |r: f64, z: f64, at: usize| {
        let ([x, y], _) = arc[at];
        Point3::new(r * x, r * y, z)
    };
    let cylinder = NurbsSurface::new(
        2,
        1,
        knots.clone(),
        vec![0.0, 0.0, 1.0, 1.0],
        (0..3)
            .map(|i| vec![row(1.0, 0.0, i), row(1.0, 3.0, i)])
            .collect(),
        arc.iter().map(|&(_, w)| vec![w, w]).collect(),
    )
    .unwrap();
    let ball = NurbsSurface::new(
        2,
        2,
        knots.clone(),
        knots,
        (0..3)
            .map(|i| arc.iter().map(|&([r, z], _)| row(r, z, i)).collect())
            .collect(),
        arc.iter()
            .map(|&(_, a)| arc.iter().map(|&(_, b)| a * b).collect())
            .collect(),
    )
    .unwrap();
    for surface in [cylinder, ball] {
        assert!(grid(&surface, 1e9, 0.05).is_none());
    }
}

#[test]
fn a_grid_follows_the_turn_wherever_it_is() {
    // Along the axis of the strip the normal turns by `turn` in all. Short of
    // opposite, nearly all of that is in the middle.
    let even = grid(&strip(1.0, 3.0, 1.0, 1.0), 1e9, 0.1).unwrap();
    assert!((11..=17).contains(&even.vs.len()), "{:?}", even.vs);
    let sharp = grid(&strip(3.1, 3.0, 1.0, 1.0), 1e9, 0.1).unwrap();
    assert!((33..=80).contains(&sharp.vs.len()), "{:?}", sharp.vs);
    let narrowest = |vs: &[f64]| vs.windows(2).map(|w| w[1] - w[0]).fold(1.0, f64::min);
    assert!(narrowest(&sharp.vs) < 0.02 && sharp.vs[1] > 0.02);
}

#[test]
fn a_grid_depends_on_neither_knots_nor_scale() {
    for (deflection, turn) in [(0.01, 0.0), (1e9, 0.1), (0.003, 0.2)] {
        let size = |grid: Option<GridLines>| grid.map(|g| (g.us.len(), g.vs.len()));
        let plain = size(grid(&strip(1.3, 3.0, 1.0, 1.0), deflection, turn));
        assert!(plain.is_some());
        for (scale, k) in [(1.0, 1e4), (1.0, 1e-4), (1e-2, 1.0), (1e2, 7.0)] {
            let other = grid(&strip(1.3, 3.0, scale, k), deflection * scale, turn);
            assert_eq!(size(other), plain, "scale {scale}, knots to {k}");
        }
    }
}

/// Two flat pieces that meet in a fold at a knot turn there and nowhere else:
/// more lines cannot help, and none are taken.
#[test]
fn a_fold_at_a_knot_is_no_twist() {
    let at = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    let folded = NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 0.4, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        vec![
            vec![at(0.0, 0.0, 0.0), at(0.0, 2.0, 0.0)],
            vec![at(1.0, 0.0, 0.0), at(2.0, 2.0, 0.0)],
            vec![at(1.0, 0.0, 3.0), at(2.0, 2.0, 3.0)],
        ],
        vec![vec![1.0; 2]; 3],
    )
    .unwrap();
    assert!(grid(&folded, 1e-3, 0.05).is_none());
}

/// A sheared chart counts its lines rather than placing them, from how they
/// bend. The surface here is `z = k s t` over that chart's own `s` and `t`: its
/// `u` lines are straight and its `v` lines bend, but neither line of the chart
/// does, and only the twist asks for any.
#[test]
fn a_sheared_grid_counts_the_twist() {
    let bounds = (0.0, 1.0, 0.0, 1.0);
    let outline = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
    let size = |k: f64, deflection: f64, turn: f64| {
        let at = |x: f64, y: f64, z: f64| Point3::new(x, y, k * z);
        let surface = NurbsSurface::new(
            1,
            2,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                vec![at(0.0, 0.0, 0.0), at(1.5, 0.5, 0.0), at(3.0, 1.0, 3.0)],
                vec![at(4.0, 0.0, 0.0), at(5.5, 0.5, 2.0), at(7.0, 1.0, 7.0)],
            ],
            vec![vec![1.0; 3]; 2],
        )
        .unwrap();
        let chart = ShearedChart::detect(&surface, bounds).unwrap();
        let grid = chart.grid(&surface, &outline, bounds, deflection, turn);
        (grid.n_s, grid.n_v, grid.twisted)
    };
    assert!(!size(0.0, 1e-3, 0.05).2);
    assert!(!size(0.07, 1.0, 0.0).2);
    // 0.07 * 7 * 1 over four deflections, and 0.07 * 7 rad across.
    let fine = size(0.07, 1e-3, 0.0);
    assert!(fine.2 && fine.0 * fine.1 >= 120, "{fine:?}");
    let turned = size(0.07, 1e9, 0.05);
    assert!(turned.2 && turned.0.max(turned.1) >= 8, "{turned:?}");
}

/// A cone's rulings carry one normal each. Where they meet it is lost, and the
/// rounding of the points there makes up another, which no halving brings
/// nearer to the first.
#[test]
fn a_side_collapsed_onto_a_point_does_not_twist() {
    let at = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    let cone = NurbsSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        vec![
            vec![at(3.0, 0.0, 0.0), at(0.0, 0.0, 5.0)],
            vec![at(3.0, 3.0, 0.0), at(1e-13, -2e-13, 5.0)],
            vec![at(0.0, 3.0, 0.0), at(3e-13, -3e-13, 5.0)],
        ],
        vec![vec![1.0; 2]; 3],
    )
    .unwrap();
    assert!(matches!(
        grid_lines(&cone, (0.0, 1.0, 0.0, 1.0), (16, 2), 1e9, 0.1),
        Twist::Slight
    ));
}

/// The parabolic trough `z = k x^2` bends across and is straight along. On a
/// sheared chart one parameter leans across it, and a cell read along that one
/// takes the bending for a twist.
#[test]
fn a_chord_on_a_sheared_chart_reads_the_cells_of_that_chart() {
    let k = 0.02;
    let (half, square) = ([0.0, 0.5, 1.0], [0.0, 0.0, 1.0]);
    let trough = |i: usize, j: usize| {
        let (u, v) = (half[i], half[j]);
        let z = 16.0 * square[i] + 24.0 * u * v + 9.0 * square[j];
        Point3::new(4.0 * u + 3.0 * v, v, k * z)
    };
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let surface = NurbsSurface::new(
        2,
        2,
        knots.clone(),
        knots,
        (0..3)
            .map(|i| (0..3).map(|j| trough(i, j)).collect())
            .collect(),
        vec![vec![1.0; 3]; 3],
    )
    .unwrap();
    let bounds = (0.0, 1.0, 0.0, 1.0);
    let limits = Limits {
        deflection: 0.02,
        angular: 0.0,
    };
    let chart = Cells::of(
        &FaceSurface::Nurbs(surface.clone()),
        &surface,
        bounds,
        limits,
    );
    let chord = ((0.4, 0.0), (1.0, 0.0), 2.4);
    let mut twists =
        |cells: &Cells| chord_twists(&mut Reader::new(&surface), cells, chord, bounds, limits);
    assert!(!twists(&chart));
    // The same cell upright in the parameters.
    let [(du, _), (_, dv)] = chart.at((0.5, 0.0));
    assert!(twists(&Cells::Even(du, dv)));
}
