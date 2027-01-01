//! Grids of twisted and untwisted patches.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::Point3;
use remus_topology::face::FaceSurface;

use super::super::sheared_chart::ShearedChart;
use super::{
    Cells, GridLines, Limits, MOST_POINTS, Reader, Twist, chord_twists, folds, grid_lines,
    twists_on_chart,
};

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
/// The tolerances alone set how many intervals a grid is asked to start with. One
/// past the points a face is brought to is not laid out: of the first of these the
/// points alone took 96 GiB, and the count of the others is no number.
#[test]
fn a_grid_past_the_work_limit_is_not_laid_out() {
    let twisted = patch(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.1],
            [0.0, 1.0, 0.1],
            [1.0, 1.0, 1.2],
        ],
        1.0,
    );
    for size in [
        (65_536, 65_536),
        (1, MOST_POINTS),
        (MOST_POINTS, 1),
        (1, usize::MAX),
        (usize::MAX, usize::MAX),
    ] {
        let grid = grid_lines(&twisted, (0.0, 1.0, 0.0, 1.0), size, 1e-5, 1e-6);
        assert!(matches!(grid, Twist::Close), "{size:?}");
    }
    // And one that starts out within it stays so, however fine the limits.
    for size in [(1, 1), (400, 400), (4, 40_000)] {
        match grid_lines(&twisted, (0.0, 1.0, 0.0, 1.0), size, 1e-12, 1e-9) {
            Twist::Lines(GridLines { us, vs }) => {
                assert!(us.len() * vs.len() <= MOST_POINTS, "{size:?}");
            }
            Twist::Close => {}
            Twist::Slight => panic!("{size:?}: taken for flat"),
        }
    }
}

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

/// A sheared chart counts its lines from how they bend. The surface here is
/// `z = k s t` over that chart's own `s` and `t`: neither line of it bends, and
/// what the twist asks for is left to the triangles.
#[test]
fn a_twist_on_a_sheared_chart_is_seen() {
    let bounds = (0.0, 1.0, 0.0, 1.0);
    let outline = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
    let twists = |k: f64, deflection: f64, turn: f64| {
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
        twists_on_chart(&surface, bounds, &chart.cell(&grid), (deflection, turn))
    };
    assert!(!twists(0.0, 1e-3, 0.05));
    assert!(!twists(0.07, 10.0, 0.0));
    assert!(twists(0.07, 1e-3, 0.0));
    assert!(twists(0.07, 1e9, 0.05));
}

/// A circle swept along a line that leans far over (an oblique cylinder): the
/// normal turns about the circle's chords, and flat strips fit it all the same.
#[test]
fn an_oblique_cylinder_does_not_twist() {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    for height in [1.0, 0.1, 0.01] {
        let arc = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let surface = NurbsSurface::new(
            1,
            2,
            vec![0.0, 0.0, 1.0, 1.0],
            knots.clone(),
            [0.0, 1.0]
                .map(|t| arc.map(|[x, y]| Point3::new(x + t, y, t * height)).to_vec())
                .to_vec(),
            vec![vec![1.0, w, 1.0]; 2],
        )
        .unwrap();
        assert!(grid(&surface, 1e9, 0.05).is_none(), "height {height}");
        assert!(!folds(&surface, (0.0, 1.0, 0.0, 1.0)), "height {height}");
    }
}

/// An edge on the axis of a revolution sweeps a wall without width. Its normals
/// are rounding, and read as twist they took a hundred thousand triangles.
#[test]
fn a_wall_without_width_does_not_twist() {
    let noise = |i: u32, j: u32| f64::from((7 * i + 3 * j) % 5) * 1e-14;
    let surface = NurbsSurface::new(
        1,
        2,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        (0..2)
            .map(|i| {
                let z = 2.0 * f64::from(i);
                (0..3)
                    .map(|j| Point3::new(noise(i, j), noise(j, i + 1), z))
                    .collect()
            })
            .collect(),
        vec![vec![1.0, 0.9, 1.0]; 2],
    )
    .unwrap();
    assert!(grid(&surface, 0.01, 0.5).is_none());
}

/// Uneven weights bring all evenly spaced parameters into one corner of the
/// patch, where it hardly turns. Its corners still show the twist.
#[test]
fn uneven_weights_do_not_hide_a_twist() {
    let plain = strip(1.1, 3.0, 1.0, 1.0);
    for [a, b, c, d] in [
        [1.0, 100.0, 100.0, 1e4],
        [1.0, 1e4, 1e4, 1e8],
        [1.0, 1.0, 1.0, 100.0],
    ] {
        let weights = vec![vec![a, b], vec![c, d]];
        let surface = NurbsSurface::new(
            1,
            1,
            plain.knots_u().to_vec(),
            plain.knots_v().to_vec(),
            plain.control_points().to_vec(),
            weights,
        )
        .unwrap();
        for (deflection, turn) in [(0.01, 0.0), (1e9, 0.12)] {
            let lines = grid(&surface, deflection, turn);
            assert!(lines.is_some(), "weights {a} {b} {c} {d}");
        }
    }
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
    let limits = Limits::new(0.02, 0.0);
    let chart = Cells::of(
        &FaceSurface::Nurbs(surface.clone()),
        &surface,
        bounds,
        (0.02, 0.0),
    )
    .unwrap();
    let chord = ((0.4, 0.0), (1.0, 0.0), 2.4);
    let twists =
        |cells: &Cells| chord_twists(&mut Reader::new(&surface), cells, chord, bounds, limits);
    assert!(!twists(&chart));
    // The same cell upright in the parameters.
    let [(du, _), (_, dv)] = chart.at((0.5, 0.0));
    assert!(twists(&Cells::Even(du, dv)));
}
