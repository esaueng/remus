//! The strip a chamfer takes off a cap, proven simple.
//!
//! The strip along a closed outline is every point within `width` of it on
//! its left, measured square to it. A chamfer's cut covers it once exactly
//! when no two of its rulings meet, and the cut stays on the cap exactly when
//! the strip reaches no other boundary. Both are read from the outline's own
//! rational Bézier pieces in the cap's plane, never from samples:
//!
//! * The rulings of one stretch do not cross while the outline's curvature
//!   toward the strip stays under `1 / width`. With `H` the homogeneous
//!   curve, `A / W²` its derivative and `D = det(H, H′, H″)`, that is
//!   `|A|³ > width · D · W³`: with `|A|` bounded below by its part along the
//!   stretch's middle direction, the difference is one polynomial, bounded by
//!   its Bernstein coefficients.
//! * Two stretches of such an outline share no point of the strip when the
//!   outline between them turns through less than a quarter turn: going from
//!   one point to the other runs along the parallel curve, whose tangents
//!   stay within a cone about one direction, and then along a normal, within
//!   the same cone about the direction square to it, and the two never
//!   cancel. When it turns one way only, less than half a turn does: for a
//!   curve bending toward the strip `G₂ − G₁ + width (n₂ − n₁)` is a positive
//!   sum of the tangents between the two, and no such sum is
//!   `(width − s₂) n₂ − (width − s₁) n₁`; away from it likewise.
//! * Any other two are kept apart by a line between hulls that hold them.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::compact_sort::CompactSort;
use remus_math::vec::Vec2;

/// A control point `(w x, w y, w)` in the cap's plane.
pub(super) type Flat = [f64; 3];

/// Halvings of one stretch, or of one obstacle against it.
const MAX_DEPTH: u32 = 40;
/// Stretches one outline may take, and pairs of hulls compared.
const MAX_CELLS: usize = 1024;
const MAX_PAIRS: usize = 4_000_000;
/// The widest cone of tangents one stretch spans.
const CELL_TURN: f64 = 0.35;
/// How far under a quarter and a half turn the angle rules are applied.
const TURN_MARGIN: f64 = 1e-6;

/// Something the strip has to miss, in the cap's plane.
pub(super) enum Obstacle {
    /// A rational Bézier piece of a boundary.
    Curve(Vec<Flat>),
    /// Points whose hull holds it.
    Hull(Vec<Vec2>),
}

/// A stretch of the outline whose own part of the strip is simple.
#[derive(Clone)]
struct Cell {
    net: Vec<Flat>,
    /// The tangents' angles, measured from the first one.
    low: f64,
    high: f64,
    /// Whether the outline never bends away from the strip, or never toward.
    toward: bool,
    away: bool,
    /// The corners of a convex polygon holding the stretch's strip.
    hull: Vec<Vec2>,
    depth: u32,
}

fn cross(a: Vec2, b: Vec2) -> f64 {
    a.x().mul_add(b.y(), -(a.y() * b.x()))
}

fn point(at: &Flat) -> Vec2 {
    Vec2::new(at[0] / at[2], at[1] / at[2])
}

/// The two halves of a piece, by de Casteljau's triangle at its middle.
fn halve(net: &[Flat]) -> (Vec<Flat>, Vec<Flat>) {
    let mut row = net.to_vec();
    let (mut left, mut right) = (Vec::with_capacity(row.len()), Vec::with_capacity(row.len()));
    while let (Some(&first), Some(&last)) = (row.first(), row.last()) {
        left.push(first);
        right.push(last);
        row = row
            .windows(2)
            .map(|pair| std::array::from_fn(|k| 0.5 * (pair[0][k] + pair[1][k])))
            .collect();
    }
    right.reverse();
    (left, right)
}

/// The Bernstein coefficients of a derivative.
fn derivative(a: &[f64]) -> Vec<f64> {
    #[allow(clippy::cast_precision_loss)]
    let degree = (a.len() - 1) as f64;
    if a.len() < 2 {
        return vec![0.0];
    }
    a.windows(2)
        .map(|pair| degree * (pair[1] - pair[0]))
        .collect()
}

/// The Bernstein coefficients of a product.
fn product(a: &[f64], b: &[f64]) -> Vec<f64> {
    let row = |n: usize| {
        let mut row = vec![1.0_f64; n + 1];
        for k in 1..=n {
            #[allow(clippy::cast_precision_loss)]
            let next = row[k - 1] * (n + 1 - k) as f64 / k as f64;
            row[k] = next;
        }
        row
    };
    let (m, n) = (a.len() - 1, b.len() - 1);
    let (of_a, of_b, of_all) = (row(m), row(n), row(m + n));
    let mut out = vec![0.0; m + n + 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            out[i + j] += of_a[i] * of_b[j] * x * y;
        }
    }
    for (value, &by) in out.iter_mut().zip(&of_all) {
        *value /= by;
    }
    out
}

fn minus(a: &[f64], b: &[f64]) -> Vec<f64> {
    a.iter().zip(b).map(|(x, y)| x - y).collect()
}

fn largest(a: &[f64]) -> f64 {
    a.iter().fold(0.0, |most, x| most.max(x.abs()))
}

/// What one look at a stretch settles.
enum Look {
    /// The stretch.
    Read(Cell),
    /// Its rulings cross.
    Folds,
    /// Nothing yet.
    Halve,
}

/// Read a stretch's cone of tangents, its bend and its strip's hull.
fn look(net: &[Flat], width: f64, depth: u32) -> Look {
    let Some(anchor) = net.first().map(point) else {
        return Look::Folds;
    };
    // Read from its own first point, so nothing cancels but its own size.
    let x: Vec<f64> = net.iter().map(|p| p[0] - anchor.x() * p[2]).collect();
    let y: Vec<f64> = net.iter().map(|p| p[1] - anchor.y() * p[2]).collect();
    let w: Vec<f64> = net.iter().map(|p| p[2]).collect();
    let (dx, dy, dw) = (derivative(&x), derivative(&y), derivative(&w));
    let ax = minus(&product(&dx, &w), &product(&x, &dw));
    let ay = minus(&product(&dy, &w), &product(&y, &dw));
    let along: Vec<Vec2> = ax.iter().zip(&ay).map(|(&x, &y)| Vec2::new(x, y)).collect();
    let sum = along.iter().fold(Vec2::new(0.0, 0.0), |sum, &a| sum + a);
    let Ok(mid) = sum.normalize() else {
        return Look::Halve;
    };
    let turn = |a: Vec2| cross(mid, a).atan2(mid.dot(a));
    let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut slowest = f64::INFINITY;
    for &a in &along {
        low = low.min(turn(a));
        high = high.max(turn(a));
        slowest = slowest.min(mid.dot(a));
    }
    // D = det(H, H′, H″), positive where the outline bends to its left.
    let bend = if net.len() < 3 {
        vec![0.0]
    } else {
        let (ddx, ddy, ddw) = (derivative(&dx), derivative(&dy), derivative(&dw));
        let one = product(&x, &minus(&product(&dy, &ddw), &product(&dw, &ddy)));
        let two = product(&y, &minus(&product(&dw, &ddx), &product(&dx, &ddw)));
        let three = product(&w, &minus(&product(&dx, &ddy), &product(&dy, &ddx)));
        (0..one.len()).map(|k| one[k] + two[k] + three[k]).collect()
    };
    let size = largest(&dx)
        .max(largest(&dy))
        .max(largest(&dw) * largest(&x).max(largest(&y)));
    #[allow(clippy::cast_precision_loss)]
    let noise = 256.0 * f64::EPSILON * (net.len() * net.len()) as f64 * size * size * largest(&w);
    let most = bend.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let least = bend.iter().copied().fold(f64::INFINITY, f64::min);
    let heaviest = largest(&w);
    if !(noise.is_finite() && most.is_finite() && least.is_finite() && slowest.is_finite()) {
        return Look::Folds;
    }
    // At either end the comparison is exact: a fold there is a fold.
    for (a, d, w) in [
        (along.first(), bend.first(), w.first()),
        (along.last(), bend.last(), w.last()),
    ] {
        let (Some(&a), Some(&d), Some(&w)) = (a, d, w) else {
            return Look::Folds;
        };
        if a.length().powi(3) <= width * (d - noise) * w.powi(3) {
            return Look::Folds;
        }
    }
    // Everywhere between, by the coefficients of the difference: with `a` the
    // derivative along the middle direction, `|A| ≥ a` there.
    let ahead: Vec<f64> = along.iter().map(|&a| mid.dot(a)).collect();
    let cube = |of: &[f64]| product(&product(of, of), of);
    let (ahead, bent) = (cube(&ahead), product(&bend, &cube(&w)));
    let allowed = 1e-9 * largest(&ahead) + width * noise * heaviest.powi(3);
    let regular = slowest > 0.0
        && if net.len() < 3 {
            true
        } else {
            ahead.len() == bent.len()
                && ahead
                    .iter()
                    .zip(&bent)
                    .all(|(&a, &d)| width.mul_add(-d, a) > allowed)
        };
    if !regular || high - low > CELL_TURN {
        return Look::Halve;
    }
    // The normals the strip runs out along, and the corner that holds the
    // arc of their ends.
    let out = |angle: f64, length: f64| {
        let (sin, cos) = angle.sin_cos();
        let way = Vec2::new(
            mid.x().mul_add(cos, -(mid.y() * sin)),
            mid.y().mul_add(cos, mid.x() * sin),
        );
        Vec2::new(-way.y(), way.x()) * length
    };
    let reach = width * (1.0 + 1e-12);
    let half = 0.5 * (high - low);
    let ways = [
        Vec2::new(0.0, 0.0),
        out(low, reach),
        out(0.5 * (low + high), reach / half.cos()),
        out(high, reach),
    ];
    let corners: Vec<Vec2> = net
        .iter()
        .flat_map(|p| ways.iter().map(move |&way| point(p) + way))
        .collect();
    let start = along.first().map_or(0.0, |&a| turn(a));
    Look::Read(Cell {
        net: net.to_vec(),
        low: low - start,
        high: high - start,
        toward: least >= -noise,
        away: most <= noise,
        hull: hull(corners),
        depth,
    })
}

/// The convex hull's corners in order (Andrew's monotone chain).
fn hull(mut points: Vec<Vec2>) -> Vec<Vec2> {
    points.compact_sort_by(|a, b| a.x().total_cmp(&b.x()).then(a.y().total_cmp(&b.y())));
    if points.len() < 3 {
        return points;
    }
    let mut corners: Vec<Vec2> = Vec::with_capacity(points.len());
    let mut chain = |points: &mut dyn Iterator<Item = Vec2>| {
        let base = corners.len();
        for at in points {
            while corners.len() >= base + 2
                && cross(
                    corners[corners.len() - 1] - corners[corners.len() - 2],
                    at - corners[corners.len() - 1],
                ) <= 0.0
            {
                corners.pop();
            }
            corners.push(at);
        }
        corners.pop();
    };
    chain(&mut points.iter().copied());
    chain(&mut points.iter().rev().copied());
    corners
}

/// Whether a line keeps the two point sets more than `margin` apart. The
/// directions tried are square to the sides of either and between their
/// middles; without one of them nothing is proven.
fn apart(a: &[Vec2], b: &[Vec2], margin: f64) -> bool {
    let middle = |points: &[Vec2]| {
        let sum = points.iter().fold(Vec2::new(0.0, 0.0), |sum, &at| sum + at);
        #[allow(clippy::cast_precision_loss)]
        let count = points.len() as f64;
        sum * (1.0 / count)
    };
    let sides = |points: &[Vec2]| -> Vec<Vec2> {
        (0..points.len())
            .map(|i| points[(i + 1) % points.len()] - points[i])
            .map(|side| Vec2::new(side.y(), -side.x()))
            .collect()
    };
    let between = middle(b) - middle(a);
    std::iter::once(between)
        .chain(sides(a))
        .chain(sides(b).into_iter().map(|way| way * -1.0))
        .filter_map(|way| way.normalize().ok())
        .any(|way| {
            let far = a
                .iter()
                .map(|at| at.dot(way))
                .fold(f64::NEG_INFINITY, f64::max);
            let near = b.iter().map(|at| at.dot(way)).fold(f64::INFINITY, f64::min);
            near - far > margin
        })
}

/// A piece of the outline as stretches whose own strip is simple, in order.
fn stretches(net: &[Flat], width: f64, depth: u32) -> Option<Vec<Cell>> {
    let mut done = Vec::new();
    let mut left = vec![(net.to_vec(), depth)];
    while let Some((net, depth)) = left.pop() {
        match look(&net, width, depth) {
            Look::Read(cell) => done.push(cell),
            Look::Folds => return None,
            Look::Halve => {
                (depth < MAX_DEPTH && done.len() + left.len() < MAX_CELLS).then_some(())?;
                let (one, two) = halve(&net);
                left.push((two, depth + 1));
                left.push((one, depth + 1));
            }
        }
    }
    Some(done)
}

/// Prove the strip `width` wide on the left of the closed outline `pieces`
/// covers its points once and stays more than `margin` from every obstacle.
/// Consecutive pieces have to share their tangent to within `kink`. Returns
/// how often the outline turns round, `1.0` counter-clockwise.
pub(super) fn proven(
    pieces: &[Vec<Flat>],
    width: f64,
    obstacles: &[Obstacle],
    margin: f64,
    kink: f64,
) -> Option<f64> {
    let mut cells = Vec::new();
    for net in pieces {
        cells.extend(stretches(net, width, 0)?);
        (cells.len() <= MAX_CELLS).then_some(())?;
    }
    let (mut angles, turns) = laid_out(&cells, kink)?;
    let whole = turns / TAU;
    ((whole.abs() - 1.0).abs() < 1e-6).then_some(())?;

    let mut pairs = 0;
    // Stretches too coarse to be told apart are halved, and all looked at
    // again.
    loop {
        let split = entangled(&cells, &angles, turns, margin, &mut pairs)?;
        if !split.contains(&true) {
            break;
        }
        let mut finer = Vec::with_capacity(2 * cells.len());
        for (cell, split) in cells.into_iter().zip(split) {
            if split {
                (cell.depth < MAX_DEPTH).then_some(())?;
                let (one, two) = halve(&cell.net);
                finer.extend(stretches(&one, width, cell.depth + 1)?);
                finer.extend(stretches(&two, width, cell.depth + 1)?);
            } else {
                finer.push(cell);
            }
        }
        cells = finer;
        (cells.len() <= MAX_CELLS).then_some(())?;
        angles = laid_out(&cells, kink)?.0;
    }
    for obstacle in obstacles {
        for cell in &cells {
            misses(cell, obstacle, width, margin, &mut pairs)?;
        }
    }
    Some(whole.round())
}

/// The direction of a piece at its start or its end.
fn tangent(net: &[Flat], end: bool) -> Option<Vec2> {
    let n = net.len();
    let (from, to) = if end { (n - 2, n - 1) } else { (0, 1) };
    (point(net.get(to)?) - point(net.get(from)?))
        .normalize()
        .ok()
}

/// Each stretch's range of tangent angles, continued from one to the next, and
/// the whole turn made.
fn laid_out(cells: &[Cell], kink: f64) -> Option<(Vec<(f64, f64)>, f64)> {
    let mut at = 0.0;
    let mut angles = Vec::with_capacity(cells.len());
    for (index, cell) in cells.iter().enumerate() {
        angles.push((at + cell.low, at + cell.high));
        let next = &cells[(index + 1) % cells.len()];
        let (first, last) = (tangent(&cell.net, false)?, tangent(&cell.net, true)?);
        let on = tangent(&next.net, false)?;
        let turn = cross(last, on).atan2(last.dot(on));
        (turn.abs() <= kink).then_some(())?;
        at += cross(first, last).atan2(first.dot(last)) + turn;
    }
    Some((angles, at))
}

/// Which stretches cannot be told from another yet.
fn entangled(
    cells: &[Cell],
    angles: &[(f64, f64)],
    turns: f64,
    margin: f64,
    pairs: &mut usize,
) -> Option<Vec<bool>> {
    let count = cells.len();
    // The pairs one of the two angle rules settles, going either way round.
    let mut settled = vec![false; count * count];
    for i in 0..count {
        let (mut low, mut high) = angles[i];
        let (mut toward, mut away) = (cells[i].toward, cells[i].away);
        for step in 1..count {
            let j = (i + step) % count;
            let lap = if i + step < count { 0.0 } else { turns };
            low = low.min(angles[j].0 + lap);
            high = high.max(angles[j].1 + lap);
            toward &= cells[j].toward;
            away &= cells[j].away;
            let spread = high - low;
            if spread < FRAC_PI_2 - TURN_MARGIN || ((toward || away) && spread < PI - TURN_MARGIN) {
                settled[i * count + j] = true;
                settled[j * count + i] = true;
            } else if !toward && !away {
                break;
            }
        }
    }
    let mut split = vec![false; count];
    for i in 0..count {
        for j in i + 1..count {
            if settled[i * count + j] {
                continue;
            }
            *pairs += 1;
            (*pairs <= MAX_PAIRS).then_some(())?;
            if !apart(&cells[i].hull, &cells[j].hull, margin) {
                split[i] = true;
                split[j] = true;
            }
        }
    }
    Some(split)
}

/// A stretch, the points that hold an obstacle's part and its curve where it
/// has one, and how often either was halved.
type Against = (Cell, Vec<Vec2>, Option<Vec<Flat>>, u32);

/// Prove one stretch's strip clear of one obstacle, halving either.
fn misses(
    cell: &Cell,
    obstacle: &Obstacle,
    width: f64,
    margin: f64,
    pairs: &mut usize,
) -> Option<()> {
    let extent = |points: &[Vec2]| {
        points.first().map_or(0.0, |&first| {
            points
                .iter()
                .map(|&at| (at - first).length())
                .fold(0.0, f64::max)
        })
    };
    let whole = match obstacle {
        Obstacle::Curve(net) => (net.iter().map(point).collect(), Some(net.clone())),
        Obstacle::Hull(points) => (points.clone(), None),
    };
    let mut left: Vec<Against> = vec![(cell.clone(), whole.0, whole.1, 0)];
    while let Some((cell, points, net, depth)) = left.pop() {
        *pairs += 1;
        (*pairs <= MAX_PAIRS).then_some(())?;
        if apart(&cell.hull, &hull(points.clone()), margin) {
            continue;
        }
        (depth < MAX_DEPTH).then_some(())?;
        let own: Vec<Vec2> = cell.net.iter().map(point).collect();
        // A segment is its own hull: halving it gains nothing on a line, but
        // tells a long one from a short stretch.
        match net {
            Some(net) if extent(&points) >= extent(&own) => {
                let (one, two) = halve(&net);
                for half in [one, two] {
                    left.push((
                        cell.clone(),
                        half.iter().map(point).collect(),
                        Some(half),
                        depth + 1,
                    ));
                }
            }
            net => {
                (cell.depth < MAX_DEPTH).then_some(())?;
                let (one, two) = halve(&cell.net);
                for half in [one, two] {
                    for part in stretches(&half, width, cell.depth + 1)? {
                        left.push((part, points.clone(), net.clone(), depth + 1));
                    }
                }
            }
        }
    }
    Some(())
}

/// The widest angle between two tangents of a smooth curve, when it can be
/// read.
pub(super) fn spread(pieces: &[Vec<Flat>], kink: f64) -> Option<f64> {
    let mut cells = Vec::new();
    for net in pieces {
        cells.extend(stretches(net, 0.0, 0)?);
    }
    // The last stretch does not run into the first: its angles stand.
    let mut at = 0.0;
    let (mut low, mut high) = (0.0_f64, 0.0_f64);
    for (index, cell) in cells.iter().enumerate() {
        low = low.min(at + cell.low);
        high = high.max(at + cell.high);
        let (first, last) = (tangent(&cell.net, false)?, tangent(&cell.net, true)?);
        at += cross(first, last).atan2(first.dot(last));
        if let Some(next) = cells.get(index + 1) {
            let on = tangent(&next.net, false)?;
            let turn = cross(last, on).atan2(last.dot(on));
            (turn.abs() <= kink).then_some(())?;
            at += turn;
        }
    }
    Some(high - low)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::f64::consts::FRAC_1_SQRT_2;

    use super::*;

    /// An ellipse's four quarters, counter-clockwise, or run the other way.
    fn ellipse(a: f64, b: f64, clockwise: bool) -> Vec<Vec<Flat>> {
        let ends = [[a, 0.0], [0.0, b], [-a, 0.0], [0.0, -b]];
        let tips = [[a, b], [-a, b], [-a, -b], [a, -b]];
        let w = FRAC_1_SQRT_2;
        let mut pieces: Vec<Vec<Flat>> = (0..4)
            .map(|i| {
                let (from, tip, to) = (ends[i], tips[i], ends[(i + 1) % 4]);
                vec![
                    [from[0], from[1], 1.0],
                    [tip[0] * w, tip[1] * w, w],
                    [to[0], to[1], 1.0],
                ]
            })
            .collect();
        if clockwise {
            pieces.reverse();
            for piece in &mut pieces {
                piece.reverse();
            }
        }
        pieces
    }

    fn proves(pieces: &[Vec<Flat>], width: f64, obstacles: &[Obstacle]) -> Option<f64> {
        proven(pieces, width, obstacles, 1e-7, 1e-8)
    }

    /// Inside, the strip folds past the tightest bend, `b² / a`; outside it
    /// never does.
    #[test]
    fn a_strip_folds_where_the_outline_bends_tighter_than_it_is_wide() {
        for (a, b) in [
            (5.0, 5.0),
            (5.0, 4.0),
            (10.0, 6.0),
            (1e3, 7e2),
            (1e-2, 6e-3),
        ] {
            let tightest = b * b / a;
            let inside = ellipse(a, b, false);
            assert_eq!(proves(&inside, tightest * (1.0 - 1e-3), &[]), Some(1.0));
            assert_eq!(proves(&inside, tightest * (1.0 + 1e-6), &[]), None);
            let outside = ellipse(a, b, true);
            assert_eq!(proves(&outside, 3.0 * a, &[]), Some(-1.0));
        }
    }

    /// Two parallel sides nearer than twice the width: each bends gently, but
    /// their strips overlap.
    #[test]
    fn strips_from_opposite_sides_may_not_overlap() {
        // A long lens-like loop with soft ends: a stadium of radius two.
        let w = FRAC_1_SQRT_2;
        let line =
            |from: [f64; 2], to: [f64; 2]| vec![[from[0], from[1], 1.0], [to[0], to[1], 1.0]];
        let turn = |from: [f64; 2], tip: [f64; 2], to: [f64; 2]| {
            vec![
                [from[0], from[1], 1.0],
                [tip[0] * w, tip[1] * w, w],
                [to[0], to[1], 1.0],
            ]
        };
        let pieces = [
            line([-9.0, -2.0], [9.0, -2.0]),
            turn([9.0, -2.0], [11.0, -2.0], [11.0, 0.0]),
            turn([11.0, 0.0], [11.0, 2.0], [9.0, 2.0]),
            line([9.0, 2.0], [-9.0, 2.0]),
            turn([-9.0, 2.0], [-11.0, 2.0], [-11.0, 0.0]),
            turn([-11.0, 0.0], [-11.0, -2.0], [-9.0, -2.0]),
        ];
        assert_eq!(proves(&pieces, 1.999, &[]), Some(1.0));
        assert_eq!(proves(&pieces, 2.001, &[]), None);
        // A corner is no smooth outline.
        let square = [
            line([0.0, 0.0], [9.0, 0.0]),
            line([9.0, 0.0], [9.0, 9.0]),
            line([9.0, 9.0], [0.0, 9.0]),
            line([0.0, 9.0], [0.0, 0.0]),
        ];
        assert_eq!(proves(&square, 0.1, &[]), None);
    }

    /// Obstacles just out of the strip and just in it, by hull and by curve.
    #[test]
    fn an_obstacle_has_to_keep_off_the_strip() {
        let circle = ellipse(5.0, 5.0, false);
        for (hair, clear) in [(1e-3, true), (1e-6, true), (-1e-6, false), (-1e-3, false)] {
            // The strip runs from five to four.
            for angle in [0.0, 0.7, 2.0, 4.4_f64] {
                let r = 4.0 - hair;
                let way = Vec2::new(angle.cos(), angle.sin());
                let far = way * r + Vec2::new(-way.y(), way.x()) * 0.1;
                let hull = Obstacle::Hull(vec![way * r, way * 3.0, far * 0.9]);
                assert_eq!(proves(&circle, 1.0, &[hull]).is_some(), clear, "{hair}");
                let inner = ellipse(r, r, true);
                let inner = inner.into_iter().map(Obstacle::Curve).collect::<Vec<_>>();
                assert_eq!(proves(&circle, 1.0, &inner).is_some(), clear, "{hair}");
            }
        }
    }

    #[test]
    fn a_curve_turns_as_far_as_its_tangents_do() {
        let half = &ellipse(10.0, 6.0, false)[..2];
        assert!((spread(half, 1e-8).unwrap() - PI).abs() < 1e-3);
        assert!((spread(&half[..1], 1e-8).unwrap() - FRAC_PI_2).abs() < 1e-3);
    }
}
