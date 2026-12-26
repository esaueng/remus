//! Closing a B-spline edge curve onto its vertices.
//!
//! A STEP file may end an edge's curve a little short of the vertex, or past
//! it: CATIA V5 halves of a symmetric part each stop 1.5e-3 mm to their own
//! side of the plane between them. A miss within the uncertainty the file's
//! representation context declares is no contradiction, for the file says
//! that points that close are one point, but it can be more than an edge of
//! the arena may absorb. Then the curve is moved instead of the tolerance:
//! its control points take up the two misses in proportion to where they act
//! along the curve, so that it starts and ends on its vertices and no point
//! of it moves further than the larger miss.

use remus_math::context::DEFAULT_MAX_ENTITY_TOLERANCE;
use remus_math::nurbs::NurbsCurve;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;

/// The furthest an end may move, as a fraction of the distance between the
/// vertices. A shorter edge is not much longer than what it misses by, and
/// moving it could turn it around.
const MAX_MOVE_FRACTION: f64 = 0.1;

/// A curve moved to run from an edge's start vertex to its end vertex.
pub(super) struct ClosedCurve {
    pub(super) curve: NurbsCurve,
    /// How far the end at the start vertex moved, in millimetres.
    pub(super) start_moved_mm: f64,
    /// How far the end at the end vertex moved, in millimetres.
    pub(super) end_moved_mm: f64,
}

/// Move `curve` onto the vertices of its edge when its natural ends miss
/// them by more than an edge may absorb and by no more than `declared`, the
/// uncertainty of the representation context. `None` leaves the refusal of
/// the curve as written standing.
pub(super) fn close_onto_vertices(
    curve: &NurbsCurve,
    start: Point3,
    end: Point3,
    declared: f64,
) -> Option<ClosedCurve> {
    let (first, last) = curve.domain();
    let ends = [curve.evaluate(first), curve.evaluate(last)];
    let along = [start - ends[0], end - ends[1]];
    let against = [end - ends[0], start - ends[1]];
    let widest = |miss: &[remus_math::vec::Vec3; 2]| miss[0].length().max(miss[1].length());
    let within = |miss: f64| miss.is_finite() && miss <= declared;
    // Which way the edge runs must not be in doubt.
    let (moves, reversed) = match (within(widest(&along)), within(widest(&against))) {
        (true, false) => (along, false),
        (false, true) => (against, true),
        (true, true) | (false, false) => return None,
    };
    let moved = widest(&moves);
    if moved <= DEFAULT_MAX_ENTITY_TOLERANCE || moved > MAX_MOVE_FRACTION * (end - start).length() {
        return None;
    }

    let (degree, span) = (curve.degree(), last - first);
    let inverse_degree = 1.0 / f64::from(u32::try_from(degree).ok().filter(|&degree| degree > 0)?);
    let control_points = curve
        .control_points()
        .iter()
        .enumerate()
        .map(|(index, &point)| {
            // The Greville abscissa: where along the curve this point acts.
            let knots = curve.knots().get(index + 1..=index + degree)?;
            let at = (knots.iter().sum::<f64>() * inverse_degree - first) / span;
            Some(point + moves[0] * (1.0 - at) + moves[1] * at)
        })
        .collect::<Option<Vec<_>>>()?;
    let closed = NurbsCurve::new(
        degree,
        curve.knots().to_vec(),
        control_points,
        curve.weights().to_vec(),
    )
    .ok()?;
    let targets = if reversed { [end, start] } else { [start, end] };
    let linear = Tolerance::new().linear;
    let lands = |at: f64, target: Point3| (closed.evaluate(at) - target).length() <= linear;
    if !lands(first, targets[0]) || !lands(last, targets[1]) {
        return None;
    }
    let (at_first, at_last) = (moves[0].length(), moves[1].length());
    let (start_moved_mm, end_moved_mm) = if reversed {
        (at_last, at_first)
    } else {
        (at_first, at_last)
    };
    Some(ClosedCurve {
        curve: closed,
        start_moved_mm,
        end_moved_mm,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use remus_math::nurbs::NurbsCurve;
    use remus_math::vec::{Point3, Vec3};

    use super::close_onto_vertices;

    /// An S of two cubic spans, 30 mm long.
    fn curve() -> NurbsCurve {
        NurbsCurve::new(
            3,
            vec![2.0, 2.0, 2.0, 2.0, 5.0, 7.0, 7.0, 7.0, 7.0],
            [
                (0.0, 0.0),
                (6.0, 4.0),
                (15.0, 0.0),
                (24.0, -4.0),
                (30.0, 0.0),
            ]
            .map(|(x, y)| Point3::new(x, y, 1.0))
            .to_vec(),
            vec![1.0; 5],
        )
        .unwrap()
    }

    #[test]
    fn a_curve_takes_up_the_misses_at_its_ends_and_nowhere_moves_further() {
        let curve = curve();
        let start = Point3::new(-0.003, 0.0, 1.0);
        let end = Point3::new(30.0, 0.001, 1.0);
        for reversed in [false, true] {
            let (from, to) = if reversed { (end, start) } else { (start, end) };
            let closed = close_onto_vertices(&curve, from, to, 0.005).unwrap();
            let expected = if reversed {
                (0.001, 0.003)
            } else {
                (0.003, 0.001)
            };
            assert!((closed.start_moved_mm - expected.0).abs() < 1e-12);
            assert!((closed.end_moved_mm - expected.1).abs() < 1e-12);
            assert!((closed.curve.evaluate(2.0) - start).length() < 1e-12);
            assert!((closed.curve.evaluate(7.0) - end).length() < 1e-12);
            for step in 0..=50 {
                let at = 0.1f64.mul_add(f64::from(step), 2.0);
                let moved = closed.curve.evaluate(at) - curve.evaluate(at);
                let share = f64::from(step) / 50.0;
                let expected = Vec3::new(-0.003 * (1.0 - share), 0.001 * share, 0.0);
                assert!((moved - expected).length() < 1e-12, "{at}: {moved:?}");
            }
        }
    }

    #[test]
    fn only_a_miss_the_file_declares_is_taken_up() {
        let curve = curve();
        let end = Point3::new(30.0, 0.0, 1.0);
        let close = |x: f64, declared: f64| {
            close_onto_vertices(&curve, Point3::new(x, 0.0, 1.0), end, declared).is_some()
        };
        assert!(close(-0.003, 0.0031));
        assert!(!close(-0.003, 0.0029));
        // What an edge may absorb is left to it.
        assert!(!close(-0.000_09, 0.005));
        // Neither end of a curve this coarse is nearer to one vertex.
        assert!(!close(-0.003, 40.0));
        // Too much for an edge of this length.
        assert!(!close(-4.0, 5.0));
        assert!(close(-2.0, 5.0));
    }
}
