//! Where the correspondence between two sections starts when the caller names
//! no connections.
//!
//! Point `i` of one section is joined to point `i + shift` of the next, and an
//! outline may be drawn from anywhere, so the shift has to be found. The one
//! taken makes the squared lengths of the joining lines add up to the least,
//! with the sections' centres brought together and the planes laid parallel by
//! the smallest turn that does it. For points `p` and `q` about their centres
//! that sum is `Σ|p|² + Σ|q|² − 2 Σ p·q`, and only the last term depends on the
//! shift, so the shifts are compared by
//!
//! ```text
//! closeness = Σ p·q / √(Σ|p|² · Σ|q|²)
//! ```
//!
//! It is the cosine of the angle between two sections that differ by a turn,
//! and does not change when either is moved, tilted or scaled.
//!
//! A square and the same square turned by 45° have two best shifts, which
//! rounding would choose between. Shifts within [`TIE`] of the best therefore
//! count as equally good. Of those the caller's own order is kept if it is
//! one, else the first is taken, going round from the caller's start.

use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};

use crate::winding::{newell_normal, polygon_centroid};

/// Closeness below the best that still counts as equally good. It is far above
/// rounding, and far below the 1 − cos(2π/n) that one step costs among `n`
/// points spread round a circle, for any `n` under 4000.
const TIE: f64 = 1e-6;

/// Whether the section's points are told apart by more than their tolerance.
/// A section drawn to stand for a point turns nothing that can be seen.
const LEAST_REACH: f64 = 100.0;

/// A section's points about their centre, and the unit normal they wind
/// about. `None` for a section that is no more than a point or a line.
fn about_centre(ring: &[Point3]) -> Option<(Point3, Vec<Vec3>, Vec3)> {
    let centre = polygon_centroid(ring);
    let spokes: Vec<Vec3> = ring.iter().map(|&p| p - centre).collect();
    let reach = spokes.iter().map(|s| s.length()).fold(0.0, f64::max);
    if !reach.is_finite() || reach <= LEAST_REACH * Tolerance::new().linear {
        return None;
    }
    Some((centre, spokes, newell_normal(ring).normalize().ok()?))
}

/// Whether the two outlines wind opposite ways about the line between their
/// centres, so that one has to be read backwards.
pub(super) fn opposed(a: &[Point3], b: &[Point3]) -> bool {
    let (Some((from, _, na)), Some((to, _, nb))) = (about_centre(a), about_centre(b)) else {
        return false;
    };
    let Ok(way) = (to - from).normalize() else {
        return false;
    };
    let (a, b) = (na.dot(way), nb.dot(way));
    // A plane that holds the way across faces neither side of it.
    a.min(b) < -TIE && a.max(b) > TIE
}

/// The closeness of `a` and `b` for each shift of `b`. `None` where a turn
/// means nothing: a section that is a point or a line, or planes that face
/// exactly opposite ways, which no smallest turn lays parallel.
pub(super) fn closeness(a: &[Point3], b: &[Point3]) -> Option<Vec<f64>> {
    let (_, p, na) = about_centre(a)?;
    let (_, q, nb) = about_centre(b)?;
    let (axis, cos) = (nb.cross(na), nb.dot(na));
    if p.len() != q.len() || cos < TIE - 1.0 {
        return None;
    }
    let laid: Vec<Vec3> = q
        .iter()
        .map(|&v| {
            let across = axis.cross(v);
            v + across + axis.cross(across) * (1.0 / (1.0 + cos))
        })
        .collect();
    let squares = |spokes: &[Vec3]| spokes.iter().map(|s| s.dot(*s)).sum::<f64>();
    let scale = 1.0 / (squares(&p).sqrt() * squares(&laid).sqrt());
    let n = p.len();
    let shifts = (0..n).map(|shift| {
        let turned = laid[shift..].iter().chain(&laid[..shift]);
        p.iter().zip(turned).map(|(p, q)| p.dot(*q)).sum::<f64>() * scale
    });
    Some(shifts.collect())
}

/// The shift to take among those that `fit`: one as good as the best of them
/// if the caller's own order fits, else one as good as the best of all.
/// `None` when no shift that fits is.
pub(super) fn least_turn(closeness: &[f64], fits: impl Fn(usize) -> bool) -> Option<usize> {
    let own = fits(0);
    let best = closeness
        .iter()
        .enumerate()
        .filter(|&(shift, _)| !own || fits(shift))
        .map(|(_, &c)| c)
        .fold(f64::NEG_INFINITY, f64::max);
    (0..closeness.len()).find(|&shift| closeness[shift] >= best - TIE && fits(shift))
}

/// Start every section of a polygon loft where it is least turned from the
/// one before, and wind it the same way. The first section stays as drawn,
/// and so does every other that is already one of the best.
pub(super) fn align_rings(rings: &mut [Vec<Point3>]) {
    let mut turned = 0;
    for k in 1..rings.len() {
        let (before, rest) = rings.split_at_mut(k);
        let (before, ring) = (&before[k - 1], &mut rest[0]);
        if opposed(before, ring) {
            ring[1..].reverse();
        }
        // `before` is already turned; the shift is counted from the caller's
        // own pairing of the two.
        let n = ring.len();
        ring.rotate_left(turned % n);
        if let Some(shift) = closeness(before, ring).and_then(|c| least_turn(&c, |_| true)) {
            ring.rotate_left(shift);
            turned = (turned + shift) % n;
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::f64::consts::{FRAC_PI_4, TAU};

    use super::*;

    fn regular(sides: u32, turn: f64) -> Vec<Point3> {
        (0..sides)
            .map(|i| {
                let angle = turn + TAU * f64::from(i) / f64::from(sides);
                Point3::new(angle.cos(), angle.sin(), 0.0)
            })
            .collect()
    }

    fn shift(a: &[Point3], b: &[Point3]) -> usize {
        least_turn(&closeness(a, b).unwrap(), |_| true).unwrap()
    }

    #[test]
    fn closeness_is_the_cosine_of_the_turn() {
        for turn in [0.0_f64, 0.3, 1.2] {
            let c = closeness(&regular(8, 0.0), &regular(8, turn)).unwrap();
            for (k, c) in (0_u32..).zip(c) {
                let angle = turn + f64::from(k) * FRAC_PI_4;
                assert!((c - angle.cos()).abs() < 1e-14, "{turn} {k}: {c}");
            }
        }
    }

    #[test]
    fn the_caller_keeps_a_tie_and_loses_only_to_a_better_start() {
        let square = regular(4, 0.0);
        for near in [-1e-12, 0.0, 1e-12, 1e-8, -1e-8] {
            assert_eq!(shift(&square, &regular(4, FRAC_PI_4 + near)), 0);
            assert_eq!(shift(&square, &regular(4, near - FRAC_PI_4)), 0);
            // The best are 45° either side, three and two steps on.
            assert_eq!(shift(&square, &regular(4, 3.0 * FRAC_PI_4 + near)), 2);
        }
        assert_eq!(shift(&square, &regular(4, FRAC_PI_4 + 1e-4)), 3);
        assert_eq!(shift(&square, &regular(4, FRAC_PI_4 - 1e-4)), 0);
    }

    #[test]
    fn a_shift_that_does_not_fit_is_taken_only_past_the_callers_own() {
        let c = [0.2, 0.9, 0.5, -0.9];
        assert_eq!(least_turn(&c, |_| true), Some(1));
        assert_eq!(least_turn(&c, |s| s % 2 == 0), Some(2));
        assert_eq!(least_turn(&c, |s| s == 1), Some(1));
        assert_eq!(least_turn(&c, |s| s == 2), None);
        assert_eq!(least_turn(&c, |_| false), None);
    }

    #[test]
    fn a_section_standing_for_a_point_is_left_alone() {
        let point: Vec<_> = regular(4, 0.0)
            .into_iter()
            .map(|p| Point3::new(p.x() * 1e-6, p.y() * 1e-6, 9.0))
            .collect();
        let mut rings = [regular(4, 2.0), point.clone(), regular(4, 3.0)];
        let kept = rings.clone();
        align_rings(&mut rings);
        assert_eq!(rings, kept);
        assert!(closeness(&point, &kept[0]).is_none());
    }
}
