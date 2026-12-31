//! Which points of two sections are joined.
//!
//! # Where the correspondence starts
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
//!
//! # Sections with different numbers of points
//!
//! Every section gets as many points as the one with the most, and keeps every
//! corner it was drawn with. The points a section has to spare are shared out
//! between its sides by length, and each side spreads its own evenly
//! ([`layouts`]). The shares are seldom whole, so there are a few ways to round
//! them. They are compared together with the shifts, by the same closeness: one
//! choice settles both which corners are joined and where the points between
//! them lie.

use remus_math::compact_sort::CompactSort as _;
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
fn about_centre(ring: &[Point3]) -> Option<(Vec<Vec3>, Vec3)> {
    let centre = polygon_centroid(ring);
    let spokes: Vec<Vec3> = ring.iter().map(|&p| p - centre).collect();
    let reach = spokes.iter().map(|s| s.length()).fold(0.0, f64::max);
    if !reach.is_finite() || reach <= LEAST_REACH * Tolerance::new().linear {
        return None;
    }
    Some((spokes, newell_normal(ring).normalize().ok()?))
}

/// Whether the two outlines wind opposite ways about the line between their
/// centres, so that one has to be read backwards.
pub(super) fn opposed(a: &[Point3], b: &[Point3]) -> bool {
    let faces = |ring: &[Point3], way: Vec3| newell_normal(ring).normalize().map(|n| n.dot(way));
    let Ok(way) = (polygon_centroid(b) - polygon_centroid(a)).normalize() else {
        return false;
    };
    let (Ok(a), Ok(b)) = (faces(a, way), faces(b, way)) else {
        return false;
    };
    // A plane that holds the way across faces neither side of it.
    a.min(b) < -TIE && a.max(b) > TIE
}

/// The closeness of `a` and `b` for each shift of `b`. `None` where a turn
/// means nothing: a section that is a point or a line, or planes that face
/// exactly opposite ways, which no smallest turn lays parallel.
pub(super) fn closeness(a: &[Point3], b: &[Point3]) -> Option<Vec<f64>> {
    let (p, na) = about_centre(a)?;
    let (q, nb) = about_centre(b)?;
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

/// Parameters closer together than this are one, whatever rounding made of
/// them.
const SAME_PLACE: f64 = 1e-9;

/// Comparisons of two points that choosing one section's layout may take.
/// Past it only some of the layouts are tried.
const MOST_COMPARISONS: usize = 1 << 26;

/// Share `count` points out between the sides of a closed outline, in
/// proportion to their lengths but at least one to each, so that a short side
/// keeps both its ends and no side is cut into needles.
#[allow(clippy::cast_precision_loss)]
fn shares(lengths: &[f64], count: usize) -> Vec<f64> {
    let mut whole = vec![false; lengths.len()];
    loop {
        let short = whole.iter().filter(|&&w| w).count();
        let rest = lengths.iter().zip(&whole).filter(|&(_, &w)| !w);
        let rest: f64 = rest.map(|(length, _)| length).sum();
        if !rest.is_finite() || rest <= 0.0 {
            return vec![count as f64 / lengths.len() as f64; lengths.len()];
        }
        let density = (count - short) as f64 / rest;
        let mut settled = true;
        for (length, whole) in lengths.iter().zip(&mut whole) {
            if !*whole && density * length < 1.0 {
                *whole = true;
                settled = false;
            }
        }
        if settled {
            let share =
                |(length, &whole): (&f64, &bool)| if whole { 1.0 } else { density * length };
            return lengths.iter().zip(&whole).map(share).collect();
        }
    }
}

/// The ways to place a section's corners among `count` points: for each, the
/// place of every corner, the first at 0, and `count` to close.
///
/// Corner `e` belongs at the sum `G` of the shares before it, which is rounded
/// after moving all of them on by the same part of a step. The parts at which
/// some corner rounds the other way divide the step, and each piece is one
/// layout. The layouts are the same from whichever corner the outline is
/// drawn, and there is only the even one where every `G` is whole.
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::cast_sign_loss
)]
fn layouts(ring: &[Point3], count: usize) -> Vec<Vec<usize>> {
    if ring.len() >= count || ring.is_empty() {
        return vec![(0..=ring.len()).collect()];
    }
    let next = ring.iter().cycle().skip(1);
    let lengths: Vec<f64> = ring
        .iter()
        .zip(next)
        .map(|(&a, &b)| (b - a).length())
        .collect();
    let mut reached = 0.0;
    let mut places = vec![0.0];
    for share in &shares(&lengths, count)[..ring.len() - 1] {
        reached += share;
        places.push(reached);
    }
    // In (−0.5, 0.5]; corner 0 itself rounds the other way at 0.5.
    let mut parts: Vec<f64> = places
        .iter()
        .map(|g| 0.5 - g)
        .map(|x| x - (x - 0.5).ceil())
        .collect();
    parts.push(-0.5);
    parts.compact_sort_unstable_by(f64::total_cmp);
    let pieces = parts
        .windows(2)
        .filter(|pair| pair[1] - pair[0] > SAME_PLACE);
    let middles: Vec<f64> = pieces.map(|pair| f64::midpoint(pair[0], pair[1])).collect();
    let each = count.saturating_mul(count);
    let stride = middles.len().saturating_mul(each) / MOST_COMPARISONS + 1;
    middles
        .iter()
        .step_by(stride)
        .map(|middle| {
            let places = places.iter().map(|g| (middle + g).round() as usize);
            places.chain([count]).collect()
        })
        .collect()
}

/// The section's corners at their places, and points spread evenly along the
/// sides between them.
#[allow(clippy::cast_precision_loss)]
fn fill(ring: &[Point3], places: &[usize]) -> Vec<Point3> {
    let next = ring.iter().cycle().skip(1);
    let sides = ring.iter().zip(next).zip(places.windows(2));
    sides
        .flat_map(|((&a, &b), places)| {
            let parts = places[1] - places[0];
            let between = move |i| a + (b - a) * (i as f64 / parts as f64);
            std::iter::once(a).chain((1..parts).map(between))
        })
        .collect()
}

/// Give every section `count` points, the most any of them has, and pair them
/// from section to section by index.
///
/// With `turn` a section starts where it is least turned from its neighbour
/// and winds the same way; without, corner 0 of each stays with corner 0 of
/// the next. The sections are matched outwards from the first that has `count`
/// points already. Index 0 stays the first section's own first corner, and
/// every other section's too where that is as close as any.
pub(super) fn match_rings(rings: &mut [Vec<Point3>], count: usize, turn: bool) {
    let widest = rings.iter().position(|r| r.len() == count).unwrap_or(0);
    let up = (widest + 1..rings.len()).map(|k| (k - 1, k));
    let down = (0..widest).rev().map(|k| (k + 1, k));
    let mut turned = vec![0; rings.len()];
    for (near, k) in up.chain(down) {
        let mut ring = std::mem::take(&mut rings[k]);
        let near_ring = &rings[near];
        if turn && opposed(near_ring, &ring) {
            ring[1..].reverse();
        }
        // The neighbour is already turned; the shift is counted from the
        // caller's own pairing of the two.
        let mut ways: Vec<Vec<Point3>> = layouts(&ring, count)
            .iter()
            .map(|places| {
                let mut way = fill(&ring, places);
                way.rotate_left(turned[near]);
                way
            })
            .collect();
        let scores: Option<Vec<_>> = ways.iter().map(|way| closeness(near_ring, way)).collect();
        let taken = scores.and_then(|scores| {
            // Every layout at the first shift, then every one at the next.
            let all: Vec<f64> = (0..count)
                .flat_map(|shift| scores.iter().map(move |score| score[shift]))
                .collect();
            least_turn(&all, |i| turn || i < scores.len())
        });
        let taken = taken.unwrap_or(0);
        let (shift, way) = (taken / ways.len(), taken % ways.len());
        let mut ring = ways.swap_remove(way);
        ring.rotate_left(shift);
        turned[k] = (turned[near] + shift) % count;
        rings[k] = ring;
    }
    // Back to where the first section was drawn from.
    let back = (count - turned[0]) % count;
    for ring in rings {
        ring.rotate_left(back);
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
        match_rings(&mut rings, 4, true);
        assert_eq!(rings, kept);
        assert!(closeness(&point, &kept[0]).is_none());
    }

    #[test]
    fn every_way_to_fill_a_section_keeps_its_corners() {
        let corner = |x, y| Point3::new(x, y, 0.0);
        let sliver = [
            corner(0.0, 0.0),
            corner(40.0, 0.0),
            corner(40.0, 19.9),
            corner(39.9, 20.0),
            corner(0.0, 20.0),
        ];
        for count in 6..40 {
            let mut gaps: Option<Vec<Vec<usize>>> = None;
            for first in 0..5 {
                let mut ring = sliver.to_vec();
                ring.rotate_left(first);
                let mut found = Vec::new();
                for places in layouts(&ring, count) {
                    let filled = fill(&ring, &places);
                    assert_eq!(filled.len(), count);
                    for (corner, &place) in ring.iter().zip(&places) {
                        assert_eq!(filled[place], *corner);
                    }
                    // Counted from the first corner of `sliver`.
                    let mut gap: Vec<_> = places.windows(2).map(|p| p[1] - p[0]).collect();
                    assert!(gap.iter().all(|&g| g > 0), "{count}: {gap:?}");
                    gap.rotate_right(first);
                    found.push(gap);
                }
                found.sort();
                assert_eq!(
                    *gaps.get_or_insert_with(|| found.clone()),
                    found,
                    "{count}, {first}"
                );
            }
        }
    }

    #[test]
    fn whole_shares_leave_one_even_layout() {
        for noise in [-1e-13, 0.0, 1e-13] {
            let ring: Vec<_> = [
                (0.0, 0.0),
                (40.0 + noise, 0.0),
                (40.0, 20.0 - noise),
                (0.0, 20.0),
            ]
            .map(|(x, y)| Point3::new(x, y, 0.0))
            .to_vec();
            assert_eq!(layouts(&ring, 12), [[0, 4, 6, 10, 12]]);
            // 10⅔ points to a long side: two ways, one the other's mirror.
            let two = [[0, 10, 16, 26, 32], [0, 11, 16, 27, 32]];
            assert_eq!(layouts(&ring, 32), two);
        }
    }

    #[test]
    fn sections_that_are_no_more_than_a_point_are_filled() {
        let point = vec![Point3::new(1.0, 2.0, 3.0); 3];
        let mut rings = [point.clone(), regular(8, 0.0)];
        match_rings(&mut rings, 8, true);
        assert_eq!(rings, [vec![point[0]; 8], regular(8, 0.0)]);
    }
}
