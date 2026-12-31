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
//! rounding would choose between. Shifts that moving the points by a
//! millionth of their distance from the centre could make the best ([`TIE`])
//! therefore count as equally good. Of those the caller's own order is kept if
//! it is one, else the first is taken, going round from the caller's start.
//! Every other limit here is the rounding error of the coordinates themselves
//! ([`ROUNDING`]), or tells a loft that is flat ([`FLAT`]), so that the size
//! of a section never decides anything, and where it stands only once its last
//! digits are in question. An outline that stands for a point has a turn of
//! its own like any other: only the caller can say that it means none
//! ([`match_rings`]).
//!
//! # Sections with different numbers of points
//!
//! Every section gets as many points as the one with the most, and keeps every
//! corner it was drawn with. The points a section has to spare are shared out
//! between its sides by length, and each side spreads its own evenly
//! ([`Layouts`]). The shares are seldom whole, so there are a few ways to
//! round them. All are compared together with the shifts, by the same
//! closeness: one choice settles both which corners are joined and where the
//! points between them lie.

use std::f64::consts::PI;
use std::ops::{Add, Range, Sub};

use remus_math::compact_sort::CompactSort as _;
use remus_math::vec::{Point3, Vec3};

/// How far, as a part of their distance from the centre, the points may be off
/// for two shifts to count as equally good. It protects the caller's order
/// where a tie was drawn with coordinates of six or seven digits, and turns
/// nothing by more than a millionth of a radian.
const TIE: f64 = 1e-6;

/// The same where a section's spare points can be placed in several ways and
/// the caller drew none of them. It protects from the last digits of the input
/// only: with thousands of points, one corner a step out of place costs less
/// than [`TIE`] would let pass.
const SPREAD_TIE: f64 = 1e-10;

/// How far a coordinate may be off, as a part of the largest one of its
/// section. The kernel places a point with three fused multiply-adds to a
/// coordinate, and each is right to half the last place of what it returns.
const ROUNDING: f64 = 3.0 * 0.5 * f64::EPSILON;

/// How far a section's centre has to stand out of the other's plane for that
/// plane to face it, as a part of the extent of the two. It is for sections in
/// one plane, whose loft is flat and has no right winding: the drawn order
/// stays. [`ROUNDING`] cannot tell that alone, as points that were far out on
/// their way here bring an error that their last coordinates do not show. The
/// flattest lofts tested are at 1e-7.
const FLAT: f64 = 1e-10;

/// A section about its centre.
struct Outline {
    corner: Point3,
    /// The centre, from `corner`.
    centre: Vec3,
    /// The points, from the centre.
    spokes: Vec<Vec3>,
    /// The way the section winds about, twice its area long.
    normal: Vec3,
    /// The farthest point's distance from the centre.
    reach: f64,
    /// How far rounding may have moved each coordinate of a point.
    blur: f64,
    /// How far adding up the normal may have moved it.
    slack: f64,
    /// The angle `blur` may have tilted the normal by.
    doubt: f64,
}

impl Outline {
    /// `None` for a section whose points rounding cannot tell from a point or
    /// a line, which winds about nothing.
    #[allow(clippy::cast_precision_loss)]
    fn of(ring: &[Point3]) -> Option<Self> {
        // Everything is measured from one corner. Points near each other are
        // subtracted without error however far out they are, so what is left
        // is the error they came with.
        let corner = *ring.first()?;
        let mut spokes: Vec<Vec3> = ring.iter().map(|&p| p - corner).collect();
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let count = ring.len() as f64;
        let centre = spokes.iter().fold(zero, |sum, &s| sum + s) * (1.0 / count);
        for spoke in &mut spokes {
            *spoke -= centre;
        }
        let (mut normal, mut around) = (zero, 0.0);
        for (&a, &b) in spokes.iter().zip(spokes.iter().cycle().skip(1)) {
            normal += a.cross(b);
            around += (b - a).length();
        }
        let reach = spokes.iter().map(|s| s.length()).fold(0.0, f64::max);
        let farthest = ring.iter().flat_map(|p| p.0).map(f64::abs);
        let blur = ROUNDING * farthest.fold(0.0, f64::max);
        // A point moves by √3 `blur` at most, and the normal by that times the
        // line between its neighbours. Those lines are twice the way round.
        let doubt = 3.0_f64.sqrt() * blur * 2.0 * around / normal.length();
        (doubt < 1.0).then_some(Self {
            corner,
            centre,
            spokes,
            normal,
            reach,
            blur,
            slack: count * f64::EPSILON * reach * around,
            doubt,
        })
    }
}

/// Whether the two outlines wind opposite ways about the line between their
/// centres, so that one has to be read backwards.
pub(super) fn opposed(a: &[Point3], b: &[Point3]) -> bool {
    let (Some(a), Some(b)) = (Outline::of(a), Outline::of(b)) else {
        return false;
    };
    let way = (b.corner - a.corner) + (b.centre - a.centre);
    let extent = way.length() + a.reach + b.reach;
    let sizes = |v: Vec3| v.0.iter().map(|x| x.abs()).sum::<f64>();
    // A plane that holds the way across faces neither side of it, and only
    // rounding says that it does not. The rise is the way times the normal.
    // Moving point `i` by `d` changes it by `d · (p(i+1) − p(i−1)) × way`:
    // out of a level plane that is all of `d`, along it nothing.
    let side = |outline: &Outline| {
        let (spokes, n) = (&outline.spokes, outline.spokes.len());
        let line = |i: usize| spokes[(i + 1) % n] - spokes[(i + n - 1) % n];
        let moved: f64 = (0..n).map(|i| sizes(line(i).cross(way))).sum();
        let error = outline.blur * moved
            + (a.blur + b.blur) * sizes(outline.normal)
            + outline.slack * way.length();
        let flat = FLAT * extent * outline.normal.length();
        let rise = outline.normal.dot(way);
        if rise.abs() > error.max(flat) {
            rise.signum()
        } else {
            0.0
        }
    };
    side(&a) * side(&b) < 0.0
}

/// Two sections laid parallel, their centres together, by the smallest turn
/// that does it.
struct Pair {
    near: Vec<Vec3>,
    laid: Vec<Vec3>,
    /// The angle between them that rounding leaves open.
    doubt: f64,
}

impl Pair {
    /// `None` where a turn means nothing: a section that is no more than a
    /// point or a line, or planes that face exactly opposite ways, which no
    /// smallest turn lays parallel.
    fn of(near: &[Point3], ring: &[Point3]) -> Option<Self> {
        let (a, b) = (Outline::of(near)?, Outline::of(ring)?);
        let (up, over) = (a.normal.normalize().ok()?, b.normal.normalize().ok()?);
        // Mirrored across its own plane, then across the plane halfway to the
        // other's. Halfway is as uncertain as the normals are, over how much
        // of them is left when they are added up.
        let sum = up + over;
        let halfway = sum.normalize().ok()?;
        let mirror = |v: Vec3, across: Vec3| v - across * (2.0 * across.dot(v));
        let laid = |&v: &Vec3| mirror(mirror(v, over), halfway);
        Some(Self {
            laid: b.spokes.iter().map(laid).collect(),
            near: a.spokes,
            doubt: (a.doubt + b.doubt) * (1.0 + 2.0 / sum.length()),
        })
    }

    /// Call `each` with the number of every layout of the laid section's
    /// corners and its closeness for each of the `shifts`.
    ///
    /// From one layout to the next few corners move, by one step each, and
    /// only the points on the sides beside them with them. Every corner moves
    /// at most once, so all the layouts together cost no more than three
    /// comparisons of every point with every other.
    #[allow(clippy::cast_precision_loss)]
    fn compare(
        &self,
        layouts: &Layouts,
        shifts: Range<usize>,
        mut each: impl FnMut(usize, &[f64]),
    ) {
        let n = self.near.len();
        let mut places = layouts.first.clone();
        let mut laid = fill(&self.laid, &places);
        // The near points add up to nothing, so the sums do not depend on
        // where the laid ones' centre is, which moves with the layout.
        let mut sums: Vec<f64> = shifts
            .clone()
            .map(|shift| {
                let turned = laid[shift..].iter().chain(&laid[..shift]);
                self.near.iter().zip(turned).map(|(p, q)| p.dot(*q)).sum()
            })
            .collect();
        let near_square: f64 = self.near.iter().map(|p| p.dot(*p)).sum();
        for layout in 0..=layouts.moves.len() {
            if layout > 0 {
                let moved = &layouts.moves[layout - 1];
                for &corner in moved {
                    places[corner] += 1;
                }
                for side in moved.iter().flat_map(|&corner| [corner - 1, corner]) {
                    for (at, point) in (places[side]..).zip(along(&self.laid, &places, side)) {
                        let by = point - laid[at];
                        laid[at] = point;
                        for (sum, shift) in sums.iter_mut().zip(shifts.clone()) {
                            *sum += self.near[(at + n - shift) % n].dot(by);
                        }
                    }
                }
            }
            let centre = laid.iter().fold(Vec3::new(0.0, 0.0, 0.0), |c, &q| c + q);
            let square: f64 = laid.iter().map(|q| q.dot(*q)).sum();
            let square = square - centre.dot(centre) / n as f64;
            let scale = 1.0 / (near_square.sqrt() * square.sqrt());
            let closeness: Vec<f64> = sums.iter().map(|sum| sum * scale).collect();
            each(layout, &closeness);
        }
    }

    /// The least closeness as good as `best`: that of a section turned further
    /// by the angle that moving every point by a part `tie` of its distance
    /// can turn it. Adding up `n` products is off by at most `n` roundings.
    #[allow(clippy::cast_precision_loss)]
    fn as_good_as(&self, best: f64, tie: f64) -> f64 {
        let turn = (tie + self.doubt).min(PI);
        let sine = (1.0 - best * best).max(0.0).sqrt();
        best * turn.cos() - sine * turn.sin() - self.near.len() as f64 * f64::EPSILON
    }
}

/// The shift of `ring` that turns it least from `near`, among those that
/// `fit`. `None` when none does. Where a turn means nothing it is the first
/// that fits.
pub(super) fn least_turn(
    near: &[Point3],
    ring: &[Point3],
    fits: impl Fn(usize) -> bool,
) -> Option<usize> {
    let mut fitting = (0..ring.len()).filter(|&shift| fits(shift));
    let Some(pair) = Pair::of(near, ring).filter(|_| near.len() == ring.len()) else {
        return fitting.next();
    };
    let mut closeness = Vec::new();
    let drawn = Layouts::of(ring, ring.len());
    pair.compare(&drawn, 0..ring.len(), |_, row| closeness = row.to_vec());
    let fitting: Vec<usize> = fitting.collect();
    let best = fitting.iter().map(|&shift| closeness[shift]);
    let least = pair.as_good_as(best.fold(f64::NEG_INFINITY, f64::max), TIE);
    fitting.into_iter().find(|&shift| closeness[shift] >= least)
}

/// The least turned way to give the laid section `near`'s number of points:
/// the layout and the shift, one of the `shifts`. Of equally good ones it is
/// the first layout at the first shift.
fn least_turned_layout(pair: &Pair, layouts: &Layouts, shifts: Range<usize>) -> (usize, usize) {
    let mut best = vec![f64::NEG_INFINITY; shifts.len()];
    pair.compare(layouts, shifts.clone(), |_, row| {
        for (best, &closeness) in best.iter_mut().zip(row) {
            *best = best.max(closeness);
        }
    });
    let tie = if layouts.moves.is_empty() {
        TIE
    } else {
        SPREAD_TIE
    };
    let most = best.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let least = pair.as_good_as(most, tie);
    let shift = shifts.start + best.iter().position(|&c| c >= least).unwrap_or(0);
    // The same sums again, for that shift alone.
    let mut taken = None;
    pair.compare(layouts, shift..shift + 1, |layout, row| {
        if taken.is_none() && row[0] >= least {
            taken = Some(layout);
        }
    });
    (taken.unwrap_or(0), shift)
}

/// Parts of a step closer together than this are one. It protects from the
/// rounding of the sums of the shares, which made two corners round at once
/// into two layouts; it is that of thousands of points, and a billionth of a
/// step.
const SAME_PLACE: f64 = 1e-9;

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

/// The ways to place a section's corners among a number of points.
///
/// Corner `e` belongs at the sum `G` of the shares before it, which is rounded
/// after moving all of them on by the same part of a step. The parts at which
/// some corner rounds the other way divide the step, and each piece is one
/// layout. The layouts are the same from whichever corner the outline is
/// drawn, and there is only the even one where every `G` is whole.
struct Layouts {
    /// The place of every corner in the first layout, corner 0 at 0, and the
    /// number of points to close.
    first: Vec<usize>,
    /// The corners that move on by one step to each layout after it.
    moves: Vec<Vec<usize>>,
}

impl Layouts {
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_precision_loss,
        clippy::cast_sign_loss
    )]
    fn of(ring: &[Point3], count: usize) -> Self {
        if ring.len() >= count || ring.is_empty() {
            return Self {
                first: (0..=ring.len()).collect(),
                moves: Vec::new(),
            };
        }
        let next = ring.iter().cycle().skip(1);
        let lengths: Vec<f64> = ring
            .iter()
            .zip(next)
            .map(|(&a, &b)| (b - a).length())
            .collect();
        let mut reached = 0.0;
        let mut first = vec![0];
        // The part of a step at which each corner rounds up, in (−0.5, 0.5].
        // Corner 0 does at 0.5, where the step ends.
        let mut parts = Vec::with_capacity(ring.len());
        for (corner, share) in (1..).zip(&shares(&lengths, count)[..ring.len() - 1]) {
            reached += share;
            let part = 0.5 - reached;
            let part = part - (part - 0.5).ceil();
            first.push((reached + part - 0.5).round() as usize);
            parts.push((part, corner));
        }
        first.push(count);
        parts.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut moves: Vec<Vec<usize>> = Vec::new();
        let mut before = -0.5;
        for (part, corner) in parts {
            if 0.5 - part <= SAME_PLACE {
                break;
            }
            if part - before > SAME_PLACE {
                moves.push(vec![corner]);
            } else if let Some(together) = moves.last_mut() {
                together.push(corner);
            } else {
                first[corner] += 1;
            }
            before = part;
        }
        Self { first, moves }
    }

    /// The places of the corners in layout `layout`.
    fn places(&self, layout: usize) -> Vec<usize> {
        let mut places = self.first.clone();
        for &corner in self.moves[..layout].iter().flatten() {
            places[corner] += 1;
        }
        places
    }
}

/// Corner `side` and the points spread evenly from it to the next.
#[allow(clippy::cast_precision_loss)]
fn along<P>(corners: &[P], places: &[usize], side: usize) -> impl Iterator<Item = P>
where
    P: Copy + Add<Vec3, Output = P> + Sub<Output = Vec3>,
{
    let (a, b) = (corners[side], corners[(side + 1) % corners.len()]);
    let parts = places[side + 1] - places[side];
    let between = move |i| a + (b - a) * (i as f64 / parts as f64);
    std::iter::once(a).chain((1..parts).map(between))
}

/// The section's corners at their places, and the points between them.
fn fill<P>(corners: &[P], places: &[usize]) -> Vec<P>
where
    P: Copy + Add<Vec3, Output = P> + Sub<Output = Vec3>,
{
    (0..corners.len())
        .flat_map(|side| along(corners, places, side))
        .collect()
}

/// Give every section `count` points, the most any of them has, and pair them
/// from section to section by index.
///
/// With `turn` a section starts where it is least turned from its neighbour
/// and winds the same way; without, corner 0 of each stays with corner 0 of
/// the next. The sections are matched outwards from the first that has `count`
/// points already. Index 0 stays the first section's own first corner, and
/// every other section's too where that is as close as any. `points` says
/// whether the first and the last section stand for a point, which has no
/// turn.
pub(super) fn match_rings(rings: &mut [Vec<Point3>], count: usize, turn: bool, points: [bool; 2]) {
    let widest = rings.iter().position(|r| r.len() == count).unwrap_or(0);
    let last = rings.len() - 1;
    let up = (widest + 1..rings.len()).map(|k| (k - 1, k));
    let down = (0..widest).rev().map(|k| (k + 1, k));
    let mut turned = vec![0; rings.len()];
    for (near, k) in up.chain(down) {
        let mut ring = std::mem::take(&mut rings[k]);
        // Compared as the caller paired the two, wherever the neighbour has
        // been turned to since.
        let mut near_ring = rings[near].clone();
        near_ring.rotate_right(turned[near]);
        if turn && opposed(&near_ring, &ring) {
            ring[1..].reverse();
        }
        let point = |k: usize| (k == 0 && points[0]) || (k == last && points[1]);
        let layouts = Layouts::of(&ring, count);
        let shifts = 0..if turn { count } else { 1 };
        let (layout, shift) = Pair::of(&near_ring, &ring)
            .filter(|_| !point(near) && !point(k))
            .map_or((0, 0), |pair| least_turned_layout(&pair, &layouts, shifts));
        let mut ring = fill(&ring, &layouts.places(layout));
        turned[k] = (turned[near] + shift) % count;
        ring.rotate_left(turned[k]);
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

    use remus_math::mat::Mat4;

    use super::*;
    use crate::winding::newell_normal;

    fn regular(sides: u32, turn: f64) -> Vec<Point3> {
        (0..sides)
            .map(|i| {
                let angle = turn + TAU * f64::from(i) / f64::from(sides);
                Point3::new(angle.cos(), angle.sin(), 0.0)
            })
            .collect()
    }

    fn shift(a: &[Point3], b: &[Point3]) -> usize {
        least_turn(a, b, |_| true).unwrap()
    }

    fn closeness(a: &[Point3], b: &[Point3]) -> Vec<f64> {
        let mut out = Vec::new();
        let pair = Pair::of(a, b).unwrap();
        pair.compare(&Layouts::of(b, a.len()), 0..a.len(), |_, row| {
            out.extend(row);
        });
        out
    }

    fn every_layout(ring: &[Point3], count: usize) -> Vec<Vec<usize>> {
        let layouts = Layouts::of(ring, count);
        let all = (0..=layouts.moves.len()).map(|k| layouts.places(k));
        all.collect()
    }

    #[test]
    fn closeness_is_the_cosine_of_the_turn() {
        for turn in [0.0_f64, 0.3, 1.2] {
            let c = closeness(&regular(8, 0.0), &regular(8, turn));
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
    fn the_best_shift_that_fits_is_taken_from_every_start() {
        // Steps of 45°, the upper one turned back by one and a bit.
        let (lower, upper) = (regular(8, 0.0), regular(8, -FRAC_PI_4 - 0.1));
        assert_eq!(shift(&lower, &upper), 1);
        for first in 0..8 {
            let mut drawn = upper.clone();
            drawn.rotate_left(first);
            let even = |shift: usize| (shift + first).is_multiple_of(2);
            let taken = least_turn(&lower, &drawn, even).unwrap();
            assert_eq!((taken + first) % 8, 2);
            assert_eq!(least_turn(&lower, &drawn, |s| s == 5), Some(5));
            assert_eq!(least_turn(&lower, &drawn, |_| false), None);
        }
    }

    /// The sums carried from layout to layout against those of every layout
    /// filled afresh.
    #[test]
    fn every_layout_is_compared_as_if_it_were_the_only_one() {
        let corner = |x, y| Point3::new(x, y, 0.0);
        let ring = [
            corner(0.0, 0.0),
            corner(41.0, 0.0),
            corner(40.0, 19.9),
            corner(39.9, 20.0),
            corner(7.0, 11.0),
            corner(0.0, 20.0),
        ];
        for count in 7_u32..60 {
            let near = regular(count, 0.4);
            let count = near.len();
            let layouts = Layouts::of(&ring, count);
            let ways: Vec<_> = (0..=layouts.moves.len())
                .map(|k| fill(&ring, &layouts.places(k)))
                .collect();
            let alone: Vec<f64> = ways.iter().flat_map(|way| closeness(&near, way)).collect();
            let mut carried = Vec::new();
            let pair = Pair::of(&near, &ring).unwrap();
            pair.compare(&layouts, 0..count, |_, row| carried.extend(row));
            assert_eq!(carried.len(), alone.len());
            for (a, b) in carried.iter().zip(&alone) {
                assert!((a - b).abs() < 1e-14, "{count}: {a} {b}");
            }
            let most = alone.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let (layout, shift) = least_turned_layout(&pair, &layouts, 0..count);
            assert!(alone[layout * count + shift] > most - 1e-9);
        }
    }

    #[test]
    fn only_a_section_said_to_be_a_point_is_left_alone() {
        let small = |turn| -> Vec<_> {
            let ring = regular(4, turn).into_iter();
            ring.map(|p| Point3::new(p.x() * 1e-7, p.y() * 1e-7, 9.0))
                .collect()
        };
        let drawn = [regular(4, 0.2), small(2.0)];
        let mut rings = drawn.clone();
        match_rings(&mut rings, 4, true, [false, true]);
        assert_eq!(rings, drawn);
        // Turned by 1.8, which is a quarter turn and 0.23.
        match_rings(&mut rings, 4, true, [false; 2]);
        let mut kept = drawn[1].clone();
        kept.rotate_right(1);
        assert_eq!(rings, [drawn[0].clone(), kept]);
    }

    /// The error a placement can bring in is told from a rise that is there.
    #[test]
    fn a_plane_faces_a_side_only_beyond_the_last_digits() {
        let far = f64::from(1 << 27);
        let square = |x: f64, y: f64, z: f64| -> Vec<_> {
            let ring = regular(4, 0.0).into_iter();
            ring.map(|p| Point3::new(p.x() + x, p.y() + y, z)).collect()
        };
        for out in [0.0, far] {
            for part in [1024.0, 4096.0] {
                let mut upper = square(2000.0, out, 1.0 / part);
                assert!(!opposed(&square(0.0, out, 0.0), &upper));
                upper.reverse();
                assert!(opposed(&square(0.0, out, 0.0), &upper));
            }
        }
        // The last place is 3e-8 there: over 2000 that is this much height.
        let mut upper = square(2000.0, far, 1.0 / 65536.0);
        upper.reverse();
        assert!(!opposed(&square(0.0, far, 0.0), &upper));
    }

    /// Two sections in one plane, placed by way of a place far out, which their
    /// coordinates do not show: the drawn order stays.
    #[test]
    fn sections_in_one_plane_keep_the_drawn_order() {
        let place = Mat4::rotation_y(0.8) * Mat4::rotation_z(0.7);
        let place = place * Mat4::translation(-128.0, 0.0, 0.0);
        for height in [0.0, 8e-15, 1e-14, -8e-15] {
            for scale in [1.0, f64::from(1 << 25)] {
                let diamond = |y: f64, z: f64| -> Vec<_> {
                    [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)]
                        .map(|(dx, dy)| place.mul_point(Point3::new(128.0 + dx, y + dy, z)))
                        .map(|p| Point3::new(scale * p.x(), scale * p.y(), scale * p.z()))
                        .to_vec()
                };
                let drawn = [diamond(0.0, 0.0), diamond(3.0, height)];
                assert!(!opposed(&drawn[0], &drawn[1]), "{height} {scale}");
                let mut rings = drawn.clone();
                match_rings(&mut rings, 4, true, [false; 2]);
                assert_eq!(rings, drawn, "{height} {scale}");
            }
        }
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
                for places in every_layout(&ring, count) {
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
            assert_eq!(every_layout(&ring, 12), [[0, 4, 6, 10, 12]]);
            // 10⅔ points to a long side: two ways, one the other's mirror.
            let two = [[0, 10, 16, 26, 32], [0, 11, 16, 27, 32]];
            assert_eq!(every_layout(&ring, 32), two);
        }
    }

    #[test]
    fn sections_that_are_no_more_than_a_point_are_filled() {
        let point = vec![Point3::new(1.0, 2.0, 3.0); 3];
        let mut rings = [point.clone(), regular(8, 0.0)];
        match_rings(&mut rings, 8, true, [false; 2]);
        assert_eq!(rings, [vec![point[0]; 8], regular(8, 0.0)]);
    }

    /// Random pairs of outlines of any size, tapered, turned, bent and moved
    /// aside: whichever corner the second is drawn from and whichever way
    /// round, the same points are joined.
    #[test]
    fn neither_the_start_nor_the_direction_decides() {
        let mut state = 0x2545_f491_4f6c_dd1d_u64;
        let mut random = move |low: f64, high: f64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            low + (high - low) * f64::from((state >> 32) as u32) / f64::from(u32::MAX)
        };
        for case in 0..300 {
            let size = 10.0_f64.powf(random(-5.0, 5.0));
            let taper = 10.0_f64.powf(random(-3.0, 0.0));
            let aside = [0.0, 1.0, 1000.0][case % 3] * random(-1.0, 1.0);
            let bend = [0.0, 1.0, PI - 1e-4][case / 3 % 3];
            let place = |p: [f64; 2]| {
                let (x, y) = (taper * p[0] + 3.0, taper * p[1]);
                let (sin, cos) = f64::sin_cos(bend);
                Point3::new(
                    size * (x * cos + aside),
                    size * (y + 0.3 * aside),
                    size * (1.0 - x * sin),
                )
            };
            let mut outline = |sides: u32| -> Vec<[f64; 2]> {
                let turn = random(0.0, TAU);
                (0..sides)
                    .map(|i| {
                        let part = (f64::from(i) + random(-0.3, 0.3)) / f64::from(sides);
                        let (sin, cos) = (turn + TAU * part).sin_cos();
                        let radius = random(0.5, 1.0);
                        [radius * cos, radius * sin]
                    })
                    .collect()
            };
            let most = if case % 10 == 9 { 400 } else { 9 };
            let lower: Vec<Point3> = outline(3 + case as u32 * 7 % most)
                .iter()
                .map(|p| Point3::new(size * p[0], size * p[1], 0.0))
                .collect();
            let upper: Vec<Point3> = outline(3 + case as u32 * 5 % most)
                .into_iter()
                .map(place)
                .collect();
            let count = lower.len().max(upper.len());
            let mut joined: Option<Vec<Point3>> = None;
            for first in (0..upper.len()).step_by(upper.len() / 7 + 1) {
                for back in [false, true] {
                    let mut drawn = upper.clone();
                    drawn.rotate_left(first);
                    if back {
                        drawn.reverse();
                    }
                    let mut rings = [lower.clone(), drawn];
                    match_rings(&mut rings, count, true, [false; 2]);
                    // Both follow the one with the most points round.
                    if newell_normal(&rings[0]).z() < 0.0 {
                        for ring in &mut rings {
                            ring[1..].reverse();
                        }
                    }
                    let ring = rings.concat();
                    let kept = joined.get_or_insert_with(|| ring.clone());
                    for (p, q) in kept.iter().zip(&ring) {
                        let off = (*p - *q).length();
                        assert!(off < 1e-9 * size * taper, "{case} {first} {back}: {off}");
                    }
                }
            }
        }
    }
}
