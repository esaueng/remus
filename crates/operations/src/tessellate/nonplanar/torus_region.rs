//! Mesh of a trimmed ring torus face with any number of boundary loops,
//! whichever period each of them winds.
//!
//! The chart triangulation takes one loop that closes in `(u, v)`, with holes
//! that do; the band meshers take two loops that wind one period each. Other
//! faces are as valid: a band with a window in it, two loops that wind the
//! tube and the ring together, a whole torus with bites out of it, where no
//! loop bounds the face from outside.
//!
//! Each becomes one polygon of the torus's universal cover, the `(u, v)`
//! plane, once its loops are joined by cuts across the face: a cut is a
//! straight segment from a sample of one loop to a sample of another that no
//! loop crosses, and the walk along every loop and both sides of every cut
//! closes. Where no loop winds a period and none encloses the face, that walk
//! runs round the outside of one closed curve, and a cut from it to its own
//! copy some turns on, then one between the two walks this leaves, open the
//! torus first.
//!
//! The loops are run with the face on their left as seen against the carrier's
//! outward normal, so the walk runs counter-clockwise round the face and
//! nothing is judged by size; a shell that winds its wires the other way has
//! them turned round first. The caller says which side that is, and must know:
//! one loop bounds a patch as well as the rest of the torus. The polygon's corners are the shared samples of
//! the edges as they are, and a cut's points are made once and used on both
//! of its sides, so the mesh meets its neighbours and itself.

use std::borrow::Cow;

use remus_math::cdt::Cdt;
use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::surfaces::ToroidalSurface;
use remus_math::vec::{Point2, Point3, Vec2, Vec3};
use remus_topology::Topology;
use remus_topology::face::Face;

use super::super::{MERGE_GRID, TriangleMesh, point_merge_key};
use super::torus_folded_band::wire_samples;
use super::{MAX_INTERIOR_GRID_POINTS, segments_for_chord_deviation_a};

/// Longest step between two samples, in periods, that still tells which way
/// round the torus it goes.
const MAX_STEP: f64 = 0.45;

/// Interior points nearer a boundary chord than this, in cells, are left out:
/// they would squash a triangle onto the chord.
const CLEARANCE: f64 = 0.35;

/// Pairs of samples weighed for one cut, in widening rounds: a few spread
/// over the loops first, then more.
const PAIRS: [usize; 3] = [1 << 10, 1 << 14, 1 << 18];

/// Least sine of the angle between a cut and the walks it leaves.
const MIN_SINE: f64 = 1e-6;

/// Squared distance, in cells, within which two corners are one place.
const SAME_PLACE: f64 = 1e-18;

/// Pairs of one round tried against every chord: the nearest, and as many
/// spread over the rest.
const MAX_TRIES: usize = 512;

/// Most loops joined: each cut reads every chord.
const MAX_LOOPS: usize = 256;

/// Share of the deflection a triangle may sag where it is measured, at the
/// middles of its sides and its own: it may sag a little more between them.
const SAG_MARGIN: f64 = 0.9;

/// Rounds of points added on the sides of triangles that sag too far.
const MAX_REFINEMENTS: usize = 12;

/// Steps along the image of a chord in the chart.
const BOW_STEPS: u32 = 8;

/// A side whose middle lies nearer its chord's than this, in cells, is taken
/// as straight.
const LEAST_BOW: f64 = 0.05;

type Turns = [i32; 2];

fn add(a: Turns, b: Turns) -> Turns {
    [a[0] + b[0], a[1] + b[1]]
}

fn negated(a: Turns) -> Turns {
    [-a[0], -a[1]]
}

fn cross(a: Vec2, b: Vec2) -> f64 {
    a.x().mul_add(b.y(), -(a.y() * b.x()))
}

/// Cells in a turn round the ring and round the tube: the chart's unit is the
/// interior grid's cell, and a period is a whole number of them either way.
#[derive(Clone, Copy)]
struct Period([f64; 2]);

impl Period {
    fn angles(self, p: Point2) -> (f64, f64) {
        (
            p.x() / self.0[0] * std::f64::consts::TAU,
            p.y() / self.0[1] * std::f64::consts::TAU,
        )
    }

    fn cells(self, u: f64, v: f64) -> Point2 {
        Point2::new(
            u / std::f64::consts::TAU * self.0[0],
            v / std::f64::consts::TAU * self.0[1],
        )
    }

    fn shift(self, by: Turns) -> Vec2 {
        Vec2::new(f64::from(by[0]) * self.0[0], f64::from(by[1]) * self.0[1])
    }

    /// The whole turns that bring `d` nearest zero.
    fn nearest(self, d: Vec2) -> Turns {
        #[allow(clippy::cast_possible_truncation)]
        [
            -(d.x() / self.0[0]).round() as i32,
            -(d.y() / self.0[1]).round() as i32,
        ]
    }
}

/// A corner of a walk: a mesh vertex, its chart point, and the whole turns
/// that carry that point to the corner's place. One vertex has one chart
/// point, so its copies lie exactly alike.
#[derive(Clone, Copy)]
struct Corner {
    id: u32,
    point: Point2,
    turns: Turns,
}

impl Corner {
    fn moved(mut self, by: Turns) -> Self {
        self.turns = add(self.turns, by);
        self
    }

    fn at(self, period: Period) -> Point2 {
        self.point + period.shift(self.turns)
    }
}

/// A closed walk with the face on its left, and the whole turns it makes.
struct Walk {
    corners: Vec<Corner>,
    winding: Turns,
}

/// Where a walk passes a corner: the corner's place, and the steps on to the
/// next corner and back to the one before.
struct Passing {
    here: Point2,
    on: Vec2,
    back: Vec2,
}

impl Passing {
    /// Whether a segment leaving along `d` runs into the face, and clear of
    /// the walk itself: along a cut only rounding tells the sides apart.
    fn opens_toward(&self, d: Vec2) -> bool {
        let left = |a: Vec2, b: Vec2| cross(a, b) > MIN_SINE * a.length() * b.length();
        if cross(self.on, self.back) > 0.0 {
            left(self.on, d) && left(d, self.back)
        } else {
            left(d, self.back) || left(self.on, d)
        }
    }
}

impl Walk {
    /// The walk along `ids`' chart points; `None` when it has fewer than
    /// three samples or a step too long to tell its way.
    fn along(ids: &[u32], points: &DetHashMap<u32, Point2>, period: Period) -> Option<Self> {
        if ids.len() < 3 {
            return None;
        }
        let mut corners: Vec<Corner> = Vec::with_capacity(ids.len() + 1);
        for id in ids.iter().chain(ids.first()) {
            let point = *points.get(id)?;
            let mut corner = Corner {
                id: *id,
                point,
                turns: [0, 0],
            };
            if let Some(last) = corners.last() {
                let step = point - last.at(period);
                corner.turns = period.nearest(step);
                let step = step + period.shift(corner.turns);
                if step.x().abs() > MAX_STEP * period.0[0]
                    || step.y().abs() > MAX_STEP * period.0[1]
                {
                    return None;
                }
            }
            corners.push(corner);
        }
        let winding = corners.pop()?.turns;
        Some(Self { corners, winding })
    }

    /// The corner `i` steps along, any number of times round.
    fn corner(&self, i: usize) -> Corner {
        let n = self.corners.len();
        #[allow(clippy::cast_possible_truncation, clippy::cast_possible_wrap)]
        let rounds = (i / n) as i32;
        self.corners[i % n].moved([self.winding[0] * rounds, self.winding[1] * rounds])
    }

    fn passings(&self, period: Period) -> Vec<Passing> {
        let n = self.corners.len();
        (0..n)
            .map(|i| {
                let here = self.corner(i + n).at(period);
                Passing {
                    here: self.corner(i).at(period),
                    on: self.corner(i + n + 1).at(period) - here,
                    back: self.corner(i + n - 1).at(period) - here,
                }
            })
            .collect()
    }

    fn chords(&self, period: Period) -> impl Iterator<Item = (Point2, Point2)> + '_ {
        (0..self.corners.len())
            .map(move |i| (self.corner(i).at(period), self.corner(i + 1).at(period)))
    }

    /// Twice the area a closed walk encloses, positive counter-clockwise.
    fn twice_area(&self, period: Period) -> f64 {
        let from = self.corners[0].at(period);
        self.chords(period)
            .map(|(a, b)| cross(a - from, b - from))
            .sum()
    }

    /// Both walks as one: this one from corner `i`, along the cut `via` to
    /// corner `j` of `other` moved by `by`, round it and back.
    fn joined(&self, i: usize, other: &Self, j: usize, by: Turns, via: &[Corner]) -> Self {
        let (n, m) = (self.corners.len(), other.corners.len());
        let mut corners = Vec::with_capacity(n + m + 2 * via.len() + 2);
        let round = other.winding;
        if via.is_empty() {
            // The two corners are one vertex.
            corners.extend((0..m).map(|k| other.corner(j + k).moved(by)));
        } else {
            corners.push(self.corner(i));
            corners.extend_from_slice(via);
            corners.extend((0..=m).map(|k| other.corner(j + k).moved(by)));
            corners.extend(via.iter().rev().map(|c| c.moved(round)));
        }
        corners.extend((0..n).map(|k| self.corner(i + k).moved(round)));
        Self {
            corners,
            winding: add(self.winding, round),
        }
    }

    /// The two walks a closed one becomes when the cut `via` runs from its
    /// corner `i` to its corner `j` moved by `by`: they wind `by`, either way.
    fn opened(&self, i: usize, j: usize, by: Turns, via: &[Corner]) -> [Self; 2] {
        let n = self.corners.len();
        let run = |from: usize, to: usize, by: Turns| {
            (0..(to + n - from) % n).map(move |k| self.corner(from + k).moved(by))
        };
        let mut there = vec![self.corner(i)];
        there.extend_from_slice(via);
        there.extend(run(j, i, by));
        let back = negated(by);
        let mut here = vec![self.corner(j)];
        here.extend(via.iter().rev().map(|c| c.moved(back)));
        here.extend(run(i, j, back));
        [
            Self {
                corners: there,
                winding: by,
            },
            Self {
                corners: here,
                winding: back,
            },
        ]
    }
}

/// A segment across the face from corner `i` of one walk to corner `j` of
/// walk `to`, moved by `by`.
struct Cut {
    i: usize,
    to: usize,
    j: usize,
    by: Turns,
}

/// The walks being joined, and the vertices made on the way.
struct Joiner {
    period: Period,
    /// Id of the first vertex made here.
    first_id: u32,
    /// Chart points of the vertices made here.
    made: Vec<Point2>,
}

impl Joiner {
    /// Join `walks` into the one polygon that bounds the face.
    fn polygon(&mut self, mut walks: Vec<Walk>) -> Option<Vec<Corner>> {
        let mut opened = false;
        // Loops that pass one vertex are joined there.
        let mut k = 0;
        while k < walks.len() {
            if let Some((i, other, j, by)) = self.touching(&walks, k) {
                let walk = walks[k].joined(i, &walks[other], j, by, &[]);
                walks[k] = walk;
                walks.remove(other);
                k -= usize::from(other < k);
            } else {
                k += 1;
            }
        }
        loop {
            // From the shortest walk, so the pairs to weigh are few.
            let from = (0..walks.len()).min_by_key(|&k| walks[k].corners.len())?;
            let last = walks.swap_remove(from);
            if walks.is_empty() {
                if last.winding != [0, 0] {
                    return None;
                }
                if last.twice_area(self.period) > 0.0 {
                    return Some(last.corners);
                }
                if opened {
                    return None;
                }
                // The torus less what the walk goes round.
                opened = true;
                walks.push(last);
                let cut = self.cut(&walks, None)?;
                let via = self.via(walks[0].corner(cut.i), walks[0].corner(cut.j).moved(cut.by));
                walks = walks[0].opened(cut.i, cut.j, cut.by, &via).into();
                continue;
            }
            let cut = self.cut(&walks, Some(&last))?;
            let to = &walks[cut.to];
            let via = self.via(last.corner(cut.i), to.corner(cut.j).moved(cut.by));
            walks[cut.to] = last.joined(cut.i, to, cut.j, cut.by, &via);
        }
    }

    /// A vertex walk `k` shares with another, each passing it on the side the
    /// face lies: `(corner, other walk, its corner, turns between them)`.
    fn touching(&self, walks: &[Walk], k: usize) -> Option<(usize, usize, usize, Turns)> {
        let mut places: DetHashMap<u32, usize> = DetHashMap::default();
        for (i, corner) in walks[k].corners.iter().enumerate() {
            places.entry(corner.id).or_insert(i);
        }
        let mine = walks[k].passings(self.period);
        for (other, walk) in walks.iter().enumerate().filter(|&(other, _)| other != k) {
            let theirs = walk.passings(self.period);
            for (j, corner) in walk.corners.iter().enumerate() {
                let Some(&i) = places.get(&corner.id) else {
                    continue;
                };
                if mine[i].opens_toward(theirs[j].on) && theirs[j].opens_toward(mine[i].on) {
                    let by = add(walks[k].corners[i].turns, negated(corner.turns));
                    return Some((i, other, j, by));
                }
            }
        }
        None
    }

    /// The shortest cut found from `from` to any of `walks`, or, with none,
    /// from the one walk to its own copy some turns on.
    fn cut(&self, walks: &[Walk], from: Option<&Walk>) -> Option<Cut> {
        let source = from.or_else(|| walks.first())?;
        let starts = source.passings(self.period);
        let ends: Vec<(usize, usize, Passing)> = walks
            .iter()
            .enumerate()
            .flat_map(|(to, walk)| {
                walk.passings(self.period)
                    .into_iter()
                    .enumerate()
                    .map(move |(j, passing)| (to, j, passing))
            })
            .collect();
        let mut chords: Vec<(Point2, Point2)> = walks
            .iter()
            .flat_map(|walk| walk.chords(self.period))
            .collect();
        if let Some(from) = from {
            chords.extend(from.chords(self.period));
        }
        let mut weighed = 0;
        for pairs in PAIRS {
            let all = starts.len() * ends.len();
            if weighed >= all {
                break;
            }
            weighed = pairs;
            // The same share of either side's corners.
            #[allow(
                clippy::cast_precision_loss,
                clippy::cast_possible_truncation,
                clippy::cast_sign_loss
            )]
            let stride = (all as f64 / pairs as f64).sqrt().ceil().max(1.0) as usize;
            let mut found: Vec<(f64, Cut)> = Vec::new();
            for (i, start) in starts.iter().enumerate().step_by(stride) {
                for (to, j, end) in ends.iter().step_by(stride) {
                    if from.is_none() && i == *j {
                        continue;
                    }
                    let d = end.here - start.here;
                    let near = self.period.nearest(d);
                    for (x, y) in (-1..=1).flat_map(|x| (-1..=1).map(move |y| (x, y))) {
                        let by = add(near, [x, y]);
                        if from.is_none() && by == [0, 0] {
                            continue;
                        }
                        let d = d + self.period.shift(by);
                        // Both sides of an earlier cut lie on one another.
                        let apart = d.length_squared() > SAME_PLACE;
                        if apart && start.opens_toward(d) && end.opens_toward(d * -1.0) {
                            let (to, j) = (*to, *j);
                            found.push((d.length_squared(), Cut { i, to, j, by }));
                        }
                    }
                }
            }
            found.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
            let rest = found.split_off(found.len().min(MAX_TRIES));
            let stride = rest.len().div_ceil(MAX_TRIES).max(1);
            for (_, cut) in found.into_iter().chain(rest.into_iter().step_by(stride)) {
                let p = starts[cut.i].here;
                let q = walks[cut.to].corner(cut.j).moved(cut.by).at(self.period);
                if !self.crossed(p, q, &chords) {
                    return Some(cut);
                }
            }
        }
        None
    }

    /// Whether any copy of a chord meets the segment `pq`, other than at an
    /// end of both.
    fn crossed(&self, p: Point2, q: Point2, chords: &[(Point2, Point2)]) -> bool {
        // The turns that bring a chord's span over the segment's.
        let copies = |lo: f64, hi: f64, c: f64, d: f64, turn: f64| {
            #[allow(clippy::cast_possible_truncation)]
            let (first, last) = (
                ((lo - c.max(d)) / turn).ceil() as i32,
                ((hi - c.min(d)) / turn).floor() as i32,
            );
            first..=last
        };
        let (x, y) = (
            (p.x().min(q.x()), p.x().max(q.x())),
            (p.y().min(q.y()), p.y().max(q.y())),
        );
        let same = |a: Point2, b: Point2| (a - b).length_squared() < SAME_PLACE;
        chords.iter().any(|&(c, d)| {
            copies(x.0, x.1, c.x(), d.x(), self.period.0[0]).any(|i| {
                copies(y.0, y.1, c.y(), d.y(), self.period.0[1]).any(|j| {
                    let by = self.period.shift([i, j]);
                    let (c, d) = (c + by, d + by);
                    if same(c, p) || same(c, q) || same(d, p) || same(d, q) {
                        return false;
                    }
                    let (along, chord) = (q - p, d - c);
                    cross(along, c - p) * cross(along, d - p) <= 0.0
                        && cross(chord, p - c) * cross(chord, q - c) <= 0.0
                })
            })
        })
    }

    /// The points of the cut from `a` to `b`, a cell apart at most. There is
    /// always one: a neighbouring face may draw the bare chord itself.
    fn via(&mut self, a: Corner, b: Corner) -> Vec<Corner> {
        let (p, q) = (a.at(self.period), b.at(self.period));
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let steps = ((q - p).length().ceil() as u32).max(2);
        (1..steps)
            .map(|k| {
                let point = p + (q - p) * (f64::from(k) / f64::from(steps));
                self.made.push(point);
                #[allow(clippy::cast_possible_truncation)]
                let id = self.first_id + (self.made.len() - 1) as u32;
                Corner {
                    id,
                    point,
                    turns: [0, 0],
                }
            })
            .collect()
    }
}

/// The walk along each loop in the torus's chart; `None` when one is too
/// coarse to follow.
fn walks(
    torus: &ToroidalSurface,
    loops: &[Vec<u32>],
    positions: &[Point3],
    period: Period,
) -> Option<Vec<Walk>> {
    let mut points: DetHashMap<u32, Point2> = DetHashMap::default();
    for &id in loops.iter().flatten() {
        let (u, v) = torus.project_point(*positions.get(id as usize)?);
        let turn = std::f64::consts::TAU;
        points.insert(
            id,
            Point2::new(u / turn * period.0[0], v / turn * period.0[1]),
        );
    }
    loops
        .iter()
        .map(|ids| Walk::along(ids, &points, period))
        .collect()
}

/// The boundary of a torus face in shared samples.
#[derive(Clone)]
pub(in crate::tessellate) struct FaceLoops {
    /// The samples of each wire in the order it runs them, closed without
    /// repeating the first; none for a wire that bounds nothing, never leaving
    /// its vertex or running all its edges both ways.
    pub loops: Vec<Vec<u32>>,
    /// How often each step is taken more often than the step back: a seam the
    /// wires run both ways bounds nothing.
    pub steps: DetHashMap<(u32, u32), u32>,
}

impl FaceLoops {
    /// `None` when a wire is open or one of its edges has no shared samples.
    pub(in crate::tessellate) fn read(
        topo: &Topology,
        face: &Face,
        chains: &DetHashMap<usize, Vec<u32>>,
    ) -> Result<Option<Self>, crate::OperationsError> {
        let mut loops = Vec::new();
        for &wire in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
            if !topo.wire(wire)?.is_closed() {
                return Ok(None);
            }
            let Some(ids) = wire_samples(topo, wire, chains)? else {
                return Ok(None);
            };
            if ids.len() >= 2 {
                loops.push(ids);
            }
        }
        Ok(Some(Self::of(loops)))
    }

    pub(in crate::tessellate) fn of(mut loops: Vec<Vec<u32>>) -> Self {
        let mut steps: DetHashMap<(u32, u32), u32> = DetHashMap::default();
        for ids in &loops {
            for (&a, &b) in ids.iter().zip(ids.iter().cycle().skip(1)) {
                match steps.get_mut(&(b, a)) {
                    Some(1) => {
                        steps.remove(&(b, a));
                    }
                    Some(count) => *count -= 1,
                    None => *steps.entry((a, b)).or_insert(0) += 1,
                }
            }
        }
        // An untrimmed torus's outline runs its seams both ways.
        loops.retain(|ids| {
            let mut around = ids.iter().zip(ids.iter().cycle().skip(1));
            around.any(|(&a, &b)| steps.contains_key(&(a, b)))
        });
        Self { loops, steps }
    }

    /// The loops run so that a face `left` of them as stored, or right of them,
    /// lies on their left.
    pub(in crate::tessellate) fn wound(&self, left: bool) -> Cow<'_, [Vec<u32>]> {
        if left {
            return Cow::Borrowed(&self.loops);
        }
        let back = |ids: &Vec<u32>| ids.iter().rev().copied().collect();
        Cow::Owned(self.loops.iter().map(back).collect())
    }

    /// Whether `indices` are the mesh of the face on one side of the loops, and
    /// whether that is the left: they face out but for folds no wider than
    /// `fold`, use every edge once each way, and each step of the loops once
    /// with the face on its left, or once with it on its right. Vertices from
    /// `own` on are the mesh's own.
    pub(in crate::tessellate) fn covered_side(
        &self,
        torus: &ToroidalSurface,
        positions: &[Point3],
        own: usize,
        indices: &[u32],
        fold: f64,
    ) -> Option<bool> {
        if self.steps.values().any(|&count| count != 1)
            || !faces_out(torus, positions, indices, fold)?
        {
            return None;
        }
        let open = open_edges(own, indices)?;
        if open.len() != self.steps.len() || open.is_empty() {
            return None;
        }
        [true, false].into_iter().find(|&left| {
            open.iter()
                .all(|&(a, b)| self.steps.contains_key(&if left { (a, b) } else { (b, a) }))
        })
    }

    /// The side of the loops the face lies on, where they tell it together: a
    /// face is one piece, and on the wrong side of a patch and its window, of a
    /// band and its window, or of two bites out of the ring lie several. `None`
    /// for one loop, or two round the torus, which part it in two pieces alike.
    pub(in crate::tessellate) fn told_side(
        &self,
        torus: &ToroidalSurface,
        positions: &[Point3],
    ) -> Option<bool> {
        if self.loops.len() < 2 {
            return None;
        }
        let period = Period([std::f64::consts::TAU; 2]);
        let walks = walks(torus, &self.loops, positions, period)?;
        if walks.iter().fold([0, 0], |sum, w| add(sum, w.winding)) != [0, 0] {
            return None;
        }
        let round = walks.iter().filter(|w| w.winding != [0, 0]).count();
        let areas: Vec<f64> = walks
            .iter()
            .filter(|w| w.winding == [0, 0])
            .map(|w| w.twice_area(period))
            .collect();
        let patches = areas.iter().filter(|&&area| area > 0.0).count();
        match (round, patches, areas.len() - patches) {
            (2, 0, 1..) | (0, 0 | 1, 2..) => Some(true),
            (2, 1.., 0) | (0, 2.., 0 | 1) => Some(false),
            (0, 1, 1) => Some(areas.iter().sum::<f64>() > 0.0),
            _ => None,
        }
    }
}

/// Whether every triangle wider than `fold` faces out of the tube; `None` for a
/// vertex amiss.
fn faces_out(
    torus: &ToroidalSurface,
    positions: &[Point3],
    indices: &[u32],
    fold: f64,
) -> Option<bool> {
    #[cfg(test)]
    test_hooks::audit();
    for t in indices.chunks_exact(3) {
        let a = *positions.get(t[0] as usize)?;
        let ab = *positions.get(t[1] as usize)? - a;
        let ac = *positions.get(t[2] as usize)? - a;
        let normal = ab.cross(ac);
        if normal.dot(outward(torus, a + (ab + ac) * (1.0 / 3.0))) < 0.0 {
            let longest = ab.length().max(ac.length()).max((ac - ab).length());
            if normal.length() > fold * longest {
                return Some(false);
            }
        }
    }
    Some(true)
}

/// The edges used one way and not the other; `None` where one is used twice
/// the same way. Vertices from `own` on, the mesh's own, are taken by number,
/// so the few before it alone are looked up.
///
/// Each vertex's steps on are held against the steps to it, without a table of
/// edges: this reads every triangle of every trimmed torus face.
pub(in crate::tessellate) fn open_edges(own: usize, indices: &[u32]) -> Option<Vec<(u32, u32)>> {
    let last = indices.iter().max().map_or(0, |&id| id as usize + 1);
    let ours = last.saturating_sub(own);
    let mut shared: Vec<u32> = Vec::new();
    let mut known: DetHashMap<u32, usize> = DetHashMap::default();
    let places: Vec<usize> = indices
        .iter()
        .map(|&id| {
            (id as usize).checked_sub(own).unwrap_or_else(|| {
                *known.entry(id).or_insert_with(|| {
                    shared.push(id);
                    ours + shared.len() - 1
                })
            })
        })
        .collect();
    let count = ours + shared.len();
    // The steps of the triangles' corners, by the vertex they are at.
    let mut from = vec![0_usize; count + 1];
    for &place in &places {
        from[place + 1] += 1;
    }
    for k in 0..count {
        from[k + 1] += from[k];
    }
    let mut next = from.clone();
    let mut steps = vec![(0, 0); places.len()];
    for t in places.chunks_exact(3) {
        for (at, on, back) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)] {
            let slot = &mut next[t[at]];
            steps[*slot] = (t[on], t[back]);
            *slot += 1;
        }
    }
    #[allow(clippy::cast_possible_truncation)]
    let id = |place: usize| {
        place
            .checked_sub(ours)
            .map_or_else(|| (own + place) as u32, |k| shared[k])
    };
    let (mut on, mut back) = (vec![usize::MAX; count], vec![usize::MAX; count]);
    let mut open = Vec::new();
    for at in 0..count {
        let steps = &steps[from[at]..from[at + 1]];
        for &(to, of) in steps {
            if to == at || on[to] == at || back[of] == at {
                return None;
            }
            on[to] = at;
            back[of] = at;
        }
        let ends = steps.iter().filter(|&&(to, _)| back[to] != at);
        open.extend(ends.map(|&(to, _)| (id(at), id(to))));
    }
    Some(open)
}

/// Area of the face left of `walks`, in `[0, whole)`, by Green's theorem along
/// their chart chords; `None` when their turns do not cancel.
fn area_left_of(torus: &ToroidalSurface, walks: &[Walk], period: Period) -> Option<f64> {
    use std::f64::consts::TAU;
    let (major, minor) = (torus.major_radius(), torus.minor_radius());
    if walks.iter().fold([0, 0], |sum, w| add(sum, w.winding)) != [0, 0] {
        return None;
    }
    // `r (R v + r sin v)`, whose slope is the area element, over the chord's
    // `v` range on average.
    let mean = |from: f64, to: f64| {
        let step = to - from;
        let sine = if step.abs() < 1e-4 {
            (0.5 * (from + to)).sin()
        } else {
            (from.cos() - to.cos()) / step
        };
        minor * major.mul_add(0.5 * (from + to), minor * sine)
    };
    let area: f64 = walks
        .iter()
        .map(|walk| {
            let under: f64 = walk
                .chords(period)
                .map(|(a, b)| {
                    let ((u0, v0), (u1, v1)) = (period.angles(a), period.angles(b));
                    mean(v0, v1) * (u1 - u0)
                })
                .sum();
            // What a turn of the tube adds, up to whole tori.
            let start = period.angles(walk.corners[0].at(period)).0;
            (minor * major * TAU * f64::from(walk.winding[1])).mul_add(start, -under)
        })
        .sum();
    Some(area.rem_euclid(TAU * TAU * major * minor))
}

/// Whether a mesh with vertices of its own is that of the face left of
/// `loops` (ids into `rim`): it faces out but for folds within the deflection,
/// uses every edge once each way but for a rim as long as the loops, and lies
/// on their left.
pub(in crate::tessellate) fn covers_left_of(
    torus: &ToroidalSurface,
    loops: &[Vec<u32>],
    rim: &[Point3],
    mesh: &TriangleMesh,
    deflection: f64,
) -> bool {
    if faces_out(torus, &mesh.positions, &mesh.indices, deflection) != Some(true) {
        return false;
    }
    // A slit's sides may each have vertices of their own: joined by place.
    let Some(ends) = open_edges(0, &mesh.indices) else {
        return false;
    };
    let at = |i: u32| mesh.positions[i as usize];
    let key = |p: Point3| point_merge_key(p, MERGE_GRID);
    let mut edges: DetHashMap<_, f64> = DetHashMap::default();
    for (a, b) in ends {
        let (p, q) = (at(a), at(b));
        if edges.insert((key(p), key(q)), (q - p).length()).is_some() {
            return false;
        }
    }
    let area: f64 = mesh
        .indices
        .chunks_exact(3)
        .map(|t| 0.5 * (at(t[1]) - at(t[0])).cross(at(t[2]) - at(t[0])).length())
        .sum();
    let steps = || {
        loops.iter().flat_map(|ids| {
            ids.iter()
                .zip(ids.iter().cycle().skip(1))
                .map(|(&a, &b)| (rim[a as usize], rim[b as usize]))
        })
    };
    let open: Vec<_> = edges
        .iter()
        .filter(|&(&(p, q), _)| !edges.contains_key(&(q, p)))
        .collect();
    let taken: DetHashSet<_> = steps().map(|(p, q)| (key(p), key(q))).collect();
    if open.len() == taken.len() && open.iter().all(|(edge, _)| taken.contains(edge)) {
        return !open.is_empty();
    }
    // Rims sampled apart from the loops: told by their length and the area.
    let period = Period([std::f64::consts::TAU; 2]);
    let Some(expected) =
        walks(torus, loops, rim, period).and_then(|walks| area_left_of(torus, &walks, period))
    else {
        return false;
    };
    let length: f64 = steps().map(|(p, q)| (q - p).length()).sum();
    let found: f64 = open.iter().map(|(_, length)| **length).sum();
    let whole = std::f64::consts::TAU.powi(2) * torus.major_radius() * torus.minor_radius();
    let slack = 4.0 * deflection * (expected / torus.minor_radius() + length);
    (found - length).abs() <= 0.05 * length
        && (area - expected).abs() <= slack
        && (2.0 * slack..whole - 2.0 * slack).contains(&expected)
}

/// The way out of the tube at a point near it.
fn outward(torus: &ToroidalSurface, p: Point3) -> Vec3 {
    let d = p - torus.center();
    let flat = d - torus.z_axis() * d.dot(torus.z_axis());
    let Ok(ray) = flat.normalize() else {
        return d;
    };
    d - ray * torus.major_radius()
}

/// Append the mesh of the face left of `loops` to `merged`, wound along the
/// carrier's outward normal: triangles, and vertices for its cuts and its
/// interior.
///
/// Each loop holds ordered vertex ids (no closing duplicate) in the stored
/// traversal of its wire. Returns `false`, with `merged` as it was, when the
/// loops bound no single region of the torus, no clear cut joins them, or the
/// chart cannot be triangulated along them. The caller checks the mesh
/// against the boundary.
pub(in crate::tessellate) fn mesh_torus_region(
    torus: &ToroidalSurface,
    loops: &[Vec<u32>],
    deflection: f64,
    angular_tol: f64,
    merged: &mut TriangleMesh,
) -> bool {
    #[cfg(test)]
    if !test_hooks::enter() {
        return false;
    }
    let (major, minor) = (torus.major_radius(), torus.minor_radius());
    if loops.is_empty() || loops.len() > MAX_LOOPS || major <= minor {
        return false;
    }
    // A square cell with its corners half a step from its middle, so no
    // interior triangle sags past the deflection.
    #[allow(clippy::cast_precision_loss)]
    let period = Period([major + minor, minor].map(|radius| {
        let steps = segments_for_chord_deviation_a(
            radius,
            std::f64::consts::TAU,
            deflection,
            angular_tol,
            true,
        );
        (steps.max(8) as f64 * std::f64::consts::SQRT_2).ceil()
    }));
    let Some(walks) = walks(torus, loops, &merged.positions, period) else {
        return false;
    };
    #[allow(clippy::cast_possible_truncation)]
    let first_id = merged.positions.len() as u32;
    let mut joiner = Joiner {
        period,
        first_id,
        made: Vec::new(),
    };
    let Some(polygon) = joiner.polygon(walks) else {
        return false;
    };
    let mut made = joiner.made;
    let Some(triangles) = triangulate(
        torus,
        &polygon,
        period,
        deflection,
        &merged.positions,
        &mut made,
    ) else {
        return false;
    };
    for point in made {
        let (u, v) = period.angles(point);
        merged.positions.push(torus.evaluate(u, v));
        merged.normals.push(torus.normal(u, v));
    }
    merged.indices.extend(triangles.into_iter().flatten());
    true
}

/// What [`Facets::excess`] is at least, for a triangle that faces inward.
const TURNED_OVER: f64 = 1e100;

fn sides_of([a, b, c]: [usize; 3]) -> [(usize, usize); 3] {
    [(a, b), (b, c), (c, a)]
}

/// How the triangles of a face are judged in space.
struct Facets<'a> {
    torus: &'a ToroidalSurface,
    /// The polygon's sides, either way round.
    bounding: DetHashSet<(usize, usize)>,
    /// How far a triangle may sag.
    within: f64,
}

impl Facets<'_> {
    /// How far triangle `t` sags past what it may, where its own sides on the
    /// polygon do not; from [`TURNED_OVER`] on when it faces inward.
    fn excess(&self, points: &[Option<Point3>], t: [usize; 3]) -> Option<f64> {
        let mut corners = [Point3::new(0.0, 0.0, 0.0); 3];
        for (corner, at) in corners.iter_mut().zip(t) {
            *corner = (*points.get(at)?)?;
        }
        let [a, b, c] = corners;
        let off = |p: Point3| (outward(self.torus, p).length() - self.torus.minor_radius()).abs();
        let centre = a + (b - a + (c - a)) * (1.0 / 3.0);
        let (normal, out) = ((b - a).cross(c - a), outward(self.torus, centre));
        let facing = normal.dot(out);
        let size = normal.length() * out.length();
        if facing <= 1e-9 * size {
            return Some(TURNED_OVER);
        }
        let mut allowed = self.within;
        let mut sag = off(centre);
        for (side, (p, q)) in sides_of(t).into_iter().zip([(a, b), (b, c), (c, a)]) {
            let middle = off(p + (q - p) * 0.5);
            sag = sag.max(middle);
            if self.bounding.contains(&side) {
                allowed = allowed.max(middle * (1.0 + 1e-9));
            }
        }
        Some((sag - allowed).max(0.0))
    }

    /// Turn the free side of a triangle that faces inward between two sides of
    /// the polygon: three points of a cut lie on one line, and rounding alone
    /// may leave a triangle on them.
    fn turn_ears(&self, points: &[Option<Point3>], triangles: &mut [[usize; 3]]) -> Option<()> {
        for k in 0..triangles.len() {
            if self.excess(points, triangles[k])? < TURNED_OVER {
                continue;
            }
            let mut free = (0..3).filter(|&i| !self.bounding.contains(&sides_of(triangles[k])[i]));
            let (Some(i), None) = (free.next(), free.next()) else {
                continue;
            };
            let [a, b, tip] = [0, 1, 2].map(|n| triangles[k][(i + n) % 3]);
            let beyond = triangles.iter().enumerate().find_map(|(other, &t)| {
                let at = sides_of(t).iter().position(|&side| side == (b, a))?;
                Some((other, t[(at + 2) % 3]))
            });
            if let Some((other, far)) = beyond {
                triangles[k] = [a, far, tip];
                triangles[other] = [far, b, tip];
            }
        }
        Some(())
    }
}

/// What lies in the chart between one long side of the polygon and the image
/// of its chord in space: a point there is past the chord, not in the face.
struct Bow {
    /// From one end along the image to the other.
    image: Vec<Point2>,
    low: Point2,
    high: Point2,
}

impl Bow {
    /// The bows of the polygon's sides that stand off their chords.
    fn all(
        torus: &ToroidalSurface,
        polygon: &[Corner],
        period: Period,
        shared: &[Point3],
    ) -> Vec<Self> {
        (0..polygon.len())
            .filter_map(|i| {
                let ends = [polygon[i], polygon[(i + 1) % polygon.len()]];
                let [a, b] = ends.map(|end| shared.get(end.id as usize).copied());
                let (a, b) = (a?, b?);
                let [p, q] = ends.map(|end| end.at(period));
                let image: Vec<Point2> = (0..=BOW_STEPS)
                    .map(|k| {
                        let t = f64::from(k) / f64::from(BOW_STEPS);
                        let straight = p + (q - p) * t;
                        if k == 0 || k == BOW_STEPS {
                            return straight;
                        }
                        let (u, v) = torus.project_point(a + (b - a) * t);
                        let at = period.cells(u, v);
                        at + period.shift(period.nearest(at - straight))
                    })
                    .collect();
                let middle = image[BOW_STEPS as usize / 2] - (p + (q - p) * 0.5);
                if middle.length() < LEAST_BOW {
                    return None;
                }
                let mut bow = Self {
                    low: p,
                    high: p,
                    image,
                };
                for at in &bow.image {
                    bow.low = Point2::new(bow.low.x().min(at.x()), bow.low.y().min(at.y()));
                    bow.high = Point2::new(bow.high.x().max(at.x()), bow.high.y().max(at.y()));
                }
                Some(bow)
            })
            .collect()
    }

    /// Whether `p` lies in the bow, or within `clear` of its image.
    fn holds(&self, p: Point2, clear: f64) -> bool {
        if p.x() < self.low.x() - clear
            || p.x() > self.high.x() + clear
            || p.y() < self.low.y() - clear
            || p.y() > self.high.y() + clear
        {
            return false;
        }
        let mut inside = false;
        let next = self.image.iter().skip(1).chain(self.image.first());
        for (&a, &b) in self.image.iter().zip(next) {
            if (a.y() > p.y()) != (b.y() > p.y())
                && p.x() < a.x() + (p.y() - a.y()) / (b.y() - a.y()) * (b.x() - a.x())
            {
                inside = !inside;
            }
        }
        inside
            || self.image.windows(2).any(|pair| {
                let (along, to) = (pair[1] - pair[0], p - pair[0]);
                let t = (to.dot(along) / along.length_squared()).clamp(0.0, 1.0);
                (to - along * t).length() < clear
            })
    }
}

/// Triangles of the polygon's inside, counter-clockwise in the chart, with
/// the interior points they use added to `made`.
///
/// A triangle that sags past the deflection has a point added on its longest
/// side inside the polygon, round by round. `None` when some still does, by
/// more than its own sides on the polygon do.
fn triangulate(
    torus: &ToroidalSurface,
    polygon: &[Corner],
    period: Period,
    deflection: f64,
    shared: &[Point3],
    made: &mut Vec<Point2>,
) -> Option<Vec<[u32; 3]>> {
    let places: Vec<Point2> = polygon.iter().map(|corner| corner.at(period)).collect();
    let (mut low, mut high) = (places[0], places[0]);
    for p in &places {
        low = Point2::new(low.x().min(p.x()), low.y().min(p.y()));
        high = Point2::new(high.x().max(p.x()), high.y().max(p.y()));
    }
    let mut interior = interior_points(&places, low, high)?;
    let bows = Bow::all(torus, polygon, period, shared);
    let past = |p: Point2, clear: f64| bows.iter().any(|bow| bow.holds(p, clear));
    if !bows.is_empty() {
        interior.retain(|&p| !past(p, CLEARANCE));
    }
    let margin = Vec2::new(1.0, 1.0);
    let mut cdt = Cdt::with_capacity(
        (low + margin * -1.0, high + margin),
        places.len() + interior.len(),
    );
    let ids = cdt.insert_points_hilbert(&places).ok()?;
    let mut vertex: Vec<Option<u32>> = Vec::new();
    let assign = |vertex: &mut Vec<Option<u32>>, at: usize, id: u32| {
        if vertex.len() <= at {
            vertex.resize(at + 1, None);
        }
        // Two vertices at one chart point bound no region.
        vertex[at].replace(id).is_none_or(|other| other == id)
    };
    for (&at, corner) in ids.iter().zip(polygon) {
        if !assign(&mut vertex, at, corner.id) {
            return None;
        }
    }
    let sides: Vec<(usize, usize)> = ids
        .iter()
        .copied()
        .zip(ids.iter().copied().cycle().skip(1))
        .collect();
    let mut bounding: DetHashSet<(usize, usize)> = DetHashSet::default();
    for &(a, b) in &sides {
        cdt.insert_constraint(a, b).ok()?;
        bounding.extend([(a, b), (b, a)]);
    }
    // A sample may stand off the torus by its edge's own fit.
    let off = |p: Point3| outward(torus, p).length() - torus.minor_radius();
    let within = polygon
        .iter()
        .filter_map(|corner| shared.get(corner.id as usize))
        .map(|&p| deflection + off(p).abs())
        .fold(deflection, f64::max)
        * SAG_MARGIN
        + 1e-12 * torus.major_radius();
    let spare = within * (1.0 / SAG_MARGIN - 1.0);
    let facets = Facets {
        torus,
        bounding,
        within,
    };

    let mut added = interior;
    let mut points: Vec<Option<Point3>> = Vec::new();
    for round in 0..=MAX_REFINEMENTS {
        if !added.is_empty() {
            for (at, &point) in cdt.insert_points_hilbert(&added).ok()?.iter().zip(&added) {
                #[allow(clippy::cast_possible_truncation)]
                if !assign(&mut vertex, *at, (shared.len() + made.len()) as u32) {
                    return None;
                }
                made.push(point);
            }
        }
        for id in vertex.iter().skip(points.len()) {
            points.push(id.map(|id| {
                shared.get(id as usize).copied().unwrap_or_else(|| {
                    let (u, v) = period.angles(made[id as usize - shared.len()]);
                    torus.evaluate(u, v)
                })
            }));
        }
        let mut triangles = cdt.triangles_left_of(&sides);
        if triangles.is_empty() {
            return None;
        }
        let mut split: DetHashSet<(usize, usize)> = DetHashSet::default();
        added = Vec::new();
        for &t in &triangles {
            let sagging = facets.excess(&points, t)?;
            // One turned over is not helped by more points.
            if sagging <= 0.0 || sagging >= TURNED_OVER {
                continue;
            }
            let length = |(a, b): (usize, usize)| match (points[a], points[b]) {
                (Some(a), Some(b)) => (b - a).length_squared(),
                _ => 0.0,
            };
            let longest = sides_of(t)
                .into_iter()
                .filter(|side| !facets.bounding.contains(side))
                .max_by(|&a, &b| length(a).total_cmp(&length(b)));
            if let Some((a, b)) = longest {
                split.insert((a.min(b), a.max(b)));
            } else {
                let [a, b, c] = t.map(|at| cdt.vertices()[at]);
                added.push(a + (b - a + (c - a)) * (1.0 / 3.0));
            }
        }
        if (split.is_empty() && added.is_empty()) || round == MAX_REFINEMENTS {
            facets.turn_ears(&points, &mut triangles)?;
            return triangles
                .into_iter()
                .map(|t| {
                    let sound = facets.excess(&points, t)? <= spare;
                    let [a, b, c] = t;
                    sound.then_some([vertex[a]?, vertex[b]?, vertex[c]?])
                })
                .collect();
        }
        let vertices = cdt.vertices();
        added.extend(
            split
                .iter()
                .map(|&(a, b)| vertices[a] + (vertices[b] - vertices[a]) * 0.5)
                .filter(|&p| !past(p, LEAST_BOW)),
        );
        if made.len() + added.len() > 2 * MAX_INTERIOR_GRID_POINTS {
            return None;
        }
    }
    None
}

/// Points of the unit grid inside the polygon and clear of its boundary,
/// every other row half a cell on. `None` past the work limit.
fn interior_points(polygon: &[Point2], low: Point2, high: Point2) -> Option<Vec<Point2>> {
    let chords = || {
        polygon
            .iter()
            .copied()
            .zip(polygon.iter().copied().cycle().skip(1))
    };
    #[allow(clippy::cast_possible_truncation)]
    let cell = |x: f64| x.floor() as i32;
    // The chords beside each cell, and each row's crossings with the polygon.
    let mut beside: DetHashMap<(i32, i32), Vec<(Point2, Point2)>> = DetHashMap::default();
    let mut rows: DetHashMap<i32, Vec<f64>> = DetHashMap::default();
    let mut work = 0_usize;
    for (a, b) in chords() {
        let (x0, x1) = (a.x().min(b.x()), a.x().max(b.x()));
        let (y0, y1) = (a.y().min(b.y()), a.y().max(b.y()));
        for y in cell(y0 - CLEARANCE)..=cell(y1 + CLEARANCE) {
            for x in cell(x0 - CLEARANCE)..=cell(x1 + CLEARANCE) {
                beside.entry((x, y)).or_default().push((a, b));
                work += 1;
            }
            let row = f64::from(y);
            if (a.y() <= row) != (b.y() <= row) {
                let t = (row - a.y()) / (b.y() - a.y());
                rows.entry(y)
                    .or_default()
                    .push((b.x() - a.x()).mul_add(t, a.x()));
            }
            if work > MAX_INTERIOR_GRID_POINTS {
                return None;
            }
        }
    }
    let clear = |p: Point2| {
        beside
            .get(&(cell(p.x()), cell(p.y())))
            .is_none_or(|chords| {
                chords.iter().all(|&(a, b)| {
                    let along = b - a;
                    let t = (p - a).dot(along) / along.length_squared().max(f64::MIN_POSITIVE);
                    (p - (a + along * t.clamp(0.0, 1.0))).length() >= CLEARANCE
                })
            })
    };
    let mut points = Vec::new();
    for y in cell(low.y())..=cell(high.y()) {
        let Some(crossings) = rows.get_mut(&y) else {
            continue;
        };
        crossings.compact_sort_by(f64::total_cmp);
        let shift = if y.rem_euclid(2) == 1 { 0.5 } else { 0.0 };
        for span in crossings.chunks_exact(2) {
            for x in cell(span[0] - shift) + 1..=cell(span[1] - shift) {
                let point = Point2::new(f64::from(x) + shift, f64::from(y));
                if clear(point) {
                    points.push(point);
                }
                work += 1;
                if work > MAX_INTERIOR_GRID_POINTS {
                    return None;
                }
            }
        }
    }
    Some(points)
}

/// Turn the mesher off, and count the faces that reach it (tests).
#[cfg(test)]
pub(in crate::tessellate) mod test_hooks {
    use std::cell::Cell;

    thread_local! {
        static OFF: Cell<bool> = const { Cell::new(false) };
        static REACHED: Cell<usize> = const { Cell::new(0) };
        static AUDITS: Cell<usize> = const { Cell::new(0) };
    }

    pub(super) fn audit() {
        AUDITS.set(AUDITS.get() + 1);
    }

    /// Run `f` and count the meshes whose triangles were read.
    pub(in crate::tessellate) fn auditing<T>(f: impl FnOnce() -> T) -> (T, usize) {
        let before = AUDITS.get();
        let result = f();
        (result, AUDITS.get() - before)
    }

    pub(super) fn enter() -> bool {
        REACHED.set(REACHED.get() + 1);
        !OFF.get()
    }

    /// Run `f` with the mesher declining every face, as before it existed.
    pub(in crate::tessellate) fn without_region_mesh<T>(f: impl FnOnce() -> T) -> T {
        OFF.set(true);
        let result = f();
        OFF.set(false);
        result
    }

    /// Run `f` and count the faces that reached the mesher.
    pub(in crate::tessellate) fn counting<T>(f: impl FnOnce() -> T) -> (T, usize) {
        let before = REACHED.get();
        let result = f();
        (result, REACHED.get() - before)
    }
}
