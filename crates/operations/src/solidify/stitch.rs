//! Joining strands that lie on each other.
//!
//! Two strands are one edge where every sampled point of either lies within
//! the tolerance of the other, however each is parametrised and whatever
//! kind of curve it is. Where one runs along a stretch of another, or two
//! rings start at different points, they are first split at each other's
//! ends. The tolerance is worked up to from the kernel's own in steps of
//! ten, so what coincides exactly is settled before anything farther apart
//! is looked at: a wall thinner than the tolerance keeps its two sides.
//!
//! Nothing moves here. The strands of one edge, and the corners of one
//! vertex, are only recorded as such; `settle` places them.

use remus_math::aabb::Aabb3;
use remus_math::bvh::Bvh;
use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::DetHashMap;
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::EdgeCurve;

use super::CloseRefusal;
use super::soup::{Corner, LINEAR, Soup, Strand, Use};
use super::work::{Work, search_cost};

/// Points at which two strands are held against each other.
const SAMPLES: u32 = 9;

/// Points a strand without a closed form is first searched at.
const SEARCHED: u32 = 48;

/// Strands, and which of them are one edge, or parts of one.
#[derive(Debug)]
pub(super) struct Joints {
    /// The strand each is the same as, and whether that runs the other way.
    same: Vec<Option<(usize, bool)>>,
    /// The two parts each was split into.
    parts: Vec<Option<[usize; 2]>>,
    /// The corner each is the same as.
    corner: Vec<usize>,
    /// Uses of each strand, those joined to it included.
    uses: Vec<usize>,
}

/// What a strand turned out to be, and all strands that are the same.
#[derive(Debug, Clone, Default)]
pub(super) struct Bundle {
    /// The others, and whether each runs against the first.
    pub(super) others: Vec<(usize, bool)>,
}

impl Joints {
    fn new(soup: &Soup) -> Self {
        Self {
            same: vec![None; soup.strands.len()],
            parts: vec![None; soup.strands.len()],
            corner: (0..soup.corners.len()).collect(),
            uses: soup.counts(),
        }
    }

    /// The corner all that were joined to `corner` stand for.
    pub(super) fn corner(&self, mut corner: usize) -> usize {
        while self.corner[corner] != corner {
            corner = self.corner[corner];
        }
        corner
    }

    fn join_corners(&mut self, a: usize, b: usize) {
        let [a, b] = [a, b].map(|mut corner| {
            while self.corner[corner] != corner {
                // Halving the way keeps chains of corners short.
                self.corner[corner] = self.corner[self.corner[corner]];
                corner = self.corner[corner];
            }
            corner
        });
        self.corner[a.max(b)] = a.min(b);
    }

    /// Strands that bound one face, once.
    fn free(&self) -> Vec<usize> {
        (0..self.uses.len())
            .filter(|&strand| {
                self.uses[strand] == 1
                    && self.same[strand].is_none()
                    && self.parts[strand].is_none()
            })
            .collect()
    }

    fn join(&mut self, soup: &Soup, keep: usize, drop: usize, reversed: bool) {
        let [first, last] = soup.strands[drop].ends;
        let [start, end] = soup.strands[keep].ends;
        let (start, end) = if reversed { (end, start) } else { (start, end) };
        self.join_corners(first, start);
        self.join_corners(last, end);
        self.same[drop] = Some((keep, reversed));
        self.uses[keep] += self.uses[drop];
    }

    /// The strands that stand for `strand` in the end, in the order it runs.
    fn resolve(&self, strand: usize, forward: bool, into: &mut Vec<(usize, bool)>) {
        let mut pending = vec![(strand, forward)];
        while let Some((strand, forward)) = pending.pop() {
            if let Some((same, reversed)) = self.same[strand] {
                pending.push((same, forward != reversed));
            } else if let Some([first, second]) = self.parts[strand] {
                // The last one pushed is read first.
                pending.extend(if forward {
                    [(second, forward), (first, forward)]
                } else {
                    [(first, forward), (second, forward)]
                });
            } else {
                into.push((strand, forward));
            }
        }
    }
}

/// Join what lies within `tolerance`, and give every patch the strands that
/// stand for its own. What is one edge is listed under the strand that
/// stands for it.
///
/// # Errors
///
/// Refuses where telling what lies on what takes more than `work`.
pub(super) fn stitch(
    soup: &mut Soup,
    tolerance: f64,
    work: &mut Work,
) -> Result<(Joints, Vec<Bundle>), CloseRefusal> {
    let mut joints = Joints::new(soup);
    let mut reach = LINEAR.min(tolerance);
    loop {
        pair(soup, &mut joints, reach, work)?;
        if split_at_ends(soup, &mut joints, reach, work)? {
            pair(soup, &mut joints, reach, work)?;
        }
        if reach >= tolerance {
            break;
        }
        reach = (reach * 10.0).min(tolerance);
    }
    // Each corner stands under an earlier one.
    for corner in 0..joints.corner.len() {
        joints.corner[corner] = joints.corner[joints.corner[corner]];
    }
    let mut bundles = vec![Bundle::default(); soup.strands.len()];
    for strand in 0..soup.strands.len() {
        if joints.same[strand].is_some() {
            let mut stands = Vec::new();
            joints.resolve(strand, true, &mut stands);
            // One that was split after others had joined it has no single
            // strand to stand for it, and its parts carry its curve.
            if let [(stand, forward)] = stands[..] {
                bundles[stand].others.push((strand, !forward));
            }
        }
    }
    for patch in &mut soup.patches {
        for uses in &mut patch.loops {
            let mut resolved = Vec::with_capacity(uses.len());
            let mut stands = Vec::new();
            for used in uses.drain(..) {
                stands.clear();
                joints.resolve(used.strand, used.forward, &mut stands);
                let same = matches!(stands[..], [(strand, _)] if strand == used.strand);
                resolved.extend(stands.iter().map(|&(strand, forward)| Use {
                    strand,
                    forward,
                    image: used.image.clone().filter(|_| same),
                }));
            }
            *uses = resolved;
        }
    }
    Ok((joints, bundles))
}

type Cell = [i64; 3];

fn cell(point: Point3, size: f64) -> Cell {
    // Saturates where the grid runs out of integers, which costs time and
    // no pair: every pair found is measured.
    #[allow(clippy::cast_possible_truncation)]
    point.0.map(|value| (value / size).floor() as i64)
}

/// The first two strands found to lie on one, and whether each runs against
/// it. Two are as good as a thousand: which one belongs to it cannot be told.
#[derive(Debug, Clone, Copy, Default)]
struct Partners {
    found: [Option<(usize, bool)>; 2],
    /// Not every strand near this one was held against it.
    stopped: bool,
}

impl Partners {
    fn add(&mut self, other: usize, reversed: bool) {
        if let Some(free) = self.found.iter_mut().find(|found| found.is_none()) {
            *free = Some((other, reversed));
        }
    }

    fn holds(&self, other: usize) -> bool {
        self.found.iter().flatten().any(|&(held, _)| held == other)
    }

    const fn is_full(&self) -> bool {
        self.found[1].is_some()
    }

    const fn only(&self) -> Option<(usize, bool)> {
        if self.is_full() { None } else { self.found[0] }
    }
}

/// Join every free strand to the one other that lies on it. One that has
/// several is left alone: which two belong together cannot be told.
///
/// Strands that lie on each other have their middles within the reach too, so
/// each is looked up under that alone, and the search for one ends with the
/// second that lies on it.
fn pair(soup: &Soup, joints: &mut Joints, reach: f64, work: &mut Work) -> Result<(), CloseRefusal> {
    let free = joints.free();
    let ends: Vec<[Point3; 2]> = free
        .iter()
        .map(|&strand| [soup.at(strand, 0.0), soup.at(strand, 1.0)])
        .collect();
    let place = |[start, end]: [Point3; 2]| cell(start + (end - start) * 0.5, reach);
    let mut grid: DetHashMap<Cell, Vec<usize>> = DetHashMap::default();
    for (index, &ends) in ends.iter().enumerate() {
        grid.entry(place(ends)).or_default().push(index);
    }
    let mut partners = vec![Partners::default(); free.len()];
    for index in 0..free.len() {
        let [x, y, z] = place(ends[index]);
        let mut cells = Vec::with_capacity(27);
        for i in -1..=1 {
            for j in -1..=1 {
                for k in -1..=1 {
                    cells.push([
                        x.saturating_add(i),
                        y.saturating_add(j),
                        z.saturating_add(k),
                    ]);
                }
            }
        }
        // Where the grid ends several are the same.
        cells.dedup();
        for &other in cells.iter().filter_map(|cell| grid.get(cell)).flatten() {
            if partners[index].is_full() {
                partners[index].stopped = true;
                break;
            }
            work.take(1)?;
            // An earlier one has been held against this already, unless it
            // had enough before.
            let is_known = other < index && !partners[other].stopped;
            if other == index || is_known || partners[index].holds(other) {
                continue;
            }
            let (a, b) = (index.min(other), index.max(other));
            if let Some(reversed) =
                is_same(soup, (free[a], ends[a]), (free[b], ends[b]), reach, work)?
            {
                partners[index].add(other, reversed);
                partners[other].add(index, reversed);
            }
        }
    }
    for index in 0..free.len() {
        if let Some((other, reversed)) = partners[index].only()
            && other > index
            && partners[other].only().is_some()
        {
            joints.join(soup, free[index], free[other], reversed);
        }
    }
    Ok(())
}

/// Whether two strands lie on each other, and then whether they run against
/// each other.
fn is_same(
    soup: &Soup,
    (a, [start, end]): (usize, [Point3; 2]),
    (b, [first, last]): (usize, [Point3; 2]),
    reach: f64,
    work: &mut Work,
) -> Result<Option<bool>, CloseRefusal> {
    let close = |a: Point3, b: Point3| (a - b).length() <= reach;
    let along = close(start, first) && close(end, last);
    let against = close(start, last) && close(end, first);
    if !along && !against {
        return Ok(None);
    }
    let [curve, other] = [a, b].map(|strand| &soup.strands[strand].curve);
    if !matches!((curve, other), (EdgeCurve::Line, EdgeCurve::Line)) {
        let cost = search_cost(curve).saturating_add(search_cost(other));
        work.take(cost.saturating_mul(SAMPLES as usize))?;
    }
    // Rings, and strands no longer than the reach: the curves tell which way.
    let reversed = if along && against {
        soup.direction(a, 0.0).dot(soup.direction_near(b, a)) < 0.0
    } else {
        against
    };
    Ok((lies_on(soup, a, b, reach) && lies_on(soup, b, a, reach)).then_some(reversed))
}

/// Whether every sampled point of `a` is within `reach` of `b`.
fn lies_on(soup: &Soup, a: usize, b: usize, reach: f64) -> bool {
    let is_line = |strand: usize| matches!(soup.strands[strand].curve, EdgeCurve::Line);
    if is_line(a) && is_line(b) {
        // Their ends are close already.
        return true;
    }
    (1..SAMPLES).all(|step| {
        let point = soup.at(a, f64::from(step) / f64::from(SAMPLES));
        soup.nearest(b, point).1 <= reach
    })
}

/// Split free strands where ends of others lie on them. Says whether any
/// was.
fn split_at_ends(
    soup: &mut Soup,
    joints: &mut Joints,
    reach: f64,
    work: &mut Work,
) -> Result<bool, CloseRefusal> {
    let free = joints.free();
    if free.len() < 2 {
        return Ok(false);
    }
    let boxes: Vec<(usize, Aabb3)> = free
        .iter()
        .filter_map(|&strand| Some((strand, soup.reach_of(strand, reach)?)))
        .collect();
    let tree = Bvh::build(&boxes);
    let mut ends = vec![None; soup.strands.len()];
    for &strand in &free {
        ends[strand] = Some([soup.at(strand, 0.0), soup.at(strand, 1.0)]);
    }
    let mut cuts: DetHashMap<usize, Vec<f64>> = DetHashMap::default();
    let mut near = Vec::new();
    for &strand in &free {
        for (end, point) in [0.0, 1.0]
            .into_iter()
            .zip(ends[strand].into_iter().flatten())
        {
            near.clear();
            tree.query_overlap_into(
                &Aabb3 {
                    min: point,
                    max: point,
                },
                &mut near,
            );
            work.take(near.len())?;
            for &other in &near {
                let mut theirs = ends[other].into_iter().flatten();
                if theirs.any(|end| (end - point).length() <= reach) {
                    continue;
                }
                let cost = search_cost(&soup.strands[other].curve);
                work.take(cost)?;
                let (t, distance) = soup.nearest(other, point);
                if distance > reach {
                    continue;
                }
                // Up to three points of the strand.
                work.take(3 * cost)?;
                if runs_along(soup, strand, end, other, reach) {
                    cuts.entry(other).or_default().push(t);
                }
            }
        }
    }
    let mut cut: Vec<(usize, Vec<f64>)> = cuts.into_iter().collect();
    cut.compact_sort_by_key(|(strand, _)| *strand);
    let mut any = false;
    for (strand, mut at) in cut {
        let (from, to) = soup.strands[strand].trim;
        at.compact_sort_by(|a, b| {
            ((a - from) / (to - from)).total_cmp(&((b - from) / (to - from)))
        });
        let whole = soup.strands[strand].clone();
        let mut rest = strand;
        let mut last = soup.at(strand, 0.0);
        for t in at {
            let point = soup.evaluate(&whole, t);
            if (point - last).length() <= reach {
                continue;
            }
            if let EdgeCurve::NurbsCurve(curve) = &whole.curve {
                // Both parts keep the whole curve.
                work.take(curve.control_points().len())?;
            }
            rest = split(soup, joints, rest, t, point);
            last = point;
            any = true;
        }
    }
    Ok(any)
}

/// Whether `strand`, away from one of its ends, starts out along `other`.
fn runs_along(soup: &Soup, strand: usize, end: f64, other: usize, reach: f64) -> bool {
    [0.5, 0.1, 0.01].iter().any(|step| {
        let point = soup.at(strand, (end - step).abs());
        (point - soup.at(strand, end)).length() > reach && soup.nearest(other, point).1 <= reach
    })
}

/// Split `strand` at `t` and return the second part.
fn split(soup: &mut Soup, joints: &mut Joints, strand: usize, t: f64, point: Point3) -> usize {
    let whole = soup.strands[strand].clone();
    soup.corners.push(Corner {
        point,
        tolerance: LINEAR,
    });
    let middle = soup.corners.len() - 1;
    joints.corner.push(middle);
    let is_line = matches!(whole.curve, EdgeCurve::Line);
    let part = |ends: [usize; 2], trim: (f64, f64)| Strand {
        curve: whole.curve.clone(),
        trim: if is_line { (0.0, 1.0) } else { trim },
        ends,
        tolerance: whole.tolerance,
        untouched: false,
    };
    let first = soup.strands.len();
    soup.strands
        .push(part([whole.ends[0], middle], (whole.trim.0, t)));
    soup.strands
        .push(part([middle, whole.ends[1]], (t, whole.trim.1)));
    for _ in 0..2 {
        joints.same.push(None);
        joints.parts.push(None);
        joints.uses.push(joints.uses[strand]);
    }
    joints.parts[strand] = Some([first, first + 1]);
    first + 1
}

impl Soup {
    /// Split `strand`, which patches use, halfway along the parameter `t`.
    pub(super) fn split_in_use(&mut self, strand: usize, t: f64) {
        let mut joints = Joints::new(self);
        let point = self.evaluate(&self.strands[strand], t);
        split(self, &mut joints, strand, t, point);
        for index in 0..self.patches.len() {
            for uses in &mut self.patches[index].loops {
                if !uses.iter().any(|used| used.strand == strand) {
                    continue;
                }
                let mut stands = Vec::new();
                *uses = uses
                    .drain(..)
                    .flat_map(|used| {
                        stands.clear();
                        joints.resolve(used.strand, used.forward, &mut stands);
                        stands
                            .iter()
                            .map(|&(part, forward)| Use {
                                strand: part,
                                forward,
                                image: used.image.clone(),
                            })
                            .collect::<Vec<_>>()
                    })
                    .collect();
            }
        }
    }

    /// Direction of `strand` where it passes the start of `other`.
    fn direction_near(&self, strand: usize, other: usize) -> Vec3 {
        let (t, _) = self.nearest(strand, self.at(other, 0.0));
        let (from, to) = self.strands[strand].trim;
        self.direction(strand, (t - from) / (to - from))
    }

    /// A box round `strand`, wider by `reach`; `None` for a curve without
    /// finite points.
    fn reach_of(&self, strand: usize, reach: f64) -> Option<Aabb3> {
        let around = |center: Point3, radius: f64| {
            let radius = Vec3::new(radius, radius, radius);
            vec![center - radius, center + radius]
        };
        let points = match &self.strands[strand].curve {
            EdgeCurve::Line => vec![self.at(strand, 0.0), self.at(strand, 1.0)],
            EdgeCurve::Circle(circle) => around(circle.center(), circle.radius()),
            EdgeCurve::Ellipse(ellipse) => around(ellipse.center(), ellipse.semi_major()),
            EdgeCurve::NurbsCurve(curve) => curve.control_points().to_vec(),
            EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                // Convex arcs: no farther from a chord than its length.
                let points: Vec<Point3> = (0..=SEARCHED)
                    .map(|step| self.at(strand, f64::from(step) / f64::from(SEARCHED)))
                    .collect();
                points
                    .windows(2)
                    .flat_map(|pair| around(pair[0], (pair[1] - pair[0]).length()))
                    .collect()
            }
        };
        let bounds = Aabb3::try_from_points(points)?;
        let reach = Vec3::new(reach, reach, reach);
        let bounds = Aabb3 {
            min: bounds.min - reach,
            max: bounds.max + reach,
        };
        bounds
            .min
            .0
            .iter()
            .chain(&bounds.max.0)
            .all(|value| value.is_finite())
            .then_some(bounds)
    }

    /// Where on `strand`, between its ends, `point` is nearest, and how far
    /// that is.
    pub(super) fn nearest(&self, strand: usize, point: Point3) -> (f64, f64) {
        let strand = &self.strands[strand];
        let (from, to) = strand.trim;
        let distance = |t: f64| (self.evaluate(strand, t) - point).length();
        let best_of = |candidates: &[f64]| {
            candidates
                .iter()
                .map(|&t| (t, distance(t)))
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .unwrap_or((from, f64::INFINITY))
        };
        match &strand.curve {
            EdgeCurve::Line => {
                let [start, end] = strand.ends.map(|corner| self.corners[corner].point);
                let along = end - start;
                let length = along.dot(along);
                let t = if length > 0.0 {
                    ((point - start).dot(along) / length).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                best_of(&[t])
            }
            EdgeCurve::Circle(circle) => {
                let turn = std::f64::consts::TAU;
                let low = from.min(to);
                let t = low + (circle.project(point) - low).rem_euclid(turn);
                if t <= from.max(to) {
                    best_of(&[t, from, to])
                } else {
                    best_of(&[from, to])
                }
            }
            EdgeCurve::Ellipse(_)
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => {
                let step = (to - from) / f64::from(SEARCHED);
                let mut best = (from, f64::INFINITY);
                for index in 0..=SEARCHED {
                    let t = step.mul_add(f64::from(index), from);
                    let away = distance(t);
                    if away < best.1 {
                        best = (t, away);
                    }
                }
                let (low, high) = (from.min(to), from.max(to));
                narrow(
                    &distance,
                    (best.0 - step.abs()).max(low),
                    (best.0 + step.abs()).min(high),
                    best,
                )
            }
        }
    }
}

/// The least of `distance` between `low` and `high`, by golden sections.
fn narrow(
    distance: &impl Fn(f64) -> f64,
    mut low: f64,
    mut high: f64,
    best: (f64, f64),
) -> (f64, f64) {
    const GOLDEN: f64 = 0.618_033_988_749_894_9;
    let mut a = GOLDEN.mul_add(low - high, high);
    let mut b = GOLDEN.mul_add(high - low, low);
    let (mut at_a, mut at_b) = (distance(a), distance(b));
    for _ in 0..60 {
        if at_a <= at_b {
            high = b;
            (b, at_b) = (a, at_a);
            a = GOLDEN.mul_add(low - high, high);
            at_a = distance(a);
        } else {
            low = a;
            (a, at_a) = (b, at_b);
            b = GOLDEN.mul_add(high - low, low);
            at_b = distance(b);
        }
    }
    [best, (a, at_a), (b, at_b)]
        .into_iter()
        .min_by(|x, y| x.1.total_cmp(&y.1))
        .unwrap_or(best)
}
