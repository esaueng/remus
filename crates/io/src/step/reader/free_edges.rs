//! Edges that bound one face each, matched with the edges they lie on.
//!
//! Files routinely give every face edges of its own. The shell is closed all
//! the same where each stretch of such an edge is also a stretch of another:
//! usually the neighbour's own copy of it, but the neighbour may have cut its
//! copy in two, started a closed curve at another point, or written a circle
//! as a spline. Whole edges are matched first. Those left over are cut where
//! the ends of other left-over edges lie on them, and the stretches between
//! are matched the same way. A stretch no larger than the tolerance is not
//! matched, since it can leave no gap that counts, but its ends cut others.

use std::collections::HashMap;

use remus_math::aabb::Aabb3;
use remus_math::bvh::Bvh;
use remus_math::nurbs::NurbsCurve;
use remus_math::nurbs::projection::project_point_to_curve;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_operations::face_sense::JoinedEdges;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};

use super::IoError;
use super::solid_audit::{rounding, stored_range};

/// Work that matching one body's edges may cost, counted in products of basis
/// functions, which is what a point on a spline takes. A body with a
/// neighbour per edge needs a few points per edge and control point; edges
/// that all lie on one another, or that a file's uncertainty is too coarse to
/// tell apart, would need their square, and one spline of a high degree its
/// cube.
const MAX_WORK: usize = 1 << 28;

/// What looking at a pair of stretches costs, in the unit of [`MAX_WORK`].
const PAIR: usize = 16;

/// How closely the points lie at which one curve is held to another, against
/// the coarsest: first those that settle curves well within reach of each
/// other or well out of it, then those for the rest.
const DENSITIES: [usize; 2] = [1, 8];

/// The share of the reach within which every coarse point must lie for the
/// curve to be within reach between them too. The distance of a curve from
/// a line or conic, squared for the latter, follows a polynomial of up to
/// twice its degree. At four points a degree that exceeds its largest value
/// among them by no more than `1 / cos(pi / 4)`; at the dense ones by half a
/// percent.
const SETTLED: f64 = std::f64::consts::FRAC_1_SQRT_2;

/// Halvings, nearly, of a stretch searched for its nearest point.
const SEARCH_STEPS: usize = 64;

/// What [`match_free_edges`] found.
#[derive(Debug, Default)]
pub(super) struct FreeEdges {
    /// Edges some stretch of which no other edge lies on, in the order given.
    pub(super) open: Vec<EdgeId>,
    /// Edges that lie on each other and on no third one, along a stretch.
    pub(super) joined: Vec<JoinedEdges>,
}

/// An edge that bounds one face.
struct FreeEdge<'a> {
    id: EdgeId,
    curve: &'a EdgeCurve,
    ends: [Point3; 2],
    range: (f64, f64),
    tolerance: f64,
}

/// A stretch of a [`FreeEdge`], in the edge's own direction.
struct Stretch {
    edge: usize,
    ends: [Point3; 2],
    range: (f64, f64),
}

impl Stretch {
    /// The edge's parameter at a fraction of the stretch.
    fn at(&self, place: f64) -> f64 {
        (self.range.1 - self.range.0).mul_add(place, self.range.0)
    }
}

/// Match every edge of `free` with the others that lie on it, each within the
/// larger of the two edges' tolerances and `declared`. `None` when that costs
/// more than [`MAX_WORK`], and nothing is known.
pub(super) fn match_free_edges(
    topo: &Topology,
    free: &[EdgeId],
    declared: f64,
) -> Result<Option<FreeEdges>, IoError> {
    Ok(match_within(topo, free, declared, MAX_WORK)?.map(|(found, _)| found))
}

/// [`match_free_edges`] for no more than `work`, with what it left of it.
fn match_within(
    topo: &Topology,
    free: &[EdgeId],
    declared: f64,
    work: usize,
) -> Result<Option<(FreeEdges, usize)>, IoError> {
    let mut edges = Vec::with_capacity(free.len());
    for &id in free {
        let edge = topo.edge(id)?;
        let (start, end) = (topo.vertex(edge.start())?, topo.vertex(edge.end())?);
        edges.push(FreeEdge {
            id,
            curve: edge.curve(),
            ends: [start.point(), end.point()],
            range: stored_range(edge)?,
            tolerance: edge
                .effective_tolerance(start.tolerance().max(end.tolerance()))
                .max(declared)
                + rounding(start.point()).max(rounding(end.point())),
        });
    }
    let mut matcher = Matcher {
        edges: &edges,
        work,
        joined: Vec::new(),
        small: Vec::new(),
    };
    let whole: Vec<Stretch> = (0..edges.len())
        .map(|edge| Stretch {
            edge,
            ends: edges[edge].ends,
            range: edges[edge].range,
        })
        .collect();
    let Some(mut open) = matcher.unmatched(&whole) else {
        return Ok(None);
    };
    if !open.is_empty() {
        for (index, stretch) in whole.iter().enumerate() {
            match matcher.is_small(stretch) {
                Some(true) => matcher.small.push(index),
                Some(false) => {}
                None => return Ok(None),
            }
        }
        let Some(pieces) = matcher.cut(&open) else {
            return Ok(None);
        };
        if pieces.len() > open.len() {
            let Some(left) = matcher.unmatched(&pieces) else {
                return Ok(None);
            };
            open = left;
            open.dedup();
        }
    }
    let found = FreeEdges {
        open: open.into_iter().map(|index| edges[index].id).collect(),
        joined: matcher.joined,
    };
    Ok(Some((found, matcher.work)))
}

impl FreeEdge<'_> {
    fn at(&self, t: f64) -> Point3 {
        self.curve
            .evaluate_with_endpoints(t, self.ends[0], self.ends[1])
    }

    /// What a point on the curve costs.
    fn evaluating(&self) -> usize {
        match self.curve {
            EdgeCurve::NurbsCurve(curve) => {
                let order = curve.degree().saturating_add(1);
                order.saturating_mul(order)
            }
            EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => 8,
        }
    }

    /// Where along `range` the curve is held to another, as fractions of the
    /// range, ends left out where they are known to meet.
    ///
    /// On each span of a spline these are Chebyshev nodes, four a degree at
    /// a `density` of one, and more by the root of what its weights differ
    /// by: a heavy weight makes the curve run most of its length in as small
    /// a part of the span next to the span's end.
    fn places(&self, range: (f64, f64), density: usize) -> Box<dyn Iterator<Item = f64> + '_> {
        /// Points along a conic at a density of one.
        const ALONG: usize = 16;
        #[allow(clippy::cast_precision_loss)]
        let part = |k: usize, count: usize| k as f64 / count as f64;
        let curve = match self.curve {
            // Straight between its ends.
            EdgeCurve::Line => return Box::new(std::iter::empty()),
            EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => {
                let count = ALONG * density;
                return Box::new((1..count).map(move |k| part(k, count)));
            }
            EdgeCurve::NurbsCurve(curve) => curve,
        };
        let (low, high) = (range.0.min(range.1), range.0.max(range.1));
        let count = Self::nodes(curve).saturating_mul(density);
        let spans = curve.knots().windows(2).filter_map(move |span| {
            let (from, to) = (span[0].max(low), span[1].min(high));
            (to > from).then_some((from, to))
        });
        // One at a time: there may be as many as the square of the curve's
        // control points.
        Box::new(spans.flat_map(move |(from, to)| {
            (0..=count).map(move |node| {
                let turn = std::f64::consts::PI * part(node, count);
                let t = (to - from).mul_add(0.5 * (1.0 - turn.cos()), from);
                (t - range.0) / (range.1 - range.0)
            })
        }))
    }

    /// The places on one span of a spline at a density of one.
    fn nodes(curve: &NurbsCurve) -> usize {
        let least = curve.weights().iter().copied().fold(f64::MAX, f64::min);
        let uneven = (curve.max_weight() / least).sqrt().max(1.0);
        #[allow(
            clippy::cast_precision_loss,
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss
        )]
        let count = (4.0 * curve.degree() as f64 * uneven).ceil() as usize;
        count.max(1)
    }

    /// [`Self::nearest`] on a spline, searched for on both sides of the
    /// nearest of its places. A projection starts from
    /// points spaced evenly, which miss most of a curve that runs unevenly.
    fn searched(&self, point: Point3, range: (f64, f64)) -> (f64, f64) {
        let at = |place: f64| (range.1 - range.0).mul_add(place, range.0);
        let off = |place: f64| (self.at(at(place)) - point).length();
        let mut best = (f64::INFINITY, [0.0; 2]);
        let mut before = 0.0;
        let mut last_best = false;
        for place in self.places(range, DENSITIES[0]) {
            if last_best {
                best.1[1] = place;
            }
            let distance = off(place);
            last_best = distance < best.0;
            if last_best {
                best = (distance, [before, place]);
            }
            before = place;
        }
        let [mut low, mut high] = best.1;
        for _ in 0..SEARCH_STEPS {
            let third = (high - low) / 3.0;
            let (a, b) = (low + third, high - third);
            if off(a) < off(b) {
                high = b;
            } else {
                low = a;
            }
        }
        (at(low), off(low))
    }

    /// The parameter within `range` where the curve comes nearest to `point`,
    /// and how near; past `reach` that may be further than it is.
    fn nearest(&self, point: Point3, range: (f64, f64), reach: f64) -> Option<(f64, f64)> {
        use std::f64::consts::TAU;
        let (low, high) = (range.0.min(range.1), range.0.max(range.1));
        let turned = |t: f64| {
            // The lift past the low end, and the one just short of it.
            let lift = low + (t - low).rem_euclid(TAU);
            [lift, lift - TAU]
        };
        let found = match self.curve {
            EdgeCurve::Line => {
                let along = self.ends[1] - self.ends[0];
                let length_sq = along.dot(along);
                if length_sq <= 0.0 {
                    return None;
                }
                [(point - self.ends[0]).dot(along) / length_sq; 2]
            }
            EdgeCurve::Circle(circle) => turned(circle.project(point)),
            EdgeCurve::Ellipse(ellipse) => turned(ellipse.project(point)),
            EdgeCurve::Hyperbola(hyperbola) => [hyperbola.project(point); 2],
            EdgeCurve::Parabola(parabola) => [parabola.project(point); 2],
            EdgeCurve::NurbsCurve(curve) => {
                let foot = project_point_to_curve(curve, point, Tolerance::new().linear).ok()?;
                [foot.parameter; 2]
            }
        };
        let found = found
            .map(|t| t.clamp(low, high))
            .map(|t| (t, (self.at(t) - point).length()))
            .into_iter()
            .min_by(|a, b| a.1.total_cmp(&b.1))?;
        if found.1 > reach && matches!(self.curve, EdgeCurve::NurbsCurve(_)) {
            return Some(self.searched(point, range));
        }
        Some(found)
    }

    /// What finding a point on the curve costs.
    fn locating(&self) -> usize {
        /// Points and derivatives the refinement of a projection may read.
        const REFINING: usize = 256;
        match self.curve {
            EdgeCurve::NurbsCurve(curve) => {
                let order = curve.degree().saturating_add(1);
                let spans = curve.knots().windows(2).filter(|k| k[1] > k[0]).count();
                let seeds = order.max(5).saturating_mul(2).saturating_add(1);
                spans
                    .saturating_mul(seeds.saturating_add(Self::nodes(curve)))
                    .saturating_add(REFINING + 2 * SEARCH_STEPS)
                    .saturating_mul(self.evaluating())
            }
            EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => self.evaluating(),
        }
    }

    /// A box that holds the edge.
    fn bounds(&self) -> Option<Aabb3> {
        let around = |center: Point3, radius: f64| {
            Aabb3::try_from_points([center]).map(|at| at.expanded(radius))
        };
        match self.curve {
            EdgeCurve::Line => Aabb3::try_from_points(self.ends),
            EdgeCurve::Circle(circle) => around(circle.center(), circle.radius()),
            EdgeCurve::Ellipse(ellipse) => around(ellipse.center(), ellipse.semi_major()),
            // Its weights are positive, so it stays within its control points.
            EdgeCurve::NurbsCurve(curve) => {
                Aabb3::try_from_points(curve.control_points().iter().copied())
            }
            // An arc of either lies within the triangle of its ends and the
            // point where its end tangents meet. From the chord's middle that
            // is at most twice as far as the arc at its middle parameter.
            EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                let middle = self.ends[0] + (self.ends[1] - self.ends[0]) * 0.5;
                let reach = [0.25, 0.5, 0.75]
                    .map(|part: f64| {
                        let t = (self.range.1 - self.range.0).mul_add(part, self.range.0);
                        (self.at(t) - middle).length()
                    })
                    .into_iter()
                    .fold((self.ends[0] - middle).length(), f64::max);
                around(middle, 2.0 * reach)
            }
        }
    }
}

struct Matcher<'a> {
    edges: &'a [FreeEdge<'a>],
    work: usize,
    joined: Vec<JoinedEdges>,
    /// Edges no larger than their tolerance.
    small: Vec<usize>,
}

impl Matcher<'_> {
    fn spend(&mut self, work: usize) -> Option<()> {
        self.work = self.work.checked_sub(work)?;
        Some(())
    }

    /// Pair up the stretches that lie on each other, and return the edge of
    /// each one left alone, in the order given. `None` once out of work.
    fn unmatched(&mut self, stretches: &[Stretch]) -> Option<Vec<usize>> {
        // Two that lie on each other have the middle of their ends in common,
        // whichever way they run and whatever their parameters.
        let middle =
            |stretch: &Stretch| stretch.ends[0] + (stretch.ends[1] - stretch.ends[0]) * 0.5;
        let cell = stretches
            .iter()
            .map(|stretch| self.edges[stretch.edge].tolerance)
            .fold(Tolerance::new().linear, f64::max);
        #[allow(clippy::cast_possible_truncation)]
        let cell_of = |point: Point3| point.0.map(|x| (x / cell).floor() as i64);
        let mut cells: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
        for (index, stretch) in stretches.iter().enumerate() {
            cells
                .entry(cell_of(middle(stretch)))
                .or_default()
                .push(index);
        }
        let mut small = Vec::with_capacity(stretches.len());
        for stretch in stretches {
            small.push(self.is_small(stretch)?);
        }
        let mut partner: Vec<Option<(usize, bool)>> = vec![None; stretches.len()];
        let mut lying_on = vec![0usize; stretches.len()];
        for (index, stretch) in stretches.iter().enumerate() {
            if small[index] {
                continue;
            }
            let [x, y, z] = cell_of(middle(stretch));
            for offset in 0..27 {
                let near = [
                    x.saturating_add(offset % 3 - 1),
                    y.saturating_add(offset / 3 % 3 - 1),
                    z.saturating_add(offset / 9 - 1),
                ];
                for &other in cells.get(&near).into_iter().flatten() {
                    self.spend(PAIR)?;
                    if other <= index || small[other] {
                        continue;
                    }
                    let Some(same_way) = self.compare(stretch, &stretches[other])? else {
                        continue;
                    };
                    lying_on[index] += 1;
                    lying_on[other] += 1;
                    if partner[index].is_none() && partner[other].is_none() {
                        partner[index] = Some((other, same_way));
                        partner[other] = Some((index, same_way));
                    }
                }
            }
        }
        let mut alone = Vec::new();
        for (index, stretch) in stretches.iter().enumerate() {
            match partner[index] {
                None if small[index] => {}
                None => alone.push(stretch.edge),
                // Where more than two meet, which of them belong together is
                // not known, and nothing is told from it.
                Some((other, same_way))
                    if index < other && lying_on[index] == 1 && lying_on[other] == 1 =>
                {
                    self.joined.push(JoinedEdges {
                        edges: [stretch.edge, stretches[other].edge]
                            .map(|edge| self.edges[edge].id),
                        same_way,
                    });
                }
                Some(_) => {}
            }
        }
        Some(alone)
    }

    /// Whether a stretch lies within its edge's tolerance of its own start.
    /// `None` means out of work.
    fn is_small(&mut self, stretch: &Stretch) -> Option<bool> {
        let edges = self.edges;
        let edge = &edges[stretch.edge];
        let [start, end] = stretch.ends;
        if (end - start).length() > edge.tolerance {
            return Some(false);
        }
        for place in edge.places(stretch.range, DENSITIES[0]) {
            self.spend(edge.evaluating())?;
            if (edge.at(stretch.at(place)) - start).length() > edge.tolerance {
                return Some(false);
            }
        }
        Some(true)
    }

    /// Whether two stretches lie on each other, and if so whether they run
    /// the same way. The outer `None` means out of work.
    #[allow(clippy::option_option)]
    fn compare(&mut self, a: &Stretch, b: &Stretch) -> Option<Option<bool>> {
        let edges = self.edges;
        let (on_a, on_b) = (&edges[a.edge], &edges[b.edge]);
        let reach = on_a.tolerance.max(on_b.tolerance);
        let within = |p: Point3, q: Point3| (p - q).length() <= reach;
        let along = within(a.ends[0], b.ends[0]) && within(a.ends[1], b.ends[1]);
        let against = within(a.ends[0], b.ends[1]) && within(a.ends[1], b.ends[0]);
        let same_way = match (along, against) {
            (false, false) => return Some(None),
            (true, false) => true,
            (false, true) => false,
            // Closed curves, or nearly so, tell by what lies between.
            (true, true) => match self.closed_way(a, b, reach)? {
                Some(same_way) => same_way,
                None => return Some(None),
            },
        };
        // Each is held to the other at places of its own, as neither tells
        // what the other does between its own. A curve that stays near a line
        // from end to end leaves none of the line out.
        for (one, other) in [(a, b), (b, a)] {
            if !self.follows(one, other, same_way, reach)? {
                return Some(None);
            }
        }
        Some(Some(same_way))
    }

    /// Whether `a` stays within `reach` of `b`, which has the same ends.
    /// `None` means out of work.
    fn follows(&mut self, a: &Stretch, b: &Stretch, same_way: bool, reach: f64) -> Option<bool> {
        let edges = self.edges;
        let (on_a, on_b) = (&edges[a.edge], &edges[b.edge]);
        for density in DENSITIES {
            let mut most = 0.0_f64;
            for place in on_a.places(a.range, density) {
                self.spend(on_a.evaluating().saturating_add(on_b.evaluating()))?;
                let point = on_a.at(a.at(place));
                // Curves written alike have their points at the same
                // parameters.
                let twin = on_b.at(b.at(if same_way { place } else { 1.0 - place }));
                let mut gap = (twin - point).length();
                if gap > SETTLED * reach {
                    self.spend(on_b.locating())?;
                    if let Some((_, nearest)) = on_b.nearest(point, b.range, reach) {
                        gap = gap.min(nearest);
                    }
                }
                if gap.is_nan() || gap > reach {
                    return Some(false);
                }
                most = most.max(gap);
            }
            if most <= SETTLED * reach {
                break;
            }
        }
        Some(true)
    }

    /// Which way `b` runs along `a` where either end of one meets either end
    /// of the other; an inner `None` where it does not follow it at all.
    #[allow(clippy::option_option)]
    fn closed_way(&mut self, a: &Stretch, b: &Stretch, reach: f64) -> Option<Option<bool>> {
        const QUARTERS: [f64; 2] = [0.25, 0.75];
        let edges = self.edges;
        let (on_a, on_b) = (&edges[a.edge], &edges[b.edge]);
        self.spend(
            on_a.evaluating()
                .saturating_add(on_b.evaluating())
                .saturating_mul(2),
        )?;
        let points = QUARTERS.map(|part| on_a.at(a.at(part)));
        let twins = QUARTERS.map(|part| on_b.at(b.at(part)));
        let near = |i: usize, j: usize| (points[i] - twins[j]).length() <= reach;
        if near(0, 0) && near(1, 1) {
            return Some(Some(true));
        }
        if near(0, 1) && near(1, 0) {
            return Some(Some(false));
        }
        self.spend(on_b.locating().saturating_mul(2))?;
        let found = points.map(|point| on_b.nearest(point, b.range, reach));
        let [Some((first, off)), Some((last, off_last))] = found else {
            return Some(None);
        };
        if off.max(off_last) > reach {
            return Some(None);
        }
        Some(Some((last > first) == (b.range.1 > b.range.0)))
    }

    /// The edges of `open` cut wherever an end of another of them, or of an
    /// edge too small to match, lies on them. `None` once out of work.
    fn cut(&mut self, open: &[usize]) -> Option<Vec<Stretch>> {
        let ends: Vec<(Point3, f64)> = open
            .iter()
            .chain(&self.small)
            .flat_map(|&edge| {
                let edge = &self.edges[edge];
                edge.ends.map(|end| (end, edge.tolerance))
            })
            .collect();
        let boxes: Vec<(usize, Aabb3)> = ends
            .iter()
            .enumerate()
            .filter_map(|(index, &(end, tolerance))| {
                Some((index, Aabb3::try_from_points([end])?.expanded(tolerance)))
            })
            .collect();
        let tree = Bvh::build(&boxes);
        let mut near = Vec::new();
        let mut pieces = Vec::with_capacity(open.len());
        for &index in open {
            let edges = self.edges;
            let edge = &edges[index];
            let (from, to) = edge.range;
            let mut breaks: Vec<(f64, Point3)> = Vec::new();
            if let Some(bounds) = edge.bounds() {
                tree.query_overlap_into(&bounds.expanded(edge.tolerance), &mut near);
                self.spend(near.len().saturating_mul(edge.locating()))?;
                for &found in &near {
                    let (end, tolerance) = ends[found];
                    let reach = tolerance.max(edge.tolerance);
                    let Some((t, off)) = edge.nearest(end, edge.range, reach) else {
                        continue;
                    };
                    let inside = (t > from && t < to) || (t > to && t < from);
                    if inside && off <= reach {
                        breaks.push((t, end));
                    }
                }
            }
            let rank = |t: f64| (t - from) / (to - from);
            breaks.sort_by(|a, b| rank(a.0).total_cmp(&rank(b.0)));
            let (mut start, mut at) = (edge.ends[0], from);
            // The same corner is stated by each edge that ends there, and the
            // pieces between are small.
            for (t, end) in breaks {
                pieces.push(Stretch {
                    edge: index,
                    ends: [start, end],
                    range: (at, t),
                });
                (start, at) = (end, t);
            }
            pieces.push(Stretch {
                edge: index,
                ends: [start, edge.ends[1]],
                range: (at, to),
            });
        }
        Some(pieces)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use remus_math::curves::Circle3D;
    use remus_math::vec::Vec3;
    use remus_topology::edge::Edge;
    use remus_topology::vertex::Vertex;

    use super::*;

    fn lines(topo: &mut Topology, ends: impl Iterator<Item = [[f64; 3]; 2]>) -> Vec<EdgeId> {
        ends.map(|ends| {
            let [start, end] =
                ends.map(|[x, y, z]| topo.add_vertex(Vertex::new(Point3::new(x, y, z), 1e-7)));
            let mut edge = Edge::new(start, end, EdgeCurve::Line);
            edge.set_trim(Some((0.0, 1.0)));
            topo.add_edge(edge)
        })
        .collect()
    }

    /// Edges that share a coordinate, as every edge along one side of a part
    /// does, are not compared with one another.
    #[test]
    fn matching_costs_a_few_comparisons_an_edge() {
        for count in [500, 4000] {
            let mut topo = Topology::new();
            let ladder = (0..count).flat_map(|k| {
                let z = f64::from(k);
                let rung = [[0.0, -2.0, z], [0.0, 2.0, z]];
                [rung, [rung[1], rung[0]]]
            });
            let mut free = lines(&mut topo, ladder);
            // One more, with no twin.
            free.extend(lines(
                &mut topo,
                std::iter::once([[0.0, -2.0, 0.5], [0.0, 2.0, 0.5]]),
            ));
            let (found, left) = match_within(&topo, &free, 0.0, MAX_WORK).unwrap().unwrap();
            assert_eq!(found.open, [free[free.len() - 1]]);
            assert_eq!(found.joined.len(), free.len() / 2);
            assert!(found.joined.iter().all(|pair| !pair.same_way));
            let spent = MAX_WORK - left;
            assert!(
                spent <= 4 * PAIR * free.len(),
                "{spent} for {} edges",
                free.len()
            );
        }
    }

    /// Edges all on one another cost the square of their number: past the
    /// limit nothing is said, and where two alone meet is not known before.
    #[test]
    fn edges_that_all_coincide_stop_at_the_work_limit() {
        let mut topo = Topology::new();
        let same = std::iter::repeat_n([[0.0; 3], [1.0, 0.0, 0.0]], 100);
        let free = lines(&mut topo, same);
        let (found, _) = match_within(&topo, &free, 0.0, MAX_WORK).unwrap().unwrap();
        assert!(found.open.is_empty() && found.joined.is_empty());
        assert!(match_within(&topo, &free, 0.0, 5000).unwrap().is_none());
    }

    /// A spline of one span or of many between two points, its control points
    /// as given.
    fn spline(topo: &mut Topology, degree: usize, points: Vec<Point3>) -> EdgeId {
        let weights = vec![1.0; points.len()];
        weighted(topo, degree, points, weights)
    }

    fn weighted(
        topo: &mut Topology,
        degree: usize,
        points: Vec<Point3>,
        weights: Vec<f64>,
    ) -> EdgeId {
        let ends = [points[0], points[points.len() - 1]];
        let spans = points.len() - degree;
        let mut knots = vec![0.0; degree];
        #[allow(clippy::cast_precision_loss)]
        knots.extend((0..=spans).map(|knot| knot as f64));
        #[allow(clippy::cast_precision_loss)]
        knots.extend(std::iter::repeat_n(spans as f64, degree));
        let curve = NurbsCurve::new(degree, knots, points, weights).unwrap();
        let [start, end] = ends.map(|end| topo.add_vertex(Vertex::new(end, 1e-7)));
        let mut edge = Edge::new(start, end, EdgeCurve::NurbsCurve(curve));
        #[allow(clippy::cast_precision_loss)]
        edge.set_trim(Some((0.0, spans as f64)));
        topo.add_edge(edge)
    }

    /// Points along 0 to 1 of the x axis, each lifted by `lift` of its place.
    fn row(count: u32, lift: impl Fn(u32) -> f64) -> Vec<Point3> {
        (0..=count)
            .map(|k| Point3::new(f64::from(k) / f64::from(count), lift(k), 0.0))
            .collect()
    }

    /// A curve that meets a line at its ends and its quarters, and leaves it
    /// between them, does not lie on it.
    #[test]
    fn a_curve_is_followed_between_the_quarters_of_its_neighbour() {
        let zigzag = |by: f64| move |k: u32| if k % 2 == 1 { by } else { 0.0 };
        for (lift, open) in [(0.025, true), (2e-7, true), (5e-8, false), (0.0, false)] {
            for flipped in [false, true] {
                let mut topo = Topology::new();
                let mut free = lines(&mut topo, std::iter::once([[0.0; 3], [1.0, 0.0, 0.0]]));
                free.push(spline(&mut topo, 1, row(8, zigzag(lift))));
                if flipped {
                    free.reverse();
                }
                let found = match_free_edges(&topo, &free, 0.0).unwrap().unwrap();
                assert_eq!(found.open.len(), if open { 2 } else { 0 }, "{lift}");
                assert_eq!(found.joined.len(), usize::from(!open), "{lift}");
            }
        }
        // Many waves of a cubic, against a smooth one and against itself.
        let mut topo = Topology::new();
        let straight = spline(&mut topo, 3, row(40, |_| 0.0));
        let wavy = spline(&mut topo, 3, row(40, zigzag(0.001)));
        let same = spline(&mut topo, 3, row(40, zigzag(0.001)));
        let found = match_free_edges(&topo, &[straight, wavy], 0.0)
            .unwrap()
            .unwrap();
        assert_eq!(found.open, [straight, wavy]);
        let found = match_free_edges(&topo, &[wavy, same], 0.0)
            .unwrap()
            .unwrap();
        assert!(found.open.is_empty() && found.joined[0].same_way);
    }

    /// A point on a spline costs the square of its degree, and one of a high
    /// degree needs as many of them.
    #[test]
    fn a_spline_of_a_high_degree_counts_for_what_it_costs() {
        for degree in [8_u32, 40] {
            let mut topo = Topology::new();
            let mut free = lines(&mut topo, std::iter::once([[0.0; 3], [1.0, 0.0, 0.0]]));
            free.push(spline(&mut topo, degree as usize, row(degree, |_| 0.0)));
            let (found, left) = match_within(&topo, &free, 0.0, MAX_WORK).unwrap().unwrap();
            assert!(found.open.is_empty());
            let least = (degree as usize).pow(3);
            assert!(MAX_WORK - left >= least, "{}", MAX_WORK - left);
            assert!(match_within(&topo, &free, 0.0, least).unwrap().is_none());
        }
        // Past the limit after a fraction of its nodes.
        let mut topo = Topology::new();
        let mut free = lines(&mut topo, std::iter::once([[0.0; 3], [1.0, 0.0, 0.0]]));
        free.push(spline(&mut topo, 2000, row(2000, |_| 0.0)));
        assert!(match_free_edges(&topo, &free, 0.0).unwrap().is_none());
    }

    /// One side cuts the edge closer to its end than the file's uncertainty.
    #[test]
    fn a_piece_within_the_tolerance_of_its_start_is_not_open() {
        let mut topo = Topology::new();
        let at = |x: f64| [x, 0.0, 0.0];
        let free = lines(
            &mut topo,
            [
                [at(0.0), at(10.0)],
                [at(10.0), at(5e-4)],
                [at(5e-4), at(0.0)],
            ]
            .into_iter(),
        );
        let found = match_free_edges(&topo, &free, 1e-3).unwrap().unwrap();
        assert!(found.open.is_empty());
        assert_eq!(
            found.joined,
            [JoinedEdges {
                edges: [free[0], free[1]],
                same_way: false
            }]
        );
        // Without that uncertainty the three meet piece by piece.
        let found = match_free_edges(&topo, &free, 0.0).unwrap().unwrap();
        assert!(found.open.is_empty());
        assert_eq!(found.joined.len(), 2);
        // The long piece missing is a gap all the same.
        let found = match_free_edges(&topo, &[free[0], free[2]], 1e-3)
            .unwrap()
            .unwrap();
        assert_eq!(found.open, [free[0]]);
    }

    fn matched(topo: &Topology, free: &[EdgeId], declared: f64) -> (usize, usize) {
        let mut turned = free.to_vec();
        turned.reverse();
        let [one, other] = [free, &turned].map(|free| {
            let found = match_free_edges(topo, free, declared).unwrap().unwrap();
            (found.open.len(), found.joined.len())
        });
        assert_eq!(one, other, "in either order");
        one
    }

    /// Between the points looked at a curve may reach further than at them:
    /// one that comes near the tolerance is looked at more closely.
    #[test]
    fn a_curve_just_out_of_reach_between_two_places_is_open() {
        let reach = 1e-3;
        // The bows of a cubic, one to a side or both to one, and their peaks.
        let bows = [
            [1.0, 1.0, 0.75],
            [1.0, 0.0, 4.0 / 9.0],
            [1.0, -1.0, 0.288_675],
        ];
        for [first, last, peak] in bows {
            for (share, open) in [(1.01, 2), (1.2, 2), (0.99, 0), (0.6, 0)] {
                let lift = share * reach / peak;
                let mut topo = Topology::new();
                let mut free = lines(&mut topo, std::iter::once([[0.0; 3], [1.0, 0.0, 0.0]]));
                let lifts = [0.0, first * lift, last * lift, 0.0];
                free.push(spline(&mut topo, 3, row(3, |k| lifts[k as usize])));
                assert_eq!(matched(&topo, &free, reach).0, open, "{lifts:?}");
            }
        }
    }

    /// A chord written as a spline meets its arc at the ends alone.
    #[test]
    fn an_arc_is_told_from_its_chord_however_the_chord_is_written() {
        let mut topo = Topology::new();
        let center = Point3::new(0.0, 0.0, 0.0);
        let arc = Circle3D::new(center, Vec3::new(0.0, 0.0, 1.0), 5.0).unwrap();
        // The square about the half from the circle's own start.
        let corners = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [-1.0, 1.0], [-1.0, 0.0]];
        let points = corners
            .map(|[x, y]| center + arc.u_axis() * (5.0 * x) + arc.v_axis() * (5.0 * y))
            .to_vec();
        let half = [0.0, std::f64::consts::PI];
        let ends = half.map(|t| arc.evaluate(t));
        let [start, end] = ends.map(|at| topo.add_vertex(Vertex::new(at, 1e-7)));
        let mut edge = Edge::new(start, end, EdgeCurve::Circle(arc));
        edge.set_trim(Some((half[0], half[1])));
        let arc = topo.add_edge(edge);
        for weights in [[1.0, 1.0], [1.0, 2.0], [1e6, 1.0]] {
            let chord = weighted(&mut topo, 1, ends.to_vec(), weights.to_vec());
            assert_eq!(matched(&topo, &[arc, chord], 1e-3), (2, 0), "{weights:?}");
        }
        // The same arc as a spline is the arc.
        let side = std::f64::consts::FRAC_1_SQRT_2;
        let curve = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
            points,
            vec![1.0, side, 1.0, side, 1.0],
        );
        let [start, end] = ends.map(|at| topo.add_vertex(Vertex::new(at, 1e-7)));
        let mut edge = Edge::new(start, end, EdgeCurve::NurbsCurve(curve.unwrap()));
        edge.set_trim(Some((0.0, 2.0)));
        let same = topo.add_edge(edge);
        assert_eq!(matched(&topo, &[arc, same], 0.0), (0, 1));
    }

    /// A heavy weight draws the curve through most of its length in a small
    /// part of its span.
    #[test]
    fn a_detour_in_a_small_part_of_a_span_is_seen() {
        let corner = |x: f64, y: f64| Point3::new(x, y, 0.0);
        for heavy in [1.0, 1e2, 1e4] {
            let mut topo = Topology::new();
            // Over the corner at (1, 1), by a straight way and by a bowed one.
            let points = vec![corner(0.0, 0.0), corner(1.0, 1.0), corner(2.0, 0.0)];
            let straight = spline(&mut topo, 1, points.clone());
            let bowed = weighted(&mut topo, 2, points, vec![1.0, heavy, 1.0]);
            // They part by about the inverse of the weight.
            assert_eq!(matched(&topo, &[straight, bowed], 0.1 / heavy), (2, 0));
            assert_eq!(matched(&topo, &[straight, bowed], 1.0 / heavy), (0, 1));
            // Cut by its neighbour where it runs fastest, half way up.
            let halves = lines(
                &mut topo,
                [
                    [[0.0; 3], [0.5, 0.5, 0.0]],
                    [[0.5, 0.5, 0.0], [1.0, 1.0, 0.0]],
                    [[1.0, 1.0, 0.0], [2.0, 0.0, 0.0]],
                ]
                .into_iter(),
            );
            if heavy > 1.0 {
                let free = [bowed, halves[0], halves[1], halves[2]];
                assert_eq!(matched(&topo, &free, 1.0 / heavy).0, 0, "{heavy}");
            }
        }
    }

    /// Several pieces in a row, each within the tolerance, that together are
    /// not: their ends cut the neighbour as finely.
    #[test]
    fn a_row_of_small_pieces_closes_what_it_covers() {
        let at = |x: f64| [x, 0.0, 0.0];
        for (pieces, covered) in [(3_u32, true), (40, true), (40, false)] {
            let mut topo = Topology::new();
            let size = 5e-4;
            let from = 10.0 - f64::from(pieces) * size;
            let place = |k: u32| from + f64::from(k) * size;
            // Without the middle of the row a gap is left.
            let kept = |k: &u32| covered || !(10..20).contains(k);
            let mut free = lines(
                &mut topo,
                [[at(0.0), at(10.0)], [at(from), at(0.0)]].into_iter(),
            );
            free.extend(lines(
                &mut topo,
                (0..pieces)
                    .filter(kept)
                    .map(|k| [at(place(k + 1)), at(place(k))]),
            ));
            let found = match_free_edges(&topo, &free, 1e-3).unwrap().unwrap();
            let open: &[EdgeId] = if covered { &[] } else { &free[..1] };
            assert_eq!(found.open, open, "{pieces} pieces");
        }
    }
}
