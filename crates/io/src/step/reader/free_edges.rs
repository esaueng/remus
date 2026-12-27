//! Edges that bound one face each, matched with the edges they lie on.
//!
//! Files routinely give every face edges of its own. The shell is closed all
//! the same where each stretch of such an edge is also a stretch of another:
//! usually the neighbour's own copy of it, but the neighbour may have cut its
//! copy in two, started a closed curve at another point, or written a circle
//! as a spline. Whole edges are matched first. Those left over are cut where
//! the ends of other left-over edges lie on them, and the stretches between
//! are matched the same way. An edge no larger than the tolerance is not
//! matched: it can leave no gap that counts.

use std::collections::HashMap;

use remus_math::aabb::Aabb3;
use remus_math::bvh::Bvh;
use remus_math::nurbs::projection::project_point_to_curve;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_operations::face_sense::JoinedEdges;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};

use super::IoError;
use super::solid_audit::stored_range;

/// Work that matching one body's edges may cost, counted in products of basis
/// functions, which is what a point on a spline takes. A body with a
/// neighbour per edge needs a few points per edge and control point; edges
/// that all lie on one another, or that a file's uncertainty is too coarse to
/// tell apart, would need their square, and one spline of a high degree its
/// cube.
const MAX_WORK: usize = 1 << 28;

/// What looking at a pair of stretches costs, in the unit of [`MAX_WORK`].
const PAIR: usize = 16;

/// Where a line or a conic is compared with another: with their ends, more
/// points than two different ones can share.
const FRACTIONS: [f64; 3] = [0.25, 0.5, 0.75];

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
                .max(declared),
        });
    }
    let mut matcher = Matcher {
        edges: &edges,
        work,
        joined: Vec::new(),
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
            | EdgeCurve::Parabola(_) => 1,
        }
    }

    /// Where along `range` the curve is compared with another, as fractions
    /// of the range. On each span of a spline these are the nodes that fix a
    /// polynomial of its degree and keep it close to its values there, so a
    /// curve that is near another at all of them is near it between them.
    fn places(&self, range: (f64, f64)) -> Box<dyn Iterator<Item = f64> + '_> {
        let EdgeCurve::NurbsCurve(curve) = self.curve else {
            return Box::new(FRACTIONS.into_iter());
        };
        let (low, high) = (range.0.min(range.1), range.0.max(range.1));
        let degree = curve.degree().max(1);
        let spans = curve.knots().windows(2).filter_map(move |span| {
            let (from, to) = (span[0].max(low), span[1].min(high));
            (to > from).then_some((from, to))
        });
        // One at a time: there may be as many as the square of the curve's
        // control points.
        Box::new(spans.flat_map(move |(from, to)| {
            (0..=degree).map(move |node| {
                #[allow(clippy::cast_precision_loss)]
                let turn = std::f64::consts::PI * node as f64 / degree as f64;
                let t = (to - from).mul_add(0.5 * (1.0 - turn.cos()), from);
                (t - range.0) / (range.1 - range.0)
            })
        }))
    }

    /// The parameter within `range` where the curve passes `point`, no
    /// further off than `reach`.
    fn locate(&self, point: Point3, range: (f64, f64), reach: f64) -> Option<f64> {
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
        found
            .into_iter()
            .map(|t| t.clamp(low, high))
            .find(|&t| (self.at(t) - point).length() <= reach)
    }

    /// What finding a point on the curve costs.
    fn locating(&self) -> usize {
        /// Points and derivatives the refinement of a projection may read.
        const REFINING: usize = 256;
        match self.curve {
            EdgeCurve::NurbsCurve(curve) => {
                let order = curve.degree().saturating_add(1);
                let spans = curve.knots().windows(2).filter(|k| k[1] > k[0]).count();
                spans
                    .saturating_mul(order.max(5).saturating_mul(2).saturating_add(1))
                    .saturating_add(REFINING)
                    .saturating_mul(self.evaluating())
            }
            EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => 1,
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
                let reach = FRACTIONS
                    .map(|part| {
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
        for place in edge.places(stretch.range) {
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
        // Whatever bends more than a conic is followed at its own places.
        let spline = |edge: &FreeEdge<'_>| matches!(edge.curve, EdgeCurve::NurbsCurve(_));
        let follows = if spline(on_a) || !spline(on_b) {
            self.follows(a, b, same_way, reach)?
        } else {
            true
        };
        if !follows || (spline(on_b) && !self.follows(b, a, same_way, reach)?) {
            return Some(None);
        }
        Some(Some(same_way))
    }

    /// Whether `a` stays within `reach` of `b`, which has the same ends.
    /// `None` means out of work.
    fn follows(&mut self, a: &Stretch, b: &Stretch, same_way: bool, reach: f64) -> Option<bool> {
        let edges = self.edges;
        let (on_a, on_b) = (&edges[a.edge], &edges[b.edge]);
        for place in on_a.places(a.range) {
            self.spend(on_a.evaluating().saturating_add(on_b.evaluating()))?;
            let point = on_a.at(a.at(place));
            // Curves written alike have their points at the same parameters.
            let twin = on_b.at(b.at(if same_way { place } else { 1.0 - place }));
            if (twin - point).length() <= reach {
                continue;
            }
            self.spend(on_b.locating())?;
            if on_b.locate(point, b.range, reach).is_none() {
                return Some(false);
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
        let [Some(first), Some(last)] = points.map(|point| on_b.locate(point, b.range, reach))
        else {
            return Some(None);
        };
        Some(Some((last > first) == (b.range.1 > b.range.0)))
    }

    /// The edges of `open` cut wherever an end of another of them lies on
    /// them. `None` once out of work.
    fn cut(&mut self, open: &[usize]) -> Option<Vec<Stretch>> {
        let ends: Vec<(Point3, f64)> = open
            .iter()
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
            let mut breaks: Vec<(f64, Point3)> = Vec::new();
            if let Some(bounds) = edge.bounds() {
                tree.query_overlap_into(&bounds.expanded(edge.tolerance), &mut near);
                self.spend(near.len().saturating_mul(edge.locating()))?;
                for &found in &near {
                    let (end, tolerance) = ends[found];
                    let reach = tolerance.max(edge.tolerance);
                    if edge.ends.iter().any(|&own| (own - end).length() <= reach) {
                        continue;
                    }
                    if let Some(t) = edge.locate(end, edge.range, reach) {
                        breaks.push((t, end));
                    }
                }
            }
            let (from, to) = edge.range;
            let rank = |t: f64| (t - from) / (to - from);
            breaks.sort_by(|a, b| rank(a.0).total_cmp(&rank(b.0)));
            let (mut start, mut at) = (edge.ends[0], from);
            for (t, end) in breaks {
                // The same corner, stated by each edge that ends there.
                if (end - start).length() <= edge.tolerance {
                    continue;
                }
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

    use remus_math::nurbs::NurbsCurve;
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
        let ends = [points[0], points[points.len() - 1]];
        let spans = points.len() - degree;
        let mut knots = vec![0.0; degree];
        #[allow(clippy::cast_precision_loss)]
        knots.extend((0..=spans).map(|knot| knot as f64));
        #[allow(clippy::cast_precision_loss)]
        knots.extend(std::iter::repeat_n(spans as f64, degree));
        let weights = vec![1.0; points.len()];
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
}
