//! Edges that bound one face each, matched with the edges they lie on.
//!
//! Files routinely give every face edges of its own. The shell is closed all
//! the same where each stretch of such an edge is also a stretch of another:
//! usually the neighbour's own copy of it, but the neighbour may have cut its
//! copy in two, started a closed curve at another point, or written a circle
//! as a spline. Whole edges are matched first. Those left over are cut where
//! the ends of other left-over edges lie on them, and the stretches between
//! are matched the same way. A stretch no larger than the tolerance is not
//! matched, since alone it can leave no gap that counts, but its ends cut
//! others, and a chain of such edges must keep to some other edge.

use std::collections::HashMap;

use remus_math::aabb::Aabb3;
use remus_math::bvh::Bvh;
use remus_math::nurbs::NurbsCurve;
use remus_math::nurbs::projection::project_point_to_curve;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_operations::face_sense::JoinedEdges;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};

use super::IoError;
use super::solid_audit::{apart, stored_range};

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
/// a whole line or conic, squared for the latter, follows a polynomial of up
/// to twice its degree. At four points a degree that exceeds its largest
/// value among them by no more than `1 / cos(pi / 4)`; at the dense ones by
/// half a percent. That the curve does not run past the other's end is seen
/// to by [`Matcher::runs_along`].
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
    /// The face it bounds, by its place in the body.
    face: usize,
    curve: &'a EdgeCurve,
    ends: [Point3; 2],
    range: (f64, f64),
    tolerance: f64,
    /// What the rounding of its coordinates may add to a distance.
    rounding: f64,
}

/// A stretch of a [`FreeEdge`], in the edge's own direction, with its ends
/// where the edge has them.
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

/// Part of one span of a spline's knots, the one that starts at knot `span`.
struct Part {
    span: usize,
    range: (f64, f64),
}

impl Part {
    /// The parameter half way; `None` where no number lies between the ends.
    fn middle(&self) -> Option<f64> {
        let (from, to) = self.range;
        let middle = (to - from).mul_add(0.5, from);
        (from < middle && middle < to).then_some(middle)
    }

    fn halves(&self, middle: f64) -> [Self; 2] {
        [(self.range.0, middle), (middle, self.range.1)].map(|range| Self {
            span: self.span,
            range,
        })
    }
}

/// The parts of a spline's spans within `range`.
fn parts(curve: &NurbsCurve, range: (f64, f64)) -> impl Iterator<Item = Part> + '_ {
    let (low, high) = (range.0.min(range.1), range.0.max(range.1));
    let spans = curve.degree()..curve.control_points().len();
    curve
        .knots()
        .windows(2)
        .enumerate()
        .filter(move |(span, _)| spans.contains(span))
        .filter_map(move |(span, knots)| {
            let range = (knots[0].max(low), knots[1].min(high));
            (range.1 > range.0).then_some(Part { span, range })
        })
}

/// The control points of a part of a spline taken for itself, which hold it
/// between them, as ways from the point given first. They come from the
/// spline's own by its knots alone, so none of the part is missed.
fn hull(curve: &NurbsCurve, part: &Part) -> (Point3, Vec<Vec3>) {
    let degree = curve.degree();
    let first = part.span - degree;
    let base = curve.control_points()[first];
    let most = curve.max_weight();
    let poles: Vec<(Vec3, f64)> = (first..=part.span)
        .map(|pole| {
            let weight = curve.weights()[pole] / most;
            ((curve.control_points()[pole] - base) * weight, weight)
        })
        .collect();
    let knots = &curve.knots()[first..];
    let points = (0..=degree)
        .map(|point| {
            // The blossom at the part's start and `point` times its end.
            let mut row = poles.clone();
            for round in 1..=degree {
                let at = if round <= point {
                    part.range.1
                } else {
                    part.range.0
                };
                for i in (round..=degree).rev() {
                    let (low, high) = (knots[i], knots[i + degree + 1 - round]);
                    let share = (at - low) / (high - low);
                    let (from, to) = (row[i - 1], row[i]);
                    row[i] = (
                        from.0 * (1.0 - share) + to.0 * share,
                        from.1.mul_add(1.0 - share, to.1 * share),
                    );
                }
            }
            let (way, weight) = row[degree];
            way * (1.0 / weight)
        })
        .collect();
    (base, points)
}

/// Whether a curve with these control points runs on from the first to the
/// last: no leg between them turns more than 30 degrees off the way, and so
/// neither does the curve.
fn runs_on(hull: &[Vec3]) -> bool {
    /// The cosine of 30 degrees.
    const AHEAD: f64 = 0.866_025_403_784_438_6;
    let way = hull[hull.len() - 1] - hull[0];
    let length = way.length();
    length > 0.0
        && hull.windows(2).all(|leg| {
            let leg = leg[1] - leg[0];
            leg.dot(way) >= AHEAD * length * leg.length()
        })
}

/// Match every edge of `free`, given with the face it bounds, with the others
/// that lie on it, each within the larger of the two edges' tolerances and
/// `declared`. `None` when that costs more than [`MAX_WORK`], and nothing is
/// known.
pub(super) fn match_free_edges(
    topo: &Topology,
    free: &[(EdgeId, usize)],
    declared: f64,
) -> Result<Option<FreeEdges>, IoError> {
    Ok(match_within(topo, free, declared, MAX_WORK)?.map(|(found, _)| found))
}

/// [`match_free_edges`] for no more than `work`, with what it left of it.
fn match_within(
    topo: &Topology,
    free: &[(EdgeId, usize)],
    declared: f64,
    work: usize,
) -> Result<Option<(FreeEdges, usize)>, IoError> {
    let mut edges = Vec::with_capacity(free.len());
    for &(id, face) in free {
        let edge = topo.edge(id)?;
        let (start, end) = (topo.vertex(edge.start())?, topo.vertex(edge.end())?);
        edges.push(FreeEdge {
            id,
            face,
            curve: edge.curve(),
            ends: [start.point(), end.point()],
            range: stored_range(edge)?,
            tolerance: edge
                .effective_tolerance(start.tolerance().max(end.tolerance()))
                .max(declared),
            rounding: rounding(start.point()).max(rounding(end.point())),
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
    let mut small = Vec::new();
    for stretch in &whole {
        let Some(is_small) = matcher.is_small(stretch) else {
            return Ok(None);
        };
        small.push(is_small);
    }
    if !open.is_empty() {
        let Some(pieces) = matcher.cut(&open, &small) else {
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
    let Some(stray) = matcher.stray(&small) else {
        return Ok(None);
    };
    open.extend(stray);
    open.sort_unstable();
    let found = FreeEdges {
        open: open.into_iter().map(|index| edges[index].id).collect(),
        joined: matcher.joined,
    };
    Ok(Some((found, matcher.work)))
}

/// What the rounding of the coordinates of `point` may add to a distance,
/// whichever way that is measured.
fn rounding(point: Point3) -> f64 {
    2.0 * f64::EPSILON * point.0.iter().map(|x| x.abs()).sum::<f64>()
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
    /// a part of the span next to the span's end. On a conic they take in its
    /// vertices, where a slender one turns back.
    fn places(&self, range: (f64, f64), density: usize) -> Box<dyn Iterator<Item = f64> + '_> {
        /// Points along a conic at a density of one.
        const ALONG: usize = 16;
        #[allow(clippy::cast_precision_loss)]
        let part = |k: usize, count: usize| k as f64 / count as f64;
        let (low, high) = (range.0.min(range.1), range.0.max(range.1));
        let place = move |t: f64| (t - range.0) / (range.1 - range.0);
        let count = ALONG * density;
        let evenly = (1..count).map(move |k| part(k, count));
        let curve = match self.curve {
            // Straight between its ends.
            EdgeCurve::Line => return Box::new(std::iter::empty()),
            EdgeCurve::Circle(_) => return Box::new(evenly),
            EdgeCurve::Ellipse(_) => {
                let quarter = std::f64::consts::FRAC_PI_2;
                let first = (low / quarter).ceil();
                let vertices = (0..=4_u8)
                    .map(move |k| (first + f64::from(k)) * quarter)
                    .filter(move |&t| t > low && t < high);
                return Box::new(evenly.chain(vertices.map(place)));
            }
            EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                let vertex = (low < 0.0 && high > 0.0).then_some(0.0);
                return Box::new(evenly.chain(vertex.map(place)));
            }
            EdgeCurve::NurbsCurve(curve) => curve,
        };
        let count = Self::nodes(curve).saturating_mul(density);
        // One at a time: there may be as many as the square of the curve's
        // control points.
        Box::new(parts(curve, range).flat_map(move |span| {
            let (from, to) = span.range;
            (0..=count).map(move |node| {
                let turn = std::f64::consts::PI * part(node, count);
                place((to - from).mul_add(0.5 * (1.0 - turn.cos()), from))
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
        (at(low), apart(self.at(at(low)) - point, point))
    }

    /// The parameter within `range` where the curve comes nearest to `point`,
    /// and how far that is [`apart`]; past `reach` it may be less.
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
            .map(|t| (t, apart(self.at(t) - point, point)))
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

    /// What finding the control points of a part of the curve costs.
    fn hulling(&self) -> usize {
        match self.curve {
            EdgeCurve::NurbsCurve(curve) => {
                let order = curve.degree().saturating_add(1);
                order.saturating_mul(order).saturating_mul(order) / 2
            }
            EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => 0,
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
            .map(|stretch| &self.edges[stretch.edge])
            .map(|edge| edge.tolerance + edge.rounding)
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
        let near = |point: Point3| apart(point - start, start) <= edge.tolerance;
        if !near(end) {
            return Some(false);
        }
        let EdgeCurve::NurbsCurve(curve) = edge.curve else {
            for place in edge.places(stretch.range, DENSITIES[0]) {
                self.spend(edge.evaluating())?;
                if !near(edge.at(stretch.at(place))) {
                    return Some(false);
                }
            }
            return Some(true);
        };
        // A spline is where its control points are, or halved until it is.
        for part in parts(curve, stretch.range) {
            let mut left = vec![part];
            while let Some(part) = left.pop() {
                self.spend(edge.hulling().saturating_add(edge.evaluating()))?;
                let (base, points) = hull(curve, &part);
                if points.iter().all(|&way| near(base + way)) {
                    continue;
                }
                let middle = part.middle().filter(|&t| near(edge.at(t)));
                let Some(middle) = middle else {
                    return Some(false);
                };
                left.extend(part.halves(middle));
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
        let within = |p: Point3, q: Point3| apart(p - q, q) <= reach;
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
        for density in DENSITIES {
            let mut most = 0.0_f64;
            for place in edges[a.edge].places(a.range, density) {
                let gap = self.gap(a, place, b, same_way, reach)?;
                if gap.is_nan() || gap > reach {
                    return Some(false);
                }
                most = most.max(gap);
            }
            if most <= SETTLED * reach {
                break;
            }
        }
        self.runs_along(a, b, same_way, reach)
    }

    /// How far `a` at a fraction of its length lies from `b`; past `reach`
    /// it may be less. `None` means out of work.
    fn gap(
        &mut self,
        a: &Stretch,
        place: f64,
        b: &Stretch,
        same_way: bool,
        reach: f64,
    ) -> Option<f64> {
        let edges = self.edges;
        let (on_a, on_b) = (&edges[a.edge], &edges[b.edge]);
        self.spend(on_a.evaluating().saturating_add(on_b.evaluating()))?;
        let point = on_a.at(a.at(place));
        // Curves written alike have their points at the same parameters.
        let twin = on_b.at(b.at(if same_way { place } else { 1.0 - place }));
        let gap = apart(twin - point, point);
        if gap <= SETTLED * reach {
            return Some(gap);
        }
        self.spend(on_b.locating())?;
        let nearest = on_b.nearest(point, b.range, reach);
        Some(nearest.map_or(gap, |(_, nearest)| gap.min(nearest)))
    }

    /// Whether `a`, points of which lie within `reach` of `b`, turns back
    /// nowhere between them out of its reach. `None` means out of work.
    ///
    /// Its distance from the line `b` lies on does not tell: it may run past
    /// the end of `b` along that line and return. To do so it must turn round,
    /// so each part of it is halved, and measured half way, until it either
    /// runs on from its one end to the other or is too small to matter. A
    /// conic turns at its vertices, which are among its places.
    fn runs_along(&mut self, a: &Stretch, b: &Stretch, same_way: bool, reach: f64) -> Option<bool> {
        /// The share of the reach that a part may keep to itself.
        const MINOR: f64 = 1.0 / 16.0;
        let edges = self.edges;
        let edge = &edges[a.edge];
        let EdgeCurve::NurbsCurve(curve) = edge.curve else {
            return Some(true);
        };
        for part in parts(curve, a.range) {
            let mut left = vec![part];
            while let Some(part) = left.pop() {
                self.spend(edge.hulling())?;
                let (base, points) = hull(curve, &part);
                let minor = |&point: &Vec3| apart(point - points[0], base) <= MINOR * reach;
                if runs_on(&points) || points.iter().all(minor) {
                    continue;
                }
                let Some(middle) = part.middle() else {
                    return Some(false);
                };
                let place = (middle - a.range.0) / (a.range.1 - a.range.0);
                let gap = self.gap(a, place, b, same_way, reach)?;
                if gap.is_nan() || gap > reach {
                    return Some(false);
                }
                left.extend(part.halves(middle));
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
        let near = |i: usize, j: usize| apart(points[i] - twins[j], twins[j]) <= reach;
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
    fn cut(&mut self, open: &[usize], small: &[bool]) -> Option<Vec<Stretch>> {
        let small = (0..small.len()).filter(|&edge| small[edge]);
        let ends: Vec<(Point3, f64)> = open
            .iter()
            .copied()
            .chain(small)
            .flat_map(|edge| {
                let edge = &self.edges[edge];
                edge.ends.map(|end| (end, edge.tolerance))
            })
            .collect();
        let boxes: Vec<(usize, Aabb3)> = ends
            .iter()
            .enumerate()
            .filter_map(|(index, &(end, tolerance))| {
                let at = Aabb3::try_from_points([end])?;
                Some((index, at.expanded(tolerance + rounding(end))))
            })
            .collect();
        let tree = Bvh::build(&boxes);
        let mut near = Vec::new();
        let mut pieces = Vec::with_capacity(open.len());
        for &index in open {
            let edges = self.edges;
            let edge = &edges[index];
            let (from, to) = edge.range;
            let mut breaks = Vec::new();
            if let Some(bounds) = edge.bounds() {
                let around = bounds.expanded(edge.tolerance + edge.rounding);
                tree.query_overlap_into(&around, &mut near);
                self.spend(near.len().saturating_mul(edge.locating()))?;
                for &found in &near {
                    let (end, tolerance) = ends[found];
                    let reach = tolerance.max(edge.tolerance);
                    let Some((t, off)) = edge.nearest(end, edge.range, reach) else {
                        continue;
                    };
                    let inside = (t > from && t < to) || (t > to && t < from);
                    if inside && off <= reach {
                        breaks.push(t);
                    }
                }
            }
            let rank = |t: f64| (t - from) / (to - from);
            breaks.sort_by(|a, b| rank(*a).total_cmp(&rank(*b)));
            // The same corner is stated by each edge that ends there, and the
            // pieces between are small. Each piece ends on its own edge, not
            // at the corner that cut it: two that the same corner cuts may
            // lie on either side of it, out of each other's reach.
            let (mut start, mut at) = (edge.ends[0], from);
            for t in breaks {
                let end = edge.at(t);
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

    /// The edges too small to match that lead away from every other edge, in
    /// chains larger than their tolerance. Each may be as small as it likes:
    /// many in a row still leave a gap. `None` once out of work.
    fn stray(&mut self, small: &[bool]) -> Option<Vec<usize>> {
        if !small.contains(&true) {
            return Some(Vec::new());
        }
        let edges = self.edges;
        let boxes: Vec<(usize, Aabb3)> = edges
            .iter()
            .enumerate()
            .filter_map(|(index, edge)| {
                let around = edge.tolerance + edge.rounding;
                Some((index, edge.bounds()?.expanded(around)))
            })
            .collect();
        let tree = Bvh::build(&boxes);
        let mut near = Vec::new();
        // Each with the points that stand for it, which is no larger than
        // what they may be off.
        let mut loose: Vec<(usize, [Point3; 3])> = Vec::new();
        for (index, edge) in edges.iter().enumerate().filter(|&(index, _)| small[index]) {
            let middle = edge.at((edge.range.1 - edge.range.0).mul_add(0.5, edge.range.0));
            let points = [edge.ends[0], middle, edge.ends[1]];
            let Some(bounds) = Aabb3::try_from_points(points) else {
                continue;
            };
            let around = bounds.expanded(edge.tolerance + edge.rounding);
            tree.query_overlap_into(&around, &mut near);
            let mut kept = [false; 3];
            for &other in &near {
                let on = &edges[other];
                // The next in the same chain says nothing, as it is as small
                // and starts where this one ends.
                let chain = small[other] && on.face == edge.face;
                if other == index || (chain && !twins(edge, on)) {
                    continue;
                }
                self.spend(on.locating().saturating_mul(3))?;
                let reach = edge.tolerance.max(on.tolerance);
                for (kept, point) in kept.iter_mut().zip(points) {
                    *kept |= on
                        .nearest(point, on.range, reach)
                        .is_some_and(|(_, off)| off <= reach);
                }
                if kept == [true; 3] {
                    break;
                }
            }
            if kept != [true; 3] {
                loose.push((index, points));
            }
        }
        // Follow each chain from edge to edge by the ends that meet.
        let boxes: Vec<(usize, Aabb3)> = loose
            .iter()
            .enumerate()
            .filter_map(|(at, &(index, points))| {
                let edge = &edges[index];
                let bounds = Aabb3::try_from_points(points)?;
                Some((at, bounds.expanded(edge.tolerance + edge.rounding)))
            })
            .collect();
        let tree = Bvh::build(&boxes);
        let mut seen = vec![false; loose.len()];
        let mut stray = Vec::new();
        for first in 0..loose.len() {
            if std::mem::replace(&mut seen[first], true) {
                continue;
            }
            let mut chain = vec![first];
            let mut next = 0;
            while let Some(&at) = chain.get(next) {
                next += 1;
                let (index, points) = loose[at];
                let Some(bounds) = Aabb3::try_from_points(points) else {
                    continue;
                };
                tree.query_overlap_into(&bounds, &mut near);
                self.spend(near.len().saturating_mul(PAIR))?;
                for &other in &near {
                    let (on, others) = loose[other];
                    let reach = edges[index].tolerance.max(edges[on].tolerance);
                    let meet = [points[0], points[2]].iter().any(|&p| {
                        [others[0], others[2]]
                            .iter()
                            .any(|&q| apart(p - q, q) <= reach)
                    });
                    if meet && !std::mem::replace(&mut seen[other], true) {
                        chain.push(other);
                    }
                }
            }
            if chain.len() == 1 {
                continue;
            }
            let points = chain.iter().flat_map(|&at| loose[at].1);
            let reach = chain
                .iter()
                .map(|&at| edges[loose[at].0].tolerance)
                .fold(0.0, f64::max);
            if let Some(bounds) = Aabb3::try_from_points(points)
                && apart(bounds.max - bounds.min, bounds.max) > reach
            {
                stray.extend(chain.iter().map(|&at| loose[at].0));
            }
        }
        Some(stray)
    }
}

/// Whether two edges have the same ends, by far more closely than either is
/// long.
fn twins(a: &FreeEdge<'_>, b: &FreeEdge<'_>) -> bool {
    let size = (a.ends[1] - a.ends[0]).length();
    let off = |i: usize, j: usize| apart(a.ends[i] - b.ends[j], b.ends[j]);
    let [along, against] = [off(0, 0).max(off(1, 1)), off(0, 1).max(off(1, 0))];
    along.min(against) <= 0.25 * size
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use remus_math::curves::{Circle3D, Ellipse3D};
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

    /// The edges, each on a face of its own.
    fn apiece(free: &[EdgeId]) -> Vec<(EdgeId, usize)> {
        free.iter().copied().zip(0..).collect()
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
            let (found, left) = match_within(&topo, &apiece(&free), 0.0, MAX_WORK)
                .unwrap()
                .unwrap();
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
        let (found, _) = match_within(&topo, &apiece(&free), 0.0, MAX_WORK)
            .unwrap()
            .unwrap();
        assert!(found.open.is_empty() && found.joined.is_empty());
        assert!(
            match_within(&topo, &apiece(&free), 0.0, 5000)
                .unwrap()
                .is_none()
        );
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
                let found = match_free_edges(&topo, &apiece(&free), 0.0)
                    .unwrap()
                    .unwrap();
                assert_eq!(found.open.len(), if open { 2 } else { 0 }, "{lift}");
                assert_eq!(found.joined.len(), usize::from(!open), "{lift}");
            }
        }
        // Many waves of a cubic, against a smooth one and against itself.
        let mut topo = Topology::new();
        let straight = spline(&mut topo, 3, row(40, |_| 0.0));
        let wavy = spline(&mut topo, 3, row(40, zigzag(0.001)));
        let same = spline(&mut topo, 3, row(40, zigzag(0.001)));
        let found = match_free_edges(&topo, &apiece(&[straight, wavy]), 0.0)
            .unwrap()
            .unwrap();
        assert_eq!(found.open, [straight, wavy]);
        let found = match_free_edges(&topo, &apiece(&[wavy, same]), 0.0)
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
            let (found, left) = match_within(&topo, &apiece(&free), 0.0, MAX_WORK)
                .unwrap()
                .unwrap();
            assert!(found.open.is_empty());
            let least = (degree as usize).pow(3);
            assert!(MAX_WORK - left >= least, "{}", MAX_WORK - left);
            assert!(
                match_within(&topo, &apiece(&free), 0.0, least)
                    .unwrap()
                    .is_none()
            );
        }
        // Past the limit after a fraction of its nodes.
        let mut topo = Topology::new();
        let mut free = lines(&mut topo, std::iter::once([[0.0; 3], [1.0, 0.0, 0.0]]));
        free.push(spline(&mut topo, 2000, row(2000, |_| 0.0)));
        assert!(
            match_free_edges(&topo, &apiece(&free), 0.0)
                .unwrap()
                .is_none()
        );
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
        let found = match_free_edges(&topo, &apiece(&free), 1e-3)
            .unwrap()
            .unwrap();
        assert!(found.open.is_empty());
        assert_eq!(
            found.joined,
            [JoinedEdges {
                edges: [free[0], free[1]],
                same_way: false
            }]
        );
        // Without that uncertainty the three meet piece by piece.
        let found = match_free_edges(&topo, &apiece(&free), 0.0)
            .unwrap()
            .unwrap();
        assert!(found.open.is_empty());
        assert_eq!(found.joined.len(), 2);
        // The long piece missing is a gap all the same.
        let found = match_free_edges(&topo, &apiece(&[free[0], free[2]]), 1e-3)
            .unwrap()
            .unwrap();
        assert_eq!(found.open, [free[0]]);
    }

    fn matched(topo: &Topology, free: &[EdgeId], declared: f64) -> (usize, usize) {
        let mut turned = free.to_vec();
        turned.reverse();
        let [one, other] = [free, &turned].map(|free| {
            let found = match_free_edges(topo, &apiece(free), declared)
                .unwrap()
                .unwrap();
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
            let found = match_free_edges(&topo, &apiece(&free), 1e-3)
                .unwrap()
                .unwrap();
            let open: &[EdgeId] = if covered { &[] } else { &free[..1] };
            assert_eq!(found.open, open, "{pieces} pieces");
        }
    }

    /// A curve that runs along its neighbour's line past the end of it, and
    /// back, is on that line all the way. How far out it goes is a matter of
    /// its length, not of the tolerance.
    #[test]
    fn a_curve_that_turns_back_past_its_neighbours_end_is_open() {
        // Out by `0.75 a^2 / (b + 2 a)` before a sixtieth of its span.
        for (a, b, end, open) in [
            (2.0, 113.0, 150.0, true),
            (0.2, 113.0, 150.0, false),
            (20.0, 1130.0, 1500.0, true),
            (0.0, 50.0, 150.0, false),
        ] {
            for tilt in [0.0, 1.0] {
                let at = |x: f64| Point3::new(x, x * tilt, 0.0);
                let poles = [0.0, -a, b, end];
                let mut topo = Topology::new();
                let line = lines(&mut topo, std::iter::once([at(0.0).0, at(end).0]))[0];
                let straight = spline(&mut topo, 3, [0.0, 50.0, 100.0, end].map(at).to_vec());
                let there = spline(&mut topo, 3, poles.map(at).to_vec());
                let back = spline(
                    &mut topo,
                    3,
                    poles.into_iter().rev().map(at).collect::<Vec<_>>(),
                );
                let expected = if open { (2, 0) } else { (0, 1) };
                for turning in [there, back] {
                    for other in [line, straight] {
                        let found = matched(&topo, &[other, turning], 1e-3);
                        assert_eq!(found, expected, "{a} {b} {tilt}");
                    }
                }
                // Its own copy goes out as far.
                assert_eq!(matched(&topo, &[there, back], 1e-3), (0, 1), "{a} {b}");
            }
        }
        // An ellipse too slender to leave the line turns back at its vertex.
        let center = Point3::new(0.0, 0.0, 0.0);
        for (from, open) in [(-0.03_f64, true), (-1e-4, false)] {
            let mut topo = Topology::new();
            let axis = Vec3::new(0.0, 0.0, 1.0);
            let ellipse = Ellipse3D::new(center, axis, 1000.0, 1e-4).unwrap();
            let range = (from, 1.0);
            let ends = [range.0, range.1].map(|t| ellipse.evaluate(t));
            let line = lines(&mut topo, std::iter::once(ends.map(|end| end.0)))[0];
            let [start, end] = ends.map(|at| topo.add_vertex(Vertex::new(at, 1e-7)));
            let mut edge = Edge::new(start, end, EdgeCurve::Ellipse(ellipse));
            edge.set_trim(Some(range));
            let arc = topo.add_edge(edge);
            let expected = if open { (2, 0) } else { (0, 1) };
            assert_eq!(matched(&topo, &[line, arc], 1e-3), expected, "{from}");
        }
    }

    /// A spline whose ends all but meet is small only if it goes nowhere
    /// between them.
    #[test]
    fn a_curve_that_goes_out_and_back_is_not_small() {
        for (out, open) in [(0.5, true), (3e-3, true), (2e-3, false)] {
            let mut topo = Topology::new();
            // It goes a little over a third of the way to the pole.
            let mut poles = vec![Point3::new(0.0, 0.0, 0.0); 61];
            poles[1] = Point3::new(out, 0.0, 0.0);
            let curve = spline(&mut topo, 60, poles);
            let found = match_free_edges(&topo, &apiece(&[curve]), 1e-3)
                .unwrap()
                .unwrap();
            assert_eq!(found.open.len(), usize::from(open), "{out}");
        }
    }

    /// A corner between two edges, in reach of both, does not bring them into
    /// reach of each other.
    #[test]
    fn a_corner_between_two_edges_does_not_join_them() {
        for (apart, open) in [(1.8e-3, true), (0.9e-3, false)] {
            let mut topo = Topology::new();
            let at = |x: f64, y: f64| [x, y, 0.0];
            // The long ones start and end short of each other, so that they
            // meet only in pieces.
            let half = 0.5 * apart;
            let free = lines(
                &mut topo,
                [
                    [at(0.0, 0.0), at(10.0, 0.0)],
                    [at(12.0, apart), at(-2.0, apart)],
                    [at(0.0, half), at(-2.0, half)],
                    [at(12.0, half), at(10.0, half)],
                ]
                .into_iter(),
            );
            let (found, _) = matched(&topo, &free, 1e-3);
            assert_eq!(found, if open { 2 } else { 0 }, "{apart}");
        }
    }

    /// Edges each within the tolerance may lead as far away as they like, and
    /// leave a gap as large.
    #[test]
    fn a_chain_of_small_edges_is_open_where_it_strays() {
        let at = |x: f64, y: f64| [x, y, 0.0];
        let size = 5e-4;
        for (steps, open) in [(20_u32, true), (6, true), (1, false)] {
            let mut topo = Topology::new();
            let depth = f64::from(steps) * size;
            // Along one side of a face, down a notch one step wide and up.
            let mut corners = vec![at(0.0, 0.0)];
            corners.extend((0..=steps).map(|k| at(5.0, -f64::from(k) * size)));
            corners.extend((0..=steps).map(|k| at(5.0 + size, f64::from(k) * size - depth)));
            corners.push(at(10.0, 0.0));
            let mut free: Vec<(EdgeId, usize)> =
                lines(&mut topo, corners.windows(2).map(|ends| [ends[0], ends[1]]))
                    .into_iter()
                    .map(|edge| (edge, 0))
                    .collect();
            let whole = lines(&mut topo, std::iter::once([at(10.0, 0.0), at(0.0, 0.0)]))[0];
            free.push((whole, 1));
            let found = match_free_edges(&topo, &free, 1e-3).unwrap().unwrap();
            assert_eq!(!found.open.is_empty(), open, "{steps} steps");
            assert!(!found.open.contains(&whole));
        }
        // Round a hole with nothing in it, and with a plug.
        let ring = |topo: &mut Topology, turned: f64| {
            let corner = |k: u32| {
                let turn = std::f64::consts::TAU * (f64::from(k) + turned) / 100.0;
                at(0.01 * turn.cos(), 0.01 * turn.sin())
            };
            lines(topo, (0..100).map(|k| [corner(k), corner(k + 1)]))
        };
        for turned in [0.0, 0.4] {
            let mut topo = Topology::new();
            let hole = ring(&mut topo, 0.0).into_iter().map(|edge| (edge, 0));
            let mut free: Vec<(EdgeId, usize)> = hole.collect();
            let found = match_free_edges(&topo, &free, 1e-3).unwrap().unwrap();
            assert_eq!(found.open.len(), 100);
            free.extend(ring(&mut topo, turned).into_iter().map(|edge| (edge, 1)));
            let found = match_free_edges(&topo, &free, 1e-3).unwrap().unwrap();
            assert!(found.open.is_empty(), "{turned}");
        }
        // Both sides of a face's own seam, and an edge that is but a point.
        let mut topo = Topology::new();
        let up = |k: u32| at(0.0, f64::from(k) * size);
        let sides = (0..50)
            .map(|k| [up(k), up(k + 1)])
            .chain((0..50).map(|k| [up(k + 1), up(k)]))
            .chain(std::iter::once([at(3.0, 0.0), at(3.0, 0.0)]));
        let free: Vec<(EdgeId, usize)> = lines(&mut topo, sides)
            .into_iter()
            .map(|edge| (edge, 0))
            .collect();
        let found = match_free_edges(&topo, &free, 1e-3).unwrap().unwrap();
        assert!(found.open.is_empty());
    }

    /// Rounding takes off a gap only what the coordinates it runs along are
    /// rounded by.
    #[test]
    fn a_gap_across_a_far_axis_is_not_put_down_to_rounding() {
        for x in [0.0, 3e12, 1e15] {
            for (gap, open) in [(2e-3, 2), (0.5e-3, 0)] {
                let mut topo = Topology::new();
                let free = lines(
                    &mut topo,
                    [
                        [[x, 0.0, 0.0], [x + 64.0, 0.0, 0.0]],
                        [[x + 64.0, gap, 0.0], [x, gap, 0.0]],
                    ]
                    .into_iter(),
                );
                assert_eq!(matched(&topo, &free, 1e-3).0, open, "{x} {gap}");
            }
        }
        // One spacing along the axis is no gap.
        let mut topo = Topology::new();
        let x = 3e12_f64;
        let next = f64::from_bits(x.to_bits() + 1);
        let free = lines(
            &mut topo,
            [
                [[x, 0.0, 0.0], [x, 9.0, 0.0]],
                [[next, 9.0, 0.0], [next, 0.0, 0.0]],
            ]
            .into_iter(),
        );
        assert_eq!(matched(&topo, &free, 0.0), (0, 1));
    }

    /// The control points of a part of a spline are those of the curve cut
    /// there, whatever its knots and weights.
    #[test]
    fn a_part_of_a_spline_is_held_by_its_own_control_points() {
        let poles: Vec<Point3> = (0..7)
            .map(|k| {
                let k = f64::from(k);
                Point3::new(k, (k * 1.7).sin(), (k * k * 0.3).cos())
            })
            .collect();
        let knots = vec![-0.5, 0.0, 0.0, 1.0, 1.5, 1.5, 4.0, 4.5, 5.0, 7.0, 7.5];
        let weights = vec![1.0, 3.0, 0.2, 1.0, 5.0, 1.0, 2.0];
        let curve = NurbsCurve::new(3, knots, poles, weights).unwrap();
        let found: Vec<Part> = parts(&curve, (4.2, 1.1)).collect();
        let ranges: Vec<(f64, f64)> = found.iter().map(|part| part.range).collect();
        assert_eq!(ranges, [(1.1, 1.5), (1.5, 4.0), (4.0, 4.2)]);
        for whole in found {
            let middle = whole.middle().unwrap();
            let [low, high] = whole.halves(middle);
            for part in [whole, low, high] {
                let (base, points) = hull(&curve, &part);
                let ends = [part.range.0, part.range.1].map(|t| curve.evaluate(t));
                assert!((base + points[0] - ends[0]).length() < 1e-14);
                assert!((base + points[3] - ends[1]).length() < 1e-14);
                // Each point of the curve within the box of its own.
                let bounds = Aabb3::try_from_points(points.iter().map(|&way| base + way))
                    .unwrap()
                    .expanded(1e-14);
                for k in 0..=20 {
                    let t =
                        (part.range.1 - part.range.0).mul_add(f64::from(k) / 20.0, part.range.0);
                    assert!(bounds.contains_point(curve.evaluate(t)));
                }
            }
        }
    }
}
