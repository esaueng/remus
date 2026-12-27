//! Edges that bound one face each, matched with the edges they lie on.
//!
//! Files routinely give every face edges of its own. The shell is closed all
//! the same where each stretch of such an edge is also a stretch of another:
//! usually the neighbour's own copy of it, but the neighbour may have cut its
//! copy in two, started a closed curve at another point, or written a circle
//! as a spline.
//!
//! Whole edges are matched first. Two faces meet at an edge, so they go in
//! pairs, as many as there can be ([`pair_up`]): where several lie within the
//! tolerance of one another, how many are left alone does not depend on which
//! face comes first. One left alone is closed all the same where edges that
//! are no whole match of it or of those about it lie along it, one after the
//! other. Those are not counted: they may lie along more than one.
//!
//! An edge no larger than the tolerance is not matched, since alone it can
//! leave no gap that counts. Many in a row can leave one, so each row of such
//! edges must keep to some other edge. A row is of one boundary: a gap that
//! only such edges of faces each of its own go round is not seen.
//!
//! A face may close on itself: the two sides of its seam are edges of one
//! boundary, which runs along them opposite ways. So are the two sides of a
//! slot, which no other face fills however narrow it is. The way from the one
//! side of a slot to the other comes back along itself, while that from side
//! to side of a seam goes round a rim. Edges with no such rim between them, as
//! at the apex of a cone, are held to each other more closely ([`OWN`]). So
//! are those of a hole that is one narrow slot. An outer boundary that narrow
//! is that of a face thinner than the tolerance, and is read as a seam.

use std::collections::{BTreeSet, HashMap, HashSet};

use remus_math::aabb::Aabb3;
use remus_math::bvh::Bvh;
use remus_math::det_hash::DetLookupHashMap;
use remus_math::nurbs::NurbsCurve;
use remus_math::nurbs::projection::project_point_to_curve;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_operations::face_sense::JoinedEdges;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};

use super::IoError;
use super::pairing::{groups, pair_up};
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

/// What keeping an answer costs in it, so that no more are kept than there is
/// room for.
const KEEPING: usize = 128;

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

/// The share of the tolerance within which two edges next to each other in one
/// boundary must lie to close it: further apart they are the sides of a slot.
const OWN: f64 = 0.1;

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

/// The edges round one boundary of a face in their order.
pub(super) type Boundary = Vec<Used>;

/// One use of an edge by a boundary.
#[derive(Clone, Copy, Debug)]
pub(super) struct Used {
    pub(super) edge: EdgeId,
    /// Whether the boundary runs the edge's way.
    pub(super) forward: bool,
    /// Whether it bounds another face too, or this one twice.
    pub(super) shared: bool,
    /// Whether the boundary is that of a hole in its face.
    pub(super) in_hole: bool,
}

/// An edge of a boundary, there to be matched unless it is shared.
struct FreeEdge<'a> {
    id: EdgeId,
    curve: &'a EdgeCurve,
    ends: [Point3; 2],
    range: (f64, f64),
    tolerance: f64,
    /// What the rounding of its coordinates may add to a distance.
    rounding: f64,
    shared: bool,
    in_hole: bool,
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

/// Where in its boundary an edge is.
#[derive(Clone, Copy, Default)]
struct Place {
    boundary: usize,
    /// How many of the edges of its [`Round`] come before it.
    at: usize,
    /// Whether the boundary runs its way.
    forward: bool,
    /// The row it is in.
    row: Option<usize>,
}

/// A boundary, turned so that no row goes on from its last edge to its first.
struct Round {
    edges: Vec<usize>,
    /// Where each of them starts.
    corners: Vec<Point3>,
    /// How many before each, and in all, are larger than their tolerance.
    large: Vec<usize>,
}

impl Round {
    /// Whether every edge between two others, given by their places, is small.
    fn is_small_between(&self, [from, to]: [usize; 2]) -> bool {
        let count = self.edges.len();
        let (after, large) = (from + 1, &self.large);
        if after <= to {
            large[after] == large[to]
        } else {
            large[after] == large[count] && large[to] == 0
        }
    }
}

/// How far a point is from the line between two others, [`apart`].
fn off_line(point: Point3, ends: [Point3; 2]) -> f64 {
    let along = ends[1] - ends[0];
    let part = (point - ends[0]).dot(along) / along.dot(along);
    // Not a number between two that are one point.
    let part = if part > 0.0 { part.min(1.0) } else { 0.0 };
    apart(point - (ends[0] + along * part), point)
}

/// Consecutive edges of one boundary that are each too small to match and not
/// shared, as long a row as there is.
struct Row {
    /// Each with whether the boundary runs its way.
    edges: Vec<(usize, bool)>,
    /// Whether they are the whole boundary.
    whole: bool,
}

/// A point of a row of small edges.
#[derive(Clone, Copy)]
struct Stop {
    at: Point3,
    tolerance: f64,
    /// Which edge of the row it is on.
    of: usize,
    on: On,
}

impl Stop {
    /// How far from another it is, [`apart`] the same from either.
    fn off(&self, other: &Self) -> f64 {
        let way = self.at - other.at;
        apart(way, self.at).min(apart(way, other.at))
    }
}

/// What a point of a row of small edges lies on besides that row.
#[derive(Clone, Copy, PartialEq, Eq)]
enum On {
    Nothing,
    /// An edge next to the row, within its share of the tolerance ([`OWN`]).
    Next,
    Another,
}

/// Match every edge of `boundaries` that bounds one face with the others that
/// lie on it, each within the larger of the two edges' tolerances and
/// `declared`. `None` when that costs more than [`MAX_WORK`], and nothing is
/// known.
pub(super) fn match_free_edges(
    topo: &Topology,
    boundaries: &[Boundary],
    declared: f64,
) -> Result<Option<FreeEdges>, IoError> {
    Ok(match_within(topo, boundaries, declared, MAX_WORK)?.map(|(found, _)| found))
}

/// [`match_free_edges`] for no more than `work`, with what it left of it.
fn match_within(
    topo: &Topology,
    boundaries: &[Boundary],
    declared: f64,
    work: usize,
) -> Result<Option<(FreeEdges, usize)>, IoError> {
    let mut edges = Vec::new();
    let mut placed = Vec::with_capacity(boundaries.len());
    for boundary in boundaries {
        let first = edges.len();
        for used in boundary {
            let edge = topo.edge(used.edge)?;
            let (start, end) = (topo.vertex(edge.start())?, topo.vertex(edge.end())?);
            edges.push(FreeEdge {
                id: used.edge,
                curve: edge.curve(),
                ends: [start.point(), end.point()],
                range: stored_range(edge)?,
                tolerance: edge
                    .effective_tolerance(start.tolerance().max(end.tolerance()))
                    .max(declared),
                rounding: rounding(start.point()).max(rounding(end.point())),
                shared: used.shared,
                in_hole: used.in_hole,
            });
        }
        let forward = boundary.iter().map(|used| used.forward);
        placed.push((first..).zip(forward).collect());
    }
    let mut matcher = Matcher {
        edges: &edges,
        small: Vec::with_capacity(edges.len()),
        places: vec![Place::default(); edges.len()],
        rounds: Vec::with_capacity(placed.len()),
        folded: vec![DetLookupHashMap::default(); placed.len()],
        work,
        joined: Vec::new(),
    };
    let Some(open) = matcher.open(&placed) else {
        return Ok(None);
    };
    let joined = matcher.joined.iter();
    let found = FreeEdges {
        open: open.into_iter().map(|index| edges[index].id).collect(),
        joined: joined
            .map(|&(pair, same_way)| JoinedEdges {
                edges: pair.map(|index| edges[index].id),
                same_way,
            })
            .collect(),
    };
    Ok(Some((found, matcher.work)))
}

/// Whether one way leads along another or against it; `None` where it leads
/// straight across.
fn leads_along(one: Vec3, other: Vec3) -> Option<bool> {
    let along = one.dot(other);
    (along.abs() > 1e-9 * one.length() * other.length()).then_some(along > 0.0)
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

    /// The point at a fraction of the edge, its vertices at the ends.
    fn part_way(&self, place: f64) -> Point3 {
        if place <= 0.0 {
            self.ends[0]
        } else if place >= 1.0 {
            self.ends[1]
        } else {
            self.at((self.range.1 - self.range.0).mul_add(place, self.range.0))
        }
    }

    /// About how long a stretch of it is.
    fn length(&self, stretch: &Stretch) -> f64 {
        let middle = self.at(stretch.at(0.5));
        (middle - stretch.ends[0]).length() + (stretch.ends[1] - middle).length()
    }

    /// The stretches of it that these runs along it, by where they start,
    /// leave out, and how much they cover.
    fn bare(&self, index: usize, runs: &[Run]) -> (Vec<Stretch>, f64) {
        let mut gaps = Vec::new();
        let (mut at, mut covered) = (0.0, 0.0);
        let runs = runs.iter().map(|run| run.places);
        for [from, to] in runs.chain(std::iter::once([1.0; 2])) {
            if from > at {
                gaps.push(self.between(index, [at, from]));
                at = from;
            }
            if to > at {
                covered += self.length(&self.between(index, [at, to]));
                at = to;
            }
        }
        (gaps, covered)
    }

    /// The stretch between two fractions of the edge.
    fn between(&self, index: usize, places: [f64; 2]) -> Stretch {
        let [from, to] = places.map(|place| {
            if place >= 1.0 {
                self.range.1
            } else {
                (self.range.1 - self.range.0).mul_add(place, self.range.0)
            }
        });
        Stretch {
            edge: index,
            ends: places.map(|place| self.part_way(place)),
            range: (from, to),
        }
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

/// The cell of a grid of cubes this large that a point is in.
fn cell_of(point: Point3, size: f64) -> [i64; 3] {
    #[allow(clippy::cast_possible_truncation)]
    point.0.map(|x| (x / size).floor() as i64)
}

/// A cell and those it touches: what lies within a cell's size of a point in
/// it is in one of them.
fn cells_about([x, y, z]: [i64; 3]) -> impl Iterator<Item = [i64; 3]> {
    (0..27).map(move |offset| {
        [
            x.saturating_add(offset % 3 - 1),
            y.saturating_add(offset / 3 % 3 - 1),
            z.saturating_add(offset / 9 - 1),
        ]
    })
}

/// What of `tolerance` two edges next to each other in one boundary may be
/// apart ([`OWN`]), but no less than what points are told apart by at all.
fn own_share(tolerance: f64) -> f64 {
    (OWN * tolerance).max(tolerance.min(Tolerance::new().linear))
}

/// The edges to be matched by where they are.
struct Nearby {
    tree: Bvh,
    /// A box that holds what is within its tolerance of each, those left out
    /// that are not to be matched.
    boxes: Vec<Option<Aabb3>>,
    /// The least of their tolerances.
    least: f64,
}

/// A stretch of an edge along which another lies.
struct Run {
    /// Its ends, as fractions of the edge.
    places: [f64; 2],
    other: usize,
    same_way: bool,
}

struct Matcher<'a> {
    edges: &'a [FreeEdge<'a>],
    /// Which of them are no larger than their tolerance.
    small: Vec<bool>,
    /// Where each of them is.
    places: Vec<Place>,
    rounds: Vec<Round>,
    /// What [`Matcher::folds`] found, for each boundary.
    folded: Vec<DetLookupHashMap<[u32; 2], bool>>,
    work: usize,
    /// Those that lie on each other alone, with whether they run the same way.
    joined: Vec<([usize; 2], bool)>,
}

impl Matcher<'_> {
    fn spend(&mut self, work: usize) -> Option<()> {
        self.work = self.work.checked_sub(work)?;
        Some(())
    }

    /// The edges some stretch of which no other lies on, in the order given.
    /// `None` once out of work.
    fn open(&mut self, boundaries: &[Vec<(usize, bool)>]) -> Option<Vec<usize>> {
        for index in 0..self.edges.len() {
            let whole = self.edges[index].between(index, [0.0, 1.0]);
            let is_small = self.is_small(&whole)?;
            self.small.push(is_small);
        }
        let rows = self.arrange(boundaries);
        let links = self.links()?;
        let mut partners = self.nearest_first(&links);
        let links: Vec<Vec<usize>> = links
            .into_iter()
            .map(|links| links.into_iter().map(|(other, _)| other).collect())
            .collect();
        let mut spare = vec![false; self.edges.len()];
        // Those in which one is left alone.
        let mut unsettled = Vec::new();
        for group in groups(&links) {
            if !self.is_matched(group[0]) {
                continue;
            }
            pair_up(&group, &links, &spare, &mut partners, &mut |work| {
                self.spend(work)
            })?;
            if group.iter().any(|&index| partners[index].is_none()) {
                unsettled.push(group);
            }
        }
        if unsettled.is_empty() && rows.is_empty() {
            return Some(Vec::new());
        }
        let nearby = self.nearby();
        let mut beside = Vec::new();
        // Those along which one of these lies.
        let mut met = HashSet::new();
        let mut open = Vec::new();
        for group in unsettled {
            let inside: HashSet<usize> = group.iter().copied().collect();
            for &index in &group {
                let runs = self.runs(index, &inside, &nearby)?;
                spare[index] = self.closes_edge(index, &runs)?;
                met.extend(runs.iter().map(|run| run.other));
                if group.len() == 1 {
                    self.alone_beside(index, &runs, &mut beside)?;
                }
            }
            pair_up(&group, &links, &spare, &mut partners, &mut |work| {
                self.spend(work)
            })?;
            let alone = |&index: &usize| partners[index].is_none() && !spare[index];
            open.extend(group.into_iter().filter(alone));
        }
        // The whole edges that lie on each other are not alone there.
        self.joined
            .retain(|(pair, _)| !pair.iter().any(|index| met.contains(index)));
        beside.sort_unstable();
        beside.dedup();
        for &(one, other, same_way) in &beside {
            if one < other && beside.binary_search(&(other, one, same_way)).is_ok() {
                self.joined.push(([one, other], same_way));
            }
        }
        open.extend(self.stray(&rows, &nearby)?);
        open.sort_unstable();
        Some(open)
    }

    /// Whether an edge is there to be matched by itself.
    fn is_matched(&self, index: usize) -> bool {
        !self.small[index] && !self.edges[index].shared
    }

    /// How far apart two edges may be and lie on each other. `None` once out
    /// of work.
    fn reach(&mut self, a: usize, b: usize) -> Option<f64> {
        let most = self.edges[a].tolerance.max(self.edges[b].tolerance);
        Some(if self.are_sides(a, b)? {
            own_share(most)
        } else {
            most
        })
    }

    /// Whether one boundary goes along both of two edges the same way, given
    /// whether they run the same way themselves. Then its face is on the same
    /// side of both, and neither closes the other.
    fn go_together(&self, pair: [usize; 2], same_way: bool) -> bool {
        let [one, other] = pair.map(|index| self.places[index]);
        one.boundary == other.boundary && same_way == (one.forward == other.forward)
    }

    /// Whether two edges are on the two sides of a slot or of a corner: the
    /// way from the one to the other comes back along itself. Where it does so
    /// both ways round, all of the boundary is one narrow loop. That of a hole
    /// is a slot; otherwise it is the face that is so thin, and the two may as
    /// well be the sides of its seam. `None` once out of work.
    fn are_sides(&mut self, a: usize, b: usize) -> Option<bool> {
        let [one, other] = [a, b].map(|index| self.places[index]);
        if one.boundary != other.boundary {
            return Some(false);
        }
        let there = self.folds(one.boundary, [one.at, other.at])?;
        if there && self.edges[a].in_hole {
            return Some(true);
        }
        let back = self.folds(one.boundary, [other.at, one.at])?;
        Some(there != back)
    }

    /// Whether the way from the end of one edge of a boundary on to the start
    /// of another, given by their places, comes back along itself: gone along
    /// from both ends, it stays within the tolerance of its other side until
    /// the two meet. No edge larger than that is on it. `None` once out of
    /// work.
    fn folds(&mut self, boundary: usize, from: [usize; 2]) -> Option<bool> {
        if !self.rounds[boundary].is_small_between(from) {
            return Some(false);
        }
        let count = self.rounds[boundary].edges.len();
        let key = |on: [usize; 2]| Some([u32::try_from(on[0]).ok()?, u32::try_from(on[1]).ok()?]);
        if let Some(&known) = self.folded[boundary].get(&key(from)?) {
            return Some(known);
        }
        // Which two edges the ends have come to, each from those before it.
        let mut ways = vec![from];
        loop {
            self.spend(PAIR)?;
            let on = *ways.last()?;
            let onward = [(on[0] + 1) % count, (on[1] + count - 1) % count];
            let mut folds = Some(onward[0] == on[1]);
            for end in [0, 1] {
                if folds == Some(false) && self.goes_on(boundary, on, onward, end)? {
                    let mut ahead = on;
                    ahead[end] = onward[end];
                    folds = self.folded[boundary].get(&key(ahead)?).copied();
                    if folds.is_none() {
                        ways.push(ahead);
                    }
                }
            }
            if let Some(folds) = folds {
                self.spend(KEEPING)?;
                self.folded[boundary].insert(key(on)?, folds);
                ways.pop();
                if ways.is_empty() {
                    return Some(folds);
                }
            }
        }
    }

    /// Whether, with the ends of a way on two edges of a boundary, that `end`
    /// may go on to the next one: this starts within the tolerance of the edge
    /// the other end is on, or of the one it goes on to. `None` once out of
    /// work.
    fn goes_on(
        &mut self,
        boundary: usize,
        on: [usize; 2],
        onward: [usize; 2],
        end: usize,
    ) -> Option<bool> {
        let edges = self.edges;
        let round = &self.rounds[boundary];
        let corner = round.corners[[onward[0], on[1]][end]];
        let own = [on[end], onward[end]].map(|at| &edges[round.edges[at]]);
        for index in [on[1 - end], onward[1 - end]].map(|at| round.edges[at]) {
            let other = &edges[index];
            // A little more than edges may be apart that lie on each other, so
            // that those that only just do come back.
            let most = own[0].tolerance.max(own[1].tolerance).max(other.tolerance);
            let reach = (1.0 + 1e-9) * most + own[0].rounding + other.rounding;
            let off = if self.small[index] {
                Some(off_line(corner, other.ends))
            } else {
                self.work = self.work.checked_sub(other.locating())?;
                let foot = other.nearest(corner, other.range, reach);
                foot.map(|(_, off)| off)
            };
            if off.is_some_and(|off| off <= reach) {
                return Some(true);
            }
        }
        Some(false)
    }

    /// Give each edge its place in its boundary, and return the rows there
    /// are.
    fn arrange(&mut self, boundaries: &[Vec<(usize, bool)>]) -> Vec<Row> {
        let edges = self.edges;
        let mut rows = Vec::new();
        for (boundary, used) in boundaries.iter().enumerate() {
            let in_row = |&(edge, _): &(usize, bool)| self.small[edge] && !edges[edge].shared;
            // From where no row goes on from the last to the first.
            let start = used.iter().position(|used| !in_row(used));
            let mut turned = used.clone();
            turned.rotate_left(start.unwrap_or(0));
            let mut from = 0;
            for run in turned.chunk_by(|a, b| in_row(a) && in_row(b)) {
                let row = in_row(&run[0]).then_some(rows.len());
                for (at, &(edge, forward)) in (from..).zip(run) {
                    self.places[edge] = Place {
                        boundary,
                        at,
                        forward,
                        row,
                    };
                }
                if row.is_some() {
                    rows.push(Row {
                        edges: run.to_vec(),
                        whole: start.is_none(),
                    });
                }
                from += run.len();
            }
            let corner = |&(edge, forward): &(usize, bool)| edges[edge].ends[usize::from(!forward)];
            let mut large = vec![0];
            large.extend(turned.iter().scan(0, |count, &(edge, _)| {
                *count += usize::from(!self.small[edge]);
                Some(*count)
            }));
            self.rounds.push(Round {
                corners: turned.iter().map(corner).collect(),
                large,
                edges: turned.into_iter().map(|(edge, _)| edge).collect(),
            });
        }
        rows
    }

    /// The whole edges that lie on each of them, each with how far its ends
    /// are off. `None` once out of work.
    fn links(&mut self) -> Option<Vec<Vec<(usize, f64)>>> {
        // Two that lie on each other have the middle of their ends in common,
        // whichever way they run and whatever their parameters.
        let edges = self.edges;
        let middle = |index: usize| {
            let [start, end] = edges[index].ends;
            start + (end - start) * 0.5
        };
        let matched: Vec<usize> = (0..edges.len())
            .filter(|&index| self.is_matched(index))
            .collect();
        let cell = matched
            .iter()
            .map(|&index| edges[index].tolerance + edges[index].rounding)
            .fold(Tolerance::new().linear, f64::max);
        let mut cells: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
        for &index in &matched {
            let at = cell_of(middle(index), cell);
            cells.entry(at).or_default().push(index);
        }
        let mut links: Vec<Vec<(usize, f64)>> = vec![Vec::new(); edges.len()];
        let mut found = Vec::new();
        for &index in &matched {
            for near in cells_about(cell_of(middle(index), cell)) {
                for &other in cells.get(&near).into_iter().flatten() {
                    self.spend(PAIR)?;
                    if other <= index {
                        continue;
                    }
                    let [one, twin] =
                        [index, other].map(|index| edges[index].between(index, [0.0, 1.0]));
                    let Some(same_way) = self.compare(&one, &twin)? else {
                        continue;
                    };
                    if self.go_together([index, other], same_way) {
                        continue;
                    }
                    let [start, end] = twin.ends;
                    let ends = if same_way { [start, end] } else { [end, start] };
                    let off = |k: usize| (one.ends[k] - ends[k]).length();
                    let off = off(0).max(off(1));
                    found.push(([index, other], same_way));
                    links[index].push((other, off));
                    links[other].push((index, off));
                }
            }
        }
        for (pair, same_way) in found {
            // Where more than two meet, which of them belong together is not
            // known, and nothing is told from it.
            if pair.iter().all(|&index| links[index].len() == 1) {
                self.joined.push((pair, same_way));
            }
        }
        Some(links)
    }

    /// Pairs of the edges that lie on each other, those nearest to each other
    /// first.
    fn nearest_first(&self, links: &[Vec<(usize, f64)>]) -> Vec<Option<usize>> {
        let mut pairs: Vec<(f64, [usize; 2])> = links
            .iter()
            .enumerate()
            .flat_map(|(one, links)| links.iter().map(move |&(other, off)| (off, [one, other])))
            .filter(|(_, [one, other])| one < other)
            .collect();
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let mut partners = vec![None; self.edges.len()];
        for (_, [one, other]) in pairs {
            if partners[one].is_none() && partners[other].is_none() {
                partners[one] = Some(other);
                partners[other] = Some(one);
            }
        }
        partners
    }

    /// The edges to be matched by where they are, small ones too.
    fn nearby(&self) -> Nearby {
        let around = |edge: &FreeEdge| {
            let bounds = edge.bounds().filter(|_| !edge.shared)?;
            Some(bounds.expanded(edge.tolerance + edge.rounding))
        };
        let boxes: Vec<Option<Aabb3>> = self.edges.iter().map(around).collect();
        let held: Vec<(usize, Aabb3)> = boxes
            .iter()
            .enumerate()
            .filter_map(|(index, bounds)| Some((index, (*bounds)?)))
            .collect();
        let tolerances = self.edges.iter().map(|edge| edge.tolerance);
        Nearby {
            tree: Bvh::build(&held),
            boxes,
            least: tolerances.fold(f64::INFINITY, f64::min),
        }
    }

    /// The stretches of an edge along which others lie, by where they start.
    /// Those of its own group that lie along all of it are left out: they are
    /// there to be its pair. `None` once out of work.
    fn runs(&mut self, index: usize, group: &HashSet<usize>, nearby: &Nearby) -> Option<Vec<Run>> {
        let edges = self.edges;
        let edge = &edges[index];
        let mut near = Vec::new();
        if let Some(bounds) = &nearby.boxes[index] {
            nearby.tree.query_overlap_into(bounds, &mut near);
        }
        self.spend(near.len().saturating_mul(PAIR))?;
        let mut runs = Vec::new();
        for &other in near.iter().filter(|&&other| other != index) {
            let on = &edges[other];
            // Whether a point is where the other of the two may be.
            let holds = |of: usize, more: f64, point: Point3| {
                let at = Aabb3::try_from_points([point]).map(|at| at.expanded(more));
                let bounds = nearby.boxes[of];
                at.zip(bounds)
                    .is_some_and(|(at, bounds)| bounds.intersects(at))
            };
            let theirs = on.ends.map(|end| holds(index, on.tolerance, end));
            let own = edge.ends.map(|end| holds(other, edge.tolerance, end));
            // Where they start and cease to lie along each other, one ends.
            if theirs.iter().chain(&own).filter(|&&held| held).count() < 2 {
                continue;
            }
            let reach = self.reach(index, other)?;
            let mut places = Vec::with_capacity(4);
            for (end, _) in on.ends.into_iter().zip(theirs).filter(|&(_, held)| held) {
                self.spend(edge.locating())?;
                let foot = edge.nearest(end, edge.range, reach);
                if let Some((t, _)) = foot.filter(|&(_, off)| off <= reach) {
                    places.push((t - edge.range.0) / (edge.range.1 - edge.range.0));
                }
            }
            for ((end, held), place) in edge.ends.into_iter().zip(own).zip([0.0, 1.0]) {
                if held {
                    self.spend(on.locating())?;
                    let foot = on.nearest(end, on.range, reach);
                    if foot.is_some_and(|(_, off)| off <= reach) {
                        places.push(place);
                    }
                }
            }
            places.sort_by(f64::total_cmp);
            places.dedup();
            let first = runs.len();
            for ends in places.windows(2) {
                let places = [ends[0], ends[1]];
                let stretch = edge.between(index, places);
                if let Some(same_way) = self.lies_along(&stretch, other, reach)?
                    && !self.go_together([index, other], same_way)
                {
                    runs.push(Run {
                        places,
                        other,
                        same_way,
                    });
                }
            }
            if group.contains(&other) {
                let (gaps, _) = edge.bare(index, &runs[first..]);
                let bare: f64 = gaps.iter().map(|gap| edge.length(gap)).sum();
                if bare <= 0.5 * reach {
                    runs.truncate(first);
                }
            }
        }
        runs.sort_by(|a, b| {
            let [a_places, b_places] = [a, b].map(|run| run.places);
            let ends = a_places[0].total_cmp(&b_places[0]);
            ends.then(a_places[1].total_cmp(&b_places[1]))
                .then(a.other.cmp(&b.other))
        });
        Some(runs)
    }

    /// Whether an edge lies along a stretch of another from end to end, and if
    /// so whether it runs the same way. One that ends there and leads off may
    /// be within the tolerance of all of a short stretch, but does not go
    /// along it. The outer `None` means out of work.
    #[allow(clippy::option_option)]
    fn lies_along(&mut self, stretch: &Stretch, other: usize, reach: f64) -> Option<Option<bool>> {
        let edges = self.edges;
        let on = &edges[other];
        self.spend(on.locating().saturating_mul(2))?;
        let foot = |point: Point3| {
            let foot = on.nearest(point, on.range, reach);
            foot.filter(|&(_, off)| off <= reach).map(|(t, _)| t)
        };
        let [start, end] = stretch.ends;
        let (Some(first), Some(last)) = (foot(start), foot(end)) else {
            return Some(None);
        };
        // At the vertex of a closed curve either end of it may be meant, as
        // that of any other it is near may. That other leads the same way.
        let meant = |point: Point3, t: f64| {
            let ends = on.ends.into_iter().zip([on.range.0, on.range.1]);
            let ends = ends.filter(move |&(end, _)| apart(end - point, point) <= reach);
            std::iter::once(t).chain(ends.map(|(_, t)| t))
        };
        for from in meant(start, first) {
            for to in meant(end, last) {
                let beside = Stretch {
                    edge: other,
                    ends: [on.at(from), on.at(to)],
                    range: (from, to),
                };
                let way = beside.ends[1] - beside.ends[0];
                if leads_along(way, end - start) != Some(true) {
                    continue;
                }
                if on.length(&beside) >= 0.5 * edges[stretch.edge].length(stretch)
                    && self.follows(stretch, &beside, true, reach)?
                    && self.follows(&beside, stretch, true, reach)?
                {
                    return Some(Some((to > from) == (on.range.1 > on.range.0)));
                }
            }
        }
        Some(None)
    }

    /// Whether these runs close an edge: they leave out no stretch larger than
    /// the tolerance, nor together more of the edge than they cover. `None`
    /// once out of work.
    fn closes_edge(&mut self, index: usize, runs: &[Run]) -> Option<bool> {
        let edge = &self.edges[index];
        let (gaps, covered) = edge.bare(index, runs);
        for gap in &gaps {
            if !self.is_small(gap)? {
                return Some(false);
            }
        }
        let left_out: f64 = gaps.iter().map(|gap| edge.length(gap)).sum();
        Some(left_out <= (1.0 + 1e-9) * covered)
    }

    /// Add those edges that alone lie along a stretch of this one larger than
    /// the tolerance, each with whether it runs the same way. `None` once out
    /// of work.
    fn alone_beside(
        &mut self,
        index: usize,
        runs: &[Run],
        found: &mut Vec<(usize, usize, bool)>,
    ) -> Option<()> {
        let edge = &self.edges[index];
        // Where each starts and where it ends, and which are there between.
        let mut turns: Vec<(f64, usize)> = runs
            .iter()
            .enumerate()
            .flat_map(|(run, at)| at.places.map(|place| (place, run)))
            .collect();
        turns.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut there: BTreeSet<usize> = BTreeSet::new();
        let mut since = (0.0, None);
        for (place, run) in turns {
            if !there.remove(&run) {
                there.insert(run);
            }
            let only = there.first().copied().filter(|_| there.len() == 1);
            if only == since.1 {
                continue;
            }
            let (from, was) = std::mem::replace(&mut since, (place, only));
            if let Some(run) = was
                && place > from
                && !self.is_small(&edge.between(index, [from, place]))?
            {
                found.push((index, runs[run].other, runs[run].same_way));
            }
        }
        Some(())
    }

    /// Whether a stretch lies within its edge's tolerance of both its ends.
    /// `None` means out of work.
    fn is_small(&mut self, stretch: &Stretch) -> Option<bool> {
        let edges = self.edges;
        let edge = &edges[stretch.edge];
        let [start, end] = stretch.ends;
        let near = |point: Point3| {
            let off = |from: Point3| apart(point - from, from);
            off(start).max(off(end)) <= edge.tolerance
        };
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
        let reach = self.reach(a.edge, b.edge)?;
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
    /// runs on from its one end to the other or is all as near to its start as
    /// that leaves room for. A conic turns at its vertices, which are among
    /// its places.
    fn runs_along(&mut self, a: &Stretch, b: &Stretch, same_way: bool, reach: f64) -> Option<bool> {
        /// The share of the reach within which a part is a point: a turn that
        /// comes to just the reach is not halved for ever.
        const POINT: f64 = 1.0 / 1_048_576.0;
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
                let size = points.iter().map(|&point| apart(point - points[0], base));
                let size = size.fold(0.0, f64::max);
                if runs_on(&points) || size <= POINT * reach {
                    continue;
                }
                let place = |t: f64| (t - a.range.0) / (a.range.1 - a.range.0);
                if size <= reach {
                    let gap = self.gap(a, place(part.range.0), b, same_way, reach)?;
                    if gap + size <= reach {
                        continue;
                    }
                }
                let Some(middle) = part.middle() else {
                    return Some(false);
                };
                let gap = self.gap(a, place(middle), b, same_way, reach)?;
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
        match (near(0, 0) && near(1, 1), near(0, 1) && near(1, 0)) {
            (true, true) => return Some(leads_along(points[1] - points[0], twins[1] - twins[0])),
            (true, false) => return Some(Some(true)),
            (false, true) => return Some(Some(false)),
            (false, false) => {}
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

    /// The edges too small to match that leave a gap: those of a row that
    /// leads away from every other edge and does not come back the same way.
    /// `None` once out of work.
    fn stray(&mut self, rows: &[Row], nearby: &Nearby) -> Option<Vec<usize>> {
        let edges = self.edges;
        let mut stray = Vec::new();
        for row in rows {
            // Three points stand for an edge, which is no larger than what
            // they may be off.
            let mut found = Vec::with_capacity(row.edges.len());
            for &(index, _) in &row.edges {
                let points = [0.0, 0.5, 1.0].map(|part| edges[index].part_way(part));
                found.push(self.lying_on(index, &points, nearby)?);
            }
            if !found.iter().flatten().any(|&on| on == On::Nothing) {
                continue;
            }
            let stops = self.stops(row, &found, nearby)?;
            if row.whole && self.rooms(&stops)?.last() == Some(&0) {
                continue;
            }
            if row.whole && stops.iter().all(|stop| stop.on == On::Nothing) {
                if !self.closes_round(&stops)? {
                    stray.extend(row.edges.iter().map(|&(index, _)| index));
                }
                continue;
            }
            let mut gaping = vec![false; row.edges.len()];
            let mut next = 0;
            while let Some(first) = (next..stops.len()).find(|&stop| stops[stop].on == On::Nothing)
            {
                next = (first..stops.len())
                    .find(|&stop| stops[stop].on != On::Nothing)
                    .unwrap_or(stops.len());
                if !self.closes(&stops, first, next - 1)? {
                    for stop in &stops[first..next] {
                        gaping[stop.of] = true;
                    }
                }
            }
            let gaping = row.edges.iter().zip(gaping).filter(|(_, gaping)| *gaping);
            stray.extend(gaping.map(|(&(index, _), _)| index));
        }
        Some(stray)
    }

    /// What each of these points of a small edge lies on. Of its own row that
    /// is no edge the way to which comes back, nor the next one, which starts
    /// where this one ends. `None` once out of work.
    fn lying_on(&mut self, index: usize, points: &[Point3], nearby: &Nearby) -> Option<Vec<On>> {
        let edges = self.edges;
        let edge = &edges[index];
        let mut found = vec![On::Nothing; points.len()];
        let mut near = Vec::new();
        if let Some(bounds) = Aabb3::try_from_points(points.iter().copied()) {
            // What the larger tolerance of two adds to that in the other's box.
            let more = edge.tolerance - nearby.least + edge.rounding;
            nearby
                .tree
                .query_overlap_into(&bounds.expanded(more), &mut near);
        }
        self.spend(near.len())?;
        for &other in &near {
            let on = &edges[other];
            let in_row = self.places[index].row == self.places[other].row;
            if in_row {
                // Most are told without the way there.
                self.spend(PAIR)?;
                let apart = self.places[index].at.abs_diff(self.places[other].at);
                let count = self.rounds[self.places[index].boundary].edges.len();
                if apart <= 1 || apart + 1 == count || self.goes_together(index, other)? {
                    continue;
                }
                self.spend(on.locating().saturating_mul(points.len()))?;
                let most = edge.tolerance.max(on.tolerance);
                let near = |&point: &Point3| {
                    let foot = on.nearest(point, on.range, most);
                    foot.is_some_and(|(_, off)| off <= most)
                };
                if !points.iter().any(near) {
                    continue;
                }
            }
            let next = self.are_sides(index, other)?;
            if in_row && next || !in_row && !next && self.goes_together(index, other)? {
                continue;
            }
            self.spend(on.locating().saturating_mul(points.len()))?;
            let reach = self.reach(index, other)?;
            for (found, &point) in found.iter_mut().zip(points) {
                let lies = on
                    .nearest(point, on.range, reach)
                    .is_some_and(|(_, off)| off <= reach);
                if lies && *found != On::Another {
                    *found = if next { On::Next } else { On::Another };
                }
            }
            if found.iter().all(|&on| on == On::Another) {
                break;
            }
        }
        Some(found)
    }

    /// Whether a small edge and another of its boundary [go
    /// together](Self::go_together): it leads less across the other than along
    /// it. `None` once out of work.
    fn goes_together(&mut self, index: usize, other: usize) -> Option<bool> {
        if self.places[index].boundary != self.places[other].boundary {
            return Some(false);
        }
        let edges = self.edges;
        let ([start, end], on) = (edges[index].ends, &edges[other]);
        let (way, same_way) = if self.small[other] {
            let way = on.ends[1] - on.ends[0];
            (way, way.dot(end - start) > 0.0)
        } else {
            self.spend(on.locating().saturating_mul(2))?;
            let foot = |point| on.nearest(point, on.range, 0.0);
            let (Some((first, _)), Some((last, _))) = (foot(start), foot(end)) else {
                return Some(false);
            };
            let same_way = (last > first) == (on.range.1 > on.range.0);
            (on.at(last) - on.at(first), same_way)
        };
        let along = way.dot(end - start);
        let is_along = 4.0 * along * along > way.dot(way) * (end - start).dot(end - start);
        Some(is_along && self.go_together([index, other], same_way))
    }

    /// The way along a row, by points so close that its two sides can be told
    /// from each other; that round a whole boundary from one that lies on
    /// something, where any does, and back to it. `None` once out of work.
    fn stops(&mut self, row: &Row, found: &[Vec<On>], nearby: &Nearby) -> Option<Vec<Stop>> {
        let edges = self.edges;
        let mut stops: Vec<Stop> = Vec::new();
        for (of, &(index, forward)) in row.edges.iter().enumerate() {
            let edge = &edges[index];
            let step = 0.5 * own_share(edge.tolerance);
            let [start, middle, end] = [0.0, 0.5, 1.0].map(|part| edge.part_way(part));
            let length = (middle - start).length() + (end - middle).length();
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let count = (length / step).ceil().clamp(1.0, 4.0 / OWN) as u32;
            let points: Vec<Point3> = (0..=count)
                .map(|k| if forward { k } else { count - k })
                .map(|k| edge.part_way(f64::from(k) / f64::from(count)))
                .collect();
            self.spend(edge.evaluating().saturating_mul(points.len()))?;
            let on = if !found[of].contains(&On::Nothing) {
                vec![On::Another; points.len()]
            } else if count <= 2 {
                // These are of the three points already looked at.
                let mut on = found[of].clone();
                if count == 1 {
                    on.remove(1);
                }
                if !forward {
                    on.reverse();
                }
                on
            } else {
                self.lying_on(index, &points, nearby)?
            };
            // A corner is one of each of its edges, which may find it to lie on
            // different ones.
            let tolerance = edge.tolerance;
            let made = points.into_iter().zip(on);
            stops.extend(made.map(|(at, on)| Stop {
                at,
                tolerance,
                of,
                on,
            }));
        }
        // One that lies on something goes on from there and back to it.
        let first = stops.iter().position(|stop| stop.on != On::Nothing);
        if let Some(first) = first.filter(|_| row.whole) {
            stops.rotate_left(first);
            stops.push(stops[0]);
        }
        Some(stops)
    }

    /// Whether the way from stop `first` to stop `last`, none of which lies on
    /// anything, leaves no gap. Next to no other edge that it leaves, it may
    /// be as large as the tolerance. Otherwise it must come back the way it
    /// went ([`Self::closed_ways`]). `None` once out of work.
    fn closes(&mut self, stops: &[Stop], first: usize, last: usize) -> Option<bool> {
        let before = first.checked_sub(1).map(|before| &stops[before]);
        let bounds = [before, stops.get(last + 1)];
        let away = |stop: &&Stop| stop.on == On::Another;
        if bounds.iter().flatten().any(away) {
            if bounds.iter().any(Option::is_none) {
                return Some(false);
            }
        } else if self.rooms(&stops[first..=last])?.last() == Some(&0) {
            return Some(true);
        }
        // From where it leaves to where it comes back.
        let way = &stops[first.saturating_sub(1)..stops.len().min(last + 2)];
        let near = self.near_each(way)?;
        let closed = self.closed_ways(way, &near)?;
        Some(closed.last().is_some_and(|from| from.last() == Some(&0)))
    }

    /// Whether a boundary that lies on nothing leaves no gap, from whichever
    /// of its stops. `None` once out of work.
    fn closes_round(&mut self, stops: &[Stop]) -> Option<bool> {
        let near = self.near_each(stops)?;
        let closed = self.closed_ways(&[stops, stops].concat(), &near)?;
        let round = closed[stops.len()..].iter().zip(0..);
        Some(round.into_iter().any(|(from, start)| from.contains(&start)))
    }

    /// For each stop itself and those no further from it than the two sides of
    /// a slit may be apart. `None` once out of work.
    fn near_each(&mut self, stops: &[Stop]) -> Option<Vec<Vec<usize>>> {
        let size = stops
            .iter()
            .map(|stop| own_share(stop.tolerance) + rounding(stop.at))
            .fold(0.0, f64::max);
        let mut cells: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
        let mut near: Vec<Vec<usize>> = Vec::with_capacity(stops.len());
        for (j, b) in stops.iter().enumerate() {
            let cell = cell_of(b.at, size);
            let about = cells_about(cell).filter_map(|cell| cells.get(&cell));
            let mut found: Vec<usize> = about.flatten().copied().collect();
            self.spend(found.len().saturating_add(1).saturating_mul(PAIR))?;
            found.retain(|&i| {
                let a = &stops[i];
                a.off(b) <= own_share(a.tolerance.max(b.tolerance))
            });
            for &i in &found {
                near[i].push(j);
            }
            found.push(j);
            near.push(found);
            cells.entry(cell).or_default().push(j);
        }
        Some(near)
    }

    /// For each stop of a way those before it, the last first, from which it
    /// comes back the way it went: lines between its own stops
    /// [`near`](Self::near_each) each other cut all it goes round into
    /// triangles and into parts no larger than the tolerance. A way that goes
    /// round again does so past as many stops as those are given for. `None`
    /// once out of work.
    fn closed_ways(&mut self, way: &[Stop], near: &[Vec<usize>]) -> Option<Vec<Vec<usize>>> {
        let mut closed: Vec<Vec<usize>> = Vec::with_capacity(way.len());
        let rooms = self.rooms(way)?;
        let has = |from: &[usize], stop: usize| from.binary_search_by(|at| stop.cmp(at)).is_ok();
        for j in 0..way.len() {
            let round = j - j % near.len();
            let before = |&stop: &usize| {
                let at = round + stop;
                if at < j {
                    Some(at)
                } else {
                    at.checked_sub(near.len())
                }
            };
            let mut near: Vec<usize> = near[j - round].iter().filter_map(before).collect();
            self.spend(near.len())?;
            near.retain(|&i| i + 1 < j);
            near.sort_unstable_by(|a, b| b.cmp(a));
            // One leg goes round nothing.
            let mut found: Vec<usize> = j.checked_sub(1).into_iter().collect();
            for i in near {
                self.spend(found.len())?;
                if i >= rooms[j] || found.iter().any(|&k| has(&closed[k], i)) {
                    found.push(i);
                }
            }
            closed.push(found);
        }
        Some(closed)
    }

    /// For each stop of a way the first from which on no two up to it are
    /// further apart than the tolerance. `None` once out of work.
    fn rooms(&mut self, way: &[Stop]) -> Option<Vec<usize>> {
        let mut first = 0;
        let mut rooms = Vec::with_capacity(way.len());
        for (j, stop) in way.iter().enumerate() {
            self.spend(j - first)?;
            let is_far = |other: &Stop| stop.off(other) > stop.tolerance.max(other.tolerance);
            if let Some(far) = way[first..j].iter().rposition(is_far) {
                first += far + 1;
            }
            rooms.push(first);
        }
        Some(rooms)
    }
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

    fn used(edge: EdgeId) -> Used {
        Used {
            edge,
            forward: true,
            shared: false,
            in_hole: false,
        }
    }

    /// Lines from each point to the next, that bound another face too.
    fn shared(topo: &mut Topology, points: &[[f64; 3]]) -> Boundary {
        let ends = points.windows(2).map(|ends| [ends[0], ends[1]]);
        let edges = lines(topo, ends).into_iter().map(used);
        edges
            .map(|used| Used {
                shared: true,
                ..used
            })
            .collect()
    }

    /// The edges, each on a face of its own, which has it back again with
    /// another.
    fn apiece(free: &[EdgeId]) -> Vec<Boundary> {
        let back = |edge| Used {
            edge,
            forward: false,
            shared: true,
            in_hole: false,
        };
        free.iter()
            .map(|&edge| vec![used(edge), back(edge)])
            .collect()
    }

    /// The arc between two fractions of a turn that begins at `start`.
    fn arc(topo: &mut Topology, radius: f64, start: f64, part: (f64, f64)) -> EdgeId {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let circle = Circle3D::new(origin, Vec3::new(0.0, 0.0, 1.0), radius).unwrap();
        let from = std::f64::consts::TAU.mul_add(part.0, start);
        // No more than a turn, also as rounded.
        let turn = std::f64::consts::TAU * (part.1 - part.0) * (1.0 - 1e-15);
        let ends =
            [from, from + turn].map(|t| topo.add_vertex(Vertex::new(circle.evaluate(t), 1e-7)));
        let mut edge = Edge::new(ends[0], ends[1], EdgeCurve::Circle(circle));
        edge.set_trim(Some((from, from + turn)));
        topo.add_edge(edge)
    }

    /// Lines from corner to corner, and from the last back to the first.
    fn round(topo: &mut Topology, corners: &[[f64; 3]]) -> Boundary {
        let next = corners.iter().cycle().skip(1);
        let sides = corners.iter().zip(next).map(|(&from, &to)| [from, to]);
        let edges = lines(topo, sides);
        edges.into_iter().map(used).collect()
    }

    /// The same as the boundary of a hole.
    fn hole(boundary: &[Used]) -> Boundary {
        let in_hole = |&used: &Used| Used {
            in_hole: true,
            ..used
        };
        boundary.iter().map(in_hole).collect()
    }

    /// The same gone round the other way.
    fn turned(boundary: &[Used]) -> Boundary {
        let turned = |&used: &Used| Used {
            forward: !used.forward,
            ..used
        };
        boundary.iter().rev().map(turned).collect()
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
        // Out by `0.75 a^2 / (b + 2 a)`, farthest at `a / (b + 2 a)` of its
        // span: at a place looked at, before the first, and before the first
        // of the dense ones.
        for (a, b, end, open) in [
            (2.0, 113.0, 150.0, true),
            (2.0, 1000.0, 1500.0, true),
            (200.0, 1e6, 1.5e6, true),
            (0.05, 1000.0, 1500.0, false),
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
        // Just within the tolerance and just past it.
        let least = |a: f64| {
            let at = |k: u32| {
                let t = f64::from(k) * 5e-8;
                let s = 1.0 - t;
                (3.0 * s * t).mul_add(t * 113.0 - s * a, 150.0 * t * t * t)
            };
            (0..100_000).map(at).fold(0.0, f64::min)
        };
        for part in [0.5, 0.95, 0.999, 1.001, 1.0138, 1.05, 1.3] {
            let (mut low, mut high) = (0.0, 2.0);
            for _ in 0..40 {
                let a = 0.5 * (low + high);
                if least(a) < -1e-3 * part {
                    high = a;
                } else {
                    low = a;
                }
            }
            let mut topo = Topology::new();
            let line = lines(&mut topo, std::iter::once([[0.0; 3], [150.0, 0.0, 0.0]]))[0];
            let poles = [0.0, -low, 113.0, 150.0].map(|x| Point3::new(x, 0.0, 0.0));
            let turning = spline(&mut topo, 3, poles.to_vec());
            let expected = if part > 1.0 { (2, 0) } else { (0, 1) };
            assert_eq!(matched(&topo, &[line, turning], 1e-3), expected, "{part}");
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

    /// Edges that lie on each other are told as belonging together, and which
    /// way they run, but not where a third lies on them too.
    #[test]
    fn edges_that_lie_on_parts_of_each_other_belong_together() {
        let at = |x: f64, y: f64| [x, y, 0.0];
        let mut topo = Topology::new();
        let free = lines(
            &mut topo,
            [
                [at(0.0, 0.0), at(10.0, 0.0)],
                [at(5.0, 0.0), at(0.0, 0.0)],
                [at(5.0, 0.0), at(10.0, 0.0)],
                // Another two on the first half.
                [at(0.0, 5e-4), at(5.0, 5e-4)],
                [at(5.0, 5e-4), at(0.0, 5e-4)],
                // One that lies on the start of them alone.
                [at(0.0, 9e-4), at(1.0, 9e-4)],
                // Two that lie each on a part of the first and of one more.
                [at(0.0, 0.0), at(3.0, 0.0)],
                [at(9.0, 0.0), at(6.0, 0.0)],
            ]
            .into_iter(),
        );
        let joined = |edges: &[EdgeId]| {
            let found = match_free_edges(&topo, &apiece(edges), 1e-3);
            let joined = found.unwrap().unwrap().joined.into_iter();
            let place = |edge: EdgeId| free.iter().position(|&other| other == edge).unwrap();
            let mut joined: Vec<([usize; 2], bool)> = joined
                .map(|pair| {
                    let mut edges = pair.edges.map(place);
                    edges.sort_unstable();
                    (edges, pair.same_way)
                })
                .collect();
            joined.sort_unstable();
            joined
        };
        assert_eq!(joined(&free[..3]), [([0, 1], false), ([0, 2], true)]);
        assert_eq!(joined(&free[..4]), [([0, 2], true)]);
        assert_eq!(joined(&free[3..5]), [([3, 4], false)]);
        assert_eq!(joined(&free[3..6]), []);
        let [first, second, third, .., fourth, fifth] = free[..] else {
            unreachable!()
        };
        for edges in [
            [first, second, third, fourth, fifth],
            [fifth, fourth, third, second, first],
        ] {
            let found = joined(&edges);
            assert_eq!(found, [([0, 1], false), ([0, 2], true)]);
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

    /// The square under one from (0, 0) to (10, 0), its side there left for
    /// `way` between the two, and the same from the other side without it.
    fn seam_with(topo: &mut Topology, way: &[[f64; 3]]) -> Vec<Boundary> {
        let ends = [[0.0; 3], [10.0, 0.0, 0.0]];
        let mut corners = vec![ends[0]];
        corners.extend(way);
        corners.push(ends[1]);
        let side = corners.windows(2).map(|ends| [ends[0], ends[1]]);
        let mut under: Boundary = lines(topo, side).into_iter().map(used).collect();
        let others = [ends[1], [10.0, -10.0, 0.0], [0.0, -10.0, 0.0], ends[0]];
        under.extend(shared(topo, &others));
        let over = lines(topo, std::iter::once([ends[1], ends[0]]));
        vec![under, apiece(&over).remove(0)]
    }

    /// How many of the edges that bound the first of `boundaries` are open,
    /// and how many others.
    fn open_in_first(topo: &Topology, boundaries: &[Boundary]) -> (usize, usize) {
        let found = match_free_edges(topo, boundaries, 1e-3).unwrap().unwrap();
        let first: Vec<EdgeId> = boundaries[0].iter().map(|used| used.edge).collect();
        let (inside, others): (Vec<EdgeId>, Vec<EdgeId>) =
            found.open.iter().partition(|edge| first.contains(edge));
        (inside.len(), others.len())
    }

    /// The points from one to the next of `corners`, no more than `steps` of
    /// that leg apart, the last left out.
    fn in_steps(corners: &[[f64; 3]], steps: &[f64]) -> Vec<[f64; 3]> {
        let legs = corners.windows(2).zip(steps);
        legs.flat_map(|(ends, step)| {
            let size = (0..3).map(|k| (ends[1][k] - ends[0][k]).abs());
            let size = size.fold(0.0, f64::max);
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let count = (size / step).ceil().max(1.0) as u32;
            (0..count).map(move |k| {
                let part = f64::from(k) / f64::from(count);
                std::array::from_fn(|k| (ends[1][k] - ends[0][k]).mul_add(part, ends[0][k]))
            })
        })
        .collect()
    }

    /// A slot in the side of a face that goes deeper than the tolerance is
    /// open however narrow it is and however its sides are cut: they lie on
    /// each other, but no other face fills it. Only a slit, whose sides are in
    /// one place, is none. That another face has the bottom of it too makes no
    /// difference where that is no larger than the tolerance.
    #[test]
    fn a_slot_deeper_than_the_tolerance_is_open_however_its_sides_are_cut() {
        let at = |x: f64, y: f64| [x, y, 0.0];
        for (width, depth, open) in [
            (5e-4, 3e-3, true),
            (5e-4, 1.05e-3, true),
            (2e-4, 0.05, true),
            (9.8e-4, 3e-3, true),
            (1.1e-3, 3e-3, true),
            (3e-3, 3e-3, true),
            (5e-4, 9e-4, false),
            (3e-3, 9e-4, false),
            (0.0, 3e-3, false),
            (5e-5, 3e-3, false),
            (5e-5, 0.05, false),
        ] {
            for step in [1.0, 9e-4, 5e-4, 3.1e-4, 2e-5] {
                for other in [step, 0.77 * step, 1.0] {
                    let corners = [
                        at(5.0, 0.0),
                        at(5.0, -depth),
                        at(5.0 + width, -depth),
                        at(5.0 + width, 0.0),
                    ];
                    let mut way = in_steps(&corners, &[step, step, other]);
                    way.push(corners[3]);
                    for turned in [false, true] {
                        let mut topo = Topology::new();
                        let mut way = way.clone();
                        if turned {
                            way.reverse();
                            for corner in &mut way {
                                corner[0] = 10.0 - corner[0];
                            }
                        }
                        let mut seam = seam_with(&mut topo, &way);
                        // Also the side in one step beside one in many.
                        let whole = if turned { 1 } else { way.len() - 1 };
                        let whole = (other >= 1.0 && depth > 1e-3).then_some(seam[0][whole].edge);
                        for shared_bottom in [false, width < 1e-3] {
                            if shared_bottom {
                                for used in &mut seam[0] {
                                    let edge = topo.edge(used.edge).unwrap();
                                    let ends = [edge.start(), edge.end()];
                                    let low = |end| topo.vertex(end).unwrap().point().y();
                                    used.shared |=
                                        ends.map(low).iter().all(|y| (y + depth).abs() < 1e-12);
                                }
                            }
                            let case = format!("{width} x {depth} in {step} and {other}");
                            if let Some(whole) = whole {
                                let found = match_free_edges(&topo, &seam, 1e-3);
                                let found = found.unwrap().unwrap();
                                assert_eq!(found.open.contains(&whole), open, "{case}");
                            }
                            let (sides, across) = open_in_first(&topo, &seam);
                            assert_eq!(sides > 0, open, "{case}");
                            assert_eq!(across, usize::from(open && width > 1e-3), "{case}");
                        }
                    }
                }
            }
        }
    }

    /// Nor does it matter that other faces have some of the steps in its sides:
    /// the way from the one to the other comes back along itself all the same.
    #[test]
    fn a_slot_is_open_also_where_its_sides_are_partly_shared() {
        let at = |x: f64, y: f64| [x, y, 0.0];
        for (width, open) in [(9e-4, true), (5e-4, true), (5e-5, false)] {
            for (step, other) in [(5e-4_f64, 5e-4), (9e-4, 9e-4), (3e-4, 8e-4), (9e-4, 2e-4)] {
                if !open && (step - other).abs() > 1e-6 {
                    // Then not all lie opposite one that is not shared.
                    continue;
                }
                for every in [2, 3] {
                    let depth = 0.02;
                    let corners = [
                        at(5.0, 0.0),
                        at(5.0, -depth),
                        at(5.0 + width, -depth),
                        at(5.0 + width, 0.0),
                    ];
                    let mut way = in_steps(&corners, &[step, 1.0, other]);
                    way.push(corners[3]);
                    let mut topo = Topology::new();
                    let mut seam = seam_with(&mut topo, &way);
                    // As far down on the one side as on the other.
                    for (step, used) in seam[0][1..way.len()].iter_mut().enumerate() {
                        used.shared |= step.min(way.len() - 2 - step) % every == 0;
                    }
                    let (sides, _) = open_in_first(&topo, &seam);
                    assert_eq!(sides > 0, open, "{width} in {step} and {other}, {every}");
                }
            }
        }
    }

    /// A face whose edges are all small is followed round from wherever its
    /// boundary starts, and whichever way each of them runs.
    #[test]
    fn a_face_of_small_edges_is_read_alike_from_wherever_it_starts() {
        let at = |x: f64, y: f64| [x, y, 0.0];
        for (width, open) in [(0.0, false), (5e-5, false), (5e-4, true)] {
            let corners = [
                at(0.0, 0.0),
                at(4e-3, 0.0),
                at(4e-3, 4e-3),
                at(4e-3 + width, 4e-3),
                at(4e-3 + width, 0.0),
                at(1e-2, 0.0),
                at(1e-2, 1e-2),
                at(0.0, 1e-2),
                at(0.0, 0.0),
            ];
            let points = in_steps(&corners, &[9e-4; 8]);
            for start in 0..points.len() {
                let mut topo = Topology::new();
                let mut points = points.clone();
                points.rotate_left(start);
                let ends = points.iter().zip(points.iter().cycle().skip(1));
                // Every other one runs against the boundary.
                let ends = ends.zip([false, true].into_iter().cycle());
                let ends =
                    ends.map(|((&from, &to), turned)| if turned { [to, from] } else { [from, to] });
                let edges = lines(&mut topo, ends).into_iter();
                let along = [true, false].into_iter().cycle();
                let along = edges.zip(along).map(|(edge, forward)| Used {
                    forward,
                    ..used(edge)
                });
                let mut faces: Vec<Boundary> = vec![along.collect()];
                let outside = [corners[0], corners[7], corners[6], corners[5], corners[0]];
                let outside = lines(&mut topo, outside.windows(2).map(|side| [side[0], side[1]]));
                faces.extend(apiece(&outside));
                let (found, _) = open_in_first(&topo, &faces);
                assert_eq!(found > 0, open, "{width} from {start}");
            }
        }
    }

    /// A hole that no other face fills is a gap unless its two sides are in
    /// one place, also where these fork or go round a small room.
    #[test]
    fn a_hole_is_open_unless_it_is_a_slit() {
        let ring = |x: f64, y: f64, turned: f64| -> Vec<[f64; 3]> {
            (0..100)
                .map(|k| {
                    let turn = std::f64::consts::TAU * (f64::from(k) + turned) / 100.0;
                    [x * turn.cos(), y * turn.sin(), 0.0]
                })
                .collect()
        };
        for (x, y, open) in [
            (0.01, 0.01, true),
            (0.01, 2e-4, true),
            (0.01, 2e-5, false),
            (4e-4, 4e-4, false),
        ] {
            let mut topo = Topology::new();
            let hole = hole(&round(&mut topo, &ring(x, y, 0.0)));
            let found = open_in_first(&topo, std::slice::from_ref(&hole));
            assert_eq!(found, if open { (100, 0) } else { (0, 0) }, "{x} {y}");
            for turned in [0.0, 0.4] {
                let plug = round(&mut topo, &ring(x, y, turned));
                let found = open_in_first(&topo, &[hole.clone(), plug]);
                assert_eq!(found, (0, 0), "{turned}");
            }
        }
        // A slit that parts in two, and one with a room at its end.
        let at = |x: f64, y: f64| [x, y, 0.0];
        for (arm, width, open) in [
            (4e-3, 5e-5, false),
            (4e-3, 5e-4, true),
            (2e-4, 5e-4, false),
            (4e-4, 3e-3, true),
        ] {
            let corners = [
                at(0.0, 0.0),
                at(5e-5, 0.0),
                at(5e-5, 0.02),
                at(5e-5 + arm, 0.02),
                at(5e-5 + arm, 0.02 + width),
                at(-arm, 0.02 + width),
                at(-arm, 0.02),
                at(0.0, 0.02),
                at(0.0, 0.0),
            ];
            for step in [3e-4, 9e-4] {
                let mut topo = Topology::new();
                let hole = hole(&round(&mut topo, &in_steps(&corners, &[step; 8])));
                let (found, _) = open_in_first(&topo, &[hole]);
                assert_eq!(found > 0, open, "{arm} x {width} in {step}");
            }
        }
    }

    /// Edges each within the tolerance may lead as far away as they like, and
    /// leave a gap as large. A row that turns to and fro on its way leaves
    /// the same one: it does not come back.
    #[test]
    fn a_row_of_small_edges_is_open_where_it_strays() {
        for wide in [0.0, 5e-5, 5e-4] {
            // Round three sides of a square of 0.1.
            let way: Vec<[f64; 3]> = (0..=400_u32)
                .map(|k| {
                    let along = f64::from(k) * 7.5e-4;
                    let side = if k % 2 == 0 { 0.0 } else { wide };
                    if along < 0.1 {
                        [5.0 + side, -along, 0.0]
                    } else if along < 0.2 {
                        [4.9 + along, -0.1 - side, 0.0]
                    } else {
                        [5.1 + side, along - 0.3, 0.0]
                    }
                })
                .collect();
            let mut topo = Topology::new();
            let seam = seam_with(&mut topo, &way);
            let (found, _) = open_in_first(&topo, &seam);
            assert!((390..=400).contains(&found), "{wide}: {found}");
        }
    }

    /// The two sides of a face's own seam close it, however each is cut. With
    /// a rim between them they are held to each other as any two edges are,
    /// and where they meet, as at the apex of a cone, more closely.
    #[test]
    fn a_face_closes_on_its_own_seam_however_its_sides_are_cut() {
        let side = |count: u32, off: f64| -> Vec<[f64; 3]> {
            (0..=count)
                .map(|k| [off, 0.03 * f64::from(k) / f64::from(count), 0.0])
                .collect()
        };
        for (up, down) in [(50, 50), (50, 37), (31, 300), (50, 1), (1, 1), (3, 2)] {
            for (off, open, open_at_apex) in [
                (0.0, false, false),
                (5e-5, false, false),
                (5e-4, false, true),
                (2e-3, true, true),
            ] {
                let mut topo = Topology::new();
                // Rims out to one side and back.
                let rim = |y: f64| [[0.0, y, 0.0], [1.0, y, 0.0], [off, y, 0.0]];
                let rims = [0.0, 0.03].map(|y| shared(&mut topo, &rim(y)));
                let mut steps = |from: Vec<[f64; 3]>| -> Boundary {
                    let ends = from.windows(2).map(|ends| [ends[0], ends[1]]);
                    lines(&mut topo, ends).into_iter().map(used).collect()
                };
                let there = steps(side(up, 0.0));
                // Stated upwards and used downwards.
                let back = steps(side(down, off)).into_iter().rev();
                let back = back.map(|used| Used {
                    forward: false,
                    ..used
                });
                let mut between_rims = there.clone();
                between_rims.extend(&rims[1]);
                between_rims.extend(back.clone());
                between_rims.extend(rims[0].iter().rev());
                let (found, _) = open_in_first(&topo, &[between_rims]);
                assert_eq!(found > 0, open, "{up} {down} {off}");
                let to_apex = there.into_iter().chain(back).chain(rims[0].clone());
                let to_apex = to_apex.collect();
                let (found, _) = open_in_first(&topo, &[to_apex]);
                assert_eq!(found > 0, open_at_apex, "{up} {down} {off}");
            }
        }
        // An edge that is but a point.
        let mut topo = Topology::new();
        let point = lines(&mut topo, std::iter::once([[3.0, 0.0, 0.0]; 2]));
        let found = open_in_first(&topo, &[vec![used(point[0])]]);
        assert_eq!(found, (0, 0));
    }

    /// A rim is as much of one in short edges as in long ones, whether they
    /// bound the caps as well or lie on edges that do.
    #[test]
    fn a_rim_in_short_edges_parts_the_sides_of_a_seam() {
        for (radius, count) in [
            (0.01_f64, 2_u32),
            (0.01, 80),
            (5.0, 40_000),
            // The whole wall is no thicker than the tolerance.
            (3e-4, 2),
            (3e-4, 9),
        ] {
            for (off, open) in [(5e-4, false), (1.5e-3, true)] {
                if off > 2.0 * radius {
                    continue;
                }
                let mut topo = Topology::new();
                let mut rim = |z: f64| -> Vec<[f64; 3]> {
                    let start = (0.5 * off / radius).asin();
                    (0..=count)
                        .map(|k| {
                            let part = f64::from(k) / f64::from(count);
                            let turn = (std::f64::consts::TAU - 2.0 * start).mul_add(part, start);
                            [radius * turn.sin(), radius * turn.cos(), z]
                        })
                        .collect()
                };
                let [low, high] = [0.0, 10.0].map(&mut rim);
                let wall: Vec<[f64; 3]> = low.iter().chain(high.iter().rev()).copied().collect();
                let wall = round(&mut topo, &wall);
                let sides = [wall.len() / 2 - 1, wall.len() - 1];
                let caps = [&low, &high].map(|rim| round(&mut topo, rim));
                let mut shared = wall.clone();
                for (at, used) in shared.iter_mut().enumerate() {
                    used.shared = !sides.contains(&at);
                }
                for faces in [[vec![wall.clone()], caps.to_vec()].concat(), vec![shared]] {
                    let found = match_free_edges(&topo, &faces, 1e-3).unwrap().unwrap();
                    for side in sides {
                        let is_open = found.open.contains(&wall[side].edge);
                        assert_eq!(is_open, open, "{radius} in {count} with {off}");
                    }
                }
            }
        }
    }

    /// Edges closer together than the tolerance go in pairs in whatever order
    /// they come: thin layers whose edges are each there twice, a row of
    /// single ones, and three round one, of which one pair is all there is.
    /// Where one is to spare among layers, it is the one that is there once.
    /// The two nearest to each other are not always a pair.
    #[test]
    fn edges_go_in_pairs_in_whatever_order_they_come() {
        fn each_order(order: &mut Vec<usize>, from: usize, check: &mut impl FnMut(&[usize])) {
            if from == order.len() {
                check(order);
            }
            for other in from..order.len() {
                order.swap(from, other);
                each_order(order, from + 1, check);
                order.swap(from, other);
            }
        }
        let layers = [0.0, 0.0, 7.5e-4, 7.5e-4, 1.5e-3, 1.5e-3].map(|y| [y, 0.0]);
        let lacking = [0.0, 0.0, 7.5e-4, 1.5e-3, 1.5e-3].map(|y| [y, 0.0]);
        let single = [0.0, 9e-4, 1.5e-3, 2.4e-3].map(|y| [y, 0.0]);
        let odd = [0.0, 9e-4, 1.5e-3].map(|y| [y, 0.0]);
        let longer = [0.0, 7.5e-4, 1.5e-3, 2.25e-3, 3e-3].map(|y| [y, 0.0]);
        let about = [[0.0, 0.0], [9e-4, 0.0], [-5e-4, 8e-4], [-5e-4, -8e-4]];
        let cases: [(&[[f64; 2]], usize); 6] = [
            (&layers, 0),
            (&lacking, 1),
            (&single, 0),
            (&odd, 1),
            (&longer, 1),
            (&about, 2),
        ];
        for (at, open) in cases {
            let mut topo = Topology::new();
            let ends = at.iter().map(|&[y, z]| [[0.0, y, z], [10.0, y, z]]);
            let free = lines(&mut topo, ends);
            // The last of them also as two that end somewhere along it: which
            // one is left over at first must not matter to them.
            let [y, z] = at[at.len() - 1];
            let halves = [[[0.0, y, z], [4.0, y, z]], [[4.0, y, z], [10.0, y, z]]];
            let halves = lines(&mut topo, halves.into_iter());
            let mut order: Vec<usize> = (0..free.len()).collect();
            each_order(&mut order, 0, &mut |order| {
                let mut edges: Vec<EdgeId> = order.iter().map(|&k| free[k]).collect();
                let found = match_free_edges(&topo, &apiece(&edges), 1e-3);
                let found = found.unwrap().unwrap().open;
                assert_eq!(found.len(), open, "{at:?} {order:?}");
                if at == lacking {
                    assert_eq!(found, [free[2]], "{order:?}");
                }
                if open == 1 {
                    edges.extend(&halves);
                    let found = match_free_edges(&topo, &apiece(&edges), 1e-3);
                    assert_eq!(found.unwrap().unwrap().open, [], "{at:?} {order:?}");
                }
            });
        }
    }

    /// Edges that bound another face too close nothing and leave nothing open:
    /// a small one between two others parts them, and its corners cut none.
    #[test]
    fn a_small_shared_edge_is_neither_open_nor_cuts_others() {
        let at = |x: f64, y: f64| [x, y, 0.0];
        let mut topo = Topology::new();
        // Its two neighbours alone are within the tolerance, all three not.
        let way = [0.0, 9e-4, 1.8e-3, 2.7e-3].map(|x| at(x, 9e-4));
        let mut face = round(
            &mut topo,
            &[&way[..], &[at(2.7e-3, 5.0), at(0.0, 5.0)]].concat(),
        );
        for (index, used) in face.iter_mut().enumerate() {
            used.shared = ![0, 2].contains(&index);
        }
        assert_eq!(open_in_first(&topo, std::slice::from_ref(&face)), (0, 0));
        // One side in one, the other in two, on the far side of it.
        let free = lines(
            &mut topo,
            [
                [at(-5.0, 0.0), at(5.0, 0.0)],
                [at(5.0, -4e-4), at(2.0, -4e-4)],
                [at(2.0, -4e-4), at(-5.0, -4e-4)],
            ]
            .into_iter(),
        );
        for used in &mut face {
            used.shared = true;
        }
        face[4].shared = false;
        let faces = [vec![face], apiece(&free)].concat();
        let (_, others) = open_in_first(&topo, &faces);
        assert_eq!(others, 0);
    }

    /// Only the edges that go round a gap in a row are named.
    #[test]
    fn a_row_names_the_edges_of_its_gaps_alone() {
        let at = |x: f64, y: f64| [x, y, 0.0];
        let slot = |x: f64, width: f64| [at(x, 0.0), at(x, -4e-3), at(x + width, -4e-3)];
        let mut corners = slot(5.0, 5e-5).to_vec();
        corners.push(at(5.0 + 5e-5, 0.0));
        corners.extend(slot(5.001, 5e-4));
        corners.push(at(5.0015, 0.0));
        let mut way = in_steps(&corners, &[5e-4; 7]);
        way.push(at(5.0015, 0.0));
        let mut topo = Topology::new();
        let seam = seam_with(&mut topo, &way);
        let found = match_free_edges(&topo, &seam, 1e-3).unwrap().unwrap();
        assert!((12..=14).contains(&found.open.len()), "{:?}", found.open);
        for edge in found.open {
            let start = topo.edge(edge).unwrap().start();
            assert!(topo.vertex(start).unwrap().point().x() > 5.0009);
        }
    }

    /// A row costs a set amount for each of its edges, so that one of a
    /// hundred thousand is followed; one that goes over itself again and
    /// again stops at the work limit.
    #[test]
    fn following_a_row_costs_the_same_for_each_edge() {
        let circle = |count: u32| -> Vec<[f64; 3]> {
            let radius = 5e-4 * f64::from(count) / std::f64::consts::TAU;
            (0..count)
                .map(|k| {
                    let turn = std::f64::consts::TAU * f64::from(k) / f64::from(count);
                    [radius * turn.cos(), radius * turn.sin(), 0.0]
                })
                .collect()
        };
        for count in [500, 4000] {
            let mut topo = Topology::new();
            let hole = hole(&round(&mut topo, &circle(count)));
            let (found, left) = match_within(&topo, &[hole], 1e-3, MAX_WORK)
                .unwrap()
                .unwrap();
            assert_eq!(found.open.len(), count as usize);
            let each = (MAX_WORK - left) / count as usize;
            assert!(each <= MAX_WORK / 100_000, "{each}");
        }
        let mut topo = Topology::new();
        let over: Vec<[f64; 3]> = std::iter::repeat_n(circle(40), 200).flatten().collect();
        let hole = hole(&round(&mut topo, &over));
        assert!(match_free_edges(&topo, &[hole], 1e-3).unwrap().is_none());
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
        // Off along the axis as well, by a spacing or by nothing that shows.
        let x = 3e12_f64;
        for (gap, open) in [(1.2e-3, 2), (1.001e-3, 2), (0.9e-3, 0)] {
            let mut topo = Topology::new();
            let ends = [
                [[x, 0.0, 0.0], [x + 64.0, 0.0, 0.0]],
                [[x.next_up(), gap, 0.0], [(x + 64.0).next_up(), gap, 0.0]],
            ];
            let free = lines(&mut topo, ends.into_iter());
            assert_eq!(matched(&topo, &free, 1e-3).0, open, "{gap}");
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

    /// An edge of which half is covered, and no gap is larger than the
    /// tolerance, is closed however the lengths are rounded.
    #[test]
    fn an_edge_half_covered_is_closed_wherever_it_lies() {
        for k in 0..300 {
            let (start, unit) = (f64::from(k) * 0.37, 8e-4);
            let at = |units: f64| [units.mul_add(unit, start), 0.0, 0.0];
            let mut topo = Topology::new();
            // Two thirds as large as the pieces, there is one more of them.
            let ends = [[at(0.0), at(6.0)], [at(2.5), at(1.0)], [at(5.0), at(3.5)]];
            let edges = lines(&mut topo, ends.into_iter());
            assert_eq!(matched(&topo, &edges, 1e-3).0, 0, "{k}");
        }
    }

    /// A circle that one face has whole and the other but for a gap, which
    /// needs no filling where it is below the tolerance, wherever either starts.
    #[test]
    fn a_circle_lies_along_one_that_is_nearly_whole() {
        let radius = 3.0;
        for (gap, open) in [(1e-5, false), (5e-4, false), (9e-4, false), (3e-3, true)] {
            let part = gap / radius / std::f64::consts::TAU;
            for start in [0.0, 0.5 * part, part, 0.3, 0.9] {
                let mut topo = Topology::new();
                let whole = std::f64::consts::TAU * start;
                let edges = [
                    arc(&mut topo, radius, whole, (0.0, 1.0)),
                    arc(&mut topo, radius, 0.0, (part, 1.0)),
                    arc(&mut topo, radius, 0.0, (0.0, part)),
                ];
                let found = matched(&topo, &edges[..2], 1e-3).0;
                assert_eq!(found > 0, open, "{gap} {start}: {found}");
                assert_eq!(matched(&topo, &edges, 1e-3).0, 0, "{gap} {start}");
            }
        }
    }

    /// Three that lie on each other, one of them to spare, stay three where
    /// others end on them that do not run along them.
    #[test]
    fn edges_that_only_end_on_others_neither_close_nor_cut_them() {
        for (length, reach) in [(2.4e-3, -2e-4), (2.4e-3, -5.0), (10.0, -2e-4), (10.0, -5.0)] {
            for lean in [0.0, 5e-5] {
                let mut topo = Topology::new();
                let across = [7.5e-4, 0.0, 1.5e-3].map(|y| [[0.0, y, 0.0], [length, y, 0.0]]);
                let places = (1..).map(|k| f64::from(k) * 8e-4);
                let ending = places
                    .take_while(|x| x + 1e-5 < length)
                    .map(|x| [[x, 0.0, 0.0], [x + lean, reach, 0.0]]);
                let edges = lines(&mut topo, across.into_iter().chain(ending));
                let found = match_free_edges(&topo, &apiece(&edges), 1e-3)
                    .unwrap()
                    .unwrap();
                let open = found.open.iter().filter(|edge| edges[..3].contains(edge));
                assert_eq!(open.count(), 1, "{length} {reach} {lean}");
            }
        }
    }

    /// One left alone is closed in part by an edge that is itself the pair of
    /// another, and by small ones for the rest.
    #[test]
    fn an_edge_may_lie_on_part_of_one_paired_with_another() {
        // The first line is cut at 0.21, 1.79 and 2.07, the second at 0.19,
        // 1.2 and 2.3 of the tolerance.
        let mut topo = Topology::new();
        let mut edges = Vec::new();
        for cuts in [[0.0, 0.21, 1.79, 2.07, 2.4], [0.0, 0.19, 1.2, 2.3, 2.4]] {
            let ends = cuts.map(|cut| [cut * 1e-3, 0.0, 0.0]);
            edges.extend(lines(&mut topo, ends.windows(2).map(|w| [w[0], w[1]])));
        }
        let open = |edges: &[EdgeId]| {
            let found = match_free_edges(&topo, &apiece(edges), 1e-3);
            found.unwrap().unwrap().open
        };
        assert_eq!(open(&edges), []);
        // Without that edge neither is.
        let [short, last] = [edges[5], edges[6]];
        edges.remove(1);
        assert_eq!(open(&edges), [short, last]);
    }

    /// A wall no edge of which is larger than the tolerance closes on its own
    /// seam as any other does.
    #[test]
    fn a_seam_and_its_rims_may_both_be_in_short_edges() {
        let radius = 0.01_f64;
        for (off, open) in [(0.0, false), (5e-4, false), (9e-4, false), (1.5e-3, true)] {
            let mut topo = Topology::new();
            let start = (0.5 * off / radius).asin();
            let rim = |z: f64| -> Vec<[f64; 3]> {
                (0..=80)
                    .map(|k| {
                        let turn = (std::f64::consts::TAU - 2.0 * start)
                            .mul_add(f64::from(k) / 80.0, start);
                        [radius * turn.sin(), radius * turn.cos(), z]
                    })
                    .collect()
            };
            let low = rim(0.0);
            let mut high = rim(3e-3);
            high.reverse();
            let mut wall = Boundary::new();
            for points in [&low, &high] {
                wall.extend(shared(&mut topo, points));
                let [x, y, z] = points[80];
                let at = |k: u32| [x, y, (3e-3 - 2.0 * z).mul_add(f64::from(k) / 6.0, z)];
                let side = lines(&mut topo, (0..6).map(|k| [at(k), at(k + 1)]));
                wall.extend(side.into_iter().map(used));
            }
            let (found, _) = open_in_first(&topo, &[wall]);
            assert_eq!(found > 0, open, "{off}");
        }
    }

    /// A wall thinner than the tolerance closes on its own seam, though either
    /// of its rims comes back along itself as the floor of a slot does. The
    /// same edges round a hole leave it open.
    #[test]
    fn a_rim_thinner_than_the_tolerance_parts_the_sides_of_a_seam() {
        for (long, thin, count) in [
            (4e-3_f64, 3e-4_f64, 80_u16),
            (4e-3, 4.9e-4, 80),
            (0.1, 3e-4, 1000),
            (3e-4, 3e-4, 80),
        ] {
            for (tall, step) in [(5e-3, 5e-3), (10.0, 10.0), (5e-3, 7e-4)] {
                for off in [0.0, 4.3e-4] {
                    let start = (0.5 * off / thin).asin();
                    let rim = |z: f64| -> Vec<[f64; 3]> {
                        (0..=count)
                            .map(|k| {
                                let turn = 2.0f64.mul_add(-start, std::f64::consts::TAU);
                                let turn = turn.mul_add(f64::from(k) / f64::from(count), start);
                                [long * turn.cos(), thin * turn.sin(), z]
                            })
                            .collect()
                    };
                    let mut ring = Vec::new();
                    let mut sides = Vec::new();
                    for (from, to) in [(0.0, tall), (tall, 0.0)] {
                        let mut points = rim(from);
                        if from > 0.0 {
                            points.reverse();
                        }
                        let [x, y, _] = points.remove(count.into());
                        ring.extend(points);
                        let side = in_steps(&[[x, y, from], [x, y, to]], &[step]);
                        sides.push(ring.len()..ring.len() + side.len());
                        ring.extend(side);
                    }
                    let mut topo = Topology::new();
                    let own = round(&mut topo, &ring);
                    let mut shared = own.clone();
                    for (at, used) in shared.iter_mut().enumerate() {
                        used.shared = !sides.iter().any(|side| side.contains(&at));
                    }
                    let caps = [0.0, tall].map(|z| round(&mut topo, &rim(z)));
                    let case = format!("{long} x {thin} x {tall} in {step} with {off}");
                    for wall in [&own, &shared] {
                        for wall in [wall.clone(), turned(wall)] {
                            let slot = hole(&wall);
                            let count = |wall: Boundary| {
                                let faces = [vec![wall], caps.to_vec()].concat();
                                open_in_first(&topo, &faces).0
                            };
                            assert_eq!(count(wall), 0, "{case}");
                            if off > 0.0 {
                                assert!(count(slot) > 0, "{case}");
                            }
                        }
                    }
                }
            }
        }
    }

    /// A slot is open whichever way its face is gone round, also where the two
    /// sides of its floor can only be gone along in one order.
    #[test]
    fn a_slot_is_read_alike_whichever_way_round() {
        let floor = [
            [0.0, 0.0],
            [-5.0, -8.0],
            [-2.0, -11.0],
            [5.0, -18.0],
            [8.0, -14.0],
            [8.0, -6.0],
            [-1.0, -8.0],
            [3.0, -2.0],
            [5.0, 0.0],
        ];
        for size in [0.9, 0.98, 1.0] {
            let floor = floor.map(|at| at.map(|x| x * size));
            let mut ring = vec![[0.0, 50.0]];
            ring.extend(floor);
            ring.extend([[5.0, 50.0], [50.0, 50.0], [50.0, -50.0]]);
            ring.extend([[-50.0, -50.0], [-50.0, 50.0]]);
            let ring: Vec<[f64; 3]> = ring
                .iter()
                .map(|[x, y]| [x * 1e-4, y * 1e-4, 0.0])
                .collect();
            let mut topo = Topology::new();
            let mut face = round(&mut topo, &ring);
            for (at, used) in face.iter_mut().enumerate() {
                used.shared = at != 0 && at != floor.len();
            }
            for face in [turned(&face), face] {
                assert_eq!(open_in_first(&topo, &[face]), (2, 0), "{size}");
            }
        }
    }

    /// Two slots with less than the tolerance between them stay open: a side of
    /// one is no closer to being filled for that of the other beside it, which
    /// the face goes along the same way.
    #[test]
    fn slots_side_by_side_do_not_close_each_other() {
        let at = |x: f64, y: f64| [x, y, 0.0];
        for (width, between) in [
            (5e-4_f64, 4e-4_f64),
            (5e-4, 2e-4),
            (2e-4, 4e-4),
            (9e-4, 5e-5),
        ] {
            // Each of the four sides in one piece or in short ones.
            for cut in 0..32 {
                let short = if cut < 16 { 9e-4 } else { 3.1e-4 };
                let step = |side: u32| if cut >> side & 1 == 0 { 1.0 } else { short };
                let steps = [step(0), 1.0, step(1), 1.0, step(2), 1.0, step(3)];
                let mut corners = vec![at(5.0, 0.0)];
                for x in [5.0, 5.0 + width + between] {
                    corners.extend([at(x, 0.0), at(x, -5e-3)]);
                    corners.extend([at(x + width, -5e-3), at(x + width, 0.0)]);
                }
                let corners = &corners[1..];
                let mut way = in_steps(corners, &steps);
                way.push(corners[7]);
                let mut topo = Topology::new();
                let seam = seam_with(&mut topo, &way);
                // Also where other faces have their floors and what is between.
                let mut partly = seam.clone();
                for used in &mut partly[0][1..way.len()] {
                    let edge = topo.edge(used.edge).unwrap();
                    let ends = [edge.start(), edge.end()];
                    let [from, to] = ends.map(|end| topo.vertex(end).unwrap().point().y());
                    used.shared = (from - to).abs() < 1e-12;
                }
                for faces in [seam, partly] {
                    let (found, _) = open_in_first(&topo, &faces);
                    assert!(found >= 2, "{width} {between} cut {cut}: {found}");
                }
            }
        }
    }

    /// A hole is open where it is larger than the tolerance from end to end,
    /// however its sides are cut and wherever its boundary starts: that it is
    /// not from the middle of a side makes no difference.
    #[test]
    fn a_hole_is_as_large_as_it_is_from_end_to_end() {
        for (length, width, open) in [
            (1.2e-3, 4.3e-4, true),
            (1.9e-3, 1.5e-4, true),
            (9.5e-4, 9.5e-4, true),
            (1.05e-3, 2e-4, true),
            (8.5e-4, 4.3e-4, false),
            (6.5e-4, 6.5e-4, false),
        ] {
            let ring = [
                [0.0; 3],
                [length, 0.0, 0.0],
                [length, width, 0.0],
                [0.0, width, 0.0],
                [0.0; 3],
            ];
            for cuts in [
                [1.0, 1.0],
                [1.0, 3.0],
                [3.0, 1.0],
                [3.0, 3.0],
                [2.0, 5.0],
                [6.0, 6.0],
            ] {
                let [under, over] = cuts.map(|cuts| 1.001 * length / cuts);
                let points = in_steps(&ring, &[under, 1.0, over, 1.0]);
                let mut topo = Topology::new();
                let mut hole = hole(&round(&mut topo, &points));
                for start in 0..points.len() {
                    hole.rotate_left(1);
                    for hole in [turned(&hole), hole.clone()] {
                        let (found, _) = open_in_first(&topo, &[hole]);
                        let case = format!("{length} x {width} in {cuts:?} from {start}");
                        assert_eq!(found > 0, open, "{case}");
                    }
                }
            }
        }
    }

    /// A face no larger than the tolerance leaves no gap, also where one edge
    /// goes back along all the others.
    #[test]
    fn a_face_no_larger_than_the_tolerance_leaves_no_gap() {
        for (top, open) in [(6e-4, false), (9.3e-4, false), (3e-3, true)] {
            for cuts in [
                vec![0.0, 0.11, 0.145, 0.22, 0.35, 0.54, 0.76],
                vec![0.0, 0.16, 0.18, 0.35, 0.42, 0.59, 0.74, 0.87, 0.99],
            ] {
                let mut ring: Vec<[f64; 3]> = cuts.iter().map(|y| [0.0, y * top, 0.0]).collect();
                ring.push([0.0, top, 0.0]);
                if open {
                    ring.push([top, 0.5 * top, 0.0]);
                }
                let mut topo = Topology::new();
                let mut face = round(&mut topo, &ring);
                for start in 0..ring.len() {
                    face.rotate_left(1);
                    for face in [turned(&face), face.clone()] {
                        let (found, _) = open_in_first(&topo, &[face]);
                        assert_eq!(found > 0, open, "{top} from {start}");
                    }
                }
            }
        }
    }

    /// Looking for the nearest point of an edge of the same row is paid for
    /// before it is done, also where it is not near.
    #[test]
    fn edges_of_one_row_are_held_to_each_other_within_the_work_limit() {
        let mut topo = Topology::new();
        let corners = [
            [0.0; 3],
            [1e-4, -1e-4, 0.0],
            [8.5e-4, 6.5e-4, 0.0],
            [7.5e-4, 7.5e-4, 0.0],
        ];
        let mut face = round(&mut topo, &corners);
        let along = |k: u32| 1e-4 * f64::from(k) / 4096.0;
        let points = (0..=4096).map(along);
        let points = points.map(|by| Point3::new(8.5e-4 - by, 6.5e-4 + by, 0.0));
        face[2].edge = spline(&mut topo, 1, points.collect());
        let edges: Vec<FreeEdge> = face
            .iter()
            .map(|used| {
                let edge = topo.edge(used.edge).unwrap();
                FreeEdge {
                    id: used.edge,
                    curve: edge.curve(),
                    ends: [edge.start(), edge.end()].map(|end| topo.vertex(end).unwrap().point()),
                    range: stored_range(edge).unwrap(),
                    tolerance: 1e-3,
                    rounding: 0.0,
                    shared: false,
                    in_hole: false,
                }
            })
            .collect();
        let cost = edges[2].locating();
        for (work, found) in [(cost, false), (100 * cost, true)] {
            let mut matcher = Matcher {
                edges: &edges,
                small: vec![true; 4],
                places: vec![Place::default(); 4],
                rounds: Vec::new(),
                folded: vec![DetLookupHashMap::default()],
                joined: Vec::new(),
                work,
            };
            matcher.arrange(&[(0..4).map(|index| (index, true)).collect()]);
            let nearby = matcher.nearby();
            let on = matcher.lying_on(0, &[edges[0].ends[0]], &nearby);
            assert_eq!(on.is_some(), found);
        }
    }

    /// What two others leave of a curve is as large whichever way that is
    /// stated: here the gap leads further from its one end than from the other.
    #[test]
    fn a_gap_in_a_curve_is_as_large_whichever_way_it_is_stated() {
        let at = |x: f64, y: f64| Point3::new(x * 1e-3, y * 1e-3, 0.0);
        for (top, open) in [((4.7, 0.85), 1), ((5.3, 0.4), 0)] {
            let ends = [(0.0, 0.0), (5.0, 0.0), top, (5.7, 0.0), (10.7, 0.0)];
            let mut points: Vec<Point3> = ends.map(|(x, y)| at(x, y)).to_vec();
            for _ in 0..2 {
                let mut topo = Topology::new();
                let beside = [
                    [[0.0; 3], [5e-3, 0.0, 0.0]],
                    [[5.7e-3, 0.0, 0.0], [1.07e-2, 0.0, 0.0]],
                ];
                let mut free = lines(&mut topo, beside.into_iter());
                free.push(spline(&mut topo, 1, points.clone()));
                assert_eq!(matched(&topo, &free, 1e-3).0, open, "{top:?}");
                points.reverse();
            }
        }
    }

    /// Where a slit leaves out as much as its sides may be apart, but for
    /// rounding, that comes out alike from either side of it.
    #[test]
    fn a_slit_as_open_as_may_be_is_read_alike_whichever_way_round() {
        for k in 0..100 {
            let start = 1e-6 * f64::from(k);
            let under = [0.0, start, start + 1e-4, 9e-4, 1.8e-3];
            let mut ring: Vec<[f64; 3]> = under.map(|x| [x, 0.0, 0.0]).to_vec();
            ring.extend([1.8e-3, 9e-4, 0.0].map(|x| [x, 5e-5, 0.0]));
            // From nothing to nothing is no edge.
            ring.dedup();
            let mut topo = Topology::new();
            let mut slit = hole(&round(&mut topo, &ring));
            slit[usize::from(k > 0)].shared = true;
            let expected = open_in_first(&topo, std::slice::from_ref(&slit));
            assert_eq!(open_in_first(&topo, &[turned(&slit)]), expected, "{start}");
        }
    }

    /// So is one whose corners are cut off by edges far below the tolerance,
    /// and that is hardly larger than it, or smaller.
    #[test]
    fn a_hole_is_as_large_from_wherever_it_starts() {
        let (width, short) = (4.3e-4_f64, 1.2e-5);
        for (size, open) in [(1.002e-3_f64, 12), (1.012e-3, 12), (9.98e-4, 0)] {
            let length = size.mul_add(size, -width * width).sqrt();
            let sides = [[0.0, short, length - short], [0.0, short, width - short]];
            let [along, up] = sides;
            let mut ring: Vec<[f64; 3]> = along.map(|x| [x, 0.0, 0.0]).to_vec();
            ring.extend(up.map(|y| [length, y, 0.0]));
            ring.extend(along.map(|x| [length - x, width, 0.0]));
            ring.extend(up.map(|y| [0.0, width - y, 0.0]));
            let mut topo = Topology::new();
            let mut hole = hole(&round(&mut topo, &ring));
            for start in 0..ring.len() {
                hole.rotate_left(1);
                for hole in [turned(&hole), hole.clone()] {
                    let (found, _) = open_in_first(&topo, &[hole]);
                    assert_eq!(found, open, "{size} from {start}");
                }
            }
        }
    }

    /// A slit with a room at its end is one from wherever its boundary starts,
    /// also in the room, as long as this is no larger than the tolerance.
    #[test]
    fn a_slit_with_a_room_is_read_alike_from_wherever_it_starts() {
        let at = |x: f64, y: f64| [x, y, 0.0];
        let width = 5e-5;
        for (deep, open) in [
            (4e-4, false),
            (9.5e-4, false),
            (9.7e-4, false),
            (1.05e-3, true),
        ] {
            // The room is to one side.
            let ring = [
                at(0.0, 0.0),
                at(width, 0.0),
                at(width, 5e-3),
                at(deep, 5e-3),
                at(deep, 5e-3 + 2e-4),
                at(0.0, 5e-3 + 2e-4),
                at(0.0, 0.0),
            ];
            let points = in_steps(&ring, &[4.7e-4; 6]);
            for start in 0..points.len() {
                let mut points = points.clone();
                points.rotate_left(start);
                let mut topo = Topology::new();
                let slit = hole(&round(&mut topo, &points));
                for slit in [turned(&slit), slit] {
                    let (found, _) = open_in_first(&topo, &[slit]);
                    assert_eq!(found > 0, open, "{deep} from {start}");
                }
            }
        }
    }

    /// A wall whose rims and seam are all in short edges closes where none of
    /// them bounds another face either.
    #[test]
    fn a_wall_all_in_short_edges_of_its_own_closes_on_its_seam() {
        let radius = 0.01_f64;
        for (off, open) in [(0.0, false), (5e-4, false), (9e-4, false), (1.5e-3, true)] {
            let start = (0.5 * off / radius).asin();
            let rim = |z: f64| -> Vec<[f64; 3]> {
                (0..=80)
                    .map(|k| {
                        let turn = 2.0f64.mul_add(-start, std::f64::consts::TAU);
                        let turn = turn.mul_add(f64::from(k) / 80.0, start);
                        [radius * turn.sin(), radius * turn.cos(), z]
                    })
                    .collect()
            };
            let (low, high) = (rim(0.0), rim(3e-3));
            let mut ring = low[..80].to_vec();
            ring.extend(in_steps(&[low[80], high[80]], &[5e-4]));
            ring.extend(high[1..].iter().rev());
            ring.extend(in_steps(&[high[0], low[0]], &[5e-4]));
            let mut topo = Topology::new();
            let wall = round(&mut topo, &ring);
            let mut faces = vec![wall];
            faces.extend([&low, &high].map(|rim| round(&mut topo, rim)));
            let (found, _) = open_in_first(&topo, &faces);
            assert_eq!(found > 0, open, "{off}");
        }
    }

    /// A face with no rim at all, as a ball's, closes on its seam. Where that
    /// goes round a hole, it is a slot.
    #[test]
    fn a_seam_from_pole_to_pole_closes_a_face_but_no_hole() {
        for (up, down) in [(50, 50), (50, 37), (31, 300), (50, 1), (1, 1)] {
            for (off, closes, fills) in [
                (0.0, true, true),
                (5e-5, true, true),
                (5e-4, true, false),
                (2e-3, false, false),
            ] {
                let side = |count: u32, out: f64| -> Vec<[f64; 3]> {
                    (0..count)
                        .map(|k| {
                            let part = f64::from(k) / f64::from(count);
                            let turn = part * std::f64::consts::PI;
                            [out * turn.sin(), 0.03 * part, 0.0]
                        })
                        .collect()
                };
                // One lune's side bulges by as much as they are apart.
                let mut ring = side(up, 0.0);
                ring.extend(side(down, off).iter().map(|[x, y, z]| [*x, 0.03 - y, *z]));
                let mut topo = Topology::new();
                let face = round(&mut topo, &ring);
                for (boundary, closed) in [(hole(&face), fills), (face, closes)] {
                    let (found, _) = open_in_first(&topo, &[boundary]);
                    let closed = closed || down == 1;
                    assert_eq!(found == 0, closed, "{up} {down} {off}");
                }
            }
        }
    }

    /// Lines that lie on parts of each other, any of which may be to spare.
    #[test]
    fn as_many_edges_are_open_in_whatever_order_they_come() {
        let mut topo = Topology::new();
        let cases = [
            (1, 3, 5, 5),
            (1, 3, 3, 3),
            (1, 2, 3, 3),
            (0, 2, 2, 4),
            (1, 3, 4, 4),
        ];
        let ends = cases.into_iter().map(|(from, to, y, z)| {
            [(from, y), (to, z)].map(|(x, y)| [f64::from(x), f64::from(y) * 4e-4, 0.0])
        });
        let free = lines(&mut topo, ends);
        matched(&topo, &free, 1e-3);
    }

    /// Whole numbers below a limit, as if drawn by lot but the same each time.
    fn lots(mut state: u32) -> impl FnMut(u32) -> u32 {
        move |limit| {
            state = state.wrapping_mul(747_796_405).wrapping_add(2_891_336_453);
            let mixed = ((state >> ((state >> 28) + 4)) ^ state).wrapping_mul(277_803_737);
            ((mixed >> 22) ^ mixed) % limit
        }
    }

    fn shuffle<T>(list: &mut [T], lot: &mut impl FnMut(u32) -> u32) {
        for (last, limit) in (0..list.len()).zip(1..).skip(1) {
            list.swap(last, lot(limit) as usize);
        }
    }

    /// How many edges are open, in some orders of the faces.
    fn open_in_any_order(
        topo: &Topology,
        faces: &mut [Boundary],
        lot: &mut impl FnMut(u32) -> u32,
    ) -> usize {
        let count = |faces: &[Boundary]| {
            let found = match_free_edges(topo, faces, 1e-3).unwrap().unwrap();
            found.open.len()
        };
        let first = count(faces);
        for _ in 0..3 {
            shuffle(faces, lot);
            assert_eq!(count(faces), first, "{faces:?}");
        }
        first
    }

    /// Any boundary, large steps and small, some of them of other faces too: from
    /// wherever it starts, whichever way it goes and whichever way its edges
    /// are stated.
    #[test]
    fn as_many_edges_are_open_whichever_way_round() {
        for seed in 0..3000 {
            let mut lot = lots(seed);
            let mut at = [0_i32; 2];
            let mut ring: Vec<[f64; 3]> = Vec::new();
            for _ in 0..4 + lot(16) {
                let size = [3, 3, 12][lot(3) as usize];
                // So that nothing is as far apart as the tolerance.
                ring.push([f64::from(at[0]) * 3.1e-4, f64::from(at[1]) * 3.1e-4, 0.0]);
                for along in &mut at {
                    *along +=
                        i32::try_from(lot(2 * size + 1)).unwrap() - i32::try_from(size).unwrap();
                }
            }
            let mut topo = Topology::new();
            let mut face = round(&mut topo, &ring);
            for used in &mut face {
                used.shared = lot(3) == 0;
                used.in_hole = seed % 2 == 0;
            }
            let expected = open_in_first(&topo, &[face.clone()]);
            for _ in 0..3 {
                let by = lot(u32::try_from(ring.len()).unwrap()) as usize;
                let mut other = face.clone();
                other.rotate_left(by);
                for used in &mut other {
                    if lot(2) == 0 {
                        let edge = topo.edge(used.edge).unwrap();
                        let mut stated = Edge::new(edge.end(), edge.start(), EdgeCurve::Line);
                        stated.set_trim(Some((0.0, 1.0)));
                        used.edge = topo.add_edge(stated);
                        used.forward = !used.forward;
                    }
                }
                for other in [turned(&other), other] {
                    assert_eq!(open_in_first(&topo, &[other]), expected, "{seed}: {ring:?}");
                }
            }
        }
    }

    /// Any lines close together, one or two to a face.
    #[test]
    fn as_many_of_any_lines_are_open_in_whatever_order_they_come() {
        for (seed, along) in (0..1500).zip([1.0, 6e-4].into_iter().cycle()) {
            let mut lot = lots(seed);
            let mut topo = Topology::new();
            let ends: Vec<[[f64; 3]; 2]> = (0..3 + lot(6))
                .map(|_| {
                    [(); 2].map(|()| [f64::from(lot(5)) * along, f64::from(lot(5)) * 4e-4, 0.0])
                })
                .collect();
            let edges = lines(&mut topo, ends.into_iter());
            let mut faces: Vec<Boundary> = Vec::new();
            for edges in edges.chunks(1 + lot(2) as usize) {
                let back = apiece(&edges[..1]).remove(0).remove(1);
                faces.push(edges.iter().copied().map(used).chain([back]).collect());
            }
            open_in_any_order(&topo, &mut faces, &mut lot);
        }
    }

    /// Up to three layers of a line or a circle, as close together as may be,
    /// both sides of each cut anywhere and their corners a little off, are
    /// closed. Without the edges of one face on one side they are not.
    #[test]
    fn layers_are_closed_however_their_sides_are_cut() {
        let mut missed = 0;
        for seed in 0..1500 {
            let mut lot = lots(seed);
            let mut topo = Topology::new();
            let round = lot(3) == 0;
            let length: f64 = [2.4e-3, 0.01, 10.0][lot(3) as usize];
            let spacing = [3e-4, 7e-4, 9.5e-4, 1.4e-3, 5e-3][lot(5) as usize];
            let off = [0.0, 2e-4][lot(2) as usize];
            let mut faces: Vec<Boundary> = Vec::new();
            for side in 0..2 * (1 + lot(3)) {
                let height = f64::from(side / 2) * spacing;
                let part = |lot: &mut dyn FnMut(u32) -> u32| f64::from(lot(10_000)) / 10_000.0;
                let mut cuts = vec![0.0, 1.0];
                cuts.extend((0..lot(5)).map(|_| part(&mut lot)));
                cuts.sort_by(f64::total_cmp);
                cuts.dedup();
                let edges: Vec<EdgeId> = if round {
                    let start = part(&mut lot) * std::f64::consts::TAU;
                    let radius = height + length.max(3e-3);
                    let turns = cuts.windows(2).map(|ends| (ends[0], ends[1]));
                    turns
                        .map(|(from, to)| arc(&mut topo, radius, start, (from, to)))
                        .collect()
                } else {
                    let mut corner = |along: f64| {
                        let mut nudge = || off * 2.0f64.mul_add(part(&mut lot), -1.0);
                        [along.mul_add(length, nudge()), height + nudge(), 0.0]
                    };
                    let corners: Vec<[f64; 3]> = cuts.into_iter().map(&mut corner).collect();
                    lines(&mut topo, corners.windows(2).map(|ends| [ends[0], ends[1]]))
                };
                if lot(2) == 0 {
                    faces.extend(apiece(&edges));
                } else {
                    let back = apiece(&edges[..1]).remove(0).remove(1);
                    faces.push(edges.into_iter().map(used).chain([back]).collect());
                }
            }
            let found = open_in_any_order(&topo, &mut faces, &mut lot);
            assert_eq!(found, 0, "{seed}: {faces:?}");
            if spacing > 1e-3 && length > 5e-3 && !round {
                let large = |face: &Boundary| {
                    face.iter().any(|used| {
                        let edge = topo.edge(used.edge).unwrap();
                        let [start, end] = [edge.start(), edge.end()]
                            .map(|vertex| topo.vertex(vertex).unwrap().point());
                        (end - start).length() > 3e-3
                    })
                };
                let gone = faces.iter().position(large).unwrap();
                faces.swap_remove(gone);
                let found = open_in_any_order(&topo, &mut faces, &mut lot);
                missed += usize::from(found == 0);
            }
        }
        assert_eq!(missed, 0);
    }
}
