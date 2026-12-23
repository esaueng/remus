//! Integration on the native knot spans of a NURBS face that meets its
//! carrier's own seam.
//!
//! A carrier closed in `u` or `v` has two images of every point of its seam,
//! and the projection of a boundary sample there returns either. Read as it
//! comes, a boundary that crosses the seam, or runs along it once each way,
//! collapses or folds. Each sample is lifted here by whole periods beside the
//! one before it, each hole then beside the outer wire, and the region so
//! drawn is integrated window by window on the carrier's own knots.

use super::{
    CheckError, DEGENERATE_UV_AREA, Face, FaceContribution, FaceId, ISO_EDGE_PARAMETER_TOLERANCE,
    IntegrationRule, NurbsSurface, Outline, PatchScale, Point2, Point3, TRIM_SAMPLES, Topology,
    UvBounds, UvLoop, UvTrim, add_contribution, integrate_parametric, natural_rectangle::clamped,
};
use remus_geometry::extrema::segment_segment_distance;
use remus_math::fma::FusedMulAdd;
use remus_math::nurbs::basis::{basis_funs, find_span};
use remus_math::tolerance::Tolerance;
use remus_topology::edge::EdgeCurve;

/// The carrier's period along each parameter it is closed in, and what the
/// face's boundary states.
pub(super) struct ClosedCarrier {
    pub(super) period: [Option<f64>; 2],
    /// The largest tolerance of any vertex or edge.
    pub(super) stated: f64,
    gaps: Vec<Gap>,
}

/// Where an edge ends apart from where the next one starts, and the vertex
/// between them bridges that by its tolerance.
struct Gap {
    /// The wire, the outer one first, how many edges it has, and the one that
    /// starts there.
    wire: usize,
    edges: usize,
    next: usize,
    /// Where the one edge ends and the other starts, each with a point some
    /// way back along it.
    ends: [(Point3, Point3); 2],
    vertex: Point3,
    stated: f64,
}

/// A point of a curve at least `reach` away from its end at `last`, coming
/// from `first`, or the farthest tried: a spline may stand still at its very
/// end.
fn back_from(at: &dyn Fn(f64) -> Point3, first: f64, last: f64, reach: f64) -> Point3 {
    let end = at(last);
    let mut share = 1.0 / 1024.0;
    loop {
        let back = at(share.fma(first - last, last));
        if (end - back).length() >= reach || share >= 1.0 {
            return back;
        }
        share *= 2.0;
    }
}

impl Gap {
    /// Whether the vertex stands for `point`, and for both ends as well.
    fn holds(&self, point: Point3) -> bool {
        let within = |p: Point3, reach: f64| (p - self.vertex).length() <= reach;
        within(point, self.stated) && self.ends.iter().all(|e| within(e.0, self.stated + SLACK))
    }

    /// Whether the vertex is put at `point` itself, by far nearer to it than
    /// either edge ends.
    fn stands_on(&self, point: Point3) -> bool {
        let off = |p: Point3| (p - point).length();
        let nearest = off(self.ends[0].0).min(off(self.ends[1].0));
        off(self.vertex) <= ON_VERTEX * nearest
    }
}

/// Whether the second weight of every pair is the first times one factor, to
/// the rounding of a quotient.
fn one_factor_apart(ends: impl Iterator<Item = (f64, f64)>) -> bool {
    let mut ends = ends.peekable();
    let Some(&(first, last)) = ends.peek() else {
        return false;
    };
    ends.all(|(near, far)| {
        let (one, other) = (near / first, far / last);
        (one - other).abs() <= 4.0 * f64::EPSILON * other.abs()
    })
}

/// Whether a face can be read across its carrier's seam: a clamped carrier
/// closed in at least one parameter, whose two images of the seam have the
/// same parameters along it, and every edge with its own span. The existing
/// trim budget bounds projection work before this is called.
pub(super) fn closed_carrier(
    topo: &Topology,
    face: &Face,
    surface: &NurbsSurface,
) -> Result<Option<ClosedCarrier>, CheckError> {
    let weights = surface.weights();
    // Matching poles alone do not give the same parameter at both images:
    // different end weights can reparameterize the seam. Weights that differ
    // by one factor all along it do not: they only change the pace across.
    let axes = [
        (
            surface.is_periodic_u(),
            clamped(surface.knots_u(), surface.degree_u(), surface.domain_u())
                && weights
                    .first()
                    .zip(weights.last())
                    .is_some_and(|(near, far)| {
                        let ends = near.iter().copied().zip(far.iter().copied());
                        near.len() == far.len() && one_factor_apart(ends)
                    }),
            surface.domain_u(),
        ),
        (
            surface.is_periodic_v(),
            clamped(surface.knots_v(), surface.degree_v(), surface.domain_v())
                && one_factor_apart(
                    weights
                        .iter()
                        .filter_map(|row| Some((*row.first()?, *row.last()?))),
                ),
            surface.domain_v(),
        ),
    ];
    if !(axes[0].0 || axes[1].0) || axes.iter().any(|&(closed, same, _)| closed && !same) {
        return Ok(None);
    }
    let period = axes.map(|(closed, _, (a, b))| closed.then_some(b - a));
    if period
        .iter()
        .flatten()
        .any(|p| !(p.is_finite() && *p > 0.0))
    {
        return Ok(None);
    }
    let mut stated = Tolerance::new().linear;
    let mut gaps = Vec::new();
    let wires = std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied());
    for (wire, id) in wires.enumerate() {
        let uses = topo.wire(id)?.edges();
        // Each use's edge, its parameters and points at either end, and the
        // vertex it ends at.
        let mut runs = Vec::with_capacity(uses.len());
        for oriented in uses {
            let edge = topo.edge(oriented.edge())?;
            let Ok((a, b)) = edge.strict_domain() else {
                return Ok(None);
            };
            // The closed-NURBS sampler traces the full curve. Its samples
            // only represent the edge if the authoritative trim covers that
            // domain.
            if let EdgeCurve::NurbsCurve(curve) = edge.curve()
                && edge.start() == edge.end()
                && (a, b) != curve.domain()
            {
                return Ok(None);
            }
            stated = stated.max(edge.tolerance().unwrap_or(0.0));
            let [start, end] = [topo.vertex(edge.start())?, topo.vertex(edge.end())?];
            stated = stated.max(start.tolerance()).max(end.tolerance());
            let at = move |t: f64| {
                let (p, q) = (start.point(), end.point());
                edge.curve().evaluate_with_endpoints(t, p, q)
            };
            let [mut first, mut last] = [a, b].map(|t| (t, at(t)));
            let (mut from, mut to) = (start, end);
            if !oriented.is_forward() {
                (first, last, from, to) = (last, first, to, from);
            }
            // A curve may be stored against its vertices. The sampler walks
            // it from the end nearest to where the boundary comes from.
            let off = |p: Point3| (p - from.point()).length_squared();
            if edge.start() != edge.end() && off(first.1) > off(last.1) {
                (first, last) = (last, first);
            }
            runs.push((at, [first, last], to));
        }
        for (i, &(ref ending, [from, (last, end)], vertex)) in runs.iter().enumerate() {
            let next = (i + 1) % runs.len();
            let &(ref starting, [(first, start), to], _) = &runs[next];
            let apart = (start - end).length();
            if apart <= SLACK {
                continue;
            }
            let aside = [start, end].map(|p| (p - vertex.point()).length());
            let reach = 0.25 * apart.max(aside[0]).max(aside[1]);
            gaps.push(Gap {
                wire,
                edges: runs.len(),
                next,
                ends: [
                    (end, back_from(ending, from.0, last, reach)),
                    (start, back_from(starting, to.0, first, reach)),
                ],
                vertex: vertex.point(),
                stated: vertex.tolerance(),
            });
        }
    }
    Ok(stated.is_finite().then_some(ClosedCarrier {
        period,
        stated,
        gaps,
    }))
}

/// A closed boundary with each sample lifted beside the one before it.
struct LiftedLoop {
    points: Vec<Point2>,
    /// The sample each point is, `None` for one laid down at a pole or on the
    /// near side of a gap.
    samples: Vec<Option<usize>>,
    /// The poles it comes to: the parameter round one, and the other's value.
    poles: Vec<(usize, f64)>,
    junctions: Vec<usize>,
    bounds: UvBounds,
    /// Whether any sample was moved off the parameters it was projected to.
    moved: bool,
}

/// A chart point.
type Chart = (f64, f64);

/// Chart parameters of the point halfway along the chord between two boundary
/// samples, given by theirs.
type Between<'a> = &'a dyn Fn(Chart, Chart) -> Chart;

const fn read((u, v): Chart, axis: usize) -> f64 {
    if axis == 0 { u } else { v }
}

/// The parameters lifted along `axis`.
const fn chart(axis: usize, along: f64, other: f64) -> Chart {
    if axis == 0 {
        (along, other)
    } else {
        (other, along)
    }
}

/// Everything within `radius` of a segment.
#[derive(Clone, Copy)]
struct Capsule {
    from: Point3,
    to: Point3,
    radius: f64,
}

impl Capsule {
    /// Round points whose hull it is to hold, from the first to the last.
    fn round(points: &[Point3]) -> Option<Self> {
        let (&from, &to) = (points.first()?, points.last()?);
        let radius = points
            .iter()
            .map(|&p| segment_segment_distance(from, to, p, p).0)
            .fold(0.0, f64::max);
        Some(Self { from, to, radius })
    }

    /// Round two capsules, one after the other.
    fn join(self, next: Self) -> Self {
        let (from, to) = (self.from, next.to);
        let off = |c: Self| {
            [c.from, c.to]
                .map(|p| segment_segment_distance(from, to, p, p).0)
                .into_iter()
                .fold(0.0, f64::max)
                + c.radius
        };
        Self {
            from,
            to,
            radius: off(self).max(off(next)),
        }
    }
}

/// A line of the carrier that holds one parameter and runs its whole width
/// along the other, in capsules, each level joining the one before it by twos.
struct AcrossLine {
    /// The parameter it holds.
    at: f64,
    levels: Vec<Vec<Capsule>>,
    /// The Bezier piece in each capsule of the first level.
    pieces: Vec<Poles>,
}

/// Homogeneous poles.
type Poles = Vec<[f64; 4]>;

/// A capsule round a Bezier piece.
fn capsule(poles: &[[f64; 4]]) -> Option<Capsule> {
    let points: Vec<_> = poles
        .iter()
        .map(|p| Point3::new(p[0] / p[3], p[1] / p[3], p[2] / p[3]))
        .collect();
    Capsule::round(&points)
}

/// The two halves of a Bezier piece.
fn halves(poles: &[[f64; 4]]) -> Option<[Poles; 2]> {
    let mut row: Poles = poles.to_vec();
    let (mut left, mut right) = (vec![*row.first()?], vec![*row.last()?]);
    while row.len() > 1 {
        row = row
            .windows(2)
            .map(|pair| std::array::from_fn(|k| f64::midpoint(pair[0][k], pair[1][k])))
            .collect();
        left.push(*row.first()?);
        right.push(*row.last()?);
    }
    right.reverse();
    Some([left, right])
}

/// Halve a Bezier piece until its capsule is slim, or `depth` is spent.
fn slim(poles: Poles, fat: f64, depth: u32, found: &mut Vec<(Capsule, Poles)>) -> Option<()> {
    let round = capsule(&poles)?;
    if round.radius <= fat || depth == 0 {
        found.push((round, poles));
        return Some(());
    }
    for half in halves(&poles)? {
        slim(half, fat, depth - 1, found)?;
    }
    Some(())
}

/// Whether every point of a Bezier piece is farther than `reach` from a
/// segment, halving it where its capsule cannot tell.
fn piece_clear(poles: &[[f64; 4]], (from, to): (Point3, Point3), reach: f64, depth: u32) -> bool {
    let Some(c) = capsule(poles) else {
        return false;
    };
    if segment_segment_distance(from, to, c.from, c.to).0 - c.radius > reach {
        return true;
    }
    // A point of the piece itself this near settles it.
    if depth == 0 || segment_segment_distance(from, to, c.from, c.from).0 <= reach {
        return false;
    }
    halves(poles).is_some_and(|halves| {
        halves
            .iter()
            .all(|half| piece_clear(half, (from, to), reach, depth - 1))
    })
}

/// The Bezier piece of a spline over the knot span `span`, by blossoms: a
/// pole of it is the spline's multi-affine form at the span's two ends, each
/// as often as the pole's place says.
fn span_piece(knots: &[f64], order: usize, poles: &[[f64; 4]], span: usize) -> Poles {
    let (from, to) = (knots[span], knots[span + 1]);
    (0..=order)
        .map(|ends| {
            let mut row: Poles = poles[span - order..=span].to_vec();
            for level in 1..=order {
                let t = if level <= ends { to } else { from };
                for i in 0..=order - level {
                    let left = span - order + level + i;
                    let (a, b) = (knots[left], knots[left + order + 1 - level]);
                    let share = (t - a) / (b - a);
                    let (low, high) = (row[i], row[i + 1]);
                    row[i] = std::array::from_fn(|k| (1.0 - share).fma(low[k], share * high[k]));
                }
            }
            row[0]
        })
        .collect()
}

impl AcrossLine {
    /// The line at `at` of the clamped parameter `axis`; `None` where its
    /// poles do not bound it.
    fn new(surface: &NurbsSurface, axis: usize, at: f64) -> Option<Self> {
        let (net, weights) = (surface.control_points(), surface.weights());
        let (knots, degree, along, order) = if axis == 0 {
            let along = (surface.knots_v(), surface.degree_v());
            (surface.knots_u(), surface.degree_u(), along.0, along.1)
        } else {
            let along = (surface.knots_u(), surface.degree_u());
            (surface.knots_v(), surface.degree_v(), along.0, along.1)
        };
        let count = knots.len() - degree - 1;
        let span = find_span(count, degree, at, knots);
        let basis = basis_funs(span, at, degree, knots);
        let poles: Poles = (0..along.len() - order - 1)
            .map(|j| {
                let mut sum = [0.0; 4];
                for (k, share) in basis.iter().enumerate() {
                    let i = span - degree + k;
                    let (row, column) = if axis == 0 { (i, j) } else { (j, i) };
                    let (p, w) = (net[row][column], share * weights[row][column]);
                    for (to, x) in sum.iter_mut().zip([p.x(), p.y(), p.z(), 1.0]) {
                        *to = x.fma(w, *to);
                    }
                }
                sum
            })
            .collect();
        if !poles
            .iter()
            .all(|p| p[3] > 0.0 && p.iter().all(|x| x.is_finite()))
        {
            return None;
        }
        let spans: Vec<usize> = (order..poles.len())
            .filter(|&i| along[i] < along[i + 1])
            .collect();
        // Few spans: their own capsules may be as wide as the carrier.
        let far = capsule(&poles)?;
        let (fat, depth) = if spans.len() <= 32 {
            (((far.to - far.from).length() + far.radius) / 64.0, 8)
        } else {
            (f64::INFINITY, 0)
        };
        let mut found = Vec::with_capacity(spans.len());
        for span in spans {
            slim(
                span_piece(along, order, &poles, span),
                fat,
                depth,
                &mut found,
            )?;
        }
        let (capsules, pieces) = found.into_iter().unzip();
        let mut levels: Vec<Vec<Capsule>> = vec![capsules];
        while let Some(last) = levels.last()
            && last.len() > 1
        {
            let next = last
                .chunks(2)
                .map(|pair| pair.iter().skip(1).fold(pair[0], |a, &b| a.join(b)))
                .collect();
            levels.push(next);
        }
        Some(Self { at, levels, pieces })
    }

    /// Whether every point of it is farther than `reach` from a segment.
    fn clear_of(&self, from: Point3, to: Point3, reach: f64) -> bool {
        let Some(top) = self.levels.len().checked_sub(1) else {
            return false;
        };
        let mut open: Vec<_> = (0..self.levels[top].len()).map(|i| (top, i)).collect();
        while let Some((level, i)) = open.pop() {
            let Some(c) = self.levels[level].get(i) else {
                continue;
            };
            let apart = segment_segment_distance(from, to, c.from, c.to).0 - c.radius;
            if apart > reach {
                continue;
            }
            if level == 0 {
                let poles = self.pieces.get(i);
                if poles.is_some_and(|poles| piece_clear(poles, (from, to), reach, 40)) {
                    continue;
                }
                return false;
            }
            open.extend([(level - 1, 2 * i), (level - 1, 2 * i + 1)]);
        }
        true
    }
}

/// The lines a boundary is read against, as shares of the period: the seam,
/// then those farthest from the ones before.
const ACROSS: [f64; 8] = [0.0, 0.5, 0.25, 0.75, 0.125, 0.625, 0.375, 0.875];

/// How far round a pole an edge that comes to it may turn over the way it has
/// left, as a share of what lies between it and the other edge.
const MOST_TURN: f64 = 1.0 / 64.0;

/// How near a pole a vertex is put on it, as a share of how far from it the
/// nearer of the vertex's two edges ends.
const ON_VERTEX: f64 = 1.0 / 64.0;

/// How far a sample's foot may stand off the boundary it was taken from.
const SLACK: f64 = 2e-7;

/// The most points read between the samples of one face.
const MOST_BETWEEN: usize = 1024;

#[cfg(test)]
thread_local! {
    /// Points read between samples by the test's thread.
    pub(super) static READ_BETWEEN: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// A side of a carrier that is one point.
#[derive(Clone, Copy)]
struct Pole {
    /// The parameter across the side: its value there and on the far side.
    at: f64,
    far: f64,
    point: Point3,
}

/// The sides along `axis` whose control points lie within `reach` of one
/// point.
fn poles(surface: &NurbsSurface, axis: usize, reach: f64) -> impl Iterator<Item = Pole> + '_ {
    let net = surface.control_points();
    let (low, high) = if axis == 0 {
        surface.domain_v()
    } else {
        surface.domain_u()
    };
    [(low, high, false), (high, low, true)]
        .into_iter()
        .filter_map(move |(at, far, last)| {
            let side: Vec<Point3> = if axis == 0 {
                let of = |row: &Vec<Point3>| if last { row.last() } else { row.first() }.copied();
                net.iter().filter_map(of).collect()
            } else {
                if last { net.last() } else { net.first() }?.clone()
            };
            let point = *side.first()?;
            side.iter()
                .all(|&p| (p - point).length() <= reach)
                .then_some(Pole { at, far, point })
        })
}

/// Points of a carrier inside its knot spans, from where a projection that
/// missed may start again.
///
/// At a knot the carrier's speed is the next span's, so a step from there for
/// a point on the other side may pass over it. At a pole the carrier does not
/// move along the side at all, and a step that lands there never leaves it.
pub(super) struct InsideSpans {
    /// The parameters tried along each axis.
    places: [Vec<f64>; 2],
    points: Vec<(Chart, Point3)>,
}

impl InsideSpans {
    /// Places tried in each knot span, and the most points kept.
    const PLACES: u32 = 4;
    const MOST: usize = 1 << 14;

    pub(super) fn new(surface: &NurbsSurface) -> Self {
        let places = [surface.knots_u(), surface.knots_v()].map(|knots| {
            let spans = knots.windows(2).filter(|pair| pair[0] < pair[1]);
            let inside = |pair: &[f64]| {
                let (from, width) = (pair[0], pair[1] - pair[0]);
                (0..Self::PLACES)
                    .map(move |k| width.fma((f64::from(k) + 0.5) / f64::from(Self::PLACES), from))
            };
            spans.flat_map(inside).collect::<Vec<f64>>()
        });
        let mut points = Vec::new();
        if places[0].len().saturating_mul(places[1].len()) <= Self::MOST {
            for &u in &places[0] {
                let row = places[1].iter().map(|&v| ((u, v), surface.evaluate(u, v)));
                points.extend(row);
            }
        }
        Self { places, points }
    }

    /// The nearest of the points to `p`, and beside each pole the places as far
    /// from the pole as `p` that are nearer to it than those next to them.
    pub(super) fn seeds(&self, surface: &NurbsSurface, p: Point3) -> Vec<Chart> {
        let off = |&(_, q): &(Chart, Point3)| (q - p).length_squared();
        let nearest = self.points.iter().min_by(|a, b| off(a).total_cmp(&off(b)));
        let mut seeds: Vec<Chart> = nearest.map(|&(at, _)| at).into_iter().collect();
        for (axis, places) in self.places.iter().enumerate() {
            for pole in poles(surface, axis, Tolerance::new().linear) {
                let away = (p - pole.point).length();
                let across = |along: f64| {
                    let (mut near, mut far) = (pole.at, pole.far);
                    for _ in 0..40 {
                        let middle = f64::midpoint(near, far);
                        let (u, v) = chart(axis, along, middle);
                        if (surface.evaluate(u, v) - pole.point).length() < away {
                            near = middle;
                        } else {
                            far = middle;
                        }
                    }
                    f64::midpoint(near, far)
                };
                let Some(level) = places.first().map(|&along| across(along)) else {
                    continue;
                };
                // The way from the pole, as a slanted cone's rulings are not
                // equally long.
                let off = |along: f64| {
                    let (u, v) = chart(axis, along, level);
                    let from = surface.evaluate(u, v) - pole.point;
                    let to = from * (away / from.length());
                    ((pole.point + to) - p).length_squared()
                };
                let offs: Vec<f64> = places.iter().map(|&along| off(along)).collect();
                let count = offs.len();
                let nearest = (0..count).min_by(|&a, &b| offs[a].total_cmp(&offs[b]));
                // Where the pole's sides lie close together, the nearest place
                // may be across from the point.
                let across_from = (0..count).filter(|&i| {
                    let (before, after) = (offs[(i + count - 1) % count], offs[(i + 1) % count]);
                    nearest != Some(i) && offs[i] < before && offs[i] <= after
                });
                let along = nearest.into_iter().chain(across_from).take(4);
                seeds.extend(along.map(|i| chart(axis, places[i], across(places[i]))));
            }
        }
        seeds
    }
}

/// A corner of a wire's outline.
struct Corner<'a> {
    at: Chart,
    /// Whether an edge starts there, or stops short of the next one.
    starts: bool,
    /// Whether the outline runs on along a side of the carrier.
    straight: bool,
    /// The gap it is on the near side of.
    gap: Option<&'a Gap>,
    /// The sample it is, but for the near side of a gap.
    sample: Option<usize>,
}

/// Where a loop comes to a pole its samples stop short of: the one at `at` of
/// `axis`, over the gap after corner `last`.
#[derive(Clone, Copy)]
struct Tip {
    axis: usize,
    at: f64,
    last: usize,
}

impl Tip {
    fn same_pole(&self, other: &Self) -> bool {
        self.axis == other.axis && self.at.total_cmp(&other.at).is_eq()
    }
}

/// Which way round a closed carrier a boundary runs from one sample to the
/// next.
///
/// Two samples lie on a closed parameter in two ways, one over its seam. The
/// boundary between them stays near their chord, so where a line across the
/// carrier keeps clear of that chord, the boundary does not cross the line,
/// and it runs the one way that does not either. A shorter way in the
/// parameter tells nothing: knots may put most of the period on a sliver of
/// the carrier.
struct Rounds<'a> {
    surface: &'a NurbsSurface,
    period: [Option<f64>; 2],
    domain: UvBounds,
    gaps: &'a [Gap],
    project: &'a dyn Fn(Point3) -> Chart,
    between: Between<'a>,
    lines: [[std::cell::OnceCell<Option<AcrossLine>>; ACROSS.len()]; 2],
    /// Points read between samples so far.
    spent: std::cell::Cell<usize>,
}

impl<'a> Rounds<'a> {
    fn new(
        surface: &'a NurbsSurface,
        carrier: &'a ClosedCarrier,
        domain: UvBounds,
        project: &'a dyn Fn(Point3) -> Chart,
        between: Between<'a>,
    ) -> Self {
        Self {
            surface,
            period: carrier.period,
            domain,
            gaps: &carrier.gaps,
            project,
            between,
            lines: std::array::from_fn(|_| std::array::from_fn(|_| std::cell::OnceCell::new())),
            spent: std::cell::Cell::new(0),
        }
    }

    /// The whole periods to take off the plain difference of two samples
    /// along `axis`; `None` where no line across tells the way.
    fn turns(&self, axis: usize, from: Chart, to: Chart, depth: u32) -> Option<f64> {
        let period = self.period[axis]?;
        let start = [self.domain.0, self.domain.1][axis].0;
        let [a, b] = [from, to].map(|(u, v)| self.surface.evaluate(u, v));
        let (x, y) = (read(from, axis), read(to, axis));
        // A sampled arc bows off its chord by far less than this.
        let reach = (b - a).length().fma(0.125, SLACK);
        for (share, line) in ACROSS.iter().zip(&self.lines[axis]) {
            let line = line
                .get_or_init(|| AcrossLine::new(self.surface, axis, period.fma(*share, start)))
                .as_ref()?;
            if line.clear_of(a, b, reach) {
                let crossed = x.min(y) < line.at && line.at < x.max(y);
                return Some(if crossed { (y - x).signum() } else { 0.0 });
            }
        }
        if depth == 0 || self.spent.get() >= MOST_BETWEEN {
            return None;
        }
        self.spent.set(self.spent.get() + 1);
        #[cfg(test)]
        READ_BETWEEN.with(|n| n.set(n.get() + 1));
        let middle = (self.between)(from, to);
        // A foot farther off than that is not between them.
        let foot = self.surface.evaluate(middle.0, middle.1);
        if (foot - (a + (b - a) * 0.5)).length() > reach {
            return None;
        }
        let halves = [
            self.turns(axis, from, middle, depth - 1)?,
            self.turns(axis, middle, to, depth - 1)?,
        ];
        Some(halves[0] + halves[1])
    }

    /// The corners of a sampled wire, with the end of every edge that stops
    /// short of the next one put in before the sample that one starts at.
    fn corners(
        &self,
        wire: usize,
        samples: &[Chart],
        junctions: &[usize],
        sides: &[usize],
    ) -> Vec<Corner<'a>> {
        let marked = |at: &[usize]| {
            let mut marks = vec![false; samples.len()];
            for &i in at {
                if let Some(mark) = marks.get_mut(i) {
                    *mark = true;
                }
            }
            marks
        };
        let (starts, straight) = (marked(junctions), marked(sides));
        let mut gaps = vec![None; samples.len()];
        for gap in self.gaps.iter().filter(|gap| gap.wire == wire) {
            // The sampler marks one start for each edge, in their order.
            let start = junctions.get(gap.next).copied();
            let start = start.filter(|&i| gap.edges == junctions.len() && i < samples.len());
            if let Some(i) = start {
                let stands = self.surface.evaluate(samples[i].0, samples[i].1);
                if (stands - gap.ends[1].0).length() <= gap.stated.max(SLACK) {
                    gaps[i] = Some(gap);
                }
            }
        }
        let mut corners = Vec::with_capacity(samples.len() + 2);
        for (i, &at) in samples.iter().enumerate() {
            if let Some(gap) = gaps[i] {
                corners.push(Corner {
                    at: (self.project)(gap.ends[0].0),
                    starts: true,
                    straight: false,
                    gap: Some(gap),
                    sample: None,
                });
            }
            corners.push(Corner {
                at,
                starts: starts[i],
                straight: straight[i],
                gap: None,
                sample: Some(i),
            });
        }
        corners
    }

    /// Whether both edges at a gap, run on in the carrier's own parameters,
    /// come to the side at `at` that is a pole.
    ///
    /// Every line to the pole holds its place round it, however the carrier
    /// bends or slants. One that passes beside it turns round it, by its miss
    /// over how far from the pole it ends. Kept from the pole, two edges that
    /// do come to it lose the wedge between them; taken there past a corner of
    /// their own, they gain one as wide as they turn. So each may turn by only
    /// a small share of the way from one to the other.
    fn comes_to(&self, gap: &Gap, axis: usize, at: f64) -> bool {
        let Some(period) = self.period[axis] else {
            return false;
        };
        let beside = |x: f64| (x / period).round().fma(-period, x);
        let [one, other] = gap.ends.map(|(end, back)| [end, back].map(self.project));
        let apart = beside(read(other[0], axis) - read(one[0], axis)).abs();
        let most = MOST_TURN * apart.min(0.125 * period);
        [one, other].into_iter().all(|[end, back]| {
            let [end_height, back_height] = [end, back].map(|p| read(p, 1 - axis));
            // The way left, over the way from the point farther back.
            let onward = (at - end_height) / (end_height - back_height);
            let turn = beside(read(end, axis) - read(back, axis)) * onward;
            onward > 0.0 && turn.abs() <= most
        })
    }

    /// The gaps at which a loop comes to a pole, the one that closes it last.
    ///
    /// `untold` are the gaps over which no line tells the way, and `round` says
    /// that the ways told do not close the loop: it goes round a pole, which it
    /// has to come to over one gap alone. `None` where that is not told apart.
    ///
    /// A loop that closes is whole as it stands. Its edges may still come to a
    /// pole they stop short of, and it is taken there to keep the tip, to each
    /// pole over one gap.
    fn tips(&self, corners: &[Corner<'_>], untold: &[usize], round: bool) -> Option<Vec<Tip>> {
        let mut held = Vec::new();
        for axis in (0..2).filter(|&axis| self.period[axis].is_some()) {
            for pole in poles(self.surface, axis, 0.5 * SLACK) {
                for (last, corner) in corners.iter().enumerate() {
                    if let Some(gap) = corner.gap.filter(|gap| gap.holds(pole.point)) {
                        // Where the edges meet is told by the vertex if it is
                        // put on the pole, and by how they run if it is not.
                        let comes = gap.stands_on(pole.point) || self.comes_to(gap, axis, pole.at);
                        let at = pole.at;
                        held.push((Tip { axis, at, last }, comes));
                    }
                }
            }
        }
        let come: Vec<Tip> = held.iter().filter(|t| t.1).map(|t| t.0).collect();
        let closing = match untold {
            [] if !round => None,
            [] if come.is_empty() => Some(held.iter().map(|t| t.0).collect::<Vec<_>>()),
            [] => Some(come.clone()),
            &[gap] => {
                // Where the vertex holds two poles, the one its edges come to.
                let over = held.iter().filter(|t| t.0.last == gap);
                let sure = over.clone().any(|t| t.1);
                Some(over.filter(|t| t.1 || !sure).map(|t| t.0).collect())
            }
            _ => return None,
        };
        let closing = match closing.as_deref() {
            None => None,
            Some(&[one]) => Some(one),
            Some(_) => return None,
        };
        // One gap for each pole, and one pole for each gap.
        let apart = |a: &Tip, b: &Tip| a.last != b.last && !a.same_pole(b);
        let alone = |tip: &Tip| come.iter().filter(|t| !apart(t, tip)).count() == 1;
        let mut tips: Vec<Tip> = come
            .iter()
            .filter(|&tip| {
                closing
                    .as_ref()
                    .map_or_else(|| alone(tip), |one| apart(one, tip))
            })
            .filter(|&tip| closing.is_none() || alone(tip))
            .copied()
            .collect();
        tips.extend(closing);
        Some(tips)
    }

    /// Lift neighbouring samples by the carrier's periods. `None` unless the
    /// way between each two is told, and the loop closes on its first sample
    /// without going round the carrier and spans at most one turn, so each
    /// slice represents the face once. `junctions` are the samples edges
    /// start at, `sides` those of edges along the carrier's own sides, which
    /// run straight in its parameters.
    ///
    /// A sample on a pole has no parameter of its own. The boundary comes to
    /// the pole at one and leaves it at another, and the way between them is
    /// the one that closes the loop, which tells it for one visit only. Such
    /// a loop counts as moved: read as projected, it cuts the pole off.
    ///
    /// Edges may also stop short of a pole and meet there at a vertex that
    /// bridges their gap by its tolerance ([`Self::tips`]), however they turn
    /// where the vertex is put on the pole itself. Where they end at
    /// one point they do not, however loose the vertex: that is a corner
    /// beside the pole.
    fn lift(
        &self,
        wire: usize,
        samples: &[Chart],
        junctions: &[usize],
        sides: &[usize],
    ) -> Option<LiftedLoop> {
        let corners = self.corners(wire, samples, junctions, sides);
        let count = corners.len();
        let domain = [self.domain.0, self.domain.1];
        for (axis, period) in self.period.iter().enumerate() {
            let inside = |corner: &Corner<'_>| {
                let x = read(corner.at, axis);
                x.is_finite()
                    && (period.is_none() || (domain[axis].0..=domain[axis].1).contains(&x))
            };
            if !corners.iter().all(inside) {
                return None;
            }
        }
        // The one run of corners on a pole, and where: the boundary is read
        // from past it round to before it.
        let mut pole = None;
        let mut on_pole = vec![false; count];
        for axis in (0..2).filter(|&axis| self.period[axis].is_some()) {
            for Pole { at, point, .. } in poles(self.surface, axis, 0.5 * SLACK) {
                let mut met = false;
                for (corner, on) in corners.iter().zip(&mut on_pole) {
                    let (u, v) = corner.at;
                    if (self.surface.evaluate(u, v) - point).length() <= SLACK {
                        (met, *on) = (true, true);
                    }
                }
                if met && pole.replace((axis, at)).is_some() {
                    return None;
                }
            }
        }
        // The turns from each corner to the next.
        let mut steps = [vec![0.0; count], vec![0.0; count]];
        let (mut untold, mut round) = (Vec::new(), false);
        for (axis, steps) in steps.iter_mut().enumerate() {
            if self.period[axis].is_none() {
                continue;
            }
            for (i, step) in steps.iter_mut().enumerate() {
                let next = (i + 1) % count;
                if on_pole[i] || on_pole[next] || corners[i].straight {
                    continue;
                }
                match self.turns(axis, corners[i].at, corners[next].at, 16) {
                    Some(turns) => *step = turns,
                    // Beside a pole the way over a gap may be the way round.
                    None if pole.is_none() && corners[i].gap.is_some() => untold.push(i),
                    None => return None,
                }
            }
            round |= pole.is_none() && steps.iter().sum::<f64>() != 0.0;
        }
        let mut tips = self.tips(&corners, &untold, round)?;
        tips.retain(|tip| {
            pole.is_none_or(|(axis, at)| tip.axis != axis || tip.at.total_cmp(&at).is_ne())
        });
        let first = if pole.is_some() {
            let leaves = (0..count).filter(|&i| on_pole[i] && !on_pole[(i + 1) % count]);
            let &[last] = leaves.collect::<Vec<_>>().as_slice() else {
                return None;
            };
            last + 1
        } else {
            // Any gap may close a loop that closes as it stands.
            tips.pop().map_or(0, |tip| {
                pole = Some((tip.axis, tip.at));
                tip.last + 1
            })
        };
        let kept: Vec<usize> = (0..count)
            .map(|k| (first + k) % count)
            .take_while(|&i| !on_pole[i])
            .collect();
        if kept.len() < 3 {
            return None;
        }
        // A loop that comes to a pole on its way, and closes over another, may
        // pass that pole on either side: no line tells, and the two ways bound
        // what the other leaves out. Only one has the face on its left, as
        // every outer wire does, and every hole on its right.
        let choices: &[f64] = match tips.as_slice() {
            [] => &[0.0],
            [_] => &[0.0, 1.0, -1.0],
            _ => return None,
        };
        let mut found = None;
        for &extra in choices {
            let Some(way) = self.walk(&corners, &kept, &steps, (pole, &tips), extra) else {
                continue;
            };
            let left = signed_area(&way.points) * if wire == 0 { 1.0 } else { -1.0 };
            if !tips.is_empty() && left <= 0.0 {
                continue;
            }
            if found.replace(way).is_some() {
                return None;
            }
        }
        found
    }

    /// The loop through the corners `kept`, each lifted by the turns taken up
    /// to it, with a run along the side of each pole: over the gaps `tips`
    /// tells, with `extra` turns more than the line over each, and from the last
    /// corner to the first over the one that closes it. `None` where it goes
    /// round more of the carrier than there is.
    fn walk(
        &self,
        corners: &[Corner<'_>],
        kept: &[usize],
        steps: &[Vec<f64>; 2],
        (closing, tips): (Option<(usize, f64)>, &[Tip]),
        extra: f64,
    ) -> Option<LiftedLoop> {
        let mut points: Vec<[f64; 2]> = Vec::with_capacity(kept.len() + 2 * tips.len() + 2);
        let mut samples = Vec::with_capacity(points.capacity());
        let mut starts = Vec::new();
        let mut moved = closing.is_some() || !tips.is_empty();
        let mut turns = [0.0; 2];
        for (k, &i) in kept.iter().enumerate() {
            let lifted = |i: usize, turns: &[f64; 2]| {
                let mut at = [corners[i].at.0, corners[i].at.1];
                for axis in 0..2 {
                    if let Some(period) = self.period[axis] {
                        at[axis] = turns[axis].fma(period, at[axis]);
                    }
                }
                at
            };
            if corners[i].starts {
                starts.push(points.len());
            }
            let here = lifted(i, &turns);
            points.push(here);
            samples.push(corners[i].sample);
            let Some(&next) = kept.get(k + 1) else {
                break;
            };
            let over = tips.iter().find(|tip| tip.last == i);
            for axis in 0..2 {
                turns[axis] -= steps[axis][i];
                if over.is_some_and(|tip| tip.axis == axis) {
                    turns[axis] -= extra;
                }
                moved |= turns[axis] != 0.0;
            }
            if let Some(tip) = over {
                for along in [here[tip.axis], lifted(next, &turns)[tip.axis]] {
                    let (u, v) = chart(tip.axis, along, tip.at);
                    starts.push(points.len());
                    points.push([u, v]);
                }
                samples.resize(points.len(), None);
            }
        }
        if let Some((axis, at)) = closing {
            let ends = [points[points.len() - 1][axis], points[0][axis]];
            for along in ends {
                let (u, v) = chart(axis, along, at);
                starts.push(points.len());
                points.push([u, v]);
            }
        }
        samples.resize(points.len(), None);
        let mut bounds = [(0.0, 0.0); 2];
        for (axis, extent) in bounds.iter_mut().enumerate() {
            let along = points.iter().map(|p| p[axis]);
            *extent = along.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                (lo.min(x), hi.max(x))
            });
            if self.period[axis].is_some_and(|period| {
                extent.1 - extent.0 > period * (1.0 + ISO_EDGE_PARAMETER_TOLERANCE)
            }) {
                return None;
            }
        }
        Some(LiftedLoop {
            points: points.into_iter().map(|[u, v]| Point2::new(u, v)).collect(),
            samples,
            poles: tips
                .iter()
                .map(|tip| (tip.axis, tip.at))
                .chain(closing)
                .collect(),
            junctions: starts,
            bounds: (bounds[0], bounds[1]),
            moved,
        })
    }
}

/// The area a lifted loop encloses, positive where it lies on the left, read
/// about its first point: products of parameters 2^25 from zero round a small
/// loop away.
fn signed_area(points: &[Point2]) -> f64 {
    let Some(&first) = points.first() else {
        return 0.0;
    };
    let twice: f64 = points
        .windows(2)
        .map(|pair| {
            let (a, b) = (pair[0] - first, pair[1] - first);
            a.x() * b.y() - b.x() * a.y()
        })
        .sum();
    0.5 * twice
}

/// A lifted loop's points and the poles it comes to, as a `Trace` holds them.
pub(super) type StationedLoop = (Vec<super::nurbs_green::Station>, Vec<(usize, f64)>);

/// A face's loops as they lie on a closed carrier, the outer one first, each
/// of `samples` a wire's projected samples with where its edges start and
/// which of them run along a side of the carrier. `None` where a loop cannot be
/// lifted.
pub(super) fn lifted_stations(
    surface: &NurbsSurface,
    carrier: &ClosedCarrier,
    project: &dyn Fn(Point3) -> Chart,
    between: Between<'_>,
    samples: &[(&[Chart], &[usize], &[usize])],
) -> Option<Vec<StationedLoop>> {
    let domain = (surface.domain_u(), surface.domain_v());
    let rounds = Rounds::new(surface, carrier, domain, project, between);
    samples
        .iter()
        .enumerate()
        .map(|(wire, (samples, junctions, sides))| {
            let lifted = rounds.lift(wire, samples, junctions, sides)?;
            let stations = lifted.points.iter().zip(lifted.samples);
            let stations = stations.map(|(p, sample)| super::nurbs_green::Station {
                at: [p.x(), p.y()],
                sample,
            });
            Some((stations.collect(), lifted.poles))
        })
        .collect()
}

pub(super) struct LiftedNurbsTrim {
    boundary: UvLoop,
    pockets: Vec<UvLoop>,
    bounds: UvBounds,
    period: [Option<f64>; 2],
}

impl LiftedNurbsTrim {
    /// The face's region with every wire lifted, or `None` when it or a hole
    /// cannot be lifted, or when a hole lies in no one image of the region.
    ///
    /// `None` as well where the outer wire meets no seam (its samples are then
    /// their own images) and every closed parameter closes after `2π`: the
    /// trimmed rule reads such a chart by whole turns. On any other a turn is
    /// no period, and the rule would take what lies `2π` apart for one place.
    ///
    /// A seam-aligned ruling can move from one end of the native window to
    /// the other without widening the bounds. Use the sample's turn to
    /// decide whether the outline needed lifting.
    pub(super) fn new(
        topo: &Topology,
        (face, surface): (FaceId, &NurbsSurface),
        outline: &Outline,
        project: &dyn Fn(Point3) -> Chart,
        between: Between<'_>,
        carrier: &ClosedCarrier,
        domain: UvBounds,
    ) -> Result<Option<Self>, CheckError> {
        let period = carrier.period;
        let rounds = Rounds::new(surface, carrier, domain, project, between);
        let outer = rounds.lift(0, &outline.points, &outline.junctions, &outline.sides);
        let turns = |period: f64| (period - std::f64::consts::TAU).abs() <= 1e-12;
        let by_turns = period.into_iter().flatten().all(turns);
        let Some(outer) = outer.filter(|outer| outer.moved || !by_turns) else {
            return Ok(None);
        };
        if signed_area(&outer.points).abs() <= DEGENERATE_UV_AREA {
            return Ok(None);
        }
        let mut bounds = outer.bounds;
        let mut boundary = UvLoop::new(outer.points, false, false);
        boundary.mark_junctions(&outer.junctions);
        let mut pockets = Vec::new();
        let wires = topo.face(face)?.inner_wires();
        for (wire, (hole, junctions)) in
            crate::util::face_hole_polygons_curve_sampled_with_junctions(
                topo,
                face,
                &|_| TRIM_SAMPLES,
                TRIM_SAMPLES,
            )?
        {
            let samples: Vec<_> = hole.into_iter().map(project).collect();
            let wire = wires.iter().position(|&w| w == wire).map_or(0, |i| i + 1);
            let Some(hole) = rounds.lift(wire, &samples, &junctions, &[]) else {
                return Ok(None);
            };
            // The one image of the hole that lies in the region's window.
            let beside = |axis: usize, (lo, hi): (f64, f64), (from, to): (f64, f64)| {
                let Some(period) = period[axis] else {
                    return Some(0.0);
                };
                let turns = ((f64::midpoint(from, to) - f64::midpoint(lo, hi)) / period).round();
                let slack = period * ISO_EDGE_PARAMETER_TOLERANCE;
                let shift = turns * period;
                (from - slack <= lo + shift && hi + shift <= to + slack).then_some(shift)
            };
            let (Some(du), Some(dv)) = (
                beside(0, hole.bounds.0, bounds.0),
                beside(1, hole.bounds.1, bounds.1),
            ) else {
                return Ok(None);
            };
            let moved = hole.points.iter();
            let moved = moved.map(|p| Point2::new(p.x() + du, p.y() + dv));
            let mut pocket = UvLoop::new(moved.collect(), false, false);
            pocket.mark_junctions(&hole.junctions);
            pockets.push(pocket);
        }
        // Allow seam endpoints projected on slightly different parameters to
        // close the loop, but integrate at most one copy of each.
        if let Some(period) = period[0] {
            bounds.0.1 = bounds.0.1.min(bounds.0.0 + period);
        }
        if let Some(period) = period[1] {
            bounds.1.1 = bounds.1.1.min(bounds.1.0 + period);
        }
        Ok(Some(Self {
            boundary,
            pockets,
            bounds,
            period,
        }))
    }

    pub(super) fn integrate<const AREA_ONLY: bool>(
        self,
        surface: &NurbsSurface,
        rule: IntegrationRule<'_>,
        sign: f64,
        scale: PatchScale,
    ) -> Result<FaceContribution, CheckError> {
        // Each window is back in the knot domain. Quadrature must see the
        // actual knot spans on either side of the seam, since a NURBS
        // evaluator clamps an out-of-domain parameter.
        let windows = |axis: usize, (lo, hi): (f64, f64), (from, to): (f64, f64)| {
            let Some(period) = self.period[axis] else {
                return [Some((lo, hi, 0.0)), None];
            };
            let shift = ((lo - from) / period).floor() * period;
            let seam = to + shift;
            let first = (
                (lo - shift).max(from),
                (hi.min(seam) - shift).min(to),
                shift,
            );
            let second = (from, (from + (hi - seam)).min(to), shift + period);
            [Some(first), (hi > seam).then_some(second)]
        };
        let across = windows(1, self.bounds.1, surface.domain_v());
        let mut sum: Option<FaceContribution> = None;
        let mut total_flux = None;
        for (u0, u1, du) in windows(0, self.bounds.0, surface.domain_u())
            .into_iter()
            .flatten()
        {
            for (v0, v1, dv) in across.into_iter().flatten() {
                let moved = |loop_: &UvLoop| {
                    let mut loop_ = loop_.clone();
                    for p in &mut loop_.points {
                        *p = Point2::new(p.x() - du, p.y() - dv);
                    }
                    loop_
                };
                let boundary = moved(&self.boundary);
                let pockets: Vec<_> = self.pockets.iter().map(moved).collect();
                let flux = std::cell::Cell::new(None);
                let part = integrate_parametric::<_, AREA_ONLY>(
                    surface,
                    (u0, u1),
                    (v0, v1),
                    IntegrationRule {
                        flux: rule.flux.map(|_| &flux),
                        ..rule
                    },
                    sign,
                    &UvTrim::new(Some(&boundary), &pockets, &[], false),
                    scale,
                )?;
                if let Some(sum) = &mut sum {
                    add_contribution(sum, &part);
                    total_flux = total_flux.zip(flux.get()).map(|(a, b)| a + b);
                } else {
                    sum = Some(part);
                    total_flux = flux.get();
                }
            }
        }
        if let Some(flux) = total_flux {
            rule.record_flux(flux);
        }
        sum.ok_or_else(|| CheckError::IntegrationFailed("a face with no window".into()))
    }
}
