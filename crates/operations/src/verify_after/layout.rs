//! The accuracy two bodies are compared at, and the comparison of their
//! edge layouts.
//!
//! [`Agreement`] gives every point its own allowance: the kernel's linear
//! tolerance doubled, or twice the looser tolerance a vertex or edge of
//! either body states, plus a few roundings of the bodies' largest
//! coordinate. An entity lends its tolerance only to points it can touch:
//! those whose distance to it, read as an upper bound from its pieces (in
//! closed form for segments and arcs, from points of the curve otherwise),
//! is within twice that tolerance and the base allowance. Boxes only rule
//! entities out. One loose entity loosens the comparison only along itself,
//! never over the rest of its box (a loose rim around an imprint it
//! encloses).
//!
//! [`layout_gap`] reads each body's edges as pieces: straight segments
//! (lines, and degree-1 rational curves between their control points),
//! circular arcs, and other curves read whole. A piece of one body is
//! covered by the other's when one of these certified rules holds over it,
//! after halving it as often as needed:
//!
//! - a segment whose two ends lie within the allowance of one segment of
//!   the other (distance to a segment is convex along a segment);
//! - an arc whose carrier lies within a closed-form distance of one arc of
//!   the other's, and whose angular range, carried into that arc's frame,
//!   stays inside its range;
//! - a piece whose midpoint lies within the allowance of the other less the
//!   radius of a ball holding the whole piece (half a segment, the chord of
//!   an arc's half);
//! - any other curve only by the same curve, bit for bit, over a parameter
//!   range the other's pieces of that curve cover.
//!
//! The other's pieces are found through certified boxes (end points,
//! centre and radius, control hulls), never samples. A piece no rule covers
//! after a bounded number of halvings disagrees, as does a piece whose end
//! is certainly farther than its allowance from the other.

use std::f64::consts::TAU;

use remus_math::compact_sort::CompactSort;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::{solid_edges, solid_vertices};
use remus_topology::solid::SolidId;

use super::{Disagreement, SURFACE_ABS, chain_vertices, disagree};

/// Roundings of the bodies' largest coordinate the allowance adds for the
/// arithmetic of two constructions and of the distance readings.
const AGREEMENT_ULPS: f64 = 1024.0;
/// Halvings of one piece before it counts as uncovered.
const MAX_DEPTH: u32 = 64;
/// Pieces one layout comparison may read before it gives up (and
/// disagrees).
const WORK: usize = 1 << 18;
/// Points a curve read whole is sampled at for an upper bound on the
/// distance to it (every sample is a point of the curve).
const CURVE_SAMPLES: usize = 64;
/// Golden-section steps refining the nearest sample.
const GOLDEN_STEPS: usize = 64;

/// An axis-aligned box: low and high corners.
type Bounds = ([f64; 3], [f64; 3]);

fn around(point: Point3, radius: f64) -> Bounds {
    (point.0.map(|v| v - radius), point.0.map(|v| v + radius))
}

fn grown((low, high): Bounds, pad: f64) -> Bounds {
    (low.map(|v| v - pad), high.map(|v| v + pad))
}

fn bounds_of(points: impl IntoIterator<Item = Point3>) -> Bounds {
    let mut low = [f64::INFINITY; 3];
    let mut high = [f64::NEG_INFINITY; 3];
    for point in points {
        for axis in 0..3 {
            low[axis] = low[axis].min(point.0[axis]);
            high[axis] = high[axis].max(point.0[axis]);
        }
    }
    (low, high)
}

fn overlaps(a: &Bounds, b: &Bounds) -> bool {
    (0..3).all(|axis| a.0[axis] <= b.1[axis] && b.0[axis] <= a.1[axis])
}

/// `value` rounded up by a few roundings of itself.
fn up(value: f64) -> f64 {
    (8.0 * f64::EPSILON).mul_add(value, value)
}

/// A box holding the whole curve (past its trim): the end points of a line,
/// a ball about a circle's or ellipse's centre, a rational curve's control
/// hull when its weights are positive; `None` for hyperbolas, parabolas and
/// other weights.
fn curve_bounds(curve: &EdgeCurve, start: Point3, end: Point3) -> Option<Bounds> {
    match curve {
        EdgeCurve::Line => Some(bounds_of([start, end])),
        EdgeCurve::Circle(circle) => Some(around(circle.center(), up(circle.radius()))),
        EdgeCurve::Ellipse(ellipse) => Some(around(
            ellipse.center(),
            up(ellipse.semi_major().max(ellipse.semi_minor())),
        )),
        EdgeCurve::NurbsCurve(nurbs) => nurbs
            .weights()
            .iter()
            .all(|&w| w.is_finite() && w > 0.0)
            .then(|| bounds_of(nurbs.control_points().iter().copied())),
        EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_)
        | EdgeCurve::PerpendicularCylinderSection(_) => None,
    }
}

/// One vertex or edge of a body that states a looser accuracy than the
/// kernel's: its tolerance, its pieces (a vertex as a segment of no length),
/// how far from them a point may lie and still take the looser allowance,
/// and a box holding every such point (`None` when some piece has no
/// certified box).
struct LooseEntity<'a> {
    tolerance: f64,
    pieces: Vec<Piece<'a>>,
    reach: f64,
    reach_box: Option<Bounds>,
}

/// Every loose entity of one body: each vertex and edge with a tolerance
/// above half the kernel's band. An edge whose pieces cannot be read
/// loosens nothing.
struct LooseEntities<'a> {
    entities: Vec<LooseEntity<'a>>,
}

impl<'a> LooseEntities<'a> {
    fn new(topo: &'a Topology, solid: SolidId, base: f64) -> Result<Self, Disagreement> {
        let mut entities = Vec::new();
        let mut push = |tolerance: f64, pieces: Vec<Piece<'a>>| {
            let reach = 2.0f64.mul_add(tolerance, base);
            let reach_box = pieces
                .iter()
                .map(|piece| piece.bounds)
                .collect::<Option<Vec<Bounds>>>()
                .map(|boxes| {
                    let union = boxes.iter().fold(
                        ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]),
                        |(low, high), (box_low, box_high)| {
                            (
                                [0, 1, 2].map(|axis| low[axis].min(box_low[axis])),
                                [0, 1, 2].map(|axis| high[axis].max(box_high[axis])),
                            )
                        },
                    );
                    grown(union, up(reach))
                });
            entities.push(LooseEntity {
                tolerance,
                pieces,
                reach,
                reach_box,
            });
        };
        for vertex in solid_vertices(topo, solid)? {
            let data = topo.vertex(vertex)?;
            let tolerance = data.tolerance();
            if 2.0 * tolerance > SURFACE_ABS {
                let point = data.point();
                push(
                    tolerance,
                    vec![Piece {
                        shape: Shape::Segment(point, point),
                        bounds: Some(bounds_of([point])),
                    }],
                );
            }
        }
        for edge in solid_edges(topo, solid)? {
            let data = topo.edge(edge)?;
            let Some(tolerance) = data.tolerance().filter(|&t| 2.0 * t > SURFACE_ABS) else {
                continue;
            };
            let start = topo.vertex(data.start())?.point();
            let end = topo.vertex(data.end())?.point();
            if let Ok(pieces) = edge_pieces(data, start, end) {
                push(tolerance, pieces);
            }
        }
        Ok(Self { entities })
    }

    /// The loosest tolerance stated by an entity that every point of the
    /// ball about `centre` of `radius` certainly lies within reach of (an
    /// upper bound on the distance from the centre to one of its pieces,
    /// plus the radius, at most its reach); zero where none does. A box
    /// only rules entities out, never in.
    fn over(&self, centre: Point3, radius: f64) -> f64 {
        let ball = around(centre, radius);
        self.entities.iter().fold(0.0, |loosest, entity| {
            if entity.tolerance <= loosest
                || entity
                    .reach_box
                    .is_some_and(|reach_box| !overlaps(&reach_box, &ball))
            {
                return loosest;
            }
            let touches = entity
                .pieces
                .iter()
                .any(|piece| up(piece.distance(centre) + radius) <= entity.reach);
            if touches { entity.tolerance } else { loosest }
        })
    }
}

/// The accuracy two bodies are compared at, point by point (see the module
/// docs).
pub(super) struct Agreement<'a> {
    rounding: f64,
    loose: [LooseEntities<'a>; 2],
}

impl<'a> Agreement<'a> {
    pub(super) fn new(
        a_topo: &'a Topology,
        a: SolidId,
        b_topo: &'a Topology,
        b: SolidId,
    ) -> Result<Self, Disagreement> {
        let mut extent = 0.0_f64;
        for (topo, solid) in [(a_topo, a), (b_topo, b)] {
            for vertex in solid_vertices(topo, solid)? {
                extent = topo
                    .vertex(vertex)?
                    .point()
                    .0
                    .iter()
                    .fold(extent, |extent, value| extent.max(value.abs()));
            }
            let bounds = crate::measure::solid_bounding_box(topo, solid)?;
            for value in bounds.min.0.iter().chain(bounds.max.0.iter()) {
                extent = extent.max(value.abs());
            }
        }
        let rounding = AGREEMENT_ULPS * f64::EPSILON * extent;
        if !rounding.is_finite() {
            return disagree("the agreement band is not finite");
        }
        let base = SURFACE_ABS + rounding;
        Ok(Self {
            rounding,
            loose: [
                LooseEntities::new(a_topo, a, base)?,
                LooseEntities::new(b_topo, b, base)?,
            ],
        })
    }

    /// The allowance where no entity states a looser accuracy.
    pub(super) fn base(&self) -> f64 {
        SURFACE_ABS + self.rounding
    }

    /// The allowance over every point of the ball about `centre` of
    /// `radius`.
    fn over(&self, centre: Point3, radius: f64) -> f64 {
        let tolerance = self.loose[0]
            .over(centre, radius)
            .max(self.loose[1].over(centre, radius));
        SURFACE_ABS.max(2.0 * tolerance) + self.rounding
    }

    /// The allowance at `point`.
    pub(super) fn at(&self, point: Point3) -> f64 {
        self.over(point, 0.0)
    }
}

/// A circular arc: the points `centre + radius (u cos θ + v sin θ)` for `θ`
/// in `[start, start + span]`, `u`, `v` and `normal` orthonormal.
#[derive(Debug, Clone, Copy)]
struct Arc {
    centre: Point3,
    normal: Vec3,
    u: Vec3,
    v: Vec3,
    radius: f64,
    start: f64,
    span: f64,
}

impl Arc {
    fn at(&self, angle: f64) -> Point3 {
        self.centre + self.u * (self.radius * angle.cos()) + self.v * (self.radius * angle.sin())
    }

    fn full(&self) -> bool {
        self.span >= TAU
    }

    /// The angle of `point`'s projection in the arc's frame.
    fn angle(&self, point: Point3) -> f64 {
        let w = point - self.centre;
        w.dot(self.v).atan2(w.dot(self.u))
    }

    /// The distance from `point` to the arc, in closed form.
    fn distance(&self, point: Point3) -> f64 {
        let w = point - self.centre;
        let height = w.dot(self.normal);
        let across = w - self.normal * height;
        let reach = across.length();
        if reach == 0.0 {
            return height.hypot(self.radius);
        }
        let offset = (self.angle(point) - self.start).rem_euclid(TAU);
        if self.full() || offset <= self.span {
            height.hypot(reach - self.radius)
        } else {
            (point - self.at(self.start))
                .length()
                .min((point - self.at(self.start + self.span)).length())
        }
    }
}

/// One piece of an edge.
enum Shape<'a> {
    Segment(Point3, Point3),
    Arc(Arc),
    /// A curve read whole, by its identity (its `Debug` form) and range.
    Curve {
        curve: &'a EdgeCurve,
        key: String,
        start: Point3,
        end: Point3,
        range: (f64, f64),
    },
}

struct Piece<'a> {
    shape: Shape<'a>,
    /// A box holding the piece; `None` when none is certified.
    bounds: Option<Bounds>,
}

impl Piece<'_> {
    /// Whether [`Piece::distance`] is the distance in closed form (not an
    /// upper bound from samples).
    const fn exact(&self) -> bool {
        matches!(self.shape, Shape::Segment(..) | Shape::Arc(_))
    }

    /// The distance from `point` to the piece: in closed form for segments
    /// and arcs, an upper bound (the distance to a point of the curve) for
    /// other curves.
    fn distance(&self, point: Point3) -> f64 {
        match &self.shape {
            Shape::Segment(a, b) => segment_distance(point, *a, *b),
            Shape::Arc(arc) => arc.distance(point),
            Shape::Curve {
                curve,
                start,
                end,
                range,
                ..
            } => curve_distance(curve, *start, *end, *range, point),
        }
    }
}

fn segment_distance(point: Point3, a: Point3, b: Point3) -> f64 {
    let along = b - a;
    let span = along.length_squared();
    let t = if span > 0.0 {
        ((point - a).dot(along) / span).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (point - (a + along * t)).length()
}

/// An upper bound on the distance from `point` to the curve over `range`:
/// its nearest sample, refined by golden-section steps between the samples
/// either side. Every value read is the distance to a point of the curve.
fn curve_distance(
    curve: &EdgeCurve,
    start: Point3,
    end: Point3,
    (t0, t1): (f64, f64),
    point: Point3,
) -> f64 {
    let at = |t: f64| (curve.evaluate_with_endpoints(t, start, end) - point).length();
    #[allow(clippy::cast_precision_loss)]
    let parameter = |step: usize| (t1 - t0).mul_add(step as f64 / CURVE_SAMPLES as f64, t0);
    let (mut best, mut nearest) = (f64::INFINITY, 0);
    for step in 0..=CURVE_SAMPLES {
        let distance = at(parameter(step));
        if distance < best {
            best = distance;
            nearest = step;
        }
    }
    let (mut a, mut b) = (
        parameter(nearest.saturating_sub(1)),
        parameter((nearest + 1).min(CURVE_SAMPLES)),
    );
    let ratio = 0.5 * (5.0_f64.sqrt() - 1.0);
    let (mut c, mut d) = ((b - a).mul_add(-ratio, b), (b - a).mul_add(ratio, a));
    let (mut fc, mut fd) = (at(c), at(d));
    for _ in 0..GOLDEN_STEPS {
        best = best.min(fc).min(fd);
        if fc < fd {
            b = d;
            d = c;
            fd = fc;
            c = (b - a).mul_add(-ratio, b);
            fc = at(c);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = (b - a).mul_add(ratio, a);
            fd = at(d);
        }
    }
    best.min(fc).min(fd)
}

/// The pieces of one edge (see the module docs).
fn edge_pieces(edge: &Edge, start: Point3, end: Point3) -> Result<Vec<Piece<'_>>, Disagreement> {
    let Ok((t0, t1)) = edge.strict_domain() else {
        return disagree("an edge has no authoritative parameter range");
    };
    if !(t0.is_finite() && t1.is_finite()) {
        return disagree("an edge has no finite parameter range");
    }
    let (lo, hi) = (t0.min(t1), t0.max(t1));
    let curve = edge.curve();
    let whole = || Piece {
        shape: Shape::Curve {
            curve,
            key: format!("{curve:?}"),
            start,
            end,
            range: (lo, hi),
        },
        bounds: curve_bounds(curve, start, end),
    };
    let segment = |a: Point3, b: Point3| Piece {
        shape: Shape::Segment(a, b),
        bounds: Some(bounds_of([a, b])),
    };
    Ok(match curve {
        EdgeCurve::Line => vec![segment(start, end)],
        EdgeCurve::Circle(circle) => {
            let unit = |v: Vec3| {
                let length = v.length();
                (length.is_finite() && length > 0.0).then(|| v * (1.0 / length))
            };
            let (Some(normal), Some(u), Some(v)) = (
                unit(circle.normal()),
                unit(circle.u_axis()),
                unit(circle.v_axis()),
            ) else {
                return disagree("a circle has no frame");
            };
            let arc = Arc {
                centre: circle.center(),
                normal,
                u,
                v,
                radius: circle.radius(),
                start: lo,
                span: (hi - lo).min(TAU),
            };
            vec![Piece {
                shape: Shape::Arc(arc),
                bounds: Some(around(circle.center(), up(circle.radius()))),
            }]
        }
        EdgeCurve::NurbsCurve(nurbs)
            if nurbs.degree() == 1 && nurbs.weights().iter().all(|&w| w.is_finite() && w > 0.0) =>
        {
            // Between consecutive control points (at their Greville
            // parameters, the inner knots) a degree-1 rational curve with
            // positive weights is the straight segment between them.
            let knots = nurbs.knots();
            let points = nurbs.control_points();
            let mut corners = vec![nurbs.evaluate(lo)];
            for (index, &point) in points.iter().enumerate() {
                let Some(&knot) = knots.get(index + 1) else {
                    return disagree("a degree-1 curve has too few knots");
                };
                if knot > lo && knot < hi {
                    corners.push(point);
                }
            }
            corners.push(nurbs.evaluate(hi));
            corners
                .windows(2)
                .map(|pair| segment(pair[0], pair[1]))
                .collect()
        }
        EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_)
        | EdgeCurve::PerpendicularCylinderSection(_) => vec![whole()],
    })
}

/// One body's edges as pieces.
struct Layout<'a> {
    pieces: Vec<Piece<'a>>,
}

impl<'a> Layout<'a> {
    fn new(topo: &'a Topology, solid: SolidId) -> Result<Self, Disagreement> {
        let mut pieces = Vec::new();
        for edge in solid_edges(topo, solid)? {
            let data = topo.edge(edge)?;
            let start = topo.vertex(data.start())?.point();
            let end = topo.vertex(data.end())?.point();
            pieces.extend(edge_pieces(data, start, end)?);
        }
        Ok(Self { pieces })
    }

    /// The pieces that may come within `allow` of `region`: every piece
    /// whose certified box does, and every piece with none.
    fn near(&self, region: &Bounds, allow: f64) -> Vec<&Piece<'a>> {
        let reach = grown(*region, allow);
        self.pieces
            .iter()
            .filter(|piece| piece.bounds.is_none_or(|bounds| overlaps(&bounds, &reach)))
            .collect()
    }

    /// An upper bound on the distance from `point` to the pieces, and
    /// whether it is the distance in closed form (every piece exact).
    fn distance(pieces: &[&Piece<'_>], point: Point3) -> (f64, bool) {
        pieces
            .iter()
            .fold((f64::INFINITY, true), |(best, exact), piece| {
                (best.min(piece.distance(point)), exact && piece.exact())
            })
    }

    /// Whether `piece` (of the other body) lies within the allowance of
    /// these pieces (see the module docs).
    fn covers(
        &self,
        piece: &Piece<'_>,
        agreement: &Agreement<'_>,
        work: &mut usize,
    ) -> Result<bool, Disagreement> {
        match &piece.shape {
            Shape::Segment(a, b) => self.covers_segment(*a, *b, agreement, work),
            Shape::Arc(arc) => self.covers_arc(arc, agreement, work),
            Shape::Curve { key, range, .. } => Ok(self.covers_curve(key, *range)),
        }
    }

    fn spend(work: &mut usize) -> Result<(), Disagreement> {
        *work += 1;
        if *work > WORK {
            return disagree("layout comparison ran out of work");
        }
        Ok(())
    }

    fn covers_segment(
        &self,
        a: Point3,
        b: Point3,
        agreement: &Agreement<'_>,
        work: &mut usize,
    ) -> Result<bool, Disagreement> {
        let mut stack = vec![(a, b, 0_u32)];
        while let Some((a, b, depth)) = stack.pop() {
            Self::spend(work)?;
            let region = bounds_of([a, b]);
            let middle = a + (b - a) * 0.5;
            let radius = up(0.5 * (b - a).length());
            let allow = agreement.over(middle, radius);
            let near = self.near(&region, allow);
            let on_one = near.iter().any(|piece| match piece.shape {
                Shape::Segment(s0, s1) => {
                    segment_distance(a, s0, s1) <= allow && segment_distance(b, s0, s1) <= allow
                }
                Shape::Arc(_) | Shape::Curve { .. } => false,
            });
            if on_one {
                continue;
            }
            if Self::distance(&near, middle).0 + radius <= allow {
                continue;
            }
            if Self::off(&near, [a, b], allow) || depth >= MAX_DEPTH {
                return Ok(false);
            }
            stack.push((a, middle, depth + 1));
            stack.push((middle, b, depth + 1));
        }
        Ok(true)
    }

    fn covers_arc(
        &self,
        arc: &Arc,
        agreement: &Agreement<'_>,
        work: &mut usize,
    ) -> Result<bool, Disagreement> {
        let mut stack = vec![(arc.start, arc.span, 0_u32)];
        while let Some((start, span, depth)) = stack.pop() {
            Self::spend(work)?;
            let part = Arc {
                start,
                span,
                ..*arc
            };
            let middle = part.at(span.mul_add(0.5, start));
            // Every point of an arc lies within the chord from its midpoint
            // to an end, `2 r sin(span / 4)`.
            let radius = up(2.0 * part.radius * (0.25 * span.min(TAU)).sin().abs());
            let region = around(middle, radius);
            let allow = agreement.over(middle, radius);
            let near = self.near(&region, allow);
            let on_one = near.iter().any(|piece| match &piece.shape {
                Shape::Arc(other) => arc_within(&part, other, allow),
                Shape::Segment(..) | Shape::Curve { .. } => false,
            });
            if on_one || Self::distance(&near, middle).0 + radius <= allow {
                continue;
            }
            let ends = [part.at(start), part.at(start + span)];
            if Self::off(&near, ends, allow) || depth >= MAX_DEPTH {
                return Ok(false);
            }
            let half = 0.5 * span;
            stack.push((start, half, depth + 1));
            stack.push((start + half, half, depth + 1));
        }
        Ok(true)
    }

    /// A curve read whole is covered only by pieces of the same curve, bit
    /// for bit, whose ranges cover its range.
    fn covers_curve(&self, key: &str, (t0, t1): (f64, f64)) -> bool {
        let mut ranges: Vec<(f64, f64)> = self
            .pieces
            .iter()
            .filter_map(|piece| match &piece.shape {
                Shape::Curve {
                    key: other, range, ..
                } if other == key => Some(*range),
                Shape::Curve { .. } | Shape::Segment(..) | Shape::Arc(_) => None,
            })
            .collect();
        ranges.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut reach = t0;
        for (s0, s1) in ranges {
            if s0 <= reach {
                reach = reach.max(s1);
            }
        }
        reach >= t1
    }

    /// Whether one of `points` is certainly farther than `allow` from the
    /// pieces: its distance is read in closed form from every piece near.
    fn off(near: &[&Piece<'_>], points: [Point3; 2], allow: f64) -> bool {
        points.iter().any(|&point| {
            let (distance, exact) = Self::distance(near, point);
            exact && distance > allow
        })
    }
}

/// Whether every point of `part` lies within `allow` of `other`: their
/// carriers lie within `g = |Δc| + |Δr| + r |n − n'|` (the nearer normal
/// orientation) of each other, so a rigid map carries `part` onto
/// `other`'s circle within `g`, turning its angles by at most `π g / 2r'`
/// from their projections; the carried range must stay inside `other`'s
/// range (up to an overshoot of `allow` along it).
fn arc_within(part: &Arc, other: &Arc, allow: f64) -> bool {
    let (normal, other_normal) = (part.normal, other.normal);
    let tilt = (normal - other_normal)
        .length()
        .min((normal + other_normal).length());
    let gap = up((part.centre - other.centre).length()
        + (part.radius - other.radius).abs()
        + part.radius * tilt);
    if !(gap <= allow && 2.0 * gap < other.radius) {
        return false;
    }
    if other.full() {
        return true;
    }
    let same = normal.dot(other_normal) >= 0.0;
    let first = if same {
        other.angle(part.at(part.start))
    } else {
        other.angle(part.at(part.start + part.span))
    };
    let offset = (first - other.start).rem_euclid(TAU);
    let past = |offset: f64| (offset + part.span - other.span).max(0.0);
    let overshoot = past(offset).min((TAU - offset) + past(offset - TAU));
    up(3.5f64.mul_add(gap, other.radius * overshoot)) <= allow
}

/// The same edge layout: every vertex of `from` lies within its allowance
/// of a vertex of `to` (a vertex that only splits an edge chain, which the
/// census joins, within its allowance of an edge of `to`), and every edge
/// of `from` is covered by `to`'s edges (see the module docs). Two bodies
/// with one surface but their edges elsewhere (an imprint moved across a
/// face, or one side of it bent) disagree.
pub(super) fn layout_gap(
    from_topo: &Topology,
    from: SolidId,
    to_topo: &Topology,
    to: SolidId,
    agreement: &Agreement<'_>,
    which: &str,
) -> Result<(), Disagreement> {
    let to_vertices: Vec<Point3> = solid_vertices(to_topo, to)?
        .into_iter()
        .map(|vertex| Ok(to_topo.vertex(vertex)?.point()))
        .collect::<Result<_, remus_topology::TopologyError>>()?;
    let layout = Layout::new(to_topo, to)?;
    let chains = chain_vertices(from_topo, from)?;
    for vertex in solid_vertices(from_topo, from)? {
        let point = from_topo.vertex(vertex)?.point();
        let allow = agreement.at(point);
        let matched = if chains.contains(&vertex.index()) {
            let near = layout.near(&around(point, 0.0), allow);
            Layout::distance(&near, point).0 <= allow
        } else {
            to_vertices
                .iter()
                .any(|&other| (other - point).length() <= allow)
        };
        if !matched {
            return disagree(format!(
                "layouts differ: a vertex of the {which} is not the other's"
            ));
        }
    }
    let mut work = 0;
    for edge in solid_edges(from_topo, from)? {
        let data = from_topo.edge(edge)?;
        let start = from_topo.vertex(data.start())?.point();
        let end = from_topo.vertex(data.end())?.point();
        for piece in edge_pieces(data, start, end)? {
            if !layout.covers(&piece, agreement, &mut work)? {
                return disagree(format!(
                    "layouts differ: an edge of the {which} is not on the other's edges"
                ));
            }
        }
    }
    Ok(())
}
