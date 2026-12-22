//! The stretch of an extruded surface that a face uses.
//!
//! ISO 10303-42 parameterizes a `SURFACE_OF_LINEAR_EXTRUSION` as
//! `P(u, v) = C(u) + v · V` and leaves `v` unbounded: the `VECTOR`'s
//! magnitude scales `v`, it does not end the surface. Writers commonly state
//! a unit vector whatever the height of the wall, and may place the swept
//! curve anywhere along the sweep. The tensor-product carrier is bounded, so
//! it has to be built over the stretch the face's boundary runs along.

use remus_math::curves::{Hyperbola3D, Parabola3D};
use remus_math::frame::Frame3;
use remus_math::nurbs::{NurbsCurve, NurbsSurface};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::wire::WireId;

use super::SWEEP_LENGTH_EPS;
use crate::IoError;

/// `patch`, the sweep `C(u) + v · offset` over `v ∈ [0, 1]`, over the stretch
/// of `v` its face's boundary `wires` run along when that leaves `[0, 1]` by
/// more than the linear tolerance; otherwise `None`, and the patch stands as
/// built. The parameters keep their meaning, so the file's pcurves still
/// apply.
///
/// `v` is read along a direction the swept curve is level in
/// ([`level_direction`]): every boundary edge between its ends in closed form
/// (a spline by the control points of its trimmed part), less the curve's own
/// reach that way. So the stretch is a bound, nothing in it sampled, and for a
/// planar curve it is exact. Where that direction leans so far off the sweep
/// that rounding along it passes the linear tolerance, the sweep itself is
/// read instead.
///
/// For any other curve that bound is up to the reach too long, by parts of the
/// curve the face may never use, and a longer sweep can run over itself: a
/// coil swept along its axis covers its next turn, and a point there no longer
/// has one `u`. That cannot happen, whatever the excess, where the curve runs
/// one way across the sweep, and there only the part of it the face uses is
/// counted ([`OneWay`]). A patch over any other curve is rebuilt only where
/// the excess is a small part of the wall.
///
/// Either way, a patch over a curve that is not level is rebuilt only where
/// one of a set of points on the boundary is certain to lie off it. A patch
/// that may carry its face stands: a longer one could only give a point of the
/// face a second place on the patch.
///
/// A patch is rebuilt only where its rounding stays inside the linear
/// tolerance. Past that (a wall or an unused part of its curve some 3e7 mm
/// off) it could carry its face no better than the one built. It also stands
/// where the swept curve or an edge of the face is of a degree past
/// [`MOST_DEGREE`], which would take too long to read.
pub(super) fn over_boundary(
    topo: &Topology,
    patch: &NurbsSurface,
    offset: Vec3,
    wires: impl IntoIterator<Item = WireId, IntoIter: Clone>,
) -> Result<Option<NurbsSurface>, IoError> {
    if patch.degree_u() > MOST_DEGREE {
        return Ok(None);
    }
    let wires = wires.into_iter();
    let level = level_direction(patch, offset);
    let mut stretch = stretch_along(topo, patch, offset, level, wires.clone())?;
    let along = offset * (1.0 / offset.dot(offset));
    if matches!(stretch, Stretch::Unresolved) && level != along {
        stretch = stretch_along(topo, patch, offset, along, wires)?;
    }
    let Stretch::Over(low, high) = stretch else {
        return Ok(None);
    };
    let grid = patch
        .control_points()
        .iter()
        .map(|column| vec![column[0] + offset * low, column[0] + offset * high])
        .collect();
    NurbsSurface::new(
        patch.degree_u(),
        patch.degree_v(),
        patch.knots_u().to_vec(),
        vec![low, low, high, high],
        grid,
        patch.weights().to_vec(),
    )
    .map(Some)
    .map_err(|e| IoError::ParseError {
        reason: format!("SURFACE_OF_LINEAR_EXTRUSION over v = [{low}, {high}]: {e}"),
    })
}

/// What reading a boundary along one direction says about its patch.
enum Stretch {
    /// The patch stands as built.
    AsBuilt,
    /// The patch has to reach over this range of `v`.
    Over(f64, f64),
    /// It may have to reach further, but this direction does not show that it
    /// has to or how far, or the patch would not evaluate there, to within the
    /// linear tolerance.
    Unresolved,
}

/// The stretch of `v` the boundary `wires` run along, read along `direction`.
fn stretch_along(
    topo: &Topology,
    patch: &NurbsSurface,
    offset: Vec3,
    direction: Vec3,
    wires: impl Iterator<Item = WireId> + Clone,
) -> Result<Stretch, IoError> {
    let origin = patch.control_points()[0][0];
    let Some(boundary) = boundary_reach(topo, wires.clone(), origin, direction)? else {
        return Ok(Stretch::AsBuilt);
    };
    let profile = profile_reach(patch, direction);
    let length = offset.length();
    let tolerance = Tolerance::new().linear;
    let slack = tolerance / length;
    // Also leaves the patch alone when there is no boundary to read.
    let reaches_past = |(low, high): (f64, f64)| low < -slack || high > 1.0 + slack;
    let mut stretch = (boundary.low - profile.high, boundary.high - profile.low);
    if !reaches_past(stretch) {
        return Ok(Stretch::AsBuilt);
    }
    // Reading a height and evaluating a point there take some 16 roundings of
    // the largest number they start from, and more past degree 4.
    let rounding = f64::EPSILON * 16.0_f64.max(4.0 * patch.degree_u() as f64);
    let reach = origin.0.iter().fold(
        boundary.farthest.max(profile.farthest),
        |most: f64, x: &f64| most.max(x.abs()),
    );
    if profile.length() > slack {
        let used = match OneWay::new(patch, offset, direction, rounding * reach) {
            Some(curve) => boundary_reach(topo, wires, origin, curve.across)?
                .and_then(|across| curve.used(&across, &boundary)),
            None => None,
        };
        // Whether a point this far along the sweep is certain to lie off the
        // patch, wherever between two heights the curve passes under it. It
        // may lie as far off the surface itself as the tolerance.
        let off = tolerance * direction.length();
        let missed =
            |height: f64, (low, high): (f64, f64)| height - low < -off || height - high > 1.0 + off;
        let misses = if let Some(((low, high), feet)) = used {
            stretch = (boundary.low - high, boundary.high - low);
            feet.iter()
                .any(|&(arm, foot)| missed(arm.dot(direction), foot))
        } else {
            let whole = (profile.low, profile.high);
            let mut points = boundary.points.iter();
            profile.length() <= boundary.length() * SMALL_PART
                && points.any(|arm| missed(arm.dot(direction), whole))
        };
        if !misses {
            return Ok(Stretch::Unresolved);
        }
    }
    let (low, high) = stretch;
    // The largest number the stretch is read from or the patch evaluated at. A
    // direction leaning off the sweep magnifies the roundings by its lean.
    let size = reach.max(low.abs().max(high.abs()) * length);
    let lean = direction.length() * length;
    let resolved = rounding * size * lean <= tolerance;
    if !resolved || (high - low) * length <= SWEEP_LENGTH_EPS {
        return Ok(Stretch::Unresolved);
    }
    Ok(Stretch::Over(low, high))
}

/// The part of a wall's height a patch may run past it without asking whether
/// it meets itself there (two stretches of the curve that close in height lie
/// over each other along the wall itself), and the part of its reach a curve
/// may keep along a direction it counts as level in.
const SMALL_PART: f64 = 1e-3;

/// The least part of its length every step of a curve advances for the curve to
/// count as running one way. One that advances less may come back so close
/// beside itself that a point of one stretch lies on the other to tolerance.
const LEAST_ADVANCE: f64 = 0.1;

/// The most places a curve may step back at under a wall, the most points of a
/// boundary tried on either side of the patch, and the most points of the
/// curve looked at to pick them: the exact reading walks the curve each time.
const MOST_STEPS_BACK: usize = 16;
const MOST_TRIED: usize = 32;
const MOST_LOOKED_AT: usize = 1 << 21;

/// The highest degree of a curve read at all, and the most spans of one read
/// between its control points. Finding a point takes the square of the degree.
const MOST_DEGREE: usize = 25;
const MOST_SPANS: usize = 128;

/// How far the boundary `wires` reach along `direction` from `origin`, or
/// `None` where an edge does not state the stretch it runs along or is of a
/// degree past [`MOST_DEGREE`].
fn boundary_reach(
    topo: &Topology,
    wires: impl Iterator<Item = WireId>,
    origin: Point3,
    direction: Vec3,
) -> Result<Option<Reach>, IoError> {
    let mut boundary = Reach::EMPTY;
    for wire in wires {
        for oriented in topo.wire(wire)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            let start = topo.vertex(edge.start())?.point();
            let end = topo.vertex(edge.end())?.point();
            boundary.include(start - origin, direction);
            boundary.include(end - origin, direction);
            // The end is the next edge's start.
            let known = if oriented.is_forward() { start } else { end };
            boundary.points.push(known - origin);
            if matches!(edge.curve(), EdgeCurve::Line) {
                boundary.lines.push((start - origin, end - origin));
            }
            let Ok((first, last)) = edge.strict_domain() else {
                return Ok(None);
            };
            if matches!(edge.curve(), EdgeCurve::NurbsCurve(rim) if rim.degree() > MOST_DEGREE) {
                return Ok(None);
            }
            let trim = (first.min(last), first.max(last));
            include_interior(&mut boundary, edge.curve(), trim, origin, direction, |t| {
                edge.curve().evaluate_with_endpoints(t, start, end)
            });
        }
    }
    Ok(Some(boundary))
}

/// A swept curve that runs one way across the sweep: some direction square to
/// the sweep is one that every step from a control point to the next advances
/// along, steps no longer than the rounding aside. The weights being positive,
/// the curve crosses no plane more often than its control points do, so no
/// line along the sweep meets it twice: no length of sweep covers a point
/// twice, and each point has one foot on the curve. A curve that steps back
/// by less than the rounding may come back over the points that step passes,
/// higher up by all it climbs meanwhile ([`OneWay::used`]).
struct OneWay {
    /// The direction it advances along.
    across: Vec3,
    /// Read along that.
    advance: Rise,
    /// The direction the stretch is read along, and the curve read along it.
    along: Vec3,
    climb: Rise,
    /// How far across the steps lie that go back, the rounding included.
    back: Vec<Range>,
    /// How far across a point of the boundary may be off its foot.
    margin: f64,
}

/// The lowest and the highest a curve gets over a part of it.
type Range = (f64, f64);

impl OneWay {
    /// `None` for any other curve, one that runs along the sweep for a stretch
    /// included, and for one whose weights are too far apart to compute with.
    fn new(patch: &NurbsSurface, offset: Vec3, direction: Vec3, rounding: f64) -> Option<Self> {
        let poles = patch.control_points();
        let origin = poles[0][0];
        let frame = Frame3::from_normal(origin, offset).ok()?;
        // Read square to the sweep from the start: a curve may climb a million
        // times as far as it runs across.
        let steps: Vec<_> = poles
            .windows(2)
            .map(|pair| {
                let step = pair[1][0] - pair[0][0];
                let (x, y) = (step.dot(frame.x), step.dot(frame.y));
                (x, y, x.hypot(y))
            })
            .collect();
        let chord = poles[poles.len() - 1][0] - origin;
        let (x, y) = (chord.dot(frame.x), chord.dot(frame.y));
        let run = x.hypot(y);
        if run <= rounding {
            return None;
        }
        let (x, y) = (x / run, y / run);
        // The chord is the sum of the steps. If they all lie in one half plane
        // it lies between the outermost two, and no angle from it wraps around.
        let (mut right, mut left) = (0.0_f64, 0.0_f64);
        for &(dx, dy, _) in steps.iter().filter(|step| step.2 > rounding) {
            let turn = x.mul_add(dy, -(y * dx)).atan2(x.mul_add(dx, y * dy));
            (right, left) = (right.min(turn), left.max(turn));
        }
        let half = 0.5 * (left - right);
        if half.cos() < LEAST_ADVANCE {
            return None;
        }
        let (sin, cos) = 0.5_f64.mul_add(left + right, y.atan2(x)).sin_cos();
        let across = frame.x * cos + frame.y * sin;
        let read = |direction| {
            Rise::new(
                patch.degree_u(),
                patch.knots_u(),
                poles
                    .iter()
                    .zip(patch.weights())
                    .map(|(column, weights)| ((column[0] - origin).dot(direction), weights[0])),
            )
        };
        let (advance, climb) = (read(across)?, read(direction)?);
        // A span whose control points all lie on one line along the sweep.
        let least = Tolerance::new().linear;
        let runs_along = (0..poles.len() - patch.degree_u()).any(|first| {
            let last = first + patch.degree_u();
            let span = Rise::range(&climb.poles[first..=last]);
            advance.knots[last] < advance.knots[last + 1]
                && steps[first..last].iter().map(|step| step.2).sum::<f64>() <= least
                && span.is_none_or(|(low, high)| (high - low) * offset.length() > least)
        });
        let mut back: Vec<Range> = Vec::new();
        for (step, ends) in steps.iter().zip(advance.poles.windows(2)) {
            let (from, to) = (ends[0].0, ends[1].0);
            if step.0 * cos + step.1 * sin >= 0.0 && to >= from {
                continue;
            }
            let (low, high) = (from.min(to) - rounding, from.max(to) + rounding);
            match back.last_mut() {
                Some(last) if low <= last.1 => *last = (last.0.min(low), last.1.max(high)),
                _ => back.push((low, high)),
            }
        }
        // Where the curve runs aslant of `across`, a boundary point the
        // tolerance off it reads as one further on.
        (!runs_along).then(|| Self {
            across,
            advance,
            along: direction,
            climb,
            back,
            margin: least.mul_add(half.sin(), rounding),
        })
    }

    /// How low and how high the curve gets over the part of it a boundary uses
    /// that reaches `across`, and under each of the points of that boundary
    /// that stand out the most from the patch. `None` where the curve steps
    /// back under the boundary while it climbs so steeply that it may pass
    /// there twice, at heights apart.
    fn used(&self, across: &Reach, boundary: &Reach) -> Option<(Range, Vec<(Vec3, Range)>)> {
        let least = boundary.length() * SMALL_PART;
        let (first, last) = (across.low - self.margin, across.high + self.margin);
        let back = self.back.iter().filter(|b| b.1 >= first && b.0 <= last);
        for (count, &(low, high)) in back.enumerate() {
            let (low, high) = self.over(low, high, 0.0)?;
            if count == MOST_STEPS_BACK || high - low > least {
                return None;
            }
        }
        let feet = self.standing_out(boundary).into_iter().map(|arm| {
            let at = arm.dot(self.across);
            Some((arm, self.over(at, at, self.margin)?))
        });
        let feet = feet.collect::<Option<_>>()?;
        Some((self.over(across.low, across.high, self.margin)?, feet))
    }

    /// The points of a boundary that lie the lowest and the highest over the
    /// curve, by a reading that only ranks them: of those known, and of those
    /// its straight edges have over points spread along each span of the
    /// curve, which may dip between their ends.
    fn standing_out(&self, boundary: &Reach) -> Vec<Vec3> {
        let spread = self.spread();
        let height = |at: f64| {
            let next = spread.partition_point(|point| point.0 < at);
            let next = next.clamp(1, spread.len() - 1);
            let ((from, low), (to, high)) = (spread[next - 1], spread[next]);
            let part = if from < to {
                (at - from) / (to - from)
            } else {
                0.0
            };
            (high - low).mul_add(part.clamp(0.0, 1.0), low)
        };
        let known = boundary.points.iter();
        let mut points: Vec<_> = known
            .map(|&arm| (arm.dot(self.along) - height(arm.dot(self.across)), arm))
            .collect();
        let mut left = MOST_LOOKED_AT;
        for &(start, end) in &boundary.lines {
            let (from, to) = (start.dot(self.across), end.dot(self.across));
            let (low, high) = (start.dot(self.along), end.dot(self.along));
            let first = spread.partition_point(|point| point.0 <= from.min(to));
            let last = spread.partition_point(|point| point.0 < from.max(to));
            let over = spread
                .get(first..last)
                .unwrap_or_default()
                .iter()
                .take(left);
            left -= over.len();
            let gaps = over.map(|&(at, height)| {
                let part = (at - from) / (to - from);
                ((high - low).mul_add(part, low) - height, part)
            });
            let ends = gaps.fold(None, |ends: Option<[(f64, f64); 2]>, gap| {
                let [low, high] = ends.unwrap_or([gap; 2]);
                Some([
                    if gap.0 < low.0 { gap } else { low },
                    if gap.0 > high.0 { gap } else { high },
                ])
            });
            let ends = ends.into_iter().flatten();
            points.extend(ends.map(|(gap, part)| (gap, start + (end - start) * part)));
        }
        if points.len() > 2 * MOST_TRIED {
            points.sort_by(|a, b| a.0.total_cmp(&b.0));
            points.drain(MOST_TRIED..points.len() - MOST_TRIED);
        }
        points.into_iter().map(|point| point.1).collect()
    }

    /// Points spread along each span of the curve, and its end: how far across
    /// and how high they lie. The control points of a curve of many spans,
    /// which lie close by it, stand for them. Either may step back by a
    /// rounding: each counts as no less far across than the one before it, as
    /// they are searched in that order.
    fn spread(&self) -> Vec<(f64, f64)> {
        let Rise { degree, knots, .. } = &self.advance;
        let last = self.advance.poles.len();
        let spans = knots[*degree..=last].windows(2);
        let spans: Vec<_> = spans.filter(|span| span[0] < span[1]).collect();
        let mut points: Vec<(f64, f64)> = if spans.len() > MOST_SPANS {
            let poles = self.advance.poles.iter().zip(&self.climb.poles);
            poles.map(|(across, high)| (across.0, high.0)).collect()
        } else {
            // A curve of many spans has little room to dip inside one.
            let each = (2 * MOST_SPANS / spans.len()).clamp(2, 16);
            let params = spans.iter().flat_map(|span| {
                (0..each).map(move |i| {
                    let part = i as f64 / each as f64;
                    (1.0 - part).mul_add(span[0], part * span[1])
                })
            });
            let at =
                |u: f64| [&self.advance, &self.climb].map(|rise| rise.triangle(u).1[*degree].0);
            params.chain([knots[last]]).map(|u| at(u).into()).collect()
        };
        let mut reached = f64::NEG_INFINITY;
        for (across, _) in &mut points {
            reached = reached.max(*across);
            *across = reached;
        }
        points
    }

    /// How low and how high the curve gets from `margin` before it passes
    /// `first` to `margin` after it passes `last`. `None` where evaluating it
    /// overflows.
    fn over(&self, first: f64, last: f64, margin: f64) -> Option<Range> {
        let first = self.advance.crossing(first - margin)?.0;
        let last = self.advance.crossing(last + margin)?.1;
        Rise::range(&self.climb.clone().cut(first, last).poles)
    }
}

/// A rational spline read along one direction: the height and the weight of
/// each control point, in parts of the largest weight. The weights being
/// positive, the curve lies between the lowest and the highest of them, and
/// closely so once it is cut to the part that matters. Knots are compared
/// exactly, however short their spans.
#[derive(Clone)]
struct Rise {
    degree: usize,
    knots: Vec<f64>,
    poles: Poles,
}

/// Heights and weights of control points.
type Poles = Vec<(f64, f64)>;

impl Rise {
    /// The least part of the largest weight a weight may be: far above where
    /// its products with the parts of a span lose digits.
    const LEAST_WEIGHT: f64 = 1e-100;

    /// `None` where the weights are too far apart to compute with.
    fn new(degree: usize, knots: &[f64], poles: impl Iterator<Item = (f64, f64)>) -> Option<Self> {
        let mut poles: Poles = poles.collect();
        let largest = poles.iter().fold(0.0_f64, |most, pole| most.max(pole.1));
        for pole in &mut poles {
            pole.1 /= largest;
        }
        let computable = poles.iter().all(|pole| pole.1 >= Self::LEAST_WEIGHT);
        computable.then(|| Self {
            degree,
            knots: knots.to_vec(),
            poles,
        })
    }

    /// The lowest and the highest of `poles`, unless one overflowed.
    fn range(poles: &[(f64, f64)]) -> Option<Range> {
        let empty = (f64::INFINITY, f64::NEG_INFINITY);
        poles.iter().try_fold(empty, |(low, high), &(height, _)| {
            height
                .is_finite()
                .then(|| (low.min(height), high.max(height)))
        })
    }

    /// De Boor's triangle at `u`: the span it starts from, the control points
    /// that end the curve at `u`, and those that start it there.
    fn triangle(&self, u: f64) -> (usize, Poles, Poles) {
        let degree = self.degree;
        let past = self.knots.partition_point(|&knot| knot <= u);
        let mut span = past.clamp(degree + 1, self.poles.len()) - 1;
        while span > degree && self.knots[span] >= self.knots[span + 1] {
            span -= 1;
        }
        let base = span - degree;
        let mut row = self.poles[base..=span].to_vec();
        let mut after = vec![row[degree]];
        for level in 1..=degree {
            for i in (level..=degree).rev() {
                let (from, to) = (self.knots[base + i], self.knots[span + 1 + i - level]);
                let part = (u - from) / (to - from);
                let ((low, light), (high, heavy)) = (row[i - 1], row[i]);
                let weight = (1.0 - part).mul_add(light, part * heavy);
                row[i] = ((part * heavy / weight).mul_add(high - low, low), weight);
            }
            after.push(row[degree]);
        }
        after.reverse();
        (span, row, after)
    }

    /// The parameters just before and just after the height passes `level`, on
    /// a curve that only rises; an end of the curve where it never does.
    /// `None` where evaluating it overflows.
    fn crossing(&self, level: f64) -> Option<(f64, f64)> {
        let (mut before, mut after) = (self.knots[self.degree], self.knots[self.poles.len()]);
        for _ in 0..64 {
            let middle = f64::midpoint(before, after);
            if middle <= before || middle >= after {
                break;
            }
            let (height, _) = self.triangle(middle).1[self.degree];
            if !height.is_finite() {
                return None;
            }
            if height < level {
                before = middle;
            } else {
                after = middle;
            }
        }
        Some((before, after))
    }

    /// The part of the curve over `[first, last]`.
    fn cut(mut self, first: f64, last: f64) -> Self {
        let ends = self.degree + 1;
        if last < self.knots[self.poles.len()] {
            let (span, before, _) = self.triangle(last);
            self.poles.truncate(span - self.degree);
            self.poles.extend(before);
            self.knots.truncate(span + 1);
            self.knots.extend(std::iter::repeat_n(last, ends));
        }
        if first > self.knots[self.degree] {
            let (span, _, after) = self.triangle(first);
            self.poles.splice(..=span, after);
            self.knots.splice(..=span, std::iter::repeat_n(first, ends));
        }
        self
    }
}

/// How far the swept curve reaches along `direction` from its first control
/// point, by all of them.
fn profile_reach(patch: &NurbsSurface, direction: Vec3) -> Reach {
    let origin = patch.control_points()[0][0];
    let mut reach = Reach::EMPTY;
    for column in patch.control_points() {
        reach.include(column[0] - origin, direction);
    }
    reach
}

/// A direction `w` with `w · offset = 1`, so that `v = w · P - w · C(u)` for a
/// point `P` of the surface, along which the swept curve `C` is level: square
/// to the curve's plane, or square to the curve where it is straight. Failing
/// both, the sweep itself. Any of them bounds `v`, but one that leans off the
/// sweep magnifies the rounding, so it has to be level to be worth it.
fn level_direction(patch: &NurbsSurface, offset: Vec3) -> Vec3 {
    let poles = || patch.control_points().iter().map(|column| column[0]);
    let origin = patch.control_points()[0][0];
    let farthest = |measure: &dyn Fn(Vec3) -> Vec3| {
        poles()
            .map(|pole| measure(pole - origin))
            .max_by(|a, b| a.dot(*a).total_cmp(&b.dot(*b)))
            .unwrap_or(offset)
    };
    let chord = farthest(&|arm| arm);
    let normal = farthest(&|arm| chord.cross(arm));
    let across = offset - chord * (offset.dot(chord) / chord.dot(chord));
    let mut best = offset * (1.0 / offset.dot(offset));
    let mut least = profile_reach(patch, best).length();
    let level = least * SMALL_PART;
    for candidate in [across, normal] {
        // The curve may be a point, straight, or lie along the sweep.
        let scale = 1.0 / candidate.dot(offset);
        if !scale.is_finite() {
            continue;
        }
        let reach = profile_reach(patch, candidate * scale).length();
        if reach <= level && reach < least {
            (best, least) = (candidate * scale, reach);
        }
    }
    best
}

/// The range a set of points spans along a direction, and how far they lie
/// from the origin they are read from.
struct Reach {
    low: f64,
    high: f64,
    farthest: f64,
    /// Those that are known to lie on a boundary, not only to bound it.
    points: Vec<Vec3>,
    /// The ends of its straight edges.
    lines: Vec<(Vec3, Vec3)>,
}

impl Reach {
    const EMPTY: Self = Self {
        low: f64::INFINITY,
        high: f64::NEG_INFINITY,
        farthest: 0.0,
        points: Vec::new(),
        lines: Vec::new(),
    };

    fn include(&mut self, arm: Vec3, direction: Vec3) {
        let height = arm.dot(direction);
        self.low = self.low.min(height);
        self.high = self.high.max(height);
        self.farthest = self.farthest.max(arm.length());
    }

    fn length(&self) -> f64 {
        self.high - self.low
    }
}

/// Includes where `curve` turns back along `direction` inside its trim.
fn include_interior(
    reach: &mut Reach,
    curve: &EdgeCurve,
    (first, last): (f64, f64),
    origin: Point3,
    direction: Vec3,
    evaluate: impl Fn(f64) -> Point3,
) {
    let mut turn = |t: f64| {
        if t > first && t < last {
            let arm = evaluate(t) - origin;
            reach.include(arm, direction);
            reach.points.push(arm);
        }
    };
    let mut round = |cos: f64, sin: f64| {
        // The first turn past the trim's start, then every half turn.
        let half = std::f64::consts::PI;
        let turn_angle = sin.atan2(cos);
        let base = turn_angle + ((first - turn_angle) / half).floor() * half;
        for step in 1..=3 {
            turn(f64::from(step).mul_add(half, base));
        }
    };
    match curve {
        EdgeCurve::Line => {}
        EdgeCurve::Circle(circle) => {
            round(
                circle.u_axis().dot(direction),
                circle.v_axis().dot(direction),
            );
        }
        EdgeCurve::Ellipse(ellipse) => round(
            ellipse.semi_major() * ellipse.u_axis().dot(direction),
            ellipse.semi_minor() * ellipse.v_axis().dot(direction),
        ),
        EdgeCurve::Parabola(parabola) => {
            if let Some(t) = parabola_turn(parabola, direction) {
                turn(t);
            }
        }
        EdgeCurve::Hyperbola(hyperbola) => {
            if let Some(t) = hyperbola_turn(hyperbola, direction) {
                turn(t);
            }
        }
        EdgeCurve::NurbsCurve(curve) => {
            let heights = curve
                .control_points()
                .iter()
                .zip(curve.weights())
                .map(|(&pole, &weight)| ((pole - origin).dot(direction), weight));
            // The hull of its control points holds the curve whatever its
            // weights are.
            let range = Rise::new(curve.degree(), curve.knots(), heights)
                .and_then(|rise| Rise::range(&rise.cut(first, last).poles));
            for point in reached_control_points(curve, first, last) {
                match range {
                    Some(_) => reach.farthest = reach.farthest.max((point - origin).length()),
                    None => reach.include(point - origin, direction),
                }
            }
            if let Some((low, high)) = range {
                (reach.low, reach.high) = (reach.low.min(low), reach.high.max(high));
            }
            // The control points may lie well off the curve.
            let inside = (1..32).map(|i| f64::from(i) / 32.0);
            let inside = inside.map(|part| (1.0 - part).mul_add(first, part * last));
            reach.points.extend(inside.map(|t| evaluate(t) - origin));
        }
    }
}

/// Where a parabola runs square to `direction`: `t / (2f) (a · w) + u · w = 0`.
fn parabola_turn(parabola: &Parabola3D, direction: Vec3) -> Option<f64> {
    let t = -2.0 * parabola.focal_length() * parabola.u_axis().dot(direction)
        / parabola.axis_dir().dot(direction);
    t.is_finite().then_some(t)
}

/// Where a hyperbola runs square to `direction`:
/// `a (u · w) sinh t + b (v · w) cosh t = 0`.
fn hyperbola_turn(hyperbola: &Hyperbola3D, direction: Vec3) -> Option<f64> {
    let t = (-hyperbola.semi_minor() * hyperbola.v_axis().dot(direction)
        / (hyperbola.semi_major() * hyperbola.u_axis().dot(direction)))
    .atanh();
    t.is_finite().then_some(t)
}

/// The control points whose basis functions reach `[first, last]`. Their hull
/// holds the curve there, the weights being positive.
fn reached_control_points(
    curve: &NurbsCurve,
    first: f64,
    last: f64,
) -> impl Iterator<Item = Point3> + '_ {
    let (knots, span) = (curve.knots(), curve.degree() + 1);
    curve
        .control_points()
        .iter()
        .enumerate()
        .filter(move |&(i, _)| knots[i] <= last && knots[i + span] >= first)
        .map(|(_, &point)| point)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use remus_topology::builder::make_polygon_wire;
    use remus_topology::edge::Edge;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    use super::*;

    /// The sweep by `offset` of the polyline through `poles` over `v` in
    /// `[0, 1]`, and what its rectangle from `low` to `high` along the first
    /// 4 mm of it is rebuilt to.
    fn rebuilt(poles: &[Point3], offset: Vec3, height: [f64; 2]) -> Option<NurbsSurface> {
        let inner: Vec<f64> = (1..poles.len() - 1).map(|i| i as f64).collect();
        let ends = [0.0, (poles.len() - 1) as f64];
        rebuilt_spline(1, &inner, ends, poles, offset, height)
    }

    /// The same for the spline of `degree` over the `inner` knots.
    fn rebuilt_spline(
        degree: usize,
        inner: &[f64],
        ends: [f64; 2],
        poles: &[Point3],
        offset: Vec3,
        height: [f64; 2],
    ) -> Option<NurbsSurface> {
        let weights = vec![1.0; poles.len()];
        let patch = swept(degree, inner, ends, poles, &weights, offset);
        rebuilt_wall(&patch, offset, 4.0, height)
    }

    /// The sweep by `offset` of a rational spline over `v` in `[0, 1]`.
    fn swept(
        degree: usize,
        inner: &[f64],
        ends: [f64; 2],
        poles: &[Point3],
        weights: &[f64],
        offset: Vec3,
    ) -> NurbsSurface {
        let mut knots = vec![ends[0]; degree + 1];
        knots.extend(inner);
        knots.extend(vec![ends[1]; degree + 1]);
        NurbsSurface::new(
            degree,
            1,
            knots,
            vec![0.0, 0.0, 1.0, 1.0],
            poles
                .iter()
                .map(|&pole| vec![pole, pole + offset])
                .collect(),
            weights.iter().map(|&weight| vec![weight; 2]).collect(),
        )
        .unwrap()
    }

    /// What `patch` is rebuilt to for the rectangle from `low` to `high` along
    /// the first `width` of its curve, whichever way that runs.
    fn rebuilt_wall(
        patch: &NurbsSurface,
        offset: Vec3,
        width: f64,
        [low, high]: [f64; 2],
    ) -> Option<NurbsSurface> {
        let ahead = patch.control_points()[1][0] - patch.control_points()[0][0];
        let ahead = Vec3::new(ahead.x(), ahead.y(), 0.0).normalize().unwrap() * width;
        let foot = Point3::new(0.0, 0.0, 0.0);
        let up = |z| Vec3::new(0.0, 0.0, z);
        let corners = [
            foot + up(low),
            foot + ahead + up(low),
            foot + ahead + up(high),
            foot + up(high),
        ];
        let mut topo = Topology::new();
        let wire = make_polygon_wire(&mut topo, &corners, 1e-7).unwrap();
        over_boundary(&topo, patch, offset, [wire]).unwrap()
    }

    /// The first 4 mm of the curve carry their wall from `0` to `5`, and the
    /// patch is at most `most` tall.
    fn assert_carries_wall(patch: &NurbsSurface, step: f64, most: f64, label: &str) {
        let ((first, last), (low, high)) = (patch.domain_u(), patch.domain_v());
        assert!((high - low) * step < most, "{label}: v in [{low}, {high}]");
        for i in 0..=4000 {
            let u = f64::from(i).mul_add((last - first) / 4000.0, first);
            let at = patch.evaluate(u, 0.0);
            if at.x().hypot(at.y()) > 4.0 {
                break;
            }
            for z in [0.0, 5.0] {
                let v = (z - at.z()) / step;
                assert!(v > low - 1e-9 && v < high + 1e-9, "{label}: v = {v} at {u}");
                let off = (patch.evaluate(u, v).z() - z).abs();
                assert!(off < 1e-9, "{label}: {off:e} off at {u}");
            }
        }
    }

    fn segment(z: f64) -> [Point3; 2] {
        [Point3::new(0.0, 0.0, z), Point3::new(4.0, 0.0, z)]
    }

    #[test]
    fn a_wall_far_along_its_sweep_is_read_from_its_curve() {
        for level in [0.0, 1e3, -1e6, 5e6, 1e7, -2.7e7] {
            for step in [0.09375, 1.0] {
                let patch =
                    rebuilt(&segment(level), Vec3::new(0.0, 0.0, step), [0.0, 5.0]).unwrap();
                for z in [0.0, 1.25, 5.0] {
                    let got = patch.evaluate(0.5, (z - level) / step);
                    let off = (got - Point3::new(2.0, 0.0, z)).length();
                    assert!(off < 1e-7 / 4.0, "level {level}, z {z}: {off:e} off");
                }
            }
        }
    }

    /// Walls whose sweep leans up to 60 degrees off their curve's normal, at
    /// every size up to the largest that is rebuilt.
    #[test]
    fn a_rebuilt_leaning_wall_holds_its_rims() {
        let (mut state, mut built, mut left) = (0x9e37_79b9_7f4a_7c15_u64, 0, 0);
        let mut unit = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1_u64 << 53) as f64
        };
        for _ in 0..4000 {
            let level = 10_f64.powf(4.0 + 4.0 * unit());
            let step = 10_f64.powf(2.0 * unit() - 1.0);
            let lean = (2.0 * unit() - 1.0) * std::f64::consts::FRAC_PI_3;
            let offset = Vec3::new(lean.sin(), 0.0, lean.cos()) * step;
            // The sweep comes down onto the wall from the side.
            let aside = Vec3::new(level * lean.tan(), 0.0, 0.0);
            let poles = segment(level).map(|pole| pole + aside);
            let slope = lean.tan() * 5.0;
            let corners = [[0.0, 0.0], [4.0, 0.0], [4.0 + slope, 5.0], [slope, 5.0]]
                .map(|[x, z]| Point3::new(x, 0.0, z));
            let patch = swept(1, &[], [0.0, 1.0], &poles, &[1.0; 2], offset);
            let mut topo = Topology::new();
            let wire = make_polygon_wire(&mut topo, &corners, 1e-7).unwrap();
            let Some(patch) = over_boundary(&topo, &patch, offset, [wire]).unwrap() else {
                // The curve is up to twice as far away along the sweep.
                assert!(level > 1.4e7, "a wall {level:e} from its curve is left");
                left += 1;
                continue;
            };
            built += 1;
            let (low, high) = patch.domain_v();
            assert!((high - low) * step < 20.0, "level {level:e}: {low}..{high}");
            for (corner, u) in corners.into_iter().zip([0.0, 1.0, 1.0, 0.0]) {
                let v = ((corner.z() - level) / offset.z()).clamp(low, high);
                let off = (patch.evaluate(u, v) - corner).length();
                assert!(off < 1e-7, "level {level:e}, lean {lean}: {off:e} off");
            }
        }
        assert!(built > 2000 && left > 200, "{built} built, {left} left");
    }

    /// At 1e10 mm one rounding of a coordinate is 2e-6 mm. Knots 1e308 apart
    /// overflow when the patch is evaluated between them.
    #[test]
    fn a_stretch_past_the_tolerance_leaves_the_patch_as_built() {
        let step = Vec3::new(0.0, 0.0, 0.09375);
        assert!(rebuilt(&segment(1e10), step, [0.0, 1.0]).is_none());
        for far in [1e10, 1.2e299] {
            let step = Vec3::new(0.0, 0.0, 1.1e-9);
            assert!(rebuilt(&segment(0.0), step, [-far, far]).is_none());
        }
    }

    /// The face uses the first segment alone. Where the rest runs one way the
    /// patch is as tall as the wall needs, however far the rest reaches.
    #[test]
    fn an_unused_part_of_the_curve_never_costs_the_wall_its_accuracy() {
        let step = Vec3::new(0.0, 0.0, 1.0);
        for (far, moved) in [(1e3, true), (1e6, true), (1e9, false), (1e18, false)] {
            let mut poles = segment(0.0).to_vec();
            poles.extend([Point3::new(6.0, 2.0, far), Point3::new(8.0, 0.0, -far)]);
            let patch = rebuilt(&poles, step, [0.0, 5.0]);
            assert_eq!(patch.is_some(), moved, "{far:e}");
            if let Some(patch) = patch {
                let (low, high) = patch.domain_v();
                assert!(low <= 0.0 && high >= 5.0 && high - low < 6.0, "{far:e}");
                for z in [0.0, 5.0] {
                    let off = (patch.evaluate(0.5, z) - Point3::new(2.0, 0.0, z)).length();
                    assert!(off < 1e-9, "{far:e}: {off:e} off");
                }
            }
        }
    }

    /// Past the face the curve comes back over the wall at another height, so
    /// a longer sweep would cover it twice.
    #[test]
    fn a_curve_that_comes_back_over_the_wall_leaves_the_patch_as_built() {
        for far in [1.0, 1e3, 1e6] {
            for reach in [1.0, 5.0] {
                let mut poles = segment(0.0).to_vec();
                poles.extend([Point3::new(4.0, 2.0, far), Point3::new(0.0, 0.0, far)]);
                let step = Vec3::new(0.0, 0.0, 1.0);
                assert!(rebuilt(&poles, step, [0.0, reach]).is_none(), "{far:e}");
            }
        }
    }

    /// A patch that carries its wall stands, though the curve is not level and
    /// the bound on the stretch leaves it.
    #[test]
    fn a_patch_that_carries_its_wall_stands() {
        let mut poles = segment(0.0).to_vec();
        poles.push(Point3::new(8.0, 0.0, 100.0));
        for (height, moved) in [(1.0, false), (1.001, true)] {
            let patch = rebuilt(&poles, Vec3::new(0.0, 0.0, 1.0), [0.0, height]);
            assert_eq!(patch.is_some(), moved, "{height}");
        }
    }

    /// The curve's middle is out of level by 2 mm over a twenty-fifth of its
    /// length: what a sampled boundary steps over.
    #[test]
    fn a_narrow_dip_in_the_curve_is_carried() {
        let mut poles =
            [0.0, 1.0, 2.0, 2.05, 2.1, 2.15, 3.0, 4.0].map(|x| Point3::new(x, 0.0, 0.0));
        poles[4] = Point3::new(2.1, 0.0, -4.0);
        for step in [1.0, 5.0] {
            let inner = [0.25, 0.51, 0.52, 0.54, 0.55];
            let offset = Vec3::new(0.0, 0.0, step);
            let patch = rebuilt_spline(2, &inner, [0.0, 1.0], &poles, offset, [0.0, 5.0]).unwrap();
            assert_carries_wall(&patch, step, 9.5, "dip");
        }
    }

    /// Two control points of the unused second span lie side by side across
    /// the sweep, exactly or (on a turned copy) to rounding. The curve still
    /// runs one way there.
    #[test]
    fn control_points_side_by_side_leave_a_curve_one_way() {
        for turn in [0.0, 0.7, 2.1, 4.0] {
            let (sin, cos) = f64::sin_cos(turn);
            let poles = [
                [0.0, 0.0, 0.0],
                [2.0, 0.0, 0.0],
                [4.0, 0.0, 0.0],
                [4.0, -10.0, 0.0],
                [8.0, 0.0, 1.0],
            ]
            .map(|[x, y, z]| Point3::new(x * cos - y * sin, x * sin + y * cos, z));
            let step = Vec3::new(0.0, 0.0, 1.0);
            let patch = rebuilt_spline(2, &[1.0, 1.0], [0.0, 2.0], &poles, step, [0.0, 5.0]);
            assert_carries_wall(&patch.unwrap(), 1.0, 5.1, &format!("turned {turn}"));
        }
    }

    /// The curve climbs a trillion times as far as it runs across: its chord,
    /// less the part of it along the sweep, is mostly rounding.
    #[test]
    fn a_curve_that_all_but_follows_the_sweep_is_read_square_to_it() {
        let poles = [[0.0, 0.0], [4e-6, 0.0], [8e-6, 1e7]].map(|[x, z]| Point3::new(x, 0.0, z));
        let offset = Vec3::new(0.0, 0.0, 2050.3);
        let patch = swept(1, &[1.0], [0.0, 2.0], &poles, &[1.0; 3], offset);
        // The patch as built carries the lower wall.
        assert!(rebuilt_wall(&patch, offset, 4e-6, [1000.0, 1005.0]).is_none());
        let patch = rebuilt_wall(&patch, offset, 4e-6, [3000.0, 3005.0]).unwrap();
        let (low, high) = patch.domain_v();
        for z in [3000.0, 3005.0] {
            let v = z / 2050.3;
            assert!(v >= low && v <= high, "z = {z} is off [{low}, {high}]");
            for u in [0.0, 0.5, 1.0] {
                let off = (patch.evaluate(u, v) - Point3::new(4e-6 * u, 0.0, z)).length();
                assert!(off < 1e-7, "z = {z}: {off:e} off at {u}");
            }
        }
    }

    /// The only plane the curve is level in leans a million times as far as it
    /// rises, so reading heights along it would round them away.
    #[test]
    fn a_curve_level_in_a_steep_plane_is_read_along_its_sweep() {
        let mut poles = segment(0.0).to_vec();
        poles.push(Point3::new(8.0, 1e-3, 1000.0));
        let patch = rebuilt(&poles, Vec3::new(0.0, 0.0, 1.0), [0.0, 5.0]).unwrap();
        assert_carries_wall(&patch, 1.0, 5.1, "steep plane");
    }

    /// Curves that never cover a line along the sweep twice, though a span of
    /// theirs runs square to the chord, or back along it.
    #[test]
    fn a_curve_runs_one_way_along_any_direction_its_steps_share() {
        let square = [[4.0, 2.0, 2.0], [8.0, 0.0, 3.0]];
        let back = [[2.0, 1.0, 50.0], [0.5, 2.0, 100.0]];
        for rest in [square, back] {
            let mut poles = segment(0.0).to_vec();
            poles.extend(rest.map(|[x, y, z]| Point3::new(x, y, z)));
            let patch = rebuilt(&poles, Vec3::new(0.0, 0.0, 1.0), [0.0, 5.0]).unwrap();
            let (low, high) = patch.domain_v();
            let carried = low <= 0.0 && high >= 5.0 && high - low < 5.1;
            assert!(carried, "{rest:?}: v in [{low}, {high}]");
        }
        // Back over the wall but for a hair, which no point on it can tell.
        for beside in [1e-12, 1e-9, 1e-3] {
            let mut poles = segment(0.0).to_vec();
            poles.extend([[1.0, 50.0], [0.5, 100.0]].map(|[x, z]| Point3::new(x, beside, z)));
            let patch = rebuilt(&poles, Vec3::new(0.0, 0.0, 1.0), [0.0, 5.0]);
            assert!(patch.is_none(), "{beside:e}");
        }
    }

    /// An unused span comes back 0.004 mm above the wall's base. A patch over
    /// more than the wall's height would hold the base twice.
    #[test]
    fn a_nearly_level_curve_that_comes_back_keeps_a_patch_that_may_carry_its_wall() {
        let mut poles = segment(0.0).to_vec();
        poles.extend([Point3::new(4.0, 2.0, 0.004), Point3::new(0.0, 0.0, 0.004)]);
        for (step, moved) in [(5.0, false), (4.997, false), (4.9, true), (1.0, true)] {
            let patch = rebuilt(&poles, Vec3::new(0.0, 0.0, step), [0.0, 5.0]);
            assert_eq!(patch.is_some(), moved, "{step}");
            if let Some(patch) = patch {
                let (low, high) = patch.domain_v();
                let carried = low <= 0.0 && high * step >= 5.0 - 1e-9;
                assert!(carried, "{step}: v in [{low}, {high}]");
            }
        }
    }

    /// The boundary of the wall over the curve's first 4 mm whose foot lies at
    /// `z = 0` and whose top is a parabola from 4 mm up to `peak` and back.
    fn arched_wall(topo: &mut Topology, degree: usize, peak: f64) -> WireId {
        let corners = [[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]]
            .map(|[x, z]| topo.add_vertex(Vertex::new(Point3::new(x, 0.0, z), 1e-7)));
        let poles: Vec<_> = (0..=degree)
            .map(|i| {
                let rise = (i * (degree - i)) as f64 / (degree * (degree - 1)) as f64;
                let z = (4.0 * (peak - 4.0)).mul_add(rise, 4.0);
                Point3::new(4.0 * (degree - i) as f64 / degree as f64, 0.0, z)
            })
            .collect();
        let knots = [0.0, 1.0].map(|end| vec![end; degree + 1]).concat();
        let rim = NurbsCurve::new(degree, knots, poles, vec![1.0; degree + 1]).unwrap();
        let edges = (0..4).map(|i| {
            let curve = match i {
                2 => EdgeCurve::NurbsCurve(rim.clone()),
                _ => EdgeCurve::Line,
            };
            let mut edge = Edge::new(corners[i], corners[(i + 1) % 4], curve);
            edge.set_trim((i == 2).then_some((0.0, 1.0)));
            OrientedEdge::new(topo.add_edge(edge), true)
        });
        let wire = Wire::new(edges.collect(), true).unwrap();
        topo.add_wire(wire)
    }

    /// The control points of the wall's top rise a millimetre past the patch,
    /// the rim itself only touches its end. The curve comes back 0.004 mm above
    /// the wall's foot, so a longer patch would hold the foot twice.
    #[test]
    fn control_points_past_the_patch_do_not_show_it_misses_the_wall() {
        let mut poles = segment(0.0).to_vec();
        poles.extend([Point3::new(4.0, 2.0, 0.004), Point3::new(0.0, 0.0, 0.004)]);
        let up = Vec3::new(0.0, 0.0, 5.0);
        let patch = swept(1, &[1.0, 2.0], [0.0, 3.0], &poles, &[1.0; 4], up);
        for (peak, moved) in [(5.0, false), (5.1, true)] {
            let mut topo = Topology::new();
            let wire = arched_wall(&mut topo, 2, peak);
            let patch = over_boundary(&topo, &patch, up, [wire]).unwrap();
            assert_eq!(patch.is_some(), moved, "{peak}");
            if let Some(patch) = patch {
                let (low, high) = patch.domain_v();
                assert!(low <= 0.0 && high * 5.0 >= peak, "v in [{low}, {high}]");
            }
        }
    }

    /// The unused second span leaves the wall straight along the sweep. Where
    /// it climbs 1e7 mm, a step back of 3e-8 mm is less than a rounding. The
    /// curve still comes back over the wall's corner, 0.3 mm above it, and a
    /// longer patch would hold that corner twice.
    #[test]
    fn a_curve_that_steps_back_over_a_corner_leaves_the_patch_as_built() {
        for back in [0.0, 2.0_f64.powi(-25)] {
            for (climb, step, moved) in [
                (1e7, 5.0, false),
                (1e7, 1.0, back == 0.0),
                (10.0, 5.0, false),
                (10.0, 1.0, back == 0.0),
            ] {
                let poles = [
                    [0.0, 0.0],
                    [2.0, 0.0],
                    [4.0, 0.0],
                    [4.0 - back, climb],
                    [8.0, 0.0],
                ]
                .map(|[x, z]| Point3::new(x, 0.0, z));
                let offset = Vec3::new(0.0, 0.0, step);
                let ends = [0.0, 2.0];
                let patch = rebuilt_spline(2, &[1.0, 1.0], ends, &poles, offset, [0.0, 5.0]);
                assert_eq!(patch.is_some(), moved, "{climb:e} by {step}, {back:e} back");
                if let Some(patch) = patch {
                    let most = if climb > 10.0 { 1e4 } else { 5.1 };
                    assert_carries_wall(&patch, step, most, "steep climb");
                }
            }
        }
    }

    /// A curve of 16 384 spans dips 0.1 mm below its wall. Every span is looked
    /// at once, and the exact reading, which walks the curve, is taken at a
    /// few points only.
    #[test]
    fn a_curve_of_many_spans_is_read_at_a_few_points() {
        let count = 1 << 14;
        let poles: Vec<_> = (0..=count)
            .map(|i| f64::from(i) / f64::from(count))
            .map(|at| Point3::new(4.0 * at, 0.0, -0.1 * (at * std::f64::consts::PI).sin()))
            .collect();
        let up = Vec3::new(0.0, 0.0, 1.0);
        let patch = rebuilt(&poles, up, [0.0, 5.0]).unwrap();
        let (low, high) = patch.domain_v();
        assert!(
            low.abs() < 1e-6 && (high - 5.1).abs() < 1e-6,
            "{low} {high}"
        );

        let mut topo = Topology::new();
        let corners =
            [[0.0, 0.0], [4.0, 0.0], [4.0, 5.0], [0.0, 5.0]].map(|[x, z]| Point3::new(x, 0.0, z));
        let wire = make_polygon_wire(&mut topo, &corners, 1e-7).unwrap();
        let boundary = boundary_reach(&topo, [wire].into_iter(), corners[0], up).unwrap();
        let curve = OneWay::new(&patch, up, up, 1e-12).unwrap();
        let tried = curve.standing_out(&boundary.unwrap());
        assert!(tried.len() <= 2 * MOST_TRIED, "{} points", tried.len());
    }

    /// Evaluating a curve takes the square of its degree, at a point in every
    /// span. A curve of many spans is ranked by its control points, and one of
    /// too high a degree leaves the patch as built.
    #[test]
    fn a_curve_of_a_high_degree_is_read_at_a_few_points() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        for (degree, spans) in [
            (MOST_DEGREE, 1),
            (MOST_DEGREE, MOST_SPANS),
            (MOST_DEGREE, MOST_SPANS + 1),
            (MOST_DEGREE, 1 << 14),
            (MOST_DEGREE + 1, 1),
            (100, 1 << 14),
            (2000, 1),
        ] {
            let count = degree + spans;
            let poles: Vec<_> = (0..count)
                .map(|i| i as f64 / (count - 1) as f64)
                .map(|at| Point3::new(4.0 * at, 0.0, -0.1 * (at * std::f64::consts::PI).sin()))
                .collect();
            let inner: Vec<_> = (1..spans).map(|i| i as f64).collect();
            let ends = [0.0, spans as f64];
            let patch = swept(degree, &inner, ends, &poles, &vec![1.0; count], up);
            let label = format!("degree {degree}, {spans} spans");
            let rebuilt = rebuilt_wall(&patch, up, 4.0, [0.0, 5.0]);
            assert_eq!(rebuilt.is_some(), degree <= MOST_DEGREE, "{label}");
            let Some(rebuilt) = rebuilt else { continue };
            assert_carries_wall(&rebuilt, 1.0, 5.2, &label);
            let curve = OneWay::new(&patch, up, up, 1e-12).unwrap();
            let spread = curve.spread();
            let ranked = spread.iter().map(|point| point.1);
            let poles = curve.climb.poles.iter().map(|pole| pole.0);
            let evaluated = !ranked.eq(poles);
            assert_eq!(evaluated, spans <= MOST_SPANS, "{label}");
            assert!(!evaluated || spread.len() <= 2 * MOST_SPANS + 1, "{label}");
        }
    }

    /// The same for the curves of the face's own boundary: a wall over a
    /// straight foot, its top a rim that peaks 0.1 mm past the patch.
    #[test]
    fn a_rim_of_a_high_degree_leaves_the_patch_as_built() {
        let up = Vec3::new(0.0, 0.0, 5.0);
        let patch = swept(1, &[], [0.0, 1.0], &segment(0.0), &[1.0; 2], up);
        for degree in [2, MOST_DEGREE, MOST_DEGREE + 1, 4096] {
            let mut topo = Topology::new();
            let wire = arched_wall(&mut topo, degree, 5.1);
            let rebuilt = over_boundary(&topo, &patch, up, [wire]).unwrap();
            assert_eq!(rebuilt.is_some(), degree <= MOST_DEGREE, "degree {degree}");
            if let Some(patch) = rebuilt {
                let (low, high) = patch.domain_v();
                assert!(low <= 0.0 && high * 5.0 >= 5.1, "v in [{low}, {high}]");
            }
        }
    }

    /// Control points two roundings back from the ones before them are out of
    /// order. Searching them as they stand found some past the end of a
    /// straight edge. On a side that leans by a few roundings only, the point
    /// of its line there lies well past the edge, and showed that the patch
    /// misses a wall it carries.
    #[test]
    fn points_picked_from_an_edge_lie_on_it() {
        let back = |x: f64, by: u32| (0..by).fold(x, |x, _| x.next_down());
        let mut poles: Vec<_> = (0..136)
            .map(|i| Point3::new(4.0 * f64::from(i) / 135.0, 0.0, 0.0))
            .collect();
        for i in (5..131).step_by(2) {
            poles[i] = Point3::new(back(poles[i - 1].x(), 2), 0.0, 0.0);
        }
        let inner: Vec<_> = (1..133).map(f64::from).collect();
        let up = Vec3::new(0.0, 0.0, 1.0);
        let weights = vec![1.0; poles.len()];
        let patch = swept(3, &inner, [0.0, 133.0], &poles, &weights, up);
        let curve = OneWay::new(&patch, up, up, 1e-12).unwrap();
        let mut picked = 0;
        for pole in &poles[4..131] {
            for (short, lean) in (0..6).flat_map(|short| (1..6).map(move |lean| (short, lean))) {
                let end = back(pole.x().next_up().next_up(), short);
                let ends = [(back(end, lean), 0.0), (end, 1.0)].map(|(x, z)| Vec3::new(x, 0.0, z));
                for (start, end) in [(ends[0], ends[1]), (ends[1], ends[0])] {
                    let boundary = Reach {
                        lines: vec![(start, end)],
                        ..Reach::EMPTY
                    };
                    for arm in curve.standing_out(&boundary) {
                        assert!((0.0..=1.0).contains(&arm.z()), "{arm:?} on {ends:?}");
                        picked += 1;
                    }
                }
            }
        }
        assert!(picked > 0);
    }

    /// Weights count by their ratios, however small they are. Too far apart
    /// for that, a curve is held by the hull of its control points.
    #[test]
    fn a_curve_is_cut_whatever_its_weights() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let origin = Point3::new(0.0, 0.0, 0.0);
        let poles = [0.0, 24.0, 0.0].map(|z| Point3::new(z / 24.0, 0.0, z));
        let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        for (least, most) in [
            (1.0, 1.0),
            (5e-324, 5e-324),
            (1e-323, 2e-323),
            (1e300, 1e300),
        ] {
            let weights = vec![least, most, least];
            let curve = NurbsCurve::new(2, knots.to_vec(), poles.to_vec(), weights).unwrap();
            let mut reach = Reach::EMPTY;
            let curve = EdgeCurve::NurbsCurve(curve);
            include_interior(&mut reach, &curve, (0.34, 0.66), origin, up, |_| origin);
            // At its middle the curve is `24 most / (least + most)` high.
            let peak = 24.0 / (least / most + 1.0);
            assert!((reach.high - peak).abs() < 0.2 * peak, "{}", reach.high);
            assert!(reach.high >= peak, "{} under {peak}", reach.high);
        }
        let weights = vec![1.0, 1e-200, 1.0];
        let curve = NurbsCurve::new(2, knots.to_vec(), poles.to_vec(), weights.clone()).unwrap();
        let mut reach = Reach::EMPTY;
        let curve = EdgeCurve::NurbsCurve(curve);
        include_interior(&mut reach, &curve, (0.34, 0.66), origin, up, |_| origin);
        assert!((reach.low, reach.high) == (0.0, 24.0), "{}", reach.high);
        // The swept curve itself has no such hull to fall back on.
        let poles = [[0.0, 0.0], [1.0, 24.0], [2.0, 0.0]].map(|[x, z]| Point3::new(x, 0.0, z));
        let patch = swept(2, &[], [0.0, 1.0], &poles, &weights, up);
        assert!(rebuilt_wall(&patch, up, 1.0, [0.0, 5.0]).is_none());
    }

    /// A stretch straight along the sweep has no one foot for a point on it.
    #[test]
    fn a_curve_that_runs_along_the_sweep_leaves_the_patch_as_built() {
        let mut poles = segment(0.0).to_vec();
        poles.extend([Point3::new(4.0, 0.0, 2.0), Point3::new(8.0, 0.0, 2.0)]);
        assert!(rebuilt(&poles, Vec3::new(0.0, 0.0, 1.0), [0.0, 5.0]).is_none());
        // One no longer than the tolerance is one point.
        poles[2] = Point3::new(4.0, 0.0, 5e-8);
        poles[3] = Point3::new(8.0, 0.0, 100.0);
        let patch = rebuilt(&poles, Vec3::new(0.0, 0.0, 1.0), [0.0, 5.0]).unwrap();
        assert_carries_wall(&patch, 1.0, 5.1, "short step");
    }

    /// Knots carry no size: two of these add up past the largest float.
    #[test]
    fn a_curve_is_cut_over_knots_of_any_size() {
        let mut poles = segment(0.0).to_vec();
        poles.push(Point3::new(8.0, 0.0, 100.0));
        for scale in [1e-300, 1e-12, 1.0, 1e12, 1e308] {
            let (inner, ends) = ([1.05 * scale], [scale, 1.1 * scale]);
            let step = Vec3::new(0.0, 0.0, 1.0);
            let patch = rebuilt_spline(1, &inner, ends, &poles, step, [0.0, 5.0]).unwrap();
            assert_carries_wall(&patch, 1.0, 5.1, &format!("knots {scale:e}"));
        }
    }

    /// Against the evaluated curve: a cut ends on it, holds every point of its
    /// part, and on parts of a hundredth of the curve holds little else.
    #[test]
    fn a_cut_curve_lies_between_its_control_points() {
        let mut state = 0x2545_f491_4f6c_dd1d_u64;
        let mut unit = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1_u64 << 53) as f64
        };
        for case in 0..400 {
            let degree = [1, 2, 3, 5, 12][case % 5];
            let inner = (4.0 * unit()) as usize * (1 + case % 2);
            let count = degree + 1 + inner;
            // Every other case doubles its inner knots, and every third is
            // not clamped.
            let mut knots: Vec<f64> = (0..inner)
                .map(|i| (1 + i / (1 + case % 2)) as f64)
                .collect();
            let past = knots.last().map_or(1.0, |last| last + 1.0);
            for i in 0..=degree {
                let out = if case % 3 == 0 { i as f64 } else { 0.0 };
                knots.insert(0, -out);
                knots.push(past + out);
            }
            let poles: Vec<Point3> = (0..count)
                .map(|_| Point3::new(unit(), unit(), 10.0 * unit() - 5.0))
                .collect();
            let weights: Vec<f64> = (0..count).map(|_| 0.2 + 3.0 * unit()).collect();
            let curve =
                NurbsCurve::new(degree, knots.clone(), poles.clone(), weights.clone()).unwrap();
            let heights = poles.iter().map(|pole| pole.z()).zip(weights);
            let (start, end) = (knots[degree], knots[count]);
            let first = (end - start).mul_add(0.99 * unit(), start);
            let last = first + (end - start) / 100.0;
            let cut = Rise::new(degree, &knots, heights).unwrap();
            let cut = cut.cut(first, last);
            assert_eq!(cut.knots.len(), cut.poles.len() + degree + 1, "case {case}");
            let (low, high) = Rise::range(&cut.poles).unwrap();
            let at = |i: i32| {
                curve
                    .evaluate(f64::from(i).mul_add((last - first) / 64.0, first))
                    .z()
            };
            for (pole, i) in [(cut.poles[0], 0), (cut.poles[cut.poles.len() - 1], 64)] {
                assert!((pole.0 - at(i)).abs() < 1e-11, "case {case}");
            }
            let (mut least, mut most) = (f64::INFINITY, f64::NEG_INFINITY);
            for i in 0..=64 {
                (least, most) = (least.min(at(i)), most.max(at(i)));
            }
            assert!(low < least + 1e-11 && high > most - 1e-11, "case {case}");
            assert!(
                high - low < 1.5 * (most - least) + 0.1,
                "case {case}: {low}..{high}, {least}..{most}"
            );
        }
    }
}
