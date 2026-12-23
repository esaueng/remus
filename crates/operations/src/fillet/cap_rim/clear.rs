//! Proof that the rounds fit the cap and that nothing else is in their way.
//!
//! In the plan, the cap's boundary at inset `w` is its old boundary with every
//! rounded edge moved `w` inward and each corner where its crossing stands.
//! It starts simple. Moved continuously it stays simple as long as no edge
//! shrinks away, no two neighbours meet at their other crossing, and no two
//! other edges touch; each of those is held here over the whole range of
//! insets, by halving ranges until a bound settles them, never by samples.
//! The material a round takes, or fills, is then exactly what lies between
//! two of those boundaries, and every other face of the body is held clear of
//! it by its distance from the balls that cover it.

use std::f64::consts::{PI, TAU};

use remus_check::distance::face_bounds::edge_span_bound;
use remus_math::aabb::Aabb3;
use remus_math::vec::{Point3, Vec2};
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::corner::{Corner, Meeting};
use super::read::{Cap, Shape, Side};

/// Halvings a single question may take before it is left unproven.
const BUDGET: usize = 1 << 16;
/// The part of the radius at which a ball that is still not clear is left
/// unproven.
const FINEST: f64 = 1e-3;

/// The least and greatest of a quantity.
type Span = (f64, f64);

struct Rounds<'a> {
    cap: &'a Cap,
    radius: f64,
    linear: f64,
}

/// `Some` when the rounds of `radius` along the cap's named edges are proven.
pub(super) fn proven(
    topo: &Topology,
    solid: SolidId,
    cap: &Cap,
    radius: f64,
    linear: f64,
) -> Option<()> {
    let rounds = Rounds {
        cap,
        radius,
        linear,
    };
    for index in 0..cap.sides.len() {
        rounds.keeps_length(index)?;
        rounds.crosses_once(index)?;
    }
    rounds.keep_apart(topo)?;
    rounds.reach_nothing_else(topo, solid)
}

impl Rounds<'_> {
    fn side(&self, index: usize) -> &Side {
        &self.cap.sides[index]
    }

    /// How far `side`'s end has slid along it over the insets `range`: read
    /// at both ends of the range and where the slide turns back, between
    /// which it runs one way.
    fn slide(&self, side: &Side, end: usize, range: Span) -> Option<Span> {
        let Some(corner) = side.corners[end] else {
            return Some((0.0, 0.0));
        };
        let mut span = (f64::INFINITY, f64::NEG_INFINITY);
        let turns = corner.turns(self.radius);
        let inside = turns.into_iter().filter(|w| *w > range.0 && *w < range.1);
        for w in [range.0, range.1].into_iter().chain(inside) {
            let slid = side.slides(end, corner.at(w)?)?;
            span = (span.0.min(slid), span.1.max(slid));
        }
        // An arc's end that slides past a quarter turn is no longer read on
        // one branch.
        (matches!(side.shape, Shape::Straight { .. }) || span.0.abs().max(span.1.abs()) < 0.5 * PI)
            .then_some(span)
    }

    /// The parameters `side` covers over the insets `range`, at the widest.
    fn covered(&self, side: &Side, range: Span) -> Option<Span> {
        let first = self.slide(side, 0, range)?;
        let last = self.slide(side, 1, range)?;
        Some((first.0, side.shape.length() + last.1))
    }

    /// Every edge a round reaches keeps some length at every inset.
    fn keeps_length(&self, index: usize) -> Option<()> {
        let side = self.side(index);
        if side.corners.iter().all(Option::is_none) {
            return Some(());
        }
        let least = 10.0 * self.linear;
        let mut open = vec![(0.0, self.radius)];
        let mut steps = 0;
        while let Some((from, to)) = open.pop() {
            let first = self.slide(side, 0, (from, to))?;
            let last = self.slide(side, 1, (from, to))?;
            let speed = side.shape.speed(from).min(side.shape.speed(to));
            let left = |first: f64, last: f64| (side.shape.length() + last - first) * speed;
            if left(first.1, last.0) > least {
                continue;
            }
            steps += 1;
            (left(first.0, last.1) > least && steps < 4096).then_some(())?;
            let middle = from.midpoint(to);
            open.extend([(from, middle), (middle, to)]);
        }
        Some(())
    }

    /// The side and the next one meet nowhere but at their corner. Their
    /// carriers cross once more, at the corner's mirror image in the line
    /// through both centres, or square on the straight one.
    fn crosses_once(&self, index: usize) -> Option<()> {
        let side = self.side(index);
        let [_, next] = side.beside;
        let after = self.side(next);
        let Some(corner) = side.corners[1] else {
            return Some(());
        };
        // On a wire of two edges that image is the other corner.
        if corner.meeting == Meeting::Smooth || side.beside[0] == next {
            return Some(());
        }
        let centre = |side: &Side| match side.shape {
            Shape::Round { centre, .. } => Some(centre),
            Shape::Straight { .. } | Shape::Other => None,
        };
        let (about, along) = match (centre(side), centre(after)) {
            (None, None) => return Some(()),
            (Some(a), Some(b)) => (a, b - a),
            (Some(a), None) => (a, corner.traces[1].inward),
            (None, Some(b)) => (b, corner.traces[0].inward),
        };
        let along = along * (1.0 / along.length());
        (along.x().is_finite() && along.y().is_finite()).then_some(())?;
        let vertex = after.start;
        let mirrored = |p: Vec2| {
            let from = vertex + p - about;
            about + along * (2.0 * along.dot(from)) - from
        };
        // The image as a parameter of each edge. It slides as the corner
        // does, the other way.
        let image = |side: &Side, w: f64| -> Option<f64> {
            let at = mirrored(corner.at(w)?);
            Some(match side.shape {
                Shape::Straight { along, .. } => along.dot(at - side.start),
                Shape::Round {
                    centre,
                    from,
                    sweep,
                    ..
                } => {
                    let away = at - centre;
                    let angle = (away.y().atan2(away.x()) - from) * sweep.signum();
                    // Read in the turn centred on the edge's middle.
                    let middle = 0.5 * sweep.abs();
                    middle + (angle - middle + PI).rem_euclid(TAU) - PI
                }
                Shape::Other => return None,
            })
        };
        let mut open = vec![(0.0, self.radius)];
        let mut steps = 0;
        while let Some(range) = open.pop() {
            let mut outside = false;
            for (side, end) in [(side, 1), (after, 0)] {
                let (low, high) = self.covered(side, range)?;
                let (a, b) = (image(side, range.0)?, image(side, range.1)?);
                // How far the corner slid bounds how far its image did.
                let slid = self.slide(side, end, range)?;
                let slack = (slid.1 - slid.0 - (a - b).abs()).max(0.0);
                let wrapped = (a - b).abs() > PI && !matches!(side.shape, Shape::Straight { .. });
                outside |= !wrapped && (a.max(b) + slack < low || a.min(b) - slack > high);
            }
            if outside {
                continue;
            }
            steps += 1;
            (steps < 4096).then_some(())?;
            let middle = range.0.midpoint(range.1);
            open.extend([(range.0, middle), (middle, range.1)]);
        }
        Some(())
    }

    /// Edges that are not neighbours keep apart at every inset.
    fn keep_apart(&self, topo: &Topology) -> Option<()> {
        let sides = &self.cap.sides;
        for i in 0..sides.len() {
            for j in i + 1..sides.len() {
                let (one, two) = (&sides[i], &sides[j]);
                let moves = [one, two].map(|side| side.corners.iter().any(Option::is_some));
                if !(moves[0] || moves[1]) || one.beside.contains(&j) {
                    continue;
                }
                match (one.shape, two.shape) {
                    (Shape::Other, _) => self.clear_of_box(topo, two, one)?,
                    (_, Shape::Other) => self.clear_of_box(topo, one, two)?,
                    _ => self.apart(one, two)?,
                }
            }
        }
        Some(())
    }

    /// The part of a side covered by insets `w` and parameters `t`, as a
    /// disc: its middle and radius.
    fn disc(side: &Side, w: Span, t: Span) -> (Vec2, f64) {
        let speed = side.shape.speed(w.0).max(side.shape.speed(w.1));
        let deep = if side.named { 0.5 * (w.1 - w.0) } else { 0.0 };
        (
            side.point(t.0.midpoint(t.1), Self::inset(side, w.0.midpoint(w.1))),
            deep.hypot(0.5 * (t.1 - t.0) * speed),
        )
    }

    const fn inset(side: &Side, w: f64) -> f64 {
        if side.named { w } else { 0.0 }
    }

    fn apart(&self, one: &Side, two: &Side) -> Option<()> {
        let whole = (0.0, self.radius);
        let mut open = vec![(whole, self.covered(one, whole)?, self.covered(two, whole)?)];
        let mut steps = 0;
        while let Some((w, s, t)) = open.pop() {
            let (p, a) = Self::disc(one, w, s);
            let (q, b) = Self::disc(two, w, t);
            if (p - q).length() > a + b + self.linear {
                continue;
            }
            steps += 1;
            (steps < BUDGET && a.max(b) > FINEST * self.radius).then_some(())?;
            // Halve what makes the discs largest.
            let long = |side: &Side, t: Span| (t.1 - t.0) * side.shape.speed(0.0);
            if w.1 - w.0 >= long(one, s).max(long(two, t)) {
                let middle = w.0.midpoint(w.1);
                for w in [(w.0, middle), (middle, w.1)] {
                    let within = |side: &Side, t: Span| -> Option<Span> {
                        let (low, high) = self.covered(side, w)?;
                        Some((t.0.max(low), t.1.min(high)))
                    };
                    let (s, t) = (within(one, s)?, within(two, t)?);
                    if s.0 <= s.1 && t.0 <= t.1 {
                        open.push((w, s, t));
                    }
                }
            } else if long(one, s) >= long(two, t) {
                let middle = s.0.midpoint(s.1);
                open.extend([(w, (s.0, middle), t), (w, (middle, s.1), t)]);
            } else {
                let middle = t.0.midpoint(t.1);
                open.extend([(w, s, (t.0, middle)), (w, s, (middle, t.1))]);
            }
        }
        Some(())
    }

    /// `side` keeps clear, at every inset, of the box another edge lies in.
    fn clear_of_box(&self, topo: &Topology, side: &Side, other: &Side) -> Option<()> {
        let bound = edge_span_bound(topo, other.edge).ok()?;
        bound.is_prunable().then_some(())?;
        self.strip(side, &mut |at, reach| {
            let middle = self.cap.lifted(at, 0.0);
            let reach = reach + self.linear;
            Some(bound.aabb().distance_squared_to_point(middle) > reach * reach)
        })
    }

    /// Cover the strip a side sweeps with discs until `clear` holds for each.
    fn strip(&self, side: &Side, clear: &mut dyn FnMut(Vec2, f64) -> Option<bool>) -> Option<()> {
        let whole = (0.0, self.radius);
        let mut open = vec![(whole, self.covered(side, whole)?)];
        let mut steps = 0;
        while let Some((w, t)) = open.pop() {
            let (at, reach) = Self::disc(side, w, t);
            if clear(at, reach)? {
                continue;
            }
            steps += 1;
            (steps < BUDGET && reach > FINEST * self.radius).then_some(())?;
            if side.named && w.1 - w.0 >= (t.1 - t.0) * side.shape.speed(0.0) {
                let middle = w.0.midpoint(w.1);
                for w in [(w.0, middle), (middle, w.1)] {
                    let (low, high) = self.covered(side, w)?;
                    let t = (t.0.max(low), t.1.min(high));
                    if t.0 <= t.1 {
                        open.push((w, t));
                    }
                }
            } else {
                let middle = t.0.midpoint(t.1);
                open.extend([(w, (t.0, middle)), (w, (middle, t.1))]);
            }
        }
        Some(())
    }

    /// No face but the cap and the walls at hand reaches what a round takes
    /// or fills, and where it fills, none stands in the ball.
    fn reach_nothing_else(&self, topo: &Topology, solid: SolidId) -> Option<()> {
        let faces: Vec<(FaceId, Option<Aabb3>, bool)> = solid_faces(topo, solid)
            .ok()?
            .into_iter()
            .map(|face| {
                let bound = crate::blend_ops::loose_bound(topo, face).ok()?;
                let spline = matches!(topo.face(face).ok()?.surface(), FaceSurface::Nurbs(_));
                Some((face, bound, spline))
            })
            .collect::<Option<_>>()?;
        for (index, side) in self.cap.sides.iter().enumerate() {
            if !side.named {
                continue;
            }
            let known = self.cap.carries(index);
            let mut others = faces.iter().filter(|(face, ..)| !known.contains(face));
            others.try_for_each(|(face, bound, spline)| {
                let clear = |at: Point3, reach: f64| -> Option<bool> {
                    let reach = reach + self.linear;
                    if let Some(bound) = bound
                        && bound.distance_squared_to_point(at) > reach * reach
                    {
                        return Some(true);
                    }
                    // A nearest point on a spline is found by a search, which
                    // proves nothing about the points it did not find.
                    if *spline {
                        return Some(false);
                    }
                    let found = crate::distance::point_to_face(topo, at, *face).ok()?;
                    Some(found.distance > reach)
                };
                self.filling_clear(side, &clear)?;
                if self.cap.convex {
                    Some(())
                } else {
                    self.ball_clear(side, &clear)
                }
            })?;
        }
        Some(())
    }

    /// Cover what lies between the cap, the wall and the round's surface.
    fn filling_clear(
        &self,
        side: &Side,
        clear: &dyn Fn(Point3, f64) -> Option<bool>,
    ) -> Option<()> {
        let whole = (0.0, self.radius);
        // The round's surface stands this far off the cap at inset `w`.
        let high = |w: f64| self.radius - (w * (2.0 * self.radius - w)).max(0.0).sqrt();
        let mut open = vec![(whole, self.covered(side, whole)?, whole)];
        let mut steps = 0;
        while let Some((w, t, h)) = open.pop() {
            let (at, flat) = Self::disc(side, w, t);
            let reach = flat.hypot(0.5 * (h.1 - h.0));
            if h.0 > high(w.0) || clear(self.cap.lifted(at, h.0.midpoint(h.1)), reach)? {
                continue;
            }
            steps += 1;
            (steps < BUDGET && reach > FINEST * self.radius).then_some(())?;
            let long = (t.1 - t.0) * side.shape.speed(0.0).max(side.shape.speed(self.radius));
            if long >= (w.1 - w.0).max(h.1 - h.0) {
                let middle = t.0.midpoint(t.1);
                open.extend([(w, (t.0, middle), h), (w, (middle, t.1), h)]);
            } else if h.1 - h.0 >= w.1 - w.0 {
                let middle = h.0.midpoint(h.1);
                open.extend([(w, t, (h.0, middle)), (w, t, (middle, h.1))]);
            } else {
                let middle = w.0.midpoint(w.1);
                for w in [(w.0, middle), (middle, w.1)] {
                    let (low, high) = self.covered(side, w)?;
                    let t = (t.0.max(low), t.1.min(high));
                    if t.0 <= t.1 {
                        open.push((w, t, h));
                    }
                }
            }
        }
        Some(())
    }

    /// The whole ball is clear over the stretch where it touches both the
    /// cap and the wall: up to the edge's own ends, or to where it comes to
    /// rest against the next wall.
    fn ball_clear(&self, side: &Side, clear: &dyn Fn(Point3, f64) -> Option<bool>) -> Option<()> {
        let mut stretch = [0.0, side.shape.length()];
        for (end, stop) in stretch.iter_mut().enumerate() {
            let corner = side.corners[end]?;
            if corner.meeting == Meeting::Smooth {
                continue;
            }
            let rest = Corner {
                meeting: Meeting::Mitre,
                ..corner
            };
            if !rest.crosses(self.radius) {
                continue;
            }
            let slid = side.slides(end, rest.at(self.radius)?)?;
            *stop += if end == 0 {
                slid.max(0.0)
            } else {
                slid.min(0.0)
            };
        }
        let speed = side.shape.speed(self.radius);
        let mut open = vec![(stretch[0], stretch[1])];
        let mut steps = 0;
        while let Some((from, to)) = open.pop() {
            if from > to {
                continue;
            }
            let half = 0.5 * (to - from) * speed;
            let at = side.point(from.midpoint(to), self.radius);
            if clear(self.cap.lifted(at, self.radius), self.radius + half)? {
                continue;
            }
            steps += 1;
            (steps < BUDGET && half > FINEST * self.radius).then_some(())?;
            let middle = from.midpoint(to);
            open.extend([(from, middle), (middle, to)]);
        }
        Some(())
    }
}
