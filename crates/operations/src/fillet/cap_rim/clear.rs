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

use remus_check::classify::BodyShells;
use remus_check::distance::face_bounds::edge_span_bound;
use remus_check::distance::point_to_face_of;
use remus_math::aabb::Aabb3;
use remus_math::vec::{Point3, Vec2};
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::corner::{Corner, Meeting, cross};
use super::gap::Piece;
use super::read::{Cap, Shape, Side};

/// Halvings a single question may take before it is left unproven.
const BUDGET: usize = 1 << 16;
/// The part of the radius at which a ball that is still not clear is left
/// unproven.
const FINEST: f64 = 1e-3;

/// The least and greatest of a quantity.
type Span = (f64, f64);

fn centre(side: &Side) -> Option<Vec2> {
    match side.shape {
        Shape::Round { centre, .. } => Some(centre),
        Shape::Straight { .. } | Shape::Other => None,
    }
}

/// A face, with the box it certainly lies in and whether it is a spline.
struct Obstacle {
    face: FaceId,
    bound: Option<Aabb3>,
    spline: bool,
}

impl Obstacle {
    fn read(topo: &Topology, face: FaceId) -> Option<Self> {
        Some(Self {
            face,
            bound: crate::blend_ops::loose_bound(topo, face).ok()?,
            spline: matches!(topo.face(face).ok()?.surface(), FaceSurface::Nurbs(_)),
        })
    }

    /// Whether the face, one of `body`'s, keeps more than `reach` from `at`.
    fn clear(&self, topo: &Topology, body: &BodyShells, at: Point3, reach: f64) -> Option<bool> {
        if let Some(bound) = &self.bound
            && bound.distance_squared_to_point(at) > reach * reach
        {
            return Some(true);
        }
        // A nearest point on a spline is found by a search, which proves
        // nothing about the points it did not find.
        if self.spline {
            return Some(false);
        }
        let (distance, _) = point_to_face_of(
            topo,
            body,
            at,
            self.face,
            remus_check::distance::DistanceOptions::default(),
        )
        .ok()??;
        Some(distance > reach)
    }
}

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
        if [side, after].iter().all(|side| centre(side).is_none()) {
            return Some(());
        }
        let mut open = vec![(0.0, self.radius)];
        let mut steps = 0;
        while let Some(range) = open.pop() {
            let mut outside = false;
            for (side, end) in [(side, 1), (after, 0)] {
                let (low, high) = self.covered(side, range)?;
                let image = |w: f64| self.image([index, next], corner, side, w);
                let (a, b) = (image(range.0)?, image(range.1)?);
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

    /// Where the moved carriers of two consecutive sides that meet at `corner`
    /// cross again at inset `w`, as a parameter of `on`, one of the two.
    /// `None` for two straight ones, which never do.
    fn image(&self, pair: [usize; 2], corner: Corner, on: &Side, w: f64) -> Option<f64> {
        let [side, after] = pair.map(|index| self.side(index));
        let (about, along) = match (centre(side), centre(after)) {
            (None, None) => return None,
            (Some(a), Some(b)) => (a, b - a),
            (Some(a), None) => (a, corner.traces[1].inward),
            (None, Some(b)) => (b, corner.traces[0].inward),
        };
        let along = along * (1.0 / along.length());
        (along.x().is_finite() && along.y().is_finite()).then_some(())?;
        let from = after.start + corner.at(w)? - about;
        let at = about + along * (2.0 * along.dot(from)) - from;
        Some(match on.shape {
            Shape::Straight { along, .. } => along.dot(at - on.start),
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
        let faces = solid_faces(topo, solid)
            .ok()?
            .into_iter()
            .map(|face| Obstacle::read(topo, face))
            .collect::<Option<Vec<_>>>()?;
        let body = BodyShells::of_solid(solid);
        for (index, side) in self.cap.sides.iter().enumerate() {
            if !side.named {
                continue;
            }
            let known = self.cap.carries(index);
            for other in faces.iter().filter(|other| !known.contains(&other.face)) {
                let clear =
                    |at: Point3, reach: f64| other.clear(topo, &body, at, reach + self.linear);
                self.filling_clear(side, &clear)?;
            }
            if !self.cap.convex {
                let stretch = self.rolls(topo, index)?;
                self.rolls_free((topo, &body), index, stretch, &faces)?;
            }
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

    /// The stretch of a side, along its foot, over which the ball rolls: up to
    /// the edge's own ends, or to where it comes to rest against the next
    /// wall. `None` where it comes to rest against both before it touches the
    /// side at all, so that no ball rolls there and there is no round.
    fn rolls(&self, topo: &Topology, index: usize) -> Option<Span> {
        let side = self.side(index);
        let mut stretch = [0.0, side.shape.length()];
        for end in 0..2 {
            stretch[end] = self.rests(topo, index, end)?;
        }
        let long = (stretch[1] - stretch[0]) * side.shape.speed(self.radius);
        (long > 10.0 * self.linear).then_some((stretch[0], stretch[1]))
    }

    /// How far along a side towards `end` the ball rolls before the wall
    /// there stops it, as a parameter of the side.
    fn rests(&self, topo: &Topology, index: usize, end: usize) -> Option<f64> {
        let side = self.side(index);
        let corner = side.corners[end]?;
        let own = if end == 0 { 0.0 } else { side.shape.length() };
        let [before, after] = corner.traces.map(|trace| trace.inward);
        // Past a wall that turns away the ball rolls on to the corner.
        if corner.meeting == Meeting::Smooth || cross(before, after) <= 0.0 {
            return Some(own);
        }
        let next = self.side(side.beside[end]);
        // Parameters of the next wall, counted from the corner on.
        let on = |at: f64| {
            if end == 0 {
                next.shape.length() - at
            } else {
                at
            }
        };
        let stands = |at: f64| -> Option<bool> {
            let touch = self.cap.lifted(next.point(on(at), 0.0), self.radius);
            let found = crate::distance::point_to_face(topo, touch, next.wall).ok()?;
            Some(found.distance <= self.linear)
        };
        // At rest it stands one radius from both walls.
        let rest = Corner {
            meeting: Meeting::Mitre,
            ..corner
        };
        if rest.crosses(self.radius) {
            let p = rest.at(self.radius)?;
            let touch = next.slides(1 - end, p)?;
            if stands(if end == 0 { -touch } else { touch })? {
                let slid = side.slides(end, p)?;
                // Never on past the edge itself.
                return Some(
                    own + if end == 0 {
                        slid.max(0.0)
                    } else {
                        slid.min(0.0)
                    },
                );
            }
        }
        // The wall ends before the ball could touch it: the ball rolls on
        // until it touches that end.
        let long = match self.cap.reach(topo, next) {
            Some((low, high)) => {
                if end == 0 {
                    next.shape.length() - low
                } else {
                    high
                }
            }
            None => next.shape.length(),
        };
        stands(long)?.then_some(())?;
        let [near, far] = self.meets(side, next.point(on(long), 0.0))?;
        // It comes from the side's far end.
        Some(if end == 0 {
            near.max(far).max(own)
        } else {
            near.min(far).min(own)
        })
    }

    /// The parameters of a side at which the ball rolling along it touches an
    /// upright line at `p`.
    fn meets(&self, side: &Side, p: Vec2) -> Option<[f64; 2]> {
        let (middle, half) = match side.shape {
            Shape::Straight { along, .. } => {
                let from = p - side.point(0.0, self.radius);
                let off = cross(along, from);
                let half = (self.radius - off) * (self.radius + off);
                (along.dot(from), half.sqrt())
            }
            Shape::Round { centre, sweep, .. } => {
                let (own, from) = (side.shape.speed(self.radius), p - centre);
                let far = from.length();
                let half =
                    (far - self.radius).mul_add(far + self.radius, own * own) / (2.0 * own * far);
                let start = side.point(0.0, self.radius) - centre;
                let turned = cross(start, from).atan2(start.dot(from)) * sweep.signum();
                // Read in the turn centred on the edge's middle.
                let middle = 0.5 * sweep.abs();
                let at = middle + (turned - middle + PI).rem_euclid(TAU) - PI;
                (at, half.acos())
            }
            Shape::Other => return None,
        };
        half.is_finite().then_some([middle - half, middle + half])
    }

    /// The line or arc of the plan the wall of `side` stands on, over all the
    /// wall reaches. `None` for a wall that is not upright.
    fn stands_on(&self, topo: &Topology, side: &Side) -> Option<Piece> {
        self.cap.upright(topo, side, self.linear).then_some(())?;
        match self.cap.reach(topo, side) {
            Some(reach) => Piece::of(side, reach, 0.0),
            None => Piece::whole(side),
        }
    }

    /// The ball rolling over a `stretch` of the side meets none of `faces`. It
    /// may touch the walls it comes to rest on, and the ones after those,
    /// which share their ends; everything else has to keep off.
    fn rolls_free(
        &self,
        (topo, body): (&Topology, &BodyShells),
        index: usize,
        stretch: Span,
        faces: &[Obstacle],
    ) -> Option<()> {
        let side = self.side(index);
        let [before, after] = side.beside;
        let near = [
            before,
            after,
            self.side(before).beside[0],
            self.side(after).beside[1],
        ]
        .map(|index| self.side(index).wall);
        for other in faces {
            // It lies on the cap and its own wall all the way.
            if other.face == self.cap.face || other.face == side.wall {
                continue;
            }
            let wall = self.cap.sides.iter().find(|side| side.wall == other.face);
            let wall = wall.and_then(|wall| self.stands_on(topo, wall));
            let least = if near.contains(&other.face) {
                self.radius - self.linear
            } else {
                self.radius + self.linear
            };
            self.ball_clear(side, stretch, &|span, at, reach| {
                if let Some(wall) = &wall
                    && Piece::of(side, span, self.radius)?.gap(wall) >= least
                {
                    return Some(true);
                }
                other.clear(topo, body, at, reach + self.linear)
            })?;
        }
        Some(())
    }

    /// The whole ball is clear over a `stretch` of the side.
    fn ball_clear(
        &self,
        side: &Side,
        stretch: Span,
        clear: &dyn Fn(Span, Point3, f64) -> Option<bool>,
    ) -> Option<()> {
        // No stretch is no proof.
        (stretch.0 <= stretch.1).then_some(())?;
        let speed = side.shape.speed(self.radius);
        let mut open = vec![stretch];
        let mut steps = 0;
        while let Some((from, to)) = open.pop() {
            let half = 0.5 * (to - from) * speed;
            let at = side.point(from.midpoint(to), self.radius);
            let at = self.cap.lifted(at, self.radius);
            if clear((from, to), at, self.radius + half)? {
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
