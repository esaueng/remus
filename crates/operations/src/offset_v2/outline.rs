//! Exact rounded growth of a planar outline of lines and circular arcs.
//!
//! Tier: native (`grow_solid` only; no binding reaches it).
//!
//! The points within `d` of a planar region are bounded by pieces of a known
//! finite set of curves: every boundary piece moved out by `d` along its
//! normal, and an arc of radius `d` about every convex corner. [`grow`] cuts
//! those raw curves wherever two of them (or the revolution axis) cross and
//! keeps the stretches no part of the source boundary comes nearer to than
//! `d`. A raw point has a boundary point at distance exactly `d` on its outer
//! side, so "no nearer boundary" alone puts it on the grown outline: the test
//! needs no containment query, and it finds every edge the growth uses up,
//! every hole it closes and every notch it bridges, however far apart in the
//! source the pieces that meet there are.
//!
//! Every decision is closed form and must be clear. A tangential contact, a
//! coincident pair, a stretch whose clearance falls between rounding and the
//! linear tolerance, a grown piece shorter than [`MIN_PIECE`] or an end that
//! does not meet exactly one other end refuses by name.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::compact_sort::CompactSort;
use remus_math::vec::{Point2, Vec2};

/// Ends closer than this are one point.
pub(super) const WELD: f64 = 1e-8;
/// Curves nearer than this without crossing are in contact, and a clearance
/// this small is no clearance.
const TOUCH: f64 = 1e-7;
/// The largest rounding of a clearance that counts as zero.
const ROUNDING: f64 = 1e-9;
/// No source or grown piece may be shorter.
pub(super) const MIN_PIECE: f64 = 1e-5;
/// A concave arc whose radius is this close to the distance closes on its own
/// centre, and a tube this close to the axis only touches it.
pub(super) const CLOSING: f64 = 1e-4;
/// The most source pieces read.
const MAX_PIECES: usize = 512;

/// A refusal, in words.
pub(super) type Refusal = &'static str;

/// One boundary piece, traversed with the material on its left.
#[derive(Debug, Clone, Copy)]
pub(super) enum Piece {
    /// A segment from `a` to `b`.
    Line { a: Point2, b: Point2 },
    /// An arc from `a` at angle `from` about `center` through `sweep`
    /// (positive anticlockwise) to `b`.
    Arc {
        center: Point2,
        radius: f64,
        from: f64,
        sweep: f64,
        a: Point2,
        b: Point2,
    },
}

fn cross(a: Vec2, b: Vec2) -> f64 {
    a.x() * b.y() - a.y() * b.x()
}

/// The right-hand normal: outward when the material lies on the left.
pub(super) fn right(t: Vec2) -> Vec2 {
    Vec2::new(t.y(), -t.x())
}

fn on_circle(center: Point2, radius: f64, angle: f64) -> Point2 {
    center + Vec2::new(angle.cos(), angle.sin()) * radius
}

impl Piece {
    pub(super) fn arc(center: Point2, radius: f64, from: f64, sweep: f64) -> Self {
        Self::Arc {
            center,
            radius,
            from,
            sweep,
            a: on_circle(center, radius, from),
            b: on_circle(center, radius, from + sweep),
        }
    }

    pub(super) const fn start(&self) -> Point2 {
        match self {
            Self::Line { a, .. } | Self::Arc { a, .. } => *a,
        }
    }

    pub(super) const fn end(&self) -> Point2 {
        match self {
            Self::Line { b, .. } | Self::Arc { b, .. } => *b,
        }
    }

    pub(super) fn length(&self) -> f64 {
        match self {
            Self::Line { a, b } => (*b - *a).length(),
            Self::Arc { radius, sweep, .. } => radius * sweep.abs(),
        }
    }

    /// The point at fraction `t` of the piece's length.
    pub(super) fn at(&self, t: f64) -> Point2 {
        match self {
            Self::Line { a, b } => *a + (*b - *a) * t,
            Self::Arc {
                center,
                radius,
                from,
                sweep,
                ..
            } => on_circle(*center, *radius, from + sweep * t),
        }
    }

    /// Unit direction of travel at fraction `t`.
    pub(super) fn tangent(&self, t: f64) -> Vec2 {
        match self {
            Self::Line { a, b } => {
                let along = *b - *a;
                along * (1.0 / along.length())
            }
            Self::Arc { from, sweep, .. } => {
                let angle = from + sweep * t;
                Vec2::new(-angle.sin(), angle.cos()) * sweep.signum()
            }
        }
    }

    /// The same points traversed the other way.
    pub(super) fn reversed(&self) -> Self {
        match *self {
            Self::Line { a, b } => Self::Line { a: b, b: a },
            Self::Arc {
                center,
                radius,
                from,
                sweep,
                a,
                b,
            } => Self::Arc {
                center,
                radius,
                from: from + sweep,
                sweep: -sweep,
                a: b,
                b: a,
            },
        }
    }

    /// The piece with its ends placed on `a` and `b`, points it already ends
    /// at to within the weld distance.
    pub(super) const fn with_ends(self, a: Point2, b: Point2) -> Self {
        match self {
            Self::Line { .. } => Self::Line { a, b },
            Self::Arc {
                center,
                radius,
                from,
                sweep,
                ..
            } => Self::Arc {
                center,
                radius,
                from,
                sweep,
                a,
                b,
            },
        }
    }

    /// The stretch between fractions `t0 < t1`, ending on `a` and `b`.
    fn stretch(&self, t0: f64, t1: f64, a: Point2, b: Point2) -> Self {
        match *self {
            Self::Line { .. } => Self::Line { a, b },
            Self::Arc {
                center,
                radius,
                from,
                sweep,
                ..
            } => Self::Arc {
                center,
                radius,
                from: from + sweep * t0,
                sweep: sweep * (t1 - t0),
                a,
                b,
            },
        }
    }

    /// Distance from `p` to the nearest point of the piece.
    fn distance(&self, p: Point2) -> f64 {
        let ends = (p - self.start()).length().min((p - self.end()).length());
        match self {
            Self::Line { a, b } => {
                let along = *b - *a;
                let t = (p - *a).dot(along) / along.dot(along);
                if (0.0..=1.0).contains(&t) {
                    ends.min((cross(along, p - *a) / along.length()).abs())
                } else {
                    ends
                }
            }
            Self::Arc { center, radius, .. } => match self.fraction(p, 0.0) {
                Some(_) => ends.min(((p - *center).length() - radius).abs()),
                None => ends,
            },
        }
    }

    /// The fraction at which the piece passes `p`, a point of its carrier, or
    /// `None` when it lies more than `slack` past either end. An arc answers
    /// for any point off its centre, by its direction.
    fn fraction(&self, p: Point2, slack: f64) -> Option<f64> {
        match self {
            Self::Line { a, b } => {
                let along = *b - *a;
                let length = along.length();
                let s = (p - *a).dot(along) / length;
                (s >= -slack && s <= length + slack).then(|| (s / length).clamp(0.0, 1.0))
            }
            Self::Arc {
                center,
                radius,
                from,
                sweep,
                ..
            } => {
                let v = p - *center;
                let turn = ((v.y().atan2(v.x()) - from) * sweep.signum()).rem_euclid(TAU);
                let slack = slack / radius;
                let span = sweep.abs();
                if turn <= span + slack {
                    Some((turn / span).min(1.0))
                } else {
                    (turn >= TAU - slack).then_some(0.0)
                }
            }
        }
    }

    /// Whether the piece is one whole circle.
    pub(super) fn is_circle(&self) -> bool {
        matches!(self, Self::Arc { sweep, .. } if (sweep.abs() - TAU).abs() < 1e-12)
    }

    /// `∮ (x dy − y dx) / 2` over the piece.
    fn area_term(&self) -> f64 {
        match self {
            Self::Line { a, b } => 0.5 * (a.x() * b.y() - a.y() * b.x()),
            Self::Arc {
                center,
                radius,
                sweep,
                a,
                b,
                ..
            } => {
                let chord = *b - *a;
                0.5 * (radius * radius * sweep + center.x() * chord.y() - center.y() * chord.x())
            }
        }
    }

    /// `π ∫ x² dy` over the piece: its share of the volume its region sweeps
    /// in one turn about `x = 0`.
    fn turned_term(&self) -> f64 {
        match self {
            Self::Line { a, b } => {
                PI / 3.0 * (a.x() * a.x() + a.x() * b.x() + b.x() * b.x()) * (b.y() - a.y())
            }
            Self::Arc {
                center,
                radius: r,
                from,
                sweep,
                ..
            } => {
                let c = center.x();
                let (s0, c0) = from.sin_cos();
                let (s1, c1) = (from + sweep).sin_cos();
                let first = s1 - s0;
                let second = 0.5 * (sweep + s1 * c1 - s0 * c0);
                let third = first - (s1 * s1 * s1 - s0 * s0 * s0) / 3.0;
                PI * r * (c * c * first + 2.0 * c * r * second + r * r * third)
            }
        }
    }
}

/// Signed area of a closed chain, positive with the inside on its left.
pub(super) fn area(chain: &[Piece]) -> f64 {
    chain.iter().map(Piece::area_term).sum()
}

/// Volume swept in one turn about `x = 0` by the region a chain bounds with
/// the axis.
pub(super) fn turned_volume(chain: &[Piece]) -> f64 {
    chain.iter().map(Piece::turned_term).sum()
}

/// A connected run of boundary pieces, each ending where the next starts.
#[derive(Debug, Clone)]
pub(super) struct Chain {
    pub(super) pieces: Vec<Piece>,
    /// The last piece ends where the first starts. An open chain runs from
    /// the axis `x = 0` back to it.
    pub(super) closed: bool,
}

/// How a chain turns from one piece into the next.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Joint {
    /// The pieces share their tangent.
    Smooth,
    /// A left turn by this angle: the growth rolls round the corner.
    Convex(f64),
    /// A right turn by this angle: the grown pieces trim each other.
    Reflex(f64),
}

/// Read the joint between directions of travel `into` and `out` for a growth
/// by `d`.
pub(super) fn joint(into: Vec2, out: Vec2, d: f64) -> Result<Joint, Refusal> {
    let turn = cross(into, out).atan2(into.dot(out));
    let gap = turn.abs() * d.max(1.0);
    if gap <= WELD {
        return Ok(Joint::Smooth);
    }
    if gap < MIN_PIECE {
        return Err("a corner of the outline is too nearly smooth to be read as either");
    }
    if turn.abs() > PI - 1e-6 {
        return Err("the outline turns back on itself at a cusp");
    }
    Ok(if turn > 0.0 {
        Joint::Convex(turn)
    } else {
        Joint::Reflex(-turn)
    })
}

/// What a grown piece came from: `(chain, index)` of the source piece moved
/// out, or of the piece whose start is the corner rolled round (one past the
/// last for the corner an open chain ends in on the axis).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Source {
    Piece(usize, usize),
    Corner(usize, usize),
}

/// A chain of the grown outline and where each piece came from.
#[derive(Debug, Clone)]
pub(super) struct Grown {
    pub(super) chain: Chain,
    pub(super) sources: Vec<Source>,
}

struct Raw {
    piece: Piece,
    source: Source,
    /// Raw curves this one runs into smoothly: their only common point is
    /// the joint.
    next: Option<Source>,
}

/// `piece` moved out by `d`, or `None` for a concave arc the growth takes
/// past its centre: every other point of such an arc is nearer to its image
/// than `d`.
fn moved_out(piece: &Piece, d: f64) -> Result<Option<Piece>, Refusal> {
    Ok(match *piece {
        Piece::Line { a, b } => {
            let out = right(piece.tangent(0.0)) * d;
            Some(Piece::Line {
                a: a + out,
                b: b + out,
            })
        }
        Piece::Arc {
            center,
            radius,
            from,
            sweep,
            ..
        } => {
            let grown = if sweep > 0.0 { radius + d } else { radius - d };
            if sweep < 0.0 && grown.abs() <= CLOSING {
                return Err("the distance closes a concave round exactly on its centre");
            }
            (grown > 0.0).then(|| Piece::arc(center, grown, from, sweep))
        }
    })
}

fn raw_curves(chains: &[Chain], d: f64) -> Result<Vec<Raw>, Refusal> {
    let mut raw = Vec::new();
    for (c, chain) in chains.iter().enumerate() {
        let n = chain.pieces.len();
        for (i, piece) in chain.pieces.iter().enumerate() {
            if piece.length() < MIN_PIECE {
                return Err("the outline has an edge too short to grow");
            }
            // The corner this piece starts at. An open chain starts on the
            // axis, where its mirror image arrives.
            let out = piece.tangent(0.0);
            let into = if i > 0 || chain.closed {
                chain.pieces[(i + n - 1) % n].tangent(1.0)
            } else {
                Vec2::new(out.x(), -out.y())
            };
            let own = Source::Piece(c, i);
            let corner = Source::Corner(c, i);
            let arrives = match joint(into, out, d)? {
                Joint::Smooth => Some(own),
                Joint::Convex(_) => Some(corner),
                Joint::Reflex(_) => None,
            };
            if let Joint::Convex(turn) = joint(into, out, d)? {
                let normal = right(out);
                let end = normal.y().atan2(normal.x());
                // Only half of a corner on the axis is on this side of it.
                let sweep = if i > 0 || chain.closed {
                    turn
                } else {
                    end + FRAC_PI_2
                };
                raw.push(Raw {
                    piece: Piece::arc(piece.start(), d, end - sweep, sweep),
                    source: corner,
                    next: Some(own),
                });
            }
            // Close the smooth link from the previous piece's own curve.
            let before = Source::Piece(c, (i + n - 1) % n);
            if (i > 0 || chain.closed)
                && let Some(previous) = raw.iter_mut().find(|r| r.source == before)
            {
                previous.next = arrives;
            }
            if let Some(moved) = moved_out(piece, d)? {
                raw.push(Raw {
                    piece: moved,
                    source: own,
                    next: None,
                });
            }
        }
        if chain.closed {
            // The first piece was linked before the last one existed.
            let first = &chain.pieces[0];
            let last = &chain.pieces[n - 1];
            let arrives = match joint(last.tangent(1.0), first.tangent(0.0), d)? {
                Joint::Smooth => Some(Source::Piece(c, 0)),
                Joint::Convex(_) => Some(Source::Corner(c, 0)),
                Joint::Reflex(_) => None,
            };
            if let Some(previous) = raw.iter_mut().find(|r| r.source == Source::Piece(c, n - 1)) {
                previous.next = arrives;
            }
        } else {
            let last = &chain.pieces[n - 1];
            let into = last.tangent(1.0);
            let out = Vec2::new(into.x(), -into.y());
            if let Joint::Convex(_) = joint(into, out, d)? {
                let normal = right(into);
                let from = normal.y().atan2(normal.x());
                raw.push(Raw {
                    piece: Piece::arc(last.end(), d, from, FRAC_PI_2 - from),
                    source: Source::Corner(c, n),
                    next: None,
                });
                if let Some(previous) = raw.iter_mut().find(|r| r.source == Source::Piece(c, n - 1))
                {
                    previous.next = Some(Source::Corner(c, n));
                }
            }
        }
    }
    Ok(raw)
}

/// Where two raw curves meet.
enum Meeting {
    /// Clear crossings.
    Cross(Vec<Point2>),
    /// They run within the contact distance of each other over a stretch
    /// reaching this far from the point.
    Contact(Point2, f64),
}

/// Where two raw curves cross, or where they touch without crossing.
fn meeting(p: &Piece, q: &Piece) -> Meeting {
    let shared = |point: Point2, slack: f64| {
        p.fraction(point, slack).is_some() && q.fraction(point, slack).is_some()
    };
    let none = || Meeting::Cross(Vec::new());
    let points = match (p, q) {
        (Piece::Line { a, b }, Piece::Line { a: c, b: e }) => {
            let (u, v) = (*b - *a, *e - *c);
            let sine = cross(u, v) / (u.length() * v.length());
            if sine.abs() * u.length().max(v.length()) <= TOUCH {
                let beside = |piece: &Piece, x: Point2| {
                    piece.distance(x) <= TOUCH && piece.fraction(x, -TOUCH).is_some()
                };
                let met = beside(p, *c) || beside(p, *e) || beside(q, *a) || beside(q, *b);
                return if met {
                    Meeting::Contact(*a, f64::INFINITY)
                } else {
                    none()
                };
            }
            vec![*a + u * (cross(*c - *a, v) / cross(u, v))]
        }
        (line @ Piece::Line { a, .. }, Piece::Arc { center, radius, .. })
        | (Piece::Arc { center, radius, .. }, line @ Piece::Line { a, .. }) => {
            let u = line.tangent(0.0);
            let foot = *a + u * (*center - *a).dot(u);
            let h = cross(u, *center - *a).abs();
            if (h - radius).abs() <= TOUCH {
                let slack = 2.0 * (2.0 * radius * TOUCH).sqrt();
                return if shared(foot, slack) {
                    Meeting::Contact(foot, slack)
                } else {
                    none()
                };
            }
            if h > *radius {
                return none();
            }
            let half = ((radius - h) * (radius + h)).sqrt();
            vec![foot + u * half, foot + u * -half]
        }
        (
            Piece::Arc {
                center: c0,
                radius: r0,
                ..
            },
            Piece::Arc {
                center: c1,
                radius: r1,
                ..
            },
        ) => {
            let along = *c1 - *c0;
            let apart = along.length();
            if apart <= TOUCH {
                let met = (r0 - r1).abs() <= 2.0 * TOUCH
                    && [0.0, 0.5, 1.0].iter().any(|&t| {
                        q.fraction(p.at(t), -TOUCH).is_some()
                            || p.fraction(q.at(t), -TOUCH).is_some()
                    });
                return if met {
                    Meeting::Contact(p.at(0.5), f64::INFINITY)
                } else {
                    none()
                };
            }
            let u = along * (1.0 / apart);
            let inner = if r0 > r1 { *r0 } else { -*r0 };
            for (gap, reach, curvature) in [
                (apart - (r0 + r1), *r0, 1.0 / r0 + 1.0 / r1),
                (apart - (r0 - r1).abs(), inner, (1.0 / r0 - 1.0 / r1).abs()),
            ] {
                if gap.abs() <= TOUCH {
                    // How far from the tangency the circles stay close is set
                    // by their relative curvature.
                    let slack = 2.0 * (2.0 * TOUCH / curvature.max(f64::MIN_POSITIVE)).sqrt();
                    let slack = slack.min(2.0 * r0.max(*r1));
                    let at = *c0 + u * reach;
                    return if shared(at, slack) {
                        Meeting::Contact(at, slack)
                    } else {
                        none()
                    };
                }
            }
            if apart > r0 + r1 || apart < (r0 - r1).abs() {
                return none();
            }
            let x = 0.5 * (apart + (r0 - r1) * (r0 + r1) / apart);
            let half = ((r0 - x) * (r0 + x)).max(0.0).sqrt();
            let foot = *c0 + u * x;
            vec![foot + right(u) * half, foot + right(u) * -half]
        }
    };
    Meeting::Cross(
        points
            .into_iter()
            .filter(|&point| shared(point, ROUNDING))
            .collect(),
    )
}

/// Where a raw curve crosses the axis `x = 0`.
fn axis_crossings(piece: &Piece) -> Result<Vec<Point2>, Refusal> {
    const GRAZE: Refusal = "the grown outline only just reaches the axis";
    let points = match piece {
        Piece::Line { a, b } => {
            let run = b.x() - a.x();
            if run.abs() <= TOUCH {
                if a.x().abs() <= CLOSING {
                    return Err(GRAZE);
                }
                return Ok(Vec::new());
            }
            let t = -a.x() / run;
            vec![Point2::new(0.0, a.y() + (b.y() - a.y()) * t)]
        }
        Piece::Arc { center, radius, .. } => {
            let x = center.x();
            if (x.abs() - radius).abs() <= CLOSING {
                let at = Point2::new(0.0, center.y());
                let slack = (4.0 * radius * CLOSING).sqrt();
                return if piece.fraction(at, slack).is_some() {
                    Err(GRAZE)
                } else {
                    Ok(Vec::new())
                };
            }
            if x.abs() > *radius {
                return Ok(Vec::new());
            }
            let half = ((radius - x) * (radius + x)).sqrt();
            vec![
                Point2::new(0.0, center.y() + half),
                Point2::new(0.0, center.y() - half),
            ]
        }
    };
    Ok(points
        .into_iter()
        .filter(|&point| piece.fraction(point, ROUNDING).is_some())
        .collect())
}

/// The outline of the points within `d` of the region the chains bound.
///
/// With `about_axis` the region lies in `x ≥ 0` and is grown as the meridian
/// section of a body of revolution about `x = 0`: a point of the half-plane is
/// nearest to the body in its own half-plane, so the section of the growth is
/// the growth of the section, cut at the axis.
pub(super) fn grow(chains: &[Chain], d: f64, about_axis: bool) -> Result<Vec<Grown>, Refusal> {
    let sources: Vec<&Piece> = chains.iter().flat_map(|c| &c.pieces).collect();
    if sources.is_empty() || sources.len() > MAX_PIECES {
        return Err("the outline has too many edges to grow");
    }
    let clearance = |p: Point2| {
        sources
            .iter()
            .map(|s| s.distance(p))
            .fold(f64::INFINITY, f64::min)
            - d
    };
    let raw = raw_curves(chains, d)?;
    let mut cuts: Vec<Vec<(f64, Point2)>> = raw
        .iter()
        .map(|r| vec![(0.0, r.piece.start()), (1.0, r.piece.end())])
        .collect();
    let mut cut = |i: usize, point: Point2| {
        if let Some(t) = raw[i].piece.fraction(point, ROUNDING) {
            let length = raw[i].piece.length();
            // A cut at an end is that end.
            if t * length > ROUNDING && (1.0 - t) * length > ROUNDING {
                cuts[i].push((t, point));
            }
        }
    };
    for i in 0..raw.len() {
        if about_axis {
            for point in axis_crossings(&raw[i].piece)? {
                cut(i, point);
            }
        }
        for j in i + 1..raw.len() {
            if raw[i].next == Some(raw[j].source) || raw[j].next == Some(raw[i].source) {
                continue;
            }
            match meeting(&raw[i].piece, &raw[j].piece) {
                Meeting::Cross(points) => {
                    for point in points {
                        cut(i, point);
                        cut(j, point);
                    }
                }
                // A contact well inside the growth bounds nothing.
                Meeting::Contact(at, reach) => {
                    if clearance(at) >= -reach - TOUCH {
                        return Err("two parts of the grown outline touch without crossing");
                    }
                }
            }
        }
    }

    let mut kept: Vec<(Piece, Source)> = Vec::new();
    for (r, cuts) in raw.iter().zip(&mut cuts) {
        cuts.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
        for pair in cuts.windows(2) {
            let [(t0, a), (t1, b)] = [pair[0], pair[1]];
            let stretch = r.piece.stretch(t0, t1, a, b);
            let middle = r.piece.at(0.5 * (t0 + t1));
            if about_axis && middle.x() < 0.0 {
                continue;
            }
            let clearance = clearance(middle);
            if clearance < -TOUCH {
                continue;
            }
            if clearance < -ROUNDING || !clearance.is_finite() {
                return Err("the distance only just uses up an edge or closes a gap");
            }
            if stretch.length() < MIN_PIECE {
                return Err("the distance leaves an edge too short to build");
            }
            kept.push((stretch, r.source));
        }
    }
    link(kept, about_axis)
}

/// Chain the kept stretches end to start.
fn link(kept: Vec<(Piece, Source)>, about_axis: bool) -> Result<Vec<Grown>, Refusal> {
    const OPEN: Refusal = "the grown outline does not close";
    let on_axis = |p: Point2| about_axis && p.x().abs() <= WELD;
    let n = kept.len();
    if n == 0 {
        return Err(OPEN);
    }
    // The one stretch starting where stretch `i` ends, if it is off the axis.
    let mut next: Vec<Option<usize>> = Vec::with_capacity(n);
    let mut entered = vec![false; n];
    for (piece, _) in &kept {
        let end = piece.end();
        if on_axis(end) {
            next.push(None);
            continue;
        }
        let mut found = None;
        for (j, (other, _)) in kept.iter().enumerate() {
            if (other.start() - end).length() <= WELD {
                if found.is_some() || entered[j] {
                    return Err("the grown outline meets itself at a point");
                }
                found = Some(j);
            }
        }
        let j = found.ok_or(OPEN)?;
        entered[j] = true;
        next.push(Some(j));
    }
    for (i, (piece, _)) in kept.iter().enumerate() {
        if entered[i] == on_axis(piece.start()) {
            return Err(OPEN);
        }
    }
    let mut used = vec![false; n];
    let mut out = Vec::new();
    // Open chains first, from the axis; what is left are loops.
    let starts = (0..n)
        .filter(|&i| !entered[i])
        .chain((0..n).filter(|&i| entered[i]));
    for first in starts {
        if used[first] {
            continue;
        }
        let closed = entered[first];
        let mut order = Vec::new();
        let mut current = Some(first);
        while let Some(i) = current {
            if used[i] {
                break;
            }
            used[i] = true;
            order.push(i);
            current = next[i];
        }
        let m = order.len();
        let place = |p: Point2| {
            if on_axis(p) {
                Point2::new(0.0, p.y())
            } else {
                p
            }
        };
        // Each stretch starts on its own point; its end is the next start.
        let mut pieces = Vec::with_capacity(m);
        for (k, &i) in order.iter().enumerate() {
            let piece = kept[i].0;
            let end = if k + 1 < m || closed {
                kept[order[(k + 1) % m]].0.start()
            } else {
                piece.end()
            };
            pieces.push(piece.with_ends(place(piece.start()), place(end)));
        }
        out.push(Grown {
            chain: Chain { pieces, closed },
            sources: order.iter().map(|&i| kept[i].1).collect(),
        });
    }
    Ok(out)
}

/// Join neighbours that run on along one line or one circle.
pub(super) fn merge_runs(chain: &mut Chain) {
    let mut i = 0;
    while chain.pieces.len() > 1 {
        let n = chain.pieces.len();
        if i >= n || (!chain.closed && i + 1 >= n) {
            break;
        }
        let j = (i + 1) % n;
        let joined = match (chain.pieces[i], chain.pieces[j]) {
            (Piece::Line { a, b }, Piece::Line { b: c, .. }) => {
                let whole = c - a;
                let length = whole.length();
                (length > MIN_PIECE
                    && (b - a).dot(whole) > 0.0
                    && (c - b).dot(whole) > 0.0
                    && cross(b - a, whole).abs() <= ROUNDING * length)
                    .then_some(Piece::Line { a, b: c })
            }
            (
                Piece::Arc {
                    center,
                    radius,
                    from,
                    sweep,
                    a,
                    ..
                },
                Piece::Arc {
                    center: other,
                    radius: second,
                    sweep: more,
                    b,
                    ..
                },
            ) => {
                let total = sweep + more;
                ((center - other).length() <= ROUNDING
                    && (radius - second).abs() <= ROUNDING
                    && sweep.signum() * more.signum() > 0.0
                    && total.abs() <= TAU + ROUNDING / radius)
                    .then(|| Piece::Arc {
                        center,
                        radius,
                        from,
                        sweep: if (total.abs() - TAU).abs() <= WELD / radius {
                            TAU.copysign(total)
                        } else {
                            total
                        },
                        a,
                        b,
                    })
            }
            (Piece::Line { .. }, Piece::Arc { .. }) | (Piece::Arc { .. }, Piece::Line { .. }) => {
                None
            }
        };
        match joined {
            Some(piece) => {
                chain.pieces[i] = piece;
                chain.pieces.remove(j);
                i = i.min(chain.pieces.len() - 1);
            }
            None => i += 1,
        }
    }
}

#[cfg(test)]
mod tests;
