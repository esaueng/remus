//! The section of a round as plane geometry: lines and circular arcs, the
//! circles that touch them, and what lies clear of the region a round takes.
//!
//! Lengths are in model units and every point is read relative to a point of
//! the section near the round, so rounding follows the round's size and not
//! where the part stands.

use std::f64::consts::{PI, TAU};

use remus_math::vec::Vec2;

/// Two directions closer to parallel than this are read as neither parallel
/// nor crossing: what follows from their crossing would be decided by
/// rounding.
pub(super) const LEAST_CROSSING: f64 = 1e-7;

pub(super) fn cross(a: Vec2, b: Vec2) -> f64 {
    a.x().mul_add(b.y(), -(a.y() * b.x()))
}

/// Whether `value` is not known to exceed `limit`: true for one that is not a
/// number, so that nothing is proven by it.
pub(super) fn at_most(value: f64, limit: f64) -> bool {
    value.is_nan() || value <= limit
}

/// `a` a quarter turn counter-clockwise.
fn left(a: Vec2) -> Vec2 {
    Vec2::new(-a.y(), a.x())
}

fn unit(a: Vec2) -> Option<Vec2> {
    a.normalize().ok()
}

fn angle(a: Vec2) -> f64 {
    a.y().atan2(a.x())
}

/// The carrier of one side of the section with the way out of the material.
#[derive(Clone, Copy, Debug)]
pub(super) enum Trace {
    Line {
        point: Vec2,
        /// The unit normal out of the material.
        out: Vec2,
    },
    Arc {
        centre: Vec2,
        radius: f64,
        /// The material lies inside the circle.
        convex: bool,
    },
}

impl Trace {
    /// The unit normal out of the material at `at`, a point of the carrier.
    pub(super) fn out(&self, at: Vec2) -> Option<Vec2> {
        match *self {
            Self::Line { out, .. } => Some(out),
            Self::Arc { centre, convex, .. } => {
                let away = unit(at - centre)?;
                Some(if convex { away } else { -away })
            }
        }
    }

    /// The point of the carrier nearest to `at`.
    fn foot(&self, at: Vec2) -> Option<Vec2> {
        match *self {
            Self::Line { point, out } => Some(at - out * (at - point).dot(out)),
            Self::Arc { centre, radius, .. } => Some(centre + unit(at - centre)? * radius),
        }
    }

    /// Where a ball's centre may stand so that the ball touches the carrier
    /// from inside the material (`inside`) or from outside it. `None` for a
    /// round the ball is too large to touch from its inside.
    fn moved(&self, radius: f64, inside: bool) -> Option<Self> {
        let by = if inside { -radius } else { radius };
        match *self {
            Self::Line { point, out } => Some(Self::Line {
                point: point + out * by,
                out,
            }),
            Self::Arc {
                centre,
                radius: own,
                convex,
            } => {
                let moved = if convex { own + by } else { own - by };
                (moved > 1e-3 * own.min(radius)).then_some(Self::Arc {
                    centre,
                    radius: moved,
                    convex,
                })
            }
        }
    }

    /// Where two carriers cross, for a crossing clear of a tangency.
    fn meets(&self, other: &Self) -> Vec<Vec2> {
        match (*self, *other) {
            (Self::Line { point, out }, Self::Line { point: q, out: n }) => {
                let turn = cross(out, n);
                if turn.abs() < LEAST_CROSSING {
                    return Vec::new();
                }
                // point + left(out)·s on the other line.
                let s = (q - point).dot(n) / left(out).dot(n);
                vec![point + left(out) * s]
            }
            (Self::Line { point, out }, Self::Arc { centre, radius, .. })
            | (Self::Arc { centre, radius, .. }, Self::Line { point, out }) => {
                let height = (point - centre).dot(out);
                chord(centre, out, height, radius)
            }
            (
                Self::Arc { centre, radius, .. },
                Self::Arc {
                    centre: other,
                    radius: own,
                    ..
                },
            ) => {
                let apart = other - centre;
                let distance = apart.length();
                let Some(along) = unit(apart) else {
                    return Vec::new();
                };
                let height = 0.5 * (distance + (radius - own) * ((radius + own) / distance));
                chord(centre, along, height, radius)
            }
        }
    }
}

/// The two points of a circle at `height` from its centre along the unit
/// `along`; none where the line there misses the circle or grazes it.
fn chord(centre: Vec2, along: Vec2, height: f64, radius: f64) -> Vec<Vec2> {
    let ratio = height / radius;
    let square = (1.0 - ratio) * (1.0 + ratio);
    if at_most(square, LEAST_CROSSING * LEAST_CROSSING) {
        return Vec::new();
    }
    let half = radius * square.sqrt();
    let foot = centre + along * height;
    vec![foot + left(along) * half, foot - left(along) * half]
}

/// A bounded stretch of a line or circle.
#[derive(Clone, Copy, Debug)]
pub(super) enum Piece {
    Segment {
        from: Vec2,
        to: Vec2,
    },
    Arc {
        centre: Vec2,
        radius: f64,
        /// The angle it starts at.
        start: f64,
        /// How far it turns, counter-clockwise positive.
        sweep: f64,
    },
}

impl Piece {
    pub(super) fn from(&self) -> Vec2 {
        self.at(0.0)
    }

    pub(super) fn to(&self) -> Vec2 {
        self.at(1.0)
    }

    pub(super) fn at(&self, fraction: f64) -> Vec2 {
        match *self {
            Self::Segment { from, to } => from + (to - from) * fraction,
            Self::Arc {
                centre,
                radius,
                start,
                sweep,
            } => {
                let turned = fraction.mul_add(sweep, start);
                centre + Vec2::new(turned.cos(), turned.sin()) * radius
            }
        }
    }

    pub(super) fn length(&self) -> f64 {
        match *self {
            Self::Segment { from, to } => (to - from).length(),
            Self::Arc { radius, sweep, .. } => radius * sweep.abs(),
        }
    }

    /// The part of the piece up to `length` along it.
    pub(super) fn first(&self, length: f64) -> Self {
        match *self {
            Self::Segment { from, .. } => Self::Segment {
                from,
                to: self.at(length / self.length()),
            },
            Self::Arc {
                centre,
                radius,
                start,
                sweep,
            } => Self::Arc {
                centre,
                radius,
                start,
                sweep: sweep.signum() * length / radius,
            },
        }
    }

    /// How far along its carrier the piece first comes `span` away from where
    /// it starts, measured straight; `None` where a circle never does.
    pub(super) fn reach(&self, span: f64) -> Option<f64> {
        match *self {
            Self::Segment { .. } => Some(span),
            Self::Arc { radius, .. } => {
                let half = 0.5 * span / radius;
                (half < 1.0 - LEAST_CROSSING).then(|| 2.0 * radius * half.asin())
            }
        }
    }

    /// The same points walked the other way.
    pub(super) fn reversed(&self) -> Self {
        match *self {
            Self::Segment { from, to } => Self::Segment { from: to, to: from },
            Self::Arc {
                centre,
                radius,
                start,
                sweep,
            } => Self::Arc {
                centre,
                radius,
                start: start + sweep,
                sweep: -sweep,
            },
        }
    }

    /// The unit direction the piece leaves `from` in.
    pub(super) fn leaves(&self) -> Option<Vec2> {
        match *self {
            Self::Segment { from, to } => unit(to - from),
            Self::Arc { start, sweep, .. } => {
                Some(left(Vec2::new(start.cos(), start.sin())) * sweep.signum())
            }
        }
    }

    /// The unit direction the piece arrives at `to` in.
    pub(super) fn arrives(&self) -> Option<Vec2> {
        self.reversed().leaves().map(|way| -way)
    }

    /// How far along the piece, or past its end, `at` lies: `at` is a point
    /// of its carrier. An arc is walked up to the point opposite its middle,
    /// and a point past that lies before its start.
    pub(super) fn walk(&self, at: Vec2) -> f64 {
        match *self {
            Self::Segment { from, to } => {
                unit(to - from).map_or(f64::NAN, |along| (at - from).dot(along))
            }
            Self::Arc {
                centre,
                radius,
                start,
                sweep,
            } => {
                let turned = (sweep.signum() * (angle(at - centre) - start)).rem_euclid(TAU);
                let turned = if turned > 0.5f64.mul_add(sweep.abs(), PI) {
                    turned - TAU
                } else {
                    turned
                };
                radius * turned
            }
        }
    }

    /// Whether `at`, a point of the carrier, lies on the piece or within
    /// `slack` past its ends.
    fn holds(&self, at: Vec2, slack: f64) -> bool {
        let walked = self.walk(at);
        walked >= -slack && walked <= self.length() + slack
    }

    fn carrier(&self) -> Option<Trace> {
        Some(match *self {
            Self::Segment { from, to } => Trace::Line {
                point: from,
                out: left(unit(to - from)?),
            },
            Self::Arc { centre, radius, .. } => Trace::Arc {
                centre,
                radius,
                convex: true,
            },
        })
    }

    /// Where the two pieces cross, each point within `slack` of both.
    pub(super) fn crossings(&self, other: &Self, slack: f64) -> Vec<Vec2> {
        let (Some(own), Some(met)) = (self.carrier(), other.carrier()) else {
            return Vec::new();
        };
        own.meets(&met)
            .into_iter()
            .filter(|&at| self.holds(at, slack) && other.holds(at, slack))
            .collect()
    }

    fn curvature(&self) -> f64 {
        match *self {
            Self::Segment { .. } => 0.0,
            Self::Arc { radius, .. } => 1.0 / radius,
        }
    }

    /// Whether the two pieces, which share `end`, cross again at some other
    /// point and leave each other by more than `margin` between the two.
    ///
    /// Two curves touching at `end` cross again beside it by rounding alone,
    /// at a distance the root of that rounding; over a chord `s` each stays
    /// within `s² / 8` times its curvature of the chord.
    pub(super) fn recrosses(&self, other: &Self, ends: &[Vec2], margin: f64) -> bool {
        let bend = (self.curvature() + other.curvature()) / 8.0;
        self.crossings(other, 0.0).iter().any(|&at| {
            ends.iter().all(|&end| {
                let chord = (at - end).length();
                chord > margin && chord * chord * bend > margin
            })
        })
    }

    /// The least distance from `at` to the piece.
    pub(super) fn distance(&self, at: Vec2) -> f64 {
        let ends = (at - self.from()).length().min((at - self.to()).length());
        self.carrier()
            .and_then(|carrier| carrier.foot(at))
            .filter(|&foot| self.holds(foot, 0.0))
            .map_or(ends, |foot| ends.min((at - foot).length()))
    }

    /// Whether the two pieces come within `margin` of each other.
    ///
    /// Two pieces that do not cross are nearest at an end of one of them or
    /// where both are square to the line between them, which passes through
    /// every circle's centre.
    pub(super) fn near(&self, other: &Self, margin: f64) -> bool {
        if !self.crossings(other, margin).is_empty() {
            return true;
        }
        if [self.from(), self.to()]
            .iter()
            .any(|&end| at_most(other.distance(end), margin))
            || [other.from(), other.to()]
                .iter()
                .any(|&end| at_most(self.distance(end), margin))
        {
            return true;
        }
        // Points of `piece` square to the line through `centre` and it.
        let square = |piece: &Self, centre: Vec2| -> Vec<Vec2> {
            match *piece {
                Self::Segment { .. } => piece
                    .carrier()
                    .and_then(|carrier| carrier.foot(centre))
                    .into_iter()
                    .collect(),
                Self::Arc {
                    centre: own,
                    radius,
                    ..
                } => unit(centre - own)
                    .map(|way| vec![own + way * radius, own - way * radius])
                    .unwrap_or_default(),
            }
        };
        [(self, other), (other, self)].into_iter().any(|(a, b)| {
            let Self::Arc { centre, .. } = *b else {
                return false;
            };
            square(a, centre)
                .into_iter()
                .any(|at| a.holds(at, 0.0) && at_most(b.distance(at), margin))
        })
    }

    /// The angle the piece turns through as seen from `at`, a point off it.
    fn seen_from(&self, at: Vec2) -> f64 {
        let turn = |a: Vec2, b: Vec2| cross(a - at, b - at).atan2((a - at).dot(b - at));
        match *self {
            Self::Segment { from, to } => turn(from, to),
            Self::Arc {
                centre,
                radius,
                sweep,
                ..
            } => {
                // In steps short enough that an arc and its chord hold only
                // the points between them on different sides.
                let steps = 8_u32;
                (0..steps)
                    .map(|step| {
                        let (a, b) = (
                            self.at(f64::from(step) / f64::from(steps)),
                            self.at(f64::from(step + 1) / f64::from(steps)),
                        );
                        let chorded = turn(a, b);
                        let past = cross(b - a, at - a) * sweep.signum() < 0.0;
                        if past && (at - centre).length() < radius {
                            // Between chord and arc: the arc passes round it.
                            chorded + sweep.signum() * TAU
                        } else {
                            chorded
                        }
                    })
                    .sum()
            }
        }
    }

    /// Points whose hull holds the piece.
    pub(super) fn hull(&self) -> Vec<Vec2> {
        match *self {
            Self::Segment { from, to } => vec![from, to],
            Self::Arc { centre, sweep, .. } => {
                let steps = 8_u32;
                let out = 1.0 / (0.5 * sweep / f64::from(steps)).cos();
                (0..steps)
                    .map(|step| {
                        let middle = self.at((f64::from(step) + 0.5) / f64::from(steps));
                        centre + (middle - centre) * out
                    })
                    .chain([self.from(), self.to()])
                    .collect()
            }
        }
    }
}

/// What a round takes from the section, or adds to it: a region bounded by
/// `pieces`, end to end.
pub(super) struct Region {
    pub(super) pieces: Vec<Piece>,
}

impl Region {
    /// Whether `piece` provably stays more than `margin` clear of the
    /// region.
    pub(super) fn clears(&self, piece: &Piece, margin: f64) -> bool {
        !self.pieces.iter().any(|own| own.near(piece, margin)) && !self.holds(piece.at(0.5))
    }

    /// Whether `at`, a point off the boundary, lies in the region.
    fn holds(&self, at: Vec2) -> bool {
        let turned: f64 = self.pieces.iter().map(|piece| piece.seen_from(at)).sum();
        turned.abs() > PI
    }

    pub(super) fn hull(&self) -> Vec<Vec2> {
        self.pieces.iter().flat_map(Piece::hull).collect()
    }
}

/// One thing the ball rests against on one side of the round.
#[derive(Clone, Copy, Debug)]
pub(super) enum Rest {
    /// A side of the section, its carrier run on as far as needed.
    Side(Trace),
    /// A corner of the section.
    Corner(Vec2),
}

/// The centres of balls of `radius` that rest against both, inside the
/// material or outside it.
pub(super) fn centres(a: Rest, b: Rest, radius: f64, inside: bool) -> Vec<Vec2> {
    let round = |rest: Rest| match rest {
        Rest::Side(trace) => trace.moved(radius, inside),
        Rest::Corner(centre) => Some(Trace::Arc {
            centre,
            radius,
            convex: true,
        }),
    };
    match (round(a), round(b)) {
        (Some(a), Some(b)) => a.meets(&b),
        _ => Vec::new(),
    }
}

/// Where a ball about `centre` touches `rest`.
pub(super) fn touch(rest: Rest, centre: Vec2) -> Option<Vec2> {
    match rest {
        Rest::Side(trace) => trace.foot(centre),
        Rest::Corner(at) => Some(at),
    }
}

/// The arc about `centre` from `from` to `to`, turning the way `way` points
/// at `from`.
pub(super) fn arc_from(centre: Vec2, radius: f64, from: Vec2, to: Vec2, way: Vec2) -> Piece {
    let start = angle(from - centre);
    let turned = angle(to - centre) - start;
    let sweep = if cross(from - centre, way) > 0.0 {
        turned.rem_euclid(TAU)
    } else {
        -(-turned).rem_euclid(TAU)
    };
    Piece::Arc {
        centre,
        radius,
        start,
        sweep,
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    fn arc(centre: (f64, f64), radius: f64, start: f64, sweep: f64) -> Piece {
        Piece::Arc {
            centre: Vec2::new(centre.0, centre.1),
            radius,
            start,
            sweep,
        }
    }

    fn segment(from: (f64, f64), to: (f64, f64)) -> Piece {
        Piece::Segment {
            from: Vec2::new(from.0, from.1),
            to: Vec2::new(to.0, to.1),
        }
    }

    /// The least distance between two pieces over a fine sampling of both.
    fn sampled(a: &Piece, b: &Piece) -> f64 {
        let steps = 400_u32;
        (0..=steps)
            .map(|i| b.distance(a.at(f64::from(i) / f64::from(steps))))
            .fold(f64::INFINITY, f64::min)
    }

    #[test]
    fn near_agrees_with_a_sampled_distance() {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut draw = |low: f64, high: f64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            #[allow(clippy::cast_precision_loss)]
            let fraction = (state >> 11) as f64 / (1_u64 << 53) as f64;
            (high - low).mul_add(fraction, low)
        };
        let mut both = [0_u32; 2];
        for round in 0..4000 {
            let mut piece = |arced: bool| {
                if arced {
                    arc(
                        (draw(-3.0, 3.0), draw(-3.0, 3.0)),
                        draw(0.3, 3.0),
                        draw(-4.0, 4.0),
                        draw(0.2, 5.5) * if round % 3 == 0 { -1.0 } else { 1.0 },
                    )
                } else {
                    segment(
                        (draw(-4.0, 4.0), draw(-4.0, 4.0)),
                        (draw(-4.0, 4.0), draw(-4.0, 4.0)),
                    )
                }
            };
            let (a, b) = (piece(round % 2 == 0), piece(round % 4 < 2));
            let distance = sampled(&a, &b);
            let margin = 0.25;
            // The sampling overstates the distance by at most a half step.
            if distance < margin - 0.05 {
                assert!(a.near(&b, margin), "{a:?} {b:?} {distance}");
                both[0] += 1;
            } else if distance > margin + 0.05 {
                assert!(!a.near(&b, margin), "{a:?} {b:?} {distance}");
                both[1] += 1;
            }
        }
        assert!(both.iter().all(|&count| count > 500), "{both:?}");
    }

    #[test]
    fn a_spandrel_holds_what_lies_between_its_arc_and_its_corner() {
        // The corner of a square at the origin, rounded by a unit ball.
        let region = Region {
            pieces: vec![
                segment((1.0, 0.0), (0.0, 0.0)),
                segment((0.0, 0.0), (0.0, 1.0)),
                arc((1.0, 1.0), 1.0, PI, 0.5 * PI),
            ],
        };
        let corner = 1.0 - std::f64::consts::FRAC_1_SQRT_2;
        for (at, held) in [
            ((0.1, 0.1), true),
            ((corner - 1e-6, corner - 1e-6), true),
            ((corner + 1e-6, corner + 1e-6), false),
            ((0.5, 0.05), true),
            ((0.5, 0.5), false),
            ((-0.1, 0.1), false),
            ((3.0, 3.0), false),
        ] {
            assert_eq!(region.holds(Vec2::new(at.0, at.1)), held, "{at:?}");
        }
        // A piece crossing it, one wholly inside it, and one beside it.
        assert!(!region.clears(&segment((-1.0, 0.2), (1.0, 0.2)), 1e-9));
        assert!(!region.clears(&segment((0.1, 0.1), (0.12, 0.11)), 1e-9));
        assert!(region.clears(&segment((-1.0, -0.2), (1.0, -0.2)), 1e-9));
        assert!(region.clears(&arc((1.0, 1.0), 0.9, 0.0, TAU), 1e-9));
        assert!(!region.clears(&arc((0.0, 0.0), 0.3, 0.0, TAU), 1e-9));
    }

    #[test]
    fn a_ball_touches_what_it_rests_against() {
        let floor = Trace::Line {
            point: Vec2::new(0.0, 0.0),
            out: Vec2::new(0.0, 1.0),
        };
        let round = Trace::Arc {
            centre: Vec2::new(0.0, 3.0),
            radius: 1.0,
            convex: true,
        };
        let radius = 0.75;
        let touching = centres(Rest::Side(floor), Rest::Side(round), 1.25, false);
        assert_eq!(touching.len(), 2);
        for centre in touching {
            assert!((centre.y() - 1.25).abs() < 1e-15);
            assert!(((centre - Vec2::new(0.0, 3.0)).length() - 2.25).abs() < 1e-15);
            let at = touch(Rest::Side(round), centre).unwrap();
            assert!(((at - centre).length() - 1.25).abs() < 1e-15);
        }
        // Out of reach of both, and too large to stand inside the round.
        assert!(centres(Rest::Side(floor), Rest::Side(round), radius, false).is_empty());
        assert!(centres(Rest::Side(floor), Rest::Side(round), 1.5, true).is_empty());
    }
}
