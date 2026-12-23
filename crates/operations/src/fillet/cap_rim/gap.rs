//! The least distance between two pieces of a plan, each a segment or an arc.

use std::f64::consts::TAU;

use remus_math::vec::Vec2;

use super::corner::cross;
use super::read::{Shape, Side, left};

/// A segment, or an arc run counter-clockwise.
#[derive(Clone, Copy, Debug)]
pub(super) enum Piece {
    Line {
        from: Vec2,
        to: Vec2,
    },
    Arc {
        centre: Vec2,
        radius: f64,
        from: f64,
        sweep: f64,
    },
}

impl Piece {
    /// `side` moved `inset` into the cap, over a span of its own parameter.
    pub(super) fn of(side: &Side, span: (f64, f64), inset: f64) -> Option<Self> {
        Some(match side.shape {
            Shape::Straight { .. } => Self::Line {
                from: side.point(span.0, inset),
                to: side.point(span.1, inset),
            },
            Shape::Round {
                centre,
                from,
                sweep,
                ..
            } => {
                let low = if sweep > 0.0 { span.0 } else { -span.1 };
                Self::Arc {
                    centre,
                    radius: side.shape.speed(inset),
                    from: from + low,
                    sweep: span.1 - span.0,
                }
            }
            Shape::Other => return None,
        })
    }

    /// The whole circle `side` runs along.
    pub(super) fn whole(side: &Side) -> Option<Self> {
        match side.shape {
            Shape::Round { .. } => Self::of(side, (0.0, TAU), 0.0),
            Shape::Straight { .. } | Shape::Other => None,
        }
    }

    fn ends(&self) -> [Vec2; 2] {
        match *self {
            Self::Line { from, to } => [from, to],
            Self::Arc { from, sweep, .. } => [from, from + sweep].map(|angle| self.at(angle)),
        }
    }

    /// The point of an arc's circle at `angle`.
    fn at(&self, angle: f64) -> Vec2 {
        match *self {
            Self::Line { from, .. } => from,
            Self::Arc { centre, radius, .. } => {
                let (sin, cos) = angle.sin_cos();
                centre + Vec2::new(cos, sin) * radius
            }
        }
    }

    /// Whether the piece holds the point of its carrier nearest to `p`.
    fn holds(&self, p: Vec2) -> bool {
        match *self {
            Self::Line { from, to } => {
                let along = to - from;
                let at = along.dot(p - from);
                at >= 0.0 && at <= along.dot(along)
            }
            Self::Arc {
                centre,
                from,
                sweep,
                ..
            } => {
                let way = p - centre;
                sweep >= TAU || (way.y().atan2(way.x()) - from).rem_euclid(TAU) <= sweep
            }
        }
    }

    fn distance(&self, p: Vec2) -> f64 {
        let [a, b] = self.ends().map(|end| (p - end).length());
        let mut least = a.min(b);
        if self.holds(p) {
            let own = match *self {
                Self::Line { from, to } => {
                    let along = to - from;
                    cross(along, p - from).abs() / along.length()
                }
                Self::Arc { centre, radius, .. } => ((p - centre).length() - radius).abs(),
            };
            // Not a number on a segment of no length, whose ends are it all.
            least = least.min(own);
        }
        least
    }

    /// The least distance to `other`: at an end of either, along a normal
    /// they share, or none where they cross. A candidate that rounding takes
    /// off the end of a piece leaves that end, just as near.
    pub(super) fn gap(&self, other: &Self) -> f64 {
        let ends = |one: &Self, two: &Self| {
            let [a, b] = one.ends().map(|end| two.distance(end));
            a.min(b)
        };
        let both = |p: Vec2| self.holds(p) && other.holds(p);
        let mut least = ends(self, other).min(ends(other, self));
        match (*self, *other) {
            (Self::Line { from, to }, Self::Line { from: a, to: b }) => {
                let (u, v) = (to - from, b - a);
                let f = cross(a - from, v) / cross(u, v);
                let g = cross(a - from, u) / cross(u, v);
                if (0.0..=1.0).contains(&f) && (0.0..=1.0).contains(&g) {
                    least = 0.0;
                }
            }
            (Self::Line { from, to }, Self::Arc { centre, radius, .. })
            | (Self::Arc { centre, radius, .. }, Self::Line { from, to }) => {
                let along = (to - from) * (1.0 / (to - from).length());
                let across = left(along);
                let off = across.dot(from - centre);
                for side in [radius, -radius] {
                    if both(centre + across * side) {
                        least = least.min((off - side).abs());
                    }
                }
                let half = (radius - off).max(0.0) * (radius + off).max(0.0);
                if half > 0.0 {
                    let foot = centre + across * off;
                    for side in [half.sqrt(), -half.sqrt()] {
                        if both(foot + along * side) {
                            least = 0.0;
                        }
                    }
                }
            }
            (
                Self::Arc { centre, radius, .. },
                Self::Arc {
                    centre: about,
                    radius: other_radius,
                    ..
                },
            ) => {
                let apart = (about - centre).length();
                let along = (about - centre) * (1.0 / apart);
                for a in [radius, -radius] {
                    for b in [other_radius, -other_radius] {
                        if self.holds(centre + along * a) && other.holds(about + along * b) {
                            least = least.min((apart + b - a).abs());
                        }
                    }
                }
                let foot = (radius - other_radius).mul_add(radius + other_radius, apart * apart)
                    / (2.0 * apart);
                let half = (radius - foot) * (radius + foot);
                if half > 0.0 {
                    for side in [half.sqrt(), -half.sqrt()] {
                        if both(centre + along * foot + left(along) * side) {
                            least = 0.0;
                        }
                    }
                }
            }
        }
        least
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sampled(piece: &Piece, f: f64) -> Vec2 {
        match *piece {
            Piece::Line { from, to } => from + (to - from) * f,
            Piece::Arc { from, sweep, .. } => piece.at(f.mul_add(sweep, from)),
        }
    }

    /// Against the nearest of many points: never more than it, and less only
    /// by what lies between two of them.
    #[test]
    fn the_gap_is_the_least_distance_between_samples() {
        const STEPS: u32 = 400;
        let mut seed = 7_u64;
        let mut next = move || {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            #[allow(clippy::cast_precision_loss)]
            let unit = (seed >> 33) as f64 / (1_u64 << 31) as f64;
            unit
        };
        let (mut crossed, mut clear) = (0, 0);
        for round in 0..600 {
            let mut piece = |arc: bool| {
                let at = Vec2::new(next() * 4.0, next() * 4.0);
                if arc {
                    Piece::Arc {
                        centre: at,
                        radius: next().mul_add(2.0, 0.05),
                        from: next().mul_add(20.0, -10.0),
                        sweep: next().mul_add(TAU, 0.01),
                    }
                } else {
                    Piece::Line {
                        from: at,
                        to: Vec2::new(next() * 4.0, next() * 4.0),
                    }
                }
            };
            let (one, two) = (piece(round % 2 == 0), piece(round % 3 == 0));
            let gap = one.gap(&two);
            assert!((gap - two.gap(&one)).abs() < 1e-12);
            let mut least = f64::INFINITY;
            for i in 0..=STEPS {
                let p = sampled(&one, f64::from(i) / f64::from(STEPS));
                least = least.min(two.distance(p));
                for j in 0..=20 {
                    let q = sampled(&two, f64::from(j) / 20.0);
                    assert!((p - q).length() >= gap - 1e-12, "{one:?} {two:?}");
                }
            }
            let step = 0.51 * 13.0 / f64::from(STEPS);
            assert!(
                least >= gap - 1e-12 && least <= gap + step,
                "{one:?} {two:?}: {gap}, sampled {least}"
            );
            if gap == 0.0 {
                crossed += 1;
            } else {
                clear += 1;
            }
        }
        assert!(crossed > 100 && clear > 100, "{crossed} {clear}");
    }
}
