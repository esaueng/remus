//! Where two rounds along one flat cap meet, in closed form.
//!
//! Take the cap's plane as the plan, with a corner vertex at the origin. At
//! inset `w` the ball's surface over a rim edge lies on that edge moved `w`
//! into the cap: a line stays a line, a circle of radius `R` becomes one of
//! radius `R ± w`. With `n` the unit normal into the cap at the vertex and
//! `κ` the edge's curvature, `−1/R` where the circle's centre lies inside,
//! both are the points `p` with
//!
//! ```text
//! n·p + κ(|p|² − w²)/2 = w
//! ```
//!
//! and the gradient there, `N = n + κp`, has length `1 + κw`. Two edges meet
//! at the vertex, so the rounds along them meet over the points `p(w)` on both
//! moved edges. Writing `c = n₁·n₂` and `g(w) = w + κw²/2`, the equations give
//! `N₁·N₂ = c + κ₂g₁ + κ₁g₂`, with no `p` in it, so
//!
//! ```text
//! (N₁ × N₂)² = (A − B)(A + B),  A = |N₁||N₂|,  B = N₁·N₂
//! ```
//!
//! are polynomials in the inset. While both factors stay positive the two
//! moved edges cross, and the crossing that starts at the vertex is followed
//! without a fold.
//!
//! A round cut by the wall of the next edge, continued, is the same solve with
//! that edge left where it is.

use remus_math::vec::Vec2;

/// An edge of the cap at one of its vertices.
#[derive(Clone, Copy, Debug)]
pub(super) struct Trace {
    /// The unit normal into the cap.
    pub(super) inward: Vec2,
    /// The curvature, negative where the centre lies on the inward side.
    pub(super) curvature: f64,
}

impl Trace {
    /// How far into the cap from the edge's carrier `p` lies.
    pub(super) fn inset(self, p: Vec2) -> f64 {
        let level = self.curvature.mul_add(p.dot(p) * 0.5, self.inward.dot(p));
        2.0 * level / (1.0 + (2.0 * self.curvature).mul_add(level, 1.0).max(0.0).sqrt())
    }

    /// The gradient of the edge's equation at `p`, `1 + κw` long.
    pub(super) fn gradient(self, p: Vec2) -> Vec2 {
        self.inward + p * self.curvature
    }

    fn level(self, w: f64) -> f64 {
        (0.5 * self.curvature * w).mul_add(w, w)
    }

    fn scale(self, w: f64) -> f64 {
        self.curvature.mul_add(w, 1.0)
    }
}

pub(super) fn cross(a: Vec2, b: Vec2) -> f64 {
    a.x().mul_add(b.y(), -(a.y() * b.x()))
}

/// How a corner between two consecutive edges of the cap is closed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Meeting {
    /// Both edges are rounded and run on smoothly: the rounds share a section.
    Smooth,
    /// Both edges are rounded and the rounds are trimmed against each other.
    Mitre,
    /// Only the edge before the vertex is rounded, and the wall of the one
    /// after cuts its round.
    CutByNext,
    /// Only the edge after the vertex is rounded.
    CutByPrevious,
}

/// A corner of the cap, seen from its vertex.
#[derive(Clone, Copy, Debug)]
pub(super) struct Corner {
    pub(super) traces: [Trace; 2],
    pub(super) meeting: Meeting,
}

/// The least a polynomial factor of the crossing may fall to before the
/// corner is left alone. It is `1 + cos` of the turn for straight edges.
const LEAST_FACTOR: f64 = 1e-6;

/// The turn, as `radius · (1 − cos)`, under which one plane section stands
/// for the crossing of two rounds: an eighth of that is how far the section
/// strays from either.
pub(super) fn runs_on(traces: [Trace; 2], radius: f64, linear: f64) -> bool {
    let apart = traces[0].inward - traces[1].inward;
    radius * apart.dot(apart) <= 1e-3 * linear && traces[0].inward.dot(traces[1].inward) > 0.0
}

impl Corner {
    /// The inset each edge stands at when the round is at `w`, as a factor.
    const fn moves(self) -> [f64; 2] {
        match self.meeting {
            Meeting::Smooth | Meeting::Mitre => [1.0, 1.0],
            Meeting::CutByNext => [1.0, 0.0],
            Meeting::CutByPrevious => [0.0, 1.0],
        }
    }

    /// Whether the two edges cross, without a fold, at every inset up to `to`.
    pub(super) fn crosses(self, to: f64) -> bool {
        let [first, second] = self.traces;
        if [first, second].iter().any(|t| t.scale(to) <= LEAST_FACTOR) {
            return false;
        }
        if self.meeting == Meeting::Smooth {
            return true;
        }
        let [m1, m2] = self.moves();
        let (k1, k2) = (first.curvature, second.curvature);
        let c = first.inward.dot(second.inward);
        let apart = first.inward - second.inward;
        // `A − B` and `A + B` as `[1, w, w²]` coefficients. Their constant
        // parts are `1 ∓ c`; `1 − c` is read from the normals' difference,
        // which keeps its digits where they nearly agree.
        let a = [m1 * k1 + m2 * k2, m1 * m2 * k1 * k2];
        let b = [m1 * k2 + m2 * k1, 0.5 * k1 * k2 * (m1 * m1 + m2 * m2)];
        let minus = [0.5 * apart.dot(apart), a[0] - b[0], a[1] - b[1]];
        let plus = [1.0 + c, a[0] + b[0], a[1] + b[1]];
        // A mitre's first factor is the constant `1 − c`.
        let minus_least = if self.meeting == Meeting::Mitre {
            f64::MIN_POSITIVE
        } else {
            LEAST_FACTOR
        };
        least(minus, to) > minus_least && least(plus, to) > LEAST_FACTOR
    }

    /// The crossing at inset `w` and its first two derivatives, the inset
    /// moving at `speed` with `acceleration`.
    pub(super) fn motion(self, w: f64, speed: f64, acceleration: f64) -> Option<[Vec2; 3]> {
        let p = self.at(w)?;
        if self.meeting == Meeting::Smooth {
            let n = self.shared();
            return Some([p, n * speed, n * acceleration]);
        }
        let [m1, m2] = self.moves();
        let normals = self.traces.map(|trace| trace.gradient(p));
        let rows = [(self.traces[0], m1), (self.traces[1], m2)];
        let first = solve(
            normals,
            rows.map(|(trace, m)| trace.scale(m * w) * m * speed),
        )?;
        let second = solve(
            normals,
            rows.map(|(trace, m)| {
                let k = trace.curvature;
                k * (m * speed).mul_add(m * speed, -first.dot(first))
                    + trace.scale(m * w) * m * acceleration
            }),
        )?;
        Some([p, first, second])
    }

    /// The normal a smooth corner's shared section runs along.
    pub(super) fn shared(self) -> Vec2 {
        let sum = self.traces[0].inward + self.traces[1].inward;
        sum * (1.0 / sum.length())
    }

    /// Where the two edges cross at inset `w`, from the vertex.
    pub(super) fn at(self, w: f64) -> Option<Vec2> {
        const STEPS: u32 = 8;
        if self.meeting == Meeting::Smooth {
            return Some(self.shared() * w);
        }
        if w == 0.0 {
            return Some(Vec2::new(0.0, 0.0));
        }
        let moves = self.moves();
        let mut p = Vec2::new(0.0, 0.0);
        // Followed from the vertex, so that of the two crossings of a pair of
        // circles it stays on the one that starts there.
        for step in 1..=STEPS {
            let previous = w * f64::from(step - 1) / f64::from(STEPS);
            let level = w * f64::from(step) / f64::from(STEPS);
            let normals = self.traces.map(|trace| trace.gradient(p));
            let mut rates = [0.0; 2];
            for ((rate, trace), m) in rates.iter_mut().zip(self.traces).zip(moves) {
                *rate = trace.scale(m * previous) * m * (level - previous);
            }
            p += solve(normals, rates)?;
            for _ in 0..8 {
                let mut off = [0.0; 2];
                for ((off, trace), m) in off.iter_mut().zip(self.traces).zip(moves) {
                    let here = trace.curvature.mul_add(p.dot(p) * 0.5, trace.inward.dot(p));
                    *off = trace.level(m * level) - here;
                }
                let step = solve(self.traces.map(|trace| trace.gradient(p)), off)?;
                p += step;
                if step.length() <= 1e-15 * w {
                    break;
                }
            }
        }
        (p.x().is_finite() && p.y().is_finite()).then_some(p)
    }

    /// Insets at which the crossing turns back along the rounded edge: where
    /// the two edges cross square, if they do before `to`.
    pub(super) fn turns(self, to: f64) -> Vec<f64> {
        let (rounded, other) = match self.meeting {
            Meeting::Smooth | Meeting::Mitre => return Vec::new(),
            Meeting::CutByNext => (self.traces[0], self.traces[1]),
            Meeting::CutByPrevious => (self.traces[1], self.traces[0]),
        };
        // `N₁·N₂ = c + κ₂(w + κ₁w²/2)`.
        let c = rounded.inward.dot(other.inward);
        let (a, b) = (0.5 * rounded.curvature * other.curvature, other.curvature);
        roots(a, b, c)
            .into_iter()
            .filter(|w| *w > 0.0 && *w < to)
            .collect()
    }
}

/// `p` with `normals[i]·p = values[i]`.
fn solve(normals: [Vec2; 2], values: [f64; 2]) -> Option<Vec2> {
    let [a, b] = normals;
    let det = cross(a, b);
    let p = Vec2::new(
        values[0].mul_add(b.y(), -(values[1] * a.y())) / det,
        values[1].mul_add(a.x(), -(values[0] * b.x())) / det,
    );
    (p.x().is_finite() && p.y().is_finite()).then_some(p)
}

/// The least of `k[0] + k[1]w + k[2]w²` over `[0, to]`.
fn least(k: [f64; 3], to: f64) -> f64 {
    let at = |w: f64| k[2].mul_add(w, k[1]).mul_add(w, k[0]);
    let mut low = at(0.0).min(at(to));
    let vertex = -0.5 * k[1] / k[2];
    if vertex > 0.0 && vertex < to {
        low = low.min(at(vertex));
    }
    low
}

/// The real roots of `aw² + bw + c`.
fn roots(a: f64, b: f64, c: f64) -> Vec<f64> {
    let discriminant = b.mul_add(b, -4.0 * a * c);
    if discriminant < 0.0 {
        return Vec::new();
    }
    let q = -0.5 * (b + discriminant.sqrt().copysign(b));
    [q / a, c / q]
        .into_iter()
        .filter(|root| root.is_finite())
        .collect()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    fn trace(angle: f64, curvature: f64) -> Trace {
        let (sin, cos) = angle.sin_cos();
        Trace {
            inward: Vec2::new(cos, sin),
            curvature,
        }
    }

    /// The crossing against the plain distance to each edge's own carrier,
    /// for lines and circles bent either way and turns from a hair to nearly
    /// a half turn.
    #[test]
    fn crossings_lie_at_their_inset_from_both_edges() {
        let mut checked = 0;
        for turn in [
            5e-4, 0.017, 0.26, 1.0, FRAC, 2.4, -5e-4, -0.26, -1.0, -FRAC, -2.4,
        ] {
            for k1 in [0.0, -1.0 / 30.0, -0.2, 0.1] {
                for k2 in [0.0, -1.0 / 6.0, 0.25] {
                    for meeting in [Meeting::Mitre, Meeting::CutByNext, Meeting::CutByPrevious] {
                        let corner = Corner {
                            traces: [trace(0.3, k1), trace(0.3 + turn, k2)],
                            meeting,
                        };
                        if !corner.crosses(1.5) {
                            continue;
                        }
                        for w in [1e-3, 0.4, 1.5] {
                            let p = corner.at(w).unwrap();
                            for (t, m) in corner.traces.into_iter().zip(corner.moves()) {
                                // The distance read from the centre itself.
                                let inset = if t.curvature == 0.0 {
                                    t.inward.dot(p)
                                } else {
                                    let centre = t.inward * (-1.0 / t.curvature);
                                    let r = 1.0 / t.curvature.abs();
                                    -(r - (p - centre).length()) * t.curvature.signum()
                                };
                                assert!(
                                    (inset - m * w).abs() < 1e-11,
                                    "{turn} {k1} {k2} {meeting:?} {w}: {inset}"
                                );
                                assert!((t.inset(p) - m * w).abs() < 1e-11);
                            }
                            checked += 1;
                        }
                    }
                }
            }
        }
        assert!(checked > 600, "{checked}");
    }

    const FRAC: f64 = std::f64::consts::FRAC_PI_2;

    #[test]
    fn motion_is_the_crossing_s_derivative() {
        let corner = Corner {
            traces: [trace(0.0, -0.1), trace(0.7, 0.2)],
            meeting: Meeting::Mitre,
        };
        let h = 1e-4;
        let at = |s: f64| corner.at(s.mul_add(s, 0.3 * s)).unwrap();
        let s = 0.8_f64;
        let [p, first, second] = corner
            .motion(s.mul_add(s, 0.3 * s), 2.0f64.mul_add(s, 0.3), 2.0)
            .unwrap();
        assert!((p - at(s)).length() < 1e-14);
        let slope = (at(s + h) - at(s - h)) * (0.5 / h);
        assert!((first - slope).length() < 1e-7);
        let bend = (at(s + h) + at(s - h) - at(s) * 2.0) * (1.0 / (h * h));
        assert!((second - bend).length() < 1e-5);
    }

    /// Two equal circles whose moved copies come apart before the inset is
    /// reached have no crossing to follow.
    #[test]
    fn circles_that_come_apart_are_refused() {
        // Radius 5 about points 6 apart: they part at inset 2.
        let half = (0.6f64).acos();
        let corner = |to: f64| {
            Corner {
                traces: [trace(-half, -0.2), trace(half - std::f64::consts::PI, -0.2)],
                meeting: Meeting::Mitre,
            }
            .crosses(to)
        };
        assert!(corner(1.99));
        assert!(!corner(2.01));
    }

    #[test]
    fn a_cut_turns_back_where_the_edges_cross_square() {
        // A straight round cut by a cylinder of radius 4 whose highest point
        // along the edge is at inset 1.
        let lean = (0.25f64).asin();
        let corner = Corner {
            traces: [trace(FRAC, 0.0), trace(-lean, 0.25)],
            meeting: Meeting::CutByNext,
        };
        let turns = corner.turns(3.0);
        assert_eq!(turns.len(), 1, "{turns:?}");
        assert!((turns[0] - 1.0).abs() < 1e-12);
        let x = |w: f64| corner.at(w).unwrap().x();
        assert!((x(0.9) - x(1.1)).abs() < 1e-12);
    }
}
