//! Whether the loops of a sphere face cross.
//!
//! The boundary integral adds each loop up on its own, so where two holes
//! overlap it takes their common part away twice, and the sampled guard
//! misses an overlap smaller than its own error. Two circular arcs are
//! compared here in closed form. Any other pair of runs is covered by chords,
//! each widened by a bound on how far its curve bends away from it. Where the
//! widened chords overlap and neither curve's plane parts the two, both are
//! halved: that says the pair is not decided yet, not that it touches.
//!
//! Loops within [`CONTACT`] of each other are taken for crossing: which of the
//! two they do can hang on rounding, and the sampled path reads such a face
//! either way. So is a pair [`MAX_PAIRS`] does not decide. A loop may
//! touch itself (a hole spliced in at a vertex, a seam), so only an arc
//! certainly crossing another one counts against it.

use std::f64::consts::{PI, TAU};

use remus_geometry::extrema::segment_segment_distance;
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;

use super::{Loop, MAX_GAP, Run};
use crate::classify::boundary::bezier_trim::{Control, bisect_controls, extract};
use crate::properties::face_integrator::sphere_circular_band::Arc;

/// Distance on the unit sphere within which loops are taken to touch.
const CONTACT: f64 = 1e-10;

/// Pairs of pieces compared for one face before it is left undecided. Two
/// skew splines a gap `g` apart over a length `l` take about `40 l / √g`.
const MAX_PAIRS: usize = 1 << 17;

/// Halvings of a pair of pieces. A piece bends a quarter as far away from its
/// chord as the one it is half of, so rounding alone is left long before.
const MAX_HALVINGS: usize = 80;

/// Part of an arc next to its ends where a crossing with another arc of the
/// same loop is left to the guard.
const JOINT: f64 = 1e-3;

/// Whether `n`, a point of `arc`'s circle, lies on the arc made longer by the
/// angle `slack` at each end.
fn on_arc(arc: &Arc, n: Vec3, slack: f64) -> bool {
    let angle = arc.axis.cross(arc.start).dot(n).atan2(arc.start.dot(n));
    let angle = angle.rem_euclid(TAU);
    if slack < 0.0 {
        angle > -slack && angle < arc.sweep + slack
    } else {
        angle <= arc.sweep + slack || angle >= TAU - slack
    }
}

/// Whether two arcs have a common point, each made longer at its ends by the
/// matching distance of `reach`. Arcs of one circle share one when they
/// overlap and `overlap` is set.
fn arcs_meet(a: &Arc, b: &Arc, reach: [f64; 2], overlap: bool) -> bool {
    let slack = [reach[0] / a.radial, reach[1] / b.radial];
    // The height of `a`'s points over the circle of `b`: a sinusoid.
    let along = b.axis.dot(a.start) * a.radial;
    let across = b.axis.dot(a.axis.cross(a.start)) * a.radial;
    let mean = a.height.mul_add(a.axis.dot(b.axis), -b.height);
    let swing = along.hypot(across);
    let rounding = 16.0 * f64::EPSILON;
    if mean.abs() + swing <= rounding.max(CONTACT * b.radial) {
        return overlap
            && ([0.0, 0.5, 1.0].iter()).any(|t| {
                on_arc(b, a.point(a.sweep * t), slack[1])
                    || on_arc(a, b.point(b.sweep * t), slack[0])
            });
    }
    if mean.abs() > swing + rounding {
        return false;
    }
    let middle = across.atan2(along);
    let half = (-mean / swing).clamp(-1.0, 1.0).acos();
    [middle - half, middle + half].into_iter().any(|angle| {
        let n = a.point(angle);
        on_arc(a, n, slack[0]) && on_arc(b, n, slack[1])
    })
}

/// A stretch of a run as a rational Bézier curve about the sphere's centre,
/// in units of the distance it starts at: an edge a little off the sphere
/// projects where its scaled copy does.
struct Piece {
    net: Vec<Control>,
    /// The ends of a chord the projection of the stretch onto the unit sphere
    /// stays within `slack` of.
    ends: [Vec3; 2],
    slack: f64,
    /// The part of `slack` the projection moves the curve by.
    drift: f64,
    /// Normal of a plane the net lies in or near: a circle's own.
    normal: Option<Vec3>,
}

impl Piece {
    fn new(mut net: Vec<Control>) -> Self {
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let scale = net.first().map_or(1.0, |c| c.point.length().recip());
        for control in &mut net {
            control.point = control.point * scale;
        }
        let [from, to] = [net.first(), net.last()].map(|c| c.map_or(zero, |c| c.point));
        // The points within some distance of a segment form a convex set, so
        // the curve comes no farther from it than its control points.
        let bend = net
            .iter()
            .fold(0.0, |most, c| larger(most, beside(c.point, from, to)));
        let across = net.iter().map(|c| (c.point - from).cross(to - from));
        let longer = |a: Vec3, b: Vec3| if b.dot(b) > a.dot(a) { b } else { a };
        let normal = across.fold(zero, longer);
        let drift = off_sphere(&net) + 4.0 * f64::EPSILON;
        Self {
            ends: [from, to],
            slack: bend + drift,
            drift,
            normal: normal.normalize().ok(),
            net,
        }
    }

    fn halves(&self) -> Option<[Self; 2]> {
        let (left, mut right) = bisect_controls(&self.net)?;
        right.reverse();
        Some([Self::new(left), Self::new(right)])
    }

    /// The least and greatest height of the projected stretch along `k`.
    fn heights(&self, k: Vec3) -> (f64, f64) {
        let most = |sign: f64| {
            let heights = self.net.iter().map(|c| sign * k.dot(c.point));
            heights.fold(f64::NEG_INFINITY, larger) + self.drift
        };
        (-most(-1.0), most(1.0))
    }

    /// Whether the plane of one of the two pieces has them on its two sides,
    /// more than [`CONTACT`] apart. Two circle arcs side by side are told
    /// apart so at once, however close, where chords take many.
    fn split_by_plane(&self, other: &Self) -> bool {
        [self.normal, other.normal].into_iter().flatten().any(|k| {
            let ((a, b), (c, d)) = (self.heights(k), other.heights(k));
            c - b > CONTACT || a - d > CONTACT
        })
    }
}

/// Bound on `||d| - 1|` along a rational Bézier curve near the unit sphere:
/// `|d|² - 1` over the common denominator is a Bézier of twice the degree,
/// zero to rounding on a curve that lies on the sphere.
fn off_sphere(net: &[Control]) -> f64 {
    let degree = net.len().saturating_sub(1);
    let binomials: Vec<f64> = (0..degree)
        .scan(1.0, |b, i| {
            *b *= (degree - i) as f64 / (i + 1) as f64;
            Some(*b)
        })
        .collect();
    let binomial = |i: usize| if i == 0 { 1.0 } else { binomials[i - 1] };
    (0..=2 * degree).fold(0.0, |most, k| {
        let (off, weight) =
            (k.saturating_sub(degree)..=k.min(degree)).fold((0.0, 0.0), |(off, weight), i| {
                let (a, b) = (&net[i], &net[k - i]);
                let w = binomial(i) * binomial(k - i) * a.weight * b.weight;
                (w.mul_add(a.point.dot(b.point) - 1.0, off), weight + w)
            });
        // `||d| - 1| <= ||d|² - 1|`.
        larger(most, (off / weight).abs())
    })
}

/// The arc `centre + across cos t + along sin t` over `a..b`, as rational
/// quadratics of a quarter turn or less.
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn conic(centre: Vec3, across: Vec3, along: Vec3, (a, b): (f64, f64)) -> Vec<Piece> {
    let count = ((b - a) / (0.5 * PI)).ceil().max(1.0) as usize;
    let at = |t: f64, reach: f64| {
        let (s, c) = t.sin_cos();
        centre + (across * c + along * s) * reach
    };
    super::pieces(a, b, count)
        .map(|(from, to)| {
            let cos = (0.5 * (to - from)).cos();
            Piece::new(vec![
                Control {
                    point: at(from, 1.0),
                    weight: 1.0,
                },
                Control {
                    point: at(0.5 * (from + to), cos.recip()),
                    weight: cos,
                },
                Control {
                    point: at(to, 1.0),
                    weight: 1.0,
                },
            ])
        })
        .collect()
}

/// The larger of two numbers, a NaN if either is one.
fn larger(a: f64, b: f64) -> f64 {
    if a > b || a.is_nan() { a } else { b }
}

/// Distance of `p` from the segment between `a` and `b`.
fn beside(p: Vec3, a: Vec3, b: Vec3) -> f64 {
    let along = b - a;
    let square = along.dot(along);
    let t = if square > 0.0 {
        ((p - a).dot(along) / square).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (p - (a + along * t)).length()
}

/// A run as pieces, `None` where its curve has no such bounds.
fn pieces(topo: &Topology, sphere: &SphericalSurface, run: &Run) -> Option<Vec<Piece>> {
    let edge = match run {
        Run::Exact(arc) => {
            let along = arc.axis.cross(arc.start);
            return Some(conic(
                arc.axis * arc.height,
                arc.start * arc.radial,
                along * arc.radial,
                (0.0, arc.sweep),
            ));
        }
        Run::Fitted(edge) => edge,
    };
    let (lo, hi) = edge.trim;
    let (centre, across, along) = match topo.edge(edge.edge).ok()?.curve() {
        EdgeCurve::Circle(c) => (c.center(), c.u_axis() * c.radius(), c.v_axis() * c.radius()),
        EdgeCurve::Ellipse(e) => (
            e.center(),
            e.u_axis() * e.semi_major(),
            e.v_axis() * e.semi_minor(),
        ),
        EdgeCurve::NurbsCurve(curve) => {
            let (p, knots) = (curve.degree(), curve.knots());
            return (p..curve.control_points().len())
                .map(|k| (k, knots[k].max(lo), knots[k + 1].min(hi)))
                .filter(|(_, a, b)| a < b)
                .map(|(k, a, b)| {
                    extract(curve, sphere.center(), k, a, b)
                        .ok()
                        .map(Piece::new)
                })
                .collect();
        }
        EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => return None,
    };
    Some(conic(centre - sphere.center(), across, along, (lo, hi)))
}

/// A ball that holds a chain of pieces: centre and radius.
#[allow(clippy::integer_division)]
fn ball(chain: &[Piece]) -> (Vec3, f64) {
    let Some(middle) = chain.get(chain.len() / 2) else {
        return (Vec3::new(0.0, 0.0, 0.0), f64::NAN);
    };
    let centre = (middle.ends[0] + middle.ends[1]) * 0.5;
    let radius = chain.iter().fold(0.0, |radius, piece| {
        let [a, b] = piece.ends.map(|p| (p - centre).length());
        larger(radius, larger(a, b) + piece.slack)
    });
    (centre, radius)
}

/// Whether two balls may come within [`CONTACT`] of each other. A NaN must
/// not pass for apart.
fn balls_meet((p, r): (Vec3, f64), (q, s): (Vec3, f64)) -> bool {
    let clear = (p - q).length() - (r + s + CONTACT);
    clear <= 0.0 || clear.is_nan()
}

/// Whether two chains come within [`CONTACT`] of each other, or `left` pairs
/// do not decide it.
#[allow(clippy::integer_division)]
fn chains_meet(a: &[Piece], b: &[Piece], halved: usize, left: &mut usize) -> bool {
    if a.is_empty() || b.is_empty() || *left == 0 || halved > MAX_HALVINGS {
        return true;
    }
    *left -= 1;
    #[cfg(test)]
    PAIRS.set(MAX_PAIRS - *left);
    if let ([a], [b]) = (a, b) {
        let at = |n: Vec3| Point3::new(n.x(), n.y(), n.z());
        let ([p, q], [r, s]) = (a.ends.map(at), b.ends.map(at));
        let slack = a.slack + b.slack;
        if segment_segment_distance(p, q, r, s).0 > slack + CONTACT || a.split_by_plane(b) {
            return false;
        }
        if slack <= CONTACT {
            return true;
        }
        let (split, whole) = if a.slack >= b.slack { (a, b) } else { (b, a) };
        return split.halves().is_none_or(|halves| {
            (halves.iter()).any(|half| {
                chains_meet(
                    std::slice::from_ref(half),
                    std::slice::from_ref(whole),
                    halved + 1,
                    left,
                )
            })
        });
    }
    if !balls_meet(ball(a), ball(b)) {
        return false;
    }
    if a.len() >= b.len() {
        let (first, second) = a.split_at(a.len() / 2);
        chains_meet(first, b, halved, left) || chains_meet(second, b, halved, left)
    } else {
        let (first, second) = b.split_at(b.len() / 2);
        chains_meet(a, first, halved, left) || chains_meet(a, second, halved, left)
    }
}

/// A run with a ball that holds it, and its pieces where it needs them.
struct Reach<'a> {
    run: &'a Run,
    ball: (Vec3, f64),
    pieces: Vec<Piece>,
}

impl<'a> Reach<'a> {
    fn new(run: &'a Run, pieces: Vec<Piece>) -> Self {
        let ball = match run {
            Run::Exact(arc) => (
                arc.point(0.5 * arc.sweep),
                2.0 * arc.radial * (0.25 * arc.sweep).min(0.5 * PI).sin(),
            ),
            Run::Fitted(_) => ball(&pieces),
        };
        Self { run, ball, pieces }
    }

    fn meets(&self, other: &Self, left: &mut usize) -> bool {
        balls_meet(self.ball, other.ball)
            && match (self.run, other.run) {
                (Run::Exact(a), Run::Exact(b)) => arcs_meet(a, b, [CONTACT; 2], true),
                _ => chains_meet(&self.pieces, &other.pieces, 0, left),
            }
    }
}

#[cfg(test)]
thread_local! {
    /// Pairs of pieces the last [`any`] compared on this thread.
    static PAIRS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Pairs of pieces the last [`any`] compared on this thread.
#[cfg(test)]
pub(super) fn compared() -> usize {
    PAIRS.get()
}

/// Whether two of `loops` may cross or touch, or one certainly crosses itself.
pub(super) fn any(topo: &Topology, sphere: &SphericalSurface, loops: &[Loop]) -> bool {
    let fitted = |this: &Loop| this.runs.iter().any(|run| matches!(run, Run::Fitted(_)));
    let fitted = loops.len() > 1 && loops.iter().any(fitted);
    let read = |run| {
        let pieces = if fitted {
            pieces(topo, sphere, run)?
        } else {
            Vec::new()
        };
        Some(Reach::new(run, pieces))
    };
    let reaches: Option<Vec<Vec<Reach>>> = loops
        .iter()
        .map(|this| this.runs.iter().map(read).collect())
        .collect();
    let Some(reaches) = reaches else {
        return true;
    };
    let mut left = MAX_PAIRS;
    #[cfg(test)]
    PAIRS.set(0);
    for (i, this) in reaches.iter().enumerate() {
        for a in this {
            for b in reaches[i + 1..].iter().flatten() {
                if a.meets(b, &mut left) {
                    return true;
                }
            }
        }
        if crosses_itself(this) {
            return true;
        }
    }
    false
}

fn crosses_itself(runs: &[Reach]) -> bool {
    let arcs = || {
        runs.iter().filter_map(|reach| match reach.run {
            Run::Exact(arc) if arc.radial * arc.sweep > MAX_GAP => Some((reach, arc)),
            _ => None,
        })
    };
    arcs().enumerate().any(|(i, (near, a))| {
        arcs().skip(i + 1).any(|(other, b)| {
            let within = [a, b].map(|arc| -JOINT * arc.radial * arc.sweep);
            balls_meet(near.ball, other.ball) && arcs_meet(a, b, within, false)
        })
    })
}
