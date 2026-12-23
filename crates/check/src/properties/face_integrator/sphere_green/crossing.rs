//! Whether the loops of a sphere face cross.
//!
//! The boundary integral adds each loop up on its own, so where two holes
//! overlap it takes their common part away twice, and the sampled guard
//! misses an overlap smaller than its own error. Two circular arcs are
//! compared here in closed form; a fitted run through its chords, each widened
//! by the most its curve bends away from it.
//!
//! Loops that touch are taken for crossing: which of the two they do can hang
//! on rounding, and the sampled path reads such a face either way. A loop may
//! touch itself (a hole spliced in at a vertex, a seam), so only an arc
//! certainly crossing another one counts against it.

use std::f64::consts::{PI, TAU};

use remus_geometry::extrema::segment_segment_distance;
use remus_math::vec::{Point3, Vec3};

use super::{Loop, MAX_GAP, Run};
use crate::properties::face_integrator::sphere_circular_band::Arc;

/// Distance on the unit sphere within which loops are taken to touch.
const CONTACT: f64 = 1e-10;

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

/// A chord of a run, and how far its curve may bend away from it.
struct Chord {
    from: Vec3,
    to: Vec3,
    sag: f64,
}

/// The chords through a run's points, each with twice the sagitta the turns
/// at its ends show.
fn chords(run: &Run) -> Vec<Chord> {
    let points: Vec<Vec3> = match run {
        Run::Exact(arc) => {
            const PIECES: u32 = 128;
            let at = |i| arc.point(arc.sweep * f64::from(i) / f64::from(PIECES));
            (0..=PIECES).map(at).collect()
        }
        Run::Fitted(edge) => std::iter::once(edge.ends[0])
            .chain(edge.fine.iter().map(|(n, _)| *n))
            .chain(std::iter::once(edge.ends[1]))
            .collect(),
    };
    let steps: Vec<Vec3> = points.windows(2).map(|p| p[1] - p[0]).collect();
    let turn = |i: usize| match (steps.get(i), steps.get(i + 1)) {
        (Some(a), Some(b)) => a.cross(*b).length().atan2(a.dot(*b)),
        _ => 0.0,
    };
    (0..steps.len())
        .map(|i| Chord {
            from: points[i],
            to: points[i + 1],
            sag: 0.25 * steps[i].length() * turn(i).max(if i > 0 { turn(i - 1) } else { 0.0 }),
        })
        .collect()
}

/// Whether two chains of chords come within their sags of each other.
#[allow(clippy::integer_division)]
fn chains_meet(a: &[Chord], b: &[Chord]) -> bool {
    let ball = |chain: &[Chord]| {
        let centre = chain[chain.len() / 2].from;
        let radius = chain.iter().fold(0.0f64, |r, c| {
            r.max((c.from - centre).length().max((c.to - centre).length()) + c.sag)
        });
        (centre, radius)
    };
    if a.is_empty() || b.is_empty() {
        return false;
    }
    let ((p, r), (q, s)) = (ball(a), ball(b));
    if (p - q).length() > r + s + CONTACT {
        return false;
    }
    if let ([a], [b]) = (a, b) {
        let at = |n: Vec3| Point3::new(n.x(), n.y(), n.z());
        let gap = segment_segment_distance(at(a.from), at(a.to), at(b.from), at(b.to)).0;
        return gap <= a.sag + b.sag + CONTACT;
    }
    if b.len() == 1 || (a.len() > 1 && r >= s) {
        let (left, right) = a.split_at(a.len() / 2);
        chains_meet(left, b) || chains_meet(right, b)
    } else {
        let (left, right) = b.split_at(b.len() / 2);
        chains_meet(a, left) || chains_meet(a, right)
    }
}

/// A run with a ball that holds it, and its chords where it needs them.
struct Reach<'a> {
    run: &'a Run,
    centre: Vec3,
    radius: f64,
    chords: Option<Vec<Chord>>,
}

impl<'a> Reach<'a> {
    fn new(run: &'a Run, fitted: bool) -> Self {
        let chords = fitted.then(|| chords(run));
        let (centre, radius) = match (run, &chords) {
            (Run::Exact(arc), _) => (
                arc.point(0.5 * arc.sweep),
                2.0 * arc.radial * (0.25 * arc.sweep).min(0.5 * PI).sin(),
            ),
            (Run::Fitted(edge), chords) => {
                let centre = edge.ends[0];
                let far = chords
                    .iter()
                    .flatten()
                    .fold(0.0f64, |r, c| r.max((c.to - centre).length() + c.sag));
                (centre, far)
            }
        };
        Self {
            run,
            centre,
            radius,
            chords,
        }
    }

    fn near(&self, other: &Self) -> bool {
        let reach = self.radius + other.radius + 2.0 * CONTACT;
        let clear = (self.centre - other.centre).length() - reach;
        // A NaN must not pass for apart.
        clear <= 0.0 || clear.is_nan()
    }

    fn meets(&self, other: &Self) -> bool {
        match (self.run, other.run) {
            (Run::Exact(a), Run::Exact(b)) => arcs_meet(a, b, [CONTACT; 2], true),
            _ => match (&self.chords, &other.chords) {
                (Some(a), Some(b)) => chains_meet(a, b),
                _ => true,
            },
        }
    }
}

/// Whether two of `loops` may cross or touch, or one certainly crosses itself.
pub(super) fn any(loops: &[Loop]) -> bool {
    let fitted = |this: &Loop| this.runs.iter().any(|run| matches!(run, Run::Fitted(_)));
    let fitted = loops.len() > 1 && loops.iter().any(fitted);
    let reaches: Vec<Vec<Reach>> = loops
        .iter()
        .map(|this| {
            this.runs
                .iter()
                .map(|run| Reach::new(run, fitted))
                .collect()
        })
        .collect();
    let apart = |a: &[Reach], b: &[Reach]| {
        a.iter()
            .all(|a| b.iter().all(|b| !(a.near(b) && a.meets(b))))
    };
    for (i, this) in reaches.iter().enumerate() {
        if !reaches[i + 1..].iter().all(|other| apart(this, other)) || crosses_itself(this) {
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
            near.near(other) && arcs_meet(a, b, within, false)
        })
    })
}
