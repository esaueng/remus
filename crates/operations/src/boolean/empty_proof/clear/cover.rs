//! Covers of curved carriers in rational Bézier patches.
//!
//! A cover holds every point of a face, and as little more as its boundary
//! proves. What leaves a part of the carrier out is the boundary:
//!
//! - every ruling of a cylinder and generator of a cone is unbounded, so
//!   where it meets a (compact) face the stretch on the face ends on the
//!   face's boundary (a cone's may also end at the apex): the face lies at
//!   angles its boundary takes, and at each between its boundary's least
//!   and greatest heights there;
//! - on a ring torus, a sector between two meridians (or two parallels) that
//!   no edge of the face enters lies wholly on the face or wholly off it, so
//!   the trim membership of points in the middle of it, far from every edge,
//!   settles the whole sector. It is left out only when every one of them
//!   reads off the face;
//! - a sphere face, and one on a torus that meets its own axis, is covered
//!   by its whole carrier, a NURBS face by its whole surface.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::compact_sort::CompactSort;
use remus_math::vec::{Point3, Vec3};
use remus_topology::face::FaceSurface;

use crate::distance::exact_trim::{
    Frame, Patch, Piece, halve, homogeneous, projected, surface_patches,
};

/// An edge of a face: its pieces, and how far it lies from the carrier where
/// a closed form bounds that.
pub(super) struct Rim<'a> {
    pub(super) pieces: &'a [Piece],
    pub(super) deviation: Option<f64>,
}

/// Halvings of an edge piece while its angles are read, and how much wider
/// than the piece an interval of them may be.
const ANGLE_DEPTH: u32 = 12;
const ANGLE_WIDTH: f64 = 0.02;
/// The least sector of a torus worth leaving out.
const LEAST_SECTOR: f64 = 0.2;
/// The narrowest strip of a wall given its own heights.
const LEAST_STRIP: f64 = PI / 32.0;

/// The angles from `low` to `high` a stretch of a boundary takes, between
/// two heights.
#[derive(Clone, Copy)]
struct Stretch {
    low: f64,
    high: f64,
    heights: (f64, f64),
}

/// Angles as arcs `(low, high)`, disjoint and in order round the circle.
fn arcs(stretches: &[Stretch]) -> Vec<(f64, f64)> {
    let mut spans: Vec<(f64, f64)> = stretches
        .iter()
        .map(|s| {
            let low = s.low.rem_euclid(TAU);
            (low, low + (s.high - s.low))
        })
        .collect();
    spans.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut arcs: Vec<(f64, f64)> = Vec::new();
    for (low, high) in spans {
        match arcs.last_mut() {
            // Arcs that nearly touch are one: a wider cover.
            Some(last) if low <= last.1 + 1e-6 => last.1 = last.1.max(high),
            _ => arcs.push((low, high)),
        }
    }
    // The last arc may run on past a turn into the first ones.
    while arcs.len() > 1 && arcs[arcs.len() - 1].1 >= arcs[0].0 + TAU - 1e-6 {
        let first = arcs.remove(0);
        if let Some(last) = arcs.last_mut() {
            last.1 = last.1.max(first.1 + TAU);
        }
    }
    if arcs.len() == 1 && arcs[0].1 - arcs[0].0 > TAU - 1e-6 {
        arcs = vec![(0.0, TAU)];
    }
    arcs
}

/// The sectors between `arcs`.
fn sectors(arcs: &[(f64, f64)]) -> Vec<(f64, f64)> {
    (0..arcs.len())
        .map(|i| {
            let next = if i + 1 < arcs.len() {
                arcs[i + 1].0
            } else {
                arcs[0].0 + TAU
            };
            (arcs[i].1, next)
        })
        .filter(|&(low, high)| high - low >= LEAST_SECTOR)
        .collect()
}

/// `(low, high)` in equal parts of at most a quarter turn.
#[allow(
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss
)]
fn quarters(low: f64, high: f64) -> Vec<(f64, f64)> {
    let count = ((high - low) / FRAC_PI_2 - 1e-12).ceil().max(1.0) as usize;
    let step = (high - low) / count as f64;
    (0..count)
        .map(|k| {
            (
                step.mul_add(k as f64, low),
                step.mul_add((k + 1) as f64, low),
            )
        })
        .collect()
}

/// An axis and two unit vectors square to it.
#[derive(Clone, Copy)]
struct Axes {
    origin: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
}

/// A point `(distance from the axis, height, weight)` of a meridian.
type Meridian = [f64; 3];

impl Axes {
    fn new(origin: Point3, axis: Vec3) -> Option<Self> {
        let z = axis.normalize().ok()?;
        let helper = if z.x().abs() < 0.6 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let x = z.cross(helper).normalize().ok()?;
        Some(Self {
            origin,
            x,
            y: z.cross(x),
            z,
        })
    }

    /// Components along `x`, `y` and the axis.
    fn local(&self, p: Point3) -> [f64; 3] {
        let d = p - self.origin;
        [d.dot(self.x), d.dot(self.y), d.dot(self.z)]
    }

    fn at(&self, angle: f64, radius: f64, height: f64) -> Point3 {
        let (sin, cos) = angle.sin_cos();
        self.origin + (self.x * cos + self.y * sin) * radius + self.z * height
    }

    /// The meridian's rational Bézier control points turned about the axis
    /// from `low` to `high`, at most a quarter turn: an exact patch of the
    /// surface of revolution.
    fn revolve(&self, meridian: &[Meridian], (low, high): (f64, f64)) -> Patch {
        let middle = f64::midpoint(low, high);
        let shrink = (0.5 * (high - low)).cos();
        meridian
            .iter()
            .map(|&[radius, height, weight]| {
                vec![
                    homogeneous(self.at(low, radius, height), weight),
                    homogeneous(self.at(middle, radius / shrink, height), weight * shrink),
                    homogeneous(self.at(high, radius, height), weight),
                ]
            })
            .collect()
    }
}

/// The control points of a meridian's circular arc about `(major, 0)`.
fn tube(major: f64, minor: f64, (low, high): (f64, f64)) -> [Meridian; 3] {
    let shrink = (0.5 * (high - low)).cos();
    let at = |angle: f64, radius: f64, weight: f64| {
        let (sin, cos) = angle.sin_cos();
        [radius.mul_add(cos, major), radius * sin, weight]
    };
    [
        at(low, minor, 1.0),
        at(f64::midpoint(low, high), minor / shrink, shrink),
        at(high, minor, 1.0),
    ]
}

/// What reads a boundary's angles about an axis.
struct Reader<'a> {
    axes: Axes,
    /// How far a piece in front of the axis lies from the carrier at most,
    /// from its control points `(front, side, height)`.
    stray: &'a dyn Fn(&[[f64; 3]]) -> f64,
    /// A cone's: a straight edge may end at the apex, which every generator
    /// reaches, so its angle is that of its other end.
    apex: bool,
}

impl Reader<'_> {
    /// Add the angles and heights `piece` takes once drawn onto the carrier;
    /// `None` when they cannot be read.
    fn read(
        &self,
        piece: &Piece,
        deviation: Option<f64>,
        depth: u32,
        out: &mut Vec<Stretch>,
    ) -> Option<()> {
        let mut points: Vec<[f64; 3]> = piece
            .iter()
            .map(|&p| self.axes.local(projected(p)))
            .collect();
        let heights = points
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                (lo.min(p[2]), hi.max(p[2]))
            });
        let mut half = 0.0;
        if self.apex && points.len() == 2 {
            let reach = |p: [f64; 3]| p[0].hypot(p[1]).max(p[2].abs());
            let (a, b) = (reach(points[0]), reach(points[1]));
            // Near the apex the edge's departure may turn it any way; the
            // caller charges the ball where it does by more than this.
            if deviation.is_some_and(|d| a.min(b) <= d) {
                points = vec![points[usize::from(b > a)]];
                half = ANGLE_WIDTH;
            }
        }
        let (sx, sy) = points
            .iter()
            .fold((0.0, 0.0), |(x, y), p| (x + p[0], y + p[1]));
        let length = f64::hypot(sx, sy);
        if length > 0.0 {
            let (cx, cy) = (sx / length, sy / length);
            let turned: Vec<[f64; 3]> = points
                .iter()
                .map(|p| {
                    [
                        p[0].mul_add(cx, p[1] * cy),
                        p[1].mul_add(cx, -p[0] * cy),
                        p[2],
                    ]
                })
                .collect();
            let nearest = turned.iter().map(|p| p[0]).fold(f64::INFINITY, f64::min);
            // All in front of the axis: so is the piece, and its angles lie
            // between its control points'. Drawn onto the carrier a point
            // turns by no more than its distance from it, seen from the
            // axis.
            if nearest > 0.0 {
                let slack = deviation.unwrap_or_else(|| (self.stray)(&turned));
                let turn = 2.0 * slack / nearest + half + 1e-12;
                let angle = |p: &[f64; 3]| p[1].atan2(p[0]);
                let (low, high) = turned
                    .iter()
                    .map(angle)
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), a| {
                        (lo.min(a), hi.max(a))
                    });
                let ends = [angle(&turned[0]), angle(&turned[turned.len() - 1])];
                let past = (high - ends[0].max(ends[1])).max(ends[0].min(ends[1]) - low);
                let level = heights.1 - heights.0 <= 1e-9 * length
                    || high - low <= LEAST_STRIP
                    || depth == 0;
                if (past <= ANGLE_WIDTH && level && turn <= 2.0 * ANGLE_WIDTH)
                    || (depth == 0 && turn < FRAC_PI_2)
                {
                    let middle = cy.atan2(cx);
                    out.push(Stretch {
                        low: middle + low - turn,
                        high: middle + high + turn,
                        heights,
                    });
                    return Some(());
                }
            }
        }
        if depth == 0 {
            return None;
        }
        let (a, b) = halve(piece);
        self.read(&a, deviation, depth - 1, out)?;
        self.read(&b, deviation, depth - 1, out)
    }
}

/// The angles a boundary piece takes round a tube of radius `minor` about a
/// core circle of radius `major`. A point's distance from the axis and its
/// height move by no more than the point does, so a piece within `r` of its
/// middle, drawn onto the tube by no more than `r` and the middle's own
/// distance from it, stays within a known angle of the middle's.
fn round_tube(
    axes: &Axes,
    [major, minor]: [f64; 2],
    piece: &Piece,
    depth: u32,
    out: &mut Vec<Stretch>,
) -> Option<()> {
    let first = projected(piece[0]);
    let middle = first + (projected(piece[piece.len() - 1]) - first) * 0.5;
    let reach = piece
        .iter()
        .map(|&p| (projected(p) - middle).length())
        .fold(0.0, f64::max);
    let [x, y, height] = axes.local(middle);
    let across = x.hypot(y) - major;
    let to_core = across.hypot(height);
    let moved = 2.0 * reach + (to_core - minor).abs();
    let turn = if moved < to_core {
        (moved / to_core).asin() + 1e-12
    } else {
        f64::INFINITY
    };
    if turn <= 8.0 * ANGLE_WIDTH || (depth == 0 && turn < FRAC_PI_2) {
        let angle = height.atan2(across);
        out.push(Stretch {
            low: angle - turn,
            high: angle + turn,
            heights: (0.0, 0.0),
        });
        return Some(());
    }
    if depth == 0 {
        return None;
    }
    let (a, b) = halve(piece);
    round_tube(axes, [major, minor], &a, depth - 1, out)?;
    round_tube(axes, [major, minor], &b, depth - 1, out)
}

/// The least and greatest heights the stretches take at angles meeting
/// `(low, high)`.
fn heights_at(stretches: &[Stretch], (low, high): (f64, f64)) -> (f64, f64) {
    stretches
        .iter()
        .filter(|s| {
            // The stretch moved by whole turns to start at or after `low`.
            let start = low + (s.low - low).rem_euclid(TAU);
            start <= high || start + (s.high - s.low) >= low + TAU
        })
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), s| {
            (lo.min(s.heights.0), hi.max(s.heights.1))
        })
}

/// Angles and the heights between them.
type Strip = ((f64, f64), (f64, f64));

/// `arc` in strips with the heights the face takes there, narrower ones only
/// where they leave a part of the wall out.
fn strips(stretches: &[Stretch], arc: (f64, f64), out: &mut Vec<Strip>) {
    let whole = heights_at(stretches, arc);
    if arc.1 - arc.0 > LEAST_STRIP {
        let middle = f64::midpoint(arc.0, arc.1);
        let halves = [(arc.0, middle), (middle, arc.1)];
        let kept: f64 = halves
            .iter()
            .map(|&h| {
                let (lo, hi) = heights_at(stretches, h);
                (hi - lo).max(0.0)
            })
            .sum();
        if kept < 1.95 * (whole.1 - whole.0) {
            for h in halves {
                strips(stretches, h, out);
            }
            return;
        }
    }
    if whole.0 <= whole.1 {
        out.push((arc, whole));
    }
}

/// Patches whose union holds the whole face, in `frame`, and how near a cone
/// face's apex its cover may miss it. `holds_apex` says a cone face may hold
/// its apex; `on_face` reads a carrier point's trim membership, `None` when
/// undecided. `None` when the carrier or the boundary cannot be read.
pub(super) fn cover(
    surface: &FaceSurface,
    rims: &[Rim<'_>],
    holds_apex: bool,
    frame: &Frame,
    on_face: &dyn Fn(Point3) -> Option<bool>,
) -> Option<(Vec<Patch>, f64)> {
    let whole_tube = |axes: &Axes, major: f64, minor: f64, turn: (f64, f64)| {
        let mut out = Vec::new();
        for v in quarters(turn.0, turn.1) {
            for u in quarters(0.0, TAU) {
                out.push(axes.revolve(&tube(major, minor, v), u));
            }
        }
        out
    };
    let read = |reader: &Reader<'_>, near: f64| {
        let mut out = Vec::new();
        for rim in rims {
            for piece in rim.pieces {
                let deviation = rim.deviation.map(|d| d.max(near));
                reader.read(piece, deviation, ANGLE_DEPTH, &mut out)?;
            }
        }
        Some(out)
    };
    match surface {
        FaceSurface::Plane { .. } => None,
        FaceSurface::Cylinder(c) => {
            let axes = Axes::new(frame.local(c.origin()), c.axis())?;
            let radius = c.radius();
            let stray = |points: &[[f64; 3]]| {
                points
                    .iter()
                    .map(|p| (p[0].hypot(p[1]) - radius).max(radius - p[0]))
                    .fold(0.0, f64::max)
            };
            let reader = Reader {
                axes,
                stray: &stray,
                apex: false,
            };
            let stretches = read(&reader, 0.0)?;
            let mut out = Vec::new();
            for (low, high) in arcs(&stretches) {
                for arc in quarters(low, high) {
                    let mut parts = Vec::new();
                    strips(&stretches, arc, &mut parts);
                    out.extend(parts.into_iter().map(|(arc, (h0, h1))| {
                        axes.revolve(&[[radius, h0, 1.0], [radius, h1, 1.0]], arc)
                    }));
                }
            }
            Some((out, 0.0))
        }
        FaceSurface::Cone(c) => {
            let axes = Axes::new(frame.local(c.apex()), c.axis())?;
            let (sin, cos) = c.half_angle().sin_cos();
            if !(sin > 1e-6 && cos > 1e-6) {
                return None;
            }
            // On one side of the apex `rho sin - |h| cos` is convex and
            // `|h| cos - front sin` linear: both are greatest at a control
            // point.
            let stray = |points: &[[f64; 3]]| {
                let above = points.iter().all(|p| p[2] > 0.0);
                if !above && points.iter().any(|p| p[2] >= 0.0) {
                    return f64::INFINITY;
                }
                points
                    .iter()
                    .map(|p| {
                        let level = p[2].abs() * cos;
                        p[0].hypot(p[1])
                            .mul_add(sin, -level)
                            .max(p[0].mul_add(-sin, level))
                    })
                    .fold(0.0, f64::max)
            };
            let reader = Reader {
                axes,
                stray: &stray,
                apex: true,
            };
            // A straight edge from the apex is read at its far end; what its
            // own departure turns it by grows towards the apex, and passes
            // the width allowed only within this ball of it.
            let size = rims
                .iter()
                .flat_map(|rim| rim.pieces.iter().flatten())
                .map(|&p| (projected(p) - axes.origin).length())
                .fold(0.0, f64::max);
            let near = 1e-12 * size;
            let departure = rims
                .iter()
                .filter_map(|rim| rim.deviation)
                .fold(near, f64::max);
            let missed = 256.0 * departure / sin.min(cos);
            let mut stretches = read(&reader, near)?;
            if holds_apex {
                for s in &mut stretches {
                    s.heights = (s.heights.0.min(0.0), s.heights.1.max(0.0));
                }
            }
            let mut out = Vec::new();
            for (low, high) in arcs(&stretches) {
                for arc in quarters(low, high) {
                    let mut parts = Vec::new();
                    strips(&stretches, arc, &mut parts);
                    for (arc, (h0, h1)) in parts {
                        // One patch each side of the apex.
                        for (from, to) in [(h0, h1.min(0.0)), (h0.max(0.0), h1)] {
                            if from < to {
                                let at = |h: f64| [h.abs() * cos / sin, h, 1.0];
                                out.push(axes.revolve(&[at(from), at(to)], arc));
                            }
                        }
                    }
                }
            }
            Some((out, missed))
        }
        FaceSurface::Sphere(s) => {
            let axes = Axes::new(frame.local(s.center()), s.z_axis())?;
            let turn = (-FRAC_PI_2, FRAC_PI_2);
            Some((whole_tube(&axes, 0.0, s.radius(), turn), 0.0))
        }
        FaceSurface::Torus(t) => {
            let axes = Axes::new(frame.local(t.center()), t.z_axis())?;
            let (major, minor) = (t.major_radius(), t.minor_radius());
            let whole = || Some((whole_tube(&axes, major, minor, (0.0, TAU)), 0.0));
            if !(minor > 0.0 && minor < 0.999 * major) {
                return whole();
            }
            let stray = |points: &[[f64; 3]]| {
                // One point's own distance, and no more than the piece's
                // reach from it past that.
                let [x, y, h] = points[0];
                let from = |p: &[f64; 3]| (p[0] - x).hypot(p[1] - y).hypot(p[2] - h);
                ((x.hypot(y) - major).hypot(h) - minor).abs()
                    + points.iter().map(from).fold(0.0, f64::max)
            };
            let reader = Reader {
                axes,
                stray: &stray,
                apex: false,
            };
            let about = read(&reader, 0.0);
            let mut round = Vec::new();
            let read_round = rims
                .iter()
                .flat_map(|rim| rim.pieces)
                .all(|p| round_tube(&axes, [major, minor], p, ANGLE_DEPTH, &mut round).is_some());
            let (Some(about), true) = (about, read_round) else {
                return whole();
            };
            if about.is_empty() {
                return whole();
            }
            let off = |u: f64, v: f64| {
                let (sin, cos) = v.sin_cos();
                on_face(axes.at(u, minor.mul_add(cos, major), minor * sin)) == Some(false)
            };
            let probes = [0.4, 2.0, 3.6, 5.2];
            let keep = |stretches: &[Stretch], off: &dyn Fn(f64, f64) -> bool| {
                let taken = arcs(stretches);
                let mut left_out: Vec<(f64, f64)> = sectors(&taken)
                    .into_iter()
                    .filter(|&(low, high)| {
                        let middle = f64::midpoint(low, high);
                        probes.iter().all(|&other| off(middle, other))
                    })
                    .collect();
                let Some(&start) = left_out.first() else {
                    return vec![(0.0, TAU)];
                };
                left_out.push((start.0 + TAU, start.1 + TAU));
                left_out
                    .windows(2)
                    .map(|pair| (pair[0].1, pair[1].0))
                    .collect()
            };
            let us = keep(&about, &|u, other| off(u, other));
            let vs = keep(&round, &|v, other| off(other, v));
            let mut out = Vec::new();
            for &(v0, v1) in &vs {
                for v in quarters(v0, v1) {
                    for &(u0, u1) in &us {
                        for u in quarters(u0, u1) {
                            out.push(axes.revolve(&tube(major, minor, v), u));
                        }
                    }
                }
            }
            Some((out, 0.0))
        }
        FaceSurface::Nurbs(surface) => Some((surface_patches(surface, frame)?, 0.0)),
    }
}
