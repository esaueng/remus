//! Samples for the twist of a NURBS face.
//!
//! The interior grid counts the segments each parameter direction needs from
//! how its own lines bend. A line that does not bend can still carry a surface
//! that turns: along a ruling of a bilinear wall, or of a screw flank, the
//! normal turns about the ruling. No line of the grid shows it, so a wall
//! straight both ways took the least grid there is, one interior point and
//! four triangles, at any tolerance.
//!
//! Twist is read here from the two things it does to a cell of the grid:
//!
//! * the normal turns about a side by more than the side itself bends
//!   ([`turn_about`]), which `angular_tol` caps as it caps the turn of a chord;
//! * the corners leave their common plane. The surface over a cell with
//!   straight sides stands `|w · n| / 4` off either flat triangle across it,
//!   `w = P00 - P10 - P01 + P11`, which `deflection` caps.
//!
//! [`grid_lines`] halves the intervals of a grid that pass either limit, and
//! [`refine_twisted_edges`] the chords of the shared edges, which are part of
//! the same cells: one straight side of a wall is one chord, and a triangle on
//! it has one normal for all of the turn along it. Both halve, so the lines of
//! a grid and the samples of its sides fall on the same places. A twist is
//! seldom even (between rulings a little short of opposite nearly all of the
//! turn is in the middle), so intervals are halved where the turn is, rather
//! than counted for the worst place.
//!
//! Lines run all the way across a face, and a twist need not. A low wall turned
//! far folds over along a curve across all of its lines, and a grid as fine as
//! the fold everywhere is out of proportion to it. An interval is halved only
//! where a fair part of the cells along it ask for that. The rest, and what is
//! left between the grid and sides out of step with it, is for [`refine`]: it
//! reads the triangles themselves, for how far they stand off and for how far
//! they tilt, and turns or splits those past a limit one by one.
//!
//! Where the weights of a net are far apart, most of a face lies in a sliver of
//! its parameters. So a line is halved at the middle of its length where that is
//! nowhere near the middle of its parameters, and a boundary sample that was
//! charted onto another sheet is looked for from [`Seeds`] even by length.
//!
//! A face within both limits keeps the grid and the edges it had.

use std::collections::VecDeque;
use std::f64::consts::FRAC_PI_2;

use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::nurbs::surface::{DerivativeScratch, NurbsSurface};
use remus_math::predicates::orient2d;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::face::{FaceId, FaceSurface};

use super::super::boundary_plan::{SampleChains, SampleParams};
use super::super::planar_crossings::bisect_chords;
use super::sheared_chart::ShearedChart;
use super::{
    MAX_INTERIOR_GRID_POINTS, NurbsFrame, interior_grid_resolution, pcurve_uv, self_relative,
};

/// Rounds of halving, and so the most parts of one interval or chord: 2^12.
const MAX_ROUNDS: i32 = 12;
/// No interval or chord this short is halved: a hundred cells of the grid that
/// merges mesh vertices.
const MIN_LENGTH: f64 = 100.0 * super::MERGE_GRID;
/// Nor a chord this small a part of its edge. Two edges that run together into
/// a tip would else be sampled where they no longer stand apart.
const MIN_PART: f64 = 1.0 / 65536.0;

/// How uneven a line is matters from this part of the surface's size on.
const SMALL: f64 = 1.0 / 64.0;
/// Lines of a grid nearer to each other than this part of its widest interval
/// crowd.
const CROWDED: f64 = 1e-3;
/// The share of the deflection from which a cell's warp counts as [`Twist::Close`].
const CLOSE: f64 = 0.1;
/// An interval of the grid is halved for one in this many of its cells.
const SHARE: usize = 8;
/// A side of the surface this small a part of all of it has collapsed onto a
/// point (a pole, the tip of a blend).
const COLLAPSED: f64 = 1e-5;
/// Two directions at less than this angle, in radians, run alike.
const ALIKE: f64 = 1e-6;
/// The most a face may turn along one chord, or tilt off one triangle, where
/// the caller sets no limit or a wider one: past a right angle the triangle
/// faces against the surface.
const FACING: f64 = 1.0;
/// Two triangles take their other diagonal where that passes the limits by no
/// more than this part of what they do.
const BETTER: f64 = 0.9;
/// A triangle this narrow a part of its longest side, as the limits measure both,
/// is flat.
const NARROW: f64 = 0.1;
/// A triangle leans from this tilt on, in radians.
const LEANING: f64 = 0.2;
/// A triangle of this height or less is flat: ten cells of the grid that merges
/// mesh vertices.
const FLAT: f64 = 10.0 * super::MERGE_GRID;
/// The steps [`refine`] may take for each triangle it starts from, and the
/// fewest triangles that counts for. The grid and the sides are as fine as the
/// limits ask for along them, so what is missing between them is a matter of a
/// few each (up to six on a wall 1/400 as high as it is wide), unless the
/// parameters run so unevenly that parts get no better.
const STEPS: usize = 16;
const LEAST_COUNT: usize = 512;
/// Never more than this many in all.
const MOST_STEPS: usize = 8 * MOST_POINTS;
/// The most points a face is brought to for its twist. Finer limits than that
/// takes are left unmet.
const MOST_POINTS: usize = MAX_INTERIOR_GRID_POINTS / 4;
/// The most samples a shared edge is brought to for it.
const MOST_SAMPLES: usize = 4096;
/// A line is halved at the middle of its parameters while neither part is this
/// many times as long as the other, and else at the middle of its length.
const EVEN: f64 = 4.0;
/// [`Seeds`] has two to this power intervals each way, and from this many of them
/// at most a place is looked for.
const SEED_ROUNDS: usize = 5;
const SEEDS_TRIED: usize = 8;
/// How far off the surface a boundary sample's place may stand before it is
/// looked for on all of the surface.
pub(super) const PLACE_TOLERANCE: f64 = 10.0 * super::MERGE_GRID;

/// The lines of an interior grid, ends included, in increasing order.
pub(super) struct GridLines {
    pub(super) us: Vec<f64>,
    pub(super) vs: Vec<f64>,
}

/// The two limits a cell is held to.
#[derive(Clone, Copy)]
struct Limits {
    deflection: f64,
    angular: f64,
}

impl Limits {
    /// An `angular` of zero or less asks for no more than [`FACING`].
    fn new(deflection: f64, angular: f64) -> Self {
        let angular = if angular > 0.0 {
            angular.min(FACING / 2.0)
        } else {
            FACING / 2.0
        };
        Self {
            deflection,
            angular,
        }
    }

    /// Whether a turn about a line that itself bends by `bend` asks for more
    /// lines. One that bends half as much or more is already cut for that: what
    /// the surface turns about it there stays within twice the limit.
    fn turns(self, (turn, bend): (f64, f64)) -> bool {
        turn > self.angular * (1.0 + 1e-9) && turn > 2.0 * bend
    }

    /// How far a triangle may tilt off the surface: a cell turns by one limit
    /// about either of its sides.
    fn tilt(self) -> f64 {
        (2.0 * self.angular).min(FACING)
    }
}

/// A place on the surface: its point and first derivatives.
#[derive(Clone, Copy)]
struct Place {
    point: Point3,
    du: Vec3,
    dv: Vec3,
}

impl Place {
    /// The directions along a line of constant `v` and across it.
    const fn on_u(&self) -> [Vec3; 2] {
        [self.du, self.dv]
    }

    /// The same for a line of constant `u`.
    const fn on_v(&self) -> [Vec3; 2] {
        [self.dv, self.du]
    }

    /// The normal, where the two directions tell one: along a side on which they
    /// run alike it is made up of their rounding.
    fn normal(&self) -> Option<Vec3> {
        let normal = self.du.cross(self.dv);
        let told = normal.length() > ALIKE * self.du.length() * self.dv.length();
        normal.normalize().ok().filter(|_| told)
    }
}

/// Reads places of one surface, wrapping parameters past a closed direction.
struct Reader<'a> {
    surface: &'a NurbsSurface,
    scratch: DerivativeScratch,
    /// The `u` and the `v` at which a side of the surface, or of a piece of it
    /// between folds, has collapsed onto a point. The normal says nothing there.
    /// Between such ends a line may be short, and is still a line.
    tips: (Vec<f64>, Vec<f64>),
    /// Whether all of the surface has collapsed onto a line, as what an edge on
    /// the axis of a revolution sweeps. It has no normal anywhere.
    is_line: bool,
    /// The size of the net, never zero.
    reach: f64,
    /// Steps over which to read how the normal turns.
    steps: (f64, f64),
}

impl<'a> Reader<'a> {
    fn new(surface: &'a NurbsSurface) -> Self {
        let mut reader = Self {
            surface,
            scratch: DerivativeScratch::new(),
            tips: (Vec::new(), Vec::new()),
            is_line: false,
            reach: 1.0,
            steps: {
                let ((u0, u1), (v0, v1)) = (surface.domain_u(), surface.domain_v());
                (1e-6 * (u1 - u0), 1e-6 * (v1 - v0))
            },
        };
        let origin = Point3::new(0.0, 0.0, 0.0);
        let net = surface.control_points().iter().flatten();
        let reach = |points: &mut dyn Iterator<Item = Point3>| {
            let mut from = None;
            points.fold(0.0_f64, |reach, point| {
                let from = *from.get_or_insert(point);
                reach.max((point - from).length())
            })
        };
        let least = f64::EPSILON * (surface.control_points()[0][0] - origin).length();
        reader.reach = reach(&mut net.copied()).max(least).max(f64::MIN_POSITIVE);
        let small = COLLAPSED * reader.reach;
        let (domain_u, domain_v) = (surface.domain_u(), surface.domain_v());
        let ends = |knots: &[f64], degree: usize, (lo, hi): (f64, f64)| {
            let mut ends = creases(knots, degree, (lo, hi));
            ends.extend([lo, hi]);
            ends
        };
        // Places along a side: its knots, and the middles between them.
        let along = |knots: &[f64], (lo, hi): (f64, f64)| {
            let mut places: Vec<f64> = knots
                .iter()
                .copied()
                .filter(|k| (lo..=hi).contains(k))
                .collect();
            places.dedup();
            let middles: Vec<f64> = places
                .windows(2)
                .map(|k| f64::midpoint(k[0], k[1]))
                .collect();
            places.extend(middles);
            places
        };
        let (us, vs) = (
            along(surface.knots_u(), domain_u),
            along(surface.knots_v(), domain_v),
        );
        let mut tips = (
            ends(surface.knots_u(), surface.degree_u(), domain_u),
            ends(surface.knots_v(), surface.degree_v(), domain_v),
        );
        let mut gone_u = |u: f64| reach(&mut vs.iter().map(|&v| reader.at(u, v).point)) <= small;
        tips.0.retain(|&u| gone_u(u));
        let line_u = us.iter().all(|&u| gone_u(u));
        let mut gone_v = |v: f64| reach(&mut us.iter().map(|&u| reader.at(u, v).point)) <= small;
        tips.1.retain(|&v| gone_v(v));
        let line_v = vs.iter().all(|&v| gone_v(v));
        reader.is_line = line_u || line_v;
        reader.tips = tips;
        reader
    }

    /// Whether `u`, and whether `v`, says nothing at a place: all of its line
    /// there is one point.
    fn lost(&self, (u, v): (f64, f64)) -> (bool, bool) {
        (self.tips.1.contains(&v), self.tips.0.contains(&u))
    }

    fn at_tip(&self, place: (f64, f64)) -> bool {
        let lost = self.lost(place);
        lost.0 || lost.1
    }

    /// The part of the way from one place to another, straight in the
    /// parameters, at which to halve it: the half, unless the points run so
    /// unevenly (as uneven weights make them) that it is nowhere near the
    /// middle of the two in space.
    fn middle(&mut self, from: (f64, f64), to: (f64, f64)) -> f64 {
        let mut point = |part: f64| {
            let (u, v) = between(from, to, part);
            self.at(u, v).point
        };
        let ends = (point(0.0), point(1.0));
        let (mut lo, mut hi, mut part) = (0.0, 1.0, 0.5);
        for _ in 0..48 {
            let at = point(part);
            let (first, second) = ((at - ends.0).length(), (ends.1 - at).length());
            if first > EVEN * second {
                hi = part;
            } else if second > EVEN * first {
                lo = part;
            } else {
                return part;
            }
            part = f64::midpoint(lo, hi);
        }
        0.5
    }

    /// Whether the middle of the parameters will do, or the two are so near each
    /// other that it does not matter.
    fn is_even(&mut self, from: (f64, f64), to: (f64, f64)) -> bool {
        let small = SMALL * self.reach;
        let mut point = |part: f64| {
            let (u, v) = between(from, to, part);
            self.at(u, v).point
        };
        let middle = point(0.5);
        let (a, b) = (
            (middle - point(0.0)).length(),
            (point(1.0) - middle).length(),
        );
        a + b <= small || (a <= EVEN * b && b <= EVEN * a)
    }

    fn at(&mut self, u: f64, v: f64) -> Place {
        let wrap = |t: f64, (t0, t1): (f64, f64), closed: bool| {
            if closed && t1 > t0 && !(t0..=t1).contains(&t) {
                t0 + (t - t0).rem_euclid(t1 - t0)
            } else {
                t
            }
        };
        let surface = self.surface;
        let u = wrap(u, surface.domain_u(), surface.is_periodic_u());
        let v = wrap(v, surface.domain_v(), surface.is_periodic_v());
        let (point, du, dv) = self.scratch.evaluate_and_partials_from(surface, u, v);
        Place { point, du, dv }
    }
}

/// The place a part of the way from one to another.
fn between(from: (f64, f64), to: (f64, f64), part: f64) -> (f64, f64) {
    (
        (to.0 - from.0).mul_add(part, from.0),
        (to.1 - from.1).mul_add(part, from.1),
    )
}

fn angle(a: Vec3, b: Vec3) -> f64 {
    a.cross(b).length().atan2(a.dot(b))
}

/// How far the surface turns about a line from one place of it to another,
/// beyond the turn the line's own bending gives it, each place with the
/// directions along the line and across it there. With it, how far the line
/// itself bends.
///
/// It is the angle left between the normals once the first is carried along by
/// the least rotation that takes the line's one direction onto the other: all of
/// the angle between them where the line is straight, none along a line of
/// curvature. Where the two directions across lie in one plane with the chord it
/// is none either. A flat strip fits there, however askew to the line, as on any
/// cylinder or cone.
fn turn_about(
    (from, [along0, across0]): (&Place, [Vec3; 2]),
    (to, [along1, across1]): (&Place, [Vec3; 2]),
) -> (f64, f64) {
    let (Some(n0), Some(n1), Ok(t0), Ok(t1)) = (
        from.normal(),
        to.normal(),
        along0.normalize(),
        along1.normalize(),
    ) else {
        return (0.0, 0.0);
    };
    let facing = 1.0 + t0.dot(t1);
    // A line that turns back on itself says nothing about a twist.
    if facing <= 1e-6 {
        return (0.0, 0.0);
    }
    let carried = n0 - (t0 + t1) * (n0.dot(t1) / facing);
    let chord = to.point - from.point;
    let strip = angle(chord.cross(across0), chord.cross(across1));
    (angle(carried, n1).min(strip), angle(t0, t1))
}

/// How far the surface over a cell with these corners stands off the flat
/// triangles across it for its twist: `|w · n| / 4`.
fn warp([p00, p10, p01, p11]: [Point3; 4], normal: Option<Vec3>) -> f64 {
    normal.map_or(0.0, |n| ((p00 - p10) - (p01 - p11)).dot(n).abs() / 4.0)
}

/// Whether a cell of `n_u` by `n_v` even ones over the parameter box
/// `(u0, u1, v0, v1)` may pass a limit, from a few places: the most the twist
/// does between two of them, taken to be up to four times as sharp somewhere
/// between. Spares every other face the reading of its grid.
#[allow(clippy::cast_precision_loss)]
fn may_twist(
    reader: &mut Reader<'_>,
    bounds: (f64, f64, f64, f64),
    (n_u, n_v): (usize, usize),
    limits: Limits,
) -> bool {
    if reader.is_line {
        return false;
    }
    if corners_twist(reader, bounds, limits) {
        return true;
    }
    let count = |knots: &[f64]| {
        let spans = knots.windows(2).filter(|k| k[1] > k[0]).count();
        spans.clamp(4, 16)
    };
    let (across_u, across_v) = (
        count(reader.surface.knots_u()),
        count(reader.surface.knots_v()),
    );
    let us = evenly((bounds.0, bounds.1), across_u, 1.0 / 64.0);
    let vs = evenly((bounds.2, bounds.3), across_v, 1.0 / 64.0);
    let places: Vec<Vec<Place>> = us
        .iter()
        .map(|&u| vs.iter().map(|&v| reader.at(u, v)).collect())
        .collect();
    // Intervals between the places to one of the grid.
    let share_u = across_u as f64 / n_u as f64;
    let share_v = across_v as f64 / n_v as f64;
    // The places stand a little inside the box, for the turn along all of it.
    let turns = |turns: &mut dyn Iterator<Item = (f64, f64)>, share: f64| {
        let (all, most) = turns
            .filter(|&(turn, bend)| turn > bend)
            .fold((0.0, 0.0_f64), |(all, most), (turn, _)| {
                (all + turn, most.max(turn))
            });
        limits.turns((1.1 * all, 0.0)) && limits.turns((4.0 * share * most, 0.0))
    };
    let along_u = |j: usize| {
        places.windows(2).map(move |rows| {
            let (a, b) = (&rows[0][j], &rows[1][j]);
            turn_about((a, a.on_u()), (b, b.on_u()))
        })
    };
    let along_v = |row: &[Place]| -> Vec<(f64, f64)> {
        row.windows(2)
            .map(|ends| turn_about((&ends[0], ends[0].on_v()), (&ends[1], ends[1].on_v())))
            .collect()
    };
    (0..vs.len()).any(|j| turns(&mut along_u(j), share_u))
        || places
            .iter()
            .any(|row| turns(&mut along_v(row).into_iter(), share_v))
        || places.windows(2).any(|rows| {
            (1..vs.len()).any(|j| {
                let cell = [rows[0][j - 1], rows[1][j - 1], rows[0][j], rows[1][j]];
                let off = warp(cell.map(|place| place.point), cell[3].normal());
                4.0 * share_u * share_v * off > limits.deflection
            })
        })
}

/// Whether a surface twists so much that its edges or its interior may ask for
/// samples of their own, read over all of it.
pub(super) fn may_ask(surface: &NurbsSurface, deflection: f64, angular: f64) -> bool {
    let limits = Limits::new(deflection, angular);
    may_twist(
        &mut Reader::new(surface),
        whole_domain(surface),
        (1, 1),
        limits,
    )
}

fn whole_domain(surface: &NurbsSurface) -> (f64, f64, f64, f64) {
    let ((u0, u1), (v0, v1)) = (surface.domain_u(), surface.domain_v());
    (u0, u1, v0, v1)
}

/// The same from the corners of the box and of the spans in it. Places inside
/// come at even steps of the parameters, and uneven weights can put all of them
/// in one corner of the face; its corners are where they are.
fn corners_twist(
    reader: &mut Reader<'_>,
    (u0, u1, v0, v1): (f64, f64, f64, f64),
    limits: Limits,
) -> bool {
    let lines = |knots: &[f64], (lo, hi): (f64, f64)| {
        let mut lines = vec![lo];
        lines.extend(knots.iter().copied().filter(|&k| k > lo && k < hi));
        lines.dedup();
        let step = lines.len().div_ceil(16);
        lines = lines.into_iter().step_by(step).collect();
        lines.push(hi);
        lines
    };
    let us = lines(reader.surface.knots_u(), (u0, u1));
    let vs = lines(reader.surface.knots_v(), (v0, v1));
    let mut from: Vec<Place> = vs.iter().map(|&v| reader.at(us[0], v)).collect();
    for u in us.windows(2) {
        let to: Vec<Place> = vs.iter().map(|&v| reader.at(u[1], v)).collect();
        for (j, v) in vs.windows(2).enumerate() {
            let cell = [&from[j], &to[j], &from[j + 1], &to[j + 1]];
            let places = [(u[0], v[0]), (u[1], v[0]), (u[0], v[1]), (u[1], v[1])];
            let long = |i: usize, k: usize| (cell[k].point - cell[i].point).length();
            let sound = places.map(|place| !reader.at_tip(place));
            let turns = |i: usize, k: usize, on: fn(&Place) -> [Vec3; 2]| {
                sound[i]
                    && sound[k]
                    && long(i, k) > MIN_LENGTH
                    && limits.turns(turn_about((cell[i], on(cell[i])), (cell[k], on(cell[k]))))
            };
            let points = cell.map(|place| place.point);
            let off = (0..4)
                .filter(|&i| sound[i])
                .map(|i| warp(points, cell[i].normal()))
                .fold(0.0, f64::max);
            if off > limits.deflection
                || turns(0, 1, Place::on_u)
                || turns(2, 3, Place::on_u)
                || turns(0, 2, Place::on_v)
                || turns(1, 3, Place::on_v)
            {
                return true;
            }
        }
        from = to;
    }
    false
}

/// Whether a face turns over between two places of a coarse lattice, about its
/// own lines and beyond how they bend. A chart that takes all of it to have
/// about one metric then says nothing about it.
pub(super) fn folds(surface: &NurbsSurface, (u0, u1, v0, v1): (f64, f64, f64, f64)) -> bool {
    const PARTS: usize = 6;
    let limits = Limits::new(f64::INFINITY, FACING);
    let mut reader = Reader::new(surface);
    let vs = evenly((v0, v1), PARTS, 1.0 / 64.0);
    let mut from: Vec<Place> = Vec::new();
    for u in evenly((u0, u1), PARTS, 1.0 / 64.0) {
        let row: Vec<Place> = vs.iter().map(|&v| reader.at(u, v)).collect();
        let turned = |p: &Place, q: &Place, on: fn(&Place) -> [Vec3; 2]| {
            limits.turns(turn_about((p, on(p)), (q, on(q))))
        };
        if from
            .iter()
            .zip(&row)
            .any(|(p, q)| turned(p, q, Place::on_u))
            || row.windows(2).any(|v| turned(&v[0], &v[1], Place::on_v))
        {
            return true;
        }
        from = row;
    }
    false
}

/// `n + 1` even places of a range, its ends drawn in by the share `inset`
/// (a side that collapses onto a point has no normal there).
#[allow(clippy::cast_precision_loss)]
fn evenly((lo, hi): (f64, f64), n: usize, inset: f64) -> Vec<f64> {
    let (lo, span) = (
        (hi - lo).mul_add(inset, lo),
        (hi - lo) * 2.0f64.mul_add(-inset, 1.0),
    );
    (0..=n)
        .map(|i| span.mul_add(i as f64 / n as f64, lo))
        .collect()
}

/// The last place of an interval that ends on a crease, on its own side of it.
fn before(from: f64, crease: f64) -> f64 {
    (crease - from).mul_add(-1e-6, crease)
}

/// The knots inside `(lo, hi)` across which the surface may fold. A repeated
/// knot is stored with the same bits each time.
#[allow(clippy::float_cmp)]
fn creases(knots: &[f64], degree: usize, (lo, hi): (f64, f64)) -> Vec<f64> {
    knots
        .chunk_by(|a, b| a == b)
        .filter(|run| run.len() >= degree)
        .map(|run| run[0])
        .filter(|&k| k > lo && k < hi)
        .collect()
}

/// `n` even intervals of a range with a line on every crease: the nearest
/// inner line moved onto it where it is close, else one more.
fn lines((lo, hi): (f64, f64), n: usize, creases: &[f64]) -> Vec<f64> {
    let mut lines = evenly((lo, hi), n, 0.0);
    let close = 0.25 * (hi - lo) / (lines.len() - 1) as f64;
    for &crease in creases {
        let inner = 1..lines.len() - 1;
        match lines[inner]
            .iter_mut()
            .find(|line| (**line - crease).abs() < close)
        {
            Some(line) => *line = crease,
            None => lines.push(crease),
        }
    }
    lines.compact_sort_by(f64::total_cmp);
    lines.dedup();
    lines
}

/// The `lines` of a grid without those that crowd: uneven weights lay many
/// within a small part of the surface, and say nothing about the rest. One stays
/// where it is on a crease, or where the interval up to it is somewhere more than
/// a small part ([`CROWDED`]) as wide as the widest.
fn apart(
    lines: &[f64],
    creases: &[f64],
    mut at: impl FnMut(f64, f64) -> Point3,
    across: &[f64],
) -> Vec<f64> {
    let places: Vec<Vec<Point3>> = lines
        .iter()
        .map(|&line| across.iter().map(|&k| at(line, k)).collect())
        .collect();
    let width = |i: usize, j: usize| {
        let pairs = places[i].iter().zip(&places[j]);
        pairs.fold(0.0_f64, |width, (&p, &q)| width.max((q - p).length()))
    };
    let last = lines.len() - 1;
    let least = CROWDED * (1..=last).fold(0.0_f64, |most, i| most.max(width(i - 1, i)));
    let mut kept = vec![0];
    for i in 1..last {
        let from = kept[kept.len() - 1];
        if creases.contains(&lines[i]) || (width(from, i) >= least && width(i, last) >= least) {
            kept.push(i);
        }
    }
    kept.push(last);
    kept.into_iter().map(|i| lines[i]).collect()
}

/// What the cells between two lines of a grid ask of the interval: how many
/// want it halved, and the longest of their sides across it, with the place of
/// that along the lines.
#[derive(Clone, Copy, Default)]
struct Asked {
    cells: usize,
    longest: (f64, f64),
}

impl Asked {
    fn read(&mut self, length: f64, at: f64) {
        if length > self.longest.0 {
            self.longest = (length, at);
        }
    }
}

/// The lines with those intervals halved that enough of the `cells` along them ask
/// for. `middle` finds that of an interval, on the line where it is longest.
fn halve(
    lines: &[f64],
    asked: &[Asked],
    cells: usize,
    mut middle: impl FnMut(f64, (f64, f64)) -> f64,
) -> Vec<f64> {
    let mut halved = Vec::with_capacity(lines.len() * 2);
    for (i, &line) in lines.iter().enumerate() {
        halved.push(line);
        if let Some(asked) = asked.get(i)
            && asked.cells * SHARE >= cells
            && asked.cells > 0
        {
            let to = lines[i + 1];
            let part = middle(asked.longest.1, (line, to));
            let place = (to - line).mul_add(part, line);
            if place > line && place < to {
                halved.push(place);
            }
        }
    }
    halved
}

/// Whether a grid of so many intervals each way has no more than `most` points.
/// The counts come from the tolerances and may be any number.
const fn is_within(most: usize, (n_u, n_v): (usize, usize)) -> bool {
    n_u.saturating_add(1).saturating_mul(n_v.saturating_add(1)) <= most
}

/// What the twist of a face asks of its grid.
pub(super) enum Twist {
    /// Nothing.
    Slight,
    /// The grid as it is, but its cells stand off by a tenth of the deflection
    /// or more, on top of what they do for their bending: see [`refine`].
    Close,
    /// More lines, and [`refine`] for what they leave.
    Lines(GridLines),
}

/// Reads the grid of `n_u` by `n_v` even intervals over the parameter box
/// `(u0, u1, v0, v1)`, and halves its intervals until few cells pass a limit.
///
/// It is never brought past [`MOST_POINTS`], and one that starts out past that is
/// not laid out at all: what it leaves is [`Twist::Close`].
pub(super) fn grid_lines(
    surface: &NurbsSurface,
    (u0, u1, v0, v1): (f64, f64, f64, f64),
    (n_u, n_v): (usize, usize),
    deflection: f64,
    angular: f64,
) -> Twist {
    let limits = Limits::new(deflection, angular);
    let (mut reader, mut tips) = (Reader::new(surface), Reader::new(surface));
    let close_to = Limits::new(CLOSE * deflection, angular);
    if !may_twist(&mut reader, (u0, u1, v0, v1), (n_u, n_v), close_to) {
        return Twist::Slight;
    }
    let folds_u = creases(surface.knots_u(), surface.degree_u(), (u0, u1));
    let folds_v = creases(surface.knots_v(), surface.degree_v(), (v0, v1));
    let most = (
        n_u.saturating_add(folds_u.len()),
        n_v.saturating_add(folds_v.len()),
    );
    if !is_within(MOST_POINTS, most) {
        return Twist::Close;
    }
    let mut us = lines((u0, u1), n_u, &folds_u);
    let mut vs = lines((v0, v1), n_v, &folds_v);
    (us, vs) = (
        apart(&us, &folds_u, |u, v| reader.at(u, v).point, &vs),
        apart(&vs, &folds_v, |v, u| reader.at(u, v).point, &us),
    );
    let (mut changed, mut close) = (false, false);
    let least = 0.5_f64.powi(MAX_ROUNDS);
    for _ in 0..MAX_ROUNDS {
        let mut split = (
            vec![Asked::default(); us.len() - 1],
            vec![Asked::default(); vs.len() - 1],
        );
        let mut row = |u: f64| -> Vec<(Place, Place)> {
            let mut from = reader.at(u, vs[0]);
            vs.windows(2)
                .map(|v| {
                    let next = reader.at(u, v[1]);
                    let to = if folds_v.contains(&v[1]) {
                        reader.at(u, before(v[0], v[1]))
                    } else {
                        next
                    };
                    (std::mem::replace(&mut from, next), to)
                })
                .collect()
        };
        let mut from = row(us[0]);
        for (i, u) in us.windows(2).enumerate() {
            let next = row(u[1]);
            let folded = folds_u.contains(&u[1]).then(|| row(before(u[0], u[1])));
            let to = folded.as_ref().unwrap_or(&next);
            let wide = u[1] - u[0] > least * (u1 - u0);
            for (j, ((p00, p01), (p10, p11))) in from.iter().zip(to).enumerate() {
                let high = vs[j + 1] - vs[j] > least * (v1 - v0);
                let long = |p: &Place, q: &Place| (q.point - p.point).length();
                let len_u = long(p00, p10).max(long(p01, p11));
                let len_v = long(p00, p01).max(long(p10, p11));
                let (may_u, may_v) = (wide && len_u > MIN_LENGTH, high && len_v > MIN_LENGTH);
                split.0[i].read(long(p00, p10), vs[j]);
                split.0[i].read(long(p01, p11), vs[j + 1]);
                split.1[j].read(long(p00, p01), u[0]);
                split.1[j].read(long(p10, p11), u[1]);
                // Where a side of the surface collapses onto a point the normal
                // says nothing: it is read a little before that end.
                let (a, b) = ((p00, (u[0], vs[j])), (p10, (u[1], vs[j])));
                let (c, d) = ((p01, (u[0], vs[j + 1])), (p11, (u[1], vs[j + 1])));
                let gone = [a, b, c, d].map(|(_, place)| tips.at_tip(place));
                let mut turns = |i: usize, k: usize, on: fn(&Place) -> [Vec3; 2]| {
                    let ((p, at), (q, to)) = ([a, b, c, d][i], [a, b, c, d][k]);
                    if long(p, q) <= MIN_LENGTH {
                        return false;
                    }
                    let mut read = |i: usize, place: &Place, part: f64| {
                        if gone[i] {
                            let (u, v) = between(at, to, part);
                            tips.at(u, v)
                        } else {
                            *place
                        }
                    };
                    let (p, q) = (read(i, p, 1.0 / 64.0), read(k, q, 63.0 / 64.0));
                    limits.turns(turn_about((&p, on(&p)), (&q, on(&q))))
                };
                let turned = (
                    may_u && (turns(0, 1, Place::on_u) || turns(2, 3, Place::on_u)),
                    may_v && (turns(0, 2, Place::on_v) || turns(1, 3, Place::on_v)),
                );
                let sound = [p00, p10, p01, p11].into_iter().zip(gone);
                let normal = sound
                    .filter(|&(_, gone)| !gone)
                    .find_map(|(p, _)| p.normal());
                let off = warp([p00.point, p10.point, p01.point, p11.point], normal);
                close |= off > close_to.deflection;
                let warped = off > limits.deflection;
                let wider = len_u >= len_v && may_u;
                split.0[i].cells += usize::from(turned.0 || (warped && wider));
                split.1[j].cells += usize::from(turned.1 || (warped && !wider && may_v));
            }
            from = next;
        }
        // Cells along which the points run unevenly, as uneven weights make them,
        // are halved for that alone: what is straight across one in the
        // parameters is not in space.
        for (asked, u) in split.0.iter_mut().zip(us.windows(2)) {
            let (length, v) = asked.longest;
            if length > 0.0 && !reader.is_even((u[0], v), (u[1], v)) {
                asked.cells = vs.len();
            }
        }
        for (asked, v) in split.1.iter_mut().zip(vs.windows(2)) {
            let (length, u) = asked.longest;
            if length > 0.0 && !reader.is_even((u, v[0]), (u, v[1])) {
                asked.cells = us.len();
            }
        }
        // Cells the lines are not halved for are left to the triangles.
        close |= split.0.iter().chain(&split.1).any(|asked| asked.cells > 0);
        let (columns, rows) = (us.len() - 1, vs.len() - 1);
        let more_u = halve(&us, &split.0, rows, |v, (from, to)| {
            reader.middle((from, v), (to, v))
        });
        let more_v = halve(&vs, &split.1, columns, |u, (from, to)| {
            reader.middle((u, from), (u, to))
        });
        let (most_u, most_v) = (more_u.len(), more_v.len());
        if (most_u, most_v) == (us.len(), vs.len()) || !is_within(MOST_POINTS, (most_u, most_v)) {
            break;
        }
        (us, vs) = (more_u, more_v);
        changed = true;
    }
    if changed {
        Twist::Lines(GridLines { us, vs })
    } else if close {
        Twist::Close
    } else {
        Twist::Slight
    }
}

/// Whether a sheared chart's grid, whose cells have these `sides`, leaves some
/// twist to [`refine`]. Its lines are counted for how they bend alone.
pub(super) fn twists_on_chart(
    surface: &NurbsSurface,
    bounds: (f64, f64, f64, f64),
    &[(du, _), (_, dv)]: &[(f64, f64); 2],
    (deflection, angular): (f64, f64),
) -> bool {
    let (u0, u1, v0, v1) = bounds;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let count = |span: f64, step: f64| ((span / step).round() as usize).max(1);
    may_twist(
        &mut Reader::new(surface),
        bounds,
        (count(u1 - u0, du), count(v1 - v0, dv)),
        Limits::new(CLOSE * deflection, angular),
    )
}

/// Halve the chords of the shared edges of twisted NURBS faces until none
/// passes a limit on them, in place: neither the turn of the face about the
/// chord nor the warp of the cell between it and the first line of the face's
/// grid. How far the chord strays for its own bending is not read here: that is
/// the count of the edge itself, on this face as on any other. Returns the
/// number of samples inserted.
///
/// A face on the other side of such an edge takes the same samples, as it
/// does those of any other.
///
/// # Errors
///
/// Returns an error if a topology lookup fails.
pub(in crate::tessellate) fn refine_twisted_edges(
    topo: &Topology,
    faces: &[FaceId],
    edge_points: &mut SampleChains,
    edge_params: &mut SampleParams,
    deflection: f64,
    angular: f64,
) -> Result<usize, crate::OperationsError> {
    let limits = Limits::new(deflection, angular);
    let mut inserted = 0;
    for &face_id in faces {
        let face = topo.face(face_id)?;
        let FaceSurface::Nurbs(surface) = face.surface() else {
            continue;
        };
        if !may_ask(surface, deflection, angular) {
            continue;
        }
        let Some(frame) = NurbsFrame::new(surface) else {
            continue;
        };
        let FaceSurface::Nurbs(relative) = frame.surface() else {
            continue;
        };
        let corner = (relative.domain_u().0, relative.domain_v().0);
        // Every edge once, with the chart place of each of its samples.
        let mut seen: DetHashSet<usize> = DetHashSet::default();
        let mut sides: Vec<(EdgeId, Vec<(f64, f64)>)> = Vec::new();
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oriented in topo.wire(wire)?.edges() {
                let edge = oriented.edge();
                if !seen.insert(edge.index()) {
                    continue;
                }
                let Some(points) = edge_points.get(&edge.index()) else {
                    continue;
                };
                let pcurve = topo.pcurve_oriented(edge, face_id, oriented.is_forward());
                let mut places: Vec<Option<(f64, f64)>> = points
                    .iter()
                    .map(|&point| {
                        let near =
                            pcurve.and_then(|p| pcurve_uv(p, point, face.surface(), Some(&frame)));
                        place_on(&frame, relative, point, near)
                    })
                    .collect();
                // Where the surface folds a search from afar may end nowhere, or
                // at another sheet: one from the sample beside it does not.
                let off = |at: usize, place: Option<(f64, f64)>| {
                    place.map_or(f64::INFINITY, |place| frame.residual(points[at], place))
                };
                let count = places.len();
                for (at, beside) in (1..count)
                    .map(|at| (at, at - 1))
                    .chain((1..count).rev().map(|at| (at - 1, at)))
                {
                    if off(at, places[at]) > PLACE_TOLERANCE {
                        let other = places[beside]
                            .and_then(|near| place_on(&frame, relative, points[at], Some(near)));
                        if off(at, other) < off(at, places[at]) {
                            places[at] = other;
                        }
                    }
                }
                // A place at a corner stands for one that was not found yet.
                let mut places: Vec<(f64, f64)> = places
                    .into_iter()
                    .map(|place| place.unwrap_or(corner))
                    .collect();
                rechart(&frame, points, &mut places, PLACE_TOLERANCE);
                if (points.iter().zip(&places))
                    .all(|(&point, &place)| frame.residual(point, place) <= deflection)
                {
                    sides.push((edge, places));
                }
            }
        }
        let closed = (relative.is_periodic_u(), relative.is_periodic_v());
        let mut bounds = whole_domain(relative);
        let trimmed = sides.iter().flat_map(|(_, places)| places).fold(
            (
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ),
            |b, &(u, v)| (b.0.min(u), b.1.max(u), b.2.min(v), b.3.max(v)),
        );
        if !closed.0 {
            (bounds.0, bounds.1) = (trimmed.0, trimmed.1);
        }
        if !closed.1 {
            (bounds.2, bounds.3) = (trimmed.2, trimmed.3);
        }
        if !(bounds.1 > bounds.0 && bounds.3 > bounds.2) {
            continue;
        }
        // A face past the work limit is refused, and its edges stay as they are.
        let Some(cells) = Cells::of(frame.surface(), relative, bounds, (deflection, angular))
        else {
            continue;
        };
        let mut reader = Reader::new(relative);
        for (edge, mut places) in sides {
            let whole: f64 = edge_points.get(&edge.index()).map_or(0.0, |points| {
                points.windows(2).map(|c| (c[1] - c[0]).length()).sum()
            });
            let least = MIN_LENGTH.max(MIN_PART * whole);
            for _ in 0..MAX_ROUNDS {
                let Some(points) = edge_points.get(&edge.index()) else {
                    break;
                };
                let long: Vec<usize> = places
                    .windows(2)
                    .zip(points.windows(2))
                    .enumerate()
                    .filter(|(_, (ends, chord))| {
                        let length = (chord[1] - chord[0]).length();
                        length > least
                            && chord_twists(
                                &mut reader,
                                &cells,
                                (ends[0], ends[1], length),
                                bounds,
                                limits,
                            )
                            && has_room(&mut reader, (ends[0], ends[1]), bounds)
                    })
                    .map(|(at, _)| at)
                    .collect();
                if points.len() + long.len() > MOST_SAMPLES {
                    break;
                }
                let old = points.clone();
                let count = bisect_chords(topo, edge.index(), &long, edge_points, edge_params)?;
                if count == 0 {
                    break;
                }
                inserted += count;
                let Some(points) = edge_points.get(&edge.index()) else {
                    break;
                };
                let Some(next) = places_after(&frame, relative, &old, &places, points) else {
                    break;
                };
                places = next;
            }
        }
    }
    Ok(inserted)
}

/// The place of a boundary sample, from the one its pcurve gives. That is
/// found by a short search along the curve, too coarse on a long one for the
/// chords here and on the wrong turn of a coil, so it only seeds the
/// projection, and says which side of a seam the sample is on.
fn place_on(
    frame: &NurbsFrame,
    surface: &NurbsSurface,
    point: Point3,
    near: Option<(f64, f64)>,
) -> Option<(f64, f64)> {
    let seeded = near.and_then(|near| frame.project_seeded(point, near));
    let (u, v) = match seeded {
        Some((place, off)) if off <= PLACE_TOLERANCE => place,
        _ => {
            let spans = frame.project_spans(point);
            let found = seeded.into_iter().chain(spans);
            found.min_by(|a, b| a.1.total_cmp(&b.1))?.0
        }
    };
    let Some(near) = near else {
        return Some((u, v));
    };
    let side = |at: f64, near: f64, (lo, hi): (f64, f64), closed: bool| {
        if closed && (at - near).abs() > 0.5 * (hi - lo) {
            near
        } else {
            at
        }
    };
    Some((
        side(u, near.0, surface.domain_u(), surface.is_periodic_u()),
        side(v, near.1, surface.domain_v(), surface.is_periodic_v()),
    ))
}

/// Places all over a surface, even by length. Uneven weights crowd most of a
/// surface into a sliver of its parameters, where seeds even in those have none
/// and a projection ends on another sheet.
pub(super) struct Seeds {
    /// In rows of equal length, each the places along one line.
    rows: Vec<Vec<((f64, f64), Point3)>>,
}

impl Seeds {
    pub(super) fn of(surface: &NurbsSurface) -> Self {
        let mut reader = Reader::new(surface);
        let (u0, u1, v0, v1) = whole_domain(surface);
        let (mut us, mut vs) = (vec![u0, u1], vec![v0, v1]);
        let between = [(u0, u1), (v0, v1)].map(|(lo, hi)| f64::midpoint(lo, hi));
        for _ in 0..SEED_ROUNDS {
            us = halved(&us, |a, b| reader.middle((a, between[1]), (b, between[1])));
            vs = halved(&vs, |a, b| reader.middle((between[0], a), (between[0], b)));
        }
        let rows = us.iter().map(|&u| {
            vs.iter()
                .map(|&v| ((u, v), surface.evaluate(u, v)))
                .collect()
        });
        Self {
            rows: rows.collect(),
        }
    }

    /// The place of a boundary sample, from the seeds that are nearer to it than
    /// those around them, and how far off the surface it stands.
    fn place(&self, frame: &NurbsFrame, point: Point3) -> Option<((f64, f64), f64)> {
        let at = self_relative(point, frame.anchor);
        let far = |i: usize, j: usize| (self.rows[i][j].1 - at).length();
        let mut nearest = Vec::new();
        for i in 0..self.rows.len() {
            for j in 0..self.rows[i].len() {
                let own = far(i, j);
                let around = (i.saturating_sub(1)..(i + 2).min(self.rows.len())).all(|k| {
                    (j.saturating_sub(1)..(j + 2).min(self.rows[k].len())).all(|l| own <= far(k, l))
                });
                if around {
                    nearest.push((own, self.rows[i][j].0));
                }
            }
        }
        nearest.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
        nearest
            .into_iter()
            .take(SEEDS_TRIED)
            .filter_map(|(_, seed)| frame.project_seeded(point, seed))
            .min_by(|a, b| a.1.total_cmp(&b.1))
    }
}

/// Lines with one more in each interval between them, at a part of the way.
fn halved(lines: &[f64], mut middle: impl FnMut(f64, f64) -> f64) -> Vec<f64> {
    let mut next = vec![lines[0]];
    for ends in lines.windows(2) {
        let part = middle(ends[0], ends[1]);
        next.extend([(ends[1] - ends[0]).mul_add(part, ends[0]), ends[1]]);
    }
    next
}

/// Looks for the places of boundary samples again that stand more than `limit`
/// off the surface at those they have.
pub(super) fn rechart(
    frame: &NurbsFrame,
    points: &[Point3],
    places: &mut [(f64, f64)],
    limit: f64,
) {
    let FaceSurface::Nurbs(surface) = frame.surface() else {
        return;
    };
    let mut seeds = None;
    for (&point, place) in points.iter().zip(places) {
        let off = frame.residual(point, *place);
        if off > limit
            && let Some((found, less)) = seeds
                .get_or_insert_with(|| Seeds::of(surface))
                .place(frame, point)
            && less < off
        {
            *place = found;
        }
    }
}

/// The chart places of a chain once some of its chords are halved, those between
/// looked for from the middle of their chord.
fn places_after(
    frame: &NurbsFrame,
    surface: &NurbsSurface,
    old: &[Point3],
    places: &[(f64, f64)],
    points: &[Point3],
) -> Option<Vec<(f64, f64)>> {
    let mut next = Vec::with_capacity(points.len());
    let mut kept = 0;
    for &point in points {
        if old.get(kept) == Some(&point) {
            next.push(places[kept]);
            kept += 1;
            continue;
        }
        let (a, b) = (places.get(kept.checked_sub(1)?)?, places.get(kept)?);
        let middle = (f64::midpoint(a.0, b.0), f64::midpoint(a.1, b.1));
        next.push(place_on(frame, surface, point, Some(middle))?);
    }
    Some(next)
}

/// The size of a grid's cell at any place of its box.
enum Cells {
    Even(f64, f64),
    /// Of a sheared chart, as steps in the parameters.
    Sheared([(f64, f64); 2]),
    Lines(GridLines),
}

impl Cells {
    /// The cells of the grid the face's interior will take, unless that is past
    /// [`MAX_INTERIOR_GRID_POINTS`].
    #[allow(clippy::cast_precision_loss)]
    fn of(
        surface: &FaceSurface,
        nurbs: &NurbsSurface,
        bounds: (f64, f64, f64, f64),
        (deflection, angular): (f64, f64),
    ) -> Option<Self> {
        let (u0, u1, v0, v1) = bounds;
        if let Some(chart) = ShearedChart::detect(nurbs, bounds) {
            let corners = [(u0, v0), (u1, v0), (u0, v1), (u1, v1)];
            let grid = chart.grid(nurbs, &corners, bounds, deflection, angular);
            return is_within(MAX_INTERIOR_GRID_POINTS, (grid.n_s, grid.n_v))
                .then(|| Self::Sheared(chart.cell(&grid)));
        }
        let (n_u, n_v) = interior_grid_resolution(surface, u1 - u0, v1 - v0, deflection, angular);
        if !is_within(MAX_INTERIOR_GRID_POINTS, (n_u, n_v)) {
            return None;
        }
        Some(
            match grid_lines(nurbs, bounds, (n_u, n_v), deflection, angular) {
                Twist::Lines(lines) => Self::Lines(lines),
                Twist::Close | Twist::Slight => {
                    Self::Even((u1 - u0) / n_u as f64, (v1 - v0) / n_v as f64)
                }
            },
        )
    }

    /// The sides of the cell at a place, as steps in the parameters.
    fn at(&self, (u, v): (f64, f64)) -> [(f64, f64); 2] {
        let width = |lines: &[f64], t: f64| {
            let next = lines.partition_point(|&line| line <= t);
            let next = next.clamp(1, lines.len() - 1);
            lines[next] - lines[next - 1]
        };
        match self {
            Self::Even(du, dv) => [(*du, 0.0), (0.0, *dv)],
            Self::Sheared(sides) => *sides,
            Self::Lines(grid) => [(width(&grid.us, u), 0.0), (0.0, width(&grid.vs, v))],
        }
    }
}

/// Whether a sample halfway along a boundary chord is clear of both its ends in
/// the parameters. Very uneven weights crowd nearly all of an edge into a sliver
/// of them, where the chart does not tell samples apart.
fn has_room(
    reader: &mut Reader<'_>,
    (from, to): ((f64, f64), (f64, f64)),
    (u0, u1, v0, v1): (f64, f64, f64, f64),
) -> bool {
    let part = reader.middle(from, to);
    let step = ((to.0 - from.0) / (u1 - u0))
        .abs()
        .max(((to.1 - from.1) / (v1 - v0)).abs());
    step * part.min(1.0 - part) > 0.5 * MIN_PART
}

/// Whether the face passes a limit on the boundary chord between two places,
/// `length` long.
fn chord_twists(
    reader: &mut Reader<'_>,
    cells: &Cells,
    (from, to, length): ((f64, f64), (f64, f64), f64),
    (u0, u1, v0, v1): (f64, f64, f64, f64),
    limits: Limits,
) -> bool {
    // Where a parameter line has collapsed onto the chord's end (a pole, the tip
    // of a blend), its parameter there says nothing: the other end's is taken.
    let (gone_from, gone_to) = (reader.lost(from), reader.lost(to));
    let (from, to) = (
        (
            if gone_from.0 { to.0 } else { from.0 },
            if gone_from.1 { to.1 } else { from.1 },
        ),
        (
            if gone_to.0 { from.0 } else { to.0 },
            if gone_to.1 { from.1 } else { to.1 },
        ),
    );
    let (du, dv) = (to.0 - from.0, to.1 - from.1);
    let across =
        |step: f64, (lo, hi): (f64, f64), closed: bool| closed && step.abs() > 0.5 * (hi - lo);
    // A chord across the seam has no straight image to read.
    if across(du, (u0, u1), reader.surface.is_periodic_u())
        || across(dv, (v0, v1), reader.surface.is_periodic_v())
    {
        return false;
    }
    let (a, b) = (reader.at(from.0, from.1), reader.at(to.0, to.1));
    // Nor has one with an end that was placed elsewhere on the face.
    if (b.point - a.point).length() > 2.0 * length {
        return false;
    }
    let along = |place: &Place| place.du * du + place.dv * dv;
    let middle = between(from, to, 0.5);
    let under = reader.at(middle.0, middle.1);
    // The cell on the chord, as deep as the grid's: along whichever of its sides
    // leads more squarely away from it, as far as the box goes the longer way.
    let [wide, high] = cells.at(middle);
    let square = |side: (f64, f64)| {
        (a.du * side.0 + a.dv * side.1)
            .normalize()
            .map_or(0.0, |side| side.cross(along(&a)).length())
    };
    let side = if square(wide) >= square(high) {
        wide
    } else {
        high
    };
    // Read a little before a collapsed end: the normal is lost on it.
    let mut inside = |gone: (bool, bool), place: Place, part: f64| {
        if gone.0 || gone.1 {
            let (u, v) = between(from, to, part);
            reader.at(u, v)
        } else {
            place
        }
    };
    let (first, last) = (
        inside(gone_from, a, 1.0 / 64.0),
        inside(gone_to, b, 63.0 / 64.0),
    );
    let on = |place: &Place| [along(place), place.du * side.0 + place.dv * side.1];
    // The surface may turn over and back between the two ends.
    let between = [0.25, 0.5, 0.75].map(|part| {
        let (u, v) = between(from, to, part);
        reader.at(u, v)
    });
    let places: Vec<&Place> = between.iter().chain([&last]).collect();
    if places
        .iter()
        .any(|place| limits.turns(turn_about((&first, on(&first)), (place, on(place)))))
    {
        return true;
    }
    // A chord along which the points run unevenly is no place to put a triangle
    // straight in the parameters.
    if !reader.is_even(from, to) {
        return true;
    }
    let room = |sign: f64| {
        let part = |step: f64, at: f64, (lo, hi): (f64, f64)| {
            if step > 0.0 {
                (hi - at) / step
            } else if step < 0.0 {
                (lo - at) / step
            } else {
                1.0
            }
        };
        [from, to].iter().fold(1.0_f64, |room, at| {
            room.min(part(sign * side.0, at.0, (u0, u1)))
                .min(part(sign * side.1, at.1, (v0, v1)))
        })
    };
    let (ahead, behind) = (room(1.0), room(-1.0));
    let part = if ahead >= behind { ahead } else { -behind };
    let step = (part * side.0, part * side.1);
    let (c, d) = (
        reader.at(from.0 + step.0, from.1 + step.1),
        reader.at(to.0 + step.0, to.1 + step.1),
    );
    warp([a.point, b.point, c.point, d.point], under.normal()) > limits.deflection
}

/// A triangulation of a face over its parameters.
pub(in crate::tessellate) struct Facets {
    /// The parameters of each vertex, and its point in the frame of the surface:
    /// on the boundary that of the shared sample.
    pub(in crate::tessellate) uvs: Vec<(f64, f64)>,
    pub(super) points: Vec<Point3>,
    /// The triangles, counter-clockwise in the parameters.
    pub(in crate::tessellate) triangles: Vec<[usize; 3]>,
    /// Whether the outline may be split too: nothing else has its vertices.
    pub(super) alone: bool,
}

impl Facets {
    /// Back to the triangles there were on the first `count` vertices.
    fn go_back(&mut self, triangles: Vec<[usize; 3]>, count: usize) {
        self.triangles = triangles;
        self.uvs.truncate(count);
        self.points.truncate(count);
    }
}

/// What the surface does along one side of a triangle.
#[derive(Clone, Copy)]
struct Side {
    length: f64,
    /// Its length as the limits count it: how many times over the surface turns
    /// along it, and strays from it, by what they allow.
    span: f64,
    /// What the limits count a step for about its middle: see
    /// [`Refined::strays`].
    strays: [f64; 3],
}

/// How a triangle stands to the surface.
struct Read {
    /// The most of what it stands off and of what it tilts, in parts of the
    /// limits: past one it passes them.
    past: f64,
    /// How far it tilts, zero where it is too flat to have a direction.
    tilt: f64,
    /// How wide it is across its longest side.
    height: f64,
}

/// Splits triangles until none passes a limit: none stands farther off the
/// surface than the deflection, and none tilts farther off it than twice the
/// angular limit, or than [`FACING`] where that is less.
///
/// A side is measured by its [`Side::span`], and a triangle past a limit is
/// split across its longest one, once that is the longest of the triangle beyond
/// it too: until then the one beyond is split first. So parts keep their shape,
/// as the limits measure it. Across a fold triangles get narrow, and along it
/// they stay long. A triangle that is flat in that measure has no use for a new
/// vertex on its long side, and the two on that side take their other diagonal.
///
/// Either way the parameters stay covered once, and the outline is left as it
/// is.
///
/// `admit` is asked for each new vertex, and may refuse a place that another
/// vertex has. The face gets no more than [`MOST_POINTS`], in no more than [`STEPS`]
/// for each triangle there was; past that the triangles stay as they are then, and
/// one that has as many points already is not looked at. Where one of them tilts more
/// than any did at first, and faces against the surface or is farther past the
/// limits, they stay as they were at first. Returns how far the worst one tilts, or
/// zero where none was looked at.
pub(super) fn refine(
    surface: &NurbsSurface,
    facets: &mut Facets,
    (deflection, angular): (f64, f64),
    mut admit: impl FnMut((f64, f64)) -> bool,
) -> f64 {
    if facets.uvs.len() >= MOST_POINTS {
        return 0.0;
    }
    let limits = Limits::new(deflection, angular);
    let mut mesh = Refined {
        reader: Reader::new(surface),
        limits,
        normals: Vec::new(),
        spans: DetHashMap::default(),
        sides: Sides::of(&facets.triangles),
        outline: DetHashSet::default(),
        given_up: DetHashMap::default(),
        any_side: false,
        facets,
    };
    if !mesh.facets.alone {
        for (&(a, b), on) in &mesh.sides.0 {
            if on[1].is_none() {
                mesh.outline.extend([a, b]);
            }
        }
    }
    let start = mesh.facets.triangles.clone();
    let (known, (tilt, past)) = (mesh.facets.uvs.len(), mesh.worst());
    let mut steps = MOST_STEPS.min(STEPS * start.len().max(LEAST_COUNT));
    mesh.split_until_within(&mut steps, &mut admit);
    let (mut now, mut still) = mesh.worst();
    // What is left may be a triangle whose longest side is too short to split. Its
    // other sides leave slivers too, and are split only where the worst one is
    // better for it.
    if still > 1.0 {
        let (before, count) = (mesh.facets.triangles.clone(), mesh.facets.uvs.len());
        mesh.any_side = true;
        mesh.split_until_within(&mut steps, &mut admit);
        let (tilt, past) = mesh.worst();
        if tilt <= now && past < still {
            (now, still) = (tilt, past);
        } else {
            mesh.facets.go_back(before, count);
        }
    }
    if now > tilt && (now > FRAC_PI_2 || still > past) {
        mesh.facets.go_back(start, known);
        return tilt;
    }
    now
}

/// Triangles on their way through [`refine`], and what is known of them.
struct Refined<'a, 'b> {
    reader: Reader<'a>,
    limits: Limits,
    facets: &'b mut Facets,
    /// The normal at each vertex, `None` at a tip.
    normals: Vec<Option<Vec3>>,
    spans: DetHashMap<(usize, usize), Side>,
    sides: Sides,
    /// The vertices of the outline, where that is not to be split.
    outline: DetHashSet<usize>,
    /// How many times a side was given up for the other diagonal.
    given_up: DetHashMap<(usize, usize), u8>,
    /// Whether another side past a limit may be split where the longest cannot.
    any_side: bool,
}

impl Refined<'_, '_> {
    /// The most any triangle tilts, and the most any with a direction is past the
    /// limits.
    fn worst(&mut self) -> (f64, f64) {
        (0..self.facets.triangles.len())
            .map(|t| self.read(self.facets.triangles[t]))
            .filter(|read| read.height > FLAT)
            .fold((0.0, 0.0), |(tilt, past), read| {
                (read.tilt.max(tilt), read.past.max(past))
            })
    }

    /// Improves the triangles past a limit until there are none, none can be, or
    /// the `steps` or the points run out.
    fn split_until_within(
        &mut self,
        steps: &mut usize,
        admit: &mut impl FnMut((f64, f64)) -> bool,
    ) {
        let count = self.facets.triangles.len();
        let mut waiting: VecDeque<usize> = (0..count).collect();
        let mut is_waiting = vec![true; count];
        while let Some(t) = waiting.pop_front() {
            is_waiting[t] = false;
            if *steps == 0 || self.facets.uvs.len() >= MOST_POINTS {
                break;
            }
            *steps -= 1;
            if self.read(self.facets.triangles[t]).past <= 1.0 {
                continue;
            }
            let old = is_waiting.len();
            let Some(pair) = self.improve(t, admit) else {
                continue;
            };
            is_waiting.resize(self.facets.triangles.len(), false);
            for on in [t, pair[0], pair[1]]
                .into_iter()
                .chain(old..is_waiting.len())
            {
                if !std::mem::replace(&mut is_waiting[on], true) {
                    waiting.push_back(on);
                }
            }
        }
    }

    /// One step to bring a triangle within the limits, and the two it changes.
    fn improve(
        &mut self,
        t: usize,
        admit: &mut impl FnMut((f64, f64)) -> bool,
    ) -> Option<[usize; 2]> {
        let mut better: Option<(f64, [usize; 2], [[usize; 3]; 2])> = None;
        for ends in ends_of(self.facets.triangles[t]) {
            if let Some(pair) = self.sides.pair(ends)
                && let Some(new) = self.other_diagonal(ends, pair, 1)
                && let Some(gain) = self.gain(pair, new)
                && better.is_none_or(|(most, ..)| gain > most)
            {
                better = Some((gain, pair, new));
            }
        }
        if let Some((_, pair, new)) = better {
            self.swap(pair, new);
            return Some(pair);
        }
        // Samples of a straight side are in line but for rounding, and a triangle
        // of three of them hides the one between from the triangle beyond.
        for ends in ends_of(self.facets.triangles[t]) {
            if let Some(pair) = self.sides.pair(ends)
                && pair.iter().any(|&on| on != t && self.is_needle(on, ends))
                && self.give_up(ends, pair, 8)
            {
                return Some(pair);
            }
        }
        // No part of a triangle without height has any.
        if self.read(self.facets.triangles[t]).height <= FLAT {
            return ends_of(self.facets.triangles[t])
                .into_iter()
                .find_map(|ends| {
                    let pair = self.sides.pair(ends)?;
                    self.give_up(ends, pair, 4).then_some(pair)
                });
        }
        let own = self.longest(t)?;
        let (mut ends, mut pair) = self.beyond(t, own);
        // Whatever the two tilt by: all of a fan on a curved outline may tilt
        // alike.
        let flat = self.is_flat(ends, pair);
        if flat && self.give_up(ends, pair, 1) {
            return Some(pair);
        }
        // Nor has a flat one between chords of the outline a use for a vertex,
        // unless it is for the distance alone.
        let leans = self.read(self.facets.triangles[t]).tilt > LEANING;
        let ear = flat && leans && pair.iter().any(|&t| self.is_ear(t));
        // The longest side near it may be one that cannot be split. Then its own
        // longest is, or else another of its own that is past a limit.
        if ear || !self.may_split(ends, pair) {
            let beyond = ear.then_some(ends);
            ends = self.longest_of(t, |this, side| {
                Some(side) != beyond
                    && (side == own || (this.any_side && this.side(side).span > 1.0))
                    && this.may_split(side, [t, t])
            })?;
            pair = self.sides.pair(ends).unwrap_or([t, t]);
        }
        // Where the middle is taken, a corner across from it has it.
        (self.split(ends, pair, admit) || self.give_up(ends, pair, 4)).then_some(pair)
    }

    /// The normal at a vertex, unless a side of the surface has collapsed there.
    fn normal(&mut self, vertex: usize) -> Option<Vec3> {
        while self.normals.len() <= vertex {
            let at = self.facets.uvs[self.normals.len()];
            let tip = self.reader.at_tip(at);
            let normal = self.reader.at(at.0, at.1).normal();
            self.normals.push(normal.filter(|_| !tip));
        }
        self.normals[vertex]
    }

    fn side(&mut self, ends: (usize, usize)) -> Side {
        if let Some(&side) = self.spans.get(&ends) {
            return side;
        }
        let (from, to) = (self.facets.uvs[ends.0], self.facets.uvs[ends.1]);
        let length = (self.facets.points[ends.1] - self.facets.points[ends.0]).length();
        let mut turn = 0.0;
        let mut before = self.normal(ends.0);
        let end = self.normal(ends.1);
        for part in [0.25, 0.5, 0.75] {
            let (u, v) = between(from, to, part);
            let place = self.reader.at(u, v);
            let next = place.normal();
            if let (Some(before), Some(next)) = (before, next) {
                turn += angle(before, next);
            }
            before = next.or(before);
        }
        if let (Some(before), Some(end)) = (before, end) {
            turn += angle(before, end);
        }
        let strays = self.strays(between(from, to, 0.5));
        let span = (turn / self.limits.tilt()).hypot(measured(strays, from, to));
        let side = Side {
            length,
            span,
            strays,
        };
        self.spans.insert(ends, side);
        side
    }

    /// How far the surface strays from a chord at a place, as the limits count it:
    /// the coefficients of its square in the step the chord makes, `du^2`,
    /// `2 du dv` and `dv^2`.
    ///
    /// Over a length `l` it strays by `k l^2 / 8`, `k` its curvature that way. A
    /// triangle stands off by that, and where it is as narrow as the surface's
    /// greatest curvature `most` has it, `tilt / most`, it tilts by `most` times
    /// as much. Each way counts for how it curves and not for its sign: along a
    /// ruling of a surface that twists, `k` is zero and a triangle is not flat.
    fn strays(&mut self, (u, v): (f64, f64)) -> [f64; 3] {
        let place = self.reader.at(u, v);
        // The surface may do nothing along a side. A longer one is still longer.
        let least = (1e-3 / self.reader.reach).powi(2);
        let plain = [
            place.du.dot(place.du),
            place.du.dot(place.dv),
            place.dv.dot(place.dv),
        ]
        .map(|by| least * by);
        let (Some(normal), Ok(e0)) = (place.normal(), place.du.normalize()) else {
            return plain;
        };
        let e1 = normal.cross(e0);
        let (step_u, step_v) = self.reader.steps;
        let mut turning = |du: f64, dv: f64| {
            let (a, b) = (
                self.reader.at(u - du, v - dv),
                self.reader.at(u + du, v + dv),
            );
            match (a.normal(), b.normal()) {
                (Some(a), Some(b)) => (b - a) * (0.5 / (du + dv)),
                _ => Vec3::new(0.0, 0.0, 0.0),
            }
        };
        let (n_u, n_v) = (turning(step_u, 0.0), turning(0.0, step_v));
        // The turn of the normal per length along each axis of the plane: a
        // symmetric matrix, its sign of no account.
        let (length_u, along, across) = (place.du.dot(e0), place.dv.dot(e0), place.dv.dot(e1));
        let n_0 = n_u * (1.0 / length_u);
        let n_1 = (n_v - n_0 * along) * (1.0 / across);
        let (a, b, d) = (
            n_0.dot(e0),
            f64::midpoint(n_0.dot(e1), n_1.dot(e0)),
            n_1.dot(e1),
        );
        let det = a.mul_add(d, -(b * b)).abs();
        let sum = (a * a + 2.0 * b * b + d * d + 2.0 * det).sqrt();
        if !(sum > 0.0 && sum.is_finite()) {
            return plain;
        }
        let most = f64::midpoint(sum, sum.mul_add(sum, -4.0 * det).max(0.0).sqrt());
        let tilt = self.limits.tilt();
        let by = (most / (tilt * tilt) + 1.0 / self.limits.deflection) / (8.0 * sum);
        // The matrix with both its curvatures made positive, times `sum`.
        let (xx, xy, yy) = (a * a + b * b + det, b * (a + d), b * b + d * d + det);
        [
            by.mul_add(length_u * length_u * xx, plain[0]),
            by.mul_add(length_u * (along * xx + across * xy), plain[1]),
            by.mul_add(
                along * along * xx + 2.0 * along * across * xy + across * across * yy,
                plain[2],
            ),
        ]
    }

    /// The longest side of a triangle that is not on the outline.
    fn longest(&mut self, t: usize) -> Option<(usize, usize)> {
        self.longest_of(t, |_, _| true)
    }

    /// The same of those sides that `may` be it.
    fn longest_of(
        &mut self,
        t: usize,
        may: impl Fn(&mut Self, (usize, usize)) -> bool,
    ) -> Option<(usize, usize)> {
        let mut longest = None;
        for ends in ends_of(self.facets.triangles[t]) {
            if (self.facets.alone || self.sides.pair(ends).is_some()) && may(self, ends) {
                let span = self.side(ends).span;
                if longest.is_none_or(|(most, _)| span > most) {
                    longest = Some((span, ends));
                }
            }
        }
        longest.map(|(_, ends)| ends)
    }

    /// Whether a side is long enough to split, with the triangles on it. Beside a
    /// chord of the outline a triangle stays about as deep as that is long:
    /// flatter, it would tilt by what the chord strays.
    fn may_split(&mut self, ends: (usize, usize), pair: [usize; 2]) -> bool {
        let base = self
            .outline_length(pair[0])
            .max(self.outline_length(pair[1]));
        self.side(ends).length > MIN_LENGTH.max(0.5 * base)
    }

    /// Whether all corners of a triangle are on the outline.
    fn is_ear(&self, t: usize) -> bool {
        let corners = self.facets.triangles[t];
        corners.iter().all(|corner| self.outline.contains(corner))
    }

    /// The chords of the outline on a triangle that bound how flat it may get. A
    /// straight one does not where the triangle faces well: it only stands off,
    /// and less so the flatter it is.
    fn outline_chords(&mut self, t: usize) -> Vec<(usize, usize)> {
        let corners = self.facets.triangles[t];
        let mut chords = ends_of(corners).to_vec();
        chords.retain(|&ends| !self.facets.alone && self.sides.pair(ends).is_none());
        if !chords.is_empty() && self.read(corners).tilt <= self.limits.tilt() {
            chords.retain(|&ends| !self.is_straight(ends));
        }
        chords
    }

    fn outline_length(&mut self, t: usize) -> f64 {
        let chords = self.outline_chords(t).into_iter();
        chords.fold(0.0, |most, ends| self.side(ends).length.max(most))
    }

    /// Whether the surface is on a side at its middle.
    fn is_straight(&mut self, ends: (usize, usize)) -> bool {
        let [a, b] = [ends.0, ends.1].map(|i| self.facets.uvs[i]);
        let (u, v) = between(a, b, 0.5);
        let from = self.facets.points[ends.0];
        let (chord, at) = (
            self.facets.points[ends.1] - from,
            self.reader.at(u, v).point - from,
        );
        chord.cross(at).length() <= FLAT * chord.length()
    }

    /// From the longest side of a triangle on to that of the one beyond it,
    /// until the side is the longest of both on it. Each is longer than the one
    /// before.
    fn beyond(&mut self, mut t: usize, mut ends: (usize, usize)) -> ((usize, usize), [usize; 2]) {
        loop {
            let Some(pair) = self.sides.pair(ends) else {
                return (ends, [t, t]);
            };
            let other = if pair[0] == t { pair[1] } else { pair[0] };
            match self.longest(other) {
                Some(next) if self.side(next).span > self.side(ends).span => {
                    (t, ends) = (other, next);
                }
                _ => return (ends, pair),
            }
        }
    }

    /// The two triangles on a side, on their other diagonal, where there are such.
    /// One that was given up `most` times does not come back.
    fn other_diagonal(
        &self,
        ends: (usize, usize),
        pair: [usize; 2],
        most: u8,
    ) -> Option<[[usize; 3]; 2]> {
        let [a, b, c] = from_side(self.facets.triangles[pair[0]], ends);
        let [_, _, d] = from_side(self.facets.triangles[pair[1]], ends);
        let new = [[a, d, c], [d, b, c]];
        let upright = |[a, b, c]: [usize; 3]| {
            let at = |i: usize| Point2::new(self.facets.uvs[i].0, self.facets.uvs[i].1);
            orient2d(at(a), at(b), at(c)) > 0.0
        };
        let other = ordered(c, d);
        let free = c != d && !self.sides.0.contains_key(&other);
        let times = self.given_up.get(&other).copied().unwrap_or(0);
        (free && times < most && new.into_iter().all(upright)).then_some(new)
    }

    /// By how much less two triangles pass the limits once they are two others,
    /// where that is clearly less.
    fn gain(&mut self, pair: [usize; 2], new: [[usize; 3]; 2]) -> Option<f64> {
        let [was, now] = [pair.map(|t| self.facets.triangles[t]), new]
            .map(|two| two.map(|corners| self.read(corners).past));
        let (before, after) = (was[0] + was[1], now[0] + now[1]);
        (after < BETTER * before && now[0].max(now[1]) <= was[0].max(was[1]))
            .then_some(before - after)
    }

    /// Whether a triangle has no height over a side.
    fn is_needle(&mut self, t: usize, ends: (usize, usize)) -> bool {
        let corners = self.facets.triangles[t];
        let long = self.side(ends).length;
        self.read(corners).height <= FLAT
            && ends_of(corners)
                .into_iter()
                .all(|other| self.side(other).length <= long)
    }

    /// Gives up a side for the other diagonal, where there is one.
    fn give_up(&mut self, ends: (usize, usize), pair: [usize; 2], times: u8) -> bool {
        let Some(new) = self.other_diagonal(ends, pair, times) else {
            return false;
        };
        *self.given_up.entry(ends).or_default() += 1;
        self.swap(pair, new);
        true
    }

    /// Whether a side is so long beside how far the two across it stand from it
    /// that a new vertex on it would be next to one of them.
    fn is_flat(&mut self, ends: (usize, usize), pair: [usize; 2]) -> bool {
        pair.into_iter().any(|t| {
            let [_, _, apex] = from_side(self.facets.triangles[t], ends);
            self.is_beside(self.facets.uvs[apex], ends)
        })
    }

    /// Whether a place is next to a side, beside how long that is. Read in the
    /// parameters, where triangles can trade it for the other diagonal.
    fn is_beside(&mut self, place: (f64, f64), ends: (usize, usize)) -> bool {
        let strays = self.side(ends).strays;
        let [a, b] = [ends.0, ends.1].map(|i| self.facets.uvs[i]);
        let long = measured(strays, a, b);
        let (p, q) = (measured(strays, a, place), measured(strays, b, place));
        // How far along it the foot of the place is, by the three sides, and
        // from that how high it stands.
        let foot = q.mul_add(-q, long.mul_add(long, p * p)) / (2.0 * long);
        (0.0..=long).contains(&foot) && p.mul_add(p, -(foot * foot)) < (NARROW * long).powi(2)
    }

    /// Whether a place is next to a side, in the parameters and in space.
    fn crowds(&mut self, place: (f64, f64), ends: (usize, usize)) -> bool {
        let (from, to) = (self.facets.points[ends.0], self.facets.points[ends.1]);
        let (chord, at) = (to - from, self.reader.at(place.0, place.1).point - from);
        let length = chord.length();
        chord.cross(at).length() < NARROW * length * length && self.is_beside(place, ends)
    }

    fn swap(&mut self, pair: [usize; 2], new: [[usize; 3]; 2]) {
        for (t, corners) in pair.into_iter().zip(new) {
            for ends in ends_of(self.facets.triangles[t]) {
                self.sides.take(ends, t);
            }
            self.facets.triangles[t] = corners;
        }
        for (t, corners) in pair.into_iter().zip(new) {
            for ends in ends_of(corners) {
                self.sides.add(ends, t);
            }
        }
    }

    /// Splits a side and both triangles on it, unless the new place is refused.
    fn split(
        &mut self,
        ends: (usize, usize),
        pair: [usize; 2],
        admit: &mut impl FnMut((f64, f64)) -> bool,
    ) -> bool {
        let (from, to) = (self.facets.uvs[ends.0], self.facets.uvs[ends.1]);
        let place = between(from, to, self.reader.middle(from, to));
        // Next to a chord of the outline, which stays, others would follow closer
        // and closer to it.
        let crowds = pair.into_iter().any(|t| {
            let mut chords = self.outline_chords(t).into_iter();
            chords.any(|chord| self.crowds(place, chord))
        });
        if place == from || place == to || crowds {
            return false;
        }
        // Nor next to a corner that lies on the side already.
        let point = self.reader.at(place.0, place.1).point;
        let taken = pair.into_iter().any(|t| {
            let [_, _, apex] = from_side(self.facets.triangles[t], ends);
            (self.facets.points[apex] - point).length() < FLAT
        });
        if taken || !admit(place) {
            return false;
        }
        let new = self.facets.uvs.len();
        self.facets.uvs.push(place);
        self.facets.points.push(point);
        for old in pair
            .into_iter()
            .take(if pair[0] == pair[1] { 1 } else { 2 })
        {
            let [a, b, c] = from_side(self.facets.triangles[old], ends);
            let added = self.facets.triangles.len();
            for side in ends_of([a, b, c]) {
                self.sides.take(side, old);
            }
            self.facets.triangles[old] = [a, new, c];
            self.facets.triangles.push([new, b, c]);
            for t in [old, added] {
                for side in ends_of(self.facets.triangles[t]) {
                    self.sides.add(side, t);
                }
            }
        }
        true
    }

    /// Reads one triangle at its corners, at the middles and quarters of its
    /// sides and inside.
    fn read(&mut self, corners: [usize; 3]) -> Read {
        const PARTS: [[f64; 3]; 13] = [
            [1.0 / 3.0; 3],
            [0.5, 0.25, 0.25],
            [0.25, 0.5, 0.25],
            [0.25, 0.25, 0.5],
            [0.5, 0.5, 0.0],
            [0.0, 0.5, 0.5],
            [0.5, 0.0, 0.5],
            [0.75, 0.25, 0.0],
            [0.25, 0.75, 0.0],
            [0.0, 0.75, 0.25],
            [0.0, 0.25, 0.75],
            [0.25, 0.0, 0.75],
            [0.75, 0.0, 0.25],
        ];
        let uvs = corners.map(|i| self.facets.uvs[i]);
        let points = corners.map(|i| self.facets.points[i]);
        let area = (points[1] - points[0]).cross(points[2] - points[0]);
        let longest = ends_of(corners)
            .map(|ends| self.side(ends).length)
            .into_iter()
            .fold(0.0, f64::max);
        let height = area.length() / longest;
        let Some(normal) = area.normalize().ok().filter(|_| height > FLAT) else {
            // Flatter than the mesh tells points apart, it has no direction.
            return Read {
                past: 1e6,
                tilt: 0.0,
                height: 0.0,
            };
        };
        let (mut off, mut tilt) = (0.0_f64, 0.0_f64);
        for corner in corners {
            tilt = tilt.max(self.normal(corner).map_or(0.0, |n| angle(n, normal)));
        }
        for parts in PARTS {
            let mut uv = (0.0, 0.0);
            for (part, at) in parts.into_iter().zip(uvs) {
                uv = (part.mul_add(at.0, uv.0), part.mul_add(at.1, uv.1));
            }
            let place = self.reader.at(uv.0, uv.1);
            // From its plane: the place below may be off to the side, where the
            // points run unevenly.
            off = off.max((place.point - points[0]).dot(normal).abs());
            if let Some(n) = place.normal() {
                tilt = tilt.max(angle(n, normal));
            }
        }
        // Beside a fold two sheets of the surface lie closer to each other than
        // the deflection. A triangle that leans and stands off by a fair part of
        // its own width is nearer to the other one.
        let deflection = if tilt > LEANING {
            (self.limits.deflection * tilt.cos()).min(height / 4.0)
        } else {
            self.limits.deflection
        };
        Read {
            past: (off / deflection).max(tilt / self.limits.tilt()),
            tilt,
            height,
        }
    }
}

/// The length of the step from one place to another by these coefficients.
fn measured([uu, uv, vv]: [f64; 3], from: (f64, f64), to: (f64, f64)) -> f64 {
    let (du, dv) = (to.0 - from.0, to.1 - from.1);
    (uu * du * du + 2.0 * uv * du * dv + vv * dv * dv)
        .max(0.0)
        .sqrt()
}

fn ends_of([a, b, c]: [usize; 3]) -> [(usize, usize); 3] {
    [ordered(a, b), ordered(b, c), ordered(c, a)]
}

/// The triangles on each side of a triangulation: two, or one on its outline.
struct Sides(DetHashMap<(usize, usize), [Option<usize>; 2]>);

impl Sides {
    fn of(triangles: &[[usize; 3]]) -> Self {
        let mut sides = Self(DetHashMap::default());
        for (t, &corners) in triangles.iter().enumerate() {
            for i in 0..3 {
                sides.add(ordered(corners[i], corners[(i + 1) % 3]), t);
            }
        }
        sides
    }

    fn add(&mut self, ends: (usize, usize), t: usize) {
        let on = self.0.entry(ends).or_default();
        on[usize::from(on[0].is_some())] = Some(t);
    }

    fn take(&mut self, ends: (usize, usize), t: usize) {
        if let Some(on) = self.0.get_mut(&ends) {
            if on[0] == Some(t) {
                on[0] = on[1];
            }
            on[1] = None;
            if on[0].is_none() || on[0] == Some(t) {
                self.0.remove(&ends);
            }
        }
    }

    fn pair(&self, ends: (usize, usize)) -> Option<[usize; 2]> {
        match self.0.get(&ends) {
            Some(&[Some(a), Some(b)]) => Some([a, b]),
            _ => None,
        }
    }
}

const fn ordered(a: usize, b: usize) -> (usize, usize) {
    if a < b { (a, b) } else { (b, a) }
}

/// The corners of a triangle in their order, those of one side first.
fn from_side(corners: [usize; 3], ends: (usize, usize)) -> [usize; 3] {
    let [a, b, c] = corners;
    if ordered(b, c) == ends {
        [b, c, a]
    } else if ordered(c, a) == ends {
        [c, a, b]
    } else {
        corners
    }
}

/// The mesh of a surface that twists more than a grid of `n_u` by `n_v` shows,
/// over all of its domain. `None` where that grid would do, and where it takes
/// more points than a face may.
pub(in crate::tessellate) fn whole_twisted_surface(
    surface: &NurbsSurface,
    deflection: f64,
    angular: f64,
) -> Option<Facets> {
    let ((u0, u1), (v0, v1)) = (surface.domain_u(), surface.domain_v());
    let face = FaceSurface::Nurbs(surface.clone());
    let size = interior_grid_resolution(&face, u1 - u0, v1 - v0, deflection, angular);
    let grid = match grid_lines(surface, (u0, u1, v0, v1), size, deflection, angular) {
        Twist::Lines(grid) => grid,
        Twist::Close if is_within(MOST_POINTS, size) => GridLines {
            us: evenly((u0, u1), size.0, 0.0),
            vs: evenly((v0, v1), size.1, 0.0),
        },
        Twist::Slight | Twist::Close => return None,
    };
    let rows = grid.vs.len();
    let uvs: Vec<(f64, f64)> = grid
        .us
        .iter()
        .flat_map(|&u| grid.vs.iter().map(move |&v| (u, v)))
        .collect();
    let mut triangles = Vec::with_capacity(2 * uvs.len());
    for i in 1..grid.us.len() {
        for j in 1..rows {
            let (a, b) = ((i - 1) * rows + j - 1, i * rows + j - 1);
            triangles.push([a, b, b + 1]);
            triangles.push([a, b + 1, a + 1]);
        }
    }
    let points = uvs.iter().map(|&(u, v)| surface.evaluate(u, v)).collect();
    let mut facets = Facets {
        uvs,
        points,
        triangles,
        alone: true,
    };
    refine(surface, &mut facets, (deflection, angular), |_| true);
    Some(facets)
}

#[cfg(test)]
mod tests;
