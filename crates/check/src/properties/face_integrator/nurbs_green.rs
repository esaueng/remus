//! Moments of a trimmed NURBS face by Green's theorem on its own boundary.
//!
//! The trimmed rule chords every boundary edge in the carrier's parameters,
//! bends the chords into cubics, and integrates the cells between them. What
//! is left of a chord's error reached a few millionths of a body's volume, and
//! the rule's work grows with the samples times the knot spans, up to a budget
//! past which it refuses the face: a coil cut by a plane, a threaded rod.
//!
//! Here each edge is followed at the parameters it runs through. With `y` the
//! carrier's parameter a column runs along, and `x` the other,
//! `∬ f dx dy = ∓∮ (∫ f(x, s) ds) dx`, the inner integral from a base line to
//! the boundary: any line will do, as long as the loop closes.
//!
//! What a loop is, and how it lies on a carrier that closes on itself or comes
//! to a pole, is taken from the sampled outline ([`Trace`]), so this rule and
//! the trimmed one read one region. Each edge is then read from the outline's
//! samples on: a point of it at its foot on the carrier, found from between the
//! two samples beside it.
//!
//! An edge is cut into panels at its own knots and where it crosses a knot line
//! of the carrier, so every panel is smooth. A panel is read twice, once whole
//! and once in halves along the edge, and halved again until the two agree. The
//! columns under it are held to a rule of their own, as no halving of the edge
//! tells of an error they all share: each is cut at the knot lines it crosses,
//! and a stretch between them is halved until Gauss's rule and Kronrod's agree
//! on it. Both are decided on sums taken about a point of the face, so neither
//! the caller's reference nor its request changes the reading.
//!
//! The sums count how often a loop winds round a place, the trimmed rule whether
//! it lies in the outer loop and in no hole. Those are one for loops that
//! neither cross, nor lie in each other, nor pinch off a part that turns the
//! other way; any others are left to that rule.

use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::surface::{DerivativeScratch, NurbsSurface};
use remus_math::quadrature::{gauss_kronrod_points, gauss_legendre_points};
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;

use super::{
    Accumulator, FaceContribution, FittedBoundaryReading, IntegrationRule, ReadingCertificate,
};
use crate::CheckError;
use crate::util::Walked;

/// Gauss points along a panel of the boundary.
const ALONG: usize = 10;
/// Gauss points along a stretch of a column, to which Kronrod's rule adds one
/// more than there are.
const ACROSS: usize = 6;
/// The share of the face two readings of a panel may differ by.
const AGREE: f64 = 1e-11;
/// The share they may still differ by where halving gets no nearer.
const ENOUGH: f64 = 1e-9;
/// The most a panel, or a stretch of a column, is halved.
const MOST_HALVINGS: u32 = 48;
/// The share of what a stretch of a column sweeps that its two rules may differ
/// by.
const ACROSS_AGREE: f64 = 1e-10;
/// The most sides of the loops' outlines met on the way across them.
const MOST_MET: usize = 1 << 21;
/// The most points of the carrier one face is read at.
const MOST_POINTS: usize = 1 << 21;
/// The farthest a face may lie from the reference, and the inverse of the
/// smallest it may be.
const FARTHEST: f64 = 1e60;
/// How far off the carrier an edge may run, as a share of the carrier's size.
const ON_CARRIER: f64 = 1e-4;

/// A point of a loop, in the carrier's parameters, counted on past the domain
/// of a closed one.
#[derive(Debug, Clone, Copy)]
pub(super) struct Station {
    pub(super) at: [f64; 2],
    /// The boundary sample it is, or `None` for a point laid down at a pole or
    /// at the near side of a gap.
    pub(super) sample: Option<usize>,
}

/// One closed loop of a face's boundary as its outline lies on the carrier.
pub(super) struct Trace {
    pub(super) stations: Vec<Station>,
    /// The samples each edge starts at, and how it was walked.
    pub(super) junctions: Vec<usize>,
    pub(super) edges: Vec<Walked>,
    /// Those of them whose edge runs along a side of the carrier's domain.
    pub(super) sides: Vec<usize>,
    /// How many samples there are in all.
    pub(super) samples: usize,
    /// The poles the loop comes to: the parameter that runs round one, and the
    /// other's value there.
    pub(super) poles: Vec<(usize, f64)>,
}

/// A part of a loop.
enum Piece {
    /// Along an edge, between parameters of its curve.
    Edge(Run),
    /// Straight in the carrier's parameters: along a side of the domain, along
    /// a pole, or over a gap.
    Straight([f64; 2], [f64; 2]),
}

/// A stretch of one edge with the samples on it: each with its place on the
/// curve, and on the carrier unless it is a pole.
struct Run {
    edge: usize,
    samples: Vec<(f64, Option<[f64; 2]>)>,
    /// Whether it runs along a side of the domain, so straight.
    side: bool,
}

impl Run {
    /// Whether it runs down its curve's parameter.
    fn down(&self) -> bool {
        self.samples[0].0 > self.samples[self.samples.len() - 1].0
    }
}

/// The number of sums a panel's two readings are compared in.
const SUMS: usize = 17;

/// The sums of an accumulator, and the power of a length each is.
fn sums(acc: &Accumulator) -> [(f64, i32); SUMS] {
    [
        (acc.area, 0),
        (acc.nx, 0),
        (acc.ny, 0),
        (acc.nz, 0),
        (acc.vol, 1),
        (acc.cx, 1),
        (acc.cy, 1),
        (acc.cz, 1),
        (acc.mx, 2),
        (acc.my, 2),
        (acc.mz, 2),
        (acc.qxx, 3),
        (acc.qyy, 3),
        (acc.qzz, 3),
        (acc.qxy, 3),
        (acc.qxz, 3),
        (acc.qyz, 3),
    ]
}

/// Add `share` of a reading to another.
fn absorb(sum: &mut Accumulator, more: &Accumulator, share: f64) {
    for (to, from) in [
        (&mut sum.area, more.area),
        (&mut sum.vol, more.vol),
        (&mut sum.mx, more.mx),
        (&mut sum.my, more.my),
        (&mut sum.mz, more.mz),
        (&mut sum.qxx, more.qxx),
        (&mut sum.qyy, more.qyy),
        (&mut sum.qzz, more.qzz),
        (&mut sum.qxy, more.qxy),
        (&mut sum.qxz, more.qxz),
        (&mut sum.qyz, more.qyz),
        (&mut sum.cx, more.cx),
        (&mut sum.cy, more.cy),
        (&mut sum.cz, more.cz),
        (&mut sum.nx, more.nx),
        (&mut sum.ny, more.ny),
        (&mut sum.nz, more.nz),
    ] {
        *to += share * from;
    }
}

/// What one reading of a panel measured.
#[derive(Clone, Default)]
struct Reading {
    /// About a point of the face, by which the panel is judged.
    local: Accumulator,
    /// About the caller's reference, as the caller asked.
    asked: Accumulator,
    /// The area swept, each column's counted for itself.
    swept: f64,
    /// How far the sums over the columns may be off, as a share of an area.
    loose: f64,
    /// The farthest point read from the point of the face.
    reach: f64,
    /// The way along the edge, times how far it stands off the carrier there.
    off: f64,
}

/// The largest of the sums of `acc` over a face that reaches as far as `reach`,
/// each as an area. Infinite where one is not a number.
fn largest(acc: &Accumulator, reach: f64) -> f64 {
    sums(acc).into_iter().fold(0.0_f64, |worst, (sum, power)| {
        let share = sum.abs() / reach.powi(power).max(f64::MIN_POSITIVE);
        if share.is_nan() {
            f64::INFINITY
        } else {
            worst.max(share)
        }
    })
}

/// How far the two readings of a face's panels differ, summed over them.
#[derive(Clone, Copy, Default)]
struct Apart {
    /// In volume about the caller's reference.
    volume: f64,
    vector_area: f64,
}

impl Reading {
    fn absorb(&mut self, more: &Self) {
        absorb(&mut self.local, &more.local, 1.0);
        absorb(&mut self.asked, &more.asked, 1.0);
        self.swept += more.swept;
        self.loose += more.loose;
        self.reach = self.reach.max(more.reach);
        self.off += more.off;
    }
}

/// The derivative of the polynomial through the values at the Gauss points of a
/// panel, at each of them.
struct Slopes([[f64; ALONG]; ALONG]);

impl Slopes {
    fn new() -> Self {
        let nodes = gauss_legendre_points(ALONG);
        let bary: Vec<f64> = (0..ALONG)
            .map(|i| {
                let others = (0..ALONG).filter(|&j| j != i);
                1.0 / others.map(|j| nodes[i].x - nodes[j].x).product::<f64>()
            })
            .collect();
        let mut rows = [[0.0; ALONG]; ALONG];
        for (i, row) in rows.iter_mut().enumerate() {
            for (j, share) in row.iter_mut().enumerate() {
                if i != j {
                    *share = bary[j] / (bary[i] * (nodes[i].x - nodes[j].x));
                }
            }
        }
        Self(rows)
    }

    /// `values` over a panel whose half is one long.
    fn at(&self, i: usize, value: impl Fn(usize) -> f64) -> f64 {
        let own = value(i);
        (0..ALONG)
            .map(|j| self.0[i][j] * (value(j) - own))
            .sum::<f64>()
    }
}

/// The carrier, read past the domain of a parameter that closes.
struct Carrier<'a> {
    surface: &'a NurbsSurface,
    domain: [(f64, f64); 2],
    period: [Option<f64>; 2],
    /// The knots inside each domain, with its ends.
    knots: [Vec<f64>; 2],
    size: f64,
    scratch: DerivativeScratch,
    points: usize,
}

impl<'a> Carrier<'a> {
    fn new(surface: &'a NurbsSurface, period: [Option<f64>; 2]) -> Self {
        let domain = [surface.domain_u(), surface.domain_v()];
        let inside = |knots: &[f64], (lo, hi): (f64, f64)| {
            let mut kept = vec![lo];
            for &knot in knots {
                if knot > kept[kept.len() - 1] && knot < hi {
                    kept.push(knot);
                }
            }
            kept.push(hi);
            kept
        };
        Self {
            surface,
            domain,
            period,
            knots: [
                inside(surface.knots_u(), domain[0]),
                inside(surface.knots_v(), domain[1]),
            ],
            size: super::control_box_diagonal(surface),
            scratch: DerivativeScratch::new(),
            points: 0,
        }
    }

    /// How many whole periods `x` lies past the domain.
    fn turns(&self, axis: usize, x: f64) -> f64 {
        self.period[axis].map_or(0.0, |period| ((x - self.domain[axis].0) / period).floor())
    }

    /// The point at `at`, and its derivatives along both parameters.
    fn read(&mut self, at: [f64; 2]) -> (Vec3, [Vec3; 2]) {
        self.points += 1;
        let [u, v] = [0, 1].map(|axis| {
            let turns = self.turns(axis, at[axis]);
            self.period[axis].map_or(at[axis], |period| at[axis] - turns * period)
        });
        let (point, du, dv, _, _) =
            self.scratch
                .span_hinted_point_and_partials_from(self.surface, u, v);
        (point, [du, dv])
    }

    /// The knot lines of `axis` strictly between `from` and `to`, in their
    /// order.
    fn between(&self, axis: usize, from: f64, to: f64) -> Vec<f64> {
        let (lo, hi) = (from.min(to), from.max(to));
        let mut found = Vec::new();
        if hi <= lo || !(hi - lo).is_finite() {
            return found;
        }
        let knots = &self.knots[axis];
        let mut turns = self.turns(axis, lo);
        loop {
            let shift = self.period[axis].map_or(0.0, |period| turns * period);
            for &knot in knots {
                let knot = knot + shift;
                if knot > lo && knot < hi && found.last().is_none_or(|&last| knot > last) {
                    found.push(knot);
                }
            }
            let Some(period) = self.period[axis] else {
                break;
            };
            turns += 1.0;
            if self.domain[axis].0 + turns * period >= hi {
                break;
            }
        }
        if from > to {
            found.reverse();
        }
        found
    }

    /// Whether `x` lies on a knot line of `axis`, down to rounding.
    fn on_knot(&self, axis: usize, x: f64) -> bool {
        let (lo, hi) = self.domain[axis];
        let turns = self.turns(axis, x);
        let x = self.period[axis].map_or(x, |period| x - turns * period);
        let knots = &self.knots[axis];
        let next = knots.partition_point(|&knot| knot < x);
        [next.checked_sub(1), Some(next)]
            .into_iter()
            .flatten()
            .filter_map(|i| knots.get(i))
            .any(|knot| (knot - x).abs() <= 1e-12 * (hi - lo))
    }

    /// The parameters of the point of the carrier nearest to `point`, from
    /// `at`, and how far away it is. `None` where the way there does not
    /// settle.
    fn foot(&mut self, point: Point3, mut at: [f64; 2]) -> Option<([f64; 2], f64)> {
        let point = Vec3::new(point.x(), point.y(), point.z());
        let mut last = f64::INFINITY;
        for _ in 0..24 {
            let (here, along) = self.read(at);
            let away = point - here;
            let [a, b] = along;
            let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
            let (ga, gb) = (away.dot(a), away.dot(b));
            let square = aa * bb - ab * ab;
            let mut step = if square > 1e-24 * aa * bb && square > 0.0 {
                [(ga * bb - gb * ab) / square, (gb * aa - ga * ab) / square]
            } else if aa > bb {
                [ga / aa, 0.0]
            } else if bb > 0.0 {
                [0.0, gb / bb]
            } else {
                return None;
            };
            // Held at a side of the domain, the other parameter moves alone.
            for axis in 0..2 {
                if self.period[axis].is_some() {
                    continue;
                }
                let (lo, hi) = self.domain[axis];
                let next = at[axis] + step[axis];
                if next < lo || next > hi {
                    step[axis] = next.clamp(lo, hi) - at[axis];
                    let other = 1 - axis;
                    let (own, cross) = (along[other], along[axis] * step[axis]);
                    step[other] = (away - cross).dot(own) / own.dot(own);
                    if self.period[other].is_none() {
                        let (lo, hi) = self.domain[other];
                        step[other] = (at[other] + step[other]).clamp(lo, hi) - at[other];
                    }
                }
            }
            if !step.iter().all(|x| x.is_finite()) {
                return None;
            }
            let moved = (a * step[0] + b * step[1]).length();
            at = [at[0] + step[0], at[1] + step[1]];
            // Down to rounding, or no longer nearing it from close by.
            if moved <= 4.0 * f64::EPSILON * self.size
                || (moved >= 0.5 * last && moved <= 1e-11 * self.size)
            {
                return Some((at, away.length()));
            }
            last = moved;
        }
        None
    }
}

/// An edge's curve, its parameter counted on past the domain of a closed one.
struct Path<'a> {
    curve: &'a EdgeCurve,
    ends: (Point3, Point3),
}

impl Path<'_> {
    fn at(&self, t: f64) -> Point3 {
        let t = match self.curve {
            EdgeCurve::NurbsCurve(curve) => {
                let (lo, hi) = curve.domain();
                if (lo..=hi).contains(&t) {
                    t
                } else {
                    lo + (t - lo).rem_euclid(hi - lo)
                }
            }
            EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => t,
        };
        self.curve
            .evaluate_with_endpoints(t, self.ends.0, self.ends.1)
    }

    /// The knots of the curve strictly between `from` and `to`.
    fn knots(&self, from: f64, to: f64) -> Vec<f64> {
        let EdgeCurve::NurbsCurve(curve) = self.curve else {
            return Vec::new();
        };
        let (lo, hi) = curve.domain();
        let (least, most) = (from.min(to), from.max(to));
        let mut found: Vec<f64> = Vec::new();
        for turn in [-1.0, 0.0, 1.0] {
            for &knot in curve.knots().iter().filter(|&&k| (lo..=hi).contains(&k)) {
                let knot = turn * (hi - lo) + knot;
                if knot > least && knot < most && found.last().is_none_or(|&last| knot > last) {
                    found.push(knot);
                }
            }
        }
        if from > to {
            found.reverse();
        }
        found
    }
}

/// How a loop is read: columns along one parameter, from a base line.
#[derive(Clone, Copy)]
struct Columns {
    /// The parameter that runs along the loop, `x`.
    along: usize,
    /// Where on the other every column starts.
    base: f64,
    /// `-1` for a loop that turns `x` into `y`, `1` for one the other way.
    sense: f64,
}

struct Reader<'a> {
    carrier: Carrier<'a>,
    slopes: Slopes,
    /// A point of the face, about which its panels are judged.
    centre: Point3,
    /// How far the boundary goes from there.
    reach: f64,
    /// The rounding of a sum, as a share of the area swept: the more, the
    /// farther out the face lies.
    blur: f64,
    rule: IntegrationRule<'a>,
}

/// A stretch of a column, read by both rules.
struct Stretch {
    from: f64,
    to: f64,
    halvings: u32,
    reading: Reading,
    /// How far the two rules differ, as an area.
    apart: f64,
}

/// A panel's way over the carrier.
enum Way<'a> {
    Edge(&'a Path<'a>, &'a Run),
    Straight([f64; 2], [f64; 2]),
}

struct Panel<'a, 'b> {
    way: &'b Way<'a>,
    columns: Columns,
    from: f64,
    to: f64,
    halvings: u32,
    coarse: Reading,
    /// How far the readings of the panel this is half of differed.
    before: f64,
}

impl Reader<'_> {
    /// The place of `t` on a run, and how far off the carrier the edge is.
    fn place(&mut self, path: &Path<'_>, run: &Run, t: f64) -> Option<([f64; 2], f64)> {
        let down = run.down();
        let next = run
            .samples
            .partition_point(|&(s, _)| if down { s >= t } else { s <= t })
            .clamp(1, run.samples.len() - 1);
        let ((s, before), (e, after)) = (run.samples[next - 1], run.samples[next]);
        let share = (t - s) / (e - s);
        let from = match (before, after) {
            (Some(a), Some(b)) => [0, 1].map(|i| share.mul_add(b[i] - a[i], a[i])),
            // Beside a pole the place round it is that of the sample.
            (Some(a), None) | (None, Some(a)) => a,
            (None, None) => return None,
        };
        let limit = ON_CARRIER * self.carrier.size;
        let (at, off) = self.carrier.foot(path.at(t), from)?;
        (off <= limit).then_some((at, off))
    }

    /// Nothing read yet.
    fn nothing(&self) -> Reading {
        Reading {
            asked: Accumulator {
                moments: self.rule.moments,
                ..Accumulator::default()
            },
            ..Reading::default()
        }
    }

    /// One reading of a panel.
    fn read(
        &mut self,
        way: &Way<'_>,
        columns: Columns,
        (from, to): (f64, f64),
        asked: bool,
    ) -> Option<Reading> {
        let mut reading = self.nothing();
        let half = 0.5 * (to - from);
        let middle = from + half;
        let nodes = gauss_legendre_points(ALONG);
        let mut places = [([0.0; 2], 0.0); ALONG];
        for (place, node) in places.iter_mut().zip(nodes) {
            let t = half.mul_add(node.x, middle);
            *place = match way {
                Way::Edge(path, run) => self.place(path, run, t)?,
                Way::Straight(a, b) => ([0, 1].map(|i| t.mul_add(b[i] - a[i], a[i])), 0.0),
            };
        }
        let x = columns.along;
        for (i, node) in nodes.iter().enumerate() {
            let (at, off) = places[i];
            let rate = self.slopes.at(i, |j| places[j].0[x]);
            if off > 0.0 {
                let other = self.slopes.at(i, |j| places[j].0[1 - x]);
                let (_, along) = self.carrier.read(at);
                let speed = (along[x] * rate + along[1 - x] * other).length();
                reading.off += node.w * speed * off;
            }
            if rate == 0.0 {
                continue;
            }
            let weight = columns.sense * node.w * rate;
            self.column(columns, at, weight, asked, &mut reading)?;
        }
        Some(reading)
    }

    /// The column from the base line to `at`.
    fn column(
        &mut self,
        columns: Columns,
        at: [f64; 2],
        weight: f64,
        asked: bool,
        reading: &mut Reading,
    ) -> Option<()> {
        let y = 1 - columns.along;
        let mut stops = vec![columns.base];
        stops.extend(self.carrier.between(y, columns.base, at[y]));
        stops.push(at[y]);
        let mut open = Vec::with_capacity(stops.len());
        for part in stops.windows(2).rev() {
            open.push(self.stretch(y, at, (part[0], part[1]), 0, weight, asked));
        }
        // What sweeps next to nothing of the column need not be read as well.
        let least: f64 = open.iter().map(|s| s.reading.swept).sum::<f64>() / 64.0;
        let agree = ACROSS_AGREE.max(self.blur);
        while let Some(stretch) = open.pop() {
            let swept = stretch.reading.swept;
            if stretch.apart <= agree * swept.max(least) {
                reading.absorb(&stretch.reading);
                // Kronrod's rule is off by far less than the two differ: for a
                // smooth integrand, by about the power 3m + 2 over 2m of it.
                let share = 200.0 * stretch.apart / swept;
                let finer = swept * share * share.sqrt();
                reading.loose += if finer < stretch.apart {
                    finer
                } else {
                    stretch.apart
                };
                continue;
            }
            if stretch.halvings == MOST_HALVINGS || self.carrier.points > MOST_POINTS {
                return None;
            }
            let middle = 0.5 * (stretch.from + stretch.to);
            for part in [(middle, stretch.to), (stretch.from, middle)] {
                open.push(self.stretch(y, at, part, stretch.halvings + 1, weight, asked));
            }
        }
        (self.carrier.points <= MOST_POINTS).then_some(())
    }

    /// The stretch of the column to `at` between two places on `y`.
    fn stretch(
        &mut self,
        y: usize,
        at: [f64; 2],
        (from, to): (f64, f64),
        halvings: u32,
        weight: f64,
        asked: bool,
    ) -> Stretch {
        let mut reading = self.nothing();
        let mut apart = Accumulator::default();
        let rule = gauss_kronrod_points(ACROSS);
        let half = 0.5 * (to - from);
        for (i, node) in rule.kronrod.iter().enumerate() {
            let mut place = at;
            place[y] = half.mul_add(node.x, from + half);
            let (point, [du, dv]) = self.carrier.read(place);
            let point = Point3::new(point.x(), point.y(), point.z());
            let (normal, length) = super::sample_normal(du, dv);
            let whole = weight * half;
            let gauss = if i % 2 == 1 { rule.gauss[i / 2].w } else { 0.0 };
            let local = &mut reading.local;
            local.add_normal_sample::<false>(point, normal, length, whole * node.w, self.centre);
            let more = whole * (node.w - gauss);
            apart.add_normal_sample::<false>(point, normal, length, more, self.centre);
            reading.swept += (whole * node.w).abs() * length;
            reading.reach = reading.reach.max((point - self.centre).length());
            if asked {
                let sums = &mut reading.asked;
                let about = self.rule.reference;
                sums.add_normal_sample::<false>(point, normal, length, whole * node.w, about);
            }
        }
        Stretch {
            from,
            to,
            halvings,
            reading,
            apart: largest(&apart, self.reach),
        }
    }

    /// Both halves of a panel.
    fn halves(&mut self, panel: &Panel<'_, '_>) -> Option<[Reading; 2]> {
        let middle = 0.5 * (panel.from + panel.to);
        let [first, second] = [(panel.from, middle), (middle, panel.to)]
            .map(|part| self.read(panel.way, panel.columns, part, true));
        Some([first?, second?])
    }
}

impl Trace {
    /// The edge a sample lies on, its place on the edge's curve, and whether
    /// the edge starts there.
    fn walked(&self, sample: usize) -> Option<(usize, f64, bool)> {
        let edge = self.junctions.partition_point(|&start| start <= sample);
        let edge = edge.checked_sub(1)?;
        let start = self.junctions[edge];
        let end = self.junctions.get(edge + 1).copied();
        let count = end.unwrap_or(self.samples) - start;
        let (from, to) = self.edges.get(edge)?.along?;
        #[allow(clippy::cast_precision_loss)]
        let share = (sample - start) as f64 / count as f64;
        Some((edge, (to - from).mul_add(share, from), sample == start))
    }

    /// Where the edge `sample` lies on goes next: to its following sample, or
    /// to its end.
    fn onward(&self, sample: usize) -> Option<f64> {
        let (edge, _, _) = self.walked(sample)?;
        match self
            .walked(sample + 1)
            .filter(|_| sample + 1 < self.samples)
        {
            Some((next, t, _)) if next == edge => Some(t),
            _ => Some(self.edges[edge].along?.1),
        }
    }

    /// The loop as runs along its edges and straight ways between them, in
    /// order. `None` where its points do not follow its samples.
    fn pieces(&self) -> Option<Vec<Piece>> {
        let count = self.stations.len();
        // From the start of an edge, so that no run is cut where the loop is.
        let first = (0..count).find(|&i| {
            let on = self.stations[i].sample.and_then(|k| self.walked(k));
            on.is_none_or(|(_, _, starts)| starts)
        })?;
        let mut pieces = Vec::new();
        for i in 0..count {
            let [a, b] = [i, i + 1].map(|i| self.stations[(first + i) % count]);
            match (a.sample, b.sample) {
                (Some(p), Some(q)) => {
                    if q != (p + 1) % self.samples {
                        return None;
                    }
                    let (edge, t, _) = self.walked(p)?;
                    let to = (self.onward(p)?, Some(b.at));
                    follow(
                        &mut pieces,
                        edge,
                        (t, Some(a.at)),
                        to,
                        self.sides.contains(&p),
                    );
                }
                (Some(p), None) => {
                    // To where the edge ends short of the next, or to a pole.
                    let pole =
                        |&(round, at): &(usize, f64)| b.at[1 - round].to_bits() == at.to_bits();
                    let end = (!self.poles.iter().any(pole)).then_some(b.at);
                    let (edge, t, _) = self.walked(p)?;
                    follow(
                        &mut pieces,
                        edge,
                        (t, Some(a.at)),
                        (self.onward(p)?, end),
                        false,
                    );
                }
                (None, Some(q)) => {
                    let (edge, t, starts) = self.walked(q)?;
                    if starts {
                        pieces.push(Piece::Straight(a.at, b.at));
                    } else {
                        // Off a pole, where the edge's sample before this lies.
                        let (_, before, _) = self.walked(q - 1)?;
                        follow(&mut pieces, edge, (before, None), (t, Some(b.at)), false);
                    }
                }
                (None, None) => pieces.push(Piece::Straight(a.at, b.at)),
            }
        }
        Some(pieces)
    }

    /// The columns that take the least work: as few points of the boundary with
    /// columns as short as may be. `None` for a loop that comes to two poles,
    /// or encloses nothing.
    fn columns(&self, carrier: &Carrier<'_>, outer: bool) -> Option<Columns> {
        let count = self.stations.len();
        let ways = || (0..count).map(|i| (self.stations[i].at, self.stations[(i + 1) % count].at));
        let mut choices = Vec::new();
        if let Some(&(along, base)) = self.poles.first() {
            if !self
                .poles
                .iter()
                .all(|&(a, b)| a == along && b.to_bits() == base.to_bits())
            {
                return None;
            }
            choices.push((along, base));
        } else {
            for along in 0..2 {
                let heights = self.stations.iter().map(|station| station.at[1 - along]);
                let (lo, hi) = heights.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), y| {
                    (lo.min(y), hi.max(y))
                });
                choices.extend([lo, hi, 0.5 * (lo + hi)].map(|base| (along, base)));
            }
        }
        let work = |&(along, base): &(usize, f64)| {
            let wide = carrier.domain[along].1 - carrier.domain[along].0;
            let high = carrier.domain[1 - along].1 - carrier.domain[1 - along].0;
            ways()
                .filter(|(a, b)| (b[along] - a[along]).abs() > 1e-9 * wide)
                .map(|(a, b)| 0.5 * (a[1 - along] + b[1 - along]))
                .filter(|y| (y - base).abs() > 1e-9 * high)
                .map(|y| 1 + carrier.between(1 - along, base, y).len())
                .sum::<usize>()
        };
        let &(along, base) = choices.iter().min_by_key(|choice| work(choice))?;
        let enclosed: f64 = ways()
            .map(|(a, b)| (b[along] - a[along]) * (0.5 * (a[1 - along] + b[1 - along]) - base))
            .sum();
        let sense = if (enclosed > 0.0) == outer { 1.0 } else { -1.0 };
        (enclosed != 0.0 && enclosed.is_finite()).then_some(Columns { along, base, sense })
    }
}

/// Add the way along `edge` between two samples, to the run that comes there.
fn follow(
    pieces: &mut Vec<Piece>,
    edge: usize,
    from: (f64, Option<[f64; 2]>),
    to: (f64, Option<[f64; 2]>),
    side: bool,
) {
    if let Some(Piece::Edge(run)) = pieces.last_mut()
        && run.edge == edge
        && run
            .samples
            .last()
            .is_some_and(|last| last.0.to_bits() == from.0.to_bits())
    {
        run.samples.push(to);
        return;
    }
    pieces.push(Piece::Edge(Run {
        edge,
        samples: vec![from, to],
        side,
    }));
}

impl Reader<'_> {
    /// The panels of a loop, each read once.
    fn panels<'a, 'b>(
        &mut self,
        ways: &'b [Way<'a>],
        columns: Columns,
    ) -> Option<Vec<Panel<'a, 'b>>> {
        let mut panels = Vec::new();
        for way in ways {
            let mut stops = match way {
                Way::Edge(path, run) => self.stops(path, run)?,
                Way::Straight(a, b) => {
                    if a[columns.along].to_bits() == b[columns.along].to_bits() {
                        continue;
                    }
                    let mut stops = vec![0.0, 1.0];
                    for axis in 0..2 {
                        let (from, to) = (a[axis], b[axis]);
                        let between = self.carrier.between(axis, from, to);
                        stops.extend(between.iter().map(|knot| (knot - from) / (to - from)));
                    }
                    stops
                }
            };
            stops.compact_sort_by(f64::total_cmp);
            let long = (stops[stops.len() - 1] - stops[0]).abs();
            stops.dedup_by(|b, a| *b - *a <= 1e-12 * long);
            if matches!(way, Way::Edge(_, run) if run.down()) {
                stops.reverse();
            }
            for part in stops.windows(2) {
                let (from, to) = (part[0], part[1]);
                let coarse = self.read(way, columns, (from, to), false)?;
                panels.push(Panel {
                    way,
                    columns,
                    from,
                    to,
                    halvings: 0,
                    coarse,
                    before: f64::INFINITY,
                });
            }
        }
        Some(panels)
    }

    /// Where a run is cut: its ends, its curve's knots, and where it crosses a
    /// knot line of the carrier.
    fn stops(&mut self, path: &Path<'_>, run: &Run) -> Option<Vec<f64>> {
        let last = run.samples.len() - 1;
        let mut stops = vec![run.samples[0].0, run.samples[last].0];
        stops.extend(path.knots(stops[0], stops[1]));
        for pair in run.samples.windows(2) {
            let [(s, Some(a)), (e, Some(b))] = [pair[0], pair[1]] else {
                continue;
            };
            for axis in 0..2 {
                let (lo, hi) = self.carrier.domain[axis];
                // A run along a knot line crosses it by rounding alone.
                if (b[axis] - a[axis]).abs() <= 1e-9 * (hi - lo) {
                    continue;
                }
                // A sample on a knot line lies strictly between no two.
                if self.carrier.on_knot(axis, a[axis]) {
                    stops.push(s);
                }
                for knot in self.carrier.between(axis, a[axis], b[axis]) {
                    stops.push(self.crossing(path, run, axis, knot, (s, a[axis]), (e, b[axis]))?);
                }
            }
        }
        Some(stops)
    }

    /// Where between two samples a run crosses the knot line at `knot`.
    fn crossing(
        &mut self,
        path: &Path<'_>,
        run: &Run,
        axis: usize,
        knot: f64,
        (mut s, a): (f64, f64),
        (mut e, b): (f64, f64),
    ) -> Option<f64> {
        let wide = self.carrier.domain[axis].1 - self.carrier.domain[axis].0;
        let (mut from, mut to) = (a - knot, b - knot);
        // Which end the step before kept.
        let mut kept = None;
        for _ in 0..60 {
            let t = (s * to - e * from) / (to - from);
            let off = self.place(path, run, t)?.0[axis] - knot;
            if off == 0.0 || (e - s).abs() <= 1e-14 * (s.abs() + e.abs()) {
                return Some(t);
            }
            // The Illinois rule: an end that stays twice counts for half.
            let first = (off > 0.0) == (from > 0.0);
            let share = if kept == Some(!first) { 0.5 } else { 1.0 };
            if first {
                (s, from, to) = (t, off, share * to);
            } else {
                (e, to, from) = (t, off, share * from);
            }
            kept = Some(!first);
            if off.abs() <= 1e-15 * wide {
                return Some(t);
            }
        }
        Some(0.5 * (s + e))
    }

    /// Halve panels until both readings of every one agree, and sum the finer.
    /// The second value is how far they differ in all.
    fn settle(&mut self, mut panels: Vec<Panel<'_, '_>>) -> Option<(Reading, Apart)> {
        let (mut swept, mut area) = (0.0, 0.0);
        let mut reach = 0.0_f64;
        for panel in &panels {
            swept += panel.coarse.swept;
            area += panel.coarse.local.area;
            reach = reach.max(panel.coarse.reach);
        }
        // A sliver is what is left of columns far larger than it, which their
        // rounding may outweigh.
        let (agree, enough) = ((AGREE * area).max(self.blur * swept), ENOUGH * area);
        if !(area > 0.0 && agree <= enough) {
            return None;
        }
        let away = (self.centre - self.rule.reference).length();
        let mut total = self.nothing();
        let mut apart = Apart::default();
        panels.reverse();
        while let Some(panel) = panels.pop() {
            let halves = self.halves(&panel)?;
            let mut fine = halves[0].clone();
            fine.absorb(&halves[1]);
            let mut differ = panel.coarse.local.clone();
            absorb(&mut differ, &fine.local, -1.0);
            let worst = largest(&differ, reach);
            // Near enough, and no nearer for the last halving: what is left is
            // the rounding of the places read.
            let settled = worst <= enough && worst > 0.25 * panel.before;
            if worst > agree && !settled && panel.halvings < MOST_HALVINGS {
                let middle = 0.5 * (panel.from + panel.to);
                let [first, second] = halves;
                for (from, to, coarse) in [(middle, panel.to, second), (panel.from, middle, first)]
                {
                    panels.push(Panel {
                        from,
                        to,
                        coarse,
                        halvings: panel.halvings + 1,
                        before: worst,
                        ..panel
                    });
                }
                continue;
            }
            if worst > enough {
                return None;
            }
            let (a, b) = (&panel.coarse.local, &fine.local);
            let turned = Vec3::new(a.nx - b.nx, a.ny - b.ny, a.nz - b.nz);
            apart.vector_area += turned.length();
            apart.volume += (a.vol - b.vol).abs() + away * turned.length() / 3.0;
            total.absorb(&fine);
        }
        if total.loose.is_nan() || total.loose > enough {
            return None;
        }
        apart.vector_area += total.loose;
        apart.volume += total.loose * (reach + away / 3.0);
        Some((total, apart))
    }
}

/// One side of a loop's outline, going up.
#[derive(Clone, Copy)]
struct Side {
    low: [f64; 2],
    high: [f64; 2],
    /// Whether the way across it, from lower to higher `u`, leads into the
    /// region or out of it.
    turn: i32,
    /// How far down it is counted, by whole periods of `v`.
    down: f64,
}

impl Side {
    /// Where it stands at a height between its ends.
    fn at(&self, v: f64) -> f64 {
        let share = (v + self.down - self.low[1]) / (self.high[1] - self.low[1]);
        share.mul_add(self.high[0] - self.low[0], self.low[0])
    }

    /// The least and the most of `u` it takes between two heights it reaches.
    fn way(&self, (least, most): (f64, f64)) -> (f64, f64) {
        let [a, b] = if self.low[1] < self.high[1] {
            [self.low[1].max(least), self.high[1].min(most)].map(|v| self.at(v))
        } else {
            [self.low[0], self.high[0]]
        };
        (a.min(b), a.max(b))
    }
}

/// The sides of each loop's outline, turned so that all go round one region.
fn outline_sides(traces: &[Trace]) -> Vec<Vec<Side>> {
    let outline = |(i, trace): (usize, &Trace)| {
        let count = trace.stations.len();
        let mut sides = Vec::with_capacity(count);
        let mut turned = 0.0;
        for k in 0..count {
            let [a, b] = [k, k + 1].map(|k| trace.stations[k % count].at);
            turned += (b[0] - a[0]) * (0.5 * (a[1] + b[1]) - trace.stations[0].at[1]);
            let (low, high, turn) = if a[1] < b[1] { (a, b, -1) } else { (b, a, 1) };
            sides.push(Side {
                low,
                high,
                turn,
                down: 0.0,
            });
        }
        // Turned as the outer loop is, going down leads in.
        if (turned > 0.0) == (i == 0) {
            for side in &mut sides {
                side.turn = -side.turn;
            }
        }
        sides
    };
    traces.iter().enumerate().map(outline).collect()
}

/// The least and the most of both parameters over the sides.
fn extent<'a>(sides: impl Iterator<Item = &'a Side>) -> [(f64, f64); 2] {
    let none = (f64::INFINITY, f64::NEG_INFINITY);
    sides
        .flat_map(|side| [side.low, side.high])
        .fold([none; 2], |all, at| {
            [0, 1].map(|k| (all[k].0.min(at[k]), all[k].1.max(at[k])))
        })
}

/// Whether the loops wind once round one region and not at all round the rest.
/// Loops that touch pass; `false` also where that is not settled within
/// [`MOST_MET`].
fn nested(traces: &[Trace], domain: [(f64, f64); 2], period: [Option<f64>; 2]) -> bool {
    let mut loops = outline_sides(traces);
    let all = extent(loops.iter().flatten());
    let mut way = Across {
        domain,
        period,
        // Sides, and ends of them, nearer than this lie on one another.
        near: [0, 1].map(|k| 1e-9 * period[k].unwrap_or(all[k].1 - all[k].0)),
        met: 0,
    };
    let closed = period.iter().any(Option::is_some);
    if closed || loops.len() < 3 {
        return way.settle(loops.into_iter().flatten().collect(), None);
    }
    // Holes whose boxes lie apart have nothing to do with each other: each
    // group of them is asked about with what of the outer loop runs through
    // its box.
    let holes = loops.split_off(1);
    let outer = loops.remove(0);
    let boxes: Vec<_> = holes.iter().map(|sides| extent(sides.iter())).collect();
    let apart = |i: usize, j: usize| {
        (0..2).any(|k| {
            let ((a, b), (c, d)) = (boxes[i][k], boxes[j][k]);
            b + way.near[k] < c || d + way.near[k] < a
        })
    };
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut open = vec![true; holes.len()];
    for first in 0..holes.len() {
        if !std::mem::take(&mut open[first]) {
            continue;
        }
        let mut group = vec![first];
        let mut next = 0;
        while let Some(&i) = group.get(next) {
            for (j, open) in open.iter_mut().enumerate().skip(first + 1) {
                if *open && !apart(i, j) {
                    *open = false;
                    group.push(j);
                }
            }
            next += 1;
        }
        groups.push(group);
    }
    for group in groups {
        let mut sides: Vec<Side> = Vec::new();
        for hole in group {
            sides.extend_from_slice(&holes[hole]);
        }
        let [across, up] = extent(sides.iter());
        let mut within = Window {
            across: (across.0 - way.near[0], across.1 + way.near[0]),
            up,
            before: Vec::new(),
        };
        for side in &outer {
            if side.high[1] <= up.0 || side.low[1] >= up.1 {
                continue;
            }
            let (least, most) = side.way(up);
            if most < within.across.0 {
                within.before.push((side.low[1], side.turn));
                within.before.push((side.high[1], -side.turn));
            } else if least <= within.across.1 {
                sides.push(*side);
            }
        }
        within.before.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
        if !way.settle(sides, Some(&within)) {
            return false;
        }
    }
    way.settle(outer, None)
}

/// The part of the way that some holes take up.
struct Window {
    across: (f64, f64),
    up: (f64, f64),
    /// The sides of the outer loop that pass before it, each by the heights
    /// from which its turn counts and no longer does, going up.
    before: Vec<(f64, i32)>,
}

/// A way across outlines, height by height.
struct Across {
    domain: [(f64, f64); 2],
    period: [Option<f64>; 2],
    near: [f64; 2],
    /// How many sides have been met.
    met: usize,
}

impl Across {
    /// Whether every way in across `sides` is followed by a way out: between
    /// every two heights where one of them has an end, `within` a window if one
    /// is given, and all the way round a carrier that closes, as a loop may lie
    /// across its seam.
    #[allow(clippy::cast_possible_truncation)]
    fn settle(&mut self, mut sides: Vec<Side>, within: Option<&Window>) -> bool {
        let start = self.domain[1].0;
        let bounds = if let Some(round) = self.period[1] {
            // Each side at every height of one period it stands at.
            let mut all = Vec::with_capacity(sides.len());
            for side in sides {
                let [first, last] =
                    [side.low, side.high].map(|end| ((end[1] - start) / round).floor());
                let more = last - first;
                if more > 64.0 || !more.is_finite() {
                    return false;
                }
                for turn in 0..=more as i32 {
                    all.push(Side {
                        down: (first + f64::from(turn)) * round,
                        ..side
                    });
                }
            }
            sides = all;
            Some((start, start + round))
        } else {
            within.map(|window| window.up)
        };
        let span = |side: &Side| {
            let [low, high] = [side.low, side.high].map(|end| end[1] - side.down);
            bounds.map_or((low, high), |(least, most)| {
                (low.max(least), high.min(most))
            })
        };
        let mut heights: Vec<f64> = bounds.map_or_else(Vec::new, |(a, b)| vec![a, b]);
        heights.extend(sides.iter().flat_map(|side| {
            let (low, high) = span(side);
            [low, high]
        }));
        heights.compact_sort_by(f64::total_cmp);
        heights.dedup();
        sides.compact_sort_by(|a, b| span(a).0.total_cmp(&span(b).0));
        let mut next = 0;
        let mut before = within
            .map_or(&[][..], |window| &window.before)
            .iter()
            .peekable();
        let mut passed = 0;
        let mut across: Vec<&Side> = Vec::new();
        for slab in heights.windows(2) {
            across.retain(|side| span(side).1 > slab[0]);
            while let Some(side) = sides.get(next).filter(|side| span(side).0 <= slab[0]) {
                if span(side).1 > slab[0] {
                    across.push(side);
                }
                next += 1;
            }
            self.met += across.len();
            if self.met > MOST_MET {
                return false;
            }
            while let Some((_, turn)) = before.next_if(|(height, _)| *height <= slab[0]) {
                passed += turn;
            }
            let window = within.map(|window| (window.across, passed));
            // Ends that lie on one another stand at about one height.
            if slab[1] - slab[0] > self.near[1] && !self.alternate(&across, slab, window) {
                return false;
            }
        }
        true
    }

    /// Whether the way across `sides` between two heights goes in and out by
    /// turns, all the way up: whether it does so half way, and no two of them,
    /// each straight between the two, change places. Within a window, what lies
    /// beside it is not asked about, and the turns of the sides that pass before
    /// it are given.
    #[allow(clippy::cast_possible_truncation)]
    fn alternate(&self, sides: &[&Side], slab: &[f64], window: Option<((f64, f64), i32)>) -> bool {
        let middle = 0.5 * (slab[0] + slab[1]);
        let mut ways = Vec::with_capacity(sides.len());
        // How often the loops wind round the place the way starts at.
        let mut inside = window.map_or(0, |(_, passed)| passed);
        for side in sides {
            let mut at = [middle, slab[0], slab[1]].map(|v| side.at(v));
            if let Some(round) = self.period[0] {
                let turns = ((at[0] - self.domain[0].0) / round).floor();
                at = at.map(|u| turns.mul_add(-round, u));
                inside -= side.turn * turns as i32;
            }
            ways.push((at, side.turn));
        }
        ways.compact_sort_by(|a, b| a.0[0].total_cmp(&b.0[0]));
        ways.iter().enumerate().all(|(i, &(at, turn))| {
            inside += turn;
            let to_next = |k: usize| match (ways.get(i + 1), self.period[0]) {
                (Some((after, _)), _) => after[k] - at[k],
                (None, Some(round)) => ways[0].0[k] + round - at[k],
                (None, None) => f64::INFINITY,
            };
            let beside = window.is_some_and(|((least, most), _)| {
                at[0] > most || ways.get(i + 1).is_some_and(|(after, _)| after[0] < least)
            });
            // Sides that lie on one another all the way up are crossed at once.
            let near = self.near[0];
            let gaps = [to_next(1), to_next(2)];
            gaps.iter().all(|gap| *gap >= -near)
                && (beside || gaps.iter().all(|gap| *gap <= near) || (0..=1).contains(&inside))
        })
    }
}

/// A face's reading on its own boundary, when it can be taken: the outer loop
/// first in `traces`, then its holes. `None` leaves the face to the trimmed
/// rule.
pub(super) fn integrate<const AREA_ONLY: bool>(
    topo: &Topology,
    surface: &NurbsSurface,
    period: [Option<f64>; 2],
    traces: &[Trace],
    rule: IntegrationRule<'_>,
    sign: f64,
) -> Result<Option<FaceContribution>, CheckError> {
    let Some(start) = traces.first().and_then(|trace| trace.stations.first()) else {
        return Ok(None);
    };
    let mut carrier = Carrier::new(surface, period);
    let (centre, _) = carrier.read(start.at);
    // The moments take products of three lengths and an area. Whether they stay
    // in range is asked alike of every request.
    let away = Point3::new(centre.x(), centre.y(), centre.z()) - rule.reference;
    if !(carrier.size > 1.0 / FARTHEST && carrier.size.max(away.length()) < FARTHEST) {
        return Ok(None);
    }
    if !nested(traces, carrier.domain, period) {
        return Ok(None);
    }
    let mut reach = 0.0_f64;
    for station in traces.iter().flat_map(|trace| &trace.stations) {
        reach = reach.max((carrier.read(station.at).0 - centre).length());
    }
    carrier.points = 0;
    let blur = 4.0 * f64::EPSILON * (1.0 + centre.length() / reach.max(f64::MIN_POSITIVE));
    let mut reader = Reader {
        carrier,
        slopes: Slopes::new(),
        centre: Point3::new(centre.x(), centre.y(), centre.z()),
        reach,
        blur,
        rule,
    };
    let mut total = Vec::new();
    for (i, trace) in traces.iter().enumerate() {
        let Some(columns) = trace.columns(&reader.carrier, i == 0) else {
            return Ok(None);
        };
        let Some(pieces) = trace.pieces() else {
            return Ok(None);
        };
        let mut paths = Vec::with_capacity(trace.edges.len());
        for walked in &trace.edges {
            let edge = topo.edge(walked.edge)?;
            paths.push(Path {
                curve: edge.curve(),
                ends: (
                    topo.vertex(edge.start())?.point(),
                    topo.vertex(edge.end())?.point(),
                ),
            });
        }
        total.push((columns, pieces, paths));
    }
    let mut ways = Vec::with_capacity(total.len());
    for (columns, pieces, paths) in &total {
        let Some(loop_ways) = reader.ways(pieces, paths) else {
            return Ok(None);
        };
        ways.push((*columns, loop_ways));
    }
    let mut panels = Vec::new();
    for (columns, loop_ways) in &ways {
        let Some(more) = reader.panels(loop_ways, *columns) else {
            return Ok(None);
        };
        panels.extend(more);
    }
    let Some((reading, apart)) = reader.settle(panels) else {
        return Ok(None);
    };
    let sums = &reading.asked;
    if !(sums.area > 0.0 && sums.vol.is_finite()) {
        return Ok(None);
    }
    if let Some(sink) = rule.boundary {
        let certificate = FittedBoundaryReading {
            span_disagreement: apart.volume,
            // Twice, for what the edge stands off between the points read.
            closure_allowance: 2.0 * reading.off,
        };
        sink.set(Some(ReadingCertificate::Followed(
            certificate,
            apart.vector_area,
        )));
    }
    if AREA_ONLY {
        let area = Accumulator {
            area: sums.area,
            ..Accumulator::default()
        };
        return Ok(Some(area.finish(sign)));
    }
    rule.record_flux(sums.flux(sign));
    Ok(Some(sums.finish(sign)))
}

impl Reader<'_> {
    /// A loop's pieces with their ends on the carrier, and a straight way
    /// wherever one does not end where the next starts.
    fn ways<'a>(&mut self, pieces: &'a [Piece], paths: &'a [Path<'a>]) -> Option<Vec<Way<'a>>> {
        let mut ways = Vec::with_capacity(2 * pieces.len());
        // Where each starts and ends, `None` at a pole.
        let mut ends = Vec::with_capacity(pieces.len());
        for piece in pieces {
            match piece {
                Piece::Edge(run) => {
                    let path = &paths[run.edge];
                    let last = run.samples.len() - 1;
                    let mut end = |i: usize| match run.samples[i] {
                        (t, Some(_)) => self.place(path, run, t).map(|(at, _)| Some(at)),
                        (_, None) => Some(None),
                    };
                    let (from, to) = (end(0)?, end(last)?);
                    ends.push((from, to));
                    ways.push(match (from, to) {
                        (Some(a), Some(b)) if run.side => Way::Straight(a, b),
                        _ => Way::Edge(path, run),
                    });
                }
                Piece::Straight(a, b) => {
                    ends.push((Some(*a), Some(*b)));
                    ways.push(Way::Straight(*a, *b));
                }
            }
        }
        for i in 0..pieces.len() {
            let (Some(a), Some(b)) = (ends[i].1, ends[(i + 1) % pieces.len()].0) else {
                continue;
            };
            if a.map(f64::to_bits) != b.map(f64::to_bits) {
                ways.push(Way::Straight(a, b));
            }
        }
        Some(ways)
    }
}
