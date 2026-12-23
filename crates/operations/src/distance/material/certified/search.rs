//! The global minimum between two boundaries by branch and bound.
//!
//! A nearest pair of points lies on a pair of strata: a face interior, an
//! edge or a vertex of each boundary. On its strata it is stationary, so a
//! pair of cells is dropped when its lower bound cannot beat the best proven
//! pair, or when no displacement between the cells is square to both. Some
//! pairs of strata need no search at all, because a nearest pair on them can
//! slide without changing its length until it meets another stratum: along a
//! common ruling, along a plane, or round a common axis.
//!
//! The upper bound is a pair of evaluated points, each proven on its own
//! trimmed face, edge or vertex. The answer is that pair, once every cell
//! left bounds the distance from below by no less than its length minus the
//! accuracy.

use remus_check::certified::model::{Id, Model, axis};
use remus_check::certified::shape::{
    Axis, Carrier, Curve, NONE, PARALLEL, Piece, Span, State, Surface, Vec2, ZERO,
};
use remus_math::vec::Vec3;
use std::cmp::Ordering;
use std::collections::BinaryHeap;

/// Accuracy of a certified gap: a quarter of the linear tolerance.
pub(super) const ACCURACY: f64 = 2.5e-8;
/// The bound must also reach this share of the gap, so a short gap is still
/// proven to be one.
const SHARE: f64 = 0.75;
/// Pairs of cells one query may bound.
const BUDGET: usize = 400_000;

/// The reach of two cells below which cutting them on settles nothing.
const HOPELESS: f64 = 1e-3 * ACCURACY;

pub(super) struct Found {
    /// Between the two points.
    pub(super) distance: f64,
    pub(super) a: Vec3,
    pub(super) b: Vec3,
    /// The pieces and chart places of the two points.
    pub(super) on: [(Id, Vec2); 2],
}

/// How a pair of strata is searched.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Rule {
    /// Every nearest pair slides onto another pair of strata.
    Skip,
    /// The same, except where the two meet: only a common point is sought.
    Meet,
    Full,
    /// Turning about the common axis brings any nearest pair to one azimuth
    /// of the first (or second) face.
    SliceA,
    SliceB,
}

struct Pair {
    p: Id,
    q: Id,
    meet: bool,
    floor: f64,
    pops: u32,
}

struct Item {
    lower: f64,
    near: f64,
    pair: u32,
    a: u32,
    b: u32,
}

impl PartialEq for Item {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Item {}
impl PartialOrd for Item {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Item {
    /// The least bound first, then the nearest centres, then a fixed order.
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .lower
            .total_cmp(&self.lower)
            .then_with(|| other.near.total_cmp(&self.near))
            .then_with(|| (other.pair, other.a, other.b).cmp(&(self.pair, self.a, self.b)))
    }
}

/// The displacement between two cells.
struct Gap {
    c: Vec3,
    g: [Vec3; 4],
}

impl Gap {
    fn new(p: &Span, q: &Span) -> Self {
        Self {
            c: p.c - q.c,
            g: [p.a, p.b, -q.a, -q.b],
        }
    }

    /// Certified: along any unit `n` every displacement reaches at least
    /// `n·c` less what the generators and remainders take back.
    fn along(&self, n: Vec3, p: &Span, q: &Span) -> f64 {
        n.dot(self.c) - self.g.iter().map(|g| n.dot(*g).abs()).sum::<f64>() - p.err(n) - q.err(n)
    }

    fn lower(&self, p: &Span, q: &Span) -> f64 {
        // Coordinate descent on the box; only the direction it finds counts.
        let mut s = [0.0_f64; 4];
        let mut r = self.c;
        let squares = self.g.map(|g| g.dot(g));
        for _ in 0..10 {
            let mut moved = 0.0_f64;
            for i in 0..4 {
                if squares[i] <= 0.0 {
                    continue;
                }
                let t = (s[i] - r.dot(self.g[i]) / squares[i]).clamp(-1.0, 1.0);
                let step = t - s[i];
                if step != 0.0 {
                    r += self.g[i] * step;
                    s[i] = t;
                    moved = moved.max(step.abs());
                }
            }
            if moved < 1e-6 {
                break;
            }
        }
        let mut best = 0.0_f64;
        let length = r.length();
        if length > 0.0 {
            best = self.along(r * (1.0 / length), p, q);
        }
        // Where a remainder rules, its own plane is the better witness, and
        // where the affine patches overlap, so are their normals.
        let apart = best > 0.0;
        let mut offer = |n: Vec3| {
            let n = if n.dot(self.c) < 0.0 { -n } else { n };
            best = best.max(self.along(n, p, q));
        };
        for span in [p, q] {
            if span.er > 0.0 {
                offer(span.z);
            }
            if (!apart || span.er == 0.0)
                && let Some(n) = remus_check::certified::shape::unit(span.a.cross(span.b))
            {
                offer(n);
            }
        }
        best.max(0.0)
    }

    /// Whether some displacement between the cells may be square to every
    /// tangent of both.
    fn stationary(&self, a: (&Piece, u32), b: (&Piece, u32), round: f64) -> bool {
        let (na, nb) = (&a.0.nodes[a.1 as usize], &b.0.nodes[b.1 as usize]);
        let (p, q) = (&na.span, &nb.span);
        let most = self.c.length() + p.reach() + q.reach();
        let tangents = na.tangents[..a.0.dims]
            .iter()
            .chain(&nb.tangents[..b.0.dims]);
        for tangent in tangents {
            let t = tangent.dir;
            let spread = self.g.iter().map(|g| t.dot(*g).abs()).sum::<f64>()
                + p.err(t)
                + q.err(t)
                + tangent.slack * most
                // Of the displacement, and of a tangent that is itself a
                // difference of stored coordinates.
                + round * (t.length() + most);
            if self.c.dot(t).abs() > spread {
                return false;
            }
        }
        true
    }
}

fn parallel(a: Vec3, b: Vec3) -> Option<f64> {
    let sin = a.cross(b).length();
    (sin <= PARALLEL).then_some(sin)
}

fn square(a: Vec3, b: Vec3) -> Option<f64> {
    let cos = a.dot(b).abs();
    (cos <= PARALLEL).then_some(cos)
}

/// How far from common the axes of two pieces are, if they are common.
fn coaxial(a: Axis, b: Axis, size: f64) -> Option<f64> {
    let off = |o: Vec3, (c, z): (Vec3, Vec3)| {
        let w = o - c;
        let off = (w - z * w.dot(z)).length();
        (off <= PARALLEL * (1.0 + size)).then_some(off)
    };
    match (a, b) {
        (Axis::Line(o, z), Axis::Line(c, w)) => Some(parallel(z, w)? * size + off(o, (c, w))?),
        (Axis::Line(o, z), Axis::Centre(c)) | (Axis::Centre(c), Axis::Line(o, z)) => off(c, (o, z)),
        (Axis::Line(_, z), Axis::Normal(n)) | (Axis::Normal(n), Axis::Line(_, z)) => {
            Some(parallel(z, n)? * size)
        }
        (Axis::None, _)
        | (_, Axis::None)
        | (Axis::Normal(_) | Axis::Centre(_), Axis::Normal(_) | Axis::Centre(_)) => None,
    }
}

fn line(piece: &Piece) -> Option<Vec3> {
    match &piece.carrier {
        Carrier::Curve(Curve::Line(p, q)) => remus_check::certified::shape::unit(*q - *p),
        Carrier::Curve(_) | Carrier::Surface(_) => None,
    }
}

fn plane(piece: &Piece) -> Option<Vec3> {
    match &piece.carrier {
        Carrier::Surface(Surface::Plane { n, .. }) => Some(*n),
        Carrier::Curve(_) | Carrier::Surface(_) => None,
    }
}

fn ruled(piece: &Piece) -> bool {
    match &piece.carrier {
        Carrier::Surface(s) => s.ruled(),
        Carrier::Curve(_) => false,
    }
}

/// The rule for a pair and what its argument may be off by.
fn rule(p: &Piece, q: &Piece, size: f64) -> (Rule, f64) {
    if p.dims < q.dims {
        let (rule, slack) = rule(q, p, size);
        let rule = match rule {
            Rule::SliceA => Rule::SliceB,
            Rule::SliceB => Rule::SliceA,
            Rule::Skip | Rule::Meet | Rule::Full => rule,
        };
        return (rule, slack);
    }
    let reach = 4.0 * size;
    match (p.dims, q.dims) {
        (2, 2) => {
            let (m, n) = (plane(p), plane(q));
            if m.is_some() && n.is_some() {
                return (Rule::Skip, 0.0);
            }
            let slide = match (m, n, p.ruling, q.ruling) {
                (Some(n), _, _, Some(r)) | (_, Some(n), Some(r), _) => square(n, r),
                (_, _, Some(r), Some(t)) => parallel(r, t),
                _ => None,
            };
            if let Some(tilt) = slide {
                return (Rule::Skip, tilt * reach);
            }
            // A plane and a ruled surface part of which it cuts meet in a
            // curve with one point on every ruling: it runs on to an edge of
            // either, or across a seam or a drawn ruling.
            if (m.is_some() && ruled(q)) || (n.is_some() && ruled(p)) {
                return (Rule::Skip, 0.0);
            }
            let (a, b) = (axis(p), axis(q));
            if let Some(off) = coaxial(a, b, reach) {
                // The azimuth is a chart parameter only about the chart's
                // own axis.
                let rule = if matches!(a, Axis::Line(..)) {
                    Rule::SliceA
                } else {
                    Rule::SliceB
                };
                return (rule, 2.0 * off);
            }
        }
        (2, 1) => {
            if let Some(d) = line(q) {
                let slide = match (plane(p), p.ruling) {
                    (Some(n), _) => square(n, d),
                    (None, Some(r)) => parallel(r, d),
                    (None, None) => None,
                };
                if let Some(tilt) = slide {
                    return (Rule::Skip, tilt * reach);
                }
                if plane(p).is_some() {
                    return (Rule::Meet, 0.0);
                }
            }
            if let (Some(n), Some(m)) = (plane(p), q.flat)
                && let Some(tilt) = parallel(n, m)
            {
                return (Rule::Skip, tilt * reach);
            }
            if let Some(off) = coaxial(axis(p), axis(q), reach) {
                return (Rule::Skip, 2.0 * off);
            }
        }
        (1, 1) => {
            if let (Some(d), Some(e)) = (line(p), line(q))
                && let Some(tilt) = parallel(d, e)
            {
                return (Rule::Skip, tilt * reach);
            }
            if let Some(off) = coaxial(axis(p), axis(q), reach) {
                return (Rule::Skip, 2.0 * off);
            }
        }
        _ => {}
    }
    (Rule::Full, 0.0)
}

/// A point, line or circle every point of the carrier is one distance from.
#[derive(Clone, Copy)]
enum Spine {
    Point(Vec3),
    Line(Vec3, Vec3),
    Circle(Vec3, Vec3, f64),
}

fn spine(piece: &Piece) -> Option<(Spine, f64)> {
    #[allow(clippy::float_cmp)] // A stored circle has one radius.
    match &piece.carrier {
        Carrier::Surface(Surface::Sphere { frame, r }) => Some((Spine::Point(frame.o), *r)),
        Carrier::Surface(Surface::Cylinder { frame, r }) => {
            Some((Spine::Line(frame.o, frame.z), *r))
        }
        Carrier::Surface(Surface::Torus { frame, big, small }) if big >= small => {
            Some((Spine::Circle(frame.o, frame.z, *big), *small))
        }
        Carrier::Curve(Curve::Point(p)) => Some((Spine::Point(*p), 0.0)),
        Carrier::Curve(Curve::Line(p, q)) => Some((
            Spine::Line(*p, remus_check::certified::shape::unit(*q - *p)?),
            0.0,
        )),
        Carrier::Curve(Curve::Ellipse { frame, a, b }) if a == b => {
            Some((Spine::Circle(frame.o, frame.z, *a), 0.0))
        }
        Carrier::Surface(_) | Carrier::Curve(_) => None,
    }
}

/// Least and greatest distance of the points of `b` from `a`, and what
/// they may be off by for each unit of length because two directions are not
/// quite parallel.
fn spread(a: Spine, b: Spine) -> (f64, f64, f64) {
    let split = |w: Vec3, z: Vec3| {
        let along = w.dot(z);
        (along.abs(), (w - z * along).length())
    };
    let all = (0.0, f64::INFINITY, 0.0);
    match (a, b) {
        (Spine::Point(p), Spine::Point(q)) => ((p - q).length(), (p - q).length(), 0.0),
        (Spine::Point(p), Spine::Line(o, z)) => (split(p - o, z).1, f64::INFINITY, 0.0),
        (Spine::Point(p), Spine::Circle(o, z, r)) => {
            let (h, rho) = split(p - o, z);
            (h.hypot(rho - r), h.hypot(rho + r), 0.0)
        }
        (Spine::Line(o, z), Spine::Point(p)) => {
            let d = split(p - o, z).1;
            (d, d, 0.0)
        }
        (Spine::Line(o, z), Spine::Line(c, w)) => {
            let (n, off) = (z.cross(w), c - o);
            if let Some(sin) = parallel(z, w) {
                let d = split(off, z).1;
                (d, d, sin)
            } else {
                // The common normal loses digits as the lines close up.
                let sin = n.length();
                let loss = 32.0 * f64::EPSILON * off.length() / sin;
                ((off.dot(n) / sin).abs() - loss, f64::INFINITY, 0.0)
            }
        }
        (Spine::Line(o, z), Spine::Circle(c, w, r)) => parallel(z, w).map_or(all, |sin| {
            let rho = split(c - o, z).1;
            ((rho - r).abs(), rho + r, sin)
        }),
        (Spine::Circle(o, z, r), Spine::Point(p)) => {
            let (h, rho) = split(p - o, z);
            let d = h.hypot(rho - r);
            (d, d, 0.0)
        }
        (Spine::Circle(o, z, r), Spine::Circle(c, w, s)) => {
            let (h, off) = split(c - o, z);
            match parallel(z, w) {
                Some(sin) if off <= PARALLEL * (1.0 + r) => {
                    let d = h.hypot(r - s);
                    (d - off, d + off, sin)
                }
                _ => all,
            }
        }
        (Spine::Circle(..), Spine::Line(..)) => all,
    }
}

/// How far apart two flat pieces in parallel planes lie across the planes.
/// Equal rims face to face are nearest all along, right at this distance. The
/// cells' own reach along the normal is read, so it need only be close.
fn slab(p: &Piece, q: &Piece) -> f64 {
    let level = |piece: &Piece| plane(piece).or(piece.flat);
    let (Some(n), Some(m)) = (level(p), level(q)) else {
        return 0.0;
    };
    if n.cross(m).length() > 1e-6 {
        return 0.0;
    }
    let reach = |piece: &Piece| {
        piece
            .roots
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &root| {
                let span = &piece.nodes[root as usize].span;
                let r = span.a.dot(n).abs() + span.b.dot(n).abs() + span.err(n);
                (lo.min(span.c.dot(n) - r), hi.max(span.c.dot(n) + r))
            })
    };
    let (a, b) = (reach(p), reach(q));
    (a.0 - b.1).max(b.0 - a.1).max(0.0)
}

/// The least distance between the whole carriers, where it has a closed form.
fn floor(p: &Piece, q: &Piece, size: f64) -> f64 {
    let (Some((a, r)), Some((b, s))) = (spine(p), spine(q)) else {
        return slab(p, q);
    };
    let one = |a: Spine, r: f64, b: Spine, s: f64| {
        let (lo, hi, tilt) = spread(a, b);
        (lo - r - s).max(r - hi - s) - 4.0 * tilt * size
    };
    one(a, r, b, s).max(one(b, s, a, r)).max(0.0)
}

/// A piece's reach from the pair's origin.
fn ball(piece: &Piece) -> (Vec3, f64) {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for &root in &piece.roots {
        let span = &piece.nodes[root as usize].span;
        let r = span.reach();
        for k in 0..3 {
            lo[k] = lo[k].min(span.c.0[k] - r);
            hi[k] = hi[k].max(span.c.0[k] + r);
        }
    }
    let (lo, hi) = (
        Vec3::new(lo[0], lo[1], lo[2]),
        Vec3::new(hi[0], hi[1], hi[2]),
    );
    ((lo + hi) * 0.5, (hi - lo).length() * 0.5)
}

struct Search<'a> {
    a: &'a mut Model,
    b: &'a mut Model,
    round: f64,
    best: Option<Found>,
    heap: BinaryHeap<Item>,
    pairs: Vec<Pair>,
    spent: usize,
}

/// Why a search ended.
pub(super) enum Outcome {
    /// The boundaries are proven apart, and these are their nearest points.
    Apart(Found),
    /// These points are nearer than rounding tells apart. That is as good
    /// as the distance, and proves neither contact nor a gap.
    Near(Found),
    /// The bounds did not meet.
    Open,
}

/// The rounding charged to every bound.
pub(super) fn rounding(a: &Model, b: &Model) -> f64 {
    64.0 * f64::EPSILON * (a.size + b.size)
}

/// The nearest points of two boundaries.
pub(super) fn nearest(a: &mut Model, b: &mut Model) -> Outcome {
    let round = rounding(a, b);
    if !(round.is_finite() && round <= 0.1 * ACCURACY) {
        return Outcome::Open;
    }
    let mut search = Search {
        a,
        b,
        round,
        best: None,
        heap: BinaryHeap::new(),
        pairs: Vec::new(),
        spent: 0,
    };
    search.run()
}

impl Search<'_> {
    fn upper(&self) -> f64 {
        self.best.as_ref().map_or(f64::INFINITY, |f| f.distance)
    }

    /// Cells at or above this cannot change the answer.
    fn bar(&self) -> f64 {
        let upper = self.upper();
        (upper - ACCURACY).max(SHARE * upper)
    }

    /// Whether two cells far below the accuracy still lie nearer than any
    /// proven pair: their points cannot be proven, however finely they are cut.
    fn hopeless(&self, item: &Item) -> bool {
        let pair = &self.pairs[item.pair as usize];
        let (p, q) = (self.a.piece(pair.p), self.b.piece(pair.q));
        let (s, t) = (&p.nodes[item.a as usize], &q.nodes[item.b as usize]);
        s.span.reach() + t.span.reach() <= HOPELESS
    }

    fn touching(&self) -> bool {
        self.upper() <= self.round
    }

    fn offer(&mut self, a: Vec3, b: Vec3, on: [(Id, Vec2); 2]) {
        let distance = (a - b).length();
        if distance < self.upper() {
            self.best = Some(Found { distance, a, b, on });
        }
    }

    fn finish(&mut self) -> Outcome {
        match self.best.take() {
            Some(found) if found.distance <= self.round => Outcome::Near(found),
            Some(found) => Outcome::Apart(found),
            None => Outcome::Open,
        }
    }

    fn run(&mut self) -> Outcome {
        let points = |model: &Model| -> Vec<(Id, Vec3)> {
            model
                .vertices
                .iter()
                .enumerate()
                .filter(|(_, v)| v.proven)
                .map(|(i, v)| (Id::Vertex(i), v.nodes[0].span.c))
                .collect()
        };
        let (va, vb) = (points(self.a), points(self.b));
        for &(i, p) in &va {
            for &(j, q) in &vb {
                self.offer(p, q, [(i, [0.0; 2]), (j, [0.0; 2])]);
            }
        }
        if self.touching() {
            return self.finish();
        }
        let Some(slack) = self.seed() else {
            return if self.touching() {
                self.finish()
            } else {
                Outcome::Open
            };
        };
        while let Some(item) = self.heap.pop() {
            if item.lower >= self.bar() {
                break;
            }
            if self.spent > BUDGET || self.hopeless(&item) {
                return Outcome::Open;
            }
            self.expand(&item);
            if self.touching() {
                return self.finish();
            }
        }
        // Every cell left is at the bar or above it. What the sliding
        // arguments may be off by comes off that, and so does how far the
        // stored edges stray from their faces: a face's own edge stands that
        // far from where its trim ends. A gap must be longer than both.
        let stray = slack + self.a.stray + self.b.stray;
        if slack <= ACCURACY && self.bar() > stray + self.round {
            self.finish()
        } else {
            Outcome::Open
        }
    }

    /// Queue every pair of strata that needs a search.
    #[allow(clippy::cast_possible_truncation)]
    fn seed(&mut self) -> Option<f64> {
        let size = self.a.size + self.b.size;
        let ids: [Vec<Id>; 2] = [self.a.ids().collect(), self.b.ids().collect()];
        let balls = [
            ids[0]
                .iter()
                .map(|&i| ball(self.a.piece(i)))
                .collect::<Vec<_>>(),
            ids[1]
                .iter()
                .map(|&i| ball(self.b.piece(i)))
                .collect::<Vec<_>>(),
        ];
        // Nearest pairs first, so a good upper bound spares the rest.
        let mut order = Vec::new();
        for (i, &(c, r)) in balls[0].iter().enumerate() {
            for (j, &(d, s)) in balls[1].iter().enumerate() {
                let apart = (c - d).length() - r - s - self.round;
                if apart < self.bar() {
                    order.push((apart, i as u32, j as u32));
                }
            }
        }
        if order.len() > 4 * BUDGET {
            return None;
        }
        remus_math::compact_sort::CompactSort::compact_sort_by(order.as_mut_slice(), |a, b| {
            a.0.total_cmp(&b.0)
        });
        let mut slack = 0.0_f64;
        for (apart, i, j) in order {
            let (p, q) = (ids[0][i as usize], ids[1][j as usize]);
            if apart >= self.bar() {
                continue;
            }
            let (pa, pb) = (self.a.piece(p), self.b.piece(q));
            if (self.a.drawn(p) && plane(pb).is_none()) || (self.b.drawn(q) && plane(pa).is_none())
            {
                continue;
            }
            let (rule, off) = rule(pa, pb, size);
            let off = off + 4.0 * (pa.loose + pb.loose);
            slack = slack.max(if rule == Rule::Full { 0.0 } else { off });
            if rule == Rule::Skip || (pa.dims == 0 && pb.dims == 0 && pa.proven && pb.proven) {
                continue;
            }
            let floor = (floor(pa, pb, size) - self.round).max(0.0);
            let meet = rule == Rule::Meet;
            if floor >= self.bar() || (meet && floor > self.round) {
                continue;
            }
            let index = self.pairs.len() as u32;
            self.pairs.push(Pair {
                p,
                q,
                meet,
                floor,
                pops: 0,
            });
            let roots_a = Self::roots(self.a, p, rule == Rule::SliceA);
            let roots_b = Self::roots(self.b, q, rule == Rule::SliceB);
            for &x in &roots_a {
                for &y in &roots_b {
                    self.queue(index, x, y);
                }
            }
            if self.spent > BUDGET {
                return None;
            }
            // A cheap descent from the first few pairs.
            if self.pairs.len() <= 64 {
                self.descend(index, roots_a[0], roots_b[0]);
                if self.touching() {
                    return None;
                }
            }
        }
        Some(slack)
    }

    /// The cells a search starts from: all of a piece, or one azimuth.
    fn roots(model: &mut Model, id: Id, slice: bool) -> Vec<u32> {
        let roots = model.piece(id).roots.clone();
        let Id::Face(i) = id else {
            return roots;
        };
        if !slice {
            return roots;
        }
        let piece = &mut model.faces[i];
        let (mut lo, mut hi) = (piece.lo, piece.hi);
        lo[0] = 0.4;
        hi[0] = 0.4;
        vec![piece.push(lo, hi, State::Maybe, None)]
    }

    fn queue(&mut self, pair: u32, x: u32, y: u32) {
        self.spent += 1;
        let info = &self.pairs[pair as usize];
        let (p, q) = (self.a.piece(info.p), self.b.piece(info.q));
        let (s, t) = (&p.nodes[x as usize].span, &q.nodes[y as usize].span);
        let gap = Gap::new(s, t);
        let near = gap.c.length();
        // Balls first: most pairs of cells are far apart.
        let coarse = near - s.reach() - t.reach() - self.round;
        let bar = self.bar();
        if coarse >= bar || (info.meet && coarse > 0.0) {
            return;
        }
        let lower = (gap.lower(s, t) - self.round).max(info.floor);
        if lower >= bar || (info.meet && lower > 0.0) {
            return;
        }
        if !gap.stationary((p, x), (q, y), self.round) {
            return;
        }
        self.heap.push(Item {
            lower,
            near,
            pair,
            a: x,
            b: y,
        });
    }

    fn expand(&mut self, item: &Item) {
        let pair = &mut self.pairs[item.pair as usize];
        pair.pops += 1;
        let (p, q, pops) = (pair.p, pair.q, pair.pops);
        // A descent costs as much as many bounds, and most pairs are done
        // after one or two.
        if pops >= 4 && pops.is_power_of_two() {
            self.descend(item.pair, item.a, item.b);
            if self.touching() || item.lower >= self.bar() {
                return;
            }
        }
        let (s, t) = (
            &self.a.piece(p).nodes[item.a as usize],
            &self.b.piece(q).nodes[item.b as usize],
        );
        if s.state == State::Inside
            && t.state == State::Inside
            && self.a.piece(p).proven
            && self.b.piece(q).proven
            // A drawn ruling runs off its face, whatever its cells say.
            && !self.a.drawn(p)
            && !self.b.drawn(q)
        {
            let (x, y) = (s.span.c, t.span.c);
            let on = [(p, s.centre()), (q, t.centre())];
            // The centres of a Bézier cell are not points of the surface.
            if s.net.is_none() && t.net.is_none() {
                self.offer(x, y, on);
            }
        }
        // Curvature costs a bound more than a flat extent of the same size.
        let cost = |dims: usize, span: &Span| {
            if dims == 0 {
                -1.0
            } else {
                span.a.length() + span.b.length() + 4.0 * (span.er + span.ez)
            }
        };
        let (s, t) = (
            &self.a.piece(p).nodes[item.a as usize].span,
            &self.b.piece(q).nodes[item.b as usize].span,
        );
        let first = cost(self.a.piece(p).dims, s) >= cost(self.b.piece(q).dims, t);
        let kids = if first {
            self.a.split(p, item.a).map(|k| (k, item.b))
        } else {
            self.b.split(q, item.b).map(|k| (item.a, k))
        };
        for (x, y) in kids {
            if x != NONE && y != NONE {
                self.queue(item.pair, x, y);
            }
        }
    }

    /// Descend from the centres of two cells and offer the pair it ends at,
    /// if both points are proven on their pieces.
    fn descend(&mut self, pair: u32, x: u32, y: u32) {
        let (p, q) = (self.pairs[pair as usize].p, self.pairs[pair as usize].q);
        let (pa, pb) = (self.a.piece(p), self.b.piece(q));
        if !pa.proven || !pb.proven {
            return;
        }
        let at = [pa.nodes[x as usize].centre(), pb.nodes[y as usize].centre()];
        let Some((at, points)) = descend(pa, pb, at) else {
            return;
        };
        if (points[0] - points[1]).length() < self.upper()
            && self.a.holds(p, at[0])
            && self.b.holds(q, at[1])
        {
            self.offer(points[0], points[1], [(p, at[0]), (q, at[1])]);
        }
    }
}

/// Newton's method on half the squared distance, damped until it descends.
/// It only proposes a pair of points.
fn descend(a: &Piece, b: &Piece, start: [Vec2; 2]) -> Option<([Vec2; 2], [Vec3; 2])> {
    let bounded = |piece: &Piece, at: Vec2| -> Vec2 {
        match &piece.carrier {
            Carrier::Curve(_) | Carrier::Surface(Surface::Nurbs(_)) => {
                [0, 1].map(|i| at[i].clamp(piece.lo[i], piece.hi[i]))
            }
            Carrier::Surface(_) => at,
        }
    };
    let mut at = [bounded(a, start[0]), bounded(b, start[1])];
    let (mut j, mut k) = (a.jet(at[0]), b.jet(at[1]));
    let mut value = (j.p - k.p).length_squared();
    let mut damping = 1e-6;
    let dims = [a.dims, b.dims];
    let n = dims[0] + dims[1];
    for _ in 0..80 {
        if n == 0 || value == 0.0 {
            break;
        }
        let d = j.p - k.p;
        let mut columns = [ZERO; 4];
        columns[..dims[0]].copy_from_slice(&j.d[..dims[0]]);
        for i in 0..dims[1] {
            columns[dims[0] + i] = -k.d[i];
        }
        let mut slope = [0.0; 4];
        let mut gram = [[0.0; 4]; 4];
        for r in 0..n {
            slope[r] = d.dot(columns[r]);
            for c in 0..n {
                gram[r][c] = columns[r].dot(columns[c]);
            }
        }
        let mut full = gram;
        for r in 0..dims[0] {
            for c in 0..dims[0] {
                full[r][c] += d.dot(j.dd[r + c]);
            }
        }
        for r in 0..dims[1] {
            for c in 0..dims[1] {
                full[dims[0] + r][dims[0] + c] -= d.dot(k.dd[r + c]);
            }
        }
        let mut better = None;
        'damp: for _ in 0..12 {
            for matrix in [&full, &gram] {
                let mut m = *matrix;
                for i in 0..n {
                    m[i][i] += damping * gram[i][i].max(f64::MIN_POSITIVE);
                }
                let Some(step) = solve(m, slope, n) else {
                    continue;
                };
                let mut next = at;
                for i in 0..dims[0] {
                    next[0][i] -= step[i];
                }
                for i in 0..dims[1] {
                    next[1][i] -= step[dims[0] + i];
                }
                next = [bounded(a, next[0]), bounded(b, next[1])];
                let (jn, kn) = (a.jet(next[0]), b.jet(next[1]));
                let v = (jn.p - kn.p).length_squared();
                if v < value {
                    better = Some((next, jn, kn, v));
                    break 'damp;
                }
            }
            damping = (damping * 16.0).max(1e-12);
        }
        let Some((next, jn, kn, v)) = better else {
            break;
        };
        damping *= 0.05;
        let gained = value - v;
        (at, j, k) = (next, jn, kn);
        value = v;
        if gained <= 1e-16 * value {
            break;
        }
    }
    let finite = |p: Vec3| p.0.iter().all(|x| x.is_finite());
    (finite(j.p) && finite(k.p)).then_some((at, [j.p, k.p]))
}

/// Solve a small symmetric positive definite system by Cholesky.
fn solve(mut m: [[f64; 4]; 4], rhs: [f64; 4], n: usize) -> Option<[f64; 4]> {
    for i in 0..n {
        for j in 0..=i {
            let mut sum = m[i][j];
            for k in 0..j {
                sum -= m[i][k] * m[j][k];
            }
            if i == j {
                if sum <= 0.0 || !sum.is_finite() {
                    return None;
                }
                m[i][i] = sum.sqrt();
            } else {
                m[i][j] = sum / m[j][j];
            }
        }
    }
    let mut x = rhs;
    for i in 0..n {
        for k in 0..i {
            x[i] -= m[i][k] * x[k];
        }
        x[i] /= m[i][i];
    }
    for i in (0..n).rev() {
        for k in i + 1..n {
            x[i] -= m[k][i] * x[k];
        }
        x[i] /= m[i][i];
    }
    x[..n].iter().all(|v| v.is_finite()).then_some(x)
}
