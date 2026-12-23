//! Certified chart membership on a trimmed analytic face.
//!
//! The face's boundary edges are read in the carrier's chart as chains of
//! boxes, each certain to hold its part of the edge's projection, and halved
//! only where a question needs it. Every edge end is read at its stored
//! vertex, so neighbouring chains join in one closed curve whatever an edge
//! strays from its vertex. A box is homogeneous when no boundary box meets
//! it. A point's side is read along a chart line from it:
//!
//! * on a plane, cylinder or cone the line leaves every bounded face, so the
//!   parity of the crossings decides;
//! * on a sphere or torus it need not, so the first crossing decides. A face
//!   lies left of its loops seen down the carrier's own normal, whether it
//!   is reversed or not. A face whose edges contradict that at their own
//!   midpoints is not trusted at all.
//!
//! An edge its face uses both ways (a seam) bounds nothing. Every undecided
//! reading keeps the cell, or refuses the point.

use super::shape::{NONE, Piece, Span, Surface, Vec2, unit};
use super::spline::{Chart, OPEN};
use remus_math::vec::Vec3;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

/// Halvings of one boundary chain before a reading is given up.
const DEPTH: usize = 56;
/// Boundary boxes one reading may look at.
const WORK: usize = 4096;

/// A chart box: centre and half widths.
#[derive(Clone, Copy, Debug)]
struct Patch {
    c: Vec2,
    h: Vec2,
}

#[derive(Debug)]
pub struct Boundary {
    /// Index of the edge's piece.
    pub edge: usize,
    /// Whether the wire runs it towards increasing parameters.
    pub up: bool,
    /// The stored vertices at its least and greatest parameter.
    pub ends: [Vec3; 2],
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Kind {
    /// The whole carrier, or the whole of a NURBS patch.
    Whole,
    Parity,
    Sided,
    /// The face is somewhere on its carrier; nothing more is certified.
    Superset,
}

#[derive(Debug)]
pub struct Trim {
    pub kind: Kind,
    pub boundary: Vec<Boundary>,
    /// Rounding of a stored coordinate.
    pub round: f64,
    /// The chart of a NURBS carrier, with every boundary edge followed on it.
    pub(super) chart: Option<Chart>,
    /// The most an edge stands off that carrier.
    pub(super) loose: f64,
    /// The chart boxes read so far, by boundary and node.
    patches: Vec<Vec<Option<Patch>>>,
    /// The parts a reading starts from, and boxes of runs of them: each
    /// level holds the union of every [`ARITY`] boxes of the one before.
    parts: Vec<Part>,
    levels: Vec<Vec<Patch>>,
}

const ARITY: usize = 8;

fn periods(surface: &Surface) -> [bool; 2] {
    match surface {
        Surface::Plane { .. } | Surface::Nurbs(_) => [false, false],
        Surface::Cylinder { .. } | Surface::Cone { .. } | Surface::Sphere { .. } => [true, false],
        // A tube that reaches its axis ends there, like a sphere.
        Surface::Torus { big, small, .. } => [true, big > small],
    }
}

fn wrap(angle: f64) -> f64 {
    let turned = angle - TAU * (angle / TAU).round();
    if turned <= -PI { turned + TAU } else { turned }
}

/// The largest turn seen from the origin of a planar box about `(x, y)`.
fn turn(x: f64, y: f64, dx: f64, dy: f64) -> f64 {
    let (far, off) = (x.hypot(y), dx.hypot(dy));
    if off < far {
        // The rounding of the quotient and of the arc sine.
        (off / far).asin() * (1.0 + 1e-12) + 4.0 * f64::EPSILON
    } else {
        PI
    }
}

/// A chart box holding the projection of every point of `span`.
fn chart(surface: &Surface, span: &Span, round: f64) -> Patch {
    let along = |v: Vec3| span.a.dot(v).abs() + span.b.dot(v).abs() + span.err(v) + round;
    let frame = match surface {
        Surface::Plane { o, x, y, .. } => {
            let w = span.c - *o;
            return Patch {
                c: [w.dot(*x), w.dot(*y)],
                h: [along(*x), along(*y)],
            };
        }
        Surface::Nurbs(_) => {
            return Patch {
                c: [0.0; 2],
                h: [f64::INFINITY; 2],
            };
        }
        Surface::Cylinder { frame, .. }
        | Surface::Cone { frame, .. }
        | Surface::Sphere { frame, .. }
        | Surface::Torus { frame, .. } => frame,
    };
    let w = span.c - frame.o;
    let (x, y, height) = (w.dot(frame.x), w.dot(frame.y), w.dot(frame.z));
    let far = x.hypot(y);
    let dz = along(frame.z);
    let (radial, tangent) = if far > 0.0 {
        let e = (frame.x * x + frame.y * y) * (1.0 / far);
        (e, frame.z.cross(e))
    } else {
        (frame.x, frame.y)
    };
    let (dr, dt) = (along(radial), along(tangent));
    let hu = if far > dr {
        dt.atan2(far - dr) * (1.0 + 1e-12) + 4.0 * f64::EPSILON
    } else {
        PI
    };
    let least = (far - dr).max(0.0);
    let most = (far + dr).hypot(dt);
    let (rho, dr) = (least.midpoint(most), 0.5 * (most - least) + round);
    let u = y.atan2(x);
    let (v, hv) = match surface {
        Surface::Cylinder { .. } => (height, dz),
        Surface::Cone { sin, cos, .. } => (
            rho.mul_add(*cos, height * sin),
            dr.mul_add(cos.abs(), dz * sin.abs()),
        ),
        Surface::Sphere { .. } => (height.atan2(rho), turn(rho, height, dr, dz)),
        Surface::Torus { big, .. } => (height.atan2(rho - big), turn(rho - big, height, dr, dz)),
        Surface::Plane { .. } | Surface::Nurbs(_) => (0.0, f64::INFINITY),
    };
    Patch {
        c: [u, v],
        h: [hu, hv],
    }
}

fn still(p: Vec3) -> Span {
    Span {
        c: p,
        a: Vec3::new(0.0, 0.0, 0.0),
        b: Vec3::new(0.0, 0.0, 0.0),
        z: Vec3::new(0.0, 0.0, 1.0),
        er: 0.0,
        ez: 0.0,
    }
}

/// The chart parameters of a point of the carrier.
#[must_use]
pub fn parameters(surface: &Surface, p: Vec3) -> Vec2 {
    chart(surface, &still(p), 0.0).c
}

/// One part of a boundary chain still to read: the piece's node, and which
/// of its ends are the edge's own.
#[derive(Clone, Copy, Debug)]
struct Part {
    curve: usize,
    node: u32,
    depth: usize,
}

/// A crossing of the reading line: its extent along the line and its sense.
struct Crossing {
    from: f64,
    to: f64,
    sense: i32,
    part: Part,
}

struct Reader<'a> {
    trim: &'a mut Trim,
    surface: &'a Surface,
    edges: &'a mut [Piece],
    periodic: [bool; 2],
    work: usize,
    /// Halvings this reading may do.
    most: usize,
}

impl Reader<'_> {
    fn parts(&self) -> Vec<Part> {
        let mut parts = Vec::new();
        for (curve, b) in self.trim.boundary.iter().enumerate() {
            parts.extend(self.edges[b.edge].roots.iter().map(|&node| Part {
                curve,
                node,
                depth: 0,
            }));
        }
        parts
    }

    /// The parts whose box may meet the box `(c, h)`.
    fn near(&mut self, c: Vec2, h: Vec2) -> Vec<Part> {
        if self.trim.levels.is_empty() {
            let parts = self.parts();
            let mut level: Vec<Patch> = parts.iter().map(|&part| self.patch(part)).collect();
            while level.len() > ARITY {
                let next = level.chunks(ARITY).map(|run| self.union(run)).collect();
                self.trim.levels.push(std::mem::replace(&mut level, next));
            }
            self.trim.levels.push(level);
            self.trim.parts = parts;
        }
        let meets = |patch: &Patch| {
            (0..2).all(|axis| {
                self.delta(axis, patch.c[axis], c[axis]).abs() <= patch.h[axis] + h[axis]
            })
        };
        let levels = &self.trim.levels;
        let top = levels.len() - 1;
        let mut stack: Vec<(usize, usize)> = (0..levels[top].len()).map(|i| (top, i)).collect();
        let mut found = Vec::new();
        while let Some((level, i)) = stack.pop() {
            if !meets(&levels[level][i]) {
                continue;
            }
            if level == 0 {
                found.push(self.trim.parts[i]);
            } else {
                let end = ((i + 1) * ARITY).min(levels[level - 1].len());
                stack.extend((i * ARITY..end).map(|k| (level - 1, k)));
            }
        }
        found
    }

    /// A box holding every box of a run.
    fn union(&self, run: &[Patch]) -> Patch {
        let mut out = run[0];
        for axis in 0..2 {
            let c = run[0].c[axis];
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for patch in run {
                let off = self.delta(axis, patch.c[axis], c);
                lo = lo.min(off - patch.h[axis]);
                hi = hi.max(off + patch.h[axis]);
            }
            out.c[axis] = c + lo.midpoint(hi);
            out.h[axis] =
                0.5 * (hi - lo) * (1.0 + 1e-15) + 4.0 * f64::EPSILON * (c.abs() + hi - lo);
        }
        out
    }

    fn delta(&self, axis: usize, a: f64, b: f64) -> f64 {
        if self.periodic[axis] {
            wrap(a - b)
        } else {
            a - b
        }
    }

    /// The chart points of the part's ends. An edge's own ends are its
    /// stored vertices.
    fn ends(&self, part: Part) -> [Vec2; 2] {
        let b = &self.trim.boundary[part.curve];
        let piece = &self.edges[b.edge];
        let node = &piece.nodes[part.node as usize];
        let at = |t: f64, bound: f64, vertex: Vec3, low: bool| {
            let own = if low { t <= bound } else { t >= bound };
            let p = if own { vertex } else { piece.jet([t, 0.0]).p };
            match &self.trim.chart {
                Some(chart) if own => chart.corner(p),
                Some(chart) => chart.place(part.curve, t, p),
                None => parameters(self.surface, p),
            }
        };
        [
            at(node.lo[0], piece.lo[0], b.ends[0], true),
            at(node.hi[0], piece.hi[0], b.ends[1], false),
        ]
    }

    fn patch(&mut self, part: Part) -> Patch {
        let known = &mut self.trim.patches;
        known.resize_with(self.trim.boundary.len(), Vec::new);
        let known = &mut known[part.curve];
        let node = part.node as usize;
        if known.len() <= node {
            known.resize(node + 1, None);
        }
        if let Some(patch) = known[node] {
            return patch;
        }
        let patch = self.read(part);
        self.trim.patches[part.curve][node] = Some(patch);
        patch
    }

    fn read(&self, part: Part) -> Patch {
        let b = &self.trim.boundary[part.curve];
        let piece = &self.edges[b.edge];
        let node = &piece.nodes[part.node as usize];
        if let Some(chart) = &self.trim.chart {
            let t = node.lo[0].midpoint(node.hi[0]);
            let (c, h) = chart.patch(part.curve, t, &node.span, self.trim.loose);
            // The box follows one sheet of the patch: it must hold the ends
            // the neighbouring boxes share.
            let mut h = h;
            for end in self.ends(part) {
                let off = [0, 1].map(|k| (end[k] - c[k]).abs());
                if off[0] > 2.0 * h[0] || off[1] > 2.0 * h[1] {
                    h = [OPEN; 2];
                }
                h = [0, 1].map(|k| h[k].max(off[k] * (1.0 + 1e-12)));
            }
            return Patch { c, h };
        }
        let mut patch = chart(self.surface, &node.span, self.trim.round);
        for (own, vertex) in [
            (node.lo[0] <= piece.lo[0], b.ends[0]),
            (node.hi[0] >= piece.hi[0], b.ends[1]),
        ] {
            if own {
                let end = chart(self.surface, &still(vertex), self.trim.round);
                for axis in 0..2 {
                    let off = self.delta(axis, end.c[axis], patch.c[axis]).abs();
                    patch.h[axis] = patch.h[axis].max(off + end.h[axis]);
                }
            }
        }
        patch
    }

    fn halve(&mut self, part: Part) -> Option<impl Iterator<Item = Part> + use<>> {
        if part.depth >= DEPTH || self.work >= self.most {
            return None;
        }
        self.work += 1;
        let b = &self.trim.boundary[part.curve];
        let kids = self.edges[b.edge].split_curve(part.node);
        Some(
            kids.into_iter()
                .filter(|&k| k != NONE)
                .map(move |node| Part {
                    node,
                    depth: part.depth + 1,
                    ..part
                }),
        )
    }

    /// Whether some boundary box may meet the box `(c, h)`.
    fn touches(&mut self, c: Vec2, h: Vec2) -> bool {
        let mut stack = self.near(c, h);
        while let Some(part) = stack.pop() {
            let patch = self.patch(part);
            let apart = |axis: usize| {
                self.delta(axis, patch.c[axis], c[axis]).abs() > patch.h[axis] + h[axis]
            };
            if apart(0) || apart(1) {
                continue;
            }
            let fine = (0..2).all(|axis| patch.h[axis] <= 0.25 * h[axis]);
            if fine || part.depth >= 24 {
                return true;
            }
            match self.halve(part) {
                Some(kids) => stack.extend(kids),
                None => return true,
            }
        }
        false
    }

    /// Crossings of the chart line through `q` along `axis`, those before
    /// `q` with negative extents. `None` when one passes too near `q`.
    /// With `ahead` only those after it are sought.
    fn crossings(&mut self, q: Vec2, axis: usize, ahead: bool) -> Option<Vec<Crossing>> {
        let mut found = Vec::new();
        let mut line = [0.0; 2];
        line[axis] = f64::INFINITY;
        let mut stack = self.near(q, line);
        while let Some(part) = stack.pop() {
            if ahead {
                let patch = self.patch(part);
                if patch.c[axis] + patch.h[axis] < q[axis] {
                    continue;
                }
            }
            match self.crossing(q, axis, part) {
                Read::Clear => {}
                Read::Crossed(c) => found.push(c),
                Read::Split => stack.extend(self.halve(part)?),
            }
        }
        Some(found)
    }

    fn crossing(&mut self, q: Vec2, axis: usize, part: Part) -> Read {
        let side = 1 - axis;
        let patch = self.patch(part);
        let off = self.delta(side, patch.c[side], q[side]);
        if off.abs() > patch.h[side] {
            return Read::Clear;
        }
        let along = self.delta(axis, patch.c[axis], q[axis]);
        if along.abs() <= patch.h[axis]
            || (self.periodic[side] && patch.h[side] > FRAC_PI_4)
            || (self.periodic[axis] && along.abs() + patch.h[axis] >= PI)
        {
            return Read::Split;
        }
        let up = |p: Vec2| i32::from(self.delta(side, p[side], q[side]) >= 0.0);
        let [first, last] = self.ends(part);
        let mut sense = up(last) - up(first);
        if !self.trim.boundary[part.curve].up {
            sense = -sense;
        }
        // A sense of zero is a box the line runs through whose boundary comes
        // back to the side it came from: it may cut the line twice. A finer
        // look mostly parts the two cuts.
        if sense == 0 && part.depth < 6 {
            return Read::Split;
        }
        Read::Crossed(Crossing {
            from: along - patch.h[axis],
            to: along + patch.h[axis],
            sense,
            part,
        })
    }

    fn contains(&mut self, q: Vec2) -> Option<bool> {
        match self.trim.kind {
            Kind::Whole => Some(true),
            Kind::Superset => None,
            Kind::Parity => {
                let total: i32 = self
                    .crossings(q, 1, true)?
                    .iter()
                    .filter(|c| c.from > 0.0)
                    .map(|c| c.sense)
                    .sum();
                Some(total % 2 != 0)
            }
            Kind::Sided => {
                for axis in [1, 0] {
                    let Some(found) = self.crossings(q, axis, false) else {
                        continue;
                    };
                    if found.iter().any(|c| c.sense != 0) {
                        if let Some(side) = self.side(q, axis) {
                            return Some(side);
                        }
                        continue;
                    }
                    // The line is on one side with `q` but for where it may
                    // cut a box twice: read it elsewhere, where the other
                    // line through it meets the boundary.
                    let tries = self.trim.boundary.len().min(6);
                    for (k, f) in [0.43_f64, 0.12, 0.81, 0.27, 0.64, 0.95]
                        .into_iter()
                        .flat_map(|f| (0..tries).map(move |k| (k, f)))
                    {
                        let piece = &self.edges[self.trim.boundary[k].edge];
                        let t = f.mul_add(piece.hi[0] - piece.lo[0], piece.lo[0]);
                        let mut aside = q;
                        aside[axis] = parameters(self.surface, piece.jet([t, 0.0]).p)[axis];
                        let off = self.delta(axis, aside[axis], q[axis]);
                        if found.iter().any(|c| c.from <= off && off <= c.to) {
                            continue;
                        }
                        if let Some(side) = self.side(aside, 1 - axis) {
                            return Some(side);
                        }
                    }
                }
                None
            }
        }
    }

    /// Which side `q` is on, by the nearest crossing along `axis`.
    fn side(&mut self, q: Vec2, axis: usize) -> Option<bool> {
        for forward in [true, false] {
            if let Some(found) = self.crossings(q, axis, false)
                && let Some(sense) = self.first(q, axis, forward, found)
            {
                // Left of a boundary running towards +u is +v, and left of
                // one running towards +v is −u.
                let entered = (sense > 0) == (axis == 1);
                return Some(entered != forward);
            }
        }
        None
    }

    /// The sense of the crossing nearest `q` on one side of it.
    fn first(&mut self, q: Vec2, axis: usize, forward: bool, found: Vec<Crossing>) -> Option<i32> {
        // Two cuts by one box leave the line on the side it was on.
        let mut found: Vec<Crossing> = found
            .into_iter()
            .filter(|c| c.sense != 0 && (c.from > 0.0) == forward)
            .map(|c| {
                if forward {
                    c
                } else {
                    Crossing {
                        from: -c.to,
                        to: -c.from,
                        ..c
                    }
                }
            })
            .collect();
        loop {
            let nearest = found
                .iter()
                .enumerate()
                .min_by(|a, b| a.1.to.total_cmp(&b.1.to))?
                .0;
            let rival = found
                .iter()
                .enumerate()
                .filter(|&(i, c)| i != nearest && c.from <= found[nearest].to)
                .max_by(|a, b| (a.1.to - a.1.from).total_cmp(&(b.1.to - b.1.from)))
                .map(|(i, _)| i);
            let Some(rival) = rival else {
                return Some(found[nearest].sense);
            };
            // Refine the longer of the two until they part.
            let long = |i: usize| found[i].to - found[i].from;
            let chosen = if long(rival) > long(nearest) {
                rival
            } else {
                nearest
            };
            let part = found.swap_remove(chosen).part;
            let mut stack: Vec<Part> = self.halve(part)?.collect();
            while let Some(part) = stack.pop() {
                match self.crossing(q, axis, part) {
                    Read::Clear => {}
                    Read::Crossed(c) if c.sense == 0 => {}
                    Read::Crossed(c) if forward => found.push(c),
                    Read::Crossed(c) => found.push(Crossing {
                        from: -c.to,
                        to: -c.from,
                        ..c
                    }),
                    Read::Split => stack.extend(self.halve(part)?),
                }
            }
        }
    }
}

enum Read {
    Clear,
    Crossed(Crossing),
    Split,
}

impl Trim {
    #[must_use]
    pub fn new(kind: Kind, round: f64) -> Self {
        Self {
            kind,
            boundary: Vec::new(),
            round,
            chart: None,
            loose: 0.0,
            patches: Vec::new(),
            parts: Vec::new(),
            levels: Vec::new(),
        }
    }

    fn reader<'a>(&'a mut self, surface: &'a Surface, edges: &'a mut [Piece]) -> Reader<'a> {
        Reader {
            trim: self,
            surface,
            edges,
            periodic: periods(surface),
            work: 0,
            most: WORK,
        }
    }

    /// `Some(true)` for a chart point proven on the face, `Some(false)` for
    /// one proven off it.
    pub fn contains(&mut self, surface: &Surface, edges: &mut [Piece], q: Vec2) -> Option<bool> {
        self.reader(surface, edges).contains(q)
    }

    /// The same for a NURBS carrier's own point at `at`, known within
    /// `off`.
    pub(super) fn beside_place(
        &mut self,
        surface: &Surface,
        edges: &mut [Piece],
        (at, off): (Vec2, Vec2),
        near: f64,
    ) -> Option<bool> {
        if self.kind == Kind::Whole {
            return Some(true);
        }
        let h = self.chart.as_ref()?.around(at, near);
        let h = [0, 1].map(|k| h[k] + off[k]);
        if h[0] >= OPEN || h[1] >= OPEN {
            return None;
        }
        let box_ = ([0, 1].map(|i| at[i] - h[i]), [0, 1].map(|i| at[i] + h[i]));
        self.holds(surface, edges, box_)
    }

    /// Whether every point of the carrier within `near` of `p` is on the
    /// face (`Some(true)`), or none is.
    pub fn beside(
        &mut self,
        surface: &Surface,
        edges: &mut [Piece],
        p: Vec3,
        near: f64,
    ) -> Option<bool> {
        // A point of a second sheet of the carrier is on no face of it.
        let own = parameters(surface, p);
        let round = 64.0 * f64::EPSILON * (surface.size() + p.length());
        if (surface.jet(own[0], own[1]).p - p).length() > 4.0 * near + round {
            return Some(false);
        }
        if self.kind == Kind::Whole {
            return Some(true);
        }
        let span = Span {
            er: near,
            ez: near,
            ..still(p)
        };
        let Patch { c, h } = chart(surface, &span, self.round);
        let box_ = ([0, 1].map(|i| c[i] - h[i]), [0, 1].map(|i| c[i] + h[i]));
        self.holds(surface, edges, box_)
    }

    /// The same for every point of a chart box.
    pub fn holds(
        &mut self,
        surface: &Surface,
        edges: &mut [Piece],
        (lo, hi): (Vec2, Vec2),
    ) -> Option<bool> {
        match self.kind {
            Kind::Whole => return Some(true),
            Kind::Superset => return None,
            Kind::Parity | Kind::Sided => {}
        }
        let c = [0, 1].map(|i| lo[i].midpoint(hi[i]));
        let h = [0, 1].map(|i| 0.5 * (hi[i] - lo[i]));
        let mut reader = self.reader(surface, edges);
        if reader.touches(c, h) {
            return None;
        }
        reader.work = 0;
        reader.contains(c)
    }

    /// The chart extent of the boundary along `axis`.
    pub fn extent(
        &mut self,
        surface: &Surface,
        edges: &mut [Piece],
        axis: usize,
    ) -> Option<(f64, f64)> {
        let mut reader = self.reader(surface, edges);
        let mut stack = reader.parts();
        // A chain of many spans is fine enough as it is.
        let depth = if stack.len() > 256 { 1 } else { 4 };
        reader.most = stack.len() << depth;
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        while let Some(part) = stack.pop() {
            let patch = reader.patch(part);
            if part.depth < depth {
                stack.extend(reader.halve(part)?);
                continue;
            }
            lo = lo.min(patch.c[axis] - patch.h[axis]);
            hi = hi.max(patch.c[axis] + patch.h[axis]);
        }
        (lo.is_finite() && hi.is_finite() && lo <= hi).then_some((lo, hi))
    }

    /// Whether the boundary runs round the face anticlockwise about the
    /// carrier's normal, by a point beside it that is proven on the face
    /// and one across it that is proven off.
    pub(super) fn facing(&mut self, surface: &Surface, edges: &mut [Piece]) -> Option<bool> {
        if matches!(self.kind, Kind::Whole | Kind::Superset) {
            return None;
        }
        for k in 0..self.boundary.len().min(8) {
            let b = &self.boundary[k];
            let (piece, sign) = (&edges[b.edge], if b.up { 1.0 } else { -1.0 });
            let (lo, hi) = (piece.lo[0], piece.hi[0]);
            for share in [0.43, 0.71] {
                let piece = &edges[self.boundary[k].edge];
                let t = lo + (hi - lo) * share;
                let jet = piece.jet([t, 0.0]);
                let place = |p: Vec3| match &self.chart {
                    Some(chart) => chart.place(k, t, p),
                    None => parameters(surface, p),
                };
                let partials = {
                    let at = place(jet.p);
                    surface.jet(at[0], at[1]).d
                };
                let step = jet.d[0] * (sign * (hi - lo));
                let Some(normal) = unit(partials[0].cross(partials[1])) else {
                    continue;
                };
                let left = normal.cross(step);
                let beside = [0.03, 1e-3].map(|f| [f, -f].map(|f| place(jet.p + left * f)));
                for pair in beside {
                    let found = pair.map(|q| self.contains(surface, edges, q));
                    if let [Some(a), Some(b)] = found
                        && a != b
                    {
                        return Some(a);
                    }
                }
            }
        }
        None
    }

    /// Whether each boundary edge of a sided trim has the face on its left
    /// and not on its right, just beside its midpoint.
    pub fn consistent(&mut self, surface: &Surface, edges: &mut [Piece]) -> bool {
        for k in 0..self.boundary.len() {
            let b = &self.boundary[k];
            let piece = &edges[b.edge];
            let t = piece.lo[0].midpoint(piece.hi[0]);
            let jet = piece.jet([t, 0.0]);
            let Some(along) = unit(if b.up { jet.d[0] } else { -jet.d[0] }) else {
                continue;
            };
            let at = parameters(surface, jet.p);
            let partials = surface.jet(at[0], at[1]).d;
            let Some(normal) = unit(partials[0].cross(partials[1])) else {
                continue;
            };
            let left = normal.cross(along);
            let size = match surface {
                Surface::Sphere { r, .. } | Surface::Cylinder { r, .. } => *r,
                Surface::Torus { small, .. } => *small,
                Surface::Plane { .. } | Surface::Cone { .. } | Surface::Nurbs(_) => return true,
            };
            let mut settled = false;
            let mut skipped = false;
            for (step, expected) in [(1e-5, true), (-1e-5, false)] {
                let q = parameters(surface, jet.p + left * (step * size));
                if matches!(surface, Surface::Sphere { .. }) && q[1].abs() > FRAC_PI_2 - 1e-3 {
                    skipped = true;
                    continue;
                }
                match self.contains(surface, edges, q) {
                    Some(found) if found == expected => settled = true,
                    Some(_) => return false,
                    None => {}
                }
            }
            if !settled && !skipped {
                return false;
            }
        }
        true
    }
}
