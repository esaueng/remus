//! Boundary pieces in convex hulls, and the proof that two of them lie apart.
//!
//! A piece is a rational Bézier curve or patch with positive weights, so it
//! lies in the convex hull of its control points. Two hulls are apart by
//! more than a margin when, along some unit direction, every control point
//! of one lies past every control point of the other by more than it. The
//! directions tried only choose what is checked; the check is the proof.
//! Pieces that no direction separates are halved, which draws each hull
//! onto its piece (the distance falls with the square of the piece's size),
//! until every pair is apart, the pieces are smaller than the margin, or
//! the work allowed runs out.

use remus_math::vec::{Point3, Vec3};

use crate::distance::exact_trim::{Budget, Patch, halve, projected};

use super::body::Carriers;
use crate::boolean::separation::junction::JUNCTION;

/// Halvings any one piece may take.
const MAX_DEPTH: u32 = 60;
/// Pairs of pieces compared in one proof, and pieces halved: about a second
/// of work and a hundred megabytes at the most, whatever the operands.
const PAIR_LIMIT: usize = 1 << 21;
const SPLIT_LIMIT: usize = 1 << 16;
/// Steps of the point-in-face readings of one proof.
const TRIM_LIMIT: usize = 1 << 20;
/// Pairs compared between two readings of the caller's cancellation.
const STOP_EVERY: usize = 1 << 12;

pub(super) const fn trim_budget() -> Budget {
    Budget::new(TRIM_LIMIT, "boolean: a point's side is not decided")
}

/// The deterministic work one proof may still spend.
pub(super) struct Work<'a> {
    pairs: usize,
    splits: usize,
    stop: &'a dyn Fn() -> bool,
    stopped: bool,
}

impl<'a> Work<'a> {
    pub(super) const fn new(stop: &'a dyn Fn() -> bool) -> Self {
        Self {
            pairs: PAIR_LIMIT,
            splits: SPLIT_LIMIT,
            stop,
            stopped: false,
        }
    }

    /// Charge one comparison; false once the allowance is spent or the
    /// caller asked to stop.
    fn pair(&mut self) -> bool {
        if self.stopped || self.pairs == 0 {
            return false;
        }
        if self.pairs.is_multiple_of(STOP_EVERY) && (self.stop)() {
            self.stopped = true;
            return false;
        }
        self.pairs -= 1;
        true
    }

    fn split(&mut self) -> bool {
        if self.splits == 0 {
            return false;
        }
        self.splits -= 1;
        true
    }
}

/// A piece, its hull and what its separation from another is tried along.
pub(super) struct Node {
    /// Homogeneous control net, one row for a curve.
    net: Patch,
    pub(super) points: Vec<Point3>,
    centre: Point3,
    radius: f64,
    /// Unit vector across the piece, and along its longer side.
    normal: Option<Vec3>,
    along: Option<Vec3>,
    /// How far the net's rows bend along it, and its columns.
    sag: [f64; 2],
    /// How far past its hull the piece's material reaches (see
    /// [`Tree::push`]).
    pub(super) extra: f64,
    /// The carrier an edge is measured against, for a strip.
    strip: Option<usize>,
    depth: u32,
    children: Option<[usize; 2]>,
}

fn unit(v: Vec3) -> Option<Vec3> {
    let length = v.length();
    (length.is_finite() && length > 0.0).then(|| v * (1.0 / length))
}

/// Greatest distance of a row's inner points from its chord, each measured
/// from the chord's own point at the same fraction.
#[allow(clippy::cast_precision_loss)]
fn bend(points: &[Point3]) -> f64 {
    let (Some(&first), Some(&last)) = (points.first(), points.last()) else {
        return 0.0;
    };
    let count = (points.len() - 1).max(1) as f64;
    points
        .iter()
        .enumerate()
        .map(|(i, &p)| (p - (first + (last - first) * (i as f64 / count))).length())
        .fold(0.0, f64::max)
}

/// The pieces of one boundary, each halved at most once.
#[derive(Default)]
pub(super) struct Tree {
    pub(super) nodes: Vec<Node>,
}

impl Tree {
    /// Add a piece. `None` when a control point is not finite or a weight
    /// not positive.
    ///
    /// A strip is an edge measured against a face's carrier: the sliver
    /// between the two over the piece, and the part of the face between the
    /// piece drawn onto the carrier and the piece's own height on it, lie
    /// within the piece's hull widened by twice what any point of the piece
    /// can lie from the carrier: its distance from the piece's middle plus
    /// that from there to one point of the carrier. That counts
    /// [`JUNCTION`] times, for the corner the carrier makes with the edge's
    /// other face.
    pub(super) fn push(
        &mut self,
        net: Patch,
        strip: Option<usize>,
        depth: u32,
        carriers: &Carriers<'_>,
    ) -> Option<usize> {
        let mut points = Vec::with_capacity(net.iter().map(Vec::len).sum());
        for &control in net.iter().flatten() {
            let w = control[3];
            if !(w.is_finite() && w > 0.0) {
                return None;
            }
            let p = projected(control);
            if !(p.x().is_finite() && p.y().is_finite() && p.z().is_finite()) {
                return None;
            }
            points.push(p);
        }
        let (rows, cols) = (net.len(), net.first()?.len());
        if cols == 0 || points.len() != rows * cols {
            return None;
        }
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for p in &points {
            for (k, x) in p.0.into_iter().enumerate() {
                lo[k] = lo[k].min(x);
                hi[k] = hi[k].max(x);
            }
        }
        let centre = Point3::new(
            f64::midpoint(lo[0], hi[0]),
            f64::midpoint(lo[1], hi[1]),
            f64::midpoint(lo[2], hi[2]),
        );
        let radius = points
            .iter()
            .map(|&p| (p - centre).length())
            .fold(0.0, f64::max);
        let at = |i: usize, j: usize| points[i * cols + j];
        let (m, n) = (rows - 1, cols - 1);
        let (across_u, across_v) = (
            (at(m, 0) - at(0, 0)) + (at(m, n) - at(0, n)),
            (at(0, n) - at(0, 0)) + (at(m, n) - at(m, 0)),
        );
        let normal = unit((at(m, n) - at(0, 0)).cross(at(m, 0) - at(0, n)));
        let along = unit(if across_u.length() > across_v.length() {
            across_u
        } else {
            across_v
        });
        let row_bend = (0..rows)
            .map(|i| bend(&points[i * cols..(i + 1) * cols]))
            .fold(0.0, f64::max);
        let column_bend = (0..cols)
            .map(|j| bend(&(0..rows).map(|i| at(i, j)).collect::<Vec<_>>()))
            .fold(0.0, f64::max);
        let extra = match strip {
            Some(carrier) => {
                // Read from the piece's own middle, which lies where the
                // edge does.
                let (first, _) = halve(net.first()?);
                let middle = projected(*first.last()?);
                let reach = points
                    .iter()
                    .map(|&p| (p - middle).length())
                    .fold(0.0, f64::max);
                JUNCTION * (carriers.distance(carrier, middle)? + reach) + reach
            }
            None => 0.0,
        };
        self.nodes.push(Node {
            net,
            points,
            centre,
            radius,
            normal,
            along,
            sag: [row_bend, column_bend],
            extra,
            strip,
            depth,
            children: None,
        });
        Some(self.nodes.len() - 1)
    }

    /// The two halves of a piece: across the direction it bends in while it
    /// bends, else across its longer side.
    fn halves(
        &mut self,
        i: usize,
        work: &mut Work<'_>,
        carriers: &Carriers<'_>,
    ) -> Option<[usize; 2]> {
        if let Some(children) = self.nodes[i].children {
            return Some(children);
        }
        let node = &self.nodes[i];
        if node.depth >= MAX_DEPTH || !work.split() {
            return None;
        }
        let (rows, cols) = (node.net.len(), node.net[0].len());
        let [row_bend, column_bend] = node.sag;
        let by_columns = if rows < 2 {
            false
        } else if cols < 2 {
            true
        } else if row_bend.max(column_bend) > 1e-3 * node.radius {
            column_bend > row_bend
        } else {
            let at = |r: usize, c: usize| node.points[r * cols + c];
            (at(rows - 1, 0) - at(0, 0)).length() > (at(0, cols - 1) - at(0, 0)).length()
        };
        let (mut low, mut high): (Patch, Patch) = (Vec::new(), Vec::new());
        if by_columns {
            low = vec![Vec::with_capacity(cols); rows];
            high = vec![Vec::with_capacity(cols); rows];
            for j in 0..cols {
                let column: Vec<_> = node.net.iter().map(|row| row[j]).collect();
                let (a, b) = halve(&column);
                for r in 0..rows {
                    low[r].push(a[r]);
                    high[r].push(b[r]);
                }
            }
        } else {
            for row in &node.net {
                let (a, b) = halve(row);
                low.push(a);
                high.push(b);
            }
        }
        let (strip, depth) = (node.strip, node.depth + 1);
        let children = [
            self.push(low, strip, depth, carriers)?,
            self.push(high, strip, depth, carriers)?,
        ];
        self.nodes[i].children = Some(children);
        Some(children)
    }
}

impl Node {
    /// How much halving the piece still gains: its bend, its reach past its
    /// hull, and a share of its size.
    fn gain(&self) -> f64 {
        self.sag[0].max(self.sag[1]) + self.extra + 0.05 * self.radius
    }

    fn reach(&self) -> f64 {
        self.radius + self.extra
    }

    /// Least and greatest `n · p` over the hull.
    fn extent(&self, n: Vec3) -> (f64, f64) {
        self.points
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                let x = n.x() * p.x() + n.y() * p.y() + n.z() * p.z();
                (lo.min(x), hi.max(x))
            })
    }

    /// Whether the pieces are proven apart by more than `margin`.
    fn apart(&self, other: &Self, margin: f64) -> bool {
        let clear = margin + self.extra + other.extra;
        let d = other.centre - self.centre;
        if d.length() - self.radius - other.radius > clear {
            return true;
        }
        let square = |v: Vec3, t: Option<Vec3>| t.map_or(v, |t| v - t * v.dot(t));
        let splits = |n: Option<Vec3>| {
            let Some(n) = n else { return false };
            let (a, b) = (self.extent(n), other.extent(n));
            b.0 - a.1 > clear || a.0 - b.1 > clear
        };
        splits(unit(d))
            || splits(self.normal)
            || splits(other.normal)
            || splits(unit(square(d, self.along)))
            || splits(unit(square(d, other.along)))
            || splits(
                self.along
                    .zip(other.along)
                    .and_then(|(s, t)| unit(s.cross(t))),
            )
            || splits(unit(square(square(d, self.along), other.along)))
    }
}

/// Whether pieces `a` and `b` are proven apart by more than `margin`.
pub(super) fn apart(
    [ta, tb]: [&mut Tree; 2],
    [a, b]: [usize; 2],
    [ca, cb]: [&Carriers<'_>; 2],
    margin: f64,
    work: &mut Work<'_>,
) -> bool {
    let mut stack = vec![(a, b)];
    while let Some((i, j)) = stack.pop() {
        if !work.pair() {
            return false;
        }
        let (x, y) = (&ta.nodes[i], &tb.nodes[j]);
        if x.apart(y, margin) {
            continue;
        }
        if x.reach() < 0.5 * margin && y.reach() < 0.5 * margin {
            return false;
        }
        if x.gain() >= y.gain() {
            let Some([l, h]) = ta.halves(i, work, ca) else {
                return false;
            };
            stack.extend([(l, j), (h, j)]);
        } else {
            let Some([l, h]) = tb.halves(j, work, cb) else {
                return false;
            };
            stack.extend([(i, l), (i, h)]);
        }
    }
    true
}

/// A planar face: its unit normal and offset, and its boundary's pieces.
pub(super) struct Planar {
    pub(super) normal: Vec3,
    pub(super) offset: f64,
    pub(super) edges: Vec<usize>,
}

impl Planar {
    /// Signed distance of a local point from the plane.
    pub(super) fn signed(&self, p: Point3) -> f64 {
        self.normal.dot(p - Point3::new(0.0, 0.0, 0.0)) - self.offset
    }
}

/// Whether piece `k` is proven farther than `margin` from a planar face.
///
/// The hull widened by the margin is convex, so it meets the face's plane in
/// one connected region. Once that region is clear of every boundary edge it
/// lies wholly in the face or wholly off it, and one point of it, read by
/// `on_face` (`None` when undecided), says which.
pub(super) fn off_face(
    [tk, tf]: [&mut Tree; 2],
    k: usize,
    face: &Planar,
    [ck, cf]: [&Carriers<'_>; 2],
    margin: f64,
    work: &mut Work<'_>,
    on_face: &mut dyn FnMut(Point3) -> Option<bool>,
) -> bool {
    let mut stack = vec![(k, face.edges.clone())];
    while let Some((k, edges)) = stack.pop() {
        if !work.pair() {
            return false;
        }
        let node = &tk.nodes[k];
        let clear = margin + node.extra;
        let (mut low, mut high) = (
            (f64::INFINITY, node.centre),
            (f64::NEG_INFINITY, node.centre),
        );
        for &p in &node.points {
            let h = face.signed(p);
            if h < low.0 {
                low = (h, p);
            }
            if h > high.0 {
                high = (h, p);
            }
        }
        if low.0 > clear || high.0 < -clear {
            continue;
        }
        let mut near = Vec::new();
        for e in edges {
            if !work.pair() {
                return false;
            }
            if !node.apart(&tf.nodes[e], margin) {
                near.push(e);
            }
        }
        if near.is_empty() {
            // A point of the hull on the plane, or one within the margin
            // of it carried onto it.
            let q = if low.0 <= 0.0 && high.0 >= 0.0 {
                let span = high.0 - low.0;
                let t = if span > 0.0 { -low.0 / span } else { 0.0 };
                low.1 + (high.1 - low.1) * t
            } else if low.0 > 0.0 {
                low.1
            } else {
                high.1
            };
            // Read on the face, the hull may still pass where its piece does
            // not: halving tells.
            if on_face(q - face.normal * face.signed(q)) == Some(false) {
                continue;
            }
        }
        let largest = near
            .iter()
            .map(|&e| tf.nodes[e].reach())
            .fold(0.0, f64::max);
        if node.reach() < 0.5 * margin && largest < 0.5 * margin {
            return false;
        }
        let gain = near.iter().map(|&e| tf.nodes[e].gain()).fold(0.0, f64::max);
        if near.is_empty() || node.gain() >= gain {
            let Some([l, h]) = tk.halves(k, work, ck) else {
                return false;
            };
            stack.push((l, near.clone()));
            stack.push((h, near));
        } else {
            let bar = 0.5 * gain;
            let mut finer = Vec::with_capacity(2 * near.len());
            for e in near {
                if tf.nodes[e].gain() >= bar {
                    let Some(halves) = tf.halves(e, work, cf) else {
                        return false;
                    };
                    finer.extend(halves);
                } else {
                    finer.push(e);
                }
            }
            stack.push((k, finer));
        }
    }
    true
}
