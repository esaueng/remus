//! Certified crossings of a line with a rational Bézier patch.
//!
//! Seen along the line, the weighted net of a cell is a polynomial map to
//! the plane across it whose zeros are the crossings. A cell whose hull
//! misses zero holds none. Where the map's derivative stays close to one
//! invertible matrix over a slightly larger box, a contraction proves a zero
//! in that box and that it is the only one. Every other cell is halved.

use super::model::{Id, Model};
use super::shape::{NONE, Net, Span, most};
use remus_math::vec::Vec3;

/// The line `from + t·unit`, with two directions across it.
#[derive(Clone, Copy, Debug)]
pub(super) struct Line {
    pub(super) from: Vec3,
    pub(super) unit: Vec3,
    pub(super) across: [Vec3; 2],
    /// A bound of the numbers behind its points near the body.
    pub(super) size: f64,
}

impl Line {
    /// Whether the line may meet a cell's enclosure.
    pub(super) fn may_meet(&self, span: &Span) -> bool {
        let guard = 32.0 * f64::EPSILON * self.size;
        let flat = |v: Vec3| self.across.map(|e| v.dot(e));
        let (c, a, b) = (flat(span.c - self.from), flat(span.a), flat(span.b));
        let r = span.er + span.ez + guard;
        let misses = |n: [f64; 2]| {
            let on = |v: [f64; 2]| v[0] * n[0] + v[1] * n[1];
            on(c).abs() > (on(a).abs() + on(b).abs() + r * n[0].hypot(n[1])) * (1.0 + 1e-14)
        };
        !(misses(c) || misses([-a[1], a[0]]) || misses([-b[1], b[0]]))
    }
}

/// How a crossing lies on its patch.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) enum Place {
    /// Clear of the patch's border.
    Interior,
    /// On the border, or not to be told from it.
    Border,
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Crossing {
    pub(super) lo: f64,
    pub(super) hi: f64,
    pub(super) along: Option<bool>,
    pub(super) place: Place,
    /// Its chart place, and how surely, when it is one crossing.
    pub(super) at: ([f64; 2], [f64; 2]),
}

/// A net seen along the line: across, along, and weight.
struct View {
    rows: usize,
    cols: usize,
    points: Vec<([f64; 2], f64, f64)>,
}

/// How far past a cell its box may reach, in cells.
const PAST: f64 = 0.25;

impl View {
    fn new(net: &Net, line: &Line) -> Self {
        let from = line.across.map(|e| line.from.dot(e));
        let start = line.from.dot(line.unit);
        let (rows, cols) = net.shape();
        let points = net
            .weighted()
            .iter()
            .map(|&(v, w)| {
                (
                    [0, 1].map(|k| v.dot(line.across[k]) - w * from[k]),
                    v.dot(line.unit) - w * start,
                    w,
                )
            })
            .collect();
        Self { rows, cols, points }
    }

    fn get(&self, i: usize, j: usize) -> ([f64; 2], f64, f64) {
        self.points[i * self.cols + j]
    }

    /// Whether sums of products of the net stay in the range of numbers, so
    /// that comparing them says something.
    fn plain(&self) -> bool {
        let small = |x: f64| x.abs() < 1e100;
        let mut points = self.points.iter();
        points.all(|&([x, y], z, w)| small(x) && small(y) && small(z) && w > 0.0 && small(w))
    }

    /// Whether the hull of the net misses the line by more than `error`.
    fn misses(&self, error: f64) -> bool {
        let clear = |n: [f64; 2]| {
            let bound = error * n[0].hypot(n[1]);
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for (p, _, _) in &self.points {
                let on = p[0] * n[0] + p[1] * n[1];
                lo = lo.min(on);
                hi = hi.max(on);
            }
            lo > bound || hi < -bound
        };
        if clear([1.0, 0.0]) || clear([0.0, 1.0]) || clear([1.0, 1.0]) || clear([1.0, -1.0]) {
            return true;
        }
        let [a, b] = self.means();
        clear([-a[1], a[0]]) || clear([-b[1], b[0]])
    }

    /// Mean differences of the net along both directions.
    fn means(&self) -> [[f64; 2]; 2] {
        let (n, m) = (self.rows - 1, self.cols - 1);
        let mut out = [[0.0; 2]; 2];
        for j in 0..=m {
            for k in 0..2 {
                out[0][k] += self.get(n, j).0[k] - self.get(0, j).0[k];
            }
        }
        for i in 0..=n {
            for k in 0..2 {
                out[1][k] += self.get(i, m).0[k] - self.get(i, 0).0[k];
            }
        }
        out
    }

    /// The same polynomials over `lo..=hi` of both directions.
    fn over(&self, lo: f64, hi: f64) -> Self {
        let mut points = self.points.clone();
        let mix = |p: ([f64; 2], f64, f64), q: ([f64; 2], f64, f64), f: f64| {
            let g = 1.0 - f;
            (
                [0, 1].map(|k| p.0[k] * g + q.0[k] * f),
                p.1 * g + q.1 * f,
                p.2 * g + q.2 * f,
            )
        };
        for along_u in [true, false] {
            let (lines, count) = if along_u {
                (self.cols, self.rows)
            } else {
                (self.rows, self.cols)
            };
            for l in 0..lines {
                let index = |k: usize| {
                    if along_u {
                        k * self.cols + l
                    } else {
                        l * self.cols + k
                    }
                };
                let row: Vec<_> = (0..count).map(|k| points[index(k)]).collect();
                // The blossom at `k` copies of `hi` and the rest of `lo`.
                for k in 0..count {
                    let mut line = row.clone();
                    for step in 0..count - 1 {
                        let f = if step < k { hi } else { lo };
                        for i in 0..count - 1 - step {
                            line[i] = mix(line[i], line[i + 1], f);
                        }
                    }
                    points[index(k)] = line[0];
                }
            }
        }
        Self { points, ..*self }
    }

    /// The point at `(s, t)`.
    fn at(&self, s: f64, t: f64) -> ([f64; 2], f64, f64) {
        let zero = ([0.0; 2], 0.0, 0.0);
        let (bs, bt) = (basis(self.rows, s), basis(self.cols, t));
        let mut out = zero;
        for i in 0..self.rows {
            for j in 0..self.cols {
                let (p, z, w) = self.get(i, j);
                let f = bs[i] * bt[j];
                for k in 0..2 {
                    out.0[k] += p[k] * f;
                }
                out.1 += z * f;
                out.2 += w * f;
            }
        }
        out
    }
}

/// Bernstein polynomials of `count − 1` at `s`.
fn basis(count: usize, s: f64) -> Vec<f64> {
    let mut out = vec![0.0; count];
    out[0] = 1.0;
    for k in 1..count {
        for i in (0..=k).rev() {
            let low = if i > 0 { out[i - 1] * s } else { 0.0 };
            out[i] = if i < k { out[i] * (1.0 - s) } else { 0.0 } + low;
        }
    }
    out
}

enum Reading {
    /// No crossing in the cell.
    Empty,
    /// The one crossing of the cell's box: where, how surely (in cells) and
    /// which way.
    One {
        s: [f64; 2],
        off: f64,
        t: (f64, f64),
        along: bool,
        /// The most cells a unit length spans.
        pace: f64,
    },
    Split,
}

/// Prove one crossing in the box about a cell, or none in the cell.
fn certify(view: &View, line: &Line, error: f64) -> Reading {
    let (n, m) = (view.rows - 1, view.cols - 1);
    if n == 0 || m == 0 {
        return Reading::Split;
    }
    // A cheap look before the box is built.
    let quick = spread(view, error);
    if quick.is_none_or(|(_, _, rho)| rho > 0.6) {
        return Reading::Split;
    }
    // Reaching past the cell grows the rounding of its net, the more the
    // higher the degree: at most some thirty times here.
    #[allow(clippy::cast_precision_loss)]
    let degrees = (n + m) as f64;
    let past = PAST.min(1.4 / degrees);
    let boxed = view.over(-past, 1.0 + past);
    let error = error * 2.0 * (1.0 + 2.0 * past).powf(degrees);
    if !boxed.plain() {
        return Reading::Split;
    }
    let Some((inverse, det, rho)) = spread(&boxed, error) else {
        return Reading::Split;
    };
    if rho > 0.5 {
        return Reading::Split;
    }
    let apply = |v: [f64; 2]| [0, 1].map(|r: usize| inverse[r][0] * v[0] + inverse[r][1] * v[1]);
    let stretch = most(inverse.map(|row| row[0].abs() + row[1].abs()));
    let slack = stretch * error;
    let heaviest = most(boxed.points.iter().map(|p| p.2));
    // The box in its own unit square, the cell within it.
    let edge = past / (1.0 + 2.0 * past);
    let mut q = [0.5; 2];
    let mut last = f64::INFINITY;
    for _ in 0..60 {
        let step = apply(boxed.at(q[0], q[1]).0);
        let size = step[0].abs().max(step[1].abs());
        if size >= last && size <= 64.0 * (slack + f64::EPSILON) {
            break;
        }
        last = size;
        q = [q[0] - step[0], q[1] - step[1]];
        if q.iter().any(|x| *x < 0.0 || *x > 1.0) {
            break;
        }
        if size <= f64::EPSILON {
            break;
        }
    }
    if q.iter().any(|x| *x < 0.0 || *x > 1.0) {
        // Any crossing in the cell lies within `rho` of its distance to the
        // centre from one step off the centre.
        let step = apply(boxed.at(0.5, 0.5).0);
        let half = 0.5 - edge;
        let away = rho * half + slack;
        return if step.iter().any(|x| x.abs() > half + away) {
            Reading::Empty
        } else {
            Reading::Split
        };
    }
    let step = apply(boxed.at(q[0], q[1]).0);
    // No number is no place.
    let off = (step[0].abs().max(step[1].abs()) + slack) / (1.0 - rho) + 8.0 * f64::EPSILON;
    if !q.iter().all(|x| (off..=1.0 - off).contains(x)) {
        return Reading::Split;
    }
    let (_, z, w) = boxed.at(q[0], q[1]);
    let t = z / w;
    // How far the height moves over `off` of the box: the differences of
    // `z − t w` divided by the weight.
    let (mut pace, mut least) = (0.0_f64, f64::INFINITY);
    for i in 0..=n {
        for j in 0..=m {
            let (_, z0, w0) = boxed.get(i, j);
            least = least.min(w0);
            for (a, b, count) in [(i + 1, j, n), (i, j + 1, m)] {
                if a <= n && b <= m {
                    let (_, z1, w1) = boxed.get(a, b);
                    #[allow(clippy::cast_precision_loss)]
                    let step = ((z1 - z0) - t * (w1 - w0)).abs() * count as f64;
                    pace = most([pace, step]);
                }
            }
        }
    }
    let wide = 2.0 * pace * off / least + error / least + 8.0 * f64::EPSILON * line.size;
    if !(t.is_finite() && wide.is_finite()) {
        return Reading::Split;
    }
    Reading::One {
        s: q.map(|x| (x - edge) / (1.0 - 2.0 * edge)),
        off: off / (1.0 - 2.0 * edge),
        t: (t - wide, t + wide),
        along: det > 0.0,
        pace: heaviest * stretch / (1.0 - rho) / (1.0 - 2.0 * edge),
    }
}

type Inverse = [[f64; 2]; 2];

/// The inverse of the mean derivative of a net, its determinant, and how far
/// the preconditioned derivative strays from the identity over the net.
#[allow(clippy::cast_precision_loss)]
fn spread(view: &View, error: f64) -> Option<(Inverse, f64, f64)> {
    let (n, m) = (view.rows - 1, view.cols - 1);
    let [a, b] = view.means();
    let a = a.map(|x| x / (m + 1) as f64);
    let b = b.map(|x| x / (n + 1) as f64);
    let det = a[0] * b[1] - a[1] * b[0];
    let scale = a[0].hypot(a[1]) * b[0].hypot(b[1]);
    if det.abs() <= 1e-9 * scale || !det.is_normal() {
        return None;
    }
    let inverse = [[b[1] / det, -b[0] / det], [-a[1] / det, a[0] / det]];
    let mut stray = [[0.0_f64; 2]; 2];
    for i in 0..=n {
        for j in 0..=m {
            let p = view.get(i, j).0;
            for (c, (k, l, count)) in [(i + 1, j, n), (i, j + 1, m)].into_iter().enumerate() {
                if k > n || l > m {
                    continue;
                }
                let q = view.get(k, l).0;
                let d = [0, 1].map(|x: usize| (q[x] - p[x]) * count as f64);
                for r in 0..2 {
                    let on = inverse[r][0] * d[0] + inverse[r][1] * d[1];
                    let want = if r == c { 1.0 } else { 0.0 };
                    let round =
                        (inverse[r][0].abs() + inverse[r][1].abs()) * 2.0 * error * count as f64;
                    stray[r][c] = most([stray[r][c], (on - want).abs() + round]);
                }
            }
        }
    }
    let rho = most(stray.map(|row| row[0] + row[1]));
    rho.is_finite().then_some((inverse, det, rho))
}

/// Cells one ray may read on one face.
const CELLS: usize = 20_000;

/// Every meeting of the line with a face on a NURBS carrier, on or off its
/// trim. `None` when the budget runs out.
///
/// A crossing within `near` of its patch's border is on the border.
pub(super) fn meetings(
    model: &mut Model,
    face: usize,
    line: &Line,
    near: f64,
) -> Option<Vec<Crossing>> {
    let mut found: Vec<Crossing> = Vec::new();
    let mut cells = 0;
    for root in model.faces[face].roots.clone() {
        let patch = {
            let n = &model.faces[face].nodes[root as usize];
            (n.lo, n.hi)
        };
        let mut own: Vec<(Crossing, [f64; 2], f64)> = Vec::new();
        let mut stack = vec![root];
        while let Some(node) = stack.pop() {
            cells += 1;
            if cells > CELLS {
                return None;
            }
            let n = &model.faces[face].nodes[node as usize];
            if !line.may_meet(&n.span) {
                continue;
            }
            let net = n.net.as_ref()?;
            let view = View::new(net, line);
            if !view.plain() {
                return None;
            }
            let error = 64.0 * f64::EPSILON * line.size * net.weights().1;
            if view.misses(error) {
                continue;
            }
            match certify(&view, line, error) {
                Reading::Empty => continue,
                Reading::One {
                    s,
                    off,
                    t,
                    along,
                    pace,
                } => {
                    if s.iter().any(|x| *x < -off || *x > 1.0 + off) {
                        continue;
                    }
                    // Its place in the patch, and how near the border.
                    let mut place = [0.0; 2];
                    let mut border = false;
                    let (mut at, mut wide) = ([0.0; 2], [0.0; 2]);
                    let mut loose = 0.0_f64;
                    for k in 0..2 {
                        let width = patch.1[k] - patch.0[k];
                        let cell = n.hi[k] - n.lo[k];
                        place[k] = (n.lo[k] - patch.0[k] + s[k] * cell) / width;
                        let reach = off * cell / width + 16.0 * f64::EPSILON;
                        loose = loose.max(reach);
                        at[k] = (n.lo[k] + s[k] * cell).clamp(patch.0[k], patch.1[k]);
                        wide[k] = reach * width;
                        let edge = reach + near * pace * cell / width;
                        border |= place[k] <= edge || place[k] >= 1.0 - edge;
                    }
                    let crossing = Crossing {
                        lo: t.0,
                        hi: t.1,
                        along: Some(along),
                        place: if border {
                            Place::Border
                        } else {
                            Place::Interior
                        },
                        at: (at, wide),
                    };
                    // A zero on the border of two cells is found from both.
                    let twin = own.iter().any(|(other, q, wide)| {
                        other.along == Some(along)
                            && (0..2).all(|k| (q[k] - place[k]).abs() <= wide + loose)
                            && other.lo <= t.1
                            && t.0 <= other.hi
                    });
                    if !twin {
                        own.push((crossing, place, loose));
                    }
                    continue;
                }
                Reading::Split => {}
            }
            let reach = n.span.reach();
            if reach <= 1e-11_f64.max(256.0 * f64::EPSILON * line.size) {
                let t = (n.span.c - line.from).dot(line.unit);
                found.push(Crossing {
                    lo: t - reach,
                    hi: t + reach,
                    along: None,
                    place: Place::Border,
                    at: (n.centre(), [f64::INFINITY; 2]),
                });
                continue;
            }
            for kid in model.split(Id::Face(face), node) {
                if kid != NONE {
                    stack.push(kid);
                }
            }
        }
        found.extend(own.into_iter().map(|(crossing, _, _)| crossing));
    }
    Some(found)
}
