//! Sections of two whole right walls whose axes are skew.
//!
//! Wall `A` is the cylinder over its profile `C_a(v)` along the unit axis
//! `D_a`, wall `B` over `C_b(w)` along `D_b`. With `m = D_a × D_b`, a point
//! of `A`'s ruling at `v` and of `B`'s ruling at `w` can coincide only when
//! `f(v) = m · C_a(v)` equals `g(w) = m · C_b(w)` (both rulings then lie in
//! one plane normal to `m`, where two non-parallel lines meet once). So the
//! carriers meet over the zero set of `f(v) − g(w)` in the parameter
//! rectangle, a curve of the two profiles' scalar projections alone.
//!
//! # Reading the zero set
//!
//! Each profile is cut where its projection turns back: the roots of the
//! derivative's numerator, a polynomial in Bernstein form (degree `2n − 2`
//! for a rational Bézier span of degree `n`), isolated by sign variations
//! with every coefficient's sign certain past its rounding, and each simple
//! root bisected. Over a cell where `f` and `g` are both strictly monotone
//! the zero set is one arc, the graph of `g⁻¹ ∘ f` over the values both
//! take, ending where one of them reaches the end of its range: a cell
//! boundary, shared by exactly one neighbouring cell's arc, or the domain's
//! edge, a side ruling. Arcs are chained across shared ends, which are
//! computed once and compared bitwise.
//!
//! Along an arc both parameters are monotone, so `τ = (p_v + p_w) / 2` (each
//! the parameter's fraction of the arc's range) is a regular parameter with
//! no turning point: the point at a given `τ` is the root of a strictly
//! monotone function of one variable, found by bisection.
//!
//! # Cutting and keeping
//!
//! Over the zero set the heights `u` on `A` and `u'` on `B` (along the axes,
//! from the rows) are continuous, so a piece of a chain between the points
//! where a row of either wall crosses the other carrier is wholly on or off
//! both faces. Those crossings are the plan crossings phase EF certifies for
//! the row edges against the other wall ([`super::planar_crossings`] in the
//! same argument order), so the sections end on EF's own vertices. A piece is
//! kept when its middle lies between both walls' rows.
//!
//! # Fitting
//!
//! A kept piece is sampled at exact points of the zero set and interpolated
//! by a cubic through them; spans whose quarter points stray from either
//! carrier (measured as the plan distance to its profile) by more than a
//! quarter of the target are refined at the exact midpoint, until every
//! measured point is within the target. The measurement is by sampling, as
//! the analytic marcher's fit is: the fitted curve is an approximation of
//! the exact section within the stated target at the measured points.

#![allow(clippy::neg_cmp_op_on_partial_ord)]

use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::{curve_to_bezier_segments, interpolate_with_params};
use remus_math::vec::{Point3, Vec3};

use super::{RightWall, height, magnitude, planar_crossings};

/// Bisections of one Bernstein window before a profile declines.
const MAX_ROOT_DEPTH: u32 = 52;
/// Bernstein windows examined for one profile.
const MAX_ROOT_WINDOWS: usize = 1 << 12;
/// Bisections for one point of an arc or one monotone root.
const BISECTIONS: usize = 80;
/// Fitted points of one piece before the section declines.
const MAX_FIT_POINTS: usize = 4096;
/// Refinement rounds of one fit.
const MAX_FIT_ROUNDS: usize = 20;
/// Initial samples per arc of a piece.
const ARC_SAMPLES: usize = 8;

/// The scalar projection `m · C(v)` of a profile and its monotone breaks.
struct Projection<'a> {
    curve: &'a NurbsCurve,
    m: Vec3,
    /// Breakpoints, increasing, from the domain's start to its end: span
    /// junctions and the simple roots of the derivative.
    breaks: Vec<f64>,
    /// The projection at each break.
    values: Vec<f64>,
}

impl<'a> Projection<'a> {
    fn new(curve: &'a NurbsCurve, m: Vec3) -> Option<Self> {
        let (lo, hi) = curve.domain();
        let mut breaks = vec![lo];
        for segment in curve_to_bezier_segments(curve).ok()? {
            let (a, b) = segment.domain();
            if !(a < b) {
                return None;
            }
            let weights = segment.weights();
            if weights.iter().any(|&w| !(w > 0.0 && w.is_finite())) {
                return None;
            }
            let values: Vec<f64> = segment
                .control_points()
                .iter()
                .map(|&p| height(m, p))
                .collect();
            for t in derivative_roots(&values, weights)? {
                breaks.push((b - a).mul_add(t, a));
            }
            if b < hi {
                breaks.push(b);
            }
        }
        breaks.push(hi);
        if breaks.windows(2).any(|w| !(w[0] < w[1])) {
            return None;
        }
        let values = breaks
            .iter()
            .map(|&t| height(m, curve.evaluate(t)))
            .collect();
        Some(Self {
            curve,
            m,
            breaks,
            values,
        })
    }

    fn at(&self, t: f64) -> f64 {
        height(self.m, self.curve.evaluate(t))
    }

    /// The parameter in cell `k` where the projection takes `y`, which must
    /// lie between the cell's end values.
    fn inverse(&self, k: usize, y: f64) -> f64 {
        let (mut a, mut b) = (self.breaks[k], self.breaks[k + 1]);
        let rising = self.values[k + 1] > self.values[k];
        for _ in 0..BISECTIONS {
            let mid = f64::midpoint(a, b);
            if !(a < mid && mid < b) {
                break;
            }
            if (self.at(mid) < y) == rising {
                a = mid;
            } else {
                b = mid;
            }
        }
        f64::midpoint(a, b)
    }

    fn cells(&self) -> usize {
        self.breaks.len() - 1
    }

    fn range(&self, k: usize) -> (f64, f64) {
        let (a, b) = (self.values[k], self.values[k + 1]);
        (a.min(b), a.max(b))
    }
}

/// Binomial coefficient as a float (small arguments).
fn binomial(n: usize, k: usize) -> f64 {
    let mut out = 1.0_f64;
    for i in 0..k {
        #[allow(clippy::cast_precision_loss)]
        {
            out = out * (n - i) as f64 / (i + 1) as f64;
        }
    }
    out
}

/// The simple roots in `(0, 1)` of the derivative of the rational Bézier
/// scalar `Σ w_i a_i B_i / Σ w_i B_i`, sorted; `None` when a root cannot be
/// isolated as simple (a double root, a flat stretch, or rounding that
/// leaves a coefficient's sign unknown through the depth budget). A root at
/// `0` or `1`, the segment's own end, is a break already and left out.
fn derivative_roots(values: &[f64], weights: &[f64]) -> Option<Vec<f64>> {
    let n = values.len() - 1;
    if n == 0 {
        return None;
    }
    let degree = 2 * n - 2;
    let mut coeffs = vec![0.0_f64; degree + 1];
    let mut error = vec![0.0_f64; degree + 1];
    for i in 0..=n {
        for j in i + 1..=n {
            let k = i + j - 1;
            #[allow(clippy::cast_precision_loss)]
            let factor = weights[i] * weights[j] * (j - i) as f64 * binomial(n, i) * binomial(n, j)
                / binomial(degree, k);
            // Only differences of the values enter, so the coefficients and
            // their rounding are those of the profile's own size, not of
            // where it lies.
            let difference = values[j] - values[i];
            coeffs[k] += factor * difference;
            error[k] += factor * difference.abs();
        }
    }
    let guard = error.iter().fold(0.0_f64, |m, &e| m.max(e)) * 64.0 * f64::EPSILON;
    let scale = coeffs.iter().fold(0.0_f64, |m, &c| m.max(c.abs()));
    if !(scale > 1e6 * guard) {
        return None;
    }
    let mut roots = Vec::new();
    let mut stack = vec![(coeffs, 0.0_f64, 1.0_f64, 0_u32)];
    let mut examined = 0_usize;
    while let Some((c, lo, hi, depth)) = stack.pop() {
        examined += 1;
        if examined > MAX_ROOT_WINDOWS {
            return None;
        }
        // Each coefficient's sign, when certain past the rounding guard.
        let mut signs: Vec<i8> = c
            .iter()
            .map(|&x| {
                if x > guard {
                    1
                } else if x < -guard {
                    -1
                } else {
                    0
                }
            })
            .collect();
        // An end coefficient is the derivative at that end. Within rounding
        // of zero at the segment's own end (a profile turning there, as a
        // half circle at its ends), the root is that end, already a break:
        // read the end with its nearest certain neighbour's sign, so the
        // windows beside it are not halved for ever.
        let last = signs.len() - 1;
        if lo <= 0.0
            && signs[0] == 0
            && let Some(&sign) = signs.iter().find(|&&s| s != 0)
        {
            signs[0] = sign;
        }
        if hi >= 1.0
            && signs[last] == 0
            && let Some(&sign) = signs.iter().rev().find(|&&s| s != 0)
        {
            signs[last] = sign;
        }
        let known = signs.iter().all(|&s| s != 0);
        let variations = signs
            .windows(2)
            .filter(|w| w[0] != 0 && w[1] != 0 && w[0] != w[1])
            .count();
        if known && variations == 0 {
            continue;
        }
        // One root when the signs change once, or when the ends' signs are
        // opposite and the polynomial is strictly monotone (its derivative's
        // coefficients, the differences, all of one certain sign): an
        // interior coefficient within rounding of zero then hides nothing.
        let ends = (signs[0], signs[signs.len() - 1]);
        let monotone = c.len() > 1 && {
            let rising = c[1] > c[0];
            c.windows(2).all(|w| {
                let step = w[1] - w[0];
                if rising {
                    step > 2.0 * guard
                } else {
                    step < -2.0 * guard
                }
            })
        };
        if (known && variations == 1) || (ends.0 * ends.1 == -1 && monotone) {
            roots.push(bisect_root(&c, lo, hi));
            continue;
        }
        if depth >= MAX_ROOT_DEPTH {
            return None;
        }
        let (left, right) = split_scalar(&c);
        let mid = f64::midpoint(lo, hi);
        stack.push((left, lo, mid, depth + 1));
        stack.push((right, mid, hi, depth + 1));
    }
    roots.compact_sort_by(f64::total_cmp);
    Some(roots)
}

/// De Casteljau split of scalar Bernstein coefficients at a half.
fn split_scalar(c: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let n = c.len();
    let mut level = c.to_vec();
    let mut left = Vec::with_capacity(n);
    let mut right = Vec::with_capacity(n);
    left.push(level[0]);
    right.push(level[n - 1]);
    for k in 1..n {
        for i in 0..n - k {
            level[i] = f64::midpoint(level[i], level[i + 1]);
        }
        left.push(level[0]);
        right.push(level[n - 1 - k]);
    }
    right.reverse();
    (left, right)
}

/// Scalar Bernstein polynomial at local `s`.
fn bernstein(c: &[f64], s: f64) -> f64 {
    let mut level = c.to_vec();
    for k in 1..c.len() {
        for i in 0..c.len() - k {
            level[i] = (1.0 - s).mul_add(level[i], s * level[i + 1]);
        }
    }
    level[0]
}

/// The one root of a polynomial whose coefficients change sign once, by
/// bisection, as a parameter in `[lo, hi]`.
fn bisect_root(c: &[f64], lo: f64, hi: f64) -> f64 {
    let start = c[0] > 0.0;
    let (mut a, mut b) = (0.0_f64, 1.0_f64);
    for _ in 0..BISECTIONS {
        let mid = f64::midpoint(a, b);
        if !(a < mid && mid < b) {
            break;
        }
        if (bernstein(c, mid) > 0.0) == start {
            a = mid;
        } else {
            b = mid;
        }
    }
    (hi - lo).mul_add(f64::midpoint(a, b), lo)
}

/// Where an arc ends in parameter space: on the break `index` of `A`'s
/// (`OnV`) or `B`'s (`OnW`) projection, inside the other's cell `cell`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Node {
    OnV { index: usize, cell: usize },
    OnW { index: usize, cell: usize },
}

/// One monotone arc of the zero set in one cell.
#[derive(Debug, Clone, Copy)]
struct Arc {
    /// Parameters at the arc's ends, at its lower and upper value.
    v: [f64; 2],
    w: [f64; 2],
    nodes: [Node; 2],
}

/// The two walls and the zero set's arcs.
struct Section<'a> {
    a: &'a RightWall,
    b: &'a RightWall,
    f: Projection<'a>,
    g: Projection<'a>,
    /// `D_a · D_b`.
    c: f64,
    sine_sq: f64,
    arcs: Vec<Arc>,
}

/// An exact point of the zero set: its parameters on both profiles.
#[derive(Debug, Clone, Copy)]
struct Sample {
    point: Point3,
    v: f64,
    w: f64,
}

impl Section<'_> {
    /// Parameters at `τ` along arc `i`.
    fn arc_params(&self, i: usize, tau: f64) -> (f64, f64) {
        let arc = &self.arcs[i];
        if tau <= 0.0 {
            return (arc.v[0], arc.w[0]);
        }
        if tau >= 1.0 {
            return (arc.v[1], arc.w[1]);
        }
        let (dv, dw) = (arc.v[1] - arc.v[0], arc.w[1] - arc.w[0]);
        let (mut lo, mut hi) = ((2.0 * tau - 1.0).max(0.0), (2.0 * tau).min(1.0));
        // φ(p) = f(v) − g(w) rises with p: f runs up the arc's values with
        // `p_v = p`, g down them with `p_w = 2τ − p`.
        for _ in 0..BISECTIONS {
            let mid = f64::midpoint(lo, hi);
            if !(lo < mid && mid < hi) {
                break;
            }
            let v = dv.mul_add(mid, arc.v[0]);
            let w = dw.mul_add(2.0f64.mul_add(tau, -mid), arc.w[0]);
            if self.f.at(v) < self.g.at(w) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let p = f64::midpoint(lo, hi);
        (
            dv.mul_add(p, arc.v[0]),
            dw.mul_add(2.0f64.mul_add(tau, -p), arc.w[0]),
        )
    }

    /// The heights `(u, u')` above each wall's first row at `(v, w)`, and the
    /// point: the closest pair of the two rulings, whose gap is the zero
    /// set's residual.
    fn heights(&self, v: f64, w: f64) -> (f64, f64, Point3) {
        let pa = self.a.profile.evaluate(v);
        let pb = self.b.profile.evaluate(w);
        let r = pb - pa;
        let (ra, rb) = (self.a.axis.dot(r), self.b.axis.dot(r));
        let u = self.c.mul_add(-rb, ra) / self.sine_sq;
        let u2 = self.c.mul_add(ra, -rb) / self.sine_sq;
        let qa = pa + self.a.axis * u;
        let qb = pb + self.b.axis * u2;
        let point = qa + (qb - qa) * 0.5;
        (u, u2, point)
    }

    fn sample(&self, v: f64, w: f64) -> Sample {
        let (_, _, point) = self.heights(v, w);
        Sample { point, v, w }
    }

    /// The arc holding the parameter pair `(v, w)` of a point of the zero
    /// set, and its `τ` there.
    fn locate(&self, v: f64, w: f64) -> Option<(usize, f64)> {
        let slack_v = 1e-12 * (self.f.breaks[self.f.breaks.len() - 1] - self.f.breaks[0]);
        let slack_w = 1e-12 * (self.g.breaks[self.g.breaks.len() - 1] - self.g.breaks[0]);
        let mut best: Option<(usize, f64, f64)> = None;
        for (i, arc) in self.arcs.iter().enumerate() {
            let (v0, v1) = (arc.v[0].min(arc.v[1]), arc.v[0].max(arc.v[1]));
            let (w0, w1) = (arc.w[0].min(arc.w[1]), arc.w[0].max(arc.w[1]));
            if v < v0 - slack_v || v > v1 + slack_v || w < w0 - slack_w || w > w1 + slack_w {
                continue;
            }
            let pv = ((v - arc.v[0]) / (arc.v[1] - arc.v[0])).clamp(0.0, 1.0);
            let pw = ((w - arc.w[0]) / (arc.w[1] - arc.w[0])).clamp(0.0, 1.0);
            // Both fractions agree on the arc; prefer the arc where they do.
            let disagreement = (pv - pw).abs();
            if best.is_none_or(|(_, _, d)| disagreement < d) {
                best = Some((i, f64::midpoint(pv, pw), disagreement));
            }
        }
        best.map(|(i, tau, _)| (i, tau))
    }
}

/// Build the arcs of the zero set cell by cell. `None` when an arc's range
/// is too short to read, or its ends cannot be told apart (the zero set
/// passes within rounding of a corner of a cell: a tangency of the walls,
/// or a crossing at a side ruling's end).
fn build_arcs(f: &Projection<'_>, g: &Projection<'_>) -> Option<Vec<Arc>> {
    let scale = f
        .values
        .iter()
        .chain(&g.values)
        .fold(1.0_f64, |m, &y| m.max(y.abs()));
    let ytol = 4096.0 * f64::EPSILON * scale;
    let mut arcs = Vec::new();
    for k in 0..f.cells() {
        let (fmin, fmax) = f.range(k);
        for l in 0..g.cells() {
            let (gmin, gmax) = g.range(l);
            let (y0, y1) = (fmin.max(gmin), fmax.min(gmax));
            if y1 - y0 < -ytol {
                continue;
            }
            if y1 - y0 <= ytol {
                return None;
            }
            // Each end on whichever range ends first there.
            let mut v = [0.0; 2];
            let mut w = [0.0; 2];
            let mut nodes = [Node::OnV { index: 0, cell: 0 }; 2];
            for (e, (y, from_f)) in [(y0, fmin > gmin), (y1, fmax < gmax)]
                .into_iter()
                .enumerate()
            {
                let (fend, gend) = if e == 0 { (fmin, gmin) } else { (fmax, gmax) };
                if (fend - gend).abs() <= ytol {
                    return None;
                }
                if from_f {
                    let index = if (f.values[k] - y).abs() <= (f.values[k + 1] - y).abs() {
                        k
                    } else {
                        k + 1
                    };
                    v[e] = f.breaks[index];
                    w[e] = g.inverse(l, y);
                    nodes[e] = Node::OnV { index, cell: l };
                } else {
                    let index = if (g.values[l] - y).abs() <= (g.values[l + 1] - y).abs() {
                        l
                    } else {
                        l + 1
                    };
                    w[e] = g.breaks[index];
                    v[e] = f.inverse(k, y);
                    nodes[e] = Node::OnW { index, cell: k };
                }
            }
            // An arc whose ends meet exactly in either parameter has no
            // direction to chain along.
            #[allow(clippy::float_cmp)]
            let collapsed = v[0] == v[1] || w[0] == w[1];
            if collapsed {
                return None;
            }
            arcs.push(Arc { v, w, nodes });
        }
    }
    Some(arcs)
}

/// Whether `node` lies on the edge of the parameter rectangle.
fn on_domain_edge(node: Node, f: &Projection<'_>, g: &Projection<'_>) -> bool {
    match node {
        Node::OnV { index, .. } => index == 0 || index == f.breaks.len() - 1,
        Node::OnW { index, .. } => index == 0 || index == g.breaks.len() - 1,
    }
}

/// A chain's arcs in order, each with its direction (`true`: lower value to
/// upper).
type Chain = Vec<(usize, bool)>;

/// A cut along a chain: its position and the exact sample there, if any.
type Mark = (f64, Option<Sample>);

/// A stretch of one arc, from `τ` to `τ`, either way along it.
#[derive(Debug, Clone, Copy)]
struct Stretch {
    arc: usize,
    from: f64,
    to: f64,
}

/// The chains of arcs joined at shared nodes, each as its arcs and their
/// directions (`true`: lower value to upper), and whether it closes.
fn chains(section: &Section<'_>) -> Option<Vec<(Chain, bool)>> {
    let arcs = &section.arcs;
    let partner = |i: usize, end: usize| -> Option<Option<(usize, usize)>> {
        let node = arcs[i].nodes[end];
        let mut found = None;
        for (j, other) in arcs.iter().enumerate() {
            for (e, &n) in other.nodes.iter().enumerate() {
                if (j, e) != (i, end) && n == node {
                    if found.is_some() {
                        return None;
                    }
                    found = Some((j, e));
                }
            }
        }
        // Interior nodes join exactly two arcs; edge nodes end a chain.
        if on_domain_edge(node, &section.f, &section.g) != found.is_none() {
            return None;
        }
        Some(found)
    };
    let mut used = vec![false; arcs.len()];
    let mut out = Vec::new();
    // Open chains first, from a domain-edge end; then cycles.
    let mut starts: Vec<(usize, usize)> = Vec::new();
    for i in 0..arcs.len() {
        for end in 0..2 {
            if partner(i, end)?.is_none() {
                starts.push((i, end));
            }
        }
    }
    let cycle_starts: Vec<(usize, usize)> = (0..arcs.len()).map(|i| (i, 0)).collect();
    for (open, list) in [(true, starts), (false, cycle_starts)] {
        for (first, end) in list {
            if used[first] {
                continue;
            }
            let mut chain = Vec::new();
            let (mut i, mut entry) = (first, end);
            loop {
                used[i] = true;
                // Leaving by the other end.
                chain.push((i, entry == 0));
                let exit = 1 - entry;
                match partner(i, exit)? {
                    None => break,
                    Some((j, e)) => {
                        if j == first {
                            break;
                        }
                        if used[j] {
                            return None;
                        }
                        i = j;
                        entry = e;
                    }
                }
            }
            out.push((chain, !open));
        }
    }
    Some(out)
}

/// The plan distance from `point` to `wall`'s carrier, from a foot of the
/// profile found by Newton's method from `seed`; `None` when it does not
/// settle. A step settles once it moves the foot by no more than the
/// rounding of coordinates at the point's magnitude (or the parameter by its
/// own rounding).
fn carrier_distance(wall: &RightWall, point: Point3, seed: f64) -> Option<f64> {
    let (lo, hi) = wall.profile.domain();
    let flat = |d: Vec3| d - wall.axis * wall.axis.dot(d);
    let rounding = 64.0 * f64::EPSILON * magnitude([&point]);
    let mut t = seed.clamp(lo, hi);
    for _ in 0..40 {
        let [p, d1, d2] = wall.profile.derivatives2(t);
        let gap = flat(Point3::new(p.x(), p.y(), p.z()) - point);
        let (d1, d2) = (flat(d1), flat(d2));
        let slope = d1.dot(d1) + gap.dot(d2);
        let grad = gap.dot(d1);
        if !(slope > 0.0) {
            return None;
        }
        let next = (t - grad / slope).clamp(lo, hi);
        let settled = (next - t).abs() * d1.length() <= rounding
            || (next - t).abs() <= 4.0 * f64::EPSILON * (hi - lo).max(t.abs());
        t = next;
        if settled {
            let p = wall.profile.evaluate(t);
            return Some(flat(p - point).length());
        }
    }
    None
}

/// Sections of two whole right walls whose axes are skew, as fitted curves
/// over `[0, 1]`; see the module docs. `fit` is the target distance of the
/// fitted curve from both carriers at the measured points. `Some` of none
/// when the carriers' meeting misses both faces; `None` (the caller's
/// general intersection) when the axes are within about a milliradian of
/// parallel, a projection cannot be read as monotone pieces, the zero set
/// passes within rounding of a cell corner, a cut or a kept piece's end on a
/// side ruling lies within `margin` of a row height or of the other wall's
/// side ruling, a kept piece closes on itself or is shorter than `margin`,
/// `fit` is finer than the coordinates' rounding lets it be measured, or a
/// fit does not reach `fit` within its budget.
pub(crate) fn skew_wall_sections(
    a: &RightWall,
    b: &RightWall,
    margin: f64,
    fit: f64,
) -> Option<Vec<(NurbsCurve, (f64, f64))>> {
    let c = a.axis.dot(b.axis);
    let sine_sq = c.mul_add(-c, 1.0);
    if !(sine_sq > 1e-6) {
        return None;
    }
    let m = a.axis.cross(b.axis).normalize().ok()?;
    let f = Projection::new(&a.profile, m)?;
    let g = Projection::new(&b.profile, m)?;
    let arcs = build_arcs(&f, &g)?;
    let section = Section {
        a,
        b,
        f,
        g,
        c,
        sine_sq,
        arcs,
    };
    if section.arcs.is_empty() {
        return Some(Vec::new());
    }
    let (la, lb) = (a.hi - a.lo, b.hi - b.lo);
    let slack = margin + a.roundoff + b.roundoff;
    // The fit is held to the target asked for, never loosened: its
    // measurement settles feet to 64 rounding units of the coordinates'
    // magnitude and refines spans past a quarter of the target, so a target
    // under 256 of those units (a part placed far from the origin) is past
    // what it can resolve, and the pair is left to the general intersection.
    let resolution = 256.0
        * f64::EPSILON
        * magnitude(
            a.profile
                .control_points()
                .iter()
                .chain(a.far_profile.control_points())
                .chain(b.profile.control_points())
                .chain(b.far_profile.control_points()),
        );
    if !(fit > resolution) {
        return None;
    }

    // Cuts: where a row of either wall crosses the other's carrier, read as
    // phase EF reads those row edges against the other wall.
    let mut cuts: Vec<(usize, f64, Sample)> = Vec::new();
    let sides_a = {
        let (s0, s1) = a.profile.domain();
        [a.profile.evaluate(s0), a.profile.evaluate(s1)]
    };
    let sides_b = {
        let (s0, s1) = b.profile.domain();
        [b.profile.evaluate(s0), b.profile.evaluate(s1)]
    };
    let near_side = |wall: &RightWall, sides: &[Point3; 2], on: Point3| {
        sides
            .iter()
            .any(|&q| super::plan_distance(wall.axis, q, on) <= margin)
    };
    for row in [&a.profile, &a.far_profile] {
        for crossing in planar_crossings(row, row.domain(), &b.profile, b.profile.domain(), b.axis)?
        {
            let point = row.evaluate(crossing.t);
            let u2 = height(b.axis, point) - b.lo;
            if (u2.abs() <= slack || (u2 - lb).abs() <= slack)
                || near_side(a, &sides_a, a.profile.evaluate(crossing.t))
                || near_side(b, &sides_b, b.profile.evaluate(crossing.s))
            {
                return None;
            }
            let (arc, tau) = section.locate(crossing.t, crossing.s)?;
            cuts.push((
                arc,
                tau,
                Sample {
                    point,
                    v: crossing.t,
                    w: crossing.s,
                },
            ));
        }
    }
    for row in [&b.profile, &b.far_profile] {
        for crossing in planar_crossings(row, row.domain(), &a.profile, a.profile.domain(), a.axis)?
        {
            let point = row.evaluate(crossing.t);
            let u = height(a.axis, point) - a.lo;
            if (u.abs() <= slack || (u - la).abs() <= slack)
                || near_side(b, &sides_b, b.profile.evaluate(crossing.t))
                || near_side(a, &sides_a, a.profile.evaluate(crossing.s))
            {
                return None;
            }
            let (arc, tau) = section.locate(crossing.s, crossing.t)?;
            cuts.push((
                arc,
                tau,
                Sample {
                    point,
                    v: crossing.s,
                    w: crossing.t,
                },
            ));
        }
    }

    let inside = |v: f64, w: f64| -> Option<bool> {
        let (u, u2, _) = section.heights(v, w);
        if u < -slack || u > la + slack || u2 < -slack || u2 > lb + slack {
            return Some(false);
        }
        if u <= slack || u >= la - slack || u2 <= slack || u2 >= lb - slack {
            return None;
        }
        Some(true)
    };

    let mut out = Vec::new();
    for (chain, closed) in chains(&section)? {
        // Positions along the chain: arc order plus τ in travel direction.
        let travel = |slot: usize, tau: f64| {
            let (_, up) = chain[slot];
            #[allow(clippy::cast_precision_loss)]
            let at = slot as f64 + if up { tau } else { 1.0 - tau };
            at
        };
        let mut marks: Vec<Mark> = Vec::new();
        for (arc, tau, sample) in &cuts {
            if let Some(slot) = chain.iter().position(|&(i, _)| i == *arc) {
                marks.push((travel(slot, *tau), Some(*sample)));
            }
        }
        #[allow(clippy::cast_precision_loss)]
        let total = chain.len() as f64;
        if closed {
            if marks.is_empty() {
                let (v, w) = section.arc_params(chain[0].0, 0.5);
                if inside(v, w)? {
                    // A closed section clear of every row: left to the
                    // general intersection.
                    return None;
                }
                continue;
            }
        } else {
            marks.push((0.0, None));
            marks.push((total, None));
        }
        marks.compact_sort_by(|x, y| x.0.total_cmp(&y.0));
        if marks.windows(2).any(|w| !(w[0].0 < w[1].0)) {
            return None;
        }
        let pairs: Vec<(Mark, Mark)> = if closed {
            let n = marks.len();
            (0..n)
                .map(|i| {
                    let next = marks[(i + 1) % n];
                    let to = if i + 1 == n { next.0 + total } else { next.0 };
                    (marks[i], (to, next.1))
                })
                .collect()
        } else {
            marks.windows(2).map(|w| (w[0], w[1])).collect()
        };
        for ((from, start), (to, end)) in pairs {
            let stretches = stretches(&chain, from, to);
            let middle = {
                let mid = f64::midpoint(from, to);
                let (arc, tau) = position(&chain, mid);
                section.arc_params(arc, tau)
            };
            if !inside(middle.0, middle.1)? {
                continue;
            }
            // An end of an open chain lies on one wall's side ruling, where
            // no cut was read: a row of either wall meeting the other carrier
            // just past a side ruling, outside its profile's domain, is
            // missed by the crossings above (and by phase EF). So the end
            // must lie clear of both walls' rows and of the other wall's side
            // rulings by the margin, or the pair is left to the general
            // intersection.
            for (mark, last) in [(start, false), (end, true)] {
                if mark.is_some() {
                    continue;
                }
                let (arc, up) = if last {
                    chain[chain.len() - 1]
                } else {
                    chain[0]
                };
                let arc = &section.arcs[arc];
                // Travel up an arc leaves by its upper end.
                let index = usize::from(up == last);
                let (v, w) = (arc.v[index], arc.w[index]);
                let clear_of_other_sides = match arc.nodes[index] {
                    Node::OnV { .. } => !near_side(b, &sides_b, b.profile.evaluate(w)),
                    Node::OnW { .. } => !near_side(a, &sides_a, a.profile.evaluate(v)),
                };
                if inside(v, w) != Some(true) || !clear_of_other_sides {
                    return None;
                }
            }
            let fitted = fit_piece(&section, &stretches, start, end, fit, margin)?;
            out.push(fitted);
        }
    }
    Some(out)
}

/// The arc and its `τ` at chain position `at` (positions past the end of a
/// closed chain wrap round it).
fn position(chain: &[(usize, bool)], at: f64) -> (usize, f64) {
    let floor = at.floor().max(0.0);
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let slot = (floor as usize) % chain.len();
    let local = (at - floor).clamp(0.0, 1.0);
    let (arc, up) = chain[slot];
    (arc, if up { local } else { 1.0 - local })
}

/// The stretches of arcs between chain positions `from < to`, which may pass
/// the end of a closed chain once.
fn stretches(chain: &[(usize, bool)], from: f64, to: f64) -> Vec<Stretch> {
    let mut out = Vec::new();
    // Positions count whole arcs, so the number of arcs met is exact.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let slots = (to - from.floor()).ceil().max(0.0) as usize;
    let mut floor = from.floor();
    for _ in 0..slots {
        let (at, next) = (from.max(floor), to.min(floor + 1.0));
        if at < next {
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let slot = (floor.max(0.0) as usize) % chain.len();
            let (arc, up) = chain[slot];
            let tau = |q: f64| if up { q } else { 1.0 - q };
            out.push(Stretch {
                arc,
                from: tau(at - floor),
                to: tau(next - floor),
            });
        }
        floor += 1.0;
    }
    out
}

/// One fitted point: the exact sample and the stretch and `τ` it lies at
/// (for refining the segment after it).
#[derive(Debug, Clone, Copy)]
struct FitPoint {
    sample: Sample,
    stretch: usize,
    tau: f64,
}

/// Sample a piece's stretches, ends replaced by its cut samples, and fit a
/// cubic through them to `fit`.
fn fit_piece(
    section: &Section<'_>,
    stretches: &[Stretch],
    start: Option<Sample>,
    end: Option<Sample>,
    fit: f64,
    margin: f64,
) -> Option<(NurbsCurve, (f64, f64))> {
    let mut points: Vec<FitPoint> = Vec::new();
    for (si, st) in stretches.iter().enumerate() {
        for j in 0..=ARC_SAMPLES {
            if si > 0 && j == 0 {
                continue;
            }
            #[allow(clippy::cast_precision_loss)]
            let s = j as f64 / ARC_SAMPLES as f64;
            let tau = (st.to - st.from).mul_add(s, st.from);
            let (v, w) = section.arc_params(st.arc, tau);
            points.push(FitPoint {
                sample: section.sample(v, w),
                stretch: si,
                tau,
            });
        }
    }
    if let Some(s) = start {
        points[0].sample = s;
    }
    if let Some(s) = end {
        let last = points.len() - 1;
        points[last].sample = s;
    }
    // A stretch that is a sliver of its arc (a cut beside a cell boundary)
    // repeats one point: keep the ends, drop interior repeats.
    let scale = magnitude(points.iter().map(|p| &p.sample.point));
    let repeat = 1e-12 * scale;
    let last = points.len() - 1;
    let mut kept: Vec<FitPoint> = Vec::with_capacity(points.len());
    for (i, p) in points.iter().enumerate() {
        if i < last
            && kept
                .last()
                .is_some_and(|q: &FitPoint| (q.sample.point - p.sample.point).length() <= repeat)
        {
            continue;
        }
        while i == last
            && kept.len() > 1
            && kept
                .last()
                .is_some_and(|q: &FitPoint| (q.sample.point - p.sample.point).length() <= repeat)
        {
            kept.pop();
        }
        kept.push(*p);
    }
    let mut points = kept;
    let first = points[0].sample.point;
    let last = points[points.len() - 1].sample.point;
    if (first - last).length() <= margin {
        return None;
    }
    for _ in 0..MAX_FIT_ROUNDS {
        // Chord-length parameters; coincident neighbours cannot be fitted.
        let mut params = Vec::with_capacity(points.len());
        let mut acc = 0.0_f64;
        params.push(0.0);
        for pair in points.windows(2) {
            let chord = (pair[1].sample.point - pair[0].sample.point).length();
            if !(chord > 0.0) {
                return None;
            }
            acc += chord;
            params.push(acc);
        }
        for p in &mut params {
            *p /= acc;
        }
        let last = params.len() - 1;
        params[last] = 1.0;
        let locs: Vec<Point3> = points.iter().map(|p| p.sample.point).collect();
        let curve = interpolate_with_params(&locs, 3.min(locs.len() - 1), &params).ok()?;
        let mut bad = vec![false; points.len() - 1];
        let mut worst = 0.0_f64;
        for i in 0..points.len() - 1 {
            let (p, q) = (points[i].sample, points[i + 1].sample);
            for fraction in [0.25, 0.5, 0.75] {
                let at = (params[i + 1] - params[i]).mul_add(fraction, params[i]);
                let x = curve.evaluate(at);
                let da = carrier_distance(section.a, x, (q.v - p.v).mul_add(fraction, p.v));
                let db = carrier_distance(section.b, x, (q.w - p.w).mul_add(fraction, p.w));
                let residual = match (da, db) {
                    (Some(da), Some(db)) => da.max(db),
                    _ => f64::INFINITY,
                };
                worst = worst.max(residual);
                bad[i] |= residual > 0.25 * fit;
            }
        }
        if worst <= fit {
            return Some((curve, (0.0, 1.0)));
        }
        let mut refined = Vec::with_capacity(2 * points.len());
        for i in 0..points.len() - 1 {
            refined.push(points[i]);
            let split = bad[i] || (i > 0 && bad[i - 1]) || bad.get(i + 1).copied().unwrap_or(false);
            if split {
                let (p, q) = (points[i], points[i + 1]);
                // The segment lies on `q`'s stretch, from `p`'s τ there (the
                // stretch's start when `p` ends the previous one).
                let st = &stretches[q.stretch];
                let from = if p.stretch == q.stretch {
                    p.tau
                } else {
                    st.from
                };
                let tau = f64::midpoint(from, q.tau);
                let (v, w) = section.arc_params(st.arc, tau);
                refined.push(FitPoint {
                    sample: section.sample(v, w),
                    stretch: q.stretch,
                    tau,
                });
            }
        }
        refined.push(points[points.len() - 1]);
        if refined.len() > MAX_FIT_POINTS {
            return None;
        }
        points = refined;
    }
    None
}
