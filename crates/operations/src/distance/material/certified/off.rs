//! How far a whole curve stands off a surface or off another curve.
//!
//! Every edge is cut into rational Bézier arcs. A quantity that measures the
//! standoff is a polynomial along an arc, or a ratio of two, so its Bernstein
//! coefficients bound it over the whole arc: nothing between two samples is
//! missed. An arc whose coefficients say too little is halved.
//!
//! The coefficients are products of weights. Each arc's weights are scaled so
//! that the largest is about one, which keeps those products in range however
//! small or large the stored weights are, and a quotient that is no number, or
//! whose divisor has lost its digits, bounds nothing: it counts as infinite.

use super::shape::{Curve, Surface, ZERO, least, level, most, unit, vector};
use remus_math::nurbs::NurbsCurve;
use remus_math::nurbs::decompose::curve_to_bezier_segments;
use remus_math::vec::Vec3;
use std::f64::consts::FRAC_PI_2;

/// A standoff not worth halving an arc for.
const FINE: f64 = 1e-10;
/// Arcs one edge may be cut into.
const ARCS: usize = 4096;

/// A rational Bézier arc: its weighted control points, and the parameters
/// of its ends.
#[derive(Clone, Debug)]
pub(super) struct Arc {
    net: Vec<(Vec3, f64)>,
    lo: f64,
    hi: f64,
}

impl Arc {
    fn new(points: &[Vec3], weights: &[f64], lo: f64, hi: f64) -> Option<Self> {
        let scale = level(weights.iter().copied())?;
        let net: Vec<_> = points
            .iter()
            .zip(weights)
            .map(|(&p, &w)| (p * (w * scale), w * scale))
            .collect();
        net.iter()
            .all(|(p, _)| p.0.iter().all(|x| x.is_finite()))
            .then_some(Self { net, lo, hi })
    }

    /// The control points.
    fn points(&self) -> impl Iterator<Item = Vec3> + '_ {
        self.net.iter().map(|&(p, w)| p * (1.0 / w))
    }

    /// Cut at the share `f` of the arc.
    fn cut(&self, f: f64) -> [Self; 2] {
        let mut row = self.net.clone();
        let (mut first, mut last) = (Vec::with_capacity(row.len()), Vec::with_capacity(row.len()));
        while let (Some(&a), Some(&b)) = (row.first(), row.last()) {
            first.push(a);
            last.push(b);
            row = row
                .windows(2)
                .map(|w| {
                    (
                        w[0].0 * (1.0 - f) + w[1].0 * f,
                        w[0].1 * (1.0 - f) + w[1].1 * f,
                    )
                })
                .collect();
        }
        last.reverse();
        let mid = self.lo + (self.hi - self.lo) * f;
        [
            Self {
                net: first,
                lo: self.lo,
                hi: mid,
            },
            Self {
                net: last,
                lo: mid,
                hi: self.hi,
            },
        ]
    }

    fn at(&self, f: f64) -> Vec3 {
        let mut row = self.net.clone();
        while row.len() > 1 {
            for i in 0..row.len() - 1 {
                row[i] = (
                    row[i].0 * (1.0 - f) + row[i + 1].0 * f,
                    row[i].1 * (1.0 - f) + row[i + 1].1 * f,
                );
            }
            row.pop();
        }
        row.first().map_or(ZERO, |&(p, w)| p * (1.0 / w))
    }

    /// The same points run at another pace, its middle where the share `f`
    /// of the arc was. `None` where the weights part too far for that.
    fn paced(&self, f: f64) -> Option<Self> {
        let step = f / (1.0 - f);
        if !(step.is_normal() && step > 0.0) {
            return None;
        }
        let mut pace = 1.0;
        let mut paces = Vec::with_capacity(self.net.len());
        for &(_, w) in &self.net {
            paces.push((pace, w * pace));
            pace *= step;
        }
        let scale = level(paces.iter().map(|p| p.1))?;
        let mut out = self.clone();
        for ((p, w), (pace, _)) in out.net.iter_mut().zip(paces) {
            (*p, *w) = (*p * pace * scale, *w * pace * scale);
        }
        Some(out)
    }

    fn turned(mut self) -> Self {
        self.net.reverse();
        (self.lo, self.hi) = (self.hi, self.lo);
        self
    }
}

/// The arcs of a curve over `[lo, hi]`, in order. `None` for a weight or a
/// coordinate that is no number.
pub(super) fn arcs(curve: &Curve, lo: f64, hi: f64) -> Option<Vec<Arc>> {
    let conic = |lo: f64, hi: f64, weight: f64, peak: Vec3, o: Vec3| {
        let ends = [curve.jet(lo).p, curve.jet(hi).p];
        Arc::new(
            &[ends[0], o + (peak - o) * (1.0 / weight), ends[1]],
            &[1.0, weight, 1.0],
            lo,
            hi,
        )
    };
    let cut = |most: f64| {
        // Curves run over at most a turn or a few units.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let n = ((hi - lo) / most).ceil().clamp(1.0, 64.0) as u32;
        let step = (hi - lo) / f64::from(n);
        (0..n).map(move |k| {
            let from = lo + step * f64::from(k);
            (from, if k + 1 == n { hi } else { from + step })
        })
    };
    match curve {
        Curve::Point(p) => Some(vec![Arc::new(&[*p], &[1.0], lo, hi)?]),
        Curve::Line(..) => Some(vec![Arc::new(
            &[curve.jet(lo).p, curve.jet(hi).p],
            &[1.0, 1.0],
            lo,
            hi,
        )?]),
        Curve::Ellipse { frame, .. } => cut(FRAC_PI_2)
            .map(|(a, b)| {
                let half = 0.5 * (b - a);
                conic(a, b, half.cos(), curve.jet(a.midpoint(b)).p, frame.o)
            })
            .collect(),
        Curve::Hyperbola { frame, .. } => cut(1.0)
            .map(|(a, b)| {
                let half = 0.5 * (b - a);
                conic(a, b, half.cosh(), curve.jet(a.midpoint(b)).p, frame.o)
            })
            .collect(),
        Curve::Parabola { .. } => {
            let (a, b) = (curve.jet(lo), curve.jet(hi));
            let mid = a.p + a.d[0] * (0.5 * (hi - lo));
            Some(vec![Arc::new(&[a.p, mid, b.p], &[1.0; 3], lo, hi)?])
        }
        Curve::Nurbs(c) => {
            let mut out = Vec::new();
            for arc in spans(c)? {
                if arc.hi > lo && arc.lo < hi {
                    out.push(part(&arc, arc.lo.max(lo), arc.hi.min(hi)));
                }
            }
            (!out.is_empty()).then_some(out)
        }
    }
}

/// The Bézier spans of a spline.
fn spans(c: &NurbsCurve) -> Option<Vec<Arc>> {
    curve_to_bezier_segments(c)
        .ok()?
        .iter()
        .map(|s| {
            let points: Vec<_> = s.control_points().iter().map(|&p| vector(p)).collect();
            let (lo, hi) = s.domain();
            Arc::new(&points, s.weights(), lo, hi)
        })
        .collect()
}

/// The part of an arc between two of its parameters.
fn part(arc: &Arc, lo: f64, hi: f64) -> Arc {
    let mut out = arc.clone();
    if hi < out.hi {
        let [first, _] = out.cut((hi - out.lo) / (out.hi - out.lo));
        out = first;
        out.hi = hi;
    }
    if lo > out.lo {
        let [_, last] = out.cut((lo - out.lo) / (out.hi - out.lo));
        out = last;
        out.lo = lo;
    }
    out
}

/// The product of two polynomials in Bernstein form.
fn times<A: Copy, B: Copy, C: std::ops::AddAssign + Copy>(
    a: &[A],
    b: &[B],
    zero: C,
    product: impl Fn(A, B, f64) -> C,
) -> Vec<C> {
    let binomials = |n: usize| {
        let mut row = vec![1.0_f64; n + 1];
        for k in 1..=n {
            #[allow(clippy::cast_precision_loss)]
            let next = row[k - 1] * (n + 1 - k) as f64 / k as f64;
            row[k] = next;
        }
        row
    };
    let (n, m) = (a.len() - 1, b.len() - 1);
    let (x, y, z) = (binomials(n), binomials(m), binomials(n + m));
    let mut out = vec![zero; n + m + 1];
    for (i, &p) in a.iter().enumerate() {
        for (j, &q) in b.iter().enumerate() {
            out[i + j] += product(p, q, x[i] * y[j] / z[i + j]);
        }
    }
    out
}

fn product(a: &[f64], b: &[f64]) -> Vec<f64> {
    times(a, b, 0.0, |x, y, share| x * y * share)
}

/// A quotient of coefficients that bounds something: infinite where the
/// divisor is not a positive number with all its digits.
fn quotient(over: f64, under: f64) -> f64 {
    if under > 0.0 && under.is_normal() && over.is_finite() {
        over / under
    } else {
        f64::INFINITY
    }
}

/// The most a ratio of two polynomials can be, the lower one positive.
fn ratio(over: &[f64], under: &[f64]) -> f64 {
    most(over.iter().zip(under).map(|(a, &b)| quotient(a.abs(), b)))
}

/// A bound of how far an arc stands off a surface, infinite where there is
/// none.
fn standoff(surface: &Surface, arc: &Arc) -> f64 {
    most([bound(surface, arc)])
}

fn bound(surface: &Surface, arc: &Arc) -> f64 {
    let w: Vec<f64> = arc.net.iter().map(|n| n.1).collect();
    let along = |o: Vec3, d: Vec3| -> Vec<f64> {
        arc.net.iter().map(|&(p, w)| (p - o * w).dot(d)).collect()
    };
    // The square of one coordinate, or the sum of several.
    let squares = |parts: &[(&[f64], f64)]| -> Vec<f64> {
        let mut sum = vec![0.0; 2 * w.len() - 1];
        for (part, scale) in parts {
            for (s, x) in sum.iter_mut().zip(product(part, part)) {
                *s += x * scale;
            }
        }
        sum
    };
    let square = product(&w, &w);
    match surface {
        Surface::Plane { o, n, .. } => ratio(&along(*o, *n), &w),
        Surface::Cylinder { frame, r } => {
            let (x, y) = (along(frame.o, frame.x), along(frame.o, frame.y));
            let off = squares(&[(&x, 1.0), (&y, 1.0), (&w, -r * r)]);
            ratio(&off, &square) / r
        }
        Surface::Sphere { frame, r } => {
            let [x, y, z] = [frame.x, frame.y, frame.z].map(|d| along(frame.o, d));
            let off = squares(&[(&x, 1.0), (&y, 1.0), (&z, 1.0), (&w, -r * r)]);
            ratio(&off, &square) / r
        }
        Surface::Cone { frame, sin, cos } => {
            let [x, y, z] = [frame.x, frame.y, frame.z].map(|d| along(frame.o, d));
            // The apex is on the cone.
            let apex = most(arc.points().map(|p| (p - frame.o).length()));
            let least = least(z.iter().zip(&w).map(|(z, w)| z / w)) * cos;
            // Neither holds for a value that is no number.
            if !(least > 0.0 && least.is_finite() && sin * cos > 0.0) {
                return apex;
            }
            let s = sin * sin;
            let off = squares(&[(&x, s), (&y, s), (&z, -cos * cos)]);
            (ratio(&off, &square) / least).min(apex)
        }
        Surface::Torus { frame, big, small } => {
            let [x, y, z] = [frame.x, frame.y, frame.z].map(|d| along(frame.o, d));
            // With `d` the distance to the centre circle and `e` to the
            // point of it across the axis, `(d² − r²)(e² − r²)` is
            // `(|p|² + R² − r²)² − 4R²ρ²`, or `m² + 4R²(z² − r²)` with
            // `m = |p|² − R² − r²`: that has no fourth power of a large
            // `R` to cancel.
            let level = -(big * big + small * small);
            let m = squares(&[(&x, 1.0), (&y, 1.0), (&z, 1.0), (&w, level)]);
            let tall = squares(&[(&z, 1.0), (&w, -small * small)]);
            let off: Vec<f64> = product(&m, &m)
                .iter()
                .zip(product(&tall, &square))
                .map(|(a, b)| a + 4.0 * big * big * b)
                .collect();
            let fourth = product(&square, &square);
            let flat: Vec<_> = x
                .iter()
                .zip(&y)
                .zip(&w)
                .map(|((a, b), w)| (a / w, b / w))
                .collect();
            let middle = flat
                .iter()
                .fold((0.0, 0.0), |(a, b), (x, y)| (a + x, b + y));
            let length = f64::hypot(middle.0, middle.1);
            let rho = if length > 0.0 {
                let along = |(x, y): &(f64, f64)| (x * middle.0 + y * middle.1) / length;
                least(flat.iter().map(along)).max(0.0)
            } else {
                0.0
            };
            let above = least(z.iter().zip(&w).map(|(z, w)| z / w));
            let below = least(z.iter().zip(&w).map(|(z, w)| -z / w));
            let height = above.max(below).max(0.0);
            let least = (rho + big - small) * (rho + big + small) + height * height;
            if least > 0.0 && least.is_finite() {
                ratio(&off, &fourth) / least / small
            } else {
                f64::INFINITY
            }
        }
        // Splines are met by their own sides only.
        Surface::Nurbs(_) => f64::INFINITY,
    }
}

/// A circle along or round a torus, where it stands off by its own numbers.
fn round(surface: &Surface, curve: &Curve) -> Option<f64> {
    let (Surface::Torus { frame, big, small }, Curve::Ellipse { frame: c, a, b }) =
        (surface, curve)
    else {
        return None;
    };
    #[allow(clippy::float_cmp)] // A stored circle has one radius.
    if a != b {
        return None;
    }
    let w = c.o - frame.o;
    let height = w.dot(frame.z);
    let side = w - frame.z * height;
    // Round the axis.
    let tilt = c.z.cross(frame.z).length();
    let along = side.length() + a * tilt + ((a - big).hypot(height) - small).abs();
    // Round the tube.
    let across = unit(side).map_or(f64::INFINITY, |e| {
        let tilt = c.z.cross(frame.z.cross(e)).length();
        (side.length() - big).hypot(height) + (a - small).abs() + a * tilt
    });
    let off = along.min(across);
    (off <= FINE).then_some(off)
}

/// How far any point of a curve stands off a surface: a proven bound, and
/// infinite where there is none below `limit`.
pub(super) fn surface(surface: &Surface, curve: &Curve, lo: f64, hi: f64, limit: f64) -> f64 {
    let rounding = 16.0 * f64::EPSILON * (surface.size() + curve.size());
    if let Some(off) = round(surface, curve) {
        return off + rounding;
    }
    let Some(mut stack) = arcs(curve, lo, hi) else {
        return f64::INFINITY;
    };
    let (mut worst, mut count) = (0.0_f64, 0);
    while let Some(arc) = stack.pop() {
        count += 1;
        let off = standoff(surface, &arc);
        // Halving settles a bound that is loose, not a curve that is off.
        let point = |f: f64| {
            let p = arc.at(f);
            Arc::new(&[p], &[1.0], 0.0, 0.0).map_or(f64::INFINITY, |p| standoff(surface, &p))
        };
        if off <= FINE || off <= worst {
            worst = worst.max(off);
            continue;
        }
        let near = most([0.0, 0.5, 1.0].map(point));
        if off <= 2.0 * near && off <= limit {
            worst = worst.max(off);
            continue;
        }
        if count + stack.len() > ARCS || near > limit {
            if off > limit {
                return f64::INFINITY;
            }
            worst = worst.max(off);
            continue;
        }
        stack.extend(arc.cut(0.5));
    }
    worst + rounding
}

/// A side of a spline patch, cut into its spans.
pub(super) struct Side {
    pub(super) curve: Curve,
    pub(super) lo: f64,
    pub(super) hi: f64,
    spans: Vec<Arc>,
}

impl Side {
    pub(super) fn new(c: &NurbsCurve) -> Option<Self> {
        let (lo, hi) = c.domain();
        Some(Self {
            curve: Curve::Nurbs(Box::new(c.clone())),
            lo,
            hi,
            spans: spans(c)?,
        })
    }

    /// A joint of the spans as good as at `t`, or `t`.
    fn snap(&self, t: f64) -> f64 {
        let near = 1e-12 * (self.hi - self.lo);
        let mut joints = self.spans.iter().map(|s| s.hi);
        joints.find(|s| (s - t).abs() <= near).unwrap_or(t)
    }

    /// The arcs from one parameter to another, either way.
    fn between(&self, from: f64, to: f64) -> Vec<Arc> {
        let (lo, hi) = (from.min(to), from.max(to));
        let mut out: Vec<Arc> = self
            .spans
            .iter()
            .filter(|s| s.hi > lo && s.lo < hi)
            .map(|s| part(s, s.lo.max(lo), s.hi.min(hi)))
            .collect();
        if to < from {
            out.reverse();
            out = out.into_iter().map(Arc::turned).collect();
        }
        out
    }

    /// The farthest any point of a stretch of the side is from `p`.
    pub(super) fn reach(&self, from: f64, to: f64, p: Vec3) -> f64 {
        let arcs = self.between(from, to);
        most(arcs.iter().flat_map(Arc::points).map(|q| (q - p).length()))
    }

    /// The most two sides over the same knots differ at one parameter.
    pub(super) fn apart(&self, other: &Self) -> f64 {
        if self.spans.len() != other.spans.len() {
            return f64::INFINITY;
        }
        let pairs = self.spans.iter().zip(&other.spans);
        most(pairs.map(|(a, b)| difference(a, b)))
    }

    /// A bound of how far a curve and the stretch of the side between two
    /// parameters stand off one another: every point of either is that close
    /// to a point of the other. Infinite where none below `limit` is proven.
    pub(super) fn follows(
        &self,
        curve: &Curve,
        (lo, hi): (f64, f64),
        (from, to): (f64, f64),
        nearest: &dyn Fn(Vec3, f64, f64) -> (f64, f64),
        limit: f64,
    ) -> f64 {
        let rounding = 16.0 * f64::EPSILON * (curve.size() + self.curve.size());
        let ends = most(
            [(lo, from), (hi, to)].map(|(t, s)| (curve.jet(t).p - self.curve.jet(s).p).length()),
        );
        if ends > limit {
            return f64::INFINITY;
        }
        let off = match curve {
            Curve::Point(p) => self.reach(from, to, *p),
            // The side stays by the segment, and runs from end to end of it.
            Curve::Line(..) => {
                let (p, q) = (curve.jet(lo).p, curve.jet(hi).p);
                let d = q - p;
                let square = d.dot(d);
                let arcs = self.between(from, to);
                most(arcs.iter().flat_map(Arc::points).map(|c| {
                    let f = ((c - p).dot(d) / square).clamp(0.0, 1.0);
                    (c - p - d * f).length()
                }))
            }
            Curve::Ellipse { .. } => self
                .sweeps(curve, (lo, hi), (from, to), limit)
                .unwrap_or_else(|| self.matches(curve, (lo, hi), (from, to), nearest, limit)),
            Curve::Parabola { .. } | Curve::Hyperbola { .. } | Curve::Nurbs(_) => {
                self.matches(curve, (lo, hi), (from, to), nearest, limit)
            }
        };
        if off <= limit {
            off.max(ends) + rounding
        } else {
            f64::INFINITY
        }
    }

    /// The same for an elliptic arc: the side stays by the whole ellipse and
    /// its angle runs from one end of the arc to the other, never past them.
    fn sweeps(
        &self,
        curve: &Curve,
        (lo, hi): (f64, f64),
        (from, to): (f64, f64),
        limit: f64,
    ) -> Option<f64> {
        let Curve::Ellipse { frame, a, b } = curve else {
            return None;
        };
        let (a, b) = (a.abs(), b.abs());
        let flat = |p: Vec3| {
            let w = p - frame.o;
            (w.dot(frame.x) / a, w.dot(frame.y) / b)
        };
        // An angle past an end of the arc by this much moves less than the
        // tolerance.
        let over = limit / a.max(b);
        let mut angle = lo;
        let mut worst = 0.0_f64;
        let mut stack = self.between(from, to);
        stack.reverse();
        let mut count = 0;
        while let Some(arc) = stack.pop() {
            count += 1;
            if count > 256 {
                return None;
            }
            let w: Vec<f64> = arc.net.iter().map(|n| n.1).collect();
            let start = flat(arc.at(0.0));
            // The control points' angles from the start's, all within a
            // quarter turn of it.
            let turns: Option<Vec<f64>> = arc
                .points()
                .map(|p| {
                    let q = flat(p);
                    let cos = start.0 * q.0 + start.1 * q.1;
                    let sin = start.0 * q.1 - start.1 * q.0;
                    (cos > 0.0).then(|| sin.atan2(cos))
                })
                .collect();
            let Some(turns) = turns else {
                stack.extend(arc.cut(0.5).into_iter().rev());
                continue;
            };
            if turns
                .iter()
                .any(|t| angle + t < lo - over || angle + t > hi + over)
            {
                return None;
            }
            angle += turns.last()?;
            let coordinate = |d: Vec3, scale: f64| -> Vec<f64> {
                arc.net
                    .iter()
                    .map(|&(p, w)| (p - frame.o * w).dot(d) / scale)
                    .collect()
            };
            let (x, y) = (coordinate(frame.x, a), coordinate(frame.y, b));
            let square = product(&w, &w);
            let off: Vec<f64> = product(&x, &x)
                .iter()
                .zip(product(&y, &y))
                .zip(&square)
                .map(|((x, y), w)| x + y - w)
                .collect();
            let level = ratio(&coordinate(frame.z, 1.0), &w);
            worst = worst.max((ratio(&off, &square) * a.max(b)).hypot(level));
            if worst > limit {
                return None;
            }
        }
        ((angle - hi).abs() <= over).then_some(worst + over.min((angle - hi).abs()) * a.max(b))
    }

    /// The same for any curve: both are cut together until each pair of
    /// pieces agrees parameter by parameter.
    fn matches(
        &self,
        curve: &Curve,
        (lo, hi): (f64, f64),
        (from, to): (f64, f64),
        nearest: &dyn Fn(Vec3, f64, f64) -> (f64, f64),
        limit: f64,
    ) -> f64 {
        let Some(arcs) = arcs(curve, lo, hi) else {
            return f64::INFINITY;
        };
        // The side's parameter beside a point, between two others.
        let beside = |p: Vec3, a: f64, b: f64, guess: f64| {
            let guess = self.snap(guess);
            if (self.curve.jet(guess).p - p).length() <= FINE {
                return Some(guess);
            }
            let (off, s) = nearest(p, a.min(b), a.max(b));
            (off <= limit).then(|| self.snap(s))
        };
        let mut stack = Vec::new();
        let mut at = from;
        let last = arcs.len() - 1;
        for (i, arc) in arcs.into_iter().enumerate() {
            let next = if i == last {
                to
            } else {
                let guess = from + (to - from) * ((arc.hi - lo) / (hi - lo));
                match beside(arc.at(1.0), at, to, guess) {
                    Some(s) => s,
                    None => return f64::INFINITY,
                }
            };
            stack.push((arc, at, next));
            at = next;
        }
        let (mut worst, mut count) = (0.0_f64, 0);
        while let Some((arc, a, b)) = stack.pop() {
            count += 1;
            if count > ARCS {
                return f64::INFINITY;
            }
            #[allow(clippy::float_cmp)] // One stored place.
            if a == b {
                let p = self.curve.jet(a).p;
                let off = most(arc.points().map(|q| (q - p).length()));
                worst = worst.max(off);
                if worst > limit {
                    return f64::INFINITY;
                }
                continue;
            }
            // A joint of the side's spans cuts both.
            let joint = self
                .spans
                .iter()
                .map(|s| s.hi)
                .find(|s| *s > a.min(b) && *s < a.max(b));
            if let Some(joint) = joint {
                let f = (joint - a) / (b - a);
                if f > 0.0 && f < 1.0 {
                    let [first, second] = arc.cut(f);
                    stack.push((second, joint, b));
                    stack.push((first, a, joint));
                    continue;
                }
            }
            let run = self.between(a, b);
            let [own] = run.as_slice() else {
                return f64::INFINITY;
            };
            let mid = arc.at(0.5);
            let Some(s) = beside(mid, a, b, a.midpoint(b)) else {
                return f64::INFINITY;
            };
            // Both run at the same pace where the middles meet too.
            let paced = own.paced((s - a) / (b - a));
            let off = paced.map_or(f64::INFINITY, |own| difference(&arc, &own));
            let near = (self.curve.jet(s).p - mid).length();
            if off <= FINE.max(3.0 * near).min(limit) {
                worst = worst.max(off);
                continue;
            }
            let [first, second] = arc.cut(0.5);
            stack.push((second, s, b));
            stack.push((first, a, s));
        }
        worst
    }
}

/// The most two arcs differ at one share of both.
fn difference(a: &Arc, b: &Arc) -> f64 {
    let weights = times(&a.net, &b.net, 0.0, |p, q, share| p.1 * q.1 * share);
    let apart = times(&a.net, &b.net, ZERO, |p, q, share| {
        (p.0 * q.1 - q.0 * p.1) * share
    });
    most(
        apart
            .iter()
            .zip(&weights)
            .map(|(d, &w)| quotient(d.length(), w)),
    )
}
