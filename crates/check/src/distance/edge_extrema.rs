//! The nearest point of a trimmed ellipse, parabola, hyperbola or spline,
//! certified against the whole interval.
//!
//! Every curve is cut into rational Bézier nets in homogeneous coordinates
//! relative to the query, so large translations do not enter every step of
//! the subdivision. The squared distance over a net is bounded below by its
//! Bernstein ratios; intervals carry the rounding.
//!
//! Tier: native.

#![allow(
    clippy::many_single_char_names,
    clippy::similar_names,
    clippy::suboptimal_flops
)]
use remus_math::curves::{Ellipse3D, Hyperbola3D, Parabola3D};
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::EdgeCurve;

use crate::CheckError;

fn unresolved() -> CheckError {
    CheckError::DistanceFailed("could not bound the trimmed edge minimum".into())
}

const MAX_DEGREE: usize = 12;

/// Whether the certificate reads this spline.
///
/// # Errors
/// Refuses a degree above twelve, a disconnected or malformed knot vector and
/// a weight or a control point that is not a positive or finite number.
pub fn validate(curve: &NurbsCurve) -> Result<(), CheckError> {
    let p = curve.degree();
    let n = curve.control_points().len();
    let k = curve.knots();
    if !(1..=MAX_DEGREE).contains(&p)
        || n <= p
        || n.checked_add(p + 1) != Some(k.len())
        || k.iter().any(|x| !x.is_finite())
        || k.windows(2).any(|w| w[0] > w[1])
        || k[p] >= k[n]
        // No disconnected pieces: a left limit at a discontinuity need
        // not be an attained point. C0 joins (multiplicity p) are fine.
        || k.windows(p + 1).any(|w| w[0] > k[p] && w[0] < k[n] && w[0] >= w[p])
        || curve.weights().len() != n
        || curve.weights().iter().any(|w| !w.is_finite() || *w <= 0.0)
        || curve.control_points().iter().any(|q| !finite(*q))
    {
        return Err(unresolved());
    }
    Ok(())
}

fn finite(q: Point3) -> bool {
    q.0.iter().all(|x| x.is_finite())
}

// Outward rounding at each operation, including span extraction. A
// failed operation poisons its descendants, never a NaN silently elided
// by a min/max reduction.
#[derive(Clone, Copy)]
struct I(f64, f64);

impl I {
    const fn exact(x: f64) -> Self {
        Self(x, x)
    }

    fn valid(self) -> bool {
        self.0.is_finite() && self.1.is_finite() && self.0 <= self.1
    }

    fn mid(self) -> f64 {
        self.0.midpoint(self.1)
    }

    fn reciprocal(self) -> Self {
        if self.0 > 0.0 && self.valid() {
            Self((1.0 / self.1).next_down(), (1.0 / self.0).next_up())
        } else {
            Self::exact(f64::NAN)
        }
    }
}

impl std::ops::Add for I {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self((self.0 + rhs.0).next_down(), (self.1 + rhs.1).next_up())
    }
}

impl std::ops::Sub for I {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self((self.0 - rhs.1).next_down(), (self.1 - rhs.0).next_up())
    }
}

impl std::ops::Mul for I {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        if !self.valid() || !rhs.valid() {
            return Self::exact(f64::NAN);
        }
        let a = self.0 * rhs.0;
        let b = self.0 * rhs.1;
        let c = self.1 * rhs.0;
        let d = self.1 * rhs.1;
        Self(
            a.min(b).min(c).min(d).next_down(),
            a.max(b).max(c).max(d).next_up(),
        )
    }
}

type Control = [I; 4];
const ONE: I = I::exact(1.0);
const HALF: I = I::exact(0.5);

fn blend(a: Control, b: Control, s: I, t: I) -> Control {
    std::array::from_fn(|i| s * a[i] + t * b[i])
}

// The j-th Bezier control is the B-spline blossom evaluated at p-j
// copies of lo and j copies of hi. Both may lie strictly inside a span.
fn extract(curve: &NurbsCurve, query: Point3, span: usize, lo: f64, hi: f64) -> Vec<Control> {
    let p = curve.degree();
    let k = curve.knots();
    let mut work = [[ONE; 4]; MAX_DEGREE + 1];
    // Direct division also handles a common subnormal weight scale.
    let scale = curve.weights()[span - p..=span]
        .iter()
        .copied()
        .fold(0.0, f64::max);
    for (j, h) in work[..=p].iter_mut().enumerate() {
        let i = span - p + j;
        let ratio = curve.weights()[i] / scale;
        let w = I(ratio.next_down(), ratio.next_up());
        for d in 0..3 {
            h[d] = (I::exact(curve.control_points()[i].0[d]) - I::exact(query.0[d])) * w;
        }
        h[3] = w;
    }
    (0..=p)
        .map(|j| {
            let mut row = work;
            for r in 1..=p {
                let t = if r <= p - j { lo } else { hi };
                for i in (r..=p).rev() {
                    let a = k[span - p + i];
                    let b = k[span + i + 1 - r];
                    let inv = (I::exact(b) - I::exact(a)).reciprocal();
                    let s = (I::exact(b) - I::exact(t)) * inv;
                    let u = (I::exact(t) - I::exact(a)) * inv;
                    row[i] = blend(row[i - 1], row[i], s, u);
                }
            }
            row[p]
        })
        .collect()
}

// Bound sin and cos without assuming any particular libm error. The
// nearest binary64 pi/2 rounds down. With |x| <= 1 the Taylor remainders
// through degrees 21 and 20 are both smaller than 1/21! < 1e-19.
fn trig(angle: I) -> Result<(I, I), CheckError> {
    use std::f64::consts::FRAC_PI_2;
    let n = (angle.mid() / FRAC_PI_2).round();
    let x = angle - I::exact(n) * I(FRAC_PI_2, FRAC_PI_2.next_up());
    if !x.valid() || x.0 < -1.0 || x.1 > 1.0 || n.abs() > 1e12 {
        return Err(unresolved());
    }
    let xx = x * x;
    let (mut c, mut s) = (ONE, ONE);
    for j in (1..=10).rev() {
        let k = f64::from(2 * j);
        c = ONE - xx * c * I::exact(k * (k - 1.0)).reciprocal();
        s = ONE - xx * s * I::exact(k * (k + 1.0)).reciprocal();
    }
    let error = I(-1e-19, 1e-19);
    let (c, s) = (c + error, x * s + error);
    let neg = |a: I| I(-a.1, -a.0);
    Ok(match (n as i64).rem_euclid(4) {
        0 => (c, s),
        1 => (neg(s), c),
        2 => (neg(c), neg(s)),
        _ => (s, neg(c)),
    })
}

// A point of a conic's plane: `centre * weight + u * x + v * y`, relative to
// the query, under the given weight.
fn conic(
    centre: Point3,
    [u, v]: [(Vec3, f64); 2],
    query: Point3,
    [x, y]: [I; 2],
    weight: I,
) -> Control {
    let mut h = [weight; 4];
    for i in 0..3 {
        h[i] = (I::exact(centre.0[i]) - I::exact(query.0[i])) * weight
            + I::exact(u.0.0[i]) * I::exact(u.1) * x
            + I::exact(v.0.0[i]) * I::exact(v.1) * y;
    }
    h
}

// The middle control is the tangent intersection with weight cos(delta/2).
// Homogeneous form avoids dividing by that weight. An affine image of
// the unit arc handles even non-orthogonal stored axes.
fn arc(e: &Ellipse3D, query: Point3, lo: I, hi: I) -> Result<Vec<Control>, CheckError> {
    let w = trig((hi - lo) * HALF)?.0;
    let axes = [(e.u_axis(), e.semi_major()), (e.v_axis(), e.semi_minor())];
    let control = |t, weight| {
        let (c, s) = trig(t)?;
        Ok::<_, CheckError>(conic(e.center(), axes, query, [c, s], weight))
    };
    Ok(vec![
        control(lo, ONE)?,
        control((lo + hi) * HALF, w)?,
        control(hi, ONE)?,
    ])
}

// Bound cosh and sinh through exp, again without trusting libm. The nearest
// binary64 ln 2 rounds down. With |x| <= 0.4 the Taylor remainder through
// degree 17 is below 1e-22, and scaling by a power of two is exact.
fn hyperbolic(t: I) -> Result<(I, I), CheckError> {
    use std::f64::consts::LN_2;
    let n = (t.mid() / LN_2).round();
    let x = t - I::exact(n) * I(LN_2, LN_2.next_up());
    if !x.valid() || x.0 < -0.4 || x.1 > 0.4 || n.abs() > 500.0 {
        return Err(unresolved());
    }
    let mut e = ONE;
    for k in (1..=17).rev() {
        e = ONE + x * e * I::exact(f64::from(k)).reciprocal();
    }
    let e = (e + I(-1e-19, 1e-19)) * I::exact(n.exp2());
    let f = e.reciprocal();
    Ok(((e + f) * HALF, (e - f) * HALF))
}

// As `arc`, with weight cosh(delta/2).
fn branch(h: &Hyperbola3D, query: Point3, lo: I, hi: I) -> Result<Vec<Control>, CheckError> {
    let w = hyperbolic((hi - lo) * HALF)?.0;
    let axes = [(h.u_axis(), h.semi_major()), (h.v_axis(), h.semi_minor())];
    let control = |t, weight| {
        let (c, s) = hyperbolic(t)?;
        Ok::<_, CheckError>(conic(h.center(), axes, query, [c, s], weight))
    };
    Ok(vec![
        control(lo, ONE)?,
        control((lo + hi) * HALF, w)?,
        control(hi, ONE)?,
    ])
}

// The blossom of `vertex + u * t + axis * t^2 / 4f`.
fn parabola(p: &Parabola3D, query: Point3, lo: f64, hi: f64) -> Vec<Control> {
    let quarter = (I::exact(4.0) * I::exact(p.focal_length())).reciprocal();
    [(lo, lo), (lo, hi), (hi, hi)]
        .into_iter()
        .map(|(s, t)| {
            let (s, t) = (I::exact(s), I::exact(t));
            let axes = [(p.u_axis(), 1.0), (p.axis_dir(), 1.0)];
            let at = [(s + t) * HALF, s * t * quarter];
            conic(p.vertex(), axes, query, at, ONE)
        })
        .collect()
}

// For homogeneous H=(X,w), distance squared is (X.X)/(w*w).
// Group Bernstein products by total index i+j. The common degree-2p
// binomial cancels in each ratio, and positive denominator coefficients
// make the function a convex combination of those ratios. Grouping also
// resolves constant-distance arcs without subdividing the whole circle.
fn lower(net: &[Control]) -> Result<f64, CheckError> {
    let p = net.len() - 1;
    let mut bin = [1_u32; MAX_DEGREE + 1];
    for i in 1..=p {
        bin[i] = bin[i - 1] * (p + 1 - i) as u32 / i as u32;
    }
    let mut bound = f64::INFINITY;
    for k in 0..=2 * p {
        let mut num = I::exact(0.0);
        let mut den = I::exact(0.0);
        for i in k.saturating_sub(p)..=k.min(p) {
            let j = k - i;
            let (a, b) = (net[i], net[j]);
            let scale = I::exact(f64::from(bin[i] * bin[j]));
            num = num + scale * (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]);
            den = den + scale * a[3] * b[3];
        }
        if !num.valid() || !den.valid() || den.0 <= 0.0 {
            return Err(unresolved());
        }
        bound = bound.min((num.0.max(0.0) / den.1).next_down());
    }
    Ok(bound.max(0.0).sqrt().next_down().max(0.0))
}

// Bisect an apparent stationary point to improve the *position* even
// when the distance bound is already sharp. This is only a proposal:
// use the original span for the derivative (short subarcs lose digits),
// and re-evaluate the proposed witness with intervals.
fn polish(net: &[Control], mut a: f64, mut b: f64) -> Option<Control> {
    let p = net.len() - 1;
    let slope = |t: f64| {
        let mut row = [[0.0; 4]; MAX_DEGREE + 1];
        for (r, h) in row.iter_mut().zip(net) {
            *r = h.map(I::mid);
        }
        for n in (2..=p).rev() {
            for i in 0..n {
                for d in 0..4 {
                    row[i][d] = (1.0 - t) * row[i][d] + t * row[i + 1][d];
                }
            }
        }
        let (l, r) = (row[0], row[1]);
        (0..3)
            .map(|d| ((1.0 - t) * l[d] + t * r[d]) * (r[d] * l[3] - l[d] * r[3]))
            .sum::<f64>()
    };
    if slope(a) >= 0.0 || slope(b) <= 0.0 {
        return None;
    }
    for _ in 0..54 {
        let mid = a.midpoint(b);
        if slope(mid) < 0.0 {
            a = mid;
        } else {
            b = mid;
        }
    }
    let t = I::exact(a.midpoint(b));
    let mut row = net.to_vec();
    for n in (1..=p).rev() {
        for i in 0..n {
            row[i] = blend(row[i], row[i + 1], ONE - t, t);
        }
    }
    Some(row[0])
}

#[cfg(test)]
thread_local! {
    /// How often [`minimum()`] ran on this thread.
    pub static SEARCHES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

struct Search {
    query: Point3,
    best: (f64, Point3),
    upper: f64,
    floor: f64,
    remaining: usize,
}

impl Search {
    // Certify both the distance to an attained point and its separation
    // from the rounded witness we will return. Never use the rounded
    // coordinates themselves as proof of a point on the edge.
    fn consider(&mut self, h: Control, vertex: Option<Point3>) -> Result<(), CheckError> {
        let inv = h[3].reciprocal();
        let mut witness = vertex.unwrap_or(self.query);
        let mut sq = I::exact(0.0);
        let mut error = I::exact(0.0);
        for i in 0..3 {
            let offset = h[i] * inv;
            if vertex.is_none() {
                witness.0[i] += offset.mid();
            }
            let diff = I::exact(witness.0[i]) - I::exact(self.query.0[i]) - offset;
            error = error + diff * diff;
            sq = sq + offset * offset;
        }
        if !sq.valid() || !error.valid() {
            return Err(unresolved());
        }
        if vertex.is_some() {
            self.floor = self.floor.min(sq.0.max(0.0).sqrt().next_down());
        }
        let distance = (witness - self.query).length();
        let upper = sq.1.sqrt().next_up().max(distance);
        if distance.is_finite()
            && error.1.sqrt().next_up() <= Tolerance::new().linear
            && distance <= self.best.0
            && upper.is_finite()
        {
            self.best = (distance, witness);
            self.upper = upper;
        }
        Ok(())
    }

    fn span(&mut self, net: Vec<Control>) -> Result<(), CheckError> {
        let p = net.len() - 1;
        if net.iter().any(|h| !h[3].valid() || h[3].0 <= 0.0) {
            return Err(unresolved());
        }
        self.consider(net[0], None)?;
        self.consider(net[p], None)?;
        let mut stack = vec![(lower(&net)?, 0.0_f64, 1.0_f64, net.clone())];
        while let Some((bound, a, b, mut left)) = stack.pop() {
            self.remaining = self.remaining.checked_sub(1).ok_or_else(unresolved)?;
            // Usually resolve to tight precision. Allow wider rounding
            // intervals at scale, still subject to the final absolute gate.
            // Far out no witness is stored closer than its coordinates round,
            // and no bound is tighter than the squares it is made of.
            let far = self
                .query
                .0
                .map(f64::abs)
                .into_iter()
                .fold(self.best.0, f64::max);
            let grain = 512.0 * f64::EPSILON * far;
            let target = (2.0 * (self.upper - self.best.0))
                .max(Tolerance::tight().linear * 0.25)
                .max(grain)
                .min(Tolerance::new().linear * 0.5);
            if (self.upper - bound).next_up() <= target {
                self.floor = self.floor.min(bound);
                if bound <= self.upper
                    && let Some(h) = polish(&net, a, b)
                {
                    self.consider(h, None)?;
                }
                continue;
            }
            let mid = a.midpoint(b);
            if mid <= a || mid >= b || b - a <= f64::EPSILON {
                return Err(unresolved());
            }
            // de Casteljau subdivision covers both closed halves exactly.
            let mut right = vec![left[p]; p + 1];
            for r in 1..=p {
                for i in (r..=p).rev() {
                    left[i] = blend(left[i - 1], left[i], HALF, HALF);
                }
                right[p - r] = left[p];
            }
            self.consider(left[p], None)?;
            let l = (lower(&left)?, a, mid, left);
            let r = (lower(&right)?, mid, b, right);
            if l.0 <= r.0 {
                stack.extend([r, l]);
            } else {
                stack.extend([l, r]);
            }
        }
        Ok(())
    }
}

/// The nearest of the curve over `[lo, hi]` and its two `vertices`, within
/// the linear tolerance of the global minimum.
///
/// # Errors
/// Refuses a line or a circle (they have closed forms), nonfinite input and a
/// minimum the work limit leaves unbounded.
pub fn minimum(
    curve: &EdgeCurve,
    query: Point3,
    lo: f64,
    hi: f64,
    vertices: [Point3; 2],
) -> Result<(f64, Point3), CheckError> {
    #[cfg(test)]
    SEARCHES.with(|n| n.set(n.get() + 1));
    if !finite(query) || !vertices.into_iter().all(finite) {
        return Err(unresolved());
    }
    let mut search = Search {
        query,
        best: (f64::INFINITY, query),
        upper: f64::INFINITY,
        floor: f64::INFINITY,
        remaining: 65_536,
    };
    for vertex in vertices {
        let mut h = [ONE; 4];
        for i in 0..3 {
            h[i] = I::exact(vertex.0[i]) - I::exact(query.0[i]);
        }
        search.consider(h, Some(vertex))?;
    }
    match curve {
        EdgeCurve::NurbsCurve(c) => {
            for span in c.degree()..c.control_points().len() {
                let a = lo.max(c.knots()[span]);
                let b = hi.min(c.knots()[span + 1]);
                if a < b {
                    search.span(extract(c, query, span, a, b))?;
                }
            }
        }
        EdgeCurve::Ellipse(e) => {
            // strict_domain limits the total angle to one turn.
            let mut a = I::exact(lo);
            for i in 1..=4 {
                let t = I::exact(f64::from(i) * 0.25);
                let b = (ONE - t) * I::exact(lo) + t * I::exact(hi);
                search.span(arc(e, query, a, b)?)?;
                a = b;
            }
        }
        EdgeCurve::Hyperbola(h) => {
            // A long arc runs far out: cut it where its weights stay small.
            let half = (hi - lo) * 0.5;
            let most = (1..1024_u32).find(|&n| f64::from(n) >= half);
            let most = most.unwrap_or(1024);
            let mut a = I::exact(lo);
            for i in 1..=most {
                let t = I::exact(f64::from(i)) * I::exact(f64::from(most)).reciprocal();
                let b = if i < most {
                    (ONE - t) * I::exact(lo) + t * I::exact(hi)
                } else {
                    I::exact(hi)
                };
                search.span(branch(h, query, a, b)?)?;
                a = b;
            }
        }
        EdgeCurve::Parabola(p) => search.span(parabola(p, query, lo, hi))?,
        EdgeCurve::Line | EdgeCurve::Circle(_) => return Err(unresolved()),
    }
    // Every leaf and each sewn vertex contributed a lower bound. Check
    // the final witness against all of them, including earlier prunings.
    if search.upper.is_finite()
        && search.floor.is_finite()
        && (search.upper - search.floor.min(search.best.0)).next_up() <= Tolerance::new().linear
    {
        Ok(search.best)
    } else {
        Err(unresolved())
    }
}

/// Whether some point of the curve over `[lo, hi]` lies within `band`
/// of `query`.
///
/// Settled by the same certified Bernstein nets as
/// [`minimum()`] but without locating the minimum: `Some(true)` from a
/// piece's end (an attained point) whose certified distance is within
/// `band`, `Some(false)` once every piece's certified lower bound
/// clears it, and `None` when neither is settled within `budget` pieces,
/// the carrier has no such net here, or no piece covers `[lo, hi]`
/// (empty, or outside the knot domain).
///
/// # Errors
/// Refuses a nonfinite query or band and a net without positive weights.
pub fn within(
    curve: &EdgeCurve,
    query: Point3,
    lo: f64,
    hi: f64,
    band: f64,
    mut budget: usize,
) -> Result<Option<bool>, CheckError> {
    if !finite(query) || !band.is_finite() || band < 0.0 {
        return Err(unresolved());
    }
    // An empty interval holds no piece to read: nothing is settled.
    if lo.is_nan() || hi.is_nan() || lo >= hi {
        return Ok(None);
    }
    let mut stack: Vec<Vec<Control>> = Vec::new();
    match curve {
        EdgeCurve::NurbsCurve(c) => {
            for span in c.degree()..c.control_points().len() {
                let a = lo.max(c.knots()[span]);
                let b = hi.min(c.knots()[span + 1]);
                if a < b {
                    stack.push(extract(c, query, span, a, b));
                }
            }
        }
        EdgeCurve::Ellipse(e) => {
            let mut a = I::exact(lo);
            for i in 1..=4 {
                let t = I::exact(f64::from(i) * 0.25);
                let b = (ONE - t) * I::exact(lo) + t * I::exact(hi);
                stack.push(arc(e, query, a, b)?);
                a = b;
            }
        }
        EdgeCurve::Line
        | EdgeCurve::Circle(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => return Ok(None),
    }
    // A trim no knot span covers (outside the curve's domain) reads no
    // curve at all; "no piece near" would be no proof.
    if stack.is_empty() {
        return Ok(None);
    }
    // The certified upper distance of an attained point, a homogeneous
    // control at a piece's end.
    let reach = |h: Control| {
        let inv = h[3].reciprocal();
        let mut sq = I::exact(0.0);
        for x in &h[..3] {
            let offset = *x * inv;
            sq = sq + offset * offset;
        }
        if sq.valid() {
            sq.1.sqrt().next_up()
        } else {
            f64::INFINITY
        }
    };
    while let Some(mut left) = stack.pop() {
        let Some(rest) = budget.checked_sub(1) else {
            return Ok(None);
        };
        budget = rest;
        let p = left.len() - 1;
        if left.iter().any(|h| !h[3].valid() || h[3].0 <= 0.0) {
            return Err(unresolved());
        }
        if reach(left[0]) <= band || reach(left[p]) <= band {
            return Ok(Some(true));
        }
        if lower(&left)? > band {
            continue;
        }
        // de Casteljau subdivision covers both closed halves exactly.
        let mut right = vec![left[p]; p + 1];
        for r in 1..=p {
            for i in (r..=p).rev() {
                left[i] = blend(left[i - 1], left[i], HALF, HALF);
            }
            right[p - r] = left[p];
        }
        stack.extend([right, left]);
    }
    Ok(Some(false))
}
