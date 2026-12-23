//! Which way a closed wire runs round an axis, proven from its edges.
//!
//! The area a loop encloses, seen along an axis, is a sum over its edges, and
//! every edge has it in closed form or between bounds: a line and the chord
//! of a curve exactly, a conic arc by its angle, a polynomial Bézier span by
//! the integral of its Bernstein products. For a rational span the numerator
//! is integrated the same way against a quartic near the inverse square of
//! the weight. What the quartic misses is a polynomial too, so its Bernstein
//! coefficients bound it, and it shrinks a thousandfold as the span is
//! halved. The extremes of the weight bound the spans too uneven for that.
//!
//! Spans are read off the curve's knots one by one, so a knot of any
//! multiplicity only starts a new span, however short the span before it. A
//! jump there, and a gap between two edges, is a straight step of the loop.
//! What rounding may have changed is charged to the bounds. A sign they do
//! not settle is an error, never a guess.

use remus_math::nurbs::curve::NurbsCurve;
use remus_math::vec::{Point3, Vec3};

use super::winding;
use crate::edge::EdgeCurve;
use crate::wire::WireId;
use crate::{Topology, TopologyError};

/// Halvings of rational spans spent on a wire: this many, or
/// [`SPLITS_PER_SPAN`] for each span it has if that is more.
const MIN_SPLITS: usize = 4096;
const SPLITS_PER_SPAN: usize = 32;

pub(super) fn undecided() -> TopologyError {
    TopologyError::NonManifold {
        reason: "the winding of a wire about the given axis could not be proven".into(),
    }
}

/// A rational Bézier span: weighted points off the wire's anchor and weights.
struct Span(Vec<(Vec3, f64)>);

/// A stretch of the loop between two of its points.
enum Step {
    /// A corner; the loop reaches and leaves it straight.
    Corner(Vec3),
    Span(Span),
    /// The ends of a conic arc, twice the area between arc and chord, and
    /// what rounding may have changed in it.
    Arc([Vec3; 2], f64, f64),
}

/// Bounds of a number.
#[derive(Clone, Copy)]
struct Bounds {
    lo: f64,
    hi: f64,
}

impl Bounds {
    fn width(self) -> f64 {
        self.hi - self.lo
    }
}

#[allow(clippy::cast_precision_loss)]
fn choose(n: usize, k: usize) -> f64 {
    (0..k.min(n - k)).fold(1.0, |value, i| value * (n - i) as f64 / (i + 1) as f64)
}

/// The Bernstein coefficients of a product.
fn product(a: &[f64], b: &[f64]) -> Vec<f64> {
    let (m, n) = (a.len() - 1, b.len() - 1);
    let mut out = vec![0.0; m + n + 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] += x * y * choose(m, i) * choose(n, j) / choose(m + n, i + j);
        }
    }
    out
}

/// Bounds of the integral of `numerator / weights²` over the span, both in
/// Bernstein form.
///
/// With a quartic `q` through five values of `1/w²` and `r = 1 - q w²`, the
/// integrand is `n q / (1 - r) = n q (1 + r + r²/(1 - r))`. The first two
/// terms are polynomials, and the last is held by the largest coefficient
/// of `r`. `None` if that is too large to help.
#[allow(clippy::cast_precision_loss)]
fn over_square(numerator: &[f64], weights: &[f64]) -> Option<Bounds> {
    let at = |t: f64| {
        let mut net = weights.to_vec();
        while net.len() > 1 {
            net = net
                .windows(2)
                .map(|w| w[0] * (1.0 - t) + w[1] * t)
                .collect();
        }
        (net[0] * net[0]).recip()
    };
    let f = [0.0, 0.25, 0.5, 0.75, 1.0].map(at);
    let inner = |a: f64, b: f64, c: f64, d: f64, e: f64| {
        (48.0 * b - 13.0 * a - 36.0 * c + 16.0 * d - 3.0 * e) / 12.0
    };
    let quartic = [
        f[0],
        inner(f[0], f[1], f[2], f[3], f[4]),
        (13.0 * (f[0] + f[4]) - 64.0 * (f[1] + f[3]) + 120.0 * f[2]) / 18.0,
        inner(f[4], f[3], f[2], f[1], f[0]),
        f[4],
    ];
    let size = |net: &[f64]| net.iter().map(|x| x.abs()).collect::<Vec<_>>();
    let largest = |net: &[f64]| net.iter().fold(0.0, |far: f64, x| far.max(x.abs()));
    let mean = |net: &[f64]| net.iter().sum::<f64>() / net.len() as f64;

    let square = product(weights, weights);
    let missed: Vec<f64> = product(&quartic, &square).iter().map(|x| 1.0 - x).collect();
    let grain = f64::EPSILON * (32 * (numerator.len() + weights.len())) as f64;
    let rounding = grain * largest(&product(&size(&quartic), &square)).max(1.0);
    let miss = largest(&missed) + rounding;
    if miss.is_nan() || miss >= 0.5 {
        return None;
    }
    let first = product(numerator, &quartic);
    let second = product(&first, &missed);
    let whole = mean(&product(&size(numerator), &size(&quartic)));
    let value = mean(&first) + mean(&second);
    let error = whole * (miss * miss / (1.0 - miss) + 2.0 * (rounding + grain));
    (value.is_finite() && error.is_finite()).then_some(Bounds {
        lo: value - error,
        hi: value + error,
    })
}

fn mix(a: (Vec3, f64), b: (Vec3, f64), s: f64) -> (Vec3, f64) {
    (a.0 * (1.0 - s) + b.0 * s, a.1 * (1.0 - s) + b.1 * s)
}

impl Span {
    fn ends(&self) -> [Vec3; 2] {
        [self.0[0], self.0[self.0.len() - 1]].map(|(p, w)| p * w.recip())
    }

    /// Twice the area between the span and its chord, seen along `axis`.
    #[allow(clippy::cast_precision_loss)]
    fn over_chord(&self, axis: Vec3) -> Bounds {
        let degree = self.0.len() - 1;
        let start = self.ends()[0];
        // The span off its own start, and the lengths its rounding grows with.
        let net: Vec<(Vec3, f64)> = self
            .0
            .iter()
            .map(|&(p, w)| (p - start * w, p.length() + start.length() * w))
            .collect();
        let mut numerator = vec![0.0; 2 * degree];
        let mut lengths = 0.0;
        for (i, &(p, far)) in net.iter().enumerate() {
            for (j, pair) in net.windows(2).enumerate() {
                let share = choose(degree, i) * choose(degree - 1, j) * degree as f64
                    / choose(2 * degree - 1, i + j);
                let run = pair[1].0 - pair[0].0;
                numerator[i + j] += p.cross(run).dot(axis) * share;
                lengths += (far * run.length() + p.length() * (pair[0].1 + pair[1].1)) * share;
            }
        }
        let (mut up, mut down) = (0.0, 0.0);
        for &c in &numerator {
            if c > 0.0 {
                up += c;
            } else {
                down -= c;
            }
        }
        let (light, heavy) = self
            .0
            .iter()
            .fold((f64::INFINITY, 0.0_f64), |(a, b), &(_, w)| {
                (a.min(w), b.max(w))
            });
        let (light, heavy) = (light * light, heavy * heavy);
        let loose = lengths * f64::EPSILON * (16 * (degree + 1)) as f64 / light;
        // Each Bernstein polynomial of this degree has the integral 1/2p.
        let mean = (2 * degree) as f64;
        let mut held = Bounds {
            lo: (up / heavy - down / light - loose) / mean,
            hi: (up / light - down / heavy + loose) / mean,
        };
        if light < heavy {
            let weights: Vec<f64> = self.0.iter().map(|&(_, w)| w).collect();
            if let Some(near) = over_square(&numerator, &weights) {
                // The quartic stays below twice the largest `1/w²`.
                held.lo = held.lo.max(near.lo - 2.0 * loose / mean);
                held.hi = held.hi.min(near.hi + 2.0 * loose / mean);
            }
        }
        held
    }

    fn halves(&self) -> [Self; 2] {
        let mut net = self.0.clone();
        let mut left = vec![net[0]];
        let mut right = vec![net[net.len() - 1]];
        while net.len() > 1 {
            net = net.windows(2).map(|w| mix(w[0], w[1], 0.5)).collect();
            left.push(net[0]);
            right.push(net[net.len() - 1]);
        }
        right.reverse();
        [Self(left), Self(right)]
    }
}

/// The Bézier spans of a curve between two parameters, off `anchor`.
///
/// Each is the polar form of the one knot span it lies in, whose blends all
/// have shares between zero and one, whatever the knots around it are.
fn spans(
    curve: &NurbsCurve,
    (lo, hi): (f64, f64),
    anchor: Point3,
) -> Result<Vec<Span>, TopologyError> {
    let (degree, knots) = (curve.degree(), curve.knots());
    let heaviest = curve.weights().iter().copied().fold(0.0, f64::max);
    let net: Vec<(Vec3, f64)> = curve
        .control_points()
        .iter()
        .zip(curve.weights())
        .map(|(&p, &w)| ((p - anchor) * (w / heaviest), w / heaviest))
        .collect();
    if degree == 0 || net.iter().any(|&(_, w)| !w.is_normal() || w < 0.0) {
        return Err(undecided());
    }
    let mut out = Vec::new();
    for i in degree..net.len() {
        let (from, to) = (lo.max(knots[i]), hi.min(knots[i + 1]));
        if knots[i] >= knots[i + 1] || from >= to {
            continue;
        }
        let span = (0..=degree).map(|ends| {
            let mut d = net[i - degree..=i].to_vec();
            for r in 1..=degree {
                let at = if r <= ends { to } else { from };
                for j in (r..=degree).rev() {
                    let (left, right) = (knots[i - degree + j], knots[i + 1 + j - r]);
                    d[j] = mix(d[j - 1], d[j], (at - left) / (right - left));
                }
            }
            d[degree]
        });
        out.push(Span(span.collect()));
    }
    if out.is_empty() {
        return Err(undecided());
    }
    Ok(out)
}

/// Twice the area of the loop seen along `axis`.
///
/// `far` is how far out the points were whose place was rounded on its own.
fn area(steps: &[Step], bows: &[Bounds], axis: Vec3, far: f64) -> Bounds {
    let mut points = Vec::with_capacity(2 * steps.len());
    let mut sum = Bounds { lo: 0.0, hi: 0.0 };
    for (step, bow) in steps.iter().zip(bows) {
        match step {
            Step::Corner(p) => points.push(*p),
            Step::Span(span) => points.extend(span.ends()),
            Step::Arc(ends, ..) => points.extend(ends),
        }
        sum.lo += bow.lo;
        sum.hi += bow.hi;
    }
    let (mut chords, mut loose) = (0.0, 0.0);
    for (&a, &b) in points.iter().zip(points.iter().cycle().skip(1)) {
        let run = b - a;
        chords += a.cross(run).dot(axis);
        loose += (a.length() + b.length() + far) * run.length();
    }
    #[allow(clippy::cast_precision_loss)]
    let grain = f64::EPSILON * (64 + points.len()) as f64;
    let loose = loose * f64::EPSILON * 64.0 + (sum.lo.abs() + sum.hi.abs() + chords.abs()) * grain;
    Bounds {
        lo: sum.lo + chords - loose,
        hi: sum.hi + chords + loose,
    }
}

/// Whether the loop runs clockwise as seen against the unit vector `axis`.
pub(super) fn is_clockwise(
    topo: &Topology,
    wire: WireId,
    axis: Vec3,
) -> Result<bool, TopologyError> {
    let edges = topo.wire(wire)?.edges();
    let Some(first) = edges.first() else {
        return Err(TopologyError::Empty {
            entity: "wire (no edges)",
        });
    };
    let anchor = topo
        .vertex(first.oriented_start(topo.edge(first.edge())?))?
        .point();
    let origin = Point3::new(0.0, 0.0, 0.0);
    let mut steps = Vec::with_capacity(edges.len());
    let mut far = 0.0_f64;
    for oe in edges {
        let edge = topo.edge(oe.edge())?;
        let curve = edge.curve();
        let ends = [edge.start(), edge.end()];
        let [start, end] = [topo.vertex(ends[0])?.point(), topo.vertex(ends[1])?.point()];
        // Raw construction input may carry no trim yet; see `wire_plane`.
        let domain = edge
            .strict_domain()
            .unwrap_or_else(|_| curve.reconstruct_domain_from_endpoints(start, end));
        let centre = match curve {
            EdgeCurve::Line => {
                let ends = [start - anchor, end - anchor];
                let ends = if oe.is_forward() {
                    ends
                } else {
                    [ends[1], ends[0]]
                };
                steps.extend(ends.map(Step::Corner));
                continue;
            }
            EdgeCurve::NurbsCurve(nurbs) => {
                let range = (domain.0.min(domain.1), domain.0.max(domain.1));
                let mut spans = spans(nurbs, range, anchor)?;
                if oe.is_forward() != (domain.0 < domain.1) {
                    spans.reverse();
                    for span in &mut spans {
                        span.0.reverse();
                    }
                }
                steps.extend(spans.into_iter().map(Step::Span));
                continue;
            }
            EdgeCurve::Circle(c) => c.center(),
            EdgeCurve::Ellipse(e) => e.center(),
            EdgeCurve::Hyperbola(h) => h.center(),
            EdgeCurve::Parabola(p) => p.vertex(),
        };
        let (from, to) = if oe.is_forward() {
            domain
        } else {
            (domain.1, domain.0)
        };
        let ends = [from, to].map(|t| curve.evaluate_with_endpoints(t, start, end));
        let (bow, error) = winding::analytic_correction(curve, domain, oe.is_forward(), &ends[..1])
            .map_err(|_| undecided())?;
        for p in ends {
            far = far.max((p - origin).length() + 2.0 * (p - centre).length());
        }
        steps.push(Step::Arc(ends.map(|p| p - anchor), bow.dot(axis), error));
    }

    let bow = |step: &Step| match step {
        Step::Corner(_) => Bounds { lo: 0.0, hi: 0.0 },
        Step::Span(span) => span.over_chord(axis),
        Step::Arc(_, bow, error) => Bounds {
            lo: bow - error,
            hi: bow + error,
        },
    };
    let mut bows: Vec<Bounds> = steps.iter().map(bow).collect();
    let mut left = MIN_SPLITS.max(SPLITS_PER_SPAN * steps.len());
    loop {
        let area = area(&steps, &bows, axis, far);
        if area.lo > 0.0 {
            return Ok(false);
        }
        if area.hi < 0.0 {
            return Ok(true);
        }
        // Halve the spans that leave the most open.
        let widest = steps
            .iter()
            .zip(&bows)
            .filter(|(step, _)| matches!(step, Step::Span(_)))
            .map(|(_, bow)| bow.width())
            .fold(0.0, f64::max);
        if left == 0 || !area.width().is_finite() || widest <= 0.0 {
            return Err(undecided());
        }
        let (old_steps, old_bows) = (std::mem::take(&mut steps), std::mem::take(&mut bows));
        for (step, known) in old_steps.into_iter().zip(old_bows) {
            match step {
                Step::Span(span) if left > 0 && known.width() >= 0.25 * widest => {
                    left -= 1;
                    for half in span.halves() {
                        let half = Step::Span(half);
                        bows.push(bow(&half));
                        steps.push(half);
                    }
                }
                step => {
                    steps.push(step);
                    bows.push(known);
                }
            }
        }
    }
}
