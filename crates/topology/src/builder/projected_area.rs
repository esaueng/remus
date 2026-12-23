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
//! They are cheap, so they are asked first, and the quartic only of the spans
//! they leave too open.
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

/// What a span adds to the area over its chord.
struct Bow {
    held: Bounds,
    /// What closer bounds are found from, until they have been.
    finer: Option<Finer>,
}

/// The integral of `numerator / weights²`, both in Bernstein form, and what
/// rounding may have changed in it.
struct Finer {
    numerator: Vec<f64>,
    weights: Vec<f64>,
    loose: f64,
}

impl Bow {
    fn known(held: Bounds) -> Self {
        Self { held, finer: None }
    }

    /// How far apart the bounds are if closer ones can still be had.
    fn open(&self) -> f64 {
        let width = self.held.width();
        match self.finer {
            None => 0.0,
            Some(_) if width.is_nan() => f64::INFINITY,
            Some(_) => width,
        }
    }

    /// Bound the span against the quartic.
    fn close(&mut self) {
        let Some(finer) = self.finer.take() else {
            return;
        };
        if let Some(near) = over_square(&finer.numerator, &finer.weights) {
            // The quartic stays below twice the largest `1/w²`.
            self.held.lo = self.held.lo.max(near.lo - 2.0 * finer.loose);
            self.held.hi = self.held.hi.min(near.hi + 2.0 * finer.loose);
        }
    }
}

#[cfg(test)]
thread_local! {
    /// How many spans this thread has bounded against a quartic.
    static QUARTICS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// How often it has gone round a whole loop's chords.
    static OUTLINES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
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
    #[cfg(test)]
    QUARTICS.with(|count| count.set(count.get() + 1));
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

    /// Twice the area between the span and its chord, seen along `axis`, held
    /// by the extremes of the weight.
    #[allow(clippy::cast_precision_loss)]
    fn over_chord(&self, axis: Vec3) -> Bow {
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
        let held = Bounds {
            lo: (up / heavy - down / light - loose) / mean,
            hi: (up / light - down / heavy + loose) / mean,
        };
        let finer = (light < heavy).then(|| Finer {
            numerator,
            weights: self.0.iter().map(|&(_, w)| w).collect(),
            loose: loose / mean,
        });
        Bow { held, finer }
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

/// The loop with every step taken straight.
struct Chords {
    points: usize,
    /// Twice its area seen along the axis.
    area: f64,
    /// The lengths the rounding in that grows with.
    loose: f64,
}

impl Chords {
    /// `far` is how far out the points were whose place was rounded on its own.
    fn new(steps: &[Step], axis: Vec3, far: f64) -> Self {
        #[cfg(test)]
        OUTLINES.with(|count| count.set(count.get() + 1));
        let mut points = Vec::with_capacity(2 * steps.len());
        for step in steps {
            match step {
                Step::Corner(p) => points.push(*p),
                Step::Span(span) => points.extend(span.ends()),
                Step::Arc(ends, ..) => points.extend(ends),
            }
        }
        let (mut area, mut loose) = (0.0, 0.0);
        for (&a, &b) in points.iter().zip(points.iter().cycle().skip(1)) {
            let run = b - a;
            area += a.cross(run).dot(axis);
            loose += (a.length() + b.length() + far) * run.length();
        }
        Self {
            points: points.len(),
            area,
            loose,
        }
    }

    /// Twice the area of the loop itself, with what its spans and arcs add.
    fn with(&self, bows: &[Bow]) -> Bounds {
        let mut sum = Bounds { lo: 0.0, hi: 0.0 };
        for bow in bows {
            sum.lo += bow.held.lo;
            sum.hi += bow.held.hi;
        }
        #[allow(clippy::cast_precision_loss)]
        let grain = f64::EPSILON * (64 + self.points) as f64;
        let loose = self.loose * f64::EPSILON * 64.0
            + (sum.lo.abs() + sum.hi.abs() + self.area.abs()) * grain;
        Bounds {
            lo: sum.lo + self.area - loose,
            hi: sum.hi + self.area + loose,
        }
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
    settle(steps, axis, far)
}

/// Whether the loop of these steps runs clockwise: bounds of its area drawn
/// closer until they agree on the sign.
fn settle(mut steps: Vec<Step>, axis: Vec3, far: f64) -> Result<bool, TopologyError> {
    let bow = |step: &Step| match step {
        Step::Corner(_) => Bow::known(Bounds { lo: 0.0, hi: 0.0 }),
        Step::Span(span) => span.over_chord(axis),
        Step::Arc(_, bow, error) => Bow::known(Bounds {
            lo: bow - error,
            hi: bow + error,
        }),
    };
    let mut bows: Vec<Bow> = steps.iter().map(bow).collect();
    let mut left = MIN_SPLITS.max(SPLITS_PER_SPAN * steps.len());
    // Closer bounds leave the chords as they are; only halving moves them.
    let mut chords = Chords::new(&steps, axis, far);
    loop {
        let area = chords.with(&bows);
        if area.lo > 0.0 {
            return Ok(false);
        }
        if area.hi < 0.0 {
            return Ok(true);
        }
        // Bound the spans that leave the most open against the quartic, and
        // halve none before that is done for all.
        let widest = bows.iter().map(Bow::open).fold(0.0, f64::max);
        if widest > 0.0 {
            for bow in &mut bows {
                if bow.open() >= 0.25 * widest {
                    bow.close();
                }
            }
            continue;
        }
        // Halve the spans that leave the most open.
        let widest = steps
            .iter()
            .zip(&bows)
            .filter(|(step, _)| matches!(step, Step::Span(_)))
            .map(|(_, bow)| bow.held.width())
            .fold(0.0, f64::max);
        if left == 0 || !area.width().is_finite() || widest <= 0.0 {
            return Err(undecided());
        }
        let (old_steps, old_bows) = (std::mem::take(&mut steps), std::mem::take(&mut bows));
        for (step, known) in old_steps.into_iter().zip(old_bows) {
            match step {
                Step::Span(span) if left > 0 && known.held.width() >= 0.25 * widest => {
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
        chords = Chords::new(&steps, axis, far);
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::cast_precision_loss)]
mod tests {
    use super::*;

    const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

    /// A cubic wave over `[x, x + 0.1]` as a rational span of degree 15.
    fn wave(x: f64, rise: f64, weights: [f64; 4]) -> Vec<(Vec3, f64)> {
        let poles = [[0.0, 0.0], [0.025, -0.1], [0.075, 0.1], [0.1, 0.0]];
        let raised = |net: [f64; 4]| product(&net, &[1.0; 13]);
        let [xs, ys] = [(0, x), (1, rise)]
            .map(|(axis, off)| raised([0, 1, 2, 3].map(|i| (off + poles[i][axis]) * weights[i])));
        let nets = xs.into_iter().zip(ys).zip(raised(weights));
        nets.map(|((x, y), w)| (Vec3::new(x, y, 0.0), w)).collect()
    }

    /// How many quartics it takes to prove the winding, either way round, of
    /// a slot `gap` wide between two waves, 256 spans long. One span of the
    /// lower side has weights of its own.
    fn quartics(gap: f64, weights: [f64; 4], odd: [f64; 4]) -> usize {
        let side = |rise: f64, own: [f64; 4]| {
            (0..256).map(move |i| {
                wave(
                    f64::from(i) * 0.1,
                    rise,
                    if i == 100 { own } else { weights },
                )
            })
        };
        let mut nets: Vec<_> = side(0.0, odd).collect();
        nets.extend(side(gap, weights).rev().map(|mut net| {
            net.reverse();
            net
        }));
        let mut counts = [false, true].map(|clockwise| {
            if clockwise {
                nets.reverse();
                for net in &mut nets {
                    net.reverse();
                }
            }
            let steps = nets.iter().cloned().map(|net| Step::Span(Span(net)));
            let before = QUARTICS.get();
            assert_eq!(settle(steps.collect(), Z, 0.0).unwrap(), clockwise);
            QUARTICS.get() - before
        });
        counts.sort_unstable();
        assert_eq!(counts[0], counts[1]);
        counts[0]
    }

    /// The quartics are the dear part of a bound: a loop the extremes of the
    /// weights settle takes none, and one that a single span leaves open
    /// takes one.
    #[test]
    fn quartics_are_spent_only_where_the_sign_is_open() {
        let even = [1.0, 0.75, 0.75, 1.0];
        assert_eq!(quartics(1.0, even, even), 0);
        // Every span is needed, once each: none has to be halved.
        assert_eq!(quartics(1e-4, even, even), 512);
        let flat = [1.0; 4];
        assert_eq!(quartics(1e-5, flat, flat), 0);
        assert_eq!(quartics(1e-5, flat, even), 1);
    }

    /// A slot 1 wide and 2 000 long: a rational cubic on either side, then a
    /// polyline of 4 096 edges. Only halving the cubics moves the outline, so
    /// its thousands of straight edges are gone round once more for that, and
    /// not again for every closer bound.
    #[test]
    fn straight_edges_are_gone_round_again_only_after_a_halving() {
        let poles = [[0.0, 0.0], [250.0, -500.0], [750.0, 500.0], [1000.0, 0.0]];
        let weights = [1.0, 0.25, 0.75, 1.0];
        let side = |rise: f64| {
            let cubic = [0, 1, 2, 3].map(|i| {
                let [x, y] = poles[i];
                (Vec3::new(x, y + rise, 0.0) * weights[i], weights[i])
            });
            let line = (0..=4096).map(move |k| {
                let s = f64::from(k) / 4096.0;
                let y = 50.0 * (std::f64::consts::PI * s).sin();
                Vec3::new(1000.0 + 1000.0 * s, y + rise, 0.0)
            });
            (cubic.to_vec(), line.collect::<Vec<_>>())
        };
        let ((there, out), (mut back, home)) = (side(0.0), side(1.0));
        back.reverse();
        for clockwise in [false, true] {
            let (mut nets, mut corners) = ([there.clone(), back.clone()], out.clone());
            corners.extend(home.iter().rev());
            if clockwise {
                nets.reverse();
                for net in &mut nets {
                    net.reverse();
                }
                corners.reverse();
            }
            let [first, last] = nets.map(|net| Step::Span(Span(net)));
            let mut steps = vec![first];
            steps.extend(corners.into_iter().map(Step::Corner));
            steps.push(last);
            let before = (OUTLINES.get(), QUARTICS.get());
            assert_eq!(settle(steps, Z, 0.0).unwrap(), clockwise);
            let spent = (OUTLINES.get() - before.0, QUARTICS.get() - before.1);
            assert_eq!(spent, (2, 6));
        }
    }
}
