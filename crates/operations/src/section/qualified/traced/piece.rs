//! The pieces a traced section is made of: straight lines, conic arcs as
//! rational quadratics, monotone arcs of a torus section, and Bézier arcs of
//! a spline wall's section. Each knows the area between itself and its chord,
//! and its own chord approximation.

use std::f64::consts::FRAC_PI_2;

use remus_math::chord::MAX_CHORD_SEGMENTS;
use remus_math::quadrature::{GaussPoint, gauss_legendre_points};

use super::super::analytic::half_torus::{Arc, Chart};
use super::super::{Point3, Result, Vec3, unsupported};

/// A conic arc: end points, the crossing `mid` of the end tangents, and the
/// middle weight with both end weights scaled to one.
#[derive(Clone, Copy, Debug)]
pub(super) struct Conic {
    pub a: Point3,
    pub mid: Point3,
    pub b: Point3,
    pub w: f64,
}

/// One analytic stretch of the section, from its start to its end.
#[derive(Clone)]
pub(super) enum Seg<'a> {
    Line(Point3, Point3),
    Conic(Conic),
    /// A torus arc between two tube angles in increasing order. `turned`
    /// runs it from the larger angle to the smaller.
    Torus {
        chart: &'a Chart,
        arc: Arc,
        turned: bool,
    },
    /// One Bézier arc: its control points and positive weights.
    Spline(Vec<Control>),
}

/// A control point and its weight.
pub(super) type Control = (Point3, f64);

/// Points of a Bézier arc read to charge its drift, and to measure it.
const STEPS: u32 = 16;

/// The largest number of halvings of a rational arc whose area is summed.
const MAX_HALVINGS: u8 = 40;

impl Seg<'_> {
    pub fn start(&self) -> Point3 {
        match self {
            Self::Line(a, _) => *a,
            Self::Conic(c) => c.a,
            Self::Torus { arc, turned, .. } => (if *turned { &arc.b } else { &arc.a }).point,
            Self::Spline(net) => net[0].0,
        }
    }

    pub fn end(&self) -> Point3 {
        match self {
            Self::Line(_, b) => *b,
            Self::Conic(c) => c.b,
            Self::Torus { arc, turned, .. } => (if *turned { &arc.a } else { &arc.b }).point,
            Self::Spline(net) => net[net.len() - 1].0,
        }
    }

    /// A point on the stretch, clear of its ends.
    pub fn middle(&self) -> Point3 {
        match self {
            Self::Line(a, b) => *a + (*b - *a) * 0.5,
            Self::Conic(c) => c.shoulder(),
            Self::Torus { chart, arc, .. } => chart.at(arc.a.v.midpoint(arc.b.v), arc.sign),
            Self::Spline(net) => place(net, 0.5).0,
        }
    }

    /// Points along a curved stretch, its ends included, and the middle of a
    /// straight one, along which its face does not turn.
    pub fn spread(&self) -> Vec<Point3> {
        let inner = (1..STEPS).map(|i| f64::from(i) / f64::from(STEPS));
        let mut points = vec![self.start()];
        match self {
            Self::Line(..) => return vec![self.middle()],
            Self::Conic(c) => points.extend(inner.map(|t| {
                let [a, m, b] = [(1. - t) * (1. - t), 2. * t * (1. - t) * c.w, t * t];
                c.a + ((c.mid - c.a) * m + (c.b - c.a) * b) * (1. / (a + m + b))
            })),
            Self::Torus { chart, arc, turned } => {
                let (a, b) = (arc.a.v, arc.b.v);
                points.extend(inner.map(|t| {
                    let t = if *turned { 1. - t } else { t };
                    let v = a + (b - a) * (FRAC_PI_2 * t).sin().powi(2);
                    chart.at(v, arc.sign)
                }));
            }
            Self::Spline(net) => points.extend(inner.map(|t| place(net, t).0)),
        }
        points.push(self.end());
        points
    }

    pub fn reversed(self) -> Self {
        match self {
            Self::Line(a, b) => Self::Line(b, a),
            Self::Conic(Conic { a, mid, b, w }) => Self::Conic(Conic { a: b, mid, b: a, w }),
            Self::Torus { chart, arc, turned } => Self::Torus {
                chart,
                arc,
                turned: !turned,
            },
            Self::Spline(mut net) => {
                net.reverse();
                Self::Spline(net)
            }
        }
    }

    /// The area between the stretch and its chord, positive where the
    /// stretch and then the chord back turn counter-clockwise about `n`, and
    /// how far its quadrature is uncertain.
    pub fn bulge(&self, n: Vec3) -> Result<(f64, f64)> {
        match self {
            Self::Line(..) => Ok((0., 0.)),
            Self::Conic(c) => {
                let triangle = 0.5 * (c.mid - c.a).cross(c.b - c.a).dot(n);
                Ok((triangle * fullness(c.w), 0.))
            }
            Self::Torus { chart, arc, turned } => {
                let (value, spread) = chart.chord_area(arc)?;
                Ok((if *turned { -value } else { value }, spread))
            }
            Self::Spline(net) => spline_bulge(net, n),
        }
    }

    /// Append the stretch after its start point, each chord within
    /// `tolerance` of the curve.
    pub fn sample(&self, tolerance: f64, points: &mut Vec<Point3>) -> Result<()> {
        match self {
            Self::Line(_, b) => points.push(*b),
            Self::Conic(c) => c.sample(tolerance, points, 0)?,
            Self::Torus { chart, arc, turned } => {
                if *turned {
                    let mut run = vec![arc.a.point];
                    chart.subdivide(arc, &mut run, arc.b.point, tolerance, 0)?;
                    points.extend(run.into_iter().rev().skip(1));
                } else {
                    chart.subdivide(arc, points, arc.b.point, tolerance, 0)?;
                }
            }
            Self::Spline(net) => spline_chords(net, tolerance, points, 0)?,
        }
        if points.len() > MAX_CHORD_SEGMENTS {
            return Err(unsupported("section deflection exceeds chord budget"));
        }
        Ok(())
    }

    /// A length the stretch does not exceed.
    pub fn reach(&self) -> f64 {
        match self {
            Self::Line(a, b) => (*b - *a).length(),
            Self::Conic(c) => (c.mid - c.a).length() + (c.b - c.mid).length(),
            Self::Torus { chart, .. } => chart.extent(),
            Self::Spline(net) => net.windows(2).map(|w| (w[1].0 - w[0].0).length()).sum(),
        }
    }
}

/// The two controls between which a de Casteljau step at `s` lies.
fn blend(&(p, v): &Control, &(q, w): &Control, s: f64) -> Control {
    let weight = v + (w - v) * s;
    (p + (q - p) * (s * w / weight), weight)
}

/// The point of a Bézier arc at `s`, and its derivative there.
fn place(net: &[Control], s: f64) -> (Point3, Vec3) {
    let mut row = net.to_vec();
    let n = row.len() - 1;
    for k in (2..=n).rev() {
        for j in 0..k {
            row[j] = blend(&row[j], &row[j + 1], s);
        }
    }
    let ((p, v), (q, w)) = (row[0], row[n.min(1)]);
    let (at, weight) = blend(&row[0], &row[n.min(1)], s);
    #[allow(clippy::cast_precision_loss)]
    let speed = n as f64 * (v * w / (weight * weight));
    (at, (q - p) * speed)
}

/// The two halves of a Bézier arc either side of `s`.
pub(super) fn split(net: &[Control], s: f64) -> (Vec<Control>, Vec<Control>) {
    let n = net.len() - 1;
    let mut row = net.to_vec();
    let (mut low, mut high) = (vec![net[0]], vec![net[n]]);
    for k in (1..=n).rev() {
        for j in 0..k {
            row[j] = blend(&row[j], &row[j + 1], s);
        }
        low.push(row[0]);
        high.push(row[k - 1]);
    }
    high.reverse();
    (low, high)
}

/// `½∫(S − a) × dS · n`, the area a Bézier arc from `a` leaves its chord by.
/// A rule of as many points as the degree is exact on a polynomial arc. A
/// rational one is halved until the rule no longer changes. All of it is read
/// from `a`: far from the origin the halves would only ever differ by rounding.
fn spline_bulge(net: &[Control], n: Vec3) -> Result<(f64, f64)> {
    let a = Point3::new(0., 0., 0.);
    let net: Vec<Control> = net.iter().map(|&(p, w)| (a + (p - net[0].0), w)).collect();
    let sum = |net: &[Control], rule: &[GaussPoint]| -> f64 {
        rule.iter()
            .map(|g| {
                let (p, d) = place(net, 0.5 * (1. + g.x));
                0.25 * g.w * (p - a).cross(d).dot(n)
            })
            .sum()
    };
    let degree = net.len() - 1;
    if net.iter().all(|c| c.1.to_bits() == net[0].1.to_bits()) {
        return Ok((sum(&net, gauss_legendre_points(degree)), 0.));
    }
    let rule = gauss_legendre_points(degree + 6);
    let length: f64 = net.windows(2).map(|w| (w[1].0 - w[0].0).length()).sum();
    let (mut total, mut off) = (0., 0.);
    let whole = sum(&net, rule);
    let mut stack = vec![(net, whole, 0)];
    while let Some((net, whole, depth)) = stack.pop() {
        let (low, high) = split(&net, 0.5);
        let halves = [sum(&low, rule), sum(&high, rule)];
        let value = halves[0] + halves[1];
        let gap = (value - whole).abs();
        if gap <= 1e-13 * length * length {
            total += value;
            off += gap;
            continue;
        }
        if gap.is_nan() || depth == MAX_HALVINGS {
            return Err(unsupported("unresolved section area"));
        }
        stack.push((high, halves[1], depth + 1));
        stack.push((low, halves[0], depth + 1));
    }
    Ok((total, off))
}

/// Halve a Bézier arc until its control net, and so the arc, is within
/// `tolerance` of its chord.
fn spline_chords(
    net: &[Control],
    tolerance: f64,
    points: &mut Vec<Point3>,
    depth: u8,
) -> Result<()> {
    if points.len() > MAX_CHORD_SEGMENTS || depth > 60 {
        return Err(unsupported("section deflection exceeds chord budget"));
    }
    let (a, b) = (net[0].0, net[net.len() - 1].0);
    let chord = b - a;
    let square = chord.dot(chord);
    let near = net.iter().all(|&(p, _)| {
        let along = if square > 0. {
            ((p - a).dot(chord) / square).clamp(0., 1.)
        } else {
            0.
        };
        (p - (a + chord * along)).length() <= tolerance
    });
    if near {
        points.push(b);
        return Ok(());
    }
    let (low, high) = split(net, 0.5);
    spline_chords(&low, tolerance, points, depth + 1)?;
    spline_chords(&high, tolerance, points, depth + 1)
}

impl Conic {
    fn shoulder(&self) -> Point3 {
        self.mid + ((self.a - self.mid) + (self.b - self.mid)) * (0.5 / (1. + self.w))
    }

    /// The arc lies in the triangle of its control points and meets the line
    /// through its shoulder parallel to the chord there only, so its height
    /// over the chord is `w / (1 + w)` of the triangle's.
    fn sample(&self, tolerance: f64, points: &mut Vec<Point3>, depth: u8) -> Result<()> {
        if points.len() > MAX_CHORD_SEGMENTS || depth > 60 {
            return Err(unsupported("section deflection exceeds chord budget"));
        }
        let Self { a, mid, b, w } = *self;
        let chord = b - a;
        let length = chord.length();
        let to_mid = mid - a;
        let along = to_mid.dot(chord);
        let fold = !(along >= 0. && along <= length * length);
        let height = if fold {
            to_mid.length()
        } else {
            to_mid.cross(chord).length() / length * (w / (1. + w))
        };
        if height <= tolerance {
            points.push(b);
            return Ok(());
        }
        let shoulder = self.shoulder();
        let half = (0.5 * (1. + w)).sqrt();
        let toward = |p: Point3| p + (mid - p) * (w / (1. + w));
        Self {
            a,
            mid: toward(a),
            b: shoulder,
            w: half,
        }
        .sample(tolerance, points, depth + 1)?;
        Self {
            a: shoulder,
            mid: toward(b),
            b,
            w: half,
        }
        .sample(tolerance, points, depth + 1)
    }
}

/// The share of its control triangle a conic arc of middle weight `w` cuts
/// off: `w (acos w − w √(1−w²)) / (1−w²)^{3/2}` on an ellipse, 2/3 on a
/// parabola, the hyperbolic twin past it. A series in `1 − w²` joins them,
/// where the closed forms cancel.
fn fullness(w: f64) -> f64 {
    let s = (1. - w) * (1. + w);
    if s.abs() < 0.25 {
        // asin(√s)/√s = Σ a_k s^k, √(1−s) = Σ b_k s^k; the share is
        // w Σ (a_{k+1} − b_{k+1}) s^k.
        let (mut choose, mut root, mut power, mut sum) = (1., 1., 1., 0.);
        for k in 1..=32_u8 {
            let k = f64::from(k);
            choose *= (2. * k - 1.) / (2. * k);
            root *= (k - 1.5) / k;
            sum += (choose / (2. * k + 1.) - root) * power;
            power *= s;
        }
        w * sum
    } else if s > 0. {
        w * (w.acos() - w * s.sqrt()) / (s * s.sqrt())
    } else {
        let t = -s;
        w * (w * t.sqrt() - w.acosh()) / (t * t.sqrt())
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    // Simpson on the Bernstein form of ½∮ p × dp over the triangle
    // (0,0), (0,1), (1,0), whose area is one half.
    fn oracle(w: f64) -> f64 {
        let n = 200_000;
        let at = |i: usize| {
            let t = i as f64 / f64::from(n);
            let (a, m, b) = ((1. - t) * (1. - t), 2. * t * (1. - t) * w, t * t);
            let (da, dm, db) = (-2. * (1. - t), 2. * (1. - 2. * t) * w, 2. * t);
            let (d, dd) = (a + m + b, da + dm + db);
            let (x, y) = (b / d, m / d);
            let (dx, dy) = ((db - x * dd) / d, (dm - y * dd) / d);
            y * dx - x * dy
        };
        let sum: f64 = (0..=n as usize)
            .map(|i| {
                let c = if i == 0 || i == n as usize {
                    1.
                } else if i % 2 == 1 {
                    4.
                } else {
                    2.
                };
                c * at(i)
            })
            .sum();
        sum / (3. * f64::from(n)) * 0.5 / 0.5
    }

    #[test]
    fn conic_fullness_matches_quadrature_across_its_three_forms() {
        for w in [
            0.1, 0.7, 0.865, 0.8661, 0.99, 1., 1.0001, 1.117, 1.119, 3., 40.,
        ] {
            let (got, expected) = (fullness(w), oracle(w));
            assert!((got - expected).abs() < 1e-10, "{w}: {got} {expected}");
        }
        assert!((fullness(1.) - 2. / 3.).abs() < 1e-15);
        assert!((fullness(1e8) - 1.).abs() < 1e-7);
    }

    #[test]
    fn conic_chords_stay_within_their_deflection() {
        // A quarter circle of radius 2.
        let c = Conic {
            a: Point3::new(2., 0., 0.),
            mid: Point3::new(2., 2., 0.),
            b: Point3::new(0., 2., 0.),
            w: std::f64::consts::FRAC_1_SQRT_2,
        };
        for tolerance in [0.1, 1e-3, 1e-5] {
            let mut points = vec![c.a];
            c.sample(tolerance, &mut points, 0).unwrap();
            for w in points.windows(2) {
                let m = w[0] + (w[1] - w[0]) * 0.5;
                assert!(2. - m.x().hypot(m.y()) <= tolerance);
                assert!((w[1].x().hypot(w[1].y()) - 2.).abs() < 1e-14);
            }
        }
    }
}
