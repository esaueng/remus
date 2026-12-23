//! The pieces a traced section is made of: straight lines, conic arcs as
//! rational quadratics, and monotone arcs of a torus section. Each knows the
//! area between itself and its chord, and its own chord approximation.

use std::f64::consts::FRAC_PI_2;

use remus_math::chord::MAX_CHORD_SEGMENTS;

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
}

impl Seg<'_> {
    pub fn start(&self) -> Point3 {
        match self {
            Self::Line(a, _) => *a,
            Self::Conic(c) => c.a,
            Self::Torus { arc, turned, .. } => (if *turned { &arc.b } else { &arc.a }).point,
        }
    }

    pub fn end(&self) -> Point3 {
        match self {
            Self::Line(_, b) => *b,
            Self::Conic(c) => c.b,
            Self::Torus { arc, turned, .. } => (if *turned { &arc.a } else { &arc.b }).point,
        }
    }

    /// A point on the stretch, clear of its ends.
    pub fn middle(&self) -> Point3 {
        match self {
            Self::Line(a, b) => *a + (*b - *a) * 0.5,
            Self::Conic(c) => c.shoulder(),
            Self::Torus { chart, arc, .. } => chart.at(arc.a.v.midpoint(arc.b.v), arc.sign),
        }
    }

    /// Points along a curved stretch, its ends included, and the middle of a
    /// straight one, along which its face does not turn.
    pub fn spread(&self) -> Vec<Point3> {
        const STEPS: u32 = 16;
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
        }
    }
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
