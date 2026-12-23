//! See docs/design/spline-path-sweep.md for the residual and separation arguments.

use super::{OperationsError, Point3, Vec3, to_vec, unsupported};
use remus_math::frame::Frame3;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::quadrature::gauss_legendre_points;

const MAX_SPANS: usize = 2048;
const MAX_DEPTH: usize = 20;

#[derive(Clone, Copy)]
struct Span {
    lo: f64,
    hi: f64,
    start: Point3,
    end: Point3,
    // Quadratic Bernstein controls of velocity in the local [0,1] chart.
    velocity: [Vec3; 3],
}

impl Span {
    fn split(self) -> [Self; 2] {
        let [a, b, c] = self.velocity;
        let mid = self.start + (self.end - self.start) * 0.5 + (a - c) * 0.125;
        let knot = self.lo.midpoint(self.hi);
        let v = (a + b * 2.0 + c) * 0.125;
        [
            Self {
                hi: knot,
                end: mid,
                velocity: [a * 0.5, (a + b) * 0.25, v],
                ..self
            },
            Self {
                lo: knot,
                start: mid,
                velocity: [v, (b + c) * 0.25, c * 0.5],
                ..self
            },
        ]
    }

    fn jet(self, t: f64) -> (Vec3, Vec3) {
        let [a, b, c] = self.velocity;
        let left = a * (1.0 - t) + b * t;
        let right = b * (1.0 - t) + c * t;
        (left * (1.0 - t) + right * t, (right - left) * 2.0)
    }

    fn min_speed(self) -> f64 {
        let [a, b, c] = self.velocity;
        b.length() - (a - b).length().max((c - b).length())
    }

    fn qualify(
        self,
        axis: Vec3,
        radius: f64,
        depth: usize,
        spans: &mut Vec<Self>,
    ) -> Result<(), OperationsError> {
        let [a, b, c] = self.velocity;
        let speed = self.min_speed();
        let acceleration = 2.0 * (a - b).length().max((c - b).length());
        // A quadratic velocity lies in its control triangle. Its cross
        // product with the linear acceleration lies in the pairwise hull.
        let mut cross: f64 = 0.0;
        for v in self.velocity {
            for delta in [b - a, c - b] {
                cross = cross.max(2.0 * v.cross(delta).length());
            }
        }
        // A cone with cosine .73 gives pairwise tangent dot >= .0658.
        // Limit speed variation too, for the quadrature of |V| and spin.
        if speed > 0.0
            && acceleration < 0.3 * speed
            && self
                .velocity
                .iter()
                .all(|&v| v.dot(axis) > 0.73 * v.length())
            && radius * cross < 0.98 * speed.powi(3)
        {
            if spans.len() >= MAX_SPANS {
                return Err(unsupported("path subdivision budget exhausted"));
            }
            spans.push(self);
        } else {
            if depth >= MAX_DEPTH
                || a.dot(axis) <= 0.73 * a.length()
                || c.dot(axis) <= 0.73 * c.length()
            {
                return Err(unsupported(
                    "cannot establish path regularity, bend radius and section separation",
                ));
            }
            for child in self.split() {
                child.qualify(axis, radius, depth + 1, spans)?;
            }
        }
        Ok(())
    }

    // Compensate the spin of the shortest rotation taking the initial
    // tangent k onto T. Its spin is -(k × T)·T' / (1 + k·T).
    fn integrals(self, k: Vec3) -> (f64, f64) {
        let mut length = 0.0;
        let mut spin = 0.0;
        for node in gauss_legendre_points(16) {
            let (v, a) = self.jet((node.x + 1.0) * 0.5);
            let speed = v.length();
            length += node.w * speed;
            spin += node.w * k.cross(v).dot(a) / (speed * (speed + k.dot(v)));
        }
        (0.5 * length, 0.5 * spin)
    }

    fn advance(self, frame: Frame3, rate: f64) -> Result<Frame3, OperationsError> {
        let z = self.velocity[2].normalize()?;
        let (length, spin) = self.integrals(frame.z);
        let (sin, cos) = (spin + rate * length).sin_cos();
        let rotated = frame.x * cos + frame.y * sin;
        let x = rotated - (frame.z + z) * (rotated.dot(z) / (1.0 + frame.z.dot(z)));
        Ok(Frame3::from_normal_and_ref(self.end, z, x)?)
    }

    fn fit(self, frame: Frame3, next: Frame3, rate: f64) -> [Row; 8] {
        let [a, b, c] = self.velocity;
        let first = endpoint(frame, [a, b, c], rate);
        let last = endpoint(next, [-c, -b, -a], rate);
        std::array::from_fn(|i| if i < 4 { first[i] } else { last[7 - i] })
    }

    fn defect(self, rows: &[Row; 8], rate: f64) -> f64 {
        // Multiply through by speed squared to get a polynomial.
        // The cosine grid bounds its norm everywhere (degree <= 13).
        let mut worst: f64 = 0.0;
        for i in 0..=32 {
            let t = (1.0 - (std::f64::consts::PI * f64::from(i) / 32.0).cos()) * 0.5;
            let (v, a) = self.jet(t);
            let squared = v.length_squared();
            let omega = v.cross(a) + v * (rate * squared);
            for axis in [rows.map(|r| r.x), rows.map(|r| r.y)] {
                let mut poles = axis;
                for count in (2..=7).rev() {
                    for j in 0..count {
                        poles[j] = poles[j] * (1.0 - t) + poles[j + 1] * t;
                    }
                }
                let direction = poles[0] * (1.0 - t) + poles[1] * t;
                let derivative = (poles[1] - poles[0]) * 7.0;
                let residual = (derivative * squared - omega.cross(direction)).length();
                if !residual.is_finite() {
                    return f64::INFINITY;
                }
                worst = worst.max(residual);
            }
        }
        3.0 * worst / self.min_speed().powi(2)
    }
}

#[derive(Clone, Copy)]
pub(super) struct Row {
    pub origin: Point3,
    pub x: Vec3,
    pub y: Vec3,
}

// First four Bernstein poles of a septic from its endpoint derivatives.
// At the other end use the reversed velocity and the same twist per length.
fn endpoint(frame: Frame3, velocity: [Vec3; 3], rate: f64) -> [Row; 4] {
    let [v, b, c] = velocity;
    let a = (b - v) * 2.0;
    let jerk = (v - b * 2.0 + c) * 2.0;
    let squared = v.length_squared();
    let first = 2.0 * v.dot(a);
    let second = 2.0 * (a.dot(a) + v.dot(jerk));
    // Differentiate the quotient |v|² w = v × a twice.
    let w = v.cross(a) * (1.0 / squared);
    let dw = (v.cross(jerk) - w * first) * (1.0 / squared);
    let ddw = (a.cross(jerk) - dw * (2.0 * first) - w * second) * (1.0 / squared);
    let omega = w + v * rate;
    let omega1 = dw + a * rate;
    let omega2 = ddw + jerk * rate;
    let offsets = |d: Vec3, d2: Vec3, d3: Vec3| {
        [
            Vec3::new(0., 0., 0.),
            d * (1. / 7.),
            d * (2. / 7.) + d2 * (1. / 42.),
            d * (3. / 7.) + d2 * (1. / 14.) + d3 * (1. / 210.),
        ]
    };
    let axis = |e: Vec3| {
        let d = omega.cross(e);
        let d2 = omega1.cross(e) + omega.cross(d);
        offsets(
            d,
            d2,
            omega2.cross(e) + omega1.cross(d) * 2.0 + omega.cross(d2),
        )
    };
    let (center, x, y) = (offsets(v, a, jerk), axis(frame.x), axis(frame.y));
    std::array::from_fn(|i| Row {
        origin: frame.origin + center[i],
        x: frame.x + x[i],
        y: frame.y + y[i],
    })
}

pub(super) struct Transport {
    pub initial: Frame3,
    pub last: Frame3,
    pub rows: Vec<Row>,
    pub knots: Vec<f64>,
    rate: f64,
    error_per_length: f64,
}

impl Transport {
    pub fn new(
        path: &NurbsCurve,
        initial: Frame3,
        radius: f64,
        twist: f64,
        accuracy: f64,
    ) -> Result<Self, OperationsError> {
        let mut spans = Vec::new();
        let axis = to_vec(path.evaluate(1.)).normalize()?;
        for pair in path.knots().windows(2).filter(|k| k[1] > k[0]) {
            let (lo, hi) = (pair[0], pair[1]);
            let width = hi - lo;
            let a = path.derivatives2(lo)[1] * width;
            let c = path.derivatives2(hi)[1] * width;
            let b = path.derivatives2(lo.midpoint(hi))[1] * (2. * width) - (a + c) * 0.5;
            Span {
                lo,
                hi,
                start: initial.origin + to_vec(path.evaluate(lo)),
                end: initial.origin + to_vec(path.evaluate(hi)),
                velocity: [a, b, c],
            }
            .qualify(axis, radius, 0, &mut spans)?;
        }
        let length = spans.iter().map(|s| s.integrals(initial.z).0).sum::<f64>();
        let rate = twist / length;
        if !rate.is_finite() || rate.abs() * radius > 100.0 {
            return Err(unsupported("twist rate outside the separation budget"));
        }
        // Per-axis error <= 1e-6, per-length defect times radius <= 1e-5.
        // See the separation margin in the design note.
        let error_per_length = (accuracy * 0.25 / radius).min(1e-6) / length;
        let mut result = Self {
            initial,
            last: initial,
            rows: vec![Row {
                origin: initial.origin,
                x: initial.x,
                y: initial.y,
            }],
            knots: vec![0.; 8],
            rate,
            error_per_length: error_per_length.min(1e-5 / radius),
        };
        for span in spans {
            result.append(span, 0)?;
        }
        result.knots.push(1.);
        Ok(result)
    }

    fn append(&mut self, span: Span, depth: usize) -> Result<(), OperationsError> {
        if self.rows.len() > MAX_SPANS * 7 || depth > MAX_DEPTH || span.hi - span.lo < 1e-12 {
            return Err(unsupported(
                "transport accuracy exceeds the spline fit budget",
            ));
        }
        let next = span.advance(self.last, self.rate)?;
        let rows = span.fit(self.last, next, self.rate);
        if span.defect(&rows, self.rate) <= self.error_per_length * span.min_speed() {
            self.rows.extend_from_slice(&rows[1..]);
            self.knots.extend([span.hi; 7]);
            self.last = next;
        } else {
            for child in span.split() {
                self.append(child, depth + 1)?;
            }
        }
        Ok(())
    }
}
