//! Rational Bézier spans shared by ray distances, trim membership and the
//! crossing check of sphere loops.
use super::{CheckError, Point3, Vec3};
use remus_math::nurbs::NurbsCurve;
use remus_math::surfaces::ToroidalSurface;
use std::f64::consts::{PI, TAU};

fn refused(message: &str) -> CheckError {
    CheckError::ClassificationFailed(message.into())
}

pub(super) const MAX_BISECTIONS: u32 = 48;

/// A positive-weight rational Bézier in coordinates relative to the axis
/// origin. Keeping Euclidean points lets adjacent spans share *identical*
/// ends even when their homogeneous scales differ.
#[derive(Clone, Copy, Debug)]
pub struct Control {
    pub point: Vec3,
    pub weight: f64,
}

impl Control {
    pub fn blend(self, other: Self, left: f64, t: f64) -> Self {
        let a = left * self.weight;
        let b = t * other.weight;
        Self {
            point: self.point * (a / (a + b)) + other.point * (b / (a + b)),
            weight: a + b,
        }
    }
}

/// One clipped knot span at a time, as in the loop nesting proof. The
/// blossom at a repeated p-i times and b repeated i times gives control i.
/// Reading just the active window avoids whole-curve knot insertion for
/// each span of a long fitted section.
#[cfg(not(target_arch = "wasm32"))]
pub(super) fn wall_spline(
    curve: &NurbsCurve,
    origin: Point3,
    lo: f64,
    hi: f64,
) -> Result<Vec<Vec<Control>>, CheckError> {
    curve.validate()?;
    let p = curve.degree();
    let knots = curve.knots();
    if p == 0
        || p > 32
        || knots.windows(2).any(|k| k[0] > k[1])
        || !(knots[knots.len() - 1] - knots[0]).is_finite()
    {
        return Err(refused("unsupported ray trim spline"));
    }
    let mut pieces = Vec::new();
    for k in p..curve.control_points().len() {
        let (a, b) = (knots[k].max(lo), knots[k + 1].min(hi));
        if a >= b {
            continue;
        }
        pieces.push(extract(curve, origin, k, a, b)?);
    }
    Ok(pieces)
}

/// One knot interval, possibly clipped. For a point interval all
/// blossom arguments coincide and only the single value is returned.
pub fn extract(
    curve: &NurbsCurve,
    origin: Point3,
    k: usize,
    a: f64,
    b: f64,
) -> Result<Vec<Control>, CheckError> {
    let p = curve.degree();
    let knots = curve.knots();
    let scale = curve.weights()[k - p..=k]
        .iter()
        .copied()
        .fold(0., f64::max);
    let window: Vec<_> = (k - p..=k)
        .map(|i| Control {
            point: curve.control_points()[i] - origin,
            weight: curve.weights()[i] / scale,
        })
        .collect();
    if window
        .iter()
        .any(|c| !c.weight.is_normal() || c.weight <= 0.0)
    {
        return Err(refused("unresolved ray trim weights"));
    }
    let mut piece = Vec::with_capacity(p + 1);
    let mut work = window.clone();
    for i in 0..=p {
        work.copy_from_slice(&window);
        for level in 1..=p {
            let t = if level <= p - i { a } else { b };
            for j in (level..=p).rev() {
                let g = k - p + j;
                // Computing one coefficient as 1 minus the other
                // loses an endpoint term that a large weight amplifies.
                let upper = knots[g + p + 1 - level];
                let width = upper - knots[g];
                let alpha = (t - knots[g]) / width;
                let beta = (upper - t) / width;
                if !(0.0..=1.0).contains(&alpha) || !(0.0..=1.0).contains(&beta) {
                    return Err(refused("unresolved ray trim knot"));
                }
                work[j] = work[j - 1].blend(work[j], beta, alpha);
            }
        }
        piece.push(work[p]);
        if a.to_bits() == b.to_bits() {
            break;
        }
    }
    Ok(piece)
}

/// Both halves start at the original endpoints and run to the midpoint.
pub fn bisect_controls(control: &[Control]) -> Option<(Vec<Control>, Vec<Control>)> {
    let mut work = control.to_vec();
    let mut left = vec![*control.first()?];
    let mut right = vec![*control.last()?];
    for n in (1..control.len()).rev() {
        for j in 0..n {
            work[j] = work[j].blend(work[j + 1], 0.5, 0.5);
        }
        left.push(work[0]);
        right.push(work[n - 1]);
    }
    Some((left, right))
}

pub(super) fn wrap(angle: f64) -> f64 {
    (angle + PI).rem_euclid(TAU) - PI
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Chart {
    pub(super) u: f64,
    pub(super) v: f64,
    pub(super) du: f64,
    pub(super) dv: f64,
}

impl Chart {
    // Both projections (x,y) and (hypot(x,y)-R,z) are nonexpanding.
    // A ball of radius b about the first control therefore subtends
    // at most asin(b/r) in each chart. Charge the departure from the
    // carrier too: distance to the tube is itself 1-Lipschitz.
    pub(super) fn enclose(t: &ToroidalSurface, p: Vec3, radius: f64, error: f64) -> Option<Self> {
        let x = p.dot(t.x_axis());
        let y = p.dot(t.y_axis());
        let z = p.dot(t.z_axis());
        let rho = x.hypot(y);
        let radial = rho - t.major_radius();
        let tube = radial.hypot(z);
        let b = 2. * radius
            + error
            + (tube - t.minor_radius()).abs()
            + 128. * f64::EPSILON * t.major_radius();
        // Stay away from both projection poles, and keep even a
        // straddling span clear of the opposite angle's branch cut.
        if !b.is_finite() || b >= 0.5 * rho.min(tube) {
            return None;
        }
        Some(Self {
            u: y.atan2(x),
            v: z.atan2(radial),
            du: (b / rho).asin(),
            dv: (b / tube).asin(),
        })
    }

    pub(super) fn hull(t: &ToroidalSurface, control: &[Control], error: f64) -> Option<Self> {
        let p = control.first()?.point;
        let radius = control
            .iter()
            .map(|c| (c.point - p).length())
            .fold(0., f64::max);
        Self::enclose(t, p, radius, error)
    }

    // Signed intersections with a constant-v line, regardless of u.
    // Shared endpoints have identical half-open signs. Multiple roots
    // and tangencies within the span cancel in the signed count.
    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn step(&self, t: &ToroidalSurface, control: &[Control], v: f64) -> Option<i32> {
        Some(self.step_to(t, control.last()?.point, v))
    }

    pub(super) fn step_to(&self, t: &ToroidalSurface, p: Vec3, v: f64) -> i32 {
        let a = wrap(self.v - v);
        if a.abs() > self.dv {
            return 0;
        }
        let r = p.dot(t.x_axis()).hypot(p.dot(t.y_axis())) - t.major_radius();
        let b = wrap(p.dot(t.z_axis()).atan2(r) - v);
        i32::from(b > 0.) - i32::from(a > 0.)
    }
}

/// Join adjacent pieces and charge both the adjustment and arithmetic.
pub(super) fn join(
    control: &mut [Control],
    origin: Point3,
    joint: Vec3,
    next: Vec3,
    tol: f64,
) -> Result<f64, CheckError> {
    let n = control.len() - 1;
    let gap = (joint - control[0].point)
        .length()
        .max((next - control[n].point).length());
    let mut scale = origin.0.into_iter().map(f64::abs).fold(0., f64::max);
    for c in control.iter() {
        if !c.point.length().is_finite() || !c.weight.is_normal() || c.weight <= 0.0 {
            return Err(refused("invalid ray trim control"));
        }
        scale = scale.max(c.point.length());
    }
    // The same topological vertex supplies the half-open sign on
    // both sides of a join. Moving either end by at most gap moves
    // the rational curve by at most gap, by positivity.
    // Allow for the blossom and up to MAX_BISECTIONS de Casteljau
    // triangles, each of degree n in convex combinations.
    let levels = (MAX_BISECTIONS + 1) * u32::try_from(n).map_err(|_| refused("ray trim degree"))?;
    let rounding = (128.0 + 8.0 * f64::from(levels)) * f64::EPSILON * scale;
    if gap > tol + rounding {
        return Err(refused("disconnected curved ray trim"));
    }
    control[0].point = joint;
    control[n].point = next;

    Ok(rounding + gap)
}
