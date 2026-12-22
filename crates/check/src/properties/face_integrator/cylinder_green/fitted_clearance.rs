//! Conservative separation of fitted trims on a cylindrical patch.
//! Work in the cylinder frame. A positive-weight Bézier curve stays in
//! the convex hull of its poles, hence in any axial slab and any radial
//! sector narrower than half a turn containing them.

use super::{CylindricalSurface, NurbsCurve, Piece, Vec3};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

// Keep the local blossom and subdivision bounded, including on imports.
const MAX_DEGREE: usize = 8;
const MAX_DEPTH: u8 = 24;

#[derive(Clone, Copy)]
pub(super) struct Span<'a> {
    curve: &'a NurbsCurve,
    index: usize,
    lo: f64,
    hi: f64,
    depth: u8,
}

impl<'a> Span<'a> {
    pub(super) fn append(
        curve: &'a NurbsCurve,
        (a, b): (f64, f64),
        s: &CylindricalSurface,
        pieces: &mut Vec<Piece<'a>>,
        remaining: &mut usize,
    ) -> Option<()> {
        let p = curve.degree();
        let k = curve.knots();
        let (lo, hi) = (a.min(b), a.max(b));
        let (start, end) = curve.domain();
        if p > MAX_DEGREE
            || !a.is_finite()
            || !b.is_finite()
            || lo < start
            || hi > end
            || lo >= hi
            || k.windows(2).any(|w| w[0] > w[1])
        {
            return None;
        }
        for index in p..curve.control_points().len() {
            let left = k[index].max(lo);
            let right = k[index + 1].min(hi);
            if left < right {
                // An internal knot of multiplicity p+1 can break the path.
                if left > lo && k[index - p] >= left {
                    return None;
                }
                let span = Self {
                    curve,
                    index,
                    lo: left,
                    hi: right,
                    depth: 0,
                };
                pieces.push(span.bounds(s, remaining)?);
            }
        }
        Some(())
    }

    /// Extract just this trimmed interval in homogeneous coordinates.
    /// Bézier pole j is the blossom at p-j copies of lo and j of hi.
    /// Form both nonnegative coefficients from knot differences to
    /// avoid cancellation in 1-alpha near an end.
    fn bounds(self, s: &CylindricalSurface, remaining: &mut usize) -> Option<Piece<'a>> {
        *remaining = remaining.checked_sub(1)?;
        let p = self.curve.degree();
        let first = self.index - p;
        let mut poles = [(Vec3::new(0., 0., 0.), 0.); MAX_DEGREE + 1];
        let mut scale = s.radius();
        for (j, pole) in poles[..=p].iter_mut().enumerate() {
            let v = self.curve.control_points()[first + j] - s.origin();
            let w = self.curve.weights()[first + j] / self.curve.max_weight();
            if !v.length().is_finite() || !(f64::EPSILON..=1.).contains(&w) {
                return None;
            }
            scale = scale.max(v.length());
            *pole = (
                Vec3::new(v.dot(s.x_axis()), v.dot(s.y_axis()), v.dot(s.axis())) * w,
                w,
            );
        }
        // Each path through the convex combinations has at most eight
        // rounds of differences, quotients, products and sums. Pad well
        // beyond their accumulated roundoff and the frame transformation.
        // Children are extracted afresh, never from rounded parent poles.
        let noise = 1024. * f64::EPSILON * scale;
        if !noise.is_normal() {
            return None;
        }
        let knots = self.curve.knots();
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
        let mut angles = [0.; MAX_DEGREE + 1];
        let mut pad = 0_f64;
        let mut bezier = [Vec3::new(0., 0., 0.); MAX_DEGREE + 1];
        for j in 0..=p {
            let mut work = poles;
            for level in 1..=p {
                let t = if level <= j { self.hi } else { self.lo };
                for i in (level..=p).rev() {
                    let l = knots[first + i];
                    let r = knots[first + i + p + 1 - level];
                    let width = r - l;
                    if !width.is_normal() {
                        return None;
                    }
                    let (a, b) = ((r - t) / width, (t - l) / width);
                    let ((x, u), (y, v)) = (work[i - 1], work[i]);
                    work[i] = (x * a + y * b, u * a + v * b);
                }
            }
            let q = work[p].0 * work[p].1.recip();
            let radius = q.x().hypot(q.y());
            if !radius.is_finite() || !q.z().is_finite() || radius <= noise {
                return None;
            }
            bezier[j] = q;
            pad = pad.max(PI * noise / radius);
            let angle = q.y().atan2(q.x());
            angles[j] = angle - TAU * super::super::unwrap_turns(angle - angles[0]);
            low = low.min(q.z());
            high = high.max(q.z());
        }
        let mid = angles[0].midpoint(angles[p]);
        let half = angles[..=p]
            .iter()
            .map(|u| (u - mid).abs())
            .fold(0., f64::max)
            + pad;
        if half >= FRAC_PI_2 || !(high - low).is_finite() {
            return None;
        }
        let mut piece = Piece {
            mid,
            half,
            core: (angles[p] - angles[0]).abs() * 0.5 - pad,
            h: low.midpoint(high),
            error: (high - low) * 0.5 + noise,
            g: Vec3::new(0., 0., 0.),
            span: Some(self),
        };
        // Preserve the original slab test. Only a split requested by
        // overlapping enclosures needs the tighter, sloping bound.
        if self.depth > 0 {
            piece.tighten(&bezier[..=p], s, noise);
        }
        Some(piece)
    }

    /// Partition the same stored parameter interval, charging each
    /// new enclosure to the single face allowance.
    pub(super) fn split(
        pieces: &mut Vec<Piece<'a>>,
        index: usize,
        s: &CylindricalSurface,
        remaining: &mut usize,
    ) -> Option<()> {
        let span = pieces[index].span?;
        let middle = span.lo.midpoint(span.hi);
        if span.depth >= MAX_DEPTH || middle <= span.lo || middle >= span.hi {
            return None;
        }
        let child = |lo, hi| Self {
            lo,
            hi,
            depth: span.depth + 1,
            ..span
        };
        pieces[index] = child(span.lo, middle).bounds(s, remaining)?;
        pieces.push(child(middle, span.hi).bounds(s, remaining)?);
        Some(())
    }
}

impl Piece<'_> {
    /// Enclose height relative to a plane, using the same harmonic
    /// representation as a conic. Let x be the radial coordinate along
    /// the tangent at mid. For any slope m, z - m x is affine in the
    /// local frame and is therefore bounded by its values at the poles.
    /// Use the secant slope to cancel a common tilt where possible.
    fn tighten(&mut self, poles: &[Vec3], s: &CylindricalSurface, noise: f64) {
        let (sin, cos) = self.mid.sin_cos();
        let x = |q: Vec3| cos * q.y() - sin * q.x();
        let a = poles[0];
        let b = poles[poles.len() - 1];
        let dx = x(b) - x(a);
        if dx.abs() <= noise {
            return;
        }
        let m = (b.z() - a.z()) / dx;
        let r = s.radius();
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        let mut drift = 0_f64;
        for &q in poles {
            let residual = q.z() - m * x(q);
            lo = lo.min(residual);
            hi = hi.max(residual);
            drift = drift.max((q.x().hypot(q.y()) - r).abs());
        }
        // Within the sector, the radius is at most r+drift and
        // at least (r-drift) cos(half), by projection on its bisector.
        // Replacing x with r sin(u-mid) thus changes x by at most
        // (drift + r half²/2) half. Charge the pole and frame error
        // also after multiplication by the slope.
        let projection = (drift + 0.5 * r * self.half * self.half) * self.half;
        let error = (hi - lo) * 0.5 + m.abs() * projection + 8. * noise * (1. + m.abs());
        if error < self.error && error.is_finite() {
            self.h = lo.midpoint(hi);
            self.g = (s.y_axis() * cos - s.x_axis() * sin) * (m * r);
            self.error = error;
        }
    }
}
