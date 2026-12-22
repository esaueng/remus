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
        Some(Piece {
            mid,
            half,
            core: (angles[p] - angles[0]).abs() * 0.5 - pad,
            h: low.midpoint(high),
            error: (high - low) * 0.5 + noise,
            g: Vec3::new(0., 0., 0.),
            span: Some(self),
        })
    }
}

impl Piece<'_> {
    /// Only overlapping enclosures need refinement. Split the larger
    /// fitted piece, requiring both children to clear the other boundary.
    pub(super) fn separate(
        &self,
        other: &Self,
        s: &CylindricalSurface,
        remaining: &mut usize,
    ) -> Option<()> {
        if self.compare(other, s, &mut None).is_some() {
            return Some(());
        }
        let size = |a: &Self| a.half * s.radius() + a.error;
        let (a, b) = if other.span.is_some() && (self.span.is_none() || size(other) > size(self)) {
            (other, self)
        } else {
            (self, other)
        };
        let span = a.span?;
        let middle = span.lo.midpoint(span.hi);
        if span.depth >= MAX_DEPTH || middle <= span.lo || middle >= span.hi {
            return None;
        }
        for (lo, hi) in [(span.lo, middle), (middle, span.hi)] {
            let child = Span {
                lo,
                hi,
                depth: span.depth + 1,
                ..span
            };
            child.bounds(s, remaining)?.separate(b, s, remaining)?;
        }
        Some(())
    }
}
