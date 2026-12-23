//! Equal-area center radii for parallel prism edges without a triple.
//! See docs/design/fillet-setback-g2.md for the area normalization.

use super::{OperationsError, Point3, TOL, invalid};
use remus_math::quadrature::gauss_kronrod_points;

// Root of area(u) = 1 − π/4. Use one parameter for both the patch
// and the prism builder's independent center-radius inversion.
pub(in super::super) const SQUARE_U: f64 = 1.525_212_404_587_439_6;
pub(in super::super) const SQUARE_CENTER: f64 = {
    let u = SQUARE_U;
    let k = 5. + 3. * u;
    std::f64::consts::SQRT_2 * u * k * k / (16. * (1. + u) * (2. + u))
};

// By symmetry integrate A B' − B A' on just [0, 1/2]. Logarithmic
// differentiation cancels the derivative of the common cubic factor.
fn area(u: f64, order: usize) -> f64 {
    gauss_kronrod_points(order)
        .kronrod
        .iter()
        .map(|p| {
            let t = (1. + p.x) * 0.25;
            let b = 1. - t;
            let l = t + u * b;
            let r = b + u * t;
            let ab = (u * (t * b).powi(2) / (t.powi(3) + b.powi(3))).powi(2) / (l * r);
            0.25 * p.w * ab * (4. / (t * b) - (u - 1.) * (l.recip() + r.recip()))
        })
        .sum()
}

pub(super) fn center([a, p, b]: [Point3; 3], offset: f64) -> Result<f64, OperationsError> {
    let left = (a - p).normalize()?;
    let right = (b - p).normalize()?;
    let chord = (left - right).length();
    let h = (left + right).length() / chord;
    if (h - 1.).abs() <= TOL.angular {
        return Ok(offset * SQUARE_CENTER);
    }
    let target = if h < 0.05 {
        // (h − atan h)/h³, through h^10.
        let q = h * h;
        0.5 * (1. + q)
            * (1. / 3. - q * (1. / 5. - q * (1. / 7. - q * (1. / 9. - q * (1. / 11. - q / 13.)))))
    } else {
        0.5 * (1. + h.recip().powi(2)) * (1. - h.atan() / h)
    };
    let unresolved = || invalid("could not resolve the equal-area G2 section");
    let (mut lo, mut hi) = (0_f64, 2_f64);
    // Bound the work for very acute wedges. The limiting area of 1/2
    // can round to the target even when no finite u resolves the wedge.
    for _ in 0..11 {
        if area(hi, 20) >= target {
            break;
        }
        lo = hi;
        hi *= 2.;
    }
    if !target.is_finite() || area(hi, 20) < target {
        return Err(unresolved());
    }
    for _ in 0..56 {
        let u = lo.midpoint(hi);
        if area(u, 20) < target {
            lo = u;
        } else {
            hi = u;
        }
    }
    let u = lo.midpoint(hi);
    if (area(u, 15) - target).abs() > TOL.relative {
        return Err(unresolved());
    }
    Ok(offset * chord * u * (5. + 3. * u).powi(2) / (16. * (1. + u) * (2. + u)))
}
