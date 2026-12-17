//! The quartic carrier of an unequal-radius perpendicular cylinder section,
//! rederived from its two support cylinders.
//!
//! [`exact_perpendicular_cylinder_sections`] qualifies the pair (exactly
//! orthogonal stored axes, exactly coplanar axis lines, resolved scale) and
//! returns the two closed sections. Its carrier frame is private to the math
//! crate, so this module rebuilds the same carrier from the supports with
//! the same formulas, checks that it agrees with the qualified section, and
//! bounds how far its stored `f64` frame lies from the true intersection of
//! the two support cylinders taken as exact real surfaces.
//!
//! In the frame `(L, S × L, S)` at the axis crossing `c`, with `S` the
//! smaller cylinder's signed unit axis, `L` the larger one's, `r < R` the
//! radii and `g = sqrt(R² − r²)`, the branch on side `σ = ±1` is
//!
//! ```text
//! T(t) = c + r cos t · L + r sin t · (S × L) + σ S sqrt(g² + r² cos² t).
//! ```

use remus_math::analytic_intersection::{
    PerpendicularCylinderSection, exact_perpendicular_cylinder_sections,
};
use remus_math::surfaces::CylindricalSurface;
use remus_math::traits::ParametricCurve;
use remus_math::vec::{Point3, Vec3};

use super::{Refusal, Side};

const EPS: f64 = f64::EPSILON;

/// Parameters at which the rebuilt carrier is compared with the qualified
/// section: both pinch points, both extremes and the octants between them.
const AGREEMENT_SAMPLES: usize = 16;

/// The rederived carrier of one side of an unequal-radius pair, with the
/// bound on how far its rounded frame lies from the exact section.
#[derive(Debug, Clone)]
pub struct Carrier {
    /// The axis crossing, as computed here (not the math crate's value).
    pub center: Point3,
    /// The smaller support's stored axis, signed as stored.
    pub small: Vec3,
    /// The larger support's stored axis, signed as stored.
    pub large: Vec3,
    /// Which branch of the section this is.
    pub side: Side,
    /// The smaller radius `r`.
    pub radius: f64,
    /// The larger radius `R`.
    pub big: f64,
    /// `sqrt(R² − r²)`, factored as the math crate factors it.
    pub gap: f64,
    /// `L r`.
    u: Vec3,
    /// `(S × L) r`.
    v: Vec3,
    /// `σ S`.
    w: Vec3,
    /// Bound on `|Q(t) − T(t)|` for every real `t`, where `Q` is this
    /// carrier's formula evaluated in exact arithmetic on its stored `f64`
    /// frame and `T` the exact section of the support cylinders.
    pub allowance: f64,
    /// Bound on the rounding error of [`Self::point`] at any parameter.
    pub point_error: f64,
    /// Bound on the rounding error of [`Self::velocity`] at any parameter.
    pub velocity_error: f64,
}

impl Carrier {
    /// `Q(t)` in floating point, with the math crate's arithmetic.
    pub fn point(&self, t: f64) -> Point3 {
        let (s, c) = t.sin_cos();
        self.center + self.u * c + self.v * s + self.w * self.gap.hypot(self.radius * c)
    }

    /// `Q'(t)` in floating point, with the math crate's arithmetic.
    pub fn velocity(&self, t: f64) -> Vec3 {
        let (s, c) = t.sin_cos();
        let x = self.radius * c;
        let dh = -self.radius * s * (x / self.gap.hypot(x));
        self.v * c - self.u * s + self.w * dh
    }

    /// `|u| + |v|`: bounds the vector of per-coordinate fourth derivatives
    /// of the circular part `u cos t + v sin t`.
    pub fn circular_bound(&self) -> f64 {
        self.u.length() + self.v.length()
    }

    /// `|w|`, the length of the stored signed side axis.
    pub fn side_length(&self) -> f64 {
        self.w.length()
    }
}

/// The carrier of `side` and the qualified section it was checked against.
///
/// # Errors
///
/// [`Refusal::Unqualified`] when the math crate does not qualify the pair,
/// [`Refusal::ExactConicAvailable`] for exactly equal radii (STEP carries
/// that section exactly as an `ELLIPSE`), and [`Refusal::CarrierDisagrees`]
/// when the rebuilt carrier does not reproduce the qualified section.
pub fn rederive(
    run: &CylindricalSurface,
    branch: &CylindricalSurface,
    side: Side,
) -> Result<(Carrier, PerpendicularCylinderSection), Refusal> {
    let sections = exact_perpendicular_cylinder_sections(run, branch)
        .map_err(|_| Refusal::Unqualified)?
        .ok_or(Refusal::Unqualified)?;
    if sections.iter().any(|section| section.ellipse().is_some()) {
        return Err(Refusal::ExactConicAvailable);
    }
    let [positive, negative] = sections;
    let section = match side {
        Side::Positive => positive,
        Side::Negative => negative,
    };

    let branch_smaller = branch.radius() < run.radius();
    let (small, large) = if branch_smaller {
        (branch.axis(), run.axis())
    } else {
        (run.axis(), branch.axis())
    };
    let radius = run.radius().min(branch.radius());
    let big = run.radius().max(branch.radius());
    let gap = big * (((big - radius) / big) * (1.0 + radius / big)).sqrt();
    let (center, center_error) = crossing(run.origin(), run.axis(), branch.origin())?;
    let u = large * radius;
    let v = small.cross(large) * radius;
    let w = small * side.sign();

    // Stored axes are within a few ulps of unit length (the qualified pair
    // checks 4 eps); measure each, with the rounding of the measurement.
    let unit_error = |axis: Vec3| (axis.length() - 1.0).abs() + 2.0 * EPS;
    let (ds, dl) = (unit_error(small), unit_error(large));
    let magnitude = |p: Point3| Vec3::new(p.x(), p.y(), p.z()).length();
    let center_size = magnitude(center);
    // u = L r: |L − L̂| r plus the rounding of three products.
    // v = (S × L) r: |S × L − Ŝ × L̂| <= ds + dl, plus the rounding of the
    // cross product (two products and a difference per coordinate) and of
    // the scaling. The side term |S − Ŝ| h <= ds R, and the factored gap
    // carries at most about 3 eps relative error, which moves h by at most
    // that much of g <= R. Doubled for margin.
    let allowance = 2.0
        * (center_error
            + radius * (dl + EPS)
            + radius * (ds + dl + 4.0 * EPS)
            + big * ds
            + 4.0 * EPS * big);
    // Evaluation rounding, assuming `sin_cos` within 2 eps absolute and
    // `hypot` within one ulp: about eps (1.5 |c| + 12 r + 3.5 R) for the
    // point; the velocity's x / h is conditioned like r / g near a pinch.
    // A factor of about ten covers the derivation's constants.
    let point_error = 32.0 * EPS * (center_size + 2.0 * radius + 2.0 * big);
    let velocity_error = 32.0 * EPS * radius * (3.0 + radius / gap);
    if ![allowance, point_error, velocity_error]
        .iter()
        .all(|value| value.is_finite())
    {
        return Err(Refusal::Unqualified);
    }

    let carrier = Carrier {
        center,
        small,
        large,
        side,
        radius,
        big,
        gap,
        u,
        v,
        w,
        allowance,
        point_error,
        velocity_error,
    };
    agree(&carrier, &section)?;
    Ok((carrier, section))
}

/// Where the run axis `o + s a` meets the branch axis through `p`, for
/// perpendicular coplanar axes: the foot of `p` on the run axis,
/// `o + a ((p − o) · a) / (a · a)`, with a bound on its rounding error.
///
/// With `d = p − o`, the computed `s` is within about `8 u |d|` of the exact
/// one (one rounding per difference, three per dot product, three for
/// `a · a`, one for the quotient), and the final `o + a s` adds two
/// roundings per coordinate: about `9 u |d| + u |c|`. Bounded here by
/// `16 eps (|d| + |c|)`, a margin of more than three.
fn crossing(o: Point3, a: Vec3, p: Point3) -> Result<(Point3, f64), Refusal> {
    let d = p - o;
    let s = d.dot(a) / a.dot(a);
    let c = o + a * s;
    let size = Vec3::new(c.x(), c.y(), c.z()).length();
    let error = 16.0 * EPS * (d.length() + size);
    if !(s.is_finite() && size.is_finite() && error.is_finite()) {
        return Err(Refusal::Unqualified);
    }
    Ok((c, error))
}

/// Check the rebuilt carrier against the qualified section at fixed
/// parameters. Both are rounded evaluations of carriers within
/// `allowance` of the same exact curve, so they must agree within twice
/// the allowance plus both evaluation errors (the math crate's evaluation
/// uses the same arithmetic, so the same bound). This is a consistency
/// check of the rebuild, not part of the certificate.
fn agree(carrier: &Carrier, section: &PerpendicularCylinderSection) -> Result<(), Refusal> {
    let limit = 2.0 * (carrier.allowance + carrier.point_error);
    for i in 0..AGREEMENT_SAMPLES {
        let t = std::f64::consts::TAU * i as f64 / AGREEMENT_SAMPLES as f64;
        let gap = (carrier.point(t) - section.evaluate(t)).length();
        if gap.is_nan() || gap > limit {
            return Err(Refusal::CarrierDisagrees);
        }
    }
    Ok(())
}
