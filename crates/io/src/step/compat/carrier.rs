//! The quartic carrier of an unequal-radius perpendicular cylinder section,
//! rederived from its two support cylinders as rigorous enclosures.
//!
//! [`exact_perpendicular_cylinder_sections`] qualifies the pair (exactly
//! orthogonal stored axes, exactly coplanar axis lines, resolved scale) and
//! returns the two closed sections. Its carrier frame is private to the math
//! crate, so this module rebuilds the carrier from the supports and checks
//! that it describes the same curve as the qualified section.
//!
//! With `S` and `L` the smaller and larger supports' stored axes, `Ŝ` and
//! `L̂` their exact unit directions, `c` the exact axis crossing, `r < R`
//! the radii and `g² = R² − r²`, the branch on side `σ = ±1` is
//!
//! ```text
//! T(t) = c + r cos t · L̂ + r sin t · (Ŝ × L̂) + σ Ŝ sqrt(g² + r² cos² t).
//! ```
//!
//! That formula is exact for the supports taken as exact real surfaces
//! because the math crate qualifies only exactly orthogonal, exactly
//! coplanar stored axes: then the crossing is the foot of the branch origin
//! on the run axis, `o + a ((p − o)·a)/(a·a)`, and `Ŝ ⟂ L̂` exactly.
//!
//! # Dynamic range
//!
//! Everything is evaluated in a *normalized* frame: the model divided by
//! `2^e`, `e` the binary exponent of `R`, so that `R` lies in `[1, 2)`. A
//! power-of-two change of units is exact for every value that stays normal;
//! the qualified pair keeps `r >= 2⁻²⁶ R`, so the radii, their squares and
//! the gap are normal there, whatever the model's own scale (`r` down to
//! the least normal double, `R` up to `f64::MAX / 4`). An input that falls
//! into the subnormal range when normalized is widened, not trusted.
//! Every quantity is an outward-rounded [`Interval`] ([`super::interval`]),
//! so the enclosures hold through rounding, underflow and cancellation; a
//! non-finite enclosure refuses the pair.

use remus_math::analytic_intersection::{
    PerpendicularCylinderSection, exact_perpendicular_cylinder_sections,
};
use remus_math::surfaces::CylindricalSurface;
use remus_math::traits::ParametricCurve;
use remus_math::vec::{Point3, Vec3};

use super::interval::{IVec, Interval, exponent, pow2, scaled, sin_cos};
use super::{Refusal, Side};

/// Parameters at which the rebuilt carrier is compared with the qualified
/// section: both pinch points, both extremes and the octants between them.
const AGREEMENT_SAMPLES: usize = 16;

/// Relative distance, in units of the normalized scale, within which the
/// math crate's own (libm-evaluated) section must meet the enclosure. It
/// only confirms that both describe the same side and parameterization;
/// the two sides are at least `2r >= 2⁻²⁵` apart at `t = 0`.
const AGREEMENT_LIMIT: f64 = 1.0 / (1u64 << 40) as f64;

/// The rederived carrier of one side of an unequal-radius pair.
#[derive(Debug, Clone)]
pub struct Carrier {
    /// The axis crossing in model units: the midpoint of its enclosure.
    pub center: Point3,
    /// The smaller support's stored axis, signed as stored.
    pub small: Vec3,
    /// The larger support's stored axis, signed as stored.
    pub large: Vec3,
    /// Which branch of the section this is.
    pub side: Side,
    /// The smaller radius `r`, in model units.
    pub radius: f64,
    /// The larger radius `R`, in model units.
    pub big: f64,
    /// The normalized frame is the model divided by `2^exponent`.
    pub exponent: i32,
    frame: Frame,
}

/// Enclosures in normalized units.
#[derive(Debug, Clone)]
struct Frame {
    center: IVec,
    /// `Ŝ`, `L̂` and `Ŝ × L̂`.
    small: IVec,
    large: IVec,
    normal: IVec,
    radius: Interval,
    gap_squared: Interval,
    sign: f64,
    /// `max(R, |c|∞)`, at least one.
    scale: f64,
}

impl Carrier {
    /// An enclosure of `T(t)` in normalized units.
    pub fn point(&self, t: f64) -> Option<IVec> {
        self.node(t).map(|(point, _)| point)
    }

    /// Enclosures of `T(t)` and `T'(t)` in normalized units, `None` for an
    /// argument outside the supported trigonometric range or a non-finite
    /// enclosure.
    pub fn node(&self, t: f64) -> Option<(IVec, IVec)> {
        let f = &self.frame;
        let (s, c) = sin_cos(t)?;
        let x = f.radius * c;
        let y = f.radius * s;
        let h = (f.gap_squared + x.square()).sqrt()?;
        let dh = -(y * x).checked_div(h)?;
        let side = f.small.scale(Interval::point(f.sign));
        let point = f.center + f.large.scale(x) + f.normal.scale(y) + side.scale(h);
        let velocity = f.normal.scale(x) - f.large.scale(y) + side.scale(dh);
        (point.is_finite() && velocity.is_finite()).then_some((point, velocity))
    }

    /// The smaller radius in normalized units.
    pub fn radius_normalized(&self) -> Interval {
        self.frame.radius
    }

    /// `g² = R² − r²` in normalized units.
    pub fn gap_squared(&self) -> Interval {
        self.frame.gap_squared
    }
}

/// The carrier of `side` and the qualified section it was checked against.
///
/// # Errors
///
/// [`Refusal::Unqualified`] when the math crate does not qualify the pair
/// or an enclosure is not finite, [`Refusal::ExactConicAvailable`] for
/// exactly equal radii (STEP carries that section exactly as an `ELLIPSE`),
/// and [`Refusal::CarrierDisagrees`] when the rebuilt carrier does not
/// describe the qualified section.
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
    // The math crate qualifies only `r >= f64::MIN_POSITIVE` and
    // `R <= f64::MAX / 4`; check again rather than rely on it.
    if !(radius.is_normal() && big.is_normal() && radius > 0.0 && big <= f64::MAX / 4.0) {
        return Err(Refusal::Unqualified);
    }
    let e = exponent(big);
    let frame = build_frame(run, branch, small, large, radius, big, side, e)?;
    let center = Point3::new(
        frame.center.0[0].mid() * pow2(e),
        frame.center.0[1].mid() * pow2(e),
        frame.center.0[2].mid() * pow2(e),
    );
    if !center.0.iter().all(|x| x.is_finite()) {
        return Err(Refusal::Unqualified);
    }
    let carrier = Carrier {
        center,
        small,
        large,
        side,
        radius,
        big,
        exponent: e,
        frame,
    };
    agree(&carrier, &section)?;
    Ok((carrier, section))
}

#[allow(clippy::too_many_arguments)]
fn build_frame(
    run: &CylindricalSurface,
    branch: &CylindricalSurface,
    small: Vec3,
    large: Vec3,
    radius: f64,
    big: f64,
    side: Side,
    e: i32,
) -> Result<Frame, Refusal> {
    let point = |p: Point3| IVec(p.0.map(|x| scaled(x, -e)));
    let vector = |v: Vec3| IVec::from_f64(v.0);
    let unit = |v: Vec3| {
        let v = vector(v);
        let length = v.dot(&v).sqrt()?;
        let inverse = Interval::ONE.checked_div(length)?;
        Some(v.scale(inverse))
    };

    // The foot of the branch origin on the run axis.
    let (o, a, p) = (
        point(run.origin()),
        vector(run.axis()),
        point(branch.origin()),
    );
    let along = (p - o)
        .dot(&a)
        .checked_div(a.dot(&a))
        .ok_or(Refusal::Unqualified)?;
    let center = o + a.scale(along);

    let small = unit(small).ok_or(Refusal::Unqualified)?;
    let large = unit(large).ok_or(Refusal::Unqualified)?;
    let normal = small.cross(&large);
    let radius = scaled(radius, -e);
    let big = scaled(big, -e);
    let gap_squared = (big - radius) * (big + radius);
    let scale = center.magnitude().max(big.hi).max(1.0);
    let frame = Frame {
        center,
        small,
        large,
        normal,
        radius,
        gap_squared,
        sign: side.sign(),
        scale,
    };
    let finite = [center, small, large, normal].iter().all(IVec::is_finite)
        && radius.is_positive()
        && gap_squared.is_positive()
        && scale.is_finite();
    finite.then_some(frame).ok_or(Refusal::Unqualified)
}

/// Check the rebuilt carrier against the qualified section at fixed
/// parameters: the math crate's evaluation (libm sine and cosine) must lie
/// within [`AGREEMENT_LIMIT`] of the scale of the enclosure. This confirms
/// the side and parameterization of the curve that recovery hands out; it
/// is not part of the certificate.
fn agree(carrier: &Carrier, section: &PerpendicularCylinderSection) -> Result<(), Refusal> {
    let limit = AGREEMENT_LIMIT * carrier.frame.scale;
    for i in 0..AGREEMENT_SAMPLES {
        let t = std::f64::consts::TAU * i as f64 / AGREEMENT_SAMPLES as f64;
        let enclosure = carrier.point(t).ok_or(Refusal::CarrierDisagrees)?;
        let q = section.evaluate(t);
        if !q.0.iter().all(|x| x.is_finite()) {
            return Err(Refusal::CarrierDisagrees);
        }
        let q = IVec(q.0.map(|x| scaled(x, -carrier.exponent)));
        let gap = enclosure.gap(q.mid()) + q.reach(q.mid());
        if gap.is_nan() || gap > limit {
            return Err(Refusal::CarrierDisagrees);
        }
    }
    Ok(())
}
