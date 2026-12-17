//! Validated, lossless edge carriers for unequal-radius perpendicular
//! cylinder sections.
//!
//! [`PerpendicularCylinderSection`] stores the derived quartic carrier
//! (radial frame already scaled by the small radius, the closest-approach
//! gap already factored), from which neither the unit large axis nor the
//! large radius can be recovered bit for bit. Topology and persistence need
//! a description that survives a round trip exactly, so an edge carries
//! [`PerpendicularCylinderSectionData`] — the six defining values — and the
//! section rebuilt from it by the same expressions
//! [`exact_perpendicular_cylinder_sections`](super::exact_perpendicular_cylinder_sections)
//! uses. Equal radii are refused: those sections are exact ellipses and stay
//! [`Ellipse3D`](crate::curves::Ellipse3D) carriers.

use super::{Carrier, EXACT_SECTION_IDENTITY_EPS, PerpendicularCylinderSection, crossing};
use crate::surfaces::CylindricalSurface;
use crate::traits::ParametricCurve;
use crate::vec::{Point3, Vec3};
use std::f64::consts::TAU;

/// Which of the two closed loops of an unequal-radius perpendicular pair a
/// carrier traces: the one displaced along the small cylinder's stored axis
/// (`Positive`) or against it (`Negative`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum PerpendicularSectionSide {
    /// The loop on the side the small axis points to.
    Positive,
    /// The loop on the opposite side.
    Negative,
}

impl PerpendicularSectionSide {
    /// `+1.0` or `-1.0`, the sign applied to the small axis.
    #[must_use]
    pub const fn sign(self) -> f64 {
        match self {
            Self::Positive => 1.0,
            Self::Negative => -1.0,
        }
    }

    /// The side for a stored sign. Only exactly `±1.0` is accepted (no
    /// zero, no NaN, no other magnitude), so a codec cannot round a side.
    #[must_use]
    pub fn from_sign(sign: f64) -> Option<Self> {
        if sign.to_bits() == 1.0_f64.to_bits() {
            Some(Self::Positive)
        } else if sign.to_bits() == (-1.0_f64).to_bits() {
            Some(Self::Negative)
        } else {
            None
        }
    }
}

/// The six values that define an unequal-radius perpendicular section
/// carrier exactly.
///
/// This is the persistence payload: storing these fields bit for bit and
/// passing them back to [`PerpendicularCylinderSectionCurve::new`] rebuilds
/// a bit-identical carrier.
///
/// The parameter is the angle `t` round the small cylinder,
/// `P(t) = center + r cos t · l + r sin t · (s × l) + side · s · √((R−r)(R+r) + r² cos² t)`
/// with `s`, `l` the small and large axes and `r < R` the radii; the period
/// is `[0, 2π)` and increasing `t` runs along the tangent.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct PerpendicularCylinderSectionData {
    /// The point where the two axes cross.
    pub center: Point3,
    /// The small cylinder's oriented unit axis, exactly as that cylinder
    /// stores it.
    pub small_axis: Vec3,
    /// The large cylinder's oriented unit axis, exactly as that cylinder
    /// stores it. Must be exactly orthogonal to `small_axis`.
    pub large_axis: Vec3,
    /// The small cylinder's radius `r`.
    pub small_radius: f64,
    /// The large cylinder's radius `R`, strictly greater than `r`.
    pub large_radius: f64,
    /// Which loop: along or against `small_axis`.
    pub side: PerpendicularSectionSide,
}

impl PerpendicularCylinderSectionData {
    /// Bitwise equality: every coordinate and radius has the same bits.
    /// (`==` compares floats by value, so `-0.0 == 0.0`.)
    #[must_use]
    pub fn bits_eq(&self, other: &Self) -> bool {
        let bits = |d: &Self| {
            let mut out = [0_u64; 11];
            for (slot, value) in out.iter_mut().zip(
                d.center
                    .0
                    .iter()
                    .chain(&d.small_axis.0)
                    .chain(&d.large_axis.0)
                    .chain([&d.small_radius, &d.large_radius]),
            ) {
                *slot = value.to_bits();
            }
            out
        };
        self.side == other.side && bits(self) == bits(other)
    }
}

/// Why a [`PerpendicularCylinderSectionData`] does not define a carrier.
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
#[non_exhaustive]
pub enum PerpendicularSectionError {
    /// A coordinate, axis component or radius is NaN or infinite.
    #[error("perpendicular section data has a non-finite value")]
    NonFinite,
    /// The radii are exactly equal: the section is a pair of ellipses and
    /// must be stored as an ellipse carrier.
    #[error("equal radii ({radius}) give elliptic sections; store them as ellipses")]
    EqualRadii {
        /// The common radius.
        radius: f64,
    },
    /// The small radius is not strictly below the large one.
    #[error("small radius {small} is not below large radius {large}")]
    RadiusOrder {
        /// Stored small radius.
        small: f64,
        /// Stored large radius.
        large: f64,
    },
    /// A radius lies outside the range the exact construction resolves.
    #[error("radius {value} is outside the resolvable range")]
    RadiusOutOfRange {
        /// The offending radius.
        value: f64,
    },
    /// An axis is not unit length within the construction's identity band.
    #[error("axis length {length} is not unit")]
    AxisNotUnit {
        /// The axis length.
        length: f64,
    },
    /// The two axes are not exactly orthogonal, or their products leave
    /// the range in which orthogonality can be decided exactly.
    #[error("axes are not exactly perpendicular")]
    AxesNotPerpendicular,
    /// The construction cannot resolve the loop at this placement: the
    /// centre or the large radius is too far beyond the small radius, or
    /// the radii are too close for the closest approach to be represented.
    #[error("perpendicular section is unresolved at this scale")]
    Unresolved,
    /// A section and the cylinders it was reported for do not describe the
    /// same carrier.
    #[error("section does not match the cylinders it was built from")]
    Mismatch,
    /// A map applied to the carrier is not a similarity: it scales the
    /// axes by different factors, so the image is no perpendicular section.
    #[error("the map is not a similarity of the section's axes")]
    NotSimilarity,
    /// A map applied to the carrier reverses orientation (a mirror): the
    /// image runs its loop the other way round its small cylinder, so its
    /// parameter and trims would have to be re-read; it is refused.
    #[error("orientation-reversing maps of a perpendicular section are refused")]
    OrientationReversing,
}

impl PerpendicularSectionError {
    /// The refusal without its measured values, for codecs whose error
    /// messages are static text.
    #[must_use]
    pub const fn reason(&self) -> &'static str {
        match self {
            Self::NonFinite => "perpendicular section data has a non-finite value",
            Self::EqualRadii { .. } => "equal radii give elliptic sections; store them as ellipses",
            Self::RadiusOrder { .. } => "small radius is not below large radius",
            Self::RadiusOutOfRange { .. } => "radius is outside the resolvable range",
            Self::AxisNotUnit { .. } => "axis is not unit length",
            Self::AxesNotPerpendicular => "axes are not exactly perpendicular",
            Self::Unresolved => "perpendicular section is unresolved at this scale",
            Self::Mismatch => "section does not match the cylinders it was built from",
            Self::NotSimilarity => "the map is not a similarity of the section's axes",
            Self::OrientationReversing => {
                "orientation-reversing maps of a perpendicular section are refused"
            }
        }
    }
}

/// How far, relative to the lengths involved, the image of the normal
/// `small × large` may stray from orthogonal to the images of the two axes
/// in [`PerpendicularCylinderSectionCurve::similarity_image`]: rounding of
/// the linear part's products, never a shear.
const NORMAL_IMAGE_ROUNDING: f64 = 32.0 * f64::EPSILON;

/// An unequal-radius perpendicular cylinder section as an edge carrier:
/// the validated [`PerpendicularCylinderSectionData`] and the
/// [`PerpendicularCylinderSection`] rebuilt from it.
///
/// Only [`Self::new`] and [`Self::from_section`] construct one, so every
/// value has passed the same qualification as
/// [`exact_perpendicular_cylinder_sections`](super::exact_perpendicular_cylinder_sections).
/// The carrier is closed and periodic on `[0, 2π)`. Its
/// [`PerpendicularCylinderSection::upper_domain`] is taken with the small
/// cylinder as the second (branch) cylinder, whatever order produced it.
#[derive(Debug, Clone)]
pub struct PerpendicularCylinderSectionCurve {
    data: PerpendicularCylinderSectionData,
    section: PerpendicularCylinderSection,
}

impl PerpendicularCylinderSectionCurve {
    /// Validate `data` and build the carrier.
    ///
    /// # Errors
    ///
    /// Returns a [`PerpendicularSectionError`] naming the first condition
    /// the data fails: non-finite values, equal or misordered radii,
    /// radii out of range, non-unit or not exactly orthogonal axes, or a
    /// placement or radius ratio the exact construction does not resolve.
    pub fn new(data: PerpendicularCylinderSectionData) -> Result<Self, PerpendicularSectionError> {
        let PerpendicularCylinderSectionData {
            center,
            small_axis,
            large_axis,
            small_radius: r,
            large_radius: big,
            side,
        } = data;
        let finite = center
            .0
            .iter()
            .chain(&small_axis.0)
            .chain(&large_axis.0)
            .chain([&r, &big])
            .all(|x| x.is_finite());
        if !finite {
            return Err(PerpendicularSectionError::NonFinite);
        }
        if r.to_bits() == big.to_bits() {
            return Err(PerpendicularSectionError::EqualRadii { radius: r });
        }
        if r < f64::MIN_POSITIVE {
            return Err(PerpendicularSectionError::RadiusOutOfRange { value: r });
        }
        if big > f64::MAX / 4.0 {
            return Err(PerpendicularSectionError::RadiusOutOfRange { value: big });
        }
        if r >= big {
            return Err(PerpendicularSectionError::RadiusOrder {
                small: r,
                large: big,
            });
        }
        for axis in [small_axis, large_axis] {
            let length = axis.length();
            if (length - 1.0).abs() > EXACT_SECTION_IDENTITY_EPS {
                return Err(PerpendicularSectionError::AxisNotUnit { length });
            }
        }

        // The same limits, in the same order, as the pair construction.
        let limit = (r / f64::EPSILON.sqrt()).min(f64::MAX / 4.0);
        // Both axes through `center`: the crossing is `center` itself once
        // the stored directions are exactly orthogonal.
        let Some(crossed) = crossing(center, large_axis, center, small_axis, limit) else {
            return Err(PerpendicularSectionError::AxesNotPerpendicular);
        };
        let scale = crossed.0.iter().fold(big, |s, x| s.max(x.abs()));
        if scale > limit {
            return Err(PerpendicularSectionError::Unresolved);
        }
        let gap = big * (((big - r) / big) * (1.0 + r / big)).sqrt();
        if !(r * (r / gap)).is_finite() || gap <= 16.0 * f64::EPSILON * scale {
            return Err(PerpendicularSectionError::Unresolved);
        }
        let section = PerpendicularCylinderSection {
            carrier: Carrier::Quartic {
                center: crossed,
                u: large_axis * r,
                v: small_axis.cross(large_axis) * r,
                side: small_axis * side.sign(),
                radius: r,
                gap,
            },
            upper: match side {
                PerpendicularSectionSide::Positive => Some((0.0, TAU)),
                PerpendicularSectionSide::Negative => None,
            },
        };
        Ok(Self { data, section })
    }

    /// The carrier for one section returned by
    /// [`exact_perpendicular_cylinder_sections`](super::exact_perpendicular_cylinder_sections)
    /// on `run` and `branch`.
    ///
    /// Returns `Ok(None)` for an equal-radius (elliptic) section, which is
    /// stored as its [`PerpendicularCylinderSection::ellipse`]. The data is
    /// read from the section and the cylinders and the rebuilt carrier is
    /// checked against the section bit for bit, so the conversion is
    /// lossless or refused.
    ///
    /// # Errors
    ///
    /// Returns [`PerpendicularSectionError::Mismatch`] when the section is
    /// not one of that pair's quartic sections, or the validation error of
    /// [`Self::new`].
    pub fn from_section(
        run: &CylindricalSurface,
        branch: &CylindricalSurface,
        section: &PerpendicularCylinderSection,
    ) -> Result<Option<Self>, PerpendicularSectionError> {
        let Carrier::Quartic {
            center,
            u,
            v,
            side,
            radius,
            gap,
        } = &section.carrier
        else {
            return Ok(None);
        };
        let (small, large) = if branch.radius() < run.radius() {
            (branch, run)
        } else {
            (run, branch)
        };
        let small_axis = small.axis();
        let side = if same_vec(*side, small_axis) {
            PerpendicularSectionSide::Positive
        } else if same_vec(*side, -small_axis) {
            PerpendicularSectionSide::Negative
        } else {
            return Err(PerpendicularSectionError::Mismatch);
        };
        let curve = Self::new(PerpendicularCylinderSectionData {
            center: *center,
            small_axis,
            large_axis: large.axis(),
            small_radius: small.radius(),
            large_radius: large.radius(),
            side,
        })?;
        let Carrier::Quartic {
            center: c2,
            u: u2,
            v: v2,
            radius: r2,
            gap: g2,
            ..
        } = &curve.section.carrier
        else {
            return Err(PerpendicularSectionError::Mismatch);
        };
        let same = same_vec(*u, *u2)
            && same_vec(*v, *v2)
            && center.0.map(f64::to_bits) == c2.0.map(f64::to_bits)
            && radius.to_bits() == r2.to_bits()
            && gap.to_bits() == g2.to_bits();
        if same {
            Ok(Some(curve))
        } else {
            Err(PerpendicularSectionError::Mismatch)
        }
    }

    /// The validated defining data, exactly as supplied.
    #[must_use]
    pub const fn data(&self) -> &PerpendicularCylinderSectionData {
        &self.data
    }

    /// The exact section this carrier evaluates.
    #[must_use]
    pub const fn section(&self) -> &PerpendicularCylinderSection {
        &self.section
    }

    /// The carrier's period, `2π`. The carrier is closed: `evaluate(t)` and
    /// `evaluate(t + 2π)` name the same point.
    #[must_use]
    pub const fn period() -> f64 {
        TAU
    }

    /// A bound on every coordinate of every point on the loop: the centre
    /// plus the small radius along each in-plane axis and the large radius
    /// along the small axis. `None` if any bound overflows.
    #[must_use]
    pub fn coordinate_bound(&self) -> Option<[f64; 3]> {
        let d = &self.data;
        let in_plane = d.small_axis.cross(d.large_axis);
        let out = std::array::from_fn(|i| {
            d.center.0[i].abs()
                + d.small_radius * (d.large_axis.0[i].abs() + in_plane.0[i].abs())
                + d.large_radius * d.small_axis.0[i].abs()
        });
        out.iter().all(|x: &f64| x.is_finite()).then_some(out)
    }

    /// The carrier translated by `offset`: the same axes, radii and side
    /// about the moved centre, validated again (the move can take the
    /// centre past the scale the exact construction resolves). Parameters
    /// and trims are unchanged.
    ///
    /// # Errors
    ///
    /// Any [`PerpendicularSectionError`] of [`Self::new`] for the moved data.
    pub fn translated(&self, offset: Vec3) -> Result<Self, PerpendicularSectionError> {
        Self::new(PerpendicularCylinderSectionData {
            center: self.data.center + offset,
            ..self.data
        })
    }

    /// The same loop traced the other way: the small axis and the side
    /// both negated, so the loop's points are unchanged and
    /// `reversed().evaluate(-t) == evaluate(t)`. A trim `(t0, t1)` of this
    /// carrier is `(-t1, -t0)` on the reversed one.
    ///
    /// # Errors
    ///
    /// Any [`PerpendicularSectionError`] of [`Self::new`]; negation is
    /// exact, so data this carrier passed is expected to pass again.
    pub fn reversed(&self) -> Result<Self, PerpendicularSectionError> {
        Self::new(PerpendicularCylinderSectionData {
            small_axis: -self.data.small_axis,
            side: match self.data.side {
                PerpendicularSectionSide::Positive => PerpendicularSectionSide::Negative,
                PerpendicularSectionSide::Negative => PerpendicularSectionSide::Positive,
            },
            ..self.data
        })
    }

    /// The carrier's image under an orientation-preserving similarity,
    /// given the image of its centre and the linear part's images of the
    /// small axis, the large axis and their normal `small × large`.
    ///
    /// Each image's length over its source's length must give one scale
    /// within eight units in the last place. Each image axis is divided by
    /// its own ratio and the radii are multiplied by the small axis's, then
    /// the data is validated again. A translation, an exact permutation or
    /// sign change of the axes, and a power-of-two scale therefore carry the
    /// stored axes over bit for bit; an image whose rounded axes are no
    /// longer exactly orthogonal (a general rotation) is refused, never
    /// approximated, because the exact construction requires exactly
    /// orthogonal axes. Parameters and trims carry over unchanged: the angle
    /// round the small cylinder is measured in the image frame.
    ///
    /// # Errors
    ///
    /// [`PerpendicularSectionError::NotSimilarity`] when the ratios differ
    /// or the normal's image is not normal to the axes' images (a shear),
    /// [`PerpendicularSectionError::OrientationReversing`] for a mirror, and
    /// any error of [`Self::new`] for the image data (notably
    /// [`PerpendicularSectionError::AxesNotPerpendicular`]).
    pub fn similarity_image(
        &self,
        center: Point3,
        small_image: Vec3,
        large_image: Vec3,
        normal_image: Vec3,
    ) -> Result<Self, PerpendicularSectionError> {
        let d = &self.data;
        let sources = [d.small_axis, d.large_axis, d.small_axis.cross(d.large_axis)];
        let images = [small_image, large_image, normal_image];
        let ratios: [f64; 3] = std::array::from_fn(|i| images[i].length() / sources[i].length());
        if !ratios.iter().all(|l| l.is_finite() && *l > 0.0) {
            return Err(PerpendicularSectionError::NotSimilarity);
        }
        let scale = ratios[0];
        if ratios
            .iter()
            .any(|l| (l - scale).abs() > 8.0 * f64::EPSILON * scale)
        {
            return Err(PerpendicularSectionError::NotSimilarity);
        }
        // Equal lengths and a positive determinant do not make a similarity:
        // a shear can keep every length and the handedness while tilting the
        // normal's image off the axes' normal, and the image data (built from
        // the axis images alone) would then drop the shear's displacement.
        // The normal's image must be orthogonal to both axis images, up to
        // the rounding of applying the linear part (a few units in the last
        // place of the products); the axes themselves are still held to the
        // exact orthogonality of `Self::new` below.
        for axis in [small_image, large_image] {
            let noise = NORMAL_IMAGE_ROUNDING * normal_image.length() * axis.length();
            if normal_image.dot(axis).abs() > noise {
                return Err(PerpendicularSectionError::NotSimilarity);
            }
        }
        if small_image.cross(large_image).dot(normal_image) <= 0.0 {
            return Err(PerpendicularSectionError::OrientationReversing);
        }
        Self::new(PerpendicularCylinderSectionData {
            center,
            small_axis: divided(small_image, ratios[0]),
            large_axis: divided(large_image, ratios[1]),
            small_radius: d.small_radius * scale,
            large_radius: d.large_radius * scale,
            side: d.side,
        })
    }

    /// The closest-approach gap `g` of the carrier, `g² = R² − r²` up to
    /// the construction's rounding: the loop's height along the small
    /// axis is `hypot(g, r cos t)`.
    fn gap(&self) -> f64 {
        match &self.section.carrier {
            Carrier::Quartic { gap, .. } => *gap,
            // `new` builds only quartic carriers.
            Carrier::Ellipse(_) => 0.0,
        }
    }

    /// An upper bound on the parameter speed `|C'(t)|` over the whole loop:
    /// the radial frame moves at `r` and the height `hypot(g, r cos t)` at
    /// most `r² / g`, so `|C'| ≤ hypot(r, r² / g)`. Arc length over a span
    /// is at most this times the span's width. Infinite when the gap is
    /// zero or the bound overflows.
    #[must_use]
    pub fn speed_bound(&self) -> f64 {
        let r = self.data.small_radius;
        let g = self.gap();
        if g > 0.0 {
            r.hypot(r * (r / g))
        } else {
            f64::INFINITY
        }
    }

    /// A lower bound on the loop's radius of curvature. With
    /// `h = hypot(g, x)`, `x = r cos t`, `|h''| ≤ 2 r² / g` and the speed
    /// is at least `r`, so the curvature is at most
    /// `(r + 2 r² / g) / r² = 1 / r + 2 / g`. Zero when the gap is zero.
    #[must_use]
    pub fn curvature_radius_bound(&self) -> f64 {
        let r = self.data.small_radius;
        let g = self.gap();
        if g > 0.0 {
            1.0 / (1.0 / r + 2.0 / g)
        } else {
            0.0
        }
    }

    /// The parameter of `point` read round the small cylinder: the angle
    /// of its offset from the centre in the carrier's radial frame, in
    /// `[0, 2π)`. Exact up to rounding for a point on the carrier; for any
    /// other point it is the angle of its projection onto the small
    /// cylinder, which callers must confirm by evaluating the carrier.
    #[must_use]
    pub fn angle_of(&self, point: Point3) -> f64 {
        let d = &self.data;
        let offset = point - d.center;
        let x = offset.dot(d.large_axis);
        let y = offset.dot(d.small_axis.cross(d.large_axis));
        y.atan2(x).rem_euclid(TAU)
    }
}

impl ParametricCurve for PerpendicularCylinderSectionCurve {
    fn evaluate(&self, t: f64) -> Point3 {
        self.section.evaluate(t)
    }

    fn tangent(&self, t: f64) -> Vec3 {
        self.section.tangent(t)
    }

    fn domain(&self) -> (f64, f64) {
        self.section.domain()
    }

    fn derivative_pair(&self, t: f64) -> Option<(Vec3, Vec3)> {
        self.section.derivative_pair(t)
    }
}

/// `v / ratio` component by component (exact when `ratio` is a power of two).
fn divided(v: Vec3, ratio: f64) -> Vec3 {
    Vec3::new(v.x() / ratio, v.y() / ratio, v.z() / ratio)
}

fn same_vec(a: Vec3, b: Vec3) -> bool {
    a.0.map(f64::to_bits) == b.0.map(f64::to_bits)
}

#[cfg(test)]
mod tests;
