//! Opt-in STEP compatibility mode for edges STEP has no exact entity for.
//!
//! The first such edge is the unequal-radius perpendicular cylinder section
//! ([`remus_math::analytic_intersection::PerpendicularCylinderSection`]), a
//! quartic space curve. The strict writer refuses it; this mode, which a
//! caller must request explicitly with a tolerance, a span budget and the
//! file's length unit, instead emits
//!
//! * a cubic `B_SPLINE_CURVE_WITH_KNOTS` that every generic reader can
//!   import, with a rigorous bound on its distance from the exact section
//!   over its whole trimmed interval ([`certify`]), whose entity name
//!   discloses that it is an approximation, its bound and the unit the
//!   bound is in ([`disclosure`]); and
//! * a versioned Remus record ([`record`]) from which a Remus reader can
//!   recover the exact section after rebuilding the canonical spline from
//!   the independently imported support cylinders and checking that the
//!   imported spline is that spline.
//!
//! Every failure is a [`Refusal`]: an invalid tolerance, budget or unit, a
//! pair the math crate does not qualify, a tolerance below what rounding
//! alone can guarantee, a spline the certificate cannot cover, or anything
//! outside the certificate's numerical scope (see [`certify`]). Nothing
//! falls back to an uncertified approximation.
//!
//! The writer reaches it through
//! [`write_step_bodies_compatible`](super::write_step_bodies_compatible)
//! (`writer/compat.rs`), the reader through its record index and verified
//! recovery (`reader/section_record.rs`). See
//! `docs/design/step-compatibility-mode.md`.

// The qualified sections carried by `Approximation` and `Recovered` are read
// only by the tests.
#![cfg_attr(not(test), allow(dead_code))]

pub mod carrier;
pub mod certify;
pub mod interval;
pub mod record;

#[cfg(test)]
mod tests;

use remus_math::analytic_intersection::PerpendicularCylinderSection;
use remus_math::surfaces::CylindricalSurface;

use carrier::Carrier;
use certify::{Certificate, CertifiedSpline, format_bound};

/// Which of the two sections of a perpendicular pair: the one displaced
/// along the smaller cylinder's stored axis, or against it (the math
/// crate's first and second section).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    Positive,
    Negative,
}

impl Side {
    pub const fn sign(self) -> f64 {
        match self {
            Self::Positive => 1.0,
            Self::Negative => -1.0,
        }
    }

    pub const fn other(self) -> Self {
        match self {
            Self::Positive => Self::Negative,
            Self::Negative => Self::Positive,
        }
    }
}

/// The length unit of the file the geometry is written in.
///
/// The supports, the tolerance, the spline and its certificate are all in this unit (a
/// caller that scales its solids to the file's unit scales the tolerance
/// with them); the disclosure names it and the record carries it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LengthUnit {
    scale_to_mm: f64,
}

impl LengthUnit {
    /// The millimetre, the unit the Remus writer declares.
    pub const MILLIMETRE: Self = Self { scale_to_mm: 1.0 };
    /// The inch, 25.4 mm.
    pub const INCH: Self = Self { scale_to_mm: 25.4 };

    /// A unit of `scale_to_mm` millimetres, which must be a positive normal
    /// double.
    ///
    /// # Errors
    ///
    /// [`Refusal::InvalidUnit`] for zero, negative, subnormal or non-finite
    /// scales.
    pub fn from_scale_to_mm(scale_to_mm: f64) -> Result<Self, Refusal> {
        if scale_to_mm.is_normal() && scale_to_mm > 0.0 {
            Ok(Self { scale_to_mm })
        } else {
            Err(Refusal::InvalidUnit)
        }
    }

    /// The unit's size in millimetres.
    #[must_use]
    pub const fn scale_to_mm(self) -> f64 {
        self.scale_to_mm
    }

    /// The conventional symbol of a unit whose scale is exactly one of the
    /// common ones.
    #[must_use]
    pub fn symbol(self) -> Option<&'static str> {
        const KNOWN: [(f64, &str); 6] = [
            (1.0, "mm"),
            (10.0, "cm"),
            (1000.0, "m"),
            (0.001, "um"),
            (25.4, "in"),
            (304.8, "ft"),
        ];
        KNOWN
            .iter()
            .find(|(scale, _)| scale.to_bits() == self.scale_to_mm.to_bits())
            .map(|&(_, symbol)| symbol)
    }

    /// How the disclosure names the unit: the symbol and, for anything but
    /// millimetres, its size in millimetres; or plainly "file length units"
    /// with their size.
    #[must_use]
    pub fn describe(self) -> String {
        match self.symbol() {
            Some("mm") => "mm".to_string(),
            Some(symbol) => format!("{symbol} (1 {symbol} = {} mm)", self.scale_to_mm),
            None => format!("file length units (1 unit = {} mm)", self.scale_to_mm),
        }
    }
}

/// An explicit request for compatibility output.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CompatibilityRequest {
    /// Largest permitted distance from the exact section, in the file's
    /// length unit.
    pub tolerance: f64,
    /// Largest permitted number of polynomial spans.
    pub max_spans: usize,
    /// The file's length unit, in which the supports and the tolerance are
    /// given.
    pub unit: LengthUnit,
}

/// Why compatibility output or a record's recovery was refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Refusal {
    /// The tolerance is not a finite positive number.
    InvalidTolerance,
    /// The span budget is zero or above [`certify::MAX_SPANS`].
    InvalidBudget,
    /// The length unit is not a positive normal number of millimetres.
    InvalidUnit,
    /// The trim is not finite, not increasing, longer than a period or
    /// outside `±4π`.
    InvalidTrim,
    /// No trim was given and the section has no upper domain.
    MissingTrim,
    /// The math crate does not qualify the pair as a perpendicular section,
    /// or an enclosure of its frame is not finite.
    Unqualified,
    /// Equal radii: the section is an exact ellipse STEP can carry.
    ExactConicAvailable,
    /// The rebuilt carrier does not describe the qualified section.
    CarrierDisagrees,
    /// Rounding alone takes more than half the tolerance, or the tolerance
    /// is subnormal.
    ToleranceBelowRoundingFloor,
    /// The tolerance needs more spans than the budget allows.
    BudgetExceeded,
    /// The certificate does not cover the tolerance.
    NotCertified,
    /// A record that is not a canonical, well-formed `v1` payload.
    MalformedRecord,
    /// The record was written in another length unit.
    UnitMismatch,
    /// The record's supports or senses are not the imported ones.
    SupportMismatch,
    /// The record's carrier is not what the imported supports rederive.
    RecordMismatch,
    /// The imported spline is not the canonical spline the imported
    /// supports and the record's trim and tolerance rebuild.
    SplineMismatch,
    /// The imported spline would equally match the other side.
    AmbiguousSide,
    /// The imported edge's vertices are not the spline's ends in the
    /// edge's orientation.
    EndpointMismatch,
    /// The record's bound is not the rebuilt certificate's.
    BoundMismatch,
}

/// A certified compatibility spline and the carrier it was built on.
#[derive(Debug, Clone)]
pub struct Approximation {
    pub spline: CertifiedSpline,
    pub carrier: Carrier,
    pub section: PerpendicularCylinderSection,
}

/// Certify a compatibility spline for one side of the perpendicular pair
/// `(run, branch)` over `trim` (the section's upper domain when `None`).
///
/// # Errors
///
/// Any [`Refusal`] of the request, the pair or the certificate.
pub fn approximate_section(
    run: &CylindricalSurface,
    branch: &CylindricalSurface,
    side: Side,
    trim: Option<(f64, f64)>,
    request: &CompatibilityRequest,
) -> Result<Approximation, Refusal> {
    if !(request.tolerance.is_finite() && request.tolerance > 0.0) {
        return Err(Refusal::InvalidTolerance);
    }
    LengthUnit::from_scale_to_mm(request.unit.scale_to_mm())?;
    let (carrier, section) = carrier::rederive(run, branch, side)?;
    let trim = trim
        .or_else(|| section.upper_domain())
        .ok_or(Refusal::MissingTrim)?;
    let spline = certify::approximate(&carrier, trim, request)?;
    Ok(Approximation {
        spline,
        carrier,
        section,
    })
}

/// How every disclosure begins, so a reader can tell a compatibility spline
/// whose record is missing.
pub const DISCLOSURE_PREFIX: &str = "Remus approximate perpendicular cylinder section";

/// The approximation disclosure carried in the spline entity's name: the
/// certified bound (rounded up) in the file's length unit.
pub fn disclosure(certificate: &Certificate, unit: LengthUnit) -> String {
    format!(
        "{DISCLOSURE_PREFIX}: cubic B-spline within {} {} of the exact curve, {} spans",
        format_bound(certificate.total),
        unit.describe(),
        certificate.spans
    )
}
