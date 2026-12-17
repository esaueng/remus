//! Opt-in STEP compatibility mode for edges STEP has no exact entity for.
//!
//! The first such edge is the unequal-radius perpendicular cylinder section
//! ([`remus_math::analytic_intersection::PerpendicularCylinderSection`]), a
//! quartic space curve. The strict writer refuses it; this mode, which a
//! caller must request explicitly with a tolerance and a span budget,
//! instead emits
//!
//! * a cubic `B_SPLINE_CURVE_WITH_KNOTS` that every generic reader can
//!   import, certified to lie within the tolerance of the exact section
//!   over its whole trimmed interval ([`certify`]), whose entity name
//!   discloses that it is an approximation and its certified bound
//!   ([`disclosure`]); and
//! * a versioned Remus record ([`record`]) from which a Remus reader can
//!   recover the exact section after rederiving and verifying it from the
//!   independently imported support cylinders.
//!
//! Every failure is a [`Refusal`]: an invalid tolerance or budget, a pair
//! the math crate does not qualify, a tolerance below what rounding alone
//! can guarantee, or a spline the certificate cannot cover. Nothing falls
//! back to an uncertified approximation.
//!
//! This module is not yet wired into the writer or reader; the live
//! `EdgeCurve` for these sections and the strict writer's refusal land
//! separately, and the integration follows both. See
//! `docs/design/step-compatibility-mode.md`.

// Integration into the writer and reader is deferred until the live edge
// curve lands; until then only the tests reach this module.
#![cfg_attr(not(test), allow(dead_code))]

pub mod carrier;
pub mod certify;
pub mod record;

#[cfg(test)]
mod tests;

use remus_math::analytic_intersection::PerpendicularCylinderSection;
use remus_math::surfaces::CylindricalSurface;

use carrier::Carrier;
use certify::{Certificate, CertifiedSpline, format_real};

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
}

/// An explicit request for compatibility output.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CompatibilityRequest {
    /// Largest permitted distance from the exact section, in model units.
    pub tolerance: f64,
    /// Largest permitted number of polynomial spans.
    pub max_spans: usize,
}

/// Why compatibility output or a record's recovery was refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Refusal {
    /// The tolerance is not a finite positive number.
    InvalidTolerance,
    /// The span budget is zero or above [`certify::MAX_SPANS`].
    InvalidBudget,
    /// The trim is not finite, not increasing, or longer than a period.
    InvalidTrim,
    /// No trim was given and the section has no upper domain.
    MissingTrim,
    /// The math crate does not qualify the pair as a perpendicular section.
    Unqualified,
    /// Equal radii: the section is an exact ellipse STEP can carry.
    ExactConicAvailable,
    /// The rebuilt carrier does not reproduce the qualified section.
    CarrierDisagrees,
    /// Rounding alone takes more than half the tolerance.
    ToleranceBelowRoundingFloor,
    /// The tolerance needs more spans than the budget allows.
    BudgetExceeded,
    /// The certificate does not cover the tolerance.
    NotCertified,
    /// A record that is not a canonical `v1` payload.
    MalformedRecord,
    /// The record was written in another length unit.
    UnitMismatch,
    /// The record's supports or senses are not the imported ones.
    SupportMismatch,
    /// The record's carrier is not what the imported supports rederive.
    RecordMismatch,
    /// The imported spline is not the one the record describes, or lies
    /// outside the record's tolerance.
    SplineMismatch,
    /// The record claims a smaller bound than the recomputed one.
    BoundUnderstated,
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

/// The approximation disclosure carried in the spline entity's name.
pub fn disclosure(certificate: &Certificate) -> String {
    format!(
        "Remus approximate perpendicular cylinder section: cubic B-spline within {} mm of the exact curve, {} spans",
        format_real(certificate.total),
        certificate.spans
    )
}
