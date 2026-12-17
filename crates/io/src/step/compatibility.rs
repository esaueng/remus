//! Opt-in STEP compatibility export for edges STEP has no exact entity for.
//!
//! The strict writers ([`write_step`](super::write_step) and every other
//! default entry point) refuse a body holding an
//! `EdgeCurve::PerpendicularCylinderSection`, naming the edge, before any
//! output. [`write_step_bodies_compatible`](super::write_step_bodies_compatible)
//! is the explicit alternative: given a tolerance, a span budget and the
//! file's length unit, it writes each such edge as a cubic
//! `B_SPLINE_CURVE_WITH_KNOTS` certified to lie within the tolerance of the
//! exact section over the edge's whole trim, discloses that in the curve's
//! name, and attaches a versioned Remus record to the edge. A Remus reader
//! recovers the exact edge from that record only after rebuilding the
//! canonical spline from the independently imported support cylinders and
//! matching it, the senses, the unit and the vertices; anything else keeps
//! the disclosed spline and reports why
//! ([`StepImportDiagnostic::PerpendicularSectionKeptApproximate`](super::StepImportDiagnostic::PerpendicularSectionKeptApproximate)).
//!
//! See `docs/design/step-compatibility-mode.md`.

use crate::IoError;

pub use super::compat::certify::MAX_SPANS;
pub use super::compat::{LengthUnit, Refusal};

/// The span budget [`StepCompatibilityOptions::millimetres`] uses.
pub const DEFAULT_MAX_SPANS: usize = 1024;

/// An explicit request for compatibility output.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StepCompatibilityOptions {
    /// Largest permitted distance of a written spline from its exact
    /// section, in `length_unit`. A positive normal number; it is never
    /// relaxed: an edge that cannot be certified within it is refused.
    pub tolerance: f64,
    /// Largest permitted number of polynomial spans per edge, at most
    /// [`MAX_SPANS`].
    pub max_spans: usize,
    /// The length unit the caller expects the file to be written in. The
    /// writer declares millimetres, so anything else is refused rather than
    /// reinterpreted.
    pub length_unit: LengthUnit,
}

impl StepCompatibilityOptions {
    /// A request in millimetres with [`DEFAULT_MAX_SPANS`].
    #[must_use]
    pub const fn millimetres(tolerance: f64) -> Self {
        Self {
            tolerance,
            max_spans: DEFAULT_MAX_SPANS,
            length_unit: LengthUnit::MILLIMETRE,
        }
    }
}

/// Why one perpendicular cylinder section edge could not be written in
/// compatibility mode.
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
#[non_exhaustive]
pub enum SectionRefusal {
    /// The edge is not used exactly twice by the exported faces.
    #[error("the edge has {count} uses in the exported faces, not two")]
    Uses {
        /// Uses found.
        count: usize,
    },
    /// Both uses lie on one face.
    #[error("both uses of the edge lie on one face")]
    SameFace,
    /// Both uses run the same way, so the faces do not close a manifold
    /// shell along the edge.
    #[error("both uses of the edge run the same way")]
    SameSense,
    /// A face using the edge is not a cylinder.
    #[error("a face using the edge is not a cylinder")]
    NotOnCylinders,
    /// The edge's carrier is not one of the quartic sections of its two
    /// faces' stored cylinders, in their stored orientation or traced the
    /// other way.
    #[error("the edge's carrier is not a section of its faces' stored cylinders")]
    NotSupportSection,
    /// The edge has no exportable parameter range.
    #[error("the edge has no exportable parameter range")]
    Trim,
    /// The certificate refused the request.
    #[error("the certificate refused the section: {0:?}")]
    Certificate(Refusal),
    /// The certified spline's end is farther from the edge's vertex than
    /// the vertex's tolerance.
    #[error("the spline ends {distance} from a vertex of tolerance {tolerance}")]
    VertexOff {
        /// Distance, in the file's length unit.
        distance: f64,
        /// The vertex's tolerance.
        tolerance: f64,
    },
    /// Two section edges end on one vertex at different spline ends.
    #[error("two section edges end on one vertex at different points")]
    VertexConflict,
}

/// Why a compatibility export was refused. Nothing is written on refusal.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum StepCompatibilityError {
    /// The ordinary export failed.
    #[error(transparent)]
    Io(#[from] IoError),
    /// The tolerance or the span budget is not acceptable.
    #[error("invalid STEP compatibility request: {0:?}")]
    InvalidRequest(Refusal),
    /// The requested length unit is not the unit the writer declares.
    #[error(
        "STEP compatibility export in a unit of {requested_scale_to_mm} mm, but the writer declares {file_scale_to_mm} mm"
    )]
    UnitMismatch {
        /// The requested unit's size in millimetres.
        requested_scale_to_mm: f64,
        /// The declared file unit's size in millimetres.
        file_scale_to_mm: f64,
    },
    /// A perpendicular cylinder section edge could not be written.
    #[error("perpendicular cylinder section edge {edge}: {reason}")]
    Section {
        /// The edge's arena index.
        edge: usize,
        /// Why.
        reason: SectionRefusal,
    },
}

/// Why a Remus reader kept a compatibility spline instead of recovering the
/// exact perpendicular section from its record. The spline is kept as
/// written, with its disclosure; nothing exact is built.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
#[non_exhaustive]
pub enum SectionRecoveryFailure {
    /// A spline that discloses itself as a Remus compatibility spline but
    /// carries no record the file assigns it unambiguously (stripped,
    /// duplicated, or assigned through a broken chain).
    #[error("the compatibility spline carries no unambiguous record")]
    MissingRecord,
    /// The record did not verify against the imported edge.
    #[error("the record did not verify: {0:?}")]
    Record(Refusal),
    /// The edge, its spline, its vertices or a support cylinder is not in
    /// the exact form the Remus writer writes, so it cannot be compared.
    #[error("the edge is not in the form a compatibility record describes")]
    Unreadable,
    /// The edge is not used exactly twice, on two distinct faces.
    #[error("the edge has {count} uses on distinct faces, not two")]
    Uses {
        /// Uses found.
        count: usize,
    },
    /// A face using the edge is not on a `CYLINDRICAL_SURFACE`.
    #[error("a face using the edge is not on a cylinder")]
    NotOnCylinders,
    /// The verified section could not be rebuilt from the faces' supports
    /// in millimetres, or its ends miss the imported vertices.
    #[error("the verified section could not be rebuilt on the imported supports")]
    Rebuild,
}
