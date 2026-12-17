// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Edge — a curve bounded by two vertices.

use remus_math::analytic_intersection::PerpendicularCylinderSectionCurve;
use remus_math::context::DEFAULT_MAX_ENTITY_TOLERANCE;
use remus_math::curves::{Circle3D, Ellipse3D, Hyperbola3D, Parabola3D};
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::tolerance::Tolerance;
use remus_math::traits::ParametricCurve;
use remus_math::vec::{Point3, Vec3};

use crate::TopologyError;
use crate::arena;
use crate::vertex::VertexId;

/// Typed handle for an [`Edge`] stored in an [`Arena`](crate::Arena).
pub type EdgeId = arena::Id<Edge>;

/// Failure to obtain an authoritative parameter range for an edge.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum EdgeDomainError {
    /// A non-Line edge has no stored trim interval.
    #[error("{curve_type} edge has no authoritative parameter range")]
    Missing {
        /// Stable edge-curve type tag.
        curve_type: &'static str,
    },
    /// A stored interval violates the edge-domain invariant.
    #[error("{curve_type} edge has invalid parameter range [{start}, {end}]")]
    Invalid {
        /// Stable edge-curve type tag.
        curve_type: &'static str,
        /// Stored range start.
        start: f64,
        /// Stored range end.
        end: f64,
    },
}

impl remus_math::diagnostic::ToDiagnostic for EdgeDomainError {
    fn diagnostic(&self) -> remus_math::diagnostic::Diagnostic {
        use remus_math::diagnostic::{Diagnostic, FailureCategory};

        let message = self.to_string();
        match self {
            Self::Missing { curve_type } => Diagnostic::new(
                FailureCategory::InvalidTopology,
                "edge_domain_missing",
                message,
            )
            .with_detail("curveType", *curve_type),
            Self::Invalid {
                curve_type,
                start,
                end,
            } => {
                let diagnostic = Diagnostic::new(
                    FailureCategory::InvalidTopology,
                    "edge_domain_invalid",
                    message,
                )
                .with_detail("curveType", *curve_type);
                if start.is_finite() && end.is_finite() {
                    diagnostic
                        .with_detail("start", *start)
                        .with_detail("end", *end)
                } else {
                    diagnostic
                }
            }
        }
    }
}

/// The geometric curve associated with an edge.
#[derive(Debug, Clone)]
pub enum EdgeCurve {
    /// A straight line segment (geometry is fully determined by the vertices).
    Line,
    /// A NURBS curve defining the edge geometry.
    NurbsCurve(NurbsCurve),
    /// A circular arc (or full circle when the edge is closed).
    Circle(Circle3D),
    /// An elliptical arc (or full ellipse when the edge is closed).
    Ellipse(Ellipse3D),
    /// A hyperbolic arc.
    ///
    /// A hyperbola branch is unbounded and never closes, so the edge's
    /// vertices always trim it: the parameter range comes from projecting
    /// both vertices onto the curve (see
    /// [`EdgeCurve::domain_with_endpoints`]).
    Hyperbola(Hyperbola3D),
    /// A parabolic arc.
    ///
    /// A parabola is unbounded and never closes, so the edge's vertices
    /// always trim it (see [`EdgeCurve::domain_with_endpoints`]).
    Parabola(Parabola3D),
    /// A closed loop where two cylinders of unequal radii with exactly
    /// perpendicular, crossing axes meet (a pipe tee's seam).
    ///
    /// The carrier is exact (a quartic, not a conic or a fit) and periodic
    /// on `[0, 2π)`; its parameter is the angle round the smaller cylinder
    /// (see [`PerpendicularCylinderSectionCurve`]). Equal-radius pairs give
    /// [`EdgeCurve::Ellipse`] carriers instead. Every stored trim is
    /// required, as for the other periodic carriers: a closed edge spans one
    /// period, an open arc at most one.
    ///
    /// Boxed: the carrier is several times larger than the other variants.
    PerpendicularCylinderSection(Box<PerpendicularCylinderSectionCurve>),
}

impl EdgeCurve {
    /// Evaluate the curve at parameter `t`.
    ///
    /// `Line` has no stored geometry, so it linearly interpolates between
    /// `start` and `end` with `t` in `[0, 1]`. Circle, Ellipse, and NURBS
    /// dispatch to their [`ParametricCurve`] implementations.
    #[must_use]
    pub fn evaluate_with_endpoints(&self, t: f64, start: Point3, end: Point3) -> Point3 {
        match self {
            Self::Line => start + (end - start) * t,
            Self::Circle(c) => ParametricCurve::evaluate(c, t),
            Self::Ellipse(e) => ParametricCurve::evaluate(e, t),
            Self::Hyperbola(h) => h.evaluate(t),
            Self::Parabola(p) => p.evaluate(t),
            Self::NurbsCurve(n) => ParametricCurve::evaluate(n, t),
            Self::PerpendicularCylinderSection(s) => ParametricCurve::evaluate(s.as_ref(), t),
        }
    }

    /// Tangent vector at parameter `t`.
    ///
    /// For `Line`, returns the normalized `start → end` direction. For curves
    /// with stored geometry, dispatches to [`ParametricCurve::tangent`].
    #[must_use]
    pub fn tangent_with_endpoints(&self, t: f64, start: Point3, end: Point3) -> Vec3 {
        match self {
            Self::Line => {
                let dir = end - start;
                dir.normalize().unwrap_or(Vec3::new(1.0, 0.0, 0.0))
            }
            Self::Circle(c) => ParametricCurve::tangent(c, t),
            Self::Ellipse(e) => ParametricCurve::tangent(e, t),
            Self::Hyperbola(h) => h.tangent(t),
            Self::Parabola(p) => p.tangent(t),
            Self::NurbsCurve(n) => ParametricCurve::tangent(n, t),
            Self::PerpendicularCylinderSection(s) => ParametricCurve::tangent(s.as_ref(), t),
        }
    }

    /// Reconstructs a parameter domain from endpoint geometry.
    ///
    /// `Line` uses `[0, 1]`. Closed Circle and Ellipse edges (`start ≈ end`)
    /// use the full `[0, 2π]` domain. Open arcs project both endpoints onto
    /// the curve and return the CCW angular range `[a₀, a₁]` with `a₁ > a₀`,
    /// so sampling the domain traces exactly the trimmed arc rather than the
    /// full curve. NURBS edges whose endpoints sit at the curve's natural
    /// ends (either orientation), or whose endpoint projections fail to
    /// validate as a forward interior sub-span, use the full knot span; a
    /// validated open sub-span returns the projected `[t₀, t₁]` so the edge
    /// samples only its own piece of a shared curve.
    #[must_use]
    pub fn reconstruct_domain_from_endpoints(&self, start: Point3, end: Point3) -> (f64, f64) {
        const TAU: f64 = std::f64::consts::TAU;
        // Below this chord the endpoints are considered coincident and the
        // edge is treated as a closed (full) curve.
        const CLOSED_EPS: f64 = 1e-9;
        // NURBS whole-edge match band: split vertices on marched/fit curves sit
        // up to the fit error (~1e-6) off the exact curve, well above vertex
        // tolerance.
        const END_EPS: f64 = 1e-6;
        // NURBS sub-span on-curve band (the weld scale).
        const WELD_EPS: f64 = 1e-5;
        match self {
            Self::Line => (0.0, 1.0),
            Self::Circle(c) => {
                if (start - end).length() < CLOSED_EPS {
                    ParametricCurve::domain(c)
                } else {
                    let a0 = c.project(start);
                    let delta = (c.project(end) - a0).rem_euclid(TAU);
                    let delta = if delta < 1e-12 { TAU } else { delta };
                    (a0, a0 + delta)
                }
            }
            Self::Ellipse(e) => {
                if (start - end).length() < CLOSED_EPS {
                    ParametricCurve::domain(e)
                } else {
                    let a0 = e.project(start);
                    let delta = (e.project(end) - a0).rem_euclid(TAU);
                    let delta = if delta < 1e-12 { TAU } else { delta };
                    (a0, a0 + delta)
                }
            }
            // The same convention as the conics: the angle round the small
            // cylinder is exact for points on the loop, read forward.
            Self::PerpendicularCylinderSection(s) => {
                if (start - end).length() < CLOSED_EPS {
                    ParametricCurve::domain(s.as_ref())
                } else {
                    let a0 = s.angle_of(start);
                    let delta = (s.angle_of(end) - a0).rem_euclid(TAU);
                    let delta = if delta < 1e-12 { TAU } else { delta };
                    (a0, a0 + delta)
                }
            }
            // Hyperbola and parabola branches are unbounded and never
            // closed, so there is no "full curve" fallback to take: the
            // vertices are the only thing that bounds the edge. Both
            // parameterizations have an exact closed-form inverse
            // (`t = asinh(v/b)` and `t = (P − vertex)·u` respectively), so
            // the projection is tolerance-free and needs no on-curve test.
            // A reversed span (`t₀ > t₁`) is returned as-is — it traces
            // start → end, matching the NURBS open-curve convention below.
            Self::Hyperbola(h) => (h.project(start), h.project(end)),
            Self::Parabola(p) => (p.project(start), p.project(end)),
            Self::NurbsCurve(n) => {
                let (d0, d1) = ParametricCurve::domain(n);
                if (start - end).length() < CLOSED_EPS {
                    return (d0, d1);
                }
                let p0 = ParametricCurve::evaluate(n, d0);
                let p1 = ParametricCurve::evaluate(n, d1);
                if ((p0 - start).length() < END_EPS && (p1 - end).length() < END_EPS)
                    || ((p0 - end).length() < END_EPS && (p1 - start).length() < END_EPS)
                {
                    return (d0, d1);
                }
                let proj = |p| remus_math::nurbs::projection::project_point_to_curve(n, p, 1e-9);
                if let (Ok(pa), Ok(pb)) = (proj(start), proj(end)) {
                    // Accept a non-degenerate on-curve span. A reversed pair
                    // (`t₀ > t₁`, interpolation still traces start→end) is
                    // trusted only on a clearly OPEN curve: on a (nearly)
                    // closed curve a reversed projection pair is usually a
                    // seam-crossing forward sub-arc, and interpolating
                    // backward would trace the complement arc. Degenerate
                    // spans and off-curve endpoints keep the historical
                    // full-domain behaviour.
                    let dt = pb.parameter - pa.parameter;
                    let curve_open = (p0 - p1).length() >= WELD_EPS;
                    if pa.distance < WELD_EPS
                        && pb.distance < WELD_EPS
                        && dt.abs() > 1e-6 * (d1 - d0)
                        && (dt > 0.0 || curve_open)
                    {
                        return (pa.parameter, pb.parameter);
                    }
                }
                (d0, d1)
            }
        }
    }

    /// Parameter domain reconstructed from endpoint geometry.
    ///
    /// This compatibility accessor is retained for raw construction and
    /// controlled import/healing adapters. Stored topology readers use
    /// [`Edge::strict_domain`] instead so a missing trim cannot silently
    /// select a different arc.
    #[must_use]
    pub fn domain_with_endpoints(&self, start: Point3, end: Point3) -> (f64, f64) {
        self.reconstruct_domain_from_endpoints(start, end)
    }

    /// Type tag string for debugging and serialization.
    #[must_use]
    pub const fn type_tag(&self) -> &'static str {
        match self {
            Self::Line => "line",
            Self::Circle(_) => "circle",
            Self::Ellipse(_) => "ellipse",
            Self::Hyperbola(_) => "hyperbola",
            Self::Parabola(_) => "parabola",
            Self::NurbsCurve(_) => "nurbs_curve",
            Self::PerpendicularCylinderSection(_) => "perpendicular_cylinder_section",
        }
    }
}

/// A topological edge: a curve bounded by a start and end vertex.
///
/// An edge where `start == end` is a closed (degenerate) edge such as
/// a full circle.
#[derive(Debug, Clone)]
pub struct Edge {
    /// The vertex at the start of the edge.
    start: VertexId,
    /// The vertex at the end of the edge.
    end: VertexId,
    /// The geometric curve of the edge.
    curve: EdgeCurve,
    /// Optional edge-specific tolerance. When `None`, the edge inherits the
    /// tolerance from its bounding vertices.
    tolerance: Option<f64>,
    /// Explicit trim interval `(t0, t1)` on the curve's parameterization
    /// (RFC 0002, Stage 3). When present, this — not endpoint projection —
    /// is the edge's parameter domain. A reversed span (`t0 > t1`) traces
    /// start → end, matching the open-curve projection convention.
    trim: Option<(f64, f64)>,
}

impl Edge {
    /// Creates a new edge between two vertices with the given curve.
    ///
    /// The edge tolerance defaults to `None`, meaning the edge inherits
    /// tolerance from its bounding vertices.
    #[must_use]
    pub const fn new(start: VertexId, end: VertexId, curve: EdgeCurve) -> Self {
        Self {
            start,
            end,
            curve,
            tolerance: None,
            trim: None,
        }
    }

    /// Creates a new edge with an explicit tolerance.
    ///
    /// Pass `None` to inherit the vertex tolerance, or `Some(tol)` to set
    /// an edge-specific tolerance.
    #[must_use]
    pub const fn with_tolerance(
        start: VertexId,
        end: VertexId,
        curve: EdgeCurve,
        tol: Option<f64>,
    ) -> Self {
        Self {
            start,
            end,
            curve,
            tolerance: tol,
            trim: None,
        }
    }

    /// Returns the start vertex of this edge.
    #[must_use]
    pub const fn start(&self) -> VertexId {
        self.start
    }

    /// Returns the end vertex of this edge.
    #[must_use]
    pub const fn end(&self) -> VertexId {
        self.end
    }

    /// Returns a reference to the curve geometry of this edge.
    #[must_use]
    pub const fn curve(&self) -> &EdgeCurve {
        &self.curve
    }

    /// Returns `true` if the edge is closed (start equals end).
    #[must_use]
    pub fn is_closed(&self) -> bool {
        self.start == self.end
    }

    /// Sets the start vertex of this edge.
    pub fn set_start(&mut self, start: VertexId) {
        self.start = start;
    }

    /// Sets the end vertex of this edge.
    pub fn set_end(&mut self, end: VertexId) {
        self.end = end;
    }

    /// Sets the curve geometry of this edge.
    ///
    /// Clears any stored trim interval: a trim is meaningful only on the
    /// parameterization it was recorded against.
    pub fn set_curve(&mut self, curve: EdgeCurve) {
        self.curve = curve;
        self.trim = None;
    }

    /// The explicit trim interval on the curve's parameterization, when one
    /// is stored.
    #[must_use]
    pub const fn trim(&self) -> Option<(f64, f64)> {
        self.trim
    }

    /// Stores (or clears) the explicit trim interval.
    ///
    /// Callers that know the exact sub-span of a shared or split curve —
    /// e.g. the boolean pave filler, which has the pave parameters in hand —
    /// record it here so the domain never has to be reconstructed by
    /// endpoint projection. Non-finite bounds are ignored (`None` stored).
    pub fn set_trim(&mut self, trim: Option<(f64, f64)>) {
        self.trim = trim.filter(|(t0, t1)| t0.is_finite() && t1.is_finite());
    }

    /// The edge's parameter domain: the stored trim when present, otherwise
    /// reconstructed from the endpoints via
    /// [`EdgeCurve::reconstruct_domain_from_endpoints`].
    ///
    /// This is the preferred domain accessor (RFC 0002, Stage 3): explicit
    /// trims are exact where projection-based reconstruction depends on
    /// tolerance bands and can mistake a sub-span edge for a whole-curve
    /// edge when split vertices sit off the fitted curve.
    #[must_use]
    pub fn domain_with_endpoints(&self, start: Point3, end: Point3) -> (f64, f64) {
        self.trim
            .unwrap_or_else(|| self.curve.reconstruct_domain_from_endpoints(start, end))
    }

    /// Returns the edge's authoritative parameter range.
    ///
    /// Lines are intrinsically endpoint-local on `[0, 1]`. Every other curve
    /// requires a finite stored trim; `None` means the topology has not yet
    /// established parameter authority and callers must refuse or enter an
    /// explicitly named reconstruction adapter.
    ///
    /// # Errors
    ///
    /// Returns [`EdgeDomainError::Missing`] when a non-Line edge lacks a trim,
    /// or [`EdgeDomainError::Invalid`] when stored authority violates the
    /// edge-domain invariant.
    pub fn strict_domain(&self) -> Result<(f64, f64), EdgeDomainError> {
        if matches!(self.curve, EdgeCurve::Line) {
            return if let Some((start, end)) = self.trim {
                if start.partial_cmp(&0.0) == Some(std::cmp::Ordering::Equal)
                    && end.partial_cmp(&1.0) == Some(std::cmp::Ordering::Equal)
                {
                    Ok((0.0, 1.0))
                } else {
                    Err(EdgeDomainError::Invalid {
                        curve_type: self.curve.type_tag(),
                        start,
                        end,
                    })
                }
            } else {
                Ok((0.0, 1.0))
            };
        }

        let (start, end) = self.trim.ok_or_else(|| EdgeDomainError::Missing {
            curve_type: self.curve.type_tag(),
        })?;
        let invalid_common = !start.is_finite()
            || !end.is_finite()
            || start.partial_cmp(&end) == Some(std::cmp::Ordering::Equal);
        let invalid_for_curve = match &self.curve {
            EdgeCurve::Line => true,
            EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::PerpendicularCylinderSection(_) => !periodic_curve_domain_is_valid(
                &self.curve,
                start,
                end,
                self.is_closed(),
                self.tolerance.unwrap_or(Tolerance::new().linear),
            ),
            EdgeCurve::NurbsCurve(curve) => {
                let (domain_start, domain_end) = curve.domain();
                start < domain_start || start > domain_end || end < domain_start || end > domain_end
            }
            EdgeCurve::Hyperbola(curve) => {
                [curve.evaluate(start), curve.evaluate(end)]
                    .iter()
                    .any(|point| point.0.iter().any(|value| !value.is_finite()))
                    || [curve.tangent(start), curve.tangent(end)]
                        .iter()
                        .any(|tangent| tangent.0.iter().any(|value| !value.is_finite()))
            }
            EdgeCurve::Parabola(curve) => {
                [curve.evaluate(start), curve.evaluate(end)]
                    .iter()
                    .any(|point| point.0.iter().any(|value| !value.is_finite()))
                    || [curve.tangent(start), curve.tangent(end)]
                        .iter()
                        .any(|tangent| tangent.0.iter().any(|value| !value.is_finite()))
            }
        };
        if invalid_common || invalid_for_curve {
            return Err(EdgeDomainError::Invalid {
                curve_type: self.curve.type_tag(),
                start,
                end,
            });
        }
        Ok((start, end))
    }

    /// Returns the edge-specific tolerance, or `None` if the edge inherits
    /// tolerance from its bounding vertices.
    #[must_use]
    pub const fn tolerance(&self) -> Option<f64> {
        self.tolerance
    }

    /// Sets the edge-specific tolerance (RFC 0004, Stage 1).
    ///
    /// Pass `None` to revert to inheriting the vertex tolerance; `None` is
    /// always accepted. A stored value is a claim, and this setter guards
    /// only its sanity: it must be finite and non-negative.
    ///
    /// The deeper rule — that a declared value must be no smaller than the
    /// measured 3D↔p-curve deviation it claims to cover — needs the p-curve
    /// registry and the bounding vertices' balls, neither of which a bare
    /// [`Edge`] can see, so it lives in
    /// [`crate::validation::validate_edge_tube`] instead of here. Callers
    /// raising a tolerance should record it in the journal as an
    /// [`EntityEvent::Modified`](crate::journal::EntityEvent::Modified).
    ///
    /// # Errors
    ///
    /// Returns [`TopologyError::InvalidToleranceValue`] when `tol` is
    /// `Some` with a non-finite or negative value; the previous value is
    /// left unchanged.
    pub fn set_tolerance(&mut self, tol: Option<f64>) -> Result<(), TopologyError> {
        if let Some(value) = tol
            && (!value.is_finite() || value.is_sign_negative())
        {
            return Err(TopologyError::InvalidToleranceValue {
                entity: "edge",
                value,
            });
        }
        self.tolerance = tol;
        Ok(())
    }

    /// Returns the effective tolerance for this edge.
    ///
    /// If the edge has its own tolerance, that value is returned. Otherwise
    /// the provided `vertex_tol` (typically the maximum of the two bounding
    /// vertex tolerances) is used as a fallback.
    #[must_use]
    pub fn effective_tolerance(&self, vertex_tol: f64) -> f64 {
        self.tolerance.unwrap_or(vertex_tol)
    }
}

fn periodic_domain_is_valid(
    start: f64,
    end: f64,
    closed: bool,
    tolerance: f64,
    evaluate: impl Fn(f64) -> Point3,
) -> bool {
    let span = (end - start).abs();
    let roundoff_allowance = 4.0 * f64::EPSILON * std::f64::consts::TAU;
    if !closed {
        return span <= std::f64::consts::TAU;
    }
    // Anchored full turns can subtract to one ULP above TAU. Accept that
    // roundoff only when the numeric curve still closes within tolerance.
    if !tolerance.is_finite()
        || tolerance.is_sign_negative()
        || (span - std::f64::consts::TAU).abs() > roundoff_allowance
    {
        return false;
    }

    let closure = (evaluate(start) - evaluate(end)).length();
    closure.is_finite() && closure <= tolerance
}

pub(crate) fn periodic_curve_domain_is_valid(
    curve: &EdgeCurve,
    start: f64,
    end: f64,
    closed: bool,
    tolerance: f64,
) -> bool {
    match curve {
        EdgeCurve::Circle(circle) => {
            periodic_curve_is_finite(
                circle.center(),
                circle.u_axis(),
                circle.v_axis(),
                circle.radius(),
                circle.radius(),
            ) && periodic_domain_is_valid(start, end, closed, tolerance, |parameter| {
                circle.evaluate(parameter)
            })
        }
        EdgeCurve::Ellipse(ellipse) => {
            periodic_curve_is_finite(
                ellipse.center(),
                ellipse.u_axis(),
                ellipse.v_axis(),
                ellipse.semi_major(),
                ellipse.semi_minor(),
            ) && periodic_domain_is_valid(start, end, closed, tolerance, |parameter| {
                ellipse.evaluate(parameter)
            })
        }
        EdgeCurve::PerpendicularCylinderSection(section) => {
            section_domain_is_valid(section, start, end, closed, tolerance)
        }
        EdgeCurve::Line
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_)
        | EdgeCurve::NurbsCurve(_) => false,
    }
}

fn section_domain_is_valid(
    section: &PerpendicularCylinderSectionCurve,
    start: f64,
    end: f64,
    closed: bool,
    tolerance: f64,
) -> bool {
    section.coordinate_bound().is_some()
        && periodic_domain_is_valid(start, end, closed, tolerance, |parameter| {
            section.evaluate(parameter)
        })
}

/// What keeps a perpendicular cylinder section edge's stored trim from
/// being its parameter authority, if anything.
///
/// The trim must be stored, finite and nonempty, and
/// [`Edge::strict_domain`] must accept it for an edge of this carrier (an
/// open arc spans at most one period, either way round; a closed loop
/// exactly one, closing within the edge's tolerance).
///
/// This is `strict_domain`'s verdict on a section edge, without building
/// one. It reads only the carrier and the trim, never the vertices: see
/// [`section_endpoint_defect`] for the trim's ends.
#[must_use]
pub fn section_trim_defect(
    curve: &PerpendicularCylinderSectionCurve,
    trim: Option<(f64, f64)>,
    closed: bool,
    tolerance: Option<f64>,
) -> Option<&'static str> {
    let Some((start, end)) = trim else {
        return Some("a perpendicular cylinder section edge needs an explicit trim");
    };
    if !(start.is_finite() && end.is_finite()) {
        return Some("a perpendicular cylinder section edge has a non-finite trim");
    }
    if start.partial_cmp(&end) == Some(std::cmp::Ordering::Equal) {
        return Some("a perpendicular cylinder section edge has an empty trim");
    }
    let tolerance = tolerance.unwrap_or(Tolerance::new().linear);
    (!section_domain_is_valid(curve, start, end, closed, tolerance))
        .then_some("a perpendicular cylinder section edge trim is no authority on its loop")
}

/// What keeps a perpendicular cylinder section edge's trim from running
/// between its actual vertices, if anything.
///
/// Each vertex is given as its point and tolerance (`(point, tolerance)`),
/// with the edge's own tolerance if it has one. This is the arena reader's
/// certificate, shared so that every path admitting or emitting a live
/// section edge applies the same one:
///
/// * the vertex tolerances, and the edge's when it has one, are finite,
///   non-negative and at most [`DEFAULT_MAX_ENTITY_TOLERANCE`] (the bound
///   every arena entity is held to);
/// * the effective tolerance is the edge's, else the larger vertex
///   tolerance;
/// * the trim's start evaluates to the start vertex and its end to the end
///   vertex, each within the effective tolerance; and
/// * the carrier evaluates finitely, with a finite tangent, at the trim's
///   midpoint.
///
/// So a trim shifted along the carrier, reversed on an open arc, read on
/// the other side's carrier or run between other vertices is refused, while
/// a trim either way round between its own vertices is accepted. Callers
/// check [`section_trim_defect`] first; this assumes a finite trim.
#[must_use]
pub fn section_endpoint_defect(
    curve: &PerpendicularCylinderSectionCurve,
    trim: (f64, f64),
    start: (Point3, f64),
    end: (Point3, f64),
    tolerance: Option<f64>,
) -> Option<String> {
    let bounded = |value: f64| {
        value.is_finite() && !value.is_sign_negative() && value <= DEFAULT_MAX_ENTITY_TOLERANCE
    };
    for (label, value) in [
        ("start vertex", Some(start.1)),
        ("end vertex", Some(end.1)),
        ("own", tolerance),
    ] {
        if let Some(value) = value
            && !bounded(value)
        {
            return Some(format!(
                "a perpendicular cylinder section edge's {label} tolerance {value} is not \
                 finite, non-negative and at most {DEFAULT_MAX_ENTITY_TOLERANCE}"
            ));
        }
    }
    let effective = tolerance.unwrap_or_else(|| start.1.max(end.1));
    for (label, parameter, (point, _)) in [("start", trim.0, start), ("end", trim.1, end)] {
        // A nonzero offset can have a squared norm that rounds to zero.
        let delta = curve.evaluate(parameter) - point;
        let residual = delta.x().hypot(delta.y()).hypot(delta.z());
        // Anything but `Less` or `Equal` refuses, a NaN residual (a
        // non-finite vertex point) included.
        if !matches!(
            residual.partial_cmp(&effective),
            Some(std::cmp::Ordering::Less | std::cmp::Ordering::Equal)
        ) {
            return Some(format!(
                "a perpendicular cylinder section edge's trim {label} lies {residual} from its \
                 {label} vertex, beyond the effective tolerance {effective}"
            ));
        }
    }
    let midpoint = f64::midpoint(trim.0, trim.1);
    let finite = curve
        .evaluate(midpoint)
        .0
        .iter()
        .all(|value| value.is_finite())
        && curve
            .tangent(midpoint)
            .0
            .iter()
            .all(|value| value.is_finite());
    (!finite).then(|| {
        "a perpendicular cylinder section edge evaluates to non-finite geometry inside its trim"
            .to_owned()
    })
}

fn periodic_curve_is_finite(
    center: Point3,
    u_axis: Vec3,
    v_axis: Vec3,
    u_extent: f64,
    v_extent: f64,
) -> bool {
    (0..3).all(|component| {
        let u_bound = u_axis.0[component].abs() * u_extent;
        let v_bound = v_axis.0[component].abs() * v_extent;
        let tangent_bound = u_bound + v_bound;
        let position_bound = center.0[component].abs() + tangent_bound;
        tangent_bound.is_finite() && position_bound.is_finite()
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use crate::arena::Arena;
    use crate::vertex::Vertex;
    use remus_math::vec::Point3;

    fn make_test_vertices() -> (VertexId, VertexId) {
        let mut arena: Arena<Vertex> = Arena::new();
        let v0 = arena.alloc(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let v1 = arena.alloc(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        (v0, v1)
    }

    #[test]
    fn new_defaults_tolerance_to_none() {
        let (v0, v1) = make_test_vertices();
        let edge = Edge::new(v0, v1, EdgeCurve::Line);
        assert!(edge.tolerance().is_none());
    }

    #[test]
    fn with_tolerance_stores_value() {
        let (v0, v1) = make_test_vertices();
        let edge = Edge::with_tolerance(v0, v1, EdgeCurve::Line, Some(1e-5));
        assert_eq!(edge.tolerance(), Some(1e-5));
    }

    #[test]
    fn with_tolerance_none() {
        let (v0, v1) = make_test_vertices();
        let edge = Edge::with_tolerance(v0, v1, EdgeCurve::Line, None);
        assert!(edge.tolerance().is_none());
    }

    #[test]
    fn set_tolerance_round_trip() {
        let (v0, v1) = make_test_vertices();
        let mut edge = Edge::new(v0, v1, EdgeCurve::Line);

        edge.set_tolerance(Some(0.001)).unwrap();
        assert_eq!(edge.tolerance(), Some(0.001));

        edge.set_tolerance(None).unwrap();
        assert!(edge.tolerance().is_none());
    }

    #[test]
    fn set_tolerance_rejects_non_finite_and_negative_raises() {
        // Flipped from "set_tolerance accepts arbitrary values" (RFC 0004,
        // Stage 1): the setter is checked, not asserted. `with_tolerance`
        // stays a stored claim — the arena deserializer replays legacy
        // documents through it byte-identically — but the setter refuses
        // to *record* a new value that no predicate could honor honestly.
        let (v0, v1) = make_test_vertices();
        let mut edge = Edge::new(v0, v1, EdgeCurve::Line);

        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1e-9] {
            let err = edge.set_tolerance(Some(bad)).unwrap_err();
            assert!(matches!(
                err,
                crate::TopologyError::InvalidToleranceValue { .. }
            ));
            assert_eq!(edge.tolerance(), None, "a rejected raise is not stored");
        }

        // `None` always reverts to inheriting the vertex tolerance.
        edge.set_tolerance(None).unwrap();
        assert!(edge.tolerance().is_none());

        // Zero and positive values are sanity-clean and stored.
        edge.set_tolerance(Some(0.0)).unwrap();
        assert_eq!(edge.tolerance(), Some(0.0));
        edge.set_tolerance(Some(3.5e-8)).unwrap();
        assert_eq!(edge.tolerance(), Some(3.5e-8));
    }

    #[test]
    fn effective_tolerance_uses_own_when_set() {
        let (v0, v1) = make_test_vertices();
        let edge = Edge::with_tolerance(v0, v1, EdgeCurve::Line, Some(1e-5));
        assert!((edge.effective_tolerance(1e-7) - 1e-5).abs() < f64::EPSILON);
    }

    #[test]
    fn effective_tolerance_falls_back_to_vertex_tol() {
        let (v0, v1) = make_test_vertices();
        let edge = Edge::new(v0, v1, EdgeCurve::Line);
        assert!((edge.effective_tolerance(1e-7) - 1e-7).abs() < f64::EPSILON);
    }

    fn open_nurbs() -> EdgeCurve {
        let pts = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(2.0, 1.5, 0.0),
            Point3::new(3.0, 1.0, 0.0),
            Point3::new(4.0, 0.0, 0.0),
        ];
        EdgeCurve::NurbsCurve(remus_math::nurbs::fitting::interpolate(&pts, 3).unwrap())
    }

    fn assert_full_domain(got: (f64, f64), d0: f64, d1: f64) {
        assert!(
            (got.0 - d0).abs() < f64::EPSILON,
            "t0={} expected {d0}",
            got.0
        );
        assert!(
            (got.1 - d1).abs() < f64::EPSILON,
            "t1={} expected {d1}",
            got.1
        );
    }

    #[test]
    fn nurbs_domain_whole_edge_keeps_full_span_both_orientations() {
        let curve = open_nurbs();
        let EdgeCurve::NurbsCurve(n) = &curve else {
            unreachable!()
        };
        let (d0, d1) = remus_math::traits::ParametricCurve::domain(n);
        let p0 = remus_math::traits::ParametricCurve::evaluate(n, d0);
        let p1 = remus_math::traits::ParametricCurve::evaluate(n, d1);
        assert_full_domain(curve.domain_with_endpoints(p0, p1), d0, d1);
        assert_full_domain(curve.domain_with_endpoints(p1, p0), d0, d1);
    }

    #[test]
    fn nurbs_domain_forward_sub_span_is_trimmed() {
        let curve = open_nurbs();
        let EdgeCurve::NurbsCurve(n) = &curve else {
            unreachable!()
        };
        let (d0, d1) = remus_math::traits::ParametricCurve::domain(n);
        let ta = d0 + 0.25 * (d1 - d0);
        let tb = d0 + 0.7 * (d1 - d0);
        let pa = remus_math::traits::ParametricCurve::evaluate(n, ta);
        let pb = remus_math::traits::ParametricCurve::evaluate(n, tb);
        let (t0, t1) = curve.domain_with_endpoints(pa, pb);
        assert!((t0 - ta).abs() < 1e-6, "t0={t0} expected {ta}");
        assert!((t1 - tb).abs() < 1e-6, "t1={t1} expected {tb}");
        // The trimmed domain evaluates back to the endpoints, so a consumer
        // sampling it traces only the edge's own piece of the shared curve.
        let s = curve.evaluate_with_endpoints(t0, pa, pb);
        let e = curve.evaluate_with_endpoints(t1, pa, pb);
        assert!((s - pa).length() < 1e-6);
        assert!((e - pb).length() < 1e-6);
    }

    #[test]
    fn nurbs_domain_reversed_sub_span_on_open_curve_trims_backward() {
        let curve = open_nurbs();
        let EdgeCurve::NurbsCurve(n) = &curve else {
            unreachable!()
        };
        let (d0, d1) = remus_math::traits::ParametricCurve::domain(n);
        let ta = d0 + 0.25 * (d1 - d0);
        let tb = d0 + 0.7 * (d1 - d0);
        let pa = remus_math::traits::ParametricCurve::evaluate(n, ta);
        let pb = remus_math::traits::ParametricCurve::evaluate(n, tb);
        // Edge runs pb -> pa (reversed relative to curve parameterization):
        // the trimmed domain keeps t0 > t1 so t0->t1 interpolation still
        // traces start -> end.
        let (t0, t1) = curve.domain_with_endpoints(pb, pa);
        assert!(t0 > t1, "expected reversed span, got ({t0}, {t1})");
        assert!((curve.evaluate_with_endpoints(t0, pb, pa) - pb).length() < 1e-6);
        assert!((curve.evaluate_with_endpoints(t1, pb, pa) - pa).length() < 1e-6);
    }

    #[test]
    fn nurbs_domain_reversed_pair_on_closed_curve_falls_back_to_full_domain() {
        // A closed fitted loop: a reversed projection pair here is ambiguous
        // (usually a seam-crossing forward sub-arc), so the full domain wins.
        let pts: Vec<Point3> = (0..=12)
            .map(|k| {
                let a = std::f64::consts::TAU * f64::from(k) / 12.0;
                Point3::new(a.cos(), a.sin(), 0.0)
            })
            .collect();
        let n = remus_math::nurbs::fitting::interpolate(&pts, 3).unwrap();
        let (d0, d1) = remus_math::traits::ParametricCurve::domain(&n);
        let ta = d0 + 0.6 * (d1 - d0);
        let tb = d0 + 0.2 * (d1 - d0);
        let pa = remus_math::traits::ParametricCurve::evaluate(&n, ta);
        let pb = remus_math::traits::ParametricCurve::evaluate(&n, tb);
        let curve = EdgeCurve::NurbsCurve(n);
        assert_full_domain(curve.domain_with_endpoints(pa, pb), d0, d1);
    }

    #[test]
    fn nurbs_domain_off_curve_endpoints_fall_back_to_full_domain() {
        let curve = open_nurbs();
        let EdgeCurve::NurbsCurve(n) = &curve else {
            unreachable!()
        };
        let (d0, d1) = remus_math::traits::ParametricCurve::domain(n);
        let ta = d0 + 0.25 * (d1 - d0);
        let tb = d0 + 0.7 * (d1 - d0);
        let off = Vec3::new(0.0, 0.0, 1.0) * 0.5;
        let pa = remus_math::traits::ParametricCurve::evaluate(n, ta) + off;
        let pb = remus_math::traits::ParametricCurve::evaluate(n, tb) + off;
        assert_full_domain(curve.domain_with_endpoints(pa, pb), d0, d1);
    }

    // ---- analytic arc domains (Circle / Ellipse) ----

    fn seam_circle(radius: f64) -> Circle3D {
        Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            radius,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    fn seam_ellipse(semi_major: f64, semi_minor: f64) -> Ellipse3D {
        Ellipse3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            semi_major,
            semi_minor,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    #[test]
    fn circle_arc_domain_is_the_ccw_span_between_the_projected_endpoints() {
        // Native parameters: radians on the circle's own frame. The arc from
        // 30° to 150° must come back as exactly that span — not the
        // complementary 240° arc, not a full turn, not a [0, 1] rescale.
        use std::f64::consts::FRAC_PI_6;
        let circle = seam_circle(2.0);
        let (a0, a1) = (FRAC_PI_6, 5.0 * FRAC_PI_6);
        let start = circle.evaluate(a0);
        let end = circle.evaluate(a1);
        let curve = EdgeCurve::Circle(circle);

        let (t0, t1) = curve.domain_with_endpoints(start, end);
        assert!((t0 - a0).abs() < 1e-12, "t0={t0} expected {a0}");
        assert!((t1 - a1).abs() < 1e-12, "t1={t1} expected {a1}");

        // Closed form: the midpoint of the 30°..150° arc is the top of the
        // circle. The complementary arc would put it at the bottom.
        let mid = curve.evaluate_with_endpoints(t0.midpoint(t1), start, end);
        assert!(
            (mid - Point3::new(0.0, 2.0, 0.0)).length() < 1e-12,
            "{mid:?}"
        );
    }

    #[test]
    fn ellipse_arc_domain_is_the_ccw_span_between_the_projected_endpoints() {
        use std::f64::consts::FRAC_PI_6;
        let ellipse = seam_ellipse(3.0, 2.0);
        let (a0, a1) = (FRAC_PI_6, 5.0 * FRAC_PI_6);
        let start = ellipse.evaluate(a0);
        let end = ellipse.evaluate(a1);
        let curve = EdgeCurve::Ellipse(ellipse);

        let (t0, t1) = curve.domain_with_endpoints(start, end);
        assert!((t0 - a0).abs() < 1e-12, "t0={t0} expected {a0}");
        assert!((t1 - a1).abs() < 1e-12, "t1={t1} expected {a1}");

        // Eccentric angle π/2 is (0, semi_minor, 0) in closed form.
        let mid = curve.evaluate_with_endpoints(t0.midpoint(t1), start, end);
        assert!(
            (mid - Point3::new(0.0, 2.0, 0.0)).length() < 1e-12,
            "{mid:?}"
        );
    }

    #[test]
    fn closed_conic_edges_use_the_curves_own_full_domain_not_an_anchored_turn() {
        // A closed edge (start ≈ end) must report the curve's own [0, TAU]
        // domain. Re-deriving it by projecting the coincident vertex would
        // return the equally long but differently anchored
        // [θ, θ + TAU] — same arc, different seam, and a caller comparing
        // against the curve's domain would disagree.
        let on_circle = Point3::new(0.0, 2.0, 0.0); // exactly at π/2
        let circle = EdgeCurve::Circle(seam_circle(2.0));
        assert_full_domain(
            circle.domain_with_endpoints(on_circle, on_circle),
            0.0,
            std::f64::consts::TAU,
        );

        let ellipse = EdgeCurve::Ellipse(seam_ellipse(3.0, 2.0));
        assert_full_domain(
            ellipse.domain_with_endpoints(on_circle, on_circle),
            0.0,
            std::f64::consts::TAU,
        );
    }

    #[test]
    fn conic_endpoints_on_the_closed_threshold_stay_open_and_take_a_full_turn() {
        // The closed test is a strict `chord < 1e-9`. A chord of exactly the
        // threshold is NOT closed, so the open branch runs: both endpoints
        // project to the same angle, the zero delta is promoted to a full
        // turn, and the span is anchored at that angle — [π/2, π/2 + TAU],
        // not the curve's own [0, TAU].
        let start = Point3::new(0.0, 2.0, 0.0);
        let end = Point3::new(0.0, 2.0, 1e-9);
        let chord = (start - end).length();
        assert!(
            chord >= 1e-9,
            "fixture must sit on the closed threshold, not below it: {chord}"
        );
        let anchor = std::f64::consts::FRAC_PI_2;

        for curve in [
            EdgeCurve::Circle(seam_circle(2.0)),
            EdgeCurve::Ellipse(seam_ellipse(3.0, 2.0)),
        ] {
            let (t0, t1) = curve.domain_with_endpoints(start, end);
            assert!(
                (t0 - anchor).abs() < 1e-12,
                "{} anchored at {t0}, expected {anchor}",
                curve.type_tag()
            );
            assert!(
                (t1 - t0 - std::f64::consts::TAU).abs() < 1e-12,
                "{} span {t0}..{t1} is not a full turn",
                curve.type_tag()
            );
        }
    }

    #[test]
    fn edge_curve_type_tags_are_distinct_across_every_variant() {
        let circle = seam_circle(1.0);
        let ellipse = seam_ellipse(2.0, 1.0);
        let hyperbola = remus_math::curves::Hyperbola3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            1.0,
        )
        .unwrap();
        let parabola = remus_math::curves::Parabola3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
        )
        .unwrap();
        let EdgeCurve::NurbsCurve(nurbs) = open_nurbs() else {
            unreachable!()
        };

        let tags = [
            EdgeCurve::Line.type_tag(),
            EdgeCurve::Circle(circle).type_tag(),
            EdgeCurve::Ellipse(ellipse).type_tag(),
            EdgeCurve::Hyperbola(hyperbola).type_tag(),
            EdgeCurve::Parabola(parabola).type_tag(),
            EdgeCurve::NurbsCurve(nurbs).type_tag(),
        ];
        assert_eq!(
            tags,
            [
                "line",
                "circle",
                "ellipse",
                "hyperbola",
                "parabola",
                "nurbs_curve"
            ]
        );
        for (i, a) in tags.iter().enumerate() {
            for b in &tags[i + 1..] {
                assert_ne!(a, b, "type tags must be distinct");
            }
        }
    }

    // ---- NURBS domain reconstruction ----

    /// An open fitted curve that passes within the whole-edge match band
    /// (1e-6) of its own start point at mid-parameter.
    fn near_return_nurbs() -> NurbsCurve {
        let pts = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, 1.5, 0.0),
            Point3::new(5e-7, 0.0, 0.0),
            Point3::new(-2.0, 1.5, 0.0),
            Point3::new(-4.0, 0.0, 0.0),
        ];
        remus_math::nurbs::fitting::interpolate(&pts, 3).unwrap()
    }

    #[test]
    fn nurbs_whole_edge_match_needs_both_ends_within_the_band() {
        // The edge runs from the curve's own start to an interior point.
        // Only ONE end matches the curve's natural ends, so the fast path
        // must not fire: the edge owns the sub-span [d0, t_b], not the
        // whole shared curve.
        let curve = open_nurbs();
        let EdgeCurve::NurbsCurve(n) = &curve else {
            unreachable!()
        };
        let (d0, d1) = remus_math::traits::ParametricCurve::domain(n);
        let tb = d0 + 0.7 * (d1 - d0);
        let p0 = remus_math::traits::ParametricCurve::evaluate(n, d0);
        let pb = remus_math::traits::ParametricCurve::evaluate(n, tb);

        let (t0, t1) = curve.domain_with_endpoints(p0, pb);
        assert!((t0 - d0).abs() < 1e-6, "t0={t0} expected {d0}");
        assert!((t1 - tb).abs() < 1e-6, "t1={t1} expected {tb}");
        assert!(t1 < d1 - 1e-3, "the full span must not be returned");
    }

    #[test]
    fn nurbs_reversed_whole_edge_match_needs_both_ends_within_the_band() {
        // Mirror image: interior point -> the curve's own start. The
        // reversed-orientation fast path must not fire on one end alone;
        // the edge owns the reversed sub-span [t_a, d0].
        let curve = open_nurbs();
        let EdgeCurve::NurbsCurve(n) = &curve else {
            unreachable!()
        };
        let (d0, d1) = remus_math::traits::ParametricCurve::domain(n);
        let ta = d0 + 0.3 * (d1 - d0);
        let pa = remus_math::traits::ParametricCurve::evaluate(n, ta);
        let p0 = remus_math::traits::ParametricCurve::evaluate(n, d0);

        let (t0, t1) = curve.domain_with_endpoints(pa, p0);
        assert!((t0 - ta).abs() < 1e-6, "t0={t0} expected {ta}");
        assert!((t1 - d0).abs() < 1e-6, "t1={t1} expected {d0}");
        assert!(t0 > d0 + 1e-3, "the full span must not be returned");
    }

    #[test]
    fn nurbs_whole_edge_match_band_is_measured_against_the_curve_ends() {
        // The curve re-approaches its own start point (to 5e-7) at
        // mid-parameter. An edge from that near-return point to the curve's
        // far end is WITHIN the 1e-6 whole-edge band at both ends, so the
        // fast path fires and the full knot span is returned. Widening or
        // inverting that band would instead trim the edge to the second
        // half of the curve.
        let n = near_return_nurbs();
        let (d0, d1) = remus_math::traits::ParametricCurve::domain(&n);
        let p0 = remus_math::traits::ParametricCurve::evaluate(&n, d0);
        let start = Point3::new(5e-7, 0.0, 0.0);
        let end = remus_math::traits::ParametricCurve::evaluate(&n, d1);
        let gap = (start - p0).length();
        assert!(
            gap > 1e-9 && gap < 1e-6,
            "fixture must sit inside the match band: {gap}"
        );
        let curve = EdgeCurve::NurbsCurve(n);
        assert_full_domain(curve.domain_with_endpoints(start, end), d0, d1);
    }

    /// A curve whose knot domain is `[1, 5]` — neither zero-based nor
    /// unit-length, so a span threshold really has to use `d1 - d0`.
    fn shifted_domain_nurbs() -> NurbsCurve {
        NurbsCurve::new(
            3,
            vec![1.0, 1.0, 1.0, 1.0, 3.0, 5.0, 5.0, 5.0, 5.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(2.0, 1.5, 0.0),
                Point3::new(3.0, 1.0, 0.0),
                Point3::new(4.0, 0.0, 0.0),
            ],
            vec![1.0; 5],
        )
        .unwrap()
    }

    #[test]
    fn nurbs_degenerate_span_threshold_is_relative_to_the_knot_domain() {
        // The non-degeneracy test is `|dt| > 1e-6 * (d1 - d0)`: a fraction
        // of the curve's OWN domain, not an absolute parameter step and not
        // a fraction of its far end. On a [1, 5] curve the threshold is
        // 4e-6, so a 1e-6 span is refused (full domain) while a 5e-6 span
        // is a real sub-span.
        let n = shifted_domain_nurbs();
        let (d0, d1) = remus_math::traits::ParametricCurve::domain(&n);
        assert!((d0 - 1.0).abs() < f64::EPSILON && (d1 - 5.0).abs() < f64::EPSILON);
        let base = 3.0;
        let eval = |t| remus_math::traits::ParametricCurve::evaluate(&n, t);

        let curve = EdgeCurve::NurbsCurve(n.clone());
        assert_full_domain(
            curve.domain_with_endpoints(eval(base), eval(base + 1e-6)),
            d0,
            d1,
        );

        let (t0, t1) = curve.domain_with_endpoints(eval(base), eval(base + 5e-6));
        assert!((t0 - base).abs() < 1e-9, "t0={t0} expected {base}");
        assert!(
            (t1 - (base + 5e-6)).abs() < 1e-9,
            "t1={t1} expected {}",
            base + 5e-6
        );
    }

    #[test]
    fn nurbs_forward_sub_span_on_a_closed_curve_is_trimmed() {
        // On a closed loop a FORWARD projection pair is unambiguous and must
        // be trimmed; only a reversed pair falls back to the full domain
        // (covered by the sibling test). The two cases share one predicate,
        // so the forward one needs its own fixture.
        let pts: Vec<Point3> = (0..=12)
            .map(|k| {
                let a = std::f64::consts::TAU * f64::from(k) / 12.0;
                Point3::new(a.cos(), a.sin(), 0.0)
            })
            .collect();
        let n = remus_math::nurbs::fitting::interpolate(&pts, 3).unwrap();
        let (d0, d1) = remus_math::traits::ParametricCurve::domain(&n);
        let ta = d0 + 0.2 * (d1 - d0);
        let tb = d0 + 0.6 * (d1 - d0);
        let pa = remus_math::traits::ParametricCurve::evaluate(&n, ta);
        let pb = remus_math::traits::ParametricCurve::evaluate(&n, tb);
        let curve = EdgeCurve::NurbsCurve(n);

        let (t0, t1) = curve.domain_with_endpoints(pa, pb);
        assert!((t0 - ta).abs() < 1e-6, "t0={t0} expected {ta}");
        assert!((t1 - tb).abs() < 1e-6, "t1={t1} expected {tb}");
    }

    // ---- private periodic-domain helpers ----

    #[test]
    fn periodic_domain_guard_refuses_a_negative_tolerance_claim() {
        let closed_at = |_| Point3::new(1.0, 2.0, 3.0);
        let tau = std::f64::consts::TAU;

        // A full turn that closes exactly is valid under a sane tolerance.
        assert!(periodic_domain_is_valid(0.0, tau, true, 1e-7, closed_at));

        // ...and refused outright when the claimed tolerance is not a
        // usable non-negative number, even though the curve does close.
        assert!(!periodic_domain_is_valid(0.0, tau, true, -0.0, closed_at));
        assert!(!periodic_domain_is_valid(0.0, tau, true, -1e-7, closed_at));
        assert!(!periodic_domain_is_valid(
            0.0,
            tau,
            true,
            f64::NAN,
            closed_at
        ));
    }

    #[test]
    fn periodic_curve_is_finite_multiplies_axis_components_by_their_extent() {
        // A unit frame with a huge extent: each component's bound is one
        // extent, which is finite. Adding the extent to every component
        // instead of scaling by it would double-count into an overflow.
        assert!(periodic_curve_is_finite(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            1e308,
            1e308,
        ));
    }

    #[test]
    fn periodic_curve_is_finite_rejects_a_center_plus_extent_overflow() {
        // Center and v-extent each near f64::MAX: the position bound
        // overflows, so the curve is refused. Dividing by the extent (or
        // subtracting the two axis bounds) would hide the overflow.
        assert!(!periodic_curve_is_finite(
            Point3::new(0.0, 1e308, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            1.0,
            1e308,
        ));
    }

    #[test]
    fn periodic_curve_is_finite_adds_the_center_to_the_tangent_bound() {
        // Center and extents at 1e300: the sums stay finite, so the curve
        // is accepted. Multiplying center by the tangent bound would
        // overflow and refuse a perfectly representable circle.
        assert!(periodic_curve_is_finite(
            Point3::new(1e300, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            1e300,
            1e300,
        ));
    }

    #[test]
    fn line_delegates_interpolate_between_the_bounding_vertices() {
        // `Line` carries no stored geometry: the delegates are defined by
        // the bounding vertices alone, on the native [0, 1] chord
        // parameterization.
        let start = Point3::new(1.0, 2.0, 3.0);
        let end = Point3::new(1.0, 6.0, 3.0);
        let line = EdgeCurve::Line;

        assert_full_domain(line.domain_with_endpoints(start, end), 0.0, 1.0);
        assert!((line.evaluate_with_endpoints(0.0, start, end) - start).length() < 1e-15);
        assert!((line.evaluate_with_endpoints(1.0, start, end) - end).length() < 1e-15);
        // Closed form: a quarter of the way along a chord of length 4.
        let quarter = line.evaluate_with_endpoints(0.25, start, end);
        assert!(
            (quarter - Point3::new(1.0, 3.0, 3.0)).length() < 1e-15,
            "{quarter:?}"
        );
        let tangent = line.tangent_with_endpoints(0.5, start, end);
        assert!(
            (tangent - Vec3::new(0.0, 1.0, 0.0)).length() < 1e-15,
            "{tangent:?}"
        );
        // A degenerate chord has no direction; the documented fallback is +X.
        let fallback = line.tangent_with_endpoints(0.5, start, start);
        assert!((fallback - Vec3::new(1.0, 0.0, 0.0)).length() < 1e-15);
    }

    #[test]
    fn conic_delta_exactly_at_the_degenerate_threshold_stays_a_sliver_arc() {
        // The "endpoints project to the same angle" test is a strict
        // `delta < 1e-12`. A delta of exactly 1e-12 on a large conic is a
        // resolvable sliver (1e-8 of arc here, ten times the closed-edge
        // chord band) and must be kept as such, not promoted to a full turn.
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            10_000.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let ellipse = Ellipse3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            10_000.0,
            5_000.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();

        for (curve, start, end) in [
            (
                EdgeCurve::Circle(circle),
                Point3::new(10_000.0, 0.0, 0.0),
                Point3::new(10_000.0, 1e-8, 0.0),
            ),
            (
                EdgeCurve::Ellipse(ellipse),
                Point3::new(10_000.0, 0.0, 0.0),
                Point3::new(10_000.0, 5e-9, 0.0),
            ),
        ] {
            let tag = curve.type_tag();
            let chord = (start - end).length();
            assert!(chord >= 1e-9, "{tag} fixture is closed, not open: {chord}");

            let (t0, t1) = curve.domain_with_endpoints(start, end);
            assert!(t0.abs() < 1e-15, "{tag} anchored at {t0}, expected 0");
            let span = t1 - t0;
            assert!(
                (1e-12..1e-11).contains(&span),
                "{tag} sliver span {span} was promoted to a full turn"
            );
        }
    }

    /// A fitted curve that revisits a point exactly `END_EPS` (1e-6) from one
    /// of its own natural ends at mid-parameter.
    fn band_edge_nurbs(return_near_start: bool) -> NurbsCurve {
        let mut pts = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, 1.5, 0.0),
            Point3::new(0.0, 0.0, 1e-6),
            Point3::new(-2.0, 1.5, 0.0),
            Point3::new(-4.0, 0.0, 0.0),
        ];
        if !return_near_start {
            pts.reverse();
        }
        remus_math::nurbs::fitting::interpolate(&pts, 3).unwrap()
    }

    #[test]
    fn nurbs_whole_edge_match_band_excludes_its_own_edge() {
        // The whole-edge fast path is a strict `distance < 1e-6`. An
        // endpoint sitting at exactly 1e-6 from the curve's natural end is
        // NOT that end: it is the mid-curve point the fitted curve actually
        // passes through, and the edge owns only the span from there. All
        // four distance tests (both orientations, both ends) share that
        // strictness.
        use remus_math::traits::ParametricCurve;

        let revisited = Point3::new(0.0, 0.0, 1e-6);
        for return_near_start in [true, false] {
            let n = band_edge_nurbs(return_near_start);
            let (d0, d1) = ParametricCurve::domain(&n);
            let p0 = ParametricCurve::evaluate(&n, d0);
            let p1 = ParametricCurve::evaluate(&n, d1);
            let (near, far) = if return_near_start {
                ((p0 - revisited).length(), (p1 - revisited).length())
            } else {
                ((p1 - revisited).length(), (p0 - revisited).length())
            };
            assert!(
                near >= 1e-6 && far > 1.0,
                "fixture must revisit exactly one end at the band edge: {near}, {far}"
            );
            let own_end = if return_near_start { p1 } else { p0 };
            let own_param = if return_near_start { d1 } else { d0 };
            let curve = EdgeCurve::NurbsCurve(n);

            // Forward: band-edge point -> the curve's other natural end.
            let (t0, t1) = curve.domain_with_endpoints(revisited, own_end);
            assert!(
                (t0 - 0.5).abs() < 1e-3,
                "expected the revisit parameter, got {t0}"
            );
            assert!((t1 - own_param).abs() < 1e-9, "t1={t1}");

            // Reversed: the curve's natural end -> band-edge point.
            let (r0, r1) = curve.domain_with_endpoints(own_end, revisited);
            assert!((r0 - own_param).abs() < 1e-9, "r0={r0}");
            assert!(
                (r1 - 0.5).abs() < 1e-3,
                "expected the revisit parameter, got {r1}"
            );
        }
    }

    #[test]
    fn nurbs_on_curve_weld_band_excludes_its_own_edge() {
        // The sub-span projections must be strictly inside the weld band:
        // an endpoint exactly 1e-5 off the curve is off it, and the domain
        // falls back to the full knot span. Each endpoint is tested on its
        // own, so one off-curve end is enough.
        use remus_math::traits::ParametricCurve;

        let curve = open_nurbs();
        let EdgeCurve::NurbsCurve(n) = &curve else {
            unreachable!()
        };
        let (d0, d1) = ParametricCurve::domain(n);
        let on_a = ParametricCurve::evaluate(n, d0 + 0.25 * (d1 - d0));
        let on_b = ParametricCurve::evaluate(n, d0 + 0.7 * (d1 - d0));
        let lifted = |p: Point3| Point3::new(p.x(), p.y(), p.z() + 1e-5);

        assert_full_domain(curve.domain_with_endpoints(lifted(on_a), on_b), d0, d1);
        assert_full_domain(curve.domain_with_endpoints(on_a, lifted(on_b)), d0, d1);
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod conic_domain_tests {
    use super::*;
    use remus_math::curves::{Hyperbola3D, Parabola3D};

    #[test]
    fn hyperbola_domain_comes_from_the_vertices_and_is_exact() {
        // An unbounded branch has no "full curve" fallback: the two vertices
        // are the only trim, and `project` inverts the parameterization
        // exactly, so the recovered span must reproduce the source
        // parameters to round-off.
        let h = Hyperbola3D::with_axes(
            Point3::new(-1.0, 2.0, 0.5),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            2.0,
            3.0,
        )
        .unwrap();
        let curve = EdgeCurve::Hyperbola(h.clone());
        let (t0, t1) = (-1.25, 2.0);
        let (d0, d1) = curve.domain_with_endpoints(h.evaluate(t0), h.evaluate(t1));
        assert!((d0 - t0).abs() < 1e-13, "{d0} vs {t0}");
        assert!((d1 - t1).abs() < 1e-13, "{d1} vs {t1}");

        // Reversed endpoints yield the reversed span, tracing start -> end
        // (the same convention the NURBS open-curve path uses).
        let (r0, r1) = curve.domain_with_endpoints(h.evaluate(t1), h.evaluate(t0));
        assert!((r0 - t1).abs() < 1e-13 && (r1 - t0).abs() < 1e-13);
    }

    #[test]
    fn parabola_domain_comes_from_the_vertices_and_is_exact() {
        let p = Parabola3D::with_axes(
            Point3::new(3.0, -1.0, 7.0),
            Vec3::new(1.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.7,
        )
        .unwrap();
        let curve = EdgeCurve::Parabola(p.clone());
        let (t0, t1) = (-2.3, 4.1);
        let (d0, d1) = curve.domain_with_endpoints(p.evaluate(t0), p.evaluate(t1));
        assert!((d0 - t0).abs() < 1e-13, "{d0} vs {t0}");
        assert!((d1 - t1).abs() < 1e-13, "{d1} vs {t1}");
    }

    #[test]
    fn conic_evaluate_with_endpoints_traces_the_trimmed_arc() {
        // Sampling the recovered domain must land exactly on the curve, and
        // the ends must be the vertices — a chord or full-curve fallback
        // would fail both.
        let h = Hyperbola3D::with_axes(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            2.0,
            3.0,
        )
        .unwrap();
        let curve = EdgeCurve::Hyperbola(h.clone());
        let (start, end) = (h.evaluate(-0.8), h.evaluate(1.4));
        let (d0, d1) = curve.domain_with_endpoints(start, end);
        assert!((curve.evaluate_with_endpoints(d0, start, end) - start).length() < 1e-12);
        assert!((curve.evaluate_with_endpoints(d1, start, end) - end).length() < 1e-12);
        for i in 0..=20 {
            let t = d0 + (d1 - d0) * f64::from(i) / 20.0;
            let q = curve.evaluate_with_endpoints(t, start, end);
            // On-curve: re-projecting must return the same parameter.
            assert!(
                (h.project(q) - t).abs() < 1e-12,
                "sample at {t} left the curve"
            );
        }
    }

    #[test]
    fn conic_type_tags_are_distinct() {
        let h = Hyperbola3D::with_axes(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            1.0,
            1.0,
        )
        .unwrap();
        let p = Parabola3D::with_axes(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            1.0,
        )
        .unwrap();
        assert_eq!(EdgeCurve::Hyperbola(h).type_tag(), "hyperbola");
        assert_eq!(EdgeCurve::Parabola(p).type_tag(), "parabola");
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod trim_tests {
    use remus_math::traits::ParametricCurve;
    use remus_math::vec::{Point3, Vec3};

    use super::*;
    use crate::arena::Arena;
    use crate::vertex::Vertex;

    fn vertices(a: Point3, b: Point3) -> (VertexId, VertexId) {
        let mut arena: Arena<Vertex> = Arena::new();
        (
            arena.alloc(Vertex::new(a, 1e-7)),
            arena.alloc(Vertex::new(b, 1e-7)),
        )
    }

    fn fitted_open_nurbs() -> NurbsCurve {
        let pts = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(2.0, 1.5, 0.0),
            Point3::new(3.0, 1.0, 0.0),
            Point3::new(4.0, 0.0, 0.0),
        ];
        remus_math::nurbs::fitting::interpolate(&pts, 3).unwrap()
    }

    #[test]
    fn stored_trim_wins_over_projection() {
        let n = fitted_open_nurbs();
        let (d0, d1) = ParametricCurve::domain(&n);
        let (ta, tb) = (d0 + 0.25 * (d1 - d0), d0 + 0.7 * (d1 - d0));
        let pa = ParametricCurve::evaluate(&n, ta);
        let pb = ParametricCurve::evaluate(&n, tb);
        let (v0, v1) = vertices(pa, pb);

        let mut edge = Edge::new(v0, v1, EdgeCurve::NurbsCurve(n));
        edge.set_trim(Some((ta, tb)));
        let (t0, t1) = edge.domain_with_endpoints(pa, pb);
        assert!((t0 - ta).abs() < f64::EPSILON && (t1 - tb).abs() < f64::EPSILON);
    }

    #[test]
    fn stored_trim_survives_where_projection_reconstruction_fails() {
        // The failure mode explicit trims exist to kill: a sub-span edge
        // whose split vertices sit further off the fitted curve than the
        // projection weld band (1e-5). Reconstruction cannot validate the
        // sub-span and silently falls back to the FULL domain — sampling
        // the whole shared curve instead of the edge's own piece. The
        // stored trim is exact regardless.
        let n = fitted_open_nurbs();
        let (d0, d1) = ParametricCurve::domain(&n);
        let (ta, tb) = (d0 + 0.25 * (d1 - d0), d0 + 0.7 * (d1 - d0));
        let off = Vec3::new(0.0, 0.0, 1.0) * 1e-3; // >> weld band
        let pa = ParametricCurve::evaluate(&n, ta) + off;
        let pb = ParametricCurve::evaluate(&n, tb) + off;
        let (v0, v1) = vertices(pa, pb);

        // Without a trim: legacy fallback to the full knot span.
        let bare = Edge::new(v0, v1, EdgeCurve::NurbsCurve(n.clone()));
        let (f0, f1) = bare.domain_with_endpoints(pa, pb);
        assert!(
            (f0 - d0).abs() < f64::EPSILON && (f1 - d1).abs() < f64::EPSILON,
            "characterizes the legacy fallback this test exists to beat"
        );

        // With the trim the exact sub-span survives.
        let mut trimmed = Edge::new(v0, v1, EdgeCurve::NurbsCurve(n));
        trimmed.set_trim(Some((ta, tb)));
        let (t0, t1) = trimmed.domain_with_endpoints(pa, pb);
        assert!((t0 - ta).abs() < f64::EPSILON && (t1 - tb).abs() < f64::EPSILON);
    }

    #[test]
    fn set_curve_clears_the_trim() {
        let (v0, v1) = vertices(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
        let mut edge = Edge::new(v0, v1, EdgeCurve::Line);
        edge.set_trim(Some((0.2, 0.8)));
        assert_eq!(edge.trim(), Some((0.2, 0.8)));
        edge.set_curve(EdgeCurve::Line);
        assert_eq!(edge.trim(), None, "a trim is meaningless on a new curve");
    }

    #[test]
    fn non_finite_trims_are_refused() {
        let (v0, v1) = vertices(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
        let mut edge = Edge::new(v0, v1, EdgeCurve::Line);
        edge.set_trim(Some((f64::NAN, 1.0)));
        assert_eq!(edge.trim(), None);
        edge.set_trim(Some((0.0, f64::INFINITY)));
        assert_eq!(edge.trim(), None);
    }

    #[test]
    fn strict_domain_requires_non_line_authority() {
        use remus_math::curves::Circle3D;
        use remus_math::diagnostic::{FailureCategory, ToDiagnostic};

        let (v0, v1) = vertices(Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0));
        let line = Edge::new(v0, v1, EdgeCurve::Line);
        assert_eq!(line.strict_domain().unwrap(), (0.0, 1.0));

        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        let mut curved = Edge::new(v0, v1, EdgeCurve::Circle(circle));
        let missing = curved.strict_domain().unwrap_err();
        assert_eq!(
            missing.diagnostic().category(),
            FailureCategory::InvalidTopology
        );
        assert_eq!(missing.diagnostic().code(), "edge_domain_missing");

        curved.set_trim(Some((2.0, -1.0)));
        assert_eq!(curved.strict_domain().unwrap(), (2.0, -1.0));

        curved.set_trim(Some((0.5, 0.5)));
        let invalid = curved.strict_domain().unwrap_err();
        assert_eq!(
            invalid.diagnostic().category(),
            FailureCategory::InvalidTopology
        );
        assert_eq!(invalid.diagnostic().code(), "edge_domain_invalid");

        curved.set_trim(Some((0.0, std::f64::consts::TAU + 1e-6)));
        assert!(matches!(
            curved.strict_domain(),
            Err(EdgeDomainError::Invalid { .. })
        ));

        let nurbs = fitted_open_nurbs();
        let (d0, d1) = nurbs.domain();
        let mut nurbs_edge = Edge::new(v0, v1, EdgeCurve::NurbsCurve(nurbs));
        nurbs_edge.set_trim(Some((d1, d0)));
        assert_eq!(nurbs_edge.strict_domain().unwrap(), (d1, d0));
        nurbs_edge.set_trim(Some((d0 - 1.0, d1)));
        assert!(matches!(
            nurbs_edge.strict_domain(),
            Err(EdgeDomainError::Invalid { .. })
        ));
    }

    #[test]
    fn strict_domain_accepts_only_canonical_line_trim_and_rejects_non_finite_storage() {
        use remus_math::curves::Circle3D;

        let (v0, v1) = vertices(Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0));
        let mut line = Edge::new(v0, v1, EdgeCurve::Line);
        line.set_trim(Some((0.2, 0.8)));
        assert!(matches!(
            line.strict_domain(),
            Err(EdgeDomainError::Invalid { .. })
        ));
        assert_eq!(
            line.domain_with_endpoints(Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)),
            (0.2, 0.8),
            "compatibility access must continue honoring an explicit Line trim"
        );
        line.set_trim(Some((0.0, 1.0)));
        assert_eq!(line.strict_domain().unwrap(), (0.0, 1.0));

        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        let mut curved = Edge::new(v0, v1, EdgeCurve::Circle(circle));
        curved.trim = Some((f64::NAN, 1.0));
        assert!(matches!(
            curved.strict_domain(),
            Err(EdgeDomainError::Invalid { .. })
        ));
    }

    #[test]
    fn strict_domain_rejects_periodic_overrun_and_open_conic_overflow() {
        use remus_math::curves::{Circle3D, Hyperbola3D, Parabola3D};

        let (v0, v1) = vertices(Point3::new(1e15, 0.0, 0.0), Point3::new(1e15, 0.0, 0.0));
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1e15).unwrap();
        let periodic_end = std::f64::consts::TAU + 5e-13;
        assert!((circle.evaluate(periodic_end) - circle.evaluate(0.0)).length() > 100.0);
        let mut periodic = Edge::new(v0, v1, EdgeCurve::Circle(circle));
        periodic.set_trim(Some((0.0, periodic_end)));
        assert!(matches!(
            periodic.strict_domain(),
            Err(EdgeDomainError::Invalid { .. })
        ));

        let normal_circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 5.0).unwrap();
        for trim in [
            (2.8, 2.8 + std::f64::consts::TAU),
            (2.8, 2.8 - std::f64::consts::TAU),
        ] {
            let mut anchored = Edge::new(v0, v0, EdgeCurve::Circle(normal_circle.clone()));
            anchored.set_trim(Some(trim));
            assert_eq!(anchored.strict_domain().unwrap(), trim);
        }

        let tiny_circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1e-9).unwrap();
        let unresolved_anchor = (1e16, 1e16 + 2.0);
        assert!(
            (tiny_circle.evaluate(unresolved_anchor.0) - tiny_circle.evaluate(unresolved_anchor.1))
                .length()
                < Tolerance::new().linear
        );
        let mut unresolved = Edge::new(v0, v0, EdgeCurve::Circle(tiny_circle));
        unresolved.set_trim(Some(unresolved_anchor));
        assert!(matches!(
            unresolved.strict_domain(),
            Err(EdgeDomainError::Invalid { .. })
        ));

        let overflowing_circle = Circle3D::new_with_ref(
            Point3::new(-1e308, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1e308,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        for trim in [(0.0, std::f64::consts::TAU), (std::f64::consts::TAU, 0.0)] {
            assert!(
                [
                    overflowing_circle.evaluate(trim.0),
                    overflowing_circle.evaluate(trim.1),
                ]
                .iter()
                .all(|point| point.0.iter().all(|value| value.is_finite()))
            );
            assert!(
                overflowing_circle
                    .evaluate(trim.0.midpoint(trim.1))
                    .0
                    .iter()
                    .any(|value| !value.is_finite())
            );
            let mut periodic = Edge::new(v0, v1, EdgeCurve::Circle(overflowing_circle.clone()));
            periodic.set_trim(Some(trim));
            assert!(matches!(
                periodic.strict_domain(),
                Err(EdgeDomainError::Invalid { .. })
            ));
        }

        let huge_circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1e15).unwrap();
        for trim in [
            (2.8, 2.8 + std::f64::consts::TAU),
            (2.8, 2.8 - std::f64::consts::TAU),
        ] {
            assert!((huge_circle.evaluate(trim.0) - huge_circle.evaluate(trim.1)).length() > 0.1);
            let mut anchored = Edge::new(v0, v0, EdgeCurve::Circle(huge_circle.clone()));
            anchored.set_trim(Some(trim));
            assert!(matches!(
                anchored.strict_domain(),
                Err(EdgeDomainError::Invalid { .. })
            ));
        }

        let hyperbola = Hyperbola3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            3.0,
            2.0,
        )
        .unwrap();
        assert!(
            hyperbola
                .evaluate(1000.0)
                .0
                .iter()
                .any(|value| !value.is_finite())
        );
        let mut hyperbolic = Edge::new(v0, v1, EdgeCurve::Hyperbola(hyperbola));
        hyperbolic.set_trim(Some((0.0, 1000.0)));
        assert!(matches!(
            hyperbolic.strict_domain(),
            Err(EdgeDomainError::Invalid { .. })
        ));

        let tangent_overflow = Hyperbola3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            1e308,
        )
        .unwrap();
        assert!(
            tangent_overflow
                .evaluate(1.2)
                .0
                .iter()
                .all(|value| value.is_finite())
        );
        assert!(
            tangent_overflow
                .tangent(1.2)
                .0
                .iter()
                .any(|value| !value.is_finite())
        );
        for trim in [(0.0, 1.2), (1.2, 0.0)] {
            let mut hyperbolic = Edge::new(v0, v1, EdgeCurve::Hyperbola(tangent_overflow.clone()));
            hyperbolic.set_trim(Some(trim));
            assert!(matches!(
                hyperbolic.strict_domain(),
                Err(EdgeDomainError::Invalid { .. })
            ));
        }

        let parabola =
            Parabola3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        assert!(
            parabola
                .evaluate(1e200)
                .0
                .iter()
                .any(|value| !value.is_finite())
        );
        let mut parabolic = Edge::new(v0, v1, EdgeCurve::Parabola(parabola));
        parabolic.set_trim(Some((0.0, 1e200)));
        assert!(matches!(
            parabolic.strict_domain(),
            Err(EdgeDomainError::Invalid { .. })
        ));
    }

    #[test]
    fn set_start_and_set_end_rewire_the_bounding_vertices() {
        let mut arena: Arena<Vertex> = Arena::new();
        let a = arena.alloc(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let b = arena.alloc(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let c = arena.alloc(Vertex::new(Point3::new(0.0, 1.0, 0.0), 1e-7));

        let mut edge = Edge::new(a, b, EdgeCurve::Line);
        assert!(!edge.is_closed());

        edge.set_start(c);
        assert!(edge.start() == c, "set_start must replace the start vertex");
        assert!(edge.end() == b, "set_start must leave the end vertex alone");

        edge.set_end(c);
        assert!(edge.end() == c, "set_end must replace the end vertex");
        assert!(
            edge.is_closed(),
            "an edge rewired onto one vertex is closed"
        );
    }

    #[test]
    fn invalid_domain_diagnostic_omits_non_finite_bounds() {
        use remus_math::diagnostic::{DetailValue, ToDiagnostic};

        let finite = EdgeDomainError::Invalid {
            curve_type: "circle",
            start: 0.25,
            end: 1.5,
        };
        let details = finite.diagnostic();
        let keys: Vec<&str> = details.details().iter().map(|(key, _)| *key).collect();
        assert_eq!(keys, ["curveType", "start", "end"]);
        assert_eq!(details.details()[1].1, DetailValue::Float(0.25));
        assert_eq!(details.details()[2].1, DetailValue::Float(1.5));

        // A bound that is not a number is not a machine-actionable value:
        // BOTH bounds must be finite before either is reported.
        for (start, end) in [
            (f64::NAN, 1.5),
            (0.25, f64::INFINITY),
            (f64::NEG_INFINITY, f64::NAN),
        ] {
            let err = EdgeDomainError::Invalid {
                curve_type: "circle",
                start,
                end,
            };
            let keys: Vec<&str> = err
                .diagnostic()
                .details()
                .iter()
                .map(|(key, _)| *key)
                .collect();
            assert_eq!(
                keys,
                ["curveType"],
                "({start}, {end}) must not be reported as numeric detail"
            );
        }
    }

    #[test]
    fn strict_domain_rejects_a_line_trim_matching_only_one_end() {
        // `Line` is intrinsically endpoint-local on [0, 1]; a stored trim is
        // authority only when it is exactly that interval. Half a match is
        // no match.
        let (v0, v1) = vertices(Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0));
        for trim in [(0.0, 0.8), (0.2, 1.0)] {
            let mut line = Edge::new(v0, v1, EdgeCurve::Line);
            line.set_trim(Some(trim));
            assert!(
                matches!(line.strict_domain(), Err(EdgeDomainError::Invalid { .. })),
                "{trim:?} is not the canonical Line domain"
            );
        }
    }

    #[test]
    fn strict_domain_rejects_a_single_non_finite_bound() {
        // NaN compares false against every domain bound, so the per-curve
        // range test cannot see it. The shared finiteness guard has to
        // reject EACH bound on its own, not only a pair that is non-finite
        // at both ends.
        let (v0, v1) = vertices(Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0));
        let nurbs = fitted_open_nurbs();
        let (d0, d1) = nurbs.domain();
        for trim in [(f64::NAN, d1), (d0, f64::NAN)] {
            let mut edge = Edge::new(v0, v1, EdgeCurve::NurbsCurve(nurbs.clone()));
            edge.trim = Some(trim);
            assert!(
                matches!(edge.strict_domain(), Err(EdgeDomainError::Invalid { .. })),
                "{trim:?} must not be accepted as authority"
            );
        }
    }

    #[test]
    fn strict_domain_rejects_every_out_of_range_nurbs_bound() {
        // Four independent ways to leave the knot domain; each one alone
        // invalidates the stored authority.
        let (v0, v1) = vertices(Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0));
        let nurbs = fitted_open_nurbs();
        let (d0, d1) = nurbs.domain();
        let mid = d0.midpoint(d1);
        for trim in [
            (d0 - 1.0, mid),
            (d1 + 1.0, mid),
            (mid, d0 - 1.0),
            (mid, d1 + 1.0),
        ] {
            let mut edge = Edge::new(v0, v1, EdgeCurve::NurbsCurve(nurbs.clone()));
            edge.set_trim(Some(trim));
            assert!(
                matches!(edge.strict_domain(), Err(EdgeDomainError::Invalid { .. })),
                "{trim:?} leaves the knot domain [{d0}, {d1}]"
            );
        }

        // ...while a span inside the domain is authority, in either
        // orientation, and the closed domain bounds themselves are inside.
        for trim in [(d0, mid), (mid, d0), (d0, d1), (d1, d0)] {
            let mut edge = Edge::new(v0, v1, EdgeCurve::NurbsCurve(nurbs.clone()));
            edge.set_trim(Some(trim));
            assert_eq!(edge.strict_domain().unwrap(), trim);
        }
    }

    #[test]
    fn strict_domain_validates_an_elliptical_span_against_the_period() {
        // The Ellipse arm pairs a finiteness check on the stored geometry
        // with the periodic-span check; an edge passing one of them is not
        // authority. An open elliptical edge may not claim more than a full
        // period, while an ordinary arc is authority as stored.
        use remus_math::curves::Ellipse3D;

        let (v0, v1) = vertices(Point3::new(3.0, 0.0, 0.0), Point3::new(0.0, 2.0, 0.0));
        let ellipse = Ellipse3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            3.0,
            2.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();

        let mut overrun = Edge::new(v0, v1, EdgeCurve::Ellipse(ellipse.clone()));
        overrun.set_trim(Some((0.0, std::f64::consts::TAU + 1.0)));
        assert!(matches!(
            overrun.strict_domain(),
            Err(EdgeDomainError::Invalid { .. })
        ));

        let mut arc = Edge::new(v0, v1, EdgeCurve::Ellipse(ellipse));
        arc.set_trim(Some((0.5, 2.0)));
        assert_eq!(arc.strict_domain().unwrap(), (0.5, 2.0));
    }

    #[test]
    fn strict_domain_accepts_a_finite_open_conic_span() {
        // The unbounded conics are validated by *finiteness* of the sampled
        // point and tangent at both ends. A well-formed span must survive
        // that test — the existing coverage only pins the overflow refusals.
        use remus_math::curves::{Hyperbola3D, Parabola3D};

        let (v0, v1) = vertices(Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0));

        let hyperbola = Hyperbola3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            3.0,
            2.0,
        )
        .unwrap();
        for trim in [(-1.25, 2.0), (2.0, -1.25)] {
            let mut edge = Edge::new(v0, v1, EdgeCurve::Hyperbola(hyperbola.clone()));
            edge.set_trim(Some(trim));
            assert_eq!(edge.strict_domain().unwrap(), trim);
        }

        let parabola =
            Parabola3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.7).unwrap();
        for trim in [(-2.5, 4.0), (4.0, -2.5)] {
            let mut edge = Edge::new(v0, v1, EdgeCurve::Parabola(parabola.clone()));
            edge.set_trim(Some(trim));
            assert_eq!(edge.strict_domain().unwrap(), trim);
        }
    }

    #[test]
    fn strict_domain_rejects_a_closed_turn_overrunning_by_more_than_roundoff() {
        // A closed periodic edge may store an anchored full turn that
        // subtracts to a few ULPs above TAU. It may NOT store a turn that
        // overruns by 1e-6 — not even on a circle small enough that the
        // extra arc closes back within linear tolerance, which is exactly
        // what the second half of the guard would accept on its own.
        let (v0, _) = vertices(Point3::new(1e-3, 0.0, 0.0), Point3::new(1e-3, 0.0, 0.0));
        let small =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1e-3).unwrap();
        let overrun = std::f64::consts::TAU + 1e-6;
        assert!(
            (small.evaluate(0.0) - small.evaluate(overrun)).length() < Tolerance::new().linear,
            "fixture closes numerically: only the span guard can refuse it"
        );

        let mut closed = Edge::new(v0, v0, EdgeCurve::Circle(small.clone()));
        closed.set_trim(Some((0.0, overrun)));
        assert!(matches!(
            closed.strict_domain(),
            Err(EdgeDomainError::Invalid { .. })
        ));

        // The exact full turn on the same circle is authority.
        let mut exact = Edge::new(v0, v0, EdgeCurve::Circle(small));
        exact.set_trim(Some((0.0, std::f64::consts::TAU)));
        assert_eq!(exact.strict_domain().unwrap(), (0.0, std::f64::consts::TAU));
    }

    fn tee_section(side: f64) -> EdgeCurve {
        use remus_math::analytic_intersection::{
            PerpendicularCylinderSectionCurve, PerpendicularCylinderSectionData,
            PerpendicularSectionSide,
        };
        let curve = PerpendicularCylinderSectionCurve::new(PerpendicularCylinderSectionData {
            center: Point3::new(0.0, 0.0, 0.0),
            small_axis: Vec3::new(0.0, 0.0, 1.0),
            large_axis: Vec3::new(1.0, 0.0, 0.0),
            small_radius: 12.0,
            large_radius: 15.0,
            side: PerpendicularSectionSide::from_sign(side).unwrap(),
        })
        .unwrap();
        EdgeCurve::PerpendicularCylinderSection(Box::new(curve))
    }

    #[test]
    fn perpendicular_cylinder_section_edges_are_periodic_and_need_a_trim() {
        use std::f64::consts::{FRAC_PI_2, TAU};
        let curve = tee_section(1.0);
        assert_eq!(curve.type_tag(), "perpendicular_cylinder_section");
        // Closed form: x² + y² = 12², y² + z² = 15², z = √(81 + x²).
        let start = Point3::new(12.0, 0.0, 15.0);
        let quarter = Point3::new(0.0, 12.0, 9.0);
        assert!((curve.evaluate_with_endpoints(0.0, start, start) - start).length() < 1e-12);
        assert!(
            (curve.evaluate_with_endpoints(FRAC_PI_2, start, start) - quarter).length() < 1e-12
        );

        // A closed loop spans one turn; an arc reads its angles forward.
        assert_eq!(
            curve.reconstruct_domain_from_endpoints(start, start),
            (0.0, TAU)
        );
        let (a, b) = curve.reconstruct_domain_from_endpoints(start, quarter);
        assert!(a.abs() < 1e-12 && (b - FRAC_PI_2).abs() < 1e-12);
        let (a, b) = curve.reconstruct_domain_from_endpoints(quarter, start);
        assert!((a - FRAC_PI_2).abs() < 1e-12 && (b - TAU).abs() < 1e-12);

        let (v0, v1) = vertices(start, quarter);
        // No stored trim: no authority.
        let bare = Edge::new(v0, v1, curve.clone());
        assert!(matches!(
            bare.strict_domain(),
            Err(EdgeDomainError::Missing {
                curve_type: "perpendicular_cylinder_section"
            })
        ));
        let mut arc = Edge::new(v0, v1, curve.clone());
        arc.set_trim(Some((0.0, FRAC_PI_2)));
        assert_eq!(arc.strict_domain().unwrap(), (0.0, FRAC_PI_2));
        // More than one period is refused.
        let mut overrun = Edge::new(v0, v1, curve.clone());
        overrun.set_trim(Some((0.0, TAU + 1.0)));
        assert!(matches!(
            overrun.strict_domain(),
            Err(EdgeDomainError::Invalid { .. })
        ));
        // A closed edge spans exactly one turn.
        let mut closed = Edge::new(v0, v0, curve.clone());
        closed.set_trim(Some((0.0, TAU)));
        assert_eq!(closed.strict_domain().unwrap(), (0.0, TAU));
        let mut short = Edge::new(v0, v0, curve);
        short.set_trim(Some((0.0, 1.0)));
        assert!(matches!(
            short.strict_domain(),
            Err(EdgeDomainError::Invalid { .. })
        ));
    }

    #[test]
    fn perpendicular_cylinder_section_sides_are_distinct_loops() {
        let (top, bottom) = (tee_section(1.0), tee_section(-1.0));
        for i in 0..=16 {
            let t = std::f64::consts::TAU * f64::from(i) / 16.0;
            let o = Point3::new(0.0, 0.0, 0.0);
            let (p, q) = (
                top.evaluate_with_endpoints(t, o, o),
                bottom.evaluate_with_endpoints(t, o, o),
            );
            assert!((p.z() + q.z()).abs() < 1e-12 && p.z() > 0.0);
            assert!(top.tangent_with_endpoints(t, o, o).length() > 0.0);
        }
    }
}
