// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Per-face Gauss quadrature integration for area, volume, CoM, and inertia.
//!
//! Provides numerical integration of geometric properties over individual
//! faces. Planar faces use polygon fan triangulation; parametric faces
//! (cylinder, cone, sphere, torus, NURBS) use tensor-product Gauss-Legendre
//! quadrature over the UV domain.

use remus_math::compact_sort::CompactSort;
use std::cell::Cell;

use remus_math::nurbs::surface::{DerivativeScratch, FirstOrderAxis, NurbsSurface};
use remus_math::quadrature::{GaussPoint, gauss_legendre_points};
use remus_math::traits::ParametricSurface;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{Face, FaceId, FaceSurface};

use super::PropertiesOptions;
use super::loop_nesting::{InnerLoopNesting, inner_loop_nesting};
use crate::CheckError;

// Keep both numerical kernels specialized, with one shared copy of the
// surrounding setup. Bind the const parameter only at the call or loop
// that actually needs it.
macro_rules! by_area_mode {
    ($area_only:expr, $mode:ident, $call:expr $(,)?) => {
        if $area_only {
            const $mode: bool = true;
            $call
        } else {
            const $mode: bool = false;
            $call
        }
    };
}

mod adaptive;
#[cfg(test)]
mod anisotropic_tests;
mod boundary_area;
#[cfg(test)]
mod closed_carrier_tests;
mod cone_green;
#[cfg(test)]
mod cone_green_tests;
#[cfg(test)]
mod cone_nappe_tests;
#[cfg(test)]
mod cone_sector_tests;
#[cfg(test)]
mod cylinder_band_tests;
mod cylinder_green;
mod error_control;
#[cfg(test)]
mod error_control_tests;
pub use cylinder_green::with_fitted_edge_readings;
mod fan_bound;
#[cfg(test)]
mod fan_bound_review_tests;
#[cfg(test)]
mod fan_bound_tests;
#[cfg(test)]
mod fitted_boundary_tests;
#[cfg(test)]
mod flat_loop_oracle_tests;
mod knot_axis;
#[cfg(test)]
mod knot_rows_oracle_tests;
mod loop_index;
mod natural_rectangle;
#[cfg(test)]
mod nested_hole_tests;
mod nurbs_green;
#[cfg(test)]
mod nurbs_green_tests;
#[cfg(test)]
mod nurbs_rows_oracle_tests;
#[cfg(test)]
mod parametric_split_oracle_tests;
mod periodic_nurbs_trim;
#[cfg(test)]
pub(super) mod point_edge_tests;
mod prepared_trims;
#[cfg(test)]
mod seamless_wrap_tests;
mod smooth_trim;
mod sphere_circular_band;
mod sphere_green;
mod sphere_iso_trim;
mod sphere_latitude;
mod torus_band_rims;
mod torus_folded_band;
mod torus_green;
#[cfg(test)]
mod turned_loop_tests;

pub use fan_bound::PlanarFanBound;
use loop_index::{IntervalIndex, winding_number_over};
use periodic_nurbs_trim::{LiftedNurbsTrim, closed_carrier};
use remus_math::fma::FusedMulAdd;

/// Components a fixed-rule volume reader consumes from each quadrature point.
#[derive(Clone, Copy, Default, PartialEq, Eq)]
enum MomentRequest {
    #[default]
    Full,
    VolumeAreaAndFlux,
    SignedVolume,
    /// A trimmed NURBS face's area on its own boundary (`nurbs_green`), and
    /// nothing where that is declined: see [`nurbs_face_area_on_boundary`].
    BoundaryArea,
}

impl MomentRequest {
    fn for_flux(volume_only: bool) -> Self {
        if volume_only {
            Self::VolumeAreaAndFlux
        } else {
            Self::Full
        }
    }
}

#[derive(Clone, Copy)]
struct IntegrationRule<'a> {
    order: usize,
    adaptive: Option<&'a PropertiesOptions>,
    /// A NURBS carrier's `(u, v)` knot vectors. Adaptive and fixed cells alike
    /// split on the interior knots so each Gauss rule sees one polynomial
    /// piece (see [`integrate_knot_aligned`]).
    knots: Option<(&'a [f64], &'a [f64])>,
    /// Point the positional integrands are taken about (B58).
    reference: Point3,
    /// Omit unused moments in fixed orientation reads. Keep this a runtime
    /// policy so full and volume requests share the large integration code.
    moments: MomentRequest,
    /// Qualification-only reduction of a positive-weight linear v span to
    /// its straight generator. Its area term is a stricter lower bound.
    ruled_guard: bool,
    /// Where a fixed-rule path records the face's vector area `∫ n dA`, taken
    /// over exactly the samples (or the closed form) its volume came from;
    /// see [`integrate_face_fixed_flux_with_boundary_about`]. Adaptive paths
    /// leave it unset.
    flux: Option<&'a Cell<Option<Vec3>>>,
    /// Analytic cone apex used only for stable adaptive volume density:
    /// `(P - R)·N = (apex - R)·N` on every cone generator.
    cone_apex: Option<Point3>,
    /// Where a fixed-rule path that collects the vector area records the
    /// certificate of a reading it took on a fitted boundary
    /// (`cylinder_green`, `cone_green`, `sphere_green`, `torus_green`), or on
    /// a planar face's chord polygon.
    boundary: Option<&'a Cell<Option<ReadingCertificate>>>,
}

/// What a fixed-rule reading that collects the vector area certifies itself
/// with, where the order comparison cannot.
#[derive(Debug, Clone, Copy)]
enum ReadingCertificate {
    /// A cylinder, cone or torus face read on its fitted boundary.
    Fitted(FittedBoundaryReading),
    /// A NURBS face read on its boundary (`nurbs_green`), with how far the
    /// two readings of its vector area differ: a reading about one reference
    /// serves another, and its volume's disagreement moves with it.
    Followed(FittedBoundaryReading, f64),
    /// A planar face read by its chord polygon: how far that reading may be
    /// from the face's (see `fan_bound`).
    PlanarFan(PlanarFanBound),
}

impl<'a> IntegrationRule<'a> {
    /// Adaptive controls for a domain whose historical default is fixed
    /// quadrature: trimmed (sliced) domains, NURBS carriers and torus tube
    /// bands.
    ///
    /// The default control pair keeps the fixed rule bit for bit, so existing
    /// default measurements do not move; any other pair requests refinement.
    /// Returns `None` for the order-only API as well.
    fn requested_refinement(self) -> Option<&'a PropertiesOptions> {
        let options = self.adaptive?;
        let defaults = PropertiesOptions::default();
        (options.adaptive_eps.to_bits() != defaults.adaptive_eps.to_bits()
            || options.max_depth != defaults.max_depth)
            .then_some(options)
    }

    /// This rule with refinement kept only when [`Self::requested_refinement`]
    /// asks for it.
    fn compatibility(self) -> Self {
        Self {
            order: self.order,
            adaptive: self.requested_refinement(),
            knots: self.knots,
            reference: self.reference,
            moments: self.moments,
            ruled_guard: self.ruled_guard,
            flux: self.flux,
            cone_apex: self.cone_apex,
            boundary: self.boundary,
        }
    }

    /// Record the vector area a fixed-rule path integrated alongside its
    /// volume.
    fn record_flux(self, vector_area: Vec3) {
        if let Some(sink) = self.flux {
            sink.set(Some(vector_area));
        }
    }

    /// Record a boundary reading's vector area and certificate, when it
    /// replaces the sampled reading.
    fn record_boundary_reading(
        self,
        vector_area: Vec3,
        fitted_reading: Option<FittedBoundaryReading>,
    ) {
        self.record_flux(vector_area);
        if let Some(sink) = self.boundary {
            sink.set(fitted_reading.map(ReadingCertificate::Fitted));
        }
    }
}

/// What certifies a cylinder, cone or torus face's reading on its own fitted
/// (NURBS) boundary (`cylinder_green`, `cone_green`, `torus_green`).
///
/// It is for a caller that qualifies the reading it is handed, such as the
/// shell-closure and convergence certificates of `solid_volume`.
///
/// That reading does not depend on the Gauss order, so comparing two orders
/// tests nothing on it: its convergence is the agreement of each fitted
/// edge's span-by-span and halved-span readings. And it reads every fitted
/// point at its projection onto the face's surface, so its vector area
/// stands off the one the stored boundary bounds by up to what that
/// projection moves, which a closure check must allow for.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FittedBoundaryReading {
    /// `Σ |V_span − V_halved|` over the fitted edges, the volume term's own
    /// quadrature disagreement (about the reading's reference).
    pub span_disagreement: f64,
    /// Estimated bound on `|N − N_stored|`, the reading's vector area against
    /// the one its stored boundary bounds, from the fitted edges' offsets
    /// read at the quadrature points; not certified between them (see
    /// `cylinder_green::FittedEdges::add`).
    pub closure_allowance: f64,
}

/// Contribution of a single face to global geometric properties.
///
/// Every positional quantity (volume, first and second moments, the surface
/// centroid sums) is taken about a reference point: the world origin for
/// [`integrate_face`] and [`integrate_face_with_options`], the caller's point
/// for [`integrate_face_about`]. Only `area` is independent of it.
#[derive(Debug, Clone)]
pub struct FaceContribution {
    /// Face area.
    pub area: f64,
    /// Volume contribution: (1/3) integral of P dot N dA.
    pub volume: f64,
    /// Volume-weighted x-moment: (1/2) integral of x^2 * n_x dA (divergence theorem).
    pub volume_moment_x: f64,
    /// Volume-weighted y-moment: (1/2) integral of y^2 * n_y dA (divergence theorem).
    pub volume_moment_y: f64,
    /// Volume-weighted z-moment: (1/2) integral of z^2 * n_z dA (divergence theorem).
    pub volume_moment_z: f64,
    /// Raw volume integral of `x²` about the reference point.
    pub volume_second_x: f64,
    /// Raw volume integral of `y²` about the reference point.
    pub volume_second_y: f64,
    /// Raw volume integral of `z²` about the reference point.
    pub volume_second_z: f64,
    /// Raw volume integral of `xy` about the reference point.
    pub volume_product_xy: f64,
    /// Raw volume integral of `xz` about the reference point.
    pub volume_product_xz: f64,
    /// Raw volume integral of `yz` about the reference point.
    pub volume_product_yz: f64,
    /// Area-weighted centroid x-component (for surface centroid, not solid CoM).
    pub centroid_x: f64,
    /// Area-weighted centroid y-component (for surface centroid, not solid CoM).
    pub centroid_y: f64,
    /// Area-weighted centroid z-component (for surface centroid, not solid CoM).
    pub centroid_z: f64,
}

/// Integrate a face's geometric contribution using Gauss quadrature.
///
/// For planar faces, evaluates via polygon fan triangulation. For
/// parametric surfaces (analytic and NURBS), evaluates the surface and its
/// partial derivatives on a Gauss-point grid over the UV domain derived
/// from the face's sampled boundary curves.
///
/// # Accuracy
///
/// * **Planar faces** bounded by analytic curves or unit-weight NURBS of
///   degree at most six use Green's theorem, holes included. Recognized
///   analytic forms integrate in closed form; the polynomial NURBS rule is
///   exact within each knot span. Unsupported boundaries retain the
///   chord-polygon fan approximation, including rational and higher-degree
///   NURBS that no analytic form recognizes.
/// * **Quadric faces** that span a full revolution, or whose boundary does not
///   trim the analytic domain, are integrated over that domain by composite
///   Gauss quadrature, converged to machine precision at the default order.
/// * **Quadric faces trimmed by a UV boundary polygon** are limited by the
///   chording of that polygon. Cylinder faces trimmed by exact curves, and
///   cylinder and cone faces trimmed by fitted NURBS curves on the surface,
///   integrate exactly on their own boundary instead where the sampled
///   reading agrees (see `cylinder_green` and `cone_green`; a reading that
///   collects the vector area also gets the fitted edges' certificate).
/// * **NURBS faces** keep every Gauss cell inside one knot span of the
///   carrier (see `integrate_knot_aligned`), so they converge with the order
///   up to the same trim chording.
///
/// Inner wires ARE removed from a curved face, in the same UV domain the
/// quadrature runs over, and the quadrature is split on their outlines so each
/// subtracts to the accuracy of its own chording rather than to however many
/// abscissae happen to land inside it.
///
/// A hole that CLOSES in `u` is a patch, and rejects what it encloses. A hole
/// that WRAPS the periodic `u` axis of a cylinder or a cone encloses no patch —
/// it separates the wall into bands — so what it rejects is what an odd number
/// of such loops lie above; the two rims a cross-drilled bore opens in a wall
/// are one such pair. A wrapping hole that instead CAPS the wall, leaving the
/// outer wire at a single `v`, clips the `v` range rather than masking, as a
/// drilled tunnel's rim does on a sphere — see `full_revolution_hole_vs`. A
/// torus with two monotone tube-wrapping rims uses their oriented material
/// interval instead. Other wrapping torus trims remain outside that qualified
/// family; callers can use [`integrate_torus_band_face`] to detect this limit.
///
/// An OUTER wire that wraps the axis of a cone or a cylinder with no seam
/// and is not one latitude (an oblique rim) is a strand of a boundary, not a
/// patch: the face runs from it to the cone's apex, or to the cylinder's
/// other wrapping rims, wherever an odd number of those strands lie above.
/// A cone face below its carrier's apex (`v < 0`) is read on the carrier
/// with its axis reversed, where it lies at `v > 0`; a face reaching both
/// nappes is refused.
///
/// A face whose whole boundary is ONE closed edge has a single boundary
/// vertex, so it cannot bound its own domain out of the surface's analytic
/// one — which for a cylinder and a cone is unbounded in `v`, which made every
/// abscissa non-finite and the face's contribution exactly zero. The domain
/// comes from the boundary curves' own 3D extent instead; see
/// `face_boundary_v_extent`.
///
/// # Errors
///
/// Returns an error if topology entities are missing or the face has
/// insufficient geometry for integration.
pub fn integrate_face(
    topo: &Topology,
    face_id: FaceId,
    gauss_order: usize,
) -> Result<FaceContribution, CheckError> {
    integrate_face_fixed_about(topo, face_id, gauss_order, Point3::new(0.0, 0.0, 0.0))
}

/// Integrate a face about `reference` with the fixed quadrature rule of
/// [`integrate_face`]. No adaptive moment convergence is requested.
///
/// # Errors
///
/// Returns the same geometry errors as [`integrate_face`], or an integration
/// error when `reference` is not finite.
pub fn integrate_face_fixed_about(
    topo: &Topology,
    face_id: FaceId,
    gauss_order: usize,
    reference: Point3,
) -> Result<FaceContribution, CheckError> {
    if ![reference.x(), reference.y(), reference.z()]
        .iter()
        .all(|c| c.is_finite())
    {
        return Err(CheckError::IntegrationFailed(
            "integration reference point must be finite".into(),
        ));
    }
    integrate_face_impl(
        false,
        topo,
        face_id,
        IntegrationRule {
            order: gauss_order,
            adaptive: None,
            knots: None,
            reference,
            moments: MomentRequest::Full,
            ruled_guard: false,
            flux: None,
            cone_apex: None,
            boundary: None,
        },
    )
}

/// [`integrate_face_fixed_about`] that also returns the face's vector area
/// `∫ n dA`, read from the same Gauss samples (or the same closed form) as
/// the volume, and the certificate of a reading taken on a fitted boundary.
///
/// The volume term `(1/3) Σ wᵢ (Pᵢ − R) · nᵢ` is affine in the reference, so
/// with `N = Σ wᵢ nᵢ` the contribution about another reference is
/// `volume − (1/3)(R' − R) · N` — the same sum regrouped, equal to a fresh
/// integration about `R'` up to rounding. The vector area is `None` when the
/// path that measured the face does not report it.
///
/// With `volume_only`, only area, signed volume and vector area are read,
/// with exactly the full fixed rule's samples and accumulation order for
/// these three quantities (and its choice of path on a fitted boundary).
/// Other contribution fields are then unspecified and must never answer a
/// full-property request.
///
/// # Errors
///
/// Exactly the errors of [`integrate_face_fixed_about`].
pub(crate) fn integrate_face_fixed_flux_with_boundary_about(
    topo: &Topology,
    face_id: FaceId,
    gauss_order: usize,
    reference: Point3,
    volume_only: bool,
) -> Result<FluxReading, CheckError> {
    if ![reference.x(), reference.y(), reference.z()]
        .iter()
        .all(|c| c.is_finite())
    {
        return Err(CheckError::IntegrationFailed(
            "integration reference point must be finite".into(),
        ));
    }
    let flux = Cell::new(None);
    let boundary = Cell::new(None);
    let contribution = integrate_face_impl(
        false,
        topo,
        face_id,
        IntegrationRule {
            order: gauss_order,
            adaptive: None,
            knots: None,
            reference,
            moments: MomentRequest::for_flux(volume_only),
            ruled_guard: false,
            flux: Some(&flux),
            cone_apex: None,
            boundary: Some(&boundary),
        },
    )?;
    let (fitted_boundary, turned, planar_fan) = match boundary.get() {
        Some(ReadingCertificate::Fitted(reading)) => (Some(reading), None, None),
        Some(ReadingCertificate::Followed(reading, turned)) => (Some(reading), Some(turned), None),
        Some(ReadingCertificate::PlanarFan(bound)) => (None, None, Some(bound)),
        None => (None, None, None),
    };
    Ok(FluxReading {
        contribution,
        vector_area: flux.get(),
        fitted_boundary,
        turned,
        planar_fan,
    })
}

/// A fixed-rule reading that collects the vector area: what
/// [`integrate_face_fixed_flux_with_boundary_about`] returns.
#[derive(Debug, Clone)]
pub(crate) struct FluxReading {
    pub(crate) contribution: FaceContribution,
    /// `∫ n dA` from the same samples, when the path reports it.
    pub(crate) vector_area: Option<Vec3>,
    /// The certificate of a reading taken on a fitted boundary, which
    /// replaces the order comparison and widens the closure check for it.
    pub(crate) fitted_boundary: Option<FittedBoundaryReading>,
    /// How far that reading's two vector areas differ, where it may be moved
    /// to another reference (a NURBS face's).
    pub(crate) turned: Option<f64>,
    /// For a planar face read by its chord polygon (the exact reader
    /// declined it), a bound on `|A_polygon − A_face|`; `+∞` where none is
    /// certified. `None` for every other reading.
    pub(crate) planar_fan: Option<PlanarFanBound>,
}

/// The contribution and vector area of
/// [`integrate_face_fixed_flux_with_boundary_about`], every moment read.
#[cfg(test)]
pub(crate) fn integrate_face_fixed_flux_about(
    topo: &Topology,
    face_id: FaceId,
    gauss_order: usize,
    reference: Point3,
) -> Result<(FaceContribution, Option<Vec3>), CheckError> {
    integrate_face_fixed_flux_with_boundary_about(topo, face_id, gauss_order, reference, false)
        .map(|reading| (reading.contribution, reading.vector_area))
}

/// The contribution and vector area of
/// [`integrate_face_fixed_flux_with_boundary_about`], volume only.
#[cfg(test)]
pub(crate) fn integrate_face_fixed_volume_flux_about(
    topo: &Topology,
    face_id: FaceId,
    gauss_order: usize,
    reference: Point3,
) -> Result<(FaceContribution, Option<Vec3>), CheckError> {
    integrate_face_fixed_flux_with_boundary_about(topo, face_id, gauss_order, reference, true)
        .map(|reading| (reading.contribution, reading.vector_area))
}

/// Whether the legacy trim chart would misread a NURBS face closed in `u`
/// on a parameter range other than `2π` across its carrier's parameter seam.
///
/// The volume qualifier keeps this conservative check for the closed-mesh
/// fallback even where the integrator can lift a hole-free ruled face.
///
/// The rule lifts a periodic trim's `u` with a `2π` unwrap and reads
/// wrapping outlines over `2π` windows, which an angular carrier satisfies
/// and a unit-range spline does not: a boundary running from `u = 0.97`
/// through the seam to `0.03` is read as running back across the whole
/// chart. This takes the rule's own reading of the face (its sampler,
/// `TRIM_SAMPLES` per edge, its projection `NurbsTrimProjector`, its
/// outline and unwrapping, and the branch `trimmed_branch` it integrates
/// by) and returns `false`, accepting the face, only where that reading is
/// the face:
///
/// * every foot the rule reads lies within the seam reach of its sample,
///   the tolerance contract (`seam_reach`): a foot further off is a
///   stationary point other than the nearest, whose `u` is not the
///   boundary's;
/// * read as a trimmed window, the outline and every hole the rule keeps
///   (it must keep every inner wire) are the samples' own projections: the
///   rule's `2π` unwrap lifted none of them by a turn, which on this carrier
///   moves a sample off every image of its point while keeping it inside the
///   domain (a boundary crossing the seam of a carrier of period 7 reads its
///   far side `2π` back, re-check of 0f2c700a); and they step at most half
///   the period, or `π` if less, between every two neighbouring samples round
///   each loop, the closing step included, and span at most `π` in `u`, so
///   that neither the rule's `2π` unwrap nor its abscissa wrapping moves any
///   of them: the loops it trims by are the face's, in the carrier's own
///   chart. A
///   boundary that crosses the seam, inside an edge, at a vertex or along a
///   seam edge read on the far image, steps across the chart there;
/// * read as a collapsed outline (no enclosed area, so the rule integrates
///   its window), the face is the whole band between two rims: no inner
///   wire, the window exactly the carrier's period in `u` and inside its
///   domain in `v`, and every edge of the outer wire either a seam edge
///   (every sample within the seam reach of the carrier's seam ruling, used
///   exactly once each way) or a rim edge lying within the reach of the
///   window's bottom or top iso line, the edges on each line going once
///   round the period, the two lines opposite ways (the periodic shaft of
///   `periodic_shaft_measurement`, whose seam samples read either image).
///
/// Every other reading of such a face, which reads `2π` windows, declines
/// it.
///
/// Before reading, the face must fit the rule's own trim-point budget
/// (beyond which the rule refuses it, so this declines it without reading)
/// and every edge must have an authoritative domain
/// ([`remus_topology::edge::Edge::strict_domain`]); a face the rule
/// integrates as its whole parameter rectangle (complete, iso-bounded, or a
/// full-turn band), which reads no trim, then returns `false`, as does any
/// face that is not a NURBS face closed in `u` on a range other than `2π`.
/// A carrier also closed in `v` declines. The work before the reading is
/// linear in the face's edge uses, and the reading itself is the rule's,
/// bounded by its budget.
///
/// # Errors
///
/// Topology lookups and edge sampling.
#[allow(clippy::too_many_lines)]
pub fn nurbs_trim_steps_across_period(topo: &Topology, face: FaceId) -> Result<bool, CheckError> {
    let face_data = topo.face(face)?;
    let FaceSurface::Nurbs(s) = face_data.surface() else {
        return Ok(false);
    };
    if !s.is_periodic_u() {
        return Ok(false);
    }
    let (u0, u1) = s.domain_u();
    let period = u1 - u0;
    if (period - std::f64::consts::TAU).abs() <= 1e-12 {
        return Ok(false);
    }
    // The rule refuses a face past its trim budget before any reading; so
    // does this, before any work beyond counting the edge uses.
    if check_trim_point_budget(topo, face_data).is_err() {
        return Ok(true);
    }
    let wires: Vec<_> = std::iter::once(face_data.outer_wire())
        .chain(face_data.inner_wires().iter().copied())
        .collect();
    // Parameter authority next, so neither the rectangle readings below nor
    // the samples rest on a span the topology has not established. The
    // tolerance the boundary states, and how often each edge is used each
    // way, in the same pass.
    let mut stated = remus_math::tolerance::Tolerance::new().linear;
    let mut uses: remus_math::det_hash::DetHashMap<remus_topology::edge::EdgeId, [usize; 2]> =
        remus_math::det_hash::DetHashMap::default();
    for &wire in &wires {
        for oriented in topo.wire(wire)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            if edge.strict_domain().is_err() {
                return Ok(true);
            }
            stated = stated
                .max(edge.tolerance().unwrap_or(0.0))
                .max(topo.vertex(edge.start())?.tolerance())
                .max(topo.vertex(edge.end())?.tolerance());
            uses.entry(oriented.edge()).or_default()[usize::from(!oriented.is_forward())] += 1;
        }
    }
    if natural_rectangle::is_complete(topo, face, s)?
        || crate::nurbs_cap::is_complete(topo, face, s)
        || natural_rectangle::iso_bounded_is_complete(topo, face, s)?
        || natural_rectangle::periodic_band_is_complete(topo, face, s)?
    {
        return Ok(false);
    }
    if s.is_periodic_v() {
        return Ok(true);
    }
    let projector = NurbsTrimProjector::audited(s, stated);
    let ((u_range, v_range), uv) = nurbs_trimmed_reading(topo, face, s, &projector)?;
    if projector.audit_failed() {
        return Ok(true);
    }
    let step_limit = (0.5 * period).min(std::f64::consts::PI);
    match trimmed_branch(&uv, false) {
        TrimmedBranch::Boundary => {
            if uv.pockets.len() != face_data.inner_wires().len()
                || !uv.bands.is_empty()
                || uv.boundary.lifted
                || uv.pockets.iter().any(|pocket| pocket.lifted)
            {
                return Ok(true);
            }
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for loop_ in std::iter::once(&uv.boundary).chain(&uv.pockets) {
                let points = &loop_.points;
                let n = points.len();
                for (i, p) in points.iter().enumerate() {
                    if (points[(i + 1) % n].x() - p.x()).abs() > step_limit {
                        return Ok(true);
                    }
                    lo = lo.min(p.x());
                    hi = hi.max(p.x());
                }
            }
            Ok(!(u0 <= lo && hi <= u1 && hi - lo <= std::f64::consts::PI))
        }
        TrimmedBranch::Collapsed => Ok(!collapsed_band_reads_the_face(
            topo, face, s, &projector, stated, &uses, u_range, v_range,
        )?),
        _ => Ok(true),
    }
}

/// Whether a face the trimmed rule reads as a collapsed outline over the
/// window `u_range × v_range` is that window: the whole band between two
/// rims on its bottom and top iso lines, closed by seam edges (see
/// [`nurbs_trim_steps_across_period`]).
#[allow(clippy::too_many_arguments)]
fn collapsed_band_reads_the_face(
    topo: &Topology,
    face: FaceId,
    s: &NurbsSurface,
    projector: &NurbsTrimProjector<'_>,
    stated: f64,
    uses: &remus_math::det_hash::DetHashMap<remus_topology::edge::EdgeId, [usize; 2]>,
    u_range: (f64, f64),
    v_range: (f64, f64),
) -> Result<bool, CheckError> {
    let face_data = topo.face(face)?;
    let (u0, u1) = s.domain_u();
    let (d0, d1) = s.domain_v();
    let period = u1 - u0;
    // Written so a NaN bound declines.
    let v_inside = d0 <= v_range.0 && v_range.0 < v_range.1 && v_range.1 <= d1;
    if !face_data.inner_wires().is_empty()
        || u_range.0.total_cmp(&u0).is_ne()
        || u_range.1.total_cmp(&u1).is_ne()
        || !v_inside
    {
        return Ok(false);
    }
    let (points, junctions) = crate::util::wire_polygon_curve_sampled_with_junctions(
        topo,
        face_data.outer_wire(),
        TRIM_SAMPLES,
        TRIM_SAMPLES,
        &[],
    )?;
    let edges = topo.wire(face_data.outer_wire())?.edges();
    let n = points.len();
    if n == 0 || junctions.len() != edges.len() || junctions.first() != Some(&0) {
        return Ok(false);
    }
    // `(u, on the seam, on the bottom line, on the top line)` per sample.
    let mut read = Vec::with_capacity(n);
    for &p in &points {
        let Some(foot) = projector.project(p) else {
            return Ok(false);
        };
        let reach = seam_reach(p, stated);
        let near = |q: Point3| (p - q).length() <= reach;
        read.push((
            foot.u,
            near(s.evaluate(u0, foot.v)),
            near(s.evaluate(foot.u, v_range.0)),
            near(s.evaluate(foot.u, v_range.1)),
        ));
    }
    if projector.audit_failed() {
        return Ok(false);
    }
    // The `u` each line's rims travel, by their shortest steps.
    let mut travel = [0.0_f64; 2];
    for (j, oriented) in edges.iter().enumerate() {
        let first = junctions[j];
        let next = junctions.get(j + 1).copied().unwrap_or(n);
        if next <= first || next > n {
            return Ok(false);
        }
        let span = || (first..=next).map(|i| read[i % n]);
        if span().all(|r| r.1) && uses.get(&oriented.edge()) == Some(&[1, 1]) {
            continue;
        }
        let Some(line) = [2, 3]
            .into_iter()
            .position(|k| span().all(|r| if k == 2 { r.2 } else { r.3 }))
        else {
            return Ok(false);
        };
        travel[line] += (first..next)
            .map(|i| {
                let d = read[(i + 1) % n].0 - read[i].0;
                d - period * (d / period).round()
            })
            .sum::<f64>();
    }
    Ok(travel
        .iter()
        .all(|t| (t.abs() - period).abs() <= 0.25 * period)
        && travel[0] * travel[1] < 0.0)
}

/// Whether a face is a complete affine image of a rational hemisphere.
///
/// The surface must collapse to a pole at one end and the single trim
/// must traverse the entire opposite rim once. Returns `false` for other
/// surfaces and when the control net or rim cannot be certified.
///
/// # Errors
///
/// Returns a topology error if the face cannot be read.
#[cfg(not(target_arch = "wasm32"))]
pub fn nurbs_face_is_complete_cap(topo: &Topology, face: FaceId) -> Result<bool, CheckError> {
    let FaceSurface::Nurbs(surface) = topo.face(face)?.surface() else {
        return Ok(false);
    };
    Ok(crate::nurbs_cap::is_complete(topo, face, surface))
}

/// Whether a NURBS face is a whole full-turn band: closed in one parameter
/// direction, bounded by two whole rims and one seam used each way.
///
/// Such a face (an in-place helical sweep's wall, an oblique circle loft's
/// band) is its carrier's whole parameter rectangle, which the fixed rule
/// integrates with no trim. `false` for any other face, NURBS or not.
///
/// # Errors
///
/// Topology lookups, and an iso curve the carrier's own data cannot form.
pub fn nurbs_face_is_full_turn_band(topo: &Topology, face: FaceId) -> Result<bool, CheckError> {
    let FaceSurface::Nurbs(s) = topo.face(face)?.surface() else {
        return Ok(false);
    };
    Ok(
        natural_rectangle::ruled_full_turn_is_complete(topo, face, s)?
            || natural_rectangle::periodic_band_is_complete(topo, face, s)?,
    )
}

/// Whether a NURBS face is its carrier's whole parameter rectangle.
///
/// This is the side-coverage witness the integrator itself takes: every edge
/// of a single outer wire follows the carrier boundary and together they
/// cover every noncollapsed side. A
/// degree-(1, p) carrier takes the full-turn band witness instead.
///
/// Such a face (a walked blend band, rational quadratic sections joined
/// linearly between stations) can be integrated over the whole
/// rectangle with no trim. `false` for any other face, NURBS or not.
///
/// # Errors
///
/// Topology lookups, and an iso curve the carrier's own data cannot form.
#[cfg(not(target_arch = "wasm32"))]
pub fn nurbs_face_is_natural_rectangle(topo: &Topology, face: FaceId) -> Result<bool, CheckError> {
    let FaceSurface::Nurbs(s) = topo.face(face)?.surface() else {
        return Ok(false);
    };
    natural_rectangle::is_complete(topo, face, s)
}

/// A ruled face's acceptance terms, separate from surface-area properties.
pub struct RuledGuardVolumeTerm {
    /// Signed divergence-theorem volume contribution.
    pub volume: f64,
    /// Integrated oriented normal.
    pub vector_area: Option<Vec3>,
    /// Generator-wise lower bound on area, used only to make the shell's
    /// closure test stricter. Never a surface-area measurement.
    pub closure_area_lower_bound: f64,
}

/// Volume and vector area of a many-span, degree-one-v NURBS face, reducing
/// each straight generator analytically.
///
/// The returned closure area is a lower
/// bound for closure qualification, not a surface-area measurement. Curved-u
/// quadrature, trim recovery, knot splitting and the work budget are retained.
/// Other faces return `None` so callers keep their ordinary integration.
///
/// # Errors
/// The geometry/reference errors of [`integrate_face_fixed_about`].
pub fn integrate_ruled_guard_volume_about(
    topo: &Topology,
    face: FaceId,
    order: usize,
    reference: Point3,
) -> Result<Option<RuledGuardVolumeTerm>, CheckError> {
    let FaceSurface::Nurbs(surface) = topo.face(face)?.surface() else {
        return Ok(None);
    };
    if surface.degree_v() != 1
        || interior_knots(surface.knots_v(), surface.domain_v()).is_empty()
        // A repeated interior degree-one knot permits a discontinuity: its
        // right endpoint would not be the preceding generator's endpoint.
        || surface.knots_v().windows(2).any(|w| w[0].partial_cmp(&w[1]) == Some(std::cmp::Ordering::Equal)
            && w[0] > surface.domain_v().0 && w[0] < surface.domain_v().1)
        || !surface
            .weights()
            .iter()
            .flatten()
            .all(|&w| w.is_finite() && w > 0.0)
    {
        return Ok(None);
    }
    if !reference.0.into_iter().all(f64::is_finite) {
        return Err(CheckError::IntegrationFailed(
            "integration reference point must be finite".into(),
        ));
    }
    let flux = Cell::new(None);
    let term = integrate_face_impl(
        false,
        topo,
        face,
        IntegrationRule {
            order,
            adaptive: None,
            knots: None,
            reference,
            moments: MomentRequest::VolumeAreaAndFlux,
            ruled_guard: true,
            flux: Some(&flux),
            cone_apex: None,
            boundary: None,
        },
    )?;
    Ok(Some(RuledGuardVolumeTerm {
        closure_area_lower_bound: term.area,
        volume: term.volume,
        vector_area: flux.get(),
    }))
}

/// Integrate a face's area with the same fixed quadrature and trim rule as
/// [`integrate_face`]. Parametric faces skip positional moments; planar faces
/// retain the shared exact boundary integrator.
///
/// A cylinder or cone face with a fitted (NURBS) trim, or a cone face with an
/// elliptic one, answers exactly [`integrate_face`]'s area: its boundary reading (`cylinder_green`,
/// `cone_green`) replaces the sampled trim only where the sampled area and
/// volume both agree with it, and that guard needs the volume, so such a face
/// is read with its moments.
///
/// # Errors
///
/// Returns the same topology, domain, and integration errors as
/// [`integrate_face`] for the same face and order.
pub fn integrate_face_area(
    topo: &Topology,
    face_id: FaceId,
    gauss_order: usize,
) -> Result<f64, CheckError> {
    let rule = IntegrationRule {
        order: gauss_order,
        adaptive: None,
        knots: None,
        reference: Point3::new(0.0, 0.0, 0.0),
        moments: MomentRequest::Full,
        ruled_guard: false,
        flux: None,
        cone_apex: None,
        boundary: None,
    };
    if has_fitted_curved_trim(topo.face(face_id)?, topo) {
        return Ok(integrate_face_impl(false, topo, face_id, rule)?.area);
    }
    Ok(integrate_face_impl(true, topo, face_id, rule)?.area)
}

/// The area of a trimmed NURBS face, read on its own boundary.
///
/// It is good to about `1e-9` of itself, holes left out (see `nurbs_green`).
/// `None` where that reading is declined, and on a face that is its carrier's
/// whole patch, which has no trim to follow.
///
/// # Errors
///
/// Returns an error if an entity is missing or a boundary cannot be sampled.
pub fn nurbs_face_area_on_boundary(
    topo: &Topology,
    face_id: FaceId,
) -> Result<Option<f64>, CheckError> {
    if !matches!(topo.face(face_id)?.surface(), FaceSurface::Nurbs(_)) {
        return Ok(None);
    }
    let boundary = Cell::new(None);
    let reading = integrate_face_impl(
        true,
        topo,
        face_id,
        IntegrationRule {
            order: 1,
            adaptive: None,
            knots: None,
            reference: Point3::new(0.0, 0.0, 0.0),
            moments: MomentRequest::BoundaryArea,
            ruled_guard: false,
            flux: None,
            cone_apex: None,
            boundary: Some(&boundary),
        },
    )?;
    Ok(boundary.get().is_some().then_some(reading.area))
}

/// Whether `face` is a cylinder or cone face with a fitted (NURBS) trim, a
/// cone face with an elliptic one, a sphere face with a trim read at its
/// projection, or a ring-torus face with a trim that is neither a parallel nor
/// a meridian: the faces whose moment readings take their boundary
/// (`cylinder_green`, `cone_green`, `sphere_green`, `torus_green`) with a
/// certificate, where a sampled reading chords the trim.
/// Unreadable wires and edges answer `false`; the integrator reports them.
pub(crate) fn has_fitted_curved_trim(face: &Face, topo: &Topology) -> bool {
    if let FaceSurface::Torus(torus) = face.surface() {
        return torus_green::has_curved_trim(topo, face, torus);
    }
    if let FaceSurface::Sphere(sphere) = face.surface() {
        return sphere_green::has_fitted_trim(topo, face, sphere);
    }
    let on_cone = matches!(face.surface(), FaceSurface::Cone(_));
    if !on_cone && !matches!(face.surface(), FaceSurface::Cylinder(_)) {
        return false;
    }
    let curved = |curve: &EdgeCurve| {
        matches!(curve, EdgeCurve::NurbsCurve(_)) || (on_cone && cone_green::is_curved(curve))
    };
    std::iter::once(face.outer_wire())
        .chain(face.inner_wires().iter().copied())
        .any(|wire| {
            topo.wire(wire).is_ok_and(|wire| {
                wire.edges().iter().any(|oriented| {
                    topo.edge(oriented.edge())
                        .is_ok_and(|edge| curved(edge.curve()))
                })
            })
        })
}

/// Area of a planar face from its Green's-theorem boundary moments, or
/// `None` where that exact path declines.
///
/// It declines a face that is not planar, a degenerate boundary, a NURBS
/// edge whose spans the adaptive rule cannot certify, or inner loops whose
/// nesting cannot be certified (see [`super::loop_nesting`]). Unlike
/// [`integrate_face_area`] it never substitutes the chord polygon, so a
/// caller keeps its own fallback.
///
/// # Errors
///
/// Returns topology and edge-domain errors.
pub fn planar_face_exact_area(topo: &Topology, face_id: FaceId) -> Result<Option<f64>, CheckError> {
    let FaceSurface::Plane { normal, .. } = topo.face(face_id)?.surface() else {
        return Ok(None);
    };
    let Ok(normal) = normal.normalize() else {
        return Ok(None);
    };
    match integrate_planar_face_exact(topo, face_id, normal, Point3::new(0.0, 0.0, 0.0)) {
        Ok(contribution) => Ok(contribution.map(|contribution| contribution.area)),
        // Uncertified nesting is a decline here: the caller's fallback
        // measures the face on its mesh.
        Err(CheckError::UndecidedLoopNesting(_)) => Ok(None),
        Err(error) => Err(error),
    }
}

/// Area of a cylinder, cone, sphere or torus face by exact boundary
/// integrals, with quadrature as the fallback.
///
/// Where the reduction does not qualify, this is [`integrate_face_area`] at
/// `fallback_order`.
///
/// The area element of these surfaces depends on one parameter only, so
/// Green's theorem turns the trimmed area into a line integral of the edges'
/// own curves: exact on iso-parametric lines and circles and converged to
/// rounding by adaptive Gauss–Legendre panels elsewhere, with no trim
/// chording. Holes, seams, reversed faces and regions that contain a sphere
/// pole or the cone apex are covered; a boundary through a pole or the apex,
/// a wire that winds around a torus tube, a hyperbolic or parabolic edge,
/// an inconsistently wound loop or any other doubt keeps the quadrature.
/// The reduction answers a positive area; the fallback answers what
/// [`integrate_face_area`] does, so callers take the absolute value.
///
/// # Errors
///
/// Returns the topology errors of the reduction, or the errors of
/// [`integrate_face_area`] when it falls back.
pub fn analytic_face_area(
    topo: &Topology,
    face_id: FaceId,
    fallback_order: usize,
) -> Result<f64, CheckError> {
    if let Some(area) = boundary_face_area(topo, face_id)? {
        return Ok(area);
    }
    integrate_face_area(topo, face_id, fallback_order)
}

/// The exact boundary reduction behind [`analytic_face_area`] alone.
///
/// The area of a cylinder, cone, sphere or torus face, or `None` where the
/// reduction does not qualify and [`analytic_face_area`] would fall back to
/// the quadrature. Like [`planar_face_exact_area`], it never substitutes a
/// quadrature, so a caller can tell the two readings apart.
///
/// # Errors
///
/// Returns the topology errors of the reduction.
pub fn boundary_face_area(topo: &Topology, face_id: FaceId) -> Result<Option<f64>, CheckError> {
    if !matches!(
        topo.face(face_id)?.surface(),
        FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
    ) {
        return Ok(None);
    }
    boundary_area::analytic_face_area(topo, face_id)
}

/// The exact area of the ball on the left of a sphere face's only loop, looking
/// down the sphere's outward normal.
///
/// `None` for any other face and where the reduction does not qualify.
/// [`analytic_face_area`] reads one such loop with nothing to tell which side
/// of it the face lies on; a caller that knows the side reads it off this, or
/// off the rest of the ball.
///
/// # Errors
///
/// Returns the topology errors of the reduction.
pub fn ball_area_left_of_loop(topo: &Topology, face_id: FaceId) -> Result<Option<f64>, CheckError> {
    boundary_area::ball_area_left_of_loop(topo, face_id)
}

/// Whether a face of a cylinder or a cone lies left of its stored loops looking
/// down its surface's normal; `None` where that is not clear.
pub(crate) fn wall_lies_left(topo: &Topology, face_id: FaceId) -> Result<Option<bool>, CheckError> {
    boundary_area::wall_lies_left(topo, face_id)
}

/// Integrate a face with the validated numerical controls in [`PropertiesOptions`].
///
/// See that type for the supported adaptive domain and the distinction between
/// quadrature convergence and sampled boundary error. All contribution components
/// participate in convergence, even when a caller needs only area or volume.
///
/// # Errors
///
/// Returns [`CheckError::IntegrationFailed`] for invalid options, non-finite
/// integrals, or a refinement request the depth or work budget cannot meet.
/// Also propagates missing topology and geometry errors.
pub fn integrate_face_with_options(
    topo: &Topology,
    face_id: FaceId,
    options: &PropertiesOptions,
) -> Result<FaceContribution, CheckError> {
    integrate_face_about(topo, face_id, options, Point3::new(0.0, 0.0, 0.0))
}

/// [`integrate_face_with_options`] with every positional integrand taken
/// about `reference` instead of the world origin.
///
/// The volume, first-moment and second-moment integrands are polynomials in
/// the position `P`. About the origin, a face far from it carries terms of
/// order |P|·L², |P|²·L² and |P|³·L² that a closed body cancels down to its
/// L³, L⁴ and L⁵ answers, and the round-off and quadrature error of the large
/// terms survive the cancellation: a 1e-3 frustum 1.5e4 lengths away read its
/// inertia tensor several times off (B58). Integrating `P − reference` for a
/// reference on or near the body keeps every term at the body's own scale.
///
/// Summed over a closed body the volume is the same about any reference, and
/// the first moments about `reference` are the origin moments less
/// `reference` times the volume. Callers shift the centroid back by
/// `reference`; see [`super::solid_properties`].
///
/// # Errors
///
/// As [`integrate_face_with_options`], plus a non-finite `reference`.
pub fn integrate_face_about(
    topo: &Topology,
    face_id: FaceId,
    options: &PropertiesOptions,
    reference: Point3,
) -> Result<FaceContribution, CheckError> {
    integrate_face_for_request(topo, face_id, options, reference, MomentRequest::Full)
}

/// Signed volume about `reference`, using the same trim, Gauss points and
/// convergence criteria as [`integrate_face_about`].
///
/// A fixed-rule NURBS reading omits the area, vector area and moments at each abscissa.
///
/// # Errors
///
/// Returns the same invalid-input and integration errors as [`integrate_face_about`].
pub fn integrate_face_volume_about(
    topo: &Topology,
    face_id: FaceId,
    options: &PropertiesOptions,
    reference: Point3,
) -> Result<f64, CheckError> {
    Ok(integrate_face_for_request(
        topo,
        face_id,
        options,
        reference,
        MomentRequest::SignedVolume,
    )?
    .volume)
}

fn integrate_face_for_request(
    topo: &Topology,
    face_id: FaceId,
    options: &PropertiesOptions,
    reference: Point3,
    request: MomentRequest,
) -> Result<FaceContribution, CheckError> {
    options.validate()?;
    if ![reference.x(), reference.y(), reference.z()]
        .iter()
        .all(|c| c.is_finite())
    {
        return Err(CheckError::IntegrationFailed(
            "integration reference point must be finite".into(),
        ));
    }
    let mut rule = IntegrationRule {
        order: options.gauss_order,
        adaptive: Some(options),
        knots: None,
        reference,
        moments: MomentRequest::Full,
        ruled_guard: false,
        flux: None,
        cone_apex: None,
        boundary: None,
    };
    if request == MomentRequest::SignedVolume
        && rule.requested_refinement().is_none()
        && matches!(topo.face(face_id)?.surface(), FaceSurface::Nurbs(_))
    {
        rule.moments = request;
    }
    integrate_face_impl(false, topo, face_id, rule)
}

/// The cone face's reading on its own boundary when it qualifies (see
/// `cone_green`), else `sampled`, under the cylinder's guard: the boundary
/// reading replaces the sampled one only where both agree to the sampling
/// error. Faces with only straight trims (rulings and circles about the axis),
/// area-only readings and explicit refinement requests keep the sampled
/// reading unchanged.
fn cone_boundary_or_sampled<const AREA_ONLY: bool>(
    topo: &Topology,
    face: &Face,
    cone: &remus_math::surfaces::ConicalSurface,
    rule: IntegrationRule<'_>,
    sign: f64,
    sampled: FaceContribution,
) -> Result<FaceContribution, CheckError> {
    if rule.requested_refinement().is_none()
        && let Some(reading) = cone_green::integrate::<AREA_ONLY>(topo, face, cone, &rule, sign)?
        && reads_sampled_region(&reading.contribution, &sampled)
    {
        rule.record_boundary_reading(reading.flux, reading.fitted);
        return Ok(reading.contribution);
    }
    Ok(sampled)
}

/// Whether a boundary integral measures the region the trim reader sampled:
/// a disagreement past the sampling error keeps the established region.
/// Both readings are about one reference.
fn reads_sampled_region(exact: &FaceContribution, sampled: &FaceContribution) -> bool {
    let scale = sampled.area.max(f64::MIN_POSITIVE);
    (exact.area - sampled.area).abs() <= 1e-3 * scale
        && (exact.volume - sampled.volume).abs()
            <= 1e-3 * sampled.volume.abs().max(scale * scale.sqrt())
}

/// Whether the face integrator measures a spherical band between native
/// circles or between a two-arc boundary and a strictly interior circle.
///
/// # Errors
///
/// Returns an error for missing topology or an invalid edge trim.
#[doc(hidden)]
pub fn is_circular_sphere_band(topo: &Topology, face_id: FaceId) -> Result<bool, CheckError> {
    let face = topo.face(face_id)?;
    let FaceSurface::Sphere(sphere) = face.surface() else {
        return Ok(false);
    };
    Ok(
        sphere_circular_band::Band::read(topo, face, sphere)?.is_some()
            || sphere_circular_band::has_holed_lens(topo, face, sphere),
    )
}

// Share the face and trim setup between area and moment requests. Only
// specialize the numerical routines below, so the sample loops still know
// at compile time which accumulators they need.
#[inline(never)]
fn integrate_face_impl(
    area_only: bool,
    topo: &Topology,
    face_id: FaceId,
    rule: IntegrationRule<'_>,
) -> Result<FaceContribution, CheckError> {
    let face = topo.face(face_id)?;
    let mut partition_samples = None;
    let mut cylinder_guard = false;
    let mut project_sections = false;
    let mut over_budget = None;
    if !matches!(face.surface(), FaceSurface::Plane { .. }) {
        // Extent and UV bounds sample curves before trim construction.
        if let Err(error) = check_trim_point_budget(topo, face) {
            // Retain historical quadrature arithmetic for every face already
            // inside the sample budget. Exact native domains only recover
            // representation fragmentation that the old budget rejects.
            if let FaceSurface::Sphere(sphere) = face.surface() {
                if let Some(v_range) = sphere_latitude::domain(topo, face, sphere)? {
                    return by_area_mode!(
                        area_only,
                        AREA_ONLY,
                        integrate_parametric::<_, AREA_ONLY>(
                            sphere,
                            (0.0, std::f64::consts::TAU),
                            v_range,
                            rule,
                            if face.is_reversed() { -1.0 } else { 1.0 },
                            &UvTrim::new(None, &[], &[], true),
                            PatchScale::ANGULAR,
                        )
                    );
                }
                partition_samples = sphere_latitude::partition_samples(topo, face, sphere)?;
                // The equator coalescer leaves tilted small circles split.
                // Integrate the outer arcs and any qualified inner circle
                // directly, regardless of the number of edge partitions.
                if partition_samples.is_none()
                    && let Some(exact) = sphere_circular_band::circular_patch(
                        topo,
                        face,
                        sphere,
                        rule,
                        if face.is_reversed() { -1.0 } else { 1.0 },
                        area_only,
                    )
                {
                    return Ok(exact);
                }
                if partition_samples.is_none()
                    && let Some(exact) =
                        sphere_boundary_reading(topo, face_id, sphere, rule, false)?
                {
                    return Ok(exact);
                }
            }
            if let FaceSurface::Torus(torus) = face.surface()
                && !area_only
                && let Some(exact) = torus_boundary_reading(topo, face_id, torus, rule, false)?
            {
                return Ok(exact);
            }
            // A full-turn cylinder band whose rims arrive in many arcs (a
            // collar beside flush gear teeth, its rim split at every tip)
            // is the same rectangle in (u, v) as one bounded by two closed
            // circles: integrate that domain, with no trim to sample.
            if let FaceSurface::Cylinder(cylinder) = face.surface()
                && let Some(v_range) = cylinder_band_domain(topo, face, cylinder)?
            {
                return by_area_mode!(
                    area_only,
                    AREA_ONLY,
                    integrate_parametric::<_, AREA_ONLY>(
                        cylinder,
                        (0.0, std::f64::consts::TAU),
                        v_range,
                        rule,
                        if face.is_reversed() { -1.0 } else { 1.0 },
                        &UvTrim::new(None, &[], &[], true),
                        PatchScale::ANGULAR,
                    )
                );
            }
            // A cylinder section can arrive in many short elliptic arcs.
            // Budget those by half-turns for the independent UV guard only:
            // every conic step is at most TAU / TRIM_SAMPLES for a section
            // of at most one turn. The returned Green integral still reads
            // every edge over its own domain at the original orders.
            // Explicit refinement must still integrate the requested domain.
            if let FaceSurface::Cylinder(cylinder) = face.surface()
                && rule.requested_refinement().is_none()
                && is_trim_budget_error(&error)
            {
                trim_point_budget(topo, face, true)?;
                project_sections = cylinder_green::check_sections(topo, face, cylinder)?;
                cylinder_guard = true;
            } else if matches!(face.surface(), FaceSurface::Nurbs(_))
                && rule.requested_refinement().is_none()
                && !rule.ruled_guard
                && is_trim_budget_error(&error)
                && trim_points(topo, face)? <= MAX_FOLLOWED_POINTS
            {
                // The budget is the trimmed rule's, whose work grows with the
                // points times the cells. Read on its own boundary the face
                // costs a few evaluations for each.
                over_budget = Some(error);
            } else if partition_samples.is_none() {
                return Err(error);
            }
        }
    }
    let reversed = face.is_reversed();
    let sign = if reversed { -1.0 } else { 1.0 };

    match face.surface() {
        FaceSurface::Plane { normal, .. } => {
            crate::perf::bump_planar_face_integration();
            let effective_normal = if reversed { -*normal } else { *normal };
            let (contribution, fan) =
                integrate_planar_face(topo, face_id, effective_normal, rule.reference)?;
            // The chord polygon's reading does not depend on the order, so a
            // caller that qualifies it gets a bound on its chord error instead.
            if fan && let Some(sink) = rule.boundary {
                sink.set(Some(ReadingCertificate::PlanarFan(fan_bound::fan_bound(
                    topo, face_id,
                )?)));
            }
            // Both planar paths integrate `(P − reference) · n̂` against the
            // unit effective normal over a region of `area` (the closed form
            // reads `n̂ · ∫(P − reference) dA`, the fan `n̂ · centroid · area`),
            // so the vector area of exactly what they measured is `n̂ · area`.
            if let Ok(unit) = effective_normal.normalize() {
                rule.record_flux(unit * contribution.area);
            }
            Ok(contribution)
        }
        FaceSurface::Cylinder(s) => {
            let full = (
                (0.0, std::f64::consts::TAU),
                face_boundary_v_extent(topo, face_id, s)?,
            );
            let project = |p| s.project_point(p);
            let (outer, holes) = if cylinder_guard {
                let polygon = |wire| crate::util::cylinder_guard_polygon(topo, wire, TRIM_SAMPLES);
                let outer = polygon(face.outer_wire())?;
                let holes = face
                    .inner_wires()
                    .iter()
                    .copied()
                    .map(polygon)
                    .collect::<Result<Vec<_>, _>>()?;
                (Some(outer), Some(holes))
            } else {
                (None, None)
            };
            let ((u_range, v_range), outline) = face_uv_bounds_with_outline(
                topo,
                face_id,
                &project,
                true,
                false,
                full,
                outer
                    .as_ref()
                    .map(|(pts, corners)| (pts.as_slice(), corners.as_slice())),
                None,
            )?;
            let (uv, _) = build_face_uv_with_holes(
                topo,
                face_id,
                &project,
                outline,
                true,
                false,
                if cylinder_guard {
                    WrappingHoles::GuardedBands
                } else {
                    WrappingHoles::Bands
                },
                holes.as_deref(),
                None,
            )?;
            // Fixed cylinder rows can share their normal and any proven
            // constant density. Each quadrature weight still contributes in
            // its original order (see `cylinder_row_tests`).
            #[cfg(target_arch = "wasm32")]
            let sampled = by_area_mode!(
                area_only,
                AREA_ONLY,
                integrate_cylinder_with_trimming::<_, AREA_ONLY>(
                    s,
                    u_range,
                    v_range,
                    rule,
                    sign,
                    &uv,
                    PatchScale::ANGULAR,
                    None,
                )
            );
            #[cfg(not(target_arch = "wasm32"))]
            let sample = |moments| {
                let rule = IntegrationRule { moments, ..rule };
                // Fixed volume probes need all three of area, volume and
                // vector area, even when the boundary reading disagrees.
                // The row sampler supplies all three in the original order.
                if rule.moments == MomentRequest::VolumeAreaAndFlux {
                    return integrate_cylinder_with_trimming::<_, false>(
                        s,
                        u_range,
                        v_range,
                        rule,
                        sign,
                        &uv,
                        PatchScale::ANGULAR,
                        None,
                    );
                }
                by_area_mode!(
                    area_only,
                    AREA_ONLY,
                    integrate_with_trimming::<_, AREA_ONLY>(
                        s,
                        u_range,
                        v_range,
                        rule,
                        sign,
                        &uv,
                        PatchScale::ANGULAR,
                    )
                )
            };
            // A face trimmed only by exact curves integrates exactly on its
            // own boundary (see `cylinder_green`). The sampled reading stays
            // the guard: the exact one replaces it only where both agree to
            // the sampling error, so a boundary this path misreads can never
            // move a result by more than that.
            //
            // Explicit refinement controls keep the quadrature they asked for
            // (their accuracy is part of the options contract).
            #[cfg(target_arch = "wasm32")]
            let sampled = sampled?;
            if rule.requested_refinement().is_none()
                && let Some(reading) = by_area_mode!(
                    area_only,
                    AREA_ONLY,
                    if project_sections {
                        // The exact-trim cache has no projection mode.
                        cylinder_green::integrate_boundary(
                            topo, face, s, &rule, sign, AREA_ONLY, true,
                        )
                    } else {
                        cylinder_green::integrate::<AREA_ONLY>(topo, face, s, &rule, sign)
                    }
                )?
            {
                #[cfg(not(target_arch = "wasm32"))]
                if !area_only
                    && rule.adaptive.is_some()
                    && rule.order == 8
                    && cylinder_rectangle_agrees(
                        topo,
                        face,
                        s,
                        &uv,
                        (u_range, v_range),
                        rule.reference,
                        sign,
                        &reading.contribution,
                    )
                {
                    rule.record_boundary_reading(reading.flux, reading.fitted);
                    return Ok(reading.contribution);
                }
                // Only the sampled area and volume guard a full boundary
                // reading. For native properties calls defer the remaining
                // moments until disagreement. Fixed probes already request
                // only what they need. Explicit refinement keeps its rule.
                #[cfg(not(target_arch = "wasm32"))]
                let guard_only = !area_only
                    && rule.adaptive.is_some()
                    // Only these branches always split the domain. A rectangular
                    // adaptive solve already computes every moment, even when
                    // the caller requested only the two guard values.
                    && matches!(
                        trimmed_branch(&uv, false),
                        TrimmedBranch::Boundary | TrimmedBranch::Strands | TrimmedBranch::WiderThanOneTurn(_)
                    );
                #[cfg(not(target_arch = "wasm32"))]
                let sampled = if guard_only && s.axis().0.iter().filter(|&&v| v != 0.).count() > 1 {
                    // The sampled guard never supplies the returned flux. A
                    // disagreement below re-reads the full rule as before.
                    with_trimmed_domain((u_range, v_range), &uv, None, &|(u, v), trim| {
                        integrate_cylinder_guard::<false>(
                            s,
                            u,
                            v,
                            IntegrationRule {
                                moments: MomentRequest::VolumeAreaAndFlux,
                                flux: None,
                                ..rule
                            },
                            sign,
                            trim,
                            PatchScale::ANGULAR,
                        )
                    })?
                } else {
                    // Aligned cylinders already replay a constant row efficiently.
                    sample(if guard_only {
                        MomentRequest::VolumeAreaAndFlux
                    } else {
                        rule.moments
                    })?
                };
                let exact = reading.contribution;
                let scale = sampled.area.max(f64::MIN_POSITIVE);
                let agrees = (exact.area - sampled.area).abs() <= 1e-3 * scale
                    && (area_only
                        || (exact.volume - sampled.volume).abs()
                            <= 1e-3 * sampled.volume.abs().max(scale * s.radius()));
                if agrees {
                    if !area_only {
                        rule.record_boundary_reading(reading.flux, reading.fitted);
                    }
                    return Ok(exact);
                }
                #[cfg(not(target_arch = "wasm32"))]
                if !guard_only && !cylinder_guard {
                    return Ok(sampled);
                }
            }
            // No fallback to the guard grid. Keep the original refusal on
            // disagreement or when any boundary certificate is unavailable.
            if cylinder_guard {
                return Err(trim_budget_error());
            }
            #[cfg(not(target_arch = "wasm32"))]
            let sampled = sample(rule.moments)?;
            Ok(sampled)
        }
        FaceSurface::Cone(carrier) => {
            // Every reading below charts the face at `v > 0`: a face below
            // its carrier's apex is read on the reversed-axis carrier, where
            // it lies above it (see `upper_nappe_cone`).
            let upper = upper_nappe_cone(topo, face_id, carrier)?;
            let s = upper.as_ref().unwrap_or(carrier);
            let rule = IntegrationRule {
                cone_apex: Some(s.apex()),
                ..rule
            };
            // A cone's boundary extent alone under-spans a pointed face: the
            // apex (v = 0) is an interior singular point, not a wire vertex,
            // so a face bounded by one rim (and any holes) reaches it without
            // any edge saying so. Include the apex in the full domain; a
            // two-rim band still gets its own bounded range below, and a
            // full-revolution hole clips the cap short of the apex the way a
            // drilled tunnel's rim does on a sphere.
            let extent = face_boundary_v_extent(topo, face_id, s)?;
            let full = (
                (0.0, std::f64::consts::TAU),
                (extent.0.min(0.0), extent.1.max(0.0)),
            );
            let ((u_range, v_range), outline) =
                face_uv_bounds(topo, face_id, &|p| s.project_point(p), true, false, full)?;
            let mut uv = build_face_uv(
                topo,
                face_id,
                |p| s.project_point(p),
                outline.clone(),
                true,
                false,
                true,
            )?;
            // A trim that is no parallel (a spline, or an oblique section's
            // conic) reaching a wire through the apex: the second unwrap
            // below also collapses the pole segment of a cap a winding
            // section cuts off a pointed cone, its seam run out to the apex
            // and back, and integrates the band on the other side of it.
            let polar_notch = topo.wire(face.outer_wire())?.edges().iter().any(|oe| {
                topo.edge(oe.edge()).is_ok_and(|e| {
                    matches!(
                        e.curve(),
                        EdgeCurve::NurbsCurve(_)
                            | EdgeCurve::Ellipse(_)
                            | EdgeCurve::Hyperbola(_)
                            | EdgeCurve::Parabola(_)
                    )
                })
            }) && topo.wire(face.outer_wire())?.edges().iter().any(|oe| {
                topo.edge(oe.edge()).is_ok_and(|e| {
                    [e.start(), e.end()].iter().any(|&v| {
                        topo.vertex(v)
                            .is_ok_and(|v| (v.point() - s.apex()).length() <= v.tolerance())
                    })
                })
            });
            let sector = crate::util::cone_sector_walk(topo, face)?;
            // How far off the apex the ends of a sector's rulings stand there.
            let mut apex_reach = 0.0_f64;
            if let Some([first, .., last]) = sector.as_deref() {
                for vertex in [
                    first.oriented_start(topo.edge(first.edge())?),
                    last.oriented_end(topo.edge(last.edge())?),
                ] {
                    let distance = (topo.vertex(vertex)?.point() - s.apex()).length();
                    apex_reach = apex_reach.max(distance);
                }
            }
            // Keep the apex as a pole segment in this single chart. A second
            // shortest-step unwrap collapses that segment and integrates the
            // whole rectangular cone band, including the side-wall notch.
            if polar_notch || sector.is_some() {
                if let Some(polar) = outline.and_then(|mut outline| {
                    // Far from the origin the apex vertex projects to it only
                    // to rounding, which can pass the share of the face's
                    // size the pole is read within.
                    for point in &mut outline.points {
                        if point.1.abs() <= apex_reach {
                            point.1 = 0.0;
                        }
                    }
                    crate::classify::boundary::insert_pole_segments(
                        &outline.points,
                        0.0,
                        Some(std::f64::consts::TAU),
                    )
                }) {
                    uv.boundary = UvLoop::new(
                        polar.into_iter().map(|(u, v)| Point2::new(u, v)).collect(),
                        false,
                        false,
                    );
                    uv.u_periodic = false;
                    let lo = uv
                        .boundary
                        .points
                        .iter()
                        .map(|p| p.x())
                        .fold(f64::INFINITY, f64::min);
                    let hi = uv
                        .boundary
                        .points
                        .iter()
                        .map(|p| p.x())
                        .fold(f64::NEG_INFINITY, f64::max);
                    // The window no longer wraps: bring each hole into it.
                    uv.align_pockets_u((lo, hi));
                    let sampled = by_area_mode!(
                        area_only,
                        AREA_ONLY,
                        integrate_parametric::<_, AREA_ONLY>(
                            s,
                            (lo, hi),
                            v_range,
                            rule,
                            sign,
                            &UvTrim::boundary_of(&uv),
                            PatchScale::ANGULAR,
                        )
                    )?;
                    return by_area_mode!(
                        area_only,
                        AREA_ONLY,
                        cone_boundary_or_sampled::<AREA_ONLY>(topo, face, s, rule, sign, sampled,)
                    );
                }
                return Err(CheckError::IntegrationFailed(
                    "unresolved apex chart".into(),
                ));
            }
            uv.hole_vs = full_revolution_hole_vs(topo, face_id, s);
            // A seam built of separate edges still reaches the apex, whose
            // projection has no longitude of its own: such an outer wire is a
            // rim joined to a seam, never a strand (`define_trimmed_integrator`).
            let reach = face_boundary_v_extent(topo, face_id, s)
                .map_or(0.0, |(lo, hi)| lo.abs().max(hi.abs()));
            for oriented in topo.wire(face.outer_wire())?.edges() {
                let edge = topo.edge(oriented.edge())?;
                for vertex in [edge.start(), edge.end()] {
                    let vertex = topo.vertex(vertex)?;
                    if (vertex.point() - s.apex()).length() <= vertex.tolerance().max(1e-9 * reach)
                    {
                        uv.seamless_outer = false;
                    }
                }
            }
            let sampled = by_area_mode!(
                area_only,
                AREA_ONLY,
                integrate_with_trimming_to_pole::<_, AREA_ONLY>(
                    s,
                    u_range,
                    v_range,
                    rule,
                    sign,
                    &uv,
                    PatchScale::ANGULAR,
                    Some(0.0),
                )
            )?;
            by_area_mode!(
                area_only,
                AREA_ONLY,
                cone_boundary_or_sampled::<AREA_ONLY>(topo, face, s, rule, sign, sampled)
            )
        }
        FaceSurface::Sphere(s) => {
            if let Some(band) = sphere_circular_band::Band::read(topo, face, s)? {
                return Ok(by_area_mode!(
                    area_only,
                    AREA_ONLY,
                    band.integrate::<AREA_ONLY>(s, rule, sign)
                ));
            }
            // A face bounded by latitudes and meridians of one frame is read
            // on its exact polygon there, poles included (#2303).
            if partition_samples.is_none()
                && let Some(exact) = by_area_mode!(
                    area_only,
                    AREA_ONLY,
                    sphere_iso_trim::integrate::<AREA_ONLY>(topo, face, s, rule, sign)
                )?
            {
                return Ok(exact);
            }
            // A partition already within budget after coalescing may
            // still be a circular patch. Read its native arcs directly.
            if let Some(exact) =
                sphere_circular_band::circular_patch(topo, face, s, rule, sign, area_only)
            {
                return Ok(exact);
            }
            if let Some(exact) =
                sphere_boundary_reading(topo, face_id, s, rule, partition_samples.is_none())?
            {
                return Ok(exact);
            }
            let framed = sphere_polar_frame(topo, face, s)?;
            integrate_sphere_trim(
                area_only,
                topo,
                face_id,
                framed.as_ref().unwrap_or(s),
                rule,
                sign,
                partition_samples.as_ref(),
            )
        }
        FaceSurface::Torus(s) => {
            if !area_only
                && let Some(reading) = torus_boundary_reading(topo, face_id, s, rule, true)?
            {
                return Ok(reading);
            }
            integrate_torus_sampled(area_only, topo, face_id, s, rule, sign)
        }
        FaceSurface::Nurbs(s) => {
            let rule = IntegrationRule {
                knots: Some((s.knots_u(), s.knots_v())),
                ..rule.compatibility()
            };
            let full = (s.domain_u(), s.domain_v());
            let declined = || Ok(Accumulator::default().finish(1.0));
            let boundary_alone = rule.moments == MomentRequest::BoundaryArea;
            // A complete polar cap has a single rim. Projected alone, it
            // encloses zero UV area and omits every point towards the pole.
            if natural_rectangle::is_complete(topo, face_id, s)?
                || crate::nurbs_cap::is_complete(topo, face_id, s)
            {
                if boundary_alone {
                    return declined();
                }
                return by_area_mode!(
                    area_only,
                    AREA_ONLY,
                    integrate_parametric::<_, AREA_ONLY>(
                        s,
                        full.0,
                        full.1,
                        rule,
                        sign,
                        &UvTrim::new(None, &[], &[], true),
                        PatchScale {
                            u: knot_axis_patch_scale(s.knots_u(), full.0),
                            v: knot_axis_patch_scale(s.knots_v(), full.1),
                        },
                    )
                );
            }
            // A face whose outer wire runs exactly along its carrier's four
            // iso sides (a gear or thread flank, a twisted or tapered
            // extrusion's side), or a band closed in one direction between
            // two whole rims and one seam (an in-place helical sweep), is its
            // whole parameter rectangle too. The trimmed rule below would
            // break `u` at every vertex of the projected outline instead,
            // most of them slivers where the projected rails repeat one `u`:
            // 77 breaks on a spur flank, up to 544 on a twisted one.
            // Integrate the rectangle with no trim, keeping at least the `u`
            // resolution the outline gave (see
            // [`ISO_BOUNDED_U_CELLS_PER_SPAN`]).
            if natural_rectangle::iso_bounded_is_complete(topo, face_id, s)?
                || natural_rectangle::periodic_band_is_complete(topo, face_id, s)?
            {
                if boundary_alone {
                    return declined();
                }
                let spans_u = interior_knots(s.knots_u(), full.0).len() + 1;
                return by_area_mode!(
                    area_only,
                    AREA_ONLY,
                    integrate_parametric::<_, AREA_ONLY>(
                        s,
                        full.0,
                        full.1,
                        rule,
                        sign,
                        &UvTrim::new(None, &[], &[], true).with_min_u_cells(
                            spans_u
                                .saturating_mul(ISO_BOUNDED_U_CELLS_PER_SPAN)
                                .min(TRIM_SAMPLES),
                        ),
                        PatchScale {
                            u: knot_axis_patch_scale(s.knots_u(), full.0),
                            v: knot_axis_patch_scale(s.knots_v(), full.1),
                        },
                    )
                );
            }
            // The trimmed rule reads poles at the ends of `v`. A carrier with
            // one at an end of `u` is the same surface with its parameters
            // exchanged, its normal the other way round.
            let exchanged = (!rule.ruled_guard)
                .then(|| exchanged_for_u_poles(s))
                .flatten();
            let (s, sign) = exchanged.as_ref().map_or((s, sign), |t| (t, -sign));
            let rule = IntegrationRule {
                knots: Some((s.knots_u(), s.knots_v())),
                ..rule
            };
            let full = (s.domain_u(), s.domain_v());
            let closed = closed_carrier(topo, face, s)?;
            let projector = match &closed {
                Some(closed) => NurbsTrimProjector::audited(s, closed.stated),
                None => NurbsTrimProjector::new(s),
            };
            let project = nurbs_trim_projection(&projector);
            // A trim through a pole reaches it at no one `u`: read it at the
            // pole's `v`, and run the outline along the pole's whole side.
            let poles = NurbsPoles::new(topo, face, s)?;
            let project = |p: Point3| {
                let (u, v) = project(p);
                (u, poles.pole_v(p).unwrap_or(v))
            };
            let (((u_range, v_range), mut outline), walked) =
                nurbs_trimmed_bounds(topo, face_id, s, &project)?;
            if let Some(outline) = &mut outline {
                poles.open(outline);
            }
            if rule.requested_refinement().is_none() && !rule.ruled_guard && boundary_enabled() {
                let halfway = std::cell::OnceCell::new();
                let between = |a: (f64, f64), b: (f64, f64)| {
                    let projector =
                        halfway.get_or_init(|| NurbsTrimProjector::audited(s, f64::INFINITY));
                    let (p, q) = (s.evaluate(a.0, a.1), s.evaluate(b.0, b.1));
                    nurbs_trim_projection(projector)(p + (q - p) * 0.5)
                };
                let sides = outline.as_ref().map_or(&[][..], |outline| &outline.sides);
                let traces = nurbs_traces(
                    topo,
                    (face_id, s),
                    closed.as_ref(),
                    &poles,
                    (&project, &between),
                    (walked, sides),
                )?;
                if let Some(traces) = traces.filter(|_| !projector.audit_failed()) {
                    let period = closed.as_ref().map_or([None; 2], |closed| closed.period);
                    let reading = by_area_mode!(
                        area_only,
                        AREA_ONLY,
                        nurbs_green::integrate::<AREA_ONLY>(topo, s, period, &traces, rule, sign)
                    )?;
                    if let Some(reading) = reading {
                        return Ok(reading);
                    }
                }
            }
            if boundary_alone {
                return declined();
            }
            if let Some(error) = over_budget {
                return Err(error);
            }
            let scale = PatchScale {
                u: knot_axis_patch_scale(s.knots_u(), full.0),
                v: knot_axis_patch_scale(s.knots_v(), full.1),
            };
            let lifted = match (&closed, &outline) {
                (Some(closed), Some(outline)) => {
                    // Points of a chord are off the carrier by its sagitta, so
                    // they are no part of the audit; any foot will do that they
                    // stand square to.
                    let halfway = std::cell::OnceCell::new();
                    let between = |a: (f64, f64), b: (f64, f64)| {
                        let projector =
                            halfway.get_or_init(|| NurbsTrimProjector::audited(s, f64::INFINITY));
                        let (p, q) = (s.evaluate(a.0, a.1), s.evaluate(b.0, b.1));
                        nurbs_trim_projection(projector)(p + (q - p) * 0.5)
                    };
                    let face = (face_id, s);
                    LiftedNurbsTrim::new(topo, face, outline, &project, &between, closed, full)?
                }
                _ => None,
            };
            if let Some(trim) = lifted.filter(|_| !projector.audit_failed()) {
                return by_area_mode!(
                    area_only,
                    AREA_ONLY,
                    trim.integrate::<AREA_ONLY>(s, rule, sign, scale)
                );
            }
            let uv = build_face_uv(
                topo,
                face_id,
                project,
                outline,
                s.is_periodic_u(),
                false,
                false,
            )?;
            by_area_mode!(
                area_only,
                AREA_ONLY,
                integrate_with_trimming::<_, AREA_ONLY>(
                    s, u_range, v_range, rule, sign, &uv, scale
                )
            )
        }
    }
}

/// Most a net's poles lie apart to count as one point: the linear tolerance
/// plus the rounding of the net's coordinates.
fn pole_reach(net: &[Vec<Point3>]) -> f64 {
    let size = net
        .iter()
        .flatten()
        .flat_map(|p| p.0)
        .fold(0.0_f64, |m, c| m.max(c.abs()));
    remus_math::tolerance::Tolerance::new().linear + 64.0 * f64::EPSILON * size
}

/// `s` with `u` and `v` exchanged, where an end of `u` is one point and no end
/// of `v` is (see [`NurbsPoles`], which reads poles at the ends of `v` only).
/// `None` for every other carrier, and for one closed in either direction.
fn exchanged_for_u_poles(s: &NurbsSurface) -> Option<NurbsSurface> {
    if s.is_periodic_u() || s.is_periodic_v() {
        return None;
    }
    let net = s.control_points();
    let (first, last) = (net.first()?, net.last()?);
    let reach = pole_reach(net);
    let one_point = |mut row: Box<dyn Iterator<Item = Point3> + '_>| {
        row.next()
            .is_some_and(|pole| row.all(|q| (q - pole).length() <= reach))
    };
    let columns = first.len();
    let column = |j: usize| net.iter().filter_map(move |row| row.get(j).copied());
    let along_v =
        one_point(Box::new(first.iter().copied())) || one_point(Box::new(last.iter().copied()));
    let along_u =
        one_point(Box::new(column(0))) || one_point(Box::new(column(columns.saturating_sub(1))));
    if !along_v || along_u {
        return None;
    }
    let weights = s.weights();
    NurbsSurface::new(
        s.degree_v(),
        s.degree_u(),
        s.knots_v().to_vec(),
        s.knots_u().to_vec(),
        (0..columns).map(|j| column(j).collect()).collect(),
        (0..columns)
            .map(|j| {
                weights
                    .iter()
                    .filter_map(|row| row.get(j).copied())
                    .collect()
            })
            .collect(),
    )
    .ok()
}

/// The poles of a NURBS carrier, and which trim points are read on one.
///
/// Scope: a pole here is an end of `v` whose whole row of the net is one
/// point (a surface of revolution's ends on its axis), on a carrier whose
/// `u` is not periodic. A periodic `u` keeps its own seam handling, and a
/// carrier with a collapsed end of `u` is read with its parameters exchanged
/// ([`exchanged_for_u_poles`]).
struct NurbsPoles {
    /// Each pole, with its `v`.
    poles: Vec<(Point3, f64)>,
    /// Distance within which any trim point is read on a pole, and on one
    /// of `ends`.
    tight: f64,
    /// The points the trim sampler lays down for the boundary's ends at a
    /// pole that state a looser tolerance, each with its pole's index.
    ends: Vec<(Point3, usize)>,
    /// The carrier's `u` domain: a chord from pole to pole runs along one
    /// of its ends.
    u_domain: (f64, f64),
}

impl NurbsPoles {
    /// A row counts as one point when its poles agree within the linear
    /// tolerance plus the rounding of the net's coordinates (`tight`), so a
    /// placed or transformed copy keeps its poles wherever it lies. Any trim
    /// point within `tight` of a pole is read on it.
    ///
    /// A boundary edge ending at a vertex that lies (within its own
    /// tolerance) on a pole may reach the pole only within the larger of
    /// the vertex's and the edge's stated tolerances. That reach is the
    /// end's own: the points the sampler lays down there (the vertex, and
    /// the edge's curve at that end of its trim) are read on the pole when
    /// they lie within it, and nothing else is, so a loose end moves no
    /// other corner or sample near either pole.
    fn new(topo: &Topology, face: &Face, s: &NurbsSurface) -> Result<Self, CheckError> {
        let net = s.control_points();
        let tight = pole_reach(net);
        let (v0, v1) = s.domain_v();
        let poles: Vec<(Point3, f64)> = match (net.first(), s.is_periodic_u()) {
            (Some(row), false) => [(0, v0), (row.len().saturating_sub(1), v1)]
                .into_iter()
                .filter_map(|(j, v)| {
                    let pole = *row.get(j)?;
                    net.iter()
                        .all(|r| r.get(j).is_some_and(|&q| (q - pole).length() <= tight))
                        .then_some((pole, v))
                })
                .collect(),
            _ => Vec::new(),
        };
        let mut ends = Vec::new();
        if !poles.is_empty() {
            for &wire in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
                for oriented in topo.wire(wire)?.edges() {
                    let edge = topo.edge(oriented.edge())?;
                    let (start, end) = (edge.start(), edge.end());
                    let (p, q) = (topo.vertex(start)?.point(), topo.vertex(end)?.point());
                    let trim = edge.strict_domain().ok();
                    for id in [start, end] {
                        let vertex = topo.vertex(id)?;
                        let stated = vertex.tolerance().max(edge.tolerance().unwrap_or(0.0));
                        for (k, pole) in poles.iter().enumerate() {
                            if (vertex.point() - pole.0).length() > tight + vertex.tolerance() {
                                continue;
                            }
                            // Match the wire sampler's positional choice. A conic
                            // can run opposite to the stored vertex order. Only the
                            // nearer end may claim this vertex's pole allowance.
                            let curve = trim.map(|(lo, hi)| {
                                let eval = |t| edge.curve().evaluate_with_endpoints(t, p, q);
                                let (a, b) = (eval(lo), eval(hi));
                                let v = vertex.point();
                                if (a - v).length_squared() > (b - v).length_squared() {
                                    b
                                } else {
                                    a
                                }
                            });
                            for laid in std::iter::once(vertex.point()).chain(curve) {
                                let off = (laid - pole.0).length();
                                if off > tight && off <= tight + stated {
                                    ends.push((laid, k));
                                }
                            }
                        }
                    }
                }
            }
        }
        Ok(Self {
            poles,
            tight,
            ends,
            u_domain: s.domain_u(),
        })
    }

    /// The `v` of the pole `p` is read on, if any.
    fn pole_v(&self, p: Point3) -> Option<f64> {
        let near = |q: Point3| (p - q).length() <= self.tight;
        self.poles
            .iter()
            .find(|q| near(q.0))
            .or_else(|| {
                let &(_, k) = self.ends.iter().find(|e| near(e.0))?;
                self.poles.get(k)
            })
            .map(|q| q.1)
    }

    /// The pole an outline sample was read on (its `v` is the pole's own).
    fn at(&self, (_, v): (f64, f64)) -> Option<usize> {
        self.poles.iter().position(|q| q.1.to_bits() == v.to_bits())
    }

    /// The `u` of a step straight from one pole to the other. Only an edge
    /// sampled by its ends alone steps so (a curve sampled along its length
    /// leaves a pole by samples off it): a straight edge, or a chord along
    /// one of the carrier's `u` sides (`natural_rectangle::outer_iso_edges`
    /// lays none on a carrier with a collapsed side today). Where both ends
    /// agree with a side's `u` within the chord tolerance, the step runs
    /// along that side; otherwise it is read between them.
    fn chord_u(&self, a: f64, b: f64) -> f64 {
        let (u0, u1) = self.u_domain;
        let tolerance = ISO_EDGE_PARAMETER_TOLERANCE * (u1 - u0).abs();
        [u0, u1]
            .into_iter()
            .find(|&side| (a - side).abs() <= tolerance && (b - side).abs() <= tolerance)
            .unwrap_or(0.5 * (a + b))
    }

    fn is_empty(&self) -> bool {
        self.poles.is_empty()
    }

    /// A loop's projected samples with each pole's side opened, and the poles
    /// it comes to: `u` runs round each.
    fn stations(&self, chart: &[(f64, f64)]) -> (Vec<nurbs_green::Station>, Vec<(usize, f64)>) {
        let mut outline = Outline {
            points: chart.to_vec(),
            ..Outline::default()
        };
        self.open(&mut outline);
        if outline.samples.is_empty() {
            outline.samples = (0..chart.len()).map(Some).collect();
        }
        let stations = outline.points.iter().zip(outline.samples);
        let stations =
            stations.map(|(&(u, v), sample)| nurbs_green::Station { at: [u, v], sample });
        let mut met = Vec::new();
        for pole in chart.iter().filter_map(|&at| self.at(at)) {
            let pole = (0, self.poles[pole].1);
            if !met.contains(&pole) {
                met.push(pole);
            }
        }
        (stations.collect(), met)
    }

    /// Replace each run of outline samples at one pole with the pole's side,
    /// from the `u` the outline arrives at to the `u` it leaves by. Projected
    /// to one `u`, the pole would cut the face's corners off along chords.
    /// Samples at the two poles are separate runs even when consecutive: a
    /// step from one pole straight to the other opens both runs to the
    /// step's own `u` ([`Self::chord_u`]), so the outline keeps the wedge
    /// between that step and the rest of the trim.
    fn open(&self, outline: &mut Outline) {
        let pts = &outline.points;
        let n = pts.len();
        let at: Vec<Option<usize>> = pts.iter().map(|&p| self.at(p)).collect();
        let Some(first) = at.iter().position(Option::is_none) else {
            return;
        };
        if at.iter().all(Option::is_none) {
            return;
        }
        let junction: Vec<bool> = {
            let mut junction = vec![false; n];
            for &j in &outline.junctions {
                if let Some(slot) = junction.get_mut(j) {
                    *slot = true;
                }
            }
            junction
        };
        let mut points = Vec::with_capacity(n + 4);
        let mut samples = Vec::with_capacity(n + 4);
        let mut junctions = Vec::with_capacity(outline.junctions.len() + 4);
        // Walk once round from a sample off every pole, so no run wraps.
        let mut i = 0;
        while i < n {
            let k = (first + i) % n;
            let Some(pole) = at[k] else {
                if junction[k] {
                    junctions.push(points.len());
                }
                points.push(pts[k]);
                samples.push(Some(k));
                i += 1;
                continue;
            };
            let mut last = i;
            while last + 1 < n && at[(first + last + 1) % n] == Some(pole) {
                last += 1;
            }
            let (lo, hi) = (k, (first + last) % n);
            let (before, after) = ((lo + n - 1) % n, (hi + 1) % n);
            let arrive = match at[before] {
                None => pts[before].0,
                Some(_) => self.chord_u(pts[before].0, pts[lo].0),
            };
            let leave = match at[after] {
                None => pts[after].0,
                Some(_) => self.chord_u(pts[hi].0, pts[after].0),
            };
            let v = self.poles[pole].1;
            // Both ends of the pole's side are corners of the outline.
            junctions.push(points.len());
            points.push((arrive, v));
            if leave.to_bits() != arrive.to_bits() {
                junctions.push(points.len());
                points.push((leave, v));
            }
            samples.resize(points.len(), None);
            i = last + 1;
        }
        outline.points = points;
        outline.samples = samples;
        if !outline.junctions.is_empty() {
            outline.junctions = junctions;
        }
    }
}

#[cfg(test)]
mod pole_outline_tests {
    //! The outline a trim through a carrier's poles is read along.
    #![allow(clippy::unwrap_used, clippy::float_cmp)]

    use super::{NurbsPoles, Outline};
    use remus_math::vec::Point3;

    /// Poles at `v = ∓1` of a carrier over `u ∈ [0, 1]`.
    fn poles() -> NurbsPoles {
        NurbsPoles {
            poles: vec![
                (Point3::new(0., 0., -4.), -1.),
                (Point3::new(0., 0., 4.), 1.),
            ],
            tight: 1e-7,
            ends: Vec::new(),
            u_domain: (0., 1.),
        }
    }

    fn area(points: &[(f64, f64)]) -> f64 {
        let n = points.len();
        0.5 * (0..n)
            .map(|k| {
                let (a, b) = (points[k], points[(k + 1) % n]);
                a.0 * b.1 - b.0 * a.1
            })
            .sum::<f64>()
    }

    /// The lune `[0, 1] × [−1, 1]` less the notch `[0, w] × [a, b]` cut from
    /// its `u = 0` side, sampled along that side and round the notch, its
    /// `u = 1` side one chord from the upper pole to the lower: each pole is
    /// one sample, read near that side's `u`. Together the two pole samples
    /// are no one run: each opens to its own `u` on the chord's side, and
    /// the wedge between the notch and that side is kept.
    #[test]
    fn a_chord_from_pole_to_pole_keeps_its_wedge() {
        let (w, a, b) = (0.4, -0.3, 0.5);
        // The lower pole starts the `u = 0` side, read off the chord.
        let mut points = vec![(1. - 2e-7, -1.)];
        let mut junctions = vec![0];
        // Up that side, round the notch, and on up to the upper pole: the
        // samples of each edge from its start, short of its end.
        for (from, to) in [
            ((0., -1. + 1. / 16.), (0., a)),
            ((0., a), (w, a)),
            ((w, a), (w, b)),
            ((w, b), (0., b)),
            ((0., b), (0., 1.)),
        ] {
            if from.1 != -1. + 1. / 16. {
                junctions.push(points.len());
            }
            for k in 0..16 {
                let s = f64::from(k) / 16.;
                points.push((from.0 + (to.0 - from.0) * s, from.1 + (to.1 - from.1) * s));
            }
        }
        // The upper pole starts the chord, read near its side.
        junctions.push(points.len());
        points.push((1. - 3e-7, 1.));
        let mut outline = Outline {
            points,
            junctions,
            sides: Vec::new(),
            samples: Vec::new(),
        };
        poles().open(&mut outline);
        let expected = 2. - w * (b - a);
        let got = area(&outline.points).abs();
        assert!((got - expected).abs() < 1e-12, "{got} vs {expected}");
        // Both ends of each pole's side are corners of the outline.
        for corner in [(0., -1.), (1., -1.), (1., 1.), (0., 1.)] {
            let at = outline.points.iter().position(|&p| p == corner).unwrap();
            assert!(outline.junctions.contains(&at), "{corner:?}");
        }
        assert!(outline.junctions.iter().all(|&j| j < outline.points.len()));
    }

    /// A run of samples at one pole, read at whatever `u` (a trim passing
    /// within reach of it), opens from the `u` it arrives at to the `u` it
    /// leaves by; an outline off every pole, or all on them, is kept.
    #[test]
    fn a_pole_run_opens_between_its_neighbours() {
        let mut outline = Outline {
            points: vec![
                (0.2, 0.),
                (0.9, 1.),
                (0.4, 1.),
                (0.7, 1.),
                (0.8, 0.),
                (0.5, -0.5),
            ],
            junctions: Vec::new(),
            sides: Vec::new(),
            samples: Vec::new(),
        };
        poles().open(&mut outline);
        assert_eq!(
            outline.points,
            [(0.2, 0.), (0.2, 1.), (0.8, 1.), (0.8, 0.), (0.5, -0.5)]
        );
        assert!(outline.junctions.is_empty());
        for points in [
            vec![(0.2, 0.), (0.8, 0.5), (0.5, 0.9)],
            vec![(0.2, 1.), (0.8, -1.)],
        ] {
            let mut outline = Outline {
                points: points.clone(),
                junctions: vec![0],
                sides: Vec::new(),
                samples: Vec::new(),
            };
            poles().open(&mut outline);
            assert_eq!(outline.points, points);
            assert_eq!(outline.junctions, [0]);
        }
    }

    /// A step between the poles away from both sides of `u` (no chord the
    /// sampler lays down) is read at the middle of its ends.
    #[test]
    fn a_step_off_the_sides_is_read_between_its_ends() {
        let mut outline = Outline {
            points: vec![(0., 0.), (0.4, 1.), (0.6, -1.), (1., 0.)],
            junctions: Vec::new(),
            sides: Vec::new(),
            samples: Vec::new(),
        };
        poles().open(&mut outline);
        assert_eq!(
            outline.points,
            [
                (0., 0.),
                (0., 1.),
                (0.5, 1.),
                (0.5, -1.),
                (1., -1.),
                (1., 0.)
            ]
        );
    }
}

/// The legacy trim chart and window used by the seam certificate. The
/// lifted ruled-face integration shares this chart's outline sampling and
/// projection, then lifts the samples by the native knot period.
fn nurbs_trimmed_reading(
    topo: &Topology,
    face_id: FaceId,
    s: &NurbsSurface,
    projector: &NurbsTrimProjector<'_>,
) -> Result<(UvBounds, FaceUv), CheckError> {
    let project = nurbs_trim_projection(projector);
    let ((bounds, outline), _) = nurbs_trimmed_bounds(topo, face_id, s, &project)?;
    let uv = build_face_uv(
        topo,
        face_id,
        project,
        outline,
        s.is_periodic_u(),
        false,
        false,
    )?;
    Ok((bounds, uv))
}

fn nurbs_trim_projection<'a>(
    projector: &'a NurbsTrimProjector<'_>,
) -> impl Fn(Point3) -> (f64, f64) + 'a {
    let s = projector.surface;
    let ((u0, u1), (v0, v1)) = (s.domain_u(), s.domain_v());
    let period = u1 - u0;
    let angular_u = s.is_periodic_u() && (period - std::f64::consts::TAU).abs() <= 1e-12;
    let seam_threshold = u1 - 1e-9 * period;
    move |p| {
        let (u, v) = projector
            .project(p)
            .map_or(((u0 + u1) * 0.5, (v0 + v1) * 0.5), |proj| (proj.u, proj.v));
        // Preserve the legacy angular chart's canonical seam image. The
        // lifted rule treats either endpoint as an image of the same parameter.
        if angular_u && u >= seam_threshold {
            (u0, v)
        } else {
            (u, v)
        }
    }
}

/// A NURBS face's loops as they lie on its carrier, for the boundary integral
/// (`nurbs_green`): the outer one as `walked` sampled it, with the samples that
/// start an edge along a side of the domain, then the holes. `None` where one
/// cannot be told.
#[allow(clippy::type_complexity)]
fn nurbs_traces(
    topo: &Topology,
    (face, s): (FaceId, &NurbsSurface),
    closed: Option<&periodic_nurbs_trim::ClosedCarrier>,
    poles: &NurbsPoles,
    (project, between): (
        &dyn Fn(Point3) -> (f64, f64),
        &dyn Fn((f64, f64), (f64, f64)) -> (f64, f64),
    ),
    (outer, sides): ((Vec<Point3>, crate::util::WalkRecord), &[usize]),
) -> Result<Option<Vec<nurbs_green::Trace>>, CheckError> {
    let mut walks = vec![outer];
    for &wire in topo.face(face)?.inner_wires() {
        walks.push(crate::util::wire_polygon_curve_walked(
            topo,
            wire,
            TRIM_SAMPLES,
            TRIM_SAMPLES,
            &[],
        )?);
    }
    if walks.iter().any(|(points, _)| points.len() < 3) || closed.is_some() && !poles.is_empty() {
        return Ok(None);
    }
    let charts: Vec<Vec<(f64, f64)>> = walks
        .iter()
        .map(|(points, _)| points.iter().map(|&p| project(p)).collect())
        .collect();
    let of_wire = |wire: usize| if wire == 0 { sides } else { &[] };
    let laid = if let Some(closed) = closed {
        let samples: Vec<_> = charts
            .iter()
            .zip(&walks)
            .enumerate()
            .map(|(i, (chart, (_, record)))| {
                (chart.as_slice(), record.junctions.as_slice(), of_wire(i))
            })
            .collect();
        periodic_nurbs_trim::lifted_stations(s, closed, project, between, &samples)
    } else {
        Some(charts.iter().map(|chart| poles.stations(chart)).collect())
    };
    let Some(laid) = laid else {
        return Ok(None);
    };
    let traces = laid.into_iter().zip(walks).enumerate();
    Ok(Some(
        traces
            .map(
                |(i, ((stations, poles), (points, record)))| nurbs_green::Trace {
                    stations,
                    junctions: record.junctions,
                    edges: record.edges,
                    sides: of_wire(i).to_vec(),
                    samples: points.len(),
                    poles,
                },
            )
            .collect(),
    ))
}

fn nurbs_trimmed_bounds(
    topo: &Topology,
    face_id: FaceId,
    s: &NurbsSurface,
    project: &dyn Fn(Point3) -> (f64, f64),
) -> Result<(BoundsAndOutline, (Vec<Point3>, crate::util::WalkRecord)), CheckError> {
    let face = topo.face(face_id)?;
    let full = (s.domain_u(), s.domain_v());
    // Edges along the carrier's own boundary iso curves (a throated
    // worm wheel's flank keeps three of its four sides and is cut
    // along the fourth) are straight in the carrier's rectangle. Laid
    // down as chords, they add no vertices to the projected outline,
    // so no `u` break the trimmed rule must integrate a Gauss row on,
    // and no projection noise either.
    //
    // A chord is laid down only when both of its vertices project to
    // the parameters its side gives them. A vertex on a pole or a
    // collapsed iso line (`(u v, v)` at `v = 0`) projects anywhere
    // along it; dense samples keep that to a sliver, a chord to it
    // would cut the face across.
    let agree = |p: Point3, (u, v): (f64, f64)| {
        let (pu, pv) = project(p);
        (pu - u).abs() <= ISO_EDGE_PARAMETER_TOLERANCE * (full.0.1 - full.0.0).abs()
            && (pv - v).abs() <= ISO_EDGE_PARAMETER_TOLERANCE * (full.1.1 - full.1.0).abs()
    };
    let mut iso_edges = Vec::new();
    for iso in natural_rectangle::outer_iso_edges(topo, face_id, s)? {
        let edge = topo.edge(iso.edge)?;
        if agree(topo.vertex(edge.start())?.point(), iso.start)
            && agree(topo.vertex(edge.end())?.point(), iso.end)
        {
            iso_edges.push(iso.edge);
        }
    }
    let (points, record) = crate::util::wire_polygon_curve_walked(
        topo,
        face.outer_wire(),
        TRIM_SAMPLES,
        TRIM_SAMPLES,
        &iso_edges,
    )?;
    let (bounds, mut outline) = face_uv_bounds_with_outline(
        topo,
        face_id,
        project,
        s.is_periodic_u(),
        s.is_periodic_v(),
        full,
        Some((points.as_slice(), record.junctions.as_slice())),
        None,
    )?;
    if let Some(outline) = &mut outline {
        let edges = topo.wire(face.outer_wire())?.edges();
        outline.sides = edges
            .iter()
            .zip(&outline.junctions)
            .filter(|(used, _)| iso_edges.contains(&used.edge()))
            .map(|(_, &start)| start)
            .collect();
    }
    Ok(((bounds, outline), (points, record)))
}

/// Projection of a NURBS trim sample into the native knot domain, shared
/// by the seam certificate and both integration paths.
struct NurbsTrimProjector<'a> {
    surface: &'a NurbsSurface,
    /// One seed grid serves every trim projection on this face. The grid
    /// depends only on the surface, so a shared grid returns exactly what
    /// per-point grid searches would — same nearest node, same Newton seed —
    /// bit for bit (see `project_point_to_surface_with_grid`).
    grid: remus_math::nurbs::projection::SurfaceSeedGrid,
    /// The coarse grid's nine nodes per axis can seed a trim point in the
    /// wrong basin of a many-span carrier, and a misplaced trim vertex bends
    /// the polygon the quadrature is exact for. A point the coarse seed
    /// leaves farther off than any edge plausibly stands is reseeded from
    /// every knot span; the closer foot wins.
    span_grid: std::cell::OnceCell<remus_math::nurbs::projection::SurfaceSeedGrid>,
    retry: f64,
    /// The face's stated tolerance and whether a sample lacked a foot
    /// inside its reach. The seam certificate and lifted rule use this audit.
    audit: Option<(f64, std::cell::Cell<bool>)>,
    /// Points inside the knot spans, where an audited projection that misses
    /// its sample starts again.
    inside: std::cell::OnceCell<periodic_nurbs_trim::InsideSpans>,
}

impl<'a> NurbsTrimProjector<'a> {
    fn new(surface: &'a NurbsSurface) -> Self {
        Self {
            surface,
            grid: remus_math::nurbs::projection::SurfaceSeedGrid::for_surface(surface),
            span_grid: std::cell::OnceCell::new(),
            retry: TRIM_PROJECTION_RETRY * control_box_diagonal(surface),
            audit: None,
            inside: std::cell::OnceCell::new(),
        }
    }

    /// The rule's projector, auditing every foot against the seam reach
    /// [`seam_reach`] of a boundary stating `stated`.
    fn audited(surface: &'a NurbsSurface, stated: f64) -> Self {
        Self {
            audit: Some((stated, std::cell::Cell::new(false))),
            ..Self::new(surface)
        }
    }

    /// Whether the audit saw a foot outside its sample's reach.
    fn audit_failed(&self) -> bool {
        self.audit.as_ref().is_some_and(|(_, far)| far.get())
    }

    /// The foot the trimmed rule reads for `p`, or `None` when no
    /// projection converged (the rule then reads the domain's centre).
    fn project(&self, p: Point3) -> Option<remus_math::nurbs::projection::SurfaceProjection> {
        use remus_math::nurbs::projection::{
            SurfaceProjection, SurfaceSeedGrid, project_point_to_surface_seeded,
            project_point_to_surface_with_grid,
        };
        let s = self.surface;
        let mut found = project_point_to_surface_with_grid(s, p, 1e-7, &self.grid).ok();
        if found.is_none_or(|proj| proj.distance.is_nan() || proj.distance > self.retry) {
            let fine = self
                .span_grid
                .get_or_init(|| SurfaceSeedGrid::for_surface_spans(s));
            if let Ok(reseeded) = project_point_to_surface_with_grid(s, p, 1e-7, fine)
                && found.is_none_or(|proj| reseeded.distance < proj.distance)
            {
                found = Some(reseeded);
            }
        }
        crate::perf::bump_nurbs_trim_projection();
        if let Some((stated, far)) = &self.audit {
            let reach = seam_reach(p, *stated);
            // A NaN distance is no foot either.
            let missed = |foot: Option<SurfaceProjection>| {
                foot.is_none_or(|foot| foot.distance.is_nan() || foot.distance > reach)
            };
            // Within the stated reach, a point the sample does not stand
            // square to is where the search came to rest, not a foot: beside
            // a pole, the pole itself.
            let astray = |foot: Option<SurfaceProjection>| {
                foot.is_some_and(|foot| {
                    let gap = p - foot.point;
                    foot.distance > seam_reach(p, 0.0)
                        && s.normal(foot.u, foot.v)
                            .is_ok_and(|n| gap.cross(n).length() > 0.1 * gap.length())
                })
            };
            // Off the carrier by more than rounding, a foot may also stand on
            // another sheet of it, nearer to it than the stated reach.
            if found.is_none_or(|foot| foot.distance.is_nan() || foot.distance > seam_reach(p, 0.0))
            {
                let inside = self
                    .inside
                    .get_or_init(|| periodic_nurbs_trim::InsideSpans::new(s));
                let nearest = inside
                    .seeds(s, p)
                    .into_iter()
                    .filter_map(|seed| project_point_to_surface_seeded(s, p, 1e-7, seed).ok())
                    .filter(|&foot| !missed(Some(foot)) && !astray(Some(foot)))
                    .min_by(|a, b| a.distance.total_cmp(&b.distance));
                let poor = missed(found) || astray(found);
                let nearer = |foot: SurfaceProjection| {
                    poor || found
                        .is_none_or(|old| foot.distance + seam_reach(p, 0.0) < old.distance)
                };
                if let Some(foot) = nearest.filter(|&foot| nearer(foot)) {
                    found = Some(foot);
                } else if missed(found) {
                    far.set(true);
                }
            }
            found = found.map(|foot| self.sharpened(p, foot));
        }
        found
    }

    /// `foot` taken down to rounding. The projection stops within its linear
    /// tolerance of the sample, and which side of that it stops on follows the
    /// order the samples come in, so one boundary stored two ways would read
    /// differently. A foot that moves over the seam stays as it was. One that
    /// ends a rounding short of a side of the domain is put on it, where the
    /// carrier passes as near the sample: a side read with a rounding's dents
    /// would break the integral at each of them.
    fn sharpened(
        &self,
        p: Point3,
        foot: remus_math::nurbs::projection::SurfaceProjection,
    ) -> remus_math::nurbs::projection::SurfaceProjection {
        use remus_math::nurbs::projection::project_point_to_surface_seeded;
        let s = self.surface;
        let magnitude = p.x().abs().max(p.y().abs()).max(p.z().abs());
        let rounding = 8.0 * f64::EPSILON * magnitude.max(self.retry / TRIM_PROJECTION_RETRY);
        let beside = |from: f64, to: f64, (lo, hi): (f64, f64)| (to - from).abs() < 0.5 * (hi - lo);
        let finer = project_point_to_surface_seeded(s, p, rounding, (foot.u, foot.v))
            .ok()
            .filter(|finer| {
                finer.distance <= foot.distance
                    && beside(foot.u, finer.u, s.domain_u())
                    && beside(foot.v, finer.v, s.domain_v())
            })
            .unwrap_or(foot);
        let side = |at: f64, (lo, hi): (f64, f64)| {
            let near = 16.0 * f64::EPSILON * lo.abs().max(hi.abs()).max(hi - lo);
            let ends = [lo, hi].into_iter().find(|end| (at - end).abs() <= near);
            ends.unwrap_or(at)
        };
        let (u, v) = (side(finer.u, s.domain_u()), side(finer.v, s.domain_v()));
        if (u, v) == (finer.u, finer.v) {
            return finer;
        }
        let point = s.evaluate(u, v);
        let distance = (point - p).length();
        if distance <= finer.distance + rounding {
            remus_math::nurbs::projection::SurfaceProjection {
                u,
                v,
                point,
                distance,
            }
        } else {
            finer
        }
    }
}

/// How far a boundary sample `p` may lie from its foot on the carrier, or
/// from the carrier's seam ruling to count as on it, under the tolerance
/// contract: the projection's own linear tolerance, plus `stated`, the
/// largest tolerance the face's edges and vertices state (an edge lies on its
/// face within it), plus 64 roundings of the sample's largest coordinate (so
/// a part far from the origin widens it as its coordinates lose digits).
fn seam_reach(p: Point3, stated: f64) -> f64 {
    let magnitude = p.x().abs().max(p.y().abs()).max(p.z().abs());
    remus_math::tolerance::Tolerance::new().linear + stated + 64.0 * f64::EPSILON * magnitude
}

/// Fraction of a NURBS carrier's control-box diagonal past which a trim
/// point's coarse-seeded projection is retried from the span-aligned grid.
/// Boundary edges lie on their faces to modelling tolerance, far inside this,
/// so a projection this far off has missed rather than measured.
const TRIM_PROJECTION_RETRY: f64 = 1e-7;

/// Diagonal of the box around `surface`'s control points, which contains it.
fn control_box_diagonal(surface: &NurbsSurface) -> f64 {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in surface.control_points().iter().flatten() {
        for (axis, value) in [p.x(), p.y(), p.z()].into_iter().enumerate() {
            lo[axis] = lo[axis].min(value);
            hi[axis] = hi[axis].max(value);
        }
    }
    Vec3::new(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]).length()
}

/// UV domain bounds as `((u_min, u_max), (v_min, v_max))`.
type UvBounds = ((f64, f64), (f64, f64));

/// [`face_uv_bounds`]' bounds, with the projected outer-wire samples they
/// were read from when the wire was sampled.
type BoundsAndOutline = (UvBounds, Option<Outline>);

/// A face's outer wire, sampled and projected into its surface's `(u, v)`.
#[derive(Debug, Clone, Default)]
struct Outline {
    /// The projected samples, exactly as projected (before any unwrapping).
    points: Vec<(f64, f64)>,
    /// Indices into `points` where the sampler began each boundary edge (its
    /// edge junctions); empty when the samples came without them, which
    /// makes every point a junction (RFC 0011 §3.1).
    junctions: Vec<usize>,
    /// Those of them whose edge runs along a side of a spline carrier and was
    /// laid down as one chord.
    sides: Vec<usize>,
    /// The sample each point is, where some were laid down at a pole in place
    /// of samples ([`NurbsPoles::open`]); empty while every point is its own.
    samples: Vec<Option<usize>>,
}

/// Samples taken along each boundary edge when measuring a face's own extent.
const EXTENT_SAMPLES: usize = 8;

/// Winding of a `u` sequence within this much of a full turn counts as
/// wrapping the periodic axis.
const WRAP_EPS: f64 = 1e-3;

/// Shoelace area below which a UV loop encloses no patch — it has collapsed
/// onto a line or a point, or it wraps the periodic axis instead of closing.
const DEGENERATE_UV_AREA: f64 = 1e-12;

/// Samples a curved edge contributes when a face's boundary or one of its
/// holes is outlined in UV.
///
/// The quadrature is exact for the polylines these outlines are, so the whole
/// residual of a trimmed curved face is their chord error. That is worth more
/// samples than the `crate::util::CLOSED_CURVE_SAMPLES` a wire gets for merely
/// being walked: the chord error falls with the square of the step, so four
/// times the default buys a factor of sixteen. On a cross-drilled shaft it
/// takes the body from 0.06 % of its closed form to 0.005 %.
///
/// It applies to OPEN arcs as well as closed circles. An arc bows away from
/// the chord between its endpoints just as a circle does, and a face can be
/// bounded by nothing else: a rolling-ball corner patch is three quarter great
/// circles, and outlining it by its three vertices alone reads its area 25 %
/// low.
const TRIM_SAMPLES: usize = 128;

/// Maximum number of UV vertices a face may contribute to trim quadrature.
///
/// Integration repeatedly intersects every sampled loop at every `u` split,
/// so allowing attacker-controlled topology to grow both dimensions without a
/// bound makes property measurement an algorithmic-complexity denial of
/// service. This ceiling still accommodates detailed production trims while
/// placing a hard upper bound on the superlinear portion of the work.
const MAX_TRIM_POINTS: usize = 4096;

/// Most of them on a NURBS face read on its own boundary (`nurbs_green`), where
/// each costs a projection and nothing is searched for each pair.
const MAX_FOLLOWED_POINTS: usize = 1 << 16;

/// Most samples a closed spline loop of a torus face is outlined with.
const TORUS_LOOP_LIMIT: usize = 8 * TRIM_SAMPLES;

/// The finest closed samples a trim loop of a torus face is read with.
///
/// A plane section of a ring torus is one closed spline. Where the plane
/// passes just outside the inner equator it pinches to a waist a fraction
/// of the tube wide, and in the `(u, v)` chart the loop runs out to two
/// sharp tips facing each other across the `v` seam, which 128 even chords
/// cut short. The fit places its spans by the section's turning, so a loop
/// that is one closed spline takes two samples for each of its spans, in
/// powers of two (keeping the default samples), between [`TRIM_SAMPLES`]
/// and [`TORUS_LOOP_LIMIT`]; every other loop takes [`TRIM_SAMPLES`].
///
/// This reads the loop's own edge and nothing else, so every face the loop
/// bounds asks for the same samples: the disc a section cuts from the tube
/// and the face that has the section as a hole.
fn torus_loop_samples(
    topo: &Topology,
    wire: remus_topology::wire::WireId,
) -> Result<usize, CheckError> {
    if let [oriented] = topo.wire(wire)?.edges() {
        let edge = topo.edge(oriented.edge())?;
        if let EdgeCurve::NurbsCurve(curve) = edge.curve()
            && edge.is_closed()
        {
            let spans = curve.control_points().len().saturating_sub(curve.degree());
            return Ok(TRIM_SAMPLES.max(
                spans
                    .next_power_of_two()
                    .saturating_mul(2)
                    .min(TORUS_LOOP_LIMIT),
            ));
        }
    }
    Ok(TRIM_SAMPLES)
}

/// The finest level [`torus_trim_samples`] can give `face`: the most
/// samples [`torus_loop_samples`] asks for on any of its loops, and
/// [`TRIM_SAMPLES`] on a face that is not a torus.
fn torus_finest_level(topo: &Topology, face: &Face) -> Result<usize, CheckError> {
    let mut level = TRIM_SAMPLES;
    if matches!(face.surface(), FaceSurface::Torus(_)) {
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            level = level.max(torus_loop_samples(topo, wire)?);
        }
    }
    Ok(level)
}

/// The closed samples of each trim loop of a torus face read at `level`:
/// each loop's [`torus_loop_samples`], at most `level`. `None` keeps
/// [`TRIM_SAMPLES`] everywhere: on a face that is not a torus, when no loop
/// takes more at this level, or when the extra points do not fit the
/// allowance [`check_trim_point_budget`] leaves after the default outlines.
///
/// A face reads every loop at one level. The torus arm of the integrator
/// starts at [`torus_finest_level`] and halves the level while the extra
/// points do not fit, or the trim passes [`MAX_TRIM_POINTS`] once its
/// pockets are clipped into the chart's window ([`align_torus_pockets`]
/// adds a point where a pocket crosses the window's edge). At
/// [`TRIM_SAMPLES`] the default sampling fits whenever it did before.
/// Only a point-budget error triggers another attempt at a coarser level.
///
/// What is and is not shown. A loop's finest samples depend on its own edge
/// alone, so two faces that both read a loop at its finest read it alike,
/// in one solid or in two. A face that reads below a loop's finest level
/// (one with several refined loops: two waist sections of a `6 / 2` torus
/// whose outer wire is sixteen seam circles fit the allowance exactly, and
/// their clipped images pass the budget) reads that loop more coarsely than
/// the disc the loop bounds does, and the two readings differ by the
/// coarser level's sampling error: about `1e-3` of volume per waist at 512
/// samples against 1024 there, `1.6e-2` at 128. Nothing here reads the other
/// face, since the reading must depend on the face alone (the face cache
/// keys on its content), so that two faces sharing a loop read it at the
/// same level is not checked, whether they lie in one solid or in separate
/// solids.
fn torus_trim_samples(
    topo: &Topology,
    face: &Face,
    level: usize,
) -> Result<Option<Vec<(remus_topology::wire::WireId, usize)>>, CheckError> {
    if !matches!(face.surface(), FaceSurface::Torus(_)) {
        return Ok(None);
    }
    let mut samples = Vec::with_capacity(1 + face.inner_wires().len());
    let mut extra = 0_usize;
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        let n = torus_loop_samples(topo, wire)?.min(level.max(TRIM_SAMPLES));
        extra = extra.saturating_add(n - TRIM_SAMPLES);
        samples.push((wire, n));
    }
    Ok((extra > 0 && extra <= check_trim_point_budget(topo, face)?).then_some(samples))
}

/// The closed samples `loops` gives `wire`, [`TRIM_SAMPLES`] when it names
/// none.
fn trim_loop_samples(
    loops: Option<&[(remus_topology::wire::WireId, usize)]>,
    wire: remus_topology::wire::WireId,
) -> usize {
    loops
        .and_then(|loops| loops.iter().find(|(w, _)| *w == wire))
        .map_or(TRIM_SAMPLES, |&(_, n)| n)
}

/// The refusal of a face whose trim passes [`MAX_TRIM_POINTS`].
fn trim_budget_error() -> CheckError {
    CheckError::IntegrationFailed(format!(
        "face trim exceeds the {MAX_TRIM_POINTS}-point integration budget"
    ))
}

/// Whether `error` is [`trim_budget_error`].
fn is_trim_budget_error(error: &CheckError) -> bool {
    matches!(
        (error, trim_budget_error()),
        (CheckError::IntegrationFailed(found), CheckError::IntegrationFailed(budget))
            if *found == budget
    )
}

/// How many points the default outlines of a face's wires take.
fn trim_points(topo: &Topology, face: &Face) -> Result<usize, CheckError> {
    let mut points = 0_usize;
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oriented in topo.wire(wire)?.edges() {
            let line = matches!(topo.edge(oriented.edge())?.curve(), EdgeCurve::Line);
            points = points.saturating_add(if line { 1 } else { TRIM_SAMPLES });
        }
    }
    Ok(points)
}

/// Return the remaining allowance after charging the default outlines.
fn check_trim_point_budget(topo: &Topology, face: &Face) -> Result<usize, CheckError> {
    trim_point_budget(topo, face, false)
}

fn trim_point_budget(
    topo: &Topology,
    face: &Face,
    cylinder_guard: bool,
) -> Result<usize, CheckError> {
    let mut trim_points = 0_usize;
    for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        let wire = topo.wire(wire_id)?;
        for oriented_edge in wire.edges() {
            let edge = topo.edge(oriented_edge.edge())?;
            let samples = if cylinder_guard {
                crate::util::cylinder_guard_samples(edge, TRIM_SAMPLES)
            } else if matches!(edge.curve(), EdgeCurve::Line) {
                1
            } else {
                TRIM_SAMPLES
            };
            trim_points = trim_points.saturating_add(samples);
            if trim_points > MAX_TRIM_POINTS {
                return Err(trim_budget_error());
            }
        }
    }
    Ok(MAX_TRIM_POINTS - trim_points)
}

/// The sphere in the polar frame its sampled trim is read in: about the axis
/// of a great circle of the outer wire, `None` for the stored frame.
fn sphere_polar_frame(
    topo: &Topology,
    face: &Face,
    s: &remus_math::surfaces::SphericalSurface,
) -> Result<Option<remus_math::surfaces::SphericalSurface>, CheckError> {
    let mut framed = None;
    for oriented in topo.wire(face.outer_wire())?.edges() {
        let (center, axis, radius) = match topo.edge(oriented.edge())?.curve() {
            EdgeCurve::Circle(c) => (c.center(), c.normal(), c.radius()),
            EdgeCurve::Ellipse(c)
                if (c.semi_major() - c.semi_minor()).abs() <= s.radius() * 1e-10 =>
            {
                (c.center(), c.normal(), c.semi_major())
            }
            _ => continue,
        };
        if (center - s.center()).length() <= s.radius() * 1e-10
            && (radius - s.radius()).abs() <= s.radius() * 1e-10
        {
            framed = Some(remus_math::surfaces::SphericalSurface::with_axis(
                s.center(),
                s.radius(),
                axis,
            )?);
            break;
        }
    }
    if framed.is_none()
        && topo.wire(face.outer_wire())?.edges().iter().all(|oe| {
            topo.edge(oe.edge())
                .is_ok_and(|edge| matches!(edge.curve(), EdgeCurve::Line))
        })
    {
        let mut points = Vec::new();
        for oe in topo.wire(face.outer_wire())?.edges() {
            let edge = topo.edge(oe.edge())?;
            points.push(topo.vertex(oe.oriented_start(edge))?.point() - s.center());
        }
        let mut axis = Vec3::new(0.0, 0.0, 0.0);
        for i in 0..points.len() {
            axis += points[i].cross(points[(i + 1) % points.len()]);
        }
        if let Ok(axis) = axis.normalize()
            && points.iter().all(|p| p.dot(axis).abs() < s.radius() * 1e-9)
        {
            framed = Some(remus_math::surfaces::SphericalSurface::with_axis(
                s.center(),
                s.radius(),
                axis,
            )?);
        }
    }
    Ok(framed)
}

/// Integrate a sphere face over its sampled trim in `s`'s polar frame.
/// `samples` replaces the outline read from the face's own edges.
fn integrate_sphere_trim(
    area_only: bool,
    topo: &Topology,
    face_id: FaceId,
    s: &remus_math::surfaces::SphericalSurface,
    rule: IntegrationRule<'_>,
    sign: f64,
    samples: Option<&sphere_latitude::PartitionSamples>,
) -> Result<FaceContribution, CheckError> {
    let full = (
        (0.0, std::f64::consts::TAU),
        (-std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2),
    );
    let ((u_range, v_range), outline) = face_uv_bounds_with_outline(
        topo,
        face_id,
        &|p| s.project_point(p),
        true,
        false,
        full,
        samples.map(|samples| (samples.outer.as_slice(), samples.outer_junctions.as_slice())),
        None,
    )?;
    let (mut uv, align_polar_pockets) = build_face_uv_with_holes(
        topo,
        face_id,
        &|p| s.project_point(p),
        outline,
        true,
        false,
        WrappingHoles::Polar,
        samples.map(|samples| samples.holes.as_slice()),
        None,
    )?;
    let winding = uv.boundary.u_winding();
    let (lo, hi) = uv.boundary.v_extent();
    if winding.abs() >= std::f64::consts::TAU - WRAP_EPS && hi - lo > 1e-9 {
        let u_bounds = uv.boundary.close_to_pole(winding, false)?;
        // The window starts at the outline's own cut. A pocket lies in it
        // only once moved there, wherever its samples were unwrapped.
        uv.u_periodic = !uv.pockets.is_empty();
        uv.align_pockets_u(u_bounds);
        return by_area_mode!(
            area_only,
            AREA_ONLY,
            integrate_parametric::<_, AREA_ONLY>(
                s,
                u_bounds,
                full.1,
                rule,
                sign,
                &UvTrim::boundary_of(&uv),
                PatchScale::ANGULAR,
            )
        );
    }
    if winding.abs() >= std::f64::consts::TAU - WRAP_EPS && align_polar_pockets {
        let u_min = uv
            .boundary
            .points
            .iter()
            .map(|p| p.x())
            .fold(f64::INFINITY, f64::min);
        uv.align_pockets_u((u_min, u_min + std::f64::consts::TAU));
    }
    by_area_mode!(
        area_only,
        AREA_ONLY,
        integrate_with_trimming::<_, AREA_ONLY>(
            s,
            u_range,
            v_range,
            rule,
            sign,
            &uv,
            PatchScale::ANGULAR,
        )
    )
}

/// The sphere face's reading on its own boundary when it qualifies (see
/// `sphere_green`). Explicit refinement requests keep the quadrature they
/// ask for.
fn sphere_boundary_reading(
    topo: &Topology,
    face_id: FaceId,
    s: &remus_math::surfaces::SphericalSurface,
    rule: IntegrationRule<'_>,
    sampled: bool,
) -> Result<Option<FaceContribution>, CheckError> {
    if rule.requested_refinement().is_some() {
        return Ok(None);
    }
    let face = topo.face(face_id)?;
    let sign = if face.is_reversed() { -1.0 } else { 1.0 };
    let framed = sphere_polar_frame(topo, face, s)?;
    let frame = framed.as_ref().unwrap_or(s);
    Ok(
        sphere_green::integrate(topo, face_id, s, frame, rule, sign, sampled).map(|reading| {
            rule.record_boundary_reading(reading.flux, reading.fitted);
            reading.contribution
        }),
    )
}

/// Whether `wire`, projected onto `torus`, winds a whole period of either
/// angle.
fn torus_wire_winds_a_period(
    topo: &Topology,
    torus: &remus_math::surfaces::ToroidalSurface,
    wire: remus_topology::wire::WireId,
) -> Result<bool, CheckError> {
    use std::f64::consts::{PI, TAU};
    let points = crate::util::wire_polygon_curve_sampled(topo, wire, TRIM_SAMPLES, TRIM_SAMPLES)?;
    let Some(&first) = points.first() else {
        return Ok(false);
    };
    let uv: Vec<_> = points
        .iter()
        .chain(std::iter::once(&first))
        .map(|&p| torus.project_point(p))
        .collect();
    let turn = |a: f64, b: f64| (b - a + PI).rem_euclid(TAU) - PI;
    let (mut du, mut dv) = (0.0, 0.0);
    for pair in uv.windows(2) {
        du += turn(pair[0].0, pair[1].0);
        dv += turn(pair[0].1, pair[1].1);
    }
    Ok(du.abs() > PI || dv.abs() > PI)
}

/// Integrate a torus face over its sampled trim: a band between two rims
/// slice by slice, anything else in the chart.
fn integrate_torus_sampled(
    area_only: bool,
    topo: &Topology,
    face_id: FaceId,
    s: &remus_math::surfaces::ToroidalSurface,
    rule: IntegrationRule<'_>,
    sign: f64,
) -> Result<FaceContribution, CheckError> {
    if let Some(band) = integrate_torus_tube_band(area_only, topo, face_id, s, rule, sign)? {
        return Ok(band);
    }
    let face = topo.face(face_id)?;
    // The finest level of trim samples the point budget allows, down
    // to the default reading (see [`torus_trim_samples`]).
    let mut level = torus_finest_level(topo, face)?;
    loop {
        let loops = torus_trim_samples(topo, face, level)?;
        if level > TRIM_SAMPLES && loops.is_none() {
            level /= 2;
            continue;
        }
        match integrate_torus_trim(area_only, topo, face_id, s, rule, sign, loops.as_deref()) {
            Err(error) if level > TRIM_SAMPLES && is_trim_budget_error(&error) => {
                level /= 2;
            }
            result => return result,
        }
    }
}

/// The torus face's reading on its own boundary when it qualifies (see
/// `torus_green`). It must agree with the sampled reading to the sampling
/// error, and answers alone only where that path refuses the face or, with
/// `sampled` unset, is past its point budget. Explicit refinement requests
/// keep the quadrature they ask for.
fn torus_boundary_reading(
    topo: &Topology,
    face_id: FaceId,
    s: &remus_math::surfaces::ToroidalSurface,
    rule: IntegrationRule<'_>,
    sampled: bool,
) -> Result<Option<FaceContribution>, CheckError> {
    let face = topo.face(face_id)?;
    if rule.requested_refinement().is_some() {
        return Ok(None);
    }
    let Some(boundary) = torus_green::Boundary::read(topo, face, s, rule.reference)? else {
        return Ok(None);
    };
    let sign = if face.is_reversed() { -1.0 } else { 1.0 };
    let reading = if sampled {
        // Compare about the torus's centre: a far reference multiplies the
        // grid's vector-area error into its volume. The default outline
        // suffices as a region check where the two agree; the finest decides
        // where they do not.
        // Every sum is taken, whatever the caller asks for, so that no
        // request changes the path.
        let flux = Cell::new(None);
        let central = IntegrationRule {
            reference: s.center(),
            adaptive: None,
            moments: MomentRequest::Full,
            flux: Some(&flux),
            boundary: None,
            ..rule
        };
        let coarse = match integrate_torus_tube_band(false, topo, face_id, s, central, sign) {
            Ok(None) => integrate_torus_trim(false, topo, face_id, s, central, sign, None),
            Ok(Some(band)) => Ok(band),
            Err(error) => Err(error),
        };
        let against = |contribution: FaceContribution| {
            let flux = flux.take()?;
            let sampled = torus_green::CentralReading { contribution, flux };
            boundary.reading(sign, Some(&sampled))
        };
        match coarse {
            Ok(sampled) => against(sampled).or_else(|| {
                let fine = integrate_torus_sampled(false, topo, face_id, s, central, sign).ok()?;
                against(fine)
            }),
            Err(_) => boundary.reading(sign, None),
        }
    } else {
        boundary.reading(sign, None)
    };
    Ok(reading.map(|reading| {
        rule.record_boundary_reading(reading.flux, reading.fitted);
        reading.contribution
    }))
}

/// Integrate a torus face that is not a whole tube band, reading each trim
/// loop with the closed samples `loops` gives it, [`TRIM_SAMPLES`] for every
/// loop when it is `None`.
#[allow(clippy::too_many_lines)]
fn integrate_torus_trim(
    area_only: bool,
    topo: &Topology,
    face_id: FaceId,
    s: &remus_math::surfaces::ToroidalSurface,
    rule: IntegrationRule<'_>,
    sign: f64,
    loops: Option<&[(remus_topology::wire::WireId, usize)]>,
) -> Result<FaceContribution, CheckError> {
    let face = topo.face(face_id)?;
    let full = ((0.0, std::f64::consts::TAU), (0.0, std::f64::consts::TAU));
    let project = |p| crate::classify::boundary::torus_uv(s, p);
    // A perforated torus's paired parallel and meridian form the
    // chart's seams. Near a horn pole the meridian's projected
    // u is ill-conditioned. Its samples can
    // widen the chart beyond one turn and prevent the pockets from
    // being aligned. Use the two complete seam cycles to establish
    // the exact chart, and project only the actual trimming loops.
    if !face.inner_wires().is_empty()
        && crate::classify::boundary::paired_horn_seams(topo, s, topo.wire(face.outer_wire())?)?
    {
        use std::f64::consts::PI;
        // Cut the tube at the pole. A regular pocket cannot cross
        // this cut. Keep each loop whole, including its junctions,
        // so its curved limits match the complementary patch.
        let (mut uv, _) = build_face_uv_with_holes(
            topo,
            face_id,
            &|p| {
                let (u, v) = project(p);
                (u, unwrap_angle(0., v))
            },
            Some(Outline::default()),
            true,
            true,
            WrappingHoles::Ignore,
            None,
            loops,
        )?;
        uv.align_pockets_u(full.0);
        // A winding or collapsed wire may have been omitted. Every
        // retained loop must close in this chart, including the
        // last step which sequential unwrapping does not visit.
        let regular = |pocket: &UvLoop| {
            let (Some(first), Some(last)) = (pocket.points.first(), pocket.points.last()) else {
                return false;
            };
            (first.y() - last.y()).abs() < PI
                && (first.x() - last.x()).abs() < PI
                && pocket
                    .points
                    .iter()
                    .all(|p| p.y().abs() < PI && (p.x() - pocket.u_center).abs() < PI)
        };
        if uv.pockets.len() != face.inner_wires().len()
            || !uv.pockets.iter().all(regular)
            || !separate_horn_pockets(topo, face, s)?
        {
            return Err(CheckError::IntegrationFailed(
                "unresolved pocket on a perforated horn torus".into(),
            ));
        }
        return by_area_mode!(
            area_only,
            AREA_ONLY,
            integrate_with_trimming::<_, AREA_ONLY>(
                s,
                full.0,
                (-PI, PI),
                rule,
                sign,
                &uv,
                PatchScale::ANGULAR,
            )
        );
    }
    // The reading below drops a hole that winds a whole period (it takes
    // such a loop for a seam of the chart). A face it reaches with one is a
    // band no band reader resolved: dropping its rim would integrate the
    // wrong region, so it is refused.
    for &wire in face.inner_wires() {
        if torus_wire_winds_a_period(topo, s, wire)? {
            return Err(CheckError::IntegrationFailed(
                "unresolved torus band: a hole winds a period".into(),
            ));
        }
    }
    let ((mut u_range, mut v_range), outline) =
        face_uv_bounds_with_outline(topo, face_id, &project, true, true, full, None, loops)?;
    // A torus is periodic in `v` as well, so the trimming boundary has
    // to be unwrapped on that axis too or a seam-crossing band lands in
    // a different branch than the range above.
    let (mut uv, _) = build_face_uv_with_holes(
        topo,
        face_id,
        &project,
        outline.clone(),
        true,
        true,
        WrappingHoles::Ignore,
        None,
        loops,
    )?;
    // A horn torus's patch that closes on its pole (a foot-corner
    // fillet's apex, where `u` is undefined) runs along the inner
    // equator there, as a pointed cone's trim runs along its apex.
    if let Some(pole_v) = crate::classify::boundary::torus_pole(s)
        && let Some(polar) = outline.and_then(|outline| {
            crate::classify::boundary::insert_pole_segments(
                &outline.points,
                pole_v,
                Some(std::f64::consts::TAU),
            )
        })
    {
        uv.boundary = UvLoop::new(
            polar.into_iter().map(|(u, v)| Point2::new(u, v)).collect(),
            false,
            true,
        );
        uv.u_periodic = false;
        let bounds = |axis: fn(Point2) -> f64| {
            uv.boundary
                .points
                .iter()
                .map(|&point| axis(point))
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                    (lo.min(x), hi.max(x))
                })
        };
        u_range = bounds(Point2::x);
        v_range = bounds(Point2::y);
    }
    // The window is the outline's extent, read from sampled vertices that lie
    // on the torus only within their stated tolerance: a face moved 3e4 out
    // and back read its `v` window 8e-13 wider than a period, which the
    // pocket alignment below refuses to read. A window wider than a period by
    // no more than that tolerance's angle is one period.
    let mut stated = 0.0_f64;
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oe in topo.wire(wire)?.edges() {
            let edge = topo.edge(oe.edge())?;
            for vertex in [edge.start(), edge.end()] {
                stated = stated.max(topo.vertex(vertex)?.tolerance());
            }
        }
    }
    let narrowest = s
        .minor_radius()
        .min((s.major_radius() - s.minor_radius()).abs())
        .max(s.minor_radius() * 1e-3);
    let slack = stated / narrowest;
    for range in [&mut u_range, &mut v_range] {
        let width = range.1 - range.0;
        if width > std::f64::consts::TAU && width <= std::f64::consts::TAU + slack {
            range.1 = range.0 + std::f64::consts::TAU;
        }
    }
    let aligned = align_torus_pockets(&mut uv, (u_range, v_range), face.inner_wires().len())?;
    // A pocket left wholly outside the window in `v` holds no quadrature
    // point: integrating would drop it.
    if !aligned
        && uv.pockets.iter().any(|pocket| {
            let (lo, hi) = pocket.v_extent();
            hi < v_range.0 || lo > v_range.1
        })
    {
        return Err(CheckError::IntegrationFailed(
            "unresolved torus pocket outside its chart window".into(),
        ));
    }
    by_area_mode!(
        area_only,
        AREA_ONLY,
        integrate_with_trimming::<_, AREA_ONLY>(
            s,
            u_range,
            v_range,
            rule,
            sign,
            &uv,
            PatchScale::ANGULAR,
        )
    )
}

/// A second reading of the guard quantities for short cylindrical patches.
/// The boundary integrator reads the 3D curves. This check instead integrates
/// the projected rectangle used by the sampler. The two must agree well inside
/// the usual 1e-3 sampling budget. Any doubt restores the original quadrature.
#[cfg(not(target_arch = "wasm32"))]
#[allow(clippy::too_many_arguments)]
fn cylinder_rectangle_agrees(
    topo: &Topology,
    face: &Face,
    s: &remus_math::surfaces::CylindricalSurface,
    uv: &FaceUv,
    bounds: UvBounds,
    reference: Point3,
    sign: f64,
    exact: &FaceContribution,
) -> bool {
    if !face.inner_wires().is_empty()
        || !uv.seamless_outer
        || !matches!(trimmed_branch(uv, false), TrimmedBranch::Boundary)
    {
        return false;
    }
    let Ok(rim) = topo.wire(face.outer_wire()) else {
        return false;
    };
    if !rim.is_closed() || rim.edges().len() != 4 {
        return false;
    }
    let mut arcs = 0_u8;
    for (i, oe) in rim.edges().iter().enumerate() {
        let Ok(edge) = topo.edge(oe.edge()) else {
            return false;
        };
        match edge.curve() {
            EdgeCurve::Circle(_) => arcs |= 1 << i,
            EdgeCurve::Line => {}
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return false,
        }
    }
    if !matches!(arcs, 0b0101 | 0b1010) || !rectangle_outline(&uv.boundary.points, bounds) {
        return false;
    }

    // Mean unit normal over the azimuth span is sinc(du/2) times
    // the unit normal at its midpoint. The axial displacement is tangent.
    let ((a, b), (lo, hi)) = bounds;
    let half = (b - a) / 2.;
    let r = s.radius();
    let offset = s.origin() - reference;
    let area = (b - a) * r * (hi - lo);
    let normal = s.normal(a.midpoint(b), 0.);
    let density = r + offset.dot(normal) * (half.sin() / half);
    let volume = sign * area * density / 3.;
    // A distant reference can magnify even the small admitted outline
    // departures. Keep this shortcut local relative to the radius.
    let scale = offset.length().max(lo.abs()).max(hi.abs());
    area.is_finite()
        && area > 0.
        && volume.is_finite()
        && scale <= 1e3 * r
        && (exact.area - area).abs() <= 1e-8 * area
        && (exact.volume - volume).abs() <= 1e-8 * volume.abs().max(area * r)
}

/// Check the *whole* closed walk in unit-square coordinates. Every
/// segment lies on one side, the oriented area requires a complete turn,
/// and total variation rules out extra turns and retracing.
#[cfg(not(target_arch = "wasm32"))]
fn rectangle_outline(points: &[Point2], ((a, b), (lo, hi)): UvBounds) -> bool {
    const BAND: f64 = 1e-11;
    let width = b - a;
    let height = hi - lo;
    if !(width > 0. && width <= std::f64::consts::PI && height > 0.) || points.len() < 4 {
        return false;
    }
    let project = |p: Point2| ((p.x() - a) / width, (p.y() - lo) / height);
    let (mut x, mut y) = project(points[points.len() - 1]);
    let mut area = 0.;
    let mut perimeter = 0.;
    for &p in points {
        let (u, v) = project(p);
        let side = |x: f64, u: f64| {
            x.abs().max(u.abs()) <= BAND || (1. - x).abs().max((1. - u).abs()) <= BAND
        };
        if !(side(x, u) || side(y, v)) || !(0.0..=1.0).contains(&u) || !(0.0..=1.0).contains(&v) {
            return false;
        }
        area += (u + x) * (v - y) * 0.5;
        perimeter += (u - x).abs() + (v - y).abs();
        (x, y) = (u, v);
    }
    (area.abs() - 1.).abs() <= 1e-10 && (perimeter - 4.).abs() <= 1e-9
}

/// The axial range `(v_lo, v_hi)` of a full-turn cylinder band: a face with
/// no inner wire bounded only by arcs of circles centred on the axis,
/// perpendicular to it, at the cylinder's radius, and by lines parallel to
/// the axis, whose arcs lie on exactly two `v` levels and sweep one turn on
/// each. Such a face is the whole rectangle `[0, 2π) × [v_lo, v_hi]` of the
/// surface however its rims are split. Anything else is `None`.
fn cylinder_band_domain(
    topo: &Topology,
    face: &Face,
    cylinder: &remus_math::surfaces::CylindricalSurface,
) -> Result<Option<(f64, f64)>, CheckError> {
    use std::f64::consts::TAU;
    if !face.inner_wires().is_empty() {
        return Ok(None);
    }
    let axis = cylinder.axis();
    let scale = cylinder.radius().max(1.0);
    let mut levels: Vec<(f64, f64)> = Vec::new();
    for oriented in topo.wire(face.outer_wire())?.edges() {
        let edge = topo.edge(oriented.edge())?;
        let tolerance = edge.tolerance().unwrap_or(1e-7).max(1e-12 * scale);
        match edge.curve() {
            EdgeCurve::Circle(circle) => {
                let (_, v) = cylinder.project_point(circle.center());
                let on_axis = (cylinder.origin() + axis * v - circle.center()).length();
                if on_axis > tolerance
                    || circle.normal().cross(axis).length() > 1e-9
                    || (circle.radius() - cylinder.radius()).abs() > tolerance
                {
                    return Ok(None);
                }
                let (t0, t1) = edge
                    .strict_domain()
                    .map_err(crate::error::edge_domain_validation)?;
                match levels
                    .iter_mut()
                    .find(|(level, _)| (*level - v).abs() <= tolerance)
                {
                    Some((_, sweep)) => *sweep += (t1 - t0).abs(),
                    None => levels.push((v, (t1 - t0).abs())),
                }
            }
            EdgeCurve::Line => {
                let start = topo.vertex(edge.start())?.point();
                let end = topo.vertex(edge.end())?.point();
                let along = end - start;
                if along.cross(axis).length() > tolerance {
                    return Ok(None);
                }
            }
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Ok(None),
        }
    }
    let [(a, sweep_a), (b, sweep_b)] = levels.as_slice() else {
        return Ok(None);
    };
    if (sweep_a - TAU).abs() > 1e-9 || (sweep_b - TAU).abs() > 1e-9 {
        return Ok(None);
    }
    Ok(Some((a.min(*b), a.max(*b))))
}

/// The `v` extent a face's own boundary curves cover on its surface.
///
/// A cylinder's and a cone's analytic domain is unbounded in `v`, so a face
/// whose projected boundary fails to bound a sub-region — every vertex landing
/// on one `(u, v)`, which is what a wall closed by a single closed edge does —
/// has no finite domain to fall back on, and integrating an infinite patch
/// makes every abscissa non-finite and the face's contribution NaN. Its
/// boundary curves themselves always have a finite extent, and it is the only
/// extent the face can cover, so that is the fallback. Every wire is sampled
/// along each edge's own span, not just at its vertices, because a single
/// closed edge has one vertex and an arc bows away from the chord between two.
///
/// A boundary that really does collapse to one `v` yields a zero-width range,
/// and the face then contributes nothing — which is what a face with no axial
/// extent should contribute.
fn face_boundary_v_extent<S: ParametricSurface>(
    topo: &Topology,
    face_id: FaceId,
    surface: &S,
) -> Result<(f64, f64), CheckError> {
    let face = topo.face(face_id)?;
    let mut v_min = f64::INFINITY;
    let mut v_max = f64::NEG_INFINITY;

    for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        let wire = topo.wire(wid)?;
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge())?;
            let start = topo.vertex(edge.start())?.point();
            let end = topo.vertex(edge.end())?.point();
            let (t0, t1) = edge
                .strict_domain()
                .map_err(crate::error::edge_domain_validation)?;
            for k in 0..=EXTENT_SAMPLES {
                #[allow(clippy::cast_precision_loss)]
                let f = k as f64 / EXTENT_SAMPLES as f64;
                let p = edge
                    .curve()
                    .evaluate_with_endpoints((t1 - t0).fma(f, t0), start, end);
                let (_, v) = surface.project_point(p);
                v_min = v_min.min(v);
                v_max = v_max.max(v);
            }
        }
    }

    if v_min.is_finite() && v_max.is_finite() {
        Ok((v_min, v_max))
    } else {
        Err(CheckError::IntegrationFailed(
            "face boundary has no finite extent on its surface".into(),
        ))
    }
}

/// The carrier a cone face is read on: `None` for `cone` itself, or the
/// cone with its axis reversed when the face lies below `cone`'s apex.
///
/// `ConicalSurface` is the double cone `A + v (cos a ρ(u) + sin a â)`. At
/// `v < 0` the point at longitude `u` lies at `−ρ(u)`, half a turn round the
/// axis from the longitude `project_point` answers (the point's own), so a
/// face charted at `v < 0` by projection and read back by evaluation is its
/// own mirror image across the axis: the right area, the wrong moments. The
/// same nappe is the `v > 0` nappe of the cone with the axis reversed (same
/// apex and half-angle, the frame `(x̂, −ŷ, −â)`), where projection and
/// evaluation invert each other. Its parametric normal `∂P/∂u × ∂P/∂v`
/// points away from the axis, as the face's own does on that nappe, so the
/// face's sense carries over unchanged.
///
/// The nappe is the side of the apex the sampled boundary reaches farther
/// into. A face whose boundary also reaches the other side by more than
/// rounding of its reach (or the tolerance of a vertex at the apex) is
/// refused: no single chart reads it. A face lying wholly within its vertex
/// tolerance of the apex keeps the carrier itself: it is below tolerance by
/// construction, on either nappe.
/// A cone whose half-angle has `sin a ≤ 1e-15` is refused too: there
/// `project_point` reads `v` off the radius, never negative, so the nappes
/// cannot be told apart.
///
/// # Errors
///
/// [`CheckError::IntegrationFailed`] for a face on both nappes or on a
/// degenerate cone, and the errors of [`face_boundary_v_extent`].
fn upper_nappe_cone(
    topo: &Topology,
    face_id: FaceId,
    cone: &remus_math::surfaces::ConicalSurface,
) -> Result<Option<remus_math::surfaces::ConicalSurface>, CheckError> {
    if cone.half_angle().sin() <= CONE_NAPPE_MIN_SIN {
        return Err(CheckError::IntegrationFailed(
            "a cone face's carrier is too flat to tell its nappes apart".into(),
        ));
    }
    let (lo, hi) = face_boundary_v_extent(topo, face_id, cone)?;
    if lo >= 0.0 {
        return Ok(None);
    }
    // How far past the apex the boundary may reach and still be on one
    // nappe: rounding of its reach, and the tolerance of a vertex that is
    // the apex within that tolerance (a pointed face's apex vertex). A
    // vertex elsewhere excuses nothing, however loose.
    let face = topo.face(face_id)?;
    let mut slack = 1e-9 * lo.abs().max(hi.abs());
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oriented in topo.wire(wire)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            for vertex in [edge.start(), edge.end()] {
                let vertex = topo.vertex(vertex)?;
                if (vertex.point() - cone.apex()).length() <= vertex.tolerance() {
                    slack = slack.max(vertex.tolerance());
                }
            }
        }
    }
    // The nappe is the side the boundary reaches farther into; the slack
    // only excuses the other side's overshoot, so it never keeps a face on
    // the wrong chart.
    let below = -lo > hi;
    if (if below { hi } else { -lo }) > slack {
        return Err(CheckError::IntegrationFailed(
            "a cone face's boundary reaches both nappes of its carrier".into(),
        ));
    }
    Ok(below.then(|| cone.with_reversed_axis()))
}

/// The smallest `sin a` at which a cone's nappes are told apart.
///
/// `a` is the half-angle from the radial plane. At or below it `project_point` reads `v` off the
/// radius, never negative, and [`cone_chart_carrier`] refuses the face;
/// every reader deciding a point's or a face's nappe uses this one floor.
pub const CONE_NAPPE_MIN_SIN: f64 = 1e-15;

/// The carrier every exact cone reader charts `face_id` on.
///
/// That is `cone` itself, or the cone with its axis reversed when the face's
/// boundary lies below `cone`'s apex (see the private `upper_nappe_cone` for
/// the decision). The boundary is sampled along every edge, not only at its
/// vertices.
///
/// # Errors
///
/// [`CheckError::IntegrationFailed`] for a face whose boundary reaches both
/// nappes, or a carrier too flat to tell them apart, and the topology and
/// edge-domain errors of reading the boundary.
pub fn cone_chart_carrier(
    topo: &Topology,
    face_id: FaceId,
    cone: &remus_math::surfaces::ConicalSurface,
) -> Result<remus_math::surfaces::ConicalSurface, CheckError> {
    Ok(upper_nappe_cone(topo, face_id, cone)?.unwrap_or_else(|| cone.clone()))
}

/// Integrate a torus face bounded by two monotone tube-wrapping rims.
///
/// Returns `None` when the boundary is outside this qualified band family.
/// This lets measurement callers retain their fallback for unsupported trims.
///
/// # Errors
/// Returns an error for missing topology or an exceeded trim-sampling budget.
pub fn integrate_torus_band_face(
    topo: &Topology,
    face_id: FaceId,
    gauss_order: usize,
) -> Result<Option<FaceContribution>, CheckError> {
    integrate_torus_band_face_about(topo, face_id, gauss_order, Point3::new(0.0, 0.0, 0.0))
}

/// [`integrate_torus_band_face`] with every positional integrand taken about
/// `reference` instead of the world origin (B58 contract).
///
/// # Errors
///
/// As [`integrate_torus_band_face`], plus a non-finite `reference`.
pub fn integrate_torus_band_face_about(
    topo: &Topology,
    face_id: FaceId,
    gauss_order: usize,
    reference: Point3,
) -> Result<Option<FaceContribution>, CheckError> {
    if ![reference.x(), reference.y(), reference.z()]
        .iter()
        .all(|c| c.is_finite())
    {
        return Err(CheckError::IntegrationFailed(
            "integration reference point must be finite".into(),
        ));
    }
    let face = topo.face(face_id)?;
    let FaceSurface::Torus(torus) = face.surface() else {
        return Ok(None);
    };
    let rule = IntegrationRule {
        order: gauss_order,
        adaptive: None,
        knots: None,
        reference,
        moments: MomentRequest::Full,
        ruled_guard: false,
        flux: None,
        cone_apex: None,
        boundary: None,
    };
    let sign = if face.is_reversed() { -1.0 } else { 1.0 };
    let Some(band) = integrate_torus_tube_band(false, topo, face_id, torus, rule, sign)? else {
        return Ok(None);
    };
    // The reading `integrate_face` takes of the same face.
    Ok(Some(
        torus_boundary_reading(topo, face_id, torus, rule, true)?.unwrap_or(band),
    ))
}

/// Integrate between two rims that each wrap one torus angle once, using their
/// oriented material side.
///
/// Two families qualify. Rims that wrap the TUBE (minor `v`) angle bound a
/// sector of the tube between two meridians. Rims that wrap the MAJOR (`u`)
/// angle bound a revolved band between two parallels: the fillet a rolling
/// ball leaves on a cylinder's rim, closing on its cap, is one, its rims the
/// wall's tangent circle and the cap's. That face has no seam edge, so its
/// projected outline spans both periods and trims nothing, and the generic
/// path integrated the WHOLE torus (`2π²Rr²`) in its place.
///
/// Non-default adaptive controls refine the same sliced domain (breaks on the
/// wrapped angle at every rim sample, sweep spans between the rims); the
/// default controls and the order-only API keep the fixed rule.
#[allow(clippy::too_many_lines, clippy::cast_precision_loss)]
fn integrate_torus_tube_band(
    area_only: bool,
    topo: &Topology,
    face_id: FaceId,
    torus: &remus_math::surfaces::ToroidalSurface,
    rule: IntegrationRule<'_>,
    sign: f64,
) -> Result<Option<FaceContribution>, CheckError> {
    use std::f64::consts::{PI, TAU};
    let order = rule.order;
    let reference = rule.reference;
    let face = topo.face(face_id)?;
    if face.inner_wires().len() != 1 {
        return Ok(None);
    }
    let edge_count = topo
        .wire(face.outer_wire())?
        .edges()
        .len()
        .saturating_add(topo.wire(face.inner_wires()[0])?.edges().len());
    if edge_count.saturating_mul(TRIM_SAMPLES) > MAX_TRIM_POINTS {
        return Err(trim_budget_error());
    }
    let sample = |samples| -> Result<_, CheckError> {
        let mut wires = Vec::with_capacity(2);
        for wire in [face.outer_wire(), face.inner_wires()[0]] {
            let points = crate::util::wire_polygon_curve_sampled(topo, wire, samples, samples)?;
            let uv: Vec<_> = points.into_iter().map(|p| torus.project_point(p)).collect();
            wires.push(uv);
        }
        Ok(wires)
    };
    let wires = sample(TRIM_SAMPLES)?;
    if wires.iter().any(|rim| rim.len() < 3) {
        return Ok(None);
    }
    // Each rim as `(wrapped angle, other angle)` samples sorted on the wrapped
    // angle, with the signed turn it makes; `None` unless both rims wrap
    // `wraps_tube`'s angle once and are single-valued graphs over it.
    let rings_wrapping = |wraps_tube: bool| {
        let key = |(u, v): (f64, f64)| if wraps_tube { (v, u) } else { (u, v) };
        let mut rings = Vec::with_capacity(2);
        let mut windings = Vec::with_capacity(2);
        for uv in &wires {
            let mut keyed: Vec<_> = uv.iter().copied().map(key).collect();
            keyed.push(keyed[0]);
            let mut winding = 0.0;
            for pair in keyed.windows(2) {
                let delta = (pair[1].0 - pair[0].0 + PI).rem_euclid(TAU) - PI;
                winding += delta;
            }
            if (winding.abs() - TAU).abs() > 1e-6 {
                return None;
            }
            // A folded rim is not a single-valued graph over the wrapped angle.
            if keyed.windows(2).any(|pair| {
                let delta = (pair[1].0 - pair[0].0 + PI).rem_euclid(TAU) - PI;
                delta * winding < -1e-10
            }) {
                return None;
            }
            keyed.pop();
            let mut ring: Vec<_> = keyed
                .into_iter()
                .map(|(wrapped, other)| (wrapped.rem_euclid(TAU), other))
                .collect();
            ring.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
            if ring.windows(2).any(|pair| {
                (pair[1].0 - pair[0].0).abs() < 1e-12
                    && ((pair[1].1 - pair[0].1 + PI).rem_euclid(TAU) - PI).abs() > 1e-8
            }) {
                return None;
            }
            ring.dedup_by(|a, b| (a.0 - b.0).abs() < 1e-12);
            if ring.len() < 3 {
                return None;
            }
            rings.push(ring);
            windings.push(winding);
        }
        (windings[0] * windings[1] < 0.0).then_some((rings, windings))
    };
    // The tube family is tried first, so a rim that happens to qualify for
    // both keeps the reading it had before the major family existed.
    let (wraps_tube, rings, windings) = match rings_wrapping(true) {
        Some((rings, windings)) => (true, rings, windings),
        None => {
            if let Some((rings, windings)) = rings_wrapping(false) {
                (false, rings, windings)
            } else {
                // Rims that bound a band but fold back over the angle they
                // wrap are read slice by slice; the general trimmed reading
                // would drop the rim that winds a period.
                for wraps_tube in [true, false] {
                    if let Some(band) = torus_folded_band::FoldedBand::new(&wires, wraps_tube) {
                        // On smooth rim segments chord error scales with the
                        // square of the spacing. Refine folded bands by up to
                        // two halvings, retaining the original nodes and cap.
                        let samples = folded_rim_samples(edge_count);
                        let band = if samples > TRIM_SAMPLES {
                            torus_folded_band::FoldedBand::new(&sample(samples)?, wraps_tube)
                                .ok_or_else(|| {
                                    CheckError::IntegrationFailed(
                                        "unresolved refined folded torus band".into(),
                                    )
                                })?
                        } else {
                            band
                        };
                        return integrate_folded_torus_band(
                            area_only, torus, &band, wraps_tube, rule, sign,
                        )
                        .map(Some);
                    }
                }
                return Ok(None);
            }
        }
    };
    // The material lies left of the outer rim in the right-handed `(u, v)`
    // chart. Walking `-v` puts it toward `+u`; walking `+u` puts it toward
    // `+v`.
    let sweeps_forward = if wraps_tube {
        windings[0] < 0.0
    } else {
        windings[0] > 0.0
    };
    let at = |ring: &[(f64, f64)], key: f64| {
        let index = ring.partition_point(|point| point.0 <= key);
        let (a, b) = if index == 0 {
            (
                (ring[ring.len() - 1].0 - TAU, ring[ring.len() - 1].1),
                ring[0],
            )
        } else if index == ring.len() {
            (ring[index - 1], (ring[0].0 + TAU, ring[0].1))
        } else {
            (ring[index - 1], ring[index])
        };
        let delta = (b.1 - a.1 + PI).rem_euclid(TAU) - PI;
        // Limit the correction to one chord length in the angular
        // chart. At an extremum the other angle's net change can vanish.
        let width = b.0 - a.0;
        (
            a.1 + delta * (key - a.0) / width,
            (delta * delta + width * width).sqrt(),
        )
    };
    let mut breaks = vec![0.0, TAU];
    for ring in &rings {
        breaks.extend(ring.iter().map(|point| point.0));
    }
    breaks.compact_sort_by(f64::total_cmp);
    breaks.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
    // Discard the entire fitted pass on a missed bracket, including
    // any partial flux. Retry on the original chords at most once.
    let mut exact = torus_band_rims::ExactRims::new(
        topo,
        torus,
        [face.outer_wire(), face.inner_wires()[0]],
        wraps_tube,
    )?;
    if exact.is_some() {
        let limits = |key| (at(&rings[0], key).0, at(&rings[1], key).0);
        if breaks
            .windows(2)
            .any(|pair| !torus_band_rims::chords_clear(limits(pair[0]), limits(pair[1])))
        {
            return Err(CheckError::IntegrationFailed(
                "crossed sampled torus band rims".into(),
            ));
        }
    }
    loop {
        let missed = std::cell::Cell::new(false);
        let ambiguous = std::cell::Cell::new(false);
        let sweep = |outer: f64| {
            let (a, da) = at(&rings[0], outer);
            let (b, db) = at(&rings[1], outer);
            let span = if sweeps_forward {
                (b - a).rem_euclid(TAU)
            } else {
                -(a - b).rem_euclid(TAU)
            };
            let Some(rims) = &exact else {
                return (a, span);
            };
            if !missed.get() && !ambiguous.get() {
                if let Some((x, y)) = rims.other_at(0, outer, a).zip(rims.other_at(1, outer, b)) {
                    let shift = (x - a, y - b);
                    let Some(limits) = torus_band_rims::corrected((a, span), shift) else {
                        ambiguous.set(true);
                        return (a, span);
                    };
                    if shift.0.abs() <= da && shift.1.abs() <= db {
                        return limits;
                    }
                }
                missed.set(true);
            }
            (a, span)
        };
        // `outer` runs along the wrapped angle, `inner` sweeps between the rims.
        let inner_scale = if wraps_tube {
            PatchScale::ANGULAR.u
        } else {
            PatchScale::ANGULAR.v
        };
        let check_turn = || {
            if ambiguous.get() {
                return Err(CheckError::IntegrationFailed(
                    "ambiguous fitted torus band sweep".into(),
                ));
            }
            Ok(())
        };
        if let Some(options) = rule.requested_refinement() {
            let spans = |outer: f64| {
                let (a, span) = sweep(outer);
                vec![(a, a + span)]
            };
            let result = adaptive::integrate_sliced(
                torus,
                &adaptive::Sliced {
                    breaks: &breaks,
                    inner_knots: &[],
                    outer_scale: f64::INFINITY,
                    inner_scale,
                    spans: &spans,
                    outer_is_v: wraps_tube,
                },
                sign,
                options,
                reference,
                None,
            )
            .map(Some);
            check_turn()?;
            if missed.get() {
                exact = None;
                continue;
            }
            return result;
        }
        let gauss = gauss_legendre_points(order);
        let mut acc = Accumulator {
            moments: rule.moments,
            ..Accumulator::default()
        };
        let mut scratch = DerivativeScratch::new();
        by_area_mode!(
            area_only,
            AREA_ONLY,
            for interval in breaks.windows(2) {
                let outer_scale = (interval[1] - interval[0]) / 2.0;
                let outer_mid = f64::midpoint(interval[0], interval[1]);
                for g_outer in gauss {
                    let outer = outer_scale.fma(g_outer.x, outer_mid);
                    let (a, span) = sweep(outer);
                    let patches = patch_count(span.abs(), inner_scale);
                    let step = span / patches as f64;
                    for patch in 0..patches {
                        let mid = a + (patch as f64 + 0.5) * step;
                        for g_inner in gauss {
                            let inner = (step / 2.0).fma(g_inner.x, mid);
                            let (u, v) = if wraps_tube {
                                (inner, outer)
                            } else {
                                (outer, inner)
                            };
                            acc.add::<_, AREA_ONLY>(
                                torus,
                                u,
                                v,
                                g_inner.w * g_outer.w * step.abs() / 2.0 * outer_scale,
                                reference,
                                &mut scratch,
                            );
                        }
                    }
                }
            }
        );
        check_turn()?;
        if missed.get() {
            exact = None;
            continue;
        }
        if !area_only {
            rule.record_flux(acc.flux(sign));
        }
        return Ok(Some(acc.finish(sign)));
    }
}

/// Nested chord levels for the two folded rims together. Each curved
/// edge contributes exactly `samples` points, each straight edge one.
fn folded_rim_samples(edge_count: usize) -> usize {
    let mut samples = TRIM_SAMPLES;
    while samples < 4 * TRIM_SAMPLES && edge_count.saturating_mul(2 * samples) <= MAX_TRIM_POINTS {
        samples *= 2;
    }
    samples
}

/// Integrate a torus band whose rims fold back over the angle they wrap
/// ([`torus_folded_band`]): at each abscissa of the wrapped angle, over every
/// arc of the other angle the slice holds. A slice the rims do not bound as a
/// band refuses the face.
#[allow(clippy::cast_precision_loss)]
fn integrate_folded_torus_band(
    area_only: bool,
    torus: &remus_math::surfaces::ToroidalSurface,
    band: &torus_folded_band::FoldedBand,
    wraps_tube: bool,
    rule: IntegrationRule<'_>,
    sign: f64,
) -> Result<FaceContribution, CheckError> {
    let unresolved = || CheckError::IntegrationFailed("unresolved folded torus band".into());
    let inner_scale = if wraps_tube {
        PatchScale::ANGULAR.u
    } else {
        PatchScale::ANGULAR.v
    };
    if let Some(options) = rule.requested_refinement() {
        let failed = std::cell::Cell::new(false);
        let spans = |outer: f64| {
            band.slice(outer).map_or_else(
                |_| {
                    failed.set(true);
                    Vec::new()
                },
                |arcs| arcs.into_iter().map(|(a, span)| (a, a + span)).collect(),
            )
        };
        let result = adaptive::integrate_sliced(
            torus,
            &adaptive::Sliced {
                breaks: &band.breaks,
                inner_knots: &[],
                outer_scale: f64::INFINITY,
                inner_scale,
                spans: &spans,
                outer_is_v: wraps_tube,
            },
            sign,
            options,
            rule.reference,
            None,
        );
        if failed.get() {
            return Err(unresolved());
        }
        return result;
    }
    let gauss = gauss_legendre_points(rule.order);
    let mut acc = Accumulator {
        moments: rule.moments,
        ..Accumulator::default()
    };
    let mut scratch = DerivativeScratch::new();
    let reference = rule.reference;
    by_area_mode!(
        area_only,
        AREA_ONLY,
        for interval in band.breaks.windows(2) {
            let outer_scale = (interval[1] - interval[0]) / 2.0;
            let outer_mid = f64::midpoint(interval[0], interval[1]);
            for g_outer in gauss {
                let outer = outer_scale.fma(g_outer.x, outer_mid);
                for (a, span) in band.slice(outer).map_err(|_| unresolved())? {
                    let patches = patch_count(span, inner_scale);
                    let step = span / patches as f64;
                    for patch in 0..patches {
                        let mid = a + (patch as f64 + 0.5) * step;
                        for g_inner in gauss {
                            let inner = (step / 2.0).fma(g_inner.x, mid);
                            let (u, v) = if wraps_tube {
                                (inner, outer)
                            } else {
                                (outer, inner)
                            };
                            acc.add::<_, AREA_ONLY>(
                                torus,
                                u,
                                v,
                                g_inner.w * g_outer.w * step / 2.0 * outer_scale,
                                reference,
                                &mut scratch,
                            );
                        }
                    }
                }
            }
        }
    );
    if !area_only {
        rule.record_flux(acc.flux(sign));
    }
    Ok(acc.finish(sign))
}

/// A face boundary loop projected into its surface's UV domain.
///
/// `u` is stored unwrapped — consecutive samples differ by less than half a
/// period — so a loop straddling the seam stays contiguous instead of splitting
/// in two. The window it was unwrapped into is remembered, because a quadrature
/// abscissa has to be brought into the same branch before it can be tested
/// against the loop.
#[derive(Debug, Clone, Default)]
struct UvLoop {
    points: Vec<Point2>,
    u_center: f64,
    /// Which points are corners of the trim, where the error-controlled rule
    /// breaks `u` (see `smooth_trim`): sampler edge junctions and sharp
    /// turns. Empty for a loop built without sampler provenance, in which
    /// every point is a corner and the loop reads as the fixed rule reads it.
    /// A point past its end is a corner too.
    corners: Vec<bool>,
    /// Whether unwrapping moved any sample by a whole turn of `2π` off the
    /// coordinates it was built from. On a carrier whose period is not `2π`
    /// such a sample is no image of the point it was projected from (see
    /// [`nurbs_trim_steps_across_period`]); `false` for a loop no unwrap
    /// lifted, whose samples are its inputs to within one rounding.
    lifted: bool,
}

impl UvLoop {
    /// Wrap a projected boundary into a loop, unwrapping each periodic axis
    /// sequentially.
    ///
    /// `v` needs the same treatment as `u` on a doubly-periodic surface. A
    /// torus band whose `v` extent crosses the period seam projects, in
    /// canonical `v`, to the band on the OTHER side of its two rims traversed
    /// backwards — same rectangle, opposite winding — because the seam run
    /// jumps `2pi` mid-loop. Trimming against that accepts exactly the
    /// complement of the face, so every abscissa in the range
    /// `face_uv_bounds` derived (which does unwrap `v`) is rejected and the
    /// face integrates to zero.
    fn new(mut points: Vec<Point2>, u_periodic: bool, v_periodic: bool) -> Self {
        let mut lifted = false;
        for i in 1..points.len() {
            let (prev, next) = (points[i - 1], points[i]);
            let u = if u_periodic {
                lifted |= unwrap_turns(next.x() - prev.x()) != 0.0;
                unwrap_angle(prev.x(), next.x())
            } else {
                next.x()
            };
            let v = if v_periodic {
                lifted |= unwrap_turns(next.y() - prev.y()) != 0.0;
                unwrap_angle(prev.y(), next.y())
            } else {
                next.y()
            };
            points[i] = Point2::new(u, v);
        }
        let u_min = points.iter().map(|p| p.x()).fold(f64::INFINITY, f64::min);
        let u_max = points
            .iter()
            .map(|p| p.x())
            .fold(f64::NEG_INFINITY, f64::max);
        let u_center = if points.is_empty() {
            0.0
        } else {
            f64::midpoint(u_min, u_max)
        };
        Self {
            points,
            u_center,
            corners: Vec::new(),
            lifted,
        }
    }

    /// Absolute shoelace area. Near zero means the loop has collapsed onto a
    /// line or a point, or it wraps the periodic axis rather than closing.
    fn area(&self) -> f64 {
        let n = self.points.len();
        if n < 3 {
            return 0.0;
        }
        let mut a = 0.0;
        for i in 0..n {
            let p = self.points[i];
            let q = self.points[(i + 1) % n];
            a += p.x() * q.y() - q.x() * p.y();
        }
        (a * 0.5).abs()
    }

    /// Signed total of the shortest `u` steps around the loop: `±2π` when it
    /// wraps the periodic axis once, `~0` when it closes without wrapping.
    ///
    /// Taking each step by its shortest representative makes the total
    /// independent of how finely the loop was sampled.
    fn u_winding(&self) -> f64 {
        let tau = std::f64::consts::TAU;
        let n = self.points.len();
        (0..n)
            .map(|i| {
                let d = self.points[(i + 1) % n].x() - self.points[i].x();
                d - tau * ((d + std::f64::consts::PI) / tau).floor()
            })
            .sum()
    }

    fn v_extent(&self) -> (f64, f64) {
        self.points
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), point| {
                (lo.min(point.y()), hi.max(point.y()))
            })
    }

    /// Close a winding sphere rim at its pole. Keep the rim's cut away
    /// from a longitude reversal so the closure cannot cross the outline.
    fn close_to_pole(&mut self, winding: f64, hole: bool) -> Result<(f64, f64), CheckError> {
        use std::f64::consts::{FRAC_PI_2, TAU};

        let original = &self.points;
        let mut suffix = vec![(f64::INFINITY, f64::NEG_INFINITY); original.len() + 1];
        for (i, point) in original.iter().enumerate().rev() {
            suffix[i] = (
                suffix[i + 1].0.min(point.x()),
                suffix[i + 1].1.max(point.x()),
            );
        }
        let (mut prefix_min, mut prefix_max) = (f64::INFINITY, f64::NEG_INFINITY);
        let cut = original
            .iter()
            .enumerate()
            .find_map(|(i, point)| {
                // The rim closes one turn on from its cut, so all of it must
                // lie between the two: a fold past either would be left out.
                let end = point.x() + winding;
                let lo = suffix[i].0.min(prefix_min + winding).min(end);
                let hi = suffix[i].1.max(prefix_max + winding).max(end);
                if hi - lo <= TAU + 1e-9 {
                    return Some(i);
                }
                prefix_min = prefix_min.min(point.x());
                prefix_max = prefix_max.max(point.x());
                None
            })
            .ok_or_else(|| {
                CheckError::IntegrationFailed(
                    "polar boundary cannot be represented in one longitude chart".into(),
                )
            })?;
        if cut > 0 || !hole {
            let mut points = std::mem::take(&mut self.points);
            points.rotate_left(cut);
            let mut rim = Self::new(points, true, false);
            if self.corners.len() == rim.points.len() {
                self.corners.rotate_left(cut);
                rim.corners = std::mem::take(&mut self.corners);
            }
            *self = rim;
        }
        let first = self.points[0];
        let end = first.x() + winding;
        let pole = FRAC_PI_2.copysign(if hole { -winding } else { winding });
        self.points.extend([
            Point2::new(end, first.y()),
            Point2::new(end, pole),
            Point2::new(first.x(), pole),
        ]);
        // Keep the sampler's junctions on the real rim. Only the cut
        // and the artificial path to the pole must stay on their chords.
        if !self.corners.is_empty() {
            self.corners[0] = true;
            self.corners.extend([true; 3]);
        }
        let bounds = self
            .points
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                (lo.min(p.x()), hi.max(p.x()))
            });
        self.u_center = f64::midpoint(bounds.0, bounds.1);
        Ok(bounds)
    }

    /// `u` brought into the branch this loop's own coordinates live in.
    fn wrap_u(&self, u: f64, u_periodic: bool) -> f64 {
        if u_periodic {
            unwrap_angle(self.u_center, u)
        } else {
            u
        }
    }

    /// Whether `(u, v)` lies inside the patch this loop encloses.
    #[cfg(test)]
    fn encloses(&self, u: f64, v: f64, u_periodic: bool) -> bool {
        self.encloses_with(None, u, v, u_periodic)
    }

    /// [`Self::encloses`], visiting only the edges `index` (from
    /// [`Self::edge_v_index`]) files under `v` when one is supplied — the
    /// same winding number, so the same verdict.
    fn encloses_with(
        &self,
        index: Option<&IntervalIndex>,
        u: f64,
        v: f64,
        u_periodic: bool,
    ) -> bool {
        use remus_math::predicates::point_in_polygon;
        let point = Point2::new(self.wrap_u(u, u_periodic), v);
        match index {
            Some(index) => winding_number_over(point, &self.points, index.candidates(v)) != 0,
            None => point_in_polygon(point, &self.points),
        }
    }

    /// Index over the `v` extents of the closed polygon's edges
    /// `i -> (i + 1) % n`, for [`Self::encloses_with`].
    fn edge_v_index(&self) -> Option<IntervalIndex> {
        let n = self.points.len();
        let intervals: Vec<(f64, f64)> = (0..n)
            .map(|i| {
                let (a, b) = (self.points[i].y(), self.points[(i + 1) % n].y());
                (a.min(b), a.max(b))
            })
            .collect();
        IntervalIndex::build(&intervals)
    }

    /// Segment `i` as [`Self::for_each_v_crossing`] walks it.
    fn crossing_segment(&self, i: usize, wraps: bool) -> (Point2, Point2) {
        let n = self.points.len();
        let a = self.points[i];
        let b = if i + 1 < n {
            self.points[i + 1]
        } else if wraps {
            Point2::new(
                self.points[0].x() + std::f64::consts::TAU,
                self.points[0].y(),
            )
        } else {
            self.points[0]
        };
        (a, b)
    }

    /// Index over the `u` extents of the segments
    /// [`Self::for_each_v_crossing`] walks with this `wraps`.
    fn segment_u_index(&self, wraps: bool) -> Option<IntervalIndex> {
        if self.points.len() < 2 {
            return None;
        }
        let intervals: Vec<(f64, f64)> = (0..self.points.len())
            .map(|i| {
                let (a, b) = self.crossing_segment(i, wraps);
                (a.x().min(b.x()), a.x().max(b.x()))
            })
            .collect();
        IntervalIndex::build(&intervals)
    }

    /// Call `f` with the `v` of every point where the vertical line at `u`
    /// crosses this loop.
    ///
    /// `wraps` selects how the loop closes: a patch loop closes by a chord
    /// from its last sample back to its first, a period-wrapping loop by the
    /// step to its first sample one whole turn on. Each segment is taken
    /// half-open in `u` so a shared endpoint is reported once.
    ///
    /// With `index` (from [`Self::segment_u_index`] with the same `wraps`),
    /// visits only the segments it files under the query `u`. Every segment
    /// that can cross is among them and is tested exactly as the full scan
    /// tests it; crossings may arrive in a different order, which no caller
    /// observes (cuts are sorted, strands counted).
    fn for_each_v_crossing_with(
        &self,
        index: Option<&IntervalIndex>,
        u: f64,
        u_periodic: bool,
        wraps: bool,
        mut f: impl FnMut(f64),
    ) {
        let tau = std::f64::consts::TAU;
        let n = self.points.len();
        if n < 2 {
            return;
        }
        let uq = if wraps {
            let u0 = self.points[0].x();
            let d = u - u0;
            u0 + d - tau * (d / tau).floor()
        } else {
            self.wrap_u(u, u_periodic)
        };

        let mut visit = |i: usize| {
            let (a, b) = self.crossing_segment(i, wraps);
            let (lo, hi) = if a.x() <= b.x() {
                (a.x(), b.x())
            } else {
                (b.x(), a.x())
            };
            if uq >= lo && uq < hi {
                let t = (uq - a.x()) / (b.x() - a.x());
                f((b.y() - a.y()).fma(t, a.y()));
            }
        };
        match index {
            Some(index) => index.candidates(uq).iter().copied().for_each(&mut visit),
            None => (0..n).for_each(&mut visit),
        }
    }

    /// Reverse the point order so the loop's net `u` step is positive.
    fn oriented_along_u(mut self) -> Self {
        if self.u_winding() < 0.0 {
            self.points.reverse();
            if self.corners.len() == self.points.len() {
                self.corners.reverse();
            } else {
                self.corners.clear();
            }
        }
        self
    }

    /// How many strands of a `u`-wrapping loop lie above `v` at abscissa `u`.
    ///
    /// A loop that wraps the period encloses no patch — it separates the wall
    /// into bands — so it is counted rather than tested for containment. There
    /// is no closing chord: the last sample joins the first one whole turn on,
    /// which is what makes the count the number of times the curve is above the
    /// abscissa rather than a polygon crossing number.
    ///
    /// The loop must already be [`Self::oriented_along_u`].
    fn strands_above(&self, index: Option<&IntervalIndex>, u: f64, v: f64) -> usize {
        let mut count = 0;
        self.for_each_v_crossing_with(index, u, true, true, |vc| {
            if vc > v {
                count += 1;
            }
        });
        count
    }
}

/// What the number of band strands beside an abscissa says about it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum BandRule {
    /// The bands are holes: the abscissa is out when an odd number of them
    /// lie above it.
    Holes,
    /// The bands are the face's whole boundary (its outer wire wraps the
    /// axis with no seam), closed by the other bands or by a cone's apex
    /// below them all: the abscissa is in when an odd number of them lie
    /// above it.
    Boundary,
}

/// A face's boundary and holes in its surface's UV domain.
#[derive(Debug, Clone, Default)]
struct FaceUv {
    /// The outer wire.
    boundary: UvLoop,
    /// Inner wires that enclose a patch: a hole in the ordinary sense.
    pockets: Vec<UvLoop>,
    /// Inner wires that wrap the periodic `u` axis of a surface whose `v` runs
    /// to infinity. Such a loop bounds a band, not a patch.
    bands: Vec<UvLoop>,
    /// Whether `u` is periodic on this surface.
    u_periodic: bool,
    /// `v` positions of full-revolution constant-`v` holes, which clip the
    /// integration range instead of masking abscissae (see
    /// [`full_revolution_hole_vs`]).
    hole_vs: Vec<f64>,
    /// Whether the outer wire uses no edge twice: no seam runs through it,
    /// so an outer wire that wraps the periodic axis is a whole rim, not a
    /// rim joined to a seam (see `define_trimmed_integrator`).
    seamless_outer: bool,
}

impl FaceUv {
    /// Place each pocket within one turn of the integration window,
    /// so the trim's neighbouring periodic images cover both sides of its cut.
    fn align_pockets_u(&mut self, u_bounds: (f64, f64)) {
        let center = f64::midpoint(u_bounds.0, u_bounds.1);
        for pocket in &mut self.pockets {
            let lifted = unwrap_angle(center, pocket.u_center);
            let shift = lifted - pocket.u_center;
            for point in &mut pocket.points {
                *point = Point2::new(point.x() + shift, point.y());
            }
            pocket.u_center = lifted;
        }
    }
}

/// Projecting to a horn torus preserves azimuth and the sign of axial
/// height. Separate each pair of holes by the equator or by disjoint
/// azimuth sectors. A sector narrower than half a turn is a convex cone:
/// bounding the poles bounds a complete positive-weight rational spline.
/// Touching, nested or unresolved holes must not be subtracted as a union.
fn separate_horn_pockets(
    topo: &Topology,
    face: &Face,
    t: &remus_math::surfaces::ToroidalSurface,
) -> Result<bool, CheckError> {
    use std::f64::consts::PI;
    struct Sector {
        upper: bool,
        lower: bool,
        azimuth: Option<(f64, f64)>,
    }
    if face.inner_wires().len() < 2 {
        return Ok(true);
    }
    let mut sectors: Vec<Sector> = Vec::new();
    for &id in face.inner_wires() {
        let mut start = None;
        let mut angular = true;
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        let (mut upper, mut lower) = (true, true);
        for oe in topo.wire(id)?.edges() {
            let e = topo.edge(oe.edge())?;
            let EdgeCurve::NurbsCurve(curve) = e.curve() else {
                return Ok(false);
            };
            curve.validate()?;
            let tol = e
                .effective_tolerance(topo.vertex(e.start())?.tolerance())
                .max(topo.vertex(e.end())?.tolerance());
            for &p in curve.control_points() {
                let delta = p - t.center();
                let height = delta.dot(t.z_axis());
                let band = tol + 64. * f64::EPSILON * (delta.length() + t.major_radius());
                upper &= height > band;
                lower &= height < -band;
                let (x, y) = (delta.dot(t.x_axis()), delta.dot(t.y_axis()));
                let rho = x.hypot(y);
                if !rho.is_finite() || !band.is_finite() || !height.is_finite() {
                    return Ok(false);
                }
                // A pole on the axis invalidates only the angular proof.
                // Keep checking heights over the entire control hull.
                if rho <= band {
                    angular = false;
                    continue;
                }
                let angle = y.atan2(x);
                let u = unwrap_angle(*start.get_or_insert(angle), angle);
                let du = (band / rho).asin();
                lo = lo.min(u - du);
                hi = hi.max(u + du);
            }
        }
        let azimuth =
            (angular && hi >= lo && hi - lo < PI).then(|| (f64::midpoint(lo, hi), (hi - lo) * 0.5));
        for other in &sectors {
            if (upper && other.lower) || (lower && other.upper) {
                continue;
            }
            let (Some((u, du)), Some((v, dv))) = (azimuth, other.azimuth) else {
                return Ok(false);
            };
            if (unwrap_angle(u, v) - u).abs() <= du + dv {
                return Ok(false);
            }
        }
        sectors.push(Sector {
            upper,
            lower,
            azimuth,
        });
    }
    Ok(true)
}

/// Bring nonwrapping torus pockets into an already resolved one-period chart.
///
/// Each wire was unwrapped independently. Its tube-angle branch can therefore
/// be a period away from the outer wire's, even though it removes material
/// inside that wire. Keep every periodic image intersecting the resolved
/// window; `UvTrim` clips its crossings to the window and subtracts the union.
/// A pocket crossing the window's seam needs two images, each clipped once.
///
/// This does not resolve wider windows or wrapping holes. Those retain their
/// existing path, as do all other carriers. No new boundary samples are taken;
/// the existing point budget also bounds the copied images.
fn align_torus_pockets(
    uv: &mut FaceUv,
    bounds: UvBounds,
    original_holes: usize,
) -> Result<bool, CheckError> {
    use std::f64::consts::{PI, TAU};

    let single_period = |(lo, hi): (f64, f64)| {
        // Only account for roundoff in an unwrapped full turn, whose computed
        // endpoints can differ by a few ulps more than TAU. This is not a
        // geometric tolerance or permission to integrate a wider chart.
        let roundoff = 8.0 * f64::EPSILON * lo.abs().max(hi.abs()).max(TAU);
        lo.is_finite() && hi.is_finite() && hi > lo && hi - lo <= TAU + roundoff
    };
    // build_face_uv can omit a wrapping/degenerate wire. A mixed face with
    // any such original hole stays outside this bounded pocket-only family.
    if uv.pockets.len() != original_holes
        || !uv.u_periodic
        || uv.pockets.is_empty()
        || !uv.bands.is_empty()
        || !uv.hole_vs.is_empty()
        || !single_period(bounds.0)
        || !single_period(bounds.1)
    {
        return Ok(false);
    }

    // Qualify the entire face before expansion can exhaust the budget. An
    // unsupported hole must retain the old path regardless of wire order.
    let mut ranges = Vec::with_capacity(uv.pockets.len());
    for pocket in &uv.pockets {
        if pocket.points.len() < 3
            || !pocket
                .points
                .iter()
                .all(|p| p.x().is_finite() && p.y().is_finite())
        {
            return Ok(false);
        }
        let (mut u_lo, mut u_hi, mut v_lo, mut v_hi) = (
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        );
        let mut v_winding = 0.0;
        for (i, p) in pocket.points.iter().enumerate() {
            u_lo = u_lo.min(p.x());
            u_hi = u_hi.max(p.x());
            v_lo = v_lo.min(p.y());
            v_hi = v_hi.max(p.y());
            let d = pocket.points[(i + 1) % pocket.points.len()].y() - p.y();
            v_winding += d - TAU * ((d + PI) / TAU).floor();
        }
        if u_hi - u_lo >= TAU
            || v_hi - v_lo >= TAU
            || pocket.u_winding().abs() >= WRAP_EPS
            || v_winding.abs() >= WRAP_EPS
        {
            return Ok(false);
        }

        ranges.push(((u_lo, u_hi), (v_lo, v_hi)));
    }

    let mut images = Vec::new();
    let mut point_count = uv.boundary.points.len();
    for (pocket, ((u_lo, u_hi), (v_lo, v_hi))) in uv.pockets.iter().zip(ranges) {
        // Keep the u branch near the integration window too. Then the
        // existing u_breaks offsets (0, +/-TAU) cover every translated vertex,
        // including when both windows straddle different canonical seams.
        let u_shift = ((f64::midpoint(bounds.0.0, bounds.0.1) - f64::midpoint(u_lo, u_hi)) / TAU)
            .round()
            * TAU;
        let shift = ((f64::midpoint(bounds.1.0, bounds.1.1) - f64::midpoint(v_lo, v_hi)) / TAU)
            .round()
            * TAU;
        // Two intervals each no wider than a period can intersect in at most
        // two periodic images. The nearest image and its neighbors cover all
        // possibilities, including a hole straddling either end of the window.
        for offset in [shift - TAU, shift, shift + TAU] {
            if v_hi + offset <= bounds.1.0 || v_lo + offset >= bounds.1.1 {
                continue;
            }
            let image = torus_pocket_image(pocket, (u_shift, offset), bounds.1)?;
            point_count = point_count.saturating_add(image.points.len());
            if point_count > MAX_TRIM_POINTS {
                return Err(trim_budget_error());
            }
            images.push(image);
        }
    }
    // Assign only after every pocket qualified and every image fit the budget.
    uv.pockets = images;
    Ok(true)
}

/// `uv`'s pockets each moved by whole periods of `u` to the image centred
/// nearest `window`, one period wide; `None` when none moves.
///
/// A pocket reads `u` through its own period window ([`UvLoop::wrap_u`]),
/// so the move keeps what it removes; what it changes is where its vertices
/// break the quadrature. [`UvTrim::u_breaks`] takes a vertex and its images
/// a period either side, which reach the whole window only from a pocket
/// centred within half a period of it. Each loop is unwrapped from its own
/// first sample: a polar cap's window starts at its rim's least `u`, and a
/// hole closed at the pole can sit two periods from it, leaving a cell
/// across the hole's boundary unbroken (7.6e-4 of a cap off, by where the
/// hole's wire starts).
fn pockets_near_window(uv: &FaceUv, (lo, hi): (f64, f64)) -> Option<Vec<UvLoop>> {
    use std::f64::consts::TAU;
    if !uv.u_periodic {
        return None;
    }
    let centre = f64::midpoint(lo, hi);
    let shifts: Vec<f64> = uv
        .pockets
        .iter()
        .map(|pocket| {
            let (u_lo, u_hi) = pocket
                .points
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| {
                    (a.min(p.x()), b.max(p.x()))
                });
            let turns = ((centre - f64::midpoint(u_lo, u_hi)) / TAU).round();
            if turns.is_finite() { turns * TAU } else { 0.0 }
        })
        .collect();
    if shifts.iter().all(|&shift| shift == 0.0) {
        return None;
    }
    Some(
        uv.pockets
            .iter()
            .zip(shifts)
            .map(|(pocket, shift)| {
                if shift == 0.0 {
                    return pocket.clone();
                }
                UvLoop {
                    points: pocket
                        .points
                        .iter()
                        .map(|p| Point2::new(p.x() + shift, p.y()))
                        .collect(),
                    u_center: pocket.u_center + shift,
                    corners: pocket.corners.clone(),
                    lifted: true,
                }
            })
            .collect(),
    )
}

/// Clip a translated pocket to the tube window with exact polygon/half-plane
/// intersections. These intersections become u breaks, so clipping changes
/// slope only at quadrature cell boundaries. Outside vertices are discarded,
/// keeping seam images within the same point ceiling rather than retaining
/// two full copies of a split pocket. Concave pieces may join along the window
/// boundary; those zero-area bridges do not change interior winding.
fn torus_pocket_image(
    pocket: &UvLoop,
    offset: (f64, f64),
    v_range: (f64, f64),
) -> Result<UvLoop, CheckError> {
    // Each point keeps the sampler's corner mark, so the image reads its
    // curve between corners as the same loop reads it as an outline; a cut
    // where the window clips it is a corner. A loop without provenance stays
    // without it.
    let mut points: Vec<_> = pocket
        .points
        .iter()
        .enumerate()
        .map(|(i, p)| {
            (
                Point2::new(
                    if offset.0 == 0.0 {
                        p.x()
                    } else {
                        p.x() + offset.0
                    },
                    if offset.1 == 0.0 {
                        p.y()
                    } else {
                        p.y() + offset.1
                    },
                ),
                pocket.corners.get(i).is_none_or(|corner| *corner),
            )
        })
        .collect();
    for (limit, keep_above) in [(v_range.0, true), (v_range.1, false)] {
        let Some(&last) = points.last() else { break };
        let mut clipped = Vec::new();
        let mut push = |point| {
            if clipped.len() == MAX_TRIM_POINTS {
                return Err(trim_budget_error());
            }
            clipped.push(point);
            Ok(())
        };
        let inside = |p: Point2| {
            if keep_above {
                p.y() >= limit
            } else {
                p.y() <= limit
            }
        };
        let (mut a, _) = last;
        for &(b, corner) in &points {
            if inside(a) != inside(b) {
                let t = (limit - a.y()) / (b.y() - a.y());
                push((Point2::new((b.x() - a.x()).fma(t, a.x()), limit), true))?;
            }
            if inside(b) {
                push((b, corner))?;
            }
            a = b;
        }
        points = clipped;
    }
    let (points, corners): (Vec<_>, Vec<_>) = points.into_iter().unzip();
    Ok(UvLoop {
        points,
        u_center: pocket.u_center + offset.0,
        corners: if pocket.corners.is_empty() {
            Vec::new()
        } else {
            corners
        },
        lifted: pocket.lifted || offset.0 != 0.0 || offset.1 != 0.0,
    })
}

/// Project a face's wires into the surface's UV domain.
///
/// `u_periodic` and `v_periodic` say which axes close on themselves, and so
/// which need unwrapping to keep a seam-straddling wire contiguous. They must
/// match what the caller passed [`face_uv_bounds`], or the mask and the range
/// end up a period apart and the face trims to nothing.
///
/// Only a torus sets `v_periodic`, and the NURBS arm deliberately does not,
/// even when `is_periodic_v`: [`unwrap_angle`] hardcodes a `2pi` period, which
/// the analytic surfaces satisfy by construction but a NURBS `domain_v` need
/// not. Widening that wants a repro on a periodic-v NURBS face first.
///
/// `v_unbounded` is a different question about the same axis: it says the
/// surface's `v` runs to infinity in both directions (a
/// cylinder or a cone). That is what makes the band test well posed: with no
/// far end to the wall, a sample that no band lies above is material, so
/// counting bands above it decides the sample. A sphere's `v` ends at a pole
/// and a torus's wraps. A winding sphere hole is closed at the pole and
/// treated as a pocket; a winding torus hole is left to the caller.
///
/// `outline` is the outer wire's projected samples when [`face_uv_bounds`]
/// already took them with this same `project`; the boundary is built from
/// those rather than by sampling and projecting the wire again.
fn build_face_uv<F>(
    topo: &Topology,
    face_id: FaceId,
    project: F,
    outline: Option<Outline>,
    u_periodic: bool,
    v_periodic: bool,
    v_unbounded: bool,
) -> Result<FaceUv, CheckError>
where
    F: Fn(Point3) -> (f64, f64),
{
    build_face_uv_with_holes(
        topo,
        face_id,
        &project,
        outline,
        u_periodic,
        v_periodic,
        if v_unbounded {
            WrappingHoles::Bands
        } else {
            WrappingHoles::Ignore
        },
        None,
        None,
    )
    .map(|(uv, _)| uv)
}

enum WrappingHoles {
    Bands,
    GuardedBands,
    Polar,
    Ignore,
}

#[allow(clippy::too_many_arguments)]
fn build_face_uv_with_holes(
    topo: &Topology,
    face_id: FaceId,
    project: &dyn Fn(Point3) -> (f64, f64),
    outline: Option<Outline>,
    u_periodic: bool,
    v_periodic: bool,
    wrapping_holes: WrappingHoles,
    prepared_holes: Option<&[crate::util::JunctionPolygon]>,
    loops: Option<&[(remus_topology::wire::WireId, usize)]>,
) -> Result<(FaceUv, bool), CheckError> {
    let to_loop = |pts: &[Point3]| {
        UvLoop::new(
            pts.iter()
                .map(|&p| {
                    let (u, v) = project(p);
                    Point2::new(u, v)
                })
                .collect(),
            u_periodic,
            v_periodic,
        )
    };

    let face = topo.face(face_id)?;
    let boundary = match outline {
        Some(outline) if outline.points.len() < 3 => UvLoop::default(),
        Some(outline) => {
            let mut boundary = UvLoop::new(
                outline
                    .points
                    .into_iter()
                    .map(|(u, v)| Point2::new(u, v))
                    .collect(),
                u_periodic,
                v_periodic,
            );
            boundary.mark_junctions(&outline.junctions);
            boundary
        }
        None => {
            let (outer, junctions) = crate::util::wire_polygon_curve_sampled_with_junctions(
                topo,
                face.outer_wire(),
                TRIM_SAMPLES,
                TRIM_SAMPLES,
                &[],
            )?;
            if outer.len() < 3 {
                UvLoop::default()
            } else {
                let mut boundary = to_loop(&outer);
                boundary.mark_junctions(&junctions);
                boundary
            }
        }
    };

    let mut pockets = Vec::new();
    let mut bands = Vec::new();
    let mut hole_vs = Vec::new();
    let mut band_windings = Vec::new();
    let mut pocket_wires = Vec::new();
    let mut align_polar_pockets = false;
    let flat_outer = if matches!(wrapping_holes, WrappingHoles::Polar) {
        let winding = boundary.u_winding();
        let (lo, hi) = boundary.v_extent();
        (winding.abs() >= std::f64::consts::TAU - WRAP_EPS && hi - lo <= 1e-9)
            .then_some((lo, winding))
    } else {
        None
    };
    // Prepared holes carry their sampler's junctions, as sampled ones do.
    let hole_polygons = if let Some(holes) = prepared_holes {
        face.inner_wires()
            .iter()
            .copied()
            .zip(holes.iter().cloned())
            .collect()
    } else {
        crate::util::face_hole_polygons_curve_sampled_with_junctions(
            topo,
            face_id,
            &|wire| trim_loop_samples(loops, wire),
            TRIM_SAMPLES,
        )?
    };
    for (wire, (hole, junctions)) in hole_polygons {
        let mut loop_ = to_loop(&hole);
        loop_.mark_junctions(&junctions);
        let winding = if u_periodic { loop_.u_winding() } else { 0.0 };
        if winding.abs() >= std::f64::consts::TAU - WRAP_EPS {
            match wrapping_holes {
                WrappingHoles::Bands | WrappingHoles::GuardedBands => {
                    if matches!(wrapping_holes, WrappingHoles::GuardedBands) {
                        band_windings.push((wire, winding));
                    }
                    bands.push(loop_.oriented_along_u());
                }
                WrappingHoles::Polar => {
                    let (lo, hi) = loop_.v_extent();
                    // Preserve the latitude rectangle when both boundaries
                    // are flat. Every other winding hole is a pole pocket.
                    if let Some((outer_v, outer_winding)) = flat_outer
                        && hi - lo <= 1e-9
                        && let Some(v) = full_revolution_vertex_v(topo, wire, &project)
                        && (v - outer_v) * outer_winding > 0.0
                        && (v - outer_v).abs() > 1e-9
                    {
                        hole_vs.push(v);
                    } else {
                        loop_.close_to_pole(winding, true)?;
                        pockets.push(loop_);
                        // Its seam is its own, and it must cover the
                        // whole turn of the integration window.
                        align_polar_pockets = true;
                    }
                }
                WrappingHoles::Ignore => {}
            }
        } else if loop_.area() > DEGENERATE_UV_AREA {
            if matches!(wrapping_holes, WrappingHoles::GuardedBands) {
                pocket_wires.push(wire);
            }
            pockets.push(loop_);
        } else if matches!(wrapping_holes, WrappingHoles::GuardedBands)
            && !cylinder_green::retraced_ruling(topo, face, wire)?
        {
            return Err(CheckError::IntegrationFailed(
                "cannot qualify collapsed cylinder pocket".into(),
            ));
        }
    }
    // A face is its outer wire minus its holes; keeping the face's own wires
    // is the only thing that keeps the two in step.
    debug_assert!(face.inner_wires().len() >= pockets.len() + bands.len());
    let outer_edges = topo.wire(face.outer_wire())?.edges();
    let seamless_outer = outer_edges.iter().enumerate().all(|(i, oriented)| {
        outer_edges[i + 1..]
            .iter()
            .all(|other| other.edge() != oriented.edge())
    });

    let mut uv = FaceUv {
        boundary,
        pockets,
        bands,
        u_periodic,
        hole_vs,
        seamless_outer,
    };
    if matches!(wrapping_holes, WrappingHoles::GuardedBands)
        && !cylinder_green::valid_pockets(topo, face, &uv, &band_windings, &pocket_wires)
    {
        // No qualified replacement for the original grid.
        return Err(trim_budget_error());
    }
    smooth_trim::mark_turns(&mut uv);
    Ok((uv, align_polar_pockets))
}

/// Where a quadrature abscissa must lie to belong to the face.
struct UvTrim<'a> {
    /// Boundary the abscissa must be inside. `None` when the projected
    /// boundary cannot trim — it wraps the full period, or collapses onto a
    /// seam or a pole — and the integration domain is the face.
    outer: Option<&'a UvLoop>,
    /// Holes enclosing a patch: the abscissa is out when inside one.
    pockets: &'a [UvLoop],
    /// Loops wrapping the periodic axis, counted by `band_rule`: holes, out
    /// when an odd number of them lie above the abscissa, unless they are the
    /// face's whole boundary.
    bands: &'a [UvLoop],
    /// How `bands` decide membership.
    band_rule: BandRule,
    /// Whether `u` is periodic on this surface.
    u_periodic: bool,
    /// Segment indexes for the loops above, built once per trim (O06), or
    /// shared with an earlier trim of the same loops (`prepared_trims`).
    index: prepared_trims::Shared<TrimIndex>,
    /// For an untrimmed knot-aligned domain: the fewest `u` cells it is cut
    /// into, 0 for no floor (see [`Self::with_min_u_cells`]).
    min_u_cells: usize,
    /// The limits the error-controlled rule reads, certified on first use
    /// (see `smooth_trim`), shared as `index` is.
    curves: prepared_trims::Shared<std::cell::OnceCell<smooth_trim::TrimCurves>>,
}

/// [`IntervalIndex`]es for one loop: crossing segments by `u` and winding
/// edges by `v`. `None` falls back to scanning the loop.
#[derive(Debug, Default)]
struct LoopIndex {
    crossing_u: Option<IntervalIndex>,
    winding_v: Option<IntervalIndex>,
}

impl LoopIndex {
    /// A patch loop: crossed with a closing chord, tested by winding.
    fn patch(loop_: &UvLoop) -> Self {
        Self {
            crossing_u: loop_.segment_u_index(false),
            winding_v: loop_.edge_v_index(),
        }
    }

    /// A period-wrapping band: crossed with the step one turn on, counted.
    fn band(loop_: &UvLoop) -> Self {
        Self {
            crossing_u: loop_.segment_u_index(true),
            winding_v: None,
        }
    }
}

/// Per-loop indexes of a [`UvTrim`], index-aligned with its loops.
#[derive(Debug, Default)]
struct TrimIndex {
    outer: LoopIndex,
    pockets: Vec<LoopIndex>,
    bands: Vec<LoopIndex>,
}

impl<'a> UvTrim<'a> {
    /// Assemble a trim and index its loops.
    fn new(
        outer: Option<&'a UvLoop>,
        pockets: &'a [UvLoop],
        bands: &'a [UvLoop],
        u_periodic: bool,
    ) -> Self {
        let (index, curves) =
            prepared_trims::prepare(outer, pockets, bands, u_periodic, || TrimIndex {
                outer: outer.map(LoopIndex::patch).unwrap_or_default(),
                pockets: pockets.iter().map(LoopIndex::patch).collect(),
                bands: bands.iter().map(LoopIndex::band).collect(),
            });
        Self {
            outer,
            pockets,
            bands,
            band_rule: BandRule::Holes,
            u_periodic,
            index,
            min_u_cells: 0,
            curves,
        }
    }

    /// A trim whose `bands` are the face's whole boundary (see
    /// [`BandRule::Boundary`]); `pockets` are its holes.
    fn wrapping_boundary(pockets: &'a [UvLoop], bands: &'a [UvLoop]) -> Self {
        let mut trim = Self::new(None, pockets, bands, true);
        trim.band_rule = BandRule::Boundary;
        trim
    }

    /// This trim with the knot-aligned fixed rule cutting `u` into at least
    /// `cells` cells when nothing splits the domain: an iso-bounded NURBS
    /// face integrated as its rectangle keeps the `u` resolution its outline
    /// gave the trimmed rule. Other rules ignore it.
    const fn with_min_u_cells(mut self, cells: usize) -> Self {
        self.min_u_cells = cells;
        self
    }

    /// Points of every loop: each one starts at most one segment a
    /// vertical line can cut.
    fn point_count(&self) -> usize {
        self.outer
            .into_iter()
            .chain(self.pockets)
            .chain(self.bands)
            .fold(0usize, |n, l| n.saturating_add(l.points.len()))
    }

    /// Keep the whole domain but remove `uv`'s holes.
    fn holes_of(uv: &'a FaceUv) -> Self {
        Self::new(None, &uv.pockets, &uv.bands, uv.u_periodic)
    }

    /// Keep the whole domain and remove only the holes that enclose a patch.
    ///
    /// For a wall whose outer wire sits at ONE `v`, the wrapping holes are what
    /// cap it: they have already set the `v` range being integrated over (see
    /// [`full_revolution_hole_vs`]), and counting them again as bands would
    /// reject the very strip they bound.
    fn pockets_of(uv: &'a FaceUv) -> Self {
        Self::new(None, &uv.pockets, &[], uv.u_periodic)
    }

    /// Trim to `uv`'s boundary and remove its holes.
    fn boundary_of(uv: &'a FaceUv) -> Self {
        Self::new(Some(&uv.boundary), &uv.pockets, &uv.bands, uv.u_periodic)
    }

    fn accepts(&self, u: f64, v: f64) -> bool {
        if let Some(outer) = self.outer
            && !outer.encloses_with(self.index.outer.winding_v.as_ref(), u, v, self.u_periodic)
        {
            return false;
        }
        if self
            .pockets
            .iter()
            .zip(&self.index.pockets)
            .any(|(hole, index)| {
                hole.encloses_with(index.winding_v.as_ref(), u, v, self.u_periodic)
            })
        {
            return false;
        }
        let strands: usize = self
            .bands
            .iter()
            .zip(&self.index.bands)
            .map(|(band, index)| band.strands_above(index.crossing_u.as_ref(), u, v))
            .sum();
        strands.is_multiple_of(2) == (self.band_rule == BandRule::Holes)
    }

    /// Whether any loop cuts the domain, so the quadrature must be split on
    /// its crossings rather than merely reject abscissae.
    const fn splits_domain(&self) -> bool {
        self.outer.is_some() || !self.pockets.is_empty() || !self.bands.is_empty()
    }

    /// The `u` values at which the accepted v-spans stop varying smoothly.
    ///
    /// A loop's UV outline is a polyline, so the `v` it cuts at moves affinely
    /// with `u` between two of its vertices but kinks at them, and a span
    /// appears or vanishes where a loop's `u` extremum passes. Splitting the
    /// v-quadrature is not enough on its own — the u-integrand still has those
    /// kinks — so every loop vertex becomes a quadrature interval boundary too,
    /// which makes the subtraction exact for the polyline the loop is.
    ///
    /// Returned sorted, spanning `u_range` inclusive.
    fn u_breaks(&self, u_range: (f64, f64)) -> Vec<f64> {
        self.u_breaks_within(u_range, 1)
    }

    /// [`Self::u_breaks`] for a face of `surface`.
    ///
    /// Each loop is unwrapped from its own first sample and the domain from
    /// the outer wire's, so on a chart that closes after a whole turn they may
    /// lie up to three turns apart: a hole centred on `u = 0` that runs through
    /// the seam of a wall charted from `3π/2` has one side in the wall only two
    /// turns on. A spline's chart may close after any length, and its loops
    /// are looked for one turn either way.
    fn u_breaks_on<S: ParametricSurface + ?Sized>(
        &self,
        surface: &S,
        u_range: (f64, f64),
    ) -> Vec<f64> {
        self.u_breaks_within(u_range, if surface.as_nurbs().is_some() { 1 } else { 4 })
    }

    fn u_breaks_within(&self, u_range: (f64, f64), turns: i32) -> Vec<f64> {
        let tau = std::f64::consts::TAU;
        let (lo, hi) = (u_range.0, u_range.1);
        let turns = if self.u_periodic { turns } else { 0 };
        let mut breaks = vec![lo, hi];
        let loops = self.outer.into_iter().chain(self.pockets).chain(self.bands);
        for l in loops {
            for p in &l.points {
                // A loop unwrapped about its own window may sit whole periods
                // away from the domain's; keep every image that lands inside.
                for k in -turns..=turns {
                    let u = p.x() + f64::from(k) * tau;
                    if u > lo && u < hi {
                        breaks.push(u);
                    }
                }
            }
        }
        // hot: n up to 513, ~526k n*log2(n) work in one criterion --test + native perf pass.
        #[allow(clippy::disallowed_methods)]
        breaks.sort_by(f64::total_cmp);
        breaks
    }

    /// The `u` values strictly inside `u_range` at which a loop segment
    /// crosses one of `v_knots` (sorted), or `None` once there are more than
    /// `limit` of them.
    ///
    /// Within one `u` interval the v-cuts move affinely with `u`, so the
    /// v-integrand's piecewise structure only changes where a cut passes a
    /// `v` knot. That abscissa is a kink in the `u` integrand which no
    /// splitting of the `v` spans can remove, so it has to be a `u` break.
    ///
    /// The count is segments times the knots each one passes, so a trim
    /// that zigzags across a carrier of many `v` spans could ask for far
    /// more than any integration budget; `limit` stops it before it
    /// allocates them.
    fn knot_crossing_breaks(
        &self,
        u_range: (f64, f64),
        v_knots: &[f64],
        limit: usize,
    ) -> Option<Vec<f64>> {
        let tau = std::f64::consts::TAU;
        let (lo, hi) = (u_range.0, u_range.1);
        let shifts: &[f64] = if self.u_periodic {
            &[0.0, tau, -tau]
        } else {
            &[0.0]
        };
        let mut breaks = Vec::new();
        let loops = self
            .outer
            .into_iter()
            .chain(self.pockets)
            .map(|l| (l, false))
            .chain(self.bands.iter().map(|l| (l, true)));
        for (l, wraps) in loops {
            if l.points.len() < 2 {
                continue;
            }
            for i in 0..l.points.len() {
                let (a, b) = l.crossing_segment(i, wraps);
                let (v_lo, v_hi) = (a.y().min(b.y()), a.y().max(b.y()));
                // Knots strictly between the segment's ends: one at an end is
                // at a loop vertex, which `u_breaks` already holds.
                let first = v_knots.partition_point(|&k| k <= v_lo);
                let last = v_knots.partition_point(|&k| k < v_hi);
                for &k in v_knots.get(first..last).unwrap_or(&[]) {
                    let t = (k - a.y()) / (b.y() - a.y());
                    let u = (b.x() - a.x()).fma(t, a.x());
                    for &shift in shifts {
                        if u + shift > lo && u + shift < hi {
                            if breaks.len() == limit {
                                return None;
                            }
                            breaks.push(u + shift);
                        }
                    }
                }
            }
        }
        Some(breaks)
    }

    /// The sub-intervals of `v_range` that belong to the face at abscissa `u`.
    ///
    /// Every loop is cut by the vertical line at `u`; between two consecutive
    /// cuts no loop crosses, so [`Self::accepts`] cannot change there and the
    /// integrand is smooth across the whole interval. Splitting the
    /// v-quadrature on those cuts is what makes a hole subtract to the accuracy
    /// of its own boundary chording, rather than to however many abscissae
    /// happen to land inside it — masking alone left a 1 mm² hole in a 300 mm²
    /// wall 8 % wrong at the default order.
    fn v_spans(&self, u: f64, v_range: (f64, f64)) -> Vec<(f64, f64)> {
        let mut spans = Vec::new();
        self.v_spans_into(u, v_range, &mut Vec::new(), &mut spans);
        spans
    }

    /// [`Self::v_spans`] into `spans`, with `cuts` as scratch. Both are
    /// cleared first, so one pair serves every abscissa of a face.
    fn v_spans_into(
        &self,
        u: f64,
        v_range: (f64, f64),
        cuts: &mut Vec<f64>,
        spans: &mut Vec<(f64, f64)>,
    ) {
        let (v0, v1) = if v_range.0 <= v_range.1 {
            v_range
        } else {
            (v_range.1, v_range.0)
        };

        cuts.clear();
        cuts.extend([v0, v1]);
        if let Some(outer) = self.outer {
            outer.for_each_v_crossing_with(
                self.index.outer.crossing_u.as_ref(),
                u,
                self.u_periodic,
                false,
                |vc| cuts.push(vc),
            );
        }
        for (hole, index) in self.pockets.iter().zip(&self.index.pockets) {
            hole.for_each_v_crossing_with(
                index.crossing_u.as_ref(),
                u,
                self.u_periodic,
                false,
                |vc| cuts.push(vc),
            );
        }
        for (band, index) in self.bands.iter().zip(&self.index.bands) {
            band.for_each_v_crossing_with(
                index.crossing_u.as_ref(),
                u,
                self.u_periodic,
                true,
                |vc| cuts.push(vc),
            );
        }
        cuts.retain(|c| c.is_finite() && *c >= v0 && *c <= v1);
        // hot: 289,218+ calls (native_mass_properties) in one criterion --test + native perf pass.
        #[allow(clippy::disallowed_methods)]
        cuts.sort_by(f64::total_cmp);

        // Cuts closer together than this carry no width worth integrating, and
        // splitting on them would only manufacture empty spans.
        let eps = (v1 - v0).abs() * 1e-12;
        spans.clear();
        for w in cuts.windows(2) {
            let (a, b) = (w[0], w[1]);
            if b - a <= eps || !self.accepts(u, f64::midpoint(a, b)) {
                continue;
            }
            match spans.last_mut() {
                Some(last) if (a - last.1).abs() <= eps => last.1 = b,
                _ => spans.push((a, b)),
            }
        }
    }
}

/// The v-positions of a cone face's full-revolution inner wires. A ring of
/// constant v bounds the face short of the apex. Each entry is the mean
/// projected v of one such ring.
fn full_revolution_hole_vs<S: ParametricSurface>(
    topo: &Topology,
    face_id: FaceId,
    surface: &S,
) -> Vec<f64> {
    let Ok(face) = topo.face(face_id) else {
        return Vec::new();
    };
    let project = |point| surface.project_point(point);
    face.inner_wires()
        .iter()
        .filter_map(|&wire| {
            let v = full_revolution_vertex_v(topo, wire, &project)?;
            // A ring on one closed edge has one vertex, and several vertices
            // can lie at the same height even when their arcs do not.
            let curve = crate::util::wire_polygon_curve_sampled(topo, wire, 16, 4).ok()?;
            let (lo, hi) =
                curve
                    .iter()
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &point| {
                        let (_, v) = project(point);
                        (lo.min(v), hi.max(v))
                    });
            (hi - lo <= 1e-6).then_some(v)
        })
        .collect()
}

/// The historical latitude reading, used only after the curve's own
/// projection has qualified it as flat.
fn full_revolution_vertex_v(
    topo: &Topology,
    wire: remus_topology::wire::WireId,
    project: &impl Fn(Point3) -> (f64, f64),
) -> Option<f64> {
    use std::f64::consts::{PI, TAU};

    let wire = topo.wire(wire).ok()?;
    let mut us = Vec::new();
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for oriented in wire.edges() {
        let Ok(edge) = topo.edge(oriented.edge()) else {
            continue;
        };
        let Ok(vertex) = topo.vertex(oriented.oriented_start(edge)) else {
            continue;
        };
        let (u, v) = project(vertex.point());
        us.push(u);
        lo = lo.min(v);
        hi = hi.max(v);
    }
    if us.is_empty() || hi - lo > 1e-6 {
        return None;
    }
    let mut winding = 0.0;
    for i in 0..us.len() {
        let d = us[(i + 1) % us.len()] - us[i];
        winding += d - TAU * ((d + PI) / TAU).floor();
    }
    let single_circle = wire.edges().len() == 1
        && wire.edges().first().is_some_and(|oriented| {
            topo.edge(oriented.edge())
                .is_ok_and(|edge| matches!(edge.curve(), EdgeCurve::Circle(_)))
        });
    (winding.abs() >= TAU - 1e-3 || single_circle).then_some(0.5 * (lo + hi))
}

/// Compute UV bounds for a parametric face by projecting boundary vertices
/// onto the surface and taking the min/max of the resulting parameters.
/// The projection is caller-supplied so NURBS faces can share one seed grid
/// across every trim projection (see the `Nurbs` arm of [`integrate_face`]);
/// analytic callers pass their surface's own `project_point` unchanged.
///
/// For surfaces with periodic u or v coordinates (cylinders, cones, spheres,
/// tori), sequentially unwraps the angular coordinates so that faces straddling
/// the 0/2pi seam produce correct ranges.
///
/// When all projected vertices coincide (e.g. a full-revolution face),
/// `full_domain` is returned instead.
///
/// Only the outer wire bounds the domain — a hole lies inside it by
/// definition, so it can never widen it. The holes are removed from the
/// integration itself, by [`UvTrim`].
///
/// `full_domain` must be finite on both axes. A cylinder's and a cone's
/// analytic domain is not, so those pass their face's own boundary extent
/// (see [`face_boundary_v_extent`]) rather than `±∞`.
///
/// When the outer wire was sampled, its projected samples come back too,
/// exactly as projected (before any unwrapping), for [`build_face_uv`] to
/// outline the boundary from instead of sampling and projecting it again.
fn face_uv_bounds(
    topo: &Topology,
    face_id: FaceId,
    project: &dyn Fn(Point3) -> (f64, f64),
    periodic_u: bool,
    periodic_v: bool,
    full_domain: UvBounds,
) -> Result<BoundsAndOutline, CheckError> {
    face_uv_bounds_with_outline(
        topo,
        face_id,
        project,
        periodic_u,
        periodic_v,
        full_domain,
        None,
        None,
    )
}

#[allow(clippy::too_many_arguments)]
fn face_uv_bounds_with_outline(
    topo: &Topology,
    face_id: FaceId,
    project: &dyn Fn(Point3) -> (f64, f64),
    periodic_u: bool,
    periodic_v: bool,
    full_domain: UvBounds,
    prepared_outline: Option<(&[Point3], &[usize])>,
    loops: Option<&[(remus_topology::wire::WireId, usize)]>,
) -> Result<BoundsAndOutline, CheckError> {
    let face = topo.face(face_id)?;
    let outer_has_edge = |curved: fn(&EdgeCurve) -> bool| -> Result<bool, CheckError> {
        Ok(topo
            .wire(face.outer_wire())?
            .edges()
            .iter()
            .any(|oe| topo.edge(oe.edge()).is_ok_and(|e| curved(e.curve()))))
    };
    // A periodic face with curved edges needs intermediate samples even when
    // the edges are analytic circles: two semicircles have endpoints exactly
    // pi apart, where shortest-step unwrapping is ambiguous. Using those
    // vertices alone can widen one revolution into a 3pi integration range.
    let (mut uvs, outline) = if matches!(
        face.surface(),
        FaceSurface::Sphere(_) | FaceSurface::Cone(_)
    ) || (matches!(
        face.surface(),
        FaceSurface::Cylinder(_) | FaceSurface::Torus(_)
    ) && outer_has_edge(|c| !matches!(c, EdgeCurve::Line))?)
        // A NURBS face bounded by an arc bulges past the arc's ends the same
        // way: the disc a peg cuts from a converted bar's top reaches 0.76
        // beyond the chord vertex that bounds it, and a vertex-only window
        // dropped that whole circular segment (2.09 of 25.18).
        || (matches!(face.surface(), FaceSurface::Nurbs(_))
            && outer_has_edge(|c| !matches!(c, EdgeCurve::Line))?)
    {
        // A quadric section can bulge far beyond its edge endpoints.
        // When a fitted cylinder section bounds the entire patch, 128
        // chords can miss enough area to reject a converged Green reading.
        // A pocket must not coarsen the rim unless the extra points
        // would exceed the budget for the whole face. In that case
        // preserve the original grid and its usual acceptance check.
        const { assert!(crate::util::CYLINDER_LOOP_LIMIT <= MAX_TRIM_POINTS) }
        // A torus face's loops take the samples its integration level gives
        // them (see [`torus_trim_samples`]), which already fit the budget.
        // A prepared outline has already been charged to its face.
        let (points, junctions) = if let Some((points, junctions)) = prepared_outline {
            (points.to_vec(), junctions.to_vec())
        } else {
            let mut closed_samples = match loops {
                Some(loops) => trim_loop_samples(Some(loops), face.outer_wire()),
                None => {
                    crate::util::cylinder_loop_samples(topo, face, face.outer_wire(), TRIM_SAMPLES)?
                }
            };
            if closed_samples > TRIM_SAMPLES
                && !face.inner_wires().is_empty()
                && closed_samples - TRIM_SAMPLES > check_trim_point_budget(topo, face)?
            {
                closed_samples = TRIM_SAMPLES;
            }
            crate::util::wire_polygon_curve_sampled_with_junctions(
                topo,
                face.outer_wire(),
                closed_samples,
                TRIM_SAMPLES,
                &[],
            )?
        };
        let projected: Vec<(f64, f64)> = points.into_iter().map(project).collect();
        (
            projected.clone(),
            Some(Outline {
                points: projected,
                junctions,
                sides: Vec::new(),
                samples: Vec::new(),
            }),
        )
    } else {
        let wire = topo.wire(face.outer_wire())?;
        let mut uvs = Vec::new();
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge())?;
            let point = topo.vertex(oe.oriented_start(edge))?.point();
            uvs.push(project(point));
        }
        (uvs, None)
    };

    if uvs.is_empty() {
        return Err(CheckError::IntegrationFailed(
            "face wire has no edges".into(),
        ));
    }

    // Unwrap periodic coordinates sequentially so seam-straddling faces
    // produce a contiguous range instead of the full [0, 2pi).
    if periodic_u || periodic_v {
        for i in 1..uvs.len() {
            if periodic_u {
                uvs[i].0 = unwrap_angle(uvs[i - 1].0, uvs[i].0);
            }
            if periodic_v {
                uvs[i].1 = unwrap_angle(uvs[i - 1].1, uvs[i].1);
            }
        }
    }

    // Check for coincident vertices (all project to same point) — use full domain.
    let coincident = uvs.len() < 3 || {
        let ref_uv = uvs[0];
        uvs.iter()
            .all(|uv| (uv.0 - ref_uv.0).abs() < 1e-6 && (uv.1 - ref_uv.1).abs() < 1e-6)
    };
    if coincident {
        return Ok((full_domain, outline));
    }

    let u_min = uvs.iter().map(|uv| uv.0).fold(f64::INFINITY, f64::min);
    let mut u_max = uvs.iter().map(|uv| uv.0).fold(f64::NEG_INFINITY, f64::max);
    let v_min = uvs.iter().map(|uv| uv.1).fold(f64::INFINITY, f64::min);
    let mut v_max = uvs.iter().map(|uv| uv.1).fold(f64::NEG_INFINITY, f64::max);

    // All boundary vertices on the seam of a periodic axis (e.g. a
    // full-revolution lateral face whose circles start/end at the seam)
    // collapse that axis's range to zero — the face actually spans the
    // full period.
    if periodic_u && u_max - u_min < 1e-9 {
        u_max = u_min + (full_domain.0.1 - full_domain.0.0);
    }
    if periodic_v && v_max - v_min < 1e-9 {
        v_max = v_min + (full_domain.1.1 - full_domain.1.0);
    }

    if matches!(face.surface(), FaceSurface::Sphere(_)) && v_max - v_min < 1e-9 {
        return Ok((full_domain, outline));
    }
    // A tilted cylinder's single rim can project to slightly different
    // heights. For a complete turn, use the same single-height test as
    // trimmed_branch and take the far rim from face_boundary_v_extent.
    // Closing the unwrapped outline gives its net winding even across
    // the seam. Other carriers can extend beyond both rims.
    if periodic_u
        && matches!(face.surface(), FaceSurface::Cylinder(_))
        && v_max - v_min <= 1e-9
        && unwrap_turns(uvs[0].0 - uvs[uvs.len() - 1].0)
            .abs()
            .to_bits()
            == 1.0_f64.to_bits()
    {
        return Ok((full_domain, outline));
    }
    if u_min >= u_max || v_min >= v_max {
        // A degenerate projection (e.g. all boundary vertices on a sphere's
        // pole seam) does not mean an empty face — it means the boundary failed
        // to bound a sub-region, so the face spans the full analytic domain.
        return Ok((full_domain, outline));
    }

    Ok((((u_min, u_max), (v_min, v_max)), outline))
}

/// Unwrap a step in a periodic (angular) coordinate to avoid discontinuities.
///
/// Adjusts `next` so that `next - prev` lies in `(-pi, pi]`, keeping the
/// sequence monotonic through the 0/2pi seam.
fn unwrap_angle(prev: f64, next: f64) -> f64 {
    let diff = next - prev;
    prev + diff - std::f64::consts::TAU * unwrap_turns(diff)
}

/// The whole turns of `2π` [`unwrap_angle`] takes off a step `diff`: zero
/// when the step is already in `[-π, π)`, NaN for a NaN step.
fn unwrap_turns(diff: f64) -> f64 {
    ((diff + std::f64::consts::PI) / std::f64::consts::TAU).floor()
}

/// Integrate a planar face using polygon fan triangulation.
///
/// Inner wires are integrated the same way and subtracted from the
/// outer-wire contribution, or added back for an island nested inside a hole
/// (odd nesting depth).
///
/// The flag is `true` when the face was read by its chord polygon.
fn integrate_planar_face(
    topo: &Topology,
    face_id: FaceId,
    normal: Vec3,
    reference: Point3,
) -> Result<(FaceContribution, bool), CheckError> {
    let normal = normal.normalize().map_err(|_| {
        CheckError::IntegrationFailed("planar face has a zero or non-finite normal".into())
    })?;
    // Supported boundaries take the exact Green's-theorem path. A chord
    // polygon loses the sagitta sliver; unsupported curves retain that
    // existing approximation rather than claiming a fixed rational rule is exact.
    if let Some(contrib) = integrate_planar_face_exact(topo, face_id, normal, reference)? {
        return Ok((contrib, false));
    }
    // The sampled-boundary fallback integrates its polygon in closed form, so
    // there is no quadrature for adaptive controls to refine: any validated
    // controls are satisfied and the sampled boundary is the stated residual.
    Ok((
        integrate_planar_face_fan(topo, face_id, normal, reference)?,
        true,
    ))
}

/// The chord-polygon fallback of [`integrate_planar_face`]: each wire's
/// sampled polygon fan-triangulated, with a unit `normal`.
fn integrate_planar_face_fan(
    topo: &Topology,
    face_id: FaceId,
    normal: Vec3,
    reference: Point3,
) -> Result<FaceContribution, CheckError> {
    let polygon = crate::util::face_polygon(topo, face_id)?;
    let mut contrib = integrate_planar_polygon(&polygon, normal, reference);

    let face = topo.face(face_id)?;
    let holes = face
        .inner_wires()
        .iter()
        .map(|&wid| {
            let hole = crate::util::wire_polygon(topo, wid)?;
            Ok(integrate_planar_polygon(&hole, normal, reference))
        })
        .collect::<Result<Vec<_>, CheckError>>()?;
    // Nested inner wires alternate void and material: an island inside a
    // hole is added back, a hole inside that island subtracted again. A
    // certified flat or invalid face subtracts every inner wire in order; an
    // undecided one is refused, never guessed.
    match planar_inner_nesting(topo, face_id, holes.len()) {
        InnerLoopNesting::Nested(depths) => {
            for (h, &depth) in holes.iter().zip(&depths) {
                if depth % 2 == 0 {
                    subtract_contribution(&mut contrib, h);
                } else {
                    add_contribution(&mut contrib, h);
                }
            }
        }
        InnerLoopNesting::Flat | InnerLoopNesting::Invalid => {
            for h in &holes {
                subtract_contribution(&mut contrib, h);
            }
        }
        InnerLoopNesting::Undecided(reason) => {
            return Err(CheckError::UndecidedLoopNesting(reason));
        }
    }

    Ok(contrib)
}

/// The nesting of a planar face's inner loops, read only when it has at
/// least two (one loop cannot nest).
fn planar_inner_nesting(topo: &Topology, face_id: FaceId, inner: usize) -> InnerLoopNesting {
    if inner < 2 {
        return InnerLoopNesting::Flat;
    }
    inner_loop_nesting(topo, face_id)
}

/// Remove a hole's positive-area contribution from `contrib`.
fn subtract_contribution(contrib: &mut FaceContribution, h: &FaceContribution) {
    contrib.area -= h.area;
    contrib.volume -= h.volume;
    contrib.volume_moment_x -= h.volume_moment_x;
    contrib.volume_moment_y -= h.volume_moment_y;
    contrib.volume_moment_z -= h.volume_moment_z;
    contrib.volume_second_x -= h.volume_second_x;
    contrib.volume_second_y -= h.volume_second_y;
    contrib.volume_second_z -= h.volume_second_z;
    contrib.volume_product_xy -= h.volume_product_xy;
    contrib.volume_product_xz -= h.volume_product_xz;
    contrib.volume_product_yz -= h.volume_product_yz;
    contrib.centroid_x -= h.centroid_x;
    contrib.centroid_y -= h.centroid_y;
    contrib.centroid_z -= h.centroid_z;
}

/// Add an island's positive-area contribution back to `contrib`.
fn add_contribution(contrib: &mut FaceContribution, h: &FaceContribution) {
    contrib.area += h.area;
    contrib.volume += h.volume;
    contrib.volume_moment_x += h.volume_moment_x;
    contrib.volume_moment_y += h.volume_moment_y;
    contrib.volume_moment_z += h.volume_moment_z;
    contrib.volume_second_x += h.volume_second_x;
    contrib.volume_second_y += h.volume_second_y;
    contrib.volume_second_z += h.volume_second_z;
    contrib.volume_product_xy += h.volume_product_xy;
    contrib.volume_product_xz += h.volume_product_xz;
    contrib.volume_product_yz += h.volume_product_yz;
    contrib.centroid_x += h.centroid_x;
    contrib.centroid_y += h.centroid_y;
    contrib.centroid_z += h.centroid_z;
}

/// Integrate a planar polygon's contribution via fan triangulation, about
/// `reference`.
fn integrate_planar_polygon(
    polygon: &[Point3],
    normal: Vec3,
    reference: Point3,
) -> FaceContribution {
    if polygon.len() < 3 {
        return FaceContribution {
            area: 0.0,
            volume: 0.0,
            volume_moment_x: 0.0,
            volume_moment_y: 0.0,
            volume_moment_z: 0.0,
            volume_second_x: 0.0,
            volume_second_y: 0.0,
            volume_second_z: 0.0,
            volume_product_xy: 0.0,
            volume_product_xz: 0.0,
            volume_product_yz: 0.0,
            centroid_x: 0.0,
            centroid_y: 0.0,
            centroid_z: 0.0,
        };
    }

    // Fan triangulation from vertex 0 with signed triangle areas. For a
    // nonconvex polygon, triangles that cross a notch must cancel instead of
    // adding their absolute area.
    let mut area = 0.0;
    let mut vol = 0.0;
    let mut mx = 0.0;
    let mut my = 0.0;
    let mut mz = 0.0;
    let mut qxx = 0.0;
    let mut qyy = 0.0;
    let mut qzz = 0.0;
    let mut qxy = 0.0;
    let mut qxz = 0.0;
    let mut qyz = 0.0;
    let mut cx = 0.0;
    let mut cy = 0.0;
    let mut cz = 0.0;

    let local = |p: Point3| {
        let d = p - reference;
        Point3::new(d.x(), d.y(), d.z())
    };
    for i in 1..polygon.len() - 1 {
        let (a, b, c) = (local(polygon[0]), local(polygon[i]), local(polygon[i + 1]));
        let ab = b - a;
        let ac = c - a;
        let cross = Vec3::new(
            ab.y() * ac.z() - ab.z() * ac.y(),
            ab.z() * ac.x() - ab.x() * ac.z(),
            ab.x() * ac.y() - ab.y() * ac.x(),
        );
        let tri_area = cross.dot(normal) * 0.5;
        let tri_sign = tri_area.signum();
        area += tri_area;

        // Volume contribution: (1/3) * centroid dot normal * area
        let centroid = Point3::new(
            (a.x() + b.x() + c.x()) / 3.0,
            (a.y() + b.y() + c.y()) / 3.0,
            (a.z() + b.z() + c.z()) / 3.0,
        );
        let pv = Vec3::new(centroid.x(), centroid.y(), centroid.z());
        vol += pv.dot(normal) * tri_area / 3.0;

        // Volume moments via divergence theorem: (1/2) integral of x^2 * n_x dA
        // For a planar triangle with constant normal, integral of x^2 over triangle
        // = (area/3) * (x_a^2 + x_b^2 + x_c^2 + x_a*x_b + x_a*x_c + x_b*x_c) / 2
        // Simplified: use (x_a^2 + x_b^2 + x_c^2 + x_a*x_b + x_a*x_c + x_b*x_c)/6
        let avg_x2 = (a.x() * a.x()
            + b.x() * b.x()
            + c.x() * c.x()
            + a.x() * b.x()
            + a.x() * c.x()
            + b.x() * c.x())
            / 6.0;
        let avg_y2 = (a.y() * a.y()
            + b.y() * b.y()
            + c.y() * c.y()
            + a.y() * b.y()
            + a.y() * c.y()
            + b.y() * c.y())
            / 6.0;
        let avg_z2 = (a.z() * a.z()
            + b.z() * b.z()
            + c.z() * c.z()
            + a.z() * b.z()
            + a.z() * c.z()
            + b.z() * c.z())
            / 6.0;
        mx += 0.5 * avg_x2 * normal.x() * tri_area;
        my += 0.5 * avg_y2 * normal.y() * tri_area;
        mz += 0.5 * avg_z2 * normal.z() * tri_area;

        // Raw second moments and products via the divergence theorem. The
        // four-point Hammer rule used here is exact for the cubic monomials.
        qxx += tri_sign * normal.x() * triangle_cubic_integral(a, b, c, |p| p.x().powi(3)) / 3.0;
        qyy += tri_sign * normal.y() * triangle_cubic_integral(a, b, c, |p| p.y().powi(3)) / 3.0;
        qzz += tri_sign * normal.z() * triangle_cubic_integral(a, b, c, |p| p.z().powi(3)) / 3.0;
        qxy += tri_sign * normal.x() * triangle_cubic_integral(a, b, c, |p| p.x().powi(2) * p.y())
            / 2.0;
        qxz += tri_sign * normal.x() * triangle_cubic_integral(a, b, c, |p| p.x().powi(2) * p.z())
            / 2.0;
        qyz += tri_sign * normal.y() * triangle_cubic_integral(a, b, c, |p| p.y().powi(2) * p.z())
            / 2.0;

        cx += centroid.x() * tri_area;
        cy += centroid.y() * tri_area;
        cz += centroid.z() * tri_area;
    }

    // A polygon wound clockwise about `normal` nets a negative signed area;
    // flip every accumulated quantity so callers keep the positive-area
    // contract while all first and second volume moments stay consistent.
    let flip = if area < 0.0 { -1.0 } else { 1.0 };
    FaceContribution {
        area: area * flip,
        volume: vol * flip,
        volume_moment_x: mx * flip,
        volume_moment_y: my * flip,
        volume_moment_z: mz * flip,
        volume_second_x: qxx * flip,
        volume_second_y: qyy * flip,
        volume_second_z: qzz * flip,
        volume_product_xy: qxy * flip,
        volume_product_xz: qxz * flip,
        volume_product_yz: qyz * flip,
        centroid_x: cx * flip,
        centroid_y: cy * flip,
        centroid_z: cz * flip,
    }
}

/// Integrate a cubic-or-lower scalar function over a triangle exactly using
/// the four-point Hammer rule.
fn triangle_cubic_integral(a: Point3, b: Point3, c: Point3, f: impl Fn(Point3) -> f64) -> f64 {
    let area = (b - a).cross(c - a).length() * 0.5;
    let barycentric = |wa: f64, wb: f64, wc: f64| {
        Point3::new(
            wa.fma(a.x(), wb.fma(b.x(), wc * c.x())),
            wa.fma(a.y(), wb.fma(b.y(), wc * c.y())),
            wa.fma(a.z(), wb.fma(b.z(), wc * c.z())),
        )
    };
    let centroid = barycentric(1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0);
    let value = (-27.0 / 48.0) * f(centroid)
        + (25.0 / 48.0)
            * (f(barycentric(0.6, 0.2, 0.2))
                + f(barycentric(0.2, 0.6, 0.2))
                + f(barycentric(0.2, 0.2, 0.6)));
    area * value
}

/// Monomial basis for degree-≤3 polynomials in the in-plane coordinates
/// `(s, t)`: `[1, s, t, s², st, t², s³, s²t, st², t³]`.
type Poly2 = [f64; 10];

/// Multiply a degree-≤2 polynomial by the linear form `l₀ + l₁s + l₂t`.
///
/// The caller must ensure `p` has no cubic terms (indices 6..10 zero);
/// products above degree 3 are not representable and are silently dropped.
fn poly2_mul_linear(p: &Poly2, l: [f64; 3]) -> Poly2 {
    // Shift tables: monomial index k multiplied by s (resp. t).
    const S_SHIFT: [usize; 6] = [1, 3, 4, 6, 7, 8];
    const T_SHIFT: [usize; 6] = [2, 4, 5, 7, 8, 9];
    let mut out = [0.0; 10];
    for k in 0..10 {
        out[k] += l[0] * p[k];
    }
    for k in 0..6 {
        out[S_SHIFT[k]] += l[1] * p[k];
        out[T_SHIFT[k]] += l[2] * p[k];
    }
    out
}

/// Dot a polynomial's coefficients with the region's monomial moments.
fn poly2_integrate(p: &Poly2, moments: &[f64; 10]) -> f64 {
    p.iter().zip(moments.iter()).map(|(c, m)| c * m).sum()
}

/// Region monomial moments `∫∫ sⁱtʲ ds dt` of one wire's enclosed planar
/// region via Green's theorem: `M_ij = ∮ s^{i+1}/(i+1) · tʲ dt`.
///
/// Returns `None` for unrecognized NURBS outside the proven polynomial
/// family. The result is winding-aligned so that `M₀₀` is positive.
fn planar_wire_monomial_moments(
    topo: &Topology,
    wire_id: remus_topology::wire::WireId,
    origin: Point3,
    e1: Vec3,
    e2: Vec3,
) -> Result<Option<[f64; 10]>, CheckError> {
    let wire = topo.wire(wire_id)?;
    let mut moments = [0.0; 10];
    let mut prev_end: Option<remus_topology::vertex::VertexId> = None;

    for oe in wire.edges() {
        let edge = topo.edge(oe.edge())?;
        let start_vid = edge.start();
        let end_vid = edge.end();
        // Wires store edges in loop order, but per-edge orientation flags are
        // not guaranteed to chain head-to-tail; re-derive traversal direction
        // from vertex connectivity with the previous edge (same convention as
        // `util::wire_polygon`).
        let forward = match prev_end {
            Some(pe) if start_vid == pe && end_vid != pe => true,
            Some(pe) if end_vid == pe && start_vid != pe => false,
            // A closed edge has no positional direction; retain its flag.
            _ if start_vid == end_vid => oe.is_forward(),
            // Assembly refinement can leave coincident endpoints with
            // distinct IDs. Match the polygon path's positional fallback.
            _ => match prev_end {
                Some(previous_end) => {
                    let last = topo.vertex(previous_end)?.point();
                    let start = topo.vertex(start_vid)?.point();
                    let end = topo.vertex(end_vid)?.point();
                    (start - last).length_squared() <= (end - last).length_squared()
                }
                None => oe.is_forward(),
            },
        };
        prev_end = Some(if forward { end_vid } else { start_vid });

        let start = topo.vertex(start_vid)?.point();
        let end = topo.vertex(end_vid)?.point();
        let dir_sign = if forward { 1.0 } else { -1.0 };

        match edge.curve() {
            EdgeCurve::Line => {
                // P(u) = start + (end - start)·u, u ∈ [0, 1].
                let d = end - start;
                accumulate_green_segment(
                    &mut moments,
                    (0.0, 1.0),
                    8,
                    dir_sign,
                    |u| (start + d * u, d),
                    origin,
                    e1,
                    e2,
                );
            }
            EdgeCurve::Circle(c) => {
                let (t0, t1) = edge
                    .strict_domain()
                    .map_err(crate::error::edge_domain_validation)?;
                let r = c.radius();
                // Split the span so each chunk is ≤ π/2; 16-point Gauss on
                // a ≤ π/2 trig span of frequency ≤ 5 is exact to machine
                // precision.
                let chunks =
                    (((t1 - t0).abs() / std::f64::consts::FRAC_PI_2).ceil() as usize).clamp(1, 8);
                let dt = (t1 - t0) / chunks as f64;
                for i in 0..chunks {
                    let a = dt.fma(i as f64, t0);
                    accumulate_green_segment(
                        &mut moments,
                        (a, a + dt),
                        16,
                        dir_sign,
                        |u| (c.evaluate(u), c.tangent(u) * r),
                        origin,
                        e1,
                        e2,
                    );
                }
            }
            EdgeCurve::Ellipse(c) => {
                let (t0, t1) = edge
                    .strict_domain()
                    .map_err(crate::error::edge_domain_validation)?;
                // Split the span so each chunk is ≤ π/2; 16-point Gauss on
                // a ≤ π/2 trig span of frequency ≤ 5 is exact to machine
                // precision.
                let chunks =
                    (((t1 - t0).abs() / std::f64::consts::FRAC_PI_2).ceil() as usize).clamp(1, 8);
                let dt = (t1 - t0) / chunks as f64;
                for i in 0..chunks {
                    let a = dt.fma(i as f64, t0);
                    accumulate_green_segment(
                        &mut moments,
                        (a, a + dt),
                        16,
                        dir_sign,
                        |u| (c.evaluate(u), c.tangent(u)),
                        origin,
                        e1,
                        e2,
                    );
                }
            }
            EdgeCurve::Parabola(p) => {
                // A parabola is polynomial of degree 2 in its parameter, so
                // every moment integrand `s^{i+1}/(i+1) · t^j · t'(u)` is a
                // polynomial of degree ≤ 2·4 + 2·3 + 1 = 15. A 16-point
                // Gauss rule is exact through degree 31, so a single
                // segment integrates the arc exactly — no chunking, and no
                // dependence on the arc's extent or on model scale.
                let (t0, t1) = edge
                    .strict_domain()
                    .map_err(crate::error::edge_domain_validation)?;
                accumulate_green_segment(
                    &mut moments,
                    (t0, t1),
                    16,
                    dir_sign,
                    |u| (p.evaluate(u), p.tangent(u)),
                    origin,
                    e1,
                    e2,
                );
            }
            EdgeCurve::Hyperbola(h) => {
                // A hyperbola branch is `P(t) = C + a·cosh(t)·u + b·sinh(t)·v`:
                // transcendental, so no fixed Gauss rule is exact for it the
                // way it is for circles and parabolas. The span is chunked in
                // the dimensionless parameter `t` (scale-invariant, exactly
                // like `Hyperbola3D::arc_length`) so 16-point Gauss on each
                // ≤ 0.5 chunk converges the degree-≤7 moment integrands to
                // ~1e-12 relative, independent of model scale.
                let (t0, t1) = edge
                    .strict_domain()
                    .map_err(crate::error::edge_domain_validation)?;
                accumulate_hyperbola_green_segments(
                    &mut moments,
                    h,
                    (t0, t1),
                    dir_sign,
                    origin,
                    e1,
                    e2,
                );
            }
            EdgeCurve::NurbsCurve(nc) if nurbs_edge_is_point_chord(nc, start, end) => {
                // A curve that leaves from and returns to one point inside a
                // control hull that is that point to rounding (the zero-radius
                // arc a partial revolve draws at a profile vertex on its
                // axis) encloses no area. Its own moments are
                // rounding noise, which no allowance relative to them can
                // certify, so it is read as its straight chord, which closes
                // the loop between its end vertices as the curve does.
                let d = end - start;
                accumulate_green_segment(
                    &mut moments,
                    (0.0, 1.0),
                    8,
                    dir_sign,
                    |u| (start + d * u, d),
                    origin,
                    e1,
                    e2,
                );
            }
            EdgeCurve::NurbsCurve(nc) => {
                // A NURBS boundary that curve recognition identifies as a
                // line, circle, ellipse, hyperbola, or parabola IS that curve
                // to recognition tolerance, so it integrates through the
                // recognized form's exact arm. Unit-weight polynomial
                // curves of bounded degree also have an exact span rule.
                if !accumulate_recognized_nurbs_green_segment(
                    &mut moments,
                    nc,
                    edge,
                    topo,
                    dir_sign,
                    origin,
                    e1,
                    e2,
                )? {
                    let traversal_start = topo.vertex(if forward { start_vid } else { end_vid })?;
                    if has_exact_polynomial_green_rule(nc) {
                        accumulate_nurbs_green_spans(
                            &mut moments,
                            nc,
                            edge,
                            traversal_start.point(),
                            origin,
                            e1,
                            e2,
                        )?;
                    } else if !accumulate_adaptive_nurbs_green_spans(
                        &mut moments,
                        nc,
                        edge,
                        traversal_start.point(),
                        origin,
                        e1,
                        e2,
                    )? {
                        return Ok(None);
                    }
                }
            }
        }
    }

    // Align winding so the enclosed area is positive.
    if moments[0] < 0.0 {
        for m in &mut moments {
            *m = -*m;
        }
    }
    Ok(Some(moments))
}

/// Maximum `t`-span of one hyperbola quadrature chunk.
///
/// `t` is dimensionless (`P(t) = C + a·cosh(t)·u + b·sinh(t)·v`), so this
/// chunks the geometry independent of model scale — the same convention
/// [`remus_math::curves::Hyperbola3D::arc_length`] uses. Sixteen-point Gauss
/// on a ≤ 0.5 chunk resolves the degree-≤7 moment integrands
/// (`s^{i+1}/(i+1) · t^j · t'(u)`, `i + j ≤ 3`) to ~1e-12 relative.
const HYPERBOLA_GREEN_MAX_CHUNK: f64 = 0.5;

/// Gauss order of one hyperbola quadrature chunk (exact through degree 31,
/// far past the degree-≤7 moment integrands).
const HYPERBOLA_GREEN_ORDER: usize = 16;

/// Integrate one hyperbola arc's Green's-theorem contribution.
///
/// Splits `(t0, t1)` into chunks of at most [`HYPERBOLA_GREEN_MAX_CHUNK`] in
/// `t` and applies [`accumulate_green_segment`] to each, so the result is
/// scale-invariant: a uniformly scaled hyperbola carries the same `t` span
/// and the same chunking.
#[allow(clippy::too_many_arguments)]
fn accumulate_hyperbola_green_segments(
    moments: &mut [f64; 10],
    h: &remus_math::curves::Hyperbola3D,
    range: (f64, f64),
    dir_sign: f64,
    origin: Point3,
    e1: Vec3,
    e2: Vec3,
) {
    let (t0, t1) = range;
    let span = t1 - t0;
    if !span.is_finite() || span == 0.0 {
        return;
    }
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let chunks = ((span.abs() / HYPERBOLA_GREEN_MAX_CHUNK).ceil() as usize).max(1);
    #[allow(clippy::cast_precision_loss)]
    let dt = span / chunks as f64;
    for i in 0..chunks {
        #[allow(clippy::cast_precision_loss)]
        let a = dt.fma(i as f64, t0);
        accumulate_green_segment(
            moments,
            (a, a + dt),
            HYPERBOLA_GREEN_ORDER,
            dir_sign,
            |u| (h.evaluate(u), h.tangent(u)),
            origin,
            e1,
            e2,
        );
    }
}

/// Gauss order of one NURBS knot span in `accumulate_nurbs_green_spans`:
/// exact through degree 31, so for a polynomial span of degree `p` through
/// the degree `5p − 1` moment integrands (`s^{i+1} tʲ t'`, `i + j ≤ 3`) up to
/// degree 6. This rule is never used for unrecognized rational spans or
/// higher degrees: both can hide error from the volume order comparison.
const NURBS_GREEN_ORDER: usize = 16;

/// Control-hull extent, in units of `f64::EPSILON` times the hull's largest
/// position magnitude, up to which [`nurbs_edge_is_point_chord`] reads a
/// NURBS edge that leaves from and returns to one point as that point.
const POINT_HULL_ROUNDINGS: f64 = 16.0;

/// Whether the planar reader takes a NURBS edge from `start` to `end` as its
/// straight chord: the edge leaves from and returns to one point, as the
/// zero-radius arc a partial revolve draws at an on-axis profile vertex does.
///
/// Both of these must hold, with `L = 16 ε · max |p|` over the control
/// points `p` (`|p|` the largest coordinate magnitude, within `√3` of the
/// Euclidean norm and never above it):
///
/// * (a) the end points coincide: on every axis `|start − end| ≤ L` (the same
///   vertex, or two vertices within rounding of each other);
/// * (b) the control hull is one point to rounding of its position: every
///   weight positive and finite (so the curve lies in the hull), and on every
///   axis every control point within `L` of the first.
///
/// Condition (a) rejects every curve between distinct points however far it
/// sits from the origin. Condition (b) measures the hull against the whole
/// position, so rotation noise in a coordinate near zero (a revolve about a
/// tilted axis) still reads as a point. The worst a genuine curve that passes
/// both can be is a closed loop no wider than `L` on any axis: it encloses at
/// most `L²`, rounding of the face's moments at that position, and the chord
/// it is read as closes the wire between the same end vertices. Coordinates
/// are compared one by one, never through a squared length, which would
/// underflow for a hull of tiny coordinates. The test reads the curve's data,
/// never samples it.
fn nurbs_edge_is_point_chord(
    nc: &remus_math::nurbs::curve::NurbsCurve,
    start: Point3,
    end: Point3,
) -> bool {
    let points = nc.control_points();
    let Some(&first) = points.first() else {
        return false;
    };
    if !nc.weights().iter().all(|w| w.is_finite() && *w > 0.0) {
        return false;
    }
    let coordinates = |p: Point3| [p.x(), p.y(), p.z()];
    let mut magnitude = 0.0_f64;
    for &p in points {
        for c in coordinates(p) {
            if !c.is_finite() {
                return false;
            }
            magnitude = magnitude.max(c.abs());
        }
    }
    let limit = POINT_HULL_ROUNDINGS * f64::EPSILON * magnitude.max(f64::MIN_POSITIVE);
    let within = |a: Point3, b: Point3| {
        coordinates(a)
            .into_iter()
            .zip(coordinates(b))
            .all(|(x, y)| (x - y).abs() <= limit)
    };
    within(start, end) && points.iter().all(|&p| within(p, first))
}

/// Which NURBS edges of a planar face, in wire order (outer wire first, then
/// each inner wire), the planar reader takes as point chords
/// ([`nurbs_edge_is_point_chord`]); `None` for a face that is not planar or
/// has no NURBS edge.
///
/// The predicate reads absolute coordinates, so a translation of a face can
/// flip it: the face-integral cache stamps its entries with this and reuses
/// a translated reading only where the two stamps agree.
pub(crate) fn planar_point_chord_stamp(topo: &Topology, face_id: FaceId) -> Option<Vec<bool>> {
    let face = topo.face(face_id).ok()?;
    if !matches!(face.surface(), FaceSurface::Plane { .. }) {
        return None;
    }
    let mut stamp = Vec::new();
    for &wire_id in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
        for oe in topo.wire(wire_id).ok()?.edges() {
            let edge = topo.edge(oe.edge()).ok()?;
            if let EdgeCurve::NurbsCurve(nc) = edge.curve() {
                let start = topo.vertex(edge.start()).ok()?.point();
                let end = topo.vertex(edge.end()).ok()?.point();
                stamp.push(nurbs_edge_is_point_chord(nc, start, end));
            }
        }
    }
    (!stamp.is_empty()).then_some(stamp)
}

fn has_exact_polynomial_green_rule(nc: &remus_math::nurbs::curve::NurbsCurve) -> bool {
    // Unit weights are an algebraic precondition, not a closeness test.
    nc.degree() <= 6
        && nc
            .weights()
            .iter()
            .all(|weight| weight.to_bits() == 1.0_f64.to_bits())
}

fn oriented_nurbs_trim(
    nc: &remus_math::nurbs::curve::NurbsCurve,
    edge: &remus_topology::edge::Edge,
    traversal_start: Point3,
) -> Result<(f64, f64), CheckError> {
    let (t0, t1) = match edge.strict_domain() {
        Ok(trim) => trim,
        Err(_) if edge.start() == edge.end() && edge.trim().is_none() => nc.domain(),
        Err(error) => return Err(crate::error::edge_domain_validation(error)),
    };
    let (lo, hi) = (t0.min(t1), t0.max(t1));
    if (nc.evaluate(lo) - traversal_start).length_squared()
        <= (nc.evaluate(hi) - traversal_start).length_squared()
    {
        Ok((lo, hi))
    } else {
        Ok((hi, lo))
    }
}

/// Integrate a qualified polynomial edge's Green contribution span by span.
///
/// The edge runs over its own parameter span (the carrier domain only for
/// a closed edge with no stored trim), oriented against `traversal_start`, the vertex
/// the wire reaches it from, exactly as the chord-polygon outline orients it
/// (`crate::util::wire_polygon`): a stored curve direction can oppose the
/// edge's vertex order. Each Gauss rule stays inside one knot span, where the
/// curve is a polynomial piece. This replaces that outline's
/// 32 chords per edge, whose sliver read a two-span spline extrude 4.7e-4 of
/// its volume short.
#[allow(clippy::too_many_arguments)]
fn accumulate_nurbs_green_spans(
    moments: &mut [f64; 10],
    nc: &remus_math::nurbs::curve::NurbsCurve,
    edge: &remus_topology::edge::Edge,
    traversal_start: Point3,
    origin: Point3,
    e1: Vec3,
    e2: Vec3,
) -> Result<(), CheckError> {
    debug_assert!(has_exact_polynomial_green_rule(nc));
    let (from, to) = oriented_nurbs_trim(nc, edge, traversal_start)?;
    let (lo, hi) = (from.min(to), from.max(to));
    let dir_sign = if from < to { 1.0 } else { -1.0 };
    let mut breaks = vec![lo];
    breaks.extend(nc.knots().iter().copied().filter(|&k| k > lo && k < hi));
    breaks.push(hi);
    breaks.dedup();
    for pair in breaks.windows(2) {
        accumulate_green_segment(
            moments,
            (pair[0], pair[1]),
            NURBS_GREEN_ORDER,
            dir_sign,
            |u| {
                let d = nc.derivatives(u, 1);
                (Point3::new(d[0].x(), d[0].y(), d[0].z()), d[1])
            },
            origin,
            e1,
            e2,
        );
    }
    Ok(())
}

/// Gauss order of one cell of [`accumulate_adaptive_nurbs_green_spans`].
const ADAPTIVE_GREEN_ORDER: usize = 16;

/// Bisections allowed below one knot span in
/// [`accumulate_adaptive_nurbs_green_spans`] before it refuses.
const ADAPTIVE_GREEN_MAX_DEPTH: u32 = 10;

/// Cells one edge may accept in [`accumulate_adaptive_nurbs_green_spans`]
/// before it refuses; also what the edge's error allowance is split into.
const ADAPTIVE_GREEN_MAX_CELLS: usize = 1 << 12;

/// Total error [`accumulate_adaptive_nurbs_green_spans`] allows an edge's
/// moment, relative to the integral of that moment integrand's magnitude
/// along the whole edge.
const ADAPTIVE_GREEN_TOLERANCE: f64 = 1e-13;

/// The ten Green moments of one curve cell at [`ADAPTIVE_GREEN_ORDER`], with
/// the integral of each integrand's magnitude (the scale its error is judged
/// against).
fn green_cell_moments<F>(
    range: (f64, f64),
    eval: &F,
    origin: Point3,
    e1: Vec3,
    e2: Vec3,
) -> ([f64; 10], [f64; 10])
where
    F: Fn(f64) -> (Point3, Vec3),
{
    let value = green_cell_value(range, eval, origin, e1, e2);
    let mut magnitude = [0.0; 10];
    let scale = (range.1 - range.0).abs() / 2.0;
    let mid = f64::midpoint(range.0, range.1);
    for gp in gauss_legendre_points(ADAPTIVE_GREEN_ORDER) {
        let (p, dp) = eval(scale.fma(gp.x, mid));
        let rel = p - origin;
        let (s, t) = (rel.dot(e1).abs(), rel.dot(e2).abs());
        let w = gp.w * scale * dp.dot(e2).abs();
        let terms = [
            s,
            s * s,
            s * t,
            s.powi(3),
            s * s * t,
            s * t * t,
            s.powi(4),
            s.powi(3) * t,
            s * s * t * t,
            s * t.powi(3),
        ];
        for (m, term) in magnitude.iter_mut().zip(terms) {
            *m += w * term;
        }
    }
    (value, magnitude)
}

/// The moments of [`green_cell_moments`] alone, for a cell whose magnitudes
/// nothing reads: the bisection compares and keeps only these, and the
/// magnitudes cost a second evaluation of the curve at every abscissa.
fn green_cell_value<F>(range: (f64, f64), eval: &F, origin: Point3, e1: Vec3, e2: Vec3) -> [f64; 10]
where
    F: Fn(f64) -> (Point3, Vec3),
{
    let mut value = [0.0; 10];
    accumulate_green_segment(
        &mut value,
        range,
        ADAPTIVE_GREEN_ORDER,
        1.0,
        eval,
        origin,
        e1,
        e2,
    );
    value
}

/// Shared state of one edge's adaptive Green integration.
struct AdaptiveGreen<'a, F> {
    eval: &'a F,
    origin: Point3,
    e1: Vec3,
    e2: Vec3,
    /// Largest discrepancy a cell may show, per moment.
    allowance: [f64; 10],
    /// Cells accepted so far.
    cells: usize,
}

impl<F: Fn(f64) -> (Point3, Vec3)> AdaptiveGreen<'_, F> {
    /// Add the halves of `range` to `out` once they agree with `whole`
    /// within the allowance, bisecting further where they do not; `false`
    /// past [`ADAPTIVE_GREEN_MAX_DEPTH`] or [`ADAPTIVE_GREEN_MAX_CELLS`].
    fn cell(
        &mut self,
        out: &mut [f64; 10],
        range: (f64, f64),
        whole: &[f64; 10],
        depth: u32,
    ) -> bool {
        let mid = f64::midpoint(range.0, range.1);
        let left = green_cell_value((range.0, mid), self.eval, self.origin, self.e1, self.e2);
        let right = green_cell_value((mid, range.1), self.eval, self.origin, self.e1, self.e2);
        // A non-finite moment never compares as converged.
        let converged = (0..10).all(|k| (left[k] + right[k] - whole[k]).abs() <= self.allowance[k]);
        if converged {
            self.cells += 1;
            for k in 0..10 {
                out[k] += left[k] + right[k];
            }
            return self.cells <= ADAPTIVE_GREEN_MAX_CELLS;
        }
        depth < ADAPTIVE_GREEN_MAX_DEPTH
            && self.cell(out, (range.0, mid), &left, depth + 1)
            && self.cell(out, (mid, range.1), &right, depth + 1)
    }
}

/// Integrate a NURBS edge the exact polynomial rule does not cover (a
/// rational curve, or a degree past [`has_exact_polynomial_green_rule`]'s)
/// span by span with adaptive Gauss bisection, or return `false` so the face
/// keeps its chord-polygon fallback.
///
/// No fixed rule is exact for a rational span, and a planar face's Green
/// moments do not depend on the volume route's Gauss order, so the order
/// comparison there could not catch an unconverged one. The edge certifies
/// itself instead: a cell is accepted only once its two halves agree with
/// the whole to within its share of [`ADAPTIVE_GREEN_TOLERANCE`] of the
/// moment's magnitude along the edge (its share: one of at most
/// [`ADAPTIVE_GREEN_MAX_CELLS`]), and the halves' finer sum is what is kept.
/// The allowance is the edge's, not the cell's, because a fitted curve's
/// short knot spans carry a rounding floor of their own: a bevel flank
/// section's 2.5e-5-wide spans differ from themselves by 1e-10 of the cell
/// at every depth. The chord polygon this replaces read that gear's planar
/// heel cap 3.1e-5 of its area short.
#[allow(clippy::too_many_arguments)]
fn accumulate_adaptive_nurbs_green_spans(
    moments: &mut [f64; 10],
    nc: &remus_math::nurbs::curve::NurbsCurve,
    edge: &remus_topology::edge::Edge,
    traversal_start: Point3,
    origin: Point3,
    e1: Vec3,
    e2: Vec3,
) -> Result<bool, CheckError> {
    let (from, to) = oriented_nurbs_trim(nc, edge, traversal_start)?;
    let (lo, hi) = (from.min(to), from.max(to));
    let dir_sign = if from < to { 1.0 } else { -1.0 };
    let mut breaks = vec![lo];
    breaks.extend(nc.knots().iter().copied().filter(|&k| k > lo && k < hi));
    breaks.push(hi);
    breaks.dedup();
    // For a translated conic or quintic the rational derivative subtracts
    // two placement-sized terms before the Green projection. Remove
    // only offsets shared by the poles and the face moment origin.
    // A remote, lightly weighted pole must never drag the active trim
    // into its coordinate range or erase a small pole in the shift.
    let local;
    let controls = nc.control_points();
    let (nc, origin) = if matches!(nc.degree(), 2 | 5)
        && controls.len() == nc.degree() + 1
        // On an axis a collapsed edge can have distinct 3D endpoints
        // solely from rounding along the face normal. The Newell frame
        // also rounds. Require a projected chord resolved against the
        // local control polygon before changing the evaluation frame.
        && controls.first().zip(controls.last()).is_some_and(|(&a, &b)| {
            let chord = b - a;
            let span = controls.iter().map(|&p| (p - a).length()).fold(0., f64::max);
            chord.dot(e1).abs().max(chord.dot(e2).abs()) > POINT_HULL_ROUNDINGS * f64::EPSILON * span
        }) {
        let anchor = |axis: fn(Point3) -> f64| {
            // A zero reference coordinate subtracts every finite shift
            // exactly. It need not pull a distant rim back to zero.
            let reference = axis(origin);
            let mut values = controls
                .iter()
                .copied()
                .map(axis)
                .chain((reference != 0.).then_some(reference));
            let lo = values.clone().fold(f64::INFINITY, f64::min);
            let hi = values.clone().fold(f64::NEG_INFINITY, f64::max);
            let shift = lo.max(0.0) + hi.min(0.0);
            // |x| >= |shift|, so FastTwoSum's residual detects any
            // rounding in x - shift. Leave that coordinate alone.
            if values.all(|x| ((x - shift) - x) + shift == 0.0) {
                shift
            } else {
                0.0
            }
        };
        let base = Point3::new(anchor(Point3::x), anchor(Point3::y), anchor(Point3::z));
        let zero = Point3::new(0.0, 0.0, 0.0);
        let Ok(curve) = remus_math::nurbs::NurbsCurve::new(
            nc.degree(),
            nc.knots().to_vec(),
            controls.iter().map(|&pole| zero + (pole - base)).collect(),
            nc.weights().to_vec(),
        ) else {
            return Ok(false);
        };
        local = curve;
        (&local, zero + (origin - base))
    } else {
        (nc, origin)
    };
    let eval = |u: f64| {
        let d = nc.derivatives(u, 1);
        (Point3::new(d[0].x(), d[0].y(), d[0].z()), d[1])
    };
    let spans: Vec<_> = breaks
        .windows(2)
        .map(|pair| {
            let range = (pair[0], pair[1]);
            (range, green_cell_moments(range, &eval, origin, e1, e2))
        })
        .collect();
    let mut magnitude = [0.0; 10];
    for (_, (_, cell)) in &spans {
        for (m, c) in magnitude.iter_mut().zip(cell) {
            *m += c;
        }
    }
    #[allow(clippy::cast_precision_loss)]
    let share = ADAPTIVE_GREEN_TOLERANCE / ADAPTIVE_GREEN_MAX_CELLS as f64;
    let mut adaptive = AdaptiveGreen {
        eval: &eval,
        origin,
        e1,
        e2,
        allowance: magnitude.map(|m| share * m),
        cells: 0,
    };
    let mut edge_moments = [0.0; 10];
    for (range, (whole, _)) in spans {
        if !adaptive.cell(&mut edge_moments, range, &whole, 0) {
            return Ok(false);
        }
    }
    for (m, e) in moments.iter_mut().zip(edge_moments) {
        *m += dir_sign * e;
    }
    Ok(true)
}

/// Integrate one NURBS edge's Green's-theorem contribution through its
/// recognized analytic form.
///
/// Returns `Ok(true)` when the curve was recognized and accumulated,
/// `Ok(false)` when it was not recognized (the caller refuses the exact
/// path, exactly as it did for every NURBS edge before).
#[allow(clippy::too_many_arguments)]
fn accumulate_recognized_nurbs_green_segment(
    moments: &mut [f64; 10],
    nc: &remus_math::nurbs::curve::NurbsCurve,
    edge: &remus_topology::edge::Edge,
    topo: &Topology,
    dir_sign: f64,
    origin: Point3,
    e1: Vec3,
    e2: Vec3,
) -> Result<bool, CheckError> {
    use remus_geometry::convert::{RecognizedCurve, recognize_curve};

    // Scale-relative recognition tolerance: an absolute tolerance makes
    // recognition depend on model size. The NURBS control hull sets the
    // scale — the edge's own vertices cannot: a closed edge's coincide, so
    // their distance is zero at every model scale. Floored so degenerate
    // curves cannot drive the tolerance to zero.
    let start = topo.vertex(edge.start())?.point();
    let end = topo.vertex(edge.end())?.point();
    let mut extent: f64 = (end - start).length();
    for p in nc.control_points() {
        extent = extent.max((*p - start).length());
    }
    let extent = extent.max(1e-12);
    let tolerance = (extent * 1e-9).max(1e-12);
    // Recognition is a least-squares fit: verify the fit before trusting
    // it. The check resamples the NURBS and measures the worst deviation
    // from the recognized curve in units of the edge extent; anything above
    // 1e-6 refuses the exact path. This is what keeps a near-hyperbola
    // ellipse fit (or any wrong-form fit) from integrating the wrong arc
    // exactly.
    let recognized = recognize_curve(nc, tolerance);
    if !nurbs_recognition_verifies(nc, edge, topo, &recognized, extent)? {
        return Ok(false);
    }
    match recognized {
        RecognizedCurve::Line { .. } => {
            // Even a shallow bow can carry finite area. A remote pole
            // makes a hull-relative line fit particularly permissive on
            // a short trim. Only collapse a quadratic to its chord when
            // the three controls are collinear in every projection.
            if nc.degree() == 2
                && let &[a, b, c] = nc.control_points()
            {
                let coords = |p: Point3| [p.x(), p.y(), p.z()];
                for (i, j) in [(0, 1), (1, 2), (2, 0)] {
                    let project = |p| Point2::new(coords(p)[i], coords(p)[j]);
                    if remus_math::predicates::orient2d(project(a), project(b), project(c)) != 0.0 {
                        return Ok(false);
                    }
                }
            }
            let d = end - start;
            accumulate_green_segment(
                moments,
                (0.0, 1.0),
                8,
                dir_sign,
                |u| (start + d * u, d),
                origin,
                e1,
                e2,
            );
            Ok(true)
        }
        RecognizedCurve::Circle {
            center,
            normal,
            radius,
        } => {
            let circle =
                remus_math::curves::Circle3D::new(center, normal, radius).map_err(|_| {
                    CheckError::IntegrationFailed("recognized circle is degenerate".into())
                })?;
            Ok(accumulate_recognized_arc_green_segments(
                moments,
                &|p| circle.project(p),
                &|u| (circle.evaluate(u), circle.tangent(u) * radius),
                nc,
                edge,
                dir_sign,
                origin,
                e1,
                e2,
            ))
        }
        RecognizedCurve::Ellipse {
            center,
            normal,
            u_axis,
            semi_major,
            semi_minor,
        } => {
            let ellipse = remus_math::curves::Ellipse3D::with_axes(
                center,
                normal,
                semi_major,
                semi_minor,
                u_axis,
                normal.cross(u_axis),
            )
            .map_err(|_| {
                CheckError::IntegrationFailed("recognized ellipse is degenerate".into())
            })?;
            Ok(accumulate_recognized_arc_green_segments(
                moments,
                &|p| ellipse.project(p),
                &|u| (ellipse.evaluate(u), ellipse.tangent(u)),
                nc,
                edge,
                dir_sign,
                origin,
                e1,
                e2,
            ))
        }
        RecognizedCurve::Hyperbola {
            center,
            normal,
            u_axis,
            semi_major,
            semi_minor,
        } => {
            let hyperbola = remus_math::curves::Hyperbola3D::with_axes(
                center, normal, u_axis, semi_major, semi_minor,
            )
            .map_err(|_| {
                CheckError::IntegrationFailed("recognized hyperbola is degenerate".into())
            })?;
            // The recognized branch is unbounded like any hyperbola: the
            // NURBS parameter range trims it, so bracket the edge endpoints
            // on the recognized curve. `Hyperbola3D::project` inverts the
            // `v` coordinate exactly, but the `u` coordinate only agrees to
            // recognition tolerance — verify the round trip before trusting
            // the span, or a mis-recognized curve integrates the wrong arc
            // exactly. Falls back to refusal (`Ok(false)`) on mismatch.
            let t0 = hyperbola.project(start);
            let t1 = hyperbola.project(end);
            let roundtrip =
                (hyperbola.evaluate(t0) - start).length() + (hyperbola.evaluate(t1) - end).length();
            if roundtrip > tolerance.max(extent * 1e-6) {
                return Ok(false);
            }
            accumulate_hyperbola_green_segments(
                moments,
                &hyperbola,
                (t0, t1),
                dir_sign,
                origin,
                e1,
                e2,
            );
            Ok(true)
        }
        RecognizedCurve::Parabola {
            vertex,
            axis_dir,
            focal_length,
            ..
        } => {
            // The recognizer reports the axis and focal length but not the
            // in-plane direction; recover it from the edge endpoints (the
            // chord of a parabolic arc is never parallel to the axis).
            let axis = axis_dir.normalize().map_err(|_| {
                CheckError::IntegrationFailed("recognized parabola axis is degenerate".into())
            })?;
            let chord = end - start;
            let u_axis = (chord - axis * chord.dot(axis)).normalize().map_err(|_| {
                CheckError::IntegrationFailed(
                    "recognized parabola chord is parallel to its axis".into(),
                )
            })?;
            let parabola =
                remus_math::curves::Parabola3D::with_axes(vertex, axis, u_axis, focal_length)
                    .map_err(|_| {
                        CheckError::IntegrationFailed("recognized parabola is degenerate".into())
                    })?;
            let t0 = parabola.project(start);
            let t1 = parabola.project(end);
            accumulate_green_segment(
                moments,
                (t0, t1),
                16,
                dir_sign,
                |u| (parabola.evaluate(u), parabola.tangent(u)),
                origin,
                e1,
                e2,
            );
            Ok(true)
        }
        RecognizedCurve::NotRecognized => Ok(false),
    }
}

/// Verify a NURBS recognition fit by resampling.
///
/// Evaluates the NURBS at 17 evenly spaced parameters (the fitter's own 16
/// samples plus the midpoint bias it cannot see), projects each sample onto
/// the recognized curve, and returns whether the worst deviation is within
/// `1e-6` of the edge extent. A wrong-form fit — e.g. an ellipse reported
/// for a hyperbola arc — misses by orders of magnitude more, so this is a
/// verification, not a second tolerance knob.
#[allow(clippy::float_cmp)]
fn nurbs_recognition_verifies(
    nc: &remus_math::nurbs::curve::NurbsCurve,
    edge: &remus_topology::edge::Edge,
    topo: &Topology,
    recognized: &remus_geometry::convert::RecognizedCurve,
    extent: f64,
) -> Result<bool, CheckError> {
    use remus_geometry::convert::RecognizedCurve;

    const SAMPLES: usize = 17;

    if matches!(recognized, RecognizedCurve::NotRecognized) {
        return Ok(true);
    }
    // Closed edge: sample the full NURBS domain; open edge: sample the
    // stored trim span so the verification covers the traced arc.
    let (t0, t1) = if edge.start() == edge.end() {
        nc.domain()
    } else {
        match edge.strict_domain() {
            Ok(span) => span,
            Err(_) => nc.domain(),
        }
    };
    if !(t0.is_finite() && t1.is_finite()) || t0 == t1 {
        return Ok(false);
    }
    let mut worst: f64 = 0.0;
    for k in 0..SAMPLES {
        #[allow(clippy::cast_precision_loss)]
        let t = (t1 - t0).fma(k as f64 / (SAMPLES - 1) as f64, t0);
        let p = nc.evaluate(t);
        let q = match recognized {
            RecognizedCurve::Line { origin, direction } => {
                let rel = p - *origin;
                *origin + *direction * rel.dot(*direction)
            }
            RecognizedCurve::Circle { center, radius, .. } => {
                let rel = p - *center;
                let len = rel.length();
                if len < 1e-30 {
                    *center
                } else {
                    *center + rel * (*radius / len)
                }
            }
            RecognizedCurve::Ellipse {
                center,
                normal,
                u_axis,
                semi_major,
                semi_minor,
            } => {
                let Ok(ellipse) = remus_math::curves::Ellipse3D::with_axes(
                    *center,
                    *normal,
                    *semi_major,
                    *semi_minor,
                    *u_axis,
                    normal.cross(*u_axis),
                ) else {
                    return Ok(false);
                };
                ellipse.evaluate(ellipse.project(p))
            }
            RecognizedCurve::Hyperbola {
                center,
                normal,
                u_axis,
                semi_major,
                semi_minor,
            } => {
                let Ok(hyperbola) = remus_math::curves::Hyperbola3D::with_axes(
                    *center,
                    *normal,
                    *u_axis,
                    *semi_major,
                    *semi_minor,
                ) else {
                    return Ok(false);
                };
                hyperbola.evaluate(hyperbola.project(p))
            }
            RecognizedCurve::Parabola {
                vertex, axis_dir, ..
            } => {
                // Nearest-point projection onto a parabola needs a solve;
                // the axis-coordinate inversion is exact on-curve, and the
                // residual below still separates a true parabola fit (which
                // reproduces every sample to ~1e-12) from a wrong-form fit.
                let Ok(axis) = axis_dir.normalize() else {
                    return Ok(false);
                };
                let rel = p - *vertex;
                *vertex + axis * rel.dot(axis)
            }
            RecognizedCurve::NotRecognized => p,
        };
        worst = worst.max((p - q).length());
        if worst > extent * 1e-6 {
            return Ok(false);
        }
    }
    // The parabola arm above only checks the axis coordinate, so confirm
    // the transverse coordinate too: rebuild the parabola (as the caller
    // does) and check the full 3D round trip.
    if let RecognizedCurve::Parabola {
        vertex,
        axis_dir,
        focal_length,
        ..
    } = recognized
    {
        let start = topo.vertex(edge.start())?.point();
        let end = topo.vertex(edge.end())?.point();
        let Ok(axis) = axis_dir.normalize() else {
            return Ok(false);
        };
        let chord = end - start;
        let Ok(u_axis) = (chord - axis * chord.dot(axis)).normalize() else {
            return Ok(false);
        };
        let Ok(parabola) =
            remus_math::curves::Parabola3D::with_axes(*vertex, axis, u_axis, *focal_length)
        else {
            return Ok(false);
        };
        for k in 0..SAMPLES {
            #[allow(clippy::cast_precision_loss)]
            let t = (t1 - t0).fma(k as f64 / (SAMPLES - 1) as f64, t0);
            let p = nc.evaluate(t);
            let q = parabola.evaluate(parabola.project(p));
            if (p - q).length() > extent * 1e-6 {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Read full-turn orientation from the local tangent, probing actual knot
/// spans when the trim starts at a stationary point. A fixed fraction of the
/// whole domain can skip arbitrarily many short spans. No qualified tangent
/// means this exact integration path must decline the edge.
fn full_turn_direction(
    nc: &remus_math::nurbs::curve::NurbsCurve,
    s0: f64,
    s1: f64,
    project: &dyn Fn(Point3) -> f64,
    eval: &dyn Fn(f64) -> (Point3, Vec3),
) -> Option<f64> {
    let direction = |parameter| {
        let traced = (nc.derivatives(parameter, 1)[1] * (s1 - s0).signum())
            .normalize()
            .ok()?;
        let curve = eval(project(nc.evaluate(parameter))).1.normalize().ok()?;
        let along = traced.dot(curve);
        (along.is_finite() && along.abs() > 1e-9).then_some(std::f64::consts::TAU.copysign(along))
    };
    if let Some(turn) = direction(s0) {
        return Some(turn);
    }
    let probe = |span: &[f64]| {
        let low = span[0].max(s0.min(s1));
        let high = span[1].min(s0.max(s1));
        let middle = low + (high - low) * 0.5;
        (low < middle && middle < high)
            .then(|| direction(middle))
            .flatten()
    };
    if s1 > s0 {
        nc.knots().windows(2).find_map(probe)
    } else {
        nc.knots().windows(2).rev().find_map(probe)
    }
}

/// Integrate a NURBS edge recognized as a circle or an ellipse along the arc
/// the edge actually traces.
///
/// `project` maps a point on the recognized curve to its own angle parameter
/// and `eval` returns the curve point and `dP/dt` there. The span is measured
/// in that parameter between the NURBS points at the edge's trim ends, so the
/// integral runs from the start vertex to the end vertex like the native conic
/// arms. Which way round the curve that is cannot be read off the endpoints:
/// an arc traced clockwise in the face frame, or by a reversed trim, would
/// otherwise integrate its complement. The traced NURBS midpoint picks the
/// direction of an arc, and the traced start tangent that of a full turn.
///
/// Returns `false` when the edge has no usable trim; the caller then refuses
/// the exact path rather than dropping the edge's contribution.
#[allow(clippy::too_many_arguments)]
fn accumulate_recognized_arc_green_segments(
    moments: &mut [f64; 10],
    project: &dyn Fn(Point3) -> f64,
    eval: &dyn Fn(f64) -> (Point3, Vec3),
    nc: &remus_math::nurbs::curve::NurbsCurve,
    edge: &remus_topology::edge::Edge,
    dir_sign: f64,
    origin: Point3,
    e1: Vec3,
    e2: Vec3,
) -> bool {
    use std::f64::consts::{FRAC_PI_2, TAU};

    let closed = edge.start() == edge.end();
    // `strict_domain` refuses equal or non-finite ends; a NURBS domain is a
    // non-empty finite interval.
    let (s0, s1) = match edge.strict_domain() {
        Ok(span) => span,
        Err(_) if closed => nc.domain(),
        Err(_) => return false,
    };
    let at = |f: f64| project(nc.evaluate((s1 - s0).mul_add(f, s0)));
    let t0 = at(0.0);
    // Forward (increasing-parameter) offset of `t` from the start, in [0, 2pi).
    let ahead = |t: f64| (t - t0).rem_euclid(TAU);
    let full_turn = || full_turn_direction(nc, s0, s1, project, eval);
    let span = if closed {
        full_turn()
    } else {
        let end = ahead(at(1.0));
        let mid = ahead(at(0.5));
        if end < 1e-12 {
            full_turn()
        } else if mid <= end {
            Some(end)
        } else {
            Some(end - TAU)
        }
    };
    let Some(span) = span else {
        return false;
    };
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let chunks = ((span.abs() / FRAC_PI_2).ceil() as usize).clamp(1, 8);
    #[allow(clippy::cast_precision_loss)]
    let dt = span / chunks as f64;
    for i in 0..chunks {
        #[allow(clippy::cast_precision_loss)]
        let a = dt.fma(i as f64, t0);
        accumulate_green_segment(moments, (a, a + dt), 16, dir_sign, eval, origin, e1, e2);
    }
    true
}

/// Accumulate one boundary segment's Green's-theorem contribution to the
/// region monomial moments with Gauss-Legendre quadrature.
///
/// `eval(u)` returns the curve point and its derivative `dP/du`; the
/// integrand for `M_ij` is `s^{i+1}/(i+1) · tʲ · t'(u)` with
/// `s = (P - origin)·e1`, `t = (P - origin)·e2`.
#[allow(clippy::too_many_arguments)]
fn accumulate_green_segment<F>(
    moments: &mut [f64; 10],
    range: (f64, f64),
    gauss_order: usize,
    dir_sign: f64,
    eval: F,
    origin: Point3,
    e1: Vec3,
    e2: Vec3,
) where
    F: Fn(f64) -> (Point3, Vec3),
{
    // Monomial exponents (i, j) matching the `Poly2` basis order.
    const EXPONENTS: [(i32, i32); 10] = [
        (0, 0),
        (1, 0),
        (0, 1),
        (2, 0),
        (1, 1),
        (0, 2),
        (3, 0),
        (2, 1),
        (1, 2),
        (0, 3),
    ];

    let scale = (range.1 - range.0) / 2.0;
    let mid = f64::midpoint(range.0, range.1);
    for gp in gauss_legendre_points(gauss_order) {
        let u = scale.fma(gp.x, mid);
        let (p, dp) = eval(u);
        let rel = p - origin;
        let s = rel.dot(e1);
        let t = rel.dot(e2);
        let dt_du = dp.dot(e2);
        let w = gp.w * scale * dir_sign * dt_du;
        for (k, &(i, j)) in EXPONENTS.iter().enumerate() {
            moments[k] += w * s.powi(i + 1) / f64::from(i + 1) * t.powi(j);
        }
    }
}

/// Newell normal of a wire's boundary, sampled densely enough that a wire
/// consisting of a single closed circle (one vertex) still determines its
/// plane. Returns `None` when the boundary is degenerate (collapsed to a
/// point or line) or contains an edge type the exact path does not handle.
///
/// The wire is walked in traversal order, exactly like
/// [`planar_wire_monomial_moments`] and [`crate::util::wire_polygon`]: each
/// edge emits the point the wire ARRIVES at (and, for an arc, the interior
/// samples that follow it), stopping one step short of the point it leaves
/// at, which the next edge supplies. Emitting `edge.start()` regardless of
/// traversal direction collapses any wire whose stored orientation flags
/// alternate — a four-line rectangle flagged `(fwd, rev, fwd, rev)` samples
/// as `A, B, B, A`, whose Newell normal is zero — and a zero normal here
/// rejects the exact path for the WHOLE face, holes included.
fn wire_newell_normal(
    topo: &Topology,
    wire_id: remus_topology::wire::WireId,
) -> Result<Option<Vec3>, CheckError> {
    /// Samples emitted per arc, enough that a wire of one closed circle
    /// (a single vertex) still spans its plane.
    const ARC_SAMPLES: usize = 4;

    let wire = topo.wire(wire_id)?;
    let mut pts: Vec<Point3> = Vec::new();
    let mut prev_end: Option<remus_topology::vertex::VertexId> = None;
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge())?;
        let start_vid = edge.start();
        let end_vid = edge.end();
        let forward = match prev_end {
            Some(pe) if start_vid == pe && end_vid != pe => true,
            Some(pe) if end_vid == pe && start_vid != pe => false,
            // A closed edge has no positional direction; retain its flag.
            _ if start_vid == end_vid => oe.is_forward(),
            // Assembly refinement can leave coincident endpoints with
            // distinct IDs. Match the polygon path's positional fallback.
            _ => match prev_end {
                Some(previous_end) => {
                    let last = topo.vertex(previous_end)?.point();
                    let start = topo.vertex(start_vid)?.point();
                    let end = topo.vertex(end_vid)?.point();
                    (start - last).length_squared() <= (end - last).length_squared()
                }
                None => oe.is_forward(),
            },
        };
        prev_end = Some(if forward { end_vid } else { start_vid });

        let start = topo.vertex(start_vid)?.point();
        let end = topo.vertex(end_vid)?.point();
        match edge.curve() {
            EdgeCurve::Line => pts.push(if forward { start } else { end }),
            EdgeCurve::Circle(c) => {
                let (t0, t1) = edge
                    .strict_domain()
                    .map_err(crate::error::edge_domain_validation)?;
                let (from, to) = if forward { (t0, t1) } else { (t1, t0) };
                for k in 0..ARC_SAMPLES {
                    let f = k as f64 / ARC_SAMPLES as f64;
                    pts.push(c.evaluate((to - from).fma(f, from)));
                }
            }
            EdgeCurve::Ellipse(c) => {
                let (t0, t1) = edge
                    .strict_domain()
                    .map_err(crate::error::edge_domain_validation)?;
                let (from, to) = if forward { (t0, t1) } else { (t1, t0) };
                for k in 0..ARC_SAMPLES {
                    let f = k as f64 / ARC_SAMPLES as f64;
                    pts.push(c.evaluate((to - from).fma(f, from)));
                }
            }
            EdgeCurve::Parabola(p) => {
                let (t0, t1) = edge
                    .strict_domain()
                    .map_err(crate::error::edge_domain_validation)?;
                let (from, to) = if forward { (t0, t1) } else { (t1, t0) };
                for k in 0..ARC_SAMPLES {
                    let f = k as f64 / ARC_SAMPLES as f64;
                    pts.push(p.evaluate((to - from).fma(f, from)));
                }
            }
            EdgeCurve::Hyperbola(h) => {
                let (t0, t1) = edge
                    .strict_domain()
                    .map_err(crate::error::edge_domain_validation)?;
                let (from, to) = if forward { (t0, t1) } else { (t1, t0) };
                for k in 0..ARC_SAMPLES {
                    let f = k as f64 / ARC_SAMPLES as f64;
                    pts.push(h.evaluate((to - from).fma(f, from)));
                }
            }
            EdgeCurve::NurbsCurve(nc) => {
                // Every NURBS edge has a Green rule now (exact, recognized,
                // or adaptive and self-certified); a span the adaptive rule
                // cannot certify refuses in `planar_wire_monomial_moments`.
                // Unused carrier spans need not lie in the trimmed face's
                // plane. Determine the frame from the authoritative trim.
                let traversal_start = topo.vertex(if forward { start_vid } else { end_vid })?;
                let (from, to) = oriented_nurbs_trim(nc, edge, traversal_start.point())?;
                for k in 0..ARC_SAMPLES {
                    let f = k as f64 / ARC_SAMPLES as f64;
                    pts.push(nc.evaluate((to - from).fma(f, from)));
                }
            }
        }
    }
    if pts.len() < 3 {
        return Ok(None);
    }
    let (mut nx, mut ny, mut nz) = (0.0, 0.0, 0.0);
    for i in 0..pts.len() {
        let a = pts[i];
        let b = pts[(i + 1) % pts.len()];
        nx += (a.y() - b.y()) * (a.z() + b.z());
        ny += (a.z() - b.z()) * (a.x() + b.x());
        nz += (a.x() - b.x()) * (a.y() + b.y());
    }
    let n = Vec3::new(nx, ny, nz);
    if n.length() < 1e-12 {
        return Ok(None);
    }
    Ok(Some(n))
}

/// Exact planar-face integration via Green's-theorem boundary integrals.
///
/// Returns `Ok(None)` when any wire contains an edge type the exact path
/// does not handle, or when the boundary is too
/// degenerate to determine its plane; the caller then falls back to the
/// chord-polygon fan path for the whole face. Returns
/// [`CheckError::UndecidedLoopNesting`] when the inner loops' nesting cannot
/// be certified: the fan path would read the same nesting.
fn integrate_planar_face_exact(
    topo: &Topology,
    face_id: FaceId,
    normal: Vec3,
    reference: Point3,
) -> Result<Option<FaceContribution>, CheckError> {
    let face = topo.face(face_id)?;
    let outer_wire = face.outer_wire();
    let inner: Vec<_> = face.inner_wires().to_vec();

    // Usually anchor the frame at the first boundary vertex. A closed
    // circle's seam can lie off its plane within its vertex tolerance, so
    // use the circle's centre when the displacement exceeds roundoff. The frame's
    // normal is derived from the boundary geometry itself (Newell), NOT the
    // face's stored plane normal: a malformed face whose stored normal is
    // inconsistent with its boundary would otherwise project to a collapsed
    // (zero-area) region, where the chord-polygon fan path still measures
    // the true geometric area. The flux terms below keep using the passed
    // `normal`, exactly like the fan path.
    let wire = topo.wire(outer_wire)?;
    let Some(first_edge) = wire.edges().first() else {
        return Ok(None);
    };
    let first_edge = topo.edge(first_edge.edge())?;
    let mut origin = topo.vertex(first_edge.start())?.point();
    if let EdgeCurve::Circle(circle) = first_edge.curve()
        && first_edge.is_closed()
        && wire.edges().len() == 1
    {
        let scale = origin
            .0
            .iter()
            .fold(circle.radius(), |scale, value| scale.max(value.abs()));
        let offset = origin - circle.center();
        let normal = circle.u_axis().cross(circle.v_axis());
        if offset.dot(normal).abs() > 32.0 * f64::EPSILON * scale {
            origin = circle.center();
        }
    }
    let Some(boundary_normal) = wire_newell_normal(topo, outer_wire)? else {
        return Ok(None);
    };
    let Ok(frame) = remus_math::frame::Frame3::from_normal(origin, boundary_normal) else {
        return Ok(None);
    };
    let (e1, e2) = (frame.x, frame.y);

    let Some(mut moments) = planar_wire_monomial_moments(topo, outer_wire, origin, e1, e2)? else {
        return Ok(None);
    };
    let mut holes = Vec::with_capacity(inner.len());
    for &wid in &inner {
        let Some(hole) = planar_wire_monomial_moments(topo, wid, origin, e1, e2)? else {
            return Ok(None);
        };
        holes.push(hole);
    }
    // Nested inner wires alternate void and material: an island inside a
    // hole is added back, a hole inside that island subtracted again. The
    // nesting is read off the same edge trims these moments integrate. A
    // certified flat or invalid face subtracts every inner wire in order; an
    // undecided one is refused, never guessed.
    match planar_inner_nesting(topo, face_id, holes.len()) {
        InnerLoopNesting::Nested(depths) => {
            for (hole, &depth) in holes.iter().zip(&depths) {
                if depth % 2 == 0 {
                    for k in 0..10 {
                        moments[k] -= hole[k];
                    }
                } else {
                    for k in 0..10 {
                        moments[k] += hole[k];
                    }
                }
            }
        }
        InnerLoopNesting::Flat | InnerLoopNesting::Invalid => {
            for hole in &holes {
                for k in 0..10 {
                    moments[k] -= hole[k];
                }
            }
        }
        InnerLoopNesting::Undecided(reason) => {
            return Err(CheckError::UndecidedLoopNesting(reason));
        }
    }

    // Linear forms of the coordinates about `reference` in the in-plane
    // basis: x − reference.x = (origin − reference).x + e1.x·s + e2.x·t, etc.
    // The monomial moments above are already local to the face.
    let anchor = origin - reference;
    let lx = [anchor.x(), e1.x(), e2.x()];
    let ly = [anchor.y(), e1.y(), e2.y()];
    let lz = [anchor.z(), e1.z(), e2.z()];
    let lin = |l: [f64; 3]| -> Poly2 {
        let mut p = [0.0; 10];
        p[0] = l[0];
        p[1] = l[1];
        p[2] = l[2];
        p
    };
    let (px, py, pz) = (lin(lx), lin(ly), lin(lz));
    let x2 = poly2_mul_linear(&px, lx);
    let y2 = poly2_mul_linear(&py, ly);
    let z2 = poly2_mul_linear(&pz, lz);
    let ig = |p: &Poly2| poly2_integrate(p, &moments);

    let area = moments[0];
    let (ix, iy, iz) = (ig(&px), ig(&py), ig(&pz));
    Ok(Some(FaceContribution {
        area,
        volume: (normal.x() * ix + normal.y() * iy + normal.z() * iz) / 3.0,
        volume_moment_x: 0.5 * normal.x() * ig(&x2),
        volume_moment_y: 0.5 * normal.y() * ig(&y2),
        volume_moment_z: 0.5 * normal.z() * ig(&z2),
        volume_second_x: normal.x() * ig(&poly2_mul_linear(&x2, lx)) / 3.0,
        volume_second_y: normal.y() * ig(&poly2_mul_linear(&y2, ly)) / 3.0,
        volume_second_z: normal.z() * ig(&poly2_mul_linear(&z2, lz)) / 3.0,
        volume_product_xy: 0.5 * normal.x() * ig(&poly2_mul_linear(&x2, ly)),
        volume_product_xz: 0.5 * normal.x() * ig(&poly2_mul_linear(&x2, lz)),
        volume_product_yz: 0.5 * normal.y() * ig(&poly2_mul_linear(&y2, lz)),
        centroid_x: ix,
        centroid_y: iy,
        centroid_z: iz,
    }))
}

/// Exact normal of the latest fixed-u run in one cylindrical integration.
#[derive(Default)]
struct CylinderRowNormal {
    cached: Option<(u64, Vec3, f64)>,
}

impl CylinderRowNormal {
    #[inline]
    fn normal(&mut self, u: f64, du: Vec3, dv: Vec3) -> (Vec3, f64) {
        if let Some((bits, normal, length)) = self.cached
            && bits == u.to_bits()
            && u.is_finite()
        {
            return (normal, length);
        }
        let (normal, length) = sample_normal(du, dv);
        self.cached = Some((u.to_bits(), normal, length));
        (normal, length)
    }
}

impl CylinderRowNormal {
    /// Accumulate a trimmed cylinder row if all its abscissae have the
    /// same rounded density. Area and normal depend only on u. Higher
    /// moments need the individual positions even when density is constant.
    #[allow(clippy::too_many_arguments, clippy::cast_precision_loss)]
    fn add_window<S: ParametricSurface, const AREA_ONLY: bool>(
        &mut self,
        acc: &mut Accumulator,
        surface: &S,
        (u, u_weight, u_scale): (f64, f64, f64),
        (start, width, cells): (f64, f64, usize),
        gauss: &[GaussPoint],
        reference: Point3,
        scratch: &mut DerivativeScratch,
    ) -> bool {
        // Two endpoint evaluations cost more than they save on short rows.
        if (!AREA_ONLY && acc.moments == MomentRequest::Full) || cells * gauss.len() < 6 {
            return false;
        }
        let half = width / 2.0;
        let node = |cell: usize, x| half.fma(x, width.fma(cell as f64, start) + half);
        let first = node(0, gauss[0].x);
        let last = node(cells - 1, gauss[gauss.len() - 1].x);
        if !u.is_finite() || !first.is_finite() || !last.is_finite() || width < 0.0 {
            return false;
        }

        let (point, du, dv) = surface.point_and_partials_with_scratch(u, first, scratch);
        let (normal, length) = self.normal(u, du, dv);
        let density = if AREA_ONLY {
            0.0
        } else {
            let (end, _, _) = surface.point_and_partials_with_scratch(u, last, scratch);
            let Some(value) = Self::constant_density(point - reference, end - reference, normal)
            else {
                return false;
            };
            value
        };
        // For constant density the whole list of rounded increments repeats in
        // every axial cell. Replay it without regrouping a single addition.
        #[cfg(not(target_arch = "wasm32"))]
        if !AREA_ONLY && cells > 1 {
            let mut terms =
                [(0.0, 0.0, Vec3::new(0.0, 0.0, 0.0)); remus_math::quadrature::MAX_ORDER];
            let terms = &mut terms[..gauss.len()];
            for (term, gp) in terms.iter_mut().zip(gauss) {
                let weight = u_weight * gp.w * u_scale * half;
                *term = (weight * length, weight * density / 3.0, normal * weight);
            }
            for _ in 0..cells {
                for &(area, volume, flux) in terms.iter() {
                    acc.area += area;
                    acc.vol += volume;
                    acc.nx += flux.x();
                    acc.ny += flux.y();
                    acc.nz += flux.z();
                }
            }
            return true;
        }
        for _ in 0..cells {
            for gp in gauss {
                let weight = u_weight * gp.w * u_scale * half;
                acc.area += weight * length;
                if !AREA_ONLY {
                    acc.add_volume_and_flux(density, normal, weight);
                }
            }
        }
        true
    }

    /// At fixed u each cylinder coordinate is monotone in v. Choose the
    /// extreme corners in dot-product order. Multiplication, rounded
    /// addition and fused multiply-add are monotone in their addends, so
    /// equal finite corner values enclose every rounded sample. Reject zero
    /// because the two signs of zero compare equal.
    fn constant_density(mut low: Vec3, mut high: Vec3, normal: Vec3) -> Option<f64> {
        for axis in 0..3 {
            let n = normal.0[axis];
            if !n.is_finite() || !low.0[axis].is_finite() || !high.0[axis].is_finite() {
                return None;
            }
            if (low.0[axis] > high.0[axis]) != n.is_sign_negative() {
                std::mem::swap(&mut low.0[axis], &mut high.0[axis]);
            }
        }
        let density = low.dot(normal);
        (density.is_finite() && density != 0.0 && density.to_bits() == high.dot(normal).to_bits())
            .then_some(density)
    }

    #[inline]
    fn add<S: ParametricSurface + ?Sized, const AREA_ONLY: bool>(
        &mut self,
        acc: &mut Accumulator,
        surface: &S,
        (u, v, w): (f64, f64, f64),
        reference: Point3,
        scratch: &mut DerivativeScratch,
    ) {
        let (p, du, dv, _, _) = surface.span_hinted_point_and_partials_with_scratch(u, v, scratch);
        let (normal, length) = self.normal(u, du, dv);
        acc.add_normal_sample::<AREA_ONLY>(p, normal, length, w, reference);
    }
}

#[cfg(test)]
std::thread_local! {
    static ADAPTIVE_RECTANGLES: Cell<usize> = const { Cell::new(0) };
    static NORMAL_EVALUATIONS: Cell<usize> = const { Cell::new(0) };
    static REUSED_AXIAL_SPANS: Cell<usize> = const { Cell::new(0) };
}

/// Original unnormalized cross product and Jacobian length, without regrouping.
#[inline]
fn sample_normal(du: Vec3, dv: Vec3) -> (Vec3, f64) {
    #[cfg(test)]
    NORMAL_EVALUATIONS.with(|count| count.set(count.get() + 1));
    let normal = Vec3::new(
        du.y() * dv.z() - du.z() * dv.y(),
        du.z() * dv.x() - du.x() * dv.z(),
        du.x() * dv.y() - du.y() * dv.x(),
    );
    (normal, normal.length())
}

/// Expand identical contribution arithmetic into both sample paths, keeping
/// the ordinary native sample's original inlining boundary.
macro_rules! accumulate_normal {
    ($acc:ident, $point:ident, $n:ident, $n_len:ident, $w:ident, $reference:ident, $area_only:ident) => {
        $acc.area += $w * $n_len;

        if $area_only {
            // The error-controlled rule's bounds, out of line so the fixed
            // rule's sample path stays as small as it was.
            if $acc.bounds {
                $acc.record_area_bound($n_len, $w);
            }
            return;
        }
        let p = $point - $reference;
        if $acc.bounds {
            $acc.record_bounds($point, p, $n, $n_len, $w);
        }

        // Volume: (1/3) P dot N (unnormalized N includes Jacobian)
        $acc.add_volume_and_flux(p.dot($n), $n, $w);

        // A strict orientation probe needs no centroid or inertia moments.
        // Keep area, volume and flux arithmetic above identical to the full
        // fixed rule so cold readings and reference/translation reuse agree.
        if $acc.moments != MomentRequest::Full {
            return;
        }

        // Volume moments via divergence theorem:
        // CoM_x = (1/2V) surface_integral(x^2 * n_x dA)
        // n already includes Jacobian, so n.x() = N_x * |J|
        $acc.mx += $w * 0.5 * p.x() * p.x() * $n.x();
        $acc.my += $w * 0.5 * p.y() * p.y() * $n.y();
        $acc.mz += $w * 0.5 * p.z() * p.z() * $n.z();

        $acc.qxx += $w * p.x().powi(3) * $n.x() / 3.0;
        $acc.qyy += $w * p.y().powi(3) * $n.y() / 3.0;
        $acc.qzz += $w * p.z().powi(3) * $n.z() / 3.0;
        $acc.qxy += $w * 0.5 * p.x().powi(2) * p.y() * $n.x();
        $acc.qxz += $w * 0.5 * p.x().powi(2) * p.z() * $n.x();
        $acc.qyz += $w * 0.5 * p.y().powi(2) * p.z() * $n.y();

        $acc.cx += $w * p.x() * $n_len;
        $acc.cy += $w * p.y() * $n_len;
        $acc.cz += $w * p.z() * $n_len;
    };
}

/// Whether any component of `v` is subnormal.
fn has_subnormal(v: Vec3) -> bool {
    v.0.iter().any(|c| c.is_subnormal())
}

/// Running totals of a face's contribution over quadrature abscissae.
#[derive(Clone, Default)]
struct Accumulator {
    /// Components required from the fixed-rule samples.
    moments: MomentRequest,
    area: f64,
    vol: f64,
    mx: f64,
    my: f64,
    mz: f64,
    qxx: f64,
    qyy: f64,
    qzz: f64,
    qxy: f64,
    qxz: f64,
    qyz: f64,
    cx: f64,
    cy: f64,
    cz: f64,
    /// Vector area `Σ w · (S_u × S_v)`: the samples' own `∫ n dA`, which the
    /// volume term `(1/3) Σ w (P − R) · n` is affine in. Kept outside
    /// [`FaceContribution`]; the fixed rule reports it through
    /// `IntegrationRule::flux`.
    nx: f64,
    ny: f64,
    nz: f64,
    /// Whether the samples also record the row magnitude bounds below, for
    /// the error-controlled rule (`error_control`). Off on every other path.
    bounds: bool,
    /// The largest `|p − R|` among samples whose square is not a normal
    /// number, by a scaled norm.
    bound_p: f64,
    /// The largest `|p − R|²` among the other samples.
    bound_p2: f64,
    /// `Σ |w| |n|`.
    bound_n: f64,
    /// The caller's reference on the error-controlled rule's readings that
    /// are not area-only, which refine about a point of the face (`R₀`, the
    /// reference the sums above are taken about). `None` on every other
    /// path.
    out_reference: Option<Point3>,
    /// The reading the caller asked for, about [`Self::out_reference`]:
    /// `vol`, `mx`, `my`, `mz`, `qxx`, `qyy`, `qzz`, `qxy`, `qxz`, `qyz`,
    /// `cx`, `cy`, `cz`, each sample added by the fixed rule's own
    /// expressions (area and vector area do not depend on the reference).
    /// Only the sums above decide the refinement.
    out: [f64; 13],
    /// The weight of the row a sample of [`Self::out`] lies on (its
    /// Kronrod weight times the cell's half width), folded into the sample
    /// as the fixed rule folds its `u` weight.
    out_weight: f64,
    /// Whether a sample's offset from [`Self::out_reference`] had a
    /// subnormal component, whose products [`Self::out`] may have lost.
    out_subnormal: bool,
}

impl Accumulator {
    #[inline]
    fn add_volume_and_flux(&mut self, density: f64, normal: Vec3, weight: f64) {
        self.vol += weight * density / 3.0;
        self.nx += weight * normal.x();
        self.ny += weight * normal.y();
        self.nz += weight * normal.z();
    }

    /// Add every sum of `other`, a reading of more of the same face.
    fn absorb(&mut self, other: &Self) {
        self.area += other.area;
        self.vol += other.vol;
        self.mx += other.mx;
        self.my += other.my;
        self.mz += other.mz;
        self.qxx += other.qxx;
        self.qyy += other.qyy;
        self.qzz += other.qzz;
        self.qxy += other.qxy;
        self.qxz += other.qxz;
        self.qyz += other.qyz;
        self.cx += other.cx;
        self.cy += other.cy;
        self.cz += other.cz;
        self.nx += other.nx;
        self.ny += other.ny;
        self.nz += other.nz;
        for (sum, term) in self.out.iter_mut().zip(other.out) {
            *sum += term;
        }
        self.out_subnormal |= other.out_subnormal;
    }

    /// Add one abscissa's contribution, weighted by `w` (which already carries
    /// the map from the reference interval to the patch), with every
    /// positional integrand taken about `reference`.
    ///
    /// `scratch` is thread-local reuse storage for the NURBS derivative
    /// solve; other surfaces ignore it. Callers must not share one scratch
    /// across threads.
    // Measured: left to the compiler, the per-sample call stays out of
    // line in the fixed rule's row loop, which cost a helical gear's
    // cylinder faces a tenth of their reading.
    #[allow(clippy::inline_always)]
    #[inline(always)]
    fn add<S: ParametricSurface + ?Sized, const AREA_ONLY: bool>(
        &mut self,
        surface: &S,
        u: f64,
        v: f64,
        w: f64,
        reference: Point3,
        scratch: &mut DerivativeScratch,
    ) {
        // One solve for position and both partials (a NURBS surface would
        // otherwise run a full evaluation plus the derivative solve per
        // Gauss point). The span-hinted path verifies the previous spans
        // before trusting them, so analytic surfaces (whose default ignores
        // the hint) and NURBS faces alike get exactly the unhinted answer.
        let (p, du, dv, _, _) = surface.span_hinted_point_and_partials_with_scratch(u, v, scratch);
        self.add_sample::<AREA_ONLY>(p, du, dv, w, reference);
    }

    /// Record a signed-volume sample in the error-controlled rule's bounds,
    /// its normal's length taken without overflow.
    #[inline(never)]
    fn record_volume_bounds(&mut self, point: Point3, p: Vec3, n: Vec3, w: f64) {
        self.track_offset(p);
        self.bound_n += w.abs() * error_control::scaled_length(n);
        if let Some(reference) = self.out_reference {
            let p = point - reference;
            self.out_subnormal |= has_subnormal(p);
            self.out[0] += w * self.out_weight * p.dot(n) / 3.0;
        }
    }

    /// Record an area-only sample in the error-controlled rule's bounds.
    #[inline(never)]
    fn record_area_bound(&mut self, n_len: f64, w: f64) {
        self.bound_n += w.abs() * n_len;
    }

    /// Record a sample at `point` (`p` from the refinement's reference) in
    /// the error-controlled rule's bounds and, where it reads for a caller's
    /// reference, in [`Self::out`].
    #[inline(never)]
    fn record_bounds(&mut self, point: Point3, p: Vec3, n: Vec3, n_len: f64, w: f64) {
        self.bound_n += w.abs() * n_len;
        self.track_offset(p);
        let Some(reference) = self.out_reference else {
            return;
        };
        // The fixed rule's expressions (`accumulate_normal`), every one of
        // them whatever the request, so a volume-only reading takes a full
        // reading's volume bit for bit.
        let p = point - reference;
        self.out_subnormal |= has_subnormal(p);
        let w = w * self.out_weight;
        let out = &mut self.out;
        out[0] += w * p.dot(n) / 3.0;
        out[1] += w * 0.5 * p.x() * p.x() * n.x();
        out[2] += w * 0.5 * p.y() * p.y() * n.y();
        out[3] += w * 0.5 * p.z() * p.z() * n.z();
        out[4] += w * p.x().powi(3) * n.x() / 3.0;
        out[5] += w * p.y().powi(3) * n.y() / 3.0;
        out[6] += w * p.z().powi(3) * n.z() / 3.0;
        out[7] += w * 0.5 * p.x().powi(2) * p.y() * n.x();
        out[8] += w * 0.5 * p.x().powi(2) * p.z() * n.x();
        out[9] += w * 0.5 * p.y().powi(2) * p.z() * n.y();
        out[10] += w * p.x() * n_len;
        out[11] += w * p.y() * n_len;
        out[12] += w * p.z() * n_len;
    }

    /// [`Self::add`] for an abscissa whose position and partials are already
    /// solved.
    // Measured, as for `add`: every rule's sample path.
    #[allow(clippy::inline_always)]
    #[inline(always)]
    fn add_sample<const AREA_ONLY: bool>(
        &mut self,
        p: Point3,
        du: Vec3,
        dv: Vec3,
        w: f64,
        reference: Point3,
    ) {
        #[cfg(test)]
        NORMAL_EVALUATIONS.with(|count| count.set(count.get() + 1));
        let n = Vec3::new(
            du.y() * dv.z() - du.z() * dv.y(),
            du.z() * dv.x() - du.x() * dv.z(),
            du.x() * dv.y() - du.y() * dv.x(),
        );
        if !AREA_ONLY && self.moments == MomentRequest::SignedVolume {
            // Same volume term and order as accumulate_normal; the caller
            // does not consume a Jacobian length, vector area or moments.
            self.vol += w * (p - reference).dot(n) / 3.0;
            if self.bounds {
                self.record_volume_bounds(p, p - reference, n, w);
            }
            return;
        }
        let n_len = n.length();
        accumulate_normal!(self, p, n, n_len, w, reference, AREA_ONLY);
    }

    /// Same accumulation expressions and order, with an already solved normal.
    #[inline]
    fn add_normal_sample<const AREA_ONLY: bool>(
        &mut self,
        p: Point3,
        n: Vec3,
        n_len: f64,
        w: f64,
        reference: Point3,
    ) {
        accumulate_normal!(self, p, n, n_len, w, reference, AREA_ONLY);
    }

    /// The vector area accumulated so far, with the face's orientation sign
    /// applied the way [`Self::finish`] applies it to the volume.
    fn flux(&self, sign: f64) -> Vec3 {
        Vec3::new(self.nx * sign, self.ny * sign, self.nz * sign)
    }

    // Share the final orientation step across browser quadrature rules.
    #[cfg_attr(target_arch = "wasm32", inline(never))]
    fn finish(&self, sign: f64) -> FaceContribution {
        FaceContribution {
            area: self.area,
            volume: self.vol * sign,
            volume_moment_x: self.mx * sign,
            volume_moment_y: self.my * sign,
            volume_moment_z: self.mz * sign,
            volume_second_x: self.qxx * sign,
            volume_second_y: self.qyy * sign,
            volume_second_z: self.qzz * sign,
            volume_product_xy: self.qxy * sign,
            volume_product_xz: self.qxz * sign,
            volume_product_yz: self.qyz * sign,
            centroid_x: self.cx,
            centroid_y: self.cy,
            centroid_z: self.cz,
        }
    }
}

/// Composite quadrature tiles a domain axis into patches no larger than ~PI/4
/// so one Gauss rule resolves curved and periodic integrands. A single patch
/// over a torus's full 2*PI period in both u and v under-resolves it (~0.5%
/// error); several patches per period converge to machine precision. The patch
/// count is capped so a long *linear* axis (e.g. a tall cylinder/cone whose v
/// is axial distance) cannot make integration cost scale with model size — its
/// integrand is low-degree, so a bounded number of patches stays exact. Angular
/// axes never exceed 2*PI (= 8 patches), well under the cap.
const MAX_PATCHES: usize = 16;

/// Fraction of each axis of a NURBS carrier's domain by which a chorded iso
/// edge's vertex may project away from the parameter its side gives it. The
/// trim projections converge to 1e-7 in space, far inside this; a vertex
/// whose projection is ambiguous (a pole) lands a whole side away.
const ISO_EDGE_PARAMETER_TOLERANCE: f64 = 1e-6;

/// `u` cells per knot span, up to [`TRIM_SAMPLES`] in all, that an
/// iso-bounded NURBS face or full-turn band integrated as its whole rectangle
/// is cut into at least.
///
/// The trimmed rule it replaces broke `u` at each of the outline's
/// [`TRIM_SAMPLES`] samples per curved side, which cut a carrier of up to 32
/// spans several times per span. The fixed tiling alone holds an axis to
/// [`MAX_PATCHES`] cells, one per span past 16: on the 37-span zigzag wall of
/// `regress_nurbs_knot_aligned_quadrature` that read the area 9.9e-9 off its
/// closed form, 3.7e-12 at two cells per span, inside its 1e-12 bound from
/// three. Four keeps a margin; the cap keeps a carrier of many short spans
/// (a worm's 176-span flank) at one cell per span, as its outline did.
const ISO_BOUNDED_U_CELLS_PER_SPAN: usize = 4;

/// Patches per knot span on a NURBS axis.
///
/// A knot span is one polynomial (here rational) piece of the surface, so it is
/// the natural quadrature cell: the integrand is smooth inside one and only
/// finitely differentiable across the join. Subdividing each piece converges
/// cleanly — measured on the single-span ruled parabolic wall of
/// `conic_prism_closed_form`, relative area error against its closed form:
///
///   2 per span  8.5e-7    6 per span  7.4e-11
///   4 per span  2.2e-9    8 per span  2.1e-12
///
/// identical at 1x, 1000x and 0.001x in every row. Eight is taken: it is three
/// orders past what any consumer needs. A window holding interior knots is
/// tiled by `integrate_knot_aligned` instead, cut at every knot, since past
/// [`MAX_PATCHES`] uniform patches would straddle the knots.
const PATCHES_PER_KNOT_SPAN: usize = 8;

/// The parameter-space length of one quadrature patch, per axis.
///
/// This is what makes a patch count dimensionless. Dividing a span by an
/// ABSOLUTE constant is only meaningful when the parameter is an angle, because
/// radians are dimensionless. A NURBS knot vector carries whatever units its
/// control points were built in, so the same surface, uniformly scaled, would
/// otherwise be tiled into a different number of patches purely because of
/// model size — and return a different area with no error and no warning.
#[derive(Clone, Copy)]
struct PatchScale {
    u: f64,
    v: f64,
}

impl PatchScale {
    /// Both axes measured in radians.
    ///
    /// PI/4 keeps eight patches per full turn. A quadric's non-angular axis
    /// (a cylinder's or cone's axial `v`) is deliberately measured the same
    /// way: its integrands are low-degree polynomials in `v`, exact under one
    /// Gauss rule at any patch count, so the tiling there affects cost only and
    /// the historical density is kept.
    const ANGULAR: Self = Self {
        u: std::f64::consts::FRAC_PI_4,
        v: std::f64::consts::FRAC_PI_4,
    };
}

/// Patch scale for a NURBS axis: one knot span, subdivided.
///
/// Expressed as a fraction of the axis's own domain, so it carries the same
/// units the span does and their ratio is a pure number. A surface and its
/// uniform scaling get identical patch counts.
fn knot_axis_patch_scale(knots: &[f64], domain: (f64, f64)) -> f64 {
    let extent = (domain.1 - domain.0).abs();
    if !extent.is_finite() || extent <= 0.0 {
        return std::f64::consts::FRAC_PI_4;
    }
    // Distinct knot values strictly inside the domain split it into spans;
    // repeated knots (which only lower continuity) must not each count.
    let eps = extent * 1e-12;
    let mut spans = 1usize;
    let mut last = f64::NEG_INFINITY;
    for &k in knots {
        if k > domain.0 + eps && k < domain.1 - eps && (k - last).abs() > eps {
            spans += 1;
            last = k;
        }
    }
    extent / (spans * PATCHES_PER_KNOT_SPAN) as f64
}

/// Number of patches an axis of the given span is tiled into.
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
#[cfg_attr(target_arch = "wasm32", inline(never))]
fn patch_count(span: f64, scale: f64) -> usize {
    ((span.abs() / scale).ceil() as usize).clamp(1, MAX_PATCHES)
}

/// Distinct knot values strictly inside `range`, sorted.
fn interior_knots(knots: &[f64], range: (f64, f64)) -> Vec<f64> {
    let (lo, hi) = if range.0 <= range.1 {
        range
    } else {
        (range.1, range.0)
    };
    let mut inside: Vec<f64> = knots
        .iter()
        .copied()
        .filter(|&k| k.is_finite() && k > lo && k < hi)
        .collect();
    inside.compact_sort_by(f64::total_cmp);
    inside.dedup();
    inside
}

/// Axial sample positions for a repeated trim span. The quadrature order
/// and patch scale are fixed for one integration. An isolated span uses the
/// scalar loop without filling the buffer.
#[derive(Default)]
struct RepeatedSpanNodes {
    previous: Option<(u64, u64)>,
    nodes: Vec<(f64, f64)>,
}

impl RepeatedSpanNodes {
    #[allow(clippy::cast_precision_loss)]
    fn repeated(
        &mut self,
        span: (f64, f64),
        patches: usize,
        width: f64,
        gauss: &[GaussPoint],
    ) -> Option<&[(f64, f64)]> {
        let key = (span.0.to_bits(), span.1.to_bits());
        if self.previous.replace(key) != Some(key) {
            self.nodes.clear();
            return None;
        }
        if self.nodes.is_empty() {
            let scale = width / 2.0;
            for i in 0..patches {
                let mid = width.fma(i as f64, span.0) + scale;
                for point in gauss {
                    self.nodes.push((scale.fma(point.x, mid), point.w));
                }
            }
        }
        Some(&self.nodes)
    }
}

/// The sampled guard of a cylinder boundary reading consumes only area and
/// signed volume. At fixed longitude the normal, Jacobian and Gauss weights
/// repeat across the axial cells. Keep the two sums in sample order, even
/// when the rounded density also repeats.
#[cfg(not(target_arch = "wasm32"))]
#[allow(clippy::cast_precision_loss, clippy::too_many_arguments)]
fn cylinder_guard_window(
    normals: &mut CylinderRowNormal,
    acc: &mut Accumulator,
    surface: &remus_math::surfaces::CylindricalSurface,
    (u, weight, scale): (f64, f64, f64),
    (start, width, cells): (f64, f64, usize),
    gauss: &[GaussPoint],
    reference: Point3,
    scratch: &mut DerivativeScratch,
) -> bool {
    // Use the ordinary cached row for short spans, as in add_window.
    if cells * gauss.len() < 6 {
        return false;
    }
    let half = width / 2.0;
    let mid = |i: usize| width.fma(i as f64, start) + half;
    let first = half.fma(gauss[0].x, mid(0));
    let last = half.fma(gauss[gauss.len() - 1].x, mid(cells - 1));
    if !u.is_finite() || !first.is_finite() || !last.is_finite() || width < 0.0 {
        return false;
    }
    let (point, du, dv) = surface.point_and_partials_with_scratch(u, first, scratch);
    let (normal, length) = normals.normal(u, du, dv);
    let (sin, cos) = scratch.sin_cos_u(u);
    let offset = |v| surface.point_and_normal_trig(sin, cos, v).0 - reference;
    let mut terms = [(0.0, 0.0); remus_math::quadrature::MAX_ORDER];
    let terms = &mut terms[..gauss.len()];
    let weights = || gauss.iter().map(|gp| weight * gp.w * scale * half);
    if let Some(density) =
        CylinderRowNormal::constant_density(point - reference, offset(last), normal)
    {
        for (term, w) in terms.iter_mut().zip(weights()) {
            *term = (w * length, w * density / 3.0);
        }
        for _ in 0..cells {
            for &(area, volume) in terms.iter() {
                acc.area += area;
                acc.vol += volume;
            }
        }
    } else {
        // An oblique axis can change the rounded dot product at every
        // node. Form the point on the original carrier before subtracting
        // the reference, without translating the carrier or regrouping.
        for (term, w) in terms.iter_mut().zip(weights()) {
            *term = (w * length, w);
        }
        for i in 0..cells {
            let middle = mid(i);
            for (&(area, w), gp) in terms.iter().zip(gauss) {
                let p = offset(half.fma(gp.x, middle));
                acc.area += area;
                acc.vol += w * p.dot(normal) / 3.0;
            }
        }
    }
    true
}

/// Consecutive longitudes of a spherical polygon often span the same
/// latitudes. Keep one window of Gauss weights and trigonometric values.
/// Key the exact inputs to the node calculation, including signed zeros.
/// The order is fixed for the lifetime of this table (one integration).
#[cfg(not(target_arch = "wasm32"))]
#[derive(Default)]
struct LatitudeNodes {
    window: Option<(u64, u64, usize)>,
    nodes: Vec<(f64, f64, f64)>,
}

#[cfg(not(target_arch = "wasm32"))]
impl LatitudeNodes {
    fn add_window<const AREA_ONLY: bool>(
        &mut self,
        acc: &mut Accumulator,
        sphere: &remus_math::surfaces::SphericalSurface,
        (u, weight, scale): (f64, f64, f64),
        (start, width, cells): (f64, f64, usize),
        gauss: &[GaussPoint],
        reference: Point3,
    ) -> bool {
        let key = (start.to_bits(), width.to_bits(), cells);
        if self.window.replace(key) != Some(key) {
            self.nodes.clear();
            return false;
        }
        let half = width / 2.0;
        if self.nodes.is_empty() {
            for i in 0..cells {
                let mid = width.fma(i as f64, start) + half;
                for gp in gauss {
                    let (sin, cos) = half.fma(gp.x, mid).sin_cos();
                    self.nodes.push((sin, cos, gp.w));
                }
            }
        }
        let (su, cu) = u.sin_cos();
        let (x, y, z) = (sphere.x_axis(), sphere.y_axis(), sphere.z_axis());
        let r = sphere.radius();
        for &(sv, cv, w) in &self.nodes {
            let (p, _) = sphere.point_and_normal_trig(su, cu, sv, cv);
            // Match SphericalSurface's partials, including multiplication
            // order. The analytic unit normal would round differently.
            let du = x * (-r * cv * su) + y * (r * cv * cu);
            let dv = x * (-r * sv * cu) + y * (-r * sv * su) + z * (r * cv);
            acc.add_sample::<AREA_ONLY>(p, du, dv, weight * w * scale * half, reference);
        }
        true
    }
}

/// Static sample expansion keeps the ordinary loop's original direct call.
macro_rules! quadrature_sample {
    // The browser shares the rectangular adaptive integrator for the other
    // surfaces. Keep the cylinder concrete so its Gauss loop can reuse the
    // row geometry without a virtual call at every node.
    (fresh; adaptive $surface:ident) => {{
        #[cfg(target_arch = "wasm32")]
        let carrier = $surface as &dyn ParametricSurface;
        #[cfg(not(target_arch = "wasm32"))]
        let carrier = $surface;
        carrier
    }};
    (cylinder; adaptive $surface:ident) => { $surface };
    (guard; window $nodes:ident, $area:ident, $($args:expr),+) => {
        cylinder_guard_window(&mut $nodes, $($args),+)
    };
    (guard; $($args:tt)*) => { quadrature_sample!(cylinder; $($args)*) };
    (sphere; init $nodes:ident) => {
        let mut $nodes = LatitudeNodes::default();
    };
    (sphere; window $nodes:ident, $area:ident, $acc:expr, $surface:expr,
        $row:expr, $window:expr, $gauss:expr, $reference:expr, $scratch:expr) => {
        $nodes.add_window::<$area>($acc, $surface, $row, $window, $gauss, $reference)
    };
    (sphere; $($args:tt)*) => { quadrature_sample!(fresh; $($args)*) };
    (fresh; window $($args:tt)*) => { false };
    (cylinder; window $row:ident, $area:ident, $($args:expr),+) => {
        $row.add_window::<_, $area>($($args),+)
    };
    (fresh; reuse_axial_spans) => {
        false
    };
    (cylinder; reuse_axial_spans) => {
        true
    };
    (fresh; init $normals:ident) => {};
    (cylinder; init $normals:ident) => {
        let mut $normals = CylinderRowNormal::default();
    };
    (fresh; $normals:ident, $acc:ident, $surface:ident, $u:ident, $v:ident,
        $weight:expr, $reference:expr, $scratch:ident, $area_only:ident) => {
        $acc.add::<_, $area_only>($surface, $u, $v, $weight, $reference, &mut $scratch);
    };
    (cylinder; $normals:ident, $acc:ident, $surface:ident, $u:ident, $v:ident,
        $weight:expr, $reference:expr, $scratch:ident, $area_only:ident) => {
        $normals.add::<_, $area_only>(
            &mut $acc,
            $surface,
            ($u, $v, $weight),
            $reference,
            &mut $scratch,
        );
    };
}

/// The sliced request of [`integrate_parametric`]: a trimmed domain with
/// non-default refinement controls or a refined NURBS carrier, refined over
/// the trim's u breaks and the carrier's knots; `None` for the fixed rule.
///
/// Out of line and over a trait object, so the per-carrier copies of the
/// fixed-rule loops do not each carry this setup. It runs only on
/// non-default controls, and [`adaptive::integrate_sliced`] takes a trait
/// object already.
#[inline(never)]
fn integrate_sliced_request(
    surface: &dyn ParametricSurface,
    u_range: (f64, f64),
    v_range: (f64, f64),
    rule: IntegrationRule<'_>,
    sign: f64,
    trim: &UvTrim<'_>,
    scale: PatchScale,
) -> Option<Result<FaceContribution, CheckError>> {
    // Trimmed domains and NURBS carriers refine as sliced domains (an
    // untrimmed NURBS patch is one constant span per knot-aligned window);
    // untrimmed analytic rectangles refine by quadrants.
    let options = if trim.splits_domain() {
        rule.requested_refinement()
    } else if rule.knots.is_some() {
        rule.adaptive
    } else {
        None
    }?;
    let mut breaks = if trim.splits_domain() {
        trim.u_breaks_on(surface, u_range)
    } else {
        vec![u_range.0, u_range.1]
    };
    let (knots_u, knots_v) = rule.knots.unwrap_or((&[], &[]));
    breaks.extend(interior_knots(knots_u, u_range));
    breaks.compact_sort_by(f64::total_cmp);
    breaks.dedup();
    let inner_knots = interior_knots(knots_v, v_range);
    // With cells aligned to the knots, one Gauss rule per knot span is the
    // natural starting cell; refinement supplies any further resolution.
    #[allow(clippy::cast_precision_loss)]
    let start = if rule.knots.is_some() {
        PatchScale {
            u: scale.u * PATCHES_PER_KNOT_SPAN as f64,
            v: scale.v * PATCHES_PER_KNOT_SPAN as f64,
        }
    } else {
        scale
    };
    let spans = |u: f64| {
        if trim.splits_domain() {
            trim.v_spans(u, v_range)
        } else {
            vec![v_range]
        }
    };
    Some(adaptive::integrate_sliced(
        surface,
        &adaptive::Sliced {
            breaks: &breaks,
            inner_knots: &inner_knots,
            outer_scale: start.u,
            inner_scale: start.v,
            spans: &spans,
            outer_is_v: false,
        },
        sign,
        options,
        rule.reference,
        rule.cone_apex,
    ))
}

/// Integrate a parametric surface over a UV domain by Gauss quadrature,
/// keeping only what `trim` accepts.
///
/// A face no loop cuts — a full revolution with no holes, or a boundary that
/// collapsed onto a seam — is integrated over the domain box directly. Any
/// other face has its u-quadrature split at every loop vertex and its
/// v-quadrature split at the loop crossings of each u abscissa (see
/// [`UvTrim::u_breaks`] and [`UvTrim::v_spans`]), so every loop edge falls ON
/// a quadrature interval boundary. That is what makes the result exact for the
/// polylines the loops are, instead of leaving them to whichever abscissae
/// happen to land inside: masking alone left the two lobes of a cross-drilled
/// bore wall 0.16 % short of their closed form.
macro_rules! define_parametric_integrator {
    ($name:ident, $sampler:ident) => {
        define_parametric_integrator!($name, $sampler, [S: ParametricSurface,], S);
    };
    ($name:ident, $sampler:ident, [$($generic:tt)*], $surface:ty) => {
#[allow(clippy::cast_precision_loss)]
fn $name<$($generic)* const AREA_ONLY: bool>(
    surface: &$surface,
    u_range: (f64, f64),
    v_range: (f64, f64),
    rule: IntegrationRule<'_>,
    sign: f64,
    trim: &UvTrim<'_>,
    scale: PatchScale,
) -> Result<FaceContribution, CheckError> {
    if let Some(contribution) =
        integrate_sliced_request(surface, u_range, v_range, rule, sign, trim, scale)
    {
        return contribution;
    }
    if !trim.splits_domain()
        && let Some(options) = rule.adaptive
    {
        #[cfg(test)]
        ADAPTIVE_RECTANGLES.with(|count| count.set(count.get() + 1));
        return adaptive::integrate(
            quadrature_sample!($sampler; adaptive surface),
            (u_range, v_range),
            sign,
            scale,
            options,
            rule.reference,
            rule.cone_apex,
        );
    }
    // Only NURBS carriers have knots; going through `as_nurbs` keeps this
    // path out of the analytic copies, where it is a constant `None`.
    if let Some(knots) = rule.knots
        && let Some(nurbs) = surface.as_nurbs()
        && let Some(contribution) = integrate_knot_aligned::<_, AREA_ONLY>(
            nurbs, u_range, v_range, rule, sign, trim, scale, knots,
        )?
    {
        return Ok(contribution);
    }
    let gauss_pts = gauss_legendre_points(rule.order);
    let nu = patch_count(u_range.1 - u_range.0, scale.u);
    let du_patch = (u_range.1 - u_range.0) / nu as f64;
    let u_scale = du_patch / 2.0;
    let mut acc = Accumulator {
        moments: rule.moments,
        ..Accumulator::default()
    };
    // One scratch per face integration: every NURBS abscissa below reuses
    // these buffers instead of allocating a derivative table each time.
    // Integration is single-threaded within a face, so one scratch suffices.
    let mut scratch = DerivativeScratch::new();
    quadrature_sample!($sampler; init normals);

    if trim.splits_domain() {
        let mut span_nodes = RepeatedSpanNodes::default();
        let breaks = trim.u_breaks_on(surface, u_range);
        let eps = (u_range.1 - u_range.0).abs() * 1e-12;
        // Span buffers shared by every abscissa below.
        let (mut cuts, mut spans) = (Vec::new(), Vec::new());
        let nurbs = surface
            .as_nurbs()
            .filter(|nurbs| nurbs.has_first_order_tables());
        let mut rows = nurbs.map(|nurbs| NurbsRows::new(nurbs, gauss_pts, scale.v));
        for w in breaks.windows(2) {
            let (u0, u1) = (w[0], w[1]);
            if u1 - u0 <= eps {
                continue;
            }
            let nu = patch_count(u1 - u0, scale.u);
            let du_patch = (u1 - u0) / nu as f64;
            let u_scale = du_patch / 2.0;
            for iu in 0..nu {
                let u_mid = du_patch.fma(iu as f64, u0) + u_scale;
                for gpu in gauss_pts {
                    let u = u_scale.fma(gpu.x, u_mid);
                    trim.v_spans_limits_into(u, v_range, &mut cuts, &mut spans);
                    // `nurbs` is a constant `None` in the analytic
                    // instantiations, which drops the row path from them;
                    // `rows` alone lives in memory across the loop and does
                    // not fold.
                    if nurbs.is_some()
                        && let Some(rows) = rows.as_mut()
                    {
                        rows.add_row::<AREA_ONLY>(
                            &mut acc,
                            (u, gpu.w, u_scale),
                            &spans,
                            rule.reference,
                            &mut scratch,
                        );
                        continue;
                    }
                    for &(a, b) in &spans {
                        let nv = patch_count(b - a, scale.v);
                        let dv_patch = (b - a) / nv as f64;
                        let v_scale = dv_patch / 2.0;
                        if quadrature_sample!($sampler; window normals, AREA_ONLY, &mut acc, surface, (u, gpu.w, u_scale), (a, dv_patch, nv), gauss_pts, rule.reference, &mut scratch) {
                            continue;
                        }
                        if quadrature_sample!($sampler; reuse_axial_spans)
                            && let Some(nodes) = span_nodes.repeated((a, b), nv, dv_patch, gauss_pts)
                        {
                            #[cfg(test)]
                            REUSED_AXIAL_SPANS.with(|count| count.set(count.get() + 1));
                            for &(v, w) in nodes {
                                quadrature_sample!($sampler; normals, acc, surface, u, v,
                                    gpu.w * w * u_scale * v_scale, rule.reference, scratch, AREA_ONLY);
                            }
                            continue;
                        }
                        for iv in 0..nv {
                            let v_mid = dv_patch.fma(iv as f64, a) + v_scale;
                            for gpv in gauss_pts {
                                let v = v_scale.fma(gpv.x, v_mid);
                                quadrature_sample!($sampler; normals, acc, surface, u, v,
                                    gpu.w * gpv.w * u_scale * v_scale, rule.reference, scratch, AREA_ONLY);
                            }
                        }
                    }
                }
            }
        }
        if !AREA_ONLY {
            rule.record_flux(acc.flux(sign));
        }
        return Ok(acc.finish(sign));
    }

    let nv = patch_count(v_range.1 - v_range.0, scale.v);
    let dv_patch = (v_range.1 - v_range.0) / nv as f64;
    let v_scale = dv_patch / 2.0;
    if let Some(nurbs) = surface
        .as_nurbs()
        .filter(|nurbs| nurbs.has_first_order_tables())
    {
        integrate_nurbs_grid::<AREA_ONLY>(
            nurbs,
            &mut acc,
            NurbsGrid {
                u: (u_range.0, nu, du_patch, u_scale),
                v: (v_range.0, nv, dv_patch, v_scale),
                gauss_pts,
                trim,
                reference: rule.reference,
            },
            &mut scratch,
        );
        if !AREA_ONLY {
            rule.record_flux(acc.flux(sign));
        }
        return Ok(acc.finish(sign));
    }
    for iu in 0..nu {
        let u_mid = du_patch.fma(iu as f64, u_range.0) + u_scale;
        for iv in 0..nv {
            let v_mid = dv_patch.fma(iv as f64, v_range.0) + v_scale;
            for gpu in gauss_pts {
                let u = u_scale.fma(gpu.x, u_mid);
                for gpv in gauss_pts {
                    let v = v_scale.fma(gpv.x, v_mid);
                    if !trim.accepts(u, v) {
                        continue;
                    }
                    quadrature_sample!($sampler; normals, acc, surface, u, v,
                        gpu.w * gpv.w * u_scale * v_scale, rule.reference, scratch, AREA_ONLY);
                }
            }
        }
    }
    if !AREA_ONLY {
        rule.record_flux(acc.flux(sign));
    }
    Ok(acc.finish(sign))
}

    };
}

define_parametric_integrator!(integrate_parametric, fresh);
define_parametric_integrator!(integrate_cylinder_parametric, cylinder);
#[cfg(not(target_arch = "wasm32"))]
define_parametric_integrator!(
    integrate_cylinder_guard,
    guard,
    [],
    remus_math::surfaces::CylindricalSurface
);
#[cfg(not(target_arch = "wasm32"))]
define_parametric_integrator!(
    integrate_sphere_parametric,
    sphere,
    [],
    remus_math::surfaces::SphericalSurface
);

/// How many distinct v windows [`NurbsRows`] keeps tables for.
const NURBS_ROW_WINDOWS: usize = 4;

/// Fixed-rule quadrature rows of a NURBS face, with the bases solved per axis
/// instead of per abscissa ([`NurbsSurface::first_order_at`]).
///
/// The trimmed loop walks one `u` abscissa at a time over the v windows its
/// trim leaves; this solves that `u`'s basis once per row and each window's
/// v bases once per distinct window. A window's abscissae are a function of
/// its bounds' bits alone (the patch count, patch width and Gauss points are
/// fixed for the face), so a repeated window — every row of a face whose
/// boundary runs along the v-iso lines of its domain — reuses its table, and
/// every sample computes exactly what the per-abscissa scratch solve
/// computes. In knot-aligned integration, a complete interior knot span
/// has the same endpoints and cell count on every row of this face. Small
/// tables for these spans can therefore be retained by knot index.
struct NurbsRows<'s> {
    surface: &'s NurbsSurface,
    gauss_pts: &'static [GaussPoint],
    scale_v: f64,
    u_axis: FirstOrderAxis<'s>,
    /// `((a, b) bits, bases over (iv, gpv))` of recently used windows.
    windows: Vec<((u64, u64, usize), FirstOrderAxis<'s>)>,
    /// Complete interior knot spans have fixed bounds and cell count on every row.
    knot_windows: Vec<Option<FirstOrderAxis<'s>>>,
    /// Slot the next new window replaces once `windows` is full.
    next: usize,
    params: Vec<f64>,
}

impl<'s> NurbsRows<'s> {
    fn new(surface: &'s NurbsSurface, gauss_pts: &'static [GaussPoint], scale_v: f64) -> Self {
        Self {
            surface,
            gauss_pts,
            scale_v,
            u_axis: surface.first_order_axis_u(&[]),
            windows: Vec::with_capacity(NURBS_ROW_WINDOWS),
            knot_windows: Vec::new(),
            next: 0,
            params: Vec::new(),
        }
    }

    /// Index into `windows` of the table for window `(a, b)`, building it
    /// on a miss from the abscissae the trimmed loop computes for it.
    #[cfg(test)]
    #[allow(clippy::cast_precision_loss)]
    fn window(&mut self, a: f64, b: f64) -> usize {
        self.window_cells(a, b, patch_count(b - a, self.scale_v))
    }

    fn window_cells(&mut self, a: f64, b: f64, nv: usize) -> usize {
        let key = (a.to_bits(), b.to_bits(), nv);
        if let Some(index) = self.windows.iter().position(|(seen, _)| *seen == key) {
            return index;
        }
        Self::fill_window_params(&mut self.params, self.gauss_pts, a, b, nv);
        if self.windows.len() < NURBS_ROW_WINDOWS {
            let table = self.surface.first_order_axis_v(&self.params);
            self.windows.push((key, table));
            return self.windows.len() - 1;
        }
        let index = self.next;
        self.next = (self.next + 1) % NURBS_ROW_WINDOWS;
        self.windows[index].0 = key;
        self.windows[index].1.refill(&self.params);
        index
    }

    #[allow(clippy::cast_precision_loss)]
    fn fill_window_params(
        params: &mut Vec<f64>,
        gauss_pts: &[GaussPoint],
        a: f64,
        b: f64,
        nv: usize,
    ) {
        let dv_patch = (b - a) / nv as f64;
        let v_scale = dv_patch / 2.0;
        params.clear();
        for iv in 0..nv {
            let v_mid = dv_patch.fma(iv as f64, a) + v_scale;
            params.extend(gauss_pts.iter().map(|gpv| v_scale.fma(gpv.x, v_mid)));
        }
    }

    /// One `u` abscissa's samples over `spans`, in the trimmed loop's order
    /// and with its weights: `row = (u, gpu.w, u_scale)`.
    #[allow(clippy::cast_precision_loss)]
    fn add_row<const AREA_ONLY: bool>(
        &mut self,
        acc: &mut Accumulator,
        (u, gpu_w, u_scale): (f64, f64, f64),
        spans: &[(f64, f64)],
        reference: Point3,
        scratch: &mut DerivativeScratch,
    ) {
        self.u_axis.refill(&[u]);
        for &(a, b) in spans {
            let nv = patch_count(b - a, self.scale_v);
            self.add_window::<AREA_ONLY>(
                acc,
                (u, gpu_w, u_scale),
                (a, b, nv, None),
                reference,
                scratch,
            );
        }
    }

    /// One knot-aligned v window, with exactly the caller's cell count.
    #[allow(clippy::cast_precision_loss)]
    fn add_window<const AREA_ONLY: bool>(
        &mut self,
        acc: &mut Accumulator,
        (u, gpu_w, u_scale): (f64, f64, f64),
        (a, b, nv, span): (f64, f64, usize, Option<usize>),
        reference: Point3,
        scratch: &mut DerivativeScratch,
    ) {
        let dv_patch = (b - a) / nv as f64;
        let v_scale = dv_patch / 2.0;
        // Limit the extra tables to 64 small spans, at most 256 words of
        // spans and derivatives each. Trims and larger tables use the FIFO.
        let words_per_point = 2 * (self.surface.degree_v() + 1) + 1;
        let table = if let Some(index) =
            span.filter(|&index| index < 64 && nv <= 256 / words_per_point / self.gauss_pts.len())
        {
            if self.knot_windows.len() <= index {
                self.knot_windows.resize_with(index + 1, || None);
            }
            self.knot_windows[index].get_or_insert_with(|| {
                Self::fill_window_params(&mut self.params, self.gauss_pts, a, b, nv);
                self.surface.first_order_axis_v(&self.params)
            })
        } else {
            let window = self.window_cells(a, b, nv);
            &self.windows[window].1
        };
        let mut k = 0;
        for iv in 0..nv {
            for gpv in self.gauss_pts {
                let w = gpu_w * gpv.w * u_scale * v_scale;
                if let Some((p, du, dv)) = self.surface.first_order_at(&self.u_axis, 0, table, k) {
                    acc.add_sample::<AREA_ONLY>(
                        Point3::new(p.x(), p.y(), p.z()),
                        du,
                        dv,
                        w,
                        reference,
                    );
                } else {
                    let v_mid = dv_patch.fma(iv as f64, a) + v_scale;
                    let v = v_scale.fma(gpv.x, v_mid);
                    acc.add::<_, AREA_ONLY>(self.surface, u, v, w, reference, scratch);
                }
                k += 1;
            }
        }
    }
}

/// The untrimmed fixed-rule tiling of [`integrate_parametric`]: per axis
/// `(start, patches, patch width, half width)`, the Gauss points, the trim
/// (holes) and the reference point.
struct NurbsGrid<'g, 't> {
    u: (f64, usize, f64, f64),
    v: (f64, usize, f64, f64),
    gauss_pts: &'static [GaussPoint],
    trim: &'g UvTrim<'t>,
    reference: Point3,
}

/// [`integrate_parametric`]'s untrimmed loop for a NURBS surface, with each
/// axis's abscissae solved once into a table ([`NurbsSurface::first_order_at`])
/// instead of once per sample. The abscissae, the visiting order, the trim
/// test and the weights are the loop's own, so every sum is bit-identical.
#[allow(clippy::cast_precision_loss)]
fn integrate_nurbs_grid<const AREA_ONLY: bool>(
    nurbs: &NurbsSurface,
    acc: &mut Accumulator,
    grid: NurbsGrid<'_, '_>,
    scratch: &mut DerivativeScratch,
) {
    let NurbsGrid {
        u: (u0, nu, du_patch, u_scale),
        v: (v0, nv, dv_patch, v_scale),
        gauss_pts,
        trim,
        reference,
    } = grid;
    let abscissae = |start: f64, patches: usize, width: f64, half: f64| -> Vec<f64> {
        (0..patches)
            .flat_map(|i| {
                let mid = width.fma(i as f64, start) + half;
                gauss_pts.iter().map(move |gp| half.fma(gp.x, mid))
            })
            .collect()
    };
    let us = abscissae(u0, nu, du_patch, u_scale);
    let vs = abscissae(v0, nv, dv_patch, v_scale);
    let u_axis = nurbs.first_order_axis_u(&us);
    let v_axis = nurbs.first_order_axis_v(&vs);
    let order = gauss_pts.len();
    for iu in 0..nu {
        for iv in 0..nv {
            for (ku, gpu) in gauss_pts.iter().enumerate() {
                let i = iu * order + ku;
                let u = us[i];
                for (kv, gpv) in gauss_pts.iter().enumerate() {
                    let j = iv * order + kv;
                    let v = vs[j];
                    if !trim.accepts(u, v) {
                        continue;
                    }
                    let w = gpu.w * gpv.w * u_scale * v_scale;
                    if let Some((p, du, dv)) = nurbs.first_order_at(&u_axis, i, &v_axis, j) {
                        acc.add_sample::<AREA_ONLY>(
                            Point3::new(p.x(), p.y(), p.z()),
                            du,
                            dv,
                            w,
                            reference,
                        );
                    } else {
                        acc.add::<_, AREA_ONLY>(nurbs, u, v, w, reference, scratch);
                    }
                }
            }
        }
    }
}

/// Work cap for [`integrate_knot_aligned`], in tensor Gauss cells.
///
/// 2¹⁸ cells is a 512 × 512-span carrier integrated untrimmed, ~6.6M surface
/// evaluations at order 5; a face past it is refused rather than integrated
/// for seconds.
const MAX_KNOT_ALIGNED_CELLS: usize = 1 << 18;

/// The refusal [`integrate_knot_aligned`] returns past
/// [`MAX_KNOT_ALIGNED_CELLS`]: the face's exact quadrature applies, but its
/// work would exceed the cap.
fn knot_aligned_work_refusal() -> CheckError {
    CheckError::IntegrationFailed(format!(
        "knot-aligned quadrature needs more than {MAX_KNOT_ALIGNED_CELLS} cells"
    ))
}

/// Whether `error` is the knot-aligned quadrature's work-cap refusal.
///
/// The integrator applies to the NURBS face but its knot-aligned quadrature
/// needs more than 2¹⁸ Gauss cells, so it declines the work rather than
/// failing to measure the face.
///
/// A caller that would otherwise measure the body some other way can then
/// refuse instead of returning a less accurate reading: a long tapered
/// thread fitted at 1e-8 has two flanks of 2184 × 112 spans, and its closed
/// mesh measured 1.05e-5 low where the face integrals of the same thread
/// fitted at 1e-6 measured it to 7e-8 (B278).
#[must_use]
pub fn is_knot_aligned_work_refusal(error: &CheckError) -> bool {
    match (error, knot_aligned_work_refusal()) {
        (CheckError::IntegrationFailed(message), CheckError::IntegrationFailed(expected)) => {
            *message == expected
        }
        _ => false,
    }
}

/// The cell length a knot-aligned axis is tiled with: the fixed rule's own
/// patch over `range`.
///
/// The knot breaks already put every span in cells of its own, so a span
/// shorter than this is one cell and a longer one keeps the old density;
/// alignment never coarsens a carrier of one or two spans. Not the mean knot
/// span: on a non-uniform vector that would cut a long span into as many
/// cells as there are short ones elsewhere. An axis is then at most its
/// span count plus [`MAX_PATCHES`] cells.
#[allow(clippy::cast_precision_loss)]
fn knot_aligned_cell(range: (f64, f64), scale: f64) -> f64 {
    let len = (range.1 - range.0).abs();
    len / patch_count(len, scale) as f64
}

/// Cells of length at most `cell` an interval of length `len` is cut into.
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn knot_aligned_cells(len: f64, cell: f64) -> usize {
    if cell > 0.0 && len.is_finite() {
        // An interval exactly one cell long is one cell, not two when its
        // length rounds a hair above the cell.
        ((len / cell) * (1.0 - 1e-9)).ceil().max(1.0) as usize
    } else {
        1
    }
}

/// The fixed rule with every Gauss cell inside one knot span of a NURBS
/// carrier, or `None` when the integration window holds no interior knot
/// (the fixed rule then sees one polynomial piece already, and runs as is).
///
/// The fixed tiling clamps each axis at [`MAX_PATCHES`] uniform patches,
/// which on a carrier of many spans puts a continuity break inside nearly
/// every Gauss rule: a 35 × 55-span bicubic face read its area 1e-4 off at
/// orders 8, 12 and 16 alike. Here the `u` axis breaks at the trim's
/// vertices ([`UvTrim::u_breaks`]), the interior `u` knots and every
/// abscissa where a trim segment crosses an interior `v` knot
/// ([`UvTrim::knot_crossing_breaks`]); each abscissa's accepted `v` spans
/// are cut at the interior `v` knots. Every cell is then one smooth piece
/// bounded by the trim polyline, so the result converges with the order.
///
/// # Errors
///
/// [`CheckError::IntegrationFailed`] past [`MAX_KNOT_ALIGNED_CELLS`].
#[allow(clippy::too_many_arguments)]
fn integrate_knot_aligned<S: ParametricSurface, const AREA_ONLY: bool>(
    surface: &S,
    u_range: (f64, f64),
    v_range: (f64, f64),
    rule: IntegrationRule<'_>,
    sign: f64,
    trim: &UvTrim<'_>,
    scale: PatchScale,
    knots: (&[f64], &[f64]),
) -> Result<Option<FaceContribution>, CheckError> {
    integrate_knot_windows(
        surface, u_range, v_range, rule, sign, trim, scale, knots, AREA_ONLY,
    )
}

// The knot partition, work limit and preflight are the same for either
// request. Select the accumulation mode outside the per-window sample loop.
#[inline(never)]
#[allow(clippy::too_many_arguments, clippy::cast_precision_loss)]
fn integrate_knot_windows<S: ParametricSurface>(
    surface: &S,
    u_range: (f64, f64),
    v_range: (f64, f64),
    rule: IntegrationRule<'_>,
    sign: f64,
    trim: &UvTrim<'_>,
    scale: PatchScale,
    knots: (&[f64], &[f64]),
    area_only: bool,
) -> Result<Option<FaceContribution>, CheckError> {
    let knots_u = interior_knots(knots.0, u_range);
    let knots_v = interior_knots(knots.1, v_range);
    if knots_u.is_empty() && knots_v.is_empty() {
        return Ok(None);
    }
    let retry = || {
        knot_axis::retry_transposed(
            surface,
            (u_range, v_range),
            rule,
            sign,
            trim,
            scale,
            area_only,
        )
    };
    let splits = trim.splits_domain();
    let mut breaks = if splits {
        trim.u_breaks(u_range)
    } else {
        vec![u_range.0, u_range.1]
    };
    // Every `u` interval is at least one cell, so the breaks are held to the
    // cap before any is sorted or integrated.
    breaks.extend_from_slice(&knots_u);
    if splits {
        let room = MAX_KNOT_ALIGNED_CELLS.saturating_sub(breaks.len());
        let Some(crossings) = trim.knot_crossing_breaks(u_range, &knots_v, room) else {
            return retry();
        };
        breaks.extend(crossings);
    }
    if breaks.len() > MAX_KNOT_ALIGNED_CELLS {
        return retry();
    }
    breaks.compact_sort_by(f64::total_cmp);
    breaks.dedup();

    let mut cell_u = knot_aligned_cell(u_range, scale.u);
    if !splits && trim.min_u_cells > 0 {
        cell_u = cell_u.min((u_range.1 - u_range.0).abs() / trim.min_u_cells as f64);
    }
    let cell_v = knot_aligned_cell(v_range, scale.v);
    let gauss_pts = gauss_legendre_points(rule.order);
    let budget = MAX_KNOT_ALIGNED_CELLS.saturating_mul(gauss_pts.len());
    let mut acc = Accumulator {
        moments: rule.moments,
        ..Accumulator::default()
    };
    let mut scratch = DerivativeScratch::new();
    let mut rows = surface
        .as_nurbs()
        .filter(|s| s.has_first_order_tables())
        .map(|s| NurbsRows::new(s, gauss_pts, scale.v));
    let ruled_axis = surface
        .as_nurbs()
        .filter(|s| rule.ruled_guard && s.has_first_order_tables())
        .map(|s| {
            let mut params = knots_v.clone();
            params.extend([v_range.0, v_range.1]);
            params.compact_sort_by(f64::total_cmp);
            params.dedup();
            let axis = s.first_order_axis_v(&params);
            (params, axis)
        });
    let (mut cuts, mut spans) = (Vec::new(), Vec::new());
    // `main` counted its chords' spans. The curved limits keep the chords'
    // cuts, so they have as many spans per row (the bound below holds for
    // both), but a span's knot pieces can differ by a row where a limit
    // crosses a knot. The counting pass counts both, so it refuses every face
    // `main` refused and admits none whose reading overruns the budget.
    let (mut chord_cuts, mut chord_spans) = (Vec::new(), Vec::new());
    let count_first = knot_aligned_lines_may_pass(
        &breaks,
        (cell_u, cell_v),
        gauss_pts.len(),
        (v_range, knots_v.len()),
        splits.then(|| trim.point_count()),
        budget,
    );
    let row_bound = knot_aligned_row_bound(
        cell_v,
        (v_range, knots_v.len()),
        splits.then(|| trim.point_count()),
    );
    // Gauss lines integrated so far, each one `v` sub-cell at one `u`
    // abscissa: `order` of them make one tensor cell.
    // Every interval is integrated, however narrow: no width floor is safe,
    // since the parameter speed is unbounded (a narrow knot span, a steep
    // rational weight), and a sliver costs only its own Gauss lines. The
    // breaks are distinct after `dedup`, so none is empty.
    // Count before evaluating: a refusal after a partial integral otherwise
    // spends the entire cap again on every validation of the same carrier.
    // Both passes use identical abscissas, trim spans and budget arithmetic;
    // the admitted pass retains its original sample/accumulation order.
    // `main`'s lines: counted by the preflight, or bounded by the bound
    // that let it skip the count.
    let mut main_lines = None;
    // An error-controlled reading whose caller's sums the fixed rule reads.
    let mut caller_sums_of: Option<Accumulator> = None;
    for preflight in [true, false] {
        // The counting pass only decides the refusal; a face whose lines
        // are bounded under the budget cannot be refused.
        if preflight {
            if !count_first {
                continue;
            }
            crate::perf::bump_knot_aligned_preflight();
        } else if error_control_enabled() {
            // RFC 0011: read the face with error control inside what the
            // fixed rule leaves of the budget; on a cap, the fixed rule
            // below reads it as before.
            let main_lines = main_lines.unwrap_or_else(|| {
                knot_aligned_rows(&breaks, cell_u)
                    .saturating_mul(gauss_pts.len())
                    .saturating_mul(row_bound.unwrap_or(usize::MAX))
            });
            let outcome = integrate_error_controlled(
                area_only,
                surface,
                (u_range, v_range),
                &rule,
                trim,
                (&knots_u, &knots_v),
                (cell_u, cell_v),
                KnotAlignedReuse {
                    rows: &mut rows,
                    ruled_axis: ruled_axis.as_ref(),
                    scratch: &mut scratch,
                },
                (budget.saturating_sub(main_lines), row_bound),
                &breaks,
            );
            if let Some(outcome) = outcome {
                crate::perf::add_knot_aligned_lines(outcome.lines);
                crate::perf::add_error_controlled_face(outcome.reading.is_none(), outcome.splits);
                if let Some(reading) = outcome.reading {
                    if !outcome.caller_sums_unread {
                        if !area_only {
                            rule.record_flux(reading.flux(sign));
                        }
                        return Ok(Some(reading.finish(sign)));
                    }
                    // Its area, vector area and every decision stand; the
                    // fixed rule below reads the caller's sums.
                    caller_sums_of = Some(reading);
                }
            }
        }
        let mut lines = 0usize;
        let mut chord_lines = 0usize;
        for w in breaks.windows(2) {
            let (u0, u1) = (w[0], w[1]);
            let nu = knot_aligned_cells(u1 - u0, cell_u);
            let du_patch = (u1 - u0) / nu as f64;
            let u_scale = du_patch / 2.0;
            for iu in 0..nu {
                let u_mid = du_patch.fma(iu as f64, u0) + u_scale;
                for gpu in gauss_pts {
                    let u = u_scale.fma(gpu.x, u_mid);
                    if !preflight && let Some(rows) = rows.as_mut() {
                        rows.u_axis.refill(&[u]);
                    }
                    let mut ruled_previous = None;
                    let quadratic = surface.as_nurbs().and_then(|s| {
                        (!preflight && rule.ruled_guard)
                            .then(|| QuadraticRow::new(s, u))
                            .flatten()
                    });
                    if splits {
                        trim.v_spans_limits_into(u, v_range, &mut cuts, &mut spans);
                    } else {
                        spans.clear();
                        spans.push((v_range.0.min(v_range.1), v_range.0.max(v_range.1)));
                    }
                    if preflight && splits {
                        trim.v_spans_into(u, v_range, &mut chord_cuts, &mut chord_spans);
                        for &(a, b) in &chord_spans {
                            chord_lines = chord_lines.saturating_add(knot_aligned_piece_lines(
                                (a, b),
                                &knots_v,
                                cell_v,
                            ));
                        }
                        if chord_lines > budget {
                            return retry();
                        }
                    }
                    for &(a, b) in &spans {
                        let first = knots_v.partition_point(|&k| k <= a);
                        let last = knots_v.partition_point(|&k| k < b);
                        let inner = knots_v.get(first..last).unwrap_or(&[]);
                        let lows = std::iter::once(a).chain(inner.iter().copied());
                        let highs = inner.iter().copied().chain(std::iter::once(b));
                        for (piece, (p0, p1)) in lows.zip(highs).enumerate() {
                            let nv = knot_aligned_cells(p1 - p0, cell_v);
                            lines = lines.saturating_add(nv);
                            if lines > budget {
                                return retry();
                            }
                            if preflight {
                                continue;
                            }
                            if rule.ruled_guard
                                && let Some(nurbs) = surface.as_nurbs()
                                && nurbs.degree_v() == 1
                            {
                                let axes = rows.as_ref().zip(ruled_axis.as_ref()).map(
                                    |(rows, (params, axis))| {
                                        (&rows.u_axis, params.as_slice(), axis)
                                    },
                                );
                                add_ruled_generator(
                                    &mut acc,
                                    nurbs,
                                    (u, gpu.w * u_scale),
                                    (p0, p1),
                                    rule.reference,
                                    &mut scratch,
                                    GeneratorReuse {
                                        axes,
                                        quadratic,
                                        previous: &mut ruled_previous,
                                    },
                                )?;
                                continue;
                            }
                            if let Some(rows) = rows.as_mut() {
                                by_area_mode!(
                                    area_only,
                                    AREA_ONLY,
                                    rows.add_window::<AREA_ONLY>(
                                        &mut acc,
                                        (u, gpu.w, u_scale),
                                        (
                                            p0,
                                            p1,
                                            nv,
                                            (piece > 0 && piece < inner.len())
                                                .then_some(first + piece),
                                        ),
                                        rule.reference,
                                        &mut scratch,
                                    )
                                );
                                continue;
                            }
                            let dv_patch = (p1 - p0) / nv as f64;
                            let v_scale = dv_patch / 2.0;
                            by_area_mode!(
                                area_only,
                                AREA_ONLY,
                                for iv in 0..nv {
                                    let v_mid = dv_patch.fma(iv as f64, p0) + v_scale;
                                    for gpv in gauss_pts {
                                        let v = v_scale.fma(gpv.x, v_mid);
                                        acc.add::<_, AREA_ONLY>(
                                            surface,
                                            u,
                                            v,
                                            gpu.w * gpv.w * u_scale * v_scale,
                                            rule.reference,
                                            &mut scratch,
                                        );
                                    }
                                }
                            );
                        }
                    }
                }
            }
        }
        if preflight {
            main_lines = Some(lines);
        } else {
            crate::perf::add_knot_aligned_lines(lines);
        }
    }
    // A full request's moment the error-controlled rule could not form takes
    // the fixed rule's; after a subnormal offset, every moment does. The
    // volume stays the error-controlled rule's (moved from `R₀`), so it
    // agrees with the vector area the face cache moves it by.
    let acc = match caller_sums_of {
        Some(mut reading) => {
            let all = reading.out_subnormal;
            for (sum, fixed) in [
                (&mut reading.mx, acc.mx),
                (&mut reading.my, acc.my),
                (&mut reading.mz, acc.mz),
                (&mut reading.qxx, acc.qxx),
                (&mut reading.qyy, acc.qyy),
                (&mut reading.qzz, acc.qzz),
                (&mut reading.qxy, acc.qxy),
                (&mut reading.qxz, acc.qxz),
                (&mut reading.qyz, acc.qyz),
                (&mut reading.cx, acc.cx),
                (&mut reading.cy, acc.cy),
                (&mut reading.cz, acc.cz),
            ] {
                if all || !sum.is_finite() {
                    *sum = fixed;
                }
            }
            reading
        }
        None => acc,
    };
    if !area_only {
        rule.record_flux(acc.flux(sign));
    }
    Ok(Some(acc.finish(sign)))
}

#[cfg(test)]
thread_local! {
    /// Read with error control even where the fixed rule needs no more rows
    /// (tests of the error-controlled rule on small trims).
    pub(super) static FORCE_ERROR_CONTROL: Cell<bool> = const { Cell::new(false) };
}

/// Whether the error-controlled rule reads a face that its row count would
/// leave to the fixed rule (tests only).
fn error_control_forced() -> bool {
    #[cfg(test)]
    if FORCE_ERROR_CONTROL.get() {
        return true;
    }
    false
}

/// Run `f` with the error-controlled rule reading every knot-aligned face it
/// can, whatever its row count (tests).
#[cfg(test)]
pub(crate) fn with_error_control_forced<T>(f: impl FnOnce() -> T) -> T {
    let forced = FORCE_ERROR_CONTROL.replace(true);
    let result = f();
    FORCE_ERROR_CONTROL.set(forced);
    result
}

/// Whether a trimmed NURBS face is read on its own boundary (`nurbs_green`)
/// before the knot-aligned rule. Tests of that rule turn it off.
fn boundary_enabled() -> bool {
    #[cfg(test)]
    if FIXED_RULE_ONLY.get() || FORCE_ERROR_CONTROL.get() {
        return false;
    }
    true
}

/// Whether [`integrate_knot_aligned`] tries the error-controlled rule
/// (RFC 0011) before its fixed rule. Tests that compare the fixed rule with
/// a verbatim copy of it turn it off.
fn error_control_enabled() -> bool {
    #[cfg(test)]
    if FIXED_RULE_ONLY.get() {
        return false;
    }
    true
}

#[cfg(test)]
thread_local! {
    /// Read knot-aligned faces by the fixed rule alone (tests).
    static FIXED_RULE_ONLY: Cell<bool> = const { Cell::new(false) };
}

/// While alive, [`integrate_knot_aligned`] reads by its fixed rule alone
/// on this thread (tests).
#[cfg(test)]
struct FixedRuleScope(bool);

#[cfg(test)]
impl FixedRuleScope {
    fn enter() -> Self {
        Self(FIXED_RULE_ONLY.replace(true))
    }
}

#[cfg(test)]
impl Drop for FixedRuleScope {
    fn drop(&mut self) {
        FIXED_RULE_ONLY.set(self.0);
    }
}

/// Run `f` with [`integrate_knot_aligned`] reading by its fixed rule alone.
#[cfg(test)]
fn with_fixed_rule<T>(f: impl FnOnce() -> T) -> T {
    let _scope = FixedRuleScope::enter();
    f()
}

#[cfg(test)]
thread_local! {
    /// Read every sampled trim on its chords, as `main` did before RFC 0011
    /// (tests).
    static CHORD_LIMITS_ONLY: Cell<bool> = const { Cell::new(false) };
}

/// Run `f` reading as `main` did before RFC 0011: the fixed rule alone, every
/// sampled trim on its chords (tests).
#[cfg(test)]
fn with_main_rule<T>(f: impl FnOnce() -> T) -> T {
    let _scope = FixedRuleScope::enter();
    let chords = CHORD_LIMITS_ONLY.replace(true);
    let result = f();
    CHORD_LIMITS_ONLY.set(chords);
    result
}

/// The fixed rule's evaluation state that the error-controlled rule shares.
struct KnotAlignedReuse<'r, 's> {
    rows: &'r mut Option<NurbsRows<'s>>,
    ruled_axis: Option<&'r (Vec<f64>, FirstOrderAxis<'s>)>,
    scratch: &'r mut DerivativeScratch,
}

/// The error-controlled reading of a knot-aligned face (RFC 0011): `u`
/// broken only where the row integral loses smoothness
/// ([`UvTrim::smooth_u_breaks`]), each row read on the trim's certified
/// limits ([`UvTrim::v_spans_curved_into`]) and cut at the `v` knots as the
/// fixed rule cuts it, and the `u` integral refined by `error_control`
/// within `budget` lines. Its reading is `None` when the attempt capped.
#[allow(
    clippy::too_many_arguments,
    clippy::too_many_lines,
    clippy::cast_precision_loss
)]
fn integrate_error_controlled<S: ParametricSurface>(
    area_only: bool,
    surface: &S,
    (u_range, v_range): ((f64, f64), (f64, f64)),
    rule: &IntegrationRule<'_>,
    trim: &UvTrim<'_>,
    (knots_u, knots_v): (&[f64], &[f64]),
    (cell_u, cell_v): (f64, f64),
    reuse: KnotAlignedReuse<'_, '_>,
    (budget, row_bound): (usize, Option<usize>),
    fixed_breaks: &[f64],
) -> Option<error_control::Outcome> {
    let KnotAlignedReuse {
        rows,
        ruled_axis,
        scratch,
    } = reuse;
    let splits = trim.splits_domain();
    // A face read as its parameter rectangle breaks `u` at its knots alone in
    // either rule, so error control would read more rows; see the gate below.
    if !splits && !error_control_forced() {
        return None;
    }
    let Some(row_bound) = row_bound else {
        return Some(error_control::Outcome::default());
    };
    // Refine about a point of the face, not the caller's reference, while
    // every sample also adds the caller's reading about its own reference
    // (`Accumulator::out`): which cells split and whether the attempt falls
    // back then depend on neither the reference nor the request. The face
    // cache re-references a volume term on that premise, and a volume-only
    // reading must refine as a full one does.
    let reference = if area_only {
        rule.reference
    } else {
        // A point of the face: the first vertex of its trim, which lies on
        // its boundary. The middle of the parameter box may lie on a part
        // of the carrier the trim cuts away, as far from the face as that
        // part reaches, and the bounds would be set by that distance. A
        // vertex a period away on a periodic axis is the same point, read
        // in the parameter box.
        let (u, v) = trim
            .outer
            .into_iter()
            .chain(trim.pockets)
            .chain(trim.bands)
            .find_map(|l| l.points.first())
            .map_or_else(
                || {
                    (
                        f64::midpoint(u_range.0, u_range.1),
                        f64::midpoint(v_range.0, v_range.1),
                    )
                },
                |p| {
                    let u = if trim.u_periodic && p.x().is_finite() {
                        let (d, tau) = (p.x() - u_range.0, std::f64::consts::TAU);
                        u_range.0 + tau.fma(-(d / tau).floor(), d)
                    } else {
                        p.x()
                    };
                    (
                        u.max(u_range.0).min(u_range.1),
                        p.y().max(v_range.0).min(v_range.1),
                    )
                },
            );
        let local = surface.evaluate(u, v);
        if !local.0.into_iter().all(f64::is_finite) {
            return Some(error_control::Outcome::default());
        }
        local
    };
    let breaks = if splits {
        let Some(breaks) = trim.smooth_u_breaks(u_range, knots_u, knots_v, MAX_KNOT_ALIGNED_CELLS)
        else {
            return Some(error_control::Outcome::default());
        };
        breaks
    } else {
        let mut breaks = vec![u_range.0, u_range.1];
        breaks.extend_from_slice(knots_u);
        breaks.compact_sort_by(f64::total_cmp);
        breaks.dedup();
        breaks
    };
    let gauss_pts = gauss_legendre_points(rule.order);
    // Error control pays where the fixed rule breaks `u` at every trim
    // sample. Where it breaks at about as many `u` values as error control
    // does (a face read as its parameter rectangle, a trim of a few
    // vertices) each cell reads `2m + 1` Kronrod rows against `order` Gauss
    // rows, and a helical gear's volume took 1.6 times `main`'s time: such a
    // face is left to the fixed rule, which reads it as `main` does.
    let kronrod_rows = knot_aligned_rows(&breaks, cell_u)
        .saturating_mul(2 * error_control::kronrod_order(rule.order) + 1);
    let fixed_rows = knot_aligned_rows(fixed_breaks, cell_u).saturating_mul(gauss_pts.len());
    if kronrod_rows >= fixed_rows && !error_control_forced() {
        return None;
    }
    let whole = (v_range.0.min(v_range.1), v_range.0.max(v_range.1));
    // The pieces of one row: its accepted spans, cut at the `v` knots.
    let for_each_piece =
        |spans: &[(f64, f64)], f: &mut dyn FnMut(f64, f64, usize, Option<usize>)| {
            for &(a, b) in spans {
                let first = knots_v.partition_point(|&k| k <= a);
                let last = knots_v.partition_point(|&k| k < b);
                let inner = knots_v.get(first..last).unwrap_or(&[]);
                let lows = std::iter::once(a).chain(inner.iter().copied());
                let highs = inner.iter().copied().chain(std::iter::once(b));
                for (piece, (p0, p1)) in lows.zip(highs).enumerate() {
                    let span = (piece > 0 && piece < inner.len()).then_some(first + piece);
                    f(p0, p1, knot_aligned_cells(p1 - p0, cell_v), span);
                }
            }
        };
    let (mut count_pairs, mut count_spans) = (Vec::new(), Vec::new());
    let count = |u: f64| {
        if splits {
            trim.v_spans_curved_into(u, v_range, &mut count_pairs, &mut count_spans);
        } else {
            count_spans.clear();
            count_spans.push(whole);
        }
        let mut lines = 0usize;
        for_each_piece(&count_spans, &mut |_, _, nv, _| {
            lines = lines.saturating_add(nv);
        });
        lines
    };
    let (mut pairs, mut spans) = (Vec::new(), Vec::new());
    let row = |u: f64, acc: &mut Accumulator| -> Result<usize, CheckError> {
        if splits {
            trim.v_spans_curved_into(u, v_range, &mut pairs, &mut spans);
        } else {
            spans.clear();
            spans.push(whole);
        }
        if let Some(rows) = rows.as_mut() {
            rows.u_axis.refill(&[u]);
        }
        let mut ruled_previous = None;
        let quadratic = surface
            .as_nurbs()
            .and_then(|s| rule.ruled_guard.then(|| QuadraticRow::new(s, u)).flatten());
        let mut lines = 0usize;
        let mut result = Ok(());
        for_each_piece(&spans, &mut |p0, p1, nv, span| {
            lines = lines.saturating_add(nv);
            if result.is_err() {
                return;
            }
            if rule.ruled_guard
                && let Some(nurbs) = surface.as_nurbs()
                && nurbs.degree_v() == 1
            {
                let axes = rows
                    .as_ref()
                    .zip(ruled_axis)
                    .map(|(rows, (params, axis))| (&rows.u_axis, params.as_slice(), axis));
                result = add_ruled_generator(
                    acc,
                    nurbs,
                    (u, 1.0),
                    (p0, p1),
                    reference,
                    scratch,
                    GeneratorReuse {
                        axes,
                        quadratic,
                        previous: &mut ruled_previous,
                    },
                );
                return;
            }
            if let Some(rows) = rows.as_mut() {
                by_area_mode!(
                    area_only,
                    AREA_ONLY,
                    rows.add_window::<AREA_ONLY>(
                        acc,
                        (u, 1.0, 1.0),
                        (p0, p1, nv, span),
                        reference,
                        scratch,
                    )
                );
                return;
            }
            let dv_patch = (p1 - p0) / nv as f64;
            let v_scale = dv_patch / 2.0;
            by_area_mode!(
                area_only,
                AREA_ONLY,
                for iv in 0..nv {
                    let v_mid = dv_patch.fma(iv as f64, p0) + v_scale;
                    for gpv in gauss_pts {
                        let v = v_scale.fma(gpv.x, v_mid);
                        acc.add::<_, AREA_ONLY>(surface, u, v, gpv.w * v_scale, reference, scratch);
                    }
                }
            );
        });
        result.map(|()| lines)
    };
    let moments = if area_only {
        rule.moments
    } else {
        MomentRequest::Full
    };
    let template = Accumulator {
        moments,
        out_reference: (!area_only).then_some(rule.reference),
        ..Accumulator::default()
    };
    let mut outcome = error_control::integrate(
        &error_control::Plan {
            breaks: &breaks,
            cell_u,
            order: rule.order,
            template: &template,
            area_only,
            budget,
            row_bound,
        },
        count,
        row,
    );
    if !area_only && let Some(reading) = outcome.reading.as_mut() {
        // The reading about `R₀` is finite (the rule returns none
        // otherwise), so whether the face falls back is settled there. The
        // caller's sums are summed at other abscissae than the fixed rule's.
        // The volume always comes from this rule, with the vector area the
        // face cache moves it by: where its sum is not finite, or a sample's
        // offset from the caller's reference was subnormal, the volume read
        // about `R₀` is moved to the caller's reference. A full request's
        // other sums are then read from the fixed rule
        // ([`error_control::Outcome::caller_sums_unread`]): those that are
        // not finite, or all of them after a subnormal offset.
        let (nx, ny, nz) = (reading.nx, reading.ny, reading.nz);
        let out_subnormal = reading.out_subnormal;
        outcome.caller_sums_unread = rule.moments == MomentRequest::Full
            && (out_subnormal || !reading.out[1..].iter().all(|x| x.is_finite()));
        let [vol, mx, my, mz, qxx, qyy, qzz, qxy, qxz, qyz, cx, cy, cz] = reading.out;
        let vol = if !out_subnormal && vol.is_finite() {
            vol
        } else {
            moved_volume(
                reading.vol,
                rule.reference - reference,
                Vec3::new(nx, ny, nz),
            )
        };
        let area = reading.area;
        *reading = if rule.moments == MomentRequest::Full {
            Accumulator {
                moments: rule.moments,
                area,
                vol,
                mx,
                my,
                mz,
                qxx,
                qyy,
                qzz,
                qxy,
                qxz,
                qyz,
                cx,
                cy,
                cz,
                nx,
                ny,
                nz,
                out_subnormal,
                ..Accumulator::default()
            }
        } else {
            Accumulator {
                moments: rule.moments,
                area,
                vol,
                nx,
                ny,
                nz,
                out_subnormal,
                ..Accumulator::default()
            }
        };
    }
    Some(outcome)
}

/// `volume − shift · flux / 3`: a volume term moved to a reference `shift`
/// away. When the product overflows although the moved volume fits, the
/// shift is taken in units of a power of two near its size and the term
/// scaled back exactly. The error-controlled rule moves a volume it could
/// not sum about the caller's reference this way, and the face cache moves
/// a retained volume term with it, so both read one rule's volume.
pub(super) fn moved_volume(volume: f64, shift: Vec3, flux: Vec3) -> f64 {
    let plain = volume - shift.dot(flux) / 3.0;
    let m = shift.x().abs().max(shift.y().abs()).max(shift.z().abs());
    if plain.is_finite() || !m.is_normal() {
        return plain;
    }
    let scale = f64::from_bits(m.to_bits() & 0x7ff0_0000_0000_0000);
    let unit = Vec3::new(shift.x() / scale, shift.y() / scale, shift.z() / scale);
    volume - unit.dot(flux) / 3.0 * scale
}

/// The Gauss lines [`integrate_knot_aligned`]'s fixed rule reads on the span
/// `(a, b)` at one `u` abscissa: one per sub-cell of each piece the interior
/// `v` knots cut it into, counted as its reading loop counts them.
fn knot_aligned_piece_lines((a, b): (f64, f64), knots_v: &[f64], cell_v: f64) -> usize {
    let first = knots_v.partition_point(|&k| k <= a);
    let last = knots_v.partition_point(|&k| k < b);
    let inner = knots_v.get(first..last).unwrap_or(&[]);
    let lows = std::iter::once(a).chain(inner.iter().copied());
    let highs = inner.iter().copied().chain(std::iter::once(b));
    lows.zip(highs).fold(0usize, |lines, (p0, p1)| {
        lines.saturating_add(knot_aligned_cells(p1 - p0, cell_v))
    })
}

/// The `u` rows [`integrate_knot_aligned`]'s fixed rule reads per Gauss
/// node over `breaks`.
fn knot_aligned_rows(breaks: &[f64], cell_u: f64) -> usize {
    breaks.windows(2).fold(0usize, |rows, w| {
        rows.saturating_add(knot_aligned_cells(w[1] - w[0], cell_u))
    })
}

/// Whether [`integrate_knot_aligned`] could count more than `budget` Gauss
/// lines, from a bound that needs no trim span: `false` proves it cannot.
///
/// Per `u` abscissa the accepted `v` spans are disjoint pieces of `v_range`
/// between consecutive cuts, and each trim segment cuts a vertical line at
/// most once, so there are at most `trim_points + 1` of them (one for an
/// untrimmed domain, `trim_points == None`). The interior `v` knots split
/// them into at most `spans + knots_v` pieces, and a piece of length `l` is
/// at most `l / cell_v + 1` lines ([`knot_aligned_cells`]), so a row is at most
/// `|v_range| / cell_v + spans + knots_v` lines, plus one for rounding in
/// the pieces' lengths.
///
/// With `FORCE_KNOT_ALIGNED_PREFLIGHT` set (tests), always `true`.
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn knot_aligned_lines_may_pass(
    breaks: &[f64],
    (cell_u, cell_v): (f64, f64),
    order: usize,
    (v_range, knots_v): ((f64, f64), usize),
    trim_points: Option<usize>,
    budget: usize,
) -> bool {
    #[cfg(test)]
    if FORCE_KNOT_ALIGNED_PREFLIGHT.get() {
        return true;
    }
    let Some(row) = knot_aligned_row_bound(cell_v, (v_range, knots_v), trim_points) else {
        return true;
    };
    let rows = knot_aligned_rows(breaks, cell_u).saturating_mul(order);
    rows.saturating_mul(row) > budget
}

/// [`knot_aligned_lines_may_pass`]'s bound on one row's lines, or `None`
/// when the `v` axis holds no finite count of cells.
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn knot_aligned_row_bound(
    cell_v: f64,
    (v_range, knots_v): ((f64, f64), usize),
    trim_points: Option<usize>,
) -> Option<usize> {
    let v_cells = (v_range.1 - v_range.0).abs() / cell_v;
    let v_cells = if cell_v.is_nan() || cell_v <= 0.0 {
        // A degenerate `v` axis tiles each piece as one cell.
        0
    } else if v_cells.is_finite() {
        // Saturates for a quotient past `usize::MAX`.
        v_cells.ceil() as usize
    } else {
        return None;
    };
    let spans = trim_points.map_or(1, |points| points.saturating_add(1));
    Some(
        v_cells
            .saturating_add(1)
            .saturating_add(spans)
            .saturating_add(knots_v),
    )
}

#[cfg(test)]
thread_local! {
    /// Run [`integrate_knot_aligned`]'s counting pass whatever its bound says.
    static FORCE_KNOT_ALIGNED_PREFLIGHT: Cell<bool> = const { Cell::new(false) };
}

type GeneratorAxes<'a, 's> = (&'a FirstOrderAxis<'s>, &'a [f64], &'a FirstOrderAxis<'s>);

/// At a simple degree-one v knot only one control column contributes.
/// A clamped quadratic u span has Bernstein basis, so that column's point
/// and u derivative need three weighted poles and no v derivative.
#[derive(Clone, Copy)]
struct QuadraticRow {
    basis: [f64; 3],
    derivative: [f64; 3],
}

impl QuadraticRow {
    fn new(surface: &NurbsSurface, u: f64) -> Option<Self> {
        let knots = surface.knots_u();
        if surface.degree_u() != 2
            || surface.control_points().len() != 3
            || knots.len() != 6
            || knots[..3].iter().any(|k| k.to_bits() != knots[0].to_bits())
            || knots[3..].iter().any(|k| k.to_bits() != knots[5].to_bits())
        {
            return None;
        }
        let width = knots[5] - knots[0];
        if !width.is_finite() || width <= 0.0 || !(knots[0]..=knots[5]).contains(&u) {
            return None;
        }
        let t = (u - knots[0]) / width;
        let s = 1.0 - t;
        Some(Self {
            basis: [s * s, 2.0 * t * s, t * t],
            derivative: [-2.0 * s / width, 2.0 * (s - t) / width, 2.0 * t / width],
        })
    }

    fn endpoint(self, surface: &NurbsSurface, v: f64) -> Option<(Point3, Vec3)> {
        let knots = surface.knots_v();
        let last = knots.partition_point(|&k| k <= v);
        if last == 0 || knots[last - 1].to_bits() != v.to_bits() {
            return None;
        }
        // The shortcut reads the column the right-continuous span selects,
        // which equals the evaluator's value only at a simple knot or at a
        // degree-one clamped end (multiplicity two). An over-clamped end
        // carries an empty span whose column the evaluator never uses, so
        // decline and let the ordinary evaluator choose the last non-empty
        // span.
        let multiplicity = last - knots.partition_point(|&k| k < v);
        let clamped_end = multiplicity == 2 && (last == 2 || last == knots.len());
        if multiplicity != 1 && !clamped_end {
            return None;
        }
        let col = last
            .saturating_sub(2)
            .min(surface.control_points()[0].len() - 1);
        let max_weight = (0..3)
            .map(|i| surface.weights()[i][col])
            .fold(0.0, f64::max);
        let (mut p, mut du) = (Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.0));
        let (mut w, mut dw) = (0.0, 0.0);
        for i in 0..3 {
            let weight = surface.weights()[i][col] / max_weight;
            let pole = surface.control_points()[i][col];
            let pole = Vec3::new(pole.x(), pole.y(), pole.z());
            p += pole * (self.basis[i] * weight);
            du += pole * (self.derivative[i] * weight);
            w += self.basis[i] * weight;
            dw += self.derivative[i] * weight;
        }
        p = Vec3::new(p.x() / w, p.y() / w, p.z() / w);
        du -= p * dw;
        du = Vec3::new(du.x() / w, du.y() / w, du.z() / w);
        Some((Point3::new(p.x(), p.y(), p.z()), du))
    }
}

struct GeneratorReuse<'a, 's> {
    axes: Option<GeneratorAxes<'a, 's>>,
    quadratic: Option<QuadraticRow>,
    /// Adjacent v spans share the endpoint just evaluated, bit for bit.
    previous: &'a mut Option<(u64, Point3, Vec3)>,
}

/// Integrate a straight generator analytically, with a stricter closure area.
///
/// On one positive-weight degree-one span, v is a monotone rational
/// reparameterization of the segment P0 -> P1. In its linear coordinate s,
/// N(s) = ((1-s) P0_u + s P1_u) x (P1-P0). Its vector area and (P-R).N
/// integrate at the mean normal (the generator dotted with either normal is
/// zero). Trimming adds terms parallel to the generator to the endpoint u
/// derivatives; their cross product is zero too. The closure denominator uses
/// |integral N| <= integral |N|, never a larger area.
fn add_ruled_generator(
    acc: &mut Accumulator,
    surface: &NurbsSurface,
    (u, weight): (f64, f64),
    (a, b): (f64, f64),
    reference: Point3,
    scratch: &mut DerivativeScratch,
    reuse: GeneratorReuse<'_, '_>,
) -> Result<(), CheckError> {
    let domain = surface.domain_v();
    if a < domain.0 || b > domain.1 {
        return Err(CheckError::IntegrationFailed(
            "ruled trim exceeds the knot domain".into(),
        ));
    }
    let mut endpoint = |v: f64| {
        if let Some(value) = reuse.quadratic.and_then(|row| row.endpoint(surface, v)) {
            return value;
        }
        if let Some((u_axis, params, v_axis)) = reuse.axes
            && let Ok(index) = params.binary_search_by(|p| p.total_cmp(&v))
            && let Some((p, du, _)) = surface.first_order_at(u_axis, 0, v_axis, index)
        {
            return (Point3::new(p.x(), p.y(), p.z()), du);
        }
        let (p, du, _, _, _) = surface.span_hinted_point_and_partials_with_scratch(u, v, scratch);
        (p, du)
    };
    let (p0, du0) = reuse
        .previous
        .as_ref()
        .filter(|(bits, _, _)| *bits == a.to_bits())
        .map_or_else(|| endpoint(a), |&(_, p, du)| (p, du));
    let (p1, du1) = endpoint(b);
    *reuse.previous = Some((b.to_bits(), p1, du1));
    let n = ((du0 + du1) * 0.5).cross(p1 - p0);
    let length = n.length();
    acc.area += weight * length;
    if acc.bounds {
        // `|p − R|` is convex along the generator: its ends bound it.
        acc.track_offset(p0 - reference);
        acc.track_offset(p1 - reference);
        acc.bound_n += weight.abs() * length;
        if let Some(out_reference) = acc.out_reference {
            let p = p0 - out_reference;
            acc.out_subnormal |= has_subnormal(p);
            acc.out[0] += weight * acc.out_weight * p.dot(n) / 3.0;
        }
    }
    acc.vol += weight * (p0 - reference).dot(n) / 3.0;
    acc.nx += weight * n.x();
    acc.ny += weight * n.y();
    acc.nz += weight * n.z();
    Ok(())
}

/// Choose the UV domain a face's quadrature runs over, and how its boundary
/// trims it.
///
/// The dense boundary polygon is the reliable signal for a face's true
/// parametric extent: sparse edge endpoints can
/// under-span full-revolution faces (a cone's lateral face reports a narrow
/// u-range though its boundary wraps the full 2pi). A face that wraps the
/// full period in u, or whose boundary collapses onto a seam or pole, cannot
/// be trimmed by a UV polygon — the apex/pole/seam folds the polygon and the
/// point-in-polygon test rejects valid interior samples. Those cases integrate
/// the analytic surface over its true domain instead, and only the face's
/// holes are removed.
fn integrate_with_trimming<S: ParametricSurface, const AREA_ONLY: bool>(
    surface: &S,
    u_range: (f64, f64),
    v_range: (f64, f64),
    rule: IntegrationRule<'_>,
    sign: f64,
    uv: &FaceUv,
    scale: PatchScale,
) -> Result<FaceContribution, CheckError> {
    integrate_with_trimming_to_pole::<_, AREA_ONLY>(
        surface, u_range, v_range, rule, sign, uv, scale, None,
    )
}

/// [`integrate_with_trimming`] with an explicit pole for the single-rim
/// (polar cap) case. A sphere has two poles and the rim's winding picks the
/// interior side; a cone has one apex, at `apex_v`, and a single-rim cone
/// face always closes on it regardless of how the rim is wound.
macro_rules! define_trimmed_integrator {
    ($name:ident, $integrate:ident) => {
        #[allow(clippy::too_many_arguments)]
        fn $name<S: ParametricSurface, const AREA_ONLY: bool>(
            surface: &S,
            u_range: (f64, f64),
            v_range: (f64, f64),
            rule: IntegrationRule<'_>,
            sign: f64,
            uv: &FaceUv,
            scale: PatchScale,
            apex_v: Option<f64>,
        ) -> Result<FaceContribution, CheckError> {
            with_trimmed_domain((u_range, v_range), uv, apex_v, &|(u, v), trim| {
                $integrate::<_, AREA_ONLY>(surface, u, v, rule, sign, trim, scale)
            })
        }
    };
}

// Domain selection depends on the outline, not on the surface type or
// the requested moments. Dispatch once per domain, never per sample.
// The callback borrows the wrapping bands only for the duration of the read.
type DomainReader<'a> = dyn Fn(UvBounds, &UvTrim<'_>) -> Result<FaceContribution, CheckError> + 'a;

#[inline(never)]
fn with_trimmed_domain(
    (u_range, v_range): UvBounds,
    uv: &FaceUv,
    apex_v: Option<f64>,
    integrate: &DomainReader<'_>,
) -> Result<FaceContribution, CheckError> {
    if uv.boundary.points.len() < 3 {
        return integrate((u_range, v_range), &UvTrim::holes_of(uv));
    }

    let u_min = uv
        .boundary
        .points
        .iter()
        .map(|p| p.x())
        .fold(f64::INFINITY, f64::min);
    let v_min = uv
        .boundary
        .points
        .iter()
        .map(|p| p.y())
        .fold(f64::INFINITY, f64::min);
    let v_max = uv
        .boundary
        .points
        .iter()
        .map(|p| p.y())
        .fold(f64::NEG_INFINITY, f64::max);
    let tau = std::f64::consts::TAU;
    let winding = uv.boundary.u_winding();
    let branch = trimmed_branch(uv, apex_v.is_some());

    if branch == TrimmedBranch::PolarCap {
        // Polar cap (e.g. a sphere hemisphere bounded only by one latitude
        // circle): the cap runs from that latitude to a pole. The winding sign
        // (CCW vs CW boundary) selects which pole — the boundary's interior
        // side — so the two hemispheres do not both integrate the whole sphere.
        let v_pole = apex_v.unwrap_or(if winding >= 0.0 { v_range.1 } else { v_range.0 });
        // A full-revolution hole at a latitude between the outer circle and the
        // pole (the drilled-tunnel rim) clips the cap into a band: integrate
        // only from the outer latitude to the hole, not on to the pole.
        let v_far = uv
            .hole_vs
            .iter()
            .copied()
            // Same side of v_min as the pole (strict same sign → positive
            // product), and not coincident with v_min.
            .filter(|&hv| (hv - v_min) * (v_pole - v_min) > 0.0 && (hv - v_min).abs() > 1e-9)
            .min_by(|a, b| (a - v_min).abs().total_cmp(&(b - v_min).abs()))
            .unwrap_or(v_pole);
        let v_dom = (v_min.min(v_far), v_min.max(v_far));
        let window = (u_min, u_min + tau);
        match pockets_near_window(uv, window) {
            Some(pockets) => integrate((window, v_dom), &UvTrim::new(None, &pockets, &[], true)),
            None => integrate((window, v_dom), &UvTrim::pockets_of(uv)),
        }
    } else if branch == TrimmedBranch::Strands {
        // An outer wire that wraps the axis with no seam and climbs and
        // falls (an oblique section's rim), or a latitude outer wire
        // over an inner one that does: the face runs from the rim to
        // the cone's apex, or between the wrapping rims of a band, not
        // over the band of the outer rim's own `v` extent (nor from the
        // latitude to the inner rim's mean `v`), which read such faces
        // several percent to several times off. Every wrapping loop is
        // a strand of that boundary; the face is where an odd number of
        // them lie above.
        let mut bands = vec![uv.boundary.clone().oriented_along_u()];
        bands.extend(uv.bands.iter().cloned());
        let (lo, hi) = bands
            .iter()
            .flat_map(|band| band.points.iter().map(|p| p.y()))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| {
                (lo.min(v), hi.max(v))
            });
        let v_dom = match apex_v {
            None => (lo, hi),
            // A strand at the apex (a sampled degenerate apex edge)
            // projects to it only to rounding.
            Some(apex) if apex <= 1e-9f64.mul_add(hi - lo, lo) => (apex.min(lo), hi),
            // Below the apex (`v < 0`) the cone's chart is the
            // carrier's mirror image across its axis, which reads the
            // area but not the moments; across it, the boundary is not
            // on one nappe. The cone arm charts every face at `v > 0`
            // (`upper_nappe_cone`), so only a strand it cannot place
            // gets here: refuse rather than return either.
            Some(_) => {
                return Err(CheckError::IntegrationFailed(
                    "a cone face's wrapping boundary reaches below its apex".into(),
                ));
            }
        };
        integrate(
            ((u_min, u_min + tau), v_dom),
            &UvTrim::wrapping_boundary(&uv.pockets, &bands),
        )
    } else if branch == TrimmedBranch::FullRevolution {
        // A lone wrapping loop on a cylinder bounds no finite face on
        // its own: integrate the whole revolution over its v-extent,
        // as this path always has.
        integrate(
            ((u_min, u_min + tau), (v_min, v_max)),
            &UvTrim::holes_of(uv),
        )
    } else if branch == TrimmedBranch::Collapsed {
        // Collapsed polygon (e.g. a closed torus whose seam projects to a
        // point): trust the analytic full-domain range from `face_uv_bounds`.
        integrate((u_range, v_range), &UvTrim::holes_of(uv))
    } else if let TrimmedBranch::WiderThanOneTurn(u_max) = branch {
        // The outline closes without winding (it climbs a seam and
        // comes back down it) yet spans more than one period: a full
        // rim plus a tab beyond it, as on a thread's chamfer cone.
        // Wrapping abscissae into one period around the outline's
        // centre cannot read such a loop: part of it is counted twice
        // and part never. It is simple in the unwrapped chart, so
        // integrate it there, over its own extent, unwrapped.
        integrate(
            ((u_min, u_max), v_range),
            &UvTrim::new(Some(&uv.boundary), &[], &[], false),
        )
    } else {
        integrate((u_range, v_range), &UvTrim::boundary_of(uv))
    }
}

/// The reading `define_trimmed_integrator` takes of a face's projected
/// trim, decided once here for the integrator and for
/// [`nurbs_trim_steps_across_period`] alike.
#[derive(Debug, Clone, Copy, PartialEq)]
enum TrimmedBranch {
    /// Fewer than three boundary points: the window less the holes.
    NoBoundary,
    /// A wrapping boundary at one `v`, closed at a pole.
    PolarCap,
    /// Wrapping loops read as the strands of the boundary.
    Strands,
    /// A lone wrapping loop: the whole revolution over its `v` extent.
    FullRevolution,
    /// A boundary enclosing no area: the window less the holes.
    Collapsed,
    /// An outline spanning more than one turn, read unwrapped to this `u`.
    WiderThanOneTurn(f64),
    /// The window, trimmed to the boundary and its holes.
    Boundary,
}

/// Which [`TrimmedBranch`] the trimmed rule reads `uv` by; `apex` says the
/// carrier has an apex (a cone).
fn trimmed_branch(uv: &FaceUv, apex: bool) -> TrimmedBranch {
    let points = &uv.boundary.points;
    if points.len() < 3 {
        return TrimmedBranch::NoBoundary;
    }
    let u_min = points.iter().map(|p| p.x()).fold(f64::INFINITY, f64::min);
    let (v_min, v_max) = points
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
            (lo.min(p.y()), hi.max(p.y()))
        });
    // Winding number of the boundary around the periodic u-axis: ±TAU for a
    // face that wraps a full revolution, ~0 for a partially-trimmed face.
    let winding = uv.boundary.u_winding();
    let full_revolution = uv.u_periodic && winding.abs() >= std::f64::consts::TAU - WRAP_EPS;
    let v_degenerate = (v_max - v_min) <= 1e-9;
    // Whether the face's wrapping loops are the strands of its boundary
    // (see the strand branch of `define_trimmed_integrator`): a seamless
    // outer wire that wraps, climbing and falling itself, or a latitude with
    // an inner wire that wraps and climbs and falls.
    let wavy_band = uv.bands.iter().any(|band| {
        let (lo, hi) = band
            .points
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                (lo.min(p.y()), hi.max(p.y()))
            });
        hi - lo > 1e-9
    });
    let strands = full_revolution
        && uv.seamless_outer
        && if v_degenerate {
            wavy_band
        } else {
            apex || !uv.bands.is_empty()
        };
    if full_revolution && v_degenerate && !strands {
        TrimmedBranch::PolarCap
    } else if strands {
        TrimmedBranch::Strands
    } else if full_revolution {
        TrimmedBranch::FullRevolution
    } else if uv.boundary.area() <= DEGENERATE_UV_AREA {
        TrimmedBranch::Collapsed
    } else if let Some(u_max) = wider_than_one_turn(uv, u_min) {
        TrimmedBranch::WiderThanOneTurn(u_max)
    } else {
        TrimmedBranch::Boundary
    }
}

/// The far end of `uv`'s outer outline in `u` when the outline, unwrapped
/// from `u_min`, spans more than one period of a periodic `u` and the face
/// has no inner wires; `None` otherwise.
fn wider_than_one_turn(uv: &FaceUv, u_min: f64) -> Option<f64> {
    if !uv.u_periodic || !uv.pockets.is_empty() || !uv.bands.is_empty() {
        return None;
    }
    let u_max = uv
        .boundary
        .points
        .iter()
        .map(|p| p.x())
        .fold(f64::NEG_INFINITY, f64::max);
    (u_max - u_min > std::f64::consts::TAU + WRAP_EPS).then_some(u_max)
}

define_trimmed_integrator!(integrate_with_trimming_to_pole, integrate_parametric);
define_trimmed_integrator!(
    integrate_cylinder_with_trimming,
    integrate_cylinder_parametric
);

#[cfg(test)]
mod polynomial_boundary_tests;

#[cfg(test)]
mod tests {
    #![allow(clippy::expect_used, clippy::unwrap_used)]

    use super::*;
    use remus_math::vec::{Point3, Vec3};

    #[test]
    fn horn_pocket_axis_pole_only_disables_angular_separation() {
        use remus_math::{nurbs::curve::NurbsCurve, surfaces::ToroidalSurface};
        use remus_topology::{
            edge::Edge,
            vertex::Vertex,
            wire::{OrientedEdge, Wire},
        };
        // Isolate the control-hull proof. The middle pole is on the axis,
        // but the curve itself never reaches it.
        let mut topo = Topology::new();
        let mut pocket = |z, next| {
            let p = Point3::new(4., 0., z);
            let curve = NurbsCurve::new(
                3,
                vec![0., 0., 0., 0., 1., 1., 1., 1.],
                vec![p, Point3::new(0., 0., z), Point3::new(4., 1., next), p],
                vec![1.; 4],
            )
            .unwrap();
            let v = topo.add_vertex(Vertex::new(p, 1e-7));
            let e = topo.add_edge(Edge::new(v, v, EdgeCurve::NurbsCurve(curve)));
            topo.add_wire(Wire::new(vec![OrientedEdge::new(e, true)], true).unwrap())
        };
        let (outer, up, down, nearby) = (
            pocket(0., 0.),
            pocket(1., 1.),
            pocket(-1., -1.),
            pocket(1., 1.),
        );
        let after_axis = pocket(-1., 1.);
        let t = ToroidalSurface::new(Point3::new(0., 0., 0.), 4., 4.).unwrap();
        let separated = |second| {
            let face = Face::new(outer, vec![up, second], FaceSurface::Torus(t.clone()));
            separate_horn_pockets(&topo, &face, &t).unwrap()
        };
        assert!(separated(down));
        assert!(!separated(nearby));
        assert!(!separated(after_axis));
    }

    // A many-span fitted loop away from the seam, shared by the face with
    // the hole and the patch filling it. Only the trim readers are tested.
    fn fitted_oval(
        topo: &mut Topology,
        width: f64,
        seam: usize,
        forward: bool,
    ) -> remus_topology::wire::WireId {
        use remus_math::nurbs::curve::NurbsCurve;
        use remus_topology::edge::Edge;
        use remus_topology::test_utils::unit_cylinder_point;
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};
        let mut points: Vec<_> = (0..193)
            .map(|i| {
                let t = std::f64::consts::TAU * f64::from(i) / 193.0;
                unit_cylinder_point(2.0 + width * t.cos(), 2.0 + width * t.sin())
            })
            .collect();
        points.push(points[0]);
        let knots = std::iter::once(0.0)
            .chain((0..=193).map(|i| f64::from(i) / 193.0))
            .chain([1.0])
            .collect();
        let v = topo.add_vertex(Vertex::new(points[seam], 1e-7));
        let curve = NurbsCurve::new(1, knots, points, vec![1.0; 194]).unwrap();
        let e = topo.add_edge(Edge::new(v, v, EdgeCurve::NurbsCurve(curve)));
        topo.add_wire(Wire::new(vec![OrientedEdge::new(e, forward)], true).unwrap())
    }

    #[test]
    fn fitted_oval_retains_the_shared_grid_after_seam_splicing() {
        for seam in [0, 1] {
            let mut previous = None;
            for forward in [true, false] {
                use remus_topology::test_utils::{RingedCylinderSpec, make_ringed_cylinder_face};
                let mut topo = Topology::new();
                let fixture = make_ringed_cylinder_face(
                    &mut topo,
                    &RingedCylinderSpec {
                        outer_arcs: 1,
                        outer_start: 0,
                        ring_arcs: 4,
                        ring_start: 0,
                        tail: false,
                        descending_rims: false,
                        ring_winds_with_outer: false,
                        ring_first: false,
                        outer_nurbs: false,
                        ring_lift: 0.0,
                        outer_nurbs_descending: false,
                        second_slit: None,
                    },
                );
                let wall = topo.face(fixture.face).unwrap().clone();
                let rim = fitted_oval(&mut topo, 0.2, seam, forward);
                let patch = topo.add_face(Face::new(rim, vec![], wall.surface().clone()));
                let mut holes = wall.inner_wires().to_vec();
                holes.push(rim);
                let wall =
                    topo.add_face(Face::new(wall.outer_wire(), holes, wall.surface().clone()));
                let grid = crate::util::face_polygon(&topo, patch).unwrap();
                assert_eq!(grid.len(), 256);
                let (_, holes) = crate::util::face_trim_polygons(&topo, wall).unwrap();
                assert_eq!(
                    holes.len(),
                    1,
                    "the slit and ring must splice into the outer walk"
                );
                assert_eq!(
                    holes,
                    crate::util::face_trim_hole_polygons(&topo, wall).unwrap()
                );
                // This reader also adds knot-span samples. Keep those too.
                assert!(holes[0].len() > grid.len());
                if let Some(len) = previous {
                    assert_eq!(
                        holes[0].len(),
                        len,
                        "reversing the hole must not duplicate the seam"
                    );
                }
                previous = Some(holes[0].len());
                for p in grid {
                    assert!(
                        holes[0].iter().any(|q| (*q - p).length() < 1e-12),
                        "missing {p:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn fitted_oval_with_pockets_respects_the_whole_face_budget() {
        use remus_math::surfaces::CylindricalSurface;
        let mut topo = Topology::new();
        let rim = fitted_oval(&mut topo, 0.2, 0, true);
        let hole = fitted_oval(&mut topo, 0.04, 0, true);
        let s =
            CylindricalSurface::new(Point3::new(0., 0., 0.), Vec3::new(0., 0., 1.), 1.).unwrap();
        // Repeated wire IDs below exercise the sampler budget only.
        for (n, expected) in [(0, 256), (1, 256), (30, 256), (31, 128), (32, 0)] {
            let fid = topo.add_face(Face::new(
                rim,
                vec![hole; n],
                FaceSurface::Cylinder(s.clone()),
            ));
            if expected == 0 {
                assert!(check_trim_point_budget(&topo, topo.face(fid).unwrap()).is_err());
                continue;
            }
            let (_, outline) = face_uv_bounds(
                &topo,
                fid,
                &|p| s.project_point(p),
                true,
                false,
                ((0.0, std::f64::consts::TAU), (0.0, 4.0)),
            )
            .unwrap();
            assert_eq!(outline.unwrap().points.len(), expected, "{n} pockets");
        }
    }

    fn angular_rectangle(u: (f64, f64), v: (f64, f64)) -> UvLoop {
        // Already unwrapped, as produced by build_face_uv. A single straight
        // polygon side may exceed PI; it must not be shortest-step unwrapped.
        UvLoop::new(
            vec![
                Point2::new(u.0, v.0),
                Point2::new(u.1, v.0),
                Point2::new(u.1, v.1),
                Point2::new(u.0, v.1),
            ],
            false,
            false,
        )
    }

    fn angular_trim_area(uv: &FaceUv, bounds: UvBounds) -> f64 {
        let trim = UvTrim::holes_of(uv);
        // Rectangle boundaries have piecewise constant accepted height. This
        // exact area sum checks clipping/union independently of quadrature.
        trim.u_breaks(bounds.0)
            .windows(2)
            .map(|w| {
                (w[1] - w[0])
                    * trim
                        .v_spans(f64::midpoint(w[0], w[1]), bounds.1)
                        .iter()
                        .map(|(lo, hi)| hi - lo)
                        .sum::<f64>()
            })
            .sum()
    }

    #[test]
    fn torus_pocket_images_remove_the_same_patch_across_both_seams() {
        use std::f64::consts::{FRAC_PI_2, TAU};
        let pockets = vec![
            angular_rectangle((1.0, 2.0), (0.25, 2.89)),
            // This disjoint pocket crosses both periodic seams.
            angular_rectangle((-0.2, 0.2), (-0.3, 0.3)),
        ];
        let removed_area = 2.64 + 0.4 * 0.6;
        // Different cyclic starts of a full tube window; a seam can cut a
        // pocket, separate the two pockets, or leave both in one branch.
        for start in [0.0, FRAC_PI_2, 3.0 * FRAC_PI_2, TAU, -TAU] {
            let bounds = ((0.0, TAU), (start, start + TAU));
            let mut uv = FaceUv {
                boundary: angular_rectangle(bounds.0, bounds.1),
                pockets: pockets.clone(),
                u_periodic: true,
                ..FaceUv::default()
            };
            assert!(align_torus_pockets(&mut uv, bounds, 2).unwrap());
            assert!((angular_trim_area(&uv, bounds) - (TAU * TAU - removed_area)).abs() < 1e-11);
            let trim = UvTrim::holes_of(&uv);
            let inside = start + (1.0 - start).rem_euclid(TAU);
            assert!(!trim.accepts(1.5, inside), "start={start}");
            assert!(trim.accepts(3.0, inside), "start={start}");
        }
    }

    /// A closed degree-one spline of `spans` spans, alone in its wire. Only
    /// the trim planner reads it, which counts spans and budget points.
    fn spline_loop(topo: &mut Topology, spans: u32) -> remus_topology::wire::WireId {
        use remus_math::nurbs::curve::NurbsCurve;
        use remus_topology::edge::Edge;
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};
        let mut points: Vec<_> = (0..spans)
            .map(|i| {
                let t = std::f64::consts::TAU * f64::from(i) / f64::from(spans);
                Point3::new(6.0 + t.cos(), 0.0, t.sin())
            })
            .collect();
        points.push(points[0]);
        let knots = std::iter::once(0.0)
            .chain((0..=spans).map(|i| f64::from(i) / f64::from(spans)))
            .chain([1.0])
            .collect();
        let weights = vec![1.0; points.len()];
        let v = topo.add_vertex(Vertex::new(points[0], 1e-7));
        let curve = NurbsCurve::new(1, knots, points, weights).unwrap();
        let e = topo.add_edge(Edge::new(v, v, EdgeCurve::NurbsCurve(curve)));
        topo.add_wire(Wire::new(vec![OrientedEdge::new(e, true)], true).unwrap())
    }

    #[test]
    fn torus_loop_samples_depend_on_the_loop_alone() {
        let mut topo = Topology::new();
        for (spans, samples) in [
            (8, 128),
            (64, 128),
            (65, 256),
            (86, 256),
            (334, 1024),
            (5000, 1024),
        ] {
            let wire = spline_loop(&mut topo, spans);
            assert_eq!(
                torus_loop_samples(&topo, wire).unwrap(),
                samples,
                "{spans} spans"
            );
        }
    }

    /// The level a torus face reads its loops at, against the allowance
    /// [`check_trim_point_budget`] leaves: every refined loop at its own
    /// finest samples while the extra points fit (an exact fit included),
    /// fewer at a coarser level, and the default reading when no refined
    /// level fits. Repeated hole wires exercise only the point budget.
    #[test]
    fn torus_trim_levels_fit_the_point_budget() {
        use remus_math::surfaces::ToroidalSurface;
        let mut topo = Topology::new();
        let outer = spline_loop(&mut topo, 8);
        let waist = spline_loop(&mut topo, 334);
        let cap = spline_loop(&mut topo, 86);
        let torus =
            FaceSurface::Torus(ToroidalSurface::new(Point3::new(0., 0., 0.), 6., 2.).unwrap());
        // The finest level that fits, as the integrator's torus arm finds it.
        let chosen = |face: &Face| {
            let mut level = torus_finest_level(&topo, face).unwrap();
            loop {
                if let Some(loops) = torus_trim_samples(&topo, face, level).unwrap() {
                    return Some(loops);
                }
                if level <= TRIM_SAMPLES {
                    return None;
                }
                level /= 2;
            }
        };
        let counts = |loops: &[(remus_topology::wire::WireId, usize)]| {
            loops.iter().map(|&(_, n)| n).collect::<Vec<_>>()
        };

        // A disc bounded by one waist reads it at its finest.
        let disc = Face::new(waist, vec![], torus.clone());
        assert_eq!(counts(&chosen(&disc).unwrap()), [1024]);

        // 128 for the outer wire and each hole; 896 extra per waist at 1024.
        for (waists, level) in [(1, 1024), (3, 1024), (4, 512), (7, 512), (8, 256)] {
            let face = Face::new(outer, vec![waist; waists], torus.clone());
            let loops = chosen(&face).unwrap();
            assert_eq!(loops[0].1, TRIM_SAMPLES, "{waists} waists");
            assert!(
                loops[1..].iter().all(|&(_, n)| n == level),
                "{waists} waists: {:?}",
                counts(&loops)
            );
            let extra: usize = loops.iter().map(|&(_, n)| n - TRIM_SAMPLES).sum();
            assert!(extra <= check_trim_point_budget(&topo, &face).unwrap());
        }
        // An outline read with 256 samples, three waists and three caps: the
        // allowance 4096 - 7 * 128 = 3200 is exactly the extra 128 + 3 * 896
        // + 3 * 128, and the face takes every loop at its finest. One cap
        // more and the waists drop to 512; the caps keep their 256.
        let face = Face::new(cap, vec![waist, waist, waist, cap, cap, cap], torus.clone());
        assert_eq!(check_trim_point_budget(&topo, &face).unwrap(), 3200);
        assert_eq!(
            counts(&chosen(&face).unwrap()),
            [256, 1024, 1024, 1024, 256, 256, 256]
        );
        let face = Face::new(
            cap,
            vec![waist, waist, waist, cap, cap, cap, cap],
            torus.clone(),
        );
        assert_eq!(
            counts(&chosen(&face).unwrap()),
            [256, 512, 512, 512, 256, 256, 256, 256]
        );
        // Thirty holes leave 128 points: no refined level fits, and the
        // face keeps the default reading.
        let face = Face::new(outer, vec![waist; 30], torus);
        assert!(chosen(&face).is_none());
        // A face that is not a torus is never refined.
        let plane = Face::new(
            waist,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0., 1., 0.),
                d: 0.,
            },
        );
        assert_eq!(torus_finest_level(&topo, &plane).unwrap(), TRIM_SAMPLES);
        assert!(torus_trim_samples(&topo, &plane, 1024).unwrap().is_none());
    }

    #[test]
    fn torus_pocket_images_keep_the_sampler_corner_marks() {
        // A hole keeps its smooth span limits once moved into the window,
        // as the same loop has them as an outline; the window's cuts are
        // corners, and a loop without corner marks stays without them.
        let marks = [true, false, false, true, false, false];
        let mut pocket = UvLoop::new(
            vec![
                Point2::new(0.0, 0.0),
                Point2::new(1.0, -0.5),
                Point2::new(2.0, 0.0),
                Point2::new(2.0, 1.0),
                Point2::new(1.0, 1.5),
                Point2::new(0.0, 1.0),
            ],
            false,
            false,
        );
        pocket.corners = marks.to_vec();
        let image = torus_pocket_image(&pocket, (0.5, 0.0), (-0.2, 1.2)).unwrap();
        assert_eq!(image.corners.len(), image.points.len());
        let mut cuts = 0;
        for (point, &corner) in image.points.iter().zip(&image.corners) {
            let source = pocket.points.iter().position(|p| {
                (p.x() + 0.5 - point.x()).abs() < 1e-15 && (p.y() - point.y()).abs() < 1e-15
            });
            if let Some(i) = source {
                assert_eq!(corner, marks[i], "point {i}");
            } else {
                assert!(corner, "a cut at {point:?} is a corner");
                cuts += 1;
            }
        }
        assert_eq!(cuts, 4);

        pocket.corners.clear();
        let image = torus_pocket_image(&pocket, (0.5, 0.0), (-0.2, 1.2)).unwrap();
        assert!(image.corners.is_empty());
    }

    #[test]
    fn torus_pocket_images_clip_to_a_narrower_window() {
        use std::f64::consts::TAU;
        let bounds = ((0.0, 2.0), (TAU - 0.1, TAU + 0.2));
        let mut uv = FaceUv {
            boundary: angular_rectangle(bounds.0, bounds.1),
            pockets: vec![angular_rectangle((0.5, 1.5), (-0.3, 0.3))],
            u_periodic: true,
            ..FaceUv::default()
        };
        assert!(align_torus_pockets(&mut uv, bounds, 1).unwrap());
        assert_eq!(uv.pockets.len(), 1);
        assert!((angular_trim_area(&uv, bounds) - 0.3).abs() < 1e-12);

        // Slanted sides cross the ends of a narrower window between existing
        // vertices. The removed height is (u/2 + 1/2) then (3/2 - u/2), so
        // the exact clipped area is 3/2. Without the new clipping breaks a
        // single midpoint across u in [0, 2] reports area 2 instead.
        let bounds = ((0.0, 2.0), (0.0, 1.0));
        let mut uv = FaceUv {
            pockets: vec![UvLoop::new(
                vec![
                    Point2::new(0.0, -0.5),
                    Point2::new(2.0, 0.5),
                    Point2::new(2.0, 1.5),
                    Point2::new(0.0, 0.5),
                ],
                false,
                false,
            )],
            u_periodic: true,
            ..FaceUv::default()
        };
        assert!(align_torus_pockets(&mut uv, bounds, 1).unwrap());
        assert!((angular_trim_area(&uv, bounds) - 0.5).abs() < 1e-12);

        // Clipping this concave U leaves two disjoint unit squares. The
        // boundary bridges produced by half-plane clipping carry zero area.
        let outline = vec![
            Point2::new(0.0, -1.0),
            Point2::new(3.0, -1.0),
            Point2::new(3.0, 2.0),
            Point2::new(2.0, 2.0),
            Point2::new(2.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(1.0, 2.0),
            Point2::new(0.0, 2.0),
        ];
        let bounds = ((0.0, 4.0), (0.5, 1.5));
        for reverse in [false, true] {
            for start in 0..outline.len() {
                let mut points = outline.clone();
                points.rotate_left(start);
                if reverse {
                    points.reverse();
                }
                let mut uv = FaceUv {
                    pockets: vec![UvLoop::new(points, false, false)],
                    u_periodic: true,
                    ..FaceUv::default()
                };
                assert!(align_torus_pockets(&mut uv, bounds, 1).unwrap());
                assert!((angular_trim_area(&uv, bounds) - 2.0).abs() < 1e-12);
                let trim = UvTrim::holes_of(&uv);
                assert!(!trim.accepts(0.5, 1.0));
                assert!(trim.accepts(1.5, 1.0));
                assert!(!trim.accepts(2.5, 1.0));
            }
        }
    }

    #[test]
    fn torus_pocket_images_normalize_u_before_building_quadrature_breaks() {
        use remus_math::surfaces::ToroidalSurface;
        use std::f64::consts::TAU;
        let bounds = ((-TAU + 0.1, 0.1), (4.71, 4.71 + TAU));
        let mut uv = FaceUv {
            // Its tube coordinates already lie in the domain, but one of its
            // seam components lies two turns of u away from it.
            pockets: vec![angular_rectangle((6.2, 6.8), (0.25 + TAU, 2.89 + TAU))],
            u_periodic: true,
            ..FaceUv::default()
        };
        let exact_area = TAU * TAU - 0.6 * 2.64;
        assert!((angular_trim_area(&uv, bounds) - exact_area).abs() > 0.1);
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 5.0, 2.0).unwrap();
        let expected = 40.0 * std::f64::consts::PI.powi(2)
            - 0.6 * (10.0 * 2.64 + 4.0 * (2.89_f64.sin() - 0.25_f64.sin()));
        let area = |uv: &FaceUv| {
            integrate_parametric::<_, true>(
                &torus,
                bounds.0,
                bounds.1,
                IntegrationRule {
                    order: 5,
                    adaptive: None,
                    knots: None,
                    reference: Point3::new(0.0, 0.0, 0.0),
                    moments: MomentRequest::Full,
                    ruled_guard: false,
                    flux: None,
                    cone_apex: None,
                    boundary: None,
                },
                1.0,
                &UvTrim::holes_of(uv),
                PatchScale::ANGULAR,
            )
            .unwrap()
            .area
        };
        // The quadrature finds it there; one turn either way does not reach.
        assert!((area(&uv) - expected).abs() < 1e-7);
        assert!(align_torus_pockets(&mut uv, bounds, 1).unwrap());
        assert!((angular_trim_area(&uv, bounds) - exact_area).abs() < 1e-11);
        assert!((area(&uv) - expected).abs() < 1e-7);
    }

    #[test]
    fn torus_pocket_images_preflight_all_holes_before_budgeting() {
        use std::f64::consts::TAU;
        let bounds = ((0.0, TAU), (0.0, TAU));
        let mut ordinary = angular_rectangle((0.5, 1.5), (-0.3, 0.3));
        ordinary.points = ordinary.points.repeat(512);
        let mut unsupported = angular_rectangle((2.0, 3.0), (0.0, TAU + 0.1));
        unsupported.points = unsupported.points.repeat(128);
        let mut boundary = angular_rectangle(bounds.0, bounds.1);
        boundary.points = boundary.points.repeat(128);
        assert_eq!(
            boundary.points.len() + ordinary.points.len() + unsupported.points.len(),
            3072
        );
        for pockets in [
            vec![ordinary.clone(), unsupported.clone()],
            vec![unsupported, ordinary.clone()],
        ] {
            let mut uv = FaceUv {
                boundary: boundary.clone(),
                pockets,
                u_periodic: true,
                ..FaceUv::default()
            };
            let before = format!("{uv:?}");
            assert!(!align_torus_pockets(&mut uv, bounds, 2).unwrap());
            assert_eq!(format!("{uv:?}"), before);
        }
        let mut qualified = FaceUv {
            boundary,
            pockets: vec![ordinary],
            u_periodic: true,
            ..FaceUv::default()
        };
        assert!(matches!(
            align_torus_pockets(&mut qualified, bounds, 1),
            Err(CheckError::IntegrationFailed(_))
        ));
    }

    #[test]
    fn torus_pocket_images_leave_unqualified_charts_unchanged() {
        use std::f64::consts::TAU;
        let bounds = ((0.0, TAU), (0.0, TAU));
        let ordinary = angular_rectangle((0.5, 1.5), (-0.3, 0.3));
        // A tube-wrapping loop with nonzero projected area, and a loop wider
        // than one tube period, are deliberately outside this repair.
        let wrapping = UvLoop::new(
            (0..32)
                .map(|i| {
                    let v = TAU * f64::from(i) / 32.0;
                    Point2::new(1.0 + 0.1 * v.sin(), v)
                })
                .collect(),
            false,
            false,
        );
        let mut nonfinite = ordinary.clone();
        nonfinite.points[0] = Point2::new(0.5, f64::NAN);
        for (bounds, unsupported, periodic) in [
            (((0.0, TAU), (0.0, TAU + 0.01)), ordinary.clone(), true),
            (
                bounds,
                angular_rectangle((0.5, 1.5), (0.0, TAU + 0.01)),
                true,
            ),
            (bounds, wrapping, true),
            (bounds, nonfinite, true),
            (bounds, ordinary.clone(), false),
        ] {
            let mut uv = FaceUv {
                boundary: angular_rectangle(bounds.0, bounds.1),
                pockets: vec![ordinary.clone(), unsupported],
                u_periodic: periodic,
                ..FaceUv::default()
            };
            let before = format!("{uv:?}");
            assert!(!align_torus_pockets(&mut uv, bounds, 2).unwrap());
            assert_eq!(format!("{uv:?}"), before);
        }
        // An original wrapping/degenerate wire can have been discarded by
        // build_face_uv. Seeing one ordinary pocket does not qualify that
        // mixed face: its complete original hole set must still be present.
        let mut uv = FaceUv {
            pockets: vec![ordinary],
            u_periodic: true,
            ..FaceUv::default()
        };
        let before = format!("{uv:?}");
        assert!(!align_torus_pockets(&mut uv, bounds, 2).unwrap());
        assert_eq!(format!("{uv:?}"), before);
    }

    #[test]
    fn torus_pocket_images_preserve_the_existing_point_budget() {
        use std::f64::consts::TAU;
        let bounds = ((0.0, TAU), (0.0, TAU));
        let mut pocket = angular_rectangle((0.5, 1.5), (-0.3, 0.3));
        // Repeated vertices do not change its region. The original outline
        // fits, but two seam images would exceed the unchanged work ceiling.
        pocket.points = pocket.points.repeat(MAX_TRIM_POINTS / 8);
        let mut uv = FaceUv {
            boundary: angular_rectangle(bounds.0, bounds.1),
            pockets: vec![pocket],
            u_periodic: true,
            ..FaceUv::default()
        };
        let before = format!("{uv:?}");
        // The torus arm reads this refusal as the budget's, and retries at a
        // coarser level when its loops were refined.
        let error = align_torus_pockets(&mut uv, bounds, 1).unwrap_err();
        assert!(is_trim_budget_error(&error), "{error:?}");
        assert!(!is_trim_budget_error(&CheckError::IntegrationFailed(
            "unresolved pocket on a perforated horn torus".into()
        )));
        assert_eq!(format!("{uv:?}"), before);
    }

    /// A loop records whether its `2π` unwrap lifted a sample by a turn
    /// (re-check of 0f2c700a): on a carrier of period 7, a trim crossing the
    /// seam from `u = 0.29` to `6.71` is lifted to `0.43`, inside the domain
    /// and no image of its point. Steps under `π` either way, the unlifted
    /// loop's samples (its inputs to within a rounding), a periodic `v`
    /// lifted alone, a non-periodic axis never lifted, and a NaN sample all
    /// read as stated.
    #[test]
    fn a_loop_records_a_lift_by_its_unwrap() {
        let loop_of = |us: &[f64], u_periodic: bool| {
            UvLoop::new(
                us.iter().map(|&u| Point2::new(u, 0.5)).collect(),
                u_periodic,
                false,
            )
        };
        let across = loop_of(&[0.29, 0.1, 6.9, 6.71], true);
        assert!(across.lifted);
        assert!((across.points[2].x() - (6.9 - std::f64::consts::TAU)).abs() < 1e-12);
        let near = [0.29, 0.1, 3.2, 0.2];
        let kept = loop_of(&near, true);
        assert!(!kept.lifted, "a step of 3.1 stays under π");
        for (point, u) in kept.points.iter().zip(near) {
            assert!((point.x() - u).abs() <= 4.0 * f64::EPSILON, "{u}");
        }
        assert!(!loop_of(&[0.29, 0.1, 6.9, 6.71], false).lifted);
        assert!(loop_of(&[0.29, f64::NAN, 0.3], true).lifted);
        let v_lift = UvLoop::new(
            vec![Point2::new(0.0, 0.1), Point2::new(0.1, 6.2)],
            false,
            true,
        );
        assert!(v_lift.lifted);
        for diff in [-std::f64::consts::PI, 0.0, 3.1] {
            assert_eq!(unwrap_turns(diff).to_bits(), 0.0_f64.to_bits(), "{diff}");
        }
        assert_eq!(
            unwrap_turns(std::f64::consts::PI).to_bits(),
            1.0_f64.to_bits()
        );
    }

    /// A torus band whose `v` extent crosses the period seam must trim in the
    /// same branch the integration range lives in.
    ///
    /// Built in canonical `v`, the loop below closes as the band on the OTHER
    /// side of its two rims — the region it must reject — so every abscissa in
    /// `(264.26 deg, 455.74 deg)` fell outside and the face integrated to zero.
    #[test]
    fn seam_crossing_band_trims_in_the_unwrapped_v_branch() {
        let deg = |d: f64| d.to_radians();
        // Rim at 264.26 deg (u ascending), seam run up across the 0/2pi seam to
        // 95.74 deg, rim back (u descending), seam run down. Exactly what
        // `project_point` emits: every `v` canonical in [0, 2pi).
        let mut pts = Vec::new();
        for u in [0.0, 90.0, 180.0, 270.0, 360.0] {
            pts.push(Point2::new(deg(u), deg(264.26)));
        }
        for v in [300.0, 340.0, 20.0, 60.0, 95.74] {
            pts.push(Point2::new(deg(360.0), deg(v)));
        }
        for u in [270.0, 180.0, 90.0, 0.0] {
            pts.push(Point2::new(deg(u), deg(95.74)));
        }
        for v in [60.0, 20.0, 340.0, 300.0] {
            pts.push(Point2::new(deg(0.0), deg(v)));
        }

        let unwrapped = UvLoop::new(pts.clone(), true, true);
        // `face_uv_bounds` reports (264.26 deg, 455.74 deg) for this face, so
        // those are the abscissae the quadrature actually offers.
        assert!(unwrapped.encloses(deg(180.0), deg(300.0), true));
        assert!(unwrapped.encloses(deg(180.0), deg(400.0), true));
        assert!(!unwrapped.encloses(deg(180.0), deg(180.0), true));

        // Without the `v` unwrap the loop accepts precisely the complement,
        // which is what made the band integrate to zero.
        let canonical = UvLoop::new(pts, true, false);
        assert!(!canonical.encloses(deg(180.0), deg(300.0), true));
        assert!(canonical.encloses(deg(180.0), deg(180.0), true));
    }

    #[test]
    fn torus_tube_bands_integrate_complementary_regions_after_translation() {
        use remus_math::{curves::Circle3D, surfaces::ToroidalSurface};
        use remus_topology::{
            edge::Edge,
            face::Face,
            vertex::Vertex,
            wire::{OrientedEdge, Wire},
        };
        use std::f64::consts::{PI, TAU};
        let center = Point3::new(13.0, -7.0, 5.0);
        let torus = ToroidalSurface::new(center, 10.0, 3.0).unwrap();
        let mut topo = Topology::new();
        let mut edges = Vec::new();
        for u in [0.2_f64, 1.2] {
            let radial = Vec3::new(u.cos(), u.sin(), 0.0);
            let circle = Circle3D::new_with_ref(
                center + radial * 10.0,
                Vec3::new(u.sin(), -u.cos(), 0.0),
                3.0,
                radial,
            )
            .unwrap();
            let vertex = topo.add_vertex(Vertex::new(center + radial * 13.0, 1e-7));
            let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
            edge.set_trim(Some((0.0, TAU)));
            edges.push(topo.add_edge(edge));
        }
        let mut contributions = Vec::new();
        for complement in [false, true] {
            let outer = topo
                .add_wire(Wire::new(vec![OrientedEdge::new(edges[0], complement)], true).unwrap());
            let inner = topo
                .add_wire(Wire::new(vec![OrientedEdge::new(edges[1], !complement)], true).unwrap());
            let face = topo.add_face(Face::new(
                outer,
                vec![inner],
                FaceSurface::Torus(torus.clone()),
            ));
            let contribution = integrate_face(&topo, face, 8).unwrap();
            let qualified = integrate_torus_band_face(&topo, face, 8).unwrap().unwrap();
            assert!((qualified.volume - contribution.volume).abs() < 1e-10);
            let unsupported =
                topo.add_face(Face::new(outer, vec![], FaceSurface::Torus(torus.clone())));
            assert!(
                integrate_torus_band_face(&topo, unsupported, 8)
                    .unwrap()
                    .is_none()
            );
            let same_winding = topo.add_face(Face::new(
                outer,
                vec![outer],
                FaceSurface::Torus(torus.clone()),
            ));
            assert!(
                integrate_torus_band_face(&topo, same_winding, 8)
                    .unwrap()
                    .is_none()
            );
            let span = if complement { TAU - 1.0 } else { 1.0 };
            assert!((contribution.area - span * 60.0 * PI).abs() < 1e-7);
            contributions.push(contribution);
        }
        let volume: f64 = contributions.iter().map(|part| part.volume).sum();
        assert!((volume - 180.0 * PI * PI).abs() < 1e-7);
    }

    /// Two parallels bound a revolved band — the rim fillet of a boss — whose
    /// rims wrap the MAJOR angle. Before the major family qualified, its
    /// outline spanned both periods and trimmed nothing, so either side read
    /// as the whole torus. Each side is held to its closed form, under the
    /// fixed rule and the refined one.
    #[test]
    fn torus_major_bands_integrate_complementary_regions() {
        use remus_math::{curves::Circle3D, surfaces::ToroidalSurface};
        use remus_topology::{
            edge::Edge,
            face::Face,
            vertex::Vertex,
            wire::{OrientedEdge, Wire},
        };
        use std::f64::consts::{PI, TAU};
        let (big, small) = (10.0_f64, 3.0_f64);
        let (low, high) = (0.4_f64, 1.6_f64);
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), big, small).unwrap();
        let mut topo = Topology::new();
        let mut edges = Vec::new();
        for v in [low, high] {
            let rho = big + small * v.cos();
            let circle = Circle3D::new_with_ref(
                Point3::new(0.0, 0.0, small * v.sin()),
                Vec3::new(0.0, 0.0, 1.0),
                rho,
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let vertex = topo.add_vertex(Vertex::new(Point3::new(rho, 0.0, small * v.sin()), 1e-7));
            let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
            edge.set_trim(Some((0.0, TAU)));
            edges.push(topo.add_edge(edge));
        }
        // About the centre P·n = R·cos v + r and dA = r(R + r·cos v) du dv.
        let band = |a: f64, b: f64| {
            let area = TAU * small * (big * (b - a) + small * (b.sin() - a.sin()));
            let moment = (big * big + small * small) * (b.sin() - a.sin())
                + big * small * (1.5 * (b - a) + ((2.0 * b).sin() - (2.0 * a).sin()) / 4.0);
            (area, TAU * small * moment / 3.0)
        };
        let mut volume = 0.0;
        for complement in [false, true] {
            let outer = topo
                .add_wire(Wire::new(vec![OrientedEdge::new(edges[0], !complement)], true).unwrap());
            let inner = topo
                .add_wire(Wire::new(vec![OrientedEdge::new(edges[1], complement)], true).unwrap());
            let face = topo.add_face(Face::new(
                outer,
                vec![inner],
                FaceSurface::Torus(torus.clone()),
            ));
            let (area, expected) = if complement {
                band(high, low + TAU)
            } else {
                band(low, high)
            };
            let fixed = integrate_face(&topo, face, 8).unwrap();
            let qualified = integrate_torus_band_face(&topo, face, 8).unwrap().unwrap();
            assert!((qualified.volume - fixed.volume).abs() < 1e-10);
            assert!(
                (fixed.area - area).abs() < 1e-9 * area,
                "complement {complement}: area {} vs {area}",
                fixed.area
            );
            assert!(
                (fixed.volume - expected).abs() < 1e-9 * expected.abs().max(1.0),
                "complement {complement}: volume {} vs {expected}",
                fixed.volume
            );
            let refined = integrate_face_with_options(
                &topo,
                face,
                &PropertiesOptions {
                    gauss_order: 4,
                    adaptive_eps: 1e-11,
                    max_depth: 24,
                },
            )
            .unwrap();
            assert!(
                (refined.volume - expected).abs() < 1e-9 * expected.abs().max(1.0),
                "complement {complement}: refined volume {} vs {expected}",
                refined.volume
            );
            volume += fixed.volume;
        }
        // The two sides tile the closed torus.
        let whole = 2.0 * PI * PI * big * small * small;
        assert!((volume - whole).abs() < 1e-9 * whole, "{volume} vs {whole}");
    }

    /// Non-default controls refine the two-rim tube band instead of refusing,
    /// converging on closed forms; the default pair keeps the fixed rule.
    #[test]
    fn torus_tube_band_refines_toward_closed_form_on_request() {
        use remus_math::{curves::Circle3D, surfaces::ToroidalSurface};
        use remus_topology::{
            edge::Edge,
            face::Face,
            vertex::Vertex,
            wire::{OrientedEdge, Wire},
        };
        use std::f64::consts::{PI, TAU};
        let (big, small) = (10.0_f64, 3.0_f64);
        let center = Point3::new(13.0, -7.0, 5.0);
        let torus = ToroidalSurface::new(center, big, small).unwrap();
        let mut topo = Topology::new();
        let mut edges = Vec::new();
        for u in [0.2_f64, 1.2] {
            let radial = Vec3::new(u.cos(), u.sin(), 0.0);
            let circle = Circle3D::new_with_ref(
                center + radial * big,
                Vec3::new(u.sin(), -u.cos(), 0.0),
                small,
                radial,
            )
            .unwrap();
            let vertex = topo.add_vertex(Vertex::new(center + radial * (big + small), 1e-7));
            let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
            edge.set_trim(Some((0.0, TAU)));
            edges.push(topo.add_edge(edge));
        }
        let outer =
            topo.add_wire(Wire::new(vec![OrientedEdge::new(edges[0], false)], true).unwrap());
        let inner =
            topo.add_wire(Wire::new(vec![OrientedEdge::new(edges[1], true)], true).unwrap());
        let face = topo.add_face(Face::new(outer, vec![inner], FaceSurface::Torus(torus)));

        let defaults = PropertiesOptions::default();
        assert_eq!(
            format!(
                "{:?}",
                integrate_face(&topo, face, defaults.gauss_order).unwrap()
            ),
            format!(
                "{:?}",
                integrate_face_with_options(&topo, face, &defaults).unwrap()
            )
        );

        // Band u in [0.2, 1.2]: A = Δu·2π·R·r and
        // ∫x dA = cx·A + r·(sin 1.2 − sin 0.2)·(2πR² + πr²).
        let area = 2.0 * PI * big * small;
        let centroid_x = center.x() * area
            + small * (1.2_f64.sin() - 0.2_f64.sin()) * (2.0 * PI * big * big + PI * small * small);
        let errors = |options: &PropertiesOptions| {
            let c = integrate_face_with_options(&topo, face, options).unwrap();
            [
                (c.area - area).abs() / area,
                (c.centroid_x - centroid_x).abs() / centroid_x.abs(),
            ]
        };
        // The rims are constant-angle circles, so the area integrand is exact
        // under every rule and only round-off separates settings; the
        // trigonometric centroid moment carries the quadrature error.
        let coarse = errors(&PropertiesOptions {
            gauss_order: 1,
            adaptive_eps: 0.5,
            max_depth: 0,
        });
        assert!(coarse[0] <= 1e-12, "coarse area error {:e}", coarse[0]);
        let mut previous = coarse[1];
        for eps in [1e-3, 1e-5, 1e-7, 1e-9, 1e-11] {
            let now = errors(&PropertiesOptions {
                gauss_order: 4,
                adaptive_eps: eps,
                max_depth: 24,
            });
            assert!(now[0] <= 1e-12, "area error {:e} at eps {eps:e}", now[0]);
            assert!(
                now[1] <= previous.max(1e-14),
                "centroid moment regressed at eps {eps:e}: {:e} > {previous:e}",
                now[1]
            );
            previous = now[1];
        }
        assert!(previous <= 1e-12, "tight centroid error {previous:e}");
        assert!(
            coarse[1] > 1e4 * previous,
            "coarse {:e} vs tight {previous:e}",
            coarse[1]
        );
    }

    #[test]
    fn planar_fan_is_signed_on_nonconvex_polygons() {
        let poly = [
            Point3::new(0.0, 0.0, 2.0),
            Point3::new(10.0, 0.0, 2.0),
            Point3::new(10.0, 5.0, 2.0),
            Point3::new(5.0, 5.0, 2.0),
            Point3::new(5.0, 10.0, 2.0),
            Point3::new(0.0, 10.0, 2.0),
        ];
        let up = Vec3::new(0.0, 0.0, 1.0);
        let contribution = integrate_planar_polygon(&poly, up, Point3::new(0.0, 0.0, 0.0));
        assert!((contribution.area - 75.0).abs() < 1e-9);
        assert!((contribution.volume - 50.0).abs() < 1e-9);

        let reversed: Vec<Point3> = poly.iter().rev().copied().collect();
        let reversed_contribution =
            integrate_planar_polygon(&reversed, up, Point3::new(0.0, 0.0, 0.0));
        assert!((reversed_contribution.area - 75.0).abs() < 1e-9);
        assert!((reversed_contribution.volume - 50.0).abs() < 1e-9);
    }

    /// Every field of a contribution, in declaration order.
    fn fields(c: &FaceContribution) -> [f64; 14] {
        [
            c.area,
            c.volume,
            c.volume_moment_x,
            c.volume_moment_y,
            c.volume_moment_z,
            c.volume_second_x,
            c.volume_second_y,
            c.volume_second_z,
            c.volume_product_xy,
            c.volume_product_xz,
            c.volume_product_yz,
            c.centroid_x,
            c.centroid_y,
            c.centroid_z,
        ]
    }

    /// Each field of `moved` matches `here` to `rel` of the largest field of
    /// like dimension (area, volume, first moments, second moments, surface
    /// centroid sums), which is how the adaptive estimator groups them too.
    fn assert_covariant(here: &FaceContribution, moved: &FaceContribution, rel: f64) {
        let (a, b) = (fields(here), fields(moved));
        for group in [0..1, 1..2, 2..5, 5..11, 11..14] {
            let scale = a[group.clone()].iter().fold(0.0_f64, |m, x| m.max(x.abs()));
            for i in group {
                assert!(
                    (a[i] - b[i]).abs() <= rel * scale,
                    "field {i}: {} in place, {} moved and taken about the offset",
                    a[i],
                    b[i]
                );
            }
        }
    }

    /// B58: a polygon moved by `t` and integrated about `t` is the polygon in
    /// place integrated about the origin.
    #[test]
    fn planar_fan_about_a_reference_is_translation_covariant() {
        let poly = [
            Point3::new(0.0, 0.0, 2e-3),
            Point3::new(1e-2, 0.0, 2e-3),
            Point3::new(1e-2, 5e-3, 3e-3),
            Point3::new(5e-3, 5e-3, 3e-3),
            Point3::new(5e-3, 1e-2, 4e-3),
            Point3::new(0.0, 1e-2, 4e-3),
        ];
        let normal = Vec3::new(0.0, -0.1, 1.0).normalize().unwrap();
        let t = Vec3::new(13.0, -7.0, 5.0);
        let reference = Point3::new(13.0, -7.0, 5.0);
        let moved: Vec<Point3> = poly.iter().map(|&p| p + t).collect();
        let here = integrate_planar_polygon(&poly, normal, Point3::new(0.0, 0.0, 0.0));
        let about = integrate_planar_polygon(&moved, normal, reference);
        assert_covariant(&here, &about, 1e-11);
    }

    /// B58, torus tube-band arm: the band moved by `t` and integrated about
    /// `t` matches the band at the origin integrated about the origin.
    #[test]
    fn torus_tube_band_about_a_reference_is_translation_covariant() {
        use remus_math::{curves::Circle3D, surfaces::ToroidalSurface};
        use remus_topology::{
            edge::Edge,
            face::Face,
            vertex::Vertex,
            wire::{OrientedEdge, Wire},
        };
        use std::f64::consts::TAU;
        let band = |topo: &mut Topology, center: Point3| {
            let torus = ToroidalSurface::new(center, 1e-2, 3e-3).unwrap();
            let mut edges = Vec::new();
            for u in [0.2_f64, 1.2] {
                let radial = Vec3::new(u.cos(), u.sin(), 0.0);
                let circle = Circle3D::new_with_ref(
                    center + radial * 1e-2,
                    Vec3::new(u.sin(), -u.cos(), 0.0),
                    3e-3,
                    radial,
                )
                .unwrap();
                let vertex = topo.add_vertex(Vertex::new(center + radial * 1.3e-2, 1e-9));
                let mut edge = Edge::new(vertex, vertex, EdgeCurve::Circle(circle));
                edge.set_trim(Some((0.0, TAU)));
                edges.push(topo.add_edge(edge));
            }
            let outer =
                topo.add_wire(Wire::new(vec![OrientedEdge::new(edges[0], false)], true).unwrap());
            let inner =
                topo.add_wire(Wire::new(vec![OrientedEdge::new(edges[1], true)], true).unwrap());
            topo.add_face(Face::new(outer, vec![inner], FaceSurface::Torus(torus)))
        };
        let mut topo = Topology::new();
        let origin = Point3::new(0.0, 0.0, 0.0);
        let offset = Point3::new(13.0, -7.0, 5.0);
        let here = band(&mut topo, origin);
        let moved = band(&mut topo, offset);
        let options = PropertiesOptions::default();
        let a = integrate_face_about(&topo, here, &options, origin).unwrap();
        let b = integrate_face_about(&topo, moved, &options, offset).unwrap();
        assert!(a.volume.abs() > 0.0);
        assert_covariant(&a, &b, 1e-9);
    }

    #[test]
    fn integrate_face_about_rejects_a_non_finite_reference() {
        let mut topo = Topology::new();
        let solid = remus_topology::test_utils::make_unit_cube_manifold(&mut topo);
        let face = remus_topology::explorer::solid_faces(&topo, solid).unwrap()[0];
        let options = PropertiesOptions::default();
        assert!(
            integrate_face_about(&topo, face, &options, Point3::new(f64::NAN, 0.0, 0.0)).is_err()
        );
        assert!(integrate_face_about(&topo, face, &options, Point3::new(1.0, 2.0, 3.0)).is_ok());
    }

    fn loop_bits(l: &UvLoop) -> Vec<u64> {
        l.points
            .iter()
            .flat_map(|p| [p.x().to_bits(), p.y().to_bits()])
            .chain([l.u_center.to_bits()])
            .collect()
    }

    /// The boundary, the periodicity flag, the pockets, an empty separator
    /// (no loop's bits are empty) and the bands.
    fn face_uv_bits(uv: &FaceUv) -> Vec<Vec<u64>> {
        let mut bits = vec![loop_bits(&uv.boundary), vec![u64::from(uv.u_periodic)]];
        bits.extend(uv.pockets.iter().map(loop_bits));
        bits.push(Vec::new());
        bits.extend(uv.bands.iter().map(loop_bits));
        bits
    }

    /// A face on `surface` bounded by one closed circle edge seamed at
    /// parameter `seam`, with `holes` (closed circles, likewise seamed) as
    /// inner wires.
    fn rim_face(
        topo: &mut Topology,
        rim: remus_math::curves::Circle3D,
        seam: f64,
        holes: &[(remus_math::curves::Circle3D, f64)],
        surface: FaceSurface,
    ) -> FaceId {
        use remus_topology::{
            edge::Edge,
            vertex::Vertex,
            wire::{OrientedEdge, Wire},
        };
        let ring = |topo: &mut Topology, circle: remus_math::curves::Circle3D, at: f64| {
            let v = topo.add_vertex(Vertex::new(circle.evaluate(at), 1e-7));
            let mut edge = Edge::new(v, v, EdgeCurve::Circle(circle));
            edge.set_trim(Some((at, at + std::f64::consts::TAU)));
            let e = topo.add_edge(edge);
            topo.add_wire(Wire::new(vec![OrientedEdge::new(e, true)], true).unwrap())
        };
        let outer = ring(topo, rim, seam);
        let inner = holes
            .iter()
            .map(|(circle, at)| ring(topo, circle.clone(), *at))
            .collect();
        topo.add_face(Face::new(outer, inner, surface))
    }

    /// Cover the remaining analytic dispatch arms with a quarter-cylinder
    /// patch, a hemisphere and an apex-closing cone. Their origin-based
    /// signed volume terms are respectively 2π, 18π and zero.
    #[test]
    fn volume_only_analytic_faces_preserve_samples_and_match_closed_forms() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::{ConicalSurface, CylindricalSurface, SphericalSurface};
        use std::f64::consts::PI;

        let mut topo = Topology::new();
        let origin = Point3::new(0.0, 0.0, 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let cylinder = patch_face(
            &mut topo,
            &[
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(0.0, 2.0, 0.0),
                Point3::new(0.0, 2.0, 3.0),
                Point3::new(2.0, 0.0, 3.0),
            ],
            &[
                Some(Circle3D::new(origin, z, 2.0).unwrap()),
                None,
                Some(Circle3D::new(Point3::new(0.0, 0.0, 3.0), -z, 2.0).unwrap()),
                None,
            ],
            FaceSurface::Cylinder(CylindricalSurface::new(origin, z, 2.0).unwrap()),
        );
        let sphere = rim_face(
            &mut topo,
            Circle3D::new(origin, z, 3.0).unwrap(),
            0.9,
            &[],
            FaceSurface::Sphere(SphericalSurface::new(origin, 3.0).unwrap()),
        );
        let angle = 0.5_f64;
        let cone = rim_face(
            &mut topo,
            Circle3D::new(
                Point3::new(0.0, 0.0, 3.0 * angle.sin()),
                z,
                3.0 * angle.cos(),
            )
            .unwrap(),
            0.2,
            &[],
            FaceSurface::Cone(ConicalSurface::new(origin, z, angle).unwrap()),
        );
        for (face, seam) in [(sphere, 0.9), (cone, 0.2)] {
            let wire = topo.face(face).unwrap().outer_wire();
            let edge = topo.wire(wire).unwrap().edges()[0].edge();
            topo.edge_mut(edge)
                .unwrap()
                .set_trim(Some((seam, seam + std::f64::consts::TAU)));
        }
        for (face, expected) in [(cylinder, 2.0 * PI), (sphere, 18.0 * PI), (cone, 0.0)] {
            let (probe, _) =
                integrate_face_fixed_volume_flux_about(&topo, face, 8, origin).unwrap();
            assert!((probe.volume - expected).abs() <= 1e-10);
            for reversed in [false, true] {
                topo.face_mut(face).unwrap().set_reversed(reversed);
                for order in [1, 5, 8] {
                    for reference in [origin, Point3::new(-5.0, 7.0, 13.0)] {
                        NORMAL_EVALUATIONS.with(|count| count.set(0));
                        let (full, full_flux) =
                            integrate_face_fixed_flux_about(&topo, face, order, reference).unwrap();
                        let full_normals = NORMAL_EVALUATIONS.with(Cell::get);
                        NORMAL_EVALUATIONS.with(|count| count.set(0));
                        let (probe, probe_flux) =
                            integrate_face_fixed_volume_flux_about(&topo, face, order, reference)
                                .unwrap();
                        let probe_normals = NORMAL_EVALUATIONS.with(Cell::get);
                        assert_eq!(probe.area.to_bits(), full.area.to_bits());
                        assert_eq!(probe.volume.to_bits(), full.volume.to_bits());
                        let flux_bits =
                            |n: Option<Vec3>| n.map(|v| [v.x(), v.y(), v.z()].map(f64::to_bits));
                        assert_eq!(flux_bits(probe_flux), flux_bits(full_flux));
                        if face == cylinder {
                            assert!(full_normals > 0);
                            // The boundary integral does the same work in
                            // both calls. On the sampled quarter wall each
                            // longitude needs one normal for all axial nodes.
                            #[cfg(not(target_arch = "wasm32"))]
                            {
                                let axial = patch_count(3.0, PatchScale::ANGULAR.v) * order;
                                assert_eq!(
                                    full_normals - probe_normals,
                                    TRIM_SAMPLES * order * (axial - 1)
                                );
                            }
                            #[cfg(target_arch = "wasm32")]
                            if order > 1 {
                                assert!(probe_normals < full_normals);
                            }
                            NORMAL_EVALUATIONS.with(|count| count.set(0));
                            let area = integrate_face_area(&topo, face, order).unwrap();
                            assert_eq!(area.to_bits(), full.area.to_bits());
                            assert_eq!(NORMAL_EVALUATIONS.with(Cell::get), full_normals);
                        }
                    }
                }
            }
        }
    }

    /// Full-wrap rims on a different radius give a positive Green reading
    /// outside the guard. The adaptive rectangle already has all moments.
    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn cylinder_boundary_guard_reuses_adaptive_rectangle() {
        use remus_math::{curves::Circle3D, surfaces::CylindricalSurface};
        let origin = Point3::new(0.0, 0.0, 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let top = Point3::new(0.0, 0.0, 3.0);
        let mut topo = Topology::new();
        let face = rim_face(
            &mut topo,
            Circle3D::new(origin, z, 2.25).unwrap(),
            0.0,
            &[(Circle3D::new(top, -z, 2.25).unwrap(), 0.0)],
            FaceSurface::Cylinder(CylindricalSurface::new(origin, z, 2.0).unwrap()),
        );
        ADAPTIVE_RECTANGLES.set(0);
        let measured =
            integrate_face_about(&topo, face, &PropertiesOptions::default(), origin).unwrap();
        assert_eq!(ADAPTIVE_RECTANGLES.get(), 1);
        let area = 12.0 * std::f64::consts::PI;
        assert!((measured.area - area).abs() < 1e-10);
        assert!((measured.volume - area * 2.0 / 3.0).abs() < 1e-10);
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn rectangle_outline_checks_every_side_in_both_directions() {
        let bounds = ((-0.75, 0.25), (-3., 2.));
        let point = |u: f64, v: f64| Point2::new(u - 0.75, 5. * v - 3.);
        let mut walk = vec![
            point(0.5, 0.),
            point(1., 0.),
            point(1., 1.),
            point(0., 1.),
            point(0., 0.),
        ];
        assert!(rectangle_outline(&walk, bounds));
        walk.reverse();
        assert!(rectangle_outline(&walk, bounds));
        walk[4] = point(0.5, 1e-5);
        assert!(!rectangle_outline(&walk, bounds));
        walk.pop();
        let mut twice = walk.repeat(2);
        assert!(!rectangle_outline(&twice, bounds));
        twice[4..].reverse();
        assert!(!rectangle_outline(&twice, bounds));
        walk.insert(1, point(0., 0.8));
        walk.insert(2, point(0., 0.2));
        assert!(!rectangle_outline(&walk, bounds));
        walk.swap(1, 2);
        assert!(rectangle_outline(&walk, bounds));
        walk.remove(0);
        assert!(!rectangle_outline(&walk, bounds));
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn oblique_rectangle_keeps_the_boundary_moments_in_both_senses() {
        use remus_math::{curves::Circle3D, surfaces::CylindricalSurface};
        let mut topo = Topology::new();
        let origin = Point3::new(3., 5., -1.);
        let axis = Vec3::new(0.6, 0.8, 0.);
        let cylinder = CylindricalSurface::new(origin, axis, 2.).unwrap();
        let face = patch_face(
            &mut topo,
            &[(5.8, 0.), (6.9, 0.), (6.9, 3.), (5.8, 3.)].map(|(u, v)| cylinder.evaluate(u, v)),
            &[
                Some(Circle3D::new(origin, axis, 2.).unwrap()),
                None,
                Some(Circle3D::new(origin + axis * 3., -axis, 2.).unwrap()),
                None,
            ],
            FaceSurface::Cylinder(cylinder),
        );
        let options = PropertiesOptions {
            gauss_order: 8,
            ..PropertiesOptions::default()
        };
        for reversed in [false, true] {
            topo.face_mut(face).unwrap().set_reversed(reversed);
            for reference in [origin, Point3::new(-4., 1., 7.)] {
                let full = integrate_face_fixed_about(&topo, face, 8, reference).unwrap();
                NORMAL_EVALUATIONS.set(0);
                let fast = integrate_face_about(&topo, face, &options, reference).unwrap();
                assert_eq!(
                    fields(&fast).map(f64::to_bits),
                    fields(&full).map(f64::to_bits)
                );
                assert!((fast.area - 6.6).abs() < 1e-11);
                assert_eq!(
                    NORMAL_EVALUATIONS.get(),
                    4 * cylinder_green::EDGE_PIECES
                        * cylinder_green::EDGE_ORDER
                        * cylinder_green::AXIAL_ORDER
                );
            }
        }
    }

    /// A quarter cylinder with either circular rims or deliberately chorded
    /// ones. The latter give a positive boundary reading, but its area fails
    /// the guard, so all of the sampled moments must be returned.
    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn cylinder_boundary_guard_defers_only_unused_moments() {
        use remus_math::{curves::Circle3D, surfaces::CylindricalSurface};

        let origin = Point3::new(0.0, 0.0, 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let top = Point3::new(0.0, 0.0, 3.0);
        let reference = Point3::new(-1.25, 7.5, 2.0);
        for chorded in [false, true] {
            let mut topo = Topology::new();
            let face = patch_face(
                &mut topo,
                &[
                    Point3::new(2.0, 0.0, 0.0),
                    Point3::new(0.0, 2.0, 0.0),
                    Point3::new(0.0, 2.0, 3.0),
                    Point3::new(2.0, 0.0, 3.0),
                ],
                &[
                    (!chorded).then(|| Circle3D::new(origin, z, 2.0).unwrap()),
                    None,
                    (!chorded).then(|| Circle3D::new(top, -z, 2.0).unwrap()),
                    None,
                ],
                FaceSurface::Cylinder(CylindricalSurface::new(origin, z, 2.0).unwrap()),
            );
            for order in [1, 5, 8] {
                let options = PropertiesOptions {
                    gauss_order: order,
                    ..PropertiesOptions::default()
                };
                NORMAL_EVALUATIONS.set(0);
                let full = integrate_face_fixed_about(&topo, face, order, reference).unwrap();
                let full_work = NORMAL_EVALUATIONS.replace(0);
                let guarded = integrate_face_about(&topo, face, &options, reference).unwrap();
                let guarded_work = NORMAL_EVALUATIONS.replace(0);
                // On disagreement the fixed volume probe must return the
                // sampled flux as well as its area and volume in one pass.
                let (probe, flux) =
                    integrate_face_fixed_volume_flux_about(&topo, face, order, reference).unwrap();
                let probe_work = NORMAL_EVALUATIONS.get();
                let (expected, expected_flux) =
                    integrate_face_fixed_flux_about(&topo, face, order, reference).unwrap();
                assert_eq!(probe.area.to_bits(), expected.area.to_bits());
                assert_eq!(probe.volume.to_bits(), expected.volume.to_bits());
                assert_eq!(
                    flux.unwrap().0.map(f64::to_bits),
                    expected_flux.unwrap().0.map(f64::to_bits)
                );
                assert!(probe_work < full_work);
                assert_eq!(
                    fields(&full).map(f64::to_bits),
                    fields(&guarded).map(f64::to_bits)
                );
                if chorded {
                    assert!(guarded_work > full_work);
                } else {
                    assert!(guarded_work < full_work);
                    if order == 8 {
                        // Each of the four curves still contributes its
                        // complete Green integral. No guard rows are sampled.
                        let edge_work = cylinder_green::EDGE_PIECES
                            * cylinder_green::EDGE_ORDER
                            * cylinder_green::AXIAL_ORDER;
                        assert_eq!(guarded_work, 4 * edge_work);
                    }
                }
            }
        }
    }

    /// A face on `surface` whose outer wire runs through `corners`, joined by
    /// the circle arc `arcs` holds for a side, or by a line.
    fn patch_face(
        topo: &mut Topology,
        corners: &[Point3],
        arcs: &[Option<remus_math::curves::Circle3D>],
        surface: FaceSurface,
    ) -> FaceId {
        use remus_topology::{
            edge::Edge,
            vertex::Vertex,
            wire::{OrientedEdge, Wire},
        };
        let vertices: Vec<_> = corners
            .iter()
            .map(|&p| topo.add_vertex(Vertex::new(p, 1e-7)))
            .collect();
        let edges = (0..corners.len())
            .map(|i| {
                let j = (i + 1) % corners.len();
                let edge = match &arcs[i] {
                    Some(circle) => {
                        let t0 = circle.project(corners[i]);
                        let mut t1 = circle.project(corners[j]);
                        if t1 <= t0 {
                            t1 += std::f64::consts::TAU;
                        }
                        let mut edge =
                            Edge::new(vertices[i], vertices[j], EdgeCurve::Circle(circle.clone()));
                        edge.set_trim(Some((t0, t1)));
                        edge
                    }
                    None => Edge::new(vertices[i], vertices[j], EdgeCurve::Line),
                };
                OrientedEdge::new(topo.add_edge(edge), true)
            })
            .collect();
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        topo.add_face(Face::new(wire, vec![], surface))
    }

    #[test]
    fn polar_cut_moves_the_junctions_with_the_samples() {
        use std::f64::consts::TAU;

        // The first step goes backwards. Cutting at sample two keeps
        // every longitude in one turn, moving junctions 0 and 4 to 6 and 2.
        let points = [0., -0.25, 1., 2., 3., 4., 5., 6.125]
            .map(|u| Point2::new(u, 0.1 * u))
            .to_vec();
        let mut rim = UvLoop::new(points, true, false);
        let mut unmarked = rim.clone();
        rim.mark_junctions(&[0, 4]);
        rim.close_to_pole(TAU, false).unwrap();
        assert_eq!(
            rim.corners,
            [
                true, false, true, false, false, false, true, false, true, true, true
            ]
        );
        unmarked.close_to_pole(TAU, false).unwrap();
        assert!(unmarked.corners.is_empty());
    }

    /// Cut two disjoint half-caps (x > d, y > d) off a unit northern
    /// hemisphere. Each removes π(1 − d) of area. The z flux is the
    /// projected disk less two circular segments. A reference at the
    /// pole makes both terms contribute to the volume reading.
    #[test]
    fn polar_patch_preserves_its_curved_rim() {
        use remus_math::{curves::Circle3D, surfaces::SphericalSurface};
        use std::f64::consts::TAU;

        let mut topo = Topology::new();
        let origin = Point3::new(0., 0., 0.);
        let x = Vec3::new(1., 0., 0.);
        let z = Vec3::new(0., 0., 1.);
        let (d, y) = (0.8_f64, 0.6);
        let axis = Vec3::new(0., 1., 0.);
        let equator = Circle3D::new(origin, z, 1.).unwrap();
        let face = patch_face(
            &mut topo,
            &[
                Point3::new(d, y, 0.),
                Point3::new(y, d, 0.),
                Point3::new(-y, d, 0.),
                Point3::new(d, -y, 0.),
            ],
            &[
                Some(equator.clone()),
                Some(Circle3D::new(origin + axis * d, -axis, y).unwrap()),
                Some(equator),
                Some(Circle3D::new(origin + x * d, -x, y).unwrap()),
            ],
            FaceSurface::Sphere(SphericalSurface::new(origin, 1.).unwrap()),
        );
        let reading = integrate_face_fixed_about(&topo, face, 8, origin + z).unwrap();
        let area = TAU * d;
        let volume = (area - 2. * (d * y + d.asin())) / 3.;
        assert!((reading.area - area).abs() < 1e-5, "{reading:?}");
        assert!((reading.volume - volume).abs() < 1e-5, "{reading:?}");
    }

    /// Build the face's UV outline from the projected outer samples
    /// [`face_uv_bounds`] hands over, and again by sampling and projecting the
    /// outer wire afresh, and require the two bit for bit. Returns the bounds
    /// and whether an outline was handed over.
    #[allow(clippy::too_many_arguments)]
    fn assert_outline_reuse_is_exact<F>(
        topo: &Topology,
        face: FaceId,
        project: F,
        periodic: (bool, bool),
        loop_periodic_v: bool,
        v_unbounded: bool,
        full: UvBounds,
        what: &str,
    ) -> (UvBounds, bool)
    where
        F: Fn(Point3) -> (f64, f64) + Copy,
    {
        let (bounds, outline) =
            face_uv_bounds(topo, face, &project, periodic.0, periodic.1, full).unwrap();
        if let Some(outline) = &outline {
            // The raw projections, before any unwrapping.
            let sampled = crate::util::wire_polygon_curve_sampled(
                topo,
                topo.face(face).unwrap().outer_wire(),
                TRIM_SAMPLES,
                TRIM_SAMPLES,
            )
            .unwrap();
            let bits = |uvs: &[(f64, f64)]| -> Vec<[u64; 2]> {
                uvs.iter()
                    .map(|uv| [uv.0.to_bits(), uv.1.to_bits()])
                    .collect()
            };
            let fresh: Vec<_> = sampled.into_iter().map(project).collect();
            assert_eq!(bits(&outline.points), bits(&fresh), "{what}: outline");
        }
        let handed = outline.is_some();
        let reused = build_face_uv(
            topo,
            face,
            project,
            outline,
            periodic.0,
            loop_periodic_v,
            v_unbounded,
        )
        .unwrap();
        let resampled = build_face_uv(
            topo,
            face,
            project,
            None,
            periodic.0,
            loop_periodic_v,
            v_unbounded,
        )
        .unwrap();
        assert_eq!(face_uv_bits(&reused), face_uv_bits(&resampled), "{what}");
        (bounds, handed)
    }

    /// Every curved arm builds its trim outline from the outer samples
    /// `face_uv_bounds` already projected; that must be exactly the outline
    /// sampling and projecting again builds — on a seam-straddling torus
    /// band, a periodic-`v` NURBS face (which the bounds unwrap in `v` and
    /// the outline does not), faces that take an early full-domain exit, a
    /// holed wall and a cone band. A cylinder bounded only by lines takes the
    /// vertex path and hands nothing over.
    #[test]
    #[allow(clippy::too_many_lines)]
    fn outer_outline_reuse_matches_resampling() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::{
            ConicalSurface, CylindricalSurface, SphericalSurface, ToroidalSurface,
        };
        use std::f64::consts::{FRAC_PI_2, TAU};

        let mut topo = Topology::new();
        let z = Vec3::new(0.0, 0.0, 1.0);
        let origin = Point3::new(0.0, 0.0, 0.0);

        // Torus: a tube meridian next to the u seam, so its samples straddle
        // both seams.
        let torus = ToroidalSurface::new(origin, 10.0, 3.0).unwrap();
        let u = TAU - 0.05;
        let radial = Vec3::new(u.cos(), u.sin(), 0.0);
        let meridian = Circle3D::new_with_ref(
            origin + radial * 10.0,
            Vec3::new(u.sin(), -u.cos(), 0.0),
            3.0,
            radial,
        )
        .unwrap();
        let face = rim_face(
            &mut topo,
            meridian.clone(),
            2.0,
            &[],
            FaceSurface::Torus(torus.clone()),
        );
        let (_, handed) = assert_outline_reuse_is_exact(
            &topo,
            face,
            |p| torus.project_point(p),
            (true, true),
            true,
            false,
            ((0.0, TAU), (0.0, TAU)),
            "torus meridian",
        );
        assert!(handed);

        // NURBS torus, closed in v: the bounds unwrap v, the outline must not.
        let nurbs = remus_geometry::convert::surface_to_nurbs::torus_to_nurbs(&torus).unwrap();
        assert!(nurbs.is_periodic_v());
        let face = rim_face(
            &mut topo,
            meridian,
            2.0,
            &[],
            FaceSurface::Nurbs(nurbs.clone()),
        );
        let full = (nurbs.domain_u(), nurbs.domain_v());
        let grid = remus_math::nurbs::projection::SurfaceSeedGrid::for_surface(&nurbs);
        let project = |p: Point3| {
            remus_math::nurbs::projection::project_point_to_surface_with_grid(
                &nurbs, p, 1e-7, &grid,
            )
            .map_or(
                ((full.0.0 + full.0.1) * 0.5, (full.1.0 + full.1.1) * 0.5),
                |proj| (proj.u, proj.v),
            )
        };
        let (_, handed) = assert_outline_reuse_is_exact(
            &topo,
            face,
            project,
            (nurbs.is_periodic_u(), true),
            false,
            false,
            full,
            "periodic-v NURBS",
        );
        assert!(handed);

        // A cylinder wall bounded by one full rim, with a second rim as a
        // band: the outer samples share one v, so the bounds exit early on
        // the full domain — still handing the outline over.
        let cylinder = CylindricalSurface::new(origin, z, 2.0).unwrap();
        let rim = |h: f64| Circle3D::new(Point3::new(0.0, 0.0, h), z, 2.0).unwrap();
        let face = rim_face(
            &mut topo,
            rim(1.0),
            0.4,
            &[(rim(4.0), 1.3)],
            FaceSurface::Cylinder(cylinder.clone()),
        );
        let full = ((0.0, TAU), (1.0, 4.0));
        let (bounds, handed) = assert_outline_reuse_is_exact(
            &topo,
            face,
            |p| cylinder.project_point(p),
            (true, false),
            false,
            true,
            full,
            "cylinder rim",
        );
        assert!(handed);
        assert_eq!(bounds, full);

        // A cylinder patch between two arcs and two rulings.
        let corners = [
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(0.0, 2.0, 0.0),
            Point3::new(0.0, 2.0, 3.0),
            Point3::new(2.0, 0.0, 3.0),
        ];
        let arcs = [
            Some(rim(0.0)),
            None,
            Some(Circle3D::new(Point3::new(0.0, 0.0, 3.0), -z, 2.0).unwrap()),
            None,
        ];
        let face = patch_face(
            &mut topo,
            &corners,
            &arcs,
            FaceSurface::Cylinder(cylinder.clone()),
        );
        let full = ((0.0, TAU), (0.0, 3.0));
        let (_, handed) = assert_outline_reuse_is_exact(
            &topo,
            face,
            |p| cylinder.project_point(p),
            (true, false),
            false,
            true,
            full,
            "cylinder patch",
        );
        assert!(handed);

        // The same patch chorded by lines alone: the vertex path, nothing
        // handed over, the outline sampled as before.
        let face = patch_face(
            &mut topo,
            &corners,
            &[None, None, None, None],
            FaceSurface::Cylinder(cylinder.clone()),
        );
        let (_, handed) = assert_outline_reuse_is_exact(
            &topo,
            face,
            |p| cylinder.project_point(p),
            (true, false),
            false,
            true,
            full,
            "line-bounded cylinder patch",
        );
        assert!(!handed);

        // A hemisphere on its equator: the sphere's own early exit.
        let sphere = SphericalSurface::new(origin, 3.0).unwrap();
        let face = rim_face(
            &mut topo,
            Circle3D::new(origin, z, 3.0).unwrap(),
            0.9,
            &[],
            FaceSurface::Sphere(sphere.clone()),
        );
        let full = ((0.0, TAU), (-FRAC_PI_2, FRAC_PI_2));
        let (bounds, handed) = assert_outline_reuse_is_exact(
            &topo,
            face,
            |p| sphere.project_point(p),
            (true, false),
            false,
            false,
            full,
            "hemisphere",
        );
        assert!(handed);
        assert_eq!(bounds, full);

        // A cone band between two rims.
        let cone = ConicalSurface::new(origin, z, 0.5).unwrap();
        let cone_rim = |h: f64| Circle3D::new(Point3::new(0.0, 0.0, h), z, h * 0.5_f64.tan());
        let face = rim_face(
            &mut topo,
            cone_rim(2.0).unwrap(),
            0.2,
            &[(cone_rim(5.0).unwrap(), 2.5)],
            FaceSurface::Cone(cone.clone()),
        );
        let (_, handed) = assert_outline_reuse_is_exact(
            &topo,
            face,
            |p| cone.project_point(p),
            (true, false),
            false,
            true,
            ((0.0, TAU), (0.0, 6.0)),
            "cone band",
        );
        assert!(handed);
    }

    /// Reusing the cut and span buffers across abscissae — each still
    /// holding the previous abscissa's contents — gives exactly the spans
    /// fresh buffers give, on a trim with a boundary, pockets and a band.
    #[test]
    fn v_spans_into_reused_scratch_matches_fresh_buffers() {
        use std::f64::consts::TAU;
        let halton = |mut i: u32, base: u32| {
            let (mut f, mut r) = (1.0_f64, 0.0_f64);
            while i > 0 {
                f /= f64::from(base);
                r += f * f64::from(i % base);
                i /= base;
            }
            r
        };
        let circle = |cu: f64, cv: f64, r: f64, n: u32| -> Vec<Point2> {
            (0..n)
                .map(|k| {
                    let t = TAU * f64::from(k) / f64::from(n);
                    Point2::new(r.mul_add(t.cos(), cu), r.mul_add(t.sin(), cv))
                })
                .collect()
        };
        // A wavy boundary patch, two pockets and a wrapping band.
        let mut boundary: Vec<Point2> = (0..=64)
            .map(|k| {
                let k = f64::from(k);
                Point2::new(4.0f64.mul_add(k / 64.0, 0.5), 0.1f64.mul_add(k.sin(), 0.2))
            })
            .collect();
        boundary.extend((0..=64).rev().map(|k| {
            let k = f64::from(k);
            Point2::new(4.0f64.mul_add(k / 64.0, 0.5), 0.1f64.mul_add(k.cos(), 2.8))
        }));
        let band = UvLoop::new(
            (0..96)
                .map(|k| {
                    let u = TAU * f64::from(k) / 96.0;
                    Point2::new(u, 0.3f64.mul_add((3.0 * u).sin(), 1.6))
                })
                .collect(),
            true,
            false,
        )
        .oriented_along_u();
        let uv = FaceUv {
            boundary: UvLoop::new(boundary, true, false),
            pockets: vec![
                UvLoop::new(circle(1.5, 1.0, 0.3, 40), true, false),
                UvLoop::new(circle(3.2, 2.1, 0.4, 33), true, false),
            ],
            bands: vec![band],
            u_periodic: true,
            hole_vs: Vec::new(),
            seamless_outer: false,
        };
        let v_range = (0.0, 3.0);
        let bits = |spans: &[(f64, f64)]| -> Vec<[u64; 2]> {
            spans
                .iter()
                .map(|s| [s.0.to_bits(), s.1.to_bits()])
                .collect()
        };
        for trim in [UvTrim::boundary_of(&uv), UvTrim::holes_of(&uv)] {
            let (mut cuts, mut spans) = (vec![9.0; 7], vec![(9.0, 9.0); 3]);
            let mut split = 0;
            for i in 1..=2_000 {
                let u = 5.0 * halton(i, 2);
                trim.v_spans_into(u, v_range, &mut cuts, &mut spans);
                assert_eq!(bits(&spans), bits(&trim.v_spans(u, v_range)), "u {u}");
                split += usize::from(spans.len() > 1);
            }
            assert!(split > 100, "the trim splits too few abscissae: {split}");
        }
    }

    #[test]
    fn knot_crossing_breaks_land_where_segments_cross_v_knots() {
        // (0, 0) → (4, 2) crosses v = 0.5 and 1 at u = 1 and 2; the top is
        // level; the closing chord (0, 2) → (0, 0) crosses both at u = 0. A
        // knot at a segment's end is a loop vertex, already a `u` break.
        let outer = UvLoop::new(
            vec![
                Point2::new(0.0, 0.0),
                Point2::new(4.0, 2.0),
                Point2::new(0.0, 2.0),
            ],
            false,
            false,
        );
        let trim = UvTrim::new(Some(&outer), &[], &[], false);
        let knots = [0.5, 1.0, 2.0];
        assert_eq!(
            trim.knot_crossing_breaks((-1.0, 5.0), &knots, usize::MAX),
            Some(vec![1.0, 2.0, 0.0, 0.0])
        );
        // Only crossings strictly inside the window are breaks.
        assert_eq!(
            trim.knot_crossing_breaks((0.0, 1.5), &knots, usize::MAX),
            Some(vec![1.0])
        );
        // More than `limit` stops before allocating the rest.
        assert_eq!(
            trim.knot_crossing_breaks((-1.0, 5.0), &knots, 4),
            Some(vec![1.0, 2.0, 0.0, 0.0])
        );
        assert_eq!(trim.knot_crossing_breaks((-1.0, 5.0), &knots, 3), None);
    }

    #[test]
    fn knot_aligned_rule_defers_without_interior_knots_and_caps_its_work() {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let cylinder =
            remus_math::surfaces::CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), z, 2.0)
                .expect("cylinder");
        let trim = UvTrim::new(None, &[], &[], true);
        let run = |knots: (&[f64], &[f64])| {
            let rule = IntegrationRule {
                order: 1,
                adaptive: None,
                knots: Some(knots),
                reference: Point3::new(0.0, 0.0, 0.0),
                moments: MomentRequest::Full,
                ruled_guard: false,
                flux: None,
                cone_apex: None,
                boundary: None,
            };
            integrate_knot_aligned::<_, false>(
                &cylinder,
                (0.0, 1.0),
                (0.0, 1.0),
                rule,
                1.0,
                &trim,
                PatchScale::ANGULAR,
                knots,
            )
        };
        // Knots only at and outside the window ends: one polynomial piece,
        // left to the fixed rule.
        let ends = [-1.0, 0.0, 1.0, 2.0];
        assert!(run((&ends, &ends)).expect("no work").is_none());

        // Inside the cap: 400 × 400 one-point cells, area 2 · 1 · 1 up to the
        // rounding of 160,000 summands.
        let grid = |n: u32| -> Vec<f64> { (1..n).map(|i| f64::from(i) / f64::from(n)).collect() };
        let fine = grid(400);
        let inside = run((&fine, &fine))
            .expect("within the cap")
            .expect("aligned");
        assert!((inside.area - 2.0).abs() <= 1e-10, "{}", inside.area);
        // Past it, a typed refusal rather than an unbounded integration.
        let finer = grid(600);
        NORMAL_EVALUATIONS.with(|count| count.set(0));
        let refusal = run((&finer, &finer)).expect_err("past the cap");
        assert!(matches!(refusal, CheckError::IntegrationFailed(_)));
        assert!(is_knot_aligned_work_refusal(&refusal), "{refusal}");
        assert!(!is_knot_aligned_work_refusal(
            &CheckError::IntegrationFailed(
                "face trim exceeds the 4096-point integration budget".into()
            )
        ));
        NORMAL_EVALUATIONS.with(|count| {
            assert_eq!(
                count.get(),
                0,
                "a work-budget refusal must not evaluate a partial surface integral"
            );
        });
    }

    #[test]
    fn knot_aligned_rule_caps_crossing_breaks_before_allocating_them() {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let cylinder =
            remus_math::surfaces::CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), z, 2.0)
                .expect("cylinder");
        // 600 segments zigzagging across 1,000 interior `v` knots ask for
        // 600,000 crossing breaks, past the cap on their own.
        let outer = UvLoop::new(
            (0..=600)
                .map(|i| Point2::new(f64::from(i) / 600.0, f64::from(i % 2)))
                .collect(),
            false,
            false,
        );
        let trim = UvTrim::new(Some(&outer), &[], &[], false);
        let knots_v: Vec<f64> = (1..1001).map(|i| f64::from(i) / 1001.0).collect();
        let knots = (&[][..], &knots_v[..]);
        let rule = IntegrationRule {
            order: 1,
            adaptive: None,
            knots: Some(knots),
            reference: Point3::new(0.0, 0.0, 0.0),
            moments: MomentRequest::Full,
            ruled_guard: false,
            flux: None,
            cone_apex: None,
            boundary: None,
        };
        let refusal = integrate_knot_aligned::<_, false>(
            &cylinder,
            (0.0, 1.0),
            (0.0, 1.0),
            rule,
            1.0,
            &trim,
            PatchScale::ANGULAR,
            knots,
        )
        .expect_err("past the cap");
        assert!(is_knot_aligned_work_refusal(&refusal), "{refusal}");
    }

    /// The bisection reads only a cell's moments, so it evaluates the curve
    /// once per abscissa of each half, and keeps the sums the full cell
    /// reading (moments and magnitudes) gives.
    #[test]
    fn adaptive_green_cells_evaluate_each_abscissa_once() {
        let (origin, e1, e2) = (
            Point3::new(0.2, -0.1, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        );
        let evaluations = Cell::new(0usize);
        // A quarter turn in a rational parameter: no fixed rule is exact.
        let eval = |u: f64| {
            evaluations.set(evaluations.get() + 1);
            let w = 1.0 + u * u;
            let (x, y) = ((1.0 - u * u) / w, 2.0 * u / w);
            let (dx, dy) = (-4.0 * u / (w * w), 2.0 * (1.0 - u * u) / (w * w));
            (Point3::new(x, y, 0.0), Vec3::new(dx, dy, 0.0))
        };
        let range = (0.0, 1.0);
        let (whole, magnitude) = green_cell_moments(range, &eval, origin, e1, e2);
        for (loose, expected_cells) in [(true, 1), (false, 0)] {
            let mut adaptive = AdaptiveGreen {
                eval: &eval,
                origin,
                e1,
                e2,
                allowance: magnitude.map(|m| if loose { m } else { 1e-13 * m }),
                cells: 0,
            };
            let mut out = [0.0; 10];
            evaluations.set(0);
            assert!(adaptive.cell(&mut out, range, &whole, 0));
            let used = evaluations.get();
            if loose {
                assert_eq!(adaptive.cells, expected_cells);
                assert_eq!(used, 2 * ADAPTIVE_GREEN_ORDER);
                let left = green_cell_moments((0.0, 0.5), &eval, origin, e1, e2).0;
                let right = green_cell_moments((0.5, 1.0), &eval, origin, e1, e2).0;
                for k in 0..10 {
                    assert_eq!(out[k].to_bits(), (left[k] + right[k]).to_bits());
                }
            } else {
                // Every visited cell reads its two halves, nothing else.
                assert!(adaptive.cells > expected_cells);
                assert_eq!(used % (2 * ADAPTIVE_GREEN_ORDER), 0);
                assert!(used >= 2 * ADAPTIVE_GREEN_ORDER * adaptive.cells);
                assert!(used < 4 * ADAPTIVE_GREEN_ORDER * adaptive.cells);
            }
        }
    }

    #[test]
    fn knot_aligned_line_bound_decides_the_counting_pass() {
        // Two u cells at order 5 are ten rows; a row is at most two v cells,
        // one for rounding, one span and no knot: forty lines.
        let bound = |trim_points, knots_v, budget| {
            knot_aligned_lines_may_pass(
                &[0.0, 1.0],
                (0.5, 0.5),
                5,
                ((0.0, 1.0), knots_v),
                trim_points,
                budget,
            )
        };
        assert!(!bound(None, 0, 40));
        assert!(bound(None, 0, 39));
        // Each trim point may start a segment that cuts the row once more,
        // and each interior v knot splits one piece.
        assert!(!bound(Some(7), 3, 40 + 10 * (7 + 3)));
        assert!(bound(Some(7), 3, 40 + 10 * (7 + 3) - 1));
        // A degenerate v axis is one cell per piece; an unbounded one counts.
        assert!(!knot_aligned_lines_may_pass(
            &[0.0, 1.0],
            (0.5, f64::NAN),
            5,
            ((0.0, 1.0), 0),
            None,
            20
        ));
        assert!(knot_aligned_lines_may_pass(
            &[0.0, 1.0],
            (0.5, 0.5),
            5,
            ((0.0, f64::INFINITY), 0),
            None,
            usize::MAX
        ));
    }

    /// The counting pass only decides the refusal, so running it whatever
    /// the bound says (the rule before the bound) must give the same answer:
    /// the same refusal, or the same sums bit for bit.
    #[test]
    fn knot_aligned_rule_matches_its_always_counted_form() {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let cylinder =
            remus_math::surfaces::CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), z, 2.0)
                .expect("cylinder");
        // Segments that each span the whole u window: every row cuts all of
        // them, so a row holds about half as many spans as the loop has points.
        let zigzag = |points: u32| {
            UvLoop::new(
                (0..points)
                    .map(|i| Point2::new(f64::from(i % 2), f64::from(i) / f64::from(points)))
                    .collect(),
                false,
                false,
            )
        };
        let grid = |n: u32| -> Vec<f64> { (1..n).map(|i| f64::from(i) / f64::from(n)).collect() };
        let run = |outer: Option<&UvLoop>, knots: (&[f64], &[f64]), order: usize, forced: bool| {
            let trim = UvTrim::new(outer, &[], &[], false);
            let rule = IntegrationRule {
                order,
                adaptive: None,
                knots: Some(knots),
                reference: Point3::new(0.3, -0.2, 0.1),
                moments: MomentRequest::Full,
                ruled_guard: false,
                flux: None,
                cone_apex: None,
                boundary: None,
            };
            FORCE_KNOT_ALIGNED_PREFLIGHT.set(forced);
            NORMAL_EVALUATIONS.with(|count| count.set(0));
            // The fixed rule's two forms; the error-controlled rule's budget
            // is what the fixed rule leaves, so it differs between them.
            let result = with_fixed_rule(|| {
                integrate_knot_aligned::<_, false>(
                    &cylinder,
                    (0.0, 1.0),
                    (0.0, 1.0),
                    rule,
                    1.0,
                    &trim,
                    PatchScale::ANGULAR,
                    knots,
                )
            });
            FORCE_KNOT_ALIGNED_PREFLIGHT.set(false);
            (result, NORMAL_EVALUATIONS.with(Cell::get))
        };
        let mut refused = 0;
        let mut integrated = 0;
        // (trim points, u knots, v knots, order): untrimmed and trimmed, well
        // inside the cap, close under it, and past it.
        for (points, nu, nv, order) in [
            (0, 7, 5, 5),
            (0, 400, 400, 1),
            (0, 600, 600, 1),
            (9, 3, 4, 5),
            (40, 6, 9, 3),
            (300, 200, 2, 1),
            (1200, 300, 2, 1),
            (1200, 600, 2, 1),
        ] {
            let outer = (points > 0).then(|| zigzag(points));
            let (ku, kv) = (grid(nu + 1), grid(nv + 1));
            let (bounded, bounded_work) = run(outer.as_ref(), (&ku, &kv), order, false);
            let (counted, counted_work) = run(outer.as_ref(), (&ku, &kv), order, true);
            assert_eq!(
                bounded_work, counted_work,
                "{points} points, {nu} x {nv} knots"
            );
            match (bounded, counted) {
                (Ok(Some(bounded)), Ok(Some(counted))) => {
                    integrated += 1;
                    assert_eq!(
                        fields(&bounded).map(f64::to_bits),
                        fields(&counted).map(f64::to_bits),
                        "{points} points, {nu} x {nv} knots"
                    );
                }
                (Err(CheckError::IntegrationFailed(_)), Err(CheckError::IntegrationFailed(_))) => {
                    refused += 1;
                    assert_eq!(bounded_work, 0);
                }
                (bounded, counted) => {
                    unreachable!(
                        "{points} points, {nu} x {nv} knots: {bounded:?} against {counted:?}"
                    )
                }
            }
        }
        assert!(refused >= 2 && integrated >= 5, "{refused} / {integrated}");
    }

    /// `(x(u), v, 0)` with `x' = STEEP` on the knot span `[0.5, 0.5 + NARROW]`
    /// and `x' = 1` elsewhere: the narrow span carries one unit of area.
    struct NarrowSpan;

    impl NarrowSpan {
        const NARROW: f64 = 1e-13;
        const STEEP: f64 = 1.0 / Self::NARROW;

        fn slope(u: f64) -> f64 {
            if (0.5..=0.5 + Self::NARROW).contains(&u) {
                Self::STEEP
            } else {
                1.0
            }
        }
    }

    impl ParametricSurface for NarrowSpan {
        fn evaluate(&self, u: f64, v: f64) -> Point3 {
            let x = if u < 0.5 {
                u
            } else if u <= 0.5 + Self::NARROW {
                0.5 + (u - 0.5) * Self::STEEP
            } else {
                u + 1.0 - Self::NARROW
            };
            Point3::new(x, v, 0.0)
        }
        fn normal(&self, _: f64, _: f64) -> Vec3 {
            Vec3::new(0.0, 0.0, 1.0)
        }
        fn project_point(&self, p: Point3) -> (f64, f64) {
            (p.x(), p.y())
        }
        fn partial_u(&self, u: f64, _: f64) -> Vec3 {
            Vec3::new(Self::slope(u), 0.0, 0.0)
        }
        fn partial_v(&self, _: f64, _: f64) -> Vec3 {
            Vec3::new(0.0, 1.0, 0.0)
        }
    }

    #[test]
    fn knot_aligned_rule_integrates_a_knot_span_narrower_than_its_sliver_floor() {
        // The span is 1e-13 of the window, under the 1e-12 floor below which
        // an interval beside a trim break is dropped, yet it is a whole knot
        // span: area 1 + 1 rather than 1.
        let knots_u = [0.5, 0.5 + NarrowSpan::NARROW];
        let knots = (&knots_u[..], &[][..]);
        let rule = IntegrationRule {
            order: 2,
            adaptive: None,
            knots: Some(knots),
            reference: Point3::new(0.0, 0.0, 0.0),
            moments: MomentRequest::Full,
            ruled_guard: false,
            flux: None,
            cone_apex: None,
            boundary: None,
        };
        let trim = UvTrim::new(None, &[], &[], false);
        let area = integrate_knot_aligned::<_, true>(
            &NarrowSpan,
            (0.0, 1.0),
            (0.0, 1.0),
            rule,
            1.0,
            &trim,
            PatchScale::ANGULAR,
            knots,
        )
        .expect("within the cap")
        .expect("aligned")
        .area;
        // The span's width as stored, (0.5 + 1e-13) − 0.5, is 1e-13 only to
        // ~1e-3: compare against the surface's own area.
        let width = (0.5 + NarrowSpan::NARROW) - 0.5;
        let expected = 1.0 - width + width * NarrowSpan::STEEP;
        assert!((area - expected).abs() <= 1e-12, "{area} vs {expected}");
        assert!(area > 1.9, "the narrow span was skipped: {area}");
    }

    #[test]
    fn knot_aligned_rule_does_not_split_a_long_span_by_its_short_neighbours() {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let cylinder =
            remus_math::surfaces::CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), z, 2.0)
                .expect("cylinder");
        // 299 short spans packed into [0, 0.01] and one long span after them,
        // per axis: 300 × 300 spans, well inside the cap. Tiling the long span
        // by the mean span would add ~300 more cells per axis and refuse it.
        let knots: Vec<f64> = (1..300).map(|i| f64::from(i) / 29_900.0).collect();
        let scale = knot_axis_patch_scale(&knots, (0.0, 1.0));
        let knots = (&knots[..], &knots[..]);
        let rule = IntegrationRule {
            order: 1,
            adaptive: None,
            knots: Some(knots),
            reference: Point3::new(0.0, 0.0, 0.0),
            moments: MomentRequest::Full,
            ruled_guard: false,
            flux: None,
            cone_apex: None,
            boundary: None,
        };
        let area = integrate_knot_aligned::<_, true>(
            &cylinder,
            (0.0, 1.0),
            (0.0, 1.0),
            rule,
            1.0,
            &UvTrim::new(None, &[], &[], true),
            PatchScale { u: scale, v: scale },
            knots,
        )
        .expect("within the cap")
        .expect("aligned")
        .area;
        assert!((area - 2.0).abs() <= 1e-12, "{area}");
    }

    #[test]
    fn knot_aligned_rule_integrates_trim_pieces_of_a_narrow_knot_span() {
        // A trim vertex inside the 1e-13-wide span cuts it into two pieces,
        // neither bounded by knots on both ends; both are still integrated.
        let inside = 0.5 + NarrowSpan::NARROW / 2.0;
        let outer = UvLoop::new(
            vec![
                Point2::new(0.0, 0.0),
                Point2::new(inside, 0.0),
                Point2::new(1.0, 0.0),
                Point2::new(1.0, 1.0),
                Point2::new(0.0, 1.0),
            ],
            false,
            false,
        );
        let trim = UvTrim::new(Some(&outer), &[], &[], false);
        let knots_u = [0.5, 0.5 + NarrowSpan::NARROW];
        let knots = (&knots_u[..], &[][..]);
        let rule = IntegrationRule {
            order: 2,
            adaptive: None,
            knots: Some(knots),
            reference: Point3::new(0.0, 0.0, 0.0),
            moments: MomentRequest::Full,
            ruled_guard: false,
            flux: None,
            cone_apex: None,
            boundary: None,
        };
        let area = integrate_knot_aligned::<_, true>(
            &NarrowSpan,
            (0.0, 1.0),
            (0.0, 1.0),
            rule,
            1.0,
            &trim,
            PatchScale::ANGULAR,
            knots,
        )
        .expect("within the cap")
        .expect("aligned")
        .area;
        let width = (0.5 + NarrowSpan::NARROW) - 0.5;
        let expected = 1.0 - width + width * NarrowSpan::STEEP;
        assert!((area - expected).abs() <= 1e-12, "{area} vs {expected}");
    }

    #[test]
    fn knot_aligned_rule_integrates_a_steep_sliver_inside_a_wide_span() {
        // The steep 1e-13 strip lies inside one wide knot span (the only
        // interior knot is at 0.25), bounded by two trim vertices: no floor
        // relative to the window or to the span may drop it.
        let steep_end = 0.5 + NarrowSpan::NARROW;
        let outer = UvLoop::new(
            vec![
                Point2::new(0.0, 0.0),
                Point2::new(0.5, 0.0),
                Point2::new(steep_end, 0.0),
                Point2::new(1.0, 0.0),
                Point2::new(1.0, 1.0),
                Point2::new(0.0, 1.0),
            ],
            false,
            false,
        );
        let trim = UvTrim::new(Some(&outer), &[], &[], false);
        let knots_u = [0.25];
        let knots = (&knots_u[..], &[][..]);
        let rule = IntegrationRule {
            order: 2,
            adaptive: None,
            knots: Some(knots),
            reference: Point3::new(0.0, 0.0, 0.0),
            moments: MomentRequest::Full,
            ruled_guard: false,
            flux: None,
            cone_apex: None,
            boundary: None,
        };
        let area = integrate_knot_aligned::<_, true>(
            &NarrowSpan,
            (0.0, 1.0),
            (0.0, 1.0),
            rule,
            1.0,
            &trim,
            PatchScale::ANGULAR,
            knots,
        )
        .expect("within the cap")
        .expect("aligned")
        .area;
        let width = steep_end - 0.5;
        let expected = 1.0 - width + width * NarrowSpan::STEEP;
        assert!((area - expected).abs() <= 1e-12, "{area} vs {expected}");
    }
}

#[cfg(test)]
mod cylinder_row_tests {
    //! Keep every original quadrature sample, contribution bit and flux bit.
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use remus_math::surfaces::CylindricalSurface;

    #[test]
    fn constant_density_declines_signed_zero_and_nonfinite_results() {
        let zero = Vec3::new(0.0, -0.0, 0.0);
        let axis = Vec3::new(0.0, 1.0, 0.0);
        assert_eq!(CylinderRowNormal::constant_density(zero, zero, axis), None);
        let huge = Vec3::new(1.0, f64::MAX, 0.0);
        assert_eq!(CylinderRowNormal::constant_density(huge, huge, huge), None);
        assert_eq!(
            CylinderRowNormal::constant_density(zero, Vec3::new(f64::NAN, 1.0, 0.0), axis),
            None
        );
    }

    #[test]
    fn constant_density_windows_match_individual_samples_bitwise() {
        let mut hits = 0;
        let mut declines = 0;
        for axis in [
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(-1.0, -0.0, 0.0),
            Vec3::new(1e-15, 0.0, 1.0),
            Vec3::new(0.3, -0.4, 0.8),
        ] {
            for scale in [1e-5, 1.0, 1e8, 1e24] {
                let cyl = CylindricalSurface::new(
                    Point3::new(12.0 * scale, -13.0 * scale, 0.25 * scale),
                    axis,
                    scale,
                )
                .unwrap();
                for u in [-0.0, -0.71, 0.123, 1.5, 6.27] {
                    for (a, width) in [(-8.0 * scale, 4.0 * scale), (0.001, 1e-17), (2.0, 1.0)] {
                        for order in [1, 3, 5, 8, 12, 20] {
                            let gauss = gauss_legendre_points(order);
                            assert!(gauss.windows(2).all(|w| w[0].x < w[1].x));
                            for count in [1, 6, 16] {
                                for moments in [
                                    MomentRequest::SignedVolume,
                                    MomentRequest::VolumeAreaAndFlux,
                                ] {
                                    let init = || Accumulator {
                                        moments,
                                        area: 0.014,
                                        vol: -0.137,
                                        nx: 0.234,
                                        ny: -0.747,
                                        nz: 0.583,
                                        ..Accumulator::default()
                                    };
                                    let reference = Point3::new(0.125, 2.3, -6.7);
                                    let mut got = init();
                                    let mut expected = init();
                                    let accepted = CylinderRowNormal::default()
                                        .add_window::<_, false>(
                                            &mut got,
                                            &cyl,
                                            (u, 0.29, 0.75),
                                            (a, width, count),
                                            gauss,
                                            reference,
                                            &mut DerivativeScratch::new(),
                                        );
                                    if !accepted {
                                        declines += 1;
                                        continue;
                                    }
                                    hits += 1;
                                    let half = width / 2.0;
                                    let mut normals = CylinderRowNormal::default();
                                    let mut scratch = DerivativeScratch::new();
                                    for i in 0..count {
                                        let mid = width.fma(i as f64, a) + half;
                                        for g in gauss {
                                            let v = half.fma(g.x, mid);
                                            let w = 0.29 * g.w * 0.75 * half;
                                            normals.add::<_, false>(
                                                &mut expected,
                                                &cyl,
                                                (u, v, w),
                                                reference,
                                                &mut scratch,
                                            );
                                        }
                                    }
                                    assert_eq!(
                                        got.flux(1.0).0.map(f64::to_bits),
                                        expected.flux(1.0).0.map(f64::to_bits)
                                    );
                                    assert_eq!(bits(&got.finish(1.0)), bits(&expected.finish(1.0)));
                                }
                            }
                        }
                    }
                }
            }
        }
        assert!(hits > 1000 && declines > 1000);
    }
    #[test]
    fn repeated_axial_span_preserves_nodes_and_restarts_after_a_trim_change() {
        for order in [1, 3, 5, 8] {
            let gauss = gauss_legendre_points(order);
            let mut spans = RepeatedSpanNodes::default();
            for (a, b, n) in [(-0.0, 10.0, 13_u32), (0.0, 10.0, 13), (2.125, 2.25, 1)] {
                let width = (b - a) / f64::from(n);
                let scale = width / 2.0;
                let mut expected = Vec::new();
                for i in 0..n {
                    let mid = width.fma(f64::from(i), a) + scale;
                    for point in gauss {
                        expected.push((scale.fma(point.x, mid).to_bits(), point.w.to_bits()));
                    }
                }
                assert!(spans.repeated((a, b), n as usize, width, gauss).is_none());
                for _ in 0..2 {
                    let actual: Vec<_> = spans
                        .repeated((a, b), n as usize, width, gauss)
                        .unwrap()
                        .iter()
                        .map(|&(v, w)| (v.to_bits(), w.to_bits()))
                        .collect();
                    assert_eq!(actual, expected);
                }
            }
        }
    }

    fn bits(c: &FaceContribution) -> [u64; 14] {
        [
            c.area,
            c.volume,
            c.volume_moment_x,
            c.volume_moment_y,
            c.volume_moment_z,
            c.volume_second_x,
            c.volume_second_y,
            c.volume_second_z,
            c.volume_product_xy,
            c.volume_product_xz,
            c.volume_product_yz,
            c.centroid_x,
            c.centroid_y,
            c.centroid_z,
        ]
        .map(f64::to_bits)
    }

    fn integrate<const AREA_ONLY: bool>(
        surface: &CylindricalSurface,
        order: usize,
        volume_only: bool,
        reuse: bool,
        trim: &UvTrim<'_>,
        sign: f64,
    ) -> (FaceContribution, Vec3, usize) {
        let flux = Cell::new(None);
        NORMAL_EVALUATIONS.with(|count| count.set(0));
        let result = if reuse {
            integrate_cylinder_parametric::<_, AREA_ONLY>(
                surface,
                (0.0, 1.0),
                (-1.0, 8.0),
                IntegrationRule {
                    order,
                    adaptive: None,
                    knots: None,
                    reference: Point3::new(0.2, -0.3, 0.4),
                    moments: MomentRequest::for_flux(volume_only),
                    ruled_guard: false,
                    flux: Some(&flux),
                    cone_apex: None,
                    boundary: None,
                },
                sign,
                trim,
                PatchScale::ANGULAR,
            )
        } else {
            integrate_parametric::<_, AREA_ONLY>(
                surface,
                (0.0, 1.0),
                (-1.0, 8.0),
                IntegrationRule {
                    order,
                    adaptive: None,
                    knots: None,
                    reference: Point3::new(0.2, -0.3, 0.4),
                    moments: MomentRequest::for_flux(volume_only),
                    ruled_guard: false,
                    flux: Some(&flux),
                    cone_apex: None,
                    boundary: None,
                },
                sign,
                trim,
                PatchScale::ANGULAR,
            )
        }
        .unwrap();
        (
            result,
            flux.get().unwrap_or(Vec3::new(0.0, 0.0, 0.0)),
            NORMAL_EVALUATIONS.with(Cell::get),
        )
    }

    #[test]
    fn repeated_axial_spans_match_scalar_integration_across_a_partial_hole() {
        let rectangle = |u0, u1, v0, v1| {
            UvLoop::new(
                vec![
                    Point2::new(u0, v0),
                    Point2::new(u1, v0),
                    Point2::new(u1, v1),
                    Point2::new(u0, v1),
                ],
                false,
                false,
            )
        };
        let outer = rectangle(0.125, 0.875, -0.375, 7.625);
        let hole = [rectangle(0.375, 0.625, 1.125, 3.75)];
        let surface = CylindricalSurface::new(
            Point3::new(23.25, -17.125, 4.5),
            Vec3::new(0.3, -0.4, 0.8),
            2.375,
        )
        .unwrap();
        for holes in [&[][..], &hole[..]] {
            let trim = UvTrim::new(Some(&outer), holes, &[], false);
            for order in [3, 5, 8] {
                for volume_only in [false, true] {
                    let fresh =
                        integrate::<false>(&surface, order, volume_only, false, &trim, -1.0);
                    REUSED_AXIAL_SPANS.with(|count| count.set(0));
                    let reused =
                        integrate::<false>(&surface, order, volume_only, true, &trim, -1.0);
                    assert!(REUSED_AXIAL_SPANS.with(Cell::get) > 0);
                    assert_eq!(bits(&fresh.0), bits(&reused.0));
                    assert_eq!(fresh.1.0.map(f64::to_bits), reused.1.0.map(f64::to_bits));
                }
            }
        }
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn guard_defers_short_spans_and_reuses_the_longitude_normal() {
        let center = Point3::new(1., 2., 3.);
        let cylinder = CylindricalSurface::new(center, Vec3::new(0.3, -0.4, 0.8), 3.).unwrap();
        let mut normals = CylinderRowNormal::default();
        let mut acc = Accumulator::default();
        let mut scratch = DerivativeScratch::new();
        let u = 0.7_f64;
        NORMAL_EVALUATIONS.with(|count| count.set(0));
        assert!(!cylinder_guard_window(
            &mut normals,
            &mut acc,
            &cylinder,
            (u, 1., 1.),
            (0., 0.01, 1),
            gauss_legendre_points(1),
            center,
            &mut scratch
        ));
        assert!(normals.cached.is_none());
        assert_eq!(NORMAL_EVALUATIONS.with(Cell::get), 0);
        assert_eq!((acc.area, acc.vol), (0., 0.));
        for start in [0., 2.] {
            assert!(cylinder_guard_window(
                &mut normals,
                &mut acc,
                &cylinder,
                (u, 1., 1.),
                (start, 0.2, 5),
                gauss_legendre_points(8),
                center,
                &mut scratch
            ));
            assert_eq!(NORMAL_EVALUATIONS.with(Cell::get), 1);
        }
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn cylinder_guard_matches_full_samples_with_constant_and_varying_density() {
        let polygon = |points: &[(f64, f64)]| {
            UvLoop::new(
                points.iter().map(|&(u, v)| Point2::new(u, v)).collect(),
                false,
                false,
            )
        };
        let outer = polygon(&[(0., -8.), (1., -8.), (1., 12.), (0., 12.)]);
        let holes = [polygon(&[(0.2, 0.1), (0.8, 0.4), (0.4, 11.99)])];
        for axis in [Vec3::new(0., 0., 1.), Vec3::new(0.3, -0.4, 0.8)] {
            for scale in [1e-4, 1., 1e5] {
                let center = Point3::new(13. * scale, -7. * scale, 5. * scale);
                let cylinder = CylindricalSurface::new(center, axis, 3. * scale).unwrap();
                for order in [1, 3, 5, 8, 12, 20] {
                    let options = PropertiesOptions {
                        gauss_order: order,
                        ..PropertiesOptions::default()
                    };
                    let rule = IntegrationRule {
                        order,
                        adaptive: Some(&options),
                        knots: None,
                        reference: center + Vec3::new(1., -2., 3.),
                        moments: MomentRequest::VolumeAreaAndFlux,
                        ruled_guard: false,
                        flux: None,
                        cone_apex: None,
                        boundary: None,
                    };
                    let trim = UvTrim::new(Some(&outer), &holes, &[], false);
                    let read = |guard: bool| {
                        let integrate = if guard {
                            integrate_cylinder_guard::<false>
                        } else {
                            integrate_parametric::<CylindricalSurface, false>
                        };
                        let c = integrate(
                            &cylinder,
                            (0., 1.),
                            (-8., 12.),
                            rule,
                            -1.,
                            &trim,
                            PatchScale::ANGULAR,
                        )
                        .unwrap();
                        [c.area, c.volume].map(f64::to_bits)
                    };
                    assert_eq!(read(true), read(false));
                }
            }
        }
    }

    #[test]
    fn cylinder_rows_preserve_full_area_volume_and_flux_bits() {
        let hole = UvLoop::new(
            vec![
                Point2::new(0.2, 0.5),
                Point2::new(0.8, 1.0),
                Point2::new(0.7, 3.0),
                Point2::new(0.3, 2.0),
            ],
            false,
            false,
        );
        let outer = UvLoop::new(
            vec![
                Point2::new(0.0, -1.0),
                Point2::new(1.0, -0.8),
                Point2::new(1.0, 8.0),
                Point2::new(0.0, 7.7),
            ],
            false,
            false,
        );
        let holes = [hole];
        for scale in [1e-3, 1.0, 1e3] {
            for axis in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.3, -0.4, 0.8)] {
                let surface = CylindricalSurface::new(
                    Point3::new(13.0 * scale, -7.0 * scale, 5.0 * scale),
                    axis,
                    3.0 * scale,
                )
                .unwrap();
                for order in [1, 3, 5, 8, 12] {
                    for sign in [-1.0, 1.0] {
                        for trim in [
                            UvTrim::new(None, &[], &[], false),
                            UvTrim::new(Some(&outer), &holes, &[], false),
                        ] {
                            for volume_only in [false, true] {
                                let fresh = integrate::<false>(
                                    &surface,
                                    order,
                                    volume_only,
                                    false,
                                    &trim,
                                    sign,
                                );
                                let reused = integrate::<false>(
                                    &surface,
                                    order,
                                    volume_only,
                                    true,
                                    &trim,
                                    sign,
                                );
                                assert_eq!(bits(&fresh.0), bits(&reused.0));
                                assert_eq!(
                                    fresh.1.0.map(f64::to_bits),
                                    reused.1.0.map(f64::to_bits)
                                );
                                assert!(reused.2 <= fresh.2);
                            }
                            let fresh =
                                integrate::<true>(&surface, order, false, false, &trim, sign);
                            let reused =
                                integrate::<true>(&surface, order, false, true, &trim, sign);
                            assert_eq!(bits(&fresh.0), bits(&reused.0));
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn concrete_and_erased_cylinder_rectangles_match_on_all_components() {
        let reference = Point3::new(0.25, -0.5, 7.0);
        let domain = ((0.0, std::f64::consts::TAU), (0.0, 40.0));
        for axis in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.3, -0.4, 0.8)] {
            let surface = CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), axis, 12.0).unwrap();
            for gauss_order in [5, 8, 10] {
                let options = PropertiesOptions {
                    adaptive_eps: 1e-5,
                    max_depth: 6,
                    gauss_order,
                };
                let concrete = adaptive::integrate(
                    &surface,
                    domain,
                    1.0,
                    PatchScale::ANGULAR,
                    &options,
                    reference,
                    None,
                )
                .unwrap();
                let erased = adaptive::integrate(
                    &surface as &dyn ParametricSurface,
                    domain,
                    1.0,
                    PatchScale::ANGULAR,
                    &options,
                    reference,
                    None,
                )
                .unwrap();
                assert_eq!(bits(&concrete), bits(&erased));
            }
        }
    }

    /// The adaptive full rule (`integrate_face_about`) also keeps its bits on
    /// the row-normal sampler, trimmed (tiled) and untrimmed (adaptive).
    #[test]
    fn cylinder_rows_preserve_adaptive_full_rule_bits() {
        let outer = UvLoop::new(
            vec![
                Point2::new(0.0, -1.0),
                Point2::new(1.0, -0.8),
                Point2::new(1.0, 8.0),
                Point2::new(0.0, 7.7),
            ],
            false,
            false,
        );
        let options = PropertiesOptions::default();
        for axis in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.3, -0.4, 0.8)] {
            let surface = CylindricalSurface::new(Point3::new(13.0, -7.0, 5.0), axis, 3.0).unwrap();
            for trim in [
                UvTrim::new(None, &[], &[], false),
                UvTrim::new(Some(&outer), &[], &[], false),
            ] {
                let rule = |flux| IntegrationRule {
                    order: options.gauss_order,
                    adaptive: Some(&options),
                    knots: None,
                    reference: Point3::new(0.2, -0.3, 0.4),
                    moments: MomentRequest::Full,
                    ruled_guard: false,
                    flux,
                    cone_apex: None,
                    boundary: None,
                };
                let (fresh_flux, reused_flux) = (Cell::new(None), Cell::new(None));
                let fresh = integrate_parametric::<_, false>(
                    &surface,
                    (0.0, 1.0),
                    (-1.0, 8.0),
                    rule(Some(&fresh_flux)),
                    1.0,
                    &trim,
                    PatchScale::ANGULAR,
                )
                .unwrap();
                let reused = integrate_cylinder_parametric::<_, false>(
                    &surface,
                    (0.0, 1.0),
                    (-1.0, 8.0),
                    rule(Some(&reused_flux)),
                    1.0,
                    &trim,
                    PatchScale::ANGULAR,
                )
                .unwrap();
                assert_eq!(bits(&fresh), bits(&reused));
                assert_eq!(
                    fresh_flux.get().map(|f| f.0.map(f64::to_bits)),
                    reused_flux.get().map(|f| f.0.map(f64::to_bits))
                );
            }
        }
    }

    #[test]
    fn normal_work_follows_fixed_u_runs_instead_of_all_abscissae() {
        let surface =
            CylindricalSurface::new(Point3::new(1.0, 2.0, 3.0), Vec3::new(0.3, -0.4, 0.8), 3.0)
                .unwrap();
        let trim = UvTrim::new(None, &[], &[], false);
        let fresh = integrate::<false>(&surface, 5, true, false, &trim, 1.0);
        let reused = integrate::<false>(&surface, 5, true, true, &trim, 1.0);
        let u_rows = patch_count(1.0, PatchScale::ANGULAR.u) * 5;
        let v_samples = patch_count(9.0, PatchScale::ANGULAR.v) * 5;
        assert_eq!(fresh.2, u_rows * v_samples);
        // Untrimmed traversal remains (iu, iv, gpu, gpv): each v patch repeats
        // the u rows; sliced domains keep u outside all of their v patches.
        assert_eq!(reused.2, u_rows * v_samples / 5);
        assert_eq!(bits(&fresh.0), bits(&reused.0));
    }

    #[test]
    fn row_key_keeps_signed_zero_and_nonfinite_parameters_distinct() {
        let surface =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.3, -0.4, 0.8), 3.0)
                .unwrap();
        let mut row = CylinderRowNormal::default();
        for u in [
            0.0,
            -0.0,
            0.7,
            0.7,
            -0.2,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
        ] {
            let (_, du, dv) = surface.point_and_partials(u, 1.0);
            let expected = sample_normal(du, dv);
            let actual = row.normal(u, du, dv);
            assert_eq!(expected.0.0.map(f64::to_bits), actual.0.0.map(f64::to_bits));
            assert_eq!(expected.1.to_bits(), actual.1.to_bits());
        }
    }
}
