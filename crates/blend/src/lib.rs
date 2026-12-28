// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Walking-based fillet and chamfer engine.
//!
//! This crate implements blend surface computation using a
//! Newton-Raphson walking algorithm. It produces G1-continuous fillet
//! and chamfer surfaces for all combinations of analytic and NURBS faces.

// Unit tests may use `sort_by`: test binaries never ship, so the per-call-site
// sort copies that `clippy.toml` disallows in production code do not matter there.
#![cfg_attr(test, allow(clippy::disallowed_methods))]

#[allow(dead_code)]
pub(crate) mod adaptive_tolerance;
pub(crate) mod analytic;
pub(crate) mod blend_func;
pub(crate) mod body_edit;
pub(crate) mod builder_utils;
pub mod cap_reblend;
pub mod chamfer_builder;
mod chamfer_clearance;
mod chamfer_extrusion;
mod chamfer_floor_chain;
mod chamfer_spline_rim;
pub(crate) mod closed_walk;
pub(crate) mod corner;
pub mod end_walls;
pub(crate) mod equal_radius_boss_corner;
pub mod face_face;
pub mod fillet_builder;
pub mod g1_chain;
pub mod governor;
mod origin_chain;
pub mod query;
pub mod radius_law;
pub(crate) mod rail_chain;
pub(crate) mod ridge_chain;
pub(crate) mod seam_chain;
pub(crate) mod seam_slit;
pub(crate) mod section;
pub(crate) mod spherical_triangle;
pub(crate) mod spine;
pub(crate) mod stripe;
pub(crate) mod trimmer;
pub(crate) mod walker;

pub use body_edit::carry_unchanged_uses;
pub use chamfer_extrusion::{is_extrusion_along, register_pcurves as register_chamfer_pcurves};
pub use chamfer_spline_rim::ruled_surface;

#[cfg(feature = "bench-internals")]
#[doc(hidden)]
pub use walker::benchmark_plane_pair_walk;

use remus_topology::edge::EdgeId;
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;

/// Error type for blend operations.
#[derive(Debug, thiserror::Error)]
pub enum BlendError {
    /// A caller supplied malformed or geometrically inconsistent input.
    #[error("invalid blend input: {reason}")]
    InvalidInput {
        /// Why the input cannot define the requested blend.
        reason: String,
    },

    /// No initial solution found at the spine start.
    #[error("no start solution at edge {edge:?}, t={t}")]
    StartSolutionFailure {
        /// The edge where the start solution failed.
        edge: EdgeId,
        /// The parameter value at the failure point.
        t: f64,
    },

    /// Walker diverged during marching.
    #[error("walking failure at edge {edge:?}, t={t}, residual={residual}")]
    WalkingFailure {
        /// The edge where walking failed.
        edge: EdgeId,
        /// The parameter value at the failure point.
        t: f64,
        /// The residual norm at failure.
        residual: f64,
    },

    /// Generated surface is twisted or self-intersecting.
    #[error("twisted surface on stripe {stripe_idx}")]
    TwistedSurface {
        /// Index of the stripe that is twisted.
        stripe_idx: usize,
    },

    /// Radius too large for the edge geometry.
    #[error("radius too large for edge {edge:?}: max={max_radius}")]
    RadiusTooLarge {
        /// The edge for which the radius is too large.
        edge: EdgeId,
        /// The maximum allowable radius.
        max_radius: f64,
    },

    /// The blend reaches a boundary of one of its support faces.
    ///
    /// Remus currently applies a stop-at-cliff policy: qualified operation
    /// wrappers refuse the whole request transactionally rather than
    /// extrapolating a band beyond the support or silently reducing the
    /// requested radius.
    #[error(
        "blend cliff on face {face:?} at edge {edge:?}: requested radius {requested_radius}, available radius {available_radius}"
    )]
    CliffEncountered {
        /// The edge whose blend reaches the support boundary.
        edge: EdgeId,
        /// The support face that runs out of room.
        face: FaceId,
        /// Radius requested by the caller.
        requested_radius: f64,
        /// Local support-radius limit at the point where the cliff was
        /// detected. The boundary itself may be exclusive.
        available_radius: f64,
        /// The guard fired inside its clearance margin while the radius
        /// was still below the geometric support limit.
        margin_only: bool,
    },

    /// The requested face-face blend is outside the qualified exact subset.
    #[error("unsupported face-face blend: {reason}")]
    UnsupportedFaceFaceBlend {
        /// Exact precondition that was not met.
        reason: String,
    },

    /// Face trimming failed.
    #[error("trimming failure on face {face:?}")]
    TrimmingFailure {
        /// The face where trimming failed.
        face: FaceId,
    },

    /// Corner solver failed at vertex.
    #[error("corner failure at vertex {vertex:?}")]
    CornerFailure {
        /// The vertex where the corner solver failed.
        vertex: VertexId,
    },

    /// Multiple blend stripes meet in a configuration with no qualified,
    /// consistently oriented vertex patch. This includes walking paths whose
    /// stripes are not set back for assembly and planar N-way corners with
    /// alternating material sides.
    #[error("unsupported vertex blend at {vertex:?}: {stripes} stripes meet")]
    UnsupportedVertexBlend {
        /// The vertex where multiple stripes meet.
        vertex: VertexId,
        /// How many stripes meet there.
        stripes: usize,
    },

    /// A declared endpoint setback does not reach the qualified corner-ball
    /// station on its spine.
    #[error(
        "setback mismatch on edge {edge:?} at vertex {vertex:?}: declared={declared}, required={required}"
    )]
    SetbackMismatch {
        /// The stripe whose endpoint station is inconsistent.
        edge: EdgeId,
        /// The corner vertex from which the setback is measured.
        vertex: VertexId,
        /// Caller-declared distance along the spine.
        declared: f64,
        /// Distance required by the qualified common tangent ball.
        required: f64,
    },

    /// A non-zero declared setback reaches an endpoint topology for which no
    /// qualified smooth corner patch exists.
    #[error("unsupported setback corner at {vertex:?}: {stripes} stripes meet ({reason})")]
    UnsupportedSetbackCorner {
        /// The endpoint whose setback gap cannot be assembled.
        vertex: VertexId,
        /// Number of selected stripes meeting at the endpoint.
        stripes: usize,
        /// Stable-context explanation of the unsupported qualification axis.
        reason: String,
    },

    /// Some of the edges the caller named were never blended.
    ///
    /// A blend must round every edge it was asked to round, or say which ones
    /// it could not. Quietly returning the subset it managed is the worst
    /// outcome available: the caller gets a fresh, valid, watertight handle
    /// whose volume sits inside the plausible envelope and has no way to tell
    /// that a feature it asked for is simply missing. Engines — and
    /// dispatchers that retry on a reduced selection — raise this instead.
    #[error("{} of the edges named were not blended ({edges:?}): {reason}", edges.len())]
    EdgesNotBlended {
        /// The named edges that carry no blend in the result.
        edges: Vec<EdgeId>,
        /// Why they could not be blended.
        reason: String,
    },

    /// The walking builder's spine runs across a tangent seam: a G1 chain
    /// whose edges do not all lie between the same two faces (a box edge
    /// continuing onto the arc of an earlier fillet's band). Its stripe is
    /// computed against one face pair, so it cannot follow such a chain; the
    /// rolling-ball engine can.
    #[error("walking blend cannot follow the ridgeline across the tangent seam at edge {edge:?}")]
    UnsupportedSeamCrossing {
        /// The first chain edge whose face pair differs from the spine's.
        edge: EdgeId,
    },

    /// A variable-radius stripe lies outside the family whose section is
    /// exact: a straight spine between two planar supports. Elsewhere the
    /// engine could only interpolate sampled sections, so it refuses before
    /// building anything rather than return an approximate band.
    #[error("variable-radius blend on edge {edge:?} is not exact: {reason}")]
    UnsupportedVariableSupport {
        /// The selected edge outside the exact family.
        edge: EdgeId,
        /// Which part of the family it leaves: the spine or a support.
        reason: String,
    },

    /// Surface type not supported.
    #[error("unsupported surface on face {face:?}: {surface_tag}")]
    UnsupportedSurface {
        /// The face with the unsupported surface.
        face: FaceId,
        /// A description of the unsupported surface type.
        surface_tag: String,
    },

    /// A fitted blend corner reached cap reconstruction without the
    /// generating record its builder attaches: imported from a file that
    /// does not carry it (STEP carries it only as Remus's surface-generator
    /// property, and only while it verifies) or rebuilt since. Its exact
    /// sections are not
    /// inferred from the fitted surface, so the edit is refused.
    #[error("fitted blend corner carries no generating record: {reason}")]
    UnrecordedCorner {
        /// Why the record is missing or does not match the face.
        reason: &'static str,
    },

    /// Topology error from underlying operations.
    #[error(transparent)]
    Topology(#[from] remus_topology::TopologyError),

    /// Math error from underlying computations.
    #[error(transparent)]
    Math(#[from] remus_math::MathError),
}

pub(crate) fn edge_domain_input(error: remus_topology::edge::EdgeDomainError) -> BlendError {
    BlendError::InvalidInput {
        reason: error.to_string(),
    }
}

/// Exact face provenance, recorded by the builder while it assembled the
/// result rather than inferred from the result's geometry afterwards.
///
/// The builders already hold everything needed: which faces the blend touched,
/// which trimmed face replaced each of them, and which two base faces every
/// blend face was built between. Reporting it costs nothing and removes the
/// guesswork from a persistent face reference.
#[derive(Debug, Clone, Default)]
pub struct BlendFaceOrigins {
    /// Input face -> the output face that carries it. An untouched face maps to
    /// itself; a trimmed one maps to its replacement.
    pub survived: Vec<(FaceId, FaceId)>,
    /// Input faces the builder proved do not survive in the result.
    pub deleted: Vec<FaceId>,
    /// A face that did not exist in the input -> the input faces it was built
    /// between (the two base faces of the stripe, for a blend band).
    pub created: Vec<(FaceId, Vec<FaceId>)>,
    /// Output faces the builder created without being able to name a base face
    /// for them. Reported so a consumer sees the face exists and has no origin,
    /// rather than not seeing it at all.
    pub created_unattributed: Vec<FaceId>,
}

/// The engine that produced a [`BlendResult`].
///
/// Disclosed so a consumer can tell an analytic walking-builder result from a
/// rolling-ball rebuild or a planar bevel without inspecting the geometry.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BlendEngine {
    /// The walking builder in this crate (`FilletBuilder` / `ChamferBuilder`).
    Walking,
    /// The operations-layer rolling-ball rebuild.
    RollingBall,
    /// The operations-layer planar bevel (chamfer only).
    PlanarBevel,
    /// Exact prismatic or revolved analytic chamfer cutters.
    AnalyticCut,
    /// A multi-feature selection whose features were blended on different
    /// engines.
    Mixed,
}

/// Why a selected edge was left out of a blend without being blended or
/// refused.
///
/// Such an edge has no dihedral to round or bevel: the faces on its two sides
/// continue each other smoothly, so there is nothing for a blend to remove.
/// It is neither a success nor a failure of the blend.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BlendSkip {
    /// The seam of a closed face: the one face meets itself across the edge,
    /// which is a boundary of its parametrisation (a cylinder's or cone's
    /// generator line, a sphere's meridian), not a sharp edge.
    Seam,
    /// Two faces that meet tangentially (G1) or flat, such as the flat seam a
    /// fuse leaves between coplanar faces.
    Tangent,
}

impl BlendSkip {
    /// Stable lowercase wire spelling (`"seam"` / `"tangent"`).
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Seam => "seam",
            Self::Tangent => "tangent",
        }
    }
}

/// Result of a blend operation.
///
/// Every requested edge is accounted for: it is in `succeeded`, in `failed`
/// (and the result is partial), or in `skipped`.
pub struct BlendResult {
    /// The resulting solid.
    pub solid: SolidId,
    /// Edges that were successfully blended.
    pub succeeded: Vec<EdgeId>,
    /// Edges that failed with diagnostic info.
    pub failed: Vec<(EdgeId, BlendError)>,
    /// Whether this is a partial result (some edges failed).
    pub is_partial: bool,
    /// Requested edges left out because they have no dihedral to blend, each
    /// with the reason (see [`BlendSkip`]). Skipping one does not make the
    /// result partial: the request asked for nothing at that edge that could
    /// be built. Only an entry point that normalizes its selection fills this
    /// (the operations crate's `chamfer_v2` and the entry points over it, and
    /// the normalized fillet entry points); the builders in this crate leave
    /// it empty.
    pub skipped: Vec<(EdgeId, BlendSkip)>,
    /// Construction-derived face provenance, when the engine that ran could
    /// report it. `None` means the caller must fall back to matching geometry —
    /// and must say so to its own consumer.
    pub face_origins: Option<BlendFaceOrigins>,
    /// The engine that produced `solid`.
    pub engine: BlendEngine,
}
