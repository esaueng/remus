// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! # remus-operations
//!
//! CAD modeling operations for B-Rep solids. Layer L3, depending on
//! `remus-math`, `remus-topology`, `remus-geometry`, `remus-algo`,
//! `remus-blend`, `remus-heal`, `remus-check`, and `remus-offset`.
//!
//! # Module families
//!
//! | Family | Modules | Purpose |
//! |--------|---------|---------|
//! | **Core** | [`primitives`], [`extrude`], [`revolve`], [`sweep`], [`loft`], [`pipe`], [`helix`] | Shape creation |
//! | **Transform** | [`transform`], [`copy`], [`mirror`], [`pattern`] | Spatial operations |
//! | **Boolean** | [`boolean`], [`mesh_boolean`] | Set operations |
//! | **Blend** | [`fillet`], [`chamfer`], [`blend_ops`], [`resize_blend`] | Edge smoothing and exact band editing |
//! | **Offset** | [`offset_face`], [`offset_trim`], [`offset_v2`], [`offset_wire`] | Wall thickness |
//! | **Direct edit** | [`push_pull`] | Move a face of an existing solid |
//! | **Surface** | [`fill_face`], [`thicken`], [`shell_op`], [`draft`], [`section`], [`split`], [`project_curve`] | Surface/solid modification |
//! | **Repair** | [`heal`], [`defeature`], [`sew`], [`untrim`] | Shape fixing |
//! | **Analysis** | [`measure`], [`distance`], [`classify`], [`validate`], [`query`], [`feature_recognition`] | Interrogation |
//! | **Tessellation** | [`tessellate`] | Mesh generation |
//! | **Infrastructure** | [`assembly`], [`compound_ops`], [`evolution`], [`sketch`] | Utilities |

// Unit tests may use `sort_by`: test binaries never ship, so the per-call-site
// sort copies that `clippy.toml` disallows in production code do not matter there.
#![cfg_attr(test, allow(clippy::disallowed_methods))]

use remus_math::vec::{Point3, Vec3};

pub mod exact_sweep;
pub mod extrude;
pub mod gear;
pub mod helix;
pub mod linked_sketch;
pub mod loft;
pub mod pipe;
pub mod primitives;
pub mod projection;
pub mod revolve;
pub mod sweep;
pub mod thread;
pub mod wrap;

pub mod copy;
pub mod mirror;
pub mod pattern;
pub mod transform;

pub mod boolean;
pub mod mesh_boolean;

pub(crate) mod affine_blend_caps;
pub mod blend_cluster;
pub mod blend_face;
pub(crate) mod blend_material;
pub mod blend_ops;
pub mod chamfer;
pub mod face_face_blend;
pub mod fillet;
pub(crate) mod local_wound;
pub mod remove_blends;
pub mod resize_blend;

pub mod face_move_quality;
pub mod multi_move;
pub mod offset_face;
pub mod offset_trim;
pub mod offset_v2;
pub mod offset_wire;
pub mod prepared_move;
pub mod push_pull;
pub mod replace_surface;
pub(crate) mod verify_after;

pub mod draft;
pub mod fill_face;
pub mod imprint;
pub mod project_curve;
pub(crate) mod seam_relocation;
pub mod section;
pub mod shell_op;
pub mod split;
pub mod thicken;

pub mod defeature;
pub mod delete_faces;
pub mod feature_model;
pub mod heal;
pub mod sew;
#[cfg(not(target_arch = "wasm32"))]
pub mod solidify;
pub mod untrim;

pub mod classify;
/// Distance and material measurements between shapes.
#[allow(
    clippy::many_single_char_names,
    clippy::similar_names,
    clippy::suboptimal_flops,
    clippy::needless_range_loop,
    clippy::cast_precision_loss,
    clippy::doc_markdown,
    clippy::module_name_repetitions,
    clippy::cast_sign_loss,
    clippy::cast_possible_truncation,
    clippy::manual_let_else,
    clippy::needless_pass_by_value,
    clippy::imprecise_flops
)]
pub mod distance {
    // The facade combines lower-level queries with a native operation
    // that also needs the boolean engine (RFC 0007).
    mod boundary;
    pub(crate) mod exact_trim;
    mod material;
    #[cfg(test)]
    mod maximum_tests;
    #[path = "../distance.rs"]
    mod queries;

    #[cfg(not(target_arch = "wasm32"))]
    pub use crate::boolean::interference::solid_interference;
    pub use boundary::{nearest_boundary_curvatures, solid_boundary_normals};
    #[cfg(not(target_arch = "wasm32"))]
    pub(crate) use material::interference::direct_interference;
    pub(crate) use material::native_torus;
    pub use material::{
        material_distance, point_to_material_distance, points_to_material_distance,
    };
    pub use queries::{
        DistanceResult, MaximumDistanceError, MaximumDistanceResult, point_to_edge, point_to_face,
        point_to_solid_batch, point_to_solid_distance, solid_to_solid_distance,
        solid_to_solid_maximum_distance, solid_to_solid_maximum_distance_with_context,
    };
    pub(crate) use queries::{point_in_polygon_3d, point_to_face_distance, point_within_edge};
}
pub mod face_sense;
pub mod feature_recognition;
pub mod measure;
pub mod performance;
pub mod query;
pub mod validate;

pub mod tessellate;

pub mod assembly;
pub mod cache;
pub(crate) mod cap;
/// Carrier surface shared with sweep/pipe/loft end caps: re-exported so
/// profile builders (and their fixtures) construct hole loops at exactly
/// the carrier-evaluated positions the cap certifier requires.
pub use cap::nonplanar_ring_surface;
pub mod boundary_evolution;
pub mod compound_ops;
pub(crate) mod error_payloads;
pub use remus_offset::{OffsetError, RefusalKind};
pub mod evolution;
pub mod journal_ops;
pub(crate) mod polygon;
pub mod sketch;
pub(crate) mod triangle_intersection;
pub(crate) mod winding;

#[cfg(any(test, feature = "test-utils"))]
pub mod test_utils;

/// Compute `n · p` treating a `Point3` as a direction vector.
///
/// Equivalent to the dot product `n.x*p.x + n.y*p.y + n.z*p.z`, used
/// for the plane equation `n · point = d`.
/// How [`OperationsError::OffsetInterference`] describes its finding: a fold
/// for every kind but one the separation certificate could not decide.
fn offset_interference_outcome(interference: &remus_offset::ShellInterference) -> &'static str {
    if interference.kind == remus_offset::ShellInterferenceKind::SeparationUnproven {
        "is refused"
    } else {
        "would fold the body"
    }
}

fn dot_normal_point(n: Vec3, p: Point3) -> f64 {
    n.dot(Vec3::new(p.x(), p.y(), p.z()))
}

/// Refuse a solid with cavity shells in an engine that rebuilds only the
/// outer shell.
///
/// These engines assemble their result from the outer shell's faces, so a
/// cavity would be dropped from the result. The result still validates and
/// its volume is off only by the cavity's volume.
pub(crate) fn refuse_cavity_shells(
    topo: &remus_topology::Topology,
    solid: remus_topology::solid::SolidId,
    operation: &'static str,
) -> Result<(), OperationsError> {
    let cavities = topo.solid(solid)?.inner_shells().len();
    if cavities == 0 {
        return Ok(());
    }
    Err(OperationsError::Unsupported {
        operation,
        reason: format!(
            "solid has {cavities} cavity shell(s); this engine rebuilds only the outer shell"
        ),
    })
}

/// Resolve an edge's stored parameter authority without reconstructing it
/// from endpoint projection.
#[cfg_attr(target_arch = "wasm32", inline(never))]
pub(crate) fn authoritative_edge_domain(
    edge: &remus_topology::edge::Edge,
    context: &str,
) -> Result<(f64, f64), OperationsError> {
    edge.strict_domain()
        .map_err(|error| OperationsError::InvalidInput {
            reason: format!("{context} requires an authoritative edge domain: {error}"),
        })
}

pub(crate) fn preflight_face_edge_domains(
    topo: &remus_topology::Topology,
    faces: &[remus_topology::face::FaceId],
    context: &str,
) -> Result<(), OperationsError> {
    let mut seen = std::collections::BTreeSet::new();
    for &face_id in faces {
        let face = topo.face(face_id)?;
        for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
        {
            for oriented in topo.wire(wire_id)?.edges() {
                if seen.insert(oriented.edge().index()) {
                    authoritative_edge_domain(topo.edge(oriented.edge())?, context)?;
                }
            }
        }
    }
    Ok(())
}

/// Compatibility adapter for public raw-wire operations.
///
/// Legacy callers may provide a curved edge without a stored range. Establish
/// that authority once, validate it against the actual vertices, and persist
/// it before any downstream consumer runs. Malformed stored authority is never
/// replaced.
pub(crate) fn normalize_legacy_edge_domain(
    topo: &mut remus_topology::Topology,
    edge_id: remus_topology::edge::EdgeId,
    context: &str,
) -> Result<(f64, f64), OperationsError> {
    if let Ok(range) = topo.edge(edge_id)?.strict_domain() {
        return Ok(range);
    }
    let range = reconstruct_legacy_edge_domain(topo, edge_id, context)?;
    topo.edge_mut(edge_id)?.set_trim(Some(range));
    Ok(range)
}

/// Read-only legacy range reconstruction with the same certification as the
/// raw-wire adapter. Measurement needs only the edge and its two vertices.
pub(crate) fn reconstruct_legacy_edge_domain(
    topo: &remus_topology::Topology,
    edge_id: remus_topology::edge::EdgeId,
    context: &str,
) -> Result<(f64, f64), OperationsError> {
    use remus_topology::edge::{Edge, EdgeDomainError};

    let edge = topo.edge(edge_id)?;
    match edge.strict_domain() {
        Ok(range) => return Ok(range),
        Err(EdgeDomainError::Missing { .. }) => {}
        Err(error) => {
            return Err(OperationsError::InvalidInput {
                reason: format!("{context} has invalid stored parameter authority: {error}"),
            });
        }
    }

    let (start_id, end_id, curve, edge_tolerance) = {
        let edge = topo.edge(edge_id)?;
        (
            edge.start(),
            edge.end(),
            edge.curve().clone(),
            edge.tolerance(),
        )
    };
    let start_vertex = topo.vertex(start_id)?;
    let end_vertex = topo.vertex(end_id)?;
    let start_tolerance = start_vertex.tolerance();
    let end_tolerance = end_vertex.tolerance();
    if !start_tolerance.is_finite()
        || start_tolerance < 0.0
        || !end_tolerance.is_finite()
        || end_tolerance < 0.0
        || edge_tolerance.is_some_and(|value| !value.is_finite() || value < 0.0)
    {
        return Err(OperationsError::InvalidInput {
            reason: format!("{context} has invalid tolerance authority"),
        });
    }
    let start = start_vertex.point();
    let end = end_vertex.point();
    let reconstructed = curve.reconstruct_domain_from_endpoints(start, end);
    let tolerance = Edge::with_tolerance(start_id, end_id, curve.clone(), edge_tolerance)
        .effective_tolerance(start_tolerance.max(end_tolerance));
    let endpoint_residuals = |range: (f64, f64)| {
        (
            (curve.evaluate_with_endpoints(range.0, start, end) - start).length(),
            (curve.evaluate_with_endpoints(range.1, start, end) - end).length(),
        )
    };
    let direct_residuals = endpoint_residuals(reconstructed);
    let reversed = (reconstructed.1, reconstructed.0);
    let reversed_residuals = endpoint_residuals(reversed);
    let (range, endpoint_residuals) =
        if direct_residuals.0 <= tolerance && direct_residuals.1 <= tolerance {
            (reconstructed, direct_residuals)
        } else if reversed_residuals.0 <= tolerance && reversed_residuals.1 <= tolerance {
            (reversed, reversed_residuals)
        } else {
            (reconstructed, direct_residuals)
        };
    let mut probe = Edge::with_tolerance(start_id, end_id, curve.clone(), edge_tolerance);
    probe.set_trim(Some(range));
    probe
        .strict_domain()
        .map_err(|error| OperationsError::InvalidInput {
            reason: format!("{context} cannot establish parameter authority: {error}"),
        })?;
    let midpoint = f64::midpoint(range.0, range.1);
    let evaluated_mid = curve.evaluate_with_endpoints(midpoint, start, end);
    let tangent_mid = curve.tangent_with_endpoints(midpoint, start, end);
    if evaluated_mid.0.iter().any(|value| !value.is_finite())
        || tangent_mid.0.iter().any(|value| !value.is_finite())
    {
        return Err(OperationsError::InvalidInput {
            reason: format!("{context} reconstructed interior is not finite"),
        });
    }
    for (label, residual) in [
        ("start", endpoint_residuals.0),
        ("end", endpoint_residuals.1),
    ] {
        if !residual.is_finite() || residual > tolerance {
            return Err(OperationsError::InvalidInput {
                reason: format!(
                    "{context} reconstructed {label} is not certified (residual {residual}, \
                     tolerance {tolerance})"
                ),
            });
        }
    }

    Ok(range)
}

/// Errors from modeling operations.
#[derive(Debug, thiserror::Error)]
pub enum OperationsError {
    /// The exact pipeline could not produce this result and the caller's
    /// fallback policy is `ExactOnly`, so the approximate path was declined
    /// (kernel operation contract; taxonomy category `quality_refused`).
    ///
    /// `cause` names what the exact pipeline stopped on when that is known
    /// (the engine's own error, or the gate that refused its result). It is
    /// diagnostic text only, kept out of the message, which stays the same
    /// whatever the cause (callers compare it verbatim): match on the
    /// variant, never on the cause.
    #[error(
        "exact-only policy: the exact boolean pipeline could not produce \
         this result and the approximate fallback was declined"
    )]
    ExactOnlyUnattainable {
        /// What the exact pipeline stopped on, when known.
        cause: Option<String>,
    },

    /// The input shape is invalid for this operation.
    #[error("invalid input: {reason}")]
    InvalidInput {
        /// Description of what is wrong.
        reason: String,
    },

    /// A direct-edit refusal historically reported under the invalid-input code.
    #[error("invalid input: {reason}")]
    EditRefused {
        /// Evidence available at the refusal site.
        kind: RefusalKind,
        /// Description of the refusal.
        reason: String,
    },

    /// The operation produced a non-manifold result.
    #[error("non-manifold result")]
    NonManifoldResult,

    /// The operation produced an empty result (no geometry).
    ///
    /// Boolean operations return this when the algebraic outcome is the
    /// empty set: `Cut(A, B)` when `A ⊆ B`, or any operation on
    /// pre-collapsed inputs. Distinguishable from [`InvalidInput`] so
    /// callers can apply empty-operand identity rules without
    /// string-matching the error message.
    ///
    /// [`InvalidInput`]: Self::InvalidInput
    #[error("empty result: {reason}")]
    EmptyResult {
        /// Description of the empty-result scenario.
        reason: String,
    },

    /// The input is well-formed but the operation has no exact construction
    /// for this configuration.
    ///
    /// Returned in place of an approximate, degraded or invalid result, so
    /// callers can distinguish "this cannot be built exactly" from "these
    /// arguments are wrong" ([`InvalidInput`]) without matching on message
    /// text. Retrying with the same inputs will not help; the caller must
    /// either change the model or accept an explicitly approximate route.
    ///
    /// [`InvalidInput`]: Self::InvalidInput
    #[error("{operation}: unsupported configuration: {reason}")]
    Unsupported {
        /// Name of the operation that declined.
        operation: &'static str,
        /// Why this configuration has no exact construction.
        reason: String,
    },

    /// A direct-edit construction that refused under the legacy unsupported diagnostic.
    #[error("{operation}: unsupported configuration: {reason}")]
    UnsupportedEdit {
        /// Operation that declined.
        operation: &'static str,
        /// Evidence from the attempted construction.
        kind: RefusalKind,
        /// Explanation carried by the legacy diagnostic.
        reason: String,
    },

    /// A measurement is undefined for the supplied dimensional body class.
    #[error("{operation} requires a {expected} body, but the supplied body is {actual}")]
    BodyClassMeasureMismatch {
        /// Measurement that was requested.
        operation: &'static str,
        /// Body class on which the measurement is defined.
        expected: &'static str,
        /// Actual body class supplied by the caller.
        actual: &'static str,
    },

    /// An operation has no qualified implementation for this body class.
    #[error("{operation} does not support {actual} bodies")]
    BodyClassOperationUnsupported {
        /// Operation that was requested.
        operation: &'static str,
        /// Actual body class supplied by the caller.
        actual: &'static str,
    },

    /// A newly constructed body failed its class-specific postcondition.
    #[error("constructed {body_class} body failed validation with {error_count} error(s)")]
    BodyValidationFailed {
        /// Class of body that was being constructed.
        body_class: &'static str,
        /// Number of error-severity validation findings.
        error_count: usize,
    },

    /// An operation built a result from its input, and that result failed the
    /// operation's own validation postcondition: it carries Error-severity
    /// validation issues the input did not have. The engine failed, not the
    /// input; the result was refused and the topology rolled back.
    ///
    /// Returned by the fillet and chamfer engines in place of
    /// [`InvalidInput`], which they used before for the same refusal. Input
    /// that is invalid before an engine runs is still [`InvalidInput`].
    ///
    /// [`InvalidInput`]: Self::InvalidInput
    #[error("{operation} postcondition validation failed with {error_count} error(s): {summary}")]
    PostconditionFailed {
        /// Name of the operation whose result was refused.
        operation: &'static str,
        /// Number of Error-severity validation issues on the result.
        error_count: usize,
        /// The first few Error-severity issue descriptions, `; `-separated.
        summary: String,
    },

    /// Healing completed its mutation pass, but the result did not satisfy
    /// both independent solid validators. The attempted repairs were rolled
    /// back and remain available for disclosure on the error value.
    #[error(
        "healing result refused: operations validator found {operations_errors} error(s), \
         check validator found {check_errors} error(s)"
    )]
    HealingValidationFailed {
        /// Error count from the L3 operations validator.
        operations_errors: usize,
        /// Error count from the independent L2 check validator.
        check_errors: usize,
        /// Exact repair categories attempted before rollback.
        healing: crate::error_payloads::HealingReport,
    },

    /// A validator errored before it could establish the healed result's
    /// validity. The attempted repairs were rolled back.
    #[error("healing verification unavailable from {validator}: {reason}")]
    HealingVerificationUnavailable {
        /// Validator that could not produce a verdict.
        validator: &'static str,
        /// Typed lower-layer failure rendered for diagnostics.
        reason: String,
        /// Exact repair categories attempted before rollback.
        healing: crate::error_payloads::HealingReport,
    },

    /// A configured fixer declined at least one requested repair. Any repairs
    /// made earlier in the pass were rolled back and are disclosed here.
    #[error("configured healing refused {refusal_count} unresolved repair site(s)")]
    HealingRepairRefused {
        /// Total number of sites whose requested repair was declined.
        refusal_count: usize,
        /// Repairs attempted before the refusal was known.
        actions: Vec<remus_heal::fix::RepairAction>,
        /// Typed reasons and affected-site counts.
        refusals: Vec<remus_heal::fix::RepairRefusal>,
    },

    /// Configured healing completed, but the result failed validation. The
    /// complete attempted repair disclosure is retained after rollback.
    #[error(
        "configured healing result refused: operations validator found {operations_errors} \
         error(s), check validator found {check_errors} error(s)"
    )]
    ConfiguredHealingValidationFailed {
        /// Error count from the L3 operations validator.
        operations_errors: usize,
        /// Error count from the independent L2 check validator.
        check_errors: usize,
        /// Repairs attempted before validation vetoed the commit.
        actions: Vec<remus_heal::fix::RepairAction>,
    },

    /// A validator errored before it could establish configured healing's
    /// validity. The complete attempted repair disclosure is retained.
    #[error("configured healing verification unavailable from {validator}: {reason}")]
    ConfiguredHealingVerificationUnavailable {
        /// Validator that could not produce a verdict.
        validator: &'static str,
        /// Typed lower-layer failure rendered for diagnostics.
        reason: String,
        /// Repairs attempted before verification failed.
        actions: Vec<remus_heal::fix::RepairAction>,
    },

    /// A pattern would place two instances over the same material volume.
    ///
    /// Returning the instances as an ordinary compound would double-count
    /// mass and present intersecting bodies as a valid pattern. Until pattern
    /// fusing can also preserve truthful face evolution, the exact operation
    /// refuses this configuration instead.
    #[error(
        "pattern instances {first} and {second} overlap by {overlap_volume:e} \
         model-unit^3 (material-overlap floor {threshold:e}); exact instance \
         fusing with face evolution is not yet supported"
    )]
    PatternInstancesOverlap {
        /// Zero-based index of the first overlapping pattern instance.
        first: usize,
        /// Zero-based index of the second overlapping pattern instance.
        second: usize,
        /// Measured volume of their exact intersection.
        overlap_volume: f64,
        /// Scale-relative volume below which contact is non-material.
        threshold: f64,
    },

    /// A history-free band on the moved cap's rim could be a chamfer or a
    /// draft (#1957): the move refuses rather than guess, leaving the source
    /// untouched. Resolve it with
    /// [`MoveFacesOptions`](crate::push_pull::MoveFacesOptions).
    #[error(
        "ambiguous rim band: face {} between cap {} and wall {} (cap edge {}, setbacks {} on the \
         cap and {} on the wall) has no history that reads it as a chamfer or a draft; pass an \
         explicit ambiguous-rim resolution (treat as chamfer, or treat as draft)",
        .0.face.index(),
        .0.cap.index(),
        .0.wall.index(),
        .0.edge.index(),
        .0.cap_setback,
        .0.wall_setback
    )]
    AmbiguousRimChamfer(error_payloads::AmbiguousRimBand),

    /// A referenced topology entity was not found.
    #[error(transparent)]
    Topology(#[from] remus_topology::TopologyError),

    /// A math error occurred during the operation.
    #[error(transparent)]
    Math(#[from] remus_math::MathError),

    /// A GFA algorithm error occurred.
    #[error("algo: {0}")]
    Algo(#[from] remus_algo::error::AlgoError),

    /// A blend (fillet/chamfer v2) error occurred.
    #[error("blend: {0}")]
    Blend(#[from] remus_blend::BlendError),
    /// A chamfer of exactly the selected edges does not build, but the
    /// selection is part of a longer tangent-continuous chain whose chamfer
    /// does. [`blend_ops::chamfer_v2`] chamfers exactly its selection and
    /// never propagates on its own; the caller chooses: chamfer `chain`
    /// (or call [`blend_ops::chamfer_v2_tangent_chain`] on the selection),
    /// or keep the selection and its refusal, `reason`.
    #[error(
        "chamfer: the selected edges {selected:?} end inside the tangent chain {chain:?}, whose chamfer builds; chamfer the whole chain: {reason}"
    )]
    ChamferTangentChainRequired {
        /// Arena indices of the selected edges.
        selected: Vec<usize>,
        /// Arena indices of the whole tangent chain through the selection,
        /// in chain order.
        chain: Vec<usize>,
        /// Why the selection alone refused.
        reason: String,
    },

    /// An exact blend-band resize was refused.
    #[error("resize blend: {0}")]
    ResizeBlend(#[from] error_payloads::ResizeBlendError),

    /// A blend-cluster recognition was refused.
    #[error("blend cluster: {0}")]
    BlendCluster(#[from] error_payloads::BlendClusterError),

    /// A face-set delete was refused.
    #[error("delete faces: {0}")]
    DeleteFaces(#[from] error_payloads::DeleteFacesError),

    /// A feature-model read or feature edit was refused.
    #[error("feature: {0}")]
    FeatureEdit(#[from] error_payloads::FeatureEditError),

    /// A check (classification/validation/distance) error occurred.
    #[error("check: {0}")]
    Check(#[from] remus_check::CheckError),

    /// A geometry conversion error occurred.
    #[error("geometry: {0}")]
    Geometry(#[from] remus_geometry::error::GeomError),

    /// A shape-healing operation failed.
    #[error("heal: {0}")]
    Heal(#[from] remus_heal::HealError),

    /// A topology-preserving offset or move-face operation was refused.
    #[error("offset: {0}")]
    Offset(#[from] remus_offset::OffsetError),

    /// An inward offset reached the body's own half-thickness, so the
    /// boundary would pass through itself and nothing of positive volume
    /// remains.
    ///
    /// Refused before construction when the body's thickness is certified
    /// (`thickness` is `Some`: an all-planar, straight-edged solid lies
    /// between two parallel planes no more than `2 * |distance|` apart), and
    /// after construction when the result's outer shell came out inside out
    /// (`thickness` is `None`). Either way the topology, journal and handles
    /// are rolled back. A geometric condition of this body and distance, not
    /// a malformed argument: a smaller `|distance|` succeeds.
    #[error(
        "{operation} collapsed the solid: inward offset {distance} {}",
        match thickness {
            Some(t) => format!("reaches half of the body's thickness {t}"),
            None => "turned the result's outer shell inside out".to_string(),
        }
    )]
    OffsetCollapsed {
        /// Name of the offset operation (`"offset"` or `"arc offset"`).
        operation: &'static str,
        /// The requested signed offset distance (negative: inward).
        distance: f64,
        /// Certified minimum thickness of the body, model units, when known.
        thickness: Option<f64>,
    },

    /// An offset would carry two shells of the body through each other, or
    /// a cavity through itself, and no qualified removal exists for the fold.
    ///
    /// Refused before construction when the body's own extents certify it,
    /// and on the constructed result when shell separation cannot be proven
    /// (see `remus_offset::interference`). Either way the topology, journal
    /// and handles are rolled back. A geometric condition of this body and
    /// distance, not a malformed argument: a smaller `|distance|` succeeds.
    /// The exception is `SeparationUnproven`, which certifies no fold at
    /// all: the offset may be valid, and no certificate covers the body.
    #[error(
        "{operation} by {distance} {}: {interference}",
        offset_interference_outcome(interference)
    )]
    OffsetInterference {
        /// Name of the offset operation (`"offset"`, `"arc offset"` or
        /// `"shell"`).
        operation: &'static str,
        /// The requested signed offset distance.
        distance: f64,
        /// The shells involved and the room the offset needed.
        interference: remus_offset::ShellInterference,
    },

    /// An operation completed only a subset of the requested items.
    #[error("{operation} produced a partial result: {succeeded} succeeded, {failed} failed")]
    PartialResult {
        /// Name of the operation.
        operation: &'static str,
        /// Number of requested items that succeeded.
        succeeded: usize,
        /// Number of requested items that failed.
        failed: usize,
    },
}

impl OperationsError {
    /// Evidence behind a direct-edit refusal, independent of the legacy diagnostic code.
    #[must_use]
    pub const fn refusal_kind(&self) -> RefusalKind {
        use remus_blend::BlendError;

        match self {
            Self::EditRefused { kind, .. } | Self::UnsupportedEdit { kind, .. } => *kind,
            Self::Offset(error) => error.refusal_kind(),
            Self::ResizeBlend(error) => error.refusal_kind(),
            Self::BlendCluster(error) => error.refusal_kind(),
            Self::DeleteFaces(error) => error.refusal_kind(),
            Self::FeatureEdit(error) => error.refusal_kind(),
            Self::OffsetInterference { interference, .. } => interference.kind.refusal_kind(),
            Self::InvalidInput { .. } | Self::BodyClassMeasureMismatch { .. } => {
                RefusalKind::InvalidInput
            }
            Self::OffsetCollapsed { .. }
            | Self::EmptyResult { .. }
            | Self::PatternInstancesOverlap { .. } => RefusalKind::Limit,
            Self::Unsupported { .. }
            | Self::BodyClassOperationUnsupported { .. }
            | Self::ChamferTangentChainRequired { .. }
            | Self::ExactOnlyUnattainable { .. } => RefusalKind::Unsupported,
            Self::Blend(error) => match error {
                BlendError::InvalidInput { .. } | BlendError::SetbackMismatch { .. } => {
                    RefusalKind::InvalidInput
                }
                BlendError::RadiusTooLarge { .. } => RefusalKind::Limit,
                BlendError::CliffEncountered { margin_only, .. } => {
                    if *margin_only {
                        RefusalKind::Unproven
                    } else {
                        RefusalKind::Limit
                    }
                }
                BlendError::UnsupportedFaceFaceBlend { .. }
                | BlendError::UnsupportedVertexBlend { .. }
                | BlendError::UnsupportedSetbackCorner { .. }
                | BlendError::UnsupportedSeamCrossing { .. }
                | BlendError::UnsupportedVariableSupport { .. }
                | BlendError::UnsupportedSurface { .. }
                | BlendError::UnrecordedCorner { .. } => RefusalKind::Unsupported,
                BlendError::StartSolutionFailure { .. }
                | BlendError::WalkingFailure { .. }
                | BlendError::TwistedSurface { .. }
                | BlendError::TrimmingFailure { .. }
                | BlendError::CornerFailure { .. }
                | BlendError::EdgesNotBlended { .. }
                | BlendError::Topology(_)
                | BlendError::Math(_) => RefusalKind::Unproven,
            },
            Self::AmbiguousRimChamfer(_)
            | Self::NonManifoldResult
            | Self::BodyValidationFailed { .. }
            | Self::PostconditionFailed { .. }
            | Self::HealingValidationFailed { .. }
            | Self::HealingVerificationUnavailable { .. }
            | Self::HealingRepairRefused { .. }
            | Self::ConfiguredHealingValidationFailed { .. }
            | Self::ConfiguredHealingVerificationUnavailable { .. }
            | Self::Topology(_)
            | Self::Math(_)
            | Self::Algo(_)
            | Self::Check(_)
            | Self::Geometry(_)
            | Self::Heal(_)
            | Self::PartialResult { .. } => RefusalKind::Unproven,
        }
    }
}

#[cfg(test)]
mod edge_domain_authority_tests {
    #![allow(clippy::expect_used, clippy::unwrap_used)]

    use super::*;
    use remus_math::curves::Circle3D;
    use remus_topology::Topology;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::explorer::solid_edges;
    use remus_topology::vertex::Vertex;

    #[test]
    fn authoritative_edge_domain_preserves_descending_and_lifted_ranges() {
        let mut topo = Topology::new();
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 2.0).unwrap();

        for range in [(5.5, 0.5), (5.5, std::f64::consts::TAU + 0.5)] {
            let start = topo.add_vertex(Vertex::new(circle.evaluate(range.0), 1.0e-7));
            let end = topo.add_vertex(Vertex::new(circle.evaluate(range.1), 1.0e-7));
            let mut edge = Edge::new(start, end, EdgeCurve::Circle(circle.clone()));
            edge.set_trim(Some(range));
            assert_eq!(authoritative_edge_domain(&edge, "test").unwrap(), range);
        }

        let start = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1.0e-7));
        let missing = Edge::new(start, start, EdgeCurve::Circle(circle));
        let error = authoritative_edge_domain(&missing, "test probe").unwrap_err();
        assert!(matches!(error, OperationsError::InvalidInput { .. }));
        assert!(
            error
                .to_string()
                .contains("test probe requires an authoritative edge domain")
        );

        let line = Edge::new(start, start, EdgeCurve::Line);
        assert_eq!(
            authoritative_edge_domain(&line, "line").unwrap(),
            (0.0, 1.0)
        );
    }

    #[test]
    fn bounding_box_refuses_missing_curved_authority_without_mutation() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_cylinder(&mut topo, 2.0, 3.0).unwrap();
        let rim = solid_edges(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&edge_id| {
                topo.edge(edge_id)
                    .is_ok_and(|edge| matches!(edge.curve(), EdgeCurve::Circle(_)))
            })
            .expect("cylinder must have a circular rim");
        topo.edge_mut(rim).unwrap().set_trim(None);
        let before = (
            topo.num_vertices(),
            topo.num_edges(),
            topo.num_wires(),
            topo.num_faces(),
            topo.num_shells(),
            topo.num_solids(),
            topo.allocated_slot_count(),
        );

        let bbox_error = crate::measure::solid_bounding_box(&topo, solid).unwrap_err();
        assert!(bbox_error.to_string().contains("authoritative edge domain"));
        // The primitive closed form consumes no edge parameters, so it remains
        // available; strict refusal is attached to actual edge-domain readers,
        // not imposed as a blanket solid-validity check.
        assert!(crate::measure::solid_volume(&topo, solid, 0.01).is_ok());

        assert_eq!(
            before,
            (
                topo.num_vertices(),
                topo.num_edges(),
                topo.num_wires(),
                topo.num_faces(),
                topo.num_shells(),
                topo.num_solids(),
                topo.allocated_slot_count(),
            )
        );
    }
}
