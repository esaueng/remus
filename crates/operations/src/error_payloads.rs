//! Types carried inside [`OperationsError`](crate::OperationsError) variants.
//!
//! The error enum sits below every operation, so the types its variants embed
//! must too (RFC 0007 stage 0). Each is re-exported at its original path:
//! `heal::HealingReport`, `resize_blend::ResizeBlendError`,
//! `blend_cluster::BlendClusterError`, `push_pull::AmbiguousRimBand`,
//! `delete_faces::DeleteFacesError`, `feature_model::{FeatureEditError,
//! Parameter, NotEditableReason}`.

use crate::RefusalKind;
use remus_topology::edge::EdgeId;
use remus_topology::face::FaceId;

/// A band on a moved planar cap's rim that geometry alone cannot read as a
/// chamfer or a draft, and that no journal history decides (#1957).
///
/// The band stands on walls the move slides along and cuts one cap edge at
/// constant setbacks: a two-distance chamfer and a drafted section have
/// exactly this shape, equal setbacks included (a 45° draft). Carried, it
/// translates with the cap; read as a draft, the move re-limits it. The
/// move refuses rather than guess; the caller decides with
/// [`AmbiguousRimResolution`](crate::push_pull::AmbiguousRimResolution).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AmbiguousRimBand {
    /// The selected cap face the band meets.
    pub cap: FaceId,
    /// The sloped band face (the first of its component in face order).
    pub face: FaceId,
    /// The wall the band stands on.
    pub wall: FaceId,
    /// An edge the band shares with the cap.
    pub edge: EdgeId,
    /// Setback of the band's cap edge from the sharp edge it replaced.
    pub cap_setback: f64,
    /// Depth of the band's wall edge below the cap plane.
    pub wall_setback: f64,
}

/// Machine-readable kind of repair performed by [`heal_solid`](crate::heal::heal_solid).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HealingChangeKind {
    /// A wire endpoint gap was closed.
    WireGapClosed,
    /// Coincident vertices were merged.
    VertexMerged,
    /// A degenerate edge was removed.
    DegenerateEdgeRemoved,
    /// A small face was removed.
    SmallFaceRemoved,
    /// A duplicate face was removed.
    DuplicateFaceRemoved,
    /// A face orientation was corrected.
    FaceOrientationFixed,
}

impl HealingChangeKind {
    /// Stable wire name used by structured bindings.
    #[must_use]
    pub const fn code(self) -> &'static str {
        match self {
            Self::WireGapClosed => "wire_gap_closed",
            Self::VertexMerged => "vertex_merged",
            Self::DegenerateEdgeRemoved => "degenerate_edge_removed",
            Self::SmallFaceRemoved => "small_face_removed",
            Self::DuplicateFaceRemoved => "duplicate_face_removed",
            Self::FaceOrientationFixed => "face_orientation_fixed",
        }
    }
}

/// One non-empty repair category from a [`HealingReport`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct HealingChange {
    /// What repair was performed.
    pub kind: HealingChangeKind,
    /// Number of repairs of this kind.
    pub count: usize,
}

/// Summary of repairs performed by [`heal_solid`](crate::heal::heal_solid).
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct HealingReport {
    /// Number of coincident vertices merged.
    pub vertices_merged: usize,
    /// Number of degenerate edges removed.
    pub degenerate_edges_removed: usize,
    /// Number of face orientations fixed.
    pub orientations_fixed: usize,
    /// Number of wire gaps closed.
    pub wire_gaps_closed: usize,
    /// Number of small faces removed.
    pub small_faces_removed: usize,
    /// Number of duplicate faces removed.
    pub duplicate_faces_removed: usize,
}

impl HealingReport {
    /// Every repair category that changed topology, excluding zero-count no-ops.
    #[must_use]
    pub fn changes(&self) -> Vec<HealingChange> {
        [
            (HealingChangeKind::WireGapClosed, self.wire_gaps_closed),
            (HealingChangeKind::VertexMerged, self.vertices_merged),
            (
                HealingChangeKind::DegenerateEdgeRemoved,
                self.degenerate_edges_removed,
            ),
            (
                HealingChangeKind::SmallFaceRemoved,
                self.small_faces_removed,
            ),
            (
                HealingChangeKind::DuplicateFaceRemoved,
                self.duplicate_faces_removed,
            ),
            (
                HealingChangeKind::FaceOrientationFixed,
                self.orientations_fixed,
            ),
        ]
        .into_iter()
        .filter_map(|(kind, count)| (count > 0).then_some(HealingChange { kind, count }))
        .collect()
    }

    /// Total number of disclosed repairs.
    #[must_use]
    pub const fn total(&self) -> usize {
        self.vertices_merged
            + self.degenerate_edges_removed
            + self.orientations_fixed
            + self.wire_gaps_closed
            + self.small_faces_removed
            + self.duplicate_faces_removed
    }
}

/// Stable, machine-readable refusal from [`resize_blend`](crate::resize_blend::resize_blend).
#[derive(Debug, thiserror::Error)]
pub enum ResizeBlendError {
    /// Caller arguments or handles cannot name a resize request.
    #[error("invalid input: {reason}")]
    InvalidInput {
        /// Refusal detail.
        reason: String,
    },
    /// The selected face is not a supported analytic blend surface.
    #[error("selected face is not an analytic torus/cylinder/sphere blend: {surface}")]
    BandNotAnalytic {
        /// Selected surface type.
        surface: &'static str,
    },
    /// Caller radius does not match the exact band radius.
    #[error("expected radius {expected} mm, but the exact band radius is {actual} mm")]
    RadiusMismatch {
        /// Caller-provided witness.
        expected: f64,
        /// Exact topology measurement.
        actual: f64,
    },
    /// The band closes into or is supported by freeform geometry.
    #[error("blend band touches a freeform face")]
    BandTouchesFreeform,
    /// The support surfaces cannot be reconstructed exactly in this phase.
    #[error("unsupported analytic support pair: {first} x {second}")]
    UnsupportedSupportPair {
        /// First support surface type.
        first: &'static str,
        /// Second support surface type.
        second: &'static str,
    },
    /// The requested radius cannot fit on the recovered sharp feature.
    #[error("radius {radius} mm does not fit on the recovered sharp feature")]
    RadiusTooLarge {
        /// Whether support exhaustion was measured or inferred from a failed trim.
        kind: RefusalKind,
        /// Requested radius.
        radius: f64,
    },
    /// Exact topology analysis or reconstruction could not produce one answer.
    #[error("exact reconstruction refused: {reason}")]
    ReconstructionFailed {
        /// Whether a construction is missing or its result could not be certified.
        kind: RefusalKind,
        /// Refusal detail.
        reason: String,
    },
}

impl ResizeBlendError {
    /// Evidence behind this refusal.
    #[must_use]
    pub const fn refusal_kind(&self) -> RefusalKind {
        match self {
            Self::InvalidInput { .. } | Self::RadiusMismatch { .. } => RefusalKind::InvalidInput,
            Self::BandNotAnalytic { .. }
            | Self::BandTouchesFreeform
            | Self::UnsupportedSupportPair { .. } => RefusalKind::Unsupported,
            Self::RadiusTooLarge { kind, .. } => *kind,
            Self::ReconstructionFailed { kind, .. } => *kind,
        }
    }

    /// Stable code used across the WASM boundary.
    #[must_use]
    pub const fn code(&self) -> &'static str {
        match self {
            Self::InvalidInput { .. } => "invalid-input",
            Self::BandNotAnalytic { .. } => "blend-band-not-analytic",
            Self::RadiusMismatch { .. } => "blend-radius-mismatch",
            Self::BandTouchesFreeform => "band-touches-freeform",
            Self::UnsupportedSupportPair { .. } => "unsupported-support-pair",
            Self::RadiusTooLarge { .. } => "radius-too-large",
            Self::ReconstructionFailed { .. } => "resize-blend-failed",
        }
    }
}

/// Which step of a resize through a blend group refused the diameter.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DiameterRefusalCause {
    /// The exact resize of the sharp wall would meet another face at this
    /// diameter (a topology change).
    WallMeetsFace,
    /// The group's blends did not re-fillet on the resized sharp body in any
    /// planned stage order.
    GroupReblendFailed,
}

impl DiameterRefusalCause {
    /// Stable code used across the WASM boundary as `details.reason`.
    #[must_use]
    pub const fn code(self) -> &'static str {
        match self {
            Self::WallMeetsFace => "wall_meets_face",
            Self::GroupReblendFailed => "group_reblend_failed",
        }
    }
}

fn diameter_refusal_message(diameter: f64, cause: DiameterRefusalCause, reason: &str) -> String {
    match cause {
        DiameterRefusalCause::WallMeetsFace => format!(
            "diameter {diameter} mm cannot be built with the existing supports and blends; try a smaller diameter: {reason}"
        ),
        DiameterRefusalCause::GroupReblendFailed => format!(
            "diameter {diameter} mm cannot be built: the blends around the wall do not re-fillet on the resized body: {reason}"
        ),
    }
}

/// Stable, machine-readable refusal from
/// [`recognize_blend_cluster`](crate::blend_cluster::recognize_blend_cluster).
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum BlendClusterError {
    /// A cylindrical support cannot reach this diameter while retaining its blends.
    ///
    /// [`DiameterRefusalCause::WallMeetsFace`] identifies the sharp-wall step.
    /// A [`DiameterRefusalCause::GroupReblendFailed`] refusal says the
    /// group did not re-fillet on the resized body, which can hold at every
    /// diameter, so its message does not advise a smaller one.
    #[error("{}", diameter_refusal_message(*diameter, *cause, reason))]
    DiameterUnbuildable {
        /// Evidence from the sharp-wall or group-reblend attempt.
        kind: RefusalKind,
        /// Requested diameter, in model units.
        diameter: f64,
        /// Sharp-wall or re-fillet refusal.
        reason: String,
        /// Which step refused.
        cause: DiameterRefusalCause,
    },
    /// The seed does not name a face of the solid.
    #[error("invalid blend-cluster seed: {reason}")]
    InvalidSeed {
        /// Refusal detail.
        reason: String,
    },
    /// The seed is neither a blend nor a face a recognized blend rolls on.
    #[error("face {seed} supports no blend and is not one")]
    NoDependentBlends {
        /// Arena index of the seed face.
        seed: usize,
    },
    /// A face the dependent group reaches is blend-like but not proven to be
    /// a rolling-ball blend, so the group cannot be closed.
    #[error("face {face} touches the blend group but is not a recognized blend: {reason}")]
    UnrecognizedMember {
        /// Arena index of the unrecognized face.
        face: usize,
        /// Measured refusal detail.
        reason: String,
    },
    /// A recognized member's sharp edge or vertex has no closed form here,
    /// or (on removal) a member was read only within a bound
    /// ([`BlendMemberForm::BoundedRollingBall`](crate::blend_cluster::BlendMemberForm::BoundedRollingBall)),
    /// so there is no exact sharp body to restore.
    #[error("blend member face {face} has no closed-form sharp feature: {reason}")]
    NoSharpForm {
        /// Whether a sharp carrier is outside scope or could not be established.
        kind: RefusalKind,
        /// Arena index of one face of the member.
        face: usize,
        /// Refusal detail.
        reason: String,
    },
    /// A removal request is malformed: no members, an index outside the
    /// cluster, a cluster that no longer describes the solid, or a solid
    /// outside the qualified scope.
    #[error("invalid blend-cluster removal: {reason}")]
    InvalidRemoval {
        /// Refusal detail.
        reason: String,
    },
    /// Removing the requested members alone would leave a retained blend
    /// hanging (a corner patch without the bands it closes, or a band that
    /// runs into a removed corner). `required` is the smallest dependency
    /// closed member set containing the request.
    #[error("blend members {requested:?} cannot be removed without {required:?}")]
    DependentMembers {
        /// Requested member indices.
        requested: Vec<usize>,
        /// The dependency closure of the request (member indices).
        required: Vec<usize>,
    },
    /// A removed member rolls on a support whose extension is not qualified
    /// (only plane and cylinder supports are extended exactly).
    #[error("blend support face {face} is a {surface}; only plane and cylinder supports extend")]
    UnsupportedSupport {
        /// Arena index of the support face.
        face: usize,
        /// Surface type tag of the support.
        surface: &'static str,
    },
    /// The sharp parent is not uniquely determined, or cannot be
    /// represented exactly from the retained boundary.
    #[error("the sharp parent is ambiguous: {reason}")]
    AmbiguousSharp {
        /// Refusal detail.
        reason: String,
    },
    /// The reconstructed sharp body failed its exactness postconditions.
    #[error("sharp reconstruction failed: {reason}")]
    SharpRebuildFailed {
        /// Refusal detail.
        reason: String,
    },
    /// A re-fillet request is malformed: a radius override for something
    /// that is not a removed band, or a radius that is not finite and
    /// positive.
    #[error("invalid blend-cluster re-fillet: {reason}")]
    InvalidReblend {
        /// Refusal detail.
        reason: String,
    },
    /// No planned order of re-fillet stages builds the requested radius set
    /// on the sharp body as one valid, watertight solid.
    #[error("the blend group cannot be re-filleted: {reason}")]
    ReblendFailed {
        /// The refusal of every attempted stage order.
        reason: String,
    },
    /// A prepared group edit was requested for a face no blend-group route
    /// edits (not a band of a recognized group, or not a support carrying
    /// one, or a group that does not remove to sharp); the unprepared edit
    /// answers it.
    #[error("no blend-group edit can be prepared here: {reason}")]
    NotPrepared {
        /// Evidence available at the preparation refusal.
        kind: RefusalKind,
        /// Refusal detail.
        reason: String,
    },
}

impl BlendClusterError {
    /// Evidence behind this refusal.
    #[must_use]
    pub const fn refusal_kind(&self) -> RefusalKind {
        match self {
            Self::DiameterUnbuildable { kind, .. }
            | Self::NotPrepared { kind, .. }
            | Self::NoSharpForm { kind, .. } => *kind,
            Self::InvalidSeed { .. }
            | Self::InvalidRemoval { .. }
            | Self::InvalidReblend { .. } => RefusalKind::InvalidInput,
            Self::NoDependentBlends { .. } | Self::UnsupportedSupport { .. } => {
                RefusalKind::Unsupported
            }
            Self::DependentMembers { .. } => RefusalKind::Limit,
            Self::UnrecognizedMember { .. }
            | Self::AmbiguousSharp { .. }
            | Self::SharpRebuildFailed { .. }
            | Self::ReblendFailed { .. } => RefusalKind::Unproven,
        }
    }

    /// Stable code used across the WASM boundary.
    #[must_use]
    pub const fn code(&self) -> &'static str {
        match self {
            Self::DiameterUnbuildable { .. } => "cylinder-diameter-unbuildable",
            Self::InvalidSeed { .. } => "blend-cluster-invalid-seed",
            Self::NoDependentBlends { .. } => "blend-cluster-no-blends",
            Self::UnrecognizedMember { .. } => "blend-cluster-unrecognized-member",
            Self::NoSharpForm { .. } => "blend-cluster-no-sharp-form",
            Self::InvalidRemoval { .. } => "blend-cluster-invalid-removal",
            Self::DependentMembers { .. } => "blend-cluster-dependent-members",
            Self::UnsupportedSupport { .. } => "blend-cluster-unsupported-support",
            Self::AmbiguousSharp { .. } => "blend-cluster-ambiguous-sharp",
            Self::SharpRebuildFailed { .. } => "blend-cluster-sharp-rebuild-failed",
            Self::InvalidReblend { .. } => "blend-cluster-invalid-reblend",
            Self::ReblendFailed { .. } => "blend-cluster-reblend-failed",
            Self::NotPrepared { .. } => "blend-cluster-not-prepared",
        }
    }
}

/// Stable, machine-readable refusal from
/// [`delete_faces`](crate::delete_faces::delete_faces).
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum DeleteFacesError {
    /// The selection does not name a deletable set of faces: it is empty,
    /// names a face that is not on the solid's outer shell (another solid's
    /// face or a cavity face), would leave nothing, or the solid around it is
    /// not edge-manifold.
    #[error("invalid face selection: {reason}")]
    InvalidSelection {
        /// Refusal detail.
        reason: String,
    },
    /// The kept faces around the gap close it in no way, or in more than
    /// one way: a vertex whose extension meets no kept carrier, or several
    /// at different points, or new edges the faces on either side do not
    /// agree on. The closure is never chosen among several.
    #[error("the gap closes in {closures} ways, not one: {reason}")]
    AmbiguousClosure {
        /// How many closures were found: zero, or two and more.
        closures: usize,
        /// What was ambiguous, naming the vertex or edge.
        reason: String,
    },
    /// A kept face that borders the gap lies on a carrier the closure cannot
    /// extend yet (a NURBS face, or one whose meeting with another kept
    /// carrier has no closed form here), and no other route removed the
    /// selection.
    #[error("kept face {face} is a {surface}, which the closure does not extend: {detail}")]
    UnsupportedNeighbour {
        /// Arena index of the kept face.
        face: usize,
        /// Its surface type tag.
        surface: &'static str,
        /// Why the closure stopped, with the other routes' refusals.
        detail: String,
    },
    /// The deleted faces include a blend that consumed a face whole: the
    /// gap needs a face no kept carrier provides.
    #[error("the deleted blend faces {faces:?} consumed a face the closure needs: {reason}")]
    BlendConsumedFace {
        /// Arena indices of the deleted faces at the open end.
        faces: Vec<usize>,
        /// Refusal detail.
        reason: String,
    },
    /// A route built a closure that failed the result checks (validation,
    /// a closed mesh, intrusion, or the sign of the volume change).
    #[error("the {route} closure failed its checks: {reason}")]
    CheckFailed {
        /// The route whose result failed.
        route: &'static str,
        /// The first failed check.
        reason: String,
    },
    /// The closure built a result that passed its checks, but the
    /// independent witness (the source with the deleted faces' region
    /// filled from the kept faces' carrier sides alone) is another solid:
    /// their volumes differ, a surface point of one lies off the other, or
    /// a point beside a new edge reads otherwise in the result than the
    /// kept carriers' sides say. Code `delete_faces:witness_disagrees`.
    #[error("the closure's result disagrees with its independent witness: {reason}")]
    WitnessDisagrees {
        /// How the two differ.
        reason: String,
    },
}

impl DeleteFacesError {
    /// Evidence behind this refusal.
    #[must_use]
    pub const fn refusal_kind(&self) -> RefusalKind {
        match self {
            Self::InvalidSelection { .. } => RefusalKind::InvalidInput,
            Self::AmbiguousClosure { .. }
            | Self::CheckFailed { .. }
            | Self::WitnessDisagrees { .. } => RefusalKind::Unproven,
            Self::UnsupportedNeighbour { .. } => RefusalKind::Unsupported,
            Self::BlendConsumedFace { .. } => RefusalKind::Limit,
        }
    }

    /// Stable code used across the WASM boundary.
    #[must_use]
    pub const fn code(&self) -> &'static str {
        match self {
            Self::InvalidSelection { .. } => "delete_faces:invalid_selection",
            Self::AmbiguousClosure { .. } => "delete_faces:ambiguous_closure",
            Self::UnsupportedNeighbour { .. } => "delete_faces:unsupported_neighbour",
            Self::BlendConsumedFace { .. } => "delete_faces:blend_consumed_face",
            Self::CheckFailed { .. } => "delete_faces:check_failed",
            Self::WitnessDisagrees { .. } => "delete_faces:witness_disagrees",
        }
    }
}

/// A named parameter of a feature read by
/// [`feature_at`](crate::feature_model::feature_at).
///
/// Single-stage axial features (a plain hole, a boss) and prismatic features
/// use the plain names; stepped holes name each stage, counted from the
/// entry.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Parameter {
    /// A fillet's rolling-ball radius, or a plain hole's or boss's radius.
    Radius,
    /// An equal-distance chamfer's setback.
    Distance,
    /// A blind hole's, pocket's or slot's depth below its entry.
    Depth,
    /// A boss's or pad's height above its base.
    Height,
    /// A rectangular profile's shorter side, or a slot's width.
    Width,
    /// A rectangular profile's longer side.
    Length,
    /// The radius of stage `n` of a stepped hole, counted from the entry (a
    /// cone stage's radius at its entry end).
    StageRadius(usize),
    /// How deep stage `n` of a stepped hole reaches below the entry.
    StageDepth(usize),
}

impl Parameter {
    /// Stable lowercase name (`stage_radius`, `stage_depth` without the
    /// stage number).
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Radius => "radius",
            Self::Distance => "distance",
            Self::Depth => "depth",
            Self::Height => "height",
            Self::Width => "width",
            Self::Length => "length",
            Self::StageRadius(_) => "stage_radius",
            Self::StageDepth(_) => "stage_depth",
        }
    }
}

impl std::fmt::Display for Parameter {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::StageRadius(n) | Self::StageDepth(n) => write!(f, "{}({n})", self.as_str()),
            _ => f.write_str(self.as_str()),
        }
    }
}

/// Why a feature parameter, or the feature's deletion, has no edit route.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum NotEditableReason {
    /// A cone stage (a countersink): rebuilding a stage's cone is not
    /// implemented (research design §5.3).
    ConeStage {
        /// The stage, counted from the entry.
        stage: usize,
    },
    /// The stage's wall is carried by several faces; a radial resize moves
    /// one cylindrical face.
    SplitStage {
        /// The stage, counted from the entry.
        stage: usize,
        /// How many faces carry it.
        faces: usize,
    },
    /// The face bounds a cavity (an inner shell), which a face-set delete
    /// does not take.
    CavityFace,
    /// The profile is not a rectangle, so it has no length or width to move.
    NotRectangular,
}

impl std::fmt::Display for NotEditableReason {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::ConeStage { stage } => {
                write!(f, "stage {stage} is a cone, which no edit rebuilds yet")
            }
            Self::SplitStage { stage, faces } => write!(
                f,
                "stage {stage} is carried by {faces} faces; a radial resize moves one"
            ),
            Self::CavityFace => f.write_str("the face bounds a cavity, which no delete takes"),
            Self::NotRectangular => f.write_str("the profile is not a rectangle"),
        }
    }
}

/// Stable, machine-readable refusal from
/// [`feature_at`](crate::feature_model::feature_at) and
/// [`edit_feature`](crate::feature_model::edit_feature).
///
/// Refusals of the edit routes the dispatcher calls (`delete_faces`,
/// `resize_blend`, `resize_cylindrical_face`, `move_faces`, the exact
/// boolean) keep their own typed errors.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
#[non_exhaustive]
pub enum FeatureEditError {
    /// The face is not a face of the solid.
    #[error("face {face} is not a face of solid {solid}")]
    ForeignFace {
        /// Arena index of the face.
        face: usize,
        /// Arena index of the solid.
        solid: usize,
    },
    /// The feature read now is not the one the edit was written against: a
    /// stale certificate (research design §5).
    #[error("stale feature: expected {expected}, found {found}")]
    Stale {
        /// What the edit expected.
        expected: String,
        /// What the face reads as now.
        found: String,
    },
    /// The feature has no such parameter.
    #[error("a {kind} has no parameter {parameter}")]
    UnknownParameter {
        /// The feature's kind.
        kind: &'static str,
        /// The parameter asked for.
        parameter: Parameter,
    },
    /// The parameter exists but has no edit route.
    #[error("{parameter} of the {kind} is not editable: {reason}")]
    NotEditable {
        /// The feature's kind.
        kind: &'static str,
        /// The parameter asked for.
        parameter: Parameter,
        /// Why.
        reason: NotEditableReason,
    },
    /// The feature cannot be deleted.
    #[error("the {kind} cannot be deleted: {reason}")]
    NotDeletable {
        /// The feature's kind.
        kind: &'static str,
        /// Why.
        reason: NotEditableReason,
    },
    /// The edit does not apply to this kind of feature (a move of a blend or
    /// of an unnamed face set).
    #[error("{edit} is not supported on a {kind}: {reason}")]
    UnsupportedEdit {
        /// The feature's kind.
        kind: &'static str,
        /// The edit.
        edit: &'static str,
        /// Why.
        reason: String,
    },
    /// A requested value is malformed (not finite, out of range, or a zero
    /// translation).
    #[error("invalid {what}: {reason}")]
    InvalidValue {
        /// What was invalid.
        what: &'static str,
        /// Why.
        reason: String,
    },
    /// A moved, copied or patterned instance does not land as a whole
    /// feature: it collides with other material or features, runs off the
    /// part, or overlaps another instance (the volume or the material probes
    /// disagree with the feature's closed form).
    #[error("instance {instance} of the {kind} does not land whole: {reason}")]
    Collision {
        /// The feature's kind.
        kind: &'static str,
        /// The instance (0 for a move, the translation's index otherwise).
        instance: usize,
        /// What disagreed.
        reason: String,
    },
    /// The result failed strict validation or does not have a closed
    /// manifold mesh.
    #[error("the {edit} result failed its checks: {reason}")]
    CheckFailed {
        /// The edit.
        edit: &'static str,
        /// The first failed check.
        reason: String,
    },
}

impl FeatureEditError {
    /// Evidence behind this refusal.
    #[must_use]
    pub const fn refusal_kind(&self) -> RefusalKind {
        match self {
            Self::ForeignFace { .. }
            | Self::Stale { .. }
            | Self::UnknownParameter { .. }
            | Self::InvalidValue { .. } => RefusalKind::InvalidInput,
            Self::NotEditable { .. } | Self::NotDeletable { .. } | Self::UnsupportedEdit { .. } => {
                RefusalKind::Unsupported
            }
            Self::Collision { .. } => RefusalKind::Limit,
            Self::CheckFailed { .. } => RefusalKind::Unproven,
        }
    }

    /// Stable code used across the WASM boundary.
    #[must_use]
    pub const fn code(&self) -> &'static str {
        match self {
            Self::ForeignFace { .. } => "feature:foreign_face",
            Self::Stale { .. } => "feature:stale",
            Self::UnknownParameter { .. } => "feature:unknown_parameter",
            Self::NotEditable { .. } => "feature:not_editable",
            Self::NotDeletable { .. } => "feature:not_deletable",
            Self::UnsupportedEdit { .. } => "feature:unsupported_edit",
            Self::InvalidValue { .. } => "feature:invalid_value",
            Self::Collision { .. } => "feature:collision",
            Self::CheckFailed { .. } => "feature:check_failed",
        }
    }
}
