// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Error types for the offset engine.

use remus_topology::edge::EdgeId;
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;

/// Evidence behind a refused direct edit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RefusalKind {
    /// The requested geometry hits a proven geometric limit.
    Limit,
    /// The available construction or certificate did not establish a valid result.
    Unproven,
    /// No construction or certificate is implemented for this configuration.
    Unsupported,
    /// The arguments or source do not define a valid request.
    InvalidInput,
}

impl RefusalKind {
    /// Stable diagnostic name.
    #[must_use]
    pub const fn code(self) -> &'static str {
        match self {
            Self::Limit => "limit",
            Self::Unproven => "unproven",
            Self::Unsupported => "unsupported",
            Self::InvalidInput => "invalid_input",
        }
    }
}

/// Errors from solid offset operations.
#[derive(Debug, thiserror::Error)]
pub enum OffsetError {
    /// A topology operation failed.
    #[error("topology error: {0}")]
    Topology(#[from] remus_topology::TopologyError),

    /// A math operation failed.
    #[error("math error: {0}")]
    Math(#[from] remus_math::MathError),

    /// The input parameters are invalid.
    #[error("invalid input: {reason}")]
    InvalidInput {
        /// Description of why the input is invalid.
        reason: String,
    },

    /// A requested move references a face outside the edited solid.
    #[error("face {face:?} is not part of solid {solid:?}")]
    FaceNotInSolid {
        /// Face requested by the caller.
        face: FaceId,
        /// Solid being edited.
        solid: SolidId,
    },

    /// A selected face has no exact move-face construction in this phase.
    #[error("move-face does not support face {face:?} ({surface_type}): {reason}")]
    UnsupportedMoveFace {
        /// Face that cannot be moved or re-intersected: the selected face, or
        /// for [`UnsupportedMoveCause::UnsupportedNeighbor`] the neighbour
        /// across the selection boundary.
        face: FaceId,
        /// Surface type reported by `face`.
        surface_type: &'static str,
        /// Typed cause of the refusal, for callers that branch on it.
        cause: UnsupportedMoveCause,
        /// Exact reason the configuration was refused (human-readable).
        reason: String,
    },

    /// Selected planar faces do not form one rigid coplanar group.
    #[error(
        "move-face group mismatch between reference face {reference:?} and face {face:?}: {reason}"
    )]
    MoveGroupMismatch {
        /// First selected face, used as the group reference.
        reference: FaceId,
        /// Selected face that does not match the group.
        face: FaceId,
        /// Exact coplanarity or orientation mismatch.
        reason: String,
    },

    /// The operation cannot preserve the source adjacency.
    #[error("operation would change topology at face {face:?}, edge {edge:?}: {reason}")]
    TopologyChange {
        /// Evidence available at the refusal site.
        kind: RefusalKind,
        /// Source face nearest the detected change, when applicable.
        face: Option<FaceId>,
        /// Source edge nearest the detected change, when applicable.
        edge: Option<EdgeId>,
        /// Exact invariant that did not survive the move.
        reason: String,
    },

    /// Edge analysis could not determine convexity.
    #[error("analysis failed for edge {edge:?}: {reason}")]
    AnalysisFailed {
        /// The edge that could not be classified.
        edge: EdgeId,
        /// Description of the failure.
        reason: String,
    },

    /// Intersection of two offset faces failed.
    #[error("intersection failed between faces {face_a:?} and {face_b:?}: {reason}")]
    IntersectionFailed {
        /// First face in the intersection pair.
        face_a: FaceId,
        /// Second face in the intersection pair.
        face_b: FaceId,
        /// Description of the failure.
        reason: String,
    },

    /// A self-intersection was detected in the offset shell.
    #[error("self-intersection: {reason}")]
    SelfIntersection {
        /// Description of the self-intersection.
        reason: String,
    },

    /// The offset would carry two shells of the solid through each other, or
    /// a cavity through itself, and no qualified removal exists for it.
    #[error("shell interference: {0}")]
    ShellInterference(crate::interference::ShellInterference),

    /// Final shell assembly failed.
    #[error("assembly failed: {reason}")]
    AssemblyFailed {
        /// Description of the assembly failure.
        reason: String,
    },

    /// The source has a curved edge between two distinct vertices (an arc, a
    /// trimmed conic or spline section) joining faces on two different
    /// carriers. The intersection-joint builder keeps each such offset
    /// section whole and trims only straight sections and closed rims, so it
    /// has no construction for that boundary. Refused before any topology is
    /// built; the distance may well be legal.
    #[error(
        "offset has no construction for trimmed {curve} edge {edge:?}: the intersection-joint \
         builder rebuilds straight edges and whole closed rims only"
    )]
    UnsupportedTrimmedCurvedEdge {
        /// The first such edge of the source, in solid order.
        edge: EdgeId,
        /// Its curve kind (`EdgeCurve::type_tag`).
        curve: &'static str,
    },

    /// The offset distance leaves no solid thickness within tolerance.
    #[error("offset distance collapses the solid")]
    CollapsedSolid,
}

impl OffsetError {
    /// Evidence behind this refusal.
    #[must_use]
    pub const fn refusal_kind(&self) -> RefusalKind {
        match self {
            Self::TopologyChange { kind, .. } => *kind,
            Self::UnsupportedMoveFace { cause, .. } => cause.refusal_kind(),
            Self::MoveGroupMismatch { .. } | Self::UnsupportedTrimmedCurvedEdge { .. } => {
                RefusalKind::Unsupported
            }
            Self::InvalidInput { .. } | Self::FaceNotInSolid { .. } => RefusalKind::InvalidInput,
            Self::CollapsedSolid | Self::SelfIntersection { .. } => RefusalKind::Limit,
            Self::ShellInterference(interference) => interference.kind.refusal_kind(),
            Self::Topology(_)
            | Self::Math(_)
            | Self::AnalysisFailed { .. }
            | Self::IntersectionFailed { .. }
            | Self::AssemblyFailed { .. } => RefusalKind::Unproven,
        }
    }

    /// Whether this is a limit proved only for the reading in which every
    /// face the edit does not select keeps its carrier: a straight edge the
    /// move turns around, or a side plane a resized partial wall no longer
    /// cuts.
    ///
    /// When that face is a blend (a seam chamfer, a chamfer's end cap), a
    /// part with the blend re-solved may keep its topology, so the caller
    /// that can tell blends apart may report the refusal as unproven. Other
    /// limits (a block corner carried across a wall, a collapse) stand
    /// whatever the blends do.
    #[must_use]
    pub fn limit_assumes_fixed_supports(&self) -> bool {
        matches!(
            self,
            Self::TopologyChange { kind: RefusalKind::Limit, reason, .. }
                if reason.starts_with(INVERTED_EDGE_REASON)
                    || reason == SIDE_PLANE_LOST_REASON
        )
    }

    /// Whether this is a limit for a block corner that would cross a
    /// cylinder wall (`move_faces::wall_corners`): the crossing of two planes
    /// that border the wall, or a face that does, read as continuing into it.
    ///
    /// The corner is proved for the reading in which both planes keep their
    /// carriers. When one of them is a blend (a seam chamfer), a part with
    /// the blend re-solved may have no such corner, so the caller that can
    /// tell blends apart may report the refusal as unproven.
    #[must_use]
    pub fn is_wall_corner_limit(&self) -> bool {
        matches!(
            self,
            Self::TopologyChange { kind: RefusalKind::Limit, reason, .. }
                if reason.starts_with(WALL_CORNER_REASON)
        )
    }
}

/// Start of the reason of a move that turns a straight source edge around.
pub(crate) const INVERTED_EDGE_REASON: &str = "move inverts source edge";
/// Start of the reason of every block-corner crossing in `wall_corners`.
pub(crate) const WALL_CORNER_REASON: &str = "a block corner";
/// Reason of a resize whose partial wall leaves a side plane.
pub(crate) const SIDE_PLANE_LOST_REASON: &str =
    "resized partial wall no longer cuts its side plane";

/// Typed cause of an [`OffsetError::UnsupportedMoveFace`] refusal.
///
/// [`code`](Self::code) is the stable machine-readable name of each cause.
/// Codes are explicit literals, never derived from `Display` text or variant
/// names; existing codes are never reassigned.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UnsupportedMoveCause {
    /// No finer typed cause is recorded for this refusal yet; the
    /// human-readable `reason` describes it.
    Unclassified,
    /// The replacement vertex projector supports only planes and cylinders.
    VertexProjectionSurface,
    /// A moved vertex is constrained by a surface this solver cannot project onto.
    VertexSupportSurface,
    /// This move route requires planar selected faces.
    NonPlanarSelection,
    /// The replacement plane is outside the admitted range of orientations.
    ReplacementPlaneOrientation,
    /// The cylinder replacement changes axis direction.
    ReplacementCylinderAxisDirection,
    /// The replacement cylinder is not coaxial with the source.
    ReplacementCylinderAxisOffset,
    /// The source and replacement surface types have no qualified re-limitation.
    ReplacementSurfacePair,
    /// The selected carrier no longer matches the cylindrical move plan.
    CylindricalMoveClassificationChanged,
    /// The radial move route admits bore walls, and outward walls only as a
    /// full turn between two circles square to the axis.
    RadialMoveOutwardWall,
    /// A moved bore wall has inner trim wires.
    BoreInnerTrim,
    /// A bore support plane is not perpendicular to the bore axis.
    BoreSupportAlignment,
    /// A bore rim does not have the required circular carrier.
    BoreRimCurve,
    /// The bore does not have two qualified circular rims.
    BoreRimCount,
    /// The partial-wall certificate was given a noncylindrical source.
    WallSourceSurface,
    /// A cylinder side is not an axial line.
    WallSideCurve,
    /// A partial wall rim is not a coaxial circle on the wall.
    PartialWallRimAlignment,
    /// The cylinder wall certificate supports only line and circle boundaries.
    WallBoundaryCurve,
    /// A cylinder boundary edge has no adjacency record.
    WallEdgeAdjacency,
    /// The wall has no measurable axial extent.
    WallAxialSpan,
    /// A wall has no supports or lacks the distinct supports its route requires.
    WallSupportCount,
    /// The wall certificate requires planar supports.
    WallSupportSurface,
    /// The wall supports do not have the required orientation to its axis.
    WallSupportAlignment,
    /// A side plane does not cut the source wall clear of the tangency margin.
    PartialWallSideTangency,
    /// The quarter-wall wire does not have the required side and rim layout.
    QuarterWallBoundaryLayout,
    /// A quarter-wall rim lacks authoritative trim parameters.
    QuarterWallRimTrim,
    /// A rim is not a coaxial quarter circle or is missing.
    QuarterWallRimShape,
    /// The two quarter-wall rims bound different sectors.
    QuarterWallRimSector,
    /// The supports are not those of one quarter-sector prism.
    QuarterWallSupportLayout,
    /// The quarter-wall sweep certificate only covers planar obstacles.
    QuarterWallObstacleSurface,
    /// The obstacle has no boundary or uses curved edges outside the quarter-wall certificate.
    QuarterWallObstacleBoundary,
    /// An obstacle has non-finite coordinates in the clearance chart.
    QuarterWallObstacleCoordinates,
    /// A partial (not full-turn) cylindrical wall facing into the material,
    /// such as a blind bore segment: partial-wall resize supports outward
    /// quarter walls with radial planar sides only.
    PartialReversedWall,
    /// The selected face borders a face whose surface type has no exact
    /// move-face re-intersection; the error's `face` and `surface_type` name
    /// that neighbour.
    UnsupportedNeighbor {
        /// Selected face whose move boundary meets the neighbour.
        selected: FaceId,
        /// Surface type of the selected face.
        selected_surface_type: &'static str,
        /// Shared boundary edge between the selected face and the neighbour.
        edge: EdgeId,
    },
}

impl UnsupportedMoveCause {
    /// Refusal class for this cause, independent of its historical wire category.
    #[must_use]
    pub const fn refusal_kind(self) -> RefusalKind {
        match self {
            Self::CylindricalMoveClassificationChanged
            | Self::PartialWallSideTangency
            | Self::QuarterWallRimTrim
            | Self::QuarterWallRimSector => RefusalKind::Unproven,
            Self::WallEdgeAdjacency
            | Self::WallAxialSpan
            | Self::QuarterWallObstacleCoordinates => RefusalKind::InvalidInput,
            Self::Unclassified
            | Self::PartialReversedWall
            | Self::UnsupportedNeighbor { .. }
            | Self::VertexProjectionSurface
            | Self::VertexSupportSurface
            | Self::NonPlanarSelection
            | Self::ReplacementPlaneOrientation
            | Self::ReplacementCylinderAxisDirection
            | Self::ReplacementCylinderAxisOffset
            | Self::ReplacementSurfacePair
            | Self::RadialMoveOutwardWall
            | Self::BoreInnerTrim
            | Self::BoreSupportAlignment
            | Self::BoreRimCurve
            | Self::BoreRimCount
            | Self::WallSourceSurface
            | Self::WallSideCurve
            | Self::PartialWallRimAlignment
            | Self::WallBoundaryCurve
            | Self::WallSupportCount
            | Self::WallSupportSurface
            | Self::WallSupportAlignment
            | Self::QuarterWallBoundaryLayout
            | Self::QuarterWallRimShape
            | Self::QuarterWallSupportLayout
            | Self::QuarterWallObstacleSurface
            | Self::QuarterWallObstacleBoundary => RefusalKind::Unsupported,
        }
    }

    /// Stable lowercase snake-case code of this cause.
    #[must_use]
    pub const fn code(&self) -> &'static str {
        match self {
            Self::Unclassified => "unclassified",
            Self::VertexProjectionSurface => "vertex_projection_surface",
            Self::VertexSupportSurface => "vertex_support_surface",
            Self::NonPlanarSelection => "non_planar_selection",
            Self::ReplacementPlaneOrientation => "replacement_plane_orientation",
            Self::ReplacementCylinderAxisDirection => "replacement_cylinder_axis_direction",
            Self::ReplacementCylinderAxisOffset => "replacement_cylinder_axis_offset",
            Self::ReplacementSurfacePair => "replacement_surface_pair",
            Self::CylindricalMoveClassificationChanged => "cylindrical_move_classification_changed",
            Self::RadialMoveOutwardWall => "radial_move_outward_wall",
            Self::BoreInnerTrim => "bore_inner_trim",
            Self::BoreSupportAlignment => "bore_support_alignment",
            Self::BoreRimCurve => "bore_rim_curve",
            Self::BoreRimCount => "bore_rim_count",
            Self::WallSourceSurface => "wall_source_surface",
            Self::WallSideCurve => "wall_side_curve",
            Self::PartialWallRimAlignment => "partial_wall_rim_alignment",
            Self::WallBoundaryCurve => "wall_boundary_curve",
            Self::WallEdgeAdjacency => "wall_edge_adjacency",
            Self::WallAxialSpan => "wall_axial_span",
            Self::WallSupportCount => "wall_support_count",
            Self::WallSupportSurface => "wall_support_surface",
            Self::WallSupportAlignment => "wall_support_alignment",
            Self::PartialWallSideTangency => "partial_wall_side_tangency",
            Self::QuarterWallBoundaryLayout => "quarter_wall_boundary_layout",
            Self::QuarterWallRimTrim => "quarter_wall_rim_trim",
            Self::QuarterWallRimShape => "quarter_wall_rim_shape",
            Self::QuarterWallRimSector => "quarter_wall_rim_sector",
            Self::QuarterWallSupportLayout => "quarter_wall_support_layout",
            Self::QuarterWallObstacleSurface => "quarter_wall_obstacle_surface",
            Self::QuarterWallObstacleBoundary => "quarter_wall_obstacle_boundary",
            Self::QuarterWallObstacleCoordinates => "quarter_wall_obstacle_coordinates",
            Self::PartialReversedWall => "partial_reversed_wall",
            Self::UnsupportedNeighbor { .. } => "unsupported_neighbor",
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    #[test]
    fn unsupported_move_cause_codes_are_pinned() {
        // Stable-code pins: changing any of these strings is a breaking
        // change to the WASM `details.reason` contract.
        assert_eq!(UnsupportedMoveCause::Unclassified.code(), "unclassified");
        assert_eq!(
            UnsupportedMoveCause::PartialReversedWall.code(),
            "partial_reversed_wall"
        );
        for (cause, code) in [
            (
                UnsupportedMoveCause::VertexProjectionSurface,
                "vertex_projection_surface",
            ),
            (
                UnsupportedMoveCause::VertexSupportSurface,
                "vertex_support_surface",
            ),
            (
                UnsupportedMoveCause::NonPlanarSelection,
                "non_planar_selection",
            ),
            (
                UnsupportedMoveCause::ReplacementPlaneOrientation,
                "replacement_plane_orientation",
            ),
            (
                UnsupportedMoveCause::ReplacementCylinderAxisDirection,
                "replacement_cylinder_axis_direction",
            ),
            (
                UnsupportedMoveCause::ReplacementCylinderAxisOffset,
                "replacement_cylinder_axis_offset",
            ),
            (
                UnsupportedMoveCause::ReplacementSurfacePair,
                "replacement_surface_pair",
            ),
            (
                UnsupportedMoveCause::CylindricalMoveClassificationChanged,
                "cylindrical_move_classification_changed",
            ),
            (
                UnsupportedMoveCause::RadialMoveOutwardWall,
                "radial_move_outward_wall",
            ),
            (UnsupportedMoveCause::BoreInnerTrim, "bore_inner_trim"),
            (
                UnsupportedMoveCause::BoreSupportAlignment,
                "bore_support_alignment",
            ),
            (UnsupportedMoveCause::BoreRimCurve, "bore_rim_curve"),
            (UnsupportedMoveCause::BoreRimCount, "bore_rim_count"),
            (
                UnsupportedMoveCause::WallSourceSurface,
                "wall_source_surface",
            ),
            (UnsupportedMoveCause::WallSideCurve, "wall_side_curve"),
            (
                UnsupportedMoveCause::PartialWallRimAlignment,
                "partial_wall_rim_alignment",
            ),
            (
                UnsupportedMoveCause::WallBoundaryCurve,
                "wall_boundary_curve",
            ),
            (
                UnsupportedMoveCause::WallEdgeAdjacency,
                "wall_edge_adjacency",
            ),
            (UnsupportedMoveCause::WallAxialSpan, "wall_axial_span"),
            (UnsupportedMoveCause::WallSupportCount, "wall_support_count"),
            (
                UnsupportedMoveCause::WallSupportSurface,
                "wall_support_surface",
            ),
            (
                UnsupportedMoveCause::WallSupportAlignment,
                "wall_support_alignment",
            ),
            (
                UnsupportedMoveCause::PartialWallSideTangency,
                "partial_wall_side_tangency",
            ),
            (
                UnsupportedMoveCause::QuarterWallBoundaryLayout,
                "quarter_wall_boundary_layout",
            ),
            (
                UnsupportedMoveCause::QuarterWallRimTrim,
                "quarter_wall_rim_trim",
            ),
            (
                UnsupportedMoveCause::QuarterWallRimShape,
                "quarter_wall_rim_shape",
            ),
            (
                UnsupportedMoveCause::QuarterWallRimSector,
                "quarter_wall_rim_sector",
            ),
            (
                UnsupportedMoveCause::QuarterWallSupportLayout,
                "quarter_wall_support_layout",
            ),
            (
                UnsupportedMoveCause::QuarterWallObstacleSurface,
                "quarter_wall_obstacle_surface",
            ),
            (
                UnsupportedMoveCause::QuarterWallObstacleBoundary,
                "quarter_wall_obstacle_boundary",
            ),
            (
                UnsupportedMoveCause::QuarterWallObstacleCoordinates,
                "quarter_wall_obstacle_coordinates",
            ),
        ] {
            assert_eq!(cause.code(), code);
        }
        let mut topo = remus_topology::Topology::new();
        let solid = remus_operations::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        let face = remus_topology::explorer::solid_faces(&topo, solid).unwrap()[0];
        let edge = topo.edge_id_from_index(0).unwrap();
        let cause = UnsupportedMoveCause::UnsupportedNeighbor {
            selected: face,
            selected_surface_type: "cylinder",
            edge,
        };
        assert_eq!(cause.code(), "unsupported_neighbor");
    }
}
