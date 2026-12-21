//! The unified feature model of a solid with no history (imported feature
//! editing, layers 4 and 5 of `docs/roadmap/imported-feature-editing.md`).
//!
//! [`feature_at`] reads the feature a face belongs to, read-only:
//!
//! - [`Feature::Blend`]: a constant-radius fillet or an equal-distance
//!   chamfer of a recognized blend group ([`crate::blend_cluster`]), or, in
//!   native builds, a NURBS rolling-ball band [`crate::blend_face`] bounds
//!   within the exactness policy's tiers (an imported pipe tee's run-out
//!   bands).
//! - [`Feature::Axial`]: a through or blind hole, a counterbore, a
//!   countersink or a round boss, read from exact coaxial cylinders, cones
//!   and planes square to their axis, with its material side decided by a
//!   point classified on the axis and checked against the wall's
//!   orientation.
//! - [`Feature::Prismatic`]: a pocket, a through slot or a pad, read from a
//!   planar floor or cap and the walls square to it, each edge's convexity
//!   decided by a classified point beside it, the material side by a point
//!   in the feature's volume.
//! - [`Feature::Faces`]: anything else (a spherical dimple, a freeform
//!   face). It names the face and whether a face-set delete takes it, and
//!   why every recognizer declined.
//!
//! Each reading lists its parameters, which of them an edit reaches (with
//! the reason for those it does not), whether the feature can be deleted,
//! and its quality: exact, or approximate within a stated bound.
//!
//! [`edit_feature`] is the one transactional entry point for edits. It
//! follows the certificate model (research design §5): the feature is read
//! again, live, immediately before anything changes, and an edit written
//! against another reading refuses. It dispatches a delete to
//! [`crate::delete_faces::delete_faces`], a blend radius or chamfer distance
//! to [`crate::resize_blend::resize_blend_with_quality`], an axial radius to
//! [`crate::push_pull::resize_cylindrical_face`], a depth, height or width to
//! [`crate::push_pull::move_faces`], and moves, copies and patterns of axial
//! and prismatic features to the exact boolean with the feature's own volume:
//! a move deletes the feature and applies the moved volume, a copy or pattern
//! keeps the original and applies each instance. Every refusal leaves the
//! arena as it was.
//!
//! The heuristic [`crate::feature_recognition`] list stays as a UI hint;
//! this model is the edit input.
//!
//! Tier: core (reads and edits live handles). The bounded blend read is
//! native only, as in [`crate::resize_blend`]: in the browser kernel such a
//! face reads as [`Feature::Faces`].

mod axial;
mod blend;
mod edit;
mod prismatic;
#[cfg(test)]
mod tests;

use remus_math::compact_sort::CollectBTreeSet;
use std::collections::BTreeSet;

use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;

use crate::OperationsError;
use crate::blend_cluster::Convexity;
use crate::blend_face::BlendFaceTier;
use crate::classify::PointClassification;
pub use crate::error_payloads::{FeatureEditError, NotEditableReason, Parameter};
pub use edit::{
    FeatureEdit, FeatureEditResult, FeatureEditRoute, FeatureEditSpec, FeatureExpectation,
    edit_feature,
};

/// The kind of feature a face belongs to.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum FeatureKind {
    /// A constant-radius rolling-ball blend.
    Fillet,
    /// An equal-distance chamfer.
    Chamfer,
    /// A cylindrical hole open at both ends.
    ThroughHole,
    /// A cylindrical hole closed by a flat floor.
    BlindHole,
    /// A hole with a wider cylindrical stage at its entry.
    Counterbore,
    /// A hole with a cone stage at its entry.
    Countersink,
    /// A cylindrical boss standing on a flat face, closed by a flat cap.
    Boss,
    /// A pocket: a flat floor walled all round.
    Pocket,
    /// A slot with a flat floor and two parallel walls, open at both ends.
    ThroughSlot,
    /// A pad: a flat cap standing on a flat face, walled all round.
    Pad,
    /// A face that belongs to no named feature.
    Faces,
}

impl FeatureKind {
    /// Stable lowercase name.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Fillet => "fillet",
            Self::Chamfer => "chamfer",
            Self::ThroughHole => "through_hole",
            Self::BlindHole => "blind_hole",
            Self::Counterbore => "counterbore",
            Self::Countersink => "countersink",
            Self::Boss => "boss",
            Self::Pocket => "pocket",
            Self::ThroughSlot => "through_slot",
            Self::Pad => "pad",
            Self::Faces => "faces",
        }
    }
}

/// Whether a feature adds material to the part or removes it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MaterialSense {
    /// The feature stands out of the part (a boss, a pad).
    Add,
    /// The feature is cut into the part (a hole, a pocket, a slot).
    Remove,
}

/// How exactly a feature was read (the exactness policy).
#[derive(Debug, Clone, PartialEq)]
pub enum FeatureQuality {
    /// Read from exact carriers.
    Exact,
    /// Read within a bound: a NURBS fit or a sampled carrier.
    Approximate {
        /// The largest bound (model units) on a face's distance from the
        /// form it was read as.
        max_deviation: f64,
        /// The tier the loosest face falls in.
        tier: BlendFaceTier,
        /// The faces read within the bound.
        sources: Vec<FaceId>,
    },
}

/// Whether an edit reaches a parameter (or the feature's deletion).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Editability {
    /// An edit route exists; the route's own certificate still decides.
    Editable,
    /// No edit route, and why.
    NotEditable(NotEditableReason),
}

impl Editability {
    /// Whether an edit route exists.
    #[must_use]
    pub const fn is_editable(&self) -> bool {
        matches!(self, Self::Editable)
    }
}

/// One measured parameter of a feature.
#[derive(Debug, Clone, PartialEq)]
pub struct FeatureParameter {
    /// Its name.
    pub name: Parameter,
    /// Its measured value (model units).
    pub value: f64,
    /// Whether an edit reaches it.
    pub editable: Editability,
}

/// A fillet or chamfer.
#[derive(Debug, Clone, PartialEq)]
pub struct BlendFeature {
    /// An equal-distance chamfer rather than a rolling-ball fillet.
    pub chamfer: bool,
    /// The rolling-ball radius, or the chamfer distance.
    pub radius: f64,
    /// The faces the blend rolls on (or the chamfer cuts), which are not
    /// blends themselves, in arena-index order.
    pub supports: Vec<FaceId>,
    /// Which side of its supports the blend rounds.
    pub convexity: Convexity,
    /// Read within a bound by [`crate::blend_face`], not by an exact or
    /// measured group read.
    pub bounded: bool,
}

/// The surface of one stage of an axial feature.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum StageForm {
    /// A circular cylinder.
    Cylinder {
        /// Its radius.
        radius: f64,
    },
    /// A circular cone between two radii.
    Cone {
        /// Radius at the stage's end nearer the entry.
        entry_radius: f64,
        /// Radius at its other end.
        exit_radius: f64,
    },
}

impl StageForm {
    /// The radius at the stage's end nearer the entry.
    #[must_use]
    pub const fn entry_radius(self) -> f64 {
        match self {
            Self::Cylinder { radius } => radius,
            Self::Cone { entry_radius, .. } => entry_radius,
        }
    }

    /// The radius at the stage's end farther from the entry.
    #[must_use]
    pub const fn exit_radius(self) -> f64 {
        match self {
            Self::Cylinder { radius } => radius,
            Self::Cone { exit_radius, .. } => exit_radius,
        }
    }
}

/// One stage of an axial feature.
#[derive(Debug, Clone, PartialEq)]
pub struct AxialStage {
    /// Its surface.
    pub form: StageForm,
    /// The depths (along [`AxialFeature::direction`] from
    /// [`AxialFeature::origin`]) where the stage starts and ends.
    pub depths: [f64; 2],
    /// The faces carrying its wall.
    pub faces: Vec<FaceId>,
}

/// A hole, counterbore, countersink or round boss.
#[derive(Debug, Clone, PartialEq)]
pub struct AxialFeature {
    /// The point on the axis where the feature opens (a hole's entry, a
    /// boss's base).
    pub origin: Point3,
    /// Unit axis direction: into the material for a hole (the drill's
    /// direction), out of the base for a boss. A through hole of one stage
    /// opens at the end farther along the axis's positive orientation
    /// (largest first nonzero coordinate).
    pub direction: Vec3,
    /// Whether the feature adds or removes material.
    pub sense: MaterialSense,
    /// A hole open at both ends.
    pub through: bool,
    /// The stages, from the entry (or base) on.
    pub stages: Vec<AxialStage>,
    /// A blind hole's floor or a boss's cap.
    pub end_face: Option<FaceId>,
    /// The flat steps between consecutive stages, in order.
    pub steps: Vec<FaceId>,
}

/// The planar outline of a prismatic feature.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Profile {
    /// A rectangle.
    Rectangle {
        /// Its longer side.
        length: f64,
        /// Its shorter side.
        width: f64,
        /// Unit direction of the longer side.
        length_direction: Vec3,
        /// Unit direction of the shorter side.
        width_direction: Vec3,
    },
    /// Any other straight-edged polygon.
    Polygon {
        /// Its corner count.
        corners: usize,
    },
}

/// A pocket, through slot or pad.
#[derive(Debug, Clone, PartialEq)]
pub struct PrismaticFeature {
    /// Unit extrusion direction: into the material for a pocket or slot
    /// (from the opening to the floor), out of the base for a pad.
    pub direction: Vec3,
    /// Whether the feature adds or removes material.
    pub sense: MaterialSense,
    /// The floor (pocket, slot) or cap (pad).
    pub base: FaceId,
    /// The walls square to it.
    pub walls: Vec<FaceId>,
    /// Depth (pocket, slot) or height (pad).
    pub extent: f64,
    /// The base's outline.
    pub profile: Profile,
    /// The base's outline corners in its outer wire's order.
    pub outline: Vec<Point3>,
    /// Sides of the outline (side `i` runs from corner `i` to corner
    /// `i + 1`) that open onto the part's faces rather than walls: a through
    /// slot's ends.
    pub open_sides: Vec<usize>,
}

/// Which recognizer declined a face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Recognizer {
    /// Blend groups and bounded blend faces.
    Blend,
    /// Holes, counterbores, countersinks and bosses.
    Axial,
    /// Pockets, slots and pads.
    Prismatic,
}

/// One recognizer's reason for declining a face.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Declined {
    /// The recognizer.
    pub recognizer: Recognizer,
    /// Why it declined.
    pub reason: String,
}

/// A face that belongs to no named feature.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FaceSetFeature {
    /// Every recognizer's reason for declining it.
    pub declined: Vec<Declined>,
}

/// The feature a face belongs to.
#[derive(Debug, Clone, PartialEq)]
pub enum Feature {
    /// A fillet or chamfer.
    Blend(BlendFeature),
    /// A hole, counterbore, countersink or round boss.
    Axial(AxialFeature),
    /// A pocket, through slot or pad.
    Prismatic(PrismaticFeature),
    /// Anything else.
    Faces(FaceSetFeature),
}

/// What [`feature_at`] reads.
#[derive(Debug, Clone, PartialEq)]
pub struct FeatureReading {
    /// The face the feature was read from.
    pub seed: FaceId,
    /// Its kind.
    pub kind: FeatureKind,
    /// The feature itself.
    pub feature: Feature,
    /// Every face of the feature, in arena-index order.
    pub faces: Vec<FaceId>,
    /// Its parameters.
    pub parameters: Vec<FeatureParameter>,
    /// Whether a face-set delete takes it.
    pub deletable: Editability,
    /// How exactly it was read.
    pub quality: FeatureQuality,
    /// The closed-form volume the feature adds or removes (axial and
    /// prismatic features).
    pub volume: Option<f64>,
    /// A point inside the feature's volume (axial and prismatic features):
    /// outside the part for a removed feature, inside it for an added one.
    pub probe: Option<Point3>,
}

impl FeatureReading {
    /// The parameter called `name`.
    #[must_use]
    pub fn parameter(&self, name: Parameter) -> Option<&FeatureParameter> {
        self.parameters.iter().find(|p| p.name == name)
    }
}

/// Read the feature `face` of `solid` belongs to.
///
/// The recognizers run in order (blend, axial, prismatic); a face none of
/// them reads is [`Feature::Faces`], with each recognizer's reason.
///
/// # Errors
///
/// [`FeatureEditError::ForeignFace`] when `face` is not a face of `solid`;
/// topology and classification errors propagate.
pub fn feature_at(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
) -> Result<FeatureReading, OperationsError> {
    let _span = crate::performance::span("feature_at");
    let context = Context::new(topo, solid)?;
    if !context.faces.contains(&face) {
        return Err(FeatureEditError::ForeignFace {
            face: face.index(),
            solid: solid.index(),
        }
        .into());
    }
    let mut declined = Vec::new();
    match blend::read(&context, face)? {
        Ok(reading) => return Ok(reading),
        Err(reason) => declined.push(Declined {
            recognizer: Recognizer::Blend,
            reason,
        }),
    }
    match axial::read(&context, face)? {
        Ok(reading) => return Ok(reading),
        Err(reason) => declined.push(Declined {
            recognizer: Recognizer::Axial,
            reason,
        }),
    }
    match prismatic::read(&context, face)? {
        Ok(reading) => return Ok(reading),
        Err(reason) => declined.push(Declined {
            recognizer: Recognizer::Prismatic,
            reason,
        }),
    }
    Ok(FeatureReading {
        seed: face,
        kind: FeatureKind::Faces,
        feature: Feature::Faces(FaceSetFeature { declined }),
        faces: vec![face],
        parameters: Vec::new(),
        deletable: context.deletable(&[face]),
        quality: FeatureQuality::Exact,
        volume: None,
        probe: None,
    })
}

/// What every recognizer reads of the solid.
pub(super) struct Context<'a> {
    pub(super) topo: &'a Topology,
    pub(super) solid: SolidId,
    pub(super) faces: BTreeSet<FaceId>,
    /// Faces of the outer shell; the rest bound cavities.
    pub(super) outer: BTreeSet<FaceId>,
    pub(super) adjacency: AdjacencyIndex,
    /// The diagonal of the solid's bounding box (at least one unit).
    pub(super) scale: f64,
    /// Linear tolerance.
    pub(super) tol: f64,
}

/// Angle (radians) within which directions are parallel or square.
pub(super) const ANGLE: f64 = 1e-9;

impl<'a> Context<'a> {
    fn new(topo: &'a Topology, solid: SolidId) -> Result<Self, OperationsError> {
        let faces: BTreeSet<FaceId> = solid_faces(topo, solid)?.into_iter().collect_btree_set();
        let outer_shell = topo.solid(solid)?.outer_shell();
        let outer: BTreeSet<FaceId> = topo
            .shell(outer_shell)?
            .faces()
            .iter()
            .copied()
            .collect_btree_set();
        let adjacency = AdjacencyIndex::build(topo, solid)?;
        let scale = crate::measure::solid_bounding_box(topo, solid)
            .map(|b| (b.max - b.min).length())
            .unwrap_or(1.0)
            .max(1.0);
        Ok(Self {
            topo,
            solid,
            faces,
            outer,
            adjacency,
            scale,
            tol: Tolerance::new().linear,
        })
    }

    /// Distances closer than this are equal: the linear tolerance, widened
    /// for the rounding of coordinates of the part's size.
    pub(super) fn length_tol(&self) -> f64 {
        self.tol.max(1e-12 * self.scale)
    }

    /// The step a probe point is placed off a boundary: well clear of the
    /// tolerance, well inside any feature.
    pub(super) fn probe_step(&self, local: f64) -> f64 {
        (1e-3 * self.scale).min(0.05 * local).max(1e3 * self.tol)
    }

    /// Whether a face-set delete takes `faces`.
    pub(super) fn deletable(&self, faces: &[FaceId]) -> Editability {
        if faces.iter().all(|f| self.outer.contains(f)) {
            Editability::Editable
        } else {
            Editability::NotEditable(NotEditableReason::CavityFace)
        }
    }

    /// Classify `points` against the solid.
    pub(super) fn classify(
        &self,
        points: &[Point3],
    ) -> Result<Vec<PointClassification>, OperationsError> {
        crate::classify::classify_points(self.topo, self.solid, points, 0.01, self.tol)
    }

    /// The faces across `edge` from `face`.
    pub(super) fn across(&self, edge: EdgeId, face: FaceId) -> Vec<FaceId> {
        self.adjacency
            .faces_for_edge(edge)
            .iter()
            .copied()
            .filter(|&f| f != face)
            .collect()
    }

    /// A planar face's outward normal and its level along that normal.
    pub(super) fn plane(&self, face: FaceId) -> Result<Option<(Vec3, f64)>, OperationsError> {
        let data = self.topo.face(face)?;
        let Some(normal) = data.effective_plane_normal() else {
            return Ok(None);
        };
        let Some(&vertex) = remus_topology::explorer::face_vertices(self.topo, face)?.first()
        else {
            return Ok(None);
        };
        let point = self.topo.vertex(vertex)?.point();
        Ok(Some((
            normal,
            normal.dot(point - Point3::new(0.0, 0.0, 0.0)),
        )))
    }

    /// A straight edge's end points.
    pub(super) fn line(&self, edge: EdgeId) -> Result<Option<(Point3, Point3)>, OperationsError> {
        let data = self.topo.edge(edge)?;
        if !matches!(data.curve(), EdgeCurve::Line) {
            return Ok(None);
        }
        Ok(Some((
            self.topo.vertex(data.start())?.point(),
            self.topo.vertex(data.end())?.point(),
        )))
    }

    /// The surface type tag of `face`, for reasons.
    pub(super) fn surface_tag(&self, face: FaceId) -> Result<&'static str, OperationsError> {
        Ok(self.topo.face(face)?.surface().type_tag())
    }
}

/// Whether unit vectors `a` and `b` are parallel (either sense).
pub(super) fn parallel(a: Vec3, b: Vec3) -> bool {
    a.cross(b).length() <= ANGLE
}

/// Whether unit vectors `a` and `b` are square.
pub(super) fn square(a: Vec3, b: Vec3) -> bool {
    a.dot(b).abs() <= ANGLE
}

/// `v` turned to its positive orientation: its first nonzero coordinate
/// positive.
pub(super) fn positive(v: Vec3) -> Vec3 {
    let first = [v.x(), v.y(), v.z()]
        .into_iter()
        .find(|c| c.abs() > ANGLE)
        .unwrap_or(0.0);
    if first < 0.0 { -v } else { v }
}

/// The position vector of `p`.
pub(super) fn position(p: Point3) -> Vec3 {
    p - Point3::new(0.0, 0.0, 0.0)
}
