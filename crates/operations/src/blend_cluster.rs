//! Blend-cluster recognition: the dependent group of rolling-ball blends a
//! direct edit has to remove to sharp, edit and re-fillet together.
//!
//! Given a seed face (a face being edited, or a blend face whose radius is
//! being edited) the recognizer returns every blend the seed supports, or the
//! seed's own blend, closed transitively over every blend that shares an edge
//! with a member: corner patches, same-ball continuations, mitres and bands
//! that roll on other bands. For each member it reports its kind, the faces it
//! rolls on, its radius and convexity, and the sharp edge (or, for a corner,
//! the sharp vertex) that removing it restores, in closed form from the
//! supports. It also suggests a re-blend order: concave runs first, then the
//! convex edges that ride into the seam bands, with each corner patch in the
//! step that produces it.
//!
//! # Recognition is measurement, not trust
//!
//! A face is a blend only when a rolling ball explains it:
//!
//! - **Exact bands** (cylinder, torus) and corners (sphere): every contact
//!   edge with a support is a generator of the band's rolling family (a
//!   cylinder's ruling, a torus's latitude), the ball centre at every sample
//!   lies at the ball radius from the support's closed-form carrier, on the
//!   side the band's convexity demands, and its foot there is the contact
//!   point. The band subtends less than a half turn (a boss or bore wall is
//!   tangent to its seam bands along rulings too, but subtends more). Other
//!   tangent edges must continue the same ball into another blend, or be the
//!   rail of a blend that rolls on this one. At least two distinct supports
//!   are required (a sphere corner instead continues into at least two
//!   bands).
//! - **Corner ledges**: where two stripes meet and the third edge stays
//!   sharp, the rolling-ball engine closes the corner with the ball's patch
//!   over a planar ledge back to where that edge resumes. A plane face is
//!   part of its sphere corner only when it is exactly that: through the
//!   ball's centre, bounded by the ball's great-circle arc and two straight
//!   edges on two of the corner's planar roots, with the corner's sharp
//!   vertex square above the vertex between them. The sharp body has no
//!   face there, so the ledge is removed with its corner.
//! - **Sampled corner patches**: freeform faces are accepted only on the
//!   bounded circular-section family the walking and boss-corner builders
//!   store ([`remus_blend::cap_reblend::sampled_canal`]). Every stored section
//!   is checked against the rolling-ball closed form of the support its rail
//!   lies on (the centre at the ball radius from the carrier, its foot at the
//!   section end), and the surface between stations is measured against the
//!   interpolated ball. A sampled face meets its neighbours only as tangent
//!   as its station spacing allows, so the tangency tolerance across its edges
//!   is measured from the stations (twice the largest turn of the section
//!   plane between neighbouring stations), never assumed.
//!
//! - **Walked transitions**: a sampled carrier whose rails meet their
//!   supports tangentially (to 2e-2 rad) although no rolling ball
//!   explains the contact — the ridge walk's run of a smaller convex band
//!   into a concave seam round, whose sections are not the ball's
//!   characteristic circles — is a member only as the continuation of an
//!   exact band of its radius. It joins that band (the two share their two
//!   non-member supports, so one sharp edge), is removed whole with it, and
//!   its measured deviation is reported in
//!   [`BlendMemberForm::SampledSections`], not bounded.
//! - **Lofted arc patches** (a round's turn over a smaller band's end, a
//!   spindle-torus patch the rolling-ball engine lofts) are read section by
//!   section off the surface and measured like stored stations
//!   ([`remus_blend::cap_reblend::sampled_canal_measured`]).
//! - **Chamfer stripes**: a plane or cone face is an equal-distance chamfer
//!   when exactly one pair of its non-tangent neighbours with elementary
//!   carriers explains it: every point of its contact edges with them, and
//!   every vertex, lies at one distance from their exact section (the sharp
//!   edge it replaced); a plane runs along a straight section, a cone is
//!   coaxial with a circular one; and that edge lies outside the material
//!   (the chamfer cut it off). A cone whose circle lies inside the material
//!   is a filling bevel along a concave circle (a chamfered boss foot) and is
//!   read the same way as a concave stripe, re-cut at its distance; a
//!   filling plane is not read (a step's bevel stays an ordinary face).
//!   A stripe between two non-member supports restores its sharp edge
//!   ([`BlendMemberKind::ChamferBand`]); one cut round a member (a seam
//!   round's foot) collapses with it to a sharp vertex
//!   ([`BlendMemberKind::ChamferCorner`]). Its tangent edges are joints into
//!   the next stripe of its chain. Chamfers are re-cut after every fillet.
//!
//! - **Bounded rolling-ball bands**: a NURBS face the measured reads above
//!   refuse but [`crate::blend_face`] reads, with a whole-face bound, as a
//!   rolling ball between two certified supports (an imported run-out band)
//!   ([`BlendMemberForm::BoundedRollingBall`]). It rolls on those supports,
//!   continues only into another such face of its supports and radius, and
//!   is otherwise read like any member. It is not exact: removing the group
//!   (and so every edit through it) refuses it, typed, until bounded edits
//!   exist; recognition alone reports it with its bound. Only a group that
//!   reaches such a face is affected: each face is read on its own, so a
//!   face that is neither proven nor bounded refuses only the groups that
//!   reach it. Native only for now: the browser kernel does not carry the
//!   certificates, so there such a face stays unrecognized, as before.
//!
//! A face the group reaches that looks like a blend but fails these checks is
//! a typed refusal ([`BlendClusterError::UnrecognizedMember`]), never silently
//! dropped from the group. Read-only: the topology is not changed.
//!
//! WASM module tier: `core` once bound (it reads the live session's handles);
//! no binding yet.

mod draft_route;
mod edit;
mod joined_cap;
#[cfg(test)]
mod midpoint_tests;
mod prepared;
pub(crate) mod reblend;
mod remove;
mod sharp;

use crate::boundary_evolution::CollectEntityMap;
use remus_math::compact_sort::CollectBTreeSet;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

use remus_blend::cap_reblend::{MeasuredCarrier, SampledCanal};
use remus_math::compact_sort::CompactSort;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{face_edges, solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use self::sharp::{Carrier, Section};
use crate::OperationsError;
use crate::query::{edge_normal_angle, effective_face_normal};

pub use crate::error_payloads::{BlendClusterError, DiameterRefusalCause};
pub(crate) use draft_route::draft_through_blend_groups;
pub(crate) use edit::group_fillet_result;
pub use edit::{
    GroupEdit, fillet_through_blend_group, move_faces_through_group,
    move_faces_through_neighbor_group, resize_band_through_group, resize_cylinder_through_group,
};
pub use prepared::{GroupEditKind, PreparedGroupEdit};
pub use reblend::{
    GroupReblend, ReblendStage, compose_evolution, plan_reblend, reblend_restoration,
};
pub use remove::{SharpRestoration, remove_blend_cluster, remove_blend_members};

/// Normal angle (radians) up to which two exact analytic faces count as
/// tangent across an edge.
const EXACT_ANGLE: f64 = 1e-7;
/// Distance (relative to `max(1, radius)`) to which exact ball centres must
/// satisfy the rolling-ball closed form.
const EXACT_DISTANCE: f64 = 1e-7;
/// Largest accepted deviation of a sampled carrier from the rolling-ball
/// closed form, as a fraction of its ball radius.
const SAMPLED_DEVIATION_FRACTION: f64 = 1e-3;
/// Parametric distance from a sampled carrier's `U` boundary within which an
/// edge is read as one of its rails.
const RAIL_PARAMETER: f64 = 1e-3;
/// Normal angle (radians) below which an unproven freeform neighbour counts
/// as touching the group tangentially, so it might be an unrecognized blend
/// and is refused rather than treated as an ordinary support.
const TANGENT_SCREEN: f64 = 1e-2;
/// Interior samples taken along every classified edge.
const EDGE_SAMPLES: u32 = 7;
/// Normal angle (radians) up to which a rail of a walked transition counts
/// as tangent to its support. A walked carrier's sections are not the
/// rolling ball's characteristic circles, so its rails meet their supports
/// only as tangent as the walk solved them (a few milliradians).
const WALKED_ANGLE: f64 = 2e-2;
/// Distance, relative to its setback, to which every contact point of a
/// chamfer stripe must sit at that setback from the sharp edge (and no
/// vertex farther); see [`setback_tolerance`].
const CHAMFER_DISTANCE: f64 = 1e-7;
/// Bound, in units of `f64::EPSILON` times the largest magnitude a
/// closed-form distance cancels (a point's largest coordinate,
/// [`reference_scale`], or a carrier's stored numbers,
/// [`Carrier::magnitude`]), on the rounding of a distance from that point
/// to an exact section or support carrier.
const CHAMFER_ROUNDING: f64 = 64.0;

/// How far a point of a chamfer stripe of setback `setback` may sit from
/// where an exact stripe puts it: the linear tolerance or
/// [`CHAMFER_DISTANCE`] of the setback, whichever is larger, plus the
/// [`chamfer_rounding`] of the distance computed at `point` against carriers
/// whose stored numbers reach `extent`, rounded outward. Both are read in
/// the stripe's local frame ([`Carrier::local`]), so neither grows with
/// where the stripe or its carriers' stored origins lie. `None` when that
/// rounding is not at most half the feature tolerance: then a setback within
/// the tolerance is not certified equal, and the stripe is not read.
fn setback_tolerance(setback: f64, point: Point3, extent: f64) -> Option<f64> {
    let feature = remus_math::tolerance::Tolerance::new()
        .linear
        .max(CHAMFER_DISTANCE * setback);
    let rounding = chamfer_rounding(point, extent);
    (rounding <= 0.5 * feature).then(|| (feature + rounding).next_up())
}

/// Bound on the rounding of a closed-form distance (to a support carrier,
/// or a section built from them) computed at local `point` against local
/// carriers whose stored numbers reach `extent`.
fn chamfer_rounding(point: Point3, extent: f64) -> f64 {
    CHAMFER_ROUNDING * f64::EPSILON * reference_scale(point).max(extent)
}

/// The magnitude closed-form distances against the section of local
/// carriers `a` and `b` are rounded at: the larger of their stored numbers
/// ([`Carrier::magnitude`], at least a unit), times the section's
/// conditioning `factor` ([`sharp::placed`]), so a section near tangency
/// (or two planes at a shallow angle) carries the amplified rounding of its
/// construction and [`setback_tolerance`] abstains once that is not small
/// against the feature.
fn pair_extent(a: Carrier, b: Carrier, factor: f64) -> f64 {
    a.magnitude().max(b.magnitude()).max(1.0) * factor
}

/// The origin of a local frame ([`Carrier::local`]).
const LOCAL: Point3 = Point3::new(0.0, 0.0, 0.0);

/// `point` in the local frame at `anchor`: one subtraction, which rounds
/// relative to the result.
fn local(point: Point3, anchor: Point3) -> Point3 {
    LOCAL + (point - anchor)
}

fn reference_scale(point: Point3) -> f64 {
    point
        .x()
        .abs()
        .max(point.y().abs())
        .max(point.z().abs())
        .max(1.0)
}

/// What a blend member is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BlendMemberKind {
    /// A rolling-ball band along one sharp edge between two supports.
    Band,
    /// A patch closing a corner where bands meet; removing it restores a
    /// sharp vertex, not an edge.
    CornerPatch,
    /// An equal-distance chamfer stripe along one sharp edge between two
    /// supports: a plane along a straight edge, a cone along a circular one.
    /// Its [`BlendMember::radius`] is the chamfer distance.
    ChamferBand,
    /// A chamfer stripe along a blend it was cut round (a floor chamfer
    /// running round a seam round's foot): removing the blend and the stripe
    /// together collapses it to a sharp vertex.
    ChamferCorner,
}

impl BlendMemberKind {
    /// Whether the member is a chamfer stripe rather than a rolling-ball
    /// blend.
    #[must_use]
    pub const fn is_chamfer(self) -> bool {
        matches!(self, Self::ChamferBand | Self::ChamferCorner)
    }
}

/// The carrier a member lies on.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum BlendMemberForm {
    /// An exact circular cylinder (a straight band).
    Cylinder,
    /// An exact torus (a band along a circular edge).
    Torus,
    /// An exact sphere (a corner ball).
    Sphere,
    /// An exact plane (a chamfer stripe along a straight edge).
    Plane,
    /// An exact cone (a chamfer stripe along a circular edge).
    Cone,
    /// A NURBS face read by [`crate::blend_face`] within a whole-face bound
    /// of a rolling ball between its supports. Not exact: removal and every
    /// edit through the group refuse it.
    BoundedRollingBall {
        /// The proven one-way bound (model units): the larger of the face's
        /// distance from the rolling ball's canal surface and its rails'
        /// offsets from their supports.
        deviation_bound: f64,
        /// The tier that bound falls in.
        tier: crate::blend_face::BlendFaceTier,
    },
    /// A sampled circular-section carrier, recognized by measurement.
    SampledSections {
        /// Stored rolling stations.
        stations: usize,
        /// Largest measured deviation from the rolling-ball closed form
        /// (model units): station centres against their supports, and the
        /// surface between stations against the interpolated ball.
        deviation: f64,
        /// Tangency tolerance derived from the station spacing (radians).
        angle_tolerance: f64,
    },
}

impl BlendMemberForm {
    /// Whether the member lies on an exact analytic carrier.
    #[must_use]
    pub const fn is_exact(self) -> bool {
        !matches!(
            self,
            Self::SampledSections { .. } | Self::BoundedRollingBall { .. }
        )
    }

    /// Whether the member was read within a bound, not proven or measured.
    #[must_use]
    pub const fn is_bounded(self) -> bool {
        matches!(self, Self::BoundedRollingBall { .. })
    }
}

/// Which side of its supports a blend rounds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Convexity {
    /// Material was added: the ball rolls outside the body.
    Concave,
    /// Material was removed: the ball rolls inside the body.
    Convex,
}

/// The sharp feature removing a member restores.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MemberSharp {
    /// Index into [`BlendCluster::sharp_edges`].
    Edge(usize),
    /// Index into [`BlendCluster::sharp_vertices`].
    Vertex(usize),
}

/// One blend of the group.
#[derive(Debug, Clone, PartialEq)]
pub struct BlendMember {
    /// The member's faces (a band may be split across several faces of one
    /// carrier), in arena-index order.
    pub faces: Vec<FaceId>,
    /// Band or corner patch.
    pub kind: BlendMemberKind,
    /// Carrier the member lies on.
    pub form: BlendMemberForm,
    /// Rolling-ball radius.
    pub radius: f64,
    /// Concave or convex.
    pub convexity: Convexity,
    /// Faces the ball rolls on, in arena-index order. A support may itself be
    /// a member (a corner patch rolling on a band).
    pub supports: Vec<FaceId>,
    /// Supports that are not members: the faces the sharp feature lies on.
    pub root_supports: Vec<FaceId>,
    /// Largest measured normal angle across the member's tangent edges.
    pub contact_angle: f64,
    /// The sharp edge or vertex the member's removal restores.
    pub sharp: MemberSharp,
}

/// Closed-form carrier of a predicted sharp edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SharpCarrier {
    /// The line through `point` along unit `direction`.
    Line {
        /// A point of the line.
        point: Point3,
        /// Unit direction.
        direction: Vec3,
    },
    /// The circle about unit `axis` through `center`.
    Circle {
        /// Centre.
        center: Point3,
        /// Unit axis.
        axis: Vec3,
        /// Radius.
        radius: f64,
    },
}

/// The sharp edge a band's removal restores: the exact section of its two
/// root supports between two predicted vertices.
#[derive(Debug, Clone, PartialEq)]
pub struct SharpEdge {
    /// Index of the band in [`BlendCluster::members`].
    pub member: usize,
    /// The two faces whose section the edge is, in arena-index order.
    pub supports: [FaceId; 2],
    /// Closed-form carrier.
    pub carrier: SharpCarrier,
    /// Vertex indices into [`BlendCluster::sharp_vertices`]; `None` for a
    /// closed circle.
    pub ends: Option<[usize; 2]>,
    /// A point of the edge between its ends (the band's own span), which
    /// names the arc of a circle.
    pub midpoint: Point3,
}

/// Private recognition data a removal reads beside the public cluster: for
/// each of [`BlendCluster::sharp_edges`], the bound on the distance of its
/// carrier's point or centre from the exact section of its supports (the
/// conditioned bound of its construction plus the rounding of storing it
/// in place). A projection onto the carrier carries it.
#[derive(Debug, Clone, Default, PartialEq)]
pub(super) struct SharpErrors(Vec<f64>);

impl SharpErrors {
    /// The bound of sharp edge `index`.
    pub(super) fn of(&self, index: usize) -> f64 {
        self.0.get(index).copied().unwrap_or(f64::INFINITY)
    }
}

/// A predicted sharp vertex.
#[derive(Debug, Clone, PartialEq)]
pub struct SharpVertex {
    /// Position in closed form.
    pub point: Point3,
    /// Non-member faces the vertex lies on, in arena-index order.
    pub faces: Vec<FaceId>,
    /// Corner members whose removal collapses to this vertex.
    pub corners: Vec<usize>,
}

/// What a re-blend stage builds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StageBlend {
    /// A rolling-ball fillet at the stage radius.
    Fillet,
    /// An equal-distance chamfer, the stage radius being its distance.
    Chamfer {
        /// Whether the stripes were cut along tangent-continuous chains
        /// (joined stripe to stripe, or round blends they were cut against),
        /// so the rebuild chamfers the whole chain through the stage's sharp
        /// edges rather than those edges alone.
        tangent_chain: bool,
    },
}

/// One suggested re-blend stage.
#[derive(Debug, Clone, PartialEq)]
pub struct ReblendStep {
    /// Side the stage rounds (a chamfer stage is convex unless its stripes
    /// fill a concave circle, a chamfered boss foot).
    pub convexity: Convexity,
    /// Ball radius of the stage, or a chamfer stage's distance.
    pub radius: f64,
    /// Fillet or chamfer.
    pub blend: StageBlend,
    /// Bands the stage rebuilds, with the corner patches it produces.
    pub members: Vec<usize>,
    /// Sharp edges to fillet in this stage.
    pub sharp_edges: Vec<usize>,
}

/// The dependent blend group of a seed face.
#[derive(Debug, Clone, PartialEq)]
pub struct BlendCluster {
    /// The seed the group was recognized from.
    pub seed: FaceId,
    /// Whether the seed is itself a member.
    pub seed_is_member: bool,
    /// Members in a deterministic order (by their smallest face index).
    pub members: Vec<BlendMember>,
    /// Every non-member face some member rolls on, in arena-index order.
    pub supports: Vec<FaceId>,
    /// Non-member faces that only bound members (end caps a band runs into),
    /// in arena-index order. Removal re-trims them; they carry no blend.
    pub boundary_faces: Vec<FaceId>,
    /// Predicted sharp edges, one per band.
    pub sharp_edges: Vec<SharpEdge>,
    /// Predicted sharp vertices: every sharp-edge end and corner point.
    pub sharp_vertices: Vec<SharpVertex>,
    /// Suggested re-fillet order.
    pub reblend_order: Vec<ReblendStep>,
}

impl BlendCluster {
    /// Every member face, in arena-index order.
    #[must_use]
    pub fn faces(&self) -> Vec<FaceId> {
        let mut faces: Vec<FaceId> = self
            .members
            .iter()
            .flat_map(|member| member.faces.iter().copied())
            .collect();
        faces.compact_sort_unstable_by_key(|face| face.index());
        faces
    }

    /// Whether every member lies on an exact analytic carrier.
    #[must_use]
    pub fn is_exact(&self) -> bool {
        self.members.iter().all(|member| member.form.is_exact())
    }

    /// The member containing `face`, if any.
    #[must_use]
    pub fn member_of(&self, face: FaceId) -> Option<usize> {
        self.members
            .iter()
            .position(|member| member.faces.contains(&face))
    }
}

/// Whether cylinder or torus `face` subtends at least a half turn in its
/// rolling cross-section, as no fillet between two supports does: it is a
/// support (a boss or bore wall, a ring), never a blend, whatever its radius
/// and however many faces it is tangent to. Other surfaces read `false`.
///
/// # Errors
///
/// Topology read errors.
pub(crate) fn subtends_half_turn(
    topo: &Topology,
    adjacency: &AdjacencyIndex,
    face: FaceId,
) -> Result<bool, OperationsError> {
    let form = match topo.face(face)?.surface() {
        FaceSurface::Cylinder(cylinder) => Form::Cylinder {
            origin: cylinder.origin(),
            axis: cylinder.axis(),
            radius: cylinder.radius(),
        },
        FaceSurface::Torus(torus) => Form::Torus {
            center: torus.center(),
            axis: torus.z_axis(),
            major: torus.major_radius(),
            minor: torus.minor_radius(),
        },
        // Only cylinders and tori both roll a ball and wrap a support;
        // a future variant declines explicitly.
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_) => return Ok(false),
    };
    Recognizer::new(topo, None, adjacency).half_turn_or_more(face, &form)
}

/// Recognize the dependent blend group of `seed`.
///
/// # Errors
///
/// [`BlendClusterError::InvalidSeed`] when the seed is not a face of the
/// solid; [`BlendClusterError::NoDependentBlends`] when nothing recognized
/// rolls on it and it is not a blend; [`BlendClusterError::UnrecognizedMember`]
/// when the group reaches a blend-like face the measurements do not prove;
/// [`BlendClusterError::NoSharpForm`] when a member's sharp feature has no
/// closed form. Topology read errors propagate.
pub fn recognize_blend_cluster(
    topo: &Topology,
    solid: SolidId,
    seed: FaceId,
) -> Result<BlendCluster, OperationsError> {
    recognize(topo, solid, seed).map(|(cluster, _)| cluster)
}

/// [`recognize_blend_cluster`] with the private [`SharpErrors`] a removal
/// of the cluster reads.
pub(super) fn recognize(
    topo: &Topology,
    solid: SolidId,
    seed: FaceId,
) -> Result<(BlendCluster, SharpErrors), OperationsError> {
    let _span = crate::performance::span("blend_group.recognize");
    let faces = solid_faces(topo, solid)?;
    if !faces.contains(&seed) {
        return Err(BlendClusterError::InvalidSeed {
            reason: format!(
                "face {} is not part of solid {}",
                seed.index(),
                solid.index()
            ),
        }
        .into());
    }
    within_envelope(topo, solid, seed)?;
    let adjacency = topo.build_adjacency(solid)?;
    let mut recognizer = Recognizer::new(topo, Some(solid), &adjacency);
    let start = recognizer.start(seed)?;
    let members = recognizer.close(start)?;
    assemble(&mut recognizer, seed, &members)
}

// ---------------------------------------------------------------------------
// Per-face facts.

#[derive(Clone, Debug)]
enum Form {
    Cylinder {
        origin: Point3,
        axis: Vec3,
        radius: f64,
    },
    Torus {
        center: Point3,
        axis: Vec3,
        major: f64,
        minor: f64,
    },
    Sphere {
        center: Point3,
        radius: f64,
    },
    Sampled {
        canal: SampledCanal,
        angle_tolerance: f64,
    },
    /// A NURBS face [`crate::blend_face`] read: its radius, the faces each
    /// rail was certified on (ascending), its convexity, its bound and tier.
    /// Never built in the browser kernel, where the bounded read is left out.
    #[cfg_attr(target_arch = "wasm32", allow(dead_code))]
    Bounded {
        radius: f64,
        supports: [Vec<FaceId>; 2],
        convex: bool,
        bound: f64,
        tier: crate::blend_face::BlendFaceTier,
    },
    /// An equal-distance chamfer of the sharp edge `sharp` between its two
    /// supports, set back `distance` on each; `conical` for a cone stripe.
    /// What recognition certified is kept for assembly to reuse, never
    /// recompute: the support faces (ascending), the local frame's anchor
    /// the stripe was read at, and the index of the section's branch every
    /// contact named there.
    Chamfer {
        distance: f64,
        sharp: Section,
        conical: bool,
        supports: [FaceId; 2],
        anchor: Point3,
        branch: usize,
    },
}

impl Form {
    const fn radius(&self) -> f64 {
        match self {
            Self::Cylinder { radius, .. } | Self::Sphere { radius, .. } => *radius,
            Self::Torus { minor, .. } => *minor,
            Self::Sampled { canal, .. } => canal.radius,
            Self::Bounded { radius, .. } => *radius,
            Self::Chamfer { distance, .. } => *distance,
        }
    }

    const fn angle_tolerance(&self) -> f64 {
        match self {
            Self::Sampled {
                angle_tolerance, ..
            } => *angle_tolerance,
            Self::Bounded { .. } => crate::blend_face::BLEND_FACE_TANGENT_ANGLE,
            Self::Cylinder { .. }
            | Self::Torus { .. }
            | Self::Sphere { .. }
            | Self::Chamfer { .. } => EXACT_ANGLE,
        }
    }

    fn distance_tolerance(&self) -> f64 {
        match self {
            Self::Sampled { canal, .. } => SAMPLED_DEVIATION_FRACTION * canal.radius,
            Self::Bounded { bound, .. } => *bound,
            Self::Cylinder { .. }
            | Self::Torus { .. }
            | Self::Sphere { .. }
            | Self::Chamfer { .. } => EXACT_DISTANCE * self.radius().max(1.0),
        }
    }

    /// Whether two faces lie on one exact carrier (a split band).
    fn same_carrier(&self, other: &Self) -> bool {
        let close = |a: f64, b: f64| (a - b).abs() <= EXACT_DISTANCE * a.abs().max(1.0);
        let parallel = |a: Vec3, b: Vec3| a.cross(b).length() <= EXACT_ANGLE;
        match (self, other) {
            (
                Self::Cylinder {
                    origin: o1,
                    axis: a1,
                    radius: r1,
                },
                Self::Cylinder {
                    origin: o2,
                    axis: a2,
                    radius: r2,
                },
            ) => {
                close(*r1, *r2)
                    && parallel(*a1, *a2)
                    && radial(*o2 - *o1, *a1).length() <= EXACT_DISTANCE * r1.max(1.0)
            }
            (
                Self::Torus {
                    center: c1,
                    axis: a1,
                    major: m1,
                    minor: n1,
                },
                Self::Torus {
                    center: c2,
                    axis: a2,
                    major: m2,
                    minor: n2,
                },
            ) => {
                close(*m1, *m2)
                    && close(*n1, *n2)
                    && parallel(*a1, *a2)
                    && (*c2 - *c1).length() <= EXACT_DISTANCE * m1.max(1.0)
            }
            (
                Self::Sphere {
                    center: c1,
                    radius: r1,
                },
                Self::Sphere {
                    center: c2,
                    radius: r2,
                },
            ) => close(*r1, *r2) && (*c2 - *c1).length() <= EXACT_DISTANCE * r1.max(1.0),
            (
                Self::Chamfer {
                    distance: d1,
                    sharp: s1,
                    conical: k1,
                    ..
                },
                Self::Chamfer {
                    distance: d2,
                    sharp: s2,
                    conical: k2,
                    ..
                },
            ) => k1 == k2 && close(*d1, *d2) && s1.same(*s2),
            _ => false,
        }
    }
}

fn radial(vector: Vec3, axis: Vec3) -> Vec3 {
    vector - axis * vector.dot(axis)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Relation {
    /// The ball rolls on the neighbour along this edge.
    Contact,
    /// The same ball continues into the neighbour (a blend).
    Continuation,
    /// The neighbour is a blend rolling on this face along this edge.
    RiddenBy,
    /// A non-tangent edge.
    End,
    /// A tangent edge no rolling ball explains.
    Foreign,
}

#[derive(Clone, Debug)]
struct Link {
    edge: EdgeId,
    other: FaceId,
    relation: Relation,
    angle: Option<f64>,
}

#[derive(Clone, Debug)]
struct Facts {
    form: Form,
    convex: bool,
    links: Vec<Link>,
    /// `Ok` when the face is a proven blend; `Err` names why not.
    verdict: Result<(), String>,
    /// Largest sampled-carrier deviation (zero for exact carriers).
    deviation: f64,
}

#[derive(Clone, Debug)]
enum Entry {
    /// Not blend-shaped at all (plane, cone, a wide cylinder or torus).
    Plain,
    /// A NURBS face outside the circular-section family.
    Freeform(String),
    /// A blend-shaped face, proven or not.
    Shaped(Box<Facts>),
}

struct Recognizer<'a> {
    topo: &'a Topology,
    /// The solid `adjacency` indexes, for bounded reads (none when only
    /// carrier shapes are asked).
    solid: Option<SolidId>,
    adjacency: &'a AdjacencyIndex,
    facts: BTreeMap<FaceId, Entry>,
    /// Each sampled carrier's measured read, made once per recognition (or
    /// why it does not read): the section probes query one carrier
    /// thousands of times, and re-reading it for each query was most of a
    /// recognition's time.
    carriers: std::cell::RefCell<BTreeMap<FaceId, CarrierRead<'a>>>,
    /// Each NURBS face's bounded read ([`crate::blend_face`]) where its
    /// measured read fails, made once per recognition.
    bounded: std::cell::RefCell<BTreeMap<FaceId, Result<Form, String>>>,
}

/// A face's measured carrier read, or why it does not read.
type CarrierRead<'a> = Result<std::rc::Rc<MeasuredCarrier<'a>>, String>;

impl<'a> Recognizer<'a> {
    fn new(topo: &'a Topology, solid: Option<SolidId>, adjacency: &'a AdjacencyIndex) -> Self {
        Self {
            topo,
            solid,
            adjacency,
            facts: BTreeMap::new(),
            carriers: std::cell::RefCell::new(BTreeMap::new()),
            bounded: std::cell::RefCell::new(BTreeMap::new()),
        }
    }

    /// The measured read of `face`'s carrier, or why it does not read.
    fn carrier(&self, face: FaceId) -> CarrierRead<'a> {
        if let Some(known) = self.carriers.borrow().get(&face) {
            return known.clone();
        }
        let data = self.topo.face(face).map_err(|error| error.to_string())?;
        let read = MeasuredCarrier::read(data)
            .map(std::rc::Rc::new)
            .map_err(|error| error.to_string());
        self.carriers.borrow_mut().insert(face, read.clone());
        read
    }

    /// Outward normal of `face` at `point`. A sampled carrier is projected
    /// from its nearest station: the generic projection's coarse seed misses
    /// the span of a carrier with a hundred stations.
    fn normal_at(&self, face: FaceId, point: Point3) -> Option<Vec3> {
        let data = self.topo.face(face).ok()?;
        if let FaceSurface::Nurbs(surface) = data.surface()
            && let Ok(carrier) = self.carrier(face)
        {
            let (u, v) = carrier.project(point);
            let normal = surface.normal(u, v).ok()?;
            let normal = if data.is_reversed() { -normal } else { normal };
            return normal.normalize().ok();
        }
        effective_face_normal(self.topo, face, point)
    }

    /// Mean normal angle across `edge` between `face` and `other`, as
    /// [`edge_normal_angle`] measures it, with sampled carriers' normals read
    /// through [`Self::normal_at`].
    fn edge_angle(
        &self,
        edge: EdgeId,
        face: FaceId,
        other: FaceId,
    ) -> Result<Option<f64>, OperationsError> {
        let freeform = |face: FaceId| -> Result<bool, OperationsError> {
            Ok(matches!(
                self.topo.face(face)?.surface(),
                FaceSurface::Nurbs(_)
            ))
        };
        if face == other || !(freeform(face)? || freeform(other)?) {
            return edge_normal_angle(self.topo, edge, face, other);
        }
        let data = self.topo.edge(edge)?;
        let start = self.topo.vertex(data.start())?.point();
        let end = self.topo.vertex(data.end())?.point();
        let (lo, hi) = crate::authoritative_edge_domain(data, "blend cluster angles")?;
        let mut sum = 0.0;
        for fraction in [0.25, 0.5, 0.75] {
            let point =
                data.curve()
                    .evaluate_with_endpoints((hi - lo).mul_add(fraction, lo), start, end);
            let (Some(a), Some(b)) = (self.normal_at(face, point), self.normal_at(other, point))
            else {
                return Ok(None);
            };
            sum += a.cross(b).length().atan2(a.dot(b));
        }
        Ok(Some(sum / 3.0))
    }

    fn sample_edge(&self, edge: EdgeId) -> Result<Vec<Point3>, OperationsError> {
        let data = self.topo.edge(edge)?;
        let start = self.topo.vertex(data.start())?.point();
        let end = self.topo.vertex(data.end())?.point();
        let (lo, hi) = crate::authoritative_edge_domain(data, "blend cluster samples")?;
        Ok((1..=EDGE_SAMPLES)
            .map(|index| {
                let fraction = f64::from(index) / f64::from(EDGE_SAMPLES + 1);
                data.curve()
                    .evaluate_with_endpoints((hi - lo).mul_add(fraction, lo), start, end)
            })
            .collect())
    }

    fn neighbours(&self, face: FaceId) -> Result<Vec<(EdgeId, FaceId)>, OperationsError> {
        let mut result = Vec::new();
        for edge in face_edges(self.topo, face)? {
            let mut users: Vec<FaceId> = self
                .adjacency
                .faces_for_edge(edge)
                .iter()
                .copied()
                .filter(|other| *other != face)
                .collect();
            users.compact_sort_unstable_by_key(|other| other.index());
            users.dedup();
            if let [other] = users.as_slice() {
                result.push((edge, *other));
            }
        }
        Ok(result)
    }

    /// Blend-shaped carrier of a face, or why it is not one.
    fn form(&self, face: FaceId) -> Result<Result<Form, Option<String>>, OperationsError> {
        let data = self.topo.face(face)?;
        Ok(match data.surface() {
            FaceSurface::Cylinder(cylinder) => {
                let form = Form::Cylinder {
                    origin: cylinder.origin(),
                    axis: cylinder.axis(),
                    radius: cylinder.radius(),
                };
                if self.half_turn_or_more(face, &form)? {
                    Err(None)
                } else {
                    Ok(form)
                }
            }
            FaceSurface::Torus(torus) => {
                let form = Form::Torus {
                    center: torus.center(),
                    axis: torus.z_axis(),
                    major: torus.major_radius(),
                    minor: torus.minor_radius(),
                };
                if self.half_turn_or_more(face, &form)? {
                    Err(None)
                } else {
                    Ok(form)
                }
            }
            FaceSurface::Sphere(sphere) => Ok(Form::Sphere {
                center: sphere.center(),
                radius: sphere.radius(),
            }),
            FaceSurface::Nurbs(_) => match self
                .carrier(face)
                .and_then(|carrier| carrier.canal().map_err(|error| error.to_string()))
            {
                Ok(canal) => {
                    let angle_tolerance = station_turn(&canal).mul_add(2.0, EXACT_ANGLE);
                    Ok(Form::Sampled {
                        canal,
                        angle_tolerance,
                    })
                }
                Err(error) => match self.bounded(face)? {
                    Ok(form) => Ok(form),
                    Err(refusal) => Err(Some(format!("{error}; {refusal}"))),
                },
            },
            // Planes and cones carry no rolling-ball radius; a future
            // variant declines explicitly rather than by a wildcard.
            FaceSurface::Plane { .. } | FaceSurface::Cone(_) => Err(None),
        })
    }

    /// The bounded read of a NURBS face whose measured read failed, or why
    /// it does not read.
    fn bounded(&self, face: FaceId) -> Result<Result<Form, String>, OperationsError> {
        if let Some(known) = self.bounded.borrow().get(&face) {
            return Ok(known.clone());
        }
        let read = match self.solid {
            Some(solid) => bounded_read(self.topo, solid, self.adjacency, face)?,
            None => Err("no solid to read it in".into()),
        };
        self.bounded.borrow_mut().insert(face, read.clone());
        Ok(read)
    }

    /// Whether a cylinder or torus face subtends at least a half turn in its
    /// rolling cross-section, which no fillet between two supports does.
    fn half_turn_or_more(&self, face: FaceId, form: &Form) -> Result<bool, OperationsError> {
        let mut angles = Vec::new();
        for edge in face_edges(self.topo, face)? {
            for point in self.sample_edge(edge)? {
                let angle = match form {
                    Form::Cylinder { origin, axis, .. } => {
                        let offset = radial(point - *origin, *axis);
                        let (x, y) = frame(*axis);
                        offset.dot(y).atan2(offset.dot(x))
                    }
                    Form::Torus {
                        center,
                        axis,
                        major,
                        ..
                    } => {
                        let offset = point - *center;
                        let height = offset.dot(*axis);
                        height.atan2(radial(offset, *axis).length() - major)
                    }
                    Form::Sphere { .. }
                    | Form::Sampled { .. }
                    | Form::Bounded { .. }
                    | Form::Chamfer { .. } => {
                        return Ok(false);
                    }
                };
                angles.push(angle);
            }
            let data = self.topo.edge(edge)?;
            for vertex in [data.start(), data.end()] {
                let point = self.topo.vertex(vertex)?.point();
                if let Form::Cylinder { origin, axis, .. } = form {
                    let offset = radial(point - *origin, *axis);
                    let (x, y) = frame(*axis);
                    angles.push(offset.dot(y).atan2(offset.dot(x)));
                }
            }
        }
        if angles.len() < 2 {
            return Ok(true);
        }
        angles.compact_sort_unstable_by(f64::total_cmp);
        let mut largest_gap = std::f64::consts::TAU - (angles[angles.len() - 1] - angles[0]);
        for pair in angles.windows(2) {
            largest_gap = largest_gap.max(pair[1] - pair[0]);
        }
        Ok(std::f64::consts::TAU - largest_gap >= std::f64::consts::PI - 1e-6)
    }

    fn entry(&mut self, face: FaceId) -> Result<Entry, OperationsError> {
        if let Some(entry) = self.facts.get(&face) {
            return Ok(entry.clone());
        }
        let entry = match self.form(face)? {
            Err(None) => match self.chamfer_facts(face)? {
                Some(facts) => Entry::Shaped(Box::new(facts)),
                None => Entry::Plain,
            },
            Err(Some(reason)) => Entry::Freeform(reason),
            Ok(form) => {
                let facts = self.facts_of(face, form)?;
                // A sampled carrier its measurements do not prove may still
                // be read within a bound.
                let bounded = if facts.verdict.is_err()
                    && matches!(facts.form, Form::Sampled { .. })
                {
                    match self.bounded(face)? {
                        Ok(form) => Some(self.facts_of(face, form)?).filter(|b| b.verdict.is_ok()),
                        Err(_) => None,
                    }
                } else {
                    None
                };
                Entry::Shaped(Box::new(bounded.unwrap_or(facts)))
            }
        };
        self.facts.insert(face, entry.clone());
        Ok(entry)
    }

    /// Facts of a plane or cone face that is an equal-distance chamfer, or
    /// `None` when it is not one.
    ///
    /// The face must meet exactly one pair of non-tangent neighbours with
    /// elementary carriers (its supports) such that every point of its
    /// contact edges with them lies at one distance from their exact
    /// section, the sharp edge it replaced, to within [`setback_tolerance`],
    /// and every vertex lies at it too (or, when neither support is itself
    /// a chamfer stripe, no farther: an end crossing another stripe has
    /// vertices between the contacts); a plane must run along a straight
    /// section and a cone be coaxial with a circular one; and that sharp
    /// edge must lie outside the material (the chamfer removed it, a convex
    /// stripe) or, for a cone only, inside it with the supports meeting
    /// there in a concave corner ([`Self::fills_concave_corner`]: a filling
    /// bevel along a concave circle, a concave stripe). Tangent
    /// edges are read as joints into the next stripe of a chain, every other
    /// edge as an end.
    fn chamfer_facts(&self, face: FaceId) -> Result<Option<Facts>, OperationsError> {
        self.chamfer_facts_with(face, true)
    }

    /// [`Self::chamfer_facts`], admitting vertices nearer the sharp edge
    /// than the contacts only when `crossing_ends` is set and neither
    /// support is itself a chamfer stripe read without them. (A face between
    /// two stripes square to each other, a block's end between two vertical
    /// stripes, is otherwise a bevel of them at a large setback.)
    #[allow(clippy::too_many_lines)]
    fn chamfer_facts_with(
        &self,
        face: FaceId,
        crossing_ends: bool,
    ) -> Result<Option<Facts>, OperationsError> {
        let data = self.topo.face(face)?;
        let conical = match data.surface() {
            FaceSurface::Plane { .. } => false,
            FaceSurface::Cone(_) => true,
            FaceSurface::Cylinder(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => return Ok(None),
        };
        let surface = data.surface().clone();
        let neighbours = self.neighbours(face)?;
        let mut angles = Vec::with_capacity(neighbours.len());
        let mut contacts: BTreeMap<FaceId, Vec<Point3>> = BTreeMap::new();
        for &(edge, other) in &neighbours {
            let angle = self.edge_angle(edge, face, other)?;
            angles.push(angle);
            if angle.is_some_and(|angle| angle > TANGENT_SCREEN)
                && Carrier::of(self.topo.face(other)?.surface()).is_some()
            {
                let data = self.topo.edge(edge)?;
                let samples = contacts.entry(other).or_default();
                samples.extend(self.sample_edge(edge)?);
                samples.push(self.topo.vertex(data.start())?.point());
                samples.push(self.topo.vertex(data.end())?.point());
            }
        }
        let mut corners = Vec::new();
        for vertex in remus_topology::explorer::face_vertices(self.topo, face)? {
            corners.push(self.topo.vertex(vertex)?.point());
        }
        // Every point read lies inside the placement envelope, so the
        // rounding bounds below hold; otherwise the stripe is not read.
        if !corners
            .iter()
            .chain(contacts.values().flatten())
            .all(|point| sharp::point_within(*point))
        {
            return Ok(None);
        }
        let candidates: Vec<FaceId> = contacts.keys().copied().collect();
        let mut found = None;
        for (index, &first) in candidates.iter().enumerate() {
            for &second in &candidates[index + 1..] {
                let (Some(a), Some(b)) = (
                    Carrier::of(self.topo.face(first)?.surface()),
                    Carrier::of(self.topo.face(second)?.surface()),
                ) else {
                    continue;
                };
                let first_samples = &contacts[&first];
                // Everything below is read in the local frame at a contact
                // point, so no distance cancels a carrier's far stored
                // origin and every rounding stays at the stripe's scale.
                let reference = first_samples[first_samples.len() / 2];
                let (a, b) = (a.local(reference), b.local(reference));
                // No section, or one whose conditioning amplifies its
                // rounding past the budget: abstain.
                let Ok(placed) = sharp::placed(a, b, LOCAL) else {
                    continue;
                };
                let (section, branch) = (placed.section, placed.branch);
                let extent = pair_extent(a, b, placed.bound.factor);
                let distance = section.distance(LOCAL);
                if distance <= EXACT_DISTANCE {
                    continue;
                }
                // Contacts lie at the setback; a vertex where the stripe's
                // end crosses another stripe lies between the contacts,
                // nearer the sharp edge, never past them.
                let at_setback = |point: &Point3| {
                    let point = local(*point, reference);
                    setback_tolerance(distance, point, extent).is_some_and(|tolerance| {
                        (section.distance(point) - distance).abs() <= tolerance
                    })
                };
                let contacts_at_setback = first_samples
                    .iter()
                    .chain(&contacts[&second])
                    .all(at_setback);
                let equidistant = contacts_at_setback
                    && if corners.iter().all(at_setback) {
                        true
                    } else {
                        crossing_ends
                            && corners.iter().all(|point| {
                                let point = local(*point, reference);
                                setback_tolerance(distance, point, extent).is_some_and(
                                    |tolerance| section.distance(point) - distance <= tolerance,
                                )
                            })
                            && self.chamfer_facts_with(first, false)?.is_none()
                            && self.chamfer_facts_with(second, false)?.is_none()
                    };
                let along = match &surface {
                    FaceSurface::Plane { normal, .. } => match section {
                        Section::Line { direction, .. } => {
                            normal.dot(direction).abs() <= EXACT_ANGLE * normal.length()
                        }
                        Section::Circle { .. } => false,
                    },
                    FaceSurface::Cone(cone) => match section {
                        Section::Circle { center, axis, .. } => {
                            cone.axis().cross(axis).length() <= EXACT_ANGLE
                                && setback_tolerance(distance, center, extent).is_some_and(
                                    |tolerance| {
                                        radial(local(cone.apex(), reference) - center, axis)
                                            .length()
                                            <= tolerance
                                    },
                                )
                        }
                        Section::Line { .. } => false,
                    },
                    FaceSurface::Cylinder(_)
                    | FaceSurface::Sphere(_)
                    | FaceSurface::Torus(_)
                    | FaceSurface::Nurbs(_) => false,
                };
                if !equidistant || !along {
                    continue;
                }
                // Two carriers can meet in two branches (a sphere and a
                // coaxial cylinder in two circles). The setbacks were
                // measured from the branch nearest one contact; assembly
                // restores the branch nearest whichever contact it reads
                // first. Every contact point must name this one branch, by
                // its index and with a margin no rounding can flip, or the
                // edge restored is not the one the stripe is equidistant
                // from.
                if !self.one_branch(first, second, (a, b), reference, branch, &neighbours)? {
                    continue;
                }
                if found.is_some() {
                    // Two support pairs explain the face: not a chamfer we
                    // can name.
                    return Ok(None);
                }
                found = Some((
                    first,
                    second,
                    section,
                    branch,
                    distance,
                    reference,
                    extent,
                    placed.bound.error,
                ));
            }
        }
        let Some((first, second, section, branch, distance, reference, extent, error)) = found
        else {
            return Ok(None);
        };
        // The sharp edge lies outside the face's material side (the chamfer
        // cut it off), or, for a filling bevel along a concave circle (a
        // chamfered boss foot), inside it.
        let Ok(foot) = section.projected(LOCAL, error) else {
            return Ok(None);
        };
        let Some(normal) = effective_face_normal(self.topo, face, reference) else {
            return Ok(None);
        };
        let depth = (foot - LOCAL).dot(normal);
        let convex = if depth > 0.0 {
            true
        } else if conical
            && setback_tolerance(distance, LOCAL, extent)
                .is_some_and(|tolerance| -depth > tolerance)
            && self.fills_concave_corner(first, second, &contacts, distance)?
        {
            false
        } else {
            return Ok(None);
        };
        let links = neighbours
            .iter()
            .zip(angles)
            .map(|(&(edge, other), angle)| {
                let relation = if other == first || other == second {
                    Relation::Contact
                } else if angle.is_some_and(|angle| angle <= TANGENT_SCREEN) {
                    Relation::Continuation
                } else {
                    Relation::End
                };
                Link {
                    edge,
                    other,
                    relation,
                    angle,
                }
            })
            .collect();
        Ok(Some(Facts {
            form: Form::Chamfer {
                distance,
                sharp: section.moved(reference - LOCAL),
                conical,
                supports: [first, second],
                anchor: reference,
                branch: branch.index,
            },
            convex,
            links,
            verdict: Ok(()),
            deviation: 0.0,
        }))
    }

    /// Whether a stripe whose contacts with supports `first` and `second`
    /// are `contacts`, at setback `distance` from their section, fills a
    /// concave corner between them: every contact on each support lies
    /// outside the other support's material, by more than
    /// [`setback_tolerance`]. Then the supports, extended to their section,
    /// meet in a concave edge (the union of their material is the solid
    /// there, as at a boss's foot), and a bevel whose material holds that
    /// edge adds material in the corner, which is what a re-chamfer of that
    /// edge builds. A contact inside the other support's material (a drafted
    /// flange: an underside running past a wall that a bevel then rises
    /// into) is a corner the re-chamfer would cut, not fill, and is not
    /// read. Each side is decided in closed form on the support's exact
    /// carrier, its outward sense taken from the face's own normal at a
    /// contact on it.
    fn fills_concave_corner(
        &self,
        first: FaceId,
        second: FaceId,
        contacts: &BTreeMap<FaceId, Vec<Point3>>,
        distance: f64,
    ) -> Result<bool, OperationsError> {
        for (on, other) in [(first, second), (second, first)] {
            let Some(carrier) = Carrier::of(self.topo.face(other)?.surface()) else {
                return Ok(false);
            };
            // The other support's outward sense against its carrier's
            // normal, read where the stripe touches it.
            let Some(&witness) = contacts[&other].first() else {
                return Ok(false);
            };
            // Read in the local frame at the witness, as the setbacks were.
            let carrier = carrier.local(witness);
            let extent = carrier.magnitude();
            let (Some((_, carrier_normal)), Some(face_normal)) = (
                carrier.signed(LOCAL),
                effective_face_normal(self.topo, other, witness),
            ) else {
                return Ok(false);
            };
            let agreement = carrier_normal.dot(face_normal) / face_normal.length();
            let sense = if agreement >= 0.5 {
                1.0
            } else if agreement <= -0.5 {
                -1.0
            } else {
                return Ok(false);
            };
            for &point in &contacts[&on] {
                let point = local(point, witness);
                let (Some((signed, _)), Some(tolerance)) = (
                    carrier.signed(point),
                    setback_tolerance(distance, point, extent),
                ) else {
                    return Ok(false);
                };
                if sense * signed <= tolerance {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Whether every point of every edge of the stripe shared with `first`
    /// or `second` (the samples [`band_reference`] reads, and their ends)
    /// names branch `branch` of `carriers`' section (both in the local frame
    /// at `anchor`) as the one nearest it, so the sharp edge assembly
    /// restores from any contact is that branch. Branches are told apart by
    /// their index, never by comparing positions within a tolerance, and a
    /// point names one only when the next nearest is farther by more than
    /// twice the rounding of the distances compared.
    fn one_branch(
        &self,
        first: FaceId,
        second: FaceId,
        carriers: (Carrier, Carrier),
        anchor: Point3,
        branch: sharp::Branch,
        neighbours: &[(EdgeId, FaceId)],
    ) -> Result<bool, OperationsError> {
        for &(edge, other) in neighbours {
            if other != first && other != second {
                continue;
            }
            let data = self.topo.edge(edge)?;
            let ends = [
                self.topo.vertex(data.start())?.point(),
                self.topo.vertex(data.end())?.point(),
            ];
            for point in self.sample_edge(edge)?.into_iter().chain(ends) {
                let point = local(point, anchor);
                let named = sharp::placed(carriers.0, carriers.1, point).is_ok_and(|placed| {
                    let extent = pair_extent(carriers.0, carriers.1, placed.bound.factor);
                    placed.branch.index == branch.index
                        && placed.branch.margin > 2.0 * chamfer_rounding(point, extent)
                });
                if !named {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    fn centre(&self, face: FaceId, form: &Form, point: Point3) -> Option<Point3> {
        match form {
            Form::Cylinder { origin, axis, .. } => {
                Some(*origin + *axis * (point - *origin).dot(*axis))
            }
            Form::Torus {
                center,
                axis,
                major,
                ..
            } => {
                let planar = radial(point - *center, *axis);
                let length = planar.length();
                (length > EXACT_DISTANCE).then(|| *center + planar * (*major / length))
            }
            Form::Sphere { center, .. } => Some(*center),
            Form::Sampled { .. } => self.carrier(face).ok()?.section_centre(point).ok(),
            // A chamfer has no rolling ball; a bounded face's ball is not
            // placed pointwise.
            Form::Bounded { .. } | Form::Chamfer { .. } => None,
        }
    }

    /// Whether an edge is a generator of the face's rolling family: a
    /// cylinder's ruling, a torus's latitude, a sampled carrier's rail.
    fn generator(&self, face: FaceId, form: &Form, points: &[Point3]) -> bool {
        let Some(first) = points.first().copied() else {
            return false;
        };
        match form {
            Form::Cylinder { axis, radius, .. } => points.iter().all(|point| {
                radial(*point - first, *axis).length() <= EXACT_DISTANCE * radius.max(1.0)
            }),
            Form::Torus {
                center,
                axis,
                major,
                ..
            } => {
                let latitude = |point: Point3| {
                    let offset = point - *center;
                    offset
                        .dot(*axis)
                        .atan2(radial(offset, *axis).length() - major)
                };
                let reference = latitude(first);
                points
                    .iter()
                    .all(|point| (latitude(*point) - reference).abs() <= 1e-6)
            }
            Form::Sphere { .. } => true,
            Form::Sampled { .. } => self.rail_side(face, points).is_some(),
            Form::Bounded { .. } | Form::Chamfer { .. } => false,
        }
    }

    /// Which `U` boundary (`false` = 0, `true` = 1) of a sampled carrier the
    /// points lie on.
    fn rail_side(&self, face: FaceId, points: &[Point3]) -> Option<bool> {
        let carrier = self.carrier(face).ok()?;
        let mut side = None;
        for point in points {
            let (u, _) = carrier.project(*point);
            let this = if u.abs() <= RAIL_PARAMETER {
                false
            } else if (u - 1.0).abs() <= RAIL_PARAMETER {
                true
            } else {
                return None;
            };
            if side.is_some_and(|side| side != this) {
                return None;
            }
            side = Some(this);
        }
        side
    }

    /// Signed offset of `point` from a support's closed-form carrier along
    /// its outward normal, with the carrier's closest point.
    fn support_offset(&self, support: FaceId, point: Point3) -> Option<(f64, Point3)> {
        let data = self.topo.face(support).ok()?;
        let sense = if data.is_reversed() { -1.0 } else { 1.0 };
        let (offset, foot) = match data.surface() {
            FaceSurface::Plane { normal, d } => {
                let length = normal.length();
                let unit = *normal * (1.0 / length);
                let height = unit.dot(Vec3::new(point.x(), point.y(), point.z())) - d / length;
                (height, point - unit * height)
            }
            FaceSurface::Cylinder(cylinder) => {
                let offset = radial(point - cylinder.origin(), cylinder.axis());
                let length = offset.length();
                if length <= EXACT_DISTANCE {
                    return None;
                }
                (
                    length - cylinder.radius(),
                    point - offset * ((length - cylinder.radius()) / length),
                )
            }
            FaceSurface::Sphere(sphere) => {
                let offset = point - sphere.center();
                let length = offset.length();
                if length <= EXACT_DISTANCE {
                    return None;
                }
                (
                    length - sphere.radius(),
                    point - offset * ((length - sphere.radius()) / length),
                )
            }
            FaceSurface::Torus(torus) => {
                let axis = torus.z_axis();
                let planar = radial(point - torus.center(), axis);
                let length = planar.length();
                if length <= EXACT_DISTANCE {
                    return None;
                }
                let spine = torus.center() + planar * (torus.major_radius() / length);
                let offset = point - spine;
                let distance = offset.length();
                if distance <= EXACT_DISTANCE {
                    return None;
                }
                (
                    distance - torus.minor_radius(),
                    point - offset * ((distance - torus.minor_radius()) / distance),
                )
            }
            FaceSurface::Cone(_) | FaceSurface::Nurbs(_) => return None,
        };
        Some((offset * sense, foot))
    }

    /// The ball radius of `face`'s section through `point`: the form's
    /// radius, or a variable-radius carrier's interpolated between the two
    /// stations either side of the point.
    fn radius_at(&self, face: FaceId, form: &Form, point: Point3) -> Option<f64> {
        let Form::Sampled { canal, .. } = form else {
            return Some(form.radius());
        };
        let sections = &canal.sections;
        if sections
            .iter()
            .all(|section| (section.radius - canal.radius).abs() <= 1e-6 * canal.radius)
        {
            return Some(canal.radius);
        }
        let (_, v) = self.carrier(face).ok()?.project(point);
        let after = sections.partition_point(|section| section.v < v);
        Some(match (after.checked_sub(1), sections.get(after)) {
            (Some(before), Some(next)) => {
                let (a, b) = (&sections[before], next);
                let fraction = if b.v > a.v {
                    ((v - a.v) / (b.v - a.v)).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                (b.radius - a.radius).mul_add(fraction, a.radius)
            }
            (None, Some(first)) => first.radius,
            (Some(last), None) => sections[last].radius,
            (None, None) => return None,
        })
    }

    /// Largest rolling-ball residual of `face`'s ball at `points` against a
    /// support: the centre's offset from `ball` (signed by convexity) and the
    /// distance from the centre's foot to the contact point.
    fn contact_residual(
        &self,
        face: FaceId,
        form: &Form,
        convex: bool,
        support: FaceId,
        points: &[Point3],
    ) -> Option<f64> {
        let mut residual = 0.0_f64;
        for point in points {
            let radius = self.radius_at(face, form, *point)?;
            let expected = if convex { -radius } else { radius };
            let centre = self.centre(face, form, *point)?;
            let (offset, foot) = self.support_offset(support, centre)?;
            residual = residual
                .max((offset - expected).abs())
                .max((foot - *point).length());
        }
        Some(residual)
    }

    fn convex(&self, face: FaceId, form: &Form) -> Result<Option<bool>, OperationsError> {
        match form {
            Form::Sampled { canal, .. } => return Ok(Some(canal.convex)),
            Form::Bounded { convex, .. } => return Ok(Some(*convex)),
            _ => {}
        }
        for edge in face_edges(self.topo, face)? {
            for point in self.sample_edge(edge)? {
                if let (Some(normal), Some(centre)) = (
                    effective_face_normal(self.topo, face, point),
                    self.centre(face, form, point),
                ) {
                    let side = (point - centre).dot(normal);
                    if side.abs() > 0.5 * form.radius() {
                        return Ok(Some(side > 0.0));
                    }
                }
            }
        }
        Ok(None)
    }

    #[allow(clippy::too_many_lines)]
    fn facts_of(&self, face: FaceId, form: Form) -> Result<Facts, OperationsError> {
        let Some(convex) = self.convex(face, &form)? else {
            return Ok(Facts {
                form,
                convex: false,
                links: Vec::new(),
                verdict: Err("its material side could not be measured".into()),
                deviation: 0.0,
            });
        };
        let mut links = Vec::new();
        let mut contacts = BTreeSet::new();
        let mut continuations = 0_usize;
        // Rails of a sampled carrier tangent to their support without a
        // rolling ball explaining the contact: a walked transition.
        let mut walked_rails = 0_usize;
        // Continuations into an exact band of the same radius.
        let mut exact_continuations = 0_usize;
        let mut verdict = Ok(());
        for (edge, other) in self.neighbours(face)? {
            let other_form = self.form(other)?;
            let tolerance = form.angle_tolerance().max(
                other_form
                    .as_ref()
                    .map_or(EXACT_ANGLE, Form::angle_tolerance),
            );
            let angle = self.edge_angle(edge, face, other)?;
            let tangent = angle.is_some_and(|angle| angle <= tolerance);
            let relation = if let Form::Bounded { .. } = form {
                // A neighbour its measurements do not prove may be bounded.
                let theirs = match &other_form {
                    Ok(Form::Sampled { .. }) | Err(Some(_)) => self.bounded(other)?.ok(),
                    Ok(theirs) => Some(theirs.clone()),
                    Err(None) => None,
                };
                bounded_relation(&form, other, theirs.as_ref(), tangent)
            } else if tangent {
                let points = self.sample_edge(edge)?;
                let distance = form
                    .distance_tolerance()
                    .max(other_form.as_ref().map_or(0.0, Form::distance_tolerance));
                let continues = other_form.as_ref().is_ok_and(|other_form| {
                    points.iter().all(|point| {
                        match (
                            self.radius_at(face, &form, *point),
                            self.radius_at(other, other_form, *point),
                            self.centre(face, &form, *point),
                            self.centre(other, other_form, *point),
                        ) {
                            (Some(r), Some(s), Some(a), Some(b)) => {
                                (r - s).abs() <= distance && (a - b).length() <= distance
                            }
                            _ => false,
                        }
                    })
                });
                if continues {
                    if matches!(other_form, Ok(Form::Cylinder { .. } | Form::Torus { .. })) {
                        exact_continuations += 1;
                    }
                    Relation::Continuation
                } else if self.generator(face, &form, &points)
                    && self
                        .contact_residual(face, &form, convex, other, &points)
                        .is_some_and(|residual| residual <= form.distance_tolerance())
                {
                    Relation::Contact
                } else if matches!(form, Form::Sampled { .. })
                    && angle.is_some_and(|angle| angle <= WALKED_ANGLE)
                    && self.rail_side(face, &points).is_some()
                {
                    walked_rails += 1;
                    Relation::Contact
                } else if other_form
                    .as_ref()
                    .is_ok_and(|other_form| self.generator(other, other_form, &points))
                {
                    Relation::RiddenBy
                } else {
                    Relation::Foreign
                }
            } else {
                Relation::End
            };
            match relation {
                Relation::Contact => {
                    contacts.insert(other);
                }
                Relation::Continuation => continuations += 1,
                Relation::Foreign if verdict.is_ok() => {
                    verdict = Err(format!(
                        "its tangent edge {} with face {} is neither a rolling contact nor a continuation",
                        edge.index(),
                        other.index()
                    ));
                }
                Relation::RiddenBy | Relation::End | Relation::Foreign => {}
            }
            links.push(Link {
                edge,
                other,
                relation,
                angle,
            });
        }
        if verdict.is_ok() {
            let enough =
                contacts.len() >= 2 || (matches!(form, Form::Sphere { .. }) && continuations >= 2);
            if !enough {
                verdict = Err(format!(
                    "it rolls on {} distinct supports and continues into {continuations} blends",
                    contacts.len()
                ));
            }
        }
        // A band rounds the edge its supports meet in. A cylinder strip
        // whose supports never meet rounded none: it is a wall the bands
        // either side of it roll on (a boss wall between two seam fillets),
        // which reads as a rolling contact from both sides.
        if verdict.is_ok()
            && let Form::Cylinder { axis, radius, .. } = &form
            && self.rounds_no_edge(face, *axis, *radius, &contacts)?
        {
            verdict = Err(format!(
                "the {} supports it is tangent to never meet, so it rounds no edge of theirs",
                contacts.len()
            ));
        }
        // A walked transition is a member only as the continuation of an
        // exact band at its radius (the band it was walked from); it is then
        // removed whole, and its deviation is reported, not bounded.
        let walked = walked_rails > 0;
        if verdict.is_ok() && walked && exact_continuations == 0 {
            verdict = Err(format!(
                "{walked_rails} of its rails are tangent without a rolling-ball contact and it continues no exact band"
            ));
        }
        let mut deviation = if let Form::Bounded { bound, .. } = &form {
            *bound
        } else {
            0.0
        };
        if verdict.is_ok()
            && let Form::Sampled { canal, .. } = &form
        {
            match self.sampled_deviation(face, canal, &links) {
                Ok(measured) => {
                    deviation = measured;
                    let limit = form.distance_tolerance();
                    if measured > limit && !walked {
                        verdict = Err(format!(
                            "its sections deviate {measured:.3e} from the rolling-ball closed form (limit {limit:.3e})"
                        ));
                    }
                }
                Err(reason) => verdict = Err(reason),
            }
        }
        Ok(Facts {
            form,
            convex,
            links,
            verdict,
            deviation,
        })
    }

    /// Whether the supports a cylinder strip of `radius` along `axis` is
    /// tangent to can have met in no edge it rounded: each a plane or
    /// cylinder along that axis, and every two of them [`sharp::clear`] of
    /// each other at each of the strip's vertices. Each pair is read in the
    /// frame of the vertex ([`Carrier::local`]), so a carrier stored far
    /// along an axis that drifts within [`EXACT_ANGLE`] is placed where the
    /// strip is, not where its origin happens to be. Any other support, or
    /// a pair that is not clear at some vertex, leaves the strip a band as
    /// before.
    ///
    /// Clear means certainly clear: by more than everything the stored
    /// surfaces leave open. Each support was proven tangent to the strip
    /// only to the strip's exact-form tolerance, so it may sit that far from
    /// where the strip puts it (twice, for a pair); each is itself an exact
    /// form only to its own tolerance, and tangent only to [`EXACT_ANGLE`],
    /// which turns its axis about the contact by that angle times its
    /// radius; and the pair is read in place, within the linear tolerance
    /// the placement envelope keeps every rounding under. The margin is the
    /// same wherever the part lies. A pair nearer than that is not called
    /// clear, and the strip keeps its old reading (a refusal).
    fn rounds_no_edge(
        &self,
        face: FaceId,
        axis: Vec3,
        radius: f64,
        contacts: &BTreeSet<FaceId>,
    ) -> Result<bool, OperationsError> {
        if contacts.len() < 2 {
            return Ok(false);
        }
        let mut carriers = Vec::with_capacity(contacts.len());
        let mut widest = 1.0_f64;
        for contact in contacts {
            let Some(carrier) = Carrier::of(self.topo.face(*contact)?.surface()) else {
                return Ok(false);
            };
            let along = match carrier {
                Carrier::Plane { normal, .. } => normal.dot(axis).abs() <= EXACT_ANGLE,
                Carrier::Cylinder {
                    axis: other,
                    radius,
                    ..
                } => {
                    widest = widest.max(radius);
                    other.cross(axis).length() <= EXACT_ANGLE
                }
                Carrier::Sphere { .. } => false,
            };
            if !along {
                return Ok(false);
            }
            carriers.push(carrier);
        }
        let margin = 2.0 * EXACT_DISTANCE * radius.max(1.0)
            + 2.0 * (EXACT_DISTANCE + EXACT_ANGLE) * widest
            + 16.0 * sharp::budget();
        let mut stations = Vec::new();
        for edge in face_edges(self.topo, face)? {
            let data = self.topo.edge(edge)?;
            for vertex in [data.start(), data.end()] {
                stations.push(self.topo.vertex(vertex)?.point());
            }
        }
        Ok(!stations.is_empty()
            && stations.iter().all(|station| {
                carriers.iter().enumerate().all(|(index, first)| {
                    carriers[index + 1..].iter().all(|second| {
                        sharp::clear(first.local(*station), second.local(*station), margin)
                    })
                })
            }))
    }

    /// Measured deviation of a sampled carrier from the rolling-ball closed
    /// form: each stored section's centre at the ball radius from the support
    /// its rail lies on with its foot at the section end, the interpolated
    /// centre path between stations likewise, and the surface between
    /// stations on the interpolated ball.
    fn sampled_deviation(
        &self,
        face: FaceId,
        canal: &SampledCanal,
        links: &[Link],
    ) -> Result<f64, String> {
        // Each section at its own radius: one common radius, or a variable
        // carrier's (an unequal boss corner's evolving ball).
        let signed = |radius: f64| if canal.convex { -radius } else { radius };
        let mut rails: [Vec<FaceId>; 2] = [Vec::new(), Vec::new()];
        for link in links
            .iter()
            .filter(|link| link.relation == Relation::Contact)
        {
            let points = self
                .sample_edge(link.edge)
                .map_err(|error| error.to_string())?;
            let side = self
                .rail_side(face, &points)
                .ok_or_else(|| format!("contact edge {} is not a rail", link.edge.index()))?;
            rails[usize::from(side)].push(link.other);
        }
        if rails.iter().any(Vec::is_empty) {
            return Err("a rail of the sampled carrier has no rolling support".into());
        }
        let data = self.topo.face(face).map_err(|error| error.to_string())?;
        let FaceSurface::Nurbs(surface) = data.surface() else {
            return Err("sampled carrier lost its surface".into());
        };
        // The support a section end touches is the rail support nearest it.
        let residual =
            |centre: Point3, expected: f64, contact: Option<Point3>, side: usize| -> Option<f64> {
                rails[side]
                    .iter()
                    .filter_map(|support| {
                        let (offset, foot) = self.support_offset(*support, centre)?;
                        let at = contact.map_or(0.0, |contact| (foot - contact).length());
                        Some((offset - expected).abs().max(at))
                    })
                    .min_by(f64::total_cmp)
            };
        let mut deviation = 0.0_f64;
        for section in &canal.sections {
            for (side, contact) in [(0, section.start), (1, section.end)] {
                let value = residual(section.centre, signed(section.radius), Some(contact), side)
                    .ok_or_else(|| "a section's support has no closed form".to_string())?;
                deviation = deviation.max(value);
            }
        }
        for pair in canal.sections.windows(2) {
            let v = 0.5 * (pair[0].v + pair[1].v);
            let radius = 0.5 * (pair[0].radius + pair[1].radius);
            let probe = surface.evaluate(0.5, v);
            let centre = self
                .carrier(face)?
                .section_centre(probe)
                .map_err(|error| error.to_string())?;
            for side in 0..2 {
                let value = residual(centre, signed(radius), None, side)
                    .ok_or_else(|| "a section's support has no closed form".to_string())?;
                deviation = deviation.max(value);
            }
            for step in 0..=4_u32 {
                let point = surface.evaluate(f64::from(step) / 4.0, v);
                deviation = deviation.max(((point - centre).length() - radius).abs());
            }
        }
        Ok(deviation)
    }

    /// The face's facts when it is a proven blend.
    fn member_facts(&mut self, face: FaceId) -> Result<Option<Facts>, OperationsError> {
        Ok(match self.entry(face)? {
            Entry::Shaped(facts) if facts.verdict.is_ok() => Some(*facts),
            Entry::Shaped(_) | Entry::Plain | Entry::Freeform(_) => None,
        })
    }

    fn unrecognized(&mut self, face: FaceId) -> Result<OperationsError, OperationsError> {
        let reason = match self.entry(face)? {
            Entry::Freeform(reason) => {
                format!("a freeform face outside the circular-section family ({reason})")
            }
            Entry::Shaped(facts) => facts
                .verdict
                .err()
                .unwrap_or_else(|| "it is not a blend".into()),
            Entry::Plain => "it carries no rolling-ball radius".into(),
        };
        Ok(BlendClusterError::UnrecognizedMember {
            face: face.index(),
            reason,
        }
        .into())
    }

    /// Whether a non-member neighbour must be refused because it is tangent
    /// to the group yet blend-shaped and unproven.
    fn refuses_tangent(&mut self, face: FaceId) -> Result<bool, OperationsError> {
        Ok(match self.entry(face)? {
            Entry::Freeform(_) => true,
            Entry::Shaped(facts) => {
                matches!(facts.form, Form::Sampled { .. } | Form::Bounded { .. })
            }
            Entry::Plain => false,
        })
    }

    /// The members the group starts from.
    fn start(&mut self, seed: FaceId) -> Result<Vec<FaceId>, OperationsError> {
        if self.member_facts(seed)?.is_some() {
            return Ok(vec![seed]);
        }
        if self.refuses_tangent(seed)? {
            // A freeform or sampled seed that is not a proven blend: refuse
            // only when it is tangent to a neighbour (it might be a blend we
            // cannot prove); otherwise it is an ordinary freeform support.
            for (edge, other) in self.neighbours(seed)? {
                if self
                    .edge_angle(edge, seed, other)?
                    .is_some_and(|angle| angle <= TANGENT_SCREEN)
                {
                    return Err(self.unrecognized(seed)?);
                }
            }
        }
        let mut start = Vec::new();
        for (edge, other) in self.neighbours(seed)? {
            if let Some(facts) = self.member_facts(other)? {
                if facts
                    .links
                    .iter()
                    .any(|link| link.edge == edge && link.relation == Relation::Contact)
                {
                    start.push(other);
                }
            } else {
                let tangent = self
                    .edge_angle(edge, seed, other)?
                    .is_some_and(|angle| angle <= TANGENT_SCREEN);
                if tangent && self.refuses_tangent(other)? {
                    return Err(self.unrecognized(other)?);
                }
            }
        }
        if start.is_empty() {
            return Err(BlendClusterError::NoDependentBlends { seed: seed.index() }.into());
        }
        start.compact_sort_unstable_by_key(|face| face.index());
        start.dedup();
        Ok(start)
    }

    /// Close the group over every blend sharing an edge with a member.
    fn close(&mut self, start: Vec<FaceId>) -> Result<BTreeSet<FaceId>, OperationsError> {
        let mut members: BTreeSet<FaceId> = start.iter().copied().collect_btree_set();
        let mut queue: VecDeque<FaceId> = start.into();
        while let Some(face) = queue.pop_front() {
            let Some(facts) = self.member_facts(face)? else {
                return Err(self.unrecognized(face)?);
            };
            for link in &facts.links {
                let other_member = self.member_facts(link.other)?.is_some();
                match link.relation {
                    Relation::Continuation | Relation::RiddenBy if !other_member => {
                        return Err(self.unrecognized(link.other)?);
                    }
                    Relation::Contact | Relation::End if !other_member => {
                        let tangent = link.angle.is_some_and(|angle| angle <= TANGENT_SCREEN);
                        if tangent && self.refuses_tangent(link.other)? {
                            return Err(self.unrecognized(link.other)?);
                        }
                    }
                    _ => {}
                }
                if other_member && members.insert(link.other) {
                    queue.push_back(link.other);
                }
            }
        }
        Ok(members)
    }
}

/// [`crate::blend_face`]'s reading of `face` as a bounded form, or why it
/// does not read.
#[cfg(not(target_arch = "wasm32"))]
fn bounded_read(
    topo: &Topology,
    solid: SolidId,
    adjacency: &AdjacencyIndex,
    face: FaceId,
) -> Result<Result<Form, String>, OperationsError> {
    Ok(
        match crate::blend_face::read_face_memo(topo, solid, adjacency, face)? {
            Ok(reading) => {
                let mut supports = reading.supports.clone();
                for side in &mut supports {
                    side.compact_sort_unstable_by_key(|face| face.index());
                }
                Ok(Form::Bounded {
                    radius: reading.radius,
                    supports,
                    convex: reading.convex,
                    bound: reading.bound(),
                    tier: reading.tier,
                })
            }
            Err(refusal) => Err(refusal.to_string()),
        },
    )
}

/// Bounded reads are native only: the browser kernel has no budget for the
/// certificates' code (about 38 KiB gzip) nor their seconds on a large
/// imported band, so there a face no exact or measured read proves stays
/// unrecognized, failing closed as before.
#[cfg(target_arch = "wasm32")]
#[allow(clippy::unnecessary_wraps)] // Matches the native `bounded_read` signature.
fn bounded_read(
    _topo: &Topology,
    _solid: SolidId,
    _adjacency: &AdjacencyIndex,
    _face: FaceId,
) -> Result<Result<Form, String>, OperationsError> {
    Ok(Err("bounded reads are not in the browser kernel".into()))
}

/// How a bounded face meets neighbour `other` (whose form is `other_form`)
/// across an edge, `tangent` or not: it rolls on the faces its rails were
/// certified on; it continues only into another bounded face of the same
/// supports whose radius lies within the two bounds; any other tangent edge
/// no rolling ball explains.
fn bounded_relation(
    form: &Form,
    other: FaceId,
    other_form: Option<&Form>,
    tangent: bool,
) -> Relation {
    let Form::Bounded {
        radius,
        supports,
        bound,
        ..
    } = form
    else {
        return Relation::Foreign;
    };
    if supports.iter().flatten().any(|support| *support == other) {
        return Relation::Contact;
    }
    if !tangent {
        return Relation::End;
    }
    match other_form {
        Some(Form::Bounded {
            radius: theirs,
            supports: their_supports,
            bound: their_bound,
            ..
        }) if (radius - theirs).abs() <= bound + their_bound && {
            let mut ours: Vec<FaceId> = supports.iter().flatten().copied().collect();
            let mut theirs: Vec<FaceId> = their_supports.iter().flatten().copied().collect();
            ours.compact_sort_unstable_by_key(|face| face.index());
            theirs.compact_sort_unstable_by_key(|face| face.index());
            ours.dedup();
            theirs.dedup();
            ours == theirs
        } =>
        {
            Relation::Continuation
        }
        _ => Relation::Foreign,
    }
}

/// Largest turn of the section plane between neighbouring stored stations.
fn station_turn(canal: &SampledCanal) -> f64 {
    let normal = |section: &remus_blend::cap_reblend::SampledSection| {
        (section.start - section.centre)
            .cross(section.end - section.centre)
            .normalize()
            .ok()
    };
    canal
        .sections
        .windows(2)
        .filter_map(|pair| {
            let (a, b) = (normal(&pair[0])?, normal(&pair[1])?);
            Some(a.cross(b).length().atan2(a.dot(b)))
        })
        .fold(0.0, f64::max)
}

fn frame(axis: Vec3) -> (Vec3, Vec3) {
    let seed = if axis.x().abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let x = radial(seed, axis);
    let x = x * (1.0 / x.length());
    (x, axis.cross(x))
}

// ---------------------------------------------------------------------------
// Assembly: members, sharp features, re-blend order.

struct Draft {
    faces: Vec<FaceId>,
    form: Form,
    /// The sampled carrier of a walked transition merged into an exact band:
    /// what the member reports, so its deviation is not hidden.
    walked: Option<Form>,
    convex: bool,
    supports: BTreeSet<FaceId>,
    neighbours: BTreeSet<FaceId>,
    /// Neighbours the member rolls on or continues into.
    linked: BTreeSet<FaceId>,
    contact_angle: f64,
    deviation: f64,
}

/// Refuse a solid any of whose stored numbers (vertex positions, edge curve
/// centres, radii and control points, face carrier origins, offsets, radii,
/// normals and axes) lies outside the placement [`sharp::envelope`], before
/// anything is read from it. Inside it, every rounding the recognition and
/// assembly bounds carry is at most a sixteenth of the linear tolerance.
pub(super) fn within_envelope(
    topo: &Topology,
    solid: SolidId,
    seed: FaceId,
) -> Result<(), OperationsError> {
    let refuse = |face: FaceId, what: String| {
        no_sharp(
            crate::RefusalKind::Unsupported,
            face,
            format!("{what}: the group is outside the placement envelope"),
        )
    };
    for face in solid_faces(topo, solid)? {
        if let Some(reason) = sharp::surface_outside(topo.face(face)?.surface()) {
            return Err(refuse(face, format!("face {}: {reason}", face.index())));
        }
    }
    for edge in solid_edges(topo, solid)? {
        if let Some(reason) = sharp::curve_outside(topo.edge(edge)?.curve()) {
            return Err(refuse(seed, format!("edge {}: {reason}", edge.index())));
        }
    }
    for vertex in solid_vertices(topo, solid)? {
        if !sharp::point_within(topo.vertex(vertex)?.point()) {
            return Err(refuse(
                seed,
                format!("vertex {} lies past it", vertex.index()),
            ));
        }
    }
    Ok(())
}

/// A predicted or sampled point outside the placement [`sharp::envelope`]
/// (a section meeting a third face far away) is refused, never read.
fn point_in_envelope(point: Point3, face: FaceId) -> Result<Point3, OperationsError> {
    if sharp::point_within(point) {
        Ok(point)
    } else {
        Err(no_sharp(
            crate::RefusalKind::Unsupported,
            face,
            "a point it reads lies outside the placement envelope",
        ))
    }
}

fn no_sharp(kind: crate::RefusalKind, face: FaceId, reason: impl Into<String>) -> OperationsError {
    BlendClusterError::NoSharpForm {
        kind,
        face: face.index(),
        reason: reason.into(),
    }
    .into()
}

/// Whether `face` is the planar ledge of a two-stripe corner: the
/// rolling-ball engine's corner where two stripes meet and the third edge
/// stays sharp. The ball's `patch` (`ball` its centre and radius) ends on
/// the great circle in the plane across that edge, and the ledge fills that
/// plane back to the point where the edge resumes. Qualified exactly:
///
/// - a plane through the ball's centre, with no inner wire, bounded by three
///   edges;
/// - one of them is a great-circle arc of the ball shared with the patch;
/// - the other two are straight, each shared with a different planar root
///   support of the corner (`roots`);
/// - the corner's `sharp` vertex lies square above the ledge vertex between
///   the straight edges, on the ledge's outer side: the sharp edge between
///   the two supports runs from that vertex across the ledge to the corner.
///
/// The tolerance is set by the ball (the corner's own feature), with the
/// rounding of reading these closed forms in place, never by the part's
/// size or where it lies (#2164, #2167).
fn is_corner_ledge(
    topo: &Topology,
    adjacency: &AdjacencyIndex,
    face: FaceId,
    patch: &[FaceId],
    (center, radius): (Point3, f64),
    roots: &BTreeSet<FaceId>,
    sharp: Point3,
) -> Result<bool, OperationsError> {
    let data = topo.face(face)?;
    let (FaceSurface::Plane { normal, d }, Some(outward)) =
        (data.surface(), data.effective_plane_normal())
    else {
        return Ok(false);
    };
    if !data.inner_wires().is_empty() {
        return Ok(false);
    }
    // Set by the ball and the rounding of reading these closed forms in
    // place, never by the part's size or where it lies (#2164, #2167).
    let tolerance = EXACT_DISTANCE * radius.max(1.0) + 4.0 * sharp::placement_rounding(center);
    if (crate::dot_normal_point(*normal, center) - d).abs() > tolerance * normal.length() {
        return Ok(false);
    }
    let boundary = topo.wire(data.outer_wire())?.edges();
    if boundary.len() != 3 {
        return Ok(false);
    }
    let mut arc = false;
    let mut straight = Vec::with_capacity(2);
    for oriented in boundary {
        let edge = topo.edge(oriented.edge())?;
        let [other] = adjacency
            .faces_for_edge(oriented.edge())
            .iter()
            .copied()
            .filter(|&other| other != face)
            .collect::<Vec<_>>()[..]
        else {
            return Ok(false);
        };
        match edge.curve() {
            EdgeCurve::Circle(circle) => {
                if arc
                    || !patch.contains(&other)
                    || (circle.center() - center).length() > tolerance
                    || (circle.radius() - radius).abs() > tolerance
                {
                    return Ok(false);
                }
                arc = true;
            }
            EdgeCurve::Line => {
                if !roots.contains(&other)
                    || !matches!(topo.face(other)?.surface(), FaceSurface::Plane { .. })
                {
                    return Ok(false);
                }
                straight.push((other, [edge.start(), edge.end()]));
            }
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Ok(false),
        }
    }
    let [(first, first_ends), (second, second_ends)] = straight[..] else {
        return Ok(false);
    };
    if !arc || first == second {
        return Ok(false);
    }
    let Some(foot) = first_ends
        .into_iter()
        .find(|vertex| second_ends.contains(vertex))
    else {
        return Ok(false);
    };
    let rise = sharp - topo.vertex(foot)?.point();
    Ok(outward.dot(rise) > tolerance && outward.cross(rise).length() <= tolerance)
}

/// A predicted end of a band's sharp edge: the point, the bound on its
/// distance from its exact position, the corner member that collapses onto
/// it, and the faces it lies on.
type PredictedEnd = (Point3, f64, Option<usize>, BTreeSet<FaceId>);

#[allow(clippy::too_many_lines)]
fn assemble(
    recognizer: &mut Recognizer<'_>,
    seed: FaceId,
    faces: &BTreeSet<FaceId>,
) -> Result<(BlendCluster, SharpErrors), OperationsError> {
    let topo = recognizer.topo;
    let mut facts = BTreeMap::new();
    for &face in faces {
        let Some(found) = recognizer.member_facts(face)? else {
            return Err(recognizer.unrecognized(face)?);
        };
        facts.insert(face, found);
    }

    // Split bands: faces of one exact carrier joined by a continuation edge.
    let mut owner: BTreeMap<FaceId, FaceId> =
        faces.iter().map(|face| (*face, *face)).collect_entity_map();
    let find = |owner: &BTreeMap<FaceId, FaceId>, mut face: FaceId| {
        while owner[&face] != face {
            face = owner[&face];
        }
        face
    };
    // A walked transition continuing a band between the same two non-member
    // supports is part of that band: it replaces the same sharp edge.
    let face_roots = |fact: &Facts| -> BTreeSet<FaceId> {
        fact.links
            .iter()
            .filter(|link| link.relation == Relation::Contact && !faces.contains(&link.other))
            .map(|link| link.other)
            .collect_btree_set()
    };
    for (&face, fact) in &facts {
        for link in &fact.links {
            if link.relation == Relation::Continuation
                && let Some(other) = facts.get(&link.other)
                && (fact.form.same_carrier(&other.form) || {
                    let roots = face_roots(fact);
                    roots.len() == 2 && roots == face_roots(other)
                })
            {
                let (a, b) = (find(&owner, face), find(&owner, link.other));
                if a != b {
                    owner.insert(a.max(b), a.min(b));
                }
            }
        }
    }
    let mut groups: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for &face in faces {
        groups.entry(find(&owner, face)).or_default().push(face);
    }
    let mut drafts = Vec::new();
    let mut member_of = BTreeMap::new();
    for (root, group) in groups {
        // The band's carrier is an exact face's where it has one; a band
        // with any face read only within a bound is bounded, whatever else
        // it holds.
        let first = group
            .iter()
            .map(|face| &facts[face])
            .find(|fact| matches!(fact.form, Form::Bounded { .. }))
            .or_else(|| {
                group
                    .iter()
                    .map(|face| &facts[face])
                    .find(|fact| !matches!(fact.form, Form::Sampled { .. }))
            })
            .unwrap_or_else(|| &facts[&root]);
        let walked = group
            .iter()
            .map(|face| &facts[face].form)
            .find(|form| matches!(form, Form::Sampled { .. }))
            .filter(|_| !matches!(first.form, Form::Sampled { .. } | Form::Bounded { .. }))
            .cloned();
        let mut draft = Draft {
            faces: group.clone(),
            form: first.form.clone(),
            walked,
            convex: first.convex,
            supports: BTreeSet::new(),
            neighbours: BTreeSet::new(),
            linked: BTreeSet::new(),
            contact_angle: 0.0,
            deviation: 0.0,
        };
        for face in &group {
            let fact = &facts[face];
            if fact.convex != draft.convex {
                return Err(no_sharp(
                    crate::RefusalKind::Unproven,
                    *face,
                    "faces of one band round opposite sides",
                ));
            }
            draft.deviation = draft.deviation.max(fact.deviation);
            for link in &fact.links {
                if group.contains(&link.other) {
                    continue;
                }
                if matches!(
                    link.relation,
                    Relation::Contact | Relation::Continuation | Relation::RiddenBy
                ) {
                    draft.contact_angle = draft.contact_angle.max(link.angle.unwrap_or(0.0));
                }
                if link.relation == Relation::Contact {
                    draft.supports.insert(link.other);
                }
                if matches!(link.relation, Relation::Contact | Relation::Continuation) {
                    draft.linked.insert(link.other);
                }
                draft.neighbours.insert(link.other);
            }
        }
        for face in &group {
            member_of.insert(*face, drafts.len());
        }
        drafts.push(draft);
    }

    let roots = |draft: &Draft| -> BTreeSet<FaceId> {
        draft
            .supports
            .iter()
            .copied()
            .filter(|face| !member_of.contains_key(face))
            .collect_btree_set()
    };
    let mut supports = BTreeSet::new();
    let mut boundary = BTreeSet::new();
    for draft in &drafts {
        supports.extend(roots(draft));
        for neighbour in &draft.neighbours {
            if !member_of.contains_key(neighbour) {
                boundary.insert(*neighbour);
            }
        }
    }
    let mut boundary: BTreeSet<FaceId> =
        boundary.difference(&supports).copied().collect_btree_set();

    // Roots a corner (or any member) collapses onto, widened by the roots of
    // the members it rolls on or continues into.
    let expanded = |index: usize| -> BTreeSet<FaceId> {
        let draft = &drafts[index];
        let mut result = roots(draft);
        for neighbour in &draft.linked {
            if let Some(&other) = member_of.get(neighbour)
                && other != index
            {
                result.extend(roots(&drafts[other]));
            }
        }
        result
    };

    let mut vertices: Vec<SharpVertex> = Vec::new();
    // The bound on each vertex's distance from its exact position: the
    // largest of the predictions joined into it.
    let mut vertex_errors: Vec<f64> = Vec::new();
    // The weld radius of each vertex: the largest of the predictions
    // joined into it ([`sharp_weld`], set by the band that predicted it).
    let mut vertex_welds: Vec<f64> = Vec::new();
    // A prediction joins an earlier one only when the two are one point to
    // the linear tolerance and their certified bounds (`sharp_join`).
    // Nearer than the larger of their weld radii (set by the bands that
    // predicted them, #2164) but farther apart than that, they may be two
    // vertices of the part, so the prediction is refused (`None`) rather
    // than welded.
    let mut add_vertex = |point: Point3,
                          (error, weld): (f64, f64),
                          on: &BTreeSet<FaceId>,
                          corner: Option<usize>|
     -> Option<usize> {
        let nearest = vertices
            .iter()
            .enumerate()
            .map(|(index, vertex)| (index, (vertex.point - point).length()))
            .filter(|&(index, gap)| gap <= weld.max(vertex_welds[index]))
            .min_by(|a, b| a.1.total_cmp(&b.1));
        let index = if let Some((index, gap)) = nearest {
            if gap > sharp_join(vertex_errors[index], error) {
                return None;
            }
            vertex_errors[index] = vertex_errors[index].max(error);
            vertex_welds[index] = vertex_welds[index].max(weld);
            index
        } else {
            vertices.push(SharpVertex {
                point,
                faces: Vec::new(),
                corners: Vec::new(),
            });
            vertex_errors.push(error);
            vertex_welds.push(weld);
            vertices.len() - 1
        };
        let vertex = &mut vertices[index];
        for face in on {
            if !vertex.faces.contains(face) {
                vertex.faces.push(*face);
            }
        }
        if let Some(corner) = corner
            && !vertex.corners.contains(&corner)
        {
            vertex.corners.push(corner);
        }
        Some(index)
    };

    let mut members = Vec::with_capacity(drafts.len());
    let mut sharp_edges = Vec::new();
    let mut edge_errors = Vec::new();
    let mut corner_vertex: BTreeMap<usize, usize> = BTreeMap::new();
    for (index, draft) in drafts.iter().enumerate() {
        let face = draft.faces[0];
        let root = roots(draft);
        match root.len() {
            2 => {}
            0 | 1 => continue,
            count => {
                return Err(no_sharp(
                    crate::RefusalKind::Unsupported,
                    face,
                    format!("the band rolls on {count} non-blend supports"),
                ));
            }
        }
        let pair: Vec<FaceId> = root.iter().copied().collect();
        let carrier = |support: FaceId| -> Result<Carrier, OperationsError> {
            Carrier::of(topo.face(support)?.surface()).ok_or_else(|| {
                no_sharp(
                    crate::RefusalKind::Unsupported,
                    face,
                    format!("support {} has no closed-form carrier", support.index()),
                )
            })
        };
        let (first, second) = (carrier(pair[0])?, carrier(pair[1])?);
        let reference = point_in_envelope(band_reference(recognizer, &draft.faces, &facts)?, face)?;
        // The section, in the local frame at `anchor`, and its conditioned
        // bound. Everything below is computed in that frame, so its own
        // arithmetic rounds at the scale of the band and its neighbours, and
        // only moving a result back into place rounds at the scale of where
        // the part lies ([`sharp::placement_rounding`], #2165).
        //
        // A chamfer stripe's sharp edge is the section recognition certified,
        // in the frame it was certified in. Its branch is checked once more
        // at this reference, and any disagreement (another support pair,
        // another branch, a margin rounding could flip) is a refusal, never
        // a recomputed edge.
        let (anchor, section, bound) = if let Form::Chamfer {
            supports,
            anchor,
            branch,
            ..
        } = draft.form
        {
            let (section, bound) = certified_chamfer_section(
                first,
                second,
                &pair,
                (supports, anchor, branch),
                reference,
            )
            .map_err(|reason| no_sharp(crate::RefusalKind::Unproven, face, reason))?;
            (anchor, section, bound)
        } else {
            let placed = sharp::placed(first.local(reference), second.local(reference), LOCAL)
                .map_err(|reason| no_sharp(crate::RefusalKind::Unproven, face, reason))?;
            (reference, placed.section, placed.bound)
        };
        let midpoint = section
            .projected(local(reference, anchor), bound.error)
            .map(|point| placed_back(point, anchor))
            .map_err(|reason| no_sharp(crate::RefusalKind::Unproven, face, reason))?;
        // Ends: every neighbour that is not one of the two roots names the
        // third face(s) the sharp edge runs into.
        let mut ends: Vec<PredictedEnd> = Vec::new();
        for neighbour in &draft.neighbours {
            if root.contains(neighbour) {
                continue;
            }
            let (thirds, corner) = match member_of.get(neighbour) {
                Some(&other) => {
                    let mut thirds = expanded(other);
                    for face in &root {
                        thirds.remove(face);
                    }
                    let corner = (roots(&drafts[other]).len() < 2).then_some(other);
                    (thirds, corner)
                }
                None if supports.contains(neighbour) || boundary.contains(neighbour) => {
                    (std::iter::once(*neighbour).collect_btree_set(), None)
                }
                None => continue,
            };
            if thirds.is_empty() {
                continue;
            }
            let near = local(
                point_in_envelope(
                    shared_reference(recognizer, &draft.faces, *neighbour)?,
                    face,
                )?,
                anchor,
            );
            let meet_thirds =
                |thirds: &BTreeSet<FaceId>| -> Result<Vec<PredictedEnd>, OperationsError> {
                    let mut found = Vec::with_capacity(thirds.len());
                    for &third in thirds {
                        let third_carrier = carrier(third)?.local(anchor);
                        let (points, met) = sharp::meet_placed(section, bound, third_carrier)
                            .map_err(|reason| {
                                no_sharp(crate::RefusalKind::Unproven, face, reason)
                            })?;
                        let Some(point) = points
                            .iter()
                            .copied()
                            .min_by(|a, b| (*a - near).length().total_cmp(&(*b - near).length()))
                        else {
                            return Err(no_sharp(
                                crate::RefusalKind::Unproven,
                                face,
                                format!("its sharp edge misses face {}", third.index()),
                            ));
                        };
                        // The meeting nearest the band must stay nearest whatever
                        // the rounding of the points compared.
                        let best = (point - near).length();
                        if points.iter().any(|other| {
                            *other != point && (*other - near).length() - best <= 2.0 * met.error
                        }) {
                            return Err(no_sharp(
                                crate::RefusalKind::Unproven,
                                face,
                                format!(
                                    "its sharp edge meets face {} at two points the rounding cannot order",
                                    third.index()
                                ),
                            ));
                        }
                        let point = point_in_envelope(placed_back(point, anchor), face)?;
                        let error = met.error + sharp::placement_rounding(point);
                        let mut on: BTreeSet<FaceId> = root.clone();
                        on.insert(third);
                        found.push((point, error, corner, on));
                    }
                    Ok(found)
                };
            let found = match meet_thirds(&thirds) {
                Ok(found) => found,
                // A neighbour member that is one face over several corners
                // (a band refit whole together with the corners at both its
                // ends, #2298) links members at its far end too, and their
                // roots can be faces this sharp edge never reaches. The
                // ends are read again without the faces the sharp edge
                // certainly misses (`sharp::misses`, a coarse margin; never
                // a face it meets or comes near), and only when exactly one
                // face is left: the face the edge ends on contains that end,
                // so it is never missed, and with one face left it is that
                // face, and no other face is added to the end's vertex.
                // Taken only when the full reading refuses, so every group
                // that reading answers reads as before, and its refusal
                // stands whenever this one does not answer.
                Err(error) => {
                    let axial = sharp::has_exact_axis(section, [first, second]);
                    let mut reachable = BTreeSet::new();
                    for &third in &thirds {
                        if !sharp::misses(section, bound, carrier(third)?.local(anchor), axial) {
                            reachable.insert(third);
                        }
                    }
                    if reachable.len() != 1 || reachable.len() == thirds.len() {
                        return Err(error);
                    }
                    meet_thirds(&reachable).map_err(|_| error)?
                }
            };
            ends.extend(found);
        }
        let mut distinct: Vec<usize> = Vec::new();
        let mut distinct_points: Vec<Point3> = Vec::new();
        let weld = sharp_weld(draft.form.radius());
        for (point, error, corner, on) in &ends {
            let vertex = add_vertex(*point, (*error, weld), on, *corner).ok_or_else(|| {
                no_sharp(
                    crate::RefusalKind::Unproven,
                    face,
                    "two of its predicted sharp vertices are within the weld but not one point",
                )
            })?;
            if let Some(corner) = corner {
                match corner_vertex.get(corner) {
                    Some(existing) if *existing != vertex => {
                        return Err(no_sharp(
                            crate::RefusalKind::Unproven,
                            drafts[*corner].faces[0],
                            "the corner collapses to two different sharp vertices",
                        ));
                    }
                    _ => {
                        corner_vertex.insert(*corner, vertex);
                    }
                }
            }
            if !distinct.contains(&vertex) {
                distinct.push(vertex);
                distinct_points.push(*point);
            }
        }
        // The section in place, and the bound on its distance from the
        // exact one there: its own bound plus moving its point back.
        let section = section.moved(anchor - LOCAL);
        let section_error = bound.error
            + sharp::placement_rounding(match section {
                Section::Line { point, .. } => point,
                Section::Circle { center, .. } => center,
            });
        let midpoint = match (distinct_points.as_slice(), section) {
            ([a, b], Section::Line { .. }) => *a + (*b - *a) * 0.5,
            ([a, b], Section::Circle { .. }) => {
                let samples = band_samples(recognizer, &draft.faces, &facts)?;
                arc_midpoint(section, *a, *b, &samples, section_error)
                    .map_err(|reason| no_sharp(crate::RefusalKind::Unproven, face, reason))?
            }
            _ => midpoint,
        };
        let ends = match (distinct.as_slice(), section) {
            ([a, b], _) => Some([*a, *b]),
            ([], Section::Circle { .. }) => None,
            (found, _) => {
                return Err(no_sharp(
                    crate::RefusalKind::Unproven,
                    face,
                    format!("its sharp edge has {} predicted ends", found.len()),
                ));
            }
        };
        members.push((index, MemberSharp::Edge(sharp_edges.len())));
        sharp_edges.push(SharpEdge {
            member: index,
            supports: [pair[0], pair[1]],
            carrier: match section {
                Section::Line { point, direction } => SharpCarrier::Line { point, direction },
                Section::Circle {
                    center,
                    axis,
                    radius,
                } => SharpCarrier::Circle {
                    center,
                    axis,
                    radius,
                },
            },
            ends,
            midpoint,
        });
        edge_errors.push(section_error);
    }

    // Corners: each must have collapsed to exactly one predicted vertex that
    // lies on every face it rolls on or continues onto.
    for (index, draft) in drafts.iter().enumerate() {
        if roots(draft).len() >= 2 {
            continue;
        }
        let Some(&vertex) = corner_vertex.get(&index) else {
            return Err(no_sharp(
                crate::RefusalKind::Unproven,
                draft.faces[0],
                "no band ends at the corner, so its sharp vertex is unknown",
            ));
        };
        let point = vertices[vertex].point;
        for support in expanded(index) {
            let Some(carrier) = Carrier::of(topo.face(support)?.surface()) else {
                return Err(no_sharp(
                    crate::RefusalKind::Unsupported,
                    draft.faces[0],
                    format!("support {} has no closed-form carrier", support.index()),
                ));
            };
            if carrier.distance(point) > 1e-6 * draft.form.radius().max(1.0) {
                return Err(no_sharp(
                    crate::RefusalKind::Unproven,
                    draft.faces[0],
                    format!(
                        "the corner's sharp vertex is off its support {}",
                        support.index()
                    ),
                ));
            }
        }
        members.push((index, MemberSharp::Vertex(vertex)));
    }
    // Predictions were joined only within `sharp_join`; the weld radius
    // (`sharp_weld`, set by the bands that predicted them) chose which to
    // compare. Distinct sharp vertices closer than four of their larger
    // weld radius could each have been compared with a prediction of the
    // other, so such a prediction is refused rather than trusted.
    for (index, vertex) in vertices.iter().enumerate() {
        for (offset, other) in vertices[index + 1..].iter().enumerate() {
            let weld = vertex_welds[index].max(vertex_welds[index + 1 + offset]);
            if (vertex.point - other.point).length() <= 4.0 * weld {
                return Err(no_sharp(
                    crate::RefusalKind::Unproven,
                    seed,
                    "two of its sharp vertices lie within the weld of each other",
                ));
            }
        }
    }
    members.compact_sort_unstable_by_key(|(index, _)| *index);
    // Ledges: where two stripes meet and the third edge stays sharp, the
    // rolling-ball engine closes the corner with the ball's patch over a
    // planar ledge back to the point where that edge resumes. The sharp body
    // has no face there, so the ledge goes with its corner; it is absorbed
    // only when it is exactly that construction (see `is_corner_ledge`).
    let mut ledges: BTreeMap<usize, Vec<FaceId>> = BTreeMap::new();
    for &(index, sharp) in &members {
        let (MemberSharp::Vertex(vertex), Form::Sphere { center, radius }) =
            (sharp, &drafts[index].form)
        else {
            continue;
        };
        let corner_roots = expanded(index);
        for &face in &drafts[index].neighbours {
            if boundary.contains(&face)
                && is_corner_ledge(
                    topo,
                    recognizer.adjacency,
                    face,
                    &drafts[index].faces,
                    (*center, *radius),
                    &corner_roots,
                    vertices[vertex].point,
                )?
            {
                ledges.entry(index).or_default().push(face);
            }
        }
    }
    for face in ledges.values().flatten() {
        boundary.remove(face);
    }
    // A variable-radius carrier is an unequal corner's evolving ball; as a
    // band it would have no one radius to re-fillet at.
    for (index, sharp) in &members {
        if let (MemberSharp::Edge(_), Form::Sampled { canal, .. }) = (sharp, &drafts[*index].form)
            && canal
                .sections
                .iter()
                .any(|section| (section.radius - canal.radius).abs() > 1e-6 * canal.radius)
        {
            return Err(no_sharp(
                crate::RefusalKind::Unsupported,
                drafts[*index].faces[0],
                "a band whose ball radius varies has no one radius to re-fillet at",
            ));
        }
    }

    let out: Vec<BlendMember> = members
        .iter()
        .map(|(index, sharp)| {
            let draft = &drafts[*index];
            let mut faces = draft.faces.clone();
            faces.extend(ledges.get(index).into_iter().flatten().copied());
            faces.compact_sort_unstable_by_key(|face| face.index());
            let chamfer = matches!(draft.form, Form::Chamfer { .. });
            BlendMember {
                faces,
                kind: match (sharp, chamfer) {
                    (MemberSharp::Edge(_), false) => BlendMemberKind::Band,
                    (MemberSharp::Vertex(_), false) => BlendMemberKind::CornerPatch,
                    (MemberSharp::Edge(_), true) => BlendMemberKind::ChamferBand,
                    (MemberSharp::Vertex(_), true) => BlendMemberKind::ChamferCorner,
                },
                form: match draft.walked.as_ref().unwrap_or(&draft.form) {
                    Form::Cylinder { .. } => BlendMemberForm::Cylinder,
                    Form::Torus { .. } => BlendMemberForm::Torus,
                    Form::Sphere { .. } => BlendMemberForm::Sphere,
                    Form::Chamfer { conical: false, .. } => BlendMemberForm::Plane,
                    Form::Chamfer { conical: true, .. } => BlendMemberForm::Cone,
                    // The largest bound of the band's faces, in the worst
                    // tier among them.
                    Form::Bounded { tier, .. } => BlendMemberForm::BoundedRollingBall {
                        deviation_bound: draft.deviation,
                        tier: if draft.faces.iter().any(|face| {
                            matches!(
                                facts[face].form,
                                Form::Bounded {
                                    tier: crate::blend_face::BlendFaceTier::Approximate,
                                    ..
                                }
                            )
                        }) {
                            crate::blend_face::BlendFaceTier::Approximate
                        } else {
                            *tier
                        },
                    },
                    Form::Sampled {
                        canal,
                        angle_tolerance,
                    } => BlendMemberForm::SampledSections {
                        stations: canal.sections.len(),
                        deviation: draft.deviation,
                        angle_tolerance: *angle_tolerance,
                    },
                },
                radius: draft.form.radius(),
                convexity: if draft.convex {
                    Convexity::Convex
                } else {
                    Convexity::Concave
                },
                supports: draft.supports.iter().copied().collect(),
                root_supports: roots(draft).into_iter().collect(),
                contact_angle: draft.contact_angle,
                sharp: *sharp,
            }
        })
        .collect();
    for vertex in &mut vertices {
        vertex
            .faces
            .compact_sort_unstable_by_key(|face| face.index());
        vertex.corners.compact_sort_unstable();
    }

    let reblend_order = reblend_order(&out, &drafts, &member_of);
    Ok((
        BlendCluster {
            seed,
            seed_is_member: member_of.contains_key(&seed),
            members: out,
            supports: supports.into_iter().collect(),
            boundary_faces: boundary.into_iter().collect(),
            sharp_edges,
            sharp_vertices: vertices,
            reblend_order,
        },
        SharpErrors(edge_errors),
    ))
}

/// Radius within which assembly compares a band's predicted sharp-vertex
/// positions: `1e-6` of the band's radius or chamfer distance (at least a
/// unit), so it is set by the feature being restored, never by the part's
/// size or where it lies (#2164). It is above any [`sharp_join`], which is
/// held to the tolerance and twice the rounding budget, so predictions of
/// one vertex are always compared. It only decides which predictions are
/// compared: two are joined only within [`sharp_join`], and refused
/// between that and the weld; distinct vertices within four weld radii of
/// each other are refused too.
fn sharp_weld(radius: f64) -> f64 {
    1e-6 * radius.max(1.0)
}

/// Distance within which two predictions of a sharp vertex, each within
/// `a` and `b` of its exact position (their conditioned bounds and the
/// rounding of moving them into place), are one point: the linear
/// tolerance plus both bounds. Set by the part's tolerance and the
/// predictions' certified rounding, never by the weld.
fn sharp_join(a: f64, b: f64) -> f64 {
    remus_math::tolerance::Tolerance::new().linear + a + b
}

/// `point` of the local frame at `anchor` moved back into place: one
/// addition, rounded at the result's scale.
fn placed_back(point: Point3, anchor: Point3) -> Point3 {
    anchor + (point - LOCAL)
}

/// The sharp edge of a chamfer stripe as recognition certified it, in the
/// local frame at its recorded `anchor`: `record` is its support faces,
/// frame anchor and branch index. Returned (recomputed in that frame, as
/// recognition computed it) when `pair` is the recorded support pair and
/// the branch `reference` names in the recorded frame is the recorded one,
/// by a margin above twice the rounding; otherwise the reason it is
/// refused. With it, the conditioned bound recognition computed it within.
fn certified_chamfer_section(
    first: Carrier,
    second: Carrier,
    pair: &[FaceId],
    record: ([FaceId; 2], Point3, usize),
    reference: Point3,
) -> Result<(Section, sharp::Conditioned), String> {
    let (supports, anchor, branch) = record;
    if pair != supports {
        return Err("its supports are not the pair recognition read".into());
    }
    let (a, b) = (first.local(anchor), second.local(anchor));
    let recorded = sharp::placed(a, b, LOCAL)?;
    let point = local(reference, anchor);
    let named = sharp::placed(a, b, point)?;
    let extent = pair_extent(a, b, named.bound.factor);
    if named.branch.index != branch || named.branch.margin <= 2.0 * chamfer_rounding(point, extent)
    {
        return Err("its contact names another branch of the section".into());
    }
    if recorded.branch.index != branch {
        return Err("its recorded frame names another branch of the section".into());
    }
    Ok((recorded.section, recorded.bound))
}

/// A point on a band, near its sharp edge's span: the midpoint of its first
/// contact edge.
fn band_reference(
    recognizer: &Recognizer<'_>,
    faces: &[FaceId],
    facts: &BTreeMap<FaceId, Facts>,
) -> Result<Point3, OperationsError> {
    for face in faces {
        if let Some(link) = facts[face]
            .links
            .iter()
            .find(|link| link.relation == Relation::Contact)
        {
            let points = recognizer.sample_edge(link.edge)?;
            return Ok(points[points.len() / 2]);
        }
    }
    Err(no_sharp(
        crate::RefusalKind::Unproven,
        faces[0],
        "the band has no contact edge",
    ))
}

/// Samples of every contact edge of a band.
fn band_samples(
    recognizer: &Recognizer<'_>,
    faces: &[FaceId],
    facts: &BTreeMap<FaceId, Facts>,
) -> Result<Vec<Point3>, OperationsError> {
    let mut samples = Vec::new();
    for face in faces {
        for link in facts[face]
            .links
            .iter()
            .filter(|link| link.relation == Relation::Contact)
        {
            samples.extend(recognizer.sample_edge(link.edge)?);
        }
    }
    Ok(samples)
}

/// Midpoint of the arc from `a` to `b` on a circular section that holds
/// more of the band's projected contact samples. A sample counts for one
/// side only when its angle is decided: off the axis, and clear of both
/// ends by more than the rounding of reading it (`error`, the section's
/// bound, plus the linear tolerance) at its distance from the axis. A
/// sample on the axis or at an end could fall either way (#2167), so it
/// votes for neither, and a tie is refused rather than guessed.
fn arc_midpoint(
    section: Section,
    a: Point3,
    b: Point3,
    samples: &[Point3],
    error: f64,
) -> Result<Point3, &'static str> {
    let Section::Circle {
        center,
        axis,
        radius,
    } = section
    else {
        return Err("its sharp edge is not an arc");
    };
    let (x, y) = frame(axis);
    let angle = |offset: Vec3| offset.dot(y).atan2(offset.dot(x));
    let tau = std::f64::consts::TAU;
    let margin = remus_math::tolerance::Tolerance::new().linear + error;
    let start = angle(radial(a - center, axis));
    let sweep = (angle(radial(b - center, axis)) - start).rem_euclid(tau);
    if sweep * radius <= margin || (tau - sweep) * radius <= margin {
        return Err("its sharp arc's ends coincide");
    }
    let (mut inside, mut outside) = (0_usize, 0_usize);
    for point in samples {
        let offset = radial(*point - center, axis);
        let length = offset.length();
        if length <= margin {
            continue;
        }
        // Angular room a sample's rounding takes at its distance.
        let slack = (margin / length).min(std::f64::consts::PI);
        let at = (angle(offset) - start).rem_euclid(tau);
        if at > slack && at < sweep - slack {
            inside += 1;
        } else if at > sweep + slack && at < tau - slack {
            outside += 1;
        }
    }
    let middle = match inside.cmp(&outside) {
        std::cmp::Ordering::Greater => 0.5f64.mul_add(sweep, start),
        std::cmp::Ordering::Less => 0.5f64.mul_add(sweep - tau, start),
        std::cmp::Ordering::Equal => {
            return Err("its contact samples do not decide which arc of the sharp circle it spans");
        }
    };
    let (sin, cos) = middle.sin_cos();
    Ok(center + (x * cos + y * sin) * radius)
}

/// Midpoint of an edge a member shares with `neighbour`.
fn shared_reference(
    recognizer: &Recognizer<'_>,
    faces: &[FaceId],
    neighbour: FaceId,
) -> Result<Point3, OperationsError> {
    for face in faces {
        for (edge, other) in recognizer.neighbours(*face)? {
            if other == neighbour {
                let points = recognizer.sample_edge(edge)?;
                return Ok(points[points.len() / 2]);
            }
        }
    }
    Err(no_sharp(
        crate::RefusalKind::Unproven,
        faces[0],
        "the member shares no edge with its neighbour",
    ))
}

/// Concave stages first, then convex, larger radii first within each side;
/// a corner joins the latest stage among the bands it touches. Chamfer
/// stripes follow every fillet (a chamfer cut round a seam round's foot was
/// cut after the round), larger distances first; a chamfer corner joins the
/// stage of the stripes it continues.
fn reblend_order(
    members: &[BlendMember],
    drafts: &[Draft],
    member_of: &BTreeMap<FaceId, usize>,
) -> Vec<ReblendStep> {
    let mut steps = fillet_order(members, drafts, member_of);
    let mut chamfers: Vec<usize> = members
        .iter()
        .enumerate()
        .filter(|(_, member)| member.kind == BlendMemberKind::ChamferBand)
        .map(|(index, _)| index)
        .collect();
    chamfers.compact_sort_by(|a, b| members[*b].radius.total_cmp(&members[*a].radius));
    let first = steps.len();
    let mut stage_of = BTreeMap::new();
    for band in chamfers {
        let member = &members[band];
        let same = steps.len() > first
            && steps.last().is_some_and(|step| {
                step.convexity == member.convexity
                    && (step.radius - member.radius).abs()
                        <= EXACT_DISTANCE * member.radius.max(1.0)
            });
        if !same {
            steps.push(ReblendStep {
                convexity: member.convexity,
                radius: member.radius,
                blend: StageBlend::Chamfer {
                    tangent_chain: false,
                },
                members: Vec::new(),
                sharp_edges: Vec::new(),
            });
        }
        let step = steps.len() - 1;
        steps[step].members.push(band);
        if let MemberSharp::Edge(edge) = member.sharp {
            steps[step].sharp_edges.push(edge);
        }
        stage_of.insert(band, step);
    }
    for (index, member) in members.iter().enumerate() {
        if member.kind != BlendMemberKind::ChamferCorner {
            continue;
        }
        let stage = drafts[index]
            .linked
            .iter()
            .filter_map(|face| member_of.get(face))
            .filter_map(|other| stage_of.get(other))
            .max()
            .copied();
        if let Some(step) = stage {
            steps[step].members.push(index);
        }
    }
    // A stage whose stripes join each other or wrap a blend's foot was cut
    // along a tangent chain.
    for step in &mut steps[first..] {
        let chained = step.members.iter().any(|&index| {
            members[index].kind == BlendMemberKind::ChamferCorner
                || drafts[index].linked.iter().any(|face| {
                    member_of
                        .get(face)
                        .is_some_and(|&other| other != index && members[other].kind.is_chamfer())
                })
        });
        step.blend = StageBlend::Chamfer {
            tangent_chain: chained,
        };
        step.members.compact_sort_unstable();
    }
    steps
}

/// The rolling-ball stages of [`reblend_order`].
fn fillet_order(
    members: &[BlendMember],
    drafts: &[Draft],
    member_of: &BTreeMap<FaceId, usize>,
) -> Vec<ReblendStep> {
    let mut steps: Vec<ReblendStep> = Vec::new();
    let mut bands: Vec<usize> = members
        .iter()
        .enumerate()
        .filter(|(_, member)| member.kind == BlendMemberKind::Band)
        .map(|(index, _)| index)
        .collect();
    bands.compact_sort_by(|a, b| {
        let (a, b) = (&members[*a], &members[*b]);
        a.convexity
            .cmp(&b.convexity)
            .then(b.radius.total_cmp(&a.radius))
    });
    let mut stage_of = BTreeMap::new();
    for band in bands {
        let member = &members[band];
        let same = steps.last().is_some_and(|step| {
            step.convexity == member.convexity
                && (step.radius - member.radius).abs() <= EXACT_DISTANCE * member.radius.max(1.0)
        });
        if !same {
            steps.push(ReblendStep {
                convexity: member.convexity,
                radius: member.radius,
                blend: StageBlend::Fillet,
                members: Vec::new(),
                sharp_edges: Vec::new(),
            });
        }
        let step = steps.len() - 1;
        steps[step].members.push(band);
        if let MemberSharp::Edge(edge) = member.sharp {
            steps[step].sharp_edges.push(edge);
        }
        stage_of.insert(band, step);
    }
    for (index, member) in members.iter().enumerate() {
        if member.kind != BlendMemberKind::CornerPatch {
            continue;
        }
        let latest = drafts[index]
            .neighbours
            .iter()
            .filter_map(|face| member_of.get(face))
            .filter_map(|other| stage_of.get(other))
            .max()
            .copied();
        if let Some(step) = latest {
            steps[step].members.push(index);
        }
    }
    for step in &mut steps {
        step.members.compact_sort_unstable();
    }
    steps
}
