//! Exact removal of a recognized blend group back to its sharp parent.
//!
//! The second stage of the blend-aware direct edit: once
//! [`recognize_blend_cluster`](super::recognize_blend_cluster) has proven a
//! dependent group, the group (or a dependency-closed part of it) is
//! deleted and the sharp body behind it is rebuilt exactly. Nothing is pierced, extended or sampled:
//!
//! - **Member faces go.** Bands and sampled corner patches are deleted
//!   whole; a corner patch is never trimmed or extended.
//! - **Supports keep their carriers.** Every retained face keeps its exact
//!   surface. Only plane and cylinder supports are qualified; anything else is
//!   a typed refusal.
//! - **Sharp edges are closed form.** Each removed band contributes the exact
//!   section of its two root supports (a plane/plane or plane/cylinder line,
//!   or a plane/cylinder circle) between the predicted sharp vertices, which
//!   are three-face intersections. A closed sharp circle (a rim) is one
//!   closed edge, split only where a retained edge (a cylinder seam) lands on
//!   it. A re-fillet that refuses on that restoration may ask for it again
//!   with every restored arc split into equal pieces shorter than a half
//!   turn ([`RestoredArcs::UnderHalfTurn`]): the same sharp body, cut as a
//!   primitive's circle is (see `edit`).
//! - **Retained wires are re-cut, not re-derived.** Each retained face's new
//!   loop is its old loop in the old order: an edge between two retained
//!   faces is kept on its own carrier with the endpoints that touched the
//!   group moved to their sharp image; a run of edges into the group is
//!   replaced by the sharp edges of the bands the face supports, in run order;
//!   every other group edge (corner contacts, band cross arcs on end caps) is
//!   dropped. This is what answers which edges of a boundary face (an end
//!   cap) are re-trimmed: exactly the retained edges with a moved endpoint,
//!   reported in [`SharpRestoration::retrimmed_edges`].
//!
//! A moved endpoint's sharp image must be unique: the predicted vertices of
//! the members at that point, lying on every retained face there and on
//! every retained edge's carrier. A retained edge whose two ends land on one
//! sharp vertex (a boundary face's short seam piece a band's end lifted above
//! the sharp corner) has no image in the sharp body and is dropped from every
//! loop; its history reports it consumed. Zero or several candidates, a
//! retained edge that would reverse, or a loop that does not close is an
//! [`AmbiguousSharp`](BlendClusterError::AmbiguousSharp) refusal.
//!
//! The rebuild runs on a private copy of the solid. The result is validated
//! (strict check-crate validation and a positive volume) before it is copied
//! into the caller's arena, so every refusal leaves the caller's topology
//! untouched, handle slots included.
//!
//! WASM module tier: `core` once bound (it edits the live session); no binding
//! yet.

use remus_math::compact_sort::CollectBTreeSet;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{PI, TAU};

use remus_math::compact_sort::CompactSort;
use remus_math::curves::Circle3D;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::journal::EntityKey;
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

use super::sharp::Section;
use super::{BlendCluster, BlendClusterError, MemberSharp, SharpCarrier, SharpErrors, recognize};
use crate::OperationsError;
use crate::copy::{CopiedSolidEntities, copy_solid_between_with_entity_map};
use crate::evolution::EvolutionMap;

/// Distance, relative to the size of the blends removed (their largest
/// radius or chamfer distance, at least a unit), within which a point lies
/// on a closed-form carrier.
const ON_CARRIER: f64 = 1e-7;
/// Smallest `|cos|` between a contact edge and its sharp edge accepted as an
/// orientation decision.
const ORIENTATION_COSINE: f64 = 0.5;

/// The sharp body a blend removal produced, with the construction history a
/// downstream re-fillet needs.
#[derive(Debug, Clone)]
pub struct SharpRestoration {
    /// The rebuilt sharp solid.
    pub solid: SolidId,
    /// Member indices (into [`BlendCluster::members`]) that were removed,
    /// ascending.
    pub removed: Vec<usize>,
    /// Every retained source face and the result face it became, in source
    /// shell order. Each keeps its exact surface and orientation.
    pub faces: Vec<(FaceId, FaceId)>,
    /// Result edges along each predicted sharp edge (indexed like
    /// [`BlendCluster::sharp_edges`]), in carrier order. Empty for the sharp
    /// edges of members that were not removed. A closed circle is one edge
    /// unless retained edges land on it.
    pub sharp_edges: Vec<Vec<EdgeId>>,
    /// Result vertex of each predicted sharp vertex (indexed like
    /// [`BlendCluster::sharp_vertices`]); `None` when no removed member
    /// restores it.
    pub sharp_vertices: Vec<Option<VertexId>>,
    /// Retained source edges whose endpoints moved to their sharp image (the
    /// re-trimmed wires of supports and boundary faces), with their result
    /// edges, in source arena order.
    pub retrimmed_edges: Vec<(EdgeId, EdgeId)>,
    /// Construction-derived face evolution: retained faces `modified`,
    /// removed member faces `deleted`.
    pub evolution: EvolutionMap,
    /// Construction-derived edge and vertex history over the source solid. A
    /// `None` target means the source entity was consumed with the group.
    /// Sorted by source.
    pub boundary_history: Vec<(EntityKey, Option<EntityKey>)>,
}

impl SharpRestoration {
    /// Result edges a re-fillet stage rounds: the sharp edges of
    /// `cluster.reblend_order[step]` that this removal restored.
    #[must_use]
    pub fn reblend_edges(&self, cluster: &BlendCluster, step: usize) -> Vec<EdgeId> {
        cluster
            .reblend_order
            .get(step)
            .map_or_else(Vec::new, |step| {
                step.sharp_edges
                    .iter()
                    .filter_map(|&index| self.sharp_edges.get(index))
                    .flatten()
                    .copied()
                    .collect()
            })
    }
}

/// Remove every member of `cluster` from `solid`, restoring its sharp parent.
///
/// # Errors
///
/// See [`remove_blend_members`].
pub fn remove_blend_cluster(
    topo: &mut Topology,
    solid: SolidId,
    cluster: &BlendCluster,
) -> Result<SharpRestoration, OperationsError> {
    let _span = crate::performance::span("blend_group.remove");
    let all: Vec<usize> = (0..cluster.members.len()).collect();
    remove_blend_members(topo, solid, cluster, &all)
}

/// [`remove_blend_cluster`] of a cluster the caller has just recognized
/// with [`recognize`] on `solid` in this `topo`, with no mutation since;
/// `errors` are that recognition's private [`SharpErrors`].
///
/// The removal's freshness check re-recognizes the cluster from its seed
/// and refuses a stale one. Recognition is a deterministic read of the
/// arena, so on an arena unchanged since the caller's own recognition the
/// check can only agree; this skips that second recognition. Every other
/// planning check and postcondition still runs.
pub(super) fn remove_freshly_recognized_cluster(
    topo: &mut Topology,
    solid: SolidId,
    cluster: &BlendCluster,
    errors: &SharpErrors,
    arcs: RestoredArcs,
) -> Result<SharpRestoration, OperationsError> {
    let _span = crate::performance::span("blend_group.remove");
    let all: Vec<usize> = (0..cluster.members.len()).collect();
    remove_members(
        topo,
        solid,
        cluster,
        &all,
        Freshness::Recognized(errors),
        arcs,
    )
}

/// How the removal cuts the circular sharp edges it restores. Either way the
/// sharp body is the same point set with the same faces; only the vertices
/// along its restored arcs differ.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum RestoredArcs {
    /// One edge per arc between the predicted sharp vertices and the points
    /// retained edges land on; a closed circle with none is one closed edge.
    Predicted,
    /// Each of those arcs further split into the fewest equal pieces that are
    /// each shorter than a half turn (a closed circle into three). The
    /// rolling-ball engine mints a band's contact and end arcs as the short
    /// arc between their ends, and the walking engine builds a closed
    /// single-edge rim as one seamed torus that a later rolling-ball stage
    /// cannot carry, so a group whose restored arcs are long can re-fillet
    /// only with them cut, as a primitive's circle is cut.
    UnderHalfTurn,
}

impl RestoredArcs {
    /// Angles (from the arc's start) of the cut points `self` adds to an arc
    /// spanning `span`.
    fn cuts(self, span: f64) -> Vec<f64> {
        match self {
            Self::Predicted => Vec::new(),
            Self::UnderHalfTurn => {
                if span < PI - Tolerance::new().angular {
                    return Vec::new();
                }
                // The fewest equal pieces each shorter than a half turn.
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let pieces = (span / PI).floor() as usize + 1;
                #[allow(clippy::cast_precision_loss)]
                (1..pieces)
                    .map(|k| span * k as f64 / pieces as f64)
                    .collect()
            }
        }
    }
}

/// Whether `restoration` restored an arc that [`RestoredArcs::UnderHalfTurn`]
/// would cut: a closed circle or an arc of at least a half turn.
pub(super) fn has_long_arc(
    topo: &Topology,
    restoration: &SharpRestoration,
) -> Result<bool, OperationsError> {
    for &edge in restoration.sharp_edges.iter().flatten() {
        let data = topo.edge(edge)?;
        if !matches!(data.curve(), EdgeCurve::Circle(_)) {
            continue;
        }
        let span = data.trim().map_or(TAU, |(t0, t1)| (t1 - t0).abs());
        if data.start() == data.end() || !RestoredArcs::UnderHalfTurn.cuts(span).is_empty() {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether [`plan`] re-recognizes the cluster before trusting it.
#[derive(Clone, Copy)]
enum Freshness<'e> {
    /// A caller-held cluster: re-measure it (and read its private
    /// [`SharpErrors`] from that recognition).
    Check,
    /// Recognized by the caller on this unchanged arena, with that
    /// recognition's [`SharpErrors`].
    Recognized(&'e SharpErrors),
}

/// Remove the members `members` (indices into [`BlendCluster::members`]) of
/// `cluster` from `solid`, restoring their sharp edges and vertices exactly.
///
/// The cluster is re-recognized from its seed first: a cluster that no longer
/// describes the solid is refused. The selection must be dependency closed
/// (no retained member may share an edge or vertex with a removed one);
/// otherwise the refusal names the closure, so a caller can remove that
/// instead. The input solid is never modified; the result is a new solid.
///
/// # Errors
///
/// [`BlendClusterError::InvalidRemoval`] for an empty or out-of-range
/// selection, a stale cluster, or a solid with cavity shells;
/// [`BlendClusterError::DependentMembers`] when the selection would leave a
/// retained blend hanging; [`BlendClusterError::UnsupportedSupport`] when a
/// removed member rolls on anything but a plane or cylinder;
/// [`BlendClusterError::AmbiguousSharp`] when the sharp parent is not
/// uniquely and exactly representable; [`BlendClusterError::SharpRebuildFailed`]
/// when the rebuilt body fails validation. Recognition refusals and topology
/// errors propagate. On every error the caller's arena is unchanged.
pub fn remove_blend_members(
    topo: &mut Topology,
    solid: SolidId,
    cluster: &BlendCluster,
    members: &[usize],
) -> Result<SharpRestoration, OperationsError> {
    remove_members(
        topo,
        solid,
        cluster,
        members,
        Freshness::Check,
        RestoredArcs::Predicted,
    )
}

fn remove_members(
    topo: &mut Topology,
    solid: SolidId,
    cluster: &BlendCluster,
    members: &[usize],
    freshness: Freshness<'_>,
    arcs: RestoredArcs,
) -> Result<SharpRestoration, OperationsError> {
    // A cluster containing any member read only within a bound has no exact
    // image to remove to (even when removing a subset of it): fail closed
    // here, for every route that removes a group (edits, drafts, face
    // deletion), before anything is planned.
    if let Some(member) = cluster
        .members
        .iter()
        .find(|member| member.form.is_bounded())
    {
        return Err(BlendClusterError::NoSharpForm {
            kind: crate::RefusalKind::Unsupported,
            face: member.faces[0].index(),
            reason: "it was read within a bound of a rolling ball, not exactly, and only \
                     exact or measured members are removed"
                .into(),
        }
        .into());
    }
    let (removed, errors) = plan(topo, solid, cluster, members, freshness)?;
    let source_faces = remus_topology::explorer::solid_faces(topo, solid)?;
    let mut work = Topology::new();
    let copied = copy_solid_between_with_entity_map(topo, &mut work, solid)?;
    let built = Rebuild::new(
        &work,
        &copied,
        &source_faces,
        (cluster, &errors),
        &removed,
        arcs,
    )?
    .run(&mut work)?;
    postconditions(&work, built.solid)?;
    let output = remus_topology::transaction::run_transacted(topo, |topo| {
        copy_solid_between_with_entity_map(&work, topo, built.solid)
    })?;
    history(topo, solid, cluster, &removed, &copied, &built, &output)
}

fn invalid(reason: impl Into<String>) -> OperationsError {
    BlendClusterError::InvalidRemoval {
        reason: reason.into(),
    }
    .into()
}

fn ambiguous(reason: impl Into<String>) -> OperationsError {
    BlendClusterError::AmbiguousSharp {
        reason: reason.into(),
    }
    .into()
}

fn rebuild_failed(reason: impl Into<String>) -> OperationsError {
    BlendClusterError::SharpRebuildFailed {
        reason: reason.into(),
    }
    .into()
}

/// Distance within which `point` lies on a closed-form carrier where blends
/// of size `scale` are removed: [`ON_CARRIER`] of that size, plus the
/// rounding of the two points compared being stored where they lie. Set
/// by the features being restored, never by where the part lies (#2164:
/// `1e-7 · |p|` read two points 0.1 apart as one a million units out) or
/// by the part's size (a long, thin part would read its thin side's
/// corners as one).
fn tolerance_at(point: Point3, scale: f64) -> f64 {
    ON_CARRIER * scale + 2.0 * super::sharp::placement_rounding(point)
}

// ---------------------------------------------------------------------------
// Planning: read-only checks on the caller's solid.

/// Validate the request and return the removed member indices, ascending.
fn plan(
    topo: &Topology,
    solid: SolidId,
    cluster: &BlendCluster,
    members: &[usize],
    freshness: Freshness<'_>,
) -> Result<(Vec<usize>, SharpErrors), OperationsError> {
    if members.is_empty() {
        return Err(invalid("no blend members selected"));
    }
    if let Some(&bad) = members.iter().find(|&&m| m >= cluster.members.len()) {
        return Err(invalid(format!(
            "member {bad} is outside the cluster's {} members",
            cluster.members.len()
        )));
    }
    let requested: BTreeSet<usize> = members.iter().copied().collect_btree_set();
    let solid_data = topo.solid(solid)?;
    if !solid_data.inner_shells().is_empty() {
        return Err(invalid(format!(
            "solid has {} cavity shell(s); only single-shell solids are qualified",
            solid_data.inner_shells().len()
        )));
    }
    let faces: BTreeSet<FaceId> = remus_topology::explorer::solid_faces(topo, solid)?
        .into_iter()
        .collect_btree_set();
    let named = std::iter::once(cluster.seed)
        .chain(cluster.supports.iter().copied())
        .chain(cluster.boundary_faces.iter().copied())
        .chain(cluster.members.iter().flat_map(|member| {
            member
                .faces
                .iter()
                .chain(&member.supports)
                .chain(&member.root_supports)
                .copied()
        }));
    for face in named {
        if !faces.contains(&face) {
            return Err(invalid(format!(
                "the cluster names face {}, which is not part of the solid",
                face.index()
            )));
        }
    }
    check_supports(topo, cluster, &requested)?;
    // The cluster is evidence about one solid state; re-measure it rather
    // than trusting a caller-held copy.
    let errors = match freshness {
        Freshness::Check => {
            let (fresh, errors) = recognize(topo, solid, cluster.seed)?;
            if fresh != *cluster {
                return Err(invalid(
                    "the cluster does not describe the solid's current blends; recognize it again",
                ));
            }
            errors
        }
        Freshness::Recognized(errors) => errors.clone(),
    };

    // Dependency closure over shared edges and vertices.
    let mut face_member: BTreeMap<FaceId, usize> = BTreeMap::new();
    for (index, member) in cluster.members.iter().enumerate() {
        for &face in &member.faces {
            face_member.insert(face, index);
        }
    }
    let mut vertex_faces: BTreeMap<VertexId, BTreeSet<FaceId>> = BTreeMap::new();
    for face in remus_topology::explorer::solid_faces(topo, solid)? {
        for vertex in remus_topology::explorer::face_vertices(topo, face)? {
            vertex_faces.entry(vertex).or_default().insert(face);
        }
    }
    let mut touching: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
    for faces in vertex_faces.values() {
        let at: BTreeSet<usize> = faces
            .iter()
            .filter_map(|face| face_member.get(face).copied())
            .collect_btree_set();
        for &a in &at {
            touching.entry(a).or_default().extend(at.iter().copied());
        }
    }
    let mut closure = requested.clone();
    let mut queue: Vec<usize> = requested.iter().copied().collect();
    while let Some(member) = queue.pop() {
        for &other in touching.get(&member).into_iter().flatten() {
            if closure.insert(other) {
                queue.push(other);
            }
        }
    }
    if closure != requested {
        return Err(BlendClusterError::DependentMembers {
            requested: requested.into_iter().collect(),
            required: closure.into_iter().collect(),
        }
        .into());
    }
    Ok((requested.into_iter().collect(), errors))
}

/// Only plane and cylinder supports extend exactly.
fn check_supports(
    topo: &Topology,
    cluster: &BlendCluster,
    requested: &BTreeSet<usize>,
) -> Result<(), OperationsError> {
    for &index in requested {
        for &support in &cluster.members[index].root_supports {
            let surface = topo.face(support)?.surface();
            if !matches!(
                surface,
                FaceSurface::Plane { .. } | FaceSurface::Cylinder(_)
            ) {
                return Err(BlendClusterError::UnsupportedSupport {
                    face: support.index(),
                    surface: surface.type_tag(),
                }
                .into());
            }
        }
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// Rebuild on the private copy.

/// Where a retained edge's moved endpoint lands.
#[derive(Clone, Copy, Debug)]
enum Image {
    /// A predicted sharp vertex.
    Sharp(usize),
    /// A point on the closed sharp edge `edge`.
    OnClosed { edge: usize, point: Point3 },
}

/// One entry of a rebuilt loop before orientation.
#[derive(Clone, Copy, Debug)]
enum Item {
    /// A retained edge, already re-cut, in its old orientation.
    Kept(OrientedEdge),
    /// The sharp edge of a removed band, with the first contact edge of the
    /// run that produced it (for its orientation).
    Sharp { edge: usize, contact: OrientedEdge },
}

struct Built {
    solid: SolidId,
    /// Work face (copied source) -> same work face in the result.
    faces: Vec<FaceId>,
    /// Work edge -> its re-cut replacement.
    edge_image: BTreeMap<EdgeId, EdgeId>,
    /// Work vertex -> its sharp image.
    vertex_image: BTreeMap<VertexId, VertexId>,
    sharp_edges: Vec<Vec<EdgeId>>,
    sharp_vertices: Vec<Option<VertexId>>,
}

struct Rebuild<'a> {
    cluster: &'a BlendCluster,
    /// The cluster's private bounds on its sharp edges.
    errors: &'a SharpErrors,
    removed: &'a [usize],
    /// How restored arcs are cut.
    arcs: RestoredArcs,
    /// Source face -> work face.
    source_to_work: BTreeMap<FaceId, FaceId>,
    /// Work face -> source face.
    work_to_source: BTreeMap<FaceId, FaceId>,
    /// Work shell faces in order.
    shell: Vec<FaceId>,
    /// Work faces of removed members -> member index.
    removed_face: BTreeMap<FaceId, usize>,
    /// Work edge -> the work faces using it (a seam lists its face twice).
    edge_faces: BTreeMap<EdgeId, Vec<FaceId>>,
    /// Work vertex -> work faces through it.
    vertex_faces: BTreeMap<VertexId, BTreeSet<FaceId>>,
    /// The size of the blends removed (their largest radius or chamfer
    /// distance, at least a unit), which sets the distance within which a
    /// point lies on a carrier ([`tolerance_at`]).
    scale: f64,
}

impl<'a> Rebuild<'a> {
    fn new(
        work: &Topology,
        copied: &CopiedSolidEntities,
        source_faces: &[FaceId],
        (cluster, errors): (&'a BlendCluster, &'a SharpErrors),
        removed: &'a [usize],
        arcs: RestoredArcs,
    ) -> Result<Self, OperationsError> {
        let mut source_to_work = BTreeMap::new();
        let mut work_to_source = BTreeMap::new();
        for &source in source_faces {
            let target = copied
                .face_map
                .get(&source.index())
                .copied()
                .ok_or_else(|| rebuild_failed("the private copy lost a face"))?;
            source_to_work.insert(source, target);
            work_to_source.insert(target, source);
        }
        let map = |face: FaceId| {
            source_to_work.get(&face).copied().ok_or_else(|| {
                invalid(format!("cluster face {} is not in the solid", face.index()))
            })
        };
        let mut removed_face = BTreeMap::new();
        for &member in removed {
            for &face in &cluster.members[member].faces {
                removed_face.insert(map(face)?, member);
            }
        }
        let shell = remus_topology::explorer::solid_faces(work, copied.solid)?;
        let mut edge_faces: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
        let mut vertex_faces: BTreeMap<VertexId, BTreeSet<FaceId>> = BTreeMap::new();
        for &face in &shell {
            for oe in work.face_oriented_edges(face)? {
                edge_faces.entry(oe.edge()).or_default().push(face);
                let edge = work.edge(oe.edge())?;
                for vertex in [edge.start(), edge.end()] {
                    vertex_faces.entry(vertex).or_default().insert(face);
                }
            }
        }
        let scale = removed
            .iter()
            .map(|&member| cluster.members[member].radius)
            .filter(|radius| radius.is_finite())
            .fold(1.0, f64::max);
        Ok(Self {
            cluster,
            errors,
            removed,
            arcs,
            source_to_work,
            work_to_source,
            shell,
            removed_face,
            edge_faces,
            vertex_faces,
            scale,
        })
    }

    fn is_removed(&self, face: FaceId) -> bool {
        self.removed_face.contains_key(&face)
    }

    /// Whether every face using `edge` is retained.
    fn is_kept(&self, edge: EdgeId) -> bool {
        self.edge_faces
            .get(&edge)
            .is_some_and(|faces| faces.iter().all(|face| !self.is_removed(*face)))
    }

    fn touches_group(&self, vertex: VertexId) -> bool {
        self.vertex_faces
            .get(&vertex)
            .is_some_and(|faces| faces.iter().any(|face| self.is_removed(*face)))
    }

    fn run(&self, work: &mut Topology) -> Result<Built, OperationsError> {
        let tol = Tolerance::new().linear;

        // Retained edges and the endpoints of theirs that touch the group.
        let kept: Vec<EdgeId> = self
            .edge_faces
            .keys()
            .copied()
            .filter(|edge| self.is_kept(*edge))
            .collect();
        let mut moved: BTreeSet<VertexId> = BTreeSet::new();
        for &edge in &kept {
            let data = work.edge(edge)?;
            for vertex in [data.start(), data.end()] {
                if self.touches_group(vertex) {
                    moved.insert(vertex);
                }
            }
        }
        let mut images: BTreeMap<VertexId, Image> = BTreeMap::new();
        for &vertex in &moved {
            images.insert(vertex, self.image_of(work, vertex, &kept)?);
        }

        // Sharp vertices: every end of a removed band's open sharp edge and
        // every image above.
        let mut sharp_vertices: Vec<Option<VertexId>> =
            vec![None; self.cluster.sharp_vertices.len()];
        let mut need_vertex = |index: usize, work: &mut Topology| -> VertexId {
            *sharp_vertices[index].get_or_insert_with(|| {
                work.add_vertex(Vertex::new(self.cluster.sharp_vertices[index].point, tol))
            })
        };
        let mut vertex_image: BTreeMap<VertexId, VertexId> = BTreeMap::new();
        // Points retained edges land on along each closed sharp edge.
        let mut closed_points: BTreeMap<usize, Vec<(Point3, VertexId)>> = BTreeMap::new();
        for (&vertex, image) in &images {
            let target = match *image {
                Image::Sharp(index) => need_vertex(index, work),
                Image::OnClosed { edge, point } => {
                    let points = closed_points.entry(edge).or_default();
                    if let Some((_, existing)) = points.iter().find(|(other, _)| {
                        (*other - point).length() <= tolerance_at(point, self.scale)
                    }) {
                        *existing
                    } else {
                        let created = work.add_vertex(Vertex::new(point, tol));
                        points.push((point, created));
                        created
                    }
                }
            };
            vertex_image.insert(vertex, target);
        }
        let collapsed = collapse_retained_edges(work, &kept, &mut vertex_image, self.scale)?;

        // Sharp edges of the removed bands.
        let mut sharp_edges: Vec<Vec<EdgeId>> = vec![Vec::new(); self.cluster.sharp_edges.len()];
        for &member in self.removed {
            let MemberSharp::Edge(index) = self.cluster.members[member].sharp else {
                continue;
            };
            let sharp = &self.cluster.sharp_edges[index];
            sharp_edges[index] = match (sharp.ends, sharp.carrier) {
                (Some([a, b]), SharpCarrier::Line { .. }) => {
                    let (va, vb) = (need_vertex(a, work), need_vertex(b, work));
                    if va == vb {
                        return Err(ambiguous(format!("sharp edge {index} has coincident ends")));
                    }
                    vec![work.add_edge(Edge::new(va, vb, EdgeCurve::Line))]
                }
                (
                    Some([a, b]),
                    SharpCarrier::Circle {
                        center,
                        axis,
                        radius,
                    },
                ) => {
                    let circle =
                        Circle3D::new(center, axis, radius).map_err(OperationsError::Math)?;
                    let (pa, pb) = (
                        self.cluster.sharp_vertices[a].point,
                        self.cluster.sharp_vertices[b].point,
                    );
                    let (va, vb) = (need_vertex(a, work), need_vertex(b, work));
                    // The arc through the predicted midpoint, counter-clockwise
                    // about the axis.
                    let (start, end, from, to) = if on_ccw_arc(&circle, pa, pb, sharp.midpoint) {
                        (va, vb, pa, pb)
                    } else {
                        (vb, va, pb, pa)
                    };
                    let t0 = circle.project(from);
                    let span = (circle.project(to) - t0).rem_euclid(TAU);
                    if span <= tol || span >= TAU - tol {
                        return Err(ambiguous(format!("sharp arc {index} has no extent")));
                    }
                    let interior = closed_points.get(&index).cloned().unwrap_or_default();
                    open_pieces(work, &circle, (start, t0), (end, span), interior, self.arcs)?
                }
                (
                    None,
                    SharpCarrier::Circle {
                        center,
                        axis,
                        radius,
                    },
                ) => {
                    let circle =
                        Circle3D::new(center, axis, radius).map_err(OperationsError::Math)?;
                    let mut points = closed_points.get(&index).cloned().unwrap_or_default();
                    if points.is_empty() {
                        // No retained edge lands on the circle: one closed edge
                        // whose vertex sits above the band's first contact
                        // vertex.
                        let anchor =
                            self.closed_anchor(work, member, &circle, self.errors.of(index))?;
                        points.push((anchor, work.add_vertex(Vertex::new(anchor, tol))));
                    }
                    closed_pieces(work, &circle, points, self.arcs)?
                }
                (None, SharpCarrier::Line { .. }) => {
                    return Err(ambiguous(format!("sharp line {index} has no ends")));
                }
            };
        }

        // Re-cut retained edges with a moved endpoint.
        let mut edge_image: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
        for &edge in &kept {
            if collapsed.contains(&edge) {
                continue;
            }
            let data = work.edge(edge)?.clone();
            let (start, end) = (data.start(), data.end());
            if !vertex_image.contains_key(&start) && !vertex_image.contains_key(&end) {
                continue;
            }
            let new_start = vertex_image.get(&start).copied().unwrap_or(start);
            let new_end = vertex_image.get(&end).copied().unwrap_or(end);
            let replacement = recut(work, edge, &data, (new_start, new_end), self.scale)?;
            edge_image.insert(edge, work.add_edge(replacement));
        }

        // Rebuild the loops of every retained face that touches the group.
        let mut faces = Vec::new();
        for &face in &self.shell {
            if self.is_removed(face) {
                continue;
            }
            faces.push(face);
            let data = work.face(face)?.clone();
            let wires: Vec<_> = std::iter::once(data.outer_wire())
                .chain(data.inner_wires().iter().copied())
                .collect();
            let mut rebuilt = Vec::with_capacity(wires.len());
            let mut changed = false;
            for wire in wires {
                let old: Vec<OrientedEdge> = work.wire(wire)?.edges().to_vec();
                if old.iter().all(|oe| {
                    self.is_kept(oe.edge())
                        && !edge_image.contains_key(&oe.edge())
                        && !collapsed.contains(&oe.edge())
                }) {
                    rebuilt.push(wire);
                    continue;
                }
                changed = true;
                let edges =
                    self.rebuild_loop(work, face, &old, &edge_image, &collapsed, &sharp_edges)?;
                rebuilt.push(work.add_wire(Wire::new(edges, true)?));
            }
            if changed {
                let outer = rebuilt[0];
                work.set_face_boundary_wires(face, outer, rebuilt[1..].to_vec())?;
            }
        }
        let shell = work.add_shell(Shell::new(faces.clone())?);
        let solid = work.add_solid(Solid::new(shell, Vec::new()));
        Ok(Built {
            solid,
            faces,
            edge_image,
            vertex_image,
            sharp_edges,
            sharp_vertices,
        })
    }

    /// The unique sharp image of a retained-edge endpoint touching the group.
    fn image_of(
        &self,
        work: &Topology,
        vertex: VertexId,
        kept: &[EdgeId],
    ) -> Result<Image, OperationsError> {
        let point = work.vertex(vertex)?.point();
        let faces = self.vertex_faces.get(&vertex).cloned().unwrap_or_default();
        let members: BTreeSet<usize> = faces
            .iter()
            .filter_map(|face| self.removed_face.get(face).copied())
            .collect_btree_set();
        let retained: BTreeSet<FaceId> = faces
            .iter()
            .filter(|face| !self.is_removed(**face))
            .filter_map(|face| self.work_to_source.get(face).copied())
            .collect_btree_set();
        let mut carriers = Vec::new();
        for &edge in kept {
            let data = work.edge(edge)?;
            if data.start() == vertex || data.end() == vertex {
                carriers.push(edge);
            }
        }
        let on_carriers = |candidate: Point3| -> Result<bool, OperationsError> {
            for &edge in &carriers {
                if carrier_distance(work, edge, candidate)? > tolerance_at(candidate, self.scale) {
                    return Ok(false);
                }
            }
            Ok(true)
        };

        let mut candidates = BTreeSet::new();
        for &member in &members {
            match self.cluster.members[member].sharp {
                MemberSharp::Vertex(index) => {
                    candidates.insert(index);
                }
                MemberSharp::Edge(index) => {
                    if let Some(ends) = self.cluster.sharp_edges[index].ends {
                        candidates.extend(ends);
                    }
                }
            }
        }
        let mut found = Vec::new();
        for index in candidates {
            let sharp = &self.cluster.sharp_vertices[index];
            if retained.iter().all(|face| sharp.faces.contains(face)) && on_carriers(sharp.point)? {
                found.push(index);
            }
        }
        match found.as_slice() {
            [index] => return Ok(Image::Sharp(*index)),
            [] => {}
            _ => {
                return Err(ambiguous(format!(
                    "the retained boundary at {point:?} has {} sharp images",
                    found.len()
                )));
            }
        }

        // A closed sharp circle the retained edge runs into (a seam reaching
        // a removed rim).
        let mut closed = Vec::new();
        for &member in &members {
            let MemberSharp::Edge(index) = self.cluster.members[member].sharp else {
                continue;
            };
            let sharp = &self.cluster.sharp_edges[index];
            let SharpCarrier::Circle {
                center,
                axis,
                radius,
            } = sharp.carrier
            else {
                continue;
            };
            if !retained.iter().all(|face| sharp.supports.contains(face)) {
                continue;
            }
            let planar = radial(point - center, axis);
            let length = planar.length();
            if length <= tolerance_at(center, self.scale) {
                continue;
            }
            // The foot on the recorded circle, through the conditioning
            // gate (`radius / length` amplifies the rounding of `planar`),
            // read in the circle's own frame and carrying the bound the
            // circle was recorded within (#2167).
            let Ok(image) = (Section::Circle {
                center,
                axis,
                radius,
            })
            .projected_in_place(point, self.errors.of(index)) else {
                continue;
            };
            // An open arc takes the point only strictly between its ends: a
            // periodic support's seam ruling standing on a band cut round
            // part of its foot (a chamfer round a boss foot).
            if let Some([a, b]) = sharp.ends {
                let circle = Circle3D::new(center, axis, radius).map_err(OperationsError::Math)?;
                let (pa, pb) = (
                    self.cluster.sharp_vertices[a].point,
                    self.cluster.sharp_vertices[b].point,
                );
                let (from, to) = if on_ccw_arc(&circle, pa, pb, sharp.midpoint) {
                    (pa, pb)
                } else {
                    (pb, pa)
                };
                let t0 = circle.project(from);
                let span = (circle.project(to) - t0).rem_euclid(TAU);
                let at = (circle.project(image) - t0).rem_euclid(TAU);
                let margin = Tolerance::new().angular;
                if !(margin..span - margin).contains(&at) {
                    continue;
                }
            }
            if on_carriers(image)? {
                closed.push((index, image));
            }
        }
        match closed.as_slice() {
            [(edge, point)] => Ok(Image::OnClosed {
                edge: *edge,
                point: *point,
            }),
            [] => Err(ambiguous(format!(
                "the retained boundary at {point:?} has no sharp image"
            ))),
            _ => Err(ambiguous(format!(
                "the retained boundary at {point:?} reaches {} closed sharp edges",
                closed.len()
            ))),
        }
    }

    /// A point of a closed sharp circle no retained edge lands on: above the
    /// smallest contact vertex of its band.
    fn closed_anchor(
        &self,
        work: &Topology,
        member: usize,
        circle: &Circle3D,
        error: f64,
    ) -> Result<Point3, OperationsError> {
        let mut best: Option<VertexId> = None;
        for &face in &self.cluster.members[member].faces {
            let face = self.source_to_work[&face];
            for oe in work.face_oriented_edges(face)? {
                let others = &self.edge_faces[&oe.edge()];
                if others.iter().any(|other| !self.is_removed(*other)) {
                    let edge = work.edge(oe.edge())?;
                    for vertex in [edge.start(), edge.end()] {
                        if best.is_none_or(|current| vertex < current) {
                            best = Some(vertex);
                        }
                    }
                }
            }
        }
        let vertex = best.ok_or_else(|| ambiguous("a removed rim has no retained contact"))?;
        let point = work.vertex(vertex)?.point();
        let planar = radial(point - circle.center(), circle.normal());
        let length = planar.length();
        if length <= tolerance_at(circle.center(), self.scale) {
            return Err(ambiguous("a removed rim's contact lies on its axis"));
        }
        Section::Circle {
            center: circle.center(),
            axis: circle.normal(),
            radius: circle.radius(),
        }
        .projected_in_place(point, error)
        .map_err(ambiguous)
    }

    /// The new loop of retained `face` from its old loop.
    fn rebuild_loop(
        &self,
        work: &Topology,
        face: FaceId,
        old: &[OrientedEdge],
        edge_image: &BTreeMap<EdgeId, EdgeId>,
        collapsed: &BTreeSet<EdgeId>,
        sharp_edges: &[Vec<EdgeId>],
    ) -> Result<Vec<OrientedEdge>, OperationsError> {
        let source = self.work_to_source[&face];
        let mut items: Vec<Item> = Vec::new();
        for &oe in old {
            if collapsed.contains(&oe.edge()) {
                continue;
            }
            if self.is_kept(oe.edge()) {
                let edge = edge_image
                    .get(&oe.edge())
                    .copied()
                    .unwrap_or_else(|| oe.edge());
                items.push(Item::Kept(OrientedEdge::new(edge, oe.is_forward())));
                continue;
            }
            let Some(member) = self.edge_faces[&oe.edge()]
                .iter()
                .find_map(|other| self.removed_face.get(other).copied())
            else {
                continue;
            };
            let MemberSharp::Edge(index) = self.cluster.members[member].sharp else {
                // A corner contact: the corner collapses to a vertex.
                continue;
            };
            if !self.cluster.sharp_edges[index].supports.contains(&source) {
                // A cross arc on an end cap: the band's sharp edge ends here.
                continue;
            }
            if matches!(items.last(), Some(Item::Sharp { edge, .. }) if *edge == index) {
                continue;
            }
            items.push(Item::Sharp {
                edge: index,
                contact: oe,
            });
        }
        if items.len() > 1
            && let (Some(Item::Sharp { edge: first, .. }), Some(Item::Sharp { edge: last, .. })) =
                (items.first(), items.last())
            && first == last
        {
            items.pop();
        }
        if items.is_empty() {
            return Err(ambiguous(format!(
                "face {} loses a whole boundary loop",
                source.index()
            )));
        }

        // Orient each sharp edge along its contact edge: both run with the
        // face on their left.
        let mut runs: Vec<Vec<OrientedEdge>> = Vec::with_capacity(items.len());
        for item in &items {
            runs.push(match *item {
                Item::Kept(oe) => vec![oe],
                Item::Sharp { edge, contact } => {
                    let pieces = &sharp_edges[edge];
                    if pieces.is_empty() {
                        return Err(ambiguous(format!("sharp edge {edge} was not built")));
                    }
                    if sharp_forward(
                        work,
                        contact,
                        pieces,
                        &self.cluster.sharp_edges[edge].carrier,
                    )? {
                        pieces.iter().map(|e| OrientedEdge::new(*e, true)).collect()
                    } else {
                        pieces
                            .iter()
                            .rev()
                            .map(|e| OrientedEdge::new(*e, false))
                            .collect()
                    }
                }
            });
        }
        // A closed circle split into arcs starts where the loop arrives.
        for index in 0..runs.len() {
            let Item::Sharp { edge, .. } = items[index] else {
                continue;
            };
            if self.cluster.sharp_edges[edge].ends.is_some() || runs[index].len() < 2 {
                continue;
            }
            if runs.len() == 1 {
                continue;
            }
            let previous = &runs[(index + runs.len() - 1) % runs.len()];
            let arrive = oriented_end(work, previous[previous.len() - 1])?;
            let mut run = runs[index].clone();
            if let Some(offset) = run
                .iter()
                .map(|oe| oriented_start(work, *oe))
                .collect::<Result<Vec<_>, _>>()?
                .iter()
                .position(|vertex| *vertex == arrive)
            {
                run.rotate_left(offset);
                runs[index] = run;
            }
        }
        // An open sharp arc split by a retained edge landing inside it (a
        // seam ruling on a band cut round part of a foot) meets the loop once
        // per contact: each contact takes the pieces from where the loop
        // arrives to where it leaves.
        //
        // A retained edge can also land on one END of the open sharp edge
        // while splitting the band's contact in two (a periodic support's
        // seam ruling standing on a shoulder band whose contact runs on past
        // the sharp vertex into the next band's end: a rebuilt
        // unequal-radius corner, B274). The contact beyond that end restores
        // no part of the sharp edge: the loop arrives at and leaves from the
        // same end vertex, and that occurrence contributes nothing.
        let mut empty = vec![false; runs.len()];
        if runs.len() > 1 {
            for index in 0..runs.len() {
                let Item::Sharp { edge, .. } = items[index] else {
                    continue;
                };
                if self.cluster.sharp_edges[edge].ends.is_none() {
                    continue;
                }
                // The loop arrives from the last run before this one that
                // still contributes edges.
                let before = (1..runs.len())
                    .map(|back| (index + runs.len() - back) % runs.len())
                    .find(|&other| !empty[other])
                    .unwrap_or(index);
                let previous = &runs[before];
                let next = &runs[(index + 1) % runs.len()];
                let arrive = oriented_end(work, previous[previous.len() - 1])?;
                let leave = oriented_start(work, next[0])?;
                let run = &runs[index];
                if arrive == leave
                    && (oriented_start(work, run[0])? == arrive
                        || oriented_end(work, run[run.len() - 1])? == arrive)
                {
                    empty[index] = true;
                    continue;
                }
                if run.len() < 2 {
                    continue;
                }
                let first = run
                    .iter()
                    .map(|oe| oriented_start(work, *oe))
                    .collect::<Result<Vec<_>, _>>()?
                    .iter()
                    .position(|vertex| *vertex == arrive);
                let last = run
                    .iter()
                    .map(|oe| oriented_end(work, *oe))
                    .collect::<Result<Vec<_>, _>>()?
                    .iter()
                    .position(|vertex| *vertex == leave);
                if let (Some(first), Some(last)) = (first, last)
                    && first <= last
                {
                    runs[index] = run[first..=last].to_vec();
                }
            }
        }
        let edges: Vec<OrientedEdge> = runs
            .into_iter()
            .zip(empty)
            .filter(|(_, empty)| !empty)
            .flat_map(|(run, _)| run)
            .collect();
        for (index, &oe) in edges.iter().enumerate() {
            let next = edges[(index + 1) % edges.len()];
            if oriented_end(work, oe)? != oriented_start(work, next)? {
                return Err(ambiguous(format!(
                    "the rebuilt loop of face {} does not close",
                    source.index()
                )));
            }
        }
        Ok(edges)
    }
}

fn radial(vector: Vec3, axis: Vec3) -> Vec3 {
    vector - axis * vector.dot(axis)
}

fn oriented_start(work: &Topology, oe: OrientedEdge) -> Result<VertexId, OperationsError> {
    Ok(oe.oriented_start(work.edge(oe.edge())?))
}

fn oriented_end(work: &Topology, oe: OrientedEdge) -> Result<VertexId, OperationsError> {
    Ok(oe.oriented_end(work.edge(oe.edge())?))
}

/// Whether `point` lies on the counter-clockwise arc from `from` to `to`.
fn on_ccw_arc(circle: &Circle3D, from: Point3, to: Point3, point: Point3) -> bool {
    let t0 = circle.project(from);
    let span = (circle.project(to) - t0).rem_euclid(TAU);
    let at = (circle.project(point) - t0).rem_euclid(TAU);
    at < span
}

/// Pieces of the counter-clockwise arc from `start` (at angle `t0`) over
/// `span` to `end`, split at the `interior` points retained edges land on.
fn open_pieces(
    work: &mut Topology,
    circle: &Circle3D,
    (start, t0): (VertexId, f64),
    (end, span): (VertexId, f64),
    interior: Vec<(Point3, VertexId)>,
    arcs: RestoredArcs,
) -> Result<Vec<EdgeId>, OperationsError> {
    let mut stops: Vec<(f64, VertexId)> = interior
        .into_iter()
        .map(|(point, vertex)| ((circle.project(point) - t0).rem_euclid(TAU), vertex))
        .collect();
    stops.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
    stops.insert(0, (0.0, start));
    stops.push((span, end));
    let stops = cut_arcs(work, circle, t0, &stops, arcs);
    let mut pieces = Vec::with_capacity(stops.len() - 1);
    for pair in stops.windows(2) {
        let [(a, from), (b, to)] = [pair[0], pair[1]];
        if b - a <= Tolerance::new().angular {
            return Err(ambiguous(
                "two retained edges land on one point of a sharp arc",
            ));
        }
        let mut edge = Edge::new(from, to, EdgeCurve::Circle(circle.clone()));
        edge.set_trim(Some((t0 + a, t0 + b)));
        pieces.push(work.add_edge(edge));
    }
    Ok(pieces)
}

/// `stops` (angles from `t0`, ascending, with their vertices) with the cut
/// points `arcs` adds between each neighbouring pair, each a new vertex on
/// `circle`.
fn cut_arcs(
    work: &mut Topology,
    circle: &Circle3D,
    t0: f64,
    stops: &[(f64, VertexId)],
    arcs: RestoredArcs,
) -> Vec<(f64, VertexId)> {
    let tol = Tolerance::new().linear;
    let mut out = Vec::with_capacity(stops.len());
    for pair in stops.windows(2) {
        let [(a, from), (b, _)] = [pair[0], pair[1]];
        out.push((a, from));
        for cut in arcs.cuts(b - a) {
            let point = circle.evaluate(t0 + a + cut);
            out.push((a + cut, work.add_vertex(Vertex::new(point, tol))));
        }
    }
    if let Some(&last) = stops.last() {
        out.push(last);
    }
    out
}

/// Pieces of a closed circle split at `points`, counter-clockwise.
fn closed_pieces(
    work: &mut Topology,
    circle: &Circle3D,
    mut points: Vec<(Point3, VertexId)>,
    arcs: RestoredArcs,
) -> Result<Vec<EdgeId>, OperationsError> {
    points.compact_sort_by(|a, b| circle.project(a.0).total_cmp(&circle.project(b.0)));
    if arcs != RestoredArcs::Predicted && !points.is_empty() {
        // Every piece, the closing one included, cut from its own start.
        let t0 = circle.project(points[0].0);
        let mut stops: Vec<(f64, VertexId)> = points
            .iter()
            .map(|&(point, vertex)| ((circle.project(point) - t0).rem_euclid(TAU), vertex))
            .collect();
        stops.push((TAU, points[0].1));
        let mut cut = cut_arcs(work, circle, t0, &stops, arcs);
        cut.pop();
        points = cut
            .into_iter()
            .map(|(angle, vertex)| (circle.evaluate(t0 + angle), vertex))
            .collect();
    }
    if points.len() == 1 {
        let t0 = circle.project(points[0].0);
        let mut edge = Edge::new(points[0].1, points[0].1, EdgeCurve::Circle(circle.clone()));
        edge.set_trim(Some((t0, t0 + TAU)));
        return Ok(vec![work.add_edge(edge)]);
    }
    let mut pieces = Vec::with_capacity(points.len());
    for index in 0..points.len() {
        let (from, start) = points[index];
        let (to, end) = points[(index + 1) % points.len()];
        let t0 = circle.project(from);
        let span = (circle.project(to) - t0).rem_euclid(TAU);
        if span <= Tolerance::new().angular {
            return Err(ambiguous("two retained edges land on one point of a rim"));
        }
        let mut edge = Edge::new(start, end, EdgeCurve::Circle(circle.clone()));
        edge.set_trim(Some((t0, t0 + span)));
        pieces.push(work.add_edge(edge));
    }
    Ok(pieces)
}

/// Retained edges the sharp body shrinks to a point, removed from every loop.
///
/// A band whose end runs over the top of a boundary face lifts that face's
/// boundary off the sharp vertex: the round on a boss's seam with a block top
/// ends on the block's side face as a quarter arc whose foot stands on the
/// side's straight seam with the boss, one ball radius above the block top.
/// The short piece of that seam between the arc's foot and the block top is
/// a retained edge whose ends both have the sharp vertex as image (one moved
/// there, the other already standing on it), so the sharp body has no such
/// edge: it is dropped, and an end that had not moved is identified with the
/// sharp vertex so the edges beyond it run into it. Iterates until no
/// further edge collapses.
fn collapse_retained_edges(
    work: &Topology,
    kept: &[EdgeId],
    vertex_image: &mut BTreeMap<VertexId, VertexId>,
    scale: f64,
) -> Result<BTreeSet<EdgeId>, OperationsError> {
    let mut collapsed = BTreeSet::new();
    loop {
        let mut changed = false;
        for &edge in kept {
            if collapsed.contains(&edge) {
                continue;
            }
            let data = work.edge(edge)?;
            let (start, end) = (data.start(), data.end());
            match (
                vertex_image.get(&start).copied(),
                vertex_image.get(&end).copied(),
            ) {
                (Some(a), Some(b)) if a == b => {}
                (Some(image), None) | (None, Some(image)) => {
                    let still = if vertex_image.contains_key(&start) {
                        end
                    } else {
                        start
                    };
                    let target = work.vertex(image)?.point();
                    let standing = work.vertex(still)?.point();
                    if (target - standing).length() > tolerance_at(target, scale) {
                        continue;
                    }
                    vertex_image.insert(still, image);
                }
                _ => continue,
            }
            collapsed.insert(edge);
            changed = true;
        }
        if !changed {
            return Ok(collapsed);
        }
    }
}

/// Distance from `point` to the closed-form carrier of retained `edge`.
fn carrier_distance(work: &Topology, edge: EdgeId, point: Point3) -> Result<f64, OperationsError> {
    let data = work.edge(edge)?;
    match data.curve() {
        EdgeCurve::Line => {
            let a = work.vertex(data.start())?.point();
            let b = work.vertex(data.end())?.point();
            let direction = (b - a)
                .normalize()
                .map_err(|_| ambiguous(format!("retained edge {} is degenerate", edge.index())))?;
            Ok(radial(point - a, direction).length())
        }
        EdgeCurve::Circle(circle) => {
            let offset = point - circle.center();
            let height = offset.dot(circle.normal());
            let planar = radial(offset, circle.normal()).length();
            Ok(height.abs().max((planar - circle.radius()).abs()))
        }
        other => Err(ambiguous(format!(
            "retained {} edge {} would have to be re-trimmed",
            other.type_tag(),
            edge.index()
        ))),
    }
}

/// Retained `edge` with its endpoints replaced, on its own carrier and in its
/// own direction.
fn recut(
    work: &Topology,
    edge: EdgeId,
    data: &Edge,
    (start, end): (VertexId, VertexId),
    scale: f64,
) -> Result<Edge, OperationsError> {
    let old_a = work.vertex(data.start())?.point();
    let old_b = work.vertex(data.end())?.point();
    let new_a = work.vertex(start)?.point();
    let new_b = work.vertex(end)?.point();
    for point in [new_a, new_b] {
        if carrier_distance(work, edge, point)? > tolerance_at(point, scale) {
            return Err(ambiguous(format!(
                "retained edge {} cannot reach its sharp image {point:?}",
                edge.index()
            )));
        }
    }
    if start == end {
        return Err(ambiguous(format!(
            "retained edge {} collapses onto one sharp vertex",
            edge.index()
        )));
    }
    match data.curve() {
        EdgeCurve::Line => {
            if (new_b - new_a).dot(old_b - old_a) <= 0.0
                || (new_b - new_a).length() <= tolerance_at(new_a, scale)
            {
                return Err(ambiguous(format!(
                    "retained edge {} would reverse or vanish",
                    edge.index()
                )));
            }
            Ok(Edge::new(start, end, EdgeCurve::Line))
        }
        EdgeCurve::Circle(circle) => {
            if data.is_closed() {
                return Err(ambiguous(format!(
                    "retained closed circle {} touches the group",
                    edge.index()
                )));
            }
            let (t0, t1) = data.strict_domain().map_err(|error| {
                ambiguous(format!(
                    "retained arc {} has no parameter authority: {error}",
                    edge.index()
                ))
            })?;
            let shift = |t: f64, point: Point3| {
                let delta = (circle.project(point) - t + PI).rem_euclid(TAU) - PI;
                t + delta
            };
            let (n0, n1) = (shift(t0, new_a), shift(t1, new_b));
            if n1 - n0 <= Tolerance::new().angular || n1 - n0 >= TAU {
                return Err(ambiguous(format!(
                    "retained arc {} would reverse or wrap",
                    edge.index()
                )));
            }
            let mut replacement = Edge::new(start, end, EdgeCurve::Circle(circle.clone()));
            replacement.set_trim(Some((n0, n1)));
            Ok(replacement)
        }
        other => Err(ambiguous(format!(
            "retained {} edge {} would have to be re-trimmed",
            other.type_tag(),
            edge.index()
        ))),
    }
}

/// Whether a sharp edge runs forward (its pieces' natural direction) in the
/// loop that used `contact`.
fn sharp_forward(
    work: &Topology,
    contact: OrientedEdge,
    pieces: &[EdgeId],
    carrier: &SharpCarrier,
) -> Result<bool, OperationsError> {
    let data = work.edge(contact.edge())?;
    let a = work.vertex(data.start())?.point();
    let b = work.vertex(data.end())?.point();
    let (t0, t1) = data.strict_domain().map_err(|error| {
        ambiguous(format!(
            "a contact edge has no parameter authority: {error}"
        ))
    })?;
    let middle = 0.5 * (t0 + t1);
    let point = data.curve().evaluate_with_endpoints(middle, a, b);
    let mut tangent = data
        .curve()
        .tangent_with_endpoints(middle, a, b)
        .normalize()
        .map_err(|_| ambiguous("a contact edge has no tangent"))?;
    // The curve's tangent runs with its parameter, which may descend from
    // the edge's start to its end (a reversed trim, as walked contacts
    // carry); the edge runs from start to end.
    if contact.is_forward() == (t1 < t0) {
        tangent = tangent * -1.0;
    }
    let forward = match *carrier {
        SharpCarrier::Line { .. } => {
            let first = work.edge(pieces[0])?;
            let start = work.vertex(first.start())?.point();
            let end = work.vertex(first.end())?.point();
            (end - start)
                .normalize()
                .map_err(|_| ambiguous("a sharp line has no direction"))?
        }
        SharpCarrier::Circle { center, axis, .. } => axis
            .cross(radial(point - center, axis))
            .normalize()
            .map_err(|_| ambiguous("a contact edge lies on its sharp circle's axis"))?,
    };
    let cosine = tangent.dot(forward);
    if cosine.abs() < ORIENTATION_COSINE {
        return Err(ambiguous(
            "a contact edge does not run along its sharp edge",
        ));
    }
    Ok(cosine > 0.0)
}

// ---------------------------------------------------------------------------
// Postconditions and history.

fn postconditions(work: &Topology, solid: SolidId) -> Result<(), OperationsError> {
    let report = remus_check::validate::validate_solid(
        work,
        solid,
        &remus_check::validate::ValidateOptions::default(),
    )?;
    if !report.is_valid() {
        let detail = report
            .issues
            .iter()
            .filter(|issue| issue.severity == remus_check::validate::Severity::Error)
            .take(3)
            .map(|issue| format!("{} ({:?})", issue.description, issue.entity))
            .collect::<Vec<_>>()
            .join("; ");
        return Err(rebuild_failed(format!(
            "the sharp body fails validation with {} error(s): {detail}",
            report.error_count()
        )));
    }
    if crate::measure::solid_volume(work, solid, 0.05)? <= 0.0 {
        return Err(rebuild_failed("the sharp body encloses no volume"));
    }
    Ok(())
}

fn history(
    topo: &Topology,
    solid: SolidId,
    cluster: &BlendCluster,
    removed: &[usize],
    copied: &CopiedSolidEntities,
    built: &Built,
    output: &CopiedSolidEntities,
) -> Result<SharpRestoration, OperationsError> {
    let lost = || rebuild_failed("the sharp body lost an entity in its final copy");
    let final_edge = |edge: EdgeId| output.edge_map.get(&edge.index()).copied();
    let final_vertex = |vertex: VertexId| output.vertex_map.get(&vertex.index()).copied();

    let mut work_to_source: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for source in remus_topology::explorer::solid_faces(topo, solid)? {
        let work = copied
            .face_map
            .get(&source.index())
            .copied()
            .ok_or_else(lost)?;
        work_to_source.insert(work, source);
    }
    let mut faces = Vec::with_capacity(built.faces.len());
    let mut evolution = EvolutionMap::exact();
    for &work in &built.faces {
        let source = work_to_source[&work];
        let result = output
            .face_map
            .get(&work.index())
            .copied()
            .ok_or_else(lost)?;
        faces.push((source, result));
        evolution.add_modified(source.index(), result.index());
    }
    for &member in removed {
        for &face in &cluster.members[member].faces {
            evolution.add_deleted(face.index());
        }
    }

    let sharp_edges = built
        .sharp_edges
        .iter()
        .map(|pieces| {
            pieces
                .iter()
                .map(|piece| final_edge(*piece).ok_or_else(lost))
                .collect::<Result<Vec<_>, _>>()
        })
        .collect::<Result<Vec<_>, _>>()?;
    let sharp_vertices = built
        .sharp_vertices
        .iter()
        .map(|vertex| {
            vertex
                .map(|vertex| final_vertex(vertex).ok_or_else(lost))
                .transpose()
        })
        .collect::<Result<Vec<_>, _>>()?;

    let mut boundary_history = Vec::new();
    let mut retrimmed_edges = Vec::new();
    let mut source_edges: Vec<EdgeId> = remus_topology::explorer::solid_edges(topo, solid)?;
    source_edges.compact_sort_unstable();
    for source in source_edges {
        let work = copied
            .edge_map
            .get(&source.index())
            .copied()
            .ok_or_else(lost)?;
        let image = built.edge_image.get(&work).copied().unwrap_or(work);
        let result = final_edge(image);
        if built.edge_image.contains_key(&work)
            && let Some(result) = result
        {
            retrimmed_edges.push((source, result));
        }
        boundary_history.push((
            EntityKey::edge(source.index()),
            result.map(|edge| EntityKey::edge(edge.index())),
        ));
    }
    let mut source_vertices: Vec<VertexId> = remus_topology::explorer::solid_vertices(topo, solid)?;
    source_vertices.compact_sort_unstable();
    for source in source_vertices {
        let work = copied
            .vertex_map
            .get(&source.index())
            .copied()
            .ok_or_else(lost)?;
        let image = built.vertex_image.get(&work).copied().unwrap_or(work);
        boundary_history.push((
            EntityKey::vertex(source.index()),
            final_vertex(image).map(|vertex| EntityKey::vertex(vertex.index())),
        ));
    }
    // Callers binary-search this by source key, and keys order vertices
    // before edges: sort it, edges and vertices together.
    boundary_history.compact_sort_unstable_by_key(|(source, _)| *source);
    Ok(SharpRestoration {
        solid: output.solid,
        removed: removed.to_vec(),
        faces,
        sharp_edges,
        sharp_vertices,
        retrimmed_edges,
        evolution,
        boundary_history,
    })
}

#[cfg(test)]
mod tests;
