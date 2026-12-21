//! Direct edits through a recognized blend group: recognize the group,
//! remove it to sharp, edit the sharp body exactly, re-fillet in planned
//! order.
//!
//! Three edits take this route when their per-band paths refuse:
//!
//! - [`resize_band_through_group`]: a band's radius
//!   ([`crate::resize_blend::resize_blend`]). The whole group is removed and
//!   re-filleted with the band at its new radius; every other member keeps
//!   its recorded radius.
//! - [`resize_cylinder_through_group`]: a cylindrical support's radius
//!   ([`crate::push_pull::resize_cylindrical_face`]), such as a boss whose
//!   seams, shoulder and the block edges running into them are filleted. The
//!   group is removed, the sharp wall is resized by the exact partial-turn
//!   path, the restored sharp edges are carried through that edit's edge
//!   history, and the group is re-filleted at its recorded radii.
//! - [`fillet_through_blend_group`]: a new fillet whose tangent chain runs
//!   into a group ([`crate::blend_ops::fillet_cascade`], after the engines
//!   and the smaller-band reorder refuse). The group is removed, the new
//!   edges are found again on the sharp body through the removal's edge
//!   history, and they join the re-fillet plan as one more stage, placed in
//!   the planner's order (concave before convex, larger radii first).
//!
//! A draft of faces that carry blends goes through its groups the same way;
//! that route removes several groups and has its own module (`draft_route`).
//!
//! The removal restores a rim as one closed circle and an arc as one edge.
//! When no planned order re-fillets the group on that body, the band and
//! cylinder routes remove the group once more with every restored arc cut
//! below a half turn, as a primitive's circle is cut, and run the same edit,
//! plans and postconditions on it (#1746: a boss rim and a 270-degree bottom
//! arc that rebuild only as quarter-like arcs). Groups the first restoration
//! rebuilds never reach this retry.
//!
//! A body whose rounded cap was lowered into its shoulder with sampled
//! permission has no group recognizable as it stands (its rim bands roll on
//! sampled corner patches); the band and cylinder routes edit it with the cap
//! lifted clear and lower the cap back afterwards (`joined_cap`), and so does
//! the fillet route.
//!
//! The whole route runs on a private copy of the solid; only the finished,
//! verified result is copied into the caller's arena (inside a
//! transaction). Any refusal (the sharp edit, an unbuildable radius set, a
//! postcondition) leaves the caller's topology exactly as it was, handle
//! slots included, and no intermediate body is left behind on success. A
//! group that is not recognized, or cannot be removed to sharp, is not the
//! route's to answer: it returns `None` and the caller keeps its own refusal.
//!
//! Face evolution is composed source to sharp to edited to result, which
//! leaves every member deleted and every rebuilt blend generated. A member
//! keeps its identity in one of two ways:
//!
//! - by record: when every step kept its construction record, a member is
//!   the one face the re-blend built between that member's root supports
//!   (`members_by_record`), read without the result's geometry;
//! - by support incidence, read from the result's adjacency and carriers
//!   (`carry_member_identities`). That is a geometric inference, never
//!   claimed as construction history on its own.
//!
//! The map stays construction history only when the two agree: the
//! identities carried are the ones incidence finds, each of them named by
//! the records (`proven`). A pair only the records name is not carried (a
//! closure built from a rebuilt band reads as built between that band's
//! supports), and an identity only incidence finds makes the map the
//! inferred one, as a whole. Ambiguous members remain deleted/generated
//! either way.
//!
//! WASM module tier: `core` (reached from `resizeBlend` and
//! `resizeCylindricalFace`).

mod repeated_refusal;

use remus_math::compact_sort::CollectBTreeSet;
use std::cell::Cell;
use std::collections::{BTreeMap, BTreeSet};

use remus_blend::{BlendEngine, BlendResult};
use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::DetLookupHashMap;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::journal::{EntityKey, EntityKind};
use remus_topology::solid::SolidId;

use super::joined_cap::{CapLift, lift_joined_cap, lower_joined_cap};
use super::reblend::{
    Gate, ReblendStage, compose_evolution, plan_reblend, reblend_restoration,
    reblend_restoration_gated,
};
use super::remove::{RestoredArcs, has_long_arc, remove_freshly_recognized_cluster};
use super::{
    BlendCluster, BlendClusterError, BlendMemberKind, Convexity, SharpErrors, SharpRestoration,
    StageBlend, recognize, recognize_blend_cluster,
};
use crate::OperationsError;
use crate::copy::{CopiedSolidEntities, copy_solid_between_with_entity_map};
use crate::error_payloads::DiameterRefusalCause;
use crate::evolution::EvolutionMap;
use crate::resize_blend::{ResizeBlendError, ResizeBlendResult};

/// A direct edit that went through a blend group.
#[derive(Debug, Clone)]
pub struct GroupEdit {
    /// The edited solid.
    pub solid: SolidId,
    /// Face evolution from the input solid to [`Self::solid`].
    pub evolution: EvolutionMap,
    /// The re-fillet plan that rebuilt the group.
    pub stages: Vec<ReblendStage>,
    /// The engine each stage ran on.
    pub engines: Vec<BlendEngine>,
}

/// What a route built on the private arena.
pub(super) struct Built {
    solid: SolidId,
    /// The face (on the private copy) the group was recognized from.
    seed: FaceId,
    evolution: EvolutionMap,
    stages: Vec<ReblendStage>,
    engines: Vec<BlendEngine>,
}

/// The value-independent half of a group edit: the solid copied into a
/// private arena, its group recognized there and removed to the sharp
/// parent. [`build_band`] and [`build_cylinder`] finish an edit on (a clone
/// of) [`Self::work`]; [`copy_out`] brings the result back.
#[derive(Clone)]
pub(super) struct SharpGroup {
    /// The private arena: the copied solid and its sharp parent.
    pub(super) work: Topology,
    /// `(copy face index, source face index)`, ascending.
    pub(super) inputs: Vec<(usize, usize)>,
    /// The edited face on the copy.
    pub(super) seed: FaceId,
    /// The group, recognized on the copy.
    pub(super) cluster: BlendCluster,
    /// That recognition's private bounds on the group's sharp edges.
    pub(super) errors: SharpErrors,
    /// The sharp parent on the copy.
    pub(super) restoration: SharpRestoration,
    /// The joined cap lifted clear of its shoulder before the group was
    /// recognized, when the body's cap had been lowered into it
    /// (`joined_cap`); the edit lowers it back.
    pub(super) lift: Option<CapLift>,
    /// The body the group was recognized on (the copy, or the copy with its
    /// cap lifted), unchanged in [`Self::work`], and the seed's image there.
    pub(super) recognized: (SolidId, FaceId),
    /// Whether the group's end caps were merged into the faces they continue
    /// before it was recognized ([`support_group_merging`]): the group's
    /// faces are then the merged copy's, not images of the caller's.
    pub(super) merged: bool,
    /// The caller's end-cap faces the merge absorbed (source face indices).
    /// Each merged face takes its history from the one face it continues;
    /// the caps it absorbed are recorded deleted.
    pub(super) absorbed: Vec<usize>,
}

impl SharpGroup {
    /// The group removed again from the body it was recognized on, in
    /// `work` (the group's arena or a clone of it), with every restored arc
    /// cut below a half turn ([`RestoredArcs::UnderHalfTurn`]). `None` when
    /// [`Self::restoration`] restored no arc that would be cut.
    fn cut_restoration(
        &self,
        work: &mut Topology,
    ) -> Result<Option<SharpRestoration>, OperationsError> {
        if !has_long_arc(work, &self.restoration)? {
            return Ok(None);
        }
        remove_freshly_recognized_cluster(
            work,
            self.recognized.0,
            &self.cluster,
            &self.errors,
            RestoredArcs::UnderHalfTurn,
        )
        .map(Some)
    }

    /// `built` (on `work`) copied out into `topo` as the edit of `solid`
    /// ([`copy_out`]), with the end caps the merge absorbed
    /// ([`Self::absorbed`]) recorded deleted.
    pub(super) fn copy_out(
        &self,
        topo: &mut Topology,
        solid: SolidId,
        work: &Topology,
        built: &Built,
        before: Option<&BlendCluster>,
    ) -> Result<GroupEdit, OperationsError> {
        let mut edit = copy_out(topo, solid, work, &self.inputs, built, before)?;
        for &cap in &self.absorbed {
            edit.evolution.add_deleted(cap);
        }
        Ok(edit)
    }

    /// The image of the seed on `restoration`'s sharp body.
    fn seed_on(&self, restoration: &SharpRestoration) -> Result<FaceId, OperationsError> {
        restoration
            .faces
            .iter()
            .find_map(|&(source, result)| (source == self.recognized.1).then_some(result))
            .ok_or_else(|| lost("the edited wall did not survive the group removal"))
    }
}

/// `rebuild` on the group's restoration and, only when that refuses because
/// the group does not re-fillet ([`BlendClusterError::ReblendFailed`]) and
/// that restoration carries a closed or half-turn arc, once more on the group
/// removed with its restored arcs cut below a half turn. Nothing else
/// changes: the same sharp body, edit, plans and postconditions. When both
/// refuse, the refusal names both.
fn with_cut_arcs(
    group: &SharpGroup,
    work: &mut Topology,
    rebuild: impl Fn(&mut Topology, &SharpRestoration) -> Result<Built, OperationsError>,
) -> Result<Built, OperationsError> {
    let first = match rebuild(work, &group.restoration) {
        Ok(built) => return Ok(built),
        Err(error) => error,
    };
    let OperationsError::BlendCluster(BlendClusterError::ReblendFailed { reason }) = &first else {
        return Err(first);
    };
    let Ok(Some(cut)) = group.cut_restoration(work) else {
        return Err(first);
    };
    let _span = crate::performance::span("blend_group.cut_arcs");
    match rebuild(work, &cut) {
        Ok(built) => Ok(built),
        Err(OperationsError::BlendCluster(BlendClusterError::ReblendFailed { reason: again })) => {
            Err(BlendClusterError::ReblendFailed {
                reason: format!("{reason}; with the restored arcs cut below a half turn: {again}"),
            }
            .into())
        }
        Err(_) => Err(first),
    }
}

/// The group a route edits: the solid it was recognized on (the copy, or the
/// copy with its cap lifted), the seed's image there, the group (with its
/// private sharp-edge bounds) and the lift.
type Recognized = (
    SolidId,
    FaceId,
    (BlendCluster, SharpErrors),
    Option<CapLift>,
);

/// `seed`'s group on the copied `solid`, recognized as it stands or, when
/// the body's cap was lowered into its shoulder, with that cap lifted clear
/// first. `None` when neither recognizes a group.
fn recognize_on_copy(
    work: &mut Topology,
    solid: SolidId,
    seed: FaceId,
) -> Result<Option<Recognized>, OperationsError> {
    if let Ok(cluster) = recognize(work, solid, seed) {
        return Ok(Some((solid, seed, cluster, None)));
    }
    let Some((lifted, lifted_seed, lift)) = lift_joined_cap(work, solid, seed)? else {
        return Ok(None);
    };
    let Ok(cluster) = recognize(work, lifted, lifted_seed) else {
        return Ok(None);
    };
    Ok(Some((lifted, lifted_seed, cluster, Some(lift))))
}

/// Finish `built` on `work`: lower a lifted cap back into its shoulder.
fn finish(group: &SharpGroup, work: &mut Topology, built: Built) -> Result<Built, OperationsError> {
    let Some(lift) = &group.lift else {
        return Ok(built);
    };
    let (solid, evolution) = crate::performance::timed("blend_group.lower_cap", || {
        lower_joined_cap(work, built.solid, lift, &built.evolution)
    })?;
    Ok(Built {
        solid,
        evolution,
        ..built
    })
}

/// A private copy: the arena, its entity maps, and `(copy face index, source
/// face index)` pairs, ascending.
pub(super) type PrivateCopy = (Topology, CopiedSolidEntities, Vec<(usize, usize)>);

/// `solid` copied into a fresh arena.
pub(super) fn copy_in(topo: &Topology, solid: SolidId) -> Result<PrivateCopy, OperationsError> {
    let mut work = Topology::new();
    let copied = crate::performance::timed("blend_group.copy_in", || {
        copy_solid_between_with_entity_map(topo, &mut work, solid)
    })?;
    let mut inputs: Vec<(usize, usize)> = copied
        .face_map
        .iter()
        .map(|(&source, work)| (work.index(), source))
        .collect();
    inputs.compact_sort_unstable();
    Ok((work, copied, inputs))
}

/// The group the band containing `face` belongs to, removed to sharp on a
/// private copy, with the band's member index; and when the group is
/// recognized but does not remove to sharp on the copy as it stands, once
/// more on a copy whose end caps are merged into the faces they continue,
/// as [`support_group_merging`] does for a support's group. A body the
/// plain copy answers is answered as before.
///
/// `Ok(None)` when `face` is not a band of a recognized group or the group
/// cannot be removed to sharp. `new_radius`, when given, is checked after
/// the witness and before the removal, as [`resize_band_through_group`]
/// orders its refusals.
pub(super) fn band_group_merging(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
    expected_radius: f64,
    new_radius: Option<f64>,
) -> Result<Option<(SharpGroup, usize)>, OperationsError> {
    let (work, copied, inputs) = copy_in(topo, solid)?;
    let Some(&seed) = copied.face_map.get(&face.index()) else {
        return Ok(None);
    };
    let caps = match band_group_on(
        work,
        copied.solid,
        seed,
        inputs,
        None,
        expected_radius,
        new_radius,
    )? {
        Ok(found) => return Ok(Some(found)),
        Err(Declined::NotRemovable { caps }) if !caps.is_empty() => caps,
        Err(_) => return Ok(None),
    };
    let Some(merged) = merged_copy(topo, solid, face, &caps)? else {
        return Ok(None);
    };
    Ok(band_group_on(
        merged.work,
        merged.solid,
        merged.seed,
        merged.inputs,
        Some(merged.absorbed),
        expected_radius,
        new_radius,
    )?
    .ok())
}

/// The band containing `seed` of `solid` on the private `work`, its group
/// removed to sharp there. `absorbed` is `Some` on a copy whose end caps
/// were merged ([`band_group_merging`]).
fn band_group_on(
    mut work: Topology,
    solid: SolidId,
    seed: FaceId,
    inputs: Vec<(usize, usize)>,
    absorbed: Option<Vec<usize>>,
    expected_radius: f64,
    new_radius: Option<f64>,
) -> Result<Result<(SharpGroup, usize), Declined>, OperationsError> {
    let Some((solid, lifted_seed, (cluster, errors), lift)) =
        recognize_on_copy(&mut work, solid, seed)?
    else {
        return Ok(Err(Declined::Unrecognized));
    };
    let Some(member) = cluster.member_of(lifted_seed) else {
        return Ok(Err(Declined::Unrecognized));
    };
    let band = &cluster.members[member];
    // A band's radius, or a chamfer stripe's distance.
    if !matches!(
        band.kind,
        BlendMemberKind::Band | BlendMemberKind::ChamferBand
    ) {
        return Ok(Err(Declined::Unrecognized));
    }
    let tolerance = Tolerance::new();
    if !tolerance.approx_eq(expected_radius, band.radius) {
        return Err(ResizeBlendError::RadiusMismatch {
            expected: expected_radius,
            actual: band.radius,
        }
        .into());
    }
    if let Some(new_radius) = new_radius {
        check_band_radius(new_radius)?;
    }
    let caps_named = lift.is_none()
        && cluster
            .boundary_faces
            .iter()
            .all(|&cap| rounds_own_cap(&work, &cluster, cap));
    // A group that cannot be removed to sharp is not this route's to
    // answer: the caller keeps its own refusal.
    let Ok(restoration) = remove_freshly_recognized_cluster(
        &mut work,
        solid,
        &cluster,
        &errors,
        RestoredArcs::Predicted,
    ) else {
        let caps = if caps_named {
            source_faces(&inputs, &cluster.boundary_faces)
        } else {
            Vec::new()
        };
        return Ok(Err(Declined::NotRemovable { caps }));
    };
    Ok(Ok((
        SharpGroup {
            work,
            inputs,
            seed,
            cluster,
            errors,
            restoration,
            lift,
            recognized: (solid, lifted_seed),
            merged: absorbed.is_some(),
            absorbed: absorbed.unwrap_or_default(),
        },
        member,
    )))
}

/// The caller's face indices of the copy's `faces`, through `inputs`
/// (`(copy face index, source face index)`, ascending). Faces with no
/// source are left out.
fn source_faces(inputs: &[(usize, usize)], faces: &[FaceId]) -> Vec<usize> {
    faces
        .iter()
        .filter_map(|face| {
            inputs
                .binary_search_by_key(&face.index(), |&(copy, _)| copy)
                .ok()
                .map(|at| inputs[at].1)
        })
        .collect()
}

/// A band radius the group route can rebuild.
pub(super) fn check_band_radius(new_radius: f64) -> Result<(), OperationsError> {
    if !new_radius.is_finite() || new_radius <= Tolerance::new().linear {
        return Err(BlendClusterError::InvalidReblend {
            reason: format!("band radius must be finite and positive, got {new_radius}"),
        }
        .into());
    }
    Ok(())
}

/// The group the support `face` carries (a cylinder wall, or a planar face
/// being moved), removed to sharp on a private copy, with the face's image
/// on the sharp body; and when the group is recognized but does not remove
/// to sharp on the copy as it stands, once more on a copy whose end caps
/// are merged into the faces they continue.
///
/// `Ok(None)` when no group is recognized on `face`, `face` is itself a
/// blend, or the group cannot be removed to sharp on either copy.
///
/// The fillet engine leaves a band's end cap as a face of its own where it
/// meets a plane the band ends on (a boss seam round standing on the block
/// top or bottom), coplanar with the face it continues. Removal reads the
/// cap as a retained face the band's sharp vertex does not lie on, so the
/// group has no sharp parent. Merging the cap into the face it continues
/// changes no point of the body and leaves the sharp vertex on the faces
/// that meet there.
///
/// Only such merges are made ([`caps_and_continued_face`]): a group of
/// which all but one face are the recognized group's end caps, each on the
/// plane of the one face it continues up to the rounding of its
/// construction ([`cap_on_plane`]). Where that face also continues another
/// group's own end cap (a second seam round ending on the same block top),
/// that cap is left as it stands ([`other_groups_caps`]). Every other face
/// of the copy is left as it stands, and with no such merge the route
/// declines. A body the plain copy
/// answers is answered as before. Each merged face takes its history from
/// the face it continues; the caps it absorbed are recorded deleted
/// ([`SharpGroup::absorbed`]).
pub(super) fn support_group_merging(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
) -> Result<Option<(SharpGroup, FaceId)>, OperationsError> {
    let (work, copied, inputs) = copy_in(topo, solid)?;
    let Some(&seed) = copied.face_map.get(&face.index()) else {
        return Ok(None);
    };
    let caps = match support_group_on(work, copied.solid, seed, inputs, None)? {
        Ok(found) => return Ok(Some(found)),
        Err(Declined::NotRemovable { caps }) if !caps.is_empty() => caps,
        Err(_) => return Ok(None),
    };
    let Some(merged) = merged_copy(topo, solid, face, &caps)? else {
        return Ok(None);
    };
    Ok(support_group_on(
        merged.work,
        merged.solid,
        merged.seed,
        merged.inputs,
        Some(merged.absorbed),
    )?
    .ok())
}

/// A private copy of `solid` whose end caps `caps` (the caller's face
/// indices) are merged into the faces they continue
/// ([`caps_and_continued_face`]), with `face`'s image on it.
struct MergedCopy {
    work: Topology,
    solid: SolidId,
    seed: FaceId,
    /// `(merged copy face index, source face index)`, ascending; every
    /// merged face has the one face it continues as its source.
    inputs: Vec<(usize, usize)>,
    /// The caps the merge absorbed (source face indices), ascending.
    absorbed: Vec<usize>,
}

/// `solid` copied into a fresh arena with its end caps `caps` merged into
/// the faces they continue. `None` when a cap has no image, no merge is
/// made, or the merge does not leave every merged face one source.
fn merged_copy(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
    caps: &[usize],
) -> Result<Option<MergedCopy>, OperationsError> {
    let _span = crate::performance::span("blend_group.merged_copy");
    let (mut work, copied, inputs) = copy_in(topo, solid)?;
    let Some(&seed) = copied.face_map.get(&face.index()) else {
        return Ok(None);
    };
    let mut caps_on_copy = BTreeSet::new();
    for source in caps {
        let Some(cap) = copied.face_map.get(source) else {
            return Ok(None);
        };
        caps_on_copy.insert(cap.index());
    }
    // Another group's caps (a second seam round ending on the same block
    // top) only tell the face the caps continue from a partition beside
    // them; they are left as they stand.
    let other_caps = other_groups_caps(&work, copied.solid, &caps_on_copy)?;
    let Ok(history) =
        crate::heal::unify_faces_with_history_selecting(&mut work, copied.solid, |topo, faces| {
            caps_and_continued_face(topo, faces, &caps_on_copy, &other_caps)
        })
    else {
        return Ok(None);
    };
    if history.faces_merged == 0 {
        return Ok(None);
    }
    let merged_into: DetLookupHashMap<usize, FaceId> = history
        .modified
        .iter()
        .map(|&(before, after)| (before.index(), after))
        .collect();
    let mut absorbed_into: BTreeMap<usize, usize> = BTreeMap::new();
    // Only counts escape this loop, independent of lookup table order.
    for after in merged_into.values() {
        *absorbed_into.entry(after.index()).or_default() += 1;
    }
    let Some(&seed) = merged_into.get(&seed.index()) else {
        return Ok(None);
    };
    // A merged face keeps the face it continues as its one source; the caps
    // it absorbed are recorded apart.
    let mut merged_inputs = Vec::with_capacity(inputs.len());
    let mut absorbed = Vec::new();
    for &(copy, source) in &inputs {
        let Some(after) = merged_into.get(&copy) else {
            return Ok(None);
        };
        if caps_on_copy.contains(&copy) && absorbed_into.get(&after.index()) > Some(&1) {
            absorbed.push(source);
        } else {
            merged_inputs.push((after.index(), source));
        }
    }
    merged_inputs.compact_sort_unstable();
    // Every copy face has one source, as `translate` reads them.
    if merged_inputs.windows(2).any(|pair| pair[0].0 == pair[1].0) || absorbed.is_empty() {
        return Ok(None);
    }
    absorbed.compact_sort_unstable();
    Ok(Some(MergedCopy {
        work,
        solid: copied.solid,
        seed,
        inputs: merged_inputs,
        absorbed,
    }))
}

/// The faces of `faces`, a group the unify plan would merge into one face,
/// to merge: the one face the group's end caps continue, first, then the
/// caps among `faces`. The group's faces other than `caps` and
/// `other_caps` (another group's own end caps, which stay as they stand)
/// must be that one face, and each cap must lie on its plane up to the
/// rounding of its construction ([`cap_on_plane`]). The merged face keeps
/// that face's carrier. `None` for any other group.
fn caps_and_continued_face(
    topo: &Topology,
    faces: &[FaceId],
    caps: &BTreeSet<usize>,
    other_caps: &BTreeSet<usize>,
) -> Option<Vec<FaceId>> {
    let mut continued = faces
        .iter()
        .filter(|face| !caps.contains(&face.index()) && !other_caps.contains(&face.index()));
    let (Some(&continued), None) = (continued.next(), continued.next()) else {
        return None;
    };
    let data = topo.face(continued).ok()?;
    let FaceSurface::Plane { normal, d } = *data.surface() else {
        return None;
    };
    let reversed = data.is_reversed();
    let merged: Vec<FaceId> = std::iter::once(continued)
        .chain(
            faces
                .iter()
                .copied()
                .filter(|face| caps.contains(&face.index())),
        )
        .collect();
    (merged.len() >= 2
        && merged[1..]
            .iter()
            .all(|&cap| cap_on_plane(topo, cap, normal, d, reversed)))
    .then_some(merged)
}

/// The end caps of every other blend group of `solid` whose bands left them
/// ([`rounds_own_cap`]). A second seam round's cap can continue the same
/// block top as the edited group's; [`caps_and_continued_face`] reads it as
/// a cap, not as a second face the edited caps could continue, and leaves
/// it as it stands. Each group is recognized from one of its member faces
/// as the body stands (no cap lifted); a group whose boundary faces are not
/// all its own caps names none, as for the edited group. `caps` are the
/// edited group's caps on the copy, whose group is skipped.
fn other_groups_caps(
    topo: &Topology,
    solid: SolidId,
    caps: &BTreeSet<usize>,
) -> Result<BTreeSet<usize>, OperationsError> {
    let mut seen: BTreeSet<usize> = BTreeSet::new();
    let mut found = BTreeSet::new();
    for face in remus_topology::explorer::solid_faces(topo, solid)? {
        if seen.contains(&face.index()) || caps.contains(&face.index()) {
            continue;
        }
        match topo.face(face)?.surface() {
            FaceSurface::Plane { .. } => continue,
            FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => {}
        }
        let Ok(cluster) = recognize_blend_cluster(topo, solid, face) else {
            continue;
        };
        if !cluster.seed_is_member {
            continue;
        }
        seen.extend(cluster.faces().iter().map(|face| face.index()));
        // The edited group itself: its caps are already named.
        if cluster
            .boundary_faces
            .iter()
            .any(|cap| caps.contains(&cap.index()))
        {
            continue;
        }
        if cluster
            .boundary_faces
            .iter()
            .all(|&cap| rounds_own_cap(topo, &cluster, cap))
        {
            found.extend(cluster.boundary_faces.iter().map(|cap| cap.index()));
        }
    }
    Ok(found)
}

/// Whether the planar face `cap` lies on the plane `n · p = d` and faces
/// the same way (`reversed`), up to the rounding the fillet engine makes
/// building it: its carrier's normal within 16 ulps of `n`, and its
/// carrier's offset, every vertex, every circle's centre and every NURBS
/// control point within 16 ulps of the cap's coordinate scale of the
/// plane, every circle's axis along `n` to 16 ulps. Merging such a cap
/// moves no point of it further than that. Any other curve, or a
/// non-positive NURBS weight, is not read.
fn cap_on_plane(topo: &Topology, cap: FaceId, n: Vec3, d: f64, reversed: bool) -> bool {
    const ULPS: f64 = 16.0 * f64::EPSILON;
    let Ok(face) = topo.face(cap) else {
        return false;
    };
    let FaceSurface::Plane {
        normal: cap_n,
        d: cap_d,
    } = *face.surface()
    else {
        return false;
    };
    if face.is_reversed() != reversed || (cap_n - n).length() > ULPS {
        return false;
    }
    let mut points = Vec::new();
    let mut axes = Vec::new();
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        let Ok(wire) = topo.wire(wire) else {
            return false;
        };
        for oriented in wire.edges() {
            let Ok(edge) = topo.edge(oriented.edge()) else {
                return false;
            };
            for vertex in [edge.start(), edge.end()] {
                let Ok(vertex) = topo.vertex(vertex) else {
                    return false;
                };
                points.push(vertex.point());
            }
            match edge.curve() {
                EdgeCurve::Line => {}
                EdgeCurve::Circle(circle) => {
                    points.push(circle.center());
                    axes.push(circle.normal());
                }
                EdgeCurve::NurbsCurve(curve) => {
                    if curve.weights().iter().any(|&weight| weight <= 0.0) {
                        return false;
                    }
                    points.extend_from_slice(curve.control_points());
                }
                EdgeCurve::Ellipse(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                    return false;
                }
            }
        }
    }
    let scale = points
        .iter()
        .flat_map(|p| [p.x().abs(), p.y().abs(), p.z().abs()])
        .fold(d.abs().max(1.0), f64::max);
    let bound = ULPS * scale;
    (cap_d - d).abs() <= bound
        && points
            .iter()
            .all(|p| (n.x().mul_add(p.x(), n.y().mul_add(p.y(), n.z() * p.z())) - d).abs() <= bound)
        && axes.iter().all(|axis| axis.cross(n).length() <= ULPS)
}

/// Whether boundary face `cap` of `cluster` is an end cap its bands left,
/// as the fillet engine builds one where a band runs into a plane: a planar
/// face whose every edge is either a member's (the band's end section) or
/// lies on a support the band rolls on (the trace of that support on the
/// cap's plane: a line on a support plane or along a support cylinder's
/// ruling, an arc of at most a half turn on a support plane or round a
/// support cylinder), and whose every vertex ends a member's edge or is one
/// of the group's predicted sharp vertices. A face the caller partitioned
/// beside a band (a coplanar piece reaching past the round) is not one.
/// Every distance is held to an absolute bound ([`within_linear`]), so moving
/// the body does not change the answer.
fn rounds_own_cap(topo: &Topology, cluster: &BlendCluster, cap: FaceId) -> bool {
    let Ok(face) = topo.face(cap) else {
        return false;
    };
    if !matches!(face.surface(), FaceSurface::Plane { .. }) {
        return false;
    }
    let wires_of = |face: FaceId| {
        topo.face(face)
            .ok()
            .map(|data| {
                std::iter::once(data.outer_wire())
                    .chain(data.inner_wires().iter().copied())
                    .collect::<Vec<_>>()
            })
            .unwrap_or_default()
    };
    let mut member_edges = BTreeSet::new();
    for member in cluster.faces() {
        for wire in wires_of(member) {
            let Ok(wire) = topo.wire(wire) else {
                return false;
            };
            member_edges.extend(wire.edges().iter().map(|oe| oe.edge().index()));
        }
    }
    let mut supports = Vec::with_capacity(cluster.supports.len());
    for &support in &cluster.supports {
        let Ok(data) = topo.face(support) else {
            return false;
        };
        supports.push(data.surface().clone());
    }
    // Ends of the band's own sections, and every other vertex.
    let mut section_ends = BTreeSet::new();
    let mut others = Vec::new();
    for wire in wires_of(cap) {
        let Ok(wire) = topo.wire(wire) else {
            return false;
        };
        for oriented in wire.edges() {
            let Ok(edge) = topo.edge(oriented.edge()) else {
                return false;
            };
            let (Ok(start), Ok(end)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                return false;
            };
            let (a, b) = (start.point(), end.point());
            if member_edges.contains(&oriented.edge().index()) {
                section_ends.extend([edge.start().index(), edge.end().index()]);
                continue;
            }
            others.extend([(edge.start().index(), a), (edge.end().index(), b)]);
            let on_support = supports
                .iter()
                .any(|surface| edge_on_support(edge.curve(), a, b, surface));
            let short = match edge.curve() {
                EdgeCurve::Circle(_) => edge
                    .strict_domain()
                    .is_ok_and(|(t0, t1)| (t1 - t0).abs() <= std::f64::consts::PI),
                EdgeCurve::Line
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => true,
            };
            if !on_support || !short {
                return false;
            }
        }
    }
    !section_ends.is_empty()
        && others.iter().all(|&(index, point)| {
            section_ends.contains(&index)
                || cluster.sharp_vertices.iter().any(|sharp| {
                    within_linear(
                        (sharp.point - point).length(),
                        &[magnitude(sharp.point), magnitude(point)],
                    )
                })
        })
}

/// The largest coordinate magnitude of `p`.
fn magnitude(p: Point3) -> f64 {
    p.x().abs().max(p.y().abs()).max(p.z().abs())
}

/// Whether the computed `length` is within the model's linear tolerance,
/// plus the rounding (16 ulps) of the largest of `magnitudes`, the
/// coordinates it was computed from: an absolute bound, so a body decides the
/// same wherever it stands.
fn within_linear(length: f64, magnitudes: &[f64]) -> bool {
    let scale = magnitudes.iter().copied().fold(0.0, f64::max);
    length <= 16.0f64.mul_add(f64::EPSILON * scale, Tolerance::default().linear)
}

/// Whether the cap edge `curve` from `a` to `b` lies on `support`, every
/// distance within [`within_linear`]: a line on a support plane or along a
/// support cylinder's ruling, a circle on a support plane or round a support
/// cylinder. A circle's tilt counts as the distance it moves its rim.
fn edge_on_support(curve: &EdgeCurve, a: Point3, b: Point3, support: &FaceSurface) -> bool {
    let ends = [magnitude(a), magnitude(b)];
    match (curve, support) {
        (EdgeCurve::Line, FaceSurface::Plane { normal, d }) => [a, b].iter().all(|&p| {
            within_linear(
                (normal.dot(Vec3::new(p.x(), p.y(), p.z())) - d).abs(),
                &[magnitude(p), d.abs()],
            )
        }),
        (EdgeCurve::Line, FaceSurface::Cylinder(cylinder)) => {
            let axis = cylinder.axis();
            let origin = magnitude(cylinder.origin());
            let off = |p: Point3| {
                let r = p - cylinder.origin();
                (r - axis * r.dot(axis)).length()
            };
            within_linear((b - a).cross(axis).length(), &ends)
                && [a, b].iter().all(|&p| {
                    within_linear(
                        (off(p) - cylinder.radius()).abs(),
                        &[magnitude(p), origin, cylinder.radius()],
                    )
                })
        }
        (EdgeCurve::Circle(circle), FaceSurface::Plane { normal, d }) => {
            let c = circle.center();
            within_linear(
                circle.normal().cross(*normal).length() * circle.radius(),
                &[circle.radius()],
            ) && within_linear(
                (normal.dot(Vec3::new(c.x(), c.y(), c.z())) - d).abs(),
                &[magnitude(c), d.abs()],
            )
        }
        (EdgeCurve::Circle(circle), FaceSurface::Cylinder(cylinder)) => {
            let r = circle.center() - cylinder.origin();
            let centres = [magnitude(circle.center()), magnitude(cylinder.origin())];
            within_linear(
                circle.normal().cross(cylinder.axis()).length() * circle.radius(),
                &[circle.radius()],
            ) && within_linear(r.cross(cylinder.axis()).length(), &centres)
                && within_linear(
                    (circle.radius() - cylinder.radius()).abs(),
                    &[circle.radius(), cylinder.radius()],
                )
        }
        (
            EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_),
            FaceSurface::Plane { .. }
            | FaceSurface::Cylinder(_)
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_),
        ) => false,
    }
}

/// Why [`support_group_on`] found no group to edit.
enum Declined {
    /// The edited face is a member of the group.
    SeedIsMember,
    /// No group is recognized on the edited face.
    Unrecognized,
    /// The group does not remove to sharp. `caps` are its end caps (the
    /// caller's face indices), empty when it was recognized on a lifted
    /// cap or a boundary face is not a cap its bands left
    /// ([`rounds_own_cap`]).
    NotRemovable { caps: Vec<usize> },
}

/// The group the face `seed` of `solid` on the private `work` carries,
/// removed to sharp there. `absorbed` is `Some` on a copy whose end caps
/// were merged ([`support_group_merging`]).
fn support_group_on(
    mut work: Topology,
    solid: SolidId,
    seed: FaceId,
    inputs: Vec<(usize, usize)>,
    absorbed: Option<Vec<usize>>,
) -> Result<Result<(SharpGroup, FaceId), Declined>, OperationsError> {
    let Some((solid, lifted_seed, (cluster, errors), lift)) =
        recognize_on_copy(&mut work, solid, seed)?
    else {
        return Ok(Err(Declined::Unrecognized));
    };
    if cluster.seed_is_member {
        return Ok(Err(Declined::SeedIsMember));
    }
    // Caps are named only when every boundary face is one the bands left
    // themselves; a face the caller partitioned beside them names none.
    let caps_named = lift.is_none()
        && cluster
            .boundary_faces
            .iter()
            .all(|&cap| rounds_own_cap(&work, &cluster, cap));
    // A group that cannot be removed to sharp is not this route's to
    // answer: the caller keeps its own refusal.
    let Ok(restoration) = remove_freshly_recognized_cluster(
        &mut work,
        solid,
        &cluster,
        &errors,
        RestoredArcs::Predicted,
    ) else {
        let caps = if caps_named {
            source_faces(&inputs, &cluster.boundary_faces)
        } else {
            Vec::new()
        };
        return Ok(Err(Declined::NotRemovable { caps }));
    };
    let group = SharpGroup {
        work,
        inputs,
        seed,
        cluster,
        errors,
        restoration,
        lift,
        recognized: (solid, lifted_seed),
        merged: absorbed.is_some(),
        absorbed: absorbed.unwrap_or_default(),
    };
    let wall = group.seed_on(&group.restoration)?;
    Ok(Ok((group, wall)))
}

/// Re-fillet `group` on `work` (its arena, or a clone of it) with band
/// `member` at `new_radius`.
pub(super) fn build_band(
    group: &SharpGroup,
    mut work: Topology,
    member: usize,
    new_radius: f64,
    gate: Gate,
) -> Result<(Topology, Built), OperationsError> {
    let radii = BTreeMap::from([(member, new_radius)]);
    let built = with_cut_arcs(group, &mut work, |work, restoration| {
        let plans = plan_reblend(&group.cluster, &restoration.removed, &radii)?;
        let rebuilt = reblend_restoration_gated(
            work,
            restoration.solid,
            &restoration.sharp_edges,
            &plans,
            gate,
        )?;
        Ok(Built {
            solid: rebuilt.solid,
            seed: group.seed,
            evolution: compose_evolution(&restoration.evolution, &rebuilt.evolution),
            stages: rebuilt.stages,
            engines: rebuilt.engines,
        })
    })?;
    let built = finish(group, &mut work, built)?;
    Ok((work, built))
}

/// Resize the sharp `wall` of `group` on `work` (its arena, or a clone of
/// it) to `new_radius` and re-fillet the group at its recorded radii.
pub(super) fn build_cylinder(
    group: &SharpGroup,
    mut work: Topology,
    wall: FaceId,
    new_radius: f64,
    gate: Gate,
) -> Result<(Topology, Built), OperationsError> {
    let built = with_cut_arcs(group, &mut work, |work, restoration| {
        let wall = if restoration.solid == group.restoration.solid {
            wall
        } else {
            group.seed_on(restoration)?
        };
        resize_and_reblend(group, work, restoration, wall, new_radius, gate)
    })
    .map_err(|error| diameter_refusal(error, new_radius))?;
    let built =
        finish(group, &mut work, built).map_err(|error| diameter_refusal(error, new_radius))?;
    Ok((work, built))
}

/// Resize the sharp `wall` of `restoration` to `new_radius` and re-fillet
/// `group` on it at its recorded radii.
fn resize_and_reblend(
    group: &SharpGroup,
    work: &mut Topology,
    restoration: &SharpRestoration,
    wall: FaceId,
    new_radius: f64,
    gate: Gate,
) -> Result<Built, OperationsError> {
    let (edited, pairs) = crate::performance::timed("blend_group.sharp_edit", || {
        crate::push_pull::resize_cylindrical_face_with_entity_evolution(
            work,
            restoration.solid,
            wall,
            new_radius,
        )
    })?;
    reblend_edited(
        group,
        work,
        restoration,
        edited.solid,
        &edited.evolution,
        &pairs,
        gate,
    )
}

/// Re-fillet `group` at its recorded radii on `edited`, the sharp body of
/// `restoration` after an exact edit whose edge history is `pairs`: every
/// restored sharp edge is carried through that history first.
fn reblend_edited(
    group: &SharpGroup,
    work: &mut Topology,
    restoration: &SharpRestoration,
    edited: SolidId,
    edit_evolution: &EvolutionMap,
    pairs: &[(EntityKey, EntityKey)],
    gate: Gate,
) -> Result<Built, OperationsError> {
    // An edge the edit cut in two (a rim arc split to move a cylinder's
    // seam clear of a face move) has one pair per piece.
    let mut edge_images: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (source, target) in pairs {
        if source.kind == EntityKind::Edge && target.kind == EntityKind::Edge {
            edge_images
                .entry(source.index)
                .or_default()
                .push(target.index);
        }
    }
    let mut sharp_edges: Vec<Vec<EdgeId>> = Vec::with_capacity(restoration.sharp_edges.len());
    for edges in &restoration.sharp_edges {
        let mut carried = Vec::with_capacity(edges.len());
        for edge in edges {
            let images = edge_images.get(&edge.index()).ok_or_else(|| {
                lost(format!(
                    "restored sharp edge {} has no image through the sharp edit",
                    edge.index()
                ))
            })?;
            for &index in images {
                carried.push(work.edge_id_from_index(index).ok_or_else(|| {
                    lost(format!(
                        "restored sharp edge {}'s image {index} is not in the arena",
                        edge.index()
                    ))
                })?);
            }
        }
        sharp_edges.push(carried);
    }
    let plans = plan_reblend(&group.cluster, &restoration.removed, &BTreeMap::new())?;
    let retry_plans = gate == Gate::Full && plans.len() > 1;
    let rebuilt = repeated_refusal::during(retry_plans, || {
        let mut rebuild = || reblend_restoration_gated(work, edited, &sharp_edges, &plans, gate);
        if retry_plans {
            remus_check::properties::face_integrator::with_fitted_edge_readings(rebuild)
        } else {
            rebuild()
        }
    })?;
    Ok(Built {
        solid: rebuilt.solid,
        seed: group.seed,
        evolution: compose_evolution(
            &compose_evolution(&restoration.evolution, edit_evolution),
            &rebuilt.evolution,
        ),
        stages: rebuilt.stages,
        engines: rebuilt.engines,
    })
}

/// Change the radius of the band containing `face` by removing its whole
/// blend group to sharp and re-filleting it with the band at `new_radius`.
///
/// Returns `Ok(None)` when `face` is not a band of a recognized group, when
/// the group cannot be removed to its sharp parent, or when the group is
/// found only after merging the copy's end caps (`band_group_merging`) and
/// does not build (the caller keeps its own refusal). `expected_radius`
/// must match the band's measured radius.
///
/// # Errors
///
/// [`ResizeBlendError::RadiusMismatch`] for a wrong witness,
/// [`BlendClusterError::InvalidReblend`] for a non-positive radius, and
/// [`BlendClusterError::ReblendFailed`] when the radius set does not build.
/// The topology is unchanged on every error.
pub fn resize_band_through_group(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    expected_radius: f64,
    new_radius: f64,
) -> Result<Option<ResizeBlendResult>, OperationsError> {
    let Some((mut group, member)) =
        band_group_merging(topo, solid, face, expected_radius, Some(new_radius))?
    else {
        return Ok(None);
    };
    let merged = group.merged;
    let work = std::mem::take(&mut group.work);
    let edit =
        build_band(&group, work, member, new_radius, Gate::current()).and_then(|(work, built)| {
            let before = source_cluster(topo, &group);
            group.copy_out(topo, solid, &work, &built, before.as_ref())
        });
    match edit {
        Ok(edit) => Ok(Some(ResizeBlendResult {
            solid: edit.solid,
            evolution: edit.evolution,
        })),
        // A group found only on the merged copy answers only when it builds:
        // otherwise the caller keeps the refusal it has without this route.
        Err(_) if merged => Ok(None),
        Err(error) => Err(error),
    }
}

/// Resize the cylindrical support `face` to `new_radius` through the blend
/// group it supports: remove the group to sharp, resize the sharp wall
/// exactly, and re-fillet the group at its recorded radii.
///
/// Returns `Ok(None)` when no blend group is recognized on `face`, when
/// `face` is itself a blend, when the group cannot be removed to its
/// sharp parent, or when the group is found only after merging the copy's
/// coplanar faces (`support_group_merging`) and does not build (the
/// caller keeps its own refusal).
///
/// # Errors
///
/// The exact sharp resize's refusals (a wall that would meet another face is a typed topology
/// change), and [`BlendClusterError::ReblendFailed`] when the group does not
/// build on the resized body. The topology is unchanged on every error.
pub fn resize_cylinder_through_group(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    new_radius: f64,
) -> Result<Option<GroupEdit>, OperationsError> {
    let Some((mut group, wall)) = support_group_merging(topo, solid, face)? else {
        return Ok(None);
    };
    let work = std::mem::take(&mut group.work);
    let edit = build_cylinder(&group, work, wall, new_radius, Gate::current()).and_then(
        |(work, built)| {
            let before = source_cluster(topo, &group);
            group.copy_out(topo, solid, &work, &built, before.as_ref())
        },
    );
    match edit {
        Ok(edit) => Ok(Some(edit)),
        Err(error) if declines_after(&group, &error) => Ok(None),
        Err(error) => Err(error),
    }
}

/// Whether a cylinder resize through `group` that refused with `error`
/// declines instead, so the caller keeps the refusal it has without the
/// group route. A group found only on the merged copy answers only when it
/// builds. A group read only through a concave chamfer band (a chamfered
/// boss foot, which earlier recognition did not read) replaces the caller's
/// refusal only with a typed limit, the sharp resize's proof that the wall
/// meets another face at this diameter, which the bevel at the foot cannot
/// undo. The prepared cylinder edit applies the same rule to its commits
/// and frames.
pub(super) fn declines_after(group: &SharpGroup, error: &OperationsError) -> bool {
    group.merged
        || (holds_concave_chamfer(&group.cluster)
            && error.refusal_kind() != crate::RefusalKind::Limit)
}

/// Whether `cluster` has a concave chamfer band, read only since filling
/// bevels became members (a chamfered boss foot).
fn holds_concave_chamfer(cluster: &BlendCluster) -> bool {
    cluster.members.iter().any(|member| {
        member.kind == BlendMemberKind::ChamferBand && member.convexity == Convexity::Concave
    })
}

/// Move planar `faces` by `distance` through the blend group they support.
///
/// The group is removed to sharp, the sharp face is moved exactly, and the
/// group is re-filleted at its recorded radii.
///
/// This is the move that re-solves a round where the face meets a separate
/// support: a block face rounded into a boss whose seam round runs into the
/// boss's round on the block top. The blend-aware move's per-band
/// remove/rebuild cannot take that band off (it ends on another band), and
/// translating the tangent chain would carry the boss with the face
/// (esaueng/remus#2018). Here the boss keeps its axis, the face meets it
/// where it now cuts the wall, and the rounds are rebuilt there.
///
/// Returns `Ok(None)` when the selection is not one planar face, no blend
/// group is recognized on it as it stands (a cap lowered into its shoulder
/// is the sampled cap join's), the group cannot be removed to its sharp
/// parent (on the copy as it stands, or with its end caps merged:
/// `support_group_merging`), or a group move is already running on this
/// thread (the caller keeps its own refusal).
///
/// # Errors
///
/// The exact sharp move's refusals (a face that would collapse or collide is
/// a typed topology change), and [`BlendClusterError::ReblendFailed`] when
/// the group does not build on the moved body, on the plain or the merged
/// copy. The topology is unchanged on every error.
pub fn move_faces_through_group(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
) -> Result<Option<GroupEdit>, OperationsError> {
    let [face] = faces else {
        return Ok(None);
    };
    if moving_through_group()
        || !distance.is_finite()
        || !matches!(topo.face(*face)?.surface(), FaceSurface::Plane { .. })
    {
        return Ok(None);
    }
    // Held for the whole route: lifting a joined cap and re-filleting run
    // face moves of their own, which must not route back in here.
    let _guard = MoveGuard::enter();
    let Some((mut group, sharp_face)) = support_group_merging(topo, solid, *face)? else {
        return Ok(None);
    };
    // A cap lowered into its shoulder with sampled permission is moved by
    // the sampled cap join, which owns that body's quality and refusals.
    if group.lift.is_some() {
        return Ok(None);
    }
    let work = std::mem::take(&mut group.work);
    let edit = build_move(&group, work, sharp_face, distance, Gate::current()).and_then(
        |(work, built)| {
            let before = source_cluster(topo, &group);
            group.copy_out(topo, solid, &work, &built, before.as_ref())
        },
    );
    // A refusal, on the plain or the merged copy, is the caller's to report
    // beside its own (the blend-aware move appends it to its refusal, whose
    // kind and code stay its own); the topology is unchanged either way.
    edit.map(Some)
}

/// Move the planar `faces` by `distance` through the blend group of the
/// blend face `blend` one of them borders.
///
/// `blend` is a foot round between a boss and the block side the move
/// slides along, or a walked seam round the moved face supports (which the
/// blend-aware move, reading only analytic bands, does not reach).
///
/// The group is recognized from `blend` on a private copy, and every selected
/// face must lie outside it, one of them a support or boundary face. The group is
/// removed to sharp, the sharp images of `faces` are moved exactly and the
/// group is re-filleted at its recorded radii, as
/// [`move_faces_through_group`] does for a face that seeds its own group.
///
/// Returns `Ok(None)` when a selected face is not planar, `blend` is not a
/// member of a recognized group a selected face supports or bounds, a
/// selected face is a member, the group cannot be removed to sharp, or a
/// group move is already running on this thread (the caller keeps its own
/// refusal).
///
/// # Errors
///
/// The exact sharp move's refusals and [`BlendClusterError::ReblendFailed`]
/// when the group does not build on the moved body. The topology is
/// unchanged on every error.
pub fn move_faces_through_neighbor_group(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    blend: FaceId,
    distance: f64,
) -> Result<Option<GroupEdit>, OperationsError> {
    if faces.is_empty() || moving_through_group() || !distance.is_finite() {
        return Ok(None);
    }
    for &face in faces {
        if !matches!(topo.face(face)?.surface(), FaceSurface::Plane { .. }) {
            return Ok(None);
        }
    }
    let _guard = MoveGuard::enter();
    let (mut work, copied, inputs) = copy_in(topo, solid)?;
    let Some(selected) = faces
        .iter()
        .map(|face| copied.face_map.get(&face.index()).copied())
        .collect::<Option<Vec<FaceId>>>()
    else {
        return Ok(None);
    };
    let Some(&blend) = copied.face_map.get(&blend.index()) else {
        return Ok(None);
    };
    let Ok((cluster, errors)) = recognize(&work, copied.solid, blend) else {
        return Ok(None);
    };
    let Some(&seed) = selected
        .iter()
        .find(|face| cluster.supports.contains(face) || cluster.boundary_faces.contains(face))
    else {
        return Ok(None);
    };
    if !cluster.seed_is_member
        || selected
            .iter()
            .any(|&face| cluster.member_of(face).is_some())
    {
        return Ok(None);
    }
    let Ok(restoration) = remove_freshly_recognized_cluster(
        &mut work,
        copied.solid,
        &cluster,
        &errors,
        RestoredArcs::Predicted,
    ) else {
        return Ok(None);
    };
    let mut group = SharpGroup {
        work,
        inputs,
        seed,
        cluster,
        errors,
        restoration,
        lift: None,
        recognized: (copied.solid, seed),
        merged: false,
        absorbed: Vec::new(),
    };
    let work = std::mem::take(&mut group.work);
    let (work, built) = build_move_with(&group, work, distance, Gate::current(), &|restoration| {
        selected
            .iter()
            .map(|&face| image_on(restoration, face))
            .collect()
    })?;
    let before = source_cluster(topo, &group);
    copy_out(topo, solid, &work, &group.inputs, &built, before.as_ref()).map(Some)
}

/// The image of `face` (on the body the group was recognized on) on
/// `restoration`'s sharp body.
fn image_on(restoration: &SharpRestoration, face: FaceId) -> Result<FaceId, OperationsError> {
    restoration
        .faces
        .iter()
        .find_map(|&(source, result)| (source == face).then_some(result))
        .ok_or_else(|| lost("a moved face did not survive the group removal"))
}

/// Move the sharp `face` of `group` on `work` (its arena, or a clone of it)
/// by `distance` and re-fillet the group at its recorded radii.
pub(super) fn build_move(
    group: &SharpGroup,
    work: Topology,
    face: FaceId,
    distance: f64,
    gate: Gate,
) -> Result<(Topology, Built), OperationsError> {
    build_move_with(group, work, distance, gate, &|restoration| {
        Ok(vec![if restoration.solid == group.restoration.solid {
            face
        } else {
            group.seed_on(restoration)?
        }])
    })
}

/// Move the faces `moved` reads on a sharp restoration of `group` (on
/// `work`, its arena or a clone of it) by `distance` and re-fillet the group
/// at its recorded radii.
fn build_move_with(
    group: &SharpGroup,
    mut work: Topology,
    distance: f64,
    gate: Gate,
    moved: &dyn Fn(&SharpRestoration) -> Result<Vec<FaceId>, OperationsError>,
) -> Result<(Topology, Built), OperationsError> {
    let built = with_cut_arcs(group, &mut work, |work, restoration| {
        let faces = moved(restoration)?;
        let (edited, pairs) = crate::performance::timed("blend_group.sharp_edit", || {
            let _guard = MoveGuard::enter();
            crate::push_pull::move_faces_with_entity_evolution(
                work,
                restoration.solid,
                &faces,
                distance,
            )
        })?;
        reblend_edited(
            group,
            work,
            restoration,
            edited.solid,
            &edited.evolution,
            &pairs,
            gate,
        )
    })?;
    let built = finish(group, &mut work, built)?;
    Ok((work, built))
}

thread_local! {
    /// Set while [`move_faces_through_group`] runs: its sharp move, cap lift
    /// and re-fillet run ordinary face moves, which must not route back into
    /// another group removal.
    static MOVING_THROUGH_GROUP: Cell<bool> = const { Cell::new(false) };
}

/// Holds [`MOVING_THROUGH_GROUP`] for the sharp move, however it ends.
struct MoveGuard {
    outer: bool,
}

impl MoveGuard {
    fn enter() -> Self {
        Self {
            outer: MOVING_THROUGH_GROUP.with(|flag| flag.replace(true)),
        }
    }
}

impl Drop for MoveGuard {
    fn drop(&mut self) {
        let outer = self.outer;
        MOVING_THROUGH_GROUP.with(|flag| flag.set(outer));
    }
}

/// Whether a group move is already running on this thread.
fn moving_through_group() -> bool {
    MOVING_THROUGH_GROUP.with(Cell::get)
}

thread_local! {
    /// Set while [`fillet_through_blend_group`] re-fillets a group: its own
    /// stages run [`crate::blend_ops::fillet_cascade`], which must not route
    /// back into another group removal.
    static FILLETING_THROUGH_GROUP: Cell<bool> = const { Cell::new(false) };
}

/// Resets [`FILLETING_THROUGH_GROUP`] when the route ends, however it ends.
struct RouteGuard;

impl Drop for RouteGuard {
    fn drop(&mut self) {
        FILLETING_THROUGH_GROUP.with(|flag| flag.set(false));
    }
}

/// Whether a group fillet is already running on this thread.
fn filleting_through_group() -> bool {
    FILLETING_THROUGH_GROUP.with(Cell::get)
}

/// Fillet `edges` at `radius` through the blend group their tangent chain
/// runs into.
///
/// The group is removed to sharp, the edges are found again on the sharp
/// body, and the group is re-filleted with them as one more stage in the
/// planner's order.
///
/// Returns `Ok(None)` when the chain meets no recognized group (or meets
/// more than one), a selected edge borders a member or is consumed by the
/// removal, the group cannot be removed to sharp, or a group fillet is
/// already running on this thread. The result's face history is reported as
/// the removal, then the re-fillet; the topology is unchanged on every error.
///
/// # Errors
///
/// [`BlendClusterError::ReblendFailed`] when no planned order builds, and the
/// planner's own refusals. The topology is unchanged on every error.
pub fn fillet_through_blend_group(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Result<Option<GroupEdit>, OperationsError> {
    let tolerance = Tolerance::new();
    if edges.is_empty()
        || !radius.is_finite()
        || radius <= tolerance.linear
        || filleting_through_group()
    {
        return Ok(None);
    }
    FILLETING_THROUGH_GROUP.with(|flag| flag.set(true));
    let _guard = RouteGuard;
    run_private(topo, solid, |work, copied| {
        let mut selected = Vec::with_capacity(edges.len());
        for edge in edges {
            let Some(&mapped) = copied.edge_map.get(&edge.index()) else {
                return Ok(None);
            };
            selected.push(mapped);
        }
        repeated_refusal::run(work, copied.solid, &selected, radius, group_fillet)
    })
}

fn group_fillet(
    work: &mut Topology,
    solid: SolidId,
    selected: &[EdgeId],
    radius: f64,
) -> Result<Option<Built>, OperationsError> {
    if let Some(built) = group_fillet_as_is(work, solid, selected, radius)? {
        return Ok(Some(built));
    }
    // A body whose cap was lowered into its shoulder has no group
    // recognizable as it stands: fillet it with the cap lifted clear, as the
    // band and cylinder routes edit it, and lower the cap back after.
    let adjacency = work.build_adjacency(solid)?;
    let Some(&seed) = selected
        .first()
        .and_then(|&edge| adjacency.faces_for_edge(edge).first())
    else {
        return Ok(None);
    };
    let Some((lifted, _, lift)) = lift_joined_cap(work, solid, seed)? else {
        return Ok(None);
    };
    let Some(lifted_selection) = selected
        .iter()
        .map(|&edge| lift.edge_image(work, edge))
        .collect::<Option<Vec<_>>>()
    else {
        return Ok(None);
    };
    let Some(built) = group_fillet_as_is(work, lifted, &lifted_selection, radius)? else {
        return Ok(None);
    };
    let (solid, evolution) = crate::performance::timed("blend_group.lower_cap", || {
        lower_joined_cap(work, built.solid, &lift, &built.evolution)
    })?;
    // The seed names the group on the copy: the lifted body's seed has no
    // source there.
    Ok(Some(Built {
        solid,
        seed,
        evolution,
        ..built
    }))
}

/// [`group_fillet`] on `solid` as it stands.
fn group_fillet_as_is(
    work: &mut Topology,
    solid: SolidId,
    selected: &[EdgeId],
    radius: f64,
) -> Result<Option<Built>, OperationsError> {
    let tolerance = Tolerance::new();
    let Ok(chain) = remus_blend::g1_chain::expand_g1_chain(work, solid, selected, tolerance) else {
        return Ok(None);
    };
    let adjacency = work.build_adjacency(solid)?;
    let mut touched: Vec<FaceId> = chain
        .iter()
        .flat_map(|&edge| adjacency.faces_for_edge(edge).iter().copied())
        .collect();
    touched.compact_sort_unstable_by_key(|face| face.index());
    touched.dedup();
    // A solid outside the placement envelope is never read (as
    // `recognize_blend_cluster` refuses it).
    let Some(&first) = touched.first() else {
        return Ok(None);
    };
    if super::within_envelope(work, solid, first).is_err() {
        return Ok(None);
    }
    // The one group the chain runs into.
    let mut recognizer = super::Recognizer::new(work, Some(solid), &adjacency);
    let mut cluster: Option<(BlendCluster, SharpErrors)> = None;
    for &face in &touched {
        if cluster
            .as_ref()
            .is_some_and(|(cluster, _)| cluster.member_of(face).is_some())
        {
            continue;
        }
        // Support seeds can recognize their neighbours, but only a proven
        // member on the chain can select a group here. Share the immutable
        // solid's measured face facts across all candidate member seeds.
        let _span = crate::performance::span("blend_group.recognize");
        if !matches!(recognizer.member_facts(face), Ok(Some(_))) {
            continue;
        }
        let Ok(members) = recognizer.close(vec![face]) else {
            continue;
        };
        let Ok(found) = super::assemble(&mut recognizer, face, &members) else {
            continue;
        };
        // A bounded group cannot be removed here; ignore it so a fillet
        // chain touching both an exact group and an unrelated bounded one
        // still proceeds on the exact group.
        if found
            .0
            .members
            .iter()
            .any(|member| member.form.is_bounded())
        {
            continue;
        }
        if cluster.is_some() {
            return Ok(None);
        }
        cluster = Some(found);
    }
    let Some((cluster, errors)) = cluster else {
        return Ok(None);
    };
    // A selected edge bordering a member would not survive the removal.
    for &edge in selected {
        if adjacency
            .faces_for_edge(edge)
            .iter()
            .any(|&face| cluster.member_of(face).is_some())
        {
            return Ok(None);
        }
    }
    let Ok(restoration) =
        remove_freshly_recognized_cluster(work, solid, &cluster, &errors, RestoredArcs::Predicted)
    else {
        return Ok(None);
    };
    // The selected edges on the sharp body, through the removal's history.
    let mut sharp_selection = Vec::with_capacity(selected.len());
    for &edge in selected {
        let key = EntityKey {
            kind: EntityKind::Edge,
            index: edge.index(),
        };
        let Ok(at) = restoration
            .boundary_history
            .binary_search_by(|(source, _)| source.cmp(&key))
        else {
            return Ok(None);
        };
        let Some(image) = restoration.boundary_history[at]
            .1
            .and_then(|target| work.edge_id_from_index(target.index))
        else {
            return Ok(None);
        };
        sharp_selection.push(image);
    }
    let mut convexity = None;
    for &edge in &sharp_selection {
        let side = match crate::query::edge_concavity(work, restoration.solid, edge, 0.1 * radius)?
        {
            crate::query::EdgeConcavity::Convex => Convexity::Convex,
            crate::query::EdgeConcavity::Concave => Convexity::Concave,
            crate::query::EdgeConcavity::Tangent | crate::query::EdgeConcavity::Unknown => {
                return Ok(None);
            }
        };
        if convexity.is_some_and(|known| known != side) {
            return Ok(None);
        }
        convexity = Some(side);
    }
    let Some(convexity) = convexity else {
        return Ok(None);
    };

    let extra = cluster.sharp_edges.len();
    let mut sharp_edges = restoration.sharp_edges.clone();
    sharp_edges.push(sharp_selection);
    let stage = ReblendStage {
        radius,
        blend: StageBlend::Fillet,
        sharp_edges: vec![extra],
        radii: Vec::new(),
    };
    // The planner's order: concave before convex, larger radii first; the
    // new stage after the group's stages of its own side and radius, and
    // before every chamfer.
    let key = |convexity: Convexity, radius: f64| (convexity, -radius);
    let mut plans = plan_reblend(&cluster, &restoration.removed, &BTreeMap::new())?;
    for plan in &mut plans {
        let position = plan
            .iter()
            .position(|existing| match existing.blend {
                StageBlend::Chamfer { .. } => true,
                StageBlend::Fillet => {
                    let side = existing
                        .sharp_edges
                        .first()
                        .and_then(|&index| cluster.sharp_edges.get(index))
                        .map_or(convexity, |sharp| cluster.members[sharp.member].convexity);
                    key(side, existing.radius)
                        .partial_cmp(&key(convexity, radius))
                        .is_some_and(std::cmp::Ordering::is_gt)
                }
            })
            .unwrap_or(plan.len());
        plan.insert(position, stage.clone());
    }
    let rebuilt = reblend_restoration(work, restoration.solid, &sharp_edges, &plans)?;
    Ok(Some(Built {
        solid: rebuilt.solid,
        seed: cluster.seed,
        evolution: compose_evolution(&restoration.evolution, &rebuilt.evolution),
        stages: rebuilt.stages,
        engines: rebuilt.engines,
    }))
}

/// A group fillet as a [`BlendResult`]: every selected edge rounded, the
/// engine the stages agree on (or mixed), no construction face origins (the
/// group was rebuilt).
pub fn group_fillet_result(edges: &[EdgeId], edit: GroupEdit) -> BlendResult {
    let engine = match edit.engines.split_first() {
        Some((first, rest)) if rest.iter().all(|engine| engine == first) => *first,
        Some(_) => BlendEngine::Mixed,
        None => BlendEngine::RollingBall,
    };
    BlendResult {
        solid: edit.solid,
        succeeded: edges.to_vec(),
        failed: Vec::new(),
        is_partial: false,
        skipped: Vec::new(),
        face_origins: None,
        engine,
    }
}

/// Run `route` on a private copy of `solid`, then copy its result into
/// `topo` and translate its face evolution from copy indices to the
/// caller's.
fn run_private(
    topo: &mut Topology,
    solid: SolidId,
    route: impl FnOnce(&mut Topology, &CopiedSolidEntities) -> Result<Option<Built>, OperationsError>,
) -> Result<Option<GroupEdit>, OperationsError> {
    let (mut work, copied, inputs) = copy_in(topo, solid)?;
    let Some(built) = route(&mut work, &copied)? else {
        return Ok(None);
    };
    copy_out(topo, solid, &work, &inputs, &built, None).map(Some)
}

thread_local! {
    /// Test hook: re-recognize the group on the caller's solid in
    /// [`copy_out`] instead of carrying the group the route recognized on
    /// its private copy (the differential oracle for [`source_cluster`]).
    #[cfg(test)]
    pub(super) static RECOGNIZE_IN_COPY_OUT: Cell<bool> = const { Cell::new(false) };
}

/// The group `group` was recognized as on its private copy, with every face
/// handle carried back to the caller's solid in `topo` through
/// `group.inputs`.
///
/// [`copy_out`] needs the group on the caller's solid to carry member
/// identities. The copy is the same content as the caller's solid, so the
/// group recognized there is the one a second recognition of the caller's
/// solid finds; carrying it back saves that recognition. Identity carrying
/// reads the group as sets (member faces, kinds and supports), so the order
/// of the carried lists does not matter. `None` when the group was
/// recognized with a joined cap lifted (that body is not the caller's) or a
/// face has no source, and [`copy_out`] recognizes the caller's solid as
/// before.
pub(super) fn source_cluster(topo: &Topology, group: &SharpGroup) -> Option<BlendCluster> {
    #[cfg(test)]
    if RECOGNIZE_IN_COPY_OUT.with(Cell::get) {
        return None;
    }
    if group.lift.is_some() || group.merged {
        return None;
    }
    reindexed(&group.cluster, |face| {
        let at = group
            .inputs
            .binary_search_by_key(&face.index(), |&(work, _)| work)
            .ok()?;
        topo.face_id_from_index(group.inputs[at].1)
    })
}

/// `cluster` with every face handle replaced by `source`'s image of it: the
/// same group read on another copy of the same body. `None` when a face has
/// no image.
pub(super) fn reindexed(
    cluster: &BlendCluster,
    source: impl Fn(FaceId) -> Option<FaceId>,
) -> Option<BlendCluster> {
    let faces = |faces: &[FaceId]| -> Option<Vec<FaceId>> {
        let mut mapped = faces
            .iter()
            .map(|&face| source(face))
            .collect::<Option<Vec<_>>>()?;
        mapped.compact_sort_unstable_by_key(|face| face.index());
        Some(mapped)
    };
    let mut members = Vec::with_capacity(cluster.members.len());
    for member in &cluster.members {
        let mut carried = member.clone();
        carried.faces = faces(&member.faces)?;
        carried.supports = faces(&member.supports)?;
        carried.root_supports = faces(&member.root_supports)?;
        members.push(carried);
    }
    let mut sharp_edges = Vec::with_capacity(cluster.sharp_edges.len());
    for edge in &cluster.sharp_edges {
        let mut carried = edge.clone();
        let [a, b] = edge.supports;
        let (a, b) = (source(a)?, source(b)?);
        carried.supports = if a.index() <= b.index() {
            [a, b]
        } else {
            [b, a]
        };
        sharp_edges.push(carried);
    }
    let mut sharp_vertices = Vec::with_capacity(cluster.sharp_vertices.len());
    for vertex in &cluster.sharp_vertices {
        let mut carried = vertex.clone();
        carried.faces = faces(&vertex.faces)?;
        sharp_vertices.push(carried);
    }
    Some(BlendCluster {
        seed: source(cluster.seed)?,
        seed_is_member: cluster.seed_is_member,
        members,
        supports: faces(&cluster.supports)?,
        boundary_faces: faces(&cluster.boundary_faces)?,
        sharp_edges,
        sharp_vertices,
        reblend_order: cluster.reblend_order.clone(),
    })
}

#[cfg(test)]
#[path = "edit/source_cluster_tests.rs"]
mod source_cluster_tests;

#[cfg(test)]
#[path = "edit/identity_carry_tests.rs"]
mod identity_carry_tests;

#[cfg(test)]
#[path = "edit/record_carry_tests.rs"]
mod record_carry_tests;

#[cfg(test)]
#[path = "edit/cap_merge_tests.rs"]
mod cap_merge_tests;

#[cfg(test)]
#[path = "edit/concave_chamfer_refusal_tests.rs"]
mod concave_chamfer_refusal_tests;

/// Copy `built` from `work` into `topo` (inside a transaction), translating
/// its face evolution from copy indices to the caller's through `inputs`
/// (`(copy face index, source face index)`, ascending) and carrying member
/// identities: the ones the support-incidence reading finds, as construction
/// history when the route's records name every one of them and as an
/// inference otherwise (see the module docs). `before` is the group
/// recognized on the source `solid` from the seed; `None` recognizes it here.
pub(super) fn copy_out(
    topo: &mut Topology,
    solid: SolidId,
    work: &Topology,
    inputs: &[(usize, usize)],
    built: &Built,
    before: Option<&BlendCluster>,
) -> Result<GroupEdit, OperationsError> {
    // The seed on the caller's solid, for re-reading its group there.
    let face = inputs
        .binary_search_by_key(&built.seed.index(), |&(work, _)| work)
        .ok()
        .and_then(|at| topo.face_id_from_index(inputs[at].1))
        .ok_or_else(|| lost("the group's seed face has no source on the edited solid"))?;
    let _copy_out = crate::performance::span("blend_group.copy_out");
    let (output, evolution) = remus_topology::transaction::run_transacted(topo, |topo| {
        let output = copy_solid_between_with_entity_map(work, topo, built.solid)?;
        let mut outputs: Vec<(usize, usize)> = output
            .face_map
            .iter()
            .map(|(&work, result)| (work, result.index()))
            .collect();
        outputs.compact_sort_unstable();
        let mut evolution = translate(&built.evolution, inputs, &outputs);
        // A body whose cap was lowered into its shoulder has no group
        // recognizable as it stands (it was edited lifted): its members keep
        // their composed deleted/generated history.
        let recognized;
        let before = if let Some(before) = before {
            Some(before)
        } else {
            recognized = recognize_blend_cluster(topo, solid, face).ok();
            recognized.as_ref()
        };
        if let Some(before) = before {
            // What incidence infers, as before; and what the route's own
            // records name. An identity is construction history only when
            // both find it: every one incidence carries must be recorded,
            // and a pair only the records name is not carried.
            let recorded = evolution
                .origin
                .is_exact()
                .then(|| members_by_record(topo, before, &evolution));
            let mut inferred = evolution.clone();
            carry_member_identities(topo, before, solid, output.solid, &mut inferred)?;
            match recorded.and_then(|pairs| proven(&pairs, &evolution, &inferred)) {
                Some(identities) => {
                    for (source, target) in identities {
                        carry(&mut evolution, source, target);
                    }
                }
                None => evolution = inferred,
            }
        }
        Ok::<_, OperationsError>((output, evolution))
    })?;
    Ok(GroupEdit {
        solid: output.solid,
        evolution,
        stages: built.stages.clone(),
        engines: built.engines.clone(),
    })
}

/// Member faces whose successor the route's own records name, as
/// `(source face, result face)` pairs in ascending source order.
///
/// `map` is the route's composed construction record, before any member is
/// carried: every member face deleted (the removal), every rebuilt blend
/// face generated from the source faces its builder was told to build it
/// between (the re-blend, read back through the removal and the edit). A
/// member is the blend of one sharp feature, which lies on its root
/// supports: the supports that are not members, with each support that is
/// one (a band a corner patch rolls on) read as that band's own. The
/// re-blend rounds exactly the sharp features the removal restored, so when
/// one member has a set of root supports and one rebuilt face was built
/// between exactly that set, the face is that member, rebuilt. No result
/// geometry, adjacency or carrier is read.
///
/// A member of several curved faces, a set of root supports two members
/// share, and a set two rebuilt faces share name nothing here.
///
/// The pairs are a claim to check, not identities to publish: a face a
/// later re-blend stage built from a rebuilt band (a closure where the band
/// was consumed) composes to the band's own supports, and is not the band.
/// [`proven`] keeps only the pairs the incidence reading finds as well.
fn members_by_record(
    topo: &Topology,
    before: &BlendCluster,
    map: &EvolutionMap,
) -> Vec<(usize, usize)> {
    // The root supports of each member, or `None` when its supports do not
    // resolve to faces outside the group.
    let roots: Vec<Option<BTreeSet<usize>>> = (0..before.members.len())
        .map(|member| root_supports(before, member, &mut vec![member]))
        .collect();
    // Rebuilt faces by the source faces they were built between.
    let mut sources_of: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
    for (&source, outputs) in &map.generated {
        for &output in outputs {
            sources_of.entry(output).or_default().insert(source);
        }
    }
    let carried: BTreeSet<usize> = map.modified.values().flatten().copied().collect_btree_set();
    let mut built_between: BTreeMap<&BTreeSet<usize>, Vec<usize>> = BTreeMap::new();
    for (&output, sources) in &sources_of {
        if !carried.contains(&output) && !map.unresolved.contains_key(&output) {
            built_between.entry(sources).or_default().push(output);
        }
    }
    let mut pairs = Vec::new();
    for (member, key) in before.members.iter().zip(&roots) {
        let Some(key) = key else {
            continue;
        };
        if roots
            .iter()
            .filter(|other| other.as_ref() == Some(key))
            .count()
            != 1
        {
            continue;
        }
        // A two-stripe corner's planar ledge is regenerated with its ball
        // patch, which carries the corner (see `carry_member_identities`).
        let mut curved = member.faces.iter().copied().filter(|&face| {
            member.kind != BlendMemberKind::CornerPatch
                || topo
                    .face(face)
                    .is_ok_and(|data| !matches!(data.surface(), FaceSurface::Plane { .. }))
        });
        let (Some(source), None) = (curved.next(), curved.next()) else {
            continue;
        };
        if !map.deleted.contains(&source.index()) {
            continue;
        }
        if let Some([target]) = built_between.get(key).map(Vec::as_slice) {
            pairs.push((source.index(), *target));
        }
    }
    pairs.compact_sort_unstable();
    pairs
}

/// The faces outside the group that member `member`'s sharp feature lies
/// on, reading a support that is itself a member as that member's own.
/// `None` when a support leads back to a member already being read.
fn root_supports(
    before: &BlendCluster,
    member: usize,
    reading: &mut Vec<usize>,
) -> Option<BTreeSet<usize>> {
    let mut roots = BTreeSet::new();
    for &support in &before.members.get(member)?.supports {
        match before.member_of(support) {
            None => {
                roots.insert(support.index());
            }
            Some(inner) if reading.contains(&inner) => return None,
            Some(inner) => {
                reading.push(inner);
                roots.extend(root_supports(before, inner, reading)?);
                reading.pop();
            }
        }
    }
    (!roots.is_empty()).then_some(roots)
}

/// The member identities `inferred` carries beyond `composed`, in ascending
/// source order, when the recorded `pairs` (sorted) name every one of them.
/// `None` when incidence carried an identity the records do not name. A
/// recorded pair incidence did not find is left out.
fn proven(
    pairs: &[(usize, usize)],
    composed: &EvolutionMap,
    inferred: &EvolutionMap,
) -> Option<Vec<(usize, usize)>> {
    let mut identities = Vec::new();
    for (source, images) in &inferred.modified {
        if composed.modified.get(source) == Some(images) {
            continue;
        }
        for image in images {
            pairs.binary_search(&(*source, *image)).ok()?;
            identities.push((*source, *image));
        }
    }
    identities.compact_sort_unstable();
    Some(identities)
}

/// Record that deleted member face `source` is rebuilt face `target`.
fn carry(map: &mut EvolutionMap, source: usize, target: usize) {
    map.generated
        .values_mut()
        .for_each(|outputs| outputs.retain(|&out| out != target));
    map.generated.retain(|_, outputs| !outputs.is_empty());
    map.unresolved.remove(&target);
    map.deleted.remove(&source);
    map.add_modified(source, target);
}

/// Match recognized members by their carrier kind and mapped supports.
/// Radius and proximity are deliberately not identity keys: this operation
/// edits radii, and neighbouring corner patches may be very close together.
///
/// This reads the result's adjacency and carriers, so whatever it binds is
/// an inference and the map is marked as one. [`copy_out`] keeps the map
/// construction-derived when the route's records name the same identities
/// (`members_by_record`, `proven`).
pub(super) fn carry_member_identities(
    topo: &Topology,
    before: &BlendCluster,
    source: SolidId,
    result: SolidId,
    map: &mut EvolutionMap,
) -> Result<(), OperationsError> {
    let _span = crate::performance::span("blend_group.carry_identities");
    let outputs = remus_topology::explorer::solid_faces(topo, result)?;
    let adjacency = topo.build_adjacency(result)?;
    let source_adjacency = topo.build_adjacency(source)?;
    // Bands first acquire their mapped plane/cylinder supports, then corner
    // patches acquire the mapped bands. Recognizing the entire result again
    // would require equal-radius corner recognition after an unequal edit.
    //
    // Rounds read every face's first key until nothing more binds; only
    // then does a fallback round read the later keys of faces whose first
    // key matched nothing, and primary rounds resume if it bound anything.
    // A face that ever meets two or more candidates is ambiguous for good
    // (a later claim of one of them is no evidence that the other is the
    // face), and keeps its deleted/generated history.
    let mut ambiguous: BTreeSet<usize> = BTreeSet::new();
    let mut fallback = false;
    for _ in 0..2 * before.faces().len() + 2 {
        let mut matches = Vec::new();
        for member in &before.members {
            // A two-stripe corner's planar ledge rides with its ball patch
            // (see `is_corner_ledge`): the patch carries the corner's
            // identity, and the ledge is regenerated with it.
            let curved: Vec<FaceId> = member
                .faces
                .iter()
                .copied()
                .filter(|&face| {
                    member.kind != BlendMemberKind::CornerPatch
                        || topo
                            .face(face)
                            .is_ok_and(|data| !matches!(data.surface(), FaceSurface::Plane { .. }))
                })
                .collect();
            // Each face to carry, with the keys that may identify it, tried
            // in order.
            let blends_touched = |source: FaceId| {
                source_adjacency
                    .neighbors_of_face(source)
                    .iter()
                    .copied()
                    .filter(|&face| {
                        before.member_of(face).is_some() && !member.faces.contains(&face)
                    })
                    .collect::<Vec<_>>()
            };
            let pieces: Vec<(FaceId, Vec<Vec<FaceId>>)> = match curved.as_slice() {
                // Unequal radii can move a corner's contact off a root
                // support onto its neighbouring band. Its incident bands
                // still identify the same sharp corner; requiring the old
                // direct root contact would incorrectly delete that corner's
                // handle.
                [source] if member.kind == BlendMemberKind::CornerPatch => {
                    let supports = blends_touched(*source);
                    if supports.len() < 2 {
                        continue;
                    }
                    vec![(*source, vec![supports])]
                }
                [source] => vec![(*source, vec![member.supports.clone()])],
                // A band of several faces (a smaller band's straight run and
                // its walked transition into a seam round, B274): each face
                // is identified by its own carrier kind (below) and by the
                // member's supports it touches itself, or else, like a
                // corner patch, by the other blends it touches (a walked
                // transition that becomes an equal-radius corner patch
                // again when the band returns to its neighbours' radius).
                // Faces that cannot be told apart that way (a band split
                // into like pieces) find several candidates and keep their
                // deleted/generated history.
                faces if member.kind == BlendMemberKind::Band => faces
                    .iter()
                    .map(|&source| {
                        let touched = source_adjacency.neighbors_of_face(source);
                        let supports = member
                            .supports
                            .iter()
                            .copied()
                            .filter(|support| touched.contains(support))
                            .collect::<Vec<_>>();
                        let keys = [supports, blends_touched(source)]
                            .into_iter()
                            .filter(|key| key.len() >= 2)
                            .collect();
                        (source, keys)
                    })
                    .collect(),
                _ => continue,
            };
            // The later key is tried only when the first is readable and no
            // result face carries it. A first key that is not yet readable
            // waits for a later round, and one that several result faces
            // carry (a split into like pieces) is an ambiguity no later key
            // may narrow to one of them.
            for (source, keys) in pieces {
                if ambiguous.contains(&source.index()) {
                    continue;
                }
                let Some(first) = keys.first() else {
                    continue;
                };
                let Some(primary) =
                    member_candidates(topo, map, &adjacency, &outputs, source, first)?
                else {
                    continue;
                };
                match primary.as_slice() {
                    [found] => {
                        matches.push((source.index(), found.index()));
                        continue;
                    }
                    [] => {}
                    _ => {
                        ambiguous.insert(source.index());
                        continue;
                    }
                }
                let (true, Some(later)) = (fallback, keys.get(1)) else {
                    continue;
                };
                let Some(found) =
                    member_candidates(topo, map, &adjacency, &outputs, source, later)?
                else {
                    continue;
                };
                match found.as_slice() {
                    [] => {}
                    [found] => {
                        // An empty first key does not prove the face stayed
                        // whole (its pieces need not touch both supports):
                        // bind only when no other unclaimed face of its kind
                        // touches anything either key reads.
                        let near: Vec<FaceId> = keys.iter().flatten().copied().collect();
                        let rivals =
                            touching_candidates(topo, map, &adjacency, &outputs, source, &near)?;
                        if rivals.as_slice() == [*found] {
                            matches.push((source.index(), found.index()));
                        } else {
                            ambiguous.insert(source.index());
                        }
                    }
                    _ => {
                        ambiguous.insert(source.index());
                    }
                }
            }
        }
        // A many-to-one match is ambiguous, even when each source found only one
        // candidate. Keep the original deleted/generated claims in that case.
        let mut changed = false;
        for &(source, target) in &matches {
            if matches.iter().filter(|(_, image)| *image == target).count() != 1 {
                continue;
            }
            carry(map, source, target);
            map.origin = crate::evolution::EvolutionOrigin::Geometry;
            changed = true;
        }
        if changed {
            fallback = false;
        } else if fallback {
            break;
        } else {
            fallback = true;
        }
    }
    Ok(())
}

/// Every unclaimed result face of `source`'s carrier kind that touches the
/// image of any face in `near` that has a unique image.
fn touching_candidates(
    topo: &Topology,
    map: &EvolutionMap,
    adjacency: &remus_topology::adjacency::AdjacencyIndex,
    outputs: &[FaceId],
    source: FaceId,
    near: &[FaceId],
) -> Result<Vec<FaceId>, OperationsError> {
    let images: Vec<usize> = near
        .iter()
        .filter_map(|face| match map.modified.get(&face.index())?.as_slice() {
            [image] => Some(*image),
            _ => None,
        })
        .collect();
    let kind = topo.face(source)?.surface().type_tag();
    let mut candidates = Vec::new();
    for &target in outputs {
        if topo.face(target)?.surface().type_tag() != kind
            || map
                .modified
                .values()
                .any(|claimed| claimed.contains(&target.index()))
        {
            continue;
        }
        if adjacency
            .neighbors_of_face(target)
            .iter()
            .any(|face| images.contains(&face.index()))
        {
            candidates.push(target);
        }
    }
    Ok(candidates)
}

/// The result faces that may carry member face `source`: faces of the same
/// carrier kind, not yet claimed, adjacent to the images of every face in
/// `supports`. `None` when the key cannot be read yet: `source` is already
/// carried, or a support has no unique image.
fn member_candidates(
    topo: &Topology,
    map: &EvolutionMap,
    adjacency: &remus_topology::adjacency::AdjacencyIndex,
    outputs: &[FaceId],
    source: FaceId,
    supports: &[FaceId],
) -> Result<Option<Vec<FaceId>>, OperationsError> {
    if map.modified.contains_key(&source.index()) {
        return Ok(None);
    }
    let Some(mut roots) = supports
        .iter()
        .map(|face| {
            let [image] = map.modified.get(&face.index())?.as_slice() else {
                return None;
            };
            Some(*image)
        })
        .collect::<Option<Vec<_>>>()
    else {
        return Ok(None);
    };
    roots.compact_sort_unstable();
    if roots.is_empty() {
        return Ok(None);
    }
    let source_data = topo.face(source)?;
    let mut candidates = Vec::new();
    for &target in outputs {
        let data = topo.face(target)?;
        // Regenerated corner patches can reverse their parameterization;
        // the face's reversal flag alone is not an orientation witness.
        if data.surface().type_tag() != source_data.surface().type_tag()
            || map
                .modified
                .values()
                .any(|images| images.contains(&target.index()))
        {
            continue;
        }
        let neighbours = adjacency.neighbors_of_face(target);
        if roots
            .iter()
            .all(|index| neighbours.iter().any(|f| f.index() == *index))
        {
            candidates.push(target);
        }
    }
    Ok(Some(candidates))
}

fn diameter_refusal(error: OperationsError, radius: f64) -> OperationsError {
    let cause = match &error {
        OperationsError::Offset(remus_offset::OffsetError::TopologyChange { .. }) => {
            DiameterRefusalCause::WallMeetsFace
        }
        OperationsError::BlendCluster(BlendClusterError::ReblendFailed { .. }) => {
            DiameterRefusalCause::GroupReblendFailed
        }
        _ => return error,
    };
    BlendClusterError::DiameterUnbuildable {
        kind: error.refusal_kind(),
        diameter: 2.0 * radius,
        reason: error.to_string(),
        cause,
    }
    .into()
}

/// Re-index an evolution: inputs through `inputs`, outputs through
/// `outputs` (both sorted `(from, to)` pairs). An index without a pair is
/// dropped, and an output that loses an attributed input becomes unresolved.
pub(super) fn translate(
    evolution: &EvolutionMap,
    inputs: &[(usize, usize)],
    outputs: &[(usize, usize)],
) -> EvolutionMap {
    let find = |pairs: &[(usize, usize)], key: usize| {
        pairs
            .binary_search_by_key(&key, |&(from, _)| from)
            .ok()
            .map(|at| pairs[at].1)
    };
    let mut out = if evolution.origin.is_exact() {
        EvolutionMap::exact()
    } else {
        EvolutionMap::new()
    };
    let keyed = |entries: Vec<(usize, Vec<usize>)>, generated: bool, out: &mut EvolutionMap| {
        for (input, results) in entries {
            let Some(input) = find(inputs, input) else {
                continue;
            };
            for result in results {
                let Some(result) = find(outputs, result) else {
                    continue;
                };
                if generated {
                    out.add_generated(input, result);
                } else {
                    out.add_modified(input, result);
                }
            }
        }
    };
    let sorted = |entries: Vec<(usize, Vec<usize>)>| {
        let mut entries = entries;
        entries.compact_sort_unstable_by_key(|(key, _)| *key);
        entries
    };
    keyed(
        sorted(
            evolution
                .modified
                .iter()
                .map(|(&k, v)| (k, v.clone()))
                .collect(),
        ),
        false,
        &mut out,
    );
    keyed(
        sorted(
            evolution
                .generated
                .iter()
                .map(|(&k, v)| (k, v.clone()))
                .collect(),
        ),
        true,
        &mut out,
    );
    let mut deleted: Vec<usize> = evolution
        .deleted
        .iter()
        .filter_map(|&input| find(inputs, input))
        .collect();
    deleted.compact_sort_unstable();
    for input in deleted {
        out.add_deleted(input);
    }
    for (&result, candidates) in &evolution.unresolved {
        let Some(result) = find(outputs, result) else {
            continue;
        };
        let mapped: Vec<usize> = candidates
            .iter()
            .filter_map(|&candidate| find(inputs, candidate))
            .collect();
        out.add_unresolved(result, mapped);
    }
    out
}

fn lost(reason: impl Into<String>) -> OperationsError {
    BlendClusterError::ReblendFailed {
        reason: reason.into(),
    }
    .into()
}
