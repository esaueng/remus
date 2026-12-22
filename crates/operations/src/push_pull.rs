// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Direct push/pull editing of an existing solid's faces.
//!
//! These operations modify a solid in place (returning a new solid) by moving
//! one of its faces, as opposed to [`crate::offset_face`], which offsets a
//! standalone face and produces a new face.
//!
//! Both operations follow the same shape: derive an exact tool solid from the
//! selected face's own geometry, apply a boolean, merge the coplanar/coaxial
//! seams the boolean leaves behind, and refuse to return a result whose shell
//! is not closed.

mod arc_merge;
pub(crate) mod blend_support;
mod companion_sweep;
mod hull_sweep;
mod move_boolean;
mod radial_clearance;
pub(crate) mod sphere_rim_resize;
#[cfg(test)]
mod verify_after_tests;
mod wall_boolean;
mod wall_witness;
use crate::boundary_evolution::CollectEntityMap;
use radial_clearance::coaxial_sweep_is_radially_disjoint;
use remus_math::compact_sort::CollectBTreeSet;

use remus_math::compact_sort::CompactSort;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::f64::consts::PI;

use remus_math::aabb::Aabb3;
use remus_math::mat::Mat4;
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::journal::EntityKey;
use remus_topology::solid::SolidId;

use crate::boolean::{BooleanOp, boolean};
use crate::copy::{copy_face, copy_solid_with_face_map};
use crate::evolution::EvolutionMap;
use crate::extrude::extrude;
use crate::heal::unify_faces;
use crate::measure::solid_volume;
use crate::primitives::make_cylinder;
use crate::transform::transform_solid;

/// How a cylindrical face sits in its solid.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Concavity {
    /// A bore: material lies outside the cylinder, the solid's outward normal
    /// points at the axis.
    Hole,
    /// A boss: material lies inside the cylinder.
    Boss,
}

/// A topology-preserving face move and its construction-derived evolution.
#[derive(Debug)]
pub struct MoveFacesResult {
    /// Edited solid.
    pub solid: SolidId,
    /// Exact face evolution when the construction could prove it; otherwise
    /// every uncertain result face is reported in `unresolved`.
    pub evolution: EvolutionMap,
}

/// Move a supported face selection.
///
/// A chamfered end of a recognized cylindrical
/// through-thread can move axially, repartitioning the screw faces when the
/// new length requires a different number of half-turn segments.
///
/// A coplanar group of planar faces moves along its common outward normal.
/// Recognized constant-radius blend regions that meet the selection are
/// removed and rebuilt exactly around the moved faces.
/// One cylindrical wall moves radially along its outward normal: a positive
/// distance shrinks a bore and widens a boss, a negative distance widens a
/// bore and shrinks a boss (radius `r + distance`). Cylindrical moves require
/// two circular rims on planar supports perpendicular to the axis, and a
/// boss wall must be a full turn. A radius that would fall to the linear
/// tolerance or below refuses.
///
/// One planar face may also move until it is flush with the face it reaches:
/// the lower top of a step raised to the upper one, the upper lowered to the
/// lower, a slot's wall pushed onto the wall facing it. The faces between
/// them disappear and the ones the move joins become one. A move is flush
/// when it ends within the linear tolerance (`1e-7`) of the other face's
/// plane, however far out the part stands (where its coordinates' rounding
/// cannot tell, the move is not flush), and the moved face is then put on that plane
/// exactly; a move that goes farther refuses. These results, like a face moved past a boss it
/// used to cut, do not keep the source's topology, so only this entry point
/// builds them: every route that returns a history refuses them.
///
/// The edit is transactional: any intersection, topology, validation, or
/// volume failure restores the topology to its pre-call state.
///
/// # Errors
///
/// Returns a structured [`remus_offset::OffsetError`] through
/// [`crate::OperationsError::Offset`] when the selection is unsupported or
/// the move would change topology. A failed postcondition also returns an
/// error and leaves the input topology unchanged. A sloped band on a planar
/// cap's rim that could be a chamfer or a draft, with no journal history to
/// tell which, refuses with [`crate::OperationsError::AmbiguousRimChamfer`];
/// [`move_faces_with_options`] resolves it.
pub fn move_faces(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
) -> Result<SolidId, crate::OperationsError> {
    match move_faces_with_evolution(topo, solid, faces, distance) {
        Ok(result) => Ok(result.solid),
        Err(refusal) => move_faces_by_boolean(topo, solid, faces, distance, refusal),
    }
}

/// The verify-after rungs of a plain planar face move the topology-preserving
/// rebuild refused: the boolean construction of the move, kept only when it
/// matches the edit's reading point by point ([`move_boolean`]). They reach
/// results whose topology differs from the source's, which the rebuild
/// cannot express: a face moved until it is flush with the one it reaches,
/// and a face moved past a boss wall it used to cut. Otherwise `refusal` is
/// returned unchanged.
///
/// The flush rung also follows a refusal that an edge shrinks to nothing:
/// the riser of a step raised to within a rounding of its upper top. Every
/// other limit stands.
///
/// The rungs read the source and build on a private arena; only an accepted
/// result is copied into the live arena, so a declined rung leaves the arena
/// as the refusal left it. Drag-preview frames skip them.
fn move_faces_by_boolean(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
    refusal: crate::OperationsError,
) -> Result<SolidId, crate::OperationsError> {
    let (mut ladder, lost_edge) = match crate::verify_after::Ladder::after(refusal) {
        Ok(ladder) => (ladder, false),
        Err(refusal) => (crate::verify_after::Ladder::after_lost_edge(refusal)?, true),
    };
    let seed = faces
        .iter()
        .fold(distance.to_bits().rotate_left(11), |seed, face| {
            seed ^ (face.index() as u64).rotate_left(23)
        });
    let _span = crate::performance::span("move_faces.boolean_rung");
    let mut accepted = ladder.rung(topo, "flush move boolean", |topo| {
        move_boolean::flush_rung(topo, solid, faces, distance, seed)
    });
    if accepted.is_none() && !lost_edge {
        accepted = ladder.rung(topo, "outward move boolean", |topo| {
            move_boolean::boolean_rung(topo, solid, faces, distance, seed)
        });
    }
    let Some((trial_topo, trial)) = accepted else {
        return Err(ladder.refuse());
    };
    crate::copy::copy_solid_between(&trial_topo, topo, trial)
}

pub use crate::error_payloads::AmbiguousRimBand;

/// How a face move reads a sloped band on a planar cap's rim that geometry
/// cannot tell between a chamfer and a draft (#1957).
///
/// Such a band stands on walls the move slides along and cuts one cap edge
/// at constant setbacks: a two-distance chamfer and a drafted section have
/// that shape, and equal setbacks describe a 45° draft as well as a
/// symmetric chamfer. When the journal records the operation that made the
/// band, the record decides (a `chamfer` entry is carried, anything else is
/// re-limited as a draft) and this setting is not read. It applies only to
/// bands without that record: imported bodies, and bodies edited without
/// the journal. The replay-only [`Self::LegacyReplay`] instead selects the
/// move behavior from before rim-band recognition was introduced.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum AmbiguousRimResolution {
    /// Refuse with [`crate::OperationsError::AmbiguousRimChamfer`], naming
    /// the band, leaving the source untouched.
    #[default]
    Refuse,
    /// Read the band as a chamfer: it translates with the cap and the walls
    /// it stands on change length.
    TreatAsChamfer,
    /// Read the band as a draft: it keeps its plane (or cone) and the move
    /// re-limits it against the moved cap.
    TreatAsDraft,
    /// Replay a face move recorded before rim-band recognition. The original
    /// move can still carry a band with an independent blend or bore mouth.
    LegacyReplay,
}

impl AmbiguousRimResolution {
    /// Stable name used across the WASM boundary.
    #[must_use]
    pub const fn code(self) -> &'static str {
        match self {
            Self::Refuse => "refuse",
            Self::TreatAsChamfer => "chamfer",
            Self::TreatAsDraft => "draft",
            Self::LegacyReplay => "legacyReplay",
        }
    }

    /// The resolution named `code` ([`Self::code`]).
    #[must_use]
    pub fn from_code(code: &str) -> Option<Self> {
        [
            Self::Refuse,
            Self::TreatAsChamfer,
            Self::TreatAsDraft,
            Self::LegacyReplay,
        ]
        .into_iter()
        .find(|resolution| resolution.code() == code)
    }
}

/// Caller options of a face move ([`move_faces_with_options`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub struct MoveFacesOptions {
    /// How a history-free rim band that could be a chamfer or a draft is
    /// read. Defaults to refusing.
    pub ambiguous_rim: AmbiguousRimResolution,
}

impl MoveFacesOptions {
    /// The default options: the contract of [`move_faces`].
    #[must_use]
    pub const fn new() -> Self {
        Self {
            ambiguous_rim: AmbiguousRimResolution::Refuse,
        }
    }

    /// These options with `resolution` for ambiguous rim bands.
    #[must_use]
    pub const fn with_ambiguous_rim(mut self, resolution: AmbiguousRimResolution) -> Self {
        self.ambiguous_rim = resolution;
        self
    }
}

thread_local! {
    static AMBIGUOUS_RIM: std::cell::Cell<AmbiguousRimResolution> =
        const { std::cell::Cell::new(AmbiguousRimResolution::Refuse) };
}

/// Run `f` with `options` in force for every face move it makes on this
/// thread, restoring the previous options afterwards however `f` ends.
///
/// The explicit entry points ([`move_faces_with_options`],
/// [`crate::journal_ops::move_faces_journaled_with_options`],
/// [`crate::prepared_move::PreparedFaceMove::prepare_with_options`]) are
/// built on it; it also carries the options into the other move variants
/// (the quality-aware [`crate::face_move_quality::move_faces_with_quality`],
/// for one).
pub fn with_move_options<T>(options: MoveFacesOptions, f: impl FnOnce() -> T) -> T {
    struct Restore(AmbiguousRimResolution);
    impl Drop for Restore {
        fn drop(&mut self) {
            AMBIGUOUS_RIM.with(|cell| cell.set(self.0));
        }
    }
    let _restore = Restore(AMBIGUOUS_RIM.with(|cell| cell.replace(options.ambiguous_rim)));
    f()
}

/// The ambiguous-rim resolution in force ([`with_move_options`]).
pub(crate) fn ambiguous_rim_resolution() -> AmbiguousRimResolution {
    AMBIGUOUS_RIM.with(std::cell::Cell::get)
}

/// [`move_faces_with_evolution`] with explicit caller `options`.
///
/// With [`MoveFacesOptions::default`] this is [`move_faces_with_evolution`].
///
/// # Errors
///
/// The refusals of [`move_faces_with_evolution`]; any failure restores the
/// topology to its pre-call state.
pub fn move_faces_with_options(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
    options: MoveFacesOptions,
) -> Result<MoveFacesResult, crate::OperationsError> {
    with_move_options(options, || {
        move_faces_with_evolution(topo, solid, faces, distance)
    })
}

/// [`move_faces`] with construction-derived face evolution.
///
/// Planar re-limitation and coaxial bore and boss moves report a total
/// one-to-one face map. A move whose result does not keep the source's
/// topology (a face moved until it is flush with another, or past a boss it
/// used to cut) refuses here, though [`move_faces`] builds it. Blend-aware moves keep the same identity for each rebuilt band when
/// its support pair proves a unique correspondence; more complex regions fail
/// closed in [`EvolutionMap::unresolved`] rather than guessing.
///
/// # Errors
///
/// Returns the same typed refusals as [`move_faces`]. Any failure restores the
/// topology to its pre-call state.
pub fn move_faces_with_evolution(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
) -> Result<MoveFacesResult, crate::OperationsError> {
    Ok(move_faces_with_entity_evolution(topo, solid, faces, distance)?.0)
}

/// A direct edit's edge and vertex history: the identity `(source, result)`
/// pairs it proves, and the claims of result entities that have none
/// (generated, or unresolved with their candidates), so a route that
/// accounts for every result entity can record each one.
///
/// `events` are explicit construction claims over edge and vertex keys
/// only. A `Deleted` subject is a source entity; every other subject is a
/// result entity. For a journaled cylindrical resize
/// ([`crate::journal_ops::resize_cylindrical_face_journaled`]) the events
/// are recorded beside `pairs` and the inferred cap subdivisions
/// ([`radius_subdivision_outputs`], which leaves every entity named here
/// alone). A construction that re-joins surviving wall patches states:
///
/// - a connector edge it builds between two surviving patches as
///   `Generated { sources }` naming the source faces (or edges, vertices)
///   it was built from, and a connector it removes as `Deleted`;
/// - a tangent vertex split at a junction as one `Modified { from }` per
///   piece (or identity pairs), and tangent vertices merged into one as
///   `Merged { from }` on the result vertex;
/// - the endpoints of every connector it generates: inference never claims
///   a result vertex at an explicitly claimed edge. It retires an unclaimed
///   source vertex only when every edge there is deleted (explicitly or as
///   a cap subdivision), never by position.
///
/// The identities may be stated as `pairs`, as `Preserved`/`Modified`/
/// `Merged` events, or both; inference completes either the same way, and
/// infers nothing from claims that state no identity.
///
/// A subject claimed twice, an event subject that is also a pair target, a
/// `Deleted` source that also continues (as a pair source or an identity
/// `from`) or is still in the result, a key outside the edit's source or
/// result solid, a face subject, or an identity across kinds is refused by
/// the resize's journal recording (`journal_ops::record_cylinder_resize`),
/// atomically, whenever events are present; each pair is then held to the
/// same contract as a `Modified` event on its target. Claims with no events
/// record as before.
#[derive(Debug, Default)]
pub(crate) struct BoundaryClaims {
    pub pairs: Vec<(EntityKey, EntityKey)>,
    pub events: Vec<(EntityKey, remus_topology::journal::EventDraft)>,
}

/// One claim of [`BoundaryClaims`] as its checks and the inference read it:
/// an identity pair reads as a `Modified` event on its target.
#[allow(clippy::struct_excessive_bools)] // Independent facts of one claim, each read on its own.
pub(crate) struct Claim<'a> {
    /// The result entity claimed, or the source entity deleted.
    pub subject: EntityKey,
    /// The keys the claim derives the subject from.
    pub inputs: &'a [EntityKey],
    /// Whether each input is the subject's identity (same kind: pairs,
    /// `Preserved`, `Modified`, `Merged`, `Unresolved`).
    pub identity: bool,
    /// Whether the inputs continue as the subject (pairs, `Preserved`,
    /// `Modified`, `Merged`).
    pub continues: bool,
    /// Whether this is a `Deleted` event.
    pub deleted: bool,
    /// Whether this is an identity pair.
    pub pair: bool,
}

impl BoundaryClaims {
    /// The number of claims: pairs, then events.
    pub(crate) fn len(&self) -> usize {
        self.pairs.len() + self.events.len()
    }

    /// Claim `index` (below [`Self::len`]): pairs first, then events.
    #[inline(never)]
    pub(crate) fn claim(&self, index: usize) -> Claim<'_> {
        use remus_topology::journal::EventDraft;
        if let Some((from, to)) = self.pairs.get(index) {
            return Claim {
                subject: *to,
                inputs: std::slice::from_ref(from),
                identity: true,
                continues: true,
                deleted: false,
                pair: true,
            };
        }
        let (subject, event) = &self.events[index - self.pairs.len()];
        let (inputs, identity, continues): (&[EntityKey], _, _) = match event {
            EventDraft::Preserved { from } | EventDraft::Modified { from } => {
                (std::slice::from_ref(from), true, true)
            }
            EventDraft::Merged { from } => (from, true, true),
            EventDraft::Unresolved { candidates } => (candidates, true, false),
            EventDraft::Generated { sources } => (sources, false, false),
            EventDraft::Deleted => (&[], false, false),
        };
        Claim {
            subject: *subject,
            inputs,
            identity,
            continues,
            deleted: matches!(event, EventDraft::Deleted),
            pair: false,
        }
    }

    /// The entities these claims account for, sorted for [`has_key`]: in
    /// the result (`targets`), every subject that is not a deletion (pair
    /// targets included); in the source, every continuing input (pair
    /// sources and identity `from`s) and every deleted subject.
    #[inline(never)]
    pub(crate) fn claimed(&self, targets: bool) -> Vec<EntityKey> {
        let mut claimed = Vec::new();
        for index in 0..self.len() {
            let claim = self.claim(index);
            if targets != claim.deleted {
                claimed.push(claim.subject);
            } else if !targets && claim.continues {
                claimed.extend_from_slice(claim.inputs);
            }
        }
        sorted_keys(claimed)
    }

    /// Whether these claims state any identity: a pair, or an explicit
    /// `Preserved`, `Modified` or `Merged` event.
    pub(crate) fn states_identities(&self) -> bool {
        (0..self.len()).any(|index| self.claim(index).continues)
    }
}

/// `keys` sorted for [`has_key`]: the sort and search already compiled for
/// entity keys, rather than new set types.
pub(crate) fn sorted_keys(mut keys: Vec<EntityKey>) -> Vec<EntityKey> {
    keys.compact_sort_unstable();
    keys
}

/// Whether `sorted` (see [`sorted_keys`]) holds `key`.
#[inline(never)]
pub(crate) fn has_key(sorted: &[EntityKey], key: EntityKey) -> bool {
    sorted.binary_search(&key).is_ok()
}

/// The first refusal a cylindrical resize's history check notes, naming
/// the offending key; later violations are not reported.
#[derive(Default)]
pub(crate) struct FirstRefusal(Option<(&'static str, EntityKey)>);

impl FirstRefusal {
    /// Notes `reason` for `key` when `refused` and nothing was noted yet.
    #[inline(never)]
    pub(crate) fn note(&mut self, refused: bool, reason: &'static str, key: EntityKey) {
        if refused && self.0.is_none() {
            self.0 = Some((reason, key));
        }
    }

    /// The noted refusal as an unproven edit refusal, if any.
    #[inline(never)]
    pub(crate) fn into_result(self) -> Result<(), crate::OperationsError> {
        let Some((reason, key)) = self.0 else {
            return Ok(());
        };
        Err(crate::OperationsError::EditRefused {
            kind: crate::RefusalKind::Unproven,
            reason: format!(
                "cylindrical resize history {reason}: {} {}",
                key.kind.as_str(),
                key.index
            ),
        })
    }
}

impl From<Vec<(EntityKey, EntityKey)>> for BoundaryClaims {
    fn from(pairs: Vec<(EntityKey, EntityKey)>) -> Self {
        Self {
            pairs,
            events: Vec::new(),
        }
    }
}

impl FromIterator<(EntityKey, EntityKey)> for BoundaryClaims {
    fn from_iter<I: IntoIterator<Item = (EntityKey, EntityKey)>>(pairs: I) -> Self {
        Vec::from_iter(pairs).into()
    }
}

impl From<crate::resize_blend::BlendMoveEntities> for (MoveFacesResult, BoundaryClaims) {
    fn from(moved: crate::resize_blend::BlendMoveEntities) -> Self {
        (
            MoveFacesResult {
                solid: moved.solid,
                evolution: moved.evolution,
            },
            BoundaryClaims {
                pairs: moved.boundary_pairs,
                events: moved.boundary_events,
            },
        )
    }
}

impl std::ops::Deref for BoundaryClaims {
    type Target = [(EntityKey, EntityKey)];

    fn deref(&self) -> &Self::Target {
        &self.pairs
    }
}

pub(crate) type DirectEditEvolution = (MoveFacesResult, BoundaryClaims);

pub(crate) fn move_faces_with_entity_evolution(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
) -> Result<DirectEditEvolution, crate::OperationsError> {
    let snapshot = remus_topology::transaction::RollbackSnapshot::capture(topo);
    let outcome = (|| -> Result<DirectEditEvolution, crate::OperationsError> {
        let source_faces = solid_faces(topo, solid)?;
        if faces.iter().all(|f| source_faces.contains(f))
            && let Some(edit) = crate::thread::face_move::rebuild(topo, solid, faces, distance)?
        {
            return Ok(edit);
        }
        if let Some(band) = crate::resize_blend::ambiguous_rim_band(topo, solid, faces)? {
            return Err(crate::OperationsError::AmbiguousRimChamfer(band));
        }
        if let Some(refusal) = crate::resize_blend::seam_chamfer_refusal(topo, solid, faces)? {
            return Err(seam_limit_or(topo, refusal, |scratch| {
                move_faces_with_entity_evolution(scratch, solid, faces, distance).map(|_| ())
            }));
        }
        let boundary_pairs;
        let result = if let Some((face, new_radius)) =
            radial_move_request(topo, solid, faces, distance)?
        {
            let source_counts = remus_topology::explorer::solid_entity_counts(topo, solid)?;
            let cylinder = match topo.face(face)?.surface() {
                FaceSurface::Cylinder(cylinder) => cylinder,
                surface => {
                    return Err(remus_offset::OffsetError::UnsupportedMoveFace {
                        face,
                        surface_type: surface.type_tag(),
                        cause: remus_offset::UnsupportedMoveCause::CylindricalMoveClassificationChanged,
                        reason: "cylindrical move classification changed before replacement".into(),
                    }
                    .into());
                }
            };
            let replacement = CylindricalSurface::with_ref_dir(
                cylinder.origin(),
                cylinder.axis(),
                new_radius,
                cylinder.x_axis(),
            )?;
            let replaced = crate::replace_surface::replace_surface_with_entity_map(
                topo,
                solid,
                face,
                FaceSurface::Cylinder(replacement),
            )?;
            boundary_pairs = boundary_entity_pairs(&replaced).into();
            let result_counts =
                remus_topology::explorer::solid_entity_counts(topo, replaced.solid)?;
            if result_counts != source_counts {
                return Err(remus_offset::OffsetError::TopologyChange {
                    kind: remus_offset::RefusalKind::Unproven,
                    face: Some(face),
                    edge: None,
                    reason: format!(
                        "radial move changed entity counts from {source_counts:?} to {result_counts:?} (F, E, V)"
                    ),
                }
                .into());
            }
            MoveFacesResult {
                solid: replaced.solid,
                evolution: exact_face_evolution(
                    topo,
                    &source_faces,
                    replaced.solid,
                    replaced.face_map,
                )?,
            }
        } else if let Some(result) = crate::performance::timed("move_faces.blend", || {
            crate::resize_blend::move_planar_faces_with_blends(topo, solid, faces, distance)
        })? {
            let (result, claims) = result.into();
            boundary_pairs = claims;
            result
        } else {
            let swept = prepare_offset_sweep(topo, solid, faces)?;
            let (moved, split_edges) =
                match offset_faces_checked(topo, solid, faces, distance, swept.as_ref()) {
                    Ok(moved) => moved,
                    Err(refusal) => {
                        return neighbor_group_or(topo, solid, faces, distance, refusal);
                    }
                };

            boundary_pairs = boundary_entity_pairs(&moved)
                .into_iter()
                .chain(split_edge_pairs(&split_edges))
                .collect();
            check_offset_volume(topo, solid, faces, distance, moved.solid)?;
            MoveFacesResult {
                solid: moved.solid,
                evolution: exact_face_evolution(topo, &source_faces, moved.solid, moved.face_map)?,
            }
        };

        validate_moved_solid(topo, faces, result.solid)?;
        Ok((result, boundary_pairs))
    })();

    if outcome.is_err() {
        snapshot.restore(topo);
    }
    outcome
}

thread_local! {
    /// Set while [`seam_limit_or`] runs its probe move.
    static SEAM_PROBE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether [`seam_limit_or`] is probing on this thread: seam bands are then
/// re-limited, never refused.
pub(crate) fn seam_probe_active() -> bool {
    SEAM_PROBE.with(std::cell::Cell::get)
}

/// `refusal`, the refusal of a move over a seam chamfer band
/// (`resize_blend::seam_chamfer`), unless the same move, run by `probe` with
/// every band re-limited, refuses as a proven limit. A limit there (a boss
/// that detaches, a hidden block corner crossing the wall) holds however
/// the band is read, so it is the more precise answer.
///
/// The probe runs on a private copy of `topo`: the caller's arena gains no
/// slots, retired or live, whatever the probe builds (whole-session
/// snapshots keep retired slots).
pub(crate) fn seam_limit_or(
    topo: &Topology,
    refusal: crate::OperationsError,
    probe: impl FnOnce(&mut Topology) -> Result<(), crate::OperationsError>,
) -> crate::OperationsError {
    struct Reset(bool);
    impl Drop for Reset {
        fn drop(&mut self) {
            SEAM_PROBE.with(|cell| cell.set(self.0));
        }
    }
    let _reset = Reset(SEAM_PROBE.with(|cell| cell.replace(true)));
    let mut scratch = topo.clone();
    let outcome = with_move_options(
        MoveFacesOptions::new().with_ambiguous_rim(AmbiguousRimResolution::TreatAsDraft),
        || probe(&mut scratch),
    );
    match outcome {
        Err(error) if error.refusal_kind() == crate::RefusalKind::Limit => error,
        _ => refusal,
    }
}

/// The strict validation every face move's result must pass.
///
/// A display-only frame ([`crate::blend_ops::set_display_only_blends`])
/// checks only that every shell of the result is closed: the structure a
/// display mesh needs. A kept result is built with the switch off.
#[cfg_attr(target_arch = "wasm32", inline(never))]
pub(crate) fn validate_moved_solid(
    topo: &Topology,
    faces: &[FaceId],
    result: SolidId,
) -> Result<(), crate::OperationsError> {
    if crate::blend_ops::display_only_blends() {
        return require_closed_shells(topo, result, "display-only face move").map_err(|error| {
            remus_offset::OffsetError::TopologyChange {
                kind: remus_offset::RefusalKind::Unproven,
                face: faces.first().copied(),
                edge: None,
                reason: error.to_string(),
            }
            .into()
        });
    }
    let report = crate::performance::timed("move_faces.validate", || {
        crate::validate::validate_solid(topo, result)
    })?;
    if !report.is_valid() {
        let summary = report
            .issues
            .iter()
            .filter(|issue| issue.severity == crate::validate::Severity::Error)
            .take(3)
            .map(|issue| issue.description.as_str())
            .collect::<Vec<_>>()
            .join("; ");
        return Err(remus_offset::OffsetError::TopologyChange {
            kind: remus_offset::RefusalKind::Unproven,
            face: faces.first().copied(),
            edge: None,
            reason: format!(
                "strict validation failed with {} error(s): {summary}",
                report.error_count()
            ),
        }
        .into());
    }
    Ok(())
}

/// Refuses `solid` unless each of its shells is closed: every edge bounds
/// exactly two face uses.
///
/// The structural check a display-only frame keeps in place of strict
/// validation; it reads topology only.
pub(crate) fn require_closed_shells(
    topo: &Topology,
    solid: SolidId,
    what: &str,
) -> Result<(), crate::OperationsError> {
    let data = topo.solid(solid)?;
    for shell in std::iter::once(data.outer_shell()).chain(data.inner_shells().iter().copied()) {
        let shell = topo.shell(shell)?;
        if let Err(error) = remus_topology::validation::validate_shell_closed(shell, topo) {
            return Err(crate::OperationsError::EditRefused {
                kind: crate::RefusalKind::Unproven,
                reason: format!("{what} left an open shell: {error}"),
            });
        }
    }
    Ok(())
}

/// [`move_faces_with_entity_evolution`] for a planar face selection,
/// prepared from the source alone (see [`crate::prepared_move`]).
///
/// The source's face list, its blend classification and translation
/// analysis, the swept-region boxes and the prismatic volume oracle's source
/// readings are taken once; every call runs the distance-dependent rest of
/// the same code and returns what the unprepared move returns.
pub(crate) struct PreparedPlanarMove {
    source_faces: Vec<FaceId>,
    lineage_key: std::sync::Arc<()>,
    /// The ambiguous rim band every call refuses on.
    ambiguous: Option<AmbiguousRimBand>,
    blend: Option<crate::resize_blend::PreparedBlendMove>,
    /// The swept-region refusal of a move without blends, when the
    /// selection has a plane to sweep.
    swept: Option<SweptRegionCheck>,
    /// The source volume and moved area of a prismatic move without blends.
    prismatic: Option<(f64, f64)>,
}

impl PreparedPlanarMove {
    /// `Ok(None)` for a selection the unprepared move must keep handling on
    /// every call: an empty one, or one whose first face is not a planar
    /// face of `solid` (a bore move, or a refusal).
    pub(crate) fn prepare(
        topo: &Topology,
        solid: SolidId,
        faces: &[FaceId],
    ) -> Result<Option<Self>, crate::OperationsError> {
        let Some(&reference) = faces.first() else {
            return Ok(None);
        };
        let source_faces = solid_faces(topo, solid)?;
        if !source_faces.contains(&reference)
            || !matches!(topo.face(reference)?.surface(), FaceSurface::Plane { .. })
        {
            return Ok(None);
        }
        if crate::thread::face_move::is_mouth(topo, solid, faces) {
            return Ok(None);
        }
        // A refusal of every distance alike: each call returns it, as the
        // unprepared move does.
        if let Some(band) = crate::resize_blend::ambiguous_rim_band(topo, solid, faces)? {
            return Ok(Some(Self {
                source_faces,
                lineage_key: std::sync::Arc::clone(topo.journal().lineage_key()),
                ambiguous: Some(band),
                blend: None,
                swept: None,
                prismatic: None,
            }));
        }
        // A seam chamfer band refuses every distance; the unprepared move
        // returns that refusal on each call.
        if crate::resize_blend::seam_chamfer_refusal(topo, solid, faces)?.is_some() {
            return Ok(None);
        }
        let blend = crate::resize_blend::PreparedBlendMove::prepare(topo, solid, faces)?;
        let mut swept = None;
        let mut prismatic = None;
        if blend.is_none() {
            swept = prepare_offset_sweep(topo, solid, faces)?;
            if move_is_prismatic(topo, solid, faces)? {
                let deflection = verify_deflection(topo, solid);
                let before = solid_volume(topo, solid, deflection)?;
                let area = faces.iter().try_fold(0.0, |sum, &face| {
                    crate::measure::face_area(topo, face, deflection).map(|value| sum + value)
                })?;
                prismatic = Some((before, area));
            }
        }
        Ok(Some(Self {
            source_faces,
            lineage_key: std::sync::Arc::clone(topo.journal().lineage_key()),
            ambiguous: None,
            blend,
            swept,
            prismatic,
        }))
    }

    /// [`move_faces_with_entity_evolution`] of the prepared selection.
    pub(crate) fn move_faces(
        &mut self,
        topo: &mut Topology,
        solid: SolidId,
        faces: &[FaceId],
        distance: f64,
    ) -> Result<DirectEditEvolution, crate::OperationsError> {
        // Journaled callers have opened the operation by this point. A new
        // barrier can invalidate chamfer provenance on unchanged geometry.
        if !std::sync::Arc::ptr_eq(&self.lineage_key, topo.journal().lineage_key()) {
            return move_faces_with_entity_evolution(topo, solid, faces, distance);
        }
        if let Some(band) = self.ambiguous {
            return Err(crate::OperationsError::AmbiguousRimChamfer(band));
        }
        let snapshot = remus_topology::transaction::RollbackSnapshot::capture(topo);
        let outcome = (|| -> Result<DirectEditEvolution, crate::OperationsError> {
            let boundary_pairs;
            let result = if let Some(blend) = &mut self.blend {
                let moved = crate::performance::timed("move_faces.blend", || {
                    blend.move_faces(topo, solid, faces, distance)
                })?;
                let (result, claims) = moved.into();
                boundary_pairs = claims;
                result
            } else {
                let (moved, split_edges) =
                    match offset_faces_checked(topo, solid, faces, distance, self.swept.as_ref()) {
                        Ok(moved) => moved,
                        // The same fallback as the unprepared move, so a
                        // prepared move builds whatever that move builds.
                        Err(refusal) => {
                            return neighbor_group_or(topo, solid, faces, distance, refusal);
                        }
                    };
                boundary_pairs = boundary_entity_pairs(&moved)
                    .into_iter()
                    .chain(split_edge_pairs(&split_edges))
                    .collect();
                if let Some((before, area)) = self.prismatic
                    && !crate::blend_ops::display_only_blends()
                {
                    let _volume = crate::performance::span("move_faces.prismatic_volume");
                    check_prismatic_volume(topo, faces, before, area, distance, moved.solid)?;
                }
                MoveFacesResult {
                    solid: moved.solid,
                    evolution: exact_face_evolution(
                        topo,
                        &self.source_faces,
                        moved.solid,
                        moved.face_map,
                    )?,
                }
            };
            validate_moved_solid(topo, faces, result.solid)?;
            Ok((result, boundary_pairs))
        })();
        if outcome.is_err() {
            snapshot.restore(topo);
        }
        outcome
    }
}

/// [`check_prismatic_volume`] for an unprepared planar move from `solid` to
/// `result`, where the move is prismatic; nothing on a display-only frame.
#[cfg_attr(target_arch = "wasm32", inline(never))]
fn check_offset_volume(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
    result: SolidId,
) -> Result<(), crate::OperationsError> {
    if crate::blend_ops::display_only_blends() || !move_is_prismatic(topo, solid, faces)? {
        return Ok(());
    }
    let _volume = crate::performance::span("move_faces.prismatic_volume");
    let deflection = verify_deflection(topo, solid);
    let before = solid_volume(topo, solid, deflection)?;
    let area = faces.iter().try_fold(0.0, |sum, &face| {
        crate::measure::face_area(topo, face, deflection).map(|value| sum + value)
    })?;
    check_prismatic_volume(topo, faces, before, area, distance, result)
}

/// The prismatic move's volume oracle: the result must hold `before`
/// plus `distance` times the moved `area`.
fn check_prismatic_volume(
    topo: &Topology,
    faces: &[FaceId],
    before: f64,
    area: f64,
    distance: f64,
    result: SolidId,
) -> Result<(), crate::OperationsError> {
    let expected = distance.mul_add(area, before);
    let actual = solid_volume(topo, result, verify_deflection(topo, result))?;
    let slack = expected.abs().mul_add(2e-3, 1e-6);
    if (actual - expected).abs() > slack {
        return Err(remus_offset::OffsetError::TopologyChange {
            kind: remus_offset::RefusalKind::Unproven,
            face: faces.first().copied(),
            edge: None,
            reason: format!("volume is {actual}, expected {expected}"),
        }
        .into());
    }
    Ok(())
}

pub(crate) fn boundary_entity_pairs(
    result: &remus_offset::MoveFacesEntityResult,
) -> Vec<(EntityKey, EntityKey)> {
    result
        .edge_map
        .iter()
        .map(|(&source, target)| (EntityKey::edge(source), EntityKey::edge(target.index())))
        .chain(result.vertex_map.iter().map(|(&source, target)| {
            (EntityKey::vertex(source), EntityKey::vertex(target.index()))
        }))
        .collect()
}

pub(crate) fn exact_face_evolution(
    topo: &Topology,
    source_faces: &[FaceId],
    result: SolidId,
    pairs: impl IntoIterator<Item = (usize, FaceId)>,
) -> Result<EvolutionMap, crate::OperationsError> {
    checked_face_evolution(
        topo,
        source_faces,
        result,
        pairs.into_iter().collect_entity_map(),
    )
}

// Share the checks and history construction across the different iterators
// used by face moves. Only collecting the pairs depends on the iterator.
#[cfg_attr(target_arch = "wasm32", inline(never))]
fn checked_face_evolution(
    topo: &Topology,
    source_faces: &[FaceId],
    result: SolidId,
    map: BTreeMap<usize, FaceId>,
) -> Result<EvolutionMap, crate::OperationsError> {
    let source: std::collections::BTreeSet<_> = source_faces
        .iter()
        .map(|face| face.index())
        .collect_btree_set();
    let result_faces = solid_faces(topo, result)?;
    let outputs: std::collections::BTreeSet<_> =
        map.values().map(|face| face.index()).collect_btree_set();
    let expected_outputs: std::collections::BTreeSet<_> = result_faces
        .iter()
        .map(|face| face.index())
        .collect_btree_set();
    if map.keys().copied().collect_btree_set() != source
        || outputs != expected_outputs
        || map.len() != result_faces.len()
    {
        return Err(remus_offset::OffsetError::TopologyChange {
            kind: remus_offset::RefusalKind::Unproven,
            face: source_faces.first().copied(),
            edge: None,
            reason: "move-face construction map is not total and one-to-one".into(),
        }
        .into());
    }

    let mut evolution = EvolutionMap::exact();
    for (input, output) in map {
        evolution.add_modified(input, output.index());
    }
    Ok(evolution)
}

/// Validate and translate the Phase 4.3 cylindrical move contract.
///
/// The lower-layer move engine preserves an existing adjacency graph and is
/// intentionally independent of booleans. Radial edits reuse the established
/// exact cylindrical resize construction here at L3, after refusing every
/// trim configuration that construction cannot preserve exactly.
///
/// The new radius follows the wall's outward normal: a bore's points to its
/// axis, so its radius falls by `distance`; a boss's points away, so its
/// radius grows by it. A boss wall must be a full turn between two circles
/// on planes square to its axis. Any other outward wall keeps the
/// `radial_move_outward_wall` refusal.
fn radial_move_request(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
) -> Result<Option<(FaceId, f64)>, crate::OperationsError> {
    let Some(&reference) = faces.first() else {
        return Ok(None);
    };
    let source_faces = solid_faces(topo, solid)?;
    let source_face_indices: std::collections::HashSet<_> =
        source_faces.iter().map(|face| face.index()).collect();
    if !source_face_indices.contains(&reference.index()) {
        return Err(remus_offset::OffsetError::FaceNotInSolid {
            face: reference,
            solid,
        }
        .into());
    }

    let reference_data = topo.face(reference)?;
    let FaceSurface::Cylinder(cylinder) = reference_data.surface() else {
        return Ok(None);
    };
    let cylinder = cylinder.clone();
    let tolerance = Tolerance::new();
    if !distance.is_finite() || distance.abs() <= tolerance.linear {
        return Err(remus_offset::OffsetError::InvalidInput {
            reason: "move-face distance must be non-zero and finite".into(),
        }
        .into());
    }

    let mut selected = std::collections::HashSet::with_capacity(faces.len());
    for &face in faces {
        if !source_face_indices.contains(&face.index()) {
            return Err(remus_offset::OffsetError::FaceNotInSolid { face, solid }.into());
        }
        if !selected.insert(face.index()) {
            return Err(remus_offset::OffsetError::InvalidInput {
                reason: format!(
                    "move-face selection contains face {} more than once",
                    face.index()
                ),
            }
            .into());
        }
    }
    if let Some(&face) = faces.get(1) {
        return Err(remus_offset::OffsetError::MoveGroupMismatch {
            reference,
            face,
            reason: "a radial move requires exactly one cylindrical bore face".into(),
        }
        .into());
    }
    let bore = reference_data.is_reversed();
    let supported = bore
        || (reference_data.inner_wires().is_empty()
            && cylindrical_face_is_full_turn(topo, reference, &cylinder)?
            && validate_cylindrical_bore_boundary(topo, solid, reference, &cylinder).is_ok());
    if !supported {
        return Err(remus_offset::OffsetError::UnsupportedMoveFace {
            face: reference,
            surface_type: reference_data.surface().type_tag(),
            cause: remus_offset::UnsupportedMoveCause::RadialMoveOutwardWall,
            reason: "radial move supports an outward wall only as a full turn between two circles on planes square to its axis".into(),
        }
        .into());
    }
    if !reference_data.inner_wires().is_empty() {
        return Err(remus_offset::OffsetError::UnsupportedMoveFace {
            face: reference,
            surface_type: reference_data.surface().type_tag(),
            cause: remus_offset::UnsupportedMoveCause::BoreInnerTrim,
            reason: "a moved bore wall cannot carry inner trim wires".into(),
        }
        .into());
    }

    validate_cylindrical_bore_boundary(topo, solid, reference, &cylinder)?;
    let new_radius = if bore {
        cylinder.radius() - distance
    } else {
        cylinder.radius() + distance
    };
    if new_radius <= tolerance.linear {
        return Err(remus_offset::OffsetError::TopologyChange {
            kind: if new_radius <= 0.0 {
                crate::RefusalKind::Limit
            } else {
                crate::RefusalKind::Unproven
            },
            face: Some(reference),
            edge: None,
            reason: format!(
                "radial move collapses the {}: radius {} {} distance {distance} <= {}",
                if bore { "bore" } else { "boss" },
                cylinder.radius(),
                if bore { '-' } else { '+' },
                tolerance.linear
            ),
        }
        .into());
    }
    Ok(Some((reference, new_radius)))
}

fn validate_cylindrical_bore_boundary(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
    cylinder: &CylindricalSurface,
) -> Result<(), crate::OperationsError> {
    let edge_faces = remus_topology::explorer::edge_to_face_map(topo, solid)?;
    let face_data = topo.face(face)?;
    let wire = topo.wire(face_data.outer_wire())?;
    let mut visited = std::collections::HashSet::new();
    let mut rim_count = 0_usize;

    for oriented in wire.edges() {
        let edge = oriented.edge();
        if !visited.insert(edge.index()) {
            continue;
        }
        let adjacent = edge_faces.get(&edge.index()).ok_or_else(|| {
            remus_offset::OffsetError::TopologyChange {
                kind: remus_offset::RefusalKind::InvalidInput,
                face: Some(face),
                edge: Some(edge),
                reason: "bore boundary edge has no solid adjacency record".into(),
            }
        })?;
        if adjacent.len() != 2 {
            return Err(remus_offset::OffsetError::TopologyChange {
                kind: remus_offset::RefusalKind::InvalidInput,
                face: Some(face),
                edge: Some(edge),
                reason: format!(
                    "bore boundary edge has {} face uses, expected 2",
                    adjacent.len()
                ),
            }
            .into());
        }
        if adjacent[0] == adjacent[1] {
            continue;
        }

        let neighbor = adjacent
            .iter()
            .copied()
            .find(|candidate| *candidate != face)
            .ok_or_else(|| remus_offset::OffsetError::TopologyChange {
                kind: remus_offset::RefusalKind::InvalidInput,
                face: Some(face),
                edge: Some(edge),
                reason: "bore rim does not identify a distinct support face".into(),
            })?;
        let neighbor_data = topo.face(neighbor)?;
        let FaceSurface::Plane { normal, .. } = neighbor_data.surface() else {
            return Err(remus_offset::OffsetError::UnsupportedMoveFace {
                face: neighbor,
                surface_type: neighbor_data.surface().type_tag(),
                cause: remus_offset::UnsupportedMoveCause::UnsupportedNeighbor {
                    selected: face,
                    selected_surface_type: face_data.surface().type_tag(),
                    edge,
                },
                reason: format!("face bounds cylindrical bore rim edge {}", edge.index()),
            }
            .into());
        };
        if normal.dot(cylinder.axis()).abs() < 1.0 - Tolerance::new().angular {
            return Err(remus_offset::OffsetError::UnsupportedMoveFace {
                face: neighbor,
                surface_type: neighbor_data.surface().type_tag(),
                cause: remus_offset::UnsupportedMoveCause::BoreSupportAlignment,
                reason: "bore support plane is not perpendicular to the cylinder axis".into(),
            }
            .into());
        }
        if !matches!(
            topo.edge(edge)?.curve(),
            remus_topology::edge::EdgeCurve::Circle(_)
        ) {
            return Err(remus_offset::OffsetError::UnsupportedMoveFace {
                face,
                surface_type: face_data.surface().type_tag(),
                cause: remus_offset::UnsupportedMoveCause::BoreRimCurve,
                reason: format!("bore rim edge {} is not an exact circle", edge.index()),
            }
            .into());
        }
        rim_count += 1;
    }

    if rim_count != 2 {
        return Err(remus_offset::OffsetError::UnsupportedMoveFace {
            face,
            surface_type: face_data.surface().type_tag(),
            cause: remus_offset::UnsupportedMoveCause::BoreRimCount,
            reason: format!("bore wall has {rim_count} supported circular rims, expected 2"),
        }
        .into());
    }
    Ok(())
}

fn prepare_offset_sweep(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
) -> Result<Option<SweptRegionCheck>, crate::OperationsError> {
    let Some(&reference) = faces.first() else {
        return Ok(None);
    };
    let Some(normal) = topo.face(reference)?.effective_plane_normal() else {
        return Ok(None);
    };
    SweptRegionCheck::prepare(
        topo,
        solid,
        &faces.iter().copied().collect(),
        &HashSet::new(),
        normal,
    )
    .map(Some)
}

/// Build a tentative offset under the caller's rollback scope. Check both
/// the source sweep and any growth in the rebuilt footprint before commit.
///
/// The sweep's boxes run along the world's axes, so on a turned part they
/// can meet a face the move stays clear of. One face's move is then built
/// when separating planes prove it clear of every face it does not border
/// ([`hull_sweep`]) and it goes through on a private copy
/// ([`clear_move_builds`]); otherwise the boxes' refusal stands, with the
/// arena as they left it, its handle slots included.
fn offset_faces_checked(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
    swept: Option<&SweptRegionCheck>,
) -> Result<(remus_offset::MoveFacesEntityResult, SplitEdges), crate::OperationsError> {
    if let Some(swept) = swept
        && let Err(refusal) = swept.check_offset_before_rebuild(topo, distance)
    {
        let &[face] = faces else {
            return Err(refusal);
        };
        if !hull_sweep::sweep_is_clear(topo, solid, face, swept.normal * distance)
            || clear_move_builds(topo, solid, face, distance).is_err()
        {
            return Err(refusal);
        }
        return offset_faces_rebuilt(topo, solid, faces, distance, Some(swept))
            .map_err(|_| refusal);
    }
    offset_faces_rebuilt(topo, solid, faces, distance, swept)
}

/// The move of one face whose sweep separating planes cleared, tried on a
/// private copy of `solid` through every check the edit runs after it: a
/// rebuild refused in the caller's arena would retire handle slots there,
/// which the boxes' refusal never did.
#[cfg_attr(target_arch = "wasm32", inline(never))]
fn clear_move_builds(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
    distance: f64,
) -> Result<(), crate::OperationsError> {
    let (mut trial, solid, face) = private_copy(topo, solid, face)?;
    let swept = prepare_offset_sweep(&trial, solid, &[face])?;
    let (moved, _) = offset_faces_rebuilt(&mut trial, solid, &[face], distance, swept.as_ref())?;
    check_offset_volume(&trial, solid, &[face], distance, moved.solid)?;
    validate_moved_solid(&trial, &[face], moved.solid)
}

/// `solid` alone in an arena of its own, with its image and that of `face`.
#[cfg_attr(target_arch = "wasm32", inline(never))]
pub(crate) fn private_copy(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
) -> Result<(Topology, SolidId, FaceId), crate::OperationsError> {
    let mut copy = Topology::new();
    let copied = crate::copy::copy_solid_between_with_entity_map(topo, &mut copy, solid)?;
    let face = copied.face_map.get(&face.index()).copied().ok_or_else(|| {
        crate::OperationsError::InvalidInput {
            reason: format!("face {} is not a face of the solid", face.index()),
        }
    })?;
    Ok((copy, copied.solid, face))
}

/// [`offset_faces_checked`] once the source sweep is clear.
#[cfg_attr(target_arch = "wasm32", inline(never))]
fn offset_faces_rebuilt(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
    swept: Option<&SweptRegionCheck>,
) -> Result<(remus_offset::MoveFacesEntityResult, SplitEdges), crate::OperationsError> {
    let moved = crate::performance::timed("move_faces.offset_engine", || {
        remus_offset::move_faces_with_entity_map(topo, solid, faces, distance)
    });
    let (moved, split_edges) = match moved {
        Ok(moved) => (moved, Vec::new()),
        Err(error) => match move_with_relocated_seams(topo, solid, faces, distance)
            .or_else(|| move_with_merged_arcs(topo, solid, faces, distance, &error))
        {
            Some(moved) => moved,
            None => {
                return Err(blend_support::unproven_when_blend_support(
                    topo,
                    solid,
                    error.into(),
                ));
            }
        },
    };
    if let Some(swept) = swept {
        swept.check_rebuilt_offset(topo, &moved, distance)?;
    }
    Ok((moved, split_edges))
}

/// The move of planar faces through the blend group of the neighbour the
/// planar move refused (`refusal`: an unsupported neighbour that is a torus,
/// a cone off the move's axis or a freeform face, such as a boss's foot
/// round on the face the move slides along): the group removed to sharp, the
/// sharp faces moved, the group re-filleted
/// ([`crate::blend_cluster::move_faces_through_neighbor_group`]). `None` when
/// the refusal is another, the route does not apply or it refuses.
fn move_through_neighbor_group(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
    refusal: &crate::OperationsError,
) -> Result<Option<DirectEditEvolution>, crate::OperationsError> {
    let crate::OperationsError::Offset(remus_offset::OffsetError::UnsupportedMoveFace {
        face: blend,
        cause: remus_offset::UnsupportedMoveCause::UnsupportedNeighbor { .. },
        ..
    }) = refusal
    else {
        return Ok(None);
    };
    match topo.face(*blend)?.surface() {
        FaceSurface::Torus(_) | FaceSurface::Cone(_) | FaceSurface::Nurbs(_) => {}
        FaceSurface::Plane { .. } | FaceSurface::Cylinder(_) | FaceSurface::Sphere(_) => {
            return Ok(None);
        }
    }
    let routed = crate::performance::timed("move_faces.neighbor_group", || {
        crate::blend_cluster::move_faces_through_neighbor_group(
            topo, solid, faces, *blend, distance,
        )
    });
    // The route only ever turns this refusal into an exact result: when it
    // does not apply or refuses for any reason, the planar refusal stands.
    let Some(edit) = routed.ok().flatten() else {
        return Ok(None);
    };
    // The group is rebuilt on a private arena; its edge and vertex claims
    // are induced from the face history, as for the move through the
    // group a moved face supports.
    let Ok(boundary) = crate::resize_blend::group_boundary_evolution(topo, solid, &edit) else {
        return Ok(None);
    };
    Ok(Some((
        MoveFacesResult {
            solid: edit.solid,
            evolution: edit.evolution,
        },
        BoundaryClaims {
            pairs: boundary.identity_pairs(),
            events: boundary.non_identity_events(),
        },
    )))
}

/// The planar move's result after its rebuild refused with `refusal`: the
/// move through the blend group of the neighbour it names
/// ([`move_through_neighbor_group`]) when that route builds a result that
/// passes [`validate_moved_solid`], else `refusal` unchanged. Shared by the
/// unprepared and the prepared move, so both build the same bodies.
fn neighbor_group_or(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
    refusal: crate::OperationsError,
) -> Result<DirectEditEvolution, crate::OperationsError> {
    if let Some(edit) = move_through_neighbor_group(topo, solid, faces, distance, &refusal)?
        && validate_moved_solid(topo, faces, edit.0.solid).is_ok()
    {
        return Ok(edit);
    }
    Err(refusal)
}

/// Source edges a planar move cut in two, each with one of its pieces in
/// the result (one entry per piece), beside the move's one-to-one edge map.
pub(crate) type SplitEdges = Vec<(usize, remus_topology::EdgeId)>;

/// `(source edge, result piece)` pairs of `splits` as edge history.
fn split_edge_pairs(splits: &SplitEdges) -> impl Iterator<Item = (EntityKey, EntityKey)> + '_ {
    splits
        .iter()
        .map(|&(source, piece)| (EntityKey::edge(source), EntityKey::edge(piece.index())))
}

/// The planar move of `faces` on a copy of `solid` whose cylinder seams the
/// move would tear are moved clear first ([`crate::seam_relocation`]), with
/// every map read from `solid`. A rim arc the relocation cut in two has no
/// one-to-one image; it is reported with both pieces. `None` when no seam is
/// torn, or the move still refuses with them moved: the caller keeps its own
/// refusal.
fn move_with_relocated_seams(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
) -> Option<(remus_offset::MoveFacesEntityResult, SplitEdges)> {
    let snapshot = remus_topology::transaction::RollbackSnapshot::capture(topo);
    let attempt = (|| -> Result<Option<(remus_offset::MoveFacesEntityResult, SplitEdges)>, crate::OperationsError> {
        let Some(relocated) = crate::seam_relocation::relocate_torn_seams(topo, solid, faces)?
        else {
            return Ok(None);
        };
        let copy = relocated.copy;
        let on_copy: Vec<FaceId> = faces
            .iter()
            .filter_map(|face| copy.face_map.get(&face.index()).copied())
            .collect();
        if on_copy.len() != faces.len() {
            return Ok(None);
        }
        let Ok(moved) = crate::performance::timed("move_faces.offset_engine", || {
            remus_offset::move_faces_with_entity_map(topo, copy.solid, &on_copy, distance)
        }) else {
            return Ok(None);
        };
        let mut split_edges = Vec::new();
        for (source, copied) in &copy.edge_map {
            if let Some((_, pieces)) = relocated.splits.iter().find(|(arc, _)| arc == copied) {
                for piece in pieces {
                    let Some(&result) = moved.edge_map.get(&piece.index()) else {
                        return Ok(None);
                    };
                    split_edges.push((*source, result));
                }
            }
        }
        split_edges.compact_sort_unstable_by_key(|&(source, piece)| (source, piece.index()));
        Ok(Some((
            remus_offset::MoveFacesEntityResult {
                solid: moved.solid,
                face_map: through_copy(&copy.face_map, &moved.face_map, |face| face.index()),
                edge_map: through_copy(&copy.edge_map, &moved.edge_map, |edge| edge.index()),
                vertex_map: through_copy(&copy.vertex_map, &moved.vertex_map, |vertex| {
                    vertex.index()
                }),
            },
            split_edges,
        )))
    })();
    if let Ok(Some(moved)) = attempt {
        snapshot.commit(topo);
        Some(moved)
    } else {
        snapshot.restore(topo);
        None
    }
}

/// The planar move of `faces` on a copy of `solid` whose split rim arcs
/// and seams in the way of a sliding corner are joined and moved first
/// ([`arc_merge`]), after the rebuild refused `error`. `None` keeps the
/// caller's refusal.
fn move_with_merged_arcs(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    distance: f64,
    error: &remus_offset::OffsetError,
) -> Option<(remus_offset::MoveFacesEntityResult, SplitEdges)> {
    let edge = arc_merge::lost_trim_edge(error)?;
    arc_merge::rebuild_with_merged_arcs(topo, solid, faces, edge, |topo, solid, faces| {
        crate::performance::timed("move_faces.offset_engine", || {
            remus_offset::move_faces_with_entity_map(topo, solid, faces, distance)
        })
        .map_err(Into::into)
    })
}

/// `source index -> copy entity` followed by `copy index -> result entity`.
fn through_copy<A, B: Copy>(
    copy: &std::collections::HashMap<usize, A>,
    moved: &std::collections::HashMap<usize, B>,
    index: impl Fn(&A) -> usize,
) -> std::collections::HashMap<usize, B> {
    copy.iter()
        .filter_map(|(&source, copied)| moved.get(&index(copied)).map(|&result| (source, result)))
        .collect()
}

#[cfg(test)]
pub(crate) fn refuse_swept_region_intersections(
    topo: &Topology,
    solid: SolidId,
    swept_faces: &std::collections::HashSet<FaceId>,
    excluded_candidates: &std::collections::HashSet<FaceId>,
    normal: Vec3,
    distance: f64,
) -> Result<(), crate::OperationsError> {
    SweptRegionCheck::prepare(topo, solid, swept_faces, excluded_candidates, normal)?
        .check(topo, distance)
}

/// The distance-independent half of the swept-region refusal:
/// for each swept face, its box and the box of every nonadjacent face that
/// can reach its source footprint or a cap that widens on a conical support.
#[derive(Debug, Clone)]
pub(crate) struct SweptRegionCheck {
    normal: Vec3,
    /// Swept faces in face order, so a refusal always names the same face.
    swept: Vec<SweptFace>,
    /// Faces that translate rigidly with the swept ones without being swept
    /// themselves (blend bands, chamfers and supports a blend translation
    /// carries), each with its box and whether it is planar. A footprint
    /// proof on a swept face clears an obstacle only when every companion is
    /// clear of it too, and every companion must clear every face it may
    /// reach on its own ([`companion_sweep::Companion::blocking`]).
    companions: Vec<companion_sweep::Companion>,
}

/// A swept face, its box, and every candidate face it may reach with that
/// candidate's box and whether it lies radially clear of the face's sweep.
#[derive(Debug, Clone)]
struct SweptFace {
    face: FaceId,
    original: Aabb3,
    prismatic: bool,
    limiting_cone: Option<FaceId>,
    candidates: Vec<SweptCandidate>,
}

/// How far a swept face's source boundary describes it along the move.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Footprint {
    /// Ordinary offset: the boundary may be re-limited.
    Offset,
    /// A cap join: re-trims fixed supports within its coaxial extent.
    Joined,
    /// Blend translation: the boundary translates rigidly.
    Rigid,
}

#[derive(Debug, Clone)]
struct SweptCandidate {
    face: FaceId,
    bounds: Aabb3,
    overlaps_source: bool,
    /// [`coaxial_sweep_is_radially_disjoint`] holds for the face's source
    /// boundary. Like the planar footprint proof it only clears the
    /// candidate while that boundary translates rigidly.
    radially_clear: bool,
}

impl SweptRegionCheck {
    pub(crate) fn prepare(
        topo: &Topology,
        solid: SolidId,
        swept_faces: &std::collections::HashSet<FaceId>,
        excluded_candidates: &std::collections::HashSet<FaceId>,
        normal: Vec3,
    ) -> Result<Self, crate::OperationsError> {
        let edge_faces = remus_topology::explorer::edge_to_face_map(topo, solid)?;
        let source_faces = solid_faces(topo, solid)?;
        let mut ordered: Vec<FaceId> = swept_faces.iter().copied().collect();
        ordered.compact_sort_by_key(|face| face.index());
        let mut swept = Vec::with_capacity(ordered.len());
        for moved_face in ordered {
            let mut adjacent = std::collections::HashSet::new();
            for faces in edge_faces.values() {
                if faces.contains(&moved_face) {
                    adjacent.extend(faces.iter().copied());
                }
            }
            let original = crate::measure::face_bounding_box(topo, moved_face)?;
            let mut neighbours = adjacent.iter().copied().filter(|&face| face != moved_face);
            let limiting_cone = neighbours.next().filter(|&face| {
                neighbours.next().is_none()
                    && topo
                        .face(face)
                        .is_ok_and(|face| matches!(face.surface(), FaceSurface::Cone(_)))
            });
            let mut candidates = Vec::new();
            for &candidate in &source_faces {
                if swept_faces.contains(&candidate)
                    || excluded_candidates.contains(&candidate)
                    || adjacent.contains(&candidate)
                {
                    continue;
                }
                let bounds = crate::measure::face_bounding_box(topo, candidate)?;
                let overlaps_source = original.intersects(bounds);
                if !overlaps_source || limiting_cone.is_some() {
                    candidates.push(SweptCandidate {
                        face: candidate,
                        bounds,
                        overlaps_source,
                        radially_clear: !overlaps_source
                            && coaxial_sweep_is_radially_disjoint(
                                topo, moved_face, candidate, normal,
                            )?,
                    });
                }
            }
            let prismatic = adjacent.iter().filter(|&&f| f != moved_face).all(|&f| {
                topo.face(f).is_ok_and(|f| match f.surface() {
                    FaceSurface::Plane { normal: n, .. } => n.dot(normal) == 0.0,
                    FaceSurface::Cylinder(c) => c.axis().cross(normal).length_squared() == 0.0,
                    FaceSurface::Cone(_)
                    | FaceSurface::Sphere(_)
                    | FaceSurface::Torus(_)
                    | FaceSurface::Nurbs(_) => false,
                })
            });
            swept.push(SweptFace {
                face: moved_face,
                original,
                prismatic,
                limiting_cone,
                candidates,
            });
        }
        Ok(Self {
            normal,
            swept,
            companions: Vec::new(),
        })
    }

    /// Records the faces that translate rigidly with the swept ones, for
    /// [`Self::check_rigid_translation`], with every face of `solid` each may
    /// reach: all but the swept faces, the companions, the `excluded` faces
    /// (which stretch with the move) and its own neighbours.
    pub(crate) fn with_rigid_companions(
        mut self,
        topo: &Topology,
        solid: SolidId,
        mut faces: Vec<FaceId>,
        excluded: &std::collections::HashSet<FaceId>,
    ) -> Result<Self, crate::OperationsError> {
        faces.compact_sort_by_key(|face| face.index());
        faces.dedup();
        let source_faces = solid_faces(topo, solid)?;
        let adjacency = remus_topology::adjacency::AdjacencyIndex::build(topo, solid)?;
        let moving: std::collections::HashSet<FaceId> = self
            .swept
            .iter()
            .map(|swept| swept.face)
            .chain(faces.iter().copied())
            .collect();
        let normal = self.normal;
        self.companions = faces
            .into_iter()
            .map(|face| {
                let neighbours: std::collections::HashSet<FaceId> =
                    adjacency.neighbors_of_face(face).iter().copied().collect();
                companion_sweep::Companion::prepare(
                    topo,
                    face,
                    &source_faces,
                    &|candidate| moving.contains(&candidate) || excluded.contains(&candidate),
                    &|candidate| neighbours.contains(&candidate),
                    normal,
                )
            })
            .collect::<Result<_, crate::OperationsError>>()?;
        Ok(self)
    }

    /// Whether every rigid companion provably misses `candidate` over a
    /// translation by `delta`: its swept box misses the candidate's box, it
    /// is planar and its own footprint proof clears the candidate, its own
    /// sweep about its axis clears it, or the candidate lies within a reach
    /// of an axis along the move that the companion stays outside of (a
    /// junction torus about a boss, beside a thread inside the boss's bore).
    fn companions_clear(
        &self,
        topo: &Topology,
        candidate: FaceId,
        bounds: Aabb3,
        delta: Vec3,
    ) -> bool {
        self.companions.iter().all(|companion| {
            let boxes_miss = companion.original().is_some_and(|original| {
                let destination = Aabb3 {
                    min: original.min + delta,
                    max: original.max + delta,
                };
                !original.union(destination).intersects(bounds)
            });
            boxes_miss
                || (companion.planar()
                    && radial_clearance::outside_planar_sweep(
                        topo,
                        companion.face(),
                        candidate,
                        delta,
                    ))
                || companion.sweep_clears(candidate, delta)
                || radial_clearance::companion_clears_core(
                    topo,
                    companion.face(),
                    candidate,
                    self.normal,
                )
                .unwrap_or(false)
        })
    }

    /// Refuses a move by `distance` whose swept region reaches a candidate,
    /// for a move whose selection may re-trim fixed supports but keeps its
    /// own extent about any coaxial support (a cap joining its shoulder).
    pub(crate) fn check(
        &self,
        topo: &Topology,
        distance: f64,
    ) -> Result<(), crate::OperationsError> {
        self.check_footprints(topo, distance, Footprint::Joined, &self.swept)
    }

    /// [`Self::check`] for an ordinary offset, which may re-limit a swept
    /// face's boundary against a slanted neighbour (a ledge's rim running up
    /// an inward cone). Clearance proofs read the source boundary, so they
    /// apply only when every neighbour is parallel to the move.
    pub(crate) fn check_offset(
        &self,
        topo: &Topology,
        distance: f64,
    ) -> Result<(), crate::OperationsError> {
        self.check_footprints(topo, distance, Footprint::Offset, &self.swept)
    }

    /// Defer a potential widening cap until its rebuilt rim is available.
    fn check_offset_before_rebuild(
        &self,
        topo: &Topology,
        distance: f64,
    ) -> Result<(), crate::OperationsError> {
        self.check_footprints(
            topo,
            distance,
            Footprint::Offset,
            self.swept
                .iter()
                .filter(|swept| swept.limiting_cone.is_none()),
        )
    }

    /// Ordinary offsets of a circular cap on a single coaxial cone are
    /// re-limited by that cone. A widening cap must clear all fixed faces,
    /// including those whose boxes already overlapped the original cap box.
    fn check_rebuilt_offset(
        &self,
        topo: &Topology,
        moved: &remus_offset::MoveFacesEntityResult,
        distance: f64,
    ) -> Result<(), crate::OperationsError> {
        for swept in &self.swept {
            let Some(support) = swept.limiting_cone else {
                continue;
            };
            let rebuilt = moved.face_map.get(&swept.face.index()).ok_or_else(|| {
                remus_offset::OffsetError::TopologyChange {
                    kind: remus_offset::RefusalKind::Unproven,
                    face: Some(swept.face),
                    edge: None,
                    reason: "no rebuilt face to check for offset clearance".into(),
                }
            })?;
            let Some(sweep) = companion_sweep::Sweep::for_widening_cap(
                topo,
                swept.face,
                *rebuilt,
                support,
                self.normal,
            )?
            else {
                self.check_footprints(topo, distance, Footprint::Offset, [swept])?;
                continue;
            };
            for candidate in &swept.candidates {
                if !sweep.clears_fixed_face(topo, candidate.face)? {
                    return Err(remus_offset::OffsetError::TopologyChange {
                        kind: remus_offset::RefusalKind::Unproven,
                        face: Some(swept.face),
                        edge: None,
                        reason: format!(
                            "re-limited face reaches nonadjacent face {} before completing the move",
                            candidate.face.index()
                        ),
                    }
                    .into());
                }
            }
        }
        Ok(())
    }

    // The blend translation path moves the selected trims as rigid geometry.
    // A re-limited plane can change its footprint against a slanted support.
    pub(crate) fn check_rigid_translation(
        &self,
        topo: &Topology,
        distance: f64,
    ) -> Result<(), crate::OperationsError> {
        self.check_footprints(topo, distance, Footprint::Rigid, &self.swept)
    }

    fn check_footprints<'a>(
        &self,
        topo: &Topology,
        distance: f64,
        footprint: Footprint,
        faces: impl IntoIterator<Item = &'a SweptFace>,
    ) -> Result<(), crate::OperationsError> {
        let delta = self.normal * distance;
        for SweptFace {
            face: moved_face,
            original,
            prismatic,
            candidates,
            ..
        } in faces
        {
            let destination = Aabb3 {
                min: original.min + delta,
                max: original.max + delta,
            };
            let swept = original.union(destination);
            let rigid = footprint == Footprint::Rigid || *prismatic;
            let radial = rigid || footprint == Footprint::Joined;
            if let Some(SweptCandidate {
                face: candidate, ..
            }) = candidates.iter().find(|candidate| {
                !candidate.overlaps_source
                    && swept.intersects(candidate.bounds)
                    && !(((radial && candidate.radially_clear)
                        || (rigid
                            && radial_clearance::outside_planar_sweep(
                                topo,
                                *moved_face,
                                candidate.face,
                                delta,
                            )))
                        // In a rigid translation every face moving with this
                        // one must miss the candidate too, whichever proof
                        // cleared this one: a cap's footprint says nothing
                        // about the chamfer it carries, nor its axis distance
                        // about the band. A cap joining its shoulder meets
                        // the fixed rim with its bands by design; the axial
                        // travel limits bound those.
                        && (!rigid
                            || self.companions_clear(
                                topo,
                                candidate.face,
                                candidate.bounds,
                                delta,
                            )))
            }) {
                return Err(remus_offset::OffsetError::TopologyChange {
                    kind: remus_offset::RefusalKind::Unproven,
                    face: Some(*moved_face),
                    edge: None,
                    reason: format!(
                        "swept face reaches nonadjacent face {} before completing the move",
                        candidate.index()
                    ),
                }
                .into());
            }
        }
        if footprint == Footprint::Rigid {
            for companion in &self.companions {
                if let Some(candidate) = companion.blocking(delta) {
                    return Err(remus_offset::OffsetError::TopologyChange {
                        kind: remus_offset::RefusalKind::Unproven,
                        face: Some(companion.face()),
                        edge: None,
                        reason: format!(
                            "swept face reaches nonadjacent face {} before completing the move \
                             (it moves with the selection)",
                            candidate.index()
                        ),
                    }
                    .into());
                }
            }
        }
        Ok(())
    }
}

pub(crate) fn move_is_prismatic(
    topo: &Topology,
    solid: SolidId,
    selected_faces: &[FaceId],
) -> Result<bool, crate::OperationsError> {
    let Some(&reference) = selected_faces.first() else {
        return Ok(false);
    };
    let Some(move_normal) = topo.face(reference)?.effective_plane_normal() else {
        return Ok(false);
    };
    let selected: std::collections::HashSet<_> =
        selected_faces.iter().map(|face| face.index()).collect();
    let edge_faces = remus_topology::explorer::edge_to_face_map(topo, solid)?;
    let tolerance = Tolerance::new();
    for faces in edge_faces.values() {
        if faces.len() != 2 || faces[0] == faces[1] {
            continue;
        }
        let first_selected = selected.contains(&faces[0].index());
        let second_selected = selected.contains(&faces[1].index());
        if first_selected == second_selected {
            continue;
        }
        let neighbor = if first_selected { faces[1] } else { faces[0] };
        let invariant = match topo.face(neighbor)?.surface() {
            FaceSurface::Plane { normal, .. } => normal.dot(move_normal).abs() <= tolerance.angular,
            FaceSurface::Cylinder(cylinder) => {
                cylinder.axis().dot(move_normal).abs() >= 1.0 - tolerance.angular
            }
            _ => false,
        };
        if !invariant {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Move a planar face of `solid` along its outward normal.
///
/// A positive `distance` adds material (the face is pulled outward), a
/// negative one removes it (the face is pushed into the solid). The tool is
/// extruded from the face itself, so inner wires are carried through and a
/// face with holes keeps them as holes.
///
/// Coplanar seams left where the tool meets the original solid are merged, so
/// pulling a face twice by 1 gives the same topology as pulling it once by 2.
///
/// # Errors
///
/// Returns an error if `distance` is zero or non-finite, the face is not part
/// of `solid`, the face is not planar, or the result's shell is not closed.
pub fn push_pull_face(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    distance: f64,
) -> Result<SolidId, crate::OperationsError> {
    let tol = Tolerance::new();

    if !distance.is_finite() {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("push/pull distance must be finite, got {distance}"),
        });
    }
    if distance.abs() <= tol.linear {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("push/pull distance must be non-zero, got {distance}"),
        });
    }

    ensure_face_in_solid(topo, solid, face)?;

    if let Some(result) = push_pull_simple_cylinder_cap(topo, solid, face, distance)? {
        return Ok(result);
    }

    let face_data = topo.face(face)?;
    let normal =
        face_data
            .effective_plane_normal()
            .ok_or_else(|| crate::OperationsError::InvalidInput {
                reason: format!(
                    "push/pull requires a planar face, face {} is {}",
                    face.index(),
                    face_data.surface().type_tag()
                ),
            })?;

    // Extrude a COPY: `extrude` reuses the profile wire's edges for its bottom
    // cap, and a tool sharing edges with the operand it is cut from feeds the
    // boolean two solids that alias the same topology.
    let profile = copy_face(topo, face)?;

    // `extrude` walks the profile along `direction * distance`; give it the
    // outward normal for a pull and the inward one for a push, always with a
    // positive length, so the tool occupies the slab actually being added or
    // removed and stays flush with the face's own plane.
    let (direction, op) = if distance > 0.0 {
        (normal, BooleanOp::Fuse)
    } else {
        (-normal, BooleanOp::Cut)
    };
    let tool = extrude(topo, profile, direction, distance.abs())?;

    // A prismatic push/pull moves exactly `area * |distance|` of material, so
    // the result's volume is known before the boolean runs. Checking it is
    // what stops a silently-degraded result reaching the caller: a face whose
    // hole walls must merge with a coaxial wall already in the solid can come
    // back closed, correctly shaped at a glance, and short a bore.
    let expected = match oracle_volume(topo, solid)? {
        Some(before) => {
            let area = crate::measure::face_area(topo, face, verify_deflection(topo, solid))?;
            Some(distance.mul_add(area, before))
        }
        None => None,
    };

    let result = boolean(topo, op, solid, tool)?;
    unify_faces(topo, result)?;
    drop_stranded_inner_wires(topo, result)?;
    ensure_closed_shell(topo, result, "push/pull")?;
    ensure_volume(topo, result, expected, "push/pull")?;
    Ok(result)
}

/// Rebuild a three-face analytic cylinder when either cap moves.
///
/// The generic cut path can select the swept cap slab instead of the
/// remaining cylinder when the top cap moves inward. Restrict this exact
/// construction to a fully proved primitive topology; every decorated or
/// trimmed cylinder continues through the general push/pull path.
fn push_pull_simple_cylinder_cap(
    topo: &mut Topology,
    solid: SolidId,
    selected: FaceId,
    distance: f64,
) -> Result<Option<SolidId>, crate::OperationsError> {
    let faces = solid_faces(topo, solid)?;
    if faces.len() != 3 {
        return Ok(None);
    }

    let mut cylinder = None;
    let mut caps = Vec::with_capacity(2);
    for candidate in faces {
        let data = topo.face(candidate)?;
        match data.surface() {
            FaceSurface::Cylinder(surface)
                if cylinder.is_none() && !data.is_reversed() && data.inner_wires().is_empty() =>
            {
                cylinder = Some((candidate, surface.clone()));
            }
            FaceSurface::Plane { .. } if data.inner_wires().is_empty() => caps.push(candidate),
            _ => return Ok(None),
        }
    }
    let Some((cylinder_face, cylinder)) = cylinder else {
        return Ok(None);
    };
    if caps.len() != 2 || !caps.contains(&selected) {
        return Ok(None);
    }

    let axis = unit(cylinder.axis())?;
    let (base, height) = axial_extent(topo, cylinder_face, &cylinder)?;
    let scale = cylinder.radius().max(height).max(1.0);
    let tolerance = Tolerance::new();
    let match_tolerance = tolerance.linear.max(scale * 1e-9);

    let mut bottom = None;
    let mut top = None;
    for cap in caps {
        let Some(position) =
            simple_cylinder_cap_position(topo, cap, &cylinder, base, axis, match_tolerance)?
        else {
            return Ok(None);
        };
        if position.abs() <= match_tolerance && bottom.replace(cap).is_none() {
            continue;
        }
        if (position - height).abs() <= match_tolerance && top.replace(cap).is_none() {
            continue;
        }
        return Ok(None);
    }
    let (Some(bottom), Some(top)) = (bottom, top) else {
        return Ok(None);
    };

    let new_height = height + distance;
    if new_height <= tolerance.linear {
        return Err(crate::OperationsError::EditRefused {
            kind: if new_height <= 0.0 {
                crate::RefusalKind::Limit
            } else {
                crate::RefusalKind::Unproven
            },
            reason: format!(
                "push/pull distance {distance} would collapse cylinder height {height}"
            ),
        });
    }

    let new_base = if selected == bottom {
        base - axis * distance
    } else if selected == top {
        base
    } else {
        return Ok(None);
    };
    let seam_direction = cylinder_seam_direction(topo, cylinder_face, &cylinder)?;
    place_cylinder(
        topo,
        new_base,
        axis,
        seam_direction,
        cylinder.radius(),
        new_height,
    )
    .map(Some)
}

/// Return a cap's axial coordinate from `base` when its topology proves that
/// it is the untrimmed circular boundary of `cylinder`.
fn simple_cylinder_cap_position(
    topo: &Topology,
    face: FaceId,
    cylinder: &CylindricalSurface,
    base: Point3,
    axis: Vec3,
    match_tolerance: f64,
) -> Result<Option<f64>, crate::OperationsError> {
    let data = topo.face(face)?;
    let Some(normal) = data.effective_plane_normal() else {
        return Ok(None);
    };
    if normal.dot(axis).abs() < 1.0 - Tolerance::new().angular {
        return Ok(None);
    }
    let wire = topo.wire(data.outer_wire())?;
    let [oriented] = wire.edges() else {
        return Ok(None);
    };
    let edge = topo.edge(oriented.edge())?;
    let remus_topology::edge::EdgeCurve::Circle(circle) = edge.curve() else {
        return Ok(None);
    };
    if edge.start() != edge.end()
        || (circle.radius() - cylinder.radius()).abs() > match_tolerance
        || circle.normal().dot(axis).abs() < 1.0 - Tolerance::new().angular
    {
        return Ok(None);
    }

    let center_offset = circle.center() - cylinder.origin();
    let radial_offset = center_offset - axis * center_offset.dot(axis);
    if radial_offset.length() > match_tolerance {
        return Ok(None);
    }
    Ok(Some((circle.center() - base).dot(axis)))
}

/// Change the radius of a cylindrical face of `solid`.
///
/// Works for both a bore (material outside the cylinder) and a boss (material
/// inside it); the concavity is read from the face's own orientation. The
/// cylinder's axial extent is taken from the face, so the caps at either end
/// are preserved and only the wall moves. Outward quarter walls with radial
/// planar sides and perpendicular planar caps are re-limited exactly; other
/// partial-wall configurations return a typed refusal.
///
/// # Errors
///
/// Returns an error if `new_radius` is not positive and finite, the face is
/// not part of `solid`, the face is not cylindrical, the new radius equals the
/// current one, or the result's shell is not closed. The live topology is
/// unchanged on every error.
pub fn resize_cylindrical_face(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    new_radius: f64,
) -> Result<SolidId, crate::OperationsError> {
    resize_cylindrical_face_with(topo, solid, face, new_radius, |topo| {
        crate::blend_cluster::resize_cylinder_through_group(topo, solid, face, new_radius)
    })
}

/// [`resize_cylindrical_face`] with its blend-group route supplied by the
/// caller (the unprepared route, or a prepared group edit's cached one).
pub(crate) fn resize_cylindrical_face_with(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    new_radius: f64,
    group: impl FnOnce(
        &mut Topology,
    ) -> Result<Option<crate::blend_cluster::GroupEdit>, crate::OperationsError>,
) -> Result<SolidId, crate::OperationsError> {
    // Cover the sleeve tool, the off-axis operand copy, and every late
    // postcondition as one edit, including callers using a prepared group.
    remus_topology::transaction::run_transacted(topo, |topo| {
        let tol = Tolerance::new();
        let cyl = validate_cylindrical_resize(topo, solid, face, new_radius)?;

        if let Some(result) =
            sphere_rim_resize::resize_sphere_rimmed_wall(topo, solid, face, &cyl, new_radius)?
        {
            return Ok(result.0.solid);
        }

        // A wall whose seam with a sphere carries an exact rolling-ball band
        // takes the band along. A freeform band needs the caller's permission to
        // be rebuilt approximately (`resize_cylindrical_face_reblended`), so this
        // exact-only entry leaves it to the refusals below.
        match crate::resize_blend::resize_cylindrical_face_reblended(
            topo,
            solid,
            face,
            new_radius,
            crate::resize_blend::ReblendPolicy::ExactOnly,
        ) {
            Ok(Some(result)) => return Ok(result.solid),
            Ok(None) | Err(crate::OperationsError::ExactOnlyUnattainable { .. }) => {}
            Err(error) => return Err(error),
        }

        if !cylindrical_face_is_full_turn(topo, face, &cyl)? {
            let refusal = match crate::performance::timed("resize_cylinder.partial_turn", || {
                resize_partial_cylindrical_face(topo, solid, face, &cyl, new_radius)
            }) {
                Ok(result) => return Ok(result),
                Err(refusal) => refusal,
            };
            // A wall the blends it supports keep the partial path from moving
            // (its seams, shoulder and the edges running into them are filleted)
            // is resized through that group: remove it to sharp, resize the
            // sharp wall exactly, re-fillet at the recorded radii.
            return match group(topo)? {
                Some(edit) => Ok(edit.solid),
                None => Err(refusal),
            };
        }

        if let Some(result) =
            crate::resize_blend::resize_cylindrical_strip(topo, solid, face, new_radius)?
        {
            return Ok(result.0.solid);
        }

        // A bore whose rims are blended onto its caps carries those blends to the
        // new radius; the sleeve below would leave them behind at the old one.
        if let Some(result) =
            crate::resize_blend::resize_cylindrical_face_with_blends(topo, solid, face, new_radius)?
        {
            return Ok(result);
        }

        let axis = unit(cyl.axis())?;
        if axis.dot(Vec3::new(0.0, 0.0, 1.0)) > 1.0 - tol.angular {
            return resize_cylindrical_face_aligned(topo, solid, face, new_radius, false)
                .map(|result| result.0.solid);
        }

        // The analytic boolean pipeline is most robust in its canonical +Z frame.
        // Rigidly normalize a copied operand, perform the exact edit there, then
        // return the result to world space. The face map keeps selection exact;
        // no geometric re-matching is involved.
        let (base, _) = axial_extent(topo, face, &cyl)?;
        let seam_direction = cylinder_seam_direction(topo, face, &cyl)?;
        let to_world = frame_matrix(base, axis, seam_direction)?;
        let to_local = inverse_rigid_frame(&to_world);
        let (local_solid, face_map) = copy_solid_with_face_map(topo, solid)?;
        let local_face_index = face_map.get(&face.index()).copied().ok_or_else(|| {
            crate::OperationsError::EditRefused {
                kind: crate::RefusalKind::Unproven,
                reason: format!("copied solid lost cylindrical face {}", face.index()),
            }
        })?;
        let local_face = topo.face_id_from_index(local_face_index).ok_or_else(|| {
            crate::OperationsError::EditRefused {
                kind: crate::RefusalKind::Unproven,
                reason: format!("copied cylindrical face {local_face_index} is unavailable"),
            }
        })?;
        transform_solid(topo, local_solid, &to_local)?;
        let result =
            resize_cylindrical_face_aligned(topo, local_solid, local_face, new_radius, false)?
                .0
                .solid;
        transform_solid(topo, result, &to_world)?;
        Ok(result)
    })
}

fn check_resize_radius(radius: f64, tol: Tolerance) -> Result<(), crate::OperationsError> {
    if !radius.is_finite() || radius <= 0.0 {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("cylinder radius must be positive, got {radius}"),
        });
    }
    if radius <= tol.linear {
        return Err(crate::OperationsError::EditRefused {
            kind: crate::RefusalKind::Unproven,
            reason: format!("cylinder radius must be positive, got {radius}"),
        });
    }
    Ok(())
}

pub(crate) fn validate_cylindrical_resize(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
    new_radius: f64,
) -> Result<CylindricalSurface, crate::OperationsError> {
    let tol = Tolerance::new();
    check_resize_radius(new_radius, tol)?;
    ensure_face_in_solid(topo, solid, face)?;
    let face_data = topo.face(face)?;
    let FaceSurface::Cylinder(cyl) = face_data.surface() else {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!(
                "resize requires a cylindrical face, face {} is {}",
                face.index(),
                face_data.surface().type_tag()
            ),
        });
    };
    let cyl = cyl.clone();
    if (new_radius - cyl.radius()).abs() <= tol.linear {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("cylinder radius is already {}", cyl.radius()),
        });
    }

    Ok(cyl)
}

pub(crate) fn resize_cylindrical_face_with_entity_evolution(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    new_radius: f64,
) -> Result<DirectEditEvolution, crate::OperationsError> {
    let cylinder = validate_cylindrical_resize(topo, solid, face, new_radius)?;
    if let Some(result) =
        sphere_rim_resize::resize_sphere_rimmed_wall(topo, solid, face, &cylinder, new_radius)?
    {
        return Ok(result);
    }
    let full_turn = cylindrical_face_is_full_turn(topo, face, &cylinder)?;
    if full_turn
        && let Some(result) =
            crate::resize_blend::resize_cylindrical_strip(topo, solid, face, new_radius)?
    {
        return Ok(result);
    }
    let reversed = topo.face(face)?.is_reversed();
    if !full_turn && reversed {
        return Err(remus_offset::OffsetError::UnsupportedMoveFace {
            face, surface_type: "cylinder",
            cause: remus_offset::UnsupportedMoveCause::PartialReversedWall,
            reason: "partial-cylinder resize currently requires an outward wall with radial planar sides".into(),
        }.into());
    }
    let source_faces = solid_faces(topo, solid)?;
    let mut replacement_carriers = true;
    for &source in &source_faces {
        replacement_carriers &= matches!(
            topo.face(source)?.surface(),
            FaceSurface::Plane { .. } | FaceSurface::Cylinder(_)
        );
    }
    if !full_turn || (reversed && replacement_carriers) {
        let (base, height) = axial_extent(topo, face, &cylinder)?;
        let before = oracle_volume(topo, solid)?;
        let result = replace_partial_wall(
            topo,
            solid,
            face,
            &cylinder,
            new_radius,
            &mut None,
            &|topo, solid, face, result| {
                // A full turn sweeps a whole annulus; a partial wall sweeps one
                // over its exact (angle, height) footprint, read from the
                // untouched source, and slides the sides that lie off its axis
                // along their planes.
                let expected = match before {
                    Some(before) => {
                        let sleeve = if full_turn {
                            PI * (new_radius * new_radius - cylinder.radius() * cylinder.radius())
                                * height
                        } else {
                            partial_wall_volume_change(topo, solid, face, &cylinder, new_radius)?
                        };
                        Some(if reversed {
                            before - sleeve
                        } else {
                            before + sleeve
                        })
                    }
                    None => None,
                };
                ensure_closed_shell(topo, result.solid, "journaled cylindrical resize")?;
                ensure_volume(topo, result.solid, expected, "journaled cylindrical resize")?;
                ensure_resized_cylinder(
                    topo,
                    result.solid,
                    base,
                    cylinder.axis(),
                    height,
                    cylinder.radius(),
                    new_radius,
                )
            },
        )?;
        let (result, carried) = result;
        let pairs: Vec<_> = boundary_entity_pairs(&result)
            .into_iter()
            .chain(split_edge_pairs(&carried))
            .collect();
        return Ok((
            MoveFacesResult {
                solid: result.solid,
                evolution: exact_face_evolution(
                    topo,
                    &source_faces,
                    result.solid,
                    result.face_map,
                )?,
            },
            pairs.into(),
        ));
    }
    let axis = unit(cylinder.axis())?;
    if axis.dot(Vec3::new(0.0, 0.0, 1.0)) > 1.0 - Tolerance::new().angular {
        return resize_cylindrical_face_aligned(topo, solid, face, new_radius, true);
    }
    let (base, _) = axial_extent(topo, face, &cylinder)?;
    let seam = cylinder_seam_direction(topo, face, &cylinder)?;
    let to_world = frame_matrix(base, axis, seam)?;
    let snapshot = topo.clone();
    let copied = crate::copy::copy_solid_between_with_entity_map(&snapshot, topo, solid)?;
    let local_face =
        *copied
            .face_map
            .get(&face.index())
            .ok_or_else(|| crate::OperationsError::EditRefused {
                kind: crate::RefusalKind::Unproven,
                reason: "cylindrical resize copy lost its selected face".into(),
            })?;
    transform_solid(topo, copied.solid, &inverse_rigid_frame(&to_world))?;
    let (mut result, pairs) =
        resize_cylindrical_face_aligned(topo, copied.solid, local_face, new_radius, true)?;
    transform_solid(topo, result.solid, &to_world)?;
    let face_sources: HashMap<_, _> = copied
        .face_map
        .into_iter()
        .map(|(source, local)| (local.index(), source))
        .collect();
    result.evolution = remap_radius_history_sources(result.evolution, &face_sources)?;
    let boundary_sources: HashMap<_, _> =
        copied
            .edge_map
            .into_iter()
            .map(|(source, local)| (EntityKey::edge(local.index()), EntityKey::edge(source)))
            .chain(copied.vertex_map.into_iter().map(|(source, local)| {
                (EntityKey::vertex(local.index()), EntityKey::vertex(source))
            }))
            .collect();
    let claims = remap_boundary_claim_sources(pairs, &boundary_sources, &face_sources)?;
    Ok((result, claims))
}

/// `claims` made on a private copy of the source, restated over the source
/// itself: every source key (a pair source, a deleted subject, an identity
/// input, a generating source) taken through `boundary_sources` (edges and
/// vertices) or `face_sources` (faces); result keys are kept. A source key
/// outside the copy is refused, except an unresolved event's candidate,
/// which is dropped as the face history drops it.
pub(crate) fn remap_boundary_claim_sources(
    mut claims: BoundaryClaims,
    boundary_sources: &HashMap<EntityKey, EntityKey>,
    face_sources: &HashMap<usize, usize>,
) -> Result<BoundaryClaims, crate::OperationsError> {
    use remus_topology::journal::EventDraft;
    let source = |key: EntityKey| copied_source(key, boundary_sources, face_sources);
    let mut outside = FirstRefusal::default();
    let mut restate = |key: &mut EntityKey| match source(*key) {
        Some(found) => *key = found,
        None => outside.note(true, "names a key outside its copied source", *key),
    };
    for (local, _) in &mut claims.pairs {
        restate(local);
    }
    for (subject, event) in &mut claims.events {
        match event {
            EventDraft::Deleted => restate(subject),
            EventDraft::Unresolved { candidates } => {
                let mut kept = 0;
                for index in 0..candidates.len() {
                    if let Some(found) = source(candidates[index]) {
                        candidates[kept] = found;
                        kept += 1;
                    }
                }
                candidates.truncate(kept);
            }
            EventDraft::Preserved { from } | EventDraft::Modified { from } => restate(from),
            EventDraft::Merged { from: keys } | EventDraft::Generated { sources: keys } => {
                keys.iter_mut().for_each(&mut restate);
            }
        }
    }
    outside.into_result()?;
    Ok(claims)
}

/// The source key a key of the private copy stands for, if any.
#[inline(never)]
fn copied_source(
    local: EntityKey,
    boundary_sources: &HashMap<EntityKey, EntityKey>,
    face_sources: &HashMap<usize, usize>,
) -> Option<EntityKey> {
    use remus_topology::journal::EntityKind;
    match local.kind {
        EntityKind::Face => face_sources
            .get(&local.index)
            .map(|&source| EntityKey::face(source)),
        EntityKind::Edge | EntityKind::Vertex => boundary_sources.get(&local).copied(),
    }
}

fn remap_radius_history_sources(
    history: EvolutionMap,
    sources: &HashMap<usize, usize>,
) -> Result<EvolutionMap, crate::OperationsError> {
    let original = |source| {
        sources
            .get(&source)
            .copied()
            .ok_or_else(|| crate::OperationsError::EditRefused {
                kind: crate::RefusalKind::Unproven,
                reason: "cylindrical resize history names a face outside its copied source".into(),
            })
    };
    let mut mapped = EvolutionMap::exact();
    mapped.origin = history.origin;
    for (source, outputs) in history.modified {
        for output in outputs {
            mapped.add_modified(original(source)?, output);
        }
    }
    for (source, outputs) in history.generated {
        for output in outputs {
            mapped.add_generated(original(source)?, output);
        }
    }
    for source in history.deleted {
        mapped.add_deleted(original(source)?);
    }
    for (output, candidates) in history.unresolved {
        mapped.add_unresolved(
            output,
            candidates
                .into_iter()
                .filter_map(|source| sources.get(&source).copied())
                .collect(),
        );
    }
    Ok(mapped)
}

pub(crate) fn cylindrical_face_is_full_turn(
    topo: &Topology,
    face: FaceId,
    cylinder: &remus_math::surfaces::CylindricalSurface,
) -> Result<bool, crate::OperationsError> {
    use remus_topology::edge::EdgeCurve;
    let tolerance = Tolerance::new();
    let face = topo.face(face)?;
    let mut rims: Vec<(f64, f64, f64)> = Vec::new();
    for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oriented in topo.wire(wire_id)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            match edge.curve() {
                EdgeCurve::Line => {
                    let direction =
                        topo.vertex(edge.end())?.point() - topo.vertex(edge.start())?.point();
                    if direction.cross(cylinder.axis()).length() > tolerance.linear {
                        return Ok(false);
                    }
                }
                EdgeCurve::Circle(circle) => {
                    let delta = circle.center() - cylinder.origin();
                    let level = delta.dot(cylinder.axis());
                    if circle.normal().cross(cylinder.axis()).length() > tolerance.angular
                        || (delta - cylinder.axis() * level).length() > tolerance.linear
                        || (circle.radius() - cylinder.radius()).abs() > tolerance.linear
                    {
                        return Ok(false);
                    }
                    let span = if let Some((lo, hi)) = edge.trim() {
                        hi - lo
                    } else if edge.start() == edge.end() {
                        std::f64::consts::TAU
                    } else {
                        return Ok(false);
                    };
                    let winding = span
                        * circle
                            .u_axis()
                            .cross(circle.v_axis())
                            .dot(cylinder.axis())
                            .signum()
                        * if oriented.is_forward() { 1.0 } else { -1.0 };
                    if let Some(rim) = rims
                        .iter_mut()
                        .find(|rim| (rim.0 - level).abs() <= tolerance.linear)
                    {
                        rim.1 += winding;
                        rim.2 += span.abs();
                    } else {
                        rims.push((level, winding, span.abs()));
                    }
                }
                _ => return Ok(false),
            }
        }
    }
    Ok(rims.len() == 2
        && rims.iter().all(|rim| {
            (rim.1.abs() - std::f64::consts::TAU).abs() <= tolerance.angular
                && (rim.2 - std::f64::consts::TAU).abs() <= tolerance.angular
        }))
}

/// Exact volume change of resizing the outward partial wall `face` of
/// `solid` to `new_radius`, read from the untouched source.
///
/// By the divergence theorem with `F = ½ρ` (`ρ` the offset from the axis,
/// `div F = 1`): a face normal to the axis carries no flux, the wall carries
/// `½R²` times its exact `(angle, height)` footprint, and a plane parallel to
/// the axis at distance `d` along its outward normal carries `½d` times its
/// area. A side on a plane through the axis keeps its angle, so only the wall
/// term changes: `½(R'² − R²)·footprint`. A side on a plane off the axis
/// slides along it, from `s₀ = √(R² − d²)` to `s₁ = √(R'² − d²)` beside the
/// plane's foot on the axis: that plane gains the strip `h·(s₀ − s₁)` and the
/// rims ending on the side turn through the angle between the two contacts,
/// which changes the footprint by `∮ w dθ` over the rims.
fn partial_wall_volume_change(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
    cylinder: &CylindricalSurface,
    new_radius: f64,
) -> Result<f64, crate::OperationsError> {
    use remus_topology::edge::EdgeCurve;
    let tolerance = Tolerance::new();
    let radius = cylinder.radius();
    let axis = unit(cylinder.axis())?;
    let origin = cylinder.origin();
    let radial = |point: Point3| {
        let offset = point - origin;
        offset - axis * offset.dot(axis)
    };
    let adjacency = topo.build_adjacency(solid)?;
    let face_data = topo.face(face)?;
    let wires: Vec<_> = std::iter::once(face_data.outer_wire())
        .chain(face_data.inner_wires().iter().copied())
        .collect();

    // The angle each wall vertex on a side off the axis turns through, and
    // the strips those sides' planes gain.
    let mut turns: BTreeMap<usize, f64> = BTreeMap::new();
    let mut strips = 0.0;
    for &wire_id in &wires {
        for oriented in topo.wire(wire_id)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            if !matches!(edge.curve(), EdgeCurve::Line) {
                continue;
            }
            // The wall's own seam borders the wall on both sides.
            let Some(&side) = adjacency
                .faces_for_edge(oriented.edge())
                .iter()
                .find(|&&neighbor| neighbor != face)
            else {
                continue;
            };
            let Some(normal) = topo.face(side)?.effective_plane_normal() else {
                return Err(crate::OperationsError::EditRefused {
                    kind: crate::RefusalKind::Unsupported,
                    reason: "partial-cylinder side supports must be planar".into(),
                });
            };
            let start = topo.vertex(edge.start())?.point();
            let end = topo.vertex(edge.end())?.point();
            let normal = unit(normal)?;
            let distance = normal.dot(start - origin);
            if distance.abs() <= tolerance.linear {
                continue;
            }
            if normal.dot(axis).abs() > tolerance.angular
                || distance.abs() >= radius.min(new_radius)
            {
                return Err(crate::OperationsError::EditRefused {
                    kind: crate::RefusalKind::Unproven,
                    reason: "partial-cylinder side plane must be parallel to the axis and cut the wall at both radii".into(),
                });
            }
            let before = radial(start);
            let along = before - normal * distance;
            let slide = along.length();
            if slide <= tolerance.linear {
                return Err(crate::OperationsError::EditRefused {
                    kind: crate::RefusalKind::Unproven,
                    reason: "partial-cylinder side plane is tangent to the wall".into(),
                });
            }
            let slid = new_radius
                .mul_add(new_radius, -(distance * distance))
                .sqrt();
            let after = normal * distance + along * (slid / slide);
            let turn = axis.dot(before.cross(after)).atan2(before.dot(after));
            turns.insert(edge.start().index(), turn);
            turns.insert(edge.end().index(), turn);
            strips += 0.5 * distance * (end - start).length() * (slide - slid);
        }
    }

    // The footprint by Green's theorem: the boundary only changes angle along
    // its circles, so the area is `|Σ level · signed sweep|` over them (seam
    // lines contribute nothing, so a seamed or seamless full band reads the
    // same). Its change is the same sum over the turns of the sliding rim ends.
    let mut footprint = 0.0;
    let mut turned = 0.0;
    for &wire_id in &wires {
        for oriented in topo.wire(wire_id)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            match edge.curve() {
                EdgeCurve::Line => {
                    let direction =
                        topo.vertex(edge.end())?.point() - topo.vertex(edge.start())?.point();
                    if direction.cross(axis).length() > tolerance.linear {
                        return Err(crate::OperationsError::EditRefused {
                            kind: crate::RefusalKind::Unsupported,
                            reason: "partial-cylinder footprint requires axial side lines".into(),
                        });
                    }
                }
                EdgeCurve::Circle(circle) => {
                    let span = if let Some((lo, hi)) = edge.trim() {
                        hi - lo
                    } else if edge.start() == edge.end() {
                        std::f64::consts::TAU
                    } else {
                        return Err(crate::OperationsError::EditRefused {
                            kind: crate::RefusalKind::Unproven,
                            reason: "partial-cylinder footprint requires trimmed rims".into(),
                        });
                    };
                    let forward = if oriented.is_forward() { 1.0 } else { -1.0 };
                    let sense = circle.u_axis().cross(circle.v_axis()).dot(axis).signum() * forward;
                    let level = (circle.center() - origin).dot(axis);
                    footprint += level * span * sense;
                    // A trim runs from the start vertex to the end vertex, and
                    // the circle's parameter turns with the angle about its own
                    // normal, so the span's sign and the sense's cancel.
                    let turn = |vertex: remus_topology::vertex::VertexId| {
                        turns.get(&vertex.index()).copied().unwrap_or(0.0)
                    };
                    turned += level * forward * (turn(edge.end()) - turn(edge.start()));
                }
                EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => {
                    return Err(crate::OperationsError::EditRefused {
                        kind: crate::RefusalKind::Unsupported,
                        reason: "partial-cylinder footprint requires line and circle edges".into(),
                    });
                }
            }
        }
    }
    let resized = footprint + turned;
    if !footprint.is_finite()
        || !resized.is_finite()
        || footprint.abs() <= tolerance.linear
        || resized.abs() <= tolerance.linear
        || footprint.signum() != resized.signum()
    {
        return Err(crate::OperationsError::EditRefused {
            kind: crate::RefusalKind::Unproven,
            reason: "partial-cylinder wall has no footprint".into(),
        });
    }
    Ok(0.5
        * new_radius.mul_add(
            new_radius * resized.abs(),
            -(radius * radius * footprint.abs()),
        )
        + strips)
}

fn resize_partial_cylindrical_face(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    cylinder: &remus_math::surfaces::CylindricalSurface,
    new_radius: f64,
) -> Result<SolidId, crate::OperationsError> {
    if topo.face(face)?.is_reversed() {
        return Err(remus_offset::OffsetError::UnsupportedMoveFace {
            face,
            surface_type: "cylinder",
            cause: remus_offset::UnsupportedMoveCause::PartialReversedWall,
            reason: "partial-cylinder resize currently requires an outward wall with radial planar sides".into(),
        }.into());
    }
    let (base, height) = axial_extent(topo, face, cylinder)?;
    let before = oracle_volume(topo, solid)?;
    // The witness the rebuild rung builds, if it gets that far, kept for the
    // boolean rung (`resize_partial_wall_by_boolean`).
    let mut witness = None;
    remus_topology::transaction::run_transacted(topo, |topo| -> Result<_, crate::OperationsError> {
        // The replacement layer certifies the wall's planar supports and
        // clearance before rebuilding their shared edges and cap boundaries.
        let result = replace_partial_wall(
            topo,
            solid,
            face,
            cylinder,
            new_radius,
            &mut witness,
            &|topo, solid, face, result| {
                let result = result.solid;
                // The wall sweeps an annular prism over its exact (angle, height)
                // footprint; sides off the axis also slide along their planes.
                let expected = match before {
                    Some(before) => Some(
                        before
                            + partial_wall_volume_change(topo, solid, face, cylinder, new_radius)?,
                    ),
                    None => None,
                };
                ensure_closed_shell(topo, result, "partial cylindrical resize")?;
                ensure_volume(topo, result, expected, "partial cylindrical resize")?;
                ensure_resized_cylinder(
                    topo,
                    result,
                    base,
                    cylinder.axis(),
                    height,
                    cylinder.radius(),
                    new_radius,
                )
            },
        )?;
        Ok(result.0.solid)
    })
    .or_else(|refusal| {
        resize_partial_wall_by_boolean(topo, solid, face, cylinder, new_radius, refusal, witness)
    })
}

/// The second rung of the verify-after ladder for a plain partial-wall
/// resize the rebuild refused `unproven`: the boolean construction of the
/// resized wall, kept only when it matches the edit's reading point by
/// point ([`wall_boolean`]). It reaches results whose topology differs from
/// the source's, which the topology-preserving rebuild cannot express.
/// Otherwise `refusal` is returned unchanged.
///
/// The rung reads the source and builds on private arenas; only an accepted
/// result is copied into the live arena, so a declined rung leaves its handle
/// slots where the refusal left them. `witness` is the witness the rebuild
/// rung built for this edit, when it built one; the rung takes it, or its
/// failure, instead of building the same witness again.
fn resize_partial_wall_by_boolean(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    cylinder: &remus_math::surfaces::CylindricalSurface,
    new_radius: f64,
    refusal: crate::OperationsError,
    witness: Option<wall_witness::BuiltWitness>,
) -> Result<SolidId, crate::OperationsError> {
    let mut ladder = crate::verify_after::Ladder::after(refusal)?;
    let seed = new_radius.to_bits().rotate_left(7) ^ (face.index() as u64);
    let _span = crate::performance::span("resize_cylinder.partial_wall.boolean_rung");
    let accepted = ladder.rung(topo, "partial-wall boolean", |topo| {
        let built =
            wall_boolean::boolean_rung(topo, solid, face, cylinder, new_radius, seed, witness)?;
        #[cfg(test)]
        verify_after_tests::late_decline()?;
        Ok(built)
    });
    let Some((trial_topo, trial)) = accepted else {
        return Err(ladder.refuse());
    };
    crate::copy::copy_solid_between(&trial_topo, topo, trial)
}

/// The check [`replace_partial_wall`] runs on a rebuilt wall.
type WallCheck<'a> = dyn Fn(
        &mut Topology,
        SolidId,
        FaceId,
        &remus_offset::MoveFacesEntityResult,
    ) -> Result<(), crate::OperationsError>
    + 'a;

/// Coaxially resize the wall `face` of `solid` to `new_radius` by its
/// topology-preserving rebuild, and check `post` on the result. `post` is
/// handed the source solid and wall it reads, which are the caller's own on
/// the certified path and their private copies on the fallback's. It is a
/// trait object so the rebuild has one body for both callers: a copy per
/// caller cost the wasm kernel about 17 KB.
///
/// The rebuild's sweep-clearance certificate is the fast path. When a
/// partial wall's certificate refuses `unproven`, the verify-after ladder
/// ([`crate::verify_after`]) runs one rung on private arenas: the rebuild
/// without that certificate on a copy of the source, kept only when the
/// boolean witness of the same resize ([`wall_witness`]) agrees with it
/// exactly and `post` passes on it. Otherwise the certificate's refusal is
/// returned unchanged, and the live arena is as that refusal left it, its
/// handle slots included. Drag-preview frames skip the rung.
///
/// An accepted trial is then copied into the live arena exactly, with its
/// face, edge and vertex maps carried to the source's indices. Nothing on
/// that path declines: an error there is an internal error, not a refusal.
///
/// The witness the rung builds, or its failure, is left in `witness_slot` for
/// a later rung of the same edit to take.
///
/// Source rim arcs a rebuild joined ([`arc_merge`]) or a seam re-cut split
/// have no one-to-one image in the result's edge map; they come back beside
/// it, each with the result edge it went into, for the edit's history.
fn replace_partial_wall(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    cylinder: &CylindricalSurface,
    new_radius: f64,
    witness_slot: &mut Option<wall_witness::BuiltWitness>,
    post: &WallCheck<'_>,
) -> Result<(remus_offset::MoveFacesEntityResult, SplitEdges), crate::OperationsError> {
    let replacement = FaceSurface::Cylinder(CylindricalSurface::with_ref_dir(
        cylinder.origin(),
        cylinder.axis(),
        new_radius,
        cylinder.x_axis(),
    )?);
    #[cfg(test)]
    let forced_uncertified = verify_after_tests::uncertified();
    #[cfg(not(test))]
    let forced_uncertified = false;
    let refusal = if forced_uncertified {
        crate::OperationsError::EditRefused {
            kind: crate::RefusalKind::Unproven,
            reason: "forced uncertified (test)".into(),
        }
    } else {
        match crate::replace_surface::replace_surface_with_entity_map(
            topo,
            solid,
            face,
            replacement.clone(),
        ) {
            Ok(result) => {
                post(topo, solid, face, &result)?;
                return Ok((result, Vec::new()));
            }
            Err(refusal) => {
                // Rim arcs split where a sliding wall corner passes: join
                // them on a copy and rebuild there, under the same checks.
                let merged = arc_merge::lost_trim_edge_of(&refusal).and_then(|edge| {
                    arc_merge::rebuild_with_merged_arcs(
                        topo,
                        solid,
                        &[face],
                        edge,
                        |topo, copy, faces| {
                            let result = crate::replace_surface::replace_surface_with_entity_map(
                                topo,
                                copy,
                                faces[0],
                                replacement.clone(),
                            )?;
                            post(topo, copy, faces[0], &result)?;
                            Ok(result)
                        },
                    )
                });
                if let Some(merged) = merged {
                    return Ok(merged);
                }
                refusal
            }
        }
    };
    // A side plane the wall leaves may be a blend that a re-solved part
    // keeps; that is not a proof of no result, so the ladder may try.
    let refusal = blend_support::unproven_when_blend_support(topo, solid, refusal);
    // So may a block corner one of whose planes is a blend.
    let refusal = blend_support::unproven_when_corner_blend(topo, solid, face, refusal);
    let mut ladder = crate::verify_after::Ladder::after(refusal)?;
    let seed = new_radius.to_bits() ^ (face.index() as u64);
    let _span = crate::performance::span("resize_cylinder.partial_wall.rebuild_rung");
    let accepted = ladder.rung(topo, "partial-wall rebuild", |topo| {
        // Everything that can decline runs on private arenas, so a declined
        // rung leaves the live arena's handle slots where the certificate's
        // refusal left them: the trial rebuild on a copy of the source, its
        // postconditions, and the witness.
        let mut trial_topo = Topology::new();
        let copied = crate::copy::copy_solid_between_with_entity_map(topo, &mut trial_topo, solid)?;
        let trial_face = *copied.face_map.get(&face.index()).ok_or_else(|| {
            crate::verify_after::Disagreement("the copied source lost its wall".into())
        })?;
        let trial = crate::replace_surface::replace_surface_deferring_clearance(
            &mut trial_topo,
            copied.solid,
            trial_face,
            replacement.clone(),
        )?;
        if trial.unverified.is_none() && !forced_uncertified {
            // The certificate passed, so the refusal came after it.
            return Err(crate::verify_after::Disagreement(
                "the refusal is not the clearance certificate's".into(),
            ));
        }
        #[cfg(test)]
        let skip_witness = verify_after_tests::skip_witness();
        #[cfg(not(test))]
        let skip_witness = false;
        if !skip_witness {
            let built = {
                let _span = crate::performance::span("resize_cylinder.partial_wall.witness");
                wall_witness::partial_wall_witness(topo, solid, face, cylinder, new_radius)
            };
            let (witness_topo, witness) = match witness_slot.insert(built) {
                Ok((witness_topo, witness)) => (&*witness_topo, *witness),
                Err(crate::verify_after::Disagreement(reason)) => {
                    return Err(crate::verify_after::Disagreement(reason.clone()));
                }
            };
            crate::verify_after::bodies_agree(
                &trial_topo,
                trial.result.solid,
                witness_topo,
                witness,
                seed,
            )?;
        }
        post(&mut trial_topo, copied.solid, trial_face, &trial.result)?;
        let result = rekey_to_source(&copied, trial.result)?;
        #[cfg(test)]
        verify_after_tests::late_decline()?;
        Ok((trial_topo, result))
    });
    let Some((trial_topo, trial)) = accepted else {
        return Err(ladder.refuse());
    };
    Ok((install_trial(topo, &trial_topo, trial)?, Vec::new()))
}

/// The trial rebuild's maps, keyed by the copied source's entities, keyed
/// by the caller's source entities instead.
fn rekey_to_source(
    copied: &crate::copy::CopiedSolidEntities,
    trial: remus_offset::MoveFacesEntityResult,
) -> Result<remus_offset::MoveFacesEntityResult, crate::verify_after::Disagreement> {
    fn rekey<T>(
        sources: &HashMap<usize, remus_topology::arena::Id<T>>,
        images: HashMap<usize, remus_topology::arena::Id<T>>,
        what: &str,
    ) -> Result<HashMap<usize, remus_topology::arena::Id<T>>, crate::verify_after::Disagreement>
    {
        let source_of: HashMap<usize, usize> = sources
            .iter()
            .map(|(&source, copy)| (copy.index(), source))
            .collect();
        images
            .into_iter()
            .map(|(copy, image)| {
                source_of
                    .get(&copy)
                    .map(|&source| (source, image))
                    .ok_or_else(|| {
                        crate::verify_after::Disagreement(format!(
                            "the trial rebuild maps a {what} outside its copied source"
                        ))
                    })
            })
            .collect()
    }
    Ok(remus_offset::MoveFacesEntityResult {
        solid: trial.solid,
        face_map: rekey(&copied.face_map, trial.face_map, "face")?,
        edge_map: rekey(&copied.edge_map, trial.edge_map, "edge")?,
        vertex_map: rekey(&copied.vertex_map, trial.vertex_map, "vertex")?,
    })
}

/// Copy a verified trial result into the live arena exactly, its maps
/// carried to the copied entities.
///
/// # Errors
///
/// Only an internal error: the copy of a valid solid, and the maps of its
/// own entities, do not fail.
fn install_trial(
    topo: &mut Topology,
    trial_topo: &Topology,
    trial: remus_offset::MoveFacesEntityResult,
) -> Result<remus_offset::MoveFacesEntityResult, crate::OperationsError> {
    fn carry<T>(
        images: HashMap<usize, remus_topology::arena::Id<T>>,
        live: &HashMap<usize, remus_topology::arena::Id<T>>,
    ) -> Result<HashMap<usize, remus_topology::arena::Id<T>>, crate::OperationsError> {
        images
            .into_iter()
            .map(|(source, image)| {
                live.get(&image.index())
                    .map(|&copy| (source, copy))
                    .ok_or_else(|| crate::OperationsError::EditRefused {
                        kind: crate::RefusalKind::Unproven,
                        reason: "internal: the installed trial lost an entity of its result".into(),
                    })
            })
            .collect()
    }
    let live = crate::copy::copy_solid_between_with_entity_map(trial_topo, topo, trial.solid)?;
    Ok(remus_offset::MoveFacesEntityResult {
        solid: live.solid,
        face_map: carry(trial.face_map, &live.face_map)?,
        edge_map: carry(trial.edge_map, &live.edge_map)?,
        vertex_map: carry(trial.vertex_map, &live.vertex_map)?,
    })
}

/// [`resize_cylindrical_face`] after any required rigid normalization has put
/// the selected cylinder on the canonical +Z axis.
fn resize_cylindrical_face_aligned(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    new_radius: f64,
    track_history: bool,
) -> Result<DirectEditEvolution, crate::OperationsError> {
    let tol = Tolerance::new();

    check_resize_radius(new_radius, tol)?;

    ensure_face_in_solid(topo, solid, face)?;

    let face_data = topo.face(face)?;
    let FaceSurface::Cylinder(cyl) = face_data.surface() else {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!(
                "resize requires a cylindrical face, face {} is {}",
                face.index(),
                face_data.surface().type_tag()
            ),
        });
    };
    let cyl = cyl.clone();
    let old_radius = cyl.radius();
    let reversed = face_data.is_reversed();

    if (new_radius - old_radius).abs() <= tol.linear {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("cylinder radius is already {old_radius}"),
        });
    }

    // A cylindrical surface's natural normal points away from the axis. When
    // the face is reversed the solid's outward normal points AT the axis, so
    // the material is outside the cylinder — a bore.
    let concavity = if reversed {
        Concavity::Hole
    } else {
        Concavity::Boss
    };

    let (base, height) = axial_extent(topo, face, &cyl)?;
    if height <= tol.linear {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("cylindrical face {} has no axial extent", face.index()),
        });
    }

    let axis = unit(cyl.axis())?;
    let seam_direction = cylinder_seam_direction(topo, face, &cyl)?;
    let grows = new_radius > old_radius;
    let before = oracle_volume(topo, solid)?;
    // Sweeping the wall outward adds material on a boss and removes it from a
    // bore; inward does the reverse. The magnitude is the annular sleeve
    // between the two radii over the face's own extent.
    let sleeve = PI * (new_radius * new_radius - old_radius * old_radius) * height;
    let expected = before.map(|before| {
        if concavity == Concavity::Boss {
            before + sleeve
        } else {
            before - sleeve
        }
    });

    // Growing the wall sweeps it into open space, shrinking it sweeps back
    // through material already there. Either way the material that moves is the
    // annular sleeve between the two radii over the face's own extent. Only
    // whether it is added or removed changes. A growing bore may cut a plain
    // cylinder (inside the bore there is nothing to remove), but a growing
    // boss adds a tube: a solid cylinder would also fill any bore inside it.
    let (op, tool) = match (concavity, grows) {
        (Concavity::Boss, true) => (
            BooleanOp::Fuse,
            make_tube(
                topo,
                base,
                axis,
                seam_direction,
                old_radius,
                new_radius,
                height,
            )?,
        ),
        (Concavity::Hole, true) => (
            BooleanOp::Cut,
            place_cylinder(topo, base, axis, seam_direction, new_radius, height)?,
        ),
        (Concavity::Hole, false) => (
            BooleanOp::Fuse,
            make_tube(
                topo,
                base,
                axis,
                seam_direction,
                new_radius,
                old_radius,
                height,
            )?,
        ),
        (Concavity::Boss, false) => (
            BooleanOp::Cut,
            make_tube(
                topo,
                base,
                axis,
                seam_direction,
                new_radius,
                old_radius,
                height,
            )?,
        ),
    };

    let source_faces = if track_history {
        solid_faces(topo, solid)?
    } else {
        Vec::new()
    };
    let tool_sources = if track_history {
        radius_tool_face_sources(topo, solid, face, tool, new_radius)?
    } else {
        HashMap::new()
    };
    let (result, boolean_history) = if track_history {
        crate::boolean::boolean_with_evolution(topo, op, solid, tool)?
    } else {
        (boolean(topo, op, solid, tool)?, EvolutionMap::exact())
    };
    let unification = crate::heal::unify_faces_with_history(topo, result)?;
    drop_stranded_inner_wires(topo, result)?;
    ensure_closed_shell(topo, result, "cylindrical resize")?;
    repair_resized_cylinder_rim_orientation(topo, result, base, axis, height, new_radius)?;
    ensure_volume(topo, result, expected, "cylindrical resize")?;
    ensure_resized_cylinder(topo, result, base, axis, height, old_radius, new_radius)?;
    let evolution = if track_history {
        radius_face_history(
            topo,
            &source_faces,
            &tool_sources,
            result,
            &boolean_history,
            &unification.modified,
        )?
    } else {
        EvolutionMap::exact()
    };
    let boundary_pairs = if track_history {
        radius_boundary_pairs(topo, solid, result, &evolution)?
    } else {
        Vec::new()
    };
    Ok((
        MoveFacesResult {
            solid: result,
            evolution,
        },
        boundary_pairs.into(),
    ))
}

// A complete boundary correspondence proves that unmatched internal cap
// boundaries were introduced by subdivision, rather than replacing old edges.
// Entities `claims` already states (identity pairs and explicit construction
// events) are never claimed again; an explicitly deleted edge counts as gone
// when deciding whether a vertex retires with its edges.
pub(crate) fn radius_subdivision_outputs(
    topo: &Topology,
    source: SolidId,
    result: SolidId,
    history: &EvolutionMap,
    claims: &BoundaryClaims,
) -> Result<Vec<(EntityKey, remus_topology::journal::EventDraft)>, crate::OperationsError> {
    use remus_topology::explorer::{edge_to_face_map, solid_edges, solid_vertices};
    use remus_topology::journal::EventDraft;
    let mapped_sources = claims.claimed(false);
    let Some(supports) = radius_support_groups(topo, source, history)? else {
        return Ok(Vec::new());
    };
    // Inference needs a stated correspondence to complete: identity pairs or
    // explicit identity events (a route may state every continuation as
    // events). Claims stating no identity at all prove nothing.
    if !claims.states_identities() {
        return Ok(Vec::new());
    }
    let mapped_targets = claims.claimed(true);
    // A rebuilt cap may reuse a source key as a result subject without
    // proving continuity (for example, an Unresolved diagonal). Never
    // retire that key or count its edge as gone for vertex retirement.
    let claimed = |key| has_key(&mapped_sources, key) || has_key(&mapped_targets, key);
    let source_adjacency = edge_to_face_map(topo, source)?;
    let mut retired = Vec::new();
    let mut retired_edges: HashSet<_> = claims
        .events
        .iter()
        .filter(|(subject, event)| {
            subject.kind == remus_topology::journal::EntityKind::Edge
                && matches!(event, EventDraft::Deleted)
        })
        .map(|(subject, _)| subject.index)
        .collect();
    let mut source_vertex_edges = BTreeMap::<usize, Vec<usize>>::new();
    for edge in solid_edges(topo, source)? {
        let data = topo.edge(edge)?;
        for vertex in [data.start(), data.end()] {
            source_vertex_edges
                .entry(vertex.index())
                .or_default()
                .push(edge.index());
        }
        if claimed(EntityKey::edge(edge.index())) {
            continue;
        }
        let faces: HashSet<_> = source_adjacency[&edge.index()]
            .iter()
            .map(|face| face.index())
            .collect();
        let groups: HashSet<_> = faces.iter().map(|face| supports[face]).collect();
        if faces.len() != 2
            || groups.len() != 1
            || !faces.iter().any(|face| history.deleted.contains(face))
        {
            return Ok(Vec::new());
        }
        retired_edges.insert(edge.index());
        retired.push((EntityKey::edge(edge.index()), EventDraft::Deleted));
    }
    for vertex in solid_vertices(topo, source)? {
        if claimed(EntityKey::vertex(vertex.index())) {
            continue;
        }
        if !source_vertex_edges
            .get(&vertex.index())
            .is_some_and(|edges| edges.iter().all(|edge| retired_edges.contains(edge)))
        {
            return Ok(Vec::new());
        }
        retired.push((EntityKey::vertex(vertex.index()), EventDraft::Deleted));
    }
    let mut parents = HashMap::new();
    for (&source, images) in &history.modified {
        for &image in images {
            if parents.insert(image, source).is_some() {
                return Ok(Vec::new());
            }
        }
    }
    let adjacency = edge_to_face_map(topo, result)?;
    let mut generated_edges = BTreeMap::new();
    let mut vertex_edges = BTreeMap::<usize, Vec<usize>>::new();
    for edge in solid_edges(topo, result)? {
        let data = topo.edge(edge)?;
        for vertex in [data.start(), data.end()] {
            vertex_edges
                .entry(vertex.index())
                .or_default()
                .push(edge.index());
        }
        if has_key(&mapped_targets, EntityKey::edge(edge.index())) {
            continue;
        }
        let faces: HashSet<_> = adjacency[&edge.index()]
            .iter()
            .map(|id| id.index())
            .collect();
        if faces.len() != 2 {
            continue;
        }
        let Some(sources) = faces
            .iter()
            .map(|face| parents.get(face).copied())
            .collect::<Option<HashSet<_>>>()
        else {
            continue;
        };
        if sources.len() == 1 {
            generated_edges.insert(edge.index(), sources.into_iter().collect::<Vec<_>>());
        }
    }
    let mut outputs: Vec<_> = generated_edges
        .iter()
        .map(|(&edge, sources)| {
            (
                EntityKey::edge(edge),
                EventDraft::Generated {
                    sources: sources.iter().copied().map(EntityKey::face).collect(),
                },
            )
        })
        .collect();
    for (vertex, edges) in vertex_edges {
        if has_key(&mapped_targets, EntityKey::vertex(vertex)) {
            continue;
        }
        if edges.iter().all(|edge| generated_edges.contains_key(edge)) {
            let mut sources: Vec<_> = edges
                .iter()
                .flat_map(|edge| generated_edges[edge].iter().copied())
                .collect();
            sources.compact_sort_unstable();
            sources.dedup();
            outputs.push((
                EntityKey::vertex(vertex),
                EventDraft::Generated {
                    sources: sources.into_iter().map(EntityKey::face).collect(),
                },
            ));
        }
    }
    outputs.extend(retired);
    Ok(outputs)
}

// Deleted cap subdivisions may be absorbed into their one adjacent planar
// support. This groups boundary roles only; the deleted face stays Deleted.
fn radius_support_groups(
    topo: &Topology,
    source: SolidId,
    history: &EvolutionMap,
) -> Result<Option<HashMap<usize, usize>>, crate::OperationsError> {
    let faces = solid_faces(topo, source)?;
    if !history.origin.is_exact()
        || !history.is_complete()
        || history.modified.len() + history.deleted.len() != faces.len()
    {
        return Ok(None);
    }
    let adjacency = remus_topology::explorer::edge_to_face_map(topo, source)?;
    let tolerance = Tolerance::new();
    let mut groups = HashMap::new();
    for face in faces {
        if history
            .modified
            .get(&face.index())
            .is_some_and(|images| !images.is_empty())
        {
            groups.insert(face.index(), face.index());
            continue;
        }
        if !history.deleted.contains(&face.index()) {
            return Ok(None);
        }
        let FaceSurface::Plane { normal, d } = topo.face(face)?.surface() else {
            return Ok(None);
        };
        let mut candidates = HashSet::new();
        for neighbor in adjacency
            .values()
            .filter(|uses| uses.contains(&face))
            .flatten()
        {
            if !history.modified.contains_key(&neighbor.index()) {
                continue;
            }
            let FaceSurface::Plane {
                normal: other,
                d: other_d,
            } = topo.face(*neighbor)?.surface()
            else {
                continue;
            };
            let length = normal.length();
            let other_length = other.length();
            if length <= f64::EPSILON || other_length <= f64::EPSILON {
                continue;
            }
            let dot = (*normal * (1.0 / length)).dot(*other * (1.0 / other_length));
            if (dot.abs() - 1.0).abs() <= tolerance.angular
                && (d / length - other_d / other_length * dot.signum()).abs() <= tolerance.linear
            {
                candidates.insert(neighbor.index());
            }
        }
        if candidates.len() != 1 {
            return Ok(None);
        }
        for candidate in candidates {
            groups.insert(face.index(), candidate);
        }
    }
    Ok(Some(groups))
}

// A cap may be rebuilt as several faces. Internal edges between those
// construction images are new subdivisions, not the source wall boundary.
// Require a unique boundary/vertex map and equal oriented aggregate loops.
#[allow(clippy::too_many_lines)]
fn radius_boundary_pairs(
    topo: &Topology,
    source: SolidId,
    result: SolidId,
    history: &EvolutionMap,
) -> Result<Vec<(EntityKey, EntityKey)>, crate::OperationsError> {
    use remus_topology::explorer::{edge_to_face_map, solid_edges};
    let source_faces = solid_faces(topo, source)?;
    let Some(supports) = radius_support_groups(topo, source, history)? else {
        return Ok(Vec::new());
    };
    let mut face_sources = HashMap::new();
    for (&source, images) in &history.modified {
        for &image in images {
            if face_sources
                .insert(image, supports[&source])
                .is_some_and(|old| old != supports[&source])
            {
                return Ok(Vec::new());
            }
        }
    }
    if solid_faces(topo, result)?
        .iter()
        .any(|face| !face_sources.contains_key(&face.index()))
    {
        return Ok(Vec::new());
    }
    let old_adjacency = edge_to_face_map(topo, source)?;
    let new_adjacency = edge_to_face_map(topo, result)?;
    let mut groups = BTreeMap::<Vec<usize>, Vec<usize>>::new();
    for (&edge, faces) in &new_adjacency {
        let Some(mut key) = faces
            .iter()
            .map(|face| face_sources.get(&face.index()).copied())
            .collect::<Option<Vec<_>>>()
        else {
            return Ok(Vec::new());
        };
        key.compact_sort_unstable();
        key.dedup();
        groups.entry(key).or_default().push(edge);
    }
    let mut edge_map = HashMap::new();
    let mut used = HashSet::new();
    for (&edge, faces) in &old_adjacency {
        let mut key: Vec<_> = faces.iter().map(|face| supports[&face.index()]).collect();
        let distinct: HashSet<_> = faces.iter().map(|face| face.index()).collect();
        if distinct.len() > 1 && key.iter().all(|parent| *parent == key[0]) {
            continue;
        }
        key.compact_sort_unstable();
        key.dedup();
        let Some(candidates) = groups.get(&key) else {
            return Ok(Vec::new());
        };
        let [target] = candidates.as_slice() else {
            return Ok(Vec::new());
        };
        if !used.insert(*target) {
            return Ok(Vec::new());
        }
        edge_map.insert(edge, *target);
    }
    let mut new_vertices = BTreeMap::<usize, Vec<usize>>::new();
    for edge in solid_edges(topo, result)? {
        if !used.contains(&edge.index()) {
            continue;
        }
        let data = topo.edge(edge)?;
        for vertex in [data.start(), data.end()] {
            new_vertices
                .entry(vertex.index())
                .or_default()
                .push(edge.index());
        }
    }
    let mut vertex_groups = BTreeMap::<Vec<usize>, Vec<usize>>::new();
    for (vertex, mut edges) in new_vertices {
        edges.compact_sort_unstable();
        vertex_groups.entry(edges).or_default().push(vertex);
    }
    let mut old_vertices = BTreeMap::<usize, Vec<usize>>::new();
    for edge in solid_edges(topo, source)? {
        let Some(&mapped) = edge_map.get(&edge.index()) else {
            continue;
        };
        let data = topo.edge(edge)?;
        for vertex in [data.start(), data.end()] {
            old_vertices.entry(vertex.index()).or_default().push(mapped);
        }
    }
    let mut vertex_map = HashMap::new();
    let mut used_vertices = HashSet::new();
    for (vertex, mut edges) in old_vertices {
        edges.compact_sort_unstable();
        let Some(candidates) = vertex_groups.get(&edges) else {
            return Ok(Vec::new());
        };
        let [target] = candidates.as_slice() else {
            return Ok(Vec::new());
        };
        if !used_vertices.insert(*target) {
            return Ok(Vec::new());
        }
        vertex_map.insert(vertex, *target);
    }
    if used_vertices.len() != vertex_groups.values().map(Vec::len).sum::<usize>() {
        return Ok(Vec::new());
    }
    let support_ids: HashSet<_> = supports.values().copied().collect();
    for support in support_ids {
        let mut expected = Vec::new();
        for &source_face in source_faces
            .iter()
            .filter(|face| supports[&face.index()] == support)
        {
            let before = topo.face(source_face)?;
            for wire in
                std::iter::once(before.outer_wire()).chain(before.inner_wires().iter().copied())
            {
                for oriented in topo.wire(wire)?.edges() {
                    let Some(&mapped_edge) = edge_map.get(&oriented.edge().index()) else {
                        continue;
                    };
                    let edge = topo.edge(oriented.edge())?;
                    let (start, end) = if oriented.is_forward() ^ before.is_reversed() {
                        (edge.start(), edge.end())
                    } else {
                        (edge.end(), edge.start())
                    };
                    expected.push((
                        mapped_edge,
                        vertex_map[&start.index()],
                        vertex_map[&end.index()],
                    ));
                }
            }
        }
        let mut actual = Vec::new();
        for (&image, _) in face_sources
            .iter()
            .filter(|(_, parent)| **parent == support)
        {
            let Some(id) = topo.face_id_from_index(image) else {
                return Ok(Vec::new());
            };
            let face = topo.face(id)?;
            for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                for oriented in topo.wire(wire)?.edges() {
                    let adjacent = &new_adjacency[&oriented.edge().index()];
                    let distinct: HashSet<_> = adjacent.iter().map(|face| face.index()).collect();
                    if distinct.len() > 1
                        && distinct
                            .iter()
                            .all(|face| face_sources.get(face) == Some(&support))
                    {
                        continue;
                    }
                    let edge = topo.edge(oriented.edge())?;
                    let (start, end) = if oriented.is_forward() ^ face.is_reversed() {
                        (edge.start(), edge.end())
                    } else {
                        (edge.end(), edge.start())
                    };
                    actual.push((oriented.edge().index(), start.index(), end.index()));
                }
            }
        }
        expected.compact_sort_unstable();
        actual.compact_sort_unstable();
        if expected != actual {
            return Ok(Vec::new());
        }
    }
    Ok(edge_map
        .into_iter()
        .map(|(from, to)| (EntityKey::edge(from), EntityKey::edge(to)))
        .chain(
            vertex_map
                .into_iter()
                .map(|(from, to)| (EntityKey::vertex(from), EntityKey::vertex(to))),
        )
        .collect())
}

// Tool caps extend the selected wall's existing planar supports. Their
// source is fixed by that adjacency and the tool's construction plane, not
// by matching finished result faces. Multiple eligible supports stay unknown.
fn radius_tool_face_sources(
    topo: &Topology,
    solid: SolidId,
    selected: FaceId,
    tool: SolidId,
    new_radius: f64,
) -> Result<HashMap<usize, FaceId>, crate::OperationsError> {
    let tolerance = Tolerance::new();
    let adjacency = remus_topology::explorer::edge_to_face_map(topo, solid)?;
    let supports: HashSet<_> = adjacency
        .values()
        .filter(|faces| faces.contains(&selected))
        .flatten()
        .copied()
        .filter(|&face| face != selected)
        .collect();
    let mut origins = HashMap::new();
    for face in solid_faces(topo, tool)? {
        match topo.face(face)?.surface() {
            FaceSurface::Cylinder(cylinder)
                if (cylinder.radius() - new_radius).abs() <= tolerance.linear =>
            {
                origins.insert(face.index(), selected);
            }
            FaceSurface::Plane { normal, d } => {
                let mut candidates = Vec::new();
                for &support in &supports {
                    let FaceSurface::Plane {
                        normal: support_normal,
                        d: support_d,
                    } = topo.face(support)?.surface()
                    else {
                        continue;
                    };
                    let length = normal.length();
                    let support_length = support_normal.length();
                    if length <= f64::EPSILON || support_length <= f64::EPSILON {
                        continue;
                    }
                    let dot =
                        (*normal * (1.0 / length)).dot(*support_normal * (1.0 / support_length));
                    if (dot.abs() - 1.0).abs() <= tolerance.angular
                        && (d / length - support_d / support_length * dot.signum()).abs()
                            <= tolerance.linear
                    {
                        candidates.push(support);
                    }
                }
                if let [support] = candidates.as_slice() {
                    origins.insert(face.index(), *support);
                }
            }
            _ => {}
        }
    }
    Ok(origins)
}

// The new-radius wall is a named construction role of the tool made above.
// Compose only the boolean's construction claims and the actual unify groups;
// a geometric fallback does not establish persistent source identities.
fn radius_face_history(
    topo: &Topology,
    source_faces: &[FaceId],
    tool_sources: &HashMap<usize, FaceId>,
    result: SolidId,
    boolean_history: &EvolutionMap,
    unified: &[(FaceId, FaceId)],
) -> Result<EvolutionMap, crate::OperationsError> {
    let result_faces = solid_faces(topo, result)?;
    let live: HashSet<_> = result_faces.iter().map(|face| face.index()).collect();
    let remap: HashMap<_, _> = unified
        .iter()
        .map(|(before, after)| (before.index(), after.index()))
        .collect();
    let mut history = EvolutionMap::exact();
    let mut claimed = HashSet::new();
    if boolean_history.origin.is_exact() {
        for &source in source_faces {
            let inputs = std::iter::once(source.index())
                .chain(
                    tool_sources
                        .iter()
                        .filter_map(|(&tool, &support)| (support == source).then_some(tool)),
                )
                .collect::<Vec<_>>();
            let mut outputs = inputs
                .iter()
                .filter_map(|input| boolean_history.modified.get(input))
                .flatten()
                .filter_map(|output| {
                    let final_face = remap.get(output).copied().unwrap_or(*output);
                    live.contains(&final_face).then_some(final_face)
                })
                .collect::<Vec<_>>();
            outputs.compact_sort_unstable();
            outputs.dedup();
            if outputs.is_empty() && boolean_history.deleted.contains(&source.index()) {
                history.add_deleted(source.index());
            }
            for output in outputs {
                history.add_modified(source.index(), output);
                claimed.insert(output);
            }
        }
    }
    for face in result_faces {
        if !claimed.contains(&face.index()) {
            history.add_unresolved(face.index(), Vec::new());
        }
    }
    Ok(history)
}

/// Require the resized wall to remain exact analytic cylinder geometry.
///
/// Volume and shell closure do not distinguish a cylinder from a faceted
/// boolean fallback. Accept multiple coaxial bands when their union covers the
/// selected wall's full axial span, but reject an old-radius band that still
/// overlaps that span.
fn ensure_resized_cylinder(
    topo: &Topology,
    solid: SolidId,
    base: Point3,
    axis: Vec3,
    height: f64,
    old_radius: f64,
    new_radius: f64,
) -> Result<(), crate::OperationsError> {
    let tol = Tolerance::new();
    let axis = unit(axis)?;
    let model_scale = [
        base.x().abs(),
        base.y().abs(),
        base.z().abs(),
        height.abs(),
        old_radius.abs(),
        new_radius.abs(),
    ]
    .into_iter()
    .fold(1.0_f64, f64::max);
    let linear_tol = tol.linear.max(model_scale * tol.relative);
    let mut requested = Vec::new();
    let mut seen = Vec::new();

    for fid in solid_faces(topo, solid)? {
        let face = topo.face(fid)?;
        let FaceSurface::Cylinder(candidate) = face.surface() else {
            continue;
        };
        seen.push((candidate.radius(), candidate.origin(), candidate.axis()));
        let candidate_axis = unit(candidate.axis())?;
        if candidate_axis.dot(axis).abs() < 1.0 - tol.angular {
            continue;
        }
        let origin_offset = candidate.origin() - base;
        let perpendicular = origin_offset - axis * origin_offset.dot(axis);
        if perpendicular.length() > linear_tol {
            continue;
        }

        let (candidate_base, candidate_height) = axial_extent(topo, fid, candidate)?;
        let candidate_end = candidate_base + candidate_axis * candidate_height;
        let t0 = (candidate_base - base).dot(axis);
        let t1 = (candidate_end - base).dot(axis);
        let interval = (t0.min(t1), t0.max(t1));
        let overlap = interval.1.min(height) - interval.0.max(0.0);
        if overlap <= linear_tol {
            continue;
        }

        if tol.approx_eq(candidate.radius(), old_radius) {
            return Err(crate::OperationsError::EditRefused {
                kind: crate::RefusalKind::Unproven,
                reason: format!(
                    "cylindrical resize left the old radius {old_radius} over the edited span"
                ),
            });
        }
        if tol.approx_eq(candidate.radius(), new_radius) {
            requested.push(interval);
        }
    }

    requested.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut covered = 0.0;
    for &(lo, hi) in &requested {
        if lo > covered + linear_tol {
            break;
        }
        covered = covered.max(hi);
        if covered >= height - linear_tol {
            return Ok(());
        }
    }

    Err(crate::OperationsError::EditRefused {
        kind: crate::RefusalKind::Unproven,
        reason: format!(
            "cylindrical resize did not preserve an analytic radius {new_radius} wall over height {height}; coaxial spans: {requested:?}; cylinders: {seen:?}"
        ),
    })
}

/// The tube between `inner_r` and `outer_r` over the wall's axial span.
///
/// The bore is overshot at both ends so its caps never land on the outer
/// cylinder's: coincident caps would make the difference a coplanar-face
/// boolean for no benefit. The tube's own caps stay flush with the wall being
/// replaced, so the sleeve covers exactly the material that moves.
fn make_tube(
    topo: &mut Topology,
    base: Point3,
    axis: Vec3,
    x_axis: Vec3,
    inner_r: f64,
    outer_r: f64,
    height: f64,
) -> Result<SolidId, crate::OperationsError> {
    let outer = place_cylinder(topo, base, axis, x_axis, outer_r, height)?;
    let overshoot = (height * 0.1).max(1e-3);
    let inner = place_cylinder(
        topo,
        base - unit(axis)? * overshoot,
        axis,
        x_axis,
        inner_r,
        overshoot.mul_add(2.0, height),
    )?;
    boolean(topo, BooleanOp::Cut, outer, inner)
}

/// A deflection fine enough that the volume check resolves the sleeve.
fn verify_deflection(topo: &Topology, solid: SolidId) -> f64 {
    crate::measure::solid_bounding_box(topo, solid).map_or(0.01, |bb| {
        ((bb.max - bb.min).length() * 5e-4).clamp(1e-4, 0.05)
    })
}

/// Repair a reversed closed rim on the cylinder created by a resize.
///
/// A closed circle has the same start and end vertex, so reversing its local
/// wire use cannot disconnect the wire or move geometry. Keep this repair
/// deliberately narrower than a general orientation healer: only a same-sense
/// edge on the requested new-radius cylinder is eligible, and any other shell
/// orientation defect still fails closed.
fn repair_resized_cylinder_rim_orientation(
    topo: &mut Topology,
    solid: SolidId,
    base: Point3,
    axis: Vec3,
    height: f64,
    new_radius: f64,
) -> Result<usize, crate::OperationsError> {
    use std::collections::HashMap;

    #[derive(Clone, Copy)]
    struct EdgeUse {
        face: FaceId,
        wire: remus_topology::wire::WireId,
        position: usize,
        stored_forward: bool,
        effective_forward: bool,
    }

    let shell_id = topo.solid(solid)?.outer_shell();
    let face_ids = topo.shell(shell_id)?.faces().to_vec();
    let axis = unit(axis)?;
    let model_scale = [
        base.x().abs(),
        base.y().abs(),
        base.z().abs(),
        height.abs(),
        new_radius.abs(),
    ]
    .into_iter()
    .fold(1.0_f64, f64::max);
    let linear_tol = Tolerance::new()
        .linear
        .max(model_scale * Tolerance::new().relative);

    let mut resized_faces = Vec::new();
    for &fid in &face_ids {
        let face = topo.face(fid)?;
        let FaceSurface::Cylinder(candidate) = face.surface() else {
            continue;
        };
        if (candidate.radius() - new_radius).abs() > linear_tol {
            continue;
        }
        let candidate_axis = unit(candidate.axis())?;
        if candidate_axis.dot(axis).abs() < 1.0 - Tolerance::new().angular {
            continue;
        }
        let offset = candidate.origin() - base;
        let perpendicular = offset - axis * offset.dot(axis);
        if perpendicular.length() > linear_tol {
            continue;
        }
        let (candidate_base, candidate_height) = axial_extent(topo, fid, candidate)?;
        let candidate_end = candidate_base + candidate_axis * candidate_height;
        let t0 = (candidate_base - base).dot(axis);
        let t1 = (candidate_end - base).dot(axis);
        let overlap_start = t0.min(t1).max(0.0);
        let overlap_end = t0.max(t1).min(height);
        if overlap_end - overlap_start > linear_tol {
            resized_faces.push(fid);
        }
    }

    let mut edge_uses: HashMap<remus_topology::edge::EdgeId, Vec<EdgeUse>> = HashMap::new();
    for &fid in &face_ids {
        let face = topo.face(fid)?;
        let reversed = face.is_reversed();
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for (position, oe) in topo.wire(wid)?.edges().iter().enumerate() {
                edge_uses.entry(oe.edge()).or_default().push(EdgeUse {
                    face: fid,
                    wire: wid,
                    position,
                    stored_forward: oe.is_forward(),
                    effective_forward: oe.is_forward() != reversed,
                });
            }
        }
    }

    let mut repairs = Vec::new();
    for (&edge_id, uses) in &edge_uses {
        let [first, second] = uses.as_slice() else {
            continue;
        };
        if first.effective_forward != second.effective_forward {
            continue;
        }
        let candidates: Vec<_> = [*first, *second]
            .into_iter()
            .filter(|edge_use| resized_faces.contains(&edge_use.face))
            .collect();
        match candidates.as_slice() {
            [candidate] if topo.edge(edge_id)?.is_closed() => repairs.push(*candidate),
            [] => {}
            _ => {
                return Err(crate::OperationsError::EditRefused {
                    kind: crate::RefusalKind::Unproven,
                    reason: "cylindrical resize produced an ambiguous shell orientation defect"
                        .into(),
                });
            }
        }
    }

    for repair in &repairs {
        let wire = topo.wire(repair.wire)?;
        let mut edges = wire.edges().to_vec();
        let Some(oriented) = edges.get_mut(repair.position) else {
            return Err(crate::OperationsError::EditRefused {
                kind: crate::RefusalKind::Unproven,
                reason: "cylindrical resize lost a rim during orientation repair".into(),
            });
        };
        *oriented =
            remus_topology::wire::OrientedEdge::new(oriented.edge(), !repair.stored_forward);
        let replacement = remus_topology::wire::Wire::new(edges, wire.is_closed())?;
        topo.replace_boundary_wire(repair.wire, replacement)?;
    }

    let remaining = remus_check::validate::shell::check_shell_orientation(topo, shell_id)?;
    if !remaining.is_empty() {
        return Err(crate::OperationsError::EditRefused {
            kind: crate::RefusalKind::Unproven,
            reason: format!(
                "cylindrical resize left {} shell orientation issue(s)",
                remaining.len()
            ),
        });
    }
    Ok(repairs.len())
}

/// Reject a result whose volume is not the one the edit must produce.
///
/// The construction above is geometric rather than exact, so this is the gate
/// that makes it trustworthy: a tool that reached material it should not have,
/// or a boolean that silently dropped it, moves the volume off the analytic
/// target and the attempt is rejected instead of returned.
/// The source volume an edit's volume oracle ([`ensure_volume`]) compares
/// against, or `None` on a display-only frame
/// ([`crate::blend_ops::set_display_only_blends`]), which skips that oracle.
fn oracle_volume(topo: &Topology, solid: SolidId) -> Result<Option<f64>, crate::OperationsError> {
    if crate::blend_ops::display_only_blends() {
        return Ok(None);
    }
    Ok(Some(solid_volume(
        topo,
        solid,
        verify_deflection(topo, solid),
    )?))
}

/// Refuses `solid` unless its volume is `expected`, within the volume API's
/// discretisation. `None` (a display-only frame, see [`oracle_volume`])
/// skips the measuring check.
fn ensure_volume(
    topo: &Topology,
    solid: SolidId,
    expected: Option<f64>,
    what: &str,
) -> Result<(), crate::OperationsError> {
    let Some(expected) = expected else {
        return Ok(());
    };
    let actual = solid_volume(topo, solid, verify_deflection(topo, solid))?;
    // Volume is measured from a tessellation, so allow its discretisation
    // error — wide enough for a curved wall, far tighter than any real defect.
    let slack = expected.abs().mul_add(2e-3, 1e-6);
    if (actual - expected).abs() <= slack {
        return Ok(());
    }
    Err(crate::OperationsError::EditRefused {
        kind: crate::RefusalKind::Unproven,
        reason: format!("{what} produced volume {actual}, expected {expected}"),
    })
}

/// Drop inner wires that bound nothing, returning how many were removed.
///
/// Replacing a coaxial cylindrical feature can leave the OLD rim behind as an
/// inner wire on the face that absorbed it — growing a boss from r=5 to r=8
/// leaves the r=5 circle as a hole in the new r=8 cap. Every edge of such a
/// wire is used by that one face alone, so it borders no second face and the
/// shell is open along it.
///
/// A wire in that state cannot be the boundary of a real cavity (a cavity
/// would have faces on the other side), so the hole is spurious and the face's
/// own surface already covers it. Removing the wire closes the shell without
/// moving any geometry — and the caller's volume gate confirms it.
fn drop_stranded_inner_wires(
    topo: &mut Topology,
    solid: SolidId,
) -> Result<usize, crate::OperationsError> {
    let mut uses: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
    for fid in solid_faces(topo, solid)? {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wid)?.edges() {
                *uses.entry(oe.edge().index()).or_insert(0) += 1;
            }
        }
    }

    let mut stranded: Vec<(FaceId, Vec<usize>)> = Vec::new();
    for fid in solid_faces(topo, solid)? {
        let face = topo.face(fid)?;
        let mut drop_idx = Vec::new();
        for (i, &wid) in face.inner_wires().iter().enumerate() {
            let wire = topo.wire(wid)?;
            let all_free = wire
                .edges()
                .iter()
                .all(|oe| uses.get(&oe.edge().index()).copied().unwrap_or(0) == 1);
            if all_free && !wire.edges().is_empty() {
                drop_idx.push(i);
            }
        }
        if !drop_idx.is_empty() {
            stranded.push((fid, drop_idx));
        }
    }

    let mut removed = 0;
    for (fid, drop_idx) in stranded {
        let face = topo.face(fid)?;
        let outer = face.outer_wire();
        let mut inner = face.inner_wires().to_vec();
        // Remove from the back so earlier indices stay valid.
        for &i in drop_idx.iter().rev() {
            inner.remove(i);
            removed += 1;
        }
        topo.set_face_boundary_wires(fid, outer, inner)?;
    }
    Ok(removed)
}

/// Reject a face that does not belong to `solid` (including its inner shells).
fn ensure_face_in_solid(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
) -> Result<(), crate::OperationsError> {
    if solid_faces(topo, solid)?.contains(&face) {
        return Ok(());
    }
    Err(crate::OperationsError::InvalidInput {
        reason: format!(
            "face {} is not part of solid {}",
            face.index(),
            solid.index()
        ),
    })
}

/// The closed-shell gate.
///
/// `validate_solid_relaxed` does not check shell closure, so a result can
/// measure the right volume and still be unexportable — a stale rim left on
/// one face is invisible to a volume check but leaves the shell open.
fn ensure_closed_shell(
    topo: &Topology,
    solid: SolidId,
    what: &str,
) -> Result<(), crate::OperationsError> {
    use remus_check::validate::checks::{CheckId, Severity};
    use remus_check::validate::{ValidateOptions, validate_solid};

    // A display-only frame reads the same closure off the topology alone,
    // without the rest of the strict validation it is filtered from here.
    if crate::blend_ops::display_only_blends() {
        return require_closed_shells(topo, solid, what);
    }
    let report = validate_solid(topo, solid, &ValidateOptions::default())?;
    let open: Vec<&str> = report
        .issues
        .iter()
        .filter(|i| i.check == CheckId::ShellClosed && i.severity == Severity::Error)
        .map(|i| i.description.as_str())
        .collect();
    if open.is_empty() {
        return Ok(());
    }
    Err(crate::OperationsError::EditRefused {
        kind: crate::RefusalKind::Unproven,
        reason: format!("{what} left an open shell: {}", open.join("; ")),
    })
}

/// The face's extent along its cylinder axis, as a base point and a height.
///
/// Taken from the face's own vertices rather than the surface (which is
/// unbounded), so the tool spans exactly the wall being moved.
fn axial_extent(
    topo: &Topology,
    face: FaceId,
    cyl: &CylindricalSurface,
) -> Result<(Point3, f64), crate::OperationsError> {
    let axis = unit(cyl.axis())?;
    let origin = cyl.origin();

    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    let face_data = topo.face(face)?;
    for wid in
        std::iter::once(face_data.outer_wire()).chain(face_data.inner_wires().iter().copied())
    {
        let wire = topo.wire(wid)?;
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge())?;
            for vid in [edge.start(), edge.end()] {
                let t = (topo.vertex(vid)?.point() - origin).dot(axis);
                lo = lo.min(t);
                hi = hi.max(t);
            }
        }
    }

    if !lo.is_finite() || !hi.is_finite() {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("cylindrical face {} has no vertices", face.index()),
        });
    }
    Ok((origin + axis * lo, hi - lo))
}

/// The radial direction of the selected cylindrical face's stored seam.
///
/// A [`CylindricalSurface`]'s parameter-frame X axis is not necessarily where
/// the face's closed seam edge was constructed. Read the topology itself so a
/// rigidly transformed resize tool reuses the exact seam angle.
fn cylinder_seam_direction(
    topo: &Topology,
    face: FaceId,
    cyl: &CylindricalSurface,
) -> Result<Vec3, crate::OperationsError> {
    let axis = unit(cyl.axis())?;
    let face_data = topo.face(face)?;
    for wid in
        std::iter::once(face_data.outer_wire()).chain(face_data.inner_wires().iter().copied())
    {
        for oriented in topo.wire(wid)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            for vertex in [edge.start(), edge.end()] {
                let offset = topo.vertex(vertex)?.point() - cyl.origin();
                let radial = offset - axis * offset.dot(axis);
                if radial.length() > Tolerance::new().linear {
                    return unit(radial);
                }
            }
        }
    }
    Err(crate::OperationsError::EditRefused {
        kind: crate::RefusalKind::Unproven,
        reason: format!("cylindrical face {} has no seam direction", face.index()),
    })
}

/// Normalize a direction, mapping a degenerate one onto an operations error.
fn unit(v: Vec3) -> Result<Vec3, crate::OperationsError> {
    v.normalize().map_err(crate::OperationsError::Math)
}

/// Build the matrix taking the canonical +Z cylinder to the selected
/// cylinder's own analytic frame at `base`.
fn frame_matrix(base: Point3, axis: Vec3, x_axis: Vec3) -> Result<Mat4, crate::OperationsError> {
    let z = unit(axis)?;
    // Preserve the source surface's radial frame rather than choosing an
    // arbitrary perpendicular direction. The cylinder is rotationally
    // symmetric geometrically, but its closed seam is topological: rotating
    // that seam relative to the selected wall prevents coincident edges from
    // merging and can force a faceted boolean fallback.
    let x = unit(x_axis - z * x_axis.dot(z))?;
    let y = z.cross(x);
    Ok(Mat4([
        [x.x(), y.x(), z.x(), base.x()],
        [x.y(), y.y(), z.y(), base.y()],
        [x.z(), y.z(), z.z(), base.z()],
        [0.0, 0.0, 0.0, 1.0],
    ]))
}

/// Invert an orthonormal affine frame by transposing its rotation block.
///
/// Exact where the generic adjugate `Mat4::inverse` is not: the rotation
/// entries come back bit-identical and the bottom row is literally
/// `[0, 0, 0, 1]`, so the `to_local` → edit → `to_world` round trip does not
/// accumulate inversion round-off in the frame itself. It is also infallible,
/// which `Mat4::inverse` is not. Valid only for an orthonormal frame —
/// `frame_matrix` builds one.
fn inverse_rigid_frame(frame: &Mat4) -> Mat4 {
    let m = &frame.0;
    let tx = m[0][3];
    let ty = m[1][3];
    let tz = m[2][3];
    Mat4([
        [
            m[0][0],
            m[1][0],
            m[2][0],
            -m[0][0].mul_add(tx, m[1][0].mul_add(ty, m[2][0] * tz)),
        ],
        [
            m[0][1],
            m[1][1],
            m[2][1],
            -m[0][1].mul_add(tx, m[1][1].mul_add(ty, m[2][1] * tz)),
        ],
        [
            m[0][2],
            m[1][2],
            m[2][2],
            -m[0][2].mul_add(tx, m[1][2].mul_add(ty, m[2][2] * tz)),
        ],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

/// A cylinder of `radius`/`height` based at `base` and running along `axis`.
fn place_cylinder(
    topo: &mut Topology,
    base: Point3,
    axis: Vec3,
    x_axis: Vec3,
    radius: f64,
    height: f64,
) -> Result<SolidId, crate::OperationsError> {
    let solid = make_cylinder(topo, radius, height)?;
    transform_solid(topo, solid, &frame_matrix(base, axis, x_axis)?)?;
    Ok(solid)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use std::collections::HashMap;
    use std::f64::consts::PI;

    use remus_math::mat::Mat4;

    use super::*;
    use crate::measure::solid_volume;
    use crate::primitives::make_box;

    const DEFLECTION: f64 = 0.01;

    fn cylinder_at(topo: &mut Topology, r: f64, h: f64, x: f64, y: f64, z: f64) -> SolidId {
        let c = make_cylinder(topo, r, h).unwrap();
        transform_solid(topo, c, &Mat4::translation(x, y, z)).unwrap();
        c
    }

    /// Volume within the tessellation's deflection error.
    fn assert_volume(topo: &Topology, solid: SolidId, expected: f64) {
        let v = solid_volume(topo, solid, DEFLECTION).unwrap();
        assert!(
            (v - expected).abs() < expected.abs().mul_add(1e-3, 1.0),
            "volume {v} != expected {expected}"
        );
    }

    /// Every edge must be used exactly twice across the solid's faces.
    ///
    /// This is the property the coaxial-bore bug broke while volume and
    /// relaxed validation both still passed.
    fn assert_watertight(topo: &Topology, solid: SolidId) {
        let mut counts: HashMap<usize, usize> = HashMap::new();
        for fid in solid_faces(topo, solid).unwrap() {
            let face = topo.face(fid).unwrap();
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                for oe in topo.wire(wid).unwrap().edges() {
                    *counts.entry(oe.edge().index()).or_insert(0) += 1;
                }
            }
        }
        let free: Vec<_> = counts.iter().filter(|&(_, &c)| c != 2).collect();
        assert!(
            free.is_empty(),
            "edges not shared by exactly 2 faces: {free:?}"
        );
    }

    fn face_count(topo: &Topology, solid: SolidId, tag: &str) -> usize {
        solid_faces(topo, solid)
            .unwrap()
            .iter()
            .filter(|&&f| topo.face(f).unwrap().surface().type_tag() == tag)
            .count()
    }

    /// The planar face whose outward normal is `dir` and which lies furthest
    /// along it — i.e. the visible face on that side.
    fn face_facing(topo: &Topology, solid: SolidId, dir: Vec3) -> FaceId {
        solid_faces(topo, solid)
            .unwrap()
            .into_iter()
            .filter(|&f| {
                topo.face(f)
                    .unwrap()
                    .effective_plane_normal()
                    .is_some_and(|n| n.dot(dir) > 0.99)
            })
            .max_by(|&a, &b| {
                let along = |f: FaceId| {
                    let w = topo.face(f).unwrap().outer_wire();
                    let e = topo.wire(w).unwrap().edges()[0].edge();
                    (topo.vertex(topo.edge(e).unwrap().start()).unwrap().point()
                        - Point3::new(0.0, 0.0, 0.0))
                    .dot(dir)
                };
                along(a).partial_cmp(&along(b)).unwrap()
            })
            .expect("no face with the requested normal")
    }

    fn only_cylinder(topo: &Topology, solid: SolidId) -> FaceId {
        let cyls: Vec<_> = solid_faces(topo, solid)
            .unwrap()
            .into_iter()
            .filter(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Cylinder(_)))
            .collect();
        assert_eq!(cyls.len(), 1, "expected exactly one cylindrical face");
        cyls[0]
    }

    /// A 40x40x10 block with an r=3 through-bore at (20, 20).
    fn drilled_block(topo: &mut Topology) -> SolidId {
        let block = make_box(topo, 40.0, 40.0, 10.0).unwrap();
        let drill = cylinder_at(topo, 3.0, 10.0, 20.0, 20.0, 0.0);
        boolean(topo, BooleanOp::Cut, block, drill).unwrap()
    }

    /// A 40x40x10 block with an r=5 h=10 boss standing on its top face.
    fn bossed_block(topo: &mut Topology) -> SolidId {
        let block = make_box(topo, 40.0, 40.0, 10.0).unwrap();
        let boss = cylinder_at(topo, 5.0, 10.0, 20.0, 20.0, 10.0);
        boolean(topo, BooleanOp::Fuse, block, boss).unwrap()
    }

    // --- push_pull_face -------------------------------------------------

    #[test]
    fn simple_cylinder_cap_moves_stay_exact_across_offset_and_scale_bands() {
        for scale in [1e-3, 1.0, 1e3] {
            for distance in [-0.001, -5.0, -20.0, 5.0].map(|value| value * scale) {
                for direction in [Vec3::new(0.0, 0.0, -1.0), Vec3::new(0.0, 0.0, 1.0)] {
                    let mut topo = Topology::new();
                    let radius = 10.0 * scale;
                    let height = 30.0 * scale;
                    let cylinder = make_cylinder(&mut topo, radius, height).unwrap();
                    let cap = face_facing(&topo, cylinder, direction);

                    let result = push_pull_face(&mut topo, cylinder, cap, distance).unwrap();
                    let expected = PI * radius * radius * (height + distance);
                    let actual = solid_volume(&topo, result, DEFLECTION * scale).unwrap();
                    let relative = (actual - expected).abs() / expected;

                    assert!(
                        relative < 1e-12,
                        "scale {scale}, distance {distance}, direction {direction:?}: \
                         volume {actual} vs {expected} ({relative:e})"
                    );
                    assert_eq!(face_count(&topo, result, "cylinder"), 1);
                    assert_eq!(face_count(&topo, result, "plane"), 2);
                    assert_watertight(&topo, result);
                }
            }
        }
    }

    #[test]
    fn simple_cylinder_cap_move_preserves_a_noncanonical_frame() {
        let mut topo = Topology::new();
        let axis = Vec3::new(1.0, 2.0, 3.0).normalize().unwrap();
        let cylinder = place_cylinder(
            &mut topo,
            Point3::new(4.0, -7.0, 2.0),
            axis,
            Vec3::new(0.0, 3.0, -2.0),
            10.0,
            30.0,
        )
        .unwrap();
        let top = face_facing(&topo, cylinder, axis);

        let result = push_pull_face(&mut topo, cylinder, top, -5.0).unwrap();

        let actual = solid_volume(&topo, result, DEFLECTION).unwrap();
        let expected = PI * 10.0 * 10.0 * 25.0;
        assert!((actual - expected).abs() / expected < 1e-12);
        assert_eq!(face_count(&topo, result, "cylinder"), 1);
        assert_eq!(face_count(&topo, result, "plane"), 2);
        assert_watertight(&topo, result);
    }

    #[test]
    fn simple_cylinder_cap_move_refuses_height_collapse_boundary() {
        for (distance, kind) in [
            (-30.0, crate::RefusalKind::Limit),
            (-31.0, crate::RefusalKind::Limit),
            (
                -30.0 + 0.5 * Tolerance::new().linear,
                crate::RefusalKind::Unproven,
            ),
        ] {
            let mut topo = Topology::new();
            let cylinder = make_cylinder(&mut topo, 10.0, 30.0).unwrap();
            let top = face_facing(&topo, cylinder, Vec3::new(0.0, 0.0, 1.0));
            let error = push_pull_face(&mut topo, cylinder, top, distance).unwrap_err();
            assert!(
                error
                    .to_string()
                    .starts_with("invalid input: push/pull distance"),
                "distance {distance}: {error}"
            );
            assert_eq!(error.refusal_kind(), kind, "distance {distance}");
        }

        let mut topo = Topology::new();
        let cylinder = make_cylinder(&mut topo, 10.0, 30.0).unwrap();
        let top = face_facing(&topo, cylinder, Vec3::new(0.0, 0.0, 1.0));
        let result = push_pull_face(&mut topo, cylinder, top, -29.0).unwrap();
        assert_eq!(face_count(&topo, result, "cylinder"), 1);
        assert_eq!(face_count(&topo, result, "plane"), 2);
    }

    #[test]
    fn pulling_a_box_face_adds_a_slab() {
        let mut topo = Topology::new();
        let block = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let top = face_facing(&topo, block, Vec3::new(0.0, 0.0, 1.0));

        let out = push_pull_face(&mut topo, block, top, 5.0).unwrap();

        assert_volume(&topo, out, 10.0 * 10.0 * 15.0);
        assert_watertight(&topo, out);
        // The seam where the tool met the block must be merged away.
        assert_eq!(face_count(&topo, out, "plane"), 6);
    }

    #[test]
    fn pushing_a_box_face_removes_a_slab() {
        let mut topo = Topology::new();
        let block = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let top = face_facing(&topo, block, Vec3::new(0.0, 0.0, 1.0));

        let out = push_pull_face(&mut topo, block, top, -3.0).unwrap();

        assert_volume(&topo, out, 10.0 * 10.0 * 7.0);
        assert_watertight(&topo, out);
        assert_eq!(face_count(&topo, out, "plane"), 6);
    }

    #[test]
    fn pulling_twice_matches_pulling_once() {
        let mut topo = Topology::new();
        let block = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let top = face_facing(&topo, block, Vec3::new(0.0, 0.0, 1.0));
        let once = push_pull_face(&mut topo, block, top, 4.0).unwrap();

        let block2 = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let top2 = face_facing(&topo, block2, Vec3::new(0.0, 0.0, 1.0));
        let step1 = push_pull_face(&mut topo, block2, top2, 2.0).unwrap();
        let top3 = face_facing(&topo, step1, Vec3::new(0.0, 0.0, 1.0));
        let twice = push_pull_face(&mut topo, step1, top3, 2.0).unwrap();

        assert_volume(&topo, twice, solid_volume(&topo, once, DEFLECTION).unwrap());
        assert_eq!(
            face_count(&topo, twice, "plane"),
            face_count(&topo, once, "plane")
        );
        assert_watertight(&topo, twice);
    }

    #[test]
    fn pulling_a_face_with_a_hole_keeps_the_hole() {
        let mut topo = Topology::new();
        let drilled = drilled_block(&mut topo);
        let top = face_facing(&topo, drilled, Vec3::new(0.0, 0.0, 1.0));
        assert_eq!(
            topo.face(top).unwrap().inner_wires().len(),
            1,
            "the picked cap should carry the bore as an inner wire"
        );

        let out = push_pull_face(&mut topo, drilled, top, 5.0).unwrap();

        // The block grows to 15 tall and the bore grows with it.
        assert_volume(&topo, out, 40.0f64.mul_add(40.0 * 15.0, -(PI * 9.0 * 15.0)));
        assert_watertight(&topo, out);
        // The bore stays ONE cylindrical face, not two stacked bands.
        assert_eq!(face_count(&topo, out, "cylinder"), 1);
        assert_eq!(face_count(&topo, out, "plane"), 6);
    }

    #[test]
    fn pushing_a_face_with_a_hole_keeps_the_hole() {
        let mut topo = Topology::new();
        let drilled = drilled_block(&mut topo);
        let top = face_facing(&topo, drilled, Vec3::new(0.0, 0.0, 1.0));

        let out = push_pull_face(&mut topo, drilled, top, -4.0).unwrap();

        assert_volume(&topo, out, 40.0f64.mul_add(40.0 * 6.0, -(PI * 9.0 * 6.0)));
        assert_watertight(&topo, out);
        assert_eq!(face_count(&topo, out, "cylinder"), 1);
    }

    #[test]
    fn push_pull_rejects_bad_input() {
        let mut topo = Topology::new();
        let block = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let top = face_facing(&topo, block, Vec3::new(0.0, 0.0, 1.0));

        assert!(push_pull_face(&mut topo, block, top, 0.0).is_err());
        assert!(push_pull_face(&mut topo, block, top, f64::NAN).is_err());

        // A face belonging to a different solid.
        let other = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
        let other_top = face_facing(&topo, other, Vec3::new(0.0, 0.0, 1.0));
        assert!(push_pull_face(&mut topo, block, other_top, 1.0).is_err());

        // A cylindrical face is not push/pull-able.
        let drilled = drilled_block(&mut topo);
        let bore = only_cylinder(&topo, drilled);
        assert!(push_pull_face(&mut topo, drilled, bore, 1.0).is_err());
    }

    // --- resize_cylindrical_face ----------------------------------------

    #[test]
    fn widening_a_bore() {
        let mut topo = Topology::new();
        let drilled = drilled_block(&mut topo);
        let bore = only_cylinder(&topo, drilled);

        let out = resize_cylindrical_face(&mut topo, drilled, bore, 5.0).unwrap();

        assert_volume(
            &topo,
            out,
            40.0f64.mul_add(40.0 * 10.0, -(PI * 25.0 * 10.0)),
        );
        assert_watertight(&topo, out);
        assert_eq!(face_count(&topo, out, "cylinder"), 1);
        assert_eq!(face_count(&topo, out, "plane"), 6);
    }

    #[test]
    fn shrinking_a_bore() {
        let mut topo = Topology::new();
        let drilled = drilled_block(&mut topo);
        let bore = only_cylinder(&topo, drilled);

        let out = resize_cylindrical_face(&mut topo, drilled, bore, 2.0).unwrap();

        assert_volume(&topo, out, 40.0f64.mul_add(40.0 * 10.0, -(PI * 4.0 * 10.0)));
        assert_watertight(&topo, out);
        assert_eq!(face_count(&topo, out, "cylinder"), 1);
    }

    #[test]
    fn journaled_radius_covers_source_and_result_entities() {
        use crate::journal_ops::{resize_cylindrical_face_journaled, solid_entity_keys};
        use remus_topology::journal::{EntityKind, EventDraft, EvolutionDraft};
        use remus_topology::naming::{PersistentRef, Provenance, Resolution, resolve};
        for transform in [
            Mat4::identity(),
            Mat4::translation(12.0, -7.0, 5.0) * Mat4::rotation_y(std::f64::consts::FRAC_PI_2),
            Mat4::translation(-9.0, 4.0, 13.0) * Mat4::rotation_x(0.7) * Mat4::rotation_y(-0.4),
            Mat4::translation(3.0, 8.0, 21.0) * Mat4::rotation_x(PI),
        ] {
            for (bore, radius) in [(false, 3.0), (false, 8.0), (true, 2.0), (true, 5.0)] {
                let mut topo = Topology::new();
                let source = if bore {
                    drilled_block(&mut topo)
                } else {
                    bossed_block(&mut topo)
                };
                transform_solid(&mut topo, source, &transform).unwrap();
                let wall = only_cylinder(&topo, source);
                let source_keys = solid_entity_keys(&topo, source).unwrap();
                let pending = topo.journal_begin("radius_fixture");
                let mut draft = EvolutionDraft::construction();
                draft.add_scope(source_keys.iter().copied());
                for &key in &source_keys {
                    draft.push(
                        key,
                        EventDraft::Generated {
                            sources: Vec::new(),
                        },
                    );
                }
                let anchor = topo.journal_record_evolution(pending, draft).unwrap();
                let result = resize_cylindrical_face_journaled(&mut topo, source, wall, radius)
                    .unwrap_or_else(|error| panic!("bore {bore}, radius {radius}: {error}"));
                let result_keys: HashSet<_> = solid_entity_keys(&topo, result.solid)
                    .unwrap()
                    .into_iter()
                    .collect();
                for kind in [EntityKind::Face, EntityKind::Edge, EntityKind::Vertex] {
                    for index in 0..source_keys.iter().filter(|key| key.kind == kind).count() {
                        let reference = PersistentRef::operation_output(anchor, kind, index);
                        match resolve(&topo, &reference) {
                            Resolution::Bound {
                                entity,
                                provenance: Provenance::Construction,
                            } => assert!(result_keys.contains(&entity)),
                            Resolution::BoundMany {
                                entities,
                                provenance: Provenance::Construction,
                            } => {
                                assert_eq!(kind, EntityKind::Face);
                                assert!(entities.iter().all(|entity| result_keys.contains(entity)));
                            }
                            other => panic!(
                                "bore {bore}, radius {radius}, source {kind:?}/{index}: {other:?}"
                            ),
                        }
                    }
                    let mut recorded = HashSet::new();
                    for index in 0..result_keys.iter().filter(|key| key.kind == kind).count() {
                        let reference = PersistentRef::operation_output(result.op, kind, index);
                        match resolve(&topo, &reference) {
                            Resolution::Bound {
                                entity,
                                provenance: Provenance::Construction,
                            } => {
                                recorded.insert(entity);
                            }
                            other => panic!(
                                "bore {bore}, radius {radius}, output {kind:?}/{index}: {other:?}"
                            ),
                        }
                    }
                    assert_eq!(
                        recorded,
                        result_keys
                            .iter()
                            .filter(|key| key.kind == kind)
                            .copied()
                            .collect()
                    );
                }
                assert_watertight(&topo, result.solid);
                let next_wall = only_cylinder(&topo, result.solid);
                let next_radius = if bore { 3.0 } else { 5.0 };
                let next = resize_cylindrical_face_journaled(
                    &mut topo,
                    result.solid,
                    next_wall,
                    next_radius,
                )
                .unwrap_or_else(|error| panic!("second bore {bore}, radius {radius}: {error}"));
                for kind in [EntityKind::Face, EntityKind::Edge, EntityKind::Vertex] {
                    for index in 0..source_keys.iter().filter(|key| key.kind == kind).count() {
                        let reference = PersistentRef::operation_output(anchor, kind, index);
                        assert!(
                            matches!(
                                resolve(&topo, &reference),
                                Resolution::Bound {
                                    provenance: Provenance::Construction,
                                    ..
                                } | Resolution::BoundMany {
                                    provenance: Provenance::Construction,
                                    ..
                                }
                            ),
                            "second bore {bore}, radius {radius}, {kind:?}/{index}: {:?}; map {:?}",
                            resolve(&topo, &reference),
                            next.map
                        );
                    }
                }
                for kind in [EntityKind::Face, EntityKind::Edge, EntityKind::Vertex] {
                    for index in 0..result_keys.iter().filter(|key| key.kind == kind).count() {
                        let reference = PersistentRef::operation_output(result.op, kind, index);
                        assert!(
                            matches!(
                                resolve(&topo, &reference),
                                Resolution::Bound {
                                    provenance: Provenance::Construction,
                                    ..
                                } | Resolution::BoundMany {
                                    provenance: Provenance::Construction,
                                    ..
                                } | Resolution::Dangling { .. }
                            ),
                            "second output bore {bore}, radius {radius}, {kind:?}/{index}: {:?}",
                            resolve(&topo, &reference)
                        );
                    }
                }
                assert_watertight(&topo, next.solid);
            }
        }
    }

    #[test]
    fn journaled_radius_is_scale_aware() {
        use crate::journal_ops::resize_cylindrical_face_journaled;
        for scale in [1e-3_f64, 1e3] {
            for bore in [false, true] {
                let mut topo = Topology::new();
                let source = if bore {
                    drilled_block(&mut topo)
                } else {
                    bossed_block(&mut topo)
                };
                transform_solid(&mut topo, source, &Mat4::scale(scale, scale, scale)).unwrap();
                let source_volume = solid_volume(&topo, source, DEFLECTION * scale).unwrap();
                let first_wall = only_cylinder(&topo, source);
                let first =
                    resize_cylindrical_face_journaled(&mut topo, source, first_wall, 4.0 * scale)
                        .unwrap();
                let second_wall = only_cylinder(&topo, first.solid);
                let second = resize_cylindrical_face_journaled(
                    &mut topo,
                    first.solid,
                    second_wall,
                    3.5 * scale,
                )
                .unwrap();
                assert!(first.map.origin.is_exact() && first.map.is_complete());
                assert!(second.map.origin.is_exact() && second.map.is_complete());
                let expected = (16000.0
                    + if bore { -1.0 } else { 1.0 } * PI * 3.5_f64.powi(2) * 10.0)
                    * scale.powi(3);
                let actual = solid_volume(&topo, second.solid, DEFLECTION * scale).unwrap();
                assert!(
                    (actual - expected).abs() <= expected.abs() * 1e-4,
                    "bore {bore}, scale {scale}: {actual} != {expected}"
                );
                let unchanged = solid_volume(&topo, source, DEFLECTION * scale).unwrap();
                assert!((unchanged - source_volume).abs() <= source_volume.abs() * 1e-12);
                assert_watertight(&topo, second.solid);
            }
        }
    }

    #[test]
    fn journaled_radius_refusals_restore_topology_and_history() {
        use crate::journal_ops::resize_cylindrical_face_journaled;
        for radius in [-1.0, 0.0, f64::NAN, f64::INFINITY, 20.0, 25.0] {
            let mut topo = Topology::new();
            let solid = drilled_block(&mut topo);
            let face = only_cylinder(&topo, solid);
            let before = topo.journal().snapshot();
            let counts = |topo: &Topology| {
                (
                    topo.num_vertices(),
                    topo.num_edges(),
                    topo.num_wires(),
                    topo.num_faces(),
                    topo.num_shells(),
                    topo.num_solids(),
                    topo.num_pcurves(),
                )
            };
            let before_counts = counts(&topo);
            let volume = solid_volume(&topo, solid, DEFLECTION).unwrap();
            assert!(
                resize_cylindrical_face_journaled(&mut topo, solid, face, radius).is_err(),
                "radius {radius}"
            );
            assert_eq!(topo.journal().snapshot(), before);
            assert_eq!(counts(&topo), before_counts);
            assert_volume(&topo, solid, volume);
        }
    }

    #[test]
    fn boss_radius_construction_history_covers_the_result() {
        for radius in [3.0, 8.0] {
            let mut topo = Topology::new();
            let source = bossed_block(&mut topo);
            let wall = only_cylinder(&topo, source);
            let source_faces = solid_faces(&topo, source).unwrap();
            let (result, pairs) =
                resize_cylindrical_face_aligned(&mut topo, source, wall, radius, true).unwrap();
            assert!(result.evolution.origin.is_exact());
            let unresolved: Vec<_> = result
                .evolution
                .unresolved
                .keys()
                .map(|&index| {
                    let face = topo.face(topo.face_id_from_index(index).unwrap()).unwrap();
                    (index, face.surface().clone())
                })
                .collect();
            assert!(
                result.evolution.is_complete(),
                "radius {radius}: {:?}; unresolved surfaces: {unresolved:?}",
                result.evolution
            );
            assert_eq!(result.evolution.modified.len(), source_faces.len());
            let counts = remus_topology::explorer::solid_entity_counts(&topo, source).unwrap();
            assert_eq!(
                pairs.len(),
                counts.1 + counts.2,
                "radius {radius}: every boundary needs history"
            );
            assert_volume(
                &topo,
                result.solid,
                40.0f64.mul_add(40.0 * 10.0, PI * radius * radius * 10.0),
            );
            assert_watertight(&topo, result.solid);
        }
    }

    #[test]
    fn growing_a_boss() {
        let mut topo = Topology::new();
        let bossed = bossed_block(&mut topo);
        let wall = only_cylinder(&topo, bossed);

        let out = resize_cylindrical_face(&mut topo, bossed, wall, 8.0).unwrap();

        assert_volume(&topo, out, 40.0f64.mul_add(40.0 * 10.0, PI * 64.0 * 10.0));
        assert_watertight(&topo, out);
        assert_eq!(face_count(&topo, out, "cylinder"), 1);
    }

    #[test]
    fn growing_a_hollow_boss_keeps_its_bore() {
        // A bore sunk into the boss lies inside the wall being grown. The
        // material added is the sleeve between the two radii; fusing a solid
        // cylinder of the new radius filled the bore as well.
        let mut topo = Topology::new();
        let bossed = bossed_block(&mut topo);
        let drill = cylinder_at(&mut topo, 2.0, 10.0, 20.0, 20.0, 14.0);
        let hollow = boolean(&mut topo, BooleanOp::Cut, bossed, drill).unwrap();
        let wall = solid_faces(&topo, hollow)
            .unwrap()
            .into_iter()
            .find(|&f| {
                matches!(topo.face(f).unwrap().surface(),
                    FaceSurface::Cylinder(c) if (c.radius() - 5.0).abs() < 1e-9)
            })
            .unwrap();

        let out = resize_cylindrical_face(&mut topo, hollow, wall, 8.0).unwrap();

        assert_volume(
            &topo,
            out,
            40.0f64.mul_add(40.0 * 10.0, PI * 64.0 * 10.0) - PI * 4.0 * 6.0,
        );
        assert_watertight(&topo, out);
        assert_eq!(face_count(&topo, out, "cylinder"), 2);
    }

    #[test]
    fn shrinking_a_boss() {
        let mut topo = Topology::new();
        let bossed = bossed_block(&mut topo);
        let wall = only_cylinder(&topo, bossed);

        let out = resize_cylindrical_face(&mut topo, bossed, wall, 3.0).unwrap();

        assert_volume(&topo, out, 40.0f64.mul_add(40.0 * 10.0, PI * 9.0 * 10.0));
        assert_watertight(&topo, out);
        assert_eq!(face_count(&topo, out, "cylinder"), 1);
    }

    #[test]
    fn resizing_a_bore_twice_stays_watertight() {
        let mut topo = Topology::new();
        let drilled = drilled_block(&mut topo);
        let bore = only_cylinder(&topo, drilled);
        let wide = resize_cylindrical_face(&mut topo, drilled, bore, 5.0).unwrap();
        let bore2 = only_cylinder(&topo, wide);
        let narrow = resize_cylindrical_face(&mut topo, wide, bore2, 4.0).unwrap();

        assert_volume(
            &topo,
            narrow,
            40.0f64.mul_add(40.0 * 10.0, -(PI * 16.0 * 10.0)),
        );
        assert_watertight(&topo, narrow);
        assert_eq!(face_count(&topo, narrow, "cylinder"), 1);
    }

    #[test]
    fn resizing_a_rigidly_transformed_bore_preserves_an_exact_wall() {
        let transforms = [
            Mat4::translation(6.0, 11.0, -3.0) * Mat4::rotation_z(0.63),
            Mat4::translation(12.0, -7.0, 5.0) * Mat4::rotation_y(std::f64::consts::FRAC_PI_2),
            Mat4::translation(-9.0, 4.0, 13.0) * Mat4::rotation_x(0.7) * Mat4::rotation_y(-0.4),
            Mat4::translation(3.0, 8.0, 21.0) * Mat4::rotation_x(PI),
        ];

        for transform in transforms {
            let mut topo = Topology::new();
            let drilled = drilled_block(&mut topo);
            transform_solid(&mut topo, drilled, &transform).unwrap();

            let bore = only_cylinder(&topo, drilled);
            let wide = resize_cylindrical_face(&mut topo, drilled, bore, 5.0).unwrap();
            let wide_bore = only_cylinder(&topo, wide);
            let narrow = resize_cylindrical_face(&mut topo, wide, wide_bore, 4.0).unwrap();

            assert_volume(
                &topo,
                narrow,
                40.0f64.mul_add(40.0 * 10.0, -(PI * 16.0 * 10.0)),
            );
            assert_watertight(&topo, narrow);
            let FaceSurface::Cylinder(cyl) =
                topo.face(only_cylinder(&topo, narrow)).unwrap().surface()
            else {
                unreachable!();
            };
            assert!(Tolerance::new().approx_eq(cyl.radius(), 4.0));
        }
    }

    #[test]
    fn resizing_a_bore_is_scale_aware() {
        for scale in [1e-3_f64, 1e3_f64] {
            let mut topo = Topology::new();
            let block = make_box(&mut topo, 40.0 * scale, 40.0 * scale, 10.0 * scale).unwrap();
            let drill = cylinder_at(
                &mut topo,
                3.0 * scale,
                10.0 * scale,
                20.0 * scale,
                20.0 * scale,
                0.0,
            );
            let drilled = boolean(&mut topo, BooleanOp::Cut, block, drill).unwrap();
            let bore = only_cylinder(&topo, drilled);
            let wide = resize_cylindrical_face(&mut topo, drilled, bore, 5.0 * scale).unwrap();
            let wide_bore = only_cylinder(&topo, wide);
            let narrow = resize_cylindrical_face(&mut topo, wide, wide_bore, 4.0 * scale).unwrap();

            let expected = (40.0 * scale).mul_add(
                40.0 * scale * 10.0 * scale,
                -(PI * (4.0 * scale).powi(2) * 10.0 * scale),
            );
            let deflection = (DEFLECTION * scale).clamp(1e-6, 10.0);
            let actual = solid_volume(&topo, narrow, deflection).unwrap();
            assert!(
                (actual - expected).abs() <= expected.abs().max(scale.powi(3)) * 1e-3,
                "scale {scale}: volume {actual} != {expected}"
            );
            assert_watertight(&topo, narrow);
            let FaceSurface::Cylinder(cyl) =
                topo.face(only_cylinder(&topo, narrow)).unwrap().surface()
            else {
                unreachable!();
            };
            assert!(Tolerance::new().approx_eq(cyl.radius(), 4.0 * scale));
        }
    }

    #[test]
    fn widening_a_bore_into_other_geometry_fails_closed() {
        let mut topo = Topology::new();
        let drilled = drilled_block(&mut topo);
        let bore = only_cylinder(&topo, drilled);
        let before = solid_volume(&topo, drilled, DEFLECTION).unwrap();

        assert!(resize_cylindrical_face(&mut topo, drilled, bore, 25.0).is_err());
        assert_volume(&topo, drilled, before);
        assert_watertight(&topo, drilled);
    }

    /// Regression: an annular sleeve fused into a matching bore.
    ///
    /// Every contact is coincident — the sleeve's outer wall IS the bore wall,
    /// and its end caps sit in the caps' own planes inside their holes. The
    /// annuli used to classify inconsistently (one kept, one dropped), and the
    /// coplanar merge then carried the filled r=3 rim onto the merged cap,
    /// leaving free edges. Exercised directly here, below `resize`.
    #[test]
    fn sleeve_fused_into_a_matching_bore_closes_the_shell() {
        let mut topo = Topology::new();
        let drilled = drilled_block(&mut topo);

        let outer = cylinder_at(&mut topo, 3.0, 10.0, 20.0, 20.0, 0.0);
        let inner = cylinder_at(&mut topo, 2.0, 12.0, 20.0, 20.0, -1.0);
        let sleeve = boolean(&mut topo, BooleanOp::Cut, outer, inner).unwrap();

        let out = boolean(&mut topo, BooleanOp::Fuse, drilled, sleeve).unwrap();
        unify_faces(&mut topo, out).unwrap();

        assert_volume(&topo, out, 40.0f64.mul_add(40.0 * 10.0, -(PI * 4.0 * 10.0)));
        assert_watertight(&topo, out);
        // The r=3 wall is gone and the r=2 one replaces it — one bore, not two.
        assert_eq!(face_count(&topo, out, "cylinder"), 1);
        assert_eq!(face_count(&topo, out, "plane"), 6);
    }

    /// Regression: two coaxial bore bands of equal radius must merge into one
    /// face. `unify_faces` used to treat each band's seam edge — which appears
    /// twice in the same wire — as a shared internal edge and delete it,
    /// leaving two disjoint rim circles that reassembled as an outer wire plus
    /// a bogus inner wire on a cylinder.
    #[test]
    fn stacked_coaxial_bore_bands_merge_into_one_wall() {
        let mut topo = Topology::new();
        let drilled = drilled_block(&mut topo);

        // A slab with a coaxial bore, stacked directly on top.
        let slab = make_box(&mut topo, 40.0, 40.0, 5.0).unwrap();
        transform_solid(&mut topo, slab, &Mat4::translation(0.0, 0.0, 10.0)).unwrap();
        let slab_bore = cylinder_at(&mut topo, 3.0, 5.0, 20.0, 20.0, 10.0);
        let holed_slab = boolean(&mut topo, BooleanOp::Cut, slab, slab_bore).unwrap();

        let out = boolean(&mut topo, BooleanOp::Fuse, drilled, holed_slab).unwrap();
        unify_faces(&mut topo, out).unwrap();

        assert_volume(&topo, out, 40.0f64.mul_add(40.0 * 15.0, -(PI * 9.0 * 15.0)));
        assert_watertight(&topo, out);
        assert_eq!(face_count(&topo, out, "cylinder"), 1);
        let bore = only_cylinder(&topo, out);
        assert!(
            topo.face(bore).unwrap().inner_wires().is_empty(),
            "a merged bore wall must not acquire an inner wire"
        );
    }

    #[test]
    fn resize_rejects_bad_input() {
        let mut topo = Topology::new();
        let drilled = drilled_block(&mut topo);
        let bore = only_cylinder(&topo, drilled);

        assert!(resize_cylindrical_face(&mut topo, drilled, bore, 0.0).is_err());
        assert!(resize_cylindrical_face(&mut topo, drilled, bore, -1.0).is_err());
        assert!(resize_cylindrical_face(&mut topo, drilled, bore, f64::INFINITY).is_err());
        // Already at this radius.
        assert!(resize_cylindrical_face(&mut topo, drilled, bore, 3.0).is_err());
        // A planar face is not resizable.
        let top = face_facing(&topo, drilled, Vec3::new(0.0, 0.0, 1.0));
        assert!(resize_cylindrical_face(&mut topo, drilled, top, 5.0).is_err());
    }
}
