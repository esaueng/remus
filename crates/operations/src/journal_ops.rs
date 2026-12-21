//! Journal ingestion for modeling operations (RFC 0003, Stage 1).
//!
//! The journal (`remus_topology::journal`) is the persistent history
//! spine; this module is where operations feed it:
//!
//! - [`boolean_journaled`] runs a GFA boolean and journals its full
//!   construction-derived vertex/edge/face evolution (Issue 12) as one
//!   entry.
//! - [`record_face_evolution`] journals any operation that produces an
//!   [`EvolutionMap`] (v2 blends via
//!   [`fillet_with_evolution`](crate::blend_ops::fillet_with_evolution),
//!   generalized face moves, pattern and boolean face maps) as a faces-only
//!   entry.
//! - [`record_barrier_over_solid`] journals an explicit barrier for an
//!   operation that produces no evolution records: every entity of the
//!   result solid is unresolved across it, and a resolver fails closed
//!   naming the operation instead of pretending continuity.
//!
//! The calling pattern is the same for all three: open the operation with
//! [`Topology::journal_begin`] **before** running it (that is where
//! unjournaled-mutation gaps are detected), run the operation, then record.
//! A faces-only entry claims nothing about edges and vertices — absent
//! claims are gaps, never implicit preservation.

use crate::boundary_evolution::CollectEntityKeys;
use crate::boundary_evolution::CollectEntityMap;
use remus_algo::bop::BooleanOp;
use remus_algo::gfa::{self, EdgeEvent, EntityEvolution, VertexEvent};
use remus_topology::Topology;
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::FaceId;
use remus_topology::journal::{EntityKey, EventDraft, EvolutionDraft, OpId, PendingOp};
use remus_topology::solid::SolidId;

use crate::OperationsError;
use crate::evolution::EvolutionMap;
use remus_math::compact_sort::CompactSort;

/// A journaled boolean's result: the solid and the journal entry that
/// records its history.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct JournaledBoolean {
    /// The result solid.
    pub solid: SolidId,
    /// The journal entry recording the operation's evolution.
    pub op: OpId,
}

/// Stable journal kind name for one boolean operation.
#[must_use]
pub fn boolean_kind(op: BooleanOp) -> &'static str {
    match op {
        BooleanOp::Fuse => "boolean_fuse",
        BooleanOp::Cut => "boolean_cut",
        BooleanOp::Intersect => "boolean_intersect",
    }
}

pub use crate::evolution::solid_entity_keys;

/// Opens a journaled operation, capturing the pre-operation half of its
/// scope.
///
/// The scope half captured here is every entity of the listed solids,
/// walked **before** the operation runs (they may be retired by the time
/// the entry is recorded). Pre-operation entities the entry then makes no
/// claim about are severed — an operand entity the operation consumed
/// without a record fails closed instead of resolving to a retired
/// handle.
///
/// # Errors
///
/// Returns [`OperationsError`] if a solid's topology tree contains an
/// invalid handle; all scopes are validated before the journal gap-check,
/// so an invalid operand cannot publish history or consume an operation ID.
pub fn begin_scoped(
    topo: &mut Topology,
    kind: &str,
    solids: &[SolidId],
) -> Result<PendingOp, OperationsError> {
    let mut scope = Vec::new();
    for &solid in solids {
        scope.extend(solid_entity_keys(topo, solid)?);
    }
    let mut pending = topo.journal_begin(kind);
    pending.add_scope(scope);
    Ok(pending)
}

/// Runs a GFA boolean and journals its construction-derived vertex, edge,
/// and face history as one evolution entry.
///
/// This is the exact GFA path only ([`gfa::boolean_with_entity_evolution`],
/// Issue 12): there is no approximate fallback here, because a mesh
/// fallback has no construction records to journal — a caller accepting
/// approximate results journals that operation as a barrier instead. Like
/// the underlying entry point, identical operands are not special-cased; the
/// result passes the same exact-result gate as
/// [`crate::boolean::boolean_with_entity_evolution`] before it is journaled.
///
/// # Errors
///
/// Returns [`OperationsError`] if the boolean fails, its result fails the
/// exact-result gate ([`OperationsError::ExactOnlyUnattainable`]), or its
/// evolution record is malformed. Scope creation, geometry export and history
/// recording share one transaction, so refusal restores topology and
/// unpublished history together.
pub fn boolean_journaled(
    topo: &mut Topology,
    op: BooleanOp,
    solid_a: SolidId,
    solid_b: SolidId,
) -> Result<JournaledBoolean, OperationsError> {
    // A refusal rolls back geometry and unpublished history together, so the
    // thin cap-lens retry starts from the state the first run found.
    crate::boolean::with_thin_cap_lens_retry(topo, |topo| {
        remus_topology::transaction::run_transacted(topo, |topo| {
            crate::boolean::refuse_uncertified_carrier_relation(topo, solid_a, solid_b)?;
            // Pre-operation scope: both operands' entities, so an operand
            // entity the boolean consumed without a record (the GFA does not
            // record face deletions) severs instead of resolving to a retired
            // handle.
            let pending = begin_scoped(topo, boolean_kind(op), &[solid_a, solid_b])?;
            let drops = gfa::SectionDropScope::enter();
            let gate_op = match op {
                BooleanOp::Fuse => crate::boolean::BooleanOp::Fuse,
                BooleanOp::Cut => crate::boolean::BooleanOp::Cut,
                BooleanOp::Intersect => crate::boolean::BooleanOp::Intersect,
            };
            let (solid, evolution) = gfa::boolean_with_entity_evolution(topo, op, solid_a, solid_b)
                .map_err(|error| {
                    crate::boolean::empty_proof::empty_or_error(
                        topo, gate_op, solid_a, solid_b, error, &drops,
                    )
                })?;
            crate::boolean::require_exact_boolean_result(
                topo, gate_op, solid_a, solid_b, solid, &drops,
            )?;
            let draft = draft_from_entity_evolution(&evolution);
            let op = topo.journal_record_evolution(pending, draft)?;
            Ok(JournaledBoolean { solid, op })
        })
    })
}

/// Runs a journaled exact boolean using the operations-layer boolean enum.
///
/// This is the public-facade adapter for [`boolean_journaled`]. The journal
/// implementation predates the operations-layer enum and retains its lower
/// layer entry point for existing callers; new top-level consumers should not
/// need a direct `remus-algo` dependency just to select an operation.
///
/// # Errors
///
/// Returns [`OperationsError`] under the same conditions as
/// [`boolean_journaled`].
pub fn boolean_journaled_with_operation(
    topo: &mut Topology,
    op: crate::boolean::BooleanOp,
    solid_a: SolidId,
    solid_b: SolidId,
) -> Result<JournaledBoolean, OperationsError> {
    let op = match op {
        crate::boolean::BooleanOp::Fuse => BooleanOp::Fuse,
        crate::boolean::BooleanOp::Cut => BooleanOp::Cut,
        crate::boolean::BooleanOp::Intersect => BooleanOp::Intersect,
    };
    boolean_journaled(topo, op, solid_a, solid_b)
}

/// Converts an Issue-12 [`EntityEvolution`] into a journal draft.
///
/// Event mapping, claim for claim:
/// - face `(out, Some(src))` → `Modified` (the result face is a piece of
///   the input face);
/// - face `(out, None)` → `Generated` with no named sources (the GFA's
///   construction-derived claim that the face was synthesised);
/// - edge events map directly (`Generated` names the generating faces the
///   store could translate);
/// - vertex `Created` → `Generated` with no named sources (existence is
///   construction-derived; the generating interference is not yet
///   recorded).
#[must_use]
pub fn draft_from_entity_evolution(evolution: &EntityEvolution) -> EvolutionDraft {
    let mut draft = EvolutionDraft::construction();
    for &(out, src) in &evolution.faces {
        let event = src.map_or(
            EventDraft::Generated {
                sources: Vec::new(),
            },
            |src| EventDraft::Modified {
                from: EntityKey::face(src),
            },
        );
        draft.push(EntityKey::face(out), event);
    }
    for (out, event) in &evolution.edges {
        let event = match event {
            EdgeEvent::Preserved(src) => EventDraft::Preserved {
                from: EntityKey::edge(*src),
            },
            EdgeEvent::Modified(src) => EventDraft::Modified {
                from: EntityKey::edge(*src),
            },
            EdgeEvent::Generated { face_a, face_b } => EventDraft::Generated {
                sources: [*face_a, *face_b]
                    .into_iter()
                    .flatten()
                    .map(EntityKey::face)
                    .collect(),
            },
            EdgeEvent::Unresolved => EventDraft::Unresolved {
                candidates: Vec::new(),
            },
        };
        draft.push(EntityKey::edge(*out), event);
    }
    for (out, event) in &evolution.vertices {
        let event = match event {
            VertexEvent::Preserved(src) => EventDraft::Preserved {
                from: EntityKey::vertex(*src),
            },
            VertexEvent::Created => EventDraft::Generated {
                sources: Vec::new(),
            },
        };
        draft.push(EntityKey::vertex(*out), event);
    }
    draft
}

/// Journals an operation's face evolution from its [`EvolutionMap`].
///
/// This is the generic ingestion for every operation that reports face
/// evolution — v2 blends, pattern instances, boolean face maps. The entry
/// is faces-only: it claims nothing about edges and vertices, so
/// references to them do not resolve across this operation (fail closed,
/// never implicit preservation).
///
/// Mapping, claim for claim:
/// - an output under exactly one input's `modified` list → `Modified`;
/// - an output under several inputs' `modified` lists (a same-domain
///   merge) → `Merged` naming all of them;
/// - `generated` outputs → `Generated` naming their source inputs;
/// - `deleted` inputs → `Deleted`;
/// - `unresolved` outputs → `Unresolved` with their candidate inputs.
///
/// The entry's origin mirrors [`EvolutionMap::origin`]: a geometry-derived
/// map journals as inference, and a resolver must surface that to callers.
///
/// `result_solids` declares the post-operation half of the entry's scope:
/// every entity of those solids. With the pre-operation half captured by
/// [`begin_scoped`], the entry's scope covers everything the operation may
/// have touched, so its edges and vertices sever honestly while other
/// solids' entities carry through.
///
/// # Errors
///
/// Returns [`OperationsError`] if the map makes conflicting claims about
/// one face (e.g. an output listed as both modified and generated), or if
/// a result solid's topology tree contains an invalid handle; nothing is
/// recorded.
pub fn record_face_evolution(
    topo: &mut Topology,
    pending: PendingOp,
    map: &EvolutionMap,
    result_solids: &[SolidId],
) -> Result<OpId, OperationsError> {
    record_entity_evolution(topo, pending, map, result_solids, &[])
}

fn record_entity_evolution(
    topo: &mut Topology,
    pending: PendingOp,
    map: &EvolutionMap,
    result_solids: &[SolidId],
    boundary_pairs: &[(EntityKey, EntityKey)],
) -> Result<OpId, OperationsError> {
    record_entity_evolution_with_outputs(topo, pending, map, result_solids, boundary_pairs, &[])
}

fn record_entity_evolution_with_outputs(
    topo: &mut Topology,
    pending: PendingOp,
    map: &EvolutionMap,
    result_solids: &[SolidId],
    boundary_pairs: &[(EntityKey, EntityKey)],
    additional_outputs: &[(EntityKey, EventDraft)],
) -> Result<OpId, OperationsError> {
    use std::collections::BTreeMap;

    let mut draft = if map.origin.is_exact() {
        EvolutionDraft::construction()
    } else {
        EvolutionDraft::geometry()
    };
    for &solid in result_solids {
        draft.add_scope(solid_entity_keys(topo, solid)?);
    }

    // Group by output so a same-domain merge (one output claimed by several
    // inputs) becomes one `Merged` event rather than duplicate claims.
    let mut modified_by_output: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (&input, outputs) in &map.modified {
        for &output in outputs {
            modified_by_output.entry(output).or_default().push(input);
        }
    }
    for (output, mut inputs) in modified_by_output {
        inputs.compact_sort_unstable();
        let event = match inputs.as_slice() {
            [single] => EventDraft::Modified {
                from: EntityKey::face(*single),
            },
            _ => EventDraft::Merged {
                from: inputs.into_iter().map(EntityKey::face).collect(),
            },
        };
        draft.push(EntityKey::face(output), event);
    }

    let mut generated_by_output: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (&input, outputs) in &map.generated {
        for &output in outputs {
            generated_by_output.entry(output).or_default().push(input);
        }
    }
    for (output, mut inputs) in generated_by_output {
        inputs.compact_sort_unstable();
        draft.push(
            EntityKey::face(output),
            EventDraft::Generated {
                sources: inputs.into_iter().map(EntityKey::face).collect(),
            },
        );
    }

    let mut deleted: Vec<usize> = map.deleted.iter().copied().collect();
    deleted.compact_sort_unstable();
    for input in deleted {
        draft.push(EntityKey::face(input), EventDraft::Deleted);
    }

    for (&output, candidates) in &map.unresolved {
        draft.push(
            EntityKey::face(output),
            EventDraft::Unresolved {
                candidates: candidates.iter().map(|&c| EntityKey::face(c)).collect(),
            },
        );
    }

    let mut boundary_sources: BTreeMap<EntityKey, Vec<EntityKey>> = BTreeMap::new();
    for &(source, target) in boundary_pairs {
        boundary_sources.entry(target).or_default().push(source);
    }
    for (target, mut sources) in boundary_sources {
        sources.compact_sort_unstable();
        sources.dedup();
        let event = match sources.as_slice() {
            [source] => EventDraft::Modified { from: *source },
            _ => EventDraft::Merged { from: sources },
        };
        draft.push(target, event);
    }

    for (target, event) in additional_outputs {
        draft.push(*target, event.clone());
    }

    Ok(topo.journal_record_evolution(pending, draft)?)
}

/// A journaled blend's result: the blend outcome, its journal entry,
/// and the face-evolution map the entry recorded.
pub struct JournaledBlend {
    /// The blend outcome (result solid, per-edge failures, partiality).
    pub result: remus_blend::BlendResult,
    /// The journal entry recording the blend's face evolution.
    pub op: OpId,
    /// The recorded face-evolution map.
    pub map: EvolutionMap,
}

/// Runs a v2 fillet and journals its face evolution as one entry
/// (kind `fillet`).
///
/// The entry scope is the solid's full pre- and post-operation entity
/// set, so edge and vertex references across the fillet sever honestly
/// while face claims carry.
///
/// The whole call is transactional: if the blend fails, or the journal
/// refuses the recorded draft, the topology AND the journal roll back to
/// their pre-call state — a `fillet_journaled` error never leaves a
/// half-journaled blend behind.
///
/// # Errors
///
/// Returns [`OperationsError`] if the fillet or the recording fails.
pub fn fillet_journaled(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[remus_topology::EdgeId],
    radius: f64,
) -> Result<JournaledBlend, OperationsError> {
    let selection = crate::query::normalize_fillet_selection_with_skips(topo, solid, edges)?;
    let edges = selection.kept;
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = begin_scoped(topo, "fillet", &[solid])?;
        let (mut result, map) =
            crate::blend_ops::fillet_with_evolution(topo, solid, &edges, radius)?;
        result.skipped.clone_from(&selection.skipped);
        let op = record_face_evolution(topo, pending, &map, &[result.solid])?;
        Ok(JournaledBlend { result, op, map })
    })
}

/// Runs a v2 chamfer and journals its face evolution as one entry
/// (kind `chamfer`); see [`fillet_journaled`].
///
/// # Errors
///
/// Returns [`OperationsError`] if the chamfer or the recording fails.
pub fn chamfer_journaled(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[remus_topology::EdgeId],
    d1: f64,
    d2: f64,
) -> Result<JournaledBlend, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = begin_scoped(topo, "chamfer", &[solid])?;
        let (result, map) = crate::blend_ops::chamfer_with_evolution(topo, solid, edges, d1, d2)?;
        let op = record_face_evolution(topo, pending, &map, &[result.solid])?;
        Ok(JournaledBlend { result, op, map })
    })
}

/// A journaled pattern's result.
#[derive(Debug)]
pub struct JournaledPattern {
    /// The compound of pattern instances.
    pub compound: remus_topology::CompoundId,
    /// The journal entry recording per-instance face provenance.
    pub op: OpId,
    /// The recorded face-evolution map.
    pub map: EvolutionMap,
}

/// Runs a linear pattern and journals its construction-derived
/// per-instance face/edge/vertex provenance as one entry (kind
/// `linear_pattern`), scoped over the original solid and every instance.
///
/// Faces keep the legacy [`EvolutionMap`] contract (original faces
/// modified-into-themselves, copies generated from their source face).
/// Edges and vertices ride the same copy-time correspondence: the original
/// instance's boundary entities are modified-into-themselves and each copy's
/// boundary entities are generated from their source edge/vertex — by
/// construction from [`copy`](crate::copy) maps, never by coordinate or
/// centroid matching. No `Preserved` claim is made for moved copies, and
/// every subject journals under its own [`EntityKey`] kind, so a face index
/// never collides with an edge or vertex sharing its number.
///
/// # Errors
///
/// Returns [`OperationsError`] if the pattern or recording fails; topology and
/// history roll back together, including unpublished mutation gaps.
pub fn linear_pattern_journaled(
    topo: &mut Topology,
    solid: SolidId,
    direction: remus_math::vec::Vec3,
    spacing: f64,
    count: usize,
) -> Result<JournaledPattern, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = begin_scoped(topo, "linear_pattern", &[solid])?;
        let (compound, history) = crate::pattern::linear_pattern_with_entity_history(
            topo, solid, direction, spacing, count,
        )?;
        finish_pattern(topo, pending, compound, history)
    })
}

// Keep this inside the originating transaction so geometry and all
// correspondence drafts are committed or rolled back as a unit.
fn finish_pattern(
    topo: &mut Topology,
    pending: PendingOp,
    compound: remus_topology::CompoundId,
    history: crate::pattern::PatternEntityHistory,
) -> Result<JournaledPattern, OperationsError> {
    let members = topo.compound(compound)?.solids().to_vec();
    // Original-instance boundaries: modified-into-themselves, mirroring
    // the face map. Copies: generated from their copy-time source.
    let mut boundary_pairs =
        Vec::with_capacity(history.source_edges.len() + history.source_vertices.len());
    for &src in &history.source_edges {
        let key = EntityKey::edge(src);
        boundary_pairs.push((key, key));
    }
    for &src in &history.source_vertices {
        let key = EntityKey::vertex(src);
        boundary_pairs.push((key, key));
    }
    let mut additional =
        Vec::with_capacity(history.edge_copies.len() + history.vertex_copies.len());
    for &(src, dst) in &history.edge_copies {
        additional.push((
            EntityKey::edge(dst),
            EventDraft::Generated {
                sources: vec![EntityKey::edge(src)],
            },
        ));
    }
    for &(src, dst) in &history.vertex_copies {
        additional.push((
            EntityKey::vertex(dst),
            EventDraft::Generated {
                sources: vec![EntityKey::vertex(src)],
            },
        ));
    }
    additional.compact_sort_unstable_by_key(|(subject, _)| *subject);
    let op = record_entity_evolution_with_outputs(
        topo,
        pending,
        &history.map,
        &members,
        &boundary_pairs,
        &additional,
    )?;
    Ok(JournaledPattern {
        compound,
        op,
        map: history.map,
    })
}

/// Runs a circular pattern and journals its construction-derived
/// per-instance face/edge/vertex provenance as one entry (kind
/// `circular_pattern`), scoped over the original solid and every instance.
///
/// Faces keep the legacy [`EvolutionMap`] contract (original faces
/// modified-into-themselves, copies generated from their source face).
/// Edges and vertices ride the same copy-time correspondence: the original
/// instance's boundary entities are modified-into-themselves and each copy's
/// boundary entities are generated from their source edge/vertex — by
/// construction from [`copy`](crate::copy) maps, never by coordinate or
/// centroid matching. No `Preserved` claim is made for moved copies, and
/// every subject journals under its own [`EntityKey`] kind, so a face index
/// never collides with an edge or vertex sharing its number.
///
/// The axis remains the origin-based axis-direction contract of
/// [`crate::pattern::circular_pattern`]; no arbitrary axis origin is
/// introduced.
///
/// # Errors
///
/// Returns [`OperationsError`] if the pattern or recording fails; topology and
/// history roll back together, including unpublished mutation gaps.
pub fn circular_pattern_journaled(
    topo: &mut Topology,
    solid: SolidId,
    axis_direction: remus_math::vec::Vec3,
    count: usize,
) -> Result<JournaledPattern, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = begin_scoped(topo, "circular_pattern", &[solid])?;
        let (compound, history) = crate::pattern::circular_pattern_with_entity_history(
            topo,
            solid,
            axis_direction,
            count,
        )?;
        finish_pattern(topo, pending, compound, history)
    })
}

/// Runs a grid pattern and journals its construction-derived
/// per-instance face/edge/vertex provenance as one entry (kind
/// `grid_pattern`), scoped over the original solid and every instance.
///
/// Faces keep the legacy [`EvolutionMap`] contract (original faces
/// modified-into-themselves, copies generated from their source face).
/// Edges and vertices ride the same copy-time correspondence: the original
/// instance's boundary entities are modified-into-themselves and each copy's
/// boundary entities are generated from their source edge/vertex — by
/// construction from [`copy`](crate::copy) maps, never by coordinate or
/// centroid matching. No `Preserved` claim is made for moved copies, and
/// every subject journals under its own [`EntityKey`] kind, so a face index
/// never collides with an edge or vertex sharing its number.
///
/// The grid placement contract is unchanged from
/// [`crate::pattern::grid_pattern`]: instance `(ix, iy)` sits at
/// `dx * spacing_x * ix + dy * spacing_y * iy` from the source, members are
/// ordered `iy`-outer/`ix`-inner with the source first, and touching
/// instances remain supported while material overlap refuses.
///
/// # Errors
///
/// Returns [`OperationsError`] if the pattern or recording fails; topology and
/// history roll back together, including unpublished mutation gaps.
#[allow(clippy::too_many_arguments)]
pub fn grid_pattern_journaled(
    topo: &mut Topology,
    solid: SolidId,
    dir_x: remus_math::vec::Vec3,
    dir_y: remus_math::vec::Vec3,
    spacing_x: f64,
    spacing_y: f64,
    count_x: usize,
    count_y: usize,
) -> Result<JournaledPattern, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = begin_scoped(topo, "grid_pattern", &[solid])?;
        let (compound, history) = crate::pattern::grid_pattern_with_entity_history(
            topo, solid, dir_x, dir_y, spacing_x, spacing_y, count_x, count_y,
        )?;
        finish_pattern(topo, pending, compound, history)
    })
}

/// How a journaled wall or blend resize reached its result.
///
/// A consumer that persisted names under one route's history can tell the
/// routes apart: a group edit's member identities come from the group's
/// records and its support incidence (`blend_cluster::edit`), a local
/// edit's from the faces it rebuilt in place.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ResizeRoute {
    /// The face was rebuilt in place and its neighbours re-limited.
    Local,
    /// The face's blend group was removed to sharp, the sharp body edited
    /// and the group rebuilt.
    Group,
}

impl ResizeRoute {
    /// The route's name on the WASM boundary (`"local"` or `"group"`).
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Local => "local",
            Self::Group => "group",
        }
    }
}

/// A journaled single-solid operation's result.
#[derive(Debug)]
pub struct JournaledSolidOp {
    /// The result solid.
    pub solid: SolidId,
    /// The journal entry recording the operation's face evolution.
    pub op: OpId,
    /// The recorded face-evolution map.
    pub map: EvolutionMap,
}

/// Runs an offset and journals its construction-derived face, edge and
/// vertex evolution as one entry (kind `offset`).
///
/// This is [`offset_journaled_with_entities`] without the boundary claims
/// and completeness report in the return value; the journal entry is the
/// same, so edge and vertex references resolve across the offset (or fail
/// closed on its typed unresolved records) instead of severing.
///
/// The whole call is transactional: a failed offset, postcondition, or
/// journal recording restores both topology and history.
///
/// # Errors
///
/// Returns [`OperationsError`] if the offset or recording fails.
pub fn offset_journaled(
    topo: &mut Topology,
    solid: SolidId,
    distance: f64,
) -> Result<JournaledSolidOp, OperationsError> {
    let journaled = offset_journaled_with_entities(topo, solid, distance)?;
    Ok(JournaledSolidOp {
        solid: journaled.solid,
        op: journaled.op,
        map: journaled.map,
    })
}

/// A journaled operation's result with result-aware face, edge and vertex
/// history.
#[derive(Debug, Clone)]
pub struct JournaledEntityOp {
    /// The result solid.
    pub solid: SolidId,
    /// The journal entry recording the operation's evolution.
    pub op: OpId,
    /// The recorded face-evolution map.
    pub map: EvolutionMap,
    /// The recorded edge and vertex claims, with typed unresolved reasons
    /// (the journal keeps the candidates; the reasons live here).
    pub boundary: crate::boundary_evolution::BoundaryEvolution,
    /// `map` and `boundary` compared against every result entity; always
    /// accounted when returned.
    pub completeness: crate::boundary_evolution::EntityCompletenessReport,
}

/// Runs an offset and journals face, edge and vertex evolution, returning
/// the claims and their result-aware completeness (kind `offset`).
///
/// Every result face, edge and vertex is recorded as modified, generated
/// or unresolved; see
/// [`offset_solid_v2_with_entity_evolution`](crate::offset_v2::offset_solid_v2_with_entity_evolution).
///
/// # Errors
///
/// Returns [`OperationsError`] if the offset, its completeness check, or
/// the recording fails; topology and history roll back together.
pub fn offset_journaled_with_entities(
    topo: &mut Topology,
    solid: SolidId,
    distance: f64,
) -> Result<JournaledEntityOp, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = begin_scoped(topo, "offset", &[solid])?;
        let result =
            crate::offset_v2::offset_solid_v2_with_entity_evolution(topo, solid, distance)?;
        let op = record_entity_evolution_with_outputs(
            topo,
            pending,
            &result.faces,
            &[result.solid],
            &[],
            &result.boundary.journal_events(),
        )?;
        Ok(JournaledEntityOp {
            solid: result.solid,
            op,
            map: result.faces,
            boundary: result.boundary,
            completeness: result.completeness,
        })
    })
}

/// Every entity of a profile face as journal entity keys: the face itself,
/// every edge of its outer and inner wires, and their endpoint vertices.
///
/// This is the pre-operation half of an extrusion entry's scope: the
/// profile survives the operation, so its entities need lineage claims
/// (the caps' `modified` split, the shared boundary's self claims) rather
/// than the severing an unclaimed in-scope entity would get.
///
/// # Errors
///
/// Returns [`OperationsError`] if the face's topology tree contains an
/// invalid handle.
pub fn profile_entity_keys(
    topo: &Topology,
    face: FaceId,
) -> Result<Vec<EntityKey>, OperationsError> {
    let data = topo.face(face)?;
    let mut keys = vec![EntityKey::face(face.index())];
    let mut wires = vec![data.outer_wire()];
    wires.extend(data.inner_wires().iter().copied());
    for wire_id in wires {
        for oriented in topo.wire(wire_id)?.edges() {
            let edge_id = oriented.edge();
            keys.push(EntityKey::edge(edge_id.index()));
            let edge = topo.edge(edge_id)?;
            keys.push(EntityKey::vertex(edge.start().index()));
            keys.push(EntityKey::vertex(edge.end().index()));
        }
    }
    // Corner vertices repeat around the wire; the journal refuses duplicate
    // subjects, so the scope carries each entity once.
    keys.compact_sort_unstable();
    keys.dedup();
    Ok(keys)
}

/// Runs an extrusion and journals its construction-derived face, edge and
/// vertex evolution as one entry (kind `extrude`), scoped over the profile
/// face and the result solid.
///
/// Faces keep the [`extrude_with_entity_evolution`](crate::extrude::extrude_with_entity_evolution)
/// contract (both caps `modified` from the profile, every side wall
/// `generated` from it). Edges and vertices ride the same construction
/// record: shared boundary entities are `modified` into themselves, split
/// pieces and translated copies name their exact source, and longitudinal
/// edges name the profile face they were built from — by construction from
/// the builder's source identities, never by coordinate or centroid
/// matching. Nothing is deleted and nothing is left unresolved on the
/// qualified profile classes.
///
/// The whole call is transactional: a failed extrusion, postcondition, or
/// journal recording restores both topology and history, including
/// unpublished mutation gaps.
///
/// # Errors
///
/// Returns [`OperationsError`] if the extrusion, its completeness check, or
/// the recording fails.
pub fn extrude_journaled(
    topo: &mut Topology,
    face: FaceId,
    direction: remus_math::vec::Vec3,
    distance: f64,
) -> Result<JournaledEntityOp, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        // Validate the profile before opening the scope, so a retired face
        // cannot publish a barrier or consume an operation ID.
        let scope = profile_entity_keys(topo, face)?;
        let mut pending = topo.journal_begin("extrude");
        pending.add_scope(scope);
        let result =
            crate::extrude::extrude_with_entity_evolution(topo, face, direction, distance)?;
        let op = record_entity_evolution_with_outputs(
            topo,
            pending,
            &result.faces,
            &[result.solid],
            &[],
            &result.boundary.journal_events(),
        )?;
        Ok(JournaledEntityOp {
            solid: result.solid,
            op,
            map: result.faces,
            boundary: result.boundary,
            completeness: result.completeness,
        })
    })
}

/// Revolve a qualified full-turn analytic radial profile and journal every
/// result face, edge and vertex from the builder's construction record.
///
/// The scope includes the source profile and every output entity. Refusal
/// restores topology and unpublished journal state atomically. See
/// [`crate::revolve::revolve_with_entity_evolution`] for the bounded domain.
///
/// # Errors
///
/// Returns the qualified revolution, validation, completeness or journal error.
pub fn revolve_journaled(
    topo: &mut Topology,
    face: FaceId,
    axis_origin: remus_math::vec::Point3,
    axis_direction: remus_math::vec::Vec3,
    angle_radians: f64,
) -> Result<JournaledEntityOp, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let scope = profile_entity_keys(topo, face)?;
        let mut pending = topo.journal_begin("revolve");
        pending.add_scope(scope);
        let result = crate::revolve::revolve_with_entity_evolution(
            topo,
            face,
            axis_origin,
            axis_direction,
            angle_radians,
        )?;
        let op = record_entity_evolution_with_outputs(
            topo,
            pending,
            &result.faces,
            &[result.solid],
            &[],
            &result.boundary.journal_events(),
        )?;
        Ok(JournaledEntityOp {
            solid: result.solid,
            op,
            map: result.faces,
            boundary: result.boundary,
            completeness: result.completeness,
        })
    })
}

/// Moves a supported face selection and journals its construction-derived
/// face evolution as one entry (kind `move_faces`).
///
/// Topology-preserving planar
/// and coaxial bore moves also record their exact edge and vertex maps.
/// Blend-aware moves remain faces-only and sever unrecorded boundary references.
///
/// The whole call is transactional: failed geometry, postconditions, or
/// journal recording restore both topology and history.
///
/// # Errors
///
/// Returns [`OperationsError`] if the move or recording fails.
pub fn move_faces_journaled(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[remus_topology::FaceId],
    distance: f64,
) -> Result<JournaledSolidOp, OperationsError> {
    let _total = crate::performance::span("move_faces.journaled");
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = crate::performance::timed("move_faces.journal_scope", || {
            begin_scoped(topo, "move_faces", &[solid])
        })?;
        let edit =
            crate::push_pull::move_faces_with_entity_evolution(topo, solid, faces, distance)?;
        record_face_move(topo, pending, edit)
    })
}

/// [`move_faces_journaled`] with explicit caller `options`
/// ([`crate::push_pull::MoveFacesOptions`]), for example to read a
/// history-free rim band as a chamfer or a draft.
///
/// # Errors
///
/// The refusals of [`move_faces_journaled`]; every failure restores
/// topology and history together.
pub fn move_faces_journaled_with_options(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[remus_topology::FaceId],
    distance: f64,
    options: crate::push_pull::MoveFacesOptions,
) -> Result<JournaledSolidOp, OperationsError> {
    crate::push_pull::with_move_options(options, || {
        move_faces_journaled(topo, solid, faces, distance)
    })
}

/// [`move_faces_journaled`] with explicit sampled-reconstruction permission.
///
/// Returns construction quality alongside the journaled result. Exact-only
/// callers pass `None`; every failure restores topology and journal together.
///
/// # Errors
/// Returns a geometry or history recording error.
pub fn move_faces_journaled_with_quality(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[remus_topology::FaceId],
    distance: f64,
    approximation: Option<crate::face_move_quality::FaceMoveApproximation>,
) -> Result<(JournaledSolidOp, crate::face_move_quality::FaceMoveQuality), OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = begin_scoped(topo, "move_faces", &[solid])?;
        let (edit, quality, rebuild) = crate::face_move_quality::edit_with_quality(
            topo,
            solid,
            faces,
            distance,
            approximation,
        )?;
        Ok((
            record_qualified_face_move(topo, pending, solid, edit, rebuild)?,
            quality,
        ))
    })
}

/// [`move_faces_journaled`] with the pre-operation scope already walked:
/// `scope` is [`solid_entity_keys`] of the source and `edit` the move.
pub(crate) fn move_faces_journaled_with_scope(
    topo: &mut Topology,
    scope: &[EntityKey],
    edit: impl FnOnce(&mut Topology) -> Result<crate::push_pull::DirectEditEvolution, OperationsError>,
) -> Result<JournaledSolidOp, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let mut pending = topo.journal_begin("move_faces");
        pending.add_scope(scope.to_vec());
        let edit = edit(topo)?;
        record_face_move(topo, pending, edit)
    })
}

pub(crate) fn record_face_move(
    topo: &mut Topology,
    pending: PendingOp,
    (result, boundary): crate::push_pull::DirectEditEvolution,
) -> Result<JournaledSolidOp, OperationsError> {
    let _record = crate::performance::span("move_faces.journal_record");
    let op = record_entity_evolution_with_outputs(
        topo,
        pending,
        &result.evolution,
        &[result.solid],
        &boundary.pairs,
        &boundary.events,
    )?;
    Ok(JournaledSolidOp {
        solid: result.solid,
        op,
        map: result.evolution,
    })
}

pub(crate) fn record_qualified_face_move(
    topo: &mut Topology,
    pending: PendingOp,
    source: SolidId,
    (result, pairs): crate::push_pull::DirectEditEvolution,
    rebuild: crate::face_move_quality::CapRebuild,
) -> Result<JournaledSolidOp, OperationsError> {
    // A cap rebuild's new boundaries take the builder's construction
    // ancestry, whatever the quality of the carriers it built.
    if rebuild == crate::face_move_quality::CapRebuild::No {
        return record_face_move(topo, pending, (result, pairs));
    }
    // The cap rebuild claims every result entity the pairs leave out
    // itself, so the pairs are all it reads.
    let outputs = crate::face_move_quality::boundary_outputs(topo, source, &result, &pairs)?;
    let op = record_entity_evolution_with_outputs(
        topo,
        pending,
        &result.evolution,
        &[result.solid],
        &pairs.pairs,
        &outputs,
    )?;
    Ok(JournaledSolidOp {
        solid: result.solid,
        op,
        map: result.evolution,
    })
}

/// Resizes a cylindrical wall with construction history where available.
///
/// Through a recognized blend group the history is construction-derived
/// when the group's own records name every rebuilt member, and explicitly
/// inferred face/boundary history otherwise.
///
/// Geometry validation and history recording form one transaction. Unsupported
/// or ambiguous construction lineage remains explicitly unresolved.
///
/// # Errors
///
/// Returns a geometry refusal or an error recording the construction history.
pub fn resize_cylindrical_face_journaled(
    topo: &mut Topology,
    solid: SolidId,
    face: remus_topology::FaceId,
    new_radius: f64,
) -> Result<JournaledSolidOp, OperationsError> {
    resize_cylindrical_face_journaled_routed(topo, solid, face, new_radius).map(|(op, _)| op)
}

/// [`resize_cylindrical_face_journaled`], also reporting the route taken.
///
/// # Errors
///
/// As [`resize_cylindrical_face_journaled`].
pub fn resize_cylindrical_face_journaled_routed(
    topo: &mut Topology,
    solid: SolidId,
    face: remus_topology::FaceId,
    new_radius: f64,
) -> Result<(JournaledSolidOp, ResizeRoute), OperationsError> {
    resize_cylindrical_face_journaled_with(topo, solid, face, new_radius, |topo| {
        crate::blend_cluster::resize_cylinder_through_group(topo, solid, face, new_radius)
    })
}

/// [`resize_cylindrical_face_journaled`] with its blend-group route supplied
/// by the caller (the unprepared route, or a prepared group edit's cached
/// one).
pub(crate) fn resize_cylindrical_face_journaled_with(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    new_radius: f64,
    group: impl FnOnce(
        &mut Topology,
    ) -> Result<Option<crate::blend_cluster::GroupEdit>, OperationsError>,
) -> Result<(JournaledSolidOp, ResizeRoute), OperationsError> {
    let refusal = match remus_topology::transaction::run_transacted(topo, |topo| {
        resize_cylindrical_face_local_journaled(topo, solid, face, new_radius)
    }) {
        Ok(result) => return Ok((result, ResizeRoute::Local)),
        Err(error) => error,
    };
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = begin_scoped(topo, "resize_cylindrical_face", &[solid])?;
        let Some(edit) = group(topo)? else {
            return Err(refusal);
        };
        record_group_edit(topo, pending, solid, edit.solid, edit.evolution)
    })
    .map(|op| (op, ResizeRoute::Group))
}

fn resize_cylindrical_face_local_journaled(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    new_radius: f64,
) -> Result<JournaledSolidOp, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = begin_scoped(topo, "resize_cylindrical_face", &[solid])?;
        let edit = crate::push_pull::resize_cylindrical_face_with_entity_evolution(
            topo, solid, face, new_radius,
        )?;
        record_cylinder_resize(topo, pending, solid, edit)
    })
}

/// Journals a local cylindrical resize of `source`: the face history, the
/// identity pairs, the route's explicit construction events and the cap
/// subdivisions inferred around them
/// ([`crate::push_pull::radius_subdivision_outputs`]), as one entry.
///
/// The explicit events follow the contract on
/// [`crate::push_pull::BoundaryClaims`] and are checked against the pairs
/// and the two solids before anything is recorded
/// ([`cylinder_resize_boundary_outputs`]); an inferred claim never
/// duplicates or contradicts an explicit one.
///
/// # Errors
///
/// A typed `EditRefused` when the claims conflict, or a recording error;
/// the caller's transaction restores topology and journal together.
pub(crate) fn record_cylinder_resize(
    topo: &mut Topology,
    pending: PendingOp,
    source: SolidId,
    (result, mut claims): crate::push_pull::DirectEditEvolution,
) -> Result<JournaledSolidOp, OperationsError> {
    let outputs = cylinder_resize_boundary_outputs(topo, source, &result, &mut claims)?;
    let op = record_entity_evolution_with_outputs(
        topo,
        pending,
        &result.evolution,
        &[result.solid],
        &claims.pairs,
        &outputs,
    )?;
    Ok(JournaledSolidOp {
        solid: result.solid,
        op,
        map: result.evolution,
    })
}

/// The boundary events a cylindrical resize records beside its identity
/// pairs: the explicit construction events, checked, then the inferred cap
/// subdivisions ([`crate::push_pull::radius_subdivision_outputs`]).
///
/// The two never meet: inference skips every source entity the claims
/// state (pair sources, identity inputs, deletions) and every result entity
/// they account for (pair targets, other subjects), so an inferred claim
/// can neither repeat nor contradict an explicit one or a pair.
///
/// Beside explicit events, each identity pair is held to the events'
/// contract as a `Modified` event on its target. Refused (`EditRefused`,
/// unproven, naming the first offending key) when a claim's subject is a
/// face, an event claims a pair's target, a key lies outside the source
/// (inputs, deleted subjects) or the result (other subjects), an identity
/// crosses kinds, or a deleted source also continues or is still in the
/// result. A subject claimed twice is refused by the journal
/// (`JournalDuplicateEvent`). Either way the caller's transaction restores
/// topology and journal together.
fn cylinder_resize_boundary_outputs(
    topo: &Topology,
    source: SolidId,
    result: &crate::push_pull::MoveFacesResult,
    claims: &mut crate::push_pull::BoundaryClaims,
) -> Result<Vec<(EntityKey, EventDraft)>, OperationsError> {
    // No construction events (every route today): the legacy entry, with no
    // extra walk of either solid.
    if !claims.events.is_empty() {
        check_explicit_claims(topo, source, result.solid, claims)?;
    }
    let mut outputs = crate::push_pull::radius_subdivision_outputs(
        topo,
        source,
        result.solid,
        &result.evolution,
        claims,
    )?;
    outputs.append(&mut claims.events);
    Ok(outputs)
}

/// Checks a resize's explicit events and the identity pairs beside them
/// against both solids; see [`cylinder_resize_boundary_outputs`]. The first
/// violation, in the order below, is the refusal.
fn check_explicit_claims(
    topo: &Topology,
    source: SolidId,
    result: SolidId,
    claims: &crate::push_pull::BoundaryClaims,
) -> Result<(), OperationsError> {
    use crate::push_pull::{FirstRefusal, has_key, sorted_keys};
    use remus_topology::journal::EntityKind::Face;
    let source_keys = sorted_keys(solid_entity_keys(topo, source)?);
    let result_keys = sorted_keys(solid_entity_keys(topo, result)?);
    let mut refusal = FirstRefusal::default();
    // An identity pair reads as a `Modified` event on its target, held to
    // the same contract: a boundary entity of the result, continuing a key
    // of the source of its own kind.
    let mut targets = Vec::new();
    let mut surviving = Vec::new();
    for index in 0..claims.len() {
        let claim = claims.claim(index);
        if claim.pair {
            targets.push(claim.subject);
        }
        if claim.continues {
            surviving.extend_from_slice(claim.inputs);
        }
    }
    let targets = sorted_keys(targets);
    let surviving = sorted_keys(surviving);
    for index in 0..claims.len() {
        let claim = claims.claim(index);
        let subject = claim.subject;
        refusal.note(subject.kind == Face, "claims a face", subject);
        if claim.deleted {
            refusal.note(
                !has_key(&source_keys, subject),
                "deletes outside the source",
                subject,
            );
            refusal.note(
                has_key(&result_keys, subject),
                "deletes a key still in the result",
                subject,
            );
            refusal.note(
                has_key(&surviving, subject),
                "deletes and continues",
                subject,
            );
        } else {
            refusal.note(
                !has_key(&result_keys, subject),
                "claims outside the result",
                subject,
            );
            refusal.note(
                !claim.pair && has_key(&targets, subject),
                "claims a pair target",
                subject,
            );
        }
        for &key in claim.inputs {
            refusal.note(
                claim.identity && key.kind != subject.kind,
                "states an identity across kinds",
                key,
            );
            refusal.note(
                !has_key(&source_keys, key),
                "derives from outside the source",
                key,
            );
        }
    }
    refusal.into_result()
}

/// Replaces a support surface with exact face, edge, and vertex history.
///
/// Every rebuilt entity records its construction source. Geometry,
/// postconditions, and journal recording form one transaction.
///
/// # Errors
///
/// Returns the same geometry refusals as [`crate::replace_surface::replace_surface`]
/// or an error if the construction history cannot be recorded.
pub fn replace_surface_journaled(
    topo: &mut Topology,
    solid: SolidId,
    face: remus_topology::FaceId,
    replacement: remus_topology::face::FaceSurface,
) -> Result<JournaledSolidOp, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = begin_scoped(topo, "replace_surface", &[solid])?;
        let source_faces = solid_faces(topo, solid)?;
        let result = crate::replace_surface::replace_surface_with_entity_map(
            topo,
            solid,
            face,
            replacement,
        )?;
        let boundary_pairs = crate::push_pull::boundary_entity_pairs(&result);
        let map = crate::push_pull::exact_face_evolution(
            topo,
            &source_faces,
            result.solid,
            result.face_map,
        )?;
        let op = record_entity_evolution(topo, pending, &map, &[result.solid], &boundary_pairs)?;
        Ok(JournaledSolidOp {
            solid: result.solid,
            op,
            map,
        })
    })
}

/// Resize a cylindrical blend with entity history, including recognized groups.
///
/// Positive radii preserve uniquely proven face, edge and vertex correspondence.
/// Zero removes the band with explicit merges and deletions. Multi-face regions
/// and ambiguous boundaries refuse atomically on the local route. A recognized
/// dependent group can instead rebuild: with construction history when the
/// group's own records name every rebuilt member, else with explicitly
/// inferred member history. Ambiguous boundary identities remain unresolved
/// in that journal entry.
///
/// # Errors
///
/// Returns the underlying resize error or refuses an unproven correspondence;
/// topology and unpublished journal history are restored together.
pub fn resize_blend_journaled(
    topo: &mut Topology,
    solid: SolidId,
    face: remus_topology::FaceId,
    expected_radius: f64,
    new_radius: f64,
) -> Result<JournaledSolidOp, OperationsError> {
    resize_blend_journaled_routed(topo, solid, face, expected_radius, new_radius).map(|(op, _)| op)
}

/// [`resize_blend_journaled`], also reporting the route taken.
///
/// # Errors
///
/// As [`resize_blend_journaled`].
pub fn resize_blend_journaled_routed(
    topo: &mut Topology,
    solid: SolidId,
    face: remus_topology::FaceId,
    expected_radius: f64,
    new_radius: f64,
) -> Result<(JournaledSolidOp, ResizeRoute), OperationsError> {
    resize_blend_journaled_with(topo, solid, face, expected_radius, new_radius, |topo| {
        crate::blend_cluster::resize_band_through_group(
            topo,
            solid,
            face,
            expected_radius,
            new_radius,
        )
    })
}

/// Keeps a prepared blend-group edit at `value` with its evolution entry.
///
/// Returns and records what [`resize_blend_journaled`] or
/// [`resize_cylindrical_face_journaled`] does for the prepared source, face
/// and `value`, with the group route served from the preparation under
/// every guard.
///
/// # Errors
///
/// A stale-source [`OperationsError::InvalidInput`], or exactly the
/// unprepared journaled call's refusal. Topology and history are unchanged
/// on every error.
pub fn commit_prepared_group_edit_journaled(
    topo: &mut Topology,
    prepared: &crate::blend_cluster::PreparedGroupEdit,
    value: f64,
) -> Result<JournaledSolidOp, OperationsError> {
    commit_prepared_group_edit_journaled_routed(topo, prepared, value).map(|(op, _)| op)
}

/// [`commit_prepared_group_edit_journaled`], also reporting the route taken.
///
/// # Errors
///
/// As [`commit_prepared_group_edit_journaled`].
pub fn commit_prepared_group_edit_journaled_routed(
    topo: &mut Topology,
    prepared: &crate::blend_cluster::PreparedGroupEdit,
    value: f64,
) -> Result<(JournaledSolidOp, ResizeRoute), OperationsError> {
    let _span = crate::performance::span("blend_group.commit");
    prepared.require_current(topo)?;
    let (solid, face) = (prepared.solid(), prepared.face());
    match prepared.kind() {
        crate::blend_cluster::GroupEditKind::BandRadius { expected_radius } => {
            resize_blend_journaled_with(topo, solid, face, expected_radius, value, |topo| {
                prepared.committed_band_route(topo, value)
            })
        }
        crate::blend_cluster::GroupEditKind::CylinderRadius { .. } => {
            resize_cylindrical_face_journaled_with(topo, solid, face, value, |topo| {
                prepared.committed_group_edit(topo, value)
            })
        }
    }
}

/// [`resize_blend_journaled`] with its blend-group route supplied by the
/// caller (the unprepared route, or a prepared group edit's cached one).
pub(crate) fn resize_blend_journaled_with(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    expected_radius: f64,
    new_radius: f64,
    group: impl FnOnce(
        &mut Topology,
    ) -> Result<Option<crate::resize_blend::ResizeBlendResult>, OperationsError>,
) -> Result<(JournaledSolidOp, ResizeRoute), OperationsError> {
    let refusal = match remus_topology::transaction::run_transacted(topo, |topo| {
        resize_blend_local_journaled(topo, solid, face, expected_radius, new_radius)
    }) {
        Ok(result) => return Ok((result, ResizeRoute::Local)),
        Err(error) => error,
    };
    if !crate::resize_blend::group_route_applies(&refusal)
        || new_radius <= remus_math::tolerance::Tolerance::new().linear
    {
        return Err(refusal);
    }
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = begin_scoped(topo, "resize_blend", &[solid])?;
        let Some(edit) = group(topo)? else {
            return Err(refusal);
        };
        record_group_edit(topo, pending, solid, edit.solid, edit.evolution)
    })
    .map(|op| (op, ResizeRoute::Group))
}

// A group edit's face map is construction-derived when its records name
// every rebuilt member, and otherwise infers member identities from
// qualified carriers and support incidence (`blend_cluster::edit`). Boundary
// claims inherit the map's provenance; ambiguous incidence is recorded
// explicitly instead of inventing an edge identity.
fn record_group_edit(
    topo: &mut Topology,
    pending: PendingOp,
    source: SolidId,
    result: SolidId,
    map: EvolutionMap,
) -> Result<JournaledSolidOp, OperationsError> {
    let source_incidence = crate::boundary_evolution::SourceIncidence::capture(topo, source)?;
    let boundary = crate::boundary_evolution::induce_boundary_evolution(
        topo,
        &source_incidence,
        &map,
        result,
    )?;
    let mut events = boundary.journal_events();
    // A changed corner contact can consume an old edge while preserving both
    // adjacent faces. Record that deletion when its mapped incidence no
    // longer exists, rather than leaving a source reference unexplained.
    let result_edges = remus_topology::explorer::edge_to_face_map(topo, result)?;
    let mut result_incidence: Vec<Vec<usize>> = result_edges
        .values()
        .map(|faces| {
            let mut indices: Vec<_> = faces.iter().map(|f| f.index()).collect();
            indices.compact_sort_unstable();
            indices
        })
        .collect();
    result_incidence.compact_sort_unstable();
    for (edge, faces) in remus_topology::explorer::edge_to_face_map(topo, source)? {
        let Some(mut images) = faces
            .iter()
            .map(|face| {
                let [image] = map.modified.get(&face.index())?.as_slice() else {
                    return None;
                };
                Some(*image)
            })
            .collect::<Option<Vec<_>>>()
        else {
            continue;
        };
        images.compact_sort_unstable();
        if result_incidence.binary_search(&images).is_err() {
            events.push((EntityKey::edge(edge), EventDraft::Deleted));
        }
    }
    let op = record_entity_evolution_with_outputs(topo, pending, &map, &[result], &[], &events)?;
    Ok(JournaledSolidOp {
        solid: result,
        op,
        map,
    })
}

fn resize_blend_local_journaled(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    expected_radius: f64,
    new_radius: f64,
) -> Result<JournaledSolidOp, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = begin_scoped(topo, "resize_blend", &[solid])?;
        let (result, history) = crate::resize_blend::resize_blend_with_entity_evolution(
            topo,
            solid,
            face,
            expected_radius,
            new_radius,
        )?;
        let mut pairs = Vec::new();
        let mut deleted = Vec::new();
        for (source, target) in history {
            match target {
                Some(target) => pairs.push((source, target)),
                None => deleted.push((source, EventDraft::Deleted)),
            }
        }
        deleted.compact_sort_unstable_by_key(|(source, _)| *source);
        let op = record_entity_evolution_with_outputs(
            topo,
            pending,
            &result.evolution,
            &[result.solid],
            &pairs,
            &deleted,
        )?;
        Ok(JournaledSolidOp {
            solid: result.solid,
            op,
            map: result.evolution,
        })
    })
}

/// Remove an explicitly selected blend group with construction-derived history.
///
/// Recognized connected bands and their corner patches are reconstructed in one
/// operation. Every surviving boundary is mapped and consumed boundaries are
/// deleted; an unsupported wound or incomplete history rolls back the topology
/// and unpublished journal together.
///
/// # Errors
///
/// Returns the removal or history-validation error without publishing a result.
pub fn remove_blends_journaled(
    topo: &mut Topology,
    solid: SolidId,
    seeds: &[remus_topology::FaceId],
) -> Result<JournaledSolidOp, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = begin_scoped(topo, "remove_blends", &[solid])?;
        let result = crate::remove_blends::remove_blends(topo, solid, seeds)?;
        let mut pairs = Vec::new();
        let mut deleted = Vec::new();
        for (source, target) in result.boundary_history {
            match target {
                Some(target) => pairs.push((source, target)),
                None => deleted.push((source, EventDraft::Deleted)),
            }
        }
        deleted.compact_sort_unstable_by_key(|(source, _)| *source);
        let op = record_entity_evolution_with_outputs(
            topo,
            pending,
            &result.evolution,
            &[result.solid],
            &pairs,
            &deleted,
        )?;
        Ok(JournaledSolidOp {
            solid: result.solid,
            op,
            map: result.evolution,
        })
    })
}

/// Applies a planar draft with construction-derived face and boundary history.
///
/// Geometry and journal recording form one transaction. Boundary identities
/// require a total one-to-one face map and a unique incidence correspondence,
/// including every outer and inner wire. Ambiguous boundaries remain unresolved.
///
/// # Errors
///
/// Returns the geometry refusals of [`crate::draft::draft`] or an error recording
/// the construction history; either failure restores topology and history.
pub fn draft_journaled(
    topo: &mut Topology,
    solid: SolidId,
    draft_faces: &[remus_topology::FaceId],
    pull_direction: remus_math::vec::Vec3,
    neutral_point: remus_math::vec::Point3,
    angle_radians: f64,
) -> Result<JournaledSolidOp, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = begin_scoped(topo, "draft", &[solid])?;
        let (result, map) = crate::draft::draft_with_evolution(
            topo,
            solid,
            draft_faces,
            pull_direction,
            neutral_point,
            angle_radians,
        )?;
        let face_map = crate::boundary_evolution::modified_face_map(topo, &map);
        let pairs = match face_map {
            Some(face_map) if map.origin.is_exact() && map.is_complete() => {
                crate::resize_blend::construction_boundary_pairs(topo, solid, result, &face_map)?
            }
            _ => Vec::new(),
        };
        let op = record_entity_evolution(topo, pending, &map, &[result], &pairs)?;
        Ok(JournaledSolidOp {
            solid: result,
            op,
            map,
        })
    })
}

/// Runs a defeature and journals its construction-derived history.
///
/// Capping heals retain copied boundary identities and record consumed boundaries
/// as deleted. Reconstructed boundaries without construction maps remain unresolved.
///
/// # Errors
///
/// Returns [`OperationsError`] if the defeature or recording fails; both topology
/// and journal state are restored.
pub fn defeature_journaled(
    topo: &mut Topology,
    solid: SolidId,
    faces_to_remove: &[remus_topology::FaceId],
) -> Result<JournaledSolidOp, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = begin_scoped(topo, "defeature", &[solid])?;
        let (result, map) = crate::defeature::defeature_with_history(topo, solid, faces_to_remove)?;
        let mut pairs = Vec::new();
        let mut deleted = Vec::new();
        for (source, target) in result.boundary_history.into_iter().flatten() {
            match target {
                Some(target) => pairs.push((source, target)),
                None => deleted.push((source, EventDraft::Deleted)),
            }
        }
        deleted.compact_sort_unstable_by_key(|(source, _)| *source);
        let op = record_entity_evolution_with_outputs(
            topo,
            pending,
            &map,
            &[result.solid],
            &pairs,
            &deleted,
        )?;
        Ok(JournaledSolidOp {
            solid: result.solid,
            op,
            map,
        })
    })
}

/// A journaled face-set delete's result.
#[derive(Debug)]
pub struct JournaledDeleteFaces {
    /// The result solid; the source solid stays in the arena.
    pub solid: SolidId,
    /// The journal entry recording the delete's face, edge and vertex
    /// evolution.
    pub op: OpId,
    /// The recorded face-evolution map.
    pub map: EvolutionMap,
    /// The route that built the result.
    pub route: crate::delete_faces::DeleteRoute,
    /// What the independent witness made of a closure result.
    pub witness: crate::delete_faces::WitnessVerdict,
}

/// Delete a set of faces ([`crate::delete_faces::delete_faces`]) and journal
/// its construction-derived face, edge and vertex history as one entry
/// (kind `delete_faces`).
///
/// Kept faces are recorded `modified` (faces merged across the gap as one
/// `merged` output), deleted faces `deleted`, and every source edge and
/// vertex either carried to the result entity it became or `deleted`.
///
/// # Errors
///
/// The delete's typed refusal ([`crate::delete_faces::DeleteFacesError`]) or
/// a history error; topology and unpublished journal history are restored
/// together.
pub fn delete_faces_journaled(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
) -> Result<JournaledDeleteFaces, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = begin_scoped(topo, "delete_faces", &[solid])?;
        let result = crate::delete_faces::delete_faces(topo, solid, faces)?;
        let (pairs, deleted) = split_boundary_history(result.boundary_history);
        let op = record_entity_evolution_with_outputs(
            topo,
            pending,
            &result.evolution,
            &[result.solid],
            &pairs,
            &deleted,
        )?;
        Ok(JournaledDeleteFaces {
            solid: result.solid,
            op,
            map: result.evolution,
            route: result.route,
            witness: result.witness,
        })
    })
}

/// Carried `(source, result)` pairs and `(source, Deleted)` events.
type SplitHistory = (Vec<(EntityKey, EntityKey)>, Vec<(EntityKey, EventDraft)>);

/// A boundary history's carried pairs and its deletions (sorted by source).
fn split_boundary_history(history: Vec<(EntityKey, Option<EntityKey>)>) -> SplitHistory {
    let mut pairs = Vec::new();
    let mut deleted = Vec::new();
    for (source, target) in history {
        match target {
            Some(target) => pairs.push((source, target)),
            None => deleted.push((source, EventDraft::Deleted)),
        }
    }
    deleted.compact_sort_unstable_by_key(|(source, _)| *source);
    (pairs, deleted)
}

/// A journaled feature edit's result.
#[derive(Debug)]
pub struct JournaledFeatureEdit {
    /// The result solid; the source solid stays in the arena.
    pub solid: SolidId,
    /// The journal entry recording the edit's evolution.
    pub op: OpId,
    /// The recorded face-evolution map.
    pub map: EvolutionMap,
    /// The route that made the edit.
    pub route: crate::feature_model::FeatureEditRoute,
    /// How exactly the edit read what it replaced.
    pub quality: crate::feature_model::FeatureQuality,
}

/// Edit a feature ([`crate::feature_model::edit_feature`]) and journal its
/// history as one entry (kind `edit_feature`).
///
/// A delete records the face-set delete's construction history (faces,
/// edges and vertices, as [`delete_faces_journaled`]). Blend resizes record
/// their face map with edge and vertex claims induced from it, as the
/// blend-group routes do. Routes that report no face history (a radius,
/// depth or width edit, and the booleans of a move, copy or pattern) record
/// a face map inferred from geometry (origin `geometry`, so a consumer
/// treats it as an inference) with edge and vertex claims induced from it.
///
/// # Errors
///
/// The edit's typed refusal ([`crate::feature_model::FeatureEditError`] or a
/// route's own) or a history error; topology and unpublished journal history
/// are restored together.
pub fn edit_feature_journaled(
    topo: &mut Topology,
    solid: SolidId,
    spec: &crate::feature_model::FeatureEditSpec,
) -> Result<JournaledFeatureEdit, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = begin_scoped(topo, "edit_feature", &[solid])?;
        let edit = crate::feature_model::edit_feature(topo, solid, spec)?;
        let journaled = match (edit.evolution, edit.boundary_history) {
            (Some(map), Some(history)) => {
                let (pairs, deleted) = split_boundary_history(history);
                let op = record_entity_evolution_with_outputs(
                    topo,
                    pending,
                    &map,
                    &[edit.solid],
                    &pairs,
                    &deleted,
                )?;
                JournaledSolidOp {
                    solid: edit.solid,
                    op,
                    map,
                }
            }
            (Some(map), None) => record_group_edit(topo, pending, solid, edit.solid, map)?,
            (None, _) => {
                let scale = crate::measure::solid_bounding_box(topo, solid)
                    .map_or(1.0, |b| (b.max - b.min).length());
                let map = crate::evolution::build_evolution_by_geometry_with_scale(
                    &crate::boolean::collect_face_signatures(topo, solid)?,
                    &crate::boolean::collect_face_signatures(topo, edit.solid)?,
                    scale,
                );
                record_group_edit(topo, pending, solid, edit.solid, map)?
            }
        };
        Ok(JournaledFeatureEdit {
            solid: journaled.solid,
            op: journaled.op,
            map: journaled.map,
            route: edit.route,
            quality: edit.quality,
        })
    })
}

/// A verified configured repair and its construction-history entry.
pub struct JournaledFix {
    /// Verified repair reports and resulting solid.
    pub result: crate::heal::ConfiguredRepairReport,
    /// The recorded operation.
    pub op: OpId,
}

/// A verified healing pipeline and its construction-history entry.
pub struct JournaledHealPipeline {
    /// Verified pipeline reports and resulting solid.
    pub result: crate::heal::PipelineRepairReport,
    /// The recorded operation.
    pub op: OpId,
}

/// Fix a shape with verified geometry and recorded replacement history.
///
/// # Errors
///
/// Returns the verified fixer's refusals or a history error. Every failure
/// restores topology and journal state together.
pub fn fix_shape_journaled(
    topo: &mut Topology,
    solid: SolidId,
    config: &remus_heal::fix::FixConfig,
    tolerance: Option<f64>,
) -> Result<JournaledFix, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let sources = solid_entity_keys(topo, solid)?;
        let pending = begin_scoped(topo, "fix_shape", &[solid])?;
        let (result, history) =
            crate::heal::fix_shape_verified_with_history(topo, solid, config, tolerance)?;
        let op = record_healing_history(topo, pending, &sources, result.solid, &history)?;
        Ok(JournaledFix { result, op })
    })
}

/// A journaled normalization's result: what it rewrote and its journal
/// entry.
pub struct JournaledNormalization {
    /// What the normalization rewrote, with each face's measured deviation.
    pub report: remus_heal::custom::normalize::NormalizationReport,
    /// The journal entry (kind `normalize_to_elementary`).
    pub op: OpId,
}

/// Rewrite the NURBS faces and edges of `solid` that are elementary
/// carriers as those carriers ([`crate::heal::normalize_to_elementary`]),
/// with construction history.
///
/// The normalization keeps every face, edge and vertex under its handle and
/// moves none by more than the tolerance, so the entry records each one as
/// modified into itself, and every persistent reference resolves across it.
///
/// # Errors
///
/// Returns the normalization's refusal or a history error. Every failure
/// restores topology and journal state together.
pub fn normalize_to_elementary_journaled(
    topo: &mut Topology,
    solid: SolidId,
    options: remus_heal::custom::normalize::NormalizeOptions,
) -> Result<JournaledNormalization, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = begin_scoped(topo, "normalize_to_elementary", &[solid])?;
        let report = crate::heal::normalize_to_elementary(topo, solid, options)?;
        let mut map = EvolutionMap::exact();
        for face in solid_faces(topo, solid)? {
            map.add_modified(face.index(), face.index());
        }
        let mut boundary_pairs: Vec<(EntityKey, EntityKey)> = Vec::new();
        for edge in solid_edges(topo, solid)? {
            let key = EntityKey::edge(edge.index());
            boundary_pairs.push((key, key));
        }
        for vertex in solid_vertices(topo, solid)? {
            let key = EntityKey::vertex(vertex.index());
            boundary_pairs.push((key, key));
        }
        let op = record_entity_evolution(topo, pending, &map, &[solid], &boundary_pairs)?;
        Ok(JournaledNormalization { report, op })
    })
}

/// Run a verified healing pipeline with recorded replacement history.
///
/// # Errors
///
/// Returns the verified pipeline's refusals or a history error. Every failure
/// restores topology and journal state together.
pub fn heal_pipeline_journaled(
    topo: &mut Topology,
    solid: SolidId,
    process: &remus_heal::pipeline::process::HealProcess,
) -> Result<JournaledHealPipeline, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let mut sources = solid_entity_keys(topo, solid)?;
        let mut pending = topo.journal_begin("heal_pipeline");
        let (result, history) =
            crate::heal::run_heal_pipeline_verified_with_history(topo, solid, process)?;
        let replacements = compose_healing_history(&sources, &history)?;
        let live_in_result: std::collections::BTreeSet<_> = solid_entity_keys(topo, result.solid)?
            .into_iter()
            .collect_entity_keys();
        // An in-scope source with no claim severs existing references. A
        // boundary identity that only left the repaired solid has no global
        // replacement claim and must also stay outside that entry's scope.
        let departed = |key: &EntityKey| {
            key.kind != remus_topology::journal::EntityKind::Face && !live_in_result.contains(key)
        };
        if sources.iter().any(departed) {
            let mut foreign_live = std::collections::BTreeSet::new();
            for (other, _) in topo.solids().iter() {
                if other != result.solid {
                    foreign_live.extend(solid_entity_keys(topo, other)?);
                }
            }
            for (_, shell) in topo.shells().iter() {
                if shell.body_class() == remus_topology::BodyClass::Sheet {
                    for &face in shell.faces() {
                        for edge in remus_topology::explorer::face_edges(topo, face)? {
                            let edge_data = topo.edge(edge)?;
                            foreign_live.extend([
                                EntityKey::edge(edge.index()),
                                EntityKey::vertex(edge_data.start().index()),
                                EntityKey::vertex(edge_data.end().index()),
                            ]);
                        }
                    }
                }
            }
            sources.retain(|key| !departed(key) || !foreign_live.contains(key));
        }
        pending.add_scope(sources.iter().copied());
        let op = record_healing_replacements(topo, pending, &sources, result.solid, &replacements)?;
        Ok(JournaledHealPipeline { result, op })
    })
}

type HealingHistory = std::collections::BTreeMap<EntityKey, Option<Vec<EntityKey>>>;

fn compose_healing_history(
    sources: &[EntityKey],
    steps: &[remus_heal::pipeline::process::StepHistory],
) -> Result<HealingHistory, OperationsError> {
    let mut composed: HealingHistory = sources
        .iter()
        .map(|&key| (key, Some(vec![key])))
        .collect_entity_map();
    for step in steps {
        let replacements = step.replacements.entity_history()?;
        let live: std::collections::BTreeSet<_> = step.result.iter().copied().collect_entity_keys();
        for targets in composed.values_mut() {
            let Some(previous) = targets.as_ref() else {
                continue;
            };
            let mut next = Vec::new();
            let mut known = true;
            for source in previous {
                if step.sources.binary_search(source).is_err() {
                    known = false;
                    break;
                }
                if let Some(outputs) = replacements.get(source) {
                    if live.contains(source) && !outputs.contains(source) {
                        return Err(OperationsError::InvalidInput {
                            reason: format!(
                                "healing history replaces {source:?} but the source remains in the result"
                            ),
                        });
                    }
                    if outputs.iter().any(|output| !live.contains(output)) {
                        known = false;
                        break;
                    }
                    next.extend(outputs.iter().copied());
                } else if live.contains(source) {
                    next.push(*source);
                } else {
                    known = false;
                    break;
                }
            }
            next.compact_sort_unstable();
            next.dedup();
            *targets = known.then_some(next);
        }
    }
    Ok(composed)
}

fn record_healing_history(
    topo: &mut Topology,
    pending: PendingOp,
    sources: &[EntityKey],
    result: SolidId,
    history: &remus_heal::reshape::ReShape,
) -> Result<OpId, OperationsError> {
    let replacements = history
        .entity_history()?
        .into_iter()
        .map(|(key, targets)| (key, Some(targets)))
        .collect_entity_map();
    record_healing_replacements(topo, pending, sources, result, &replacements)
}

fn record_healing_replacements(
    topo: &mut Topology,
    pending: PendingOp,
    sources: &[EntityKey],
    result: SolidId,
    replacements: &HealingHistory,
) -> Result<OpId, OperationsError> {
    use std::collections::{BTreeMap, BTreeSet};
    let live: BTreeSet<_> = solid_entity_keys(topo, result)?
        .into_iter()
        .collect_entity_keys();
    let mut by_target: BTreeMap<EntityKey, Vec<EntityKey>> = BTreeMap::new();
    let mut draft = EvolutionDraft::construction();
    draft.add_scope(live.iter().copied());
    for &source in sources {
        if let Some(targets) = replacements.get(&source) {
            let Some(targets) = targets else {
                continue;
            };
            if live.contains(&source) && !targets.contains(&source) {
                return Err(OperationsError::InvalidInput {
                    reason: format!(
                        "healing history replaces {source:?} but the source remains in the result"
                    ),
                });
            }
            if targets.iter().any(|target| !live.contains(target)) {
                continue;
            }
            let mut retained = false;
            for &target in targets {
                by_target.entry(target).or_default().push(source);
                retained = true;
            }
            if !retained {
                draft.push(source, EventDraft::Deleted);
            }
        } else if live.contains(&source) {
            by_target.entry(source).or_default().push(source);
        }
    }
    for &target in &live {
        let event = match by_target.remove(&target) {
            Some(mut sources) => {
                sources.compact_sort_unstable();
                sources.dedup();
                match sources.as_slice() {
                    [source] => EventDraft::Modified { from: *source },
                    _ => EventDraft::Merged { from: sources },
                }
            }
            None => EventDraft::Unresolved {
                candidates: Vec::new(),
            },
        };
        draft.push(target, event);
    }
    Ok(topo.journal_record_evolution(pending, draft)?)
}

/// Runs a shell (hollow) and journals its construction-derived face
/// evolution as one entry (kind `shell`).
///
/// # Errors
///
/// Returns [`OperationsError`] if the shell or recording fails; topology and
/// journal state are restored together, including unpublished mutation gaps.
pub fn shell_journaled(
    topo: &mut Topology,
    solid: SolidId,
    thickness: f64,
    open_faces: &[remus_topology::FaceId],
) -> Result<JournaledSolidOp, OperationsError> {
    Ok(shell_journaled_with_quality(topo, solid, thickness, open_faces, None)?.into_op())
}

/// A [`JournaledSolidOp`] with the shell's disclosed [`crate::shell_op::ShellQuality`].
#[derive(Debug)]
pub struct JournaledShellOp {
    /// The journaled shell result.
    pub journaled: JournaledSolidOp,
    /// How the inner skin was produced; see [`crate::shell_op::ShellQuality`].
    pub quality: crate::shell_op::ShellQuality,
}

impl JournaledShellOp {
    /// Drop the quality disclosure, returning the plain journaled op.
    #[must_use]
    pub fn into_op(self) -> JournaledSolidOp {
        self.journaled
    }
}

/// Runs a shell with an explicit approximation policy.
///
/// Journals its construction-derived face evolution and discloses the result
/// quality — the journaled analogue of
/// [`crate::shell_op::shell_outcome_with_evolution`].
///
/// `approximation: None` is exact-only (what [`shell_journaled`] runs); a
/// `Some(deflection)` spacing permits the sampled NURBS inner skin and the
/// returned quality names the sampled faces.
///
/// # Errors
///
/// Returns [`OperationsError`] if the shell or recording fails; topology and
/// journal state are restored together, including unpublished mutation gaps.
pub fn shell_journaled_with_quality(
    topo: &mut Topology,
    solid: SolidId,
    thickness: f64,
    open_faces: &[remus_topology::FaceId],
    approximation: Option<f64>,
) -> Result<JournaledShellOp, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = begin_scoped(topo, "shell", &[solid])?;
        let outcome = crate::shell_op::shell_outcome_with_evolution(
            topo,
            solid,
            thickness,
            open_faces,
            approximation,
        )?;
        let result = outcome.outcome.solid;
        let op = record_face_evolution(topo, pending, &outcome.evolution, &[result])?;
        Ok(JournaledShellOp {
            journaled: JournaledSolidOp {
                solid: result,
                op,
                map: outcome.evolution,
            },
            quality: outcome.outcome.quality,
        })
    })
}

/// A journaled split's result.
#[derive(Debug)]
pub struct JournaledSplit {
    /// The two halves.
    pub result: crate::split::SplitResult,
    /// The journal entry recording both halves' face evolution.
    pub op: OpId,
    /// The positive half's face-evolution map.
    pub positive_map: EvolutionMap,
    /// The negative half's face-evolution map.
    pub negative_map: EvolutionMap,
}

/// Runs a plane split and journals both halves' construction-derived face
/// evolution as one entry (kind `split`), scoped over the input and both
/// halves.
///
/// # Errors
///
/// Returns [`OperationsError`] if the split or recording fails; topology and
/// journal state are restored together, including unpublished mutation gaps.
pub fn split_journaled(
    topo: &mut Topology,
    solid: SolidId,
    plane_point: remus_math::vec::Point3,
    plane_normal: remus_math::vec::Vec3,
) -> Result<JournaledSplit, OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let pending = begin_scoped(topo, "split", &[solid])?;
        let (result, evo) =
            crate::split::split_with_evolution(topo, solid, plane_point, plane_normal)?;
        let mut combined = EvolutionMap::exact();
        for map in [&evo.positive, &evo.negative] {
            for (&input, outputs) in &map.modified {
                for &output in outputs {
                    combined.add_modified(input, output);
                }
            }
            for (&output, candidates) in &map.unresolved {
                combined.add_unresolved(output, candidates.clone());
            }
        }
        let op = record_face_evolution(
            topo,
            pending,
            &combined,
            &[result.positive, result.negative],
        )?;
        Ok(JournaledSplit {
            result,
            op,
            positive_map: evo.positive,
            negative_map: evo.negative,
        })
    })
}

/// Journals an explicit barrier over every entity of `solid`.
///
/// This is the honest entry for an operation that produces no evolution
/// records (direct edits are the stability matrix's remaining declared gap;
/// offset, draft, defeature, split, and shell journal real evolution via
/// their `*_journaled` wrappers): the result solid's faces, edges, and
/// vertices are all unresolved across it, and a resolver chasing a reference
/// through this entry fails closed naming the operation. Coverage grows
/// operation by operation by replacing barriers with real evolution.
///
/// # Errors
///
/// Returns [`OperationsError`] if `solid` or its topology tree contains an
/// invalid handle; nothing is recorded.
pub fn record_barrier_over_solid(
    topo: &mut Topology,
    pending: PendingOp,
    solid: SolidId,
) -> Result<OpId, OperationsError> {
    let mut affected = Vec::new();
    affected.extend(
        solid_faces(topo, solid)?
            .into_iter()
            .map(|id| EntityKey::face(id.index())),
    );
    affected.extend(
        solid_edges(topo, solid)?
            .into_iter()
            .map(|id| EntityKey::edge(id.index())),
    );
    affected.extend(
        solid_vertices(topo, solid)?
            .into_iter()
            .map(|id| EntityKey::vertex(id.index())),
    );
    Ok(topo.journal_record_barrier(pending, affected))
}

#[cfg(test)]
mod cylinder_resize_claims_tests;

#[cfg(test)]
mod feature_edit_tests;

#[cfg(test)]
mod healing_history_tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;
    use remus_heal::{pipeline::process::StepHistory, reshape::ReShape};
    use remus_topology::{
        EdgeId,
        edge::{Edge, EdgeCurve},
        vertex::Vertex,
    };

    #[test]
    fn healing_unknown_or_retired_targets_sever_source_references() {
        use remus_topology::journal::EntityKind;
        use remus_topology::naming::{PersistentRef, Resolution, resolve};

        for retired_target in [false, true] {
            let mut topo = Topology::new();
            let source = crate::primitives::make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();
            let result = crate::primitives::make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();
            let sources = solid_entity_keys(&topo, source).unwrap();
            let pending = begin_scoped(&mut topo, "anchor", &[source]).unwrap();
            let mut draft = EvolutionDraft::construction();
            for &key in &sources {
                draft.push(
                    key,
                    EventDraft::Generated {
                        sources: Vec::new(),
                    },
                );
            }
            let anchor = topo.journal_record_evolution(pending, draft).unwrap();
            let replacements = sources
                .iter()
                .map(|&key| (key, retired_target.then_some(vec![key])))
                .collect();
            let pending = begin_scoped(&mut topo, "heal_unknown", &[source]).unwrap();
            let op =
                record_healing_replacements(&mut topo, pending, &sources, result, &replacements)
                    .unwrap();
            for kind in [EntityKind::Face, EntityKind::Edge, EntityKind::Vertex] {
                for index in 0..sources.iter().filter(|key| key.kind == kind).count() {
                    assert!(matches!(
                        resolve(&topo, &PersistentRef::operation_output(anchor, kind, index)),
                        Resolution::UnresolvedAcrossOperation { op: actual, .. } if actual == op
                    ));
                }
            }
        }
    }

    fn edges() -> [EdgeId; 4] {
        let mut topo = Topology::new();
        let a = topo.add_vertex(Vertex::new(
            remus_math::vec::Point3::new(0.0, 0.0, 0.0),
            1e-7,
        ));
        let b = topo.add_vertex(Vertex::new(
            remus_math::vec::Point3::new(1.0, 0.0, 0.0),
            1e-7,
        ));
        std::array::from_fn(|_| topo.add_edge(Edge::new(a, b, EdgeCurve::Line)))
    }

    fn keys(edges: &[EdgeId]) -> Vec<EntityKey> {
        edges
            .iter()
            .map(|edge| EntityKey::edge(edge.index()))
            .collect()
    }

    fn step(sources: &[EdgeId], result: &[EdgeId], replacements: ReShape) -> StepHistory {
        StepHistory {
            sources: keys(sources),
            result: keys(result),
            replacements,
        }
    }

    #[test]
    fn retained_vertex_history_binds_all_pieces_after_arena_restore() {
        use remus_topology::naming::{PersistentRef, Provenance, Resolution, resolve};
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        let source = remus_topology::explorer::solid_vertices(&topo, solid).unwrap()[0];
        let pending = begin_scoped(&mut topo, "vertex_fixture", &[solid]).unwrap();
        let mut draft = EvolutionDraft::construction();
        draft.push(
            EntityKey::vertex(source.index()),
            EventDraft::Generated {
                sources: Vec::new(),
            },
        );
        let anchor = topo.journal_record_evolution(pending, draft).unwrap();
        let reference =
            PersistentRef::operation_output(anchor, remus_topology::journal::EntityKind::Vertex, 0);
        let sources = solid_entity_keys(&topo, solid).unwrap();
        let pending = begin_scoped(&mut topo, "applied_vertex_split_fixture", &[solid]).unwrap();
        let vertex = topo.vertex(source).unwrap().clone();
        let child = topo.add_vertex(vertex);
        // This isolates naming for an applied endpoint split; it is not a solid-validity test.
        let edge = remus_topology::explorer::solid_edges(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|id| {
                let edge = topo.edge(*id).unwrap();
                edge.start() == source || edge.end() == source
            })
            .unwrap();
        let edge = topo.edge_mut(edge).unwrap();
        if edge.start() == source {
            edge.set_start(child);
        } else {
            edge.set_end(child);
        }
        let mut history = ReShape::new();
        history
            .record_applied_vertex_split(source, vec![source, child])
            .unwrap();
        record_healing_history(&mut topo, pending, &sources, solid, &history).unwrap();
        let Resolution::BoundMany {
            entities,
            provenance,
        } = resolve(&topo, &reference)
        else {
            panic!("retained split must resolve to both construction descendants");
        };
        assert_eq!(provenance, Provenance::Construction);
        assert_eq!(
            entities,
            vec![
                EntityKey::vertex(source.index()),
                EntityKey::vertex(child.index())
            ]
        );
        let bytes = remus_io::arena_io::serialize_solids(&topo, &[solid]).unwrap();
        let mut restored = Topology::new();
        crate::primitives::make_box(&mut restored, 2.0, 2.0, 2.0).unwrap();
        let result = remus_io::arena_io::deserialize_solids(&bytes, &mut restored).unwrap()[0];
        let Resolution::BoundMany {
            entities,
            provenance,
        } = resolve(&restored, &reference)
        else {
            panic!("arena restore lost retained split descendants");
        };
        assert_eq!(entities.len(), 2);
        assert_eq!(provenance, Provenance::Construction);
        let sources = solid_entity_keys(&restored, result).unwrap();
        let pending = begin_scoped(&mut restored, "later_identity", &[result]).unwrap();
        record_healing_history(&mut restored, pending, &sources, result, &ReShape::new()).unwrap();
        assert_eq!(
            resolve(&restored, &reference),
            Resolution::BoundMany {
                entities,
                provenance
            }
        );
    }

    #[test]
    fn healing_composes_retained_vertex_splits_through_later_steps() {
        let mut topo = Topology::new();
        let ids: Vec<_> = (0..3)
            .map(|_| {
                topo.add_vertex(Vertex::new(
                    remus_math::vec::Point3::new(0.0, 0.0, 0.0),
                    1e-7,
                ))
            })
            .collect();
        let keys: Vec<_> = ids.iter().map(|id| EntityKey::vertex(id.index())).collect();
        let mut split = ReShape::new();
        split
            .record_applied_vertex_split(ids[0], vec![ids[0], ids[1]])
            .unwrap();
        let mut later = ReShape::new();
        later.replace_vertex(ids[1], ids[2]);
        let steps = vec![
            StepHistory {
                sources: vec![keys[0]],
                result: keys[..2].to_vec(),
                replacements: split,
            },
            StepHistory {
                sources: keys[..2].to_vec(),
                result: vec![keys[0], keys[2]],
                replacements: later,
            },
        ];
        assert_eq!(
            compose_healing_history(&keys[..1], &steps).unwrap()[&keys[0]],
            Some(vec![keys[0], keys[2]])
        );
        let mut incomplete = steps;
        incomplete[0].result.pop();
        assert_eq!(
            compose_healing_history(&keys[..1], &incomplete).unwrap()[&keys[0]],
            None
        );
    }

    #[test]
    fn healing_composes_split_convergence_and_explicit_deletion() {
        let [a, b, c, d] = edges();
        let mut split = ReShape::new();
        split.split_edge(a, vec![b, c]);
        let mut merge = ReShape::new();
        merge.replace_edge(b, d);
        merge.replace_edge(c, d);
        let sources = keys(&[a]);
        let mut steps = vec![step(&[a], &[b, c], split), step(&[b, c], &[d], merge)];
        assert_eq!(
            compose_healing_history(&sources, &steps).unwrap()[&sources[0]],
            Some(keys(&[d]))
        );
        let mut remove = ReShape::new();
        remove.remove_edge(d);
        steps.push(step(&[d], &[], remove));
        steps.push(step(&[], &[], ReShape::new()));
        assert_eq!(
            compose_healing_history(&sources, &steps).unwrap()[&sources[0]],
            Some(Vec::new())
        );
    }

    #[test]
    fn healing_never_recovers_unknown_history_from_reappearing_handles() {
        let [a, b, c, _] = edges();
        let sources = keys(&[a]);
        let mut partial = ReShape::new();
        partial.split_edge(a, vec![b, c]);
        for first in [step(&[a], &[b], partial), step(&[a], &[b], ReShape::new())] {
            let steps = [first, step(&[b], &[a, b], ReShape::new())];
            assert_eq!(
                compose_healing_history(&sources, &steps).unwrap()[&sources[0]],
                None
            );
        }
    }

    #[test]
    fn healing_rejects_contradictory_and_cyclic_replacements() {
        let [a, b, _, _] = edges();
        let sources = keys(&[a]);
        let mut contradictory = ReShape::new();
        contradictory.replace_edge(a, b);
        assert!(compose_healing_history(&sources, &[step(&[a], &[a, b], contradictory)]).is_err());
        let mut cycle = ReShape::new();
        cycle.replace_edge(a, b);
        cycle.replace_edge(b, a);
        assert!(compose_healing_history(&sources, &[step(&[a], &[b], cycle)]).is_err());
    }
}
