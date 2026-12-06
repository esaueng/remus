//! Persistent topological references and their resolver (RFC 0003,
//! Stage 2).
//!
//! A [`PersistentRef`] names an entity independently of arena handles: an
//! **anchor** establishes a starting point in the evolution journal, and
//! resolution chases the entity's construction lineage forward through
//! every subsequent entry to the present model. References are value
//! objects — serializable, hashable, holding no arena ids — so nothing
//! about them dangles when arenas change.
//!
//! # Resolution discipline
//!
//! Inherited from the evolution rules and binding here:
//!
//! - **Wrong is worse than none**: a reference never silently rebinds.
//!   Every failure mode is a typed [`Resolution`] state convertible to a
//!   stable diagnostic.
//! - **Fail closed**: an entity whose lineage crosses a barrier, an
//!   in-scope entry that makes no claim about it, or an `unresolved`
//!   event that might absorb it, resolves
//!   [`Resolution::UnresolvedAcrossOperation`] naming the operation —
//!   never a guess.
//! - **Splits are normal modeling**: a reference to an entity that later
//!   splits resolves [`Resolution::BoundMany`] over all pieces; callers
//!   wanting one piece add discriminators.
//! - **Provenance is disclosed**: a chain that hops through a
//!   geometry-derived (inferred) entry resolves with
//!   [`Provenance::Inferred`], and consumers decide per policy whether
//!   inferred rebinding is acceptable.
//!
//! Identity flows only through identity claims (`Preserved`, `Modified`,
//! `Merged`). `Generated` is an adjacency claim — a face that generated a
//! section edge did not *become* that edge — so lineage never follows it.

use crate::Topology;
use crate::journal::{
    EntityEvent, EntityKey, EntityKind, EntryPayload, JournalEntry, JournalOrdinal, OpId,
    RecordedOrigin,
};
use remus_math::compact_sort::CompactSort;

/// A persistent reference: an anchor plus optional discriminators.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct PersistentRef {
    /// Where the reference is anchored in history.
    pub anchor: Anchor,
    /// Filters applied, in order, to the resolved entity set. A
    /// discriminator that empties the set fails the resolution loudly
    /// ([`Resolution::NoMatch`]) naming itself — never silently.
    pub discriminators: Vec<Discriminator>,
    /// The entity kind this reference addresses.
    pub entity_kind: EntityKind,
}

impl PersistentRef {
    /// A reference to the `index`-th output of kind `entity_kind` recorded
    /// by operation `operation` (in the entry's deterministic event
    /// order). Exact; construction-derived.
    #[must_use]
    pub fn operation_output(operation: OpId, entity_kind: EntityKind, index: usize) -> Self {
        Self {
            anchor: Anchor::OperationOutput { operation, index },
            discriminators: Vec::new(),
            entity_kind,
        }
    }

    /// A reference to whatever `base` has evolved into.
    #[must_use]
    pub fn lineage_of(base: Self) -> Self {
        let entity_kind = base.entity_kind;
        Self {
            anchor: Anchor::LineageOf {
                base: Box::new(base),
            },
            discriminators: Vec::new(),
            entity_kind,
        }
    }

    /// A reference resolved by signature matching (inference tier).
    #[must_use]
    pub fn signature(signature: EntitySignature) -> Self {
        let entity_kind = signature.kind;
        Self {
            anchor: Anchor::Signature { signature },
            discriminators: Vec::new(),
            entity_kind,
        }
    }

    /// Adds a discriminator (builder style).
    #[must_use]
    pub fn with_discriminator(mut self, discriminator: Discriminator) -> Self {
        self.discriminators.push(discriminator);
        self
    }
}

/// Where a [`PersistentRef`] is anchored in history.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum Anchor {
    /// The `index`-th output entity of the reference's kind recorded by
    /// `operation`, in the entry's deterministic event order (outputs are
    /// the entry's subjects except `Deleted` ones, which are inputs).
    ///
    /// Replay-stable: identical model history journals identical entries,
    /// so the same `(operation, index)` addresses the same entity.
    OperationOutput {
        /// The journaled operation.
        operation: OpId,
        /// Zero-based position among that entry's outputs of the
        /// reference's entity kind.
        index: usize,
    },
    /// Whatever the entity referenced by `base` has evolved into.
    ///
    /// Resolution already chases every anchor to the present, so this
    /// adds nothing over `base` alone today; it exists so a reference can
    /// wrap another reference (re-anchoring, and composition with the
    /// Stage 3 signature tier) without changing its meaning.
    LineageOf {
        /// The wrapped reference.
        base: Box<PersistentRef>,
    },
    /// An entity matching a typed geometric + adjacency signature — the
    /// **inference tier** (RFC 0003, Stage 3). Resolves against the
    /// current model only (no journal chase), always
    /// [`Provenance::Inferred`]; a signature matching several entities is
    /// [`Resolution::Ambiguous`], never first-match. For recovery —
    /// imported models with no journal, gaps the caller accepts — never
    /// the primary path.
    Signature {
        /// The signature to match.
        signature: EntitySignature,
    },
}

/// A typed filter on the resolved entity set.
///
/// Stage 2 carries the geometry-type discriminators; adjacency, proximity
/// (`NearestTo`), and operation-declared output roles are queued with the
/// Stage 3 signature tier.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum Discriminator {
    /// Keep only faces whose surface type tag matches (e.g. `"plane"`,
    /// `"cylinder"`; see `FaceSurface::type_tag`).
    SurfaceType(String),
    /// Keep only edges whose curve type tag matches (e.g. `"line"`,
    /// `"circle"`; see `EdgeCurve::type_tag`).
    CurveType(String),
}

impl Discriminator {
    /// Stable name used when a resolution reports which discriminator
    /// eliminated every candidate.
    #[must_use]
    pub fn describe(&self) -> String {
        match self {
            Self::SurfaceType(tag) => format!("surface_type:{tag}"),
            Self::CurveType(tag) => format!("curve_type:{tag}"),
        }
    }
}

/// Whether a resolution rests on construction records alone.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Provenance {
    /// Every hop in the chain was a construction record.
    Construction,
    /// At least one hop rode on a geometry-derived (inferred) entry.
    Inferred,
}

/// The result of resolving a [`PersistentRef`] against the current model.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Resolution {
    /// The reference binds one entity.
    Bound {
        /// The entity's current arena key.
        entity: EntityKey,
        /// Whether the chain was construction-derived throughout.
        provenance: Provenance,
    },
    /// The reference binds a set (the target split; all pieces, in
    /// deterministic order). Callers wanting one piece add
    /// discriminators.
    BoundMany {
        /// The pieces' current arena keys, sorted.
        entities: Vec<EntityKey>,
        /// Whether the chain was construction-derived throughout.
        provenance: Provenance,
    },
    /// Several entities satisfy the reference equally and resolution will
    /// not pick one. Unused by the Stage 2 anchors (splits are
    /// `BoundMany`, unresolved events fail closed); the Stage 3 signature
    /// tier resolves here when a signature matches more than one entity.
    Ambiguous {
        /// The candidates, sorted.
        candidates: Vec<EntityKey>,
        /// Why they cannot be separated.
        reason: String,
    },
    /// The target was deleted.
    Dangling {
        /// The operation that deleted the last live piece.
        deleted_at: OpId,
    },
    /// The lineage crosses an operation whose records cannot carry it: a
    /// barrier, an in-scope entry with no claim about the entity, or an
    /// `unresolved` event that might absorb it. Fails closed naming the
    /// operation whose records are missing.
    UnresolvedAcrossOperation {
        /// The operation the lineage could not cross.
        op: OpId,
        /// That operation's stable kind name.
        kind: String,
    },
    /// The anchor's operation is not in the journal — never journaled, or
    /// truncated by a checkpoint rollback (its `OpId` is never reissued,
    /// so the reference dangles rather than rebinding).
    UnknownOperation {
        /// The unknown operation id.
        op: OpId,
    },
    /// The anchor or a discriminator eliminated every candidate; `reason`
    /// names which (diagnosable, not just "not found").
    NoMatch {
        /// What eliminated the candidates.
        reason: String,
    },
    /// The model has moved past what the journal describes, so the history
    /// cannot vouch for a binding: mutations after the newest entry that no
    /// entry accounts for (the next journaled operation records them as a
    /// global barrier), or a lineage ending on an entity that is no longer
    /// live (a checkpoint restore keeps retirements the journal rolls
    /// back). Fails closed rather than binding a retired or unvouched
    /// entity.
    Stale {
        /// What the journal does not account for.
        reason: String,
    },
}

impl Resolution {
    /// Converts a binding resolution into its entities, and every
    /// non-binding state into the matching typed error
    /// (`ref_*` diagnostic codes).
    ///
    /// # Errors
    ///
    /// [`TopologyError`](crate::TopologyError) variants `RefAmbiguous`,
    /// `RefDangling`, `RefUnresolvedAcrossOperation`,
    /// `RefUnknownOperation`, `RefNoMatch`, `RefStale` — one per
    /// non-binding state.
    pub fn into_entities(self) -> Result<(Vec<EntityKey>, Provenance), crate::TopologyError> {
        match self {
            Self::Bound { entity, provenance } => Ok((vec![entity], provenance)),
            Self::BoundMany {
                entities,
                provenance,
            } => Ok((entities, provenance)),
            Self::Ambiguous { candidates, reason } => Err(crate::TopologyError::RefAmbiguous {
                candidates: candidates.len(),
                reason,
            }),
            Self::Dangling { deleted_at } => Err(crate::TopologyError::RefDangling {
                deleted_at: deleted_at.value(),
            }),
            Self::UnresolvedAcrossOperation { op, kind } => {
                Err(crate::TopologyError::RefUnresolvedAcrossOperation {
                    op: op.value(),
                    operation_kind: kind,
                })
            }
            Self::UnknownOperation { op } => {
                Err(crate::TopologyError::RefUnknownOperation { op: op.value() })
            }
            Self::NoMatch { reason } => Err(crate::TopologyError::RefNoMatch { reason }),
            Self::Stale { reason } => Err(crate::TopologyError::RefStale { reason }),
        }
    }
}

/// Resolves a reference and reads the bound faces' attributes (RFC 0003,
/// Stage 4).
///
/// This is the composition that makes the attribute store
/// reference-keyed: the durable key is the reference; resolution turns
/// it into current entities, and the attribute lookup follows the
/// binding.
///
/// Each bound entity is returned with its attributes (`None` when unset,
/// or for non-face entities — the attribute store's v1 scope). Non-binding
/// resolutions convert to their typed `ref_*` errors, so an attribute can
/// never be read through a dangling, severed, or ambiguous reference.
///
/// # Errors
///
/// The [`Resolution::into_entities`] errors: `RefAmbiguous`,
/// `RefDangling`, `RefUnresolvedAcrossOperation`, `RefUnknownOperation`,
/// `RefNoMatch`, `RefStale`.
pub fn resolve_face_attributes<'t>(
    topo: &'t Topology,
    reference: &PersistentRef,
) -> Result<Vec<(EntityKey, Option<&'t crate::attributes::EntityAttributes>)>, crate::TopologyError>
{
    let (entities, _provenance) = resolve(topo, reference).into_entities()?;
    Ok(entities
        .into_iter()
        .map(|key| {
            let attributes = (key.kind == EntityKind::Face)
                .then(|| {
                    topo.face_id_from_index(key.index)
                        .and_then(|id| topo.attributes().face(id))
                })
                .flatten();
            (key, attributes)
        })
        .collect())
}

/// Resolves a reference against the current model.
///
/// The anchor establishes a starting ordinal set; the chase applies every
/// subsequent journal entry's claims to it (identity claims only); the
/// discriminators filter the surviving entities; the final set maps
/// through the live index to current arena keys. Deterministic: identical
/// history plus identical reference resolves identically.
///
/// A journal-anchored chase that reaches the present fails closed
/// ([`Resolution::Stale`]) when mutations since the newest entry are
/// unjournaled, or when a bound entity is no longer live.
#[must_use]
pub fn resolve(topo: &Topology, reference: &PersistentRef) -> Resolution {
    let journal = topo.journal();
    let entries = journal.entries();

    // 1. Anchor.
    let (start_after, ordinals, mut provenance) = match &reference.anchor {
        Anchor::OperationOutput { operation, index } => {
            let Some(position) = entries.iter().position(|entry| entry.op() == *operation) else {
                return Resolution::UnknownOperation { op: *operation };
            };
            let entry = &entries[position];
            let EntryPayload::Evolution { origin, events, .. } = entry.payload() else {
                return Resolution::NoMatch {
                    reason: format!(
                        "anchor: operation {} is a barrier and has no outputs",
                        operation.value()
                    ),
                };
            };
            let outputs: Vec<JournalOrdinal> = events
                .iter()
                .filter(|(subject, event)| {
                    !matches!(event, EntityEvent::Deleted)
                        && journal
                            .key_of(*subject)
                            .is_some_and(|key| key.kind == reference.entity_kind)
                })
                .map(|(subject, _)| *subject)
                .collect();
            let Some(&ordinal) = outputs.get(*index) else {
                return Resolution::NoMatch {
                    reason: format!(
                        "anchor: operation {} has {} {} outputs, index {} out of range",
                        operation.value(),
                        outputs.len(),
                        reference.entity_kind.as_str(),
                        index
                    ),
                };
            };
            let provenance = if *origin == RecordedOrigin::Construction {
                Provenance::Construction
            } else {
                Provenance::Inferred
            };
            (position + 1, vec![ordinal], provenance)
        }
        Anchor::LineageOf { base } => {
            // The base already chases to the present; only this
            // reference's own discriminators remain.
            let (mut entities, provenance) = match resolve(topo, base) {
                Resolution::Bound { entity, provenance } => (vec![entity], provenance),
                Resolution::BoundMany {
                    entities,
                    provenance,
                } => (entities, provenance),
                other => return other,
            };
            if let Some(no_match) =
                apply_discriminators(topo, &reference.discriminators, &mut entities)
            {
                return no_match;
            }
            return bind(entities, provenance);
        }
        Anchor::Signature { signature } => {
            if signature.kind != reference.entity_kind {
                return Resolution::NoMatch {
                    reason: format!(
                        "anchor: signature describes a {}, reference addresses a {}",
                        signature.kind.as_str(),
                        reference.entity_kind.as_str()
                    ),
                };
            }
            let mut entities = resolve_signature(topo, signature);
            if entities.is_empty() {
                return Resolution::NoMatch {
                    reason: "anchor: signature matched nothing".to_owned(),
                };
            }
            if let Some(no_match) =
                apply_discriminators(topo, &reference.discriminators, &mut entities)
            {
                return no_match;
            }
            // A signature is an identity question, not a lineage: several
            // survivors are an ambiguity, never a BoundMany, and never a
            // first-match pick.
            return match entities.as_slice() {
                [single] => Resolution::Bound {
                    entity: *single,
                    provenance: Provenance::Inferred,
                },
                _ => Resolution::Ambiguous {
                    reason: format!("signature matches {} entities", entities.len()),
                    candidates: entities,
                },
            };
        }
    };

    // 2. Chase forward through every subsequent entry.
    let mut current = ordinals;
    for entry in &entries[start_after..] {
        match chase_one_entry(entry, &current, &mut provenance) {
            ChaseStep::Continue(next) => current = next,
            ChaseStep::Stop(resolution) => return resolution,
        }
    }

    // 3. Mutations after the newest entry are the global barrier the next
    // `journal_begin` records: of unknown scope, so they sever every
    // lineage that reaches the present.
    if let Some(last) = entries.last()
        && last.ticks_after() != topo.mutation_ticks()
    {
        return Resolution::Stale {
            reason: format!(
                "unjournaled mutations after operation {}",
                last.op().value()
            ),
        };
    }

    // 4. Live index → current arena keys. Keys with the
    // [`EntityKey::UNMAPPED`] placeholder describe entities that are not
    // present in this session (not exported to, or restored from, the
    // document) — they are filtered here so a reference to one reports
    // no match rather than binding an index that resolves nowhere.
    let mut entities: Vec<EntityKey> = current
        .iter()
        .filter_map(|&ordinal| journal.key_of(ordinal))
        .filter(|key| key.kind == reference.entity_kind && key.index != EntityKey::UNMAPPED)
        .collect();
    entities.compact_sort_unstable();

    // 5. A mapped key the history calls current must name a live entity.
    // A checkpoint restore keeps retirements while the journal and the
    // tick count roll back, so one dead piece leaves the history unable
    // to vouch for the set: fail closed rather than bind the survivors.
    if let Some(dead) = entities.iter().find(|key| !is_live(topo, **key)) {
        return Resolution::Stale {
            reason: format!("{} {} is not live", dead.kind.as_str(), dead.index),
        };
    }

    // 6. Discriminators.
    if let Some(no_match) = apply_discriminators(topo, &reference.discriminators, &mut entities) {
        return no_match;
    }
    bind(entities, provenance)
}

fn is_live(topo: &Topology, key: EntityKey) -> bool {
    match key.kind {
        EntityKind::Vertex => topo.vertex_id_from_index(key.index).is_some(),
        EntityKind::Edge => topo.edge_id_from_index(key.index).is_some(),
        EntityKind::Face => topo.face_id_from_index(key.index).is_some(),
    }
}

fn bind(entities: Vec<EntityKey>, provenance: Provenance) -> Resolution {
    match entities.as_slice() {
        [] => Resolution::NoMatch {
            reason: "no entity survived resolution".to_owned(),
        },
        [single] => Resolution::Bound {
            entity: *single,
            provenance,
        },
        _ => Resolution::BoundMany {
            entities,
            provenance,
        },
    }
}

enum ChaseStep {
    Continue(Vec<JournalOrdinal>),
    Stop(Resolution),
}

/// Applies one entry's claims to the current ordinal set.
fn chase_one_entry(
    entry: &JournalEntry,
    current: &[JournalOrdinal],
    provenance: &mut Provenance,
) -> ChaseStep {
    let sever = || {
        ChaseStep::Stop(Resolution::UnresolvedAcrossOperation {
            op: entry.op(),
            kind: entry.kind().to_owned(),
        })
    };
    let (origin, scope, events) = match entry.payload() {
        EntryPayload::GlobalBarrier => return sever(),
        EntryPayload::Barrier { affected } => {
            if current
                .iter()
                .any(|ordinal| affected.binary_search(ordinal).is_ok())
            {
                return sever();
            }
            return ChaseStep::Continue(current.to_vec());
        }
        EntryPayload::Evolution {
            origin,
            scope,
            events,
        } => (*origin, scope, events),
    };

    let mut next: Vec<JournalOrdinal> = Vec::with_capacity(current.len());
    let mut hopped = false;
    for &ordinal in current {
        if scope.binary_search(&ordinal).is_err() {
            // Untouched by this operation: carries through.
            next.push(ordinal);
            continue;
        }
        // In scope. An `unresolved` output that might absorb the entity
        // makes every other claim about it unsafe to follow.
        let contested = events.iter().any(|(_, event)| {
            matches!(event, EntityEvent::Unresolved { candidates } if candidates.contains(&ordinal))
        });
        if contested {
            return sever();
        }
        let mut deleted = false;
        let mut followed = false;
        for (subject, event) in events {
            match event {
                EntityEvent::Deleted if *subject == ordinal => deleted = true,
                EntityEvent::Preserved { from } | EntityEvent::Modified { from }
                    if *from == ordinal =>
                {
                    next.push(*subject);
                    followed = true;
                }
                EntityEvent::Merged { from } if from.contains(&ordinal) => {
                    next.push(*subject);
                    followed = true;
                }
                _ => {}
            }
        }
        if deleted && followed {
            // Contradictory claims are a recording defect; fail closed.
            return sever();
        }
        if deleted {
            // This branch of the lineage ends here; survivors continue.
            continue;
        }
        if !followed {
            // In scope, no claim: the operation touched this entity's
            // solid but did not account for the entity.
            return sever();
        }
        hopped = true;
    }
    if hopped && origin == RecordedOrigin::Geometry {
        *provenance = Provenance::Inferred;
    }
    next.compact_sort_unstable();
    next.dedup();
    if next.is_empty() {
        return ChaseStep::Stop(Resolution::Dangling {
            deleted_at: entry.op(),
        });
    }
    ChaseStep::Continue(next)
}

/// Filters `entities` through the discriminators in order. Returns the
/// failing resolution if one empties the set.
fn apply_discriminators(
    topo: &Topology,
    discriminators: &[Discriminator],
    entities: &mut Vec<EntityKey>,
) -> Option<Resolution> {
    for discriminator in discriminators {
        entities.retain(|key| match discriminator {
            Discriminator::SurfaceType(tag) => {
                key.kind == EntityKind::Face
                    && topo
                        .face_id_from_index(key.index)
                        .and_then(|id| topo.face(id).ok())
                        .is_some_and(|face| face.surface().type_tag() == tag)
            }
            Discriminator::CurveType(tag) => {
                key.kind == EntityKind::Edge
                    && topo
                        .edge_id_from_index(key.index)
                        .and_then(|id| topo.edge(id).ok())
                        .is_some_and(|edge| edge.curve().type_tag() == tag)
            }
        });
        if entities.is_empty() {
            return Some(Resolution::NoMatch {
                reason: format!(
                    "discriminator {} eliminated every candidate",
                    discriminator.describe()
                ),
            });
        }
    }
    None
}

// ─── Signature tier (RFC 0003, Stage 3) ─────────────────────────────────

/// Adjacency counts of one entity, structural only.
///
/// Faces: `primary` = boundary edge uses across all wires (a seam edge
/// used twice counts twice), `secondary` = wire count. Edges: `primary` =
/// face boundary uses, `secondary` = 0. Vertices: `primary` = incident
/// live edge uses (a closed edge contributes both ends), `secondary` = 0.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct AdjacencySignature {
    /// The kind-specific primary count (see type docs).
    pub primary: u32,
    /// The kind-specific secondary count (see type docs).
    pub secondary: u32,
}

/// A typed geometric + adjacency signature of one entity (the inference
/// tier of RFC 0003).
///
/// Signatures are for *recovery* — imported models with no journal, or
/// journal gaps the caller knowingly accepts — never the primary path.
/// Everything about them resolves [`Provenance::Inferred`], and a
/// signature matching several entities is [`Resolution::Ambiguous`] —
/// never first-match.
///
/// Parameters are stored **quantized** (integer multiples of the capture
/// quantum, derived from the operation tolerance) so the signature is a
/// hashable value object; matching compares a candidate's raw parameters
/// against the stored multiples within one quantum, never by raw float
/// equality. Directions of orientation-free geometry (a cylinder or torus
/// axis, a circle normal) are sign-canonicalized before quantization so
/// the same surface captured twice signs identically; orientation-bearing
/// directions (a plane normal, a cone axis) are not. NURBS geometry
/// carries no analytic parameters — its signature is the type tag plus
/// adjacency, which usually resolves `Ambiguous` and is meant to.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct EntitySignature {
    /// The entity kind this signature describes.
    pub kind: EntityKind,
    /// Surface/curve type tag (`"plane"`, `"circle"`, …); vertices use
    /// `"vertex"`.
    pub type_tag: String,
    /// Quantized analytic parameters, in a fixed per-type order.
    pub params: Vec<i64>,
    /// The capture quantum as `f64` bits (bit-stable, hashable).
    pub quantum_bits: u64,
    /// Structural adjacency counts.
    pub adjacency: AdjacencySignature,
    /// For edges: the `(start, end)` vertex signatures, structural.
    pub endpoints: Option<Box<(Self, Self)>>,
}

impl EntitySignature {
    /// The quantum this signature was captured with.
    #[must_use]
    pub fn quantum(&self) -> f64 {
        f64::from_bits(self.quantum_bits)
    }

    /// The quantization an [`OperationContext`] implies (its linear
    /// tolerance) — the RFC-designated source; never raw float equality.
    ///
    /// [`OperationContext`]: remus_math::context::OperationContext
    #[must_use]
    pub fn context_quantum(context: &remus_math::context::OperationContext) -> f64 {
        context.tolerance.linear
    }

    /// Captures a face's signature.
    ///
    /// # Errors
    ///
    /// Returns a not-found error if the face or one of its wires is
    /// invalid.
    pub fn capture_face(
        topo: &Topology,
        face: crate::face::FaceId,
        quantum: f64,
    ) -> Result<Self, crate::TopologyError> {
        let face_data = topo.face(face)?;
        let mut edge_uses = 0u32;
        let mut wires = 0u32;
        for wire_id in
            std::iter::once(face_data.outer_wire()).chain(face_data.inner_wires().iter().copied())
        {
            let wire = topo.wire(wire_id)?;
            edge_uses =
                edge_uses.saturating_add(u32::try_from(wire.edges().len()).unwrap_or(u32::MAX));
            wires = wires.saturating_add(1);
        }
        Ok(Self {
            kind: EntityKind::Face,
            type_tag: face_data.surface().type_tag().to_owned(),
            params: quantize_all(&face_raw_params(face_data.surface(), quantum), quantum),
            quantum_bits: quantum.to_bits(),
            adjacency: AdjacencySignature {
                primary: edge_uses,
                secondary: wires,
            },
            endpoints: None,
        })
    }

    /// Captures an edge's signature, including its endpoint vertex
    /// signatures.
    ///
    /// # Errors
    ///
    /// Returns a not-found error if the edge or one of its vertices is
    /// invalid.
    pub fn capture_edge(
        topo: &Topology,
        edge: crate::edge::EdgeId,
        quantum: f64,
    ) -> Result<Self, crate::TopologyError> {
        let counts = adjacency_counts(topo);
        Self::capture_edge_with_counts(topo, edge, quantum, &counts)
    }

    fn capture_edge_with_counts(
        topo: &Topology,
        edge: crate::edge::EdgeId,
        quantum: f64,
        counts: &AdjacencyCounts,
    ) -> Result<Self, crate::TopologyError> {
        let edge_data = topo.edge(edge)?;
        let start = Self::capture_vertex_with_counts(topo, edge_data.start(), quantum, counts)?;
        let end = Self::capture_vertex_with_counts(topo, edge_data.end(), quantum, counts)?;
        // The in-plane axes mean nothing once the semi-axes agree within the
        // quantum: turning the frame then moves no point by more than one
        // quantum, so such an ellipse keeps the circular (legacy) arity.
        let include_ellipse_axes = matches!(
            edge_data.curve(),
            crate::edge::EdgeCurve::Ellipse(ellipse)
                if (ellipse.semi_major() - ellipse.semi_minor()).abs() > quantum
        );
        Ok(Self {
            kind: EntityKind::Edge,
            type_tag: edge_data.curve().type_tag().to_owned(),
            params: quantize_all(
                &edge_raw_params(edge_data.curve(), quantum, include_ellipse_axes),
                quantum,
            ),
            quantum_bits: quantum.to_bits(),
            adjacency: AdjacencySignature {
                primary: counts.edge_face_uses(edge.index()),
                secondary: 0,
            },
            endpoints: Some(Box::new((start, end))),
        })
    }

    /// Captures a vertex's signature.
    ///
    /// # Errors
    ///
    /// Returns a not-found error if the vertex is invalid.
    pub fn capture_vertex(
        topo: &Topology,
        vertex: crate::vertex::VertexId,
        quantum: f64,
    ) -> Result<Self, crate::TopologyError> {
        let counts = adjacency_counts(topo);
        Self::capture_vertex_with_counts(topo, vertex, quantum, &counts)
    }

    fn capture_vertex_with_counts(
        topo: &Topology,
        vertex: crate::vertex::VertexId,
        quantum: f64,
        counts: &AdjacencyCounts,
    ) -> Result<Self, crate::TopologyError> {
        let vertex_data = topo.vertex(vertex)?;
        let p = vertex_data.point();
        Ok(Self {
            kind: EntityKind::Vertex,
            type_tag: "vertex".to_owned(),
            params: quantize_all(&[p.x(), p.y(), p.z()], quantum),
            quantum_bits: quantum.to_bits(),
            adjacency: AdjacencySignature {
                primary: counts.vertex_edge_uses(vertex.index()),
                secondary: 0,
            },
            endpoints: None,
        })
    }

    /// Whether a candidate's raw description matches this signature: same
    /// type tag and adjacency, every raw parameter within one quantum of
    /// the stored multiple.
    fn matches_raw(
        &self,
        type_tag: &str,
        raw_params: &[f64],
        adjacency: AdjacencySignature,
    ) -> bool {
        if self.type_tag != type_tag || self.adjacency != adjacency {
            return false;
        }
        if self.params.len() != raw_params.len() {
            return false;
        }
        let quantum = self.quantum();
        if !(quantum.is_finite() && quantum > 0.0) {
            return false;
        }
        self.params.iter().zip(raw_params).all(|(&stored, &raw)| {
            #[allow(clippy::cast_precision_loss)]
            let center = stored as f64 * quantum;
            (raw - center).abs() <= quantum
        })
    }
}

/// Quantizes raw parameters to integer multiples of the quantum.
fn quantize_all(raw: &[f64], quantum: f64) -> Vec<i64> {
    raw.iter().map(|&value| quantize(value, quantum)).collect()
}

fn quantize(value: f64, quantum: f64) -> i64 {
    if !(quantum.is_finite() && quantum > 0.0) {
        return i64::MAX;
    }
    let scaled = (value / quantum).round();
    if !scaled.is_finite() {
        return i64::MAX;
    }
    // Guarded: the clamp keeps the cast in range.
    #[allow(clippy::cast_possible_truncation)]
    if scaled >= 9.2e18 {
        i64::MAX
    } else if scaled <= -9.2e18 {
        i64::MIN
    } else {
        scaled as i64
    }
}

/// Sign-canonicalizes an orientation-free direction: flipped so its first
/// component larger than the quantum is positive.
fn canonical_direction(v: remus_math::vec::Vec3, quantum: f64) -> remus_math::vec::Vec3 {
    for component in [v.x(), v.y(), v.z()] {
        if component.abs() > quantum {
            return if component < 0.0 { -v } else { v };
        }
    }
    v
}

/// A face surface's raw signature parameters, in a fixed per-type order.
fn face_raw_params(surface: &crate::face::FaceSurface, quantum: f64) -> Vec<f64> {
    use crate::face::FaceSurface;
    match surface {
        FaceSurface::Plane { normal, d } => vec![normal.x(), normal.y(), normal.z(), *d],
        FaceSurface::Cylinder(c) => {
            let axis = canonical_direction(c.axis(), quantum);
            // Anchor the axis at its point nearest the world origin so
            // two parameterizations of one cylinder sign identically.
            let anchor = c.axis().normalize().map_or_else(
                |_| c.origin(),
                |unit| {
                    let o = c.origin();
                    let along = o
                        .x()
                        .mul_add(unit.x(), o.y().mul_add(unit.y(), o.z() * unit.z()));
                    remus_math::vec::Point3::new(
                        unit.x().mul_add(-along, o.x()),
                        unit.y().mul_add(-along, o.y()),
                        unit.z().mul_add(-along, o.z()),
                    )
                },
            );
            vec![
                axis.x(),
                axis.y(),
                axis.z(),
                anchor.x(),
                anchor.y(),
                anchor.z(),
                c.radius(),
            ]
        }
        FaceSurface::Cone(c) => {
            let apex = c.apex();
            vec![
                c.axis().x(),
                c.axis().y(),
                c.axis().z(),
                apex.x(),
                apex.y(),
                apex.z(),
                c.half_angle(),
            ]
        }
        FaceSurface::Sphere(s) => {
            let center = s.center();
            vec![center.x(), center.y(), center.z(), s.radius()]
        }
        FaceSurface::Torus(t) => {
            let axis = canonical_direction(t.z_axis(), quantum);
            let center = t.center();
            vec![
                axis.x(),
                axis.y(),
                axis.z(),
                center.x(),
                center.y(),
                center.z(),
                t.major_radius(),
                t.minor_radius(),
            ]
        }
        FaceSurface::Nurbs(_) => Vec::new(),
    }
}

/// An edge curve's raw signature parameters, in a fixed per-type order.
///
/// `Line` carries no parameters on purpose: a line edge's geometry is its
/// endpoints, and the endpoint vertex signatures carry it. NURBS and the
/// open conics are tag-plus-endpoints only.
const LEGACY_ELLIPSE_PARAM_COUNT: usize = 8;

fn edge_raw_params(
    curve: &crate::edge::EdgeCurve,
    quantum: f64,
    include_ellipse_axes: bool,
) -> Vec<f64> {
    use crate::edge::EdgeCurve;
    match curve {
        EdgeCurve::Line
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => Vec::new(),
        EdgeCurve::Circle(c) => {
            let normal = canonical_direction(c.normal(), quantum);
            let center = c.center();
            vec![
                normal.x(),
                normal.y(),
                normal.z(),
                center.x(),
                center.y(),
                center.z(),
                c.radius(),
            ]
        }
        EdgeCurve::Ellipse(e) => {
            let normal = canonical_direction(e.normal(), quantum);
            let center = e.center();
            let mut params = vec![
                normal.x(),
                normal.y(),
                normal.z(),
                center.x(),
                center.y(),
                center.z(),
                e.semi_major(),
                e.semi_minor(),
            ];
            // The axes are unoriented lines: flipping either sign changes
            // the parameterization without moving the ellipse.
            if include_ellipse_axes {
                for axis in [e.u_axis(), e.v_axis()] {
                    params.extend(canonical_direction(axis, quantum).0);
                }
            }
            params
        }
    }
}

/// Global structural adjacency counts, built by one model walk.
struct AdjacencyCounts {
    edge_face_uses: std::collections::HashMap<usize, u32>,
    vertex_edge_uses: std::collections::HashMap<usize, u32>,
}

impl AdjacencyCounts {
    fn edge_face_uses(&self, edge_index: usize) -> u32 {
        self.edge_face_uses.get(&edge_index).copied().unwrap_or(0)
    }

    fn vertex_edge_uses(&self, vertex_index: usize) -> u32 {
        self.vertex_edge_uses
            .get(&vertex_index)
            .copied()
            .unwrap_or(0)
    }
}

fn adjacency_counts(topo: &Topology) -> AdjacencyCounts {
    let mut edge_face_uses: std::collections::HashMap<usize, u32> =
        std::collections::HashMap::new();
    for (_, face) in topo.faces().iter() {
        for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
        {
            if let Ok(wire) = topo.wire(wire_id) {
                for oriented in wire.edges() {
                    *edge_face_uses.entry(oriented.edge().index()).or_insert(0) += 1;
                }
            }
        }
    }
    let mut vertex_edge_uses: std::collections::HashMap<usize, u32> =
        std::collections::HashMap::new();
    for (_, edge) in topo.edges().iter() {
        *vertex_edge_uses.entry(edge.start().index()).or_insert(0) += 1;
        *vertex_edge_uses.entry(edge.end().index()).or_insert(0) += 1;
    }
    AdjacencyCounts {
        edge_face_uses,
        vertex_edge_uses,
    }
}

/// Resolves a signature against the current model (no journal chase:
/// signatures describe the present, not history).
fn resolve_signature(topo: &Topology, signature: &EntitySignature) -> Vec<EntityKey> {
    let counts = adjacency_counts(topo);
    let mut matches = Vec::new();
    match signature.kind {
        EntityKind::Face => {
            for (id, face) in topo.faces().iter() {
                let mut edge_uses = 0u32;
                let mut wires = 0u32;
                for wire_id in
                    std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
                {
                    if let Ok(wire) = topo.wire(wire_id) {
                        edge_uses = edge_uses
                            .saturating_add(u32::try_from(wire.edges().len()).unwrap_or(u32::MAX));
                    }
                    wires = wires.saturating_add(1);
                }
                let adjacency = AdjacencySignature {
                    primary: edge_uses,
                    secondary: wires,
                };
                let raw = face_raw_params(face.surface(), signature.quantum());
                if signature.matches_raw(face.surface().type_tag(), &raw, adjacency) {
                    matches.push(EntityKey::face(id.index()));
                }
            }
        }
        EntityKind::Edge => {
            for (id, edge) in topo.edges().iter() {
                let adjacency = AdjacencySignature {
                    primary: counts.edge_face_uses(id.index()),
                    secondary: 0,
                };
                // The reference selects the arity. Older captures and
                // exactly circular captures omit axes, while an oriented
                // reference can match a same-frame candidate that has become
                // circular within the radius quantum.
                let raw = edge_raw_params(
                    edge.curve(),
                    signature.quantum(),
                    signature.params.len() != LEGACY_ELLIPSE_PARAM_COUNT,
                );
                if !signature.matches_raw(edge.curve().type_tag(), &raw, adjacency) {
                    continue;
                }
                // Endpoint signatures are structural discriminators: both
                // must match in order (start, end).
                let endpoints_match = signature.endpoints.as_ref().is_none_or(|expected| {
                    vertex_matches(topo, &counts, edge.start(), &expected.0)
                        && vertex_matches(topo, &counts, edge.end(), &expected.1)
                });
                if endpoints_match {
                    matches.push(EntityKey::edge(id.index()));
                }
            }
        }
        EntityKind::Vertex => {
            for (id, _) in topo.vertices().iter() {
                if vertex_matches(topo, &counts, id, signature) {
                    matches.push(EntityKey::vertex(id.index()));
                }
            }
        }
    }
    matches.compact_sort_unstable();
    matches
}

fn vertex_matches(
    topo: &Topology,
    counts: &AdjacencyCounts,
    vertex: crate::vertex::VertexId,
    signature: &EntitySignature,
) -> bool {
    let Ok(vertex_data) = topo.vertex(vertex) else {
        return false;
    };
    let p = vertex_data.point();
    let adjacency = AdjacencySignature {
        primary: counts.vertex_edge_uses(vertex.index()),
        secondary: 0,
    };
    signature.matches_raw("vertex", &[p.x(), p.y(), p.z()], adjacency)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use crate::TopologyError;
    use crate::journal::{EventDraft, EvolutionDraft, UNJOURNALED_MUTATIONS};

    use super::*;

    /// A topology in which the synthetic keys these tests journal (faces,
    /// edges and vertices `0..64`) are live, allocated before any entry so
    /// the journal has no unjournaled tail. Every face is a plane.
    fn live_synthetic() -> Topology {
        use crate::edge::{Edge, EdgeCurve};
        use crate::face::{Face, FaceSurface};
        use crate::vertex::Vertex;
        use crate::wire::{OrientedEdge, Wire};
        use remus_math::vec::{Point3, Vec3};

        let mut topo = Topology::new();
        let vertex = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        for _ in 1..64 {
            topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        }
        for _ in 0..64 {
            let edge = topo.add_edge(Edge::new(vertex, vertex, EdgeCurve::Line));
            let wire =
                topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], false).unwrap());
            topo.add_face(Face::new(
                wire,
                Vec::new(),
                FaceSurface::Plane {
                    normal: Vec3::new(0.0, 0.0, 1.0),
                    d: 0.0,
                },
            ));
        }
        topo
    }

    /// Records one construction entry and returns its op id.
    fn record(
        topo: &mut Topology,
        kind: &str,
        events: Vec<(EntityKey, EventDraft)>,
        extra_scope: Vec<EntityKey>,
    ) -> OpId {
        let pending = topo.journal_begin(kind);
        let mut draft = EvolutionDraft::construction();
        draft.events = events;
        draft.add_scope(extra_scope);
        topo.journal_record_evolution(pending, draft).unwrap()
    }

    fn modified(from: usize, to: usize) -> (EntityKey, EventDraft) {
        (
            EntityKey::face(to),
            EventDraft::Modified {
                from: EntityKey::face(from),
            },
        )
    }

    #[test]
    fn operation_output_addresses_the_kth_output_of_the_kind() {
        let mut topo = live_synthetic();
        let op = record(
            &mut topo,
            "boolean_fuse",
            vec![
                (
                    EntityKey::face(10),
                    EventDraft::Generated {
                        sources: Vec::new(),
                    },
                ),
                (
                    EntityKey::edge(20),
                    EventDraft::Generated {
                        sources: Vec::new(),
                    },
                ),
                (EntityKey::face(3), EventDraft::Deleted),
                (
                    EntityKey::face(11),
                    EventDraft::Generated {
                        sources: Vec::new(),
                    },
                ),
            ],
            Vec::new(),
        );

        // Face outputs are faces 10 and 11 (deleted face 3 is an input,
        // edge 20 is another kind), in event (ordinal) order.
        let r = resolve(
            &topo,
            &PersistentRef::operation_output(op, EntityKind::Face, 0),
        );
        assert_eq!(
            r,
            Resolution::Bound {
                entity: EntityKey::face(10),
                provenance: Provenance::Construction
            }
        );
        let r = resolve(
            &topo,
            &PersistentRef::operation_output(op, EntityKind::Face, 1),
        );
        assert_eq!(
            r,
            Resolution::Bound {
                entity: EntityKey::face(11),
                provenance: Provenance::Construction
            }
        );
        let r = resolve(
            &topo,
            &PersistentRef::operation_output(op, EntityKind::Edge, 0),
        );
        assert_eq!(
            r,
            Resolution::Bound {
                entity: EntityKey::edge(20),
                provenance: Provenance::Construction
            }
        );
        // Out of range is diagnosable, not "not found".
        let r = resolve(
            &topo,
            &PersistentRef::operation_output(op, EntityKind::Face, 2),
        );
        assert!(matches!(r, Resolution::NoMatch { ref reason } if reason.contains("out of range")));
    }

    #[test]
    fn lineage_follows_modified_chains_to_the_present() {
        let mut topo = live_synthetic();
        let op = record(
            &mut topo,
            "op_a",
            vec![(
                EntityKey::face(1),
                EventDraft::Generated {
                    sources: Vec::new(),
                },
            )],
            Vec::new(),
        );
        record(&mut topo, "op_b", vec![modified(1, 5)], Vec::new());
        record(&mut topo, "op_c", vec![modified(5, 9)], Vec::new());

        let r = resolve(
            &topo,
            &PersistentRef::operation_output(op, EntityKind::Face, 0),
        );
        assert_eq!(
            r,
            Resolution::Bound {
                entity: EntityKey::face(9),
                provenance: Provenance::Construction
            }
        );
    }

    #[test]
    fn a_split_resolves_bound_many_over_all_pieces() {
        let mut topo = live_synthetic();
        let op = record(
            &mut topo,
            "op_a",
            vec![(
                EntityKey::face(1),
                EventDraft::Generated {
                    sources: Vec::new(),
                },
            )],
            Vec::new(),
        );
        record(
            &mut topo,
            "boolean_cut",
            vec![modified(1, 7), modified(1, 8)],
            Vec::new(),
        );

        let r = resolve(
            &topo,
            &PersistentRef::operation_output(op, EntityKind::Face, 0),
        );
        assert_eq!(
            r,
            Resolution::BoundMany {
                entities: vec![EntityKey::face(7), EntityKey::face(8)],
                provenance: Provenance::Construction
            }
        );
    }

    #[test]
    fn a_merge_resolves_every_input_to_the_merged_entity() {
        let mut topo = live_synthetic();
        let op = record(
            &mut topo,
            "op_a",
            vec![
                (
                    EntityKey::face(1),
                    EventDraft::Generated {
                        sources: Vec::new(),
                    },
                ),
                (
                    EntityKey::face(2),
                    EventDraft::Generated {
                        sources: Vec::new(),
                    },
                ),
            ],
            Vec::new(),
        );
        record(
            &mut topo,
            "unify_same_domain",
            vec![(
                EntityKey::face(9),
                EventDraft::Merged {
                    from: vec![EntityKey::face(1), EntityKey::face(2)],
                },
            )],
            Vec::new(),
        );

        for index in 0..2 {
            let r = resolve(
                &topo,
                &PersistentRef::operation_output(op, EntityKind::Face, index),
            );
            assert_eq!(
                r,
                Resolution::Bound {
                    entity: EntityKey::face(9),
                    provenance: Provenance::Construction
                },
                "both merge inputs resolve to the merged face"
            );
        }
    }

    #[test]
    fn a_deleted_target_dangles_naming_the_deleting_operation() {
        let mut topo = Topology::new();
        let op = record(
            &mut topo,
            "op_a",
            vec![(
                EntityKey::face(1),
                EventDraft::Generated {
                    sources: Vec::new(),
                },
            )],
            Vec::new(),
        );
        let deleter = record(
            &mut topo,
            "boolean_cut",
            vec![(EntityKey::face(1), EventDraft::Deleted)],
            Vec::new(),
        );

        let r = resolve(
            &topo,
            &PersistentRef::operation_output(op, EntityKind::Face, 0),
        );
        assert_eq!(
            r,
            Resolution::Dangling {
                deleted_at: deleter
            }
        );
        let err = r.into_entities().unwrap_err();
        assert!(
            matches!(err, TopologyError::RefDangling { deleted_at } if deleted_at == deleter.value())
        );
    }

    #[test]
    fn an_explicit_barrier_fails_closed_naming_the_operation() {
        let mut topo = Topology::new();
        let op = record(
            &mut topo,
            "op_a",
            vec![(
                EntityKey::face(1),
                EventDraft::Generated {
                    sources: Vec::new(),
                },
            )],
            Vec::new(),
        );
        let pending = topo.journal_begin("offset_solid");
        let barrier = topo.journal_record_barrier(pending, vec![EntityKey::face(1)]);

        let r = resolve(
            &topo,
            &PersistentRef::operation_output(op, EntityKind::Face, 0),
        );
        assert_eq!(
            r,
            Resolution::UnresolvedAcrossOperation {
                op: barrier,
                kind: "offset_solid".to_owned()
            }
        );
    }

    #[test]
    fn entities_outside_an_entry_scope_carry_through_unchanged() {
        let mut topo = live_synthetic();
        let op = record(
            &mut topo,
            "op_a",
            vec![(
                EntityKey::face(1),
                EventDraft::Generated {
                    sources: Vec::new(),
                },
            )],
            Vec::new(),
        );
        // A later operation on a DIFFERENT solid: face 1 is not in its
        // scope, so the reference survives it — this is what makes the
        // journal usable on multi-body models.
        record(
            &mut topo,
            "boolean_fuse",
            vec![modified(50, 60)],
            vec![EntityKey::face(51), EntityKey::edge(52)],
        );

        let r = resolve(
            &topo,
            &PersistentRef::operation_output(op, EntityKind::Face, 0),
        );
        assert_eq!(
            r,
            Resolution::Bound {
                entity: EntityKey::face(1),
                provenance: Provenance::Construction
            }
        );
    }

    #[test]
    fn in_scope_entities_without_a_claim_are_severed() {
        let mut topo = Topology::new();
        let op = record(
            &mut topo,
            "op_a",
            vec![(
                EntityKey::face(1),
                EventDraft::Generated {
                    sources: Vec::new(),
                },
            )],
            Vec::new(),
        );
        // A faces-partial entry that declares face 1 in scope but makes
        // no claim about it (the fillet-rebuilt-my-edges case).
        let severer = record(
            &mut topo,
            "fillet",
            vec![modified(2, 3)],
            vec![EntityKey::face(1)],
        );

        let r = resolve(
            &topo,
            &PersistentRef::operation_output(op, EntityKind::Face, 0),
        );
        assert_eq!(
            r,
            Resolution::UnresolvedAcrossOperation {
                op: severer,
                kind: "fillet".to_owned()
            },
            "absent claims are gaps within the declared scope"
        );
    }

    #[test]
    fn an_unresolved_output_contests_every_candidate() {
        let mut topo = Topology::new();
        let op = record(
            &mut topo,
            "op_a",
            vec![(
                EntityKey::face(1),
                EventDraft::Generated {
                    sources: Vec::new(),
                },
            )],
            Vec::new(),
        );
        // Face 1 flowed into face 7 — but output 8 might ALSO be face 1;
        // following the claim would risk a wrong binding.
        let contester = record(
            &mut topo,
            "boolean_fuse",
            vec![
                modified(1, 7),
                (
                    EntityKey::face(8),
                    EventDraft::Unresolved {
                        candidates: vec![EntityKey::face(1)],
                    },
                ),
            ],
            Vec::new(),
        );

        let r = resolve(
            &topo,
            &PersistentRef::operation_output(op, EntityKind::Face, 0),
        );
        assert_eq!(
            r,
            Resolution::UnresolvedAcrossOperation {
                op: contester,
                kind: "boolean_fuse".to_owned()
            }
        );
    }

    #[test]
    fn a_geometry_origin_hop_downgrades_provenance_to_inferred() {
        let mut topo = live_synthetic();
        let op = record(
            &mut topo,
            "op_a",
            vec![(
                EntityKey::face(1),
                EventDraft::Generated {
                    sources: Vec::new(),
                },
            )],
            Vec::new(),
        );
        let pending = topo.journal_begin("legacy_fillet");
        let mut draft = EvolutionDraft::geometry();
        draft.push(
            EntityKey::face(5),
            EventDraft::Modified {
                from: EntityKey::face(1),
            },
        );
        topo.journal_record_evolution(pending, draft).unwrap();

        let r = resolve(
            &topo,
            &PersistentRef::operation_output(op, EntityKind::Face, 0),
        );
        assert_eq!(
            r,
            Resolution::Bound {
                entity: EntityKey::face(5),
                provenance: Provenance::Inferred
            },
            "a chain that rode on inference must say so"
        );
    }

    #[test]
    fn a_rolled_back_operation_id_resolves_unknown_never_rebinds() {
        let mut topo = Topology::new();
        record(
            &mut topo,
            "op_a",
            vec![(
                EntityKey::face(1),
                EventDraft::Generated {
                    sources: Vec::new(),
                },
            )],
            Vec::new(),
        );
        let snapshot = topo.clone();
        let rolled_back = record(&mut topo, "op_b", vec![modified(1, 5)], Vec::new());
        topo.restore_preserving_handle_slots(&snapshot);
        // A new operation after the rollback — its id is fresh, never the
        // rolled-back one.
        let fresh = record(&mut topo, "op_c", vec![modified(1, 6)], Vec::new());
        assert_ne!(fresh, rolled_back);

        let r = resolve(
            &topo,
            &PersistentRef::operation_output(rolled_back, EntityKind::Face, 0),
        );
        assert_eq!(r, Resolution::UnknownOperation { op: rolled_back });
    }

    #[test]
    fn lineage_of_wraps_without_changing_meaning() {
        let mut topo = Topology::new();
        let op = record(
            &mut topo,
            "op_a",
            vec![(
                EntityKey::face(1),
                EventDraft::Generated {
                    sources: Vec::new(),
                },
            )],
            Vec::new(),
        );
        record(&mut topo, "op_b", vec![modified(1, 5)], Vec::new());

        let base = PersistentRef::operation_output(op, EntityKind::Face, 0);
        let wrapped = PersistentRef::lineage_of(base.clone());
        assert_eq!(resolve(&topo, &base), resolve(&topo, &wrapped));
    }

    #[test]
    fn anchoring_on_a_barrier_entry_reports_no_outputs() {
        let mut topo = Topology::new();
        let pending = topo.journal_begin("offset_solid");
        let barrier = topo.journal_record_barrier(pending, vec![EntityKey::face(1)]);

        let r = resolve(
            &topo,
            &PersistentRef::operation_output(barrier, EntityKind::Face, 0),
        );
        assert!(matches!(r, Resolution::NoMatch { ref reason } if reason.contains("barrier")));
    }

    #[test]
    fn a_global_barrier_severs_resolution() {
        let mut topo = Topology::new();
        let op = record(
            &mut topo,
            "op_a",
            vec![(
                EntityKey::face(1),
                EventDraft::Generated {
                    sources: Vec::new(),
                },
            )],
            Vec::new(),
        );
        // Unjournaled mutation → synthetic global barrier at next begin.
        topo.add_vertex(crate::vertex::Vertex::new(
            remus_math::vec::Point3::new(0.0, 0.0, 0.0),
            1e-7,
        ));
        record(&mut topo, "op_b", vec![modified(50, 51)], Vec::new());

        let r = resolve(
            &topo,
            &PersistentRef::operation_output(op, EntityKind::Face, 0),
        );
        assert!(
            matches!(
                r,
                Resolution::UnresolvedAcrossOperation { ref kind, .. }
                    if kind == UNJOURNALED_MUTATIONS
            ),
            "{r:?}"
        );
    }

    /// A journaled triangle solid: the reference to its face, the face and
    /// the solid.
    fn journaled_triangle_solid(
        topo: &mut Topology,
    ) -> (PersistentRef, crate::face::FaceId, crate::solid::SolidId) {
        let (face, _) = triangle_face(topo);
        let shell = topo.add_shell(crate::shell::Shell::new(vec![face]).unwrap());
        let solid = topo.add_solid(crate::solid::Solid::new(shell, Vec::new()));
        let op = record(
            topo,
            "op_a",
            vec![(
                EntityKey::face(face.index()),
                EventDraft::Generated {
                    sources: Vec::new(),
                },
            )],
            Vec::new(),
        );
        let reference = PersistentRef::operation_output(op, EntityKind::Face, 0);
        assert_eq!(
            resolve(topo, &reference),
            Resolution::Bound {
                entity: EntityKey::face(face.index()),
                provenance: Provenance::Construction
            }
        );
        (reference, face, solid)
    }

    /// TOPO-2: mutations after the newest entry are the global barrier the
    /// next `journal_begin` records. Resolution must sever on them already,
    /// never bind the face an unjournaled delete retired.
    #[test]
    fn an_unjournaled_tail_fails_closed() {
        let mut topo = Topology::new();
        let (reference, face, solid) = journaled_triangle_solid(&mut topo);
        topo.delete_solid(solid).unwrap();
        assert!(topo.face(face).is_err());
        let r = resolve(&topo, &reference);
        assert!(
            matches!(r, Resolution::Stale { ref reason } if reason.contains("unjournaled")),
            "{r:?}"
        );
        assert!(matches!(
            r.into_entities(),
            Err(TopologyError::RefStale { .. })
        ));

        // Once journaled, the same gap is the global barrier it always was.
        record(&mut topo, "op_b", vec![modified(90, 91)], Vec::new());
        assert!(matches!(
            resolve(&topo, &reference),
            Resolution::UnresolvedAcrossOperation { ref kind, .. } if kind == UNJOURNALED_MUTATIONS
        ));
    }

    /// TOPO-2: a tail fails closed whatever it touched — its scope is
    /// unknown, exactly like the global barrier it becomes.
    #[test]
    fn an_unjournaled_tail_severs_untouched_entities_too() {
        let mut topo = Topology::new();
        let (reference, face, _) = journaled_triangle_solid(&mut topo);
        topo.add_vertex(crate::vertex::Vertex::new(
            remus_math::vec::Point3::new(5.0, 5.0, 5.0),
            1e-7,
        ));
        assert!(topo.face(face).is_ok());
        let r = resolve(&topo, &reference);
        assert!(matches!(r, Resolution::Stale { .. }), "{r:?}");
    }

    /// TOPO-2: a checkpoint restore keeps a retirement made after the
    /// checkpoint while the journal and the tick count roll back with it,
    /// so the history describes a face the model no longer has. There is
    /// no tail; liveness alone must refuse the binding.
    #[test]
    fn a_lineage_ending_on_a_retired_entity_fails_closed() {
        let mut topo = Topology::new();
        let (reference, face, solid) = journaled_triangle_solid(&mut topo);
        let checkpoint = topo.clone();
        topo.delete_solid(solid).unwrap();
        topo.restore_preserving_handle_slots(&checkpoint);
        assert!(
            topo.face(face).is_err(),
            "checkpoint retirements are sticky"
        );
        assert_eq!(
            topo.journal().entries().last().unwrap().ticks_after(),
            topo.mutation_ticks(),
            "no unjournaled tail"
        );
        let stale = Resolution::Stale {
            reason: format!("face {} is not live", face.index()),
        };
        assert_eq!(resolve(&topo, &reference), stale);
        assert_eq!(
            resolve(&topo, &PersistentRef::lineage_of(reference)),
            stale,
            "wrapping the reference changes nothing"
        );
    }

    /// TOPO-2: one retired piece of a split leaves the history unable to
    /// vouch for the set, so the reference fails closed instead of binding
    /// the surviving piece alone.
    #[test]
    fn a_split_with_a_retired_piece_fails_closed() {
        let mut topo = live_synthetic();
        let piece = topo.face_id_from_index(8).unwrap();
        let shell = topo.add_shell(crate::shell::Shell::new(vec![piece]).unwrap());
        let solid = topo.add_solid(crate::solid::Solid::new(shell, Vec::new()));
        let op = record(
            &mut topo,
            "op_a",
            vec![(
                EntityKey::face(1),
                EventDraft::Generated {
                    sources: Vec::new(),
                },
            )],
            Vec::new(),
        );
        record(
            &mut topo,
            "boolean_cut",
            vec![modified(1, 7), modified(1, 8)],
            Vec::new(),
        );
        let checkpoint = topo.clone();
        topo.delete_solid(solid).unwrap();
        topo.restore_preserving_handle_slots(&checkpoint);
        assert!(topo.face(piece).is_err());
        assert_eq!(
            resolve(
                &topo,
                &PersistentRef::operation_output(op, EntityKind::Face, 0)
            ),
            Resolution::Stale {
                reason: "face 8 is not live".to_owned()
            }
        );
    }

    // ── Signature tier (Stage 3) ────────────────────────────────────────

    const QUANTUM: f64 = 1e-7;

    fn topo_with_vertex(x: f64) -> (Topology, crate::VertexId) {
        let mut topo = Topology::new();
        let v = topo.add_vertex(crate::vertex::Vertex::new(
            remus_math::vec::Point3::new(x, 2.0, 3.0),
            1e-7,
        ));
        (topo, v)
    }

    #[test]
    fn vertex_signature_binds_within_one_quantum_across_topologies() {
        let (topo_a, v) = topo_with_vertex(1.0);
        let signature = EntitySignature::capture_vertex(&topo_a, v, QUANTUM).unwrap();

        // A different topology whose vertex sits within one quantum.
        let (topo_b, v_b) = topo_with_vertex(1.0 + 0.4 * QUANTUM);
        let r = resolve(&topo_b, &PersistentRef::signature(signature.clone()));
        assert_eq!(
            r,
            Resolution::Bound {
                entity: EntityKey::vertex(v_b.index()),
                provenance: Provenance::Inferred
            },
            "signatures are tolerance-aware and always inferred"
        );

        // Beyond the window: no match, never a nearest-pick.
        let (topo_c, _) = topo_with_vertex(1.0 + 3.0 * QUANTUM);
        let r = resolve(&topo_c, &PersistentRef::signature(signature));
        assert!(matches!(r, Resolution::NoMatch { .. }), "{r:?}");
    }

    #[test]
    fn identical_entities_are_ambiguous_never_first_match() {
        let mut topo = Topology::new();
        let p = remus_math::vec::Point3::new(1.0, 1.0, 1.0);
        let a = topo.add_vertex(crate::vertex::Vertex::new(p, 1e-7));
        let b = topo.add_vertex(crate::vertex::Vertex::new(p, 1e-7));
        let signature = EntitySignature::capture_vertex(&topo, a, QUANTUM).unwrap();

        let r = resolve(&topo, &PersistentRef::signature(signature));
        let Resolution::Ambiguous { candidates, .. } = &r else {
            panic!("two identical vertices must be ambiguous: {r:?}");
        };
        assert_eq!(
            candidates,
            &vec![EntityKey::vertex(a.index()), EntityKey::vertex(b.index())]
        );
        let err = r.into_entities().unwrap_err();
        assert!(matches!(
            err,
            TopologyError::RefAmbiguous { candidates: 2, .. }
        ));
    }

    #[test]
    fn edge_signatures_discriminate_by_endpoints() {
        use crate::edge::{Edge, EdgeCurve};

        // Two parallel line edges: identical curve type (Line carries no
        // parameters), identical adjacency — only the endpoint vertex
        // signatures tell them apart.
        let mut topo = Topology::new();
        let mk = |topo: &mut Topology, y: f64| {
            let a = topo.add_vertex(crate::vertex::Vertex::new(
                remus_math::vec::Point3::new(0.0, y, 0.0),
                1e-7,
            ));
            let b = topo.add_vertex(crate::vertex::Vertex::new(
                remus_math::vec::Point3::new(1.0, y, 0.0),
                1e-7,
            ));
            topo.add_edge(Edge::new(a, b, EdgeCurve::Line))
        };
        let e0 = mk(&mut topo, 0.0);
        let e1 = mk(&mut topo, 5.0);

        for (edge, other) in [(e0, e1), (e1, e0)] {
            let signature = EntitySignature::capture_edge(&topo, edge, QUANTUM).unwrap();
            let r = resolve(&topo, &PersistentRef::signature(signature));
            assert_eq!(
                r,
                Resolution::Bound {
                    entity: EntityKey::edge(edge.index()),
                    provenance: Provenance::Inferred
                },
                "endpoints must separate parallel lines (not {other:?})"
            );
        }
    }

    #[test]
    fn signature_kind_must_match_the_reference_kind() {
        let (topo, v) = topo_with_vertex(1.0);
        let signature = EntitySignature::capture_vertex(&topo, v, QUANTUM).unwrap();
        let mut reference = PersistentRef::signature(signature);
        reference.entity_kind = EntityKind::Face;
        let r = resolve(&topo, &reference);
        assert!(
            matches!(r, Resolution::NoMatch { ref reason } if reason.contains("describes a vertex")),
            "{r:?}"
        );
    }

    #[test]
    fn quantization_is_total_and_poisoned_on_nonsense() {
        assert_eq!(quantize(1.0, 0.0), i64::MAX, "zero quantum cannot match");
        assert_eq!(quantize(f64::NAN, 1e-7), i64::MAX);
        assert_eq!(quantize(f64::INFINITY, 1e-7), i64::MAX);
        assert_eq!(quantize(-1e30, 1e-9), i64::MIN, "clamped, not wrapped");
        assert_eq!(quantize(2.5e-7, 1e-7), 3, "round to nearest multiple");
    }

    #[test]
    fn a_discriminator_that_empties_the_set_reports_itself() {
        let mut topo = live_synthetic();
        let op = record(
            &mut topo,
            "op_a",
            vec![(
                EntityKey::face(1),
                EventDraft::Generated {
                    sources: Vec::new(),
                },
            )],
            Vec::new(),
        );
        // Face 1 is a plane, so a cylinder filter eliminates it.
        let reference = PersistentRef::operation_output(op, EntityKind::Face, 0)
            .with_discriminator(Discriminator::SurfaceType("cylinder".into()));
        let r = resolve(&topo, &reference);
        assert!(
            matches!(r, Resolution::NoMatch { ref reason } if reason.contains("surface_type:cylinder")),
            "{r:?}"
        );
        let err = r.into_entities().unwrap_err();
        assert!(matches!(err, TopologyError::RefNoMatch { .. }));
    }

    // ── Stage 2 chase: sibling claims, kind filtering ───────────────────

    #[test]
    fn sibling_claims_in_one_entry_do_not_leak_into_this_lineage() {
        let mut topo = live_synthetic();
        let op = record(
            &mut topo,
            "op_a",
            (1..=4)
                .map(|index| {
                    (
                        EntityKey::face(index),
                        EventDraft::Generated {
                            sources: Vec::new(),
                        },
                    )
                })
                .collect(),
            Vec::new(),
        );
        // One entry that, in the same breath, modifies face 1, deletes an
        // unrelated face 2, and merges faces 3 and 4 into face 9. Only the
        // claim naming face 1 may move face 1's lineage.
        record(
            &mut topo,
            "boolean_fuse",
            vec![
                modified(1, 5),
                (EntityKey::face(2), EventDraft::Deleted),
                (
                    EntityKey::face(9),
                    EventDraft::Merged {
                        from: vec![EntityKey::face(3), EntityKey::face(4)],
                    },
                ),
            ],
            Vec::new(),
        );

        let r = resolve(
            &topo,
            &PersistentRef::operation_output(op, EntityKind::Face, 0),
        );
        assert_eq!(
            r,
            Resolution::Bound {
                entity: EntityKey::face(5),
                provenance: Provenance::Construction
            },
            "a deletion and a merge of other entities are not claims about this one"
        );
    }

    #[test]
    fn a_lineage_hop_into_another_kind_binds_nothing_rather_than_the_wrong_entity() {
        let mut topo = Topology::new();
        let op = record(
            &mut topo,
            "op_a",
            vec![(
                EntityKey::face(1),
                EventDraft::Generated {
                    sources: Vec::new(),
                },
            )],
            Vec::new(),
        );
        // A (defective) record claiming the face flowed into an edge. The
        // face reference must not bind that edge: wrong is worse than none.
        record(
            &mut topo,
            "section",
            vec![(
                EntityKey::edge(7),
                EventDraft::Merged {
                    from: vec![EntityKey::face(1)],
                },
            )],
            Vec::new(),
        );

        let r = resolve(
            &topo,
            &PersistentRef::operation_output(op, EntityKind::Face, 0),
        );
        assert!(
            matches!(r, Resolution::NoMatch { ref reason } if reason.contains("no entity survived")),
            "{r:?}"
        );
    }

    // ── Discriminators over live geometry ───────────────────────────────

    /// A triangle face on `z = 0` plus its three line edges; returns the
    /// face and the first edge.
    fn triangle_face(topo: &mut Topology) -> (crate::face::FaceId, crate::edge::EdgeId) {
        use crate::edge::{Edge, EdgeCurve};
        use crate::face::{Face, FaceSurface};
        use crate::vertex::Vertex;
        use crate::wire::{OrientedEdge, Wire};
        use remus_math::vec::{Point3, Vec3};

        let v0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let v1 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let v2 = topo.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 0.0), 1e-7));
        let e0 = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
        let e1 = topo.add_edge(Edge::new(v1, v2, EdgeCurve::Line));
        let e2 = topo.add_edge(Edge::new(v2, v0, EdgeCurve::Line));
        let wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(e0, true),
                    OrientedEdge::new(e1, true),
                    OrientedEdge::new(e2, true),
                ],
                true,
            )
            .unwrap(),
        );
        let face = topo.add_face(Face::new(
            wire,
            Vec::new(),
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        (face, e0)
    }

    #[test]
    fn discriminators_filter_by_kind_and_by_geometry_type() {
        let mut topo = Topology::new();
        let (face, edge) = triangle_face(&mut topo);
        let op = record(
            &mut topo,
            "extrude",
            vec![
                (
                    EntityKey::face(face.index()),
                    EventDraft::Generated {
                        sources: Vec::new(),
                    },
                ),
                (
                    EntityKey::edge(edge.index()),
                    EventDraft::Generated {
                        sources: Vec::new(),
                    },
                ),
            ],
            Vec::new(),
        );
        let face_ref = PersistentRef::operation_output(op, EntityKind::Face, 0);
        let edge_ref = PersistentRef::operation_output(op, EntityKind::Edge, 0);

        // A matching tag keeps the candidate.
        assert_eq!(
            resolve(
                &topo,
                &face_ref
                    .clone()
                    .with_discriminator(Discriminator::SurfaceType("plane".into()))
            ),
            Resolution::Bound {
                entity: EntityKey::face(face.index()),
                provenance: Provenance::Construction
            }
        );
        assert_eq!(
            resolve(
                &topo,
                &edge_ref
                    .clone()
                    .with_discriminator(Discriminator::CurveType("line".into()))
            ),
            Resolution::Bound {
                entity: EntityKey::edge(edge.index()),
                provenance: Provenance::Construction
            }
        );

        // A non-matching tag eliminates it.
        for (reference, discriminator) in [
            (&face_ref, Discriminator::SurfaceType("cylinder".into())),
            (&edge_ref, Discriminator::CurveType("circle".into())),
            // A curve filter never keeps a face (nor a surface filter an
            // edge) just because some edge shares its arena index.
            (&face_ref, Discriminator::CurveType("line".into())),
            (&edge_ref, Discriminator::SurfaceType("plane".into())),
        ] {
            let described = discriminator.describe();
            let r = resolve(&topo, &reference.clone().with_discriminator(discriminator));
            assert!(
                matches!(r, Resolution::NoMatch { ref reason } if reason.contains(&described)),
                "{described}: {r:?}"
            );
        }
    }

    #[test]
    fn resolved_face_attributes_follow_the_binding() {
        use crate::attributes::EntityAttributes;

        let mut topo = Topology::new();
        let (face, edge) = triangle_face(&mut topo);
        topo.set_face_attributes(
            face,
            EntityAttributes {
                name: Some("seat".to_owned()),
                color: None,
            },
        )
        .unwrap();
        let op = record(
            &mut topo,
            "extrude",
            vec![
                (
                    EntityKey::face(face.index()),
                    EventDraft::Generated {
                        sources: Vec::new(),
                    },
                ),
                (
                    EntityKey::edge(edge.index()),
                    EventDraft::Generated {
                        sources: Vec::new(),
                    },
                ),
            ],
            Vec::new(),
        );

        let bound = resolve_face_attributes(
            &topo,
            &PersistentRef::operation_output(op, EntityKind::Face, 0),
        )
        .unwrap();
        assert_eq!(bound.len(), 1, "the binding must be reported, not dropped");
        assert_eq!(bound[0].0, EntityKey::face(face.index()));
        assert_eq!(
            bound[0].1.and_then(|attributes| attributes.name.as_deref()),
            Some("seat"),
            "a face binding reads the face's attributes"
        );

        // A non-face binding carries no attributes (v1 store scope).
        let bound = resolve_face_attributes(
            &topo,
            &PersistentRef::operation_output(op, EntityKind::Edge, 0),
        )
        .unwrap();
        assert_eq!(bound.len(), 1);
        assert!(bound[0].1.is_none());
    }

    // ── Signature capture and matching ──────────────────────────────────

    #[test]
    fn context_quantum_is_the_context_linear_tolerance() {
        let mut context = remus_math::context::OperationContext::new();
        context.tolerance.linear = 2.5e-4;
        let quantum = EntitySignature::context_quantum(&context);
        assert!(
            (quantum - 2.5e-4).abs() < f64::EPSILON,
            "the quantum is the context's linear tolerance, got {quantum}"
        );
    }

    #[test]
    fn a_quantum_that_is_not_positive_never_matches_anything() {
        let mut topo = Topology::new();
        let v = topo.add_vertex(crate::vertex::Vertex::new(
            remus_math::vec::Point3::new(0.0, 0.0, 0.0),
            1e-7,
        ));
        // Every stored parameter is the poison value and the quantum is
        // degenerate: matching must refuse outright rather than let a
        // zero-width window admit the origin.
        let signature = EntitySignature::capture_vertex(&topo, v, 0.0).unwrap();
        let r = resolve(&topo, &PersistentRef::signature(signature));
        assert!(matches!(r, Resolution::NoMatch { .. }), "{r:?}");
    }

    #[test]
    fn quantize_refuses_a_negative_quantum() {
        assert_eq!(quantize(2.0, -1.0), i64::MAX, "negative quantum is poison");
    }

    #[test]
    fn canonical_direction_flips_on_the_first_component_beyond_the_quantum() {
        use remus_math::vec::Vec3;

        let components = |v: Vec3| (v.x(), v.y(), v.z());

        // The first significant component is negative: the whole vector
        // flips, so both parameterizations of one axis sign identically.
        assert_eq!(
            components(canonical_direction(Vec3::new(-1.0, 0.0, 0.0), 1e-7)),
            (1.0, 0.0, 0.0)
        );
        assert_eq!(
            components(canonical_direction(Vec3::new(0.0, 0.0, -2.0), 1e-7)),
            (0.0, 0.0, 2.0),
            "components at or below the quantum are skipped, not decided on"
        );
        // Already positive: unchanged.
        assert_eq!(
            components(canonical_direction(Vec3::new(0.0, 3.0, -4.0), 1e-7)),
            (0.0, 3.0, -4.0)
        );
        // A component exactly at the quantum is not "beyond" it: the
        // decision falls to the next significant component.
        assert_eq!(
            components(canonical_direction(Vec3::new(-1e-7, 0.0, 1.0), 1e-7)),
            (-1e-7, 0.0, 1.0)
        );
    }

    /// Adds a one-edge open wire (fresh vertices) usable as a face boundary.
    fn stub_wire(topo: &mut Topology, tag: f64) -> crate::wire::WireId {
        use crate::edge::{Edge, EdgeCurve};
        use crate::vertex::Vertex;
        use crate::wire::{OrientedEdge, Wire};
        use remus_math::vec::Point3;

        let a = topo.add_vertex(Vertex::new(Point3::new(tag, 0.0, 0.0), 1e-7));
        let b = topo.add_vertex(Vertex::new(Point3::new(tag, 1.0, 0.0), 1e-7));
        let e = topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
        topo.add_wire(Wire::new(vec![OrientedEdge::new(e, true)], false).unwrap())
    }

    #[test]
    fn face_signatures_separate_planes_by_their_surface_parameters() {
        use crate::face::{Face, FaceSurface};
        use remus_math::vec::Vec3;

        let mut topo = Topology::new();
        let w0 = stub_wire(&mut topo, 0.0);
        let w1 = stub_wire(&mut topo, 10.0);
        // Same normal, same adjacency (one wire, one edge use): only the
        // plane offset tells the two faces apart.
        let near = topo.add_face(Face::new(
            w0,
            Vec::new(),
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        let far = topo.add_face(Face::new(
            w1,
            Vec::new(),
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 5.0,
            },
        ));
        assert_ne!(near, far);

        let signature = EntitySignature::capture_face(&topo, near, QUANTUM).unwrap();
        let r = resolve(&topo, &PersistentRef::signature(signature));
        assert_eq!(
            r,
            Resolution::Bound {
                entity: EntityKey::face(near.index()),
                provenance: Provenance::Inferred
            },
            "surface parameters must discriminate, {r:?}"
        );
    }

    #[test]
    fn cylinder_signatures_are_stable_across_axis_reparameterization() {
        use crate::face::{Face, FaceSurface};
        use remus_math::surfaces::CylindricalSurface;
        use remus_math::vec::{Point3, Vec3};

        let axis = Vec3::new(1.0, 2.0, 2.0);
        let mut topo = Topology::new();
        let w0 = stub_wire(&mut topo, 0.0);
        let w1 = stub_wire(&mut topo, 10.0);
        // One and the same infinite cylinder, described from two origins
        // three units apart along its own axis.
        let at_origin = topo.add_face(Face::new(
            w0,
            Vec::new(),
            FaceSurface::Cylinder(
                CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), axis, 1.0).unwrap(),
            ),
        ));
        let shifted = topo.add_face(Face::new(
            w1,
            Vec::new(),
            FaceSurface::Cylinder(
                CylindricalSurface::new(Point3::new(1.0, 2.0, 2.0), axis, 1.0).unwrap(),
            ),
        ));

        let signature = EntitySignature::capture_face(&topo, at_origin, QUANTUM).unwrap();
        let r = resolve(&topo, &PersistentRef::signature(signature));
        let Resolution::Ambiguous { candidates, .. } = &r else {
            panic!("both parameterizations must sign identically: {r:?}");
        };
        assert_eq!(
            candidates,
            &vec![
                EntityKey::face(at_origin.index()),
                EntityKey::face(shifted.index())
            ]
        );
    }

    #[test]
    fn edge_signatures_separate_circles_sharing_their_endpoints() {
        use crate::edge::{Edge, EdgeCurve};
        use crate::vertex::Vertex;
        use remus_math::curves::Circle3D;
        use remus_math::vec::{Point3, Vec3};

        let mut topo = Topology::new();
        let a = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let b = topo.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 0.0), 1e-7));
        let circle = |radius: f64| {
            EdgeCurve::Circle(
                Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), radius)
                    .unwrap(),
            )
        };
        // Same endpoints, same adjacency, same curve type: only the
        // circle's own parameters separate them.
        let unit = topo.add_edge(Edge::new(a, b, circle(1.0)));
        let wide = topo.add_edge(Edge::new(a, b, circle(2.0)));
        assert_ne!(unit, wide);

        let signature = EntitySignature::capture_edge(&topo, unit, QUANTUM).unwrap();
        let r = resolve(&topo, &PersistentRef::signature(signature));
        assert_eq!(
            r,
            Resolution::Bound {
                entity: EntityKey::edge(unit.index()),
                provenance: Provenance::Inferred
            },
            "curve parameters must discriminate, {r:?}"
        );
    }

    #[test]
    fn ellipse_signatures_distinguish_rotated_axes_with_the_same_endpoints() {
        use crate::edge::{Edge, EdgeCurve};
        use crate::vertex::Vertex;
        use remus_math::curves::Ellipse3D;
        use remus_math::vec::{Point3, Vec3};

        let mut topo = Topology::new();
        // The ±45-degree ellipses (a=2, b=1) cross the x axis at ±sqrt(8/5).
        let x = (8.0_f64 / 5.0).sqrt();
        let a = topo.add_vertex(Vertex::new(Point3::new(x, 0.0, 0.0), 1e-7));
        let b = topo.add_vertex(Vertex::new(Point3::new(-x, 0.0, 0.0), 1e-7));
        let mut add_ellipse = |u| {
            let ellipse = Ellipse3D::new_with_ref(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                2.0,
                1.0,
                u,
            )
            .unwrap();
            topo.add_edge(Edge::new(a, b, EdgeCurve::Ellipse(ellipse)))
        };
        let original = add_ellipse(Vec3::new(1.0, 1.0, 0.0));
        add_ellipse(Vec3::new(1.0, -1.0, 0.0));

        let signature = EntitySignature::capture_edge(&topo, original, QUANTUM).unwrap();
        let mut legacy = signature.clone();
        legacy.params = vec![0, 0, 10_000_000, 0, 0, 0, 20_000_000, 10_000_000];
        assert_eq!(
            resolve(&topo, &PersistentRef::signature(signature.clone())),
            Resolution::Bound {
                entity: EntityKey::edge(original.index()),
                provenance: Provenance::Inferred,
            }
        );
        assert!(matches!(
            resolve(&topo, &PersistentRef::signature(legacy)),
            Resolution::Ambiguous { candidates, .. } if candidates.len() == 2
        ));

        let EdgeCurve::Ellipse(ellipse) = topo.edge(original).unwrap().curve() else {
            unreachable!()
        };
        let reparameterized = Ellipse3D::new_with_ref(
            ellipse.center(),
            -ellipse.normal(),
            ellipse.semi_major(),
            ellipse.semi_minor(),
            -ellipse.u_axis(),
        )
        .unwrap();
        topo.edge_mut(original)
            .unwrap()
            .set_curve(EdgeCurve::Ellipse(reparameterized));
        assert_eq!(
            EntitySignature::capture_edge(&topo, original, QUANTUM).unwrap(),
            signature
        );
    }

    #[test]
    fn ellipse_signature_can_match_a_same_frame_circle_within_the_quantum() {
        use crate::edge::{Edge, EdgeCurve};
        use crate::vertex::Vertex;
        use remus_math::curves::Ellipse3D;
        use remus_math::vec::{Point3, Vec3};

        let ellipse = |minor| {
            EdgeCurve::Ellipse(
                Ellipse3D::new_with_ref(
                    Point3::new(0.0, 0.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    1.0,
                    minor,
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap(),
            )
        };
        let mut topo = Topology::new();
        let a = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), QUANTUM));
        let b = topo.add_vertex(Vertex::new(Point3::new(-1.0, 0.0, 0.0), QUANTUM));
        let edge = topo.add_edge(Edge::new(a, b, ellipse(1.0 - 1e-9)));
        let signature = EntitySignature::capture_edge(&topo, edge, QUANTUM).unwrap();

        topo.edge_mut(edge).unwrap().set_curve(ellipse(1.0));
        assert_eq!(
            resolve(&topo, &PersistentRef::signature(signature)),
            Resolution::Bound {
                entity: EntityKey::edge(edge.index()),
                provenance: Provenance::Inferred
            },
        );
    }

    #[test]
    fn near_circular_ellipse_signature_survives_a_frame_turn_within_the_quantum() {
        use crate::edge::{Edge, EdgeCurve};
        use crate::vertex::Vertex;
        use remus_math::curves::Ellipse3D;
        use remus_math::vec::{Point3, Vec3};

        let ellipse = |axis| {
            EdgeCurve::Ellipse(
                Ellipse3D::new_with_ref(
                    Point3::new(0.0, 0.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    1.0,
                    1.0 - 1e-9,
                    axis,
                )
                .unwrap(),
            )
        };
        let mut topo = Topology::new();
        let a = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), QUANTUM));
        let b = topo.add_vertex(Vertex::new(Point3::new(-1.0, 0.0, 0.0), QUANTUM));
        let edge = topo.add_edge(Edge::new(a, b, ellipse(Vec3::new(1.0, 0.0, 0.0))));
        let signature = EntitySignature::capture_edge(&topo, edge, QUANTUM).unwrap();
        // Semi-axes within one quantum: no axes, the circular arity.
        assert_eq!(signature.params.len(), LEGACY_ELLIPSE_PARAM_COUNT);

        // Every curve point moves at most 1e-9, well inside one quantum.
        topo.edge_mut(edge)
            .unwrap()
            .set_curve(ellipse(Vec3::new(0.0, 1.0, 0.0)));
        assert_eq!(
            resolve(&topo, &PersistentRef::signature(signature)),
            Resolution::Bound {
                entity: EntityKey::edge(edge.index()),
                provenance: Provenance::Inferred
            },
        );
    }

    #[test]
    fn edge_signatures_require_both_endpoints_to_match() {
        use crate::edge::{Edge, EdgeCurve};
        use crate::vertex::Vertex;
        use remus_math::vec::Point3;

        let mut topo = Topology::new();
        let shared = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let b = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let c = topo.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 0.0), 1e-7));
        // Two line edges out of one vertex: identical but for the far end.
        let to_b = topo.add_edge(Edge::new(shared, b, EdgeCurve::Line));
        let to_c = topo.add_edge(Edge::new(shared, c, EdgeCurve::Line));

        for edge in [to_b, to_c] {
            let signature = EntitySignature::capture_edge(&topo, edge, QUANTUM).unwrap();
            let r = resolve(&topo, &PersistentRef::signature(signature));
            assert_eq!(
                r,
                Resolution::Bound {
                    entity: EntityKey::edge(edge.index()),
                    provenance: Provenance::Inferred
                },
                "a shared start alone must not match, {r:?}"
            );
        }
    }

    #[test]
    fn vertex_signatures_separate_coincident_vertices_by_incident_edge_uses() {
        use crate::edge::{Edge, EdgeCurve};
        use crate::vertex::Vertex;
        use remus_math::vec::Point3;

        let origin = Point3::new(0.0, 0.0, 0.0);
        let far = |i: f64| Point3::new(10.0 * (i + 1.0), 0.0, 0.0);

        // Counted from the start side: one vertex starts one edge, its
        // coincident twin starts two.
        let mut topo = Topology::new();
        let once = topo.add_vertex(Vertex::new(origin, 1e-7));
        let twice = topo.add_vertex(Vertex::new(origin, 1e-7));
        for (from, i) in [(once, 0.0), (twice, 1.0), (twice, 2.0)] {
            let other = topo.add_vertex(Vertex::new(far(i), 1e-7));
            topo.add_edge(Edge::new(from, other, EdgeCurve::Line));
        }
        let signature = EntitySignature::capture_vertex(&topo, once, QUANTUM).unwrap();
        let r = resolve(&topo, &PersistentRef::signature(signature));
        assert_eq!(
            r,
            Resolution::Bound {
                entity: EntityKey::vertex(once.index()),
                provenance: Provenance::Inferred
            },
            "edge uses on the start side must be counted, {r:?}"
        );

        // And from the end side.
        let mut topo = Topology::new();
        let once = topo.add_vertex(Vertex::new(origin, 1e-7));
        let twice = topo.add_vertex(Vertex::new(origin, 1e-7));
        for (to, i) in [(once, 0.0), (twice, 1.0), (twice, 2.0)] {
            let other = topo.add_vertex(Vertex::new(far(i), 1e-7));
            topo.add_edge(Edge::new(other, to, EdgeCurve::Line));
        }
        let signature = EntitySignature::capture_vertex(&topo, once, QUANTUM).unwrap();
        let r = resolve(&topo, &PersistentRef::signature(signature));
        assert_eq!(
            r,
            Resolution::Bound {
                entity: EntityKey::vertex(once.index()),
                provenance: Provenance::Inferred
            },
            "edge uses on the end side must be counted, {r:?}"
        );
    }

    #[test]
    fn edge_signatures_separate_twin_edges_by_face_uses() {
        use crate::edge::{Edge, EdgeCurve};
        use crate::face::{Face, FaceSurface};
        use crate::vertex::Vertex;
        use crate::wire::{OrientedEdge, Wire};
        use remus_math::vec::{Point3, Vec3};

        let mut topo = Topology::new();
        let a = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let b = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        // Two indistinguishable line edges; only one bounds a face.
        let bounding = topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
        let free = topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
        let wire =
            topo.add_wire(Wire::new(vec![OrientedEdge::new(bounding, true)], false).unwrap());
        topo.add_face(Face::new(
            wire,
            Vec::new(),
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        assert_ne!(bounding, free);

        let signature = EntitySignature::capture_edge(&topo, bounding, QUANTUM).unwrap();
        let r = resolve(&topo, &PersistentRef::signature(signature));
        assert_eq!(
            r,
            Resolution::Bound {
                entity: EntityKey::edge(bounding.index()),
                provenance: Provenance::Inferred
            },
            "face uses must be counted and must discriminate, {r:?}"
        );
    }

    #[test]
    fn signatures_never_match_across_curve_types() {
        use crate::edge::{Edge, EdgeCurve};
        use crate::vertex::Vertex;
        use remus_math::curves::Hyperbola3D;
        use remus_math::vec::{Point3, Vec3};

        let mut topo = Topology::new();
        let a = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let b = topo.add_vertex(Vertex::new(Point3::new(2.0, 1.0, 0.0), 1e-7));
        // Two curve types that carry no analytic parameters at all, on the
        // same endpoints with the same adjacency: the type tag is the only
        // thing left to tell them apart, and it must.
        let line = topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
        let hyperbola = topo.add_edge(Edge::new(
            a,
            b,
            EdgeCurve::Hyperbola(
                Hyperbola3D::new(
                    Point3::new(0.0, 0.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    1.0,
                    1.0,
                )
                .unwrap(),
            ),
        ));
        assert_ne!(line, hyperbola);

        for edge in [line, hyperbola] {
            let signature = EntitySignature::capture_edge(&topo, edge, QUANTUM).unwrap();
            let r = resolve(&topo, &PersistentRef::signature(signature));
            assert_eq!(
                r,
                Resolution::Bound {
                    entity: EntityKey::edge(edge.index()),
                    provenance: Provenance::Inferred
                },
                "the type tag alone must separate them, {r:?}"
            );
        }
    }
}
