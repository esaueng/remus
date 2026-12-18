// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Central context holding all topological arenas.
//!
//! [`Topology`] is the single owner of every arena. All operations that
//! create or query topological entities take a reference to this struct.

use remus_math::compact_sort::CompactSort;
use std::collections::{HashMap, HashSet};
use std::sync::atomic::{AtomicU64, Ordering};

use crate::adjacency::AdjacencyIndex;
use crate::arena::Arena;
use crate::attributes::AttributeStore;
use crate::coedge::{Coedge, CoedgeId, PeriodicWinding};
use crate::compound::{Compound, CompoundId};
use crate::compsolid::{CompSolid, CompSolidId};
use crate::edge::{Edge, EdgeId};
use crate::face::{Face, FaceId};
use crate::face_loop::{Loop, LoopId, reverse_traversal};
use crate::journal::{EntityKey, EvolutionDraft, Journal, OpId, PendingOp};
use crate::pcurve::{PCurve, PCurveKey, PCurveRegistry};
use crate::shell::{Shell, ShellId};
use crate::solid::{Solid, SolidId};
use crate::vertex::{Vertex, VertexId};
use crate::wire::{OrientedEdge, Wire, WireId};
use crate::{DeleteSolidError, TopologyError};

/// Mutation-local rollback storage and the append-only guard.
///
/// A child module so its `Topology` methods may touch the private arenas;
/// cross-module drivers use its `pub(crate)` API only.
#[path = "undo_log.rs"]
pub(crate) mod undo_log;

use undo_log::{UndoBase, UndoLog, UndoOrigin};

#[path = "memory.rs"]
mod memory;

// Exact whole-topology images for session snapshots. A child module so it
// may read and rebuild the private arenas.
#[path = "image.rs"]
pub mod image;
pub use memory::MemoryEstimate;

#[cfg(test)]
#[path = "topology/restore_oracle_tests.rs"]
mod restore_oracle_tests;

/// Dimensional class of a topological body.
///
/// `General` reserves the future mixed-dimensional body model. No current
/// topology root may be tagged as general.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BodyClass {
    /// A volume bounded by closed shells.
    #[default]
    Solid,
    /// An open or closed shell treated as a surface body.
    Sheet,
    /// An open or closed wire treated as a curve body.
    Wire,
    /// A future mixed-dimensional body.
    General,
}

impl BodyClass {
    /// Stable lower-case spelling used by diagnostics and serialization.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Solid => "solid",
            Self::Sheet => "sheet",
            Self::Wire => "wire",
            Self::General => "general",
        }
    }
}

/// A body root backed by an existing topology entity.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BodyId {
    /// A solid root.
    Solid(SolidId),
    /// A shell root, whose stored tag distinguishes a sheet body from a
    /// shell owned by a solid.
    Shell(ShellId),
    /// A wire root.
    Wire(WireId),
}

/// Whole-topology cache identity for persistent spatial-query preparation
/// (PERF-Q02).
///
/// A cache entry is usable only when both fields match the current topology:
/// `lineage` distinguishes independent [`Topology`] values that happen to
/// reuse the same numeric [`crate::solid::SolidId`] indices, and `generation`
/// is a monotonic mutation counter that never moves backwards across
/// rollback, checkpoint restore, foreign restore, or deserialization.
///
/// `mutation_ticks` cannot serve this role: it is restored with model state
/// for journal continuity and can revisit an old value after a restore (the
/// ABA case). The cache generation below only moves forwards and poisons on
/// overflow instead of wrapping, so two different geometries can never share
/// a usable entry via a recycled counter. Runtime identity is never written
/// to persistent file formats; serialization carries entities, not this
/// counter.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct CacheIdentity {
    /// Process-local identity of one [`Topology`] value lineage.
    ///
    /// Fresh on every [`Topology::new`] and every [`Topology::clone`];
    /// never copied by restore paths, which keep the destination lineage.
    /// Zero is reserved as "never cacheable" and is never allocated.
    pub lineage: u64,
    /// Monotonic invalidation generation within one lineage.
    ///
    /// Bumped before any observable mutation escapes (allocation, exclusive
    /// access, replacement, retirement, loop/coedge rebuilds, pcurve and
    /// periodic-winding writes, attribute writes, and every restore/rewind
    /// path). Never restored backwards; overflow poisons instead of
    /// aliasing (see [`Topology::cache_identity`]).
    pub generation: u64,
}

/// Central context owning all topological entity arenas.
///
/// Arena fields are private to enforce invariants through the public API.
/// Use the typed accessor methods for lookups and the `add_*` methods
/// for allocation.
///
/// [`Topology`] is the single owner of every arena. All operations that
/// create or query topological entities take a reference to this struct.
///
/// `Clone` copies every arena and map but starts independent transaction
/// coordination: the clone keeps the source's undo lineage and position (so
/// a snapshot taken from it restores exactly) and an empty undo log. Cache
/// identity is *not*
/// shared: the clone receives a fresh [`CacheIdentity::lineage`] so two
/// diverging documents can never alias one persistent preparation.
///
/// `Debug` formats every session-state field but omits the PERF-Q02 cache
/// identity (`cache_lineage`, `cache_generation`, `cache_poisoned`): those
/// are process-local runtime invalidation counters, never persisted, and the
/// generation moves forward across rollbacks and copy-on-write clones by
/// design. Session-state oracles (the W9 preflight `session_unchanged`
/// stage, rollback `format!("{topo:?}")` equality tests) compare logical
/// document state, so runtime identity must not participate. When adding a
/// field, add it to the manual `Debug` impl below unless it is likewise
/// runtime-only.
pub struct Topology {
    /// Mutation-local rollback storage and append-only guards.
    pub(crate) undo: UndoLog,
    /// All vertices in the model.
    vertices: Arena<Vertex>,
    /// All edges in the model.
    edges: Arena<Edge>,
    /// All wires in the model.
    wires: Arena<Wire>,
    /// All faces in the model.
    faces: Arena<Face>,
    /// All shells in the model.
    shells: Arena<Shell>,
    /// All solids in the model.
    solids: Arena<Solid>,
    /// All compounds in the model.
    compounds: Arena<Compound>,
    /// All comp-solids in the model.
    compsolids: Arena<CompSolid>,
    /// Compatibility index from an oriented edge use to its authoritative
    /// coedge-hosted pcurve.
    pcurves: PCurveRegistry,
    /// All authoritative face-boundary loops (RFC 0002).
    loops: Arena<Loop>,
    /// All authoritative coedge uses, including per-use pcurves.
    coedges: Arena<Coedge>,
    /// Semantic names and display colors (Issue 14).
    attributes: AttributeStore,
    /// Append-only evolution journal (RFC 0003, Stage 1).
    journal: Journal,
    /// Counts every model mutation (allocation, exclusive access, retire,
    /// pcurve change). The journal compares this against its last entry to
    /// detect mutations no entry accounts for — see
    /// [`Self::journal_begin`]. Deliberately conservative: taking an
    /// exclusive reference counts even if nothing is written, because a
    /// false gap fails closed while a missed mutation would fake
    /// continuity.
    mutation_ticks: u64,
    /// Process-local lineage for persistent query caches (PERF-Q02).
    ///
    /// Fresh on every [`Self::new`] and every [`Clone`]; never copied by
    /// restore paths, which keep the destination lineage. Zero is reserved
    /// as "never cacheable" and is never allocated. Kept out of all
    /// persistent file formats (serialization carries entities, never this
    /// counter).
    cache_lineage: u64,
    /// Monotonic cache invalidation generation within one lineage.
    ///
    /// Bumped before any observable mutation escapes; never restored
    /// backwards. See [`CacheIdentity`] for the ABA and overflow contract.
    cache_generation: u64,
    /// Once true, persistent caching is disabled forever for this value.
    ///
    /// Set when `cache_generation` would otherwise wrap past `u64::MAX`.
    /// A needless miss is acceptable; aliasing two different geometries at
    /// the saturated counter is not.
    cache_poisoned: bool,
}

/// Snapshot for rollback tests, including unreachable live entities.
/// Retired slots and cache invalidation counters intentionally survive rollback.
#[cfg(feature = "test-utils")]
#[must_use]
pub fn live_state(topo: &Topology) -> String {
    [
        format!("{:?}", topo.vertices.iter().collect::<Vec<_>>()),
        format!("{:?}", topo.edges.iter().collect::<Vec<_>>()),
        format!("{:?}", topo.wires.iter().collect::<Vec<_>>()),
        format!("{:?}", topo.faces.iter().collect::<Vec<_>>()),
        format!("{:?}", topo.shells.iter().collect::<Vec<_>>()),
        format!("{:?}", topo.solids.iter().collect::<Vec<_>>()),
        format!("{:?}", topo.compounds.iter().collect::<Vec<_>>()),
        format!("{:?}", topo.compsolids.iter().collect::<Vec<_>>()),
        format!("{:?}", topo.loops.iter().collect::<Vec<_>>()),
        format!("{:?}", topo.coedges.iter().collect::<Vec<_>>()),
        format!("{:?}", topo.pcurves),
        format!("{:?}", topo.attributes),
        format!("{:?}", topo.journal.snapshot()),
        topo.mutation_ticks.to_string(),
    ]
    .join("\n")
}

/// Allocates a fresh non-zero cache lineage.
///
/// Zero is reserved as "never cacheable". Wrapping the 64-bit counter is
/// not reachable in practice (one allocation per `Topology` value); the
/// skip-zero loop still guarantees no allocated lineage aliases the
/// reserved value even across a wrap.
/// Manual `Debug`: every session-state field, except the PERF-Q02 runtime
/// cache identity (`cache_lineage`, `cache_generation`, `cache_poisoned`).
/// See the struct documentation for why runtime invalidation counters must
/// not participate in state-oracle comparisons. Keep this in sync with the
/// struct definition above.
#[allow(clippy::missing_fields_in_debug)]
impl std::fmt::Debug for Topology {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Topology")
            .field("undo", &self.undo)
            .field("vertices", &self.vertices)
            .field("edges", &self.edges)
            .field("wires", &self.wires)
            .field("faces", &self.faces)
            .field("shells", &self.shells)
            .field("solids", &self.solids)
            .field("compounds", &self.compounds)
            .field("compsolids", &self.compsolids)
            .field("pcurves", &self.pcurves)
            .field("loops", &self.loops)
            .field("coedges", &self.coedges)
            .field("attributes", &self.attributes)
            .field("journal", &self.journal)
            .field("mutation_ticks", &self.mutation_ticks)
            .finish()
    }
}

fn fresh_cache_lineage() -> u64 {
    static NEXT_CACHE_LINEAGE: AtomicU64 = AtomicU64::new(1);
    loop {
        let lineage = NEXT_CACHE_LINEAGE.fetch_add(1, Ordering::Relaxed);
        if lineage != 0 {
            return lineage;
        }
    }
}

impl Default for Topology {
    fn default() -> Self {
        Self {
            undo: UndoLog::default(),
            vertices: Arena::new(),
            edges: Arena::new(),
            wires: Arena::new(),
            faces: Arena::new(),
            shells: Arena::new(),
            solids: Arena::new(),
            compounds: Arena::new(),
            compsolids: Arena::new(),
            pcurves: PCurveRegistry::new(),
            loops: Arena::new(),
            coedges: Arena::new(),
            attributes: AttributeStore::default(),
            journal: Journal::default(),
            mutation_ticks: 0,
            cache_lineage: fresh_cache_lineage(),
            cache_generation: 0,
            cache_poisoned: false,
        }
    }
}

impl Clone for Topology {
    /// Copies all topology state with independent transaction coordination.
    ///
    /// Keep in sync with the struct definition: every arena, map, and
    /// counter below must be cloned, except cache lineage which is always
    /// fresh (see [`CacheIdentity`]). The undo log itself is never shared —
    /// the clone records the source's lineage and exact position, and starts
    /// empty. Cache generation and poison state are carried so a saturated
    /// source cannot become cacheable by cloning.
    fn clone(&self) -> Self {
        // An intermediate clone retains its source lineage even after a
        // private mutation. Foreign restores of that changed state must be
        // recorded as a full inverse by the destination's live scopes.
        let base = if self.undo.inherited_lineage {
            self.undo.base
        } else {
            UndoBase {
                lineage_id: self.undo.lineage_id,
                generation: self.undo.generation,
                log_len: self.undo.records.len(),
                ticks: self.mutation_ticks,
                seq: self.undo.next_seq,
            }
        };
        // The origin is always this value's own position, never one it
        // inherited: positions index one value's log only.
        let origin = UndoOrigin {
            cache_lineage: self.cache_lineage,
            cache_generation: self.cache_generation,
            journal: self.journal.append_fingerprint(),
            log_len: self.undo.records.len(),
            last_serial: self.undo.newest_serial(),
        };
        Self {
            undo: UndoLog::fresh_for_clone(base, origin),
            vertices: self.vertices.clone(),
            edges: self.edges.clone(),
            wires: self.wires.clone(),
            faces: self.faces.clone(),
            shells: self.shells.clone(),
            solids: self.solids.clone(),
            compounds: self.compounds.clone(),
            compsolids: self.compsolids.clone(),
            pcurves: self.pcurves.clone(),
            loops: self.loops.clone(),
            coedges: self.coedges.clone(),
            attributes: self.attributes.clone(),
            journal: self.journal.clone(),
            mutation_ticks: self.mutation_ticks,
            cache_lineage: fresh_cache_lineage(),
            cache_generation: self.cache_generation,
            cache_poisoned: self.cache_poisoned,
        }
    }
}

#[derive(Default)]
struct SolidEntities {
    vertices: HashSet<VertexId>,
    edges: HashSet<EdgeId>,
    wires: HashSet<WireId>,
    faces: HashSet<FaceId>,
    shells: HashSet<ShellId>,
}

/// A visited-set over the entity kinds a solid's tree holds. Each `mark_*`
/// returns whether the entity was newly marked.
trait EntityMarks {
    fn mark_shell(&mut self, id: ShellId) -> bool;
    fn mark_face(&mut self, id: FaceId) -> bool;
    fn mark_wire(&mut self, id: WireId) -> bool;
    fn mark_edge(&mut self, id: EdgeId) -> bool;
    fn mark_vertex(&mut self, id: VertexId);
}

impl EntityMarks for SolidEntities {
    fn mark_shell(&mut self, id: ShellId) -> bool {
        self.shells.insert(id)
    }
    fn mark_face(&mut self, id: FaceId) -> bool {
        self.faces.insert(id)
    }
    fn mark_wire(&mut self, id: WireId) -> bool {
        self.wires.insert(id)
    }
    fn mark_edge(&mut self, id: EdgeId) -> bool {
        self.edges.insert(id)
    }
    fn mark_vertex(&mut self, id: VertexId) {
        self.vertices.insert(id);
    }
}

/// [`EntityMarks`] as one flag per arena slot: `delete_solid` marks every
/// other live body, where hashing each entity cost most of the call
/// (TOPO-4). Slot indices are dense and never reused, so a flag vector sized
/// to the arena is exact.
struct DenseEntityMarks {
    vertices: Vec<bool>,
    edges: Vec<bool>,
    wires: Vec<bool>,
    faces: Vec<bool>,
    shells: Vec<bool>,
}

impl DenseEntityMarks {
    fn for_topology(topo: &Topology) -> Self {
        Self {
            vertices: vec![false; topo.vertices.slot_len()],
            edges: vec![false; topo.edges.slot_len()],
            wires: vec![false; topo.wires.slot_len()],
            faces: vec![false; topo.faces.slot_len()],
            shells: vec![false; topo.shells.slot_len()],
        }
    }

    /// Marks `index`; an out-of-range index (a stale handle the walk then
    /// refuses) reads as newly marked.
    fn mark(flags: &mut [bool], index: usize) -> bool {
        flags
            .get_mut(index)
            .is_none_or(|flag| !std::mem::replace(flag, true))
    }

    fn is_marked(flags: &[bool], index: usize) -> bool {
        flags.get(index).copied().unwrap_or(false)
    }
}

impl EntityMarks for DenseEntityMarks {
    fn mark_shell(&mut self, id: ShellId) -> bool {
        Self::mark(&mut self.shells, id.index())
    }
    fn mark_face(&mut self, id: FaceId) -> bool {
        Self::mark(&mut self.faces, id.index())
    }
    fn mark_wire(&mut self, id: WireId) -> bool {
        Self::mark(&mut self.wires, id.index())
    }
    fn mark_edge(&mut self, id: EdgeId) -> bool {
        Self::mark(&mut self.edges, id.index())
    }
    fn mark_vertex(&mut self, id: VertexId) {
        Self::mark(&mut self.vertices, id.index());
    }
}

#[derive(Clone)]
struct BoundaryLoopSpec {
    oriented_edges: Vec<OrientedEdge>,
    closed: bool,
}

#[derive(Clone)]
struct CarriedCoedgeAuthority {
    pcurve: Option<PCurve>,
    periodic_winding: PeriodicWinding,
}

/// Generates an immutable arena accessor method on [`Topology`].
///
/// Usage: `arena_get!(method_name, arena_field, EntityType, IdType, ErrorVariant)`
macro_rules! arena_get {
    ($method:ident, $field:ident, $T:ty, $Id:ty, $err:ident) => {
        /// Returns a shared reference to the entity with the given ID.
        ///
        /// # Errors
        ///
        /// Returns a not-found error if the ID is invalid.
        // On wasm32 share the bounds and liveness checks, but let callers
        // consume the nullable pointer directly. Returning a full Result
        // across the call boundary otherwise materializes a TopologyError
        // slot even for callers that discard the error.
        #[cfg_attr(target_arch = "wasm32", inline)]
        pub fn $method(&self, id: $Id) -> Result<&$T, TopologyError> {
            #[cfg_attr(target_arch = "wasm32", inline(never))]
            fn lookup(topo: &Topology, id: $Id) -> Option<&$T> {
                topo.$field.get(id)
            }

            // Construct only the missing-ID variant on failure. Eager
            // ok_or also emits drop glue on successful lookups in WASM.
            let Some(entity) = lookup(self, id) else {
                return Err(TopologyError::$err(id));
            };
            Ok(entity)
        }
    };
}

/// Generates a mutable arena accessor method on [`Topology`].
///
/// Usage: `arena_get_mut!(method_name, arena_field, EntityType, IdType, ErrorVariant, record_method)`
///
/// The record method clones the live value into the undo log (when scopes
/// are active and the slot predates the innermost one) and refuses
/// pre-existing slots under an armed append-only guard — always before the
/// exclusive reference escapes, so no write through the returned reference
/// can bypass rollback tracking.
///
/// Counts as a model mutation for journal gap detection (see
/// [`Topology::journal_begin`]), even if nothing is written.
///
/// # Errors
///
/// Returns a not-found error if the ID is invalid, or a guard-trip error
/// when an append-only scope refuses a pre-existing slot.
macro_rules! arena_get_mut {
    ($method:ident, $field:ident, $T:ty, $Id:ty, $err:ident, $record:ident) => {
        /// Returns an exclusive reference to the entity with the given ID.
        ///
        /// Counts as a model mutation for journal gap detection (see
        /// [`Topology::journal_begin`]), even if nothing is written.
        ///
        /// # Errors
        ///
        /// Returns a not-found error if the ID is invalid.
        pub fn $method(&mut self, id: $Id) -> Result<&mut $T, TopologyError> {
            self.$record(id)?;
            self.mutation_ticks = self.mutation_ticks.saturating_add(1);
            self.bump_cache_generation();
            self.$field.get_mut(id).ok_or(TopologyError::$err(id))
        }
    };
}

/// Generates allocation, read-only arena access, count, and index
/// reconstruction methods for a single entity type.
///
/// Allocations write nothing to the undo log: they append above every live
/// scope's slot marks, which a rewind retires wholesale, and so they never
/// trip the append-only guard either.
macro_rules! arena_api {
    (
        add = $add:ident,
        arena = $arena:ident,
        arena_fn = $arena_fn:ident,
        count = $count:ident,
        id_from_index = $id_from_index:ident,
        T = $T:ty,
        Id = $Id:ty
    ) => {
        /// Allocates a new entity in the arena and returns its typed handle.
        pub fn $add(&mut self, value: $T) -> $Id {
            self.mutation_ticks = self.mutation_ticks.saturating_add(1);
            self.bump_cache_generation();
            self.$arena.alloc(value)
        }

        /// Returns a shared reference to the arena for iteration and queries.
        #[must_use]
        pub fn $arena_fn(&self) -> &Arena<$T> {
            &self.$arena
        }

        /// Returns the number of entities in this arena.
        #[must_use]
        pub fn $count(&self) -> usize {
            self.$arena.len()
        }

        /// Reconstructs a typed ID from a raw index, returning `None` if
        /// out of bounds. Intended for FFI boundaries (e.g. WASM).
        #[must_use]
        pub fn $id_from_index(&self, index: usize) -> Option<$Id> {
            self.$arena.id_from_index(index)
        }
    };
}

impl Topology {
    /// Creates a new, empty topology context.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Whole-topology cache identity for persistent query preparation.
    ///
    /// Usable as a cache key together with the queried [`crate::solid::SolidId`]
    /// and all numerical query options. Two cache entries with different
    /// identities never alias, including across clones (fresh lineage),
    /// checkpoint restore and rollback (monotonic generation, never restored
    /// backwards), foreign restores, deserialization into an existing value
    /// (allocation bumps), and ID retirement (slots never reused).
    ///
    /// When [`Self::is_cache_poisoned`] is true — only after `u64::MAX`
    /// generations — the identity must not be used for caching: every lookup
    /// misses. This saturates instead of wrapping so two different
    /// geometries can never share the saturated counter.
    #[must_use]
    pub const fn cache_identity(&self) -> CacheIdentity {
        CacheIdentity {
            lineage: self.cache_lineage,
            generation: self.cache_generation,
        }
    }

    /// Process-local lineage distinguishing independent [`Topology`] values.
    ///
    /// Zero is reserved as "never cacheable" and is never allocated.
    #[must_use]
    pub const fn cache_lineage(&self) -> u64 {
        self.cache_lineage
    }

    /// Monotonic invalidation generation within one lineage.
    ///
    /// Bumped before any observable mutation escapes; never restored
    /// backwards. Do not persist this counter: it is runtime identity only.
    #[must_use]
    pub const fn cache_generation(&self) -> u64 {
        self.cache_generation
    }

    /// Whether persistent caching is disabled for this value (overflow).
    ///
    /// Only reachable after `u64::MAX` generations. Lookups must miss and no
    /// new entries may be stored while true.
    #[must_use]
    pub const fn is_cache_poisoned(&self) -> bool {
        self.cache_poisoned || self.cache_lineage == 0 || self.cache_generation == u64::MAX
    }

    /// Current journal-continuity tick count (read-only).
    ///
    /// Exposed for tests and diagnostics only. Persistent caches must never
    /// key solely by this counter: restores move it backwards, so two
    /// different geometries can share one tick (the ABA case). Use
    /// [`Self::cache_identity`] for cache keys.
    #[must_use]
    pub const fn mutation_ticks(&self) -> u64 {
        self.mutation_ticks
    }

    /// Bumps the cache generation forward, poisoning on overflow.
    ///
    /// Called before any observable mutation escapes, including paths that
    /// deliberately do not bump `mutation_ticks` (wire body-class tags,
    /// attribute writes, loop/coedge rebuilds) so journal semantics stay
    /// untouched while the spatial cache still invalidates. Restore and
    /// rewind paths call this instead of restoring the generation
    /// backwards, which closes the ABA case where two different geometries
    /// reach the same old journal tick.
    pub(crate) fn bump_cache_generation(&mut self) {
        if self.cache_poisoned {
            return;
        }
        if self.cache_generation == u64::MAX {
            self.cache_poisoned = true;
            return;
        }
        let next = self.cache_generation.saturating_add(1);
        self.cache_generation = next;
        if next == u64::MAX {
            // The saturated counter itself is never cacheable: the next
            // distinct state would otherwise alias it.
            self.cache_poisoned = true;
        }
    }

    /// Test-only hook to force the poisoned state.
    ///
    /// Production code reaches it only via `u64::MAX` generations.
    #[cfg(test)]
    #[allow(dead_code)]
    pub(crate) fn poison_cache_for_test(&mut self) {
        self.cache_poisoned = true;
    }

    /// Returns the dimensional class of a body root.
    ///
    /// # Errors
    ///
    /// Returns a not-found error when the referenced root is not live.
    pub fn body_class_of(&self, body: BodyId) -> Result<BodyClass, TopologyError> {
        match body {
            BodyId::Solid(id) => {
                self.solid(id)?;
                Ok(BodyClass::Solid)
            }
            BodyId::Shell(id) => Ok(self.shell(id)?.body_class()),
            BodyId::Wire(id) => Ok(self.wire(id)?.body_class()),
        }
    }

    /// Marks a shell as solid-owned or as a first-class sheet body.
    ///
    /// # Errors
    ///
    /// Returns [`TopologyError::InvalidBodyClass`] for wire or deferred
    /// general-body tags, or a not-found error for an invalid handle.
    pub fn set_shell_body_class(
        &mut self,
        shell: ShellId,
        body_class: BodyClass,
    ) -> Result<(), TopologyError> {
        if !matches!(body_class, BodyClass::Solid | BodyClass::Sheet) {
            return Err(TopologyError::InvalidBodyClass {
                entity: "shell",
                body_class: body_class.as_str(),
            });
        }
        self.shell_mut(shell)?.set_body_class(body_class);
        Ok(())
    }

    /// Restores or validates the wire-body class on a wire root.
    ///
    /// # Errors
    ///
    /// Returns [`TopologyError::InvalidBodyClass`] for any class not
    /// representable by a wire, or a not-found error for an invalid handle.
    pub fn set_wire_body_class(
        &mut self,
        wire: WireId,
        body_class: BodyClass,
    ) -> Result<(), TopologyError> {
        if body_class != BodyClass::Wire {
            return Err(TopologyError::InvalidBodyClass {
                entity: "wire",
                body_class: body_class.as_str(),
            });
        }
        self.record_wire_overwrite(wire)?;
        // Intentionally cache-only: wire body-class tags are observable
        // topology state for spatial queries, but journal gap detection
        // historically does not count them. Preserve that contract while
        // still invalidating persistent preparation.
        self.bump_cache_generation();
        let stored = self
            .wires
            .get_mut(wire)
            .ok_or(TopologyError::WireNotFound(wire))?;
        stored.set_body_class(body_class);
        Ok(())
    }

    /// Total arena slots, including retired slots reserved to prevent stale
    /// numeric handles from aliasing later entities.
    ///
    /// This is a lifetime high-water mark, **not** a measure of current model
    /// size: arenas only ever append, retiring an entity just clears its
    /// liveness bit, and a checkpoint restore re-extends each arena back to its
    /// previous slot count. The value therefore never decreases for the life of
    /// a `Topology`, and rises with every operation — including ones that are
    /// rolled back. Use the per-arena `len()` accessors (`vertex_count`,
    /// `face_count`, …) for live entity counts, and never use this as a proxy
    /// for how much geometry a model currently holds.
    #[must_use]
    pub fn allocated_slot_count(&self) -> usize {
        [
            self.vertices.slot_len(),
            self.edges.slot_len(),
            self.wires.slot_len(),
            self.faces.slot_len(),
            self.shells.slot_len(),
            self.solids.slot_len(),
            self.compounds.slot_len(),
            self.compsolids.slot_len(),
            self.loops.slot_len(),
            self.coedges.slot_len(),
        ]
        .into_iter()
        .fold(0usize, usize::saturating_add)
    }

    /// Restore a topology snapshot while permanently retiring arena slots
    /// allocated after that snapshot.
    ///
    /// This is intended for external-handle runtimes such as the WASM kernel.
    /// Preserving each arena's high-water mark prevents a raw numeric handle
    /// from aliasing an unrelated entity created after a restore.
    ///
    /// This is the *checkpoint barrier* semantics: an entity retired after
    /// the snapshot stays retired, because the retirement may already have
    /// been reported to an external handle holder (e.g. a committed
    /// `deleteSolid` call) and must never be silently undone. For a failed
    /// transactional operation — whose retirements were never observed —
    /// use [`Self::restore_for_rollback`], which undoes them.
    ///
    /// Inside a live transaction scope, a restore that keeps a retirement,
    /// or whose snapshot is off the restore fixed point
    /// ([`Self::is_restore_fixed_point`]), records the full pre-restore
    /// state, so an enclosing rollback still returns the scope's exact entry
    /// state.
    pub fn restore_preserving_handle_slots(&mut self, snapshot: &Self) {
        // Persistent preparation invalidates on every restore, even when the
        // restored state is bit-identical: the journal tick rolls back with
        // the state and could otherwise alias an earlier generation (ABA).
        // Lineage stays with the destination; only the generation moves
        // forward.
        self.bump_cache_generation();
        // A kept retirement (and the faces it orphans, re-promoted below),
        // or a snapshot whose index or face boundaries the rebuild below
        // re-derives, means the restore does not land on `snapshot`, so live
        // scopes cannot treat it as a rewind to the clone point. Checked
        // only once the rest of the truncation certificate holds.
        self.undo_truncate_for_foreign_restore(snapshot, |destination| {
            !destination.retires_live_entity_of(snapshot) && snapshot.is_restore_fixed_point()
        });
        self.vertices.restore_preserving_slots(&snapshot.vertices);
        self.edges.restore_preserving_slots(&snapshot.edges);
        self.wires.restore_preserving_slots(&snapshot.wires);
        self.faces.restore_preserving_slots(&snapshot.faces);
        self.shells.restore_preserving_slots(&snapshot.shells);
        self.solids.restore_preserving_slots(&snapshot.solids);
        self.compounds.restore_preserving_slots(&snapshot.compounds);
        self.compsolids
            .restore_preserving_slots(&snapshot.compsolids);
        self.loops.restore_preserving_slots(&snapshot.loops);
        self.coedges.restore_preserving_slots(&snapshot.coedges);
        self.attributes.clone_from(&snapshot.attributes);
        // Journal entries recorded after the snapshot are truncated with the
        // restore — the journal and the model roll back together, so the
        // history matches the state again — while `OpId`s and ordinals
        // issued by rolled-back operations are high-water preserved and
        // never reissued (the journal analogue of arena slot preservation).
        // The tick count rolls back with the state: the restored model is
        // exactly the one the restored journal describes.
        self.journal.restore_preserving_ids(&snapshot.journal);
        self.mutation_ticks = snapshot.mutation_ticks;
        let retired_faces = snapshot
            .faces
            .iter()
            .filter_map(|(id, _)| self.faces.get(id).is_none().then_some(id))
            .collect();
        let retired_solids = snapshot
            .solids
            .iter()
            .filter_map(|(id, _)| self.solids.get(id).is_none().then_some(id))
            .collect();
        self.attributes
            .remove_for_retired_entities(&retired_solids, &retired_faces);
        // Retirement is sticky here, so restored faces can reference
        // Loop/Coedge handles that stayed retired. Rebuild the compatibility
        // index from surviving authority (so the snapshot's index is never
        // copied), then promote affected live faces onto fresh handles while
        // carrying their snapshot pcurves.
        self.pcurves = PCurveRegistry::new();
        let mut indexed_uses = Vec::new();
        let mut missing_faces = Vec::new();
        for (face_id, face) in self.faces.iter() {
            let authority_is_live = !face.boundary_loops().is_empty()
                && face.boundary_loops().iter().all(|loop_id| {
                    self.loops.get(*loop_id).is_some_and(|boundary| {
                        boundary
                            .coedges()
                            .iter()
                            .all(|coedge_id| self.coedges.get(*coedge_id).is_some())
                    })
                });
            if !authority_is_live {
                missing_faces.push(face_id);
                continue;
            }
            for &loop_id in face.boundary_loops() {
                if let Some(boundary) = self.loops.get(loop_id) {
                    for &coedge_id in boundary.coedges() {
                        if let Some(coedge) = self.coedges.get(coedge_id) {
                            indexed_uses.push((
                                coedge.edge(),
                                face_id,
                                coedge.is_forward(),
                                coedge_id,
                            ));
                        }
                    }
                }
            }
        }
        for (edge, face, forward, coedge_id) in indexed_uses {
            self.pcurves.index_use(edge, face, forward, coedge_id);
        }
        for face_id in missing_faces {
            let Ok(face) = self.face(face_id) else {
                continue;
            };
            let mut wire_ids = vec![face.outer_wire()];
            wire_ids.extend(face.inner_wires().iter().copied());
            let Ok(specs) = self.boundary_loop_specs(&wire_ids, None) else {
                continue;
            };
            let carried = snapshot.carried_face_authority(face_id);
            let _ = self.install_face_loop_specs_carrying(face_id, specs, carried, false);
        }
    }

    /// Restore the exact pre-transaction state after a failed transactional
    /// operation, undoing every mutation the operation staged — allocations
    /// *and* retirements.
    ///
    /// This is the rollback half of the stage → validate → commit / roll
    /// back contract ([`transaction`](crate::transaction)): the failed
    /// operation was never observed by any caller, so its retirements are
    /// undone along with its allocations, and live entity counts and
    /// contents match the snapshot exactly. Handles the operation allocated
    /// stay permanently invalid (arena slots are high-water preserved,
    /// never reused).
    ///
    /// Use [`Self::restore_preserving_handle_slots`] for the checkpoint
    /// barrier instead: there a retirement may already have been reported
    /// to an external handle holder and must stay retired.
    pub fn restore_for_rollback(&mut self, snapshot: &Self) {
        self.bump_cache_generation();
        self.undo_truncate_for_foreign_restore(snapshot, |_| true);
        self.restore_rollback_fields(snapshot);
    }

    /// Whether an entity live in `snapshot` is retired here — a retirement
    /// [`Self::restore_preserving_handle_slots`] keeps.
    fn retires_live_entity_of(&self, snapshot: &Self) -> bool {
        self.vertices.retires_live_slot_of(&snapshot.vertices)
            || self.edges.retires_live_slot_of(&snapshot.edges)
            || self.wires.retires_live_slot_of(&snapshot.wires)
            || self.faces.retires_live_slot_of(&snapshot.faces)
            || self.shells.retires_live_slot_of(&snapshot.shells)
            || self.solids.retires_live_slot_of(&snapshot.solids)
            || self.compounds.retires_live_slot_of(&snapshot.compounds)
            || self.compsolids.retires_live_slot_of(&snapshot.compsolids)
            || self.loops.retires_live_slot_of(&snapshot.loops)
            || self.coedges.retires_live_slot_of(&snapshot.coedges)
    }

    /// Whether [`Self::restore_preserving_handle_slots`] from an identical
    /// value certainly leaves this one unchanged: every live face's loops
    /// and coedges are live, and the pcurve index holds exactly the uses
    /// that restore re-indexes from them.
    ///
    /// A restore always re-derives the boundary of a face whose authority
    /// is not live and rebuilds the index from authority, so a value that
    /// fails the first condition, or whose index differs, is not a fixed
    /// point. The check is conservative: a malformed boundary in which two
    /// coedges claim one oriented use answers `false` even when the rebuilt
    /// index would match. O(boundary uses), with no map built.
    #[must_use]
    pub fn is_restore_fixed_point(&self) -> bool {
        // Every use resolves to its own coedge, and the index holds no more
        // entries than there are distinct coedges: then the rebuilt index
        // (one entry per distinct coedge, each under its own key) is equal.
        let mut seen = vec![false; self.coedges.slot_len()];
        let mut distinct = 0usize;
        for (face_id, face) in self.faces.iter() {
            if face.boundary_loops().is_empty() {
                return false;
            }
            for &loop_id in face.boundary_loops() {
                let Some(boundary) = self.loops.get(loop_id) else {
                    return false;
                };
                for &coedge_id in boundary.coedges() {
                    let Some(coedge) = self.coedges.get(coedge_id) else {
                        return false;
                    };
                    let indexed = self
                        .pcurves
                        .get_use(coedge.edge(), face_id, coedge.is_forward());
                    if indexed != Some(coedge_id) {
                        return false;
                    }
                    if let Some(first) = seen.get_mut(coedge_id.index())
                        && !*first
                    {
                        *first = true;
                        distinct += 1;
                    }
                }
            }
        }
        distinct == self.pcurves.len()
    }

    /// Leaves this value exactly as [`Self::restore_preserving_handle_slots`]
    /// from an identical copy would: the pcurve compatibility index rebuilt
    /// from loop/coedge authority, and live faces whose authority is not
    /// live re-derived onto fresh handles.
    ///
    /// For a boundary that replaced a full-copy barrier restore with an
    /// exact rollback: the rollback returns the index as the entry state had
    /// it, while the barrier restore always rebuilt it. Applying this after
    /// the rollback lands where that restore did, apart from the failed
    /// operation's own retirements, which the rollback revives. Nothing is
    /// copied on a restore fixed point (the usual document); otherwise this
    /// costs the one copy and restore the barrier paid.
    pub fn normalize_as_restored(&mut self) {
        if self.is_restore_fixed_point() {
            return;
        }
        let copy = self.clone();
        self.restore_preserving_handle_slots(&copy);
    }

    /// [`Self::restore_rollback_fields`] for slots below `limits` (per arena,
    /// in `ArenaTag` order) only: slots at or above keep their
    /// contents and liveness. `snapshot` must be an earlier state of this
    /// value, so it holds at least `limits` slots and no more than this does.
    pub(crate) fn restore_rollback_fields_below(&mut self, snapshot: &Self, limits: [usize; 10]) {
        self.bump_cache_generation();
        let [v, e, w, f, sh, so, c, cs, l, ce] = limits;
        self.vertices
            .restore_for_rollback_below(&snapshot.vertices, v);
        self.edges.restore_for_rollback_below(&snapshot.edges, e);
        self.wires.restore_for_rollback_below(&snapshot.wires, w);
        self.faces.restore_for_rollback_below(&snapshot.faces, f);
        self.shells.restore_for_rollback_below(&snapshot.shells, sh);
        self.solids.restore_for_rollback_below(&snapshot.solids, so);
        self.compounds
            .restore_for_rollback_below(&snapshot.compounds, c);
        self.compsolids
            .restore_for_rollback_below(&snapshot.compsolids, cs);
        self.loops.restore_for_rollback_below(&snapshot.loops, l);
        self.coedges
            .restore_for_rollback_below(&snapshot.coedges, ce);
        self.attributes.clone_from(&snapshot.attributes);
        self.pcurves.clone_from(&snapshot.pcurves);
        self.journal.restore_preserving_ids(&snapshot.journal);
        self.mutation_ticks = snapshot.mutation_ticks;
    }

    pub(crate) fn restore_rollback_fields(&mut self, snapshot: &Self) {
        // `restore_for_rollback` already bumped; direct callers (undo
        // machinery) must also invalidate, since the tick rolls back.
        self.bump_cache_generation();
        self.vertices.restore_for_rollback(&snapshot.vertices);
        self.edges.restore_for_rollback(&snapshot.edges);
        self.wires.restore_for_rollback(&snapshot.wires);
        self.faces.restore_for_rollback(&snapshot.faces);
        self.shells.restore_for_rollback(&snapshot.shells);
        self.solids.restore_for_rollback(&snapshot.solids);
        self.compounds.restore_for_rollback(&snapshot.compounds);
        self.compsolids.restore_for_rollback(&snapshot.compsolids);
        self.loops.restore_for_rollback(&snapshot.loops);
        self.coedges.restore_for_rollback(&snapshot.coedges);
        self.attributes.clone_from(&snapshot.attributes);
        self.pcurves.clone_from(&snapshot.pcurves);
        // The journal rolls back with the model, exactly as in
        // [`Self::restore_preserving_handle_slots`].
        self.journal.restore_preserving_ids(&snapshot.journal);
        self.mutation_ticks = snapshot.mutation_ticks;
    }

    /// Reserves capacity for the given number of additional entities in the
    /// six primary entity arenas (vertices, edges, wires, faces, shells, solids).
    ///
    /// Does **not** cover compounds, comp-solids, or the pcurve registry.
    ///
    /// Useful for pre-allocating before bulk insertion (e.g. boolean assembly)
    /// to avoid repeated reallocations.
    pub fn reserve(
        &mut self,
        vertices: usize,
        edges: usize,
        wires: usize,
        faces: usize,
        shells: usize,
        solids: usize,
    ) {
        self.vertices.reserve(vertices);
        self.edges.reserve(edges);
        self.wires.reserve(wires);
        self.faces.reserve(faces);
        self.shells.reserve(shells);
        self.solids.reserve(solids);
    }

    arena_get!(vertex, vertices, Vertex, VertexId, VertexNotFound);
    arena_get_mut!(
        vertex_mut,
        vertices,
        Vertex,
        VertexId,
        VertexNotFound,
        record_vertex_overwrite
    );

    arena_get!(edge, edges, Edge, EdgeId, EdgeNotFound);
    arena_get_mut!(
        edge_mut,
        edges,
        Edge,
        EdgeId,
        EdgeNotFound,
        record_edge_overwrite
    );

    arena_get!(wire, wires, Wire, WireId, WireNotFound);
    arena_get_mut!(
        wire_mut,
        wires,
        Wire,
        WireId,
        WireNotFound,
        record_wire_overwrite
    );

    arena_get!(face, faces, Face, FaceId, FaceNotFound);
    arena_get_mut!(
        face_mut,
        faces,
        Face,
        FaceId,
        FaceNotFound,
        record_face_overwrite
    );

    arena_get!(shell, shells, Shell, ShellId, ShellNotFound);
    arena_get_mut!(
        shell_mut,
        shells,
        Shell,
        ShellId,
        ShellNotFound,
        record_shell_overwrite
    );

    arena_get!(solid, solids, Solid, SolidId, SolidNotFound);
    arena_get_mut!(
        solid_mut,
        solids,
        Solid,
        SolidId,
        SolidNotFound,
        record_solid_overwrite
    );

    arena_get!(compound, compounds, Compound, CompoundId, CompoundNotFound);
    arena_get_mut!(
        compound_mut,
        compounds,
        Compound,
        CompoundId,
        CompoundNotFound,
        record_compound_overwrite
    );

    arena_get!(
        compsolid,
        compsolids,
        CompSolid,
        CompSolidId,
        CompSolidNotFound
    );
    arena_get!(face_loop, loops, Loop, LoopId, LoopNotFound);
    arena_get!(coedge, coedges, Coedge, CoedgeId, CoedgeNotFound);

    /// The attribute store (semantic names, display colors).
    #[must_use]
    pub fn attributes(&self) -> &AttributeStore {
        &self.attributes
    }

    /// Sets or clears a solid's attributes after validating that it is live.
    ///
    /// An empty value clears the entry.
    ///
    /// Attribute changes are not model mutations for journal purposes:
    /// they never change which entity an entity *is*, so they cannot break
    /// a lineage claim.
    ///
    /// # Errors
    ///
    /// Returns [`TopologyError::SolidNotFound`] for a stale or non-live handle.
    pub fn set_solid_attributes(
        &mut self,
        solid: SolidId,
        attributes: crate::attributes::EntityAttributes,
    ) -> Result<(), TopologyError> {
        let _ = self.solid(solid)?;
        self.record_solid_attribute(solid)?;
        // Conservative cache-only invalidation: attributes never affect
        // spatial bounds, but a needless rebuild is acceptable and this
        // closes any future attribute-derived query without a second audit.
        self.bump_cache_generation();
        self.attributes.set_solid(solid, attributes);
        Ok(())
    }

    /// Sets or clears a face's attributes after validating that it is live.
    ///
    /// An empty value clears the entry.
    ///
    /// Attribute changes are not model mutations for journal purposes:
    /// they never change which entity an entity *is*, so they cannot break
    /// a lineage claim.
    ///
    /// # Errors
    ///
    /// Returns [`TopologyError::FaceNotFound`] for a stale or non-live handle.
    pub fn set_face_attributes(
        &mut self,
        face: FaceId,
        attributes: crate::attributes::EntityAttributes,
    ) -> Result<(), TopologyError> {
        let _ = self.face(face)?;
        self.record_face_attribute(face)?;
        // See `set_solid_attributes`: conservative, cache-only.
        self.bump_cache_generation();
        self.attributes.set_face(face, attributes);
        Ok(())
    }

    /// The evolution journal (RFC 0003, Stage 1). Read-only; record through
    /// [`Self::journal_begin`] and the `journal_record_*` methods.
    #[must_use]
    pub fn journal(&self) -> &Journal {
        &self.journal
    }

    /// Opens a journaled operation, detecting unjournaled history first.
    ///
    /// If any mutation has happened since the journal's newest entry — an
    /// unjournaled operation, a failed operation's partial work before its
    /// rollback pattern was skipped, a direct edit — a synthetic
    /// **global barrier** entry
    /// ([`UNJOURNALED_MUTATIONS`](crate::journal::UNJOURNALED_MUTATIONS))
    /// is recorded before the returned token is issued, so no gap can
    /// impersonate continuity. An empty journal records no barrier:
    /// pre-journal history is absent by definition, not severed.
    ///
    /// The returned token is consumed by
    /// [`Self::journal_record_evolution`] or
    /// [`Self::journal_record_barrier`]. Dropping it without recording is
    /// safe — the operation's mutations surface as a gap at the next
    /// `journal_begin`.
    pub fn journal_begin(&mut self, kind: impl Into<String>) -> PendingOp {
        if let Some(last) = self.journal.last_ticks()
            && last != self.mutation_ticks
        {
            self.journal.record_global_barrier(self.mutation_ticks);
        }
        PendingOp {
            kind: kind.into(),
            scope: Vec::new(),
        }
    }

    /// Records the evolution entry for a journaled operation.
    ///
    /// Call after the operation completed, with the events it recorded
    /// while building its result. Entities the draft does not mention have
    /// no continuity across this operation — absent claims are gaps, not
    /// implicit preservation.
    ///
    /// # Errors
    ///
    /// Returns [`TopologyError::JournalDuplicateEvent`] if the draft makes
    /// two claims about one entity; nothing is recorded.
    pub fn journal_record_evolution(
        &mut self,
        pending: PendingOp,
        draft: EvolutionDraft,
    ) -> Result<OpId, TopologyError> {
        // A refused draft interns nothing observable: keep today's behavior
        // of leaving any interned pairs in place on error.
        let (op, created) = self.journal.record_evolution(
            pending.kind,
            pending.scope,
            draft,
            self.mutation_ticks,
        )?;
        self.record_journal_created(created);
        Ok(op)
    }

    /// Copies face attributes forward across one journaled operation,
    /// driven by its entry's events (RFC 0003, Stage 4).
    ///
    /// The journal-driven generalization of the Issue 14 propagation
    /// rules, claim for claim:
    ///
    /// - **`Preserved` / `Modified`** subjects receive their source
    ///   face's attributes — a split's pieces are each still the same
    ///   semantic surface, so every piece gets the name **unchanged**
    ///   (the kernel never synthesizes, suffixes, or concatenates names).
    /// - **`Merged`** subjects receive attributes only when every
    ///   attributed input agrees; disagreeing inputs are a counted
    ///   conflict and the output stays bare — a merge does not toss coins
    ///   between names.
    /// - **`Generated`** and **`Unresolved`** subjects receive nothing
    ///   (`Unresolved` is counted) — an attribute never rides on a
    ///   guessed binding.
    /// - Inputs keep their own attributes (copy-forward only); non-face
    ///   subjects are skipped (the attribute store's v1 scope is solids
    ///   and faces).
    ///
    /// A geometry-derived entry propagates only when `allow_inferred` is
    /// set — riding attributes on inference is a policy the caller must
    /// opt into knowingly; a refusal is reported, not silent. Barrier
    /// entries carry nothing (they have no claims to ride).
    ///
    /// Attribute writes are not model mutations, so propagating between
    /// journaled operations never creates an unjournaled-mutation gap.
    ///
    /// # Errors
    ///
    /// Returns [`TopologyError::RefUnknownOperation`] if `op` is not in
    /// the journal (never journaled, or truncated by a rollback).
    pub fn propagate_attributes_for_op(
        &mut self,
        op: OpId,
        allow_inferred: bool,
    ) -> Result<crate::journal::JournalAttributePropagation, TopologyError> {
        use crate::journal::{EntityEvent, EntityKind, EntryPayload, JournalAttributePropagation};

        let mut report = JournalAttributePropagation::default();
        let Some(entry) = self.journal.entries().iter().find(|entry| entry.op() == op) else {
            return Err(TopologyError::RefUnknownOperation { op: op.value() });
        };
        let (origin, events) = match entry.payload() {
            EntryPayload::Evolution { origin, events, .. } => (*origin, events),
            // A barrier has no claims to ride: nothing carries.
            EntryPayload::Barrier { .. } | EntryPayload::GlobalBarrier => return Ok(report),
        };
        if origin == crate::journal::RecordedOrigin::Geometry && !allow_inferred {
            report.refused_inferred = true;
            return Ok(report);
        }

        // Snapshot phase: read every carried attribute before mutating.
        // Events are subject-ordinal-sorted, so the pass is deterministic.
        let face_attributes = |journal_ordinal: crate::journal::JournalOrdinal| {
            self.journal
                .key_of(journal_ordinal)
                .filter(|key| key.kind == EntityKind::Face)
                .and_then(|key| self.faces.id_from_index(key.index))
                .and_then(|id| self.attributes.face(id))
        };
        let mut writes: Vec<(usize, crate::attributes::EntityAttributes)> = Vec::new();
        for (subject, event) in events {
            let Some(subject_key) = self.journal.key_of(*subject) else {
                continue;
            };
            if subject_key.kind != EntityKind::Face {
                continue;
            }
            let attributes = match event {
                EntityEvent::Preserved { from } | EntityEvent::Modified { from } => {
                    face_attributes(*from)
                }
                EntityEvent::Merged { from } => {
                    let mut distinct: Vec<&crate::attributes::EntityAttributes> = Vec::new();
                    for &source in from {
                        if let Some(attributes) = face_attributes(source)
                            && !distinct.contains(&attributes)
                        {
                            distinct.push(attributes);
                        }
                    }
                    match distinct.as_slice() {
                        [] => None,
                        [agreed] => Some(*agreed),
                        _ => {
                            report.merge_conflicts += 1;
                            None
                        }
                    }
                }
                EntityEvent::Unresolved { .. } => {
                    report.unresolved_outputs += 1;
                    None
                }
                EntityEvent::Generated { .. } => None,
                // A deletion subject is an input, which may still be live in
                // its own solid. Attribute propagation only writes outputs.
                EntityEvent::Deleted => continue,
            };
            if attributes.is_some() || face_attributes(*subject).is_some() {
                writes.push((subject_key.index, attributes.cloned().unwrap_or_default()));
            }
        }

        // Deterministic write order regardless of upstream ordering.
        writes.compact_sort_by_key(|(index, _)| *index);
        for (index, attributes) in writes {
            if let Some(face) = self.faces.id_from_index(index) {
                let carries = !attributes.is_empty();
                if self.set_face_attributes(face, attributes).is_ok() && carries {
                    report.carried += 1;
                }
            }
        }
        Ok(report)
    }

    /// Installs a journal restored from a serialized snapshot
    /// (RFC 0003, Stage 5), replacing the current journal.
    ///
    /// The mutation counter is synced to the loaded journal's newest
    /// entry, so a topology restored together with its journal reads as
    /// consistent — a clean load is not an unjournaled gap. Any mutation
    /// after this call diverges the counter again and severs as usual.
    ///
    /// This is the deserialization path; installing a journal that does
    /// not describe this topology's history would fake continuity, and
    /// the caller (the document reader) owns that consistency.
    pub fn load_journal(&mut self, journal: Journal) {
        self.record_journal_replace();
        self.trip_append_if_armed();
        // Journal-only replacement does not change geometry, but the tick
        // sync can move backwards. Invalidate conservatively so no caller
        // can mistake the synced tick for an unchanged cache generation.
        self.bump_cache_generation();
        if let Some(ticks) = journal.last_ticks() {
            self.mutation_ticks = ticks;
        }
        self.journal = journal;
    }

    /// Records an explicit barrier entry for an operation that produces no
    /// evolution records: every entity in `affected` (the result's
    /// entities) is unresolved across it, and a resolver chasing a
    /// reference through this entry fails closed naming the operation.
    pub fn journal_record_barrier(&mut self, pending: PendingOp, affected: Vec<EntityKey>) -> OpId {
        let (op, created) =
            self.journal
                .record_barrier(pending.kind, pending.scope, affected, self.mutation_ticks);
        self.record_journal_created(created);
        op
    }
    arena_get_mut!(
        compsolid_mut,
        compsolids,
        CompSolid,
        CompSolidId,
        CompSolidNotFound,
        record_compsolid_overwrite
    );

    arena_api!(
        add = add_vertex,
        arena = vertices,
        arena_fn = vertices,
        count = num_vertices,
        id_from_index = vertex_id_from_index,
        T = Vertex,
        Id = VertexId
    );

    arena_api!(
        add = add_edge,
        arena = edges,
        arena_fn = edges,
        count = num_edges,
        id_from_index = edge_id_from_index,
        T = Edge,
        Id = EdgeId
    );

    arena_api!(
        add = add_wire,
        arena = wires,
        arena_fn = wires,
        count = num_wires,
        id_from_index = wire_id_from_index,
        T = Wire,
        Id = WireId
    );

    /// Allocates a face and immediately promotes its valid wire boundary to
    /// authoritative Loop/Coedge storage.
    ///
    /// The wire references remain as a compatibility facade synchronized by
    /// topology-owned boundary mutation APIs.
    /// Legacy callers may still construct an invalid face containing stale
    /// handles; as before, allocation succeeds, but no authoritative loops
    /// are installed and strict consumers return the corresponding not-found
    /// error when they inspect the boundary.
    pub fn add_face(&mut self, mut value: Face) -> FaceId {
        let resolves = self.face_boundary_resolves(&value);
        // A cloned Face is a construction specification, not permission to
        // share another face's owned Loop handles.
        value.replace_boundary_loops(Vec::new());
        self.mutation_ticks = self.mutation_ticks.saturating_add(1);
        self.bump_cache_generation();
        let face_id = self.faces.alloc(value);
        if resolves {
            // Every touched loop, coedge, face, and index key is freshly
            // allocated and no authority is replaced, so this fails only for
            // a boundary using one (edge, orientation) twice over a
            // pre-existing edge: an armed append-only guard refuses the
            // overwrite and its tripped scope retries on the full path.
            let _ = self.install_fresh_face_loops(face_id);
        }
        face_id
    }

    /// Whether every boundary wire of `face`, and every edge those wires
    /// use, resolves: the condition under which [`Self::add_face`] derives
    /// loops (the checks [`Self::boundary_loop_specs`] makes, without
    /// copying the wires).
    fn face_boundary_resolves(&self, face: &Face) -> bool {
        std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .all(|wire_id| {
                self.wires.get(wire_id).is_some_and(|wire| {
                    wire.edges()
                        .iter()
                        .all(|oriented| self.edges.get(oriented.edge()).is_some())
                })
            })
    }

    /// [`Self::install_face_loop_specs_carrying`] for a face [`Self::add_face`]
    /// allocated just now, carrying nothing and replacing nothing.
    ///
    /// Reads the boundary straight from the face's wires instead of from
    /// copied specs, and writes the fresh loops and face without overwrite
    /// records: both slots were allocated by this call, above every live
    /// scope's slot mark, so [`UndoLog::keeps_slot_record`] would skip them
    /// anyway (and an armed append-only guard never refuses a fresh slot).
    /// Allocation, index, and guard traffic is otherwise identical, in the
    /// same order, including the early return on a refused index write.
    fn install_fresh_face_loops(&mut self, face_id: FaceId) -> Result<(), TopologyError> {
        self.bump_cache_generation();
        let Self {
            faces,
            wires,
            loops,
            coedges,
            pcurves,
            undo,
            ..
        } = self;
        let Some(face) = faces.get(face_id) else {
            return Err(TopologyError::FaceNotFound(face_id));
        };
        let mut new_loops = Vec::with_capacity(1 + face.inner_wires().len());
        for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
        {
            let wire = wires
                .get(wire_id)
                .ok_or(TopologyError::WireNotFound(wire_id))?;
            let loop_id = loops.alloc(Loop::new(face_id, Vec::new(), wire.is_closed()));
            let mut coedge_ids = Vec::with_capacity(wire.edges().len());
            for oriented in wire.edges() {
                let coedge_id =
                    coedges.alloc(Coedge::new(oriented.edge(), oriented.is_forward(), loop_id));
                undo.index_pcurve_use(
                    pcurves,
                    PCurveKey::new(oriented.edge(), face_id, oriented.is_forward()),
                    coedge_id,
                )?;
                coedge_ids.push(coedge_id);
            }
            if let Some(loop_entity) = loops.get_mut(loop_id) {
                *loop_entity = Loop::new(face_id, coedge_ids, wire.is_closed());
            }
            new_loops.push(loop_id);
        }
        if let Some(face) = faces.get_mut(face_id) {
            face.replace_boundary_loops(new_loops);
        }
        Ok(())
    }

    /// Returns the face arena for iteration and queries.
    #[must_use]
    pub fn faces(&self) -> &Arena<Face> {
        &self.faces
    }

    /// Returns the number of live faces.
    #[must_use]
    pub fn num_faces(&self) -> usize {
        self.faces.len()
    }

    /// Reconstructs a live face ID from its arena index.
    #[must_use]
    pub fn face_id_from_index(&self, index: usize) -> Option<FaceId> {
        self.faces.id_from_index(index)
    }

    arena_api!(
        add = add_shell,
        arena = shells,
        arena_fn = shells,
        count = num_shells,
        id_from_index = shell_id_from_index,
        T = Shell,
        Id = ShellId
    );

    arena_api!(
        add = add_solid,
        arena = solids,
        arena_fn = solids,
        count = num_solids,
        id_from_index = solid_id_from_index,
        T = Solid,
        Id = SolidId
    );

    arena_api!(
        add = add_compound,
        arena = compounds,
        arena_fn = compounds,
        count = num_compounds,
        id_from_index = compound_id_from_index,
        T = Compound,
        Id = CompoundId
    );

    arena_api!(
        add = add_compsolid,
        arena = compsolids,
        arena_fn = compsolids,
        count = num_compsolids,
        id_from_index = compsolid_id_from_index,
        T = CompSolid,
        Id = CompSolidId
    );

    fn boundary_loop_specs(
        &self,
        wire_ids: &[WireId],
        replacement: Option<(WireId, &Wire)>,
    ) -> Result<Vec<BoundaryLoopSpec>, TopologyError> {
        let mut specs = Vec::with_capacity(wire_ids.len());
        for &wire_id in wire_ids {
            let wire = match replacement {
                Some((replacement_id, replacement_wire)) if replacement_id == wire_id => {
                    replacement_wire
                }
                _ => self.wire(wire_id)?,
            };
            for oriented in wire.edges() {
                self.edge(oriented.edge())?;
            }
            specs.push(BoundaryLoopSpec {
                oriented_edges: wire.edges().to_vec(),
                closed: wire.is_closed(),
            });
        }
        Ok(specs)
    }

    fn install_face_loop_specs(
        &mut self,
        face_id: FaceId,
        specs: Vec<BoundaryLoopSpec>,
    ) -> Result<(), TopologyError> {
        let carried_authority = self.carried_face_authority(face_id);
        self.install_face_loop_specs_carrying(face_id, specs, carried_authority, true)
    }

    fn carried_face_authority(
        &self,
        face_id: FaceId,
    ) -> HashMap<(EdgeId, bool), CarriedCoedgeAuthority> {
        let mut carried = HashMap::new();
        let Some(face) = self.faces.get(face_id) else {
            return carried;
        };
        for &loop_id in face.boundary_loops() {
            let Some(boundary_loop) = self.loops.get(loop_id) else {
                continue;
            };
            for &coedge_id in boundary_loop.coedges() {
                let Some(coedge) = self.coedges.get(coedge_id) else {
                    continue;
                };
                carried.insert(
                    (coedge.edge(), coedge.is_forward()),
                    CarriedCoedgeAuthority {
                        pcurve: coedge.pcurve().cloned(),
                        periodic_winding: coedge.periodic_winding(),
                    },
                );
            }
        }
        carried
    }

    fn install_face_loop_specs_carrying(
        &mut self,
        face_id: FaceId,
        specs: Vec<BoundaryLoopSpec>,
        mut carried_authority: HashMap<(EdgeId, bool), CarriedCoedgeAuthority>,
        replace_existing: bool,
    ) -> Result<(), TopologyError> {
        // Loop/coedge rebuilds change boundary identity even when the
        // journal tick path does not bump (notably the `build_face_loops`
        // derivation fallback). Invalidate the spatial cache up front:
        // a needless rebuild on error is acceptable, stale reuse is not.
        self.bump_cache_generation();
        if replace_existing {
            // Record every removed index entry before destroying it; entries
            // of a pre-existing face trip an armed append-only guard here,
            // before any retirement or write lands.
            let removed = self.pcurves.uses_for_face(face_id);
            for &(edge, forward, _) in &removed {
                self.record_pcurve_write(edge, face_id, forward)?;
            }
            // Exactly the face's entries: removing them by key avoids a
            // second pass over every use in the document.
            for (edge, forward, _) in removed {
                self.pcurves
                    .remove_key(PCurveKey::new(edge, face_id, forward));
            }
            let old_loops = self
                .faces
                .get(face_id)
                .map(|face| face.boundary_loops().to_vec())
                .unwrap_or_default();
            for loop_id in old_loops {
                let retired_coedges = self
                    .loops
                    .get(loop_id)
                    .map(|old_loop| old_loop.coedges().to_vec())
                    .unwrap_or_default();
                for coedge_id in retired_coedges {
                    self.record_coedge_retire(coedge_id)?;
                }
                self.record_loop_retire(loop_id)?;
            }
        }

        let mut new_loops = Vec::with_capacity(specs.len());
        for spec in specs {
            let loop_id = self
                .loops
                .alloc(Loop::new(face_id, Vec::new(), spec.closed));
            let mut coedge_ids = Vec::with_capacity(spec.oriented_edges.len());
            for oriented in &spec.oriented_edges {
                // `add_face` carries nothing; skip hashing the key into an
                // empty map once per coedge.
                let carried = if carried_authority.is_empty() {
                    None
                } else {
                    carried_authority.remove(&(oriented.edge(), oriented.is_forward()))
                }
                .unwrap_or(CarriedCoedgeAuthority {
                    pcurve: None,
                    periodic_winding: PeriodicWinding::ZERO,
                });
                let coedge_id = self.coedges.alloc(Coedge::with_pcurve(
                    oriented.edge(),
                    oriented.is_forward(),
                    loop_id,
                    carried.pcurve,
                ));
                if carried.periodic_winding != PeriodicWinding::ZERO {
                    self.record_coedge_overwrite(coedge_id)?;
                    if let Some(coedge) = self.coedges.get_mut(coedge_id) {
                        coedge.replace_periodic_winding(carried.periodic_winding);
                    }
                }
                self.index_pcurve_use(oriented.edge(), face_id, oriented.is_forward(), coedge_id)?;
                coedge_ids.push(coedge_id);
            }
            self.record_loop_overwrite(loop_id)?;
            if let Some(loop_entity) = self.loops.get_mut(loop_id) {
                *loop_entity = Loop::new(face_id, coedge_ids, spec.closed);
            }
            new_loops.push(loop_id);
        }
        self.record_face_overwrite(face_id)?;
        if let Some(face) = self.faces.get_mut(face_id) {
            face.replace_boundary_loops(new_loops);
        }
        Ok(())
    }

    /// Atomically replaces a stored wire used by one or more face boundaries.
    ///
    /// The complete replacement is validated before any state changes. Every
    /// face that references `wire_id` keeps only pcurves for uses still present
    /// in its boundary, and an existing derived Loop/Coedge view is rebuilt in
    /// the same commit. A free wire can use this method too; with no owning
    /// faces, only the wire itself changes.
    ///
    /// This is the sanctioned RFC 0002 Stage-1 mutation path. It composes with
    /// [`transaction::run_transacted`](crate::transaction::run_transacted): an
    /// enclosing failed operation restores the prior wire, pcurves, and exact
    /// derived-loop handles while permanently retiring handles allocated by
    /// the rolled-back mutation.
    ///
    /// # Errors
    ///
    /// Returns a not-found error when `wire_id` or any edge referenced by the
    /// replacement is invalid. No topology state changes on error.
    pub fn replace_boundary_wire(
        &mut self,
        wire_id: WireId,
        replacement: Wire,
    ) -> Result<(), TopologyError> {
        self.wire(wire_id)?;

        let mut affected = Vec::new();
        for (face_id, face) in self.faces.iter() {
            if face.outer_wire() != wire_id && !face.inner_wires().contains(&wire_id) {
                continue;
            }
            let mut wire_ids = vec![face.outer_wire()];
            wire_ids.extend(face.inner_wires().iter().copied());
            let specs = self.boundary_loop_specs(&wire_ids, Some((wire_id, &replacement)))?;
            affected.push((face_id, specs));
        }
        if affected.is_empty() {
            self.boundary_loop_specs(&[wire_id], Some((wire_id, &replacement)))?;
        }

        self.record_wire_overwrite(wire_id)?;
        let stored = self
            .wires
            .get_mut(wire_id)
            .ok_or(TopologyError::WireNotFound(wire_id))?;
        *stored = replacement;
        self.mutation_ticks = self.mutation_ticks.saturating_add(1);
        self.bump_cache_generation();

        for (face_id, specs) in affected {
            self.install_face_loop_specs(face_id, specs)?;
        }
        Ok(())
    }

    /// Atomically replaces a face's complete outer/inner boundary-wire set.
    ///
    /// Every referenced wire and edge is validated before commit. Stale
    /// pcurve uses are removed and an existing derived Loop/Coedge view is
    /// rebuilt from the new outer-then-inner order without exposing an
    /// intermediate torn boundary.
    ///
    /// # Errors
    ///
    /// Returns a not-found error when the face, a replacement wire, or any
    /// referenced edge is invalid. No topology state changes on error.
    pub fn set_face_boundary_wires(
        &mut self,
        face_id: FaceId,
        outer_wire: WireId,
        inner_wires: Vec<WireId>,
    ) -> Result<(), TopologyError> {
        self.face(face_id)?;
        let mut wire_ids = vec![outer_wire];
        wire_ids.extend(inner_wires.iter().copied());
        let specs = self.boundary_loop_specs(&wire_ids, None)?;
        self.record_face_overwrite(face_id)?;
        let face = self
            .faces
            .get_mut(face_id)
            .ok_or(TopologyError::FaceNotFound(face_id))?;
        face.replace_boundary_wires(outer_wire, inner_wires);
        self.mutation_ticks = self.mutation_ticks.saturating_add(1);
        self.bump_cache_generation();
        self.install_face_loop_specs(face_id, specs)?;
        Ok(())
    }

    /// Reverses the traversal of every boundary of `faces` in place.
    ///
    /// Each distinct wire of the faces reverses its use order and every use's
    /// direction; a closed wire keeps its first edge first. Each face's
    /// authoritative loops follow position for position, keeping their loop
    /// and coedge identities, and the pcurve-use index is re-keyed to the
    /// flipped orientations. Per-use parameter-space traces (pcurves and
    /// periodic lifts) are cleared: a trace's endpoint convention follows the
    /// use's direction, so callers that need one re-derive it.
    ///
    /// Both uses of an edge shared by two of `faces` flip together, so they
    /// stay opposite and `reversed` flags need no change. A wire shared with
    /// a face outside `faces` is refused: that face's loops would no longer
    /// match its wire. Cost is linear in the size of the boundaries plus one
    /// pass over the live faces for that ownership check.
    ///
    /// Composes with [`transaction::run_transacted`](crate::transaction::run_transacted):
    /// every write is recorded before it lands.
    ///
    /// # Errors
    ///
    /// Returns a not-found error for a stale face, wire, loop, coedge or
    /// edge, [`TopologyError::LoopWireMismatch`] when a face's loops
    /// disagree with its wires, or [`TopologyError::NonManifold`] when a
    /// wire is also a boundary of a face outside `faces`. Nothing changes on
    /// these errors.
    pub fn reverse_face_boundaries(&mut self, faces: &[FaceId]) -> Result<(), TopologyError> {
        let mut seen_faces = HashSet::with_capacity(faces.len());
        let mut targets = Vec::with_capacity(faces.len());
        let mut wires = Vec::new();
        let mut seen_wires = HashSet::new();
        for &face_id in faces {
            if !seen_faces.insert(face_id) {
                continue;
            }
            let face = self.face(face_id)?;
            for wire_id in
                std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                for oriented in self.wire(wire_id)?.edges() {
                    self.edge(oriented.edge())?;
                }
                if seen_wires.insert(wire_id) {
                    wires.push(wire_id);
                }
            }
            if !face.boundary_loops().is_empty() {
                crate::validation::validate_face_loops(self, face_id)?;
            }
            targets.push(face_id);
        }
        // Nothing to reverse is no mutation: counting one would put a
        // spurious unjournaled-mutation barrier in front of the next op.
        if targets.is_empty() {
            return Ok(());
        }
        for (face_id, face) in self.faces.iter() {
            if seen_faces.contains(&face_id) {
                continue;
            }
            if let Some(shared) = std::iter::once(face.outer_wire())
                .chain(face.inner_wires().iter().copied())
                .find(|wire_id| seen_wires.contains(wire_id))
            {
                return Err(TopologyError::NonManifold {
                    reason: format!(
                        "cannot reverse wire {shared:?}: it also bounds face {face_id:?}, \
                         which is not being reversed"
                    ),
                });
            }
        }

        self.mutation_ticks = self.mutation_ticks.saturating_add(1);
        self.bump_cache_generation();
        for wire_id in wires {
            self.record_wire_overwrite(wire_id)?;
            let wire = self
                .wires
                .get_mut(wire_id)
                .ok_or(TopologyError::WireNotFound(wire_id))?;
            let closed = wire.is_closed();
            let uses = wire.edges_mut();
            reverse_traversal(uses, closed);
            for oriented in uses.iter_mut() {
                *oriented = OrientedEdge::new(oriented.edge(), !oriented.is_forward());
            }
        }

        for face_id in targets {
            let loop_ids = self
                .faces
                .get(face_id)
                .map(|face| face.boundary_loops().to_vec())
                .unwrap_or_default();
            // Unindex every old use before indexing any new one: a seam's
            // two uses trade keys.
            let mut flipped = Vec::new();
            for &loop_id in &loop_ids {
                let coedge_ids = self.face_loop(loop_id)?.coedges().to_vec();
                for coedge_id in coedge_ids {
                    let coedge = self.coedge(coedge_id)?;
                    let (edge, forward) = (coedge.edge(), coedge.is_forward());
                    self.record_pcurve_write(edge, face_id, forward)?;
                    self.pcurves
                        .remove_key(PCurveKey::new(edge, face_id, forward));
                    self.record_coedge_overwrite(coedge_id)?;
                    let coedge = self
                        .coedges
                        .get_mut(coedge_id)
                        .ok_or(TopologyError::CoedgeNotFound(coedge_id))?;
                    coedge.reverse_direction();
                    flipped.push((edge, !forward, coedge_id));
                }
                self.record_loop_overwrite(loop_id)?;
                if let Some(boundary_loop) = self.loops.get_mut(loop_id) {
                    boundary_loop.reverse_traversal();
                }
            }
            for (edge, forward, coedge_id) in flipped {
                self.index_pcurve_use(edge, face_id, forward, coedge_id)?;
            }
        }
        Ok(())
    }

    /// Returns this face's authoritative loops, deriving them once from the
    /// compatibility wire facade only for a legacy underived face.
    ///
    /// New faces receive loops during [`Self::add_face`], so normal calls are
    /// read-only and preserve Loop/Coedge identity. The derivation fallback
    /// exists for pre-flip serialized or manually assembled topology.
    ///
    /// # Errors
    ///
    /// Returns a not-found error if the face, any of its wires, or any
    /// referenced edge is invalid. Nothing is retired or allocated on
    /// error.
    pub fn build_face_loops(&mut self, face_id: FaceId) -> Result<Vec<LoopId>, TopologyError> {
        if let Some(loops) = self
            .faces
            .get(face_id)
            .map(Face::boundary_loops)
            .filter(|loops| !loops.is_empty())
        {
            return Ok(loops.to_vec());
        }
        let face = self.face(face_id)?;
        let mut wire_ids = vec![face.outer_wire()];
        wire_ids.extend(face.inner_wires().iter().copied());
        let specs = self.boundary_loop_specs(&wire_ids, None)?;
        self.install_face_loop_specs(face_id, specs)?;
        // The install recorded the face as live before writing its loops.
        self.faces
            .get(face_id)
            .map(|face| face.boundary_loops().to_vec())
            .ok_or(TopologyError::FaceNotFound(face_id))
    }

    /// The authoritative loops for a face, in outer-then-inner order, or
    /// `None` only for invalid/legacy topology not yet promoted.
    #[must_use]
    pub fn loops_of_face(&self, face_id: FaceId) -> Option<&[LoopId]> {
        self.faces
            .get(face_id)
            .map(Face::boundary_loops)
            .filter(|loops| !loops.is_empty())
    }

    /// Materializes a face's authoritative boundary uses as compatibility
    /// oriented edges, in outer-then-inner loop order.
    ///
    /// New boundary-aware code should retain the coedge identities from
    /// [`Self::loops_of_face`]. This adapter exists for algorithms whose
    /// current input is an owned sequence of [`OrientedEdge`].
    ///
    /// # Errors
    ///
    /// Returns a typed not-found error for a stale face, loop, or coedge.
    pub fn face_oriented_edges(&self, face_id: FaceId) -> Result<Vec<OrientedEdge>, TopologyError> {
        let face = self.face(face_id)?;
        if face.boundary_loops().is_empty() {
            return Err(TopologyError::LoopWireMismatch { face: face_id });
        }
        let mut oriented = Vec::new();
        for &loop_id in face.boundary_loops() {
            for &coedge_id in self.face_loop(loop_id)?.coedges() {
                let coedge = self.coedge(coedge_id)?;
                oriented.push(OrientedEdge::new(coedge.edge(), coedge.is_forward()));
            }
        }
        Ok(oriented)
    }

    /// Every live coedge use of the given edge, across all derived loops.
    ///
    /// A seam edge on a periodic face reports two uses; an edge shared by
    /// two faces reports one use per face boundary that has been derived.
    #[must_use]
    pub fn coedges_of_edge(&self, edge: EdgeId) -> Vec<CoedgeId> {
        self.coedges
            .iter()
            .filter(|(_, coedge)| coedge.edge() == edge)
            .map(|(id, _)| id)
            .collect()
    }

    /// Number of live loops.
    #[must_use]
    pub fn num_loops(&self) -> usize {
        self.loops.len()
    }

    /// Number of live coedges.
    #[must_use]
    pub fn num_coedges(&self) -> usize {
        self.coedges.len()
    }

    pub(crate) fn live_loop_ids(&self) -> impl Iterator<Item = LoopId> + '_ {
        self.loops.iter().map(|(id, _)| id)
    }

    pub(crate) fn live_coedge_ids(&self) -> impl Iterator<Item = CoedgeId> + '_ {
        self.coedges.iter().map(|(id, _)| id)
    }

    pub(crate) fn indexed_coedge_use(
        &self,
        edge: EdgeId,
        face: FaceId,
        forward: bool,
    ) -> Option<CoedgeId> {
        self.pcurves.get_use(edge, face, forward)
    }

    /// Retires a solid and every entity in its topology tree that no other
    /// live body references.
    ///
    /// Other solids and explicitly tagged sheet shells retain their complete
    /// subtrees. A wire not owned by any face boundary is a standalone wire
    /// body and retains its edges and vertices. Face-owned wires remain part
    /// of their owning face's subtree; their default wire tag alone does not
    /// make every solid boundary an independent root. A live face outside
    /// the retiring solid's tree, including one that no shell holds (a
    /// sketch profile whose edges an extrusion's cap reuses), retains its
    /// wires, loops, coedges, edges, vertices and pcurve entries, so it stays
    /// valid and usable after the delete.
    ///
    /// Retirement invalidates the solid handle and unshared shell, face,
    /// wire, edge, vertex, and pcurve handles. It does **not** compact the
    /// arenas or reclaim their allocated memory; future entities append to
    /// new slots so stale handles can never alias them.
    ///
    /// # Errors
    ///
    /// Returns [`DeleteSolidError`] if `solid` is invalid, if a live compound or
    /// comp-solid still references it, or if any live body contains an
    /// invalid topology reference. No entities are retired when validation or
    /// reference discovery fails.
    pub fn delete_solid(&mut self, solid: SolidId) -> Result<(), DeleteSolidError> {
        let mut retiring = self.collect_solid_entities(solid)?;
        if let Some((compound_id, _)) = self
            .compounds
            .iter()
            .find(|(_, compound)| compound.solids().contains(&solid))
        {
            return Err(DeleteSolidError::Referenced {
                solid,
                dependent: "compound",
                dependent_index: compound_id.index(),
            });
        }
        if let Some((compsolid_id, _)) = self
            .compsolids
            .iter()
            .find(|(_, compsolid)| compsolid.solids().contains(&solid))
        {
            return Err(DeleteSolidError::Referenced {
                solid,
                dependent: "comp-solid",
                dependent_index: compsolid_id.index(),
            });
        }

        let mut retained = DenseEntityMarks::for_topology(self);
        for (other_id, _) in self.solids.iter() {
            if other_id != solid {
                self.collect_solid_entities_into(other_id, &mut retained)?;
            }
        }

        // Sheet shells are explicit roots. Ordinary solid-owned shells are
        // not roots by themselves: retaining every live shell here would keep
        // the deleted solid's entire exclusive subtree alive.
        for (sheet_id, shell) in self.shells.iter() {
            if shell.body_class() == BodyClass::Sheet {
                self.collect_shell_entities_into(sheet_id, &mut retained)?;
            }
        }

        // Wires all carry the wire tag, including face boundaries. Only a
        // wire with no owning face is a standalone root under the current
        // representation; a boundary wire is retained through its live body.
        //
        // Every live face outside the retiring solid's own tree is a root
        // too, whether or not a shell holds it: a sketch profile face whose
        // edges an extrusion's cap reuses keeps its whole boundary when the
        // extrusion is deleted. Faces of other solids and sheet shells are
        // already marked above, so this walks only the loose ones.
        let mut face_owned_wires = vec![false; self.wires.slot_len()];
        for (face_id, face) in self.faces.iter() {
            for wire_id in
                std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                if let Some(owned) = face_owned_wires.get_mut(wire_id.index()) {
                    *owned = true;
                }
            }
            if !DenseEntityMarks::is_marked(&retained.faces, face_id.index())
                && !retiring.faces.contains(&face_id)
            {
                self.retain_loose_face_boundary(face_id, face, &mut retained);
            }
        }
        for (wire_id, _) in self.wires.iter() {
            if !DenseEntityMarks::is_marked(&face_owned_wires, wire_id.index()) {
                self.collect_wire_entities_into(wire_id, &mut retained)?;
            }
        }

        let kept = |flags: &[bool], index: usize| DenseEntityMarks::is_marked(flags, index);
        retiring
            .vertices
            .retain(|id| !kept(&retained.vertices, id.index()));
        retiring
            .edges
            .retain(|id| !kept(&retained.edges, id.index()));
        retiring
            .wires
            .retain(|id| !kept(&retained.wires, id.index()));
        retiring
            .faces
            .retain(|id| !kept(&retained.faces, id.index()));
        retiring
            .shells
            .retain(|id| !kept(&retained.shells, id.index()));

        // Count the mutation only once validation has passed: a refusal
        // changes nothing, and a tick would open a spurious journal gap.
        // Everything below retires or records; a guard trip part-way still
        // leaves the tick counted.
        self.mutation_ticks = self.mutation_ticks.saturating_add(1);
        self.bump_cache_generation();
        for face_id in &retiring.faces {
            let loop_ids = self
                .faces
                .get(*face_id)
                .map(|face| face.boundary_loops().to_vec())
                .unwrap_or_default();
            for loop_id in loop_ids {
                let retired_coedges = self
                    .loops
                    .get(loop_id)
                    .map(|retired_loop| retired_loop.coedges().to_vec())
                    .unwrap_or_default();
                for coedge_id in retired_coedges {
                    self.record_coedge_retire(coedge_id)?;
                }
                self.record_loop_retire(loop_id)?;
            }
        }
        // Record every affected index and attribute entry before removing
        // it, so a guard on a pre-existing entry can refuse the removal.
        self.record_retiring_pcurve_uses(&retiring)?;
        for &face_id in &retiring.faces {
            self.record_face_attribute(face_id)?;
        }
        self.record_solid_attribute(solid)?;
        self.pcurves
            .remove_for_retired_entities(&retiring.edges, &retiring.faces);
        self.attributes
            .remove_for_retired_entities(&std::iter::once(solid).collect(), &retiring.faces);
        self.record_solid_retire(solid)?;
        for id in retiring.shells {
            self.record_shell_retire(id)?;
        }
        for id in retiring.faces {
            self.record_face_retire(id)?;
        }
        for id in retiring.wires {
            self.record_wire_retire(id)?;
        }
        for id in retiring.edges {
            self.record_edge_retire(id)?;
        }
        for id in retiring.vertices {
            self.record_vertex_retire(id)?;
        }

        Ok(())
    }

    /// Retires the edges `face`'s wires use, their vertices and the edges'
    /// pcurve-index entries, while the face, its wires, loops and coedges
    /// stay live: the state [`Self::delete_solid`] left a loose sketch
    /// profile in, before it retained loose faces' boundaries, when the
    /// deleted solid's cap reused the profile's edges.
    ///
    /// Test support only (`test-utils`): it builds a document off the
    /// restore fixed point ([`Self::is_restore_fixed_point`]) for tests of
    /// the restore and rollback paths. It records nothing in the undo log.
    /// Call it only on a face whose boundary no other live entity uses.
    ///
    /// # Errors
    ///
    /// Returns a not-found error when the face, one of its wires or one of
    /// their edges is not live; nothing is retired then.
    #[cfg(any(test, feature = "test-utils"))]
    pub fn retire_loose_face_boundary_like_legacy_delete(
        &mut self,
        face: FaceId,
    ) -> Result<(), TopologyError> {
        let face_data = self.face(face)?;
        let mut edges = HashSet::new();
        let mut vertices = Vec::new();
        for wire_id in
            std::iter::once(face_data.outer_wire()).chain(face_data.inner_wires().iter().copied())
        {
            for oriented in self.wire(wire_id)?.edges() {
                let edge = self.edge(oriented.edge())?;
                if edges.insert(oriented.edge()) {
                    vertices.extend([edge.start(), edge.end()]);
                }
            }
        }
        self.bump_cache_generation();
        self.pcurves
            .remove_for_retired_entities(&edges, &HashSet::new());
        for edge in edges {
            self.edges.retire(edge);
        }
        for vertex in vertices {
            self.vertices.retire(vertex);
        }
        Ok(())
    }

    /// Marks the boundary of a live face outside every body as retained: its
    /// wires, the edges they and its loops' coedges use, and their vertices.
    ///
    /// Unlike the body walks, a dangling reference here is skipped, not
    /// refused: such a face (left by an earlier delete that did not retain
    /// it) must not block deleting an unrelated solid, and an entity that is
    /// not live is not retired either way.
    fn retain_loose_face_boundary(
        &self,
        face_id: FaceId,
        face: &Face,
        retained: &mut DenseEntityMarks,
    ) {
        retained.mark_face(face_id);
        let retain_edge = |retained: &mut DenseEntityMarks, edge_id: EdgeId| {
            if let Ok(edge) = self.edge(edge_id)
                && retained.mark_edge(edge_id)
            {
                for vertex_id in [edge.start(), edge.end()] {
                    if self.vertex(vertex_id).is_ok() {
                        retained.mark_vertex(vertex_id);
                    }
                }
            }
        };
        for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
        {
            let Ok(wire) = self.wire(wire_id) else {
                continue;
            };
            if !retained.mark_wire(wire_id) {
                continue;
            }
            for oriented_edge in wire.edges() {
                retain_edge(retained, oriented_edge.edge());
            }
        }
        for &loop_id in face.boundary_loops() {
            let Some(boundary) = self.loops.get(loop_id) else {
                continue;
            };
            for &coedge_id in boundary.coedges() {
                if let Some(coedge) = self.coedges.get(coedge_id) {
                    retain_edge(retained, coedge.edge());
                }
            }
        }
    }

    fn collect_solid_entities(&self, solid: SolidId) -> Result<SolidEntities, TopologyError> {
        let mut entities = SolidEntities::default();
        self.collect_solid_entities_into(solid, &mut entities)?;
        Ok(entities)
    }

    fn collect_solid_entities_into<M: EntityMarks>(
        &self,
        solid: SolidId,
        entities: &mut M,
    ) -> Result<(), TopologyError> {
        let solid_data = self.solid(solid)?;
        for shell_id in std::iter::once(solid_data.outer_shell())
            .chain(solid_data.inner_shells().iter().copied())
        {
            self.collect_shell_entities_into(shell_id, entities)?;
        }
        Ok(())
    }

    fn collect_shell_entities_into<M: EntityMarks>(
        &self,
        shell_id: ShellId,
        entities: &mut M,
    ) -> Result<(), TopologyError> {
        if !entities.mark_shell(shell_id) {
            return Ok(());
        }
        let shell = self.shell(shell_id)?;
        for &face_id in shell.faces() {
            if !entities.mark_face(face_id) {
                continue;
            }
            let face = self.face(face_id)?;
            for wire_id in
                std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                self.collect_wire_entities_into(wire_id, entities)?;
            }
        }
        Ok(())
    }

    fn collect_wire_entities_into<M: EntityMarks>(
        &self,
        wire_id: WireId,
        entities: &mut M,
    ) -> Result<(), TopologyError> {
        if !entities.mark_wire(wire_id) {
            return Ok(());
        }
        let wire = self.wire(wire_id)?;
        for oriented_edge in wire.edges() {
            let edge_id = oriented_edge.edge();
            if !entities.mark_edge(edge_id) {
                continue;
            }
            let edge = self.edge(edge_id)?;
            self.vertex(edge.start())?;
            self.vertex(edge.end())?;
            entities.mark_vertex(edge.start());
            entities.mark_vertex(edge.end());
        }
        Ok(())
    }

    /// Allocates an empty-result solid: a solid backed by a faceless
    /// [`Shell::empty`].
    ///
    /// Booleans whose algebraic outcome is the empty set (e.g. the
    /// intersection of disjoint solids) return this so the result is a
    /// valid, queryable handle reporting zero faces and zero volume,
    /// distinct from a malformed-input error. A shell cannot otherwise
    /// hold zero faces, so this is the only path that produces one.
    pub fn add_empty_solid(&mut self) -> SolidId {
        let shell = self.add_shell(Shell::empty());
        self.add_solid(Solid::new(shell, Vec::new()))
    }

    /// Returns `true` when `solid` is an empty-result sentinel — its
    /// outer shell is faceless and it has no inner shells (see
    /// [`Topology::add_empty_solid`]).
    #[must_use]
    pub fn is_empty_solid(&self, solid: SolidId) -> bool {
        self.solids.get(solid).is_some_and(|s| {
            s.inner_shells().is_empty()
                && self
                    .shells
                    .get(s.outer_shell())
                    .is_some_and(Shell::is_empty)
        })
    }

    /// The pcurve of one edge use, addressed exactly by orientation.
    ///
    /// This — not the `(edge, face)` pair — is how the two parameter-space
    /// branches of a seam edge are addressed (RFC 0002, Stage 2).
    #[must_use]
    pub fn pcurve_oriented(&self, edge: EdgeId, face: FaceId, forward: bool) -> Option<&PCurve> {
        self.pcurves
            .get_use(edge, face, forward)
            .and_then(|coedge_id| self.coedges.get(coedge_id))
            .and_then(Coedge::pcurve)
    }

    /// Sets the pcurve of one edge use, addressed exactly by orientation.
    ///
    /// # Errors
    ///
    /// Returns a typed topology error when the edge, face, or oriented
    /// boundary use is absent. Geometry is never stored outside a coedge.
    pub fn set_pcurve_oriented(
        &mut self,
        edge: EdgeId,
        face: FaceId,
        forward: bool,
        pcurve: PCurve,
    ) -> Result<(), TopologyError> {
        self.edge(edge)?;
        self.face(face)?;
        if self.loops_of_face(face).is_none() {
            let _ = self.build_face_loops(face)?;
        }
        let coedge_id = self.pcurves.get_use(edge, face, forward).ok_or_else(|| {
            TopologyError::NonManifold {
                reason: format!(
                    "face {face:?} has no {orientation} use of edge {edge:?}",
                    orientation = if forward { "forward" } else { "reverse" }
                ),
            }
        })?;
        self.set_coedge_pcurve(coedge_id, pcurve).map(|_| ())
    }

    /// Removes the pcurve of one edge use.
    ///
    /// # Errors
    ///
    /// Returns a typed topology error when the edge, face, or indexed coedge
    /// use is stale.
    pub fn remove_pcurve_oriented(
        &mut self,
        edge: EdgeId,
        face: FaceId,
        forward: bool,
    ) -> Result<Option<PCurve>, TopologyError> {
        self.edge(edge)?;
        self.face(face)?;
        let Some(coedge_id) = self.pcurves.get_use(edge, face, forward) else {
            return Ok(None);
        };
        self.remove_coedge_pcurve(coedge_id)
    }

    /// The pcurve of `edge` on `face`, when that pair identifies at most
    /// one boundary use.
    ///
    /// # Errors
    ///
    /// Returns [`TopologyError::SeamPcurveAmbiguous`] when both orientation
    /// branches exist (a seam edge): the pair no longer identifies a
    /// use, and answering with either branch would be arbitrary. Seam-aware
    /// callers address the use with [`Self::pcurve_oriented`].
    pub fn pcurve(&self, edge: EdgeId, face: FaceId) -> Result<Option<&PCurve>, TopologyError> {
        let uses = self.pcurves.uses_on_face(edge, face);
        match uses.as_slice() {
            [] => Ok(None),
            [(_, coedge_id)] => Ok(self.coedge(*coedge_id)?.pcurve()),
            _ => Err(TopologyError::SeamPcurveAmbiguous { edge, face }),
        }
    }

    /// Whether `edge` has a pcurve on `face`.
    ///
    /// # Errors
    ///
    /// Returns [`TopologyError::SeamPcurveAmbiguous`] when both orientation
    /// branches exist; a bare boolean would hide the seam.
    pub fn has_pcurve(&self, edge: EdgeId, face: FaceId) -> Result<bool, TopologyError> {
        match self.pcurves.uses_on_face(edge, face).as_slice() {
            [] => Ok(false),
            [(_, coedge_id)] => Ok(self.coedge(*coedge_id)?.pcurve().is_some()),
            _ => Err(TopologyError::SeamPcurveAmbiguous { edge, face }),
        }
    }

    /// Sets the pcurve of `edge` on `face`, resolving which use it is.
    ///
    /// Resolution: if the face's authoritative loops use the edge exactly
    /// once, the pcurve is stored on that coedge. Geometry is never retained
    /// for an edge that is absent from the boundary.
    ///
    /// # Errors
    ///
    /// Returns [`TopologyError::SeamPcurveAmbiguous`] when the face uses
    /// the edge twice (a seam): the pair does not identify a use, and the
    /// legacy behavior — silently destroying one branch — is exactly the
    /// defect this API retires. Callers storing seam branches use
    /// [`Self::set_pcurve_oriented`]. Returns a not-found error when the
    /// face or one of its wires is invalid.
    pub fn set_pcurve(
        &mut self,
        edge: EdgeId,
        face: FaceId,
        pcurve: PCurve,
    ) -> Result<(), TopologyError> {
        let uses = self.face_edge_uses(edge, face)?;
        let forward = match uses.as_slice() {
            [forward] => *forward,
            [] => {
                return Err(TopologyError::NonManifold {
                    reason: format!("edge {edge:?} is not used by face {face:?}"),
                });
            }
            _ => return Err(TopologyError::SeamPcurveAmbiguous { edge, face }),
        };
        self.set_pcurve_oriented(edge, face, forward, pcurve)
    }

    /// Removes the pcurve of `edge` on `face`, when the pair identifies at
    /// most one boundary use.
    ///
    /// # Errors
    ///
    /// Returns [`TopologyError::SeamPcurveAmbiguous`] when both orientation
    /// branches exist.
    pub fn remove_pcurve(
        &mut self,
        edge: EdgeId,
        face: FaceId,
    ) -> Result<Option<PCurve>, TopologyError> {
        let stored: Vec<bool> = self.face_edge_uses(edge, face)?;
        match stored.as_slice() {
            [] => Ok(None),
            [forward] => self.remove_pcurve_oriented(edge, face, *forward),
            _ => Err(TopologyError::SeamPcurveAmbiguous { edge, face }),
        }
    }

    /// All stored pcurve uses for a face: `(edge, forward, pcurve)`, in
    /// deterministic (edge index, forward-first) order. A seam edge yields
    /// two entries.
    #[must_use]
    pub fn pcurves_for_face(&self, face: FaceId) -> Vec<(EdgeId, bool, &PCurve)> {
        self.pcurves
            .uses_for_face(face)
            .into_iter()
            .filter_map(|(edge, forward, coedge_id)| {
                self.coedges
                    .get(coedge_id)
                    .and_then(Coedge::pcurve)
                    .map(|pcurve| (edge, forward, pcurve))
            })
            .collect()
    }

    /// All stored pcurve uses for an edge: `(face, forward, pcurve)`, in
    /// deterministic order.
    #[must_use]
    pub fn pcurves_for_edge(&self, edge: EdgeId) -> Vec<(FaceId, bool, &PCurve)> {
        self.pcurves
            .uses_for_edge(edge)
            .into_iter()
            .filter_map(|(face, forward, coedge_id)| {
                self.coedges
                    .get(coedge_id)
                    .and_then(Coedge::pcurve)
                    .map(|pcurve| (face, forward, pcurve))
            })
            .collect()
    }

    /// Number of stored pcurve uses.
    #[must_use]
    pub fn num_pcurves(&self) -> usize {
        self.coedges
            .iter()
            .filter(|(_, coedge)| coedge.pcurve().is_some())
            .count()
    }

    /// The pcurve of one derived coedge use, resolved through its owning
    /// loop's face and its orientation.
    ///
    /// # Errors
    ///
    /// Returns a not-found error when the coedge or its loop is stale.
    pub fn coedge_pcurve(&self, coedge_id: CoedgeId) -> Result<Option<&PCurve>, TopologyError> {
        self.validate_coedge_authority(coedge_id)?;
        Ok(self.coedge(coedge_id)?.pcurve())
    }

    /// Replaces the pcurve stored by one authoritative coedge use.
    ///
    /// This is the identity-preserving API for seams and repeated uses. The
    /// `(edge, face, orientation)` methods remain compatibility adapters and
    /// may refuse when that tuple does not identify one use.
    ///
    /// # Errors
    ///
    /// Returns [`TopologyError::CoedgeNotFound`] for a stale handle.
    pub fn set_coedge_pcurve(
        &mut self,
        coedge_id: CoedgeId,
        pcurve: PCurve,
    ) -> Result<Option<PCurve>, TopologyError> {
        self.validate_coedge_authority(coedge_id)?;
        self.record_coedge_overwrite(coedge_id)?;
        self.mutation_ticks = self.mutation_ticks.saturating_add(1);
        self.bump_cache_generation();
        Ok(self
            .coedges
            .get_mut(coedge_id)
            .ok_or(TopologyError::CoedgeNotFound(coedge_id))?
            .replace_pcurve(Some(pcurve)))
    }

    /// Removes and returns the pcurve stored by one authoritative coedge.
    ///
    /// # Errors
    ///
    /// Returns [`TopologyError::CoedgeNotFound`] for a stale handle.
    pub fn remove_coedge_pcurve(
        &mut self,
        coedge_id: CoedgeId,
    ) -> Result<Option<PCurve>, TopologyError> {
        self.validate_coedge_authority(coedge_id)?;
        self.record_coedge_overwrite(coedge_id)?;
        self.mutation_ticks = self.mutation_ticks.saturating_add(1);
        self.bump_cache_generation();
        Ok(self
            .coedges
            .get_mut(coedge_id)
            .ok_or(TopologyError::CoedgeNotFound(coedge_id))?
            .replace_pcurve(None))
    }

    /// Replaces one authoritative coedge's periodic lift counts.
    ///
    /// # Errors
    ///
    /// Returns a typed topology error when the coedge or one of its owning
    /// references is stale.
    pub fn set_coedge_periodic_winding(
        &mut self,
        coedge_id: CoedgeId,
        winding: PeriodicWinding,
    ) -> Result<PeriodicWinding, TopologyError> {
        self.validate_coedge_authority(coedge_id)?;
        self.record_coedge_overwrite(coedge_id)?;
        self.mutation_ticks = self.mutation_ticks.saturating_add(1);
        self.bump_cache_generation();
        Ok(self
            .coedges
            .get_mut(coedge_id)
            .ok_or(TopologyError::CoedgeNotFound(coedge_id))?
            .replace_periodic_winding(winding))
    }

    fn validate_coedge_authority(&self, coedge_id: CoedgeId) -> Result<(), TopologyError> {
        let coedge = self.coedge(coedge_id)?;
        self.edge(coedge.edge())?;
        let parent = self.face_loop(coedge.parent_loop())?;
        self.face(parent.face())?;
        if !parent.coedges().contains(&coedge_id) {
            return Err(TopologyError::NonManifold {
                reason: format!(
                    "coedge {coedge_id:?} names loop {:?}, but that loop does not own it",
                    coedge.parent_loop()
                ),
            });
        }
        Ok(())
    }

    /// The orientations with which `face`'s authoritative loops use `edge`,
    /// in boundary order (outer loop first).
    fn face_edge_uses(&self, edge: EdgeId, face: FaceId) -> Result<Vec<bool>, TopologyError> {
        self.face(face)?;
        let mut uses = Vec::new();
        let Some(loop_ids) = self.loops_of_face(face) else {
            return Ok(uses);
        };
        for &loop_id in loop_ids {
            for &coedge_id in self.face_loop(loop_id)?.coedges() {
                let coedge = self.coedge(coedge_id)?;
                if coedge.edge() == edge {
                    uses.push(coedge.is_forward());
                }
            }
        }
        Ok(uses)
    }

    /// Builds an adjacency index for the given solid.
    ///
    /// # Errors
    ///
    /// Returns [`TopologyError`] if any referenced entity does not exist.
    pub fn build_adjacency(&self, solid: SolidId) -> Result<AdjacencyIndex, TopologyError> {
        AdjacencyIndex::build(self, solid)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use remus_math::curves2d::{Curve2D, Line2D};
    use remus_math::vec::{Point2, Point3, Vec2, Vec3};

    use crate::compound::Compound;
    use crate::compsolid::CompSolid;
    use crate::edge::{Edge, EdgeCurve};
    use crate::face::{Face, FaceSurface};
    use crate::pcurve::PCurve;
    use crate::shell::Shell;
    use crate::solid::Solid;
    use crate::validation::{BoundaryAuthorityError, validate_boundary_authority};
    use crate::wire::{OrientedEdge, Wire};

    use super::*;

    fn make_triangle_solid(topo: &mut Topology, x_offset: f64) -> (SolidId, FaceId, EdgeId) {
        let v0 = topo.add_vertex(Vertex::new(Point3::new(x_offset, 0.0, 0.0), 1e-7));
        let v1 = topo.add_vertex(Vertex::new(Point3::new(x_offset + 1.0, 0.0, 0.0), 1e-7));
        let v2 = topo.add_vertex(Vertex::new(Point3::new(x_offset, 1.0, 0.0), 1e-7));
        let e0 = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
        let e1 = topo.add_edge(Edge::new(v1, v2, EdgeCurve::Line));
        let e2 = topo.add_edge(Edge::new(v2, v0, EdgeCurve::Line));
        let wire = Wire::new(
            vec![
                OrientedEdge::new(e0, true),
                OrientedEdge::new(e1, true),
                OrientedEdge::new(e2, true),
            ],
            true,
        )
        .unwrap();
        let wire_id = topo.add_wire(wire);
        let face = topo.add_face(Face::new(
            wire_id,
            Vec::new(),
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
        (topo.add_solid(Solid::new(shell, Vec::new())), face, e0)
    }

    fn wire_signature(topo: &Topology, wire: WireId) -> Vec<(EdgeId, bool)> {
        topo.wire(wire)
            .unwrap()
            .edges()
            .iter()
            .map(|oriented| (oriented.edge(), oriented.is_forward()))
            .collect()
    }

    fn test_pcurve(offset: f64) -> PCurve {
        PCurve::new(
            Curve2D::Line(Line2D::new(Point2::new(offset, 0.0), Vec2::new(1.0, 0.0)).unwrap()),
            0.0,
            1.0,
        )
    }

    #[test]
    fn body_roots_report_default_and_explicit_classes() {
        let mut topo = Topology::new();
        let shell = topo.add_shell(Shell::empty());
        let start = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let end = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let edge = topo.add_edge(Edge::new(start, end, EdgeCurve::Line));
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], false).unwrap());

        assert_eq!(
            topo.body_class_of(BodyId::Shell(shell)).unwrap(),
            BodyClass::Solid
        );
        assert_eq!(
            topo.body_class_of(BodyId::Wire(wire)).unwrap(),
            BodyClass::Wire
        );

        topo.set_shell_body_class(shell, BodyClass::Sheet).unwrap();
        assert_eq!(
            topo.body_class_of(BodyId::Shell(shell)).unwrap(),
            BodyClass::Sheet
        );
    }

    #[test]
    fn incompatible_body_tags_fail_without_mutating_the_root() {
        let mut topo = Topology::new();
        let shell = topo.add_shell(Shell::empty());

        let error = topo
            .set_shell_body_class(shell, BodyClass::Wire)
            .unwrap_err();

        assert!(matches!(
            error,
            TopologyError::InvalidBodyClass {
                entity: "shell",
                body_class: "wire"
            }
        ));
        assert_eq!(topo.shell(shell).unwrap().body_class(), BodyClass::Solid);
    }

    #[test]
    fn whole_topology_boundary_gate_rejects_an_unowned_live_coedge() {
        use remus_math::diagnostic::ToDiagnostic;

        let mut topo = Topology::new();
        let (_, face, edge) = make_triangle_solid(&mut topo, 0.0);
        let parent = topo.loops_of_face(face).unwrap()[0];
        let orphan = topo.coedges.alloc(Coedge::new(edge, true, parent));

        let error = validate_boundary_authority(&topo).unwrap_err();
        assert!(matches!(
            error,
            BoundaryAuthorityError::CoedgeOwnershipInvalid {
                coedge,
                owners: 0,
            } if coedge == orphan
        ));
        assert_eq!(error.diagnostic().code(), "coedge_ownership_invalid");
    }

    #[test]
    fn whole_topology_boundary_gate_pins_loop_ownership_and_index_diagnostics() {
        use remus_math::diagnostic::ToDiagnostic;

        let mut topo = Topology::new();
        let (_, face, _) = make_triangle_solid(&mut topo, 0.0);
        let orphan = topo.loops.alloc(Loop::new(face, Vec::new(), true));
        let error = validate_boundary_authority(&topo).unwrap_err();
        assert!(matches!(
            error,
            BoundaryAuthorityError::LoopOwnershipInvalid {
                loop_id,
                owners: 0,
            } if loop_id == orphan
        ));
        assert_eq!(error.diagnostic().code(), "loop_ownership_invalid");

        let mut topo = Topology::new();
        let (_, face, edge) = make_triangle_solid(&mut topo, 0.0);
        let coedge = topo
            .face_loop(topo.loops_of_face(face).unwrap()[0])
            .unwrap()
            .coedges()[0];
        let orientation = if topo.coedge(coedge).unwrap().is_forward() {
            "forward"
        } else {
            "reverse"
        };
        let mut corrupted_index = crate::pcurve::PCurveRegistry::new();
        for (indexed_edge, forward, indexed_coedge) in topo.pcurves.uses_for_face(face) {
            if indexed_coedge != coedge {
                corrupted_index.index_use(indexed_edge, face, forward, indexed_coedge);
            }
        }
        topo.pcurves = corrupted_index;
        let error = validate_boundary_authority(&topo).unwrap_err();
        assert!(matches!(
            error,
            BoundaryAuthorityError::IndexMismatch {
                edge: found_edge,
                face: found_face,
                coedge: found_coedge,
                orientation: found_orientation,
            } if found_edge == edge
                && found_face == face
                && found_coedge == coedge
                && found_orientation == orientation
        ));
        assert_eq!(error.diagnostic().code(), "coedge_index_mismatch");
    }

    #[test]
    fn sanctioned_wire_replacement_rederives_loops_and_prunes_stale_pcurves() {
        let mut topo = Topology::new();
        let (_, face, edge) = make_triangle_solid(&mut topo, 0.0);
        let wire = topo.face(face).unwrap().outer_wire();
        topo.set_pcurve_oriented(edge, face, true, test_pcurve(0.0))
            .unwrap();
        assert!(
            topo.set_pcurve_oriented(edge, face, false, test_pcurve(10.0))
                .is_err()
        );
        let retired_loops = topo.build_face_loops(face).unwrap();
        let retired_coedges = topo.face_loop(retired_loops[0]).unwrap().coedges().to_vec();

        let reversed: Vec<_> = topo
            .wire(wire)
            .unwrap()
            .edges()
            .iter()
            .rev()
            .map(|oriented| OrientedEdge::new(oriented.edge(), !oriented.is_forward()))
            .collect();
        topo.replace_boundary_wire(wire, Wire::new(reversed, true).unwrap())
            .unwrap();

        assert!(topo.pcurve_oriented(edge, face, true).is_none());
        assert!(topo.pcurve_oriented(edge, face, false).is_none());
        for retired in retired_loops {
            assert!(topo.face_loop(retired).is_err());
        }
        for retired in retired_coedges {
            assert!(topo.coedge(retired).is_err());
        }
        crate::validation::validate_face_loops(&topo, face).unwrap();
        let loop_id = topo.loops_of_face(face).unwrap()[0];
        let loop_ = topo.face_loop(loop_id).unwrap();
        assert_eq!(loop_.coedges().len(), 3);
        assert_eq!(
            topo.coedge(loop_.coedges()[0]).unwrap().is_forward(),
            topo.wire(wire).unwrap().edges()[0].is_forward()
        );
    }

    #[test]
    fn sanctioned_wire_replacement_carries_coedge_winding_by_use_identity() {
        let mut topo = Topology::new();
        let (_, face, edge) = make_triangle_solid(&mut topo, 0.0);
        let wire = topo.face(face).unwrap().outer_wire();
        let old_coedge = topo
            .coedges_of_edge(edge)
            .into_iter()
            .find(|&coedge| topo.coedge(coedge).unwrap().is_forward())
            .unwrap();
        topo.set_coedge_periodic_winding(old_coedge, PeriodicWinding::new(2, -1))
            .unwrap();
        let replacement = topo.wire(wire).unwrap().clone();

        topo.replace_boundary_wire(wire, replacement).unwrap();

        assert!(topo.coedge(old_coedge).is_err());
        let new_coedge = topo
            .coedges_of_edge(edge)
            .into_iter()
            .find(|&coedge| topo.coedge(coedge).unwrap().is_forward())
            .unwrap();
        assert_eq!(
            topo.coedge(new_coedge).unwrap().periodic_winding(),
            PeriodicWinding::new(2, -1)
        );
    }

    #[test]
    fn sanctioned_face_boundary_replacement_is_preflight_atomic() {
        let mut topo = Topology::new();
        let (_, face, edge) = make_triangle_solid(&mut topo, 0.0);
        let original_wire = topo.face(face).unwrap().outer_wire();
        topo.set_pcurve_oriented(edge, face, true, test_pcurve(0.0))
            .unwrap();
        let original_loops = topo.build_face_loops(face).unwrap();
        let counts = (topo.num_wires(), topo.num_loops(), topo.num_coedges());

        let snapshot = topo.clone();
        let stale_wire =
            topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
        topo.restore_for_rollback(&snapshot);
        assert!(matches!(
            topo.set_face_boundary_wires(face, stale_wire, Vec::new()),
            Err(TopologyError::WireNotFound(id)) if id == stale_wire
        ));

        assert_eq!(topo.face(face).unwrap().outer_wire(), original_wire);
        assert_eq!(topo.loops_of_face(face).unwrap(), original_loops.as_slice());
        assert!(topo.pcurve_oriented(edge, face, true).is_some());
        assert_eq!(
            (topo.num_wires(), topo.num_loops(), topo.num_coedges()),
            counts
        );
        crate::validation::validate_face_loops(&topo, face).unwrap();
    }

    #[test]
    fn sanctioned_face_boundary_replacement_commits_one_coherent_loop_set() {
        let mut topo = Topology::new();
        let (_, face, _) = make_triangle_solid(&mut topo, 0.0);
        let original_wire = topo.face(face).unwrap().outer_wire();
        let old_loops = topo.build_face_loops(face).unwrap();
        let (_, replacement_face, _) = make_triangle_solid(&mut topo, 10.0);
        let replacement_wire = topo.face(replacement_face).unwrap().outer_wire();

        topo.set_face_boundary_wires(face, replacement_wire, vec![original_wire])
            .unwrap();

        let boundary = topo.face(face).unwrap();
        assert_eq!(boundary.outer_wire(), replacement_wire);
        assert_eq!(boundary.inner_wires(), &[original_wire]);
        for retired in old_loops {
            assert!(topo.face_loop(retired).is_err());
        }
        let loops = topo.loops_of_face(face).unwrap();
        assert_eq!(loops.len(), 2);
        assert_eq!(topo.face_loop(loops[0]).unwrap().coedges().len(), 3);
        assert_eq!(topo.face_loop(loops[1]).unwrap().coedges().len(), 3);
        crate::validation::validate_face_loops(&topo, face).unwrap();
    }

    #[test]
    fn enclosing_checkpoint_rolls_back_sanctioned_boundary_mutation_exactly() {
        let mut topo = Topology::new();
        let (_, face, edge) = make_triangle_solid(&mut topo, 0.0);
        let wire = topo.face(face).unwrap().outer_wire();
        topo.set_pcurve_oriented(edge, face, true, test_pcurve(0.0))
            .unwrap();
        let original_signature = wire_signature(&topo, wire);
        let original_loops = topo.build_face_loops(face).unwrap();
        let original_coedges = topo
            .face_loop(original_loops[0])
            .unwrap()
            .coedges()
            .to_vec();
        let counts = (topo.num_wires(), topo.num_loops(), topo.num_coedges());
        let mut rolled_back_loops = Vec::new();

        let error = crate::transaction::run_transacted(&mut topo, |topo| {
            let reversed: Vec<_> = topo
                .wire(wire)?
                .edges()
                .iter()
                .rev()
                .map(|oriented| OrientedEdge::new(oriented.edge(), !oriented.is_forward()))
                .collect();
            topo.replace_boundary_wire(wire, Wire::new(reversed, true)?)?;
            rolled_back_loops = topo.loops_of_face(face).unwrap().to_vec();
            Err::<(), _>(TopologyError::WireNotClosed)
        })
        .unwrap_err();
        assert!(matches!(error, TopologyError::WireNotClosed));

        assert_eq!(wire_signature(&topo, wire), original_signature);
        assert_eq!(topo.loops_of_face(face).unwrap(), original_loops.as_slice());
        for loop_id in &original_loops {
            assert!(topo.face_loop(*loop_id).is_ok());
        }
        for coedge_id in original_coedges {
            assert!(topo.coedge(coedge_id).is_ok());
        }
        for loop_id in rolled_back_loops {
            assert!(topo.face_loop(loop_id).is_err());
        }
        assert!(topo.pcurve_oriented(edge, face, true).is_some());
        assert_eq!(
            (topo.num_wires(), topo.num_loops(), topo.num_coedges()),
            counts
        );
        crate::validation::validate_face_loops(&topo, face).unwrap();
    }

    #[test]
    fn allocate_and_lookup_vertex() {
        let mut topo = Topology::new();
        let vid = topo.add_vertex(Vertex::new(Point3::new(1.0, 2.0, 3.0), 1e-7));

        let v = topo.vertex(vid).unwrap();
        assert!((v.point().x() - 1.0).abs() < f64::EPSILON);
    }

    #[test]
    fn clone_preserves_entities() {
        let mut topo = Topology::new();
        let vid = topo.add_vertex(Vertex::new(Point3::new(1.0, 2.0, 3.0), 1e-7));

        let snapshot = topo.clone();

        topo.add_vertex(Vertex::new(Point3::new(4.0, 5.0, 6.0), 1e-7));
        assert_eq!(topo.num_vertices(), 2);

        assert_eq!(snapshot.num_vertices(), 1);
        let v = snapshot.vertex(vid).unwrap();
        assert!((v.point().x() - 1.0).abs() < f64::EPSILON);
    }

    #[test]
    fn restore_from_clone() {
        let mut topo = Topology::new();
        let vid = topo.add_vertex(Vertex::new(Point3::new(1.0, 2.0, 3.0), 1e-7));

        let snapshot = topo.clone();

        topo.add_vertex(Vertex::new(Point3::new(9.0, 9.0, 9.0), 1e-7));

        topo = snapshot;
        assert_eq!(topo.num_vertices(), 1);
        let v = topo.vertex(vid).unwrap();
        assert!((v.point().x() - 1.0).abs() < f64::EPSILON);
    }

    #[test]
    fn restore_preserving_handle_slots_does_not_alias_retired_ids() {
        let mut topo = Topology::new();
        let original = topo.add_vertex(Vertex::new(Point3::new(1.0, 2.0, 3.0), 1e-7));
        let snapshot = topo.clone();
        let stale = topo.add_vertex(Vertex::new(Point3::new(4.0, 5.0, 6.0), 1e-7));

        topo.restore_preserving_handle_slots(&snapshot);
        assert!(topo.vertex(stale).is_err());
        assert_eq!(topo.num_vertices(), 1);

        let fresh = topo.add_vertex(Vertex::new(Point3::new(7.0, 8.0, 9.0), 1e-7));
        assert!(fresh.index() > stale.index());
        assert!(topo.vertex(stale).is_err());
        assert!(topo.vertex(original).is_ok());
        assert_eq!(topo.num_vertices(), 2);
    }

    #[test]
    fn invalid_id_returns_error() {
        use crate::arena::Id;
        let topo = Topology::new();
        let mut dummy_arena: Arena<Vertex> = Arena::new();
        let vid = dummy_arena.alloc(Vertex::new(Point3::new(0.0, 0.0, 0.0), 0.0));
        let _ = Id::<Vertex>::index(vid);
        assert!(topo.vertex(vid).is_err());
    }

    #[test]
    fn arena_accessors_and_counts() {
        let mut topo = Topology::new();
        assert_eq!(topo.num_vertices(), 0);
        assert!(topo.vertices().is_empty());

        let vid = topo.add_vertex(Vertex::new(Point3::new(1.0, 2.0, 3.0), 1e-7));
        assert_eq!(topo.num_vertices(), 1);
        assert!(topo.vertices().get(vid).is_some());
    }

    #[test]
    fn id_from_index_roundtrip() {
        let mut topo = Topology::new();
        let vid = topo.add_vertex(Vertex::new(Point3::new(1.0, 2.0, 3.0), 1e-7));

        let reconstructed = topo.vertex_id_from_index(vid.index()).unwrap();
        assert_eq!(reconstructed, vid);
        assert!(topo.vertex_id_from_index(999).is_none());
    }

    #[test]
    fn reserve_preserves_existing_entities() {
        let mut topo = Topology::new();
        let vid = topo.add_vertex(Vertex::new(Point3::new(1.0, 2.0, 3.0), 1e-7));
        assert_eq!(topo.num_vertices(), 1);

        topo.reserve(100, 50, 25, 25, 2, 2);
        assert_eq!(topo.num_vertices(), 1);

        let v = topo.vertex(vid).unwrap();
        assert!((v.point().x() - 1.0).abs() < f64::EPSILON);

        let vid2 = topo.add_vertex(Vertex::new(Point3::new(4.0, 5.0, 6.0), 1e-7));
        assert_eq!(topo.num_vertices(), 2);
        let v2 = topo.vertex(vid2).unwrap();
        assert!((v2.point().x() - 4.0).abs() < f64::EPSILON);
    }

    #[test]
    fn delete_solid_retires_only_its_unshared_subtree_and_pcurves() {
        let mut topo = Topology::new();
        let (deleted, deleted_face, deleted_edge) = make_triangle_solid(&mut topo, 0.0);
        let (kept, kept_face, kept_edge) = make_triangle_solid(&mut topo, 10.0);
        let line = || {
            PCurve::new(
                Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap()),
                0.0,
                1.0,
            )
        };
        topo.set_pcurve(deleted_edge, deleted_face, line()).unwrap();
        topo.set_pcurve(kept_edge, kept_face, line()).unwrap();
        let deleted_entities = topo.collect_solid_entities(deleted).unwrap();

        topo.delete_solid(deleted).unwrap();

        assert!(topo.solid(deleted).is_err());
        assert!(topo.solid(kept).is_ok());
        assert_eq!(topo.num_solids(), 1);
        assert_eq!(topo.num_shells(), 1);
        assert_eq!(topo.num_faces(), 1);
        assert_eq!(topo.num_wires(), 1);
        assert_eq!(topo.num_edges(), 3);
        assert_eq!(topo.num_vertices(), 3);
        assert_eq!(topo.num_pcurves(), 1);
        assert!(!topo.has_pcurve(deleted_edge, deleted_face).unwrap());
        assert!(topo.has_pcurve(kept_edge, kept_face).unwrap());
        assert!(
            deleted_entities
                .shells
                .iter()
                .all(|&id| topo.shell(id).is_err())
        );
        assert!(
            deleted_entities
                .faces
                .iter()
                .all(|&id| topo.face(id).is_err())
        );
        assert!(
            deleted_entities
                .wires
                .iter()
                .all(|&id| topo.wire(id).is_err())
        );
        assert!(
            deleted_entities
                .edges
                .iter()
                .all(|&id| topo.edge(id).is_err())
        );
        assert!(
            deleted_entities
                .vertices
                .iter()
                .all(|&id| topo.vertex(id).is_err())
        );
    }

    #[test]
    fn delete_solid_preserves_sheet_authority_and_attributes() {
        use crate::attributes::{ColorRgb, EntityAttributes};

        let mut topo = Topology::new();
        let (solid, face, edge) = make_triangle_solid(&mut topo, 0.0);
        let solid_shell = topo.solid(solid).unwrap().outer_shell();
        let sheet = topo.add_shell(Shell::new(vec![face]).unwrap());
        topo.set_shell_body_class(sheet, BodyClass::Sheet).unwrap();
        let second_sheet = topo.add_shell(Shell::new(vec![face]).unwrap());
        topo.set_shell_body_class(second_sheet, BodyClass::Sheet)
            .unwrap();
        let loops = topo.loops_of_face(face).unwrap().to_vec();
        let coedges = topo.face_loop(loops[0]).unwrap().coedges().to_vec();
        let pcurve = test_pcurve(0.0);
        topo.set_pcurve(edge, face, pcurve.clone()).unwrap();
        let attributes = EntityAttributes {
            name: Some("shared face".into()),
            color: Some(ColorRgb::new(0.2, 0.4, 0.6).unwrap()),
        };
        topo.set_face_attributes(face, attributes.clone()).unwrap();
        topo.set_solid_attributes(
            solid,
            EntityAttributes {
                name: Some("source solid".into()),
                color: None,
            },
        )
        .unwrap();

        topo.delete_solid(solid).unwrap();

        assert!(topo.solid(solid).is_err());
        assert!(topo.shell(solid_shell).is_err());
        for retained_sheet in [sheet, second_sheet] {
            assert_eq!(topo.shell(retained_sheet).unwrap().faces(), &[face]);
            assert_eq!(
                topo.body_class_of(BodyId::Shell(retained_sheet)).unwrap(),
                BodyClass::Sheet
            );
        }
        assert_eq!(topo.loops_of_face(face).unwrap(), loops);
        assert_eq!(topo.face_loop(loops[0]).unwrap().coedges(), coedges);
        let retained_pcurve = topo.pcurve(edge, face).unwrap().unwrap();
        assert_eq!(
            retained_pcurve.t_start().to_bits(),
            pcurve.t_start().to_bits()
        );
        assert_eq!(retained_pcurve.t_end().to_bits(), pcurve.t_end().to_bits());
        assert_eq!(retained_pcurve.evaluate(0.5), pcurve.evaluate(0.5));
        assert_eq!(topo.attributes().face(face), Some(&attributes));
        assert!(topo.attributes().solid(solid).is_none());
        validate_boundary_authority(&topo).unwrap();
        assert_eq!(topo.num_faces(), 1);
        assert_eq!(topo.num_wires(), 1);
        assert_eq!(topo.num_edges(), 3);
        assert_eq!(topo.num_vertices(), 3);
    }

    #[test]
    fn delete_solid_preserves_standalone_wire_shared_edge_only() {
        let mut topo = Topology::new();
        let (solid, face, shared_edge) = make_triangle_solid(&mut topo, 0.0);
        let boundary_wire = topo.face(face).unwrap().outer_wire();
        let boundary = topo.wire(boundary_wire).unwrap().clone();
        let edge = topo.edge(shared_edge).unwrap().clone();
        let wire_body =
            topo.add_wire(Wire::new(vec![OrientedEdge::new(shared_edge, true)], false).unwrap());

        topo.delete_solid(solid).unwrap();

        assert_eq!(
            topo.body_class_of(BodyId::Wire(wire_body)).unwrap(),
            BodyClass::Wire
        );
        assert!(topo.wire(boundary_wire).is_err());
        assert!(topo.face(face).is_err());
        assert!(topo.edge(shared_edge).is_ok());
        assert!(topo.vertex(edge.start()).is_ok());
        assert!(topo.vertex(edge.end()).is_ok());
        assert!(
            boundary
                .edges()
                .iter()
                .map(OrientedEdge::edge)
                .filter(|&edge| edge != shared_edge)
                .all(|edge| topo.edge(edge).is_err())
        );
        assert_eq!(topo.num_wires(), 1);
        assert_eq!(topo.num_edges(), 1);
        assert_eq!(topo.num_vertices(), 2);
        assert_eq!(topo.num_loops(), 0);
        assert_eq!(topo.num_coedges(), 0);
    }

    #[test]
    fn delete_solid_retains_sheet_after_last_shared_solid_is_deleted() {
        let mut topo = Topology::new();
        let (first, face, _) = make_triangle_solid(&mut topo, 0.0);
        let shell = topo.solid(first).unwrap().outer_shell();
        let second = topo.add_solid(Solid::new(shell, Vec::new()));
        let sheet = topo.add_shell(Shell::new(vec![face]).unwrap());
        topo.set_shell_body_class(sheet, BodyClass::Sheet).unwrap();

        topo.delete_solid(first).unwrap();
        assert!(topo.shell(shell).is_ok());
        topo.delete_solid(second).unwrap();

        assert!(topo.shell(shell).is_err());
        assert_eq!(topo.shell(sheet).unwrap().faces(), &[face]);
        assert!(topo.face(face).is_ok());
        validate_boundary_authority(&topo).unwrap();
    }

    #[test]
    fn delete_solid_refuses_invalid_sheet_before_retiring_source_entities() {
        let mut topo = Topology::new();
        let (solid, face, edge) = make_triangle_solid(&mut topo, 0.0);
        let (temporary, stale_face, _) = make_triangle_solid(&mut topo, 10.0);
        topo.delete_solid(temporary).unwrap();
        let invalid_sheet = topo.add_shell(Shell::new(vec![stale_face]).unwrap());
        topo.set_shell_body_class(invalid_sheet, BodyClass::Sheet)
            .unwrap();
        let counts = (
            topo.num_solids(),
            topo.num_shells(),
            topo.num_faces(),
            topo.num_edges(),
            topo.num_vertices(),
        );
        let loops = topo.loops_of_face(face).unwrap().to_vec();

        assert!(topo.delete_solid(solid).is_err());

        assert!(topo.solid(solid).is_ok());
        assert!(topo.face(face).is_ok());
        assert!(topo.edge(edge).is_ok());
        assert_eq!(topo.loops_of_face(face).unwrap(), loops);
        assert_eq!(
            counts,
            (
                topo.num_solids(),
                topo.num_shells(),
                topo.num_faces(),
                topo.num_edges(),
                topo.num_vertices()
            )
        );
    }

    #[test]
    fn delete_solid_with_retained_sheet_rolls_back_exclusive_retirements() {
        let mut topo = Topology::new();
        let (shared, face, _) = make_triangle_solid(&mut topo, 0.0);
        let sheet = topo.add_shell(Shell::new(vec![face]).unwrap());
        topo.set_shell_body_class(sheet, BodyClass::Sheet).unwrap();
        let (exclusive, exclusive_face, exclusive_edge) = make_triangle_solid(&mut topo, 10.0);
        topo.set_pcurve(exclusive_edge, exclusive_face, test_pcurve(2.0))
            .unwrap();
        let before = format!("{topo:?}");

        let result =
            crate::transaction::run_transacted(&mut topo, |topo| -> Result<(), TopologyError> {
                topo.delete_solid(shared).unwrap();
                topo.delete_solid(exclusive).unwrap();
                Err(TopologyError::WireNotClosed)
            });

        assert!(result.is_err());
        assert_eq!(format!("{topo:?}"), before);
        assert!(topo.solid(shared).is_ok());
        assert!(topo.solid(exclusive).is_ok());
        assert!(
            topo.pcurve(exclusive_edge, exclusive_face)
                .unwrap()
                .is_some()
        );
        validate_boundary_authority(&topo).unwrap();
    }

    #[test]
    fn delete_solid_preserves_entities_referenced_by_another_live_solid() {
        let mut topo = Topology::new();
        let (first, face, edge) = make_triangle_solid(&mut topo, 0.0);
        let shell = topo.solid(first).unwrap().outer_shell();
        let second = topo.add_solid(Solid::new(shell, Vec::new()));

        topo.delete_solid(first).unwrap();

        assert!(topo.solid(first).is_err());
        assert!(topo.solid(second).is_ok());
        assert!(topo.shell(shell).is_ok());
        assert!(topo.face(face).is_ok());
        assert!(topo.edge(edge).is_ok());
        assert_eq!(topo.num_solids(), 1);
        assert_eq!(topo.num_shells(), 1);
        assert_eq!(topo.num_faces(), 1);
        assert_eq!(topo.num_wires(), 1);
        assert_eq!(topo.num_edges(), 3);
        assert_eq!(topo.num_vertices(), 3);

        topo.delete_solid(second).unwrap();
        assert_eq!(topo.num_solids(), 0);
        assert_eq!(topo.num_shells(), 0);
        assert_eq!(topo.num_faces(), 0);
        assert_eq!(topo.num_wires(), 0);
        assert_eq!(topo.num_edges(), 0);
        assert_eq!(topo.num_vertices(), 0);
    }

    #[test]
    fn delete_solid_walks_outer_and_inner_shells() {
        let mut topo = Topology::new();
        let (outer_owner, _, _) = make_triangle_solid(&mut topo, 0.0);
        let (inner_owner, _, _) = make_triangle_solid(&mut topo, 10.0);
        let outer_shell = topo.solid(outer_owner).unwrap().outer_shell();
        let inner_shell = topo.solid(inner_owner).unwrap().outer_shell();
        let hollow = topo.add_solid(Solid::new(outer_shell, vec![inner_shell]));

        topo.delete_solid(outer_owner).unwrap();
        topo.delete_solid(inner_owner).unwrap();
        assert_eq!(topo.num_solids(), 1);
        assert_eq!(topo.num_shells(), 2);
        assert_eq!(topo.num_faces(), 2);
        assert_eq!(topo.num_wires(), 2);
        assert_eq!(topo.num_edges(), 6);
        assert_eq!(topo.num_vertices(), 6);

        topo.delete_solid(hollow).unwrap();
        assert_eq!(topo.num_solids(), 0);
        assert_eq!(topo.num_shells(), 0);
        assert_eq!(topo.num_faces(), 0);
        assert_eq!(topo.num_wires(), 0);
        assert_eq!(topo.num_edges(), 0);
        assert_eq!(topo.num_vertices(), 0);
    }

    #[test]
    fn delete_solid_deduplicates_shared_and_repeated_shell_roots() {
        let mut topo = Topology::new();
        let (owner, face, edge) = make_triangle_solid(&mut topo, 0.0);
        let shell = topo.solid(owner).unwrap().outer_shell();
        let repeated = topo.add_solid(Solid::new(shell, vec![shell; 1_000]));
        let shared = topo.add_solid(Solid::new(shell, Vec::new()));

        topo.delete_solid(owner).unwrap();
        topo.delete_solid(repeated).unwrap();

        assert!(topo.solid(shared).is_ok());
        assert!(topo.shell(shell).is_ok());
        assert!(topo.face(face).is_ok());
        assert!(topo.edge(edge).is_ok());

        topo.delete_solid(shared).unwrap();
        assert_eq!(topo.num_solids(), 0);
        assert_eq!(topo.num_shells(), 0);
        assert_eq!(topo.num_faces(), 0);
        assert_eq!(topo.num_wires(), 0);
        assert_eq!(topo.num_edges(), 0);
        assert_eq!(topo.num_vertices(), 0);
    }

    #[test]
    fn delete_solid_never_reuses_retired_slots() {
        let mut topo = Topology::new();
        let (stale, _, _) = make_triangle_solid(&mut topo, 0.0);

        topo.delete_solid(stale).unwrap();
        let (fresh, _, _) = make_triangle_solid(&mut topo, 10.0);

        assert!(fresh.index() > stale.index());
        assert!(topo.solid(stale).is_err());
        assert!(topo.solid(fresh).is_ok());
    }

    #[test]
    fn delete_solid_rejects_live_compound_and_compsolid_roots() {
        let mut compound_topo = Topology::new();
        let (compound_solid, _, _) = make_triangle_solid(&mut compound_topo, 0.0);
        let compound = compound_topo.add_compound(Compound::new(vec![compound_solid]));

        assert!(matches!(
            compound_topo.delete_solid(compound_solid),
            Err(DeleteSolidError::Referenced {
                dependent: "compound",
                ..
            })
        ));
        assert_eq!(
            compound_topo.compound(compound).unwrap().solids(),
            &[compound_solid]
        );
        assert!(compound_topo.solid(compound_solid).is_ok());

        let mut compsolid_topo = Topology::new();
        let (compsolid_solid, _, _) = make_triangle_solid(&mut compsolid_topo, 0.0);
        let compsolid = compsolid_topo.add_compsolid(CompSolid::new(vec![compsolid_solid], vec![]));

        assert!(matches!(
            compsolid_topo.delete_solid(compsolid_solid),
            Err(DeleteSolidError::Referenced {
                dependent: "comp-solid",
                ..
            })
        ));
        assert_eq!(
            compsolid_topo.compsolid(compsolid).unwrap().solids(),
            &[compsolid_solid]
        );
        assert!(compsolid_topo.solid(compsolid_solid).is_ok());
    }

    /// TOPO-6: a refused `delete_solid` changes nothing, so it must not
    /// count as a mutation — otherwise the next journaled operation opens
    /// behind a spurious global barrier that severs every reference.
    #[test]
    fn refused_delete_solid_leaves_no_journal_gap() {
        let mut topo = Topology::new();
        let (solid, face, _) = make_triangle_solid(&mut topo, 0.0);
        topo.add_compound(Compound::new(vec![solid]));
        let (stale, _, _) = make_triangle_solid(&mut topo, 10.0);
        topo.delete_solid(stale).unwrap();
        let pending = topo.journal_begin("seed");
        topo.journal_record_barrier(pending, Vec::new());
        assert_eq!(topo.journal().len(), 1);
        let ticks = topo.mutation_ticks();

        assert!(matches!(
            topo.delete_solid(solid),
            Err(DeleteSolidError::Referenced { .. })
        ));
        assert!(topo.delete_solid(stale).is_err());
        assert_eq!(topo.mutation_ticks(), ticks, "refusals mutate nothing");

        let pending = topo.journal_begin("next");
        let mut draft = EvolutionDraft::construction();
        draft.push(
            EntityKey::face(face.index()),
            crate::journal::EventDraft::Generated {
                sources: Vec::new(),
            },
        );
        topo.journal_record_evolution(pending, draft).unwrap();
        assert_eq!(
            topo.journal().len(),
            2,
            "no unjournaled-mutations barrier precedes the next entry"
        );
        assert!(
            topo.journal()
                .entries()
                .iter()
                .all(|entry| entry.kind() != crate::journal::UNJOURNALED_MUTATIONS)
        );
    }

    /// A loose profile face (in no shell) and a solid built over it, as an
    /// extrusion builds its bottom cap: the cap reuses the profile's three
    /// edges reversed, and a second face of the solid has its own edges and
    /// two own vertices, meeting the profile only at one vertex.
    struct LooseProfile {
        solid: SolidId,
        profile: FaceId,
        cap: FaceId,
        side: FaceId,
        shared_edges: [EdgeId; 3],
        shared_vertices: [VertexId; 3],
        own_edges: [EdgeId; 3],
        own_vertices: [VertexId; 2],
    }

    fn make_loose_profile(topo: &mut Topology) -> LooseProfile {
        let point = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
        let plane = || FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };
        let shared_vertices = [
            topo.add_vertex(Vertex::new(point(0.0, 0.0, 0.0), 1e-7)),
            topo.add_vertex(Vertex::new(point(1.0, 0.0, 0.0), 1e-7)),
            topo.add_vertex(Vertex::new(point(0.0, 1.0, 0.0), 1e-7)),
        ];
        let [v0, v1, v2] = shared_vertices;
        let shared_edges = [
            topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line)),
            topo.add_edge(Edge::new(v1, v2, EdgeCurve::Line)),
            topo.add_edge(Edge::new(v2, v0, EdgeCurve::Line)),
        ];
        let forward = shared_edges
            .iter()
            .map(|&edge| OrientedEdge::new(edge, true))
            .collect();
        let profile_wire = topo.add_wire(Wire::new(forward, true).unwrap());
        let profile = topo.add_face(Face::new(profile_wire, Vec::new(), plane()));
        let reversed = shared_edges
            .iter()
            .rev()
            .map(|&edge| OrientedEdge::new(edge, false))
            .collect();
        let cap_wire = topo.add_wire(Wire::new(reversed, true).unwrap());
        let mut cap_face = Face::new(cap_wire, Vec::new(), plane());
        cap_face.set_reversed(true);
        let cap = topo.add_face(cap_face);

        let own_vertices = [
            topo.add_vertex(Vertex::new(point(0.0, 0.0, 1.0), 1e-7)),
            topo.add_vertex(Vertex::new(point(1.0, 0.0, 1.0), 1e-7)),
        ];
        let [v3, v4] = own_vertices;
        let own_edges = [
            topo.add_edge(Edge::new(v0, v3, EdgeCurve::Line)),
            topo.add_edge(Edge::new(v3, v4, EdgeCurve::Line)),
            topo.add_edge(Edge::new(v4, v0, EdgeCurve::Line)),
        ];
        let side_uses = own_edges
            .iter()
            .map(|&edge| OrientedEdge::new(edge, true))
            .collect();
        let side_wire = topo.add_wire(Wire::new(side_uses, true).unwrap());
        let side = topo.add_face(Face::new(
            side_wire,
            Vec::new(),
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 1.0, 0.0),
                d: 0.0,
            },
        ));
        let shell = topo.add_shell(Shell::new(vec![cap, side]).unwrap());
        let solid = topo.add_solid(Solid::new(shell, Vec::new()));
        for (offset, &edge) in shared_edges.iter().enumerate() {
            let offset = f64::from(u32::try_from(offset).unwrap());
            topo.set_pcurve(edge, profile, test_pcurve(offset)).unwrap();
            topo.set_pcurve(edge, cap, test_pcurve(10.0 + offset))
                .unwrap();
        }
        topo.set_pcurve(own_edges[0], side, test_pcurve(20.0))
            .unwrap();
        LooseProfile {
            solid,
            profile,
            cap,
            side,
            shared_edges,
            shared_vertices,
            own_edges,
            own_vertices,
        }
    }

    /// The loose profile is intact: its edges, vertices, loops, coedges and
    /// pcurves are live, the index is consistent, and its loops re-derive.
    fn assert_profile_intact(topo: &Topology, fixture: &LooseProfile, loops: &[LoopId]) {
        assert!(topo.face(fixture.profile).is_ok());
        assert!(
            topo.wire(topo.face(fixture.profile).unwrap().outer_wire())
                .is_ok()
        );
        for &edge in &fixture.shared_edges {
            assert!(topo.edge(edge).is_ok());
        }
        for &vertex in &fixture.shared_vertices {
            assert!(topo.vertex(vertex).is_ok());
        }
        assert_eq!(topo.loops_of_face(fixture.profile).unwrap(), loops);
        for (offset, &edge) in fixture.shared_edges.iter().enumerate() {
            let pcurve = topo.pcurve(edge, fixture.profile).unwrap().unwrap();
            let offset = f64::from(u32::try_from(offset).unwrap());
            assert_eq!(pcurve.evaluate(0.0), Point2::new(offset, 0.0));
        }
        validate_boundary_authority(topo).unwrap();
        crate::validation::validate_face_loops(topo, fixture.profile).unwrap();
        assert!(topo.is_restore_fixed_point());
        let wire = topo.face(fixture.profile).unwrap().outer_wire();
        assert!(
            topo.boundary_loop_specs(&[wire], None).is_ok(),
            "the profile's boundary re-derives"
        );
    }

    #[test]
    fn deleting_a_new_face_on_old_edges_keeps_the_pcurve_append_guard() {
        use crate::transaction::{AppendPath, run_append_only};

        let mut topo = Topology::new();
        let (kept, source, edge) = make_triangle_solid(&mut topo, 0.0);
        let wire = topo.face(source).unwrap().outer_wire();
        topo.set_pcurve(edge, source, test_pcurve(2.0)).unwrap();
        let loops = topo.loops_of_face(source).unwrap().to_vec();
        let mut attempts = 0;
        let ((), path) = run_append_only(&mut topo, |t| {
            attempts += 1;
            let surface = t.face(source).unwrap().surface().clone();
            let face = t.add_face(Face::new(wire, vec![], surface));
            let shell = t.add_shell(Shell::new(vec![face]).unwrap());
            let solid = t.add_solid(Solid::new(shell, vec![]));
            let result = t.delete_solid(solid);
            if attempts == 1 {
                assert!(matches!(
                    result,
                    Err(DeleteSolidError::Topology(
                        TopologyError::AppendOnlyGuardTrip { entity: "pcurve" }
                    ))
                ));
            }
            result
        })
        .unwrap();

        assert_eq!(path, AppendPath::FullFallback);
        assert_eq!(attempts, 2);
        assert_eq!(topo.num_solids(), 1);
        assert!(topo.solid(kept).is_ok());
        assert_eq!(topo.loops_of_face(source).unwrap(), loops);
        assert_eq!(
            topo.pcurve(edge, source).unwrap().unwrap().evaluate(0.0),
            Point2::new(2.0, 0.0)
        );
        validate_boundary_authority(&topo).unwrap();
    }

    #[test]
    fn delete_solid_retains_the_boundary_of_a_loose_face_it_shares() {
        let mut topo = Topology::new();
        let fixture = make_loose_profile(&mut topo);
        let loops = topo.loops_of_face(fixture.profile).unwrap().to_vec();
        let coedges = topo.face_loop(loops[0]).unwrap().coedges().to_vec();
        assert!(topo.is_restore_fixed_point());

        topo.delete_solid(fixture.solid).unwrap();

        assert!(topo.solid(fixture.solid).is_err());
        assert!(topo.face(fixture.cap).is_err());
        assert!(topo.face(fixture.side).is_err());
        for &edge in &fixture.own_edges {
            assert!(topo.edge(edge).is_err());
        }
        for &vertex in &fixture.own_vertices {
            assert!(topo.vertex(vertex).is_err());
        }
        for &edge in &fixture.shared_edges {
            assert!(!topo.has_pcurve(edge, fixture.cap).unwrap());
        }
        assert!(!topo.has_pcurve(fixture.own_edges[0], fixture.side).unwrap());
        assert_eq!(topo.face_loop(loops[0]).unwrap().coedges(), coedges);
        assert_profile_intact(&topo, &fixture, &loops);
        assert_eq!(topo.num_solids(), 0);
        assert_eq!(topo.num_shells(), 0);
        assert_eq!(topo.num_faces(), 1);
        assert_eq!(topo.num_wires(), 1);
        assert_eq!(topo.num_edges(), 3);
        assert_eq!(topo.num_vertices(), 3);
        assert_eq!(topo.num_loops(), 1);
        assert_eq!(topo.num_coedges(), 3);
        assert_eq!(topo.num_pcurves(), 3);
    }

    #[test]
    fn delete_solid_retaining_a_loose_face_rolls_back_exactly() {
        let mut topo = Topology::new();
        let fixture = make_loose_profile(&mut topo);
        let before = format!("{topo:?}");

        let result =
            crate::transaction::run_transacted(&mut topo, |topo| -> Result<(), TopologyError> {
                topo.delete_solid(fixture.solid).unwrap();
                Err(TopologyError::WireNotClosed)
            });

        assert!(result.is_err());
        assert_eq!(format!("{topo:?}"), before);
        assert!(topo.solid(fixture.solid).is_ok());
        assert!(
            topo.has_pcurve(fixture.shared_edges[0], fixture.cap)
                .unwrap()
        );
        validate_boundary_authority(&topo).unwrap();
    }

    #[test]
    fn checkpoint_restores_around_the_delete_keep_the_loose_face() {
        let mut topo = Topology::new();
        let fixture = make_loose_profile(&mut topo);
        let loops = topo.loops_of_face(fixture.profile).unwrap().to_vec();
        let before_delete = topo.clone();

        topo.delete_solid(fixture.solid).unwrap();
        let after_delete = topo.clone();
        let (later, _, _) = make_triangle_solid(&mut topo, 10.0);
        topo.restore_preserving_handle_slots(&after_delete);
        assert!(topo.solid(later).is_err());
        assert_profile_intact(&topo, &fixture, &loops);

        // A checkpoint taken before the delete keeps the retirement and
        // still finds the profile's authority live: nothing is re-derived.
        topo.restore_preserving_handle_slots(&before_delete);
        assert!(topo.solid(fixture.solid).is_err());
        assert!(topo.face(fixture.cap).is_err());
        assert_profile_intact(&topo, &fixture, &loops);
    }

    #[test]
    fn delete_solid_skips_a_loose_face_that_already_dangles() {
        // A loose face whose edge an older delete retired (the state this
        // fix stops producing) must not block deleting an unrelated solid.
        let mut topo = Topology::new();
        let fixture = make_loose_profile(&mut topo);
        topo.delete_solid(fixture.solid).unwrap();
        assert!(topo.edges.retire(fixture.shared_edges[1]));
        let (unrelated, _, _) = make_triangle_solid(&mut topo, 20.0);

        topo.delete_solid(unrelated).unwrap();

        assert!(topo.solid(unrelated).is_err());
        assert!(topo.face(fixture.profile).is_ok());
        assert!(topo.edge(fixture.shared_edges[0]).is_ok());
    }

    #[test]
    fn restore_preserves_deleted_solid_and_pcurve_retirement() {
        let mut topo = Topology::new();
        let (retired, face, edge) = make_triangle_solid(&mut topo, 0.0);
        topo.set_pcurve(
            edge,
            face,
            PCurve::new(
                Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap()),
                0.0,
                1.0,
            ),
        )
        .unwrap();
        let snapshot = topo.clone();

        topo.delete_solid(retired).unwrap();
        topo.restore_preserving_handle_slots(&snapshot);

        assert!(topo.solid(retired).is_err());
        assert!(topo.face(face).is_err());
        assert!(topo.edge(edge).is_err());
        assert!(!topo.has_pcurve(edge, face).unwrap());
        let (fresh, _, _) = make_triangle_solid(&mut topo, 10.0);
        assert!(fresh.index() > retired.index());
    }

    #[test]
    fn wire_body_class_accepts_only_the_wire_tag() {
        let mut topo = Topology::new();
        let start = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let end = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let edge = topo.add_edge(Edge::new(start, end, EdgeCurve::Line));
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], false).unwrap());

        topo.set_wire_body_class(wire, BodyClass::Wire).unwrap();
        assert_eq!(topo.wire(wire).unwrap().body_class(), BodyClass::Wire);

        for rejected in [BodyClass::Solid, BodyClass::Sheet, BodyClass::General] {
            let error = topo.set_wire_body_class(wire, rejected).unwrap_err();
            assert!(
                matches!(
                    error,
                    TopologyError::InvalidBodyClass {
                        entity: "wire",
                        body_class,
                    } if body_class == rejected.as_str()
                ),
                "expected InvalidBodyClass for {rejected:?}, got {error:?}"
            );
            assert_eq!(topo.wire(wire).unwrap().body_class(), BodyClass::Wire);
        }

        let mut elsewhere = Topology::new();
        assert!(matches!(
            elsewhere.set_wire_body_class(wire, BodyClass::Wire),
            Err(TopologyError::WireNotFound(id)) if id == wire
        ));
    }

    #[test]
    fn allocated_slot_count_is_a_lifetime_high_water_mark() {
        let mut topo = Topology::new();
        assert_eq!(topo.allocated_slot_count(), 0);

        let a = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let b = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        assert_eq!(topo.allocated_slot_count(), 2);
        topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
        assert_eq!(topo.allocated_slot_count(), 3);

        // Restoring a snapshot never lowers it: slots are reserved for life.
        let snapshot = topo.clone();
        topo.add_vertex(Vertex::new(Point3::new(2.0, 0.0, 0.0), 1e-7));
        assert_eq!(topo.allocated_slot_count(), 4);
        topo.restore_preserving_handle_slots(&snapshot);
        assert_eq!(topo.allocated_slot_count(), 4);
        assert_eq!(topo.num_vertices(), 2);
    }

    #[test]
    fn restore_preserving_handle_slots_keeps_live_face_authority_handles() {
        let mut topo = Topology::new();
        let (_, face, edge) = make_triangle_solid(&mut topo, 0.0);
        topo.set_pcurve_oriented(edge, face, true, test_pcurve(0.0))
            .unwrap();
        let loops = topo.loops_of_face(face).unwrap().to_vec();
        let coedges = topo.face_loop(loops[0]).unwrap().coedges().to_vec();
        let counts = (topo.num_loops(), topo.num_coedges());

        let snapshot = topo.clone();
        topo.add_vertex(Vertex::new(Point3::new(9.0, 9.0, 9.0), 1e-7));
        topo.restore_preserving_handle_slots(&snapshot);

        // The face's authority survived the restore intact, so it keeps its
        // Loop/Coedge identities instead of being re-promoted onto fresh ones.
        assert_eq!(topo.loops_of_face(face).unwrap(), loops.as_slice());
        assert_eq!(
            topo.face_loop(loops[0]).unwrap().coedges(),
            coedges.as_slice()
        );
        assert_eq!((topo.num_loops(), topo.num_coedges()), counts);
        assert!(topo.pcurve_oriented(edge, face, true).is_some());
        crate::validation::validate_face_loops(&topo, face).unwrap();
    }

    #[test]
    fn solid_attributes_are_stored_cleared_and_validated() {
        use crate::attributes::EntityAttributes;

        let mut topo = Topology::new();
        let (solid, _, _) = make_triangle_solid(&mut topo, 0.0);
        let named = EntityAttributes {
            name: Some("housing".to_owned()),
            ..Default::default()
        };

        topo.set_solid_attributes(solid, named.clone()).unwrap();
        assert_eq!(
            topo.attributes().solid(solid).unwrap().name.as_deref(),
            Some("housing")
        );

        topo.set_solid_attributes(solid, EntityAttributes::default())
            .unwrap();
        assert!(topo.attributes().solid(solid).is_none());

        let mut elsewhere = Topology::new();
        assert!(matches!(
            elsewhere.set_solid_attributes(solid, named),
            Err(TopologyError::SolidNotFound(id)) if id == solid
        ));
        assert!(elsewhere.attributes().solid(solid).is_none());
    }

    #[test]
    fn a_merge_with_no_attributed_inputs_is_not_a_conflict() {
        use crate::journal::EventDraft;

        let mut topo = Topology::new();
        let (_, source_a, _) = make_triangle_solid(&mut topo, 0.0);
        let (_, source_b, _) = make_triangle_solid(&mut topo, 10.0);
        let (_, merged, _) = make_triangle_solid(&mut topo, 20.0);

        topo.set_face_attributes(
            merged,
            crate::attributes::EntityAttributes {
                name: Some("stale merge name".to_owned()),
                ..Default::default()
            },
        )
        .unwrap();

        let pending = topo.journal_begin("unify_same_domain");
        let mut draft = EvolutionDraft::construction();
        draft.push(
            EntityKey::face(merged.index()),
            EventDraft::Merged {
                from: vec![
                    EntityKey::face(source_a.index()),
                    EntityKey::face(source_b.index()),
                ],
            },
        );
        let op = topo.journal_record_evolution(pending, draft).unwrap();

        let report = topo.propagate_attributes_for_op(op, false).unwrap();

        // Nothing to carry is not a disagreement: the conflict counter
        // reports merges whose *attributed* inputs clashed.
        assert_eq!(report.merge_conflicts, 0);
        assert_eq!(report.carried, 0);
        assert!(topo.attributes().face(merged).is_none());
    }

    #[test]
    fn load_journal_installs_the_given_history() {
        use crate::journal::EventDraft;

        let mut source = Topology::new();
        let (_, face, _) = make_triangle_solid(&mut source, 0.0);
        let pending = source.journal_begin("import");
        let mut draft = EvolutionDraft::construction();
        draft.push(
            EntityKey::face(face.index()),
            EventDraft::Generated {
                sources: Vec::new(),
            },
        );
        let op = source.journal_record_evolution(pending, draft).unwrap();
        let loaded = source.journal().clone();
        assert_eq!(loaded.len(), 1);

        let mut target = Topology::new();
        assert!(target.journal().is_empty());
        target.load_journal(loaded);

        assert_eq!(target.journal().len(), 1);
        assert_eq!(target.journal().entries()[0].op(), op);
        assert_eq!(target.journal().entries()[0].kind(), "import");
        // A clean load is not an unjournaled gap: the tick counter is synced,
        // so opening the next operation records no barrier.
        let _ = target.journal_begin("next");
        assert_eq!(target.journal().len(), 1);
    }

    #[test]
    fn face_id_from_index_resolves_live_faces_only() {
        let mut topo = Topology::new();
        let (solid, face, _) = make_triangle_solid(&mut topo, 0.0);

        assert_eq!(topo.face_id_from_index(face.index()), Some(face));
        assert!(topo.face_id_from_index(face.index() + 999).is_none());

        topo.delete_solid(solid).unwrap();
        assert!(topo.face_id_from_index(face.index()).is_none());
    }

    #[test]
    fn wire_replacement_rebuilds_only_the_replaced_wires_loop() {
        fn loop_signature(topo: &Topology, loop_id: LoopId) -> Vec<(EdgeId, bool)> {
            topo.face_loop(loop_id)
                .unwrap()
                .coedges()
                .iter()
                .map(|&coedge_id| {
                    let coedge = topo.coedge(coedge_id).unwrap();
                    (coedge.edge(), coedge.is_forward())
                })
                .collect()
        }

        let mut topo = Topology::new();
        let (_, host_face, _) = make_triangle_solid(&mut topo, 0.0);
        let (_, donor_face, _) = make_triangle_solid(&mut topo, 10.0);
        let outer_wire = topo.face(host_face).unwrap().outer_wire();
        let inner_wire = topo.face(donor_face).unwrap().outer_wire();
        topo.set_face_boundary_wires(host_face, outer_wire, vec![inner_wire])
            .unwrap();
        let outer_signature = wire_signature(&topo, outer_wire);

        let reversed: Vec<_> = topo
            .wire(inner_wire)
            .unwrap()
            .edges()
            .iter()
            .rev()
            .map(|oriented| OrientedEdge::new(oriented.edge(), !oriented.is_forward()))
            .collect();
        let replacement = Wire::new(reversed, true).unwrap();
        let replacement_signature: Vec<(EdgeId, bool)> = replacement
            .edges()
            .iter()
            .map(|oriented| (oriented.edge(), oriented.is_forward()))
            .collect();
        assert_ne!(outer_signature, replacement_signature);

        topo.replace_boundary_wire(inner_wire, replacement).unwrap();

        let loops = topo.loops_of_face(host_face).unwrap().to_vec();
        assert_eq!(loops.len(), 2);
        assert_eq!(
            loop_signature(&topo, loops[0]),
            outer_signature,
            "the untouched outer wire keeps its own boundary"
        );
        assert_eq!(loop_signature(&topo, loops[1]), replacement_signature);
        crate::validation::validate_face_loops(&topo, host_face).unwrap();
    }

    #[test]
    fn wire_replacement_leaves_unrelated_face_authority_untouched() {
        let mut topo = Topology::new();
        let (_, target_face, _) = make_triangle_solid(&mut topo, 0.0);
        let (_, bystander, _) = make_triangle_solid(&mut topo, 10.0);
        let target_wire = topo.face(target_face).unwrap().outer_wire();
        let bystander_loops = topo.loops_of_face(bystander).unwrap().to_vec();
        let bystander_coedges = topo
            .face_loop(bystander_loops[0])
            .unwrap()
            .coedges()
            .to_vec();
        let counts = (topo.num_loops(), topo.num_coedges());

        let replacement = topo.wire(target_wire).unwrap().clone();
        topo.replace_boundary_wire(target_wire, replacement)
            .unwrap();

        // Only faces that reference the replaced wire are rebuilt.
        assert_eq!(
            topo.loops_of_face(bystander).unwrap(),
            bystander_loops.as_slice()
        );
        assert_eq!(
            topo.face_loop(bystander_loops[0]).unwrap().coedges(),
            bystander_coedges.as_slice()
        );
        for coedge_id in bystander_coedges {
            assert!(topo.coedge(coedge_id).is_ok());
        }
        assert_eq!((topo.num_loops(), topo.num_coedges()), counts);
    }

    #[test]
    fn empty_result_solids_are_distinguished_from_faced_ones() {
        let mut topo = Topology::new();
        let empty = topo.add_empty_solid();
        let (faced, _, _) = make_triangle_solid(&mut topo, 0.0);

        assert!(topo.is_empty_solid(empty));
        // A faced outer shell is not an empty result, inner shells or not.
        assert!(!topo.is_empty_solid(faced));

        // Nor is a faceless outer shell that carries an inner shell.
        let faced_shell = topo.solid(faced).unwrap().outer_shell();
        let faceless = topo.add_shell(Shell::empty());
        let hollow = topo.add_solid(Solid::new(faceless, vec![faced_shell]));
        assert!(!topo.is_empty_solid(hollow));

        // A handle that is not live here is not an empty solid either.
        let elsewhere = Topology::new();
        assert!(!elsewhere.is_empty_solid(empty));
    }

    #[test]
    fn an_edge_absent_from_a_face_boundary_is_not_a_seam() {
        let mut topo = Topology::new();
        let (_, face, _) = make_triangle_solid(&mut topo, 0.0);
        let (_, _, foreign_edge) = make_triangle_solid(&mut topo, 10.0);

        // Nothing is stored, and there is no ambiguity to report.
        assert!(topo.pcurve(foreign_edge, face).unwrap().is_none());
        assert!(!topo.has_pcurve(foreign_edge, face).unwrap());
        assert!(topo.remove_pcurve(foreign_edge, face).unwrap().is_none());

        // Storing one is a non-manifold request, distinct from a seam.
        let error = topo
            .set_pcurve(foreign_edge, face, test_pcurve(0.0))
            .unwrap_err();
        assert!(
            matches!(error, TopologyError::NonManifold { .. }),
            "expected NonManifold, got {error:?}"
        );
    }

    #[test]
    fn coedge_writes_are_refused_without_loop_ownership() {
        let mut topo = Topology::new();
        let (_, face, edge) = make_triangle_solid(&mut topo, 0.0);
        let parent = topo.loops_of_face(face).unwrap()[0];
        // A coedge naming a loop that does not own it has no authority.
        let orphan = topo.coedges.alloc(Coedge::new(edge, true, parent));

        let error = topo
            .set_coedge_pcurve(orphan, test_pcurve(0.0))
            .unwrap_err();
        assert!(
            matches!(error, TopologyError::NonManifold { .. }),
            "expected NonManifold, got {error:?}"
        );
        let error = topo.remove_coedge_pcurve(orphan).unwrap_err();
        assert!(matches!(error, TopologyError::NonManifold { .. }));
        let error = topo
            .set_coedge_periodic_winding(orphan, PeriodicWinding::new(1, 0))
            .unwrap_err();
        assert!(matches!(error, TopologyError::NonManifold { .. }));

        assert!(topo.coedge(orphan).unwrap().pcurve().is_none());
        assert_eq!(
            topo.coedge(orphan).unwrap().periodic_winding(),
            PeriodicWinding::ZERO
        );
    }

    #[test]
    fn cache_identity_contract_fresh_clone_and_monotonic() {
        // Fresh values never alias.
        let a = Topology::new();
        let b = Topology::new();
        assert_ne!(a.cache_lineage(), 0);
        assert_ne!(b.cache_lineage(), 0);
        assert_ne!(a.cache_lineage(), b.cache_lineage());
        assert!(!a.is_cache_poisoned());

        // Clone gets a fresh lineage but carries generation/ticks.
        let mut topo = Topology::new();
        let _ = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let gen_before = topo.cache_generation();
        let ticks_before = topo.mutation_ticks();
        let clone = topo.clone();
        assert_ne!(clone.cache_lineage(), topo.cache_lineage());
        assert_eq!(clone.cache_generation(), gen_before);
        assert_eq!(clone.mutation_ticks(), ticks_before);

        // Allocation and exclusive access bump the generation.
        let generation = topo.cache_generation();
        let _ = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        assert!(topo.cache_generation() > generation);
        let vid = topo.add_vertex(Vertex::new(Point3::new(2.0, 0.0, 0.0), 1e-7));
        let generation2 = topo.cache_generation();
        let _ = topo.vertex_mut(vid).unwrap();
        assert!(topo.cache_generation() > generation2);
    }

    #[test]
    fn cache_generation_never_moves_backwards_across_restore() {
        let mut topo = Topology::new();
        let _ = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let lineage = topo.cache_lineage();
        let snapshot = topo.clone();
        let ticks_a = topo.mutation_ticks();
        let gen_a = topo.cache_generation();

        let _ = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        assert!(topo.mutation_ticks() > ticks_a);
        assert!(topo.cache_generation() > gen_a);

        // Checkpoint restore rewinds ticks but moves generation forward,
        // closing the ABA case where two geometries share one tick.
        topo.restore_preserving_handle_slots(&snapshot);
        assert_eq!(topo.mutation_ticks(), ticks_a);
        assert_eq!(topo.cache_lineage(), lineage);
        assert!(topo.cache_generation() > gen_a);

        // Rollback restore behaves the same way.
        let snap2 = topo.clone();
        let ticks_b = topo.mutation_ticks();
        let gen_b = topo.cache_generation();
        let _ = topo.add_vertex(Vertex::new(Point3::new(2.0, 0.0, 0.0), 1e-7));
        topo.restore_for_rollback(&snap2);
        assert_eq!(topo.mutation_ticks(), ticks_b);
        assert!(topo.cache_generation() > gen_b);
    }

    #[test]
    fn cache_overflow_poisons_without_aliasing() {
        let mut topo = Topology::new();
        // Drive the generation to the saturation edge without 2^64 bumps.
        topo.cache_generation = u64::MAX - 1;
        topo.cache_poisoned = false;
        assert!(!topo.is_cache_poisoned());
        topo.bump_cache_generation();
        assert!(topo.is_cache_poisoned());
        let poisoned_gen = topo.cache_generation();
        // Further bumps never wrap to a cacheable generation.
        topo.bump_cache_generation();
        assert!(topo.is_cache_poisoned());
        assert_eq!(topo.cache_generation(), poisoned_gen);
    }

    #[test]
    fn wire_body_class_and_attributes_invalidate_cache_only() {
        let mut topo = Topology::new();
        let start = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let end = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let edge = topo.add_edge(Edge::new(start, end, EdgeCurve::Line));
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], false).unwrap());
        let ticks_before = topo.mutation_ticks();
        let gen_before = topo.cache_generation();

        // Wire body-class tags bump the cache generation without disturbing
        // the journal tick contract they historically did not participate in.
        topo.set_wire_body_class(wire, BodyClass::Wire).unwrap();
        assert_eq!(topo.mutation_ticks(), ticks_before);
        assert!(topo.cache_generation() > gen_before);
    }

    #[test]
    fn debug_oracle_ignores_runtime_cache_identity() {
        // Session-state oracles (`format!("{topo:?}")`, the W9 preflight
        // `session_unchanged` stage) compare logical document state. A
        // copy-on-write clone (fresh lineage, e.g. `Rc::make_mut` after a
        // wasm checkpoint) and a forward-moved invalidation generation
        // (e.g. a rolled-back refused import) must both compare identical.
        let mut topo = Topology::new();
        let _ = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let before = format!("{topo:?}");

        let clone = topo.clone();
        assert_ne!(clone.cache_lineage(), topo.cache_lineage());
        assert_eq!(format!("{clone:?}"), before);

        let gen_before = topo.cache_generation();
        topo.bump_cache_generation();
        assert!(topo.cache_generation() > gen_before);
        assert_eq!(format!("{topo:?}"), before);
    }
}
