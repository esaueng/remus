// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! A typed arena allocator for topological entities.
//!
//! Entities are stored in a `Vec` and referenced by typed index handles.
//! This provides O(1) access and avoids reference counting.

use std::marker::PhantomData;

/// A typed index handle into an [`Arena`].
///
/// The type parameter `T` ensures that an `Id<Vertex>` cannot be used
/// to look up an `Edge`, for example.
pub struct Id<T> {
    index: usize,
    _marker: PhantomData<fn() -> T>,
}

// Manual impls to avoid requiring T: Debug/Clone/etc.

impl<T> std::fmt::Debug for Id<T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_tuple("Id").field(&self.index).finish()
    }
}

impl<T> Clone for Id<T> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<T> Copy for Id<T> {}

impl<T> PartialEq for Id<T> {
    fn eq(&self, other: &Self) -> bool {
        self.index == other.index
    }
}

impl<T> Eq for Id<T> {}

impl<T> PartialOrd for Id<T> {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl<T> Ord for Id<T> {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.index.cmp(&other.index)
    }
}

impl<T> std::hash::Hash for Id<T> {
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        self.index.hash(state);
    }
}

impl<T> Id<T> {
    /// Returns the raw index of this handle.
    #[must_use]
    pub const fn index(self) -> usize {
        self.index
    }

    /// A handle naming slot `index`, live or not. Crate-private: only the
    /// session-image import builds handles this way, after checking each
    /// against its arena's slot count.
    pub(crate) const fn from_raw_index(index: usize) -> Self {
        Self {
            index,
            _marker: PhantomData,
        }
    }
}

/// A typed arena allocator.
///
/// Stores values of type `T` in a contiguous `Vec` and hands out
/// [`Id<T>`] handles for O(1) lookup.
#[derive(Debug, Clone)]
pub struct Arena<T> {
    items: Vec<T>,
    /// Whether each allocated slot contains a live entity.
    ///
    /// Slots may be retired by checkpoint restore. They remain allocated so
    /// a stale external numeric handle can never alias a newly-created entity.
    live: Vec<bool>,
    live_len: usize,
}

impl<T> Default for Arena<T> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T> Arena<T> {
    /// Creates a new, empty arena.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            items: Vec::new(),
            live: Vec::new(),
            live_len: 0,
        }
    }

    /// Creates a new arena with the given capacity pre-allocated.
    #[must_use]
    pub fn with_capacity(capacity: usize) -> Self {
        Self {
            items: Vec::with_capacity(capacity),
            live: Vec::with_capacity(capacity),
            live_len: 0,
        }
    }

    /// Reserves capacity for at least `additional` more entries, growing by at
    /// most an eighth of the arena.
    ///
    /// Neither `Vec` primitive is usable here at CAD scale, for opposite
    /// reasons. `reserve` rounds up to `max(2 * capacity, len + additional)`, so
    /// a bulk-insert hint on an arena already holding millions of entries
    /// requests a full DOUBLING whose reallocation holds the old and new buffers
    /// at once — invisible on a 64-bit host, fatal on wasm32 (linear memory caps
    /// at 4GB, and the failed allocation reaches `handle_alloc_error` →
    /// `abort()`, trapping the instance with no panic message). `reserve_exact`
    /// removes the spike but leaves `capacity == len`, so the NEXT hint copies
    /// the whole arena again — O(n²) across the thousands of booleans a large
    /// export runs.
    ///
    /// Growing by `len / 8` keeps growth geometric (so total copying stays
    /// amortized O(n)) while capping the transient overshoot at 12.5% instead of
    /// 100%. `Vec::push` past the hint still amortizes on its own.
    pub fn reserve(&mut self, additional: usize) {
        let len = self.items.len();
        let items_available = self.items.capacity() - len;
        let live_available = self.live.capacity() - len;
        if items_available >= additional && live_available >= additional {
            return;
        }
        let growth = additional.max(len / 8);
        self.items.reserve_exact(growth);
        self.live.reserve_exact(growth);
    }

    /// Allocates a new entry in the arena and returns its typed handle.
    pub fn alloc(&mut self, value: T) -> Id<T> {
        let index = self.items.len();
        self.items.push(value);
        self.live.push(true);
        self.live_len += 1;
        Id {
            index,
            _marker: PhantomData,
        }
    }

    /// Retires every live slot at index `start` or above, keeping each
    /// value as an inaccessible tombstone: the inverse of every allocation
    /// made since the slot count was `start`. Future allocations still
    /// append after the retired slots, so no index is ever reissued.
    pub(crate) fn retire_from(&mut self, start: usize) {
        if let Some(tail) = self.live.get_mut(start..) {
            for is_live in tail.iter_mut().filter(|is_live| **is_live) {
                *is_live = false;
                self.live_len -= 1;
            }
        }
    }

    /// Retires an entry without reclaiming or reusing its arena slot.
    ///
    /// Returns `true` when `id` named a live entry and was retired. Returns
    /// `false` for an out-of-bounds or already-retired ID. Future allocations
    /// always append after the retired slot, so stale handles cannot alias a
    /// new entity.
    pub fn retire(&mut self, id: Id<T>) -> bool {
        let Some(is_live) = self.live.get_mut(id.index) else {
            return false;
        };
        if !*is_live {
            return false;
        }
        *is_live = false;
        self.live_len -= 1;
        true
    }

    /// Returns a reference to the value at `id`, or `None` if the id
    /// is out of bounds.
    #[must_use]
    pub fn get(&self, id: Id<T>) -> Option<&T> {
        self.live
            .get(id.index)
            .copied()
            .filter(|is_live| *is_live)
            .and_then(|_| self.items.get(id.index))
    }

    /// Returns a mutable reference to the value at `id`, or `None` if
    /// the id is out of bounds.
    #[must_use]
    pub fn get_mut(&mut self, id: Id<T>) -> Option<&mut T> {
        self.live
            .get(id.index)
            .copied()
            .filter(|is_live| *is_live)
            .and_then(|_| self.items.get_mut(id.index))
    }

    /// Returns the number of entries in the arena.
    #[must_use]
    pub fn len(&self) -> usize {
        self.live_len
    }

    /// Returns the number of slots ever allocated, live or retired.
    ///
    /// Slots are never reused, so every entry allocated from now on gets an
    /// index at or above this value: it separates the entries an operation
    /// creates from the ones it was handed.
    #[must_use]
    pub fn slot_len(&self) -> usize {
        self.items.len()
    }

    pub(crate) fn storage_bytes(&self) -> usize {
        self.items
            .capacity()
            .saturating_mul(std::mem::size_of::<T>())
            .saturating_add(self.live.capacity())
    }

    pub(crate) fn retained_items(&self) -> impl Iterator<Item = &T> {
        self.items.iter()
    }

    /// Every allocated slot's value and liveness, retired tombstones
    /// included, in slot order: what a session image copies verbatim.
    pub(crate) fn raw_slots(&self) -> (&[T], &[bool]) {
        (&self.items, &self.live)
    }

    /// Rebuilds an arena from [`Self::raw_slots`]. The caller has checked
    /// that both vectors have one entry per slot.
    pub(crate) fn from_raw_slots(items: Vec<T>, live: Vec<bool>) -> Self {
        let live_len = live.iter().filter(|is_live| **is_live).count();
        Self {
            items,
            live,
            live_len,
        }
    }

    /// Returns `true` if the arena contains no entries.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.live_len == 0
    }

    /// Returns an iterator over all `(Id<T>, &T)` pairs.
    pub fn iter(&self) -> impl Iterator<Item = (Id<T>, &T)> {
        self.items
            .iter()
            .zip(&self.live)
            .enumerate()
            .filter_map(|(i, (v, is_live))| {
                is_live.then_some((
                    Id {
                        index: i,
                        _marker: PhantomData,
                    },
                    v,
                ))
            })
    }

    /// Reconstructs a typed [`Id`] from a raw index, returning `None`
    /// if the index is out of bounds.
    ///
    /// This is intended for FFI boundaries (e.g. WASM) where handles
    /// are passed as plain integers.
    #[must_use]
    pub fn id_from_index(&self, index: usize) -> Option<Id<T>> {
        self.live
            .get(index)
            .copied()
            .filter(|is_live| *is_live)
            .map(|_| Id {
                index,
                _marker: PhantomData,
            })
    }

    /// Returns a mutable iterator over all `(Id<T>, &mut T)` pairs.
    pub fn iter_mut(&mut self) -> impl Iterator<Item = (Id<T>, &mut T)> {
        self.items
            .iter_mut()
            .zip(&self.live)
            .enumerate()
            .filter_map(|(i, (v, is_live))| {
                is_live.then_some((
                    Id {
                        index: i,
                        _marker: PhantomData,
                    },
                    v,
                ))
            })
    }
}

impl<T: Clone> Arena<T> {
    /// Rewinds one slot to its pre-scope value without ever reusing it:
    /// writes `value` back and revives the slot.
    ///
    /// Out-of-range indices are silently ignored (unreachable through the
    /// transaction API, which only records slots it has seen).
    pub(crate) fn rewind_slot(&mut self, index: usize, value: T) {
        let Some(is_live) = self.live.get_mut(index) else {
            return;
        };
        if !*is_live {
            self.live_len += 1;
        }
        *is_live = true;
        if let Some(slot) = self.items.get_mut(index) {
            *slot = value;
        }
    }

    /// Restore live entries from `snapshot` without reusing any slot that has
    /// existed in this arena.
    ///
    /// Entries beyond the snapshot's slot range are retained as inaccessible
    /// tombstones. Future allocations append after those tombstones, ensuring
    /// stale raw-index handles cannot resolve to unrelated entities.
    ///
    /// A slot retired after the snapshot stays retired: this is the
    /// *checkpoint barrier* semantics, where a retirement may already have
    /// been reported to an external handle holder and must never be
    /// silently undone. Use [`Self::restore_for_rollback`] for the
    /// transaction semantics, where the retirement was never observed and
    /// must be undone.
    pub(crate) fn restore_preserving_slots(&mut self, snapshot: &Self) {
        let previous_slots = self.live.len();
        self.restore_items_in_place(snapshot);
        for (is_live, &was_live) in self.live.iter_mut().zip(&snapshot.live) {
            *is_live &= was_live;
        }
        self.finish_live_restore(snapshot, previous_slots);
    }

    /// Whether a slot live in `snapshot` is retired here — a retirement
    /// [`Self::restore_preserving_slots`] keeps, so that restore would not
    /// reproduce `snapshot`.
    pub(crate) fn retires_live_slot_of(&self, snapshot: &Self) -> bool {
        snapshot
            .live
            .iter()
            .zip(&self.live)
            .any(|(&then, &now)| then && !now)
    }

    /// Restore the arena to the exact snapshot state without reusing any
    /// slot that has existed in this arena.
    ///
    /// This is the *transaction rollback* semantics: every mutation staged
    /// inside the rolled-back window is undone, so a slot live in the
    /// snapshot is live again even if the window retired it — the failed
    /// operation was never observed by any caller, so its retirements are
    /// rolled back along with its allocations. Slots allocated after the
    /// snapshot remain reserved tombstones, so handles issued inside the
    /// window can never alias a later entity.
    pub(crate) fn restore_for_rollback(&mut self, snapshot: &Self) {
        let previous_slots = self.live.len();
        self.restore_items_in_place(snapshot);
        for (is_live, &was_live) in self.live.iter_mut().zip(&snapshot.live) {
            *is_live = was_live;
        }
        self.finish_live_restore(snapshot, previous_slots);
    }

    /// [`Self::restore_for_rollback`] for the first `limit` slots only: the
    /// rest keep their contents and liveness. For an earlier state of this
    /// arena, which never holds more slots than it does now.
    pub(crate) fn restore_for_rollback_below(&mut self, snapshot: &Self, limit: usize) {
        for (slot, value) in self.items.iter_mut().zip(&snapshot.items).take(limit) {
            slot.clone_from(value);
        }
        for (is_live, &was_live) in self.live.iter_mut().zip(&snapshot.live).take(limit) {
            *is_live = was_live;
        }
        self.live_len = self.live.iter().filter(|is_live| **is_live).count();
    }

    /// Writes the snapshot's slots over this arena's in place, appending any
    /// it has beyond them. Slots past the snapshot keep their tombstones
    /// where they are: nothing is reallocated, cloned or dropped for them.
    fn restore_items_in_place(&mut self, snapshot: &Self) {
        for (slot, value) in self.items.iter_mut().zip(&snapshot.items) {
            slot.clone_from(value);
        }
        let len = self.items.len();
        self.items
            .extend_from_slice(snapshot.items.get(len..).unwrap_or_default());
    }

    /// Retires every slot past the snapshot, appends the snapshot's liveness
    /// for slots this arena never had, and recounts.
    fn finish_live_restore(&mut self, snapshot: &Self, previous_slots: usize) {
        for is_live in self.live.iter_mut().skip(snapshot.live.len()) {
            *is_live = false;
        }
        self.live
            .extend_from_slice(snapshot.live.get(previous_slots..).unwrap_or_default());
        self.live_len = self.live.iter().filter(|is_live| **is_live).count();
    }
}

#[cfg(test)]
impl<T: Clone> Arena<T> {
    /// [`Self::restore_preserving_slots`] before the in-place rewrite,
    /// verbatim: the differential oracle.
    pub(crate) fn legacy_restore_preserving_slots(&mut self, snapshot: &Self) {
        let previous_items = std::mem::take(&mut self.items);
        let previous_live = std::mem::take(&mut self.live);
        let previous_slots = previous_items.len();

        self.items.clone_from(&snapshot.items);
        self.live.clone_from(&snapshot.live);
        for (restored_live, was_live) in self.live.iter_mut().zip(&previous_live) {
            *restored_live &= *was_live;
        }

        if previous_slots > self.items.len() {
            self.items
                .extend_from_slice(&previous_items[self.items.len()..]);
            self.live.resize(previous_slots, false);
        }
        self.live_len = self.live.iter().filter(|is_live| **is_live).count();
    }

    /// [`Self::restore_for_rollback`] before the in-place rewrite, verbatim:
    /// the differential oracle.
    pub(crate) fn legacy_restore_for_rollback(&mut self, snapshot: &Self) {
        let previous_items = std::mem::take(&mut self.items);
        let previous_slots = previous_items.len();

        self.items.clone_from(&snapshot.items);
        self.live.clone_from(&snapshot.live);

        if previous_slots > self.items.len() {
            self.items
                .extend_from_slice(&previous_items[self.items.len()..]);
            self.live.resize(previous_slots, false);
        }
        self.live_len = self.live.iter().filter(|is_live| **is_live).count();
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// A bulk-insert hint on a large arena must not double it.
    ///
    /// `Vec::reserve` would round up to `2 * capacity`; on wasm32 that
    /// reallocation holds both buffers and aborts the instance once the arena
    /// reaches millions of entries (the goma export died exactly here, on an
    /// arena of 5.78M edges). The overshoot must stay bounded — but capacity
    /// must still grow geometrically, or the next hint re-copies everything.
    #[test]
    fn reserve_hint_grows_a_large_arena_by_a_bounded_fraction() {
        let mut arena: Arena<u32> = Arena::new();
        for i in 0..10_000 {
            arena.alloc(i);
        }
        arena.items.shrink_to_fit();
        let before = arena.items.capacity();

        arena.reserve(10);
        let after = arena.items.capacity();

        assert!(after >= before + 10, "hint must satisfy the request");
        assert!(
            after < before * 2,
            "must not double a large arena: {before} -> {after}"
        );
        // Geometric, so repeated hints amortize instead of re-copying.
        assert!(
            after >= before + before / 8,
            "growth must stay geometric: {before} -> {after}"
        );

        // Already-sufficient capacity must not reallocate at all.
        let settled = arena.items.capacity();
        arena.reserve(1);
        assert_eq!(
            arena.items.capacity(),
            settled,
            "no-op when capacity suffices"
        );
    }

    #[test]
    fn id_from_index_valid() {
        let mut arena: Arena<String> = Arena::new();
        let id0 = arena.alloc("hello".into());
        let id1 = arena.alloc("world".into());

        let reconstructed = arena.id_from_index(0).unwrap();
        assert_eq!(reconstructed, id0);

        let reconstructed = arena.id_from_index(1).unwrap();
        assert_eq!(reconstructed, id1);
    }

    #[test]
    fn id_from_index_out_of_bounds() {
        let arena: Arena<String> = Arena::new();
        assert!(arena.id_from_index(0).is_none());

        let mut arena: Arena<String> = Arena::new();
        arena.alloc("one".into());
        assert!(arena.id_from_index(1).is_none());
        assert!(arena.id_from_index(100).is_none());
    }

    #[test]
    fn reserve_does_not_change_len() {
        let mut arena: Arena<String> = Arena::new();
        arena.alloc("first".into());
        assert_eq!(arena.len(), 1);

        arena.reserve(100);
        assert_eq!(arena.len(), 1);

        let id = arena.alloc("second".into());
        assert_eq!(arena.len(), 2);
        assert_eq!(arena.get(id).unwrap(), "second");
    }

    #[test]
    fn rewind_slot_restores_values_and_liveness_without_reuse() {
        let mut arena = Arena::new();
        let keep = arena.alloc("keep".to_owned());
        let victim = arena.alloc("victim".to_owned());

        // Overwrite rewind: value and liveness come back.
        arena.retire(victim);
        arena.rewind_slot(victim.index(), "victim".to_owned());
        assert_eq!(arena.get(victim).map(String::as_str), Some("victim"));
        assert_eq!(arena.len(), 2);

        // Allocation rewind: every slot from the mark retires as a tombstone
        // holding its post-scope value, and no index is ever reissued.
        let mark = arena.slot_len();
        let staged = arena.alloc("staged".to_owned());
        let dropped = arena.alloc("dropped".to_owned());
        arena.retire(dropped);
        arena.retire_from(mark);
        assert!(arena.get(staged).is_none());
        assert!(arena.id_from_index(staged.index()).is_none());
        assert!(arena.get(dropped).is_none());
        assert_eq!(arena.len(), 2, "already-dead slots are not counted twice");
        assert_eq!(arena.slot_len(), mark + 2, "tombstones stay allocated");
        let fresh = arena.alloc("fresh".to_owned());
        assert!(fresh.index() > dropped.index());

        // Out-of-range rewinds are silent no-ops.
        arena.rewind_slot(9999, "ghost".to_owned());
        arena.retire_from(9999);
        assert_eq!(arena.len(), 3);
        assert_eq!(arena.get(keep).map(String::as_str), Some("keep"));
        assert_eq!(arena.get(victim).map(String::as_str), Some("victim"));
        assert_eq!(arena.get(fresh).map(String::as_str), Some("fresh"));
    }

    #[test]
    fn restore_retires_post_snapshot_slots_without_reuse() {
        let mut arena = Arena::new();
        let original = arena.alloc("original".to_owned());
        let snapshot = arena.clone();
        let stale = arena.alloc("stale".to_owned());

        arena.restore_preserving_slots(&snapshot);

        assert_eq!(arena.len(), 1);
        assert_eq!(arena.get(original).map(String::as_str), Some("original"));
        assert!(arena.get(stale).is_none());
        assert!(arena.id_from_index(stale.index()).is_none());

        let fresh = arena.alloc("fresh".to_owned());
        assert!(fresh.index() > stale.index());
        assert_eq!(arena.get(fresh).map(String::as_str), Some("fresh"));
        assert_eq!(arena.len(), 2);
    }

    #[test]
    fn restore_preserves_retirement_of_snapshot_slot() {
        let mut arena = Arena::new();
        let retired = arena.alloc("retired".to_owned());
        let snapshot = arena.clone();

        assert!(arena.retire(retired));
        arena.restore_preserving_slots(&snapshot);

        assert!(arena.get(retired).is_none());
        assert!(arena.id_from_index(retired.index()).is_none());
        let fresh = arena.alloc("fresh".to_owned());
        assert!(fresh.index() > retired.index());
    }

    #[test]
    fn rollback_restore_undoes_in_window_retirement() {
        let mut arena = Arena::new();
        let original = arena.alloc("original".to_owned());
        let snapshot = arena.clone();

        assert!(arena.retire(original));
        let staged = arena.alloc("staged".to_owned());
        arena.restore_for_rollback(&snapshot);

        // The in-window retirement is undone; the staged allocation is a
        // tombstone that is never reissued.
        assert_eq!(arena.get(original).map(String::as_str), Some("original"));
        assert_eq!(arena.len(), 1);
        assert!(arena.get(staged).is_none());
        assert!(arena.id_from_index(staged.index()).is_none());
        let fresh = arena.alloc("fresh".to_owned());
        assert!(fresh.index() > staged.index());
        assert_eq!(arena.get(fresh).map(String::as_str), Some("fresh"));
    }

    #[test]
    fn retire_tombstones_without_reusing_slots() {
        let mut arena = Arena::new();
        let retired = arena.alloc("retired".to_owned());

        assert!(arena.retire(retired));
        assert!(!arena.retire(retired));
        assert!(arena.is_empty());
        assert_eq!(arena.len(), 0);
        assert!(arena.get(retired).is_none());
        assert!(arena.id_from_index(retired.index()).is_none());
        assert_eq!(arena.iter().count(), 0);

        let fresh = arena.alloc("fresh".to_owned());
        assert!(fresh.index() > retired.index());
        assert_eq!(arena.get(fresh).map(String::as_str), Some("fresh"));
        assert!(!arena.is_empty());
    }

    /// `Id` ordering is by index, total, and consistent with insertion; its
    /// `Debug` rendering must actually name the handle.
    #[test]
    fn ids_order_by_index_and_render_distinguishably() {
        let mut arena: Arena<u32> = Arena::new();
        let first = arena.alloc(10);
        let second = arena.alloc(20);
        let third = arena.alloc(30);

        assert!(first < second);
        assert!(second < third);
        assert!(first < third);
        assert_eq!(first.partial_cmp(&second), Some(std::cmp::Ordering::Less));
        assert_eq!(second.partial_cmp(&second), Some(std::cmp::Ordering::Equal));
        assert_eq!(third.partial_cmp(&first), Some(std::cmp::Ordering::Greater));

        let mut sorted = vec![third, first, second];
        sorted.sort();
        assert_eq!(sorted, vec![first, second, third]);

        let rendered = format!("{first:?}");
        assert!(!rendered.is_empty(), "a handle must render as something");
        assert!(
            rendered.contains('0'),
            "the rendering must carry the index: {rendered}"
        );
        assert_ne!(
            rendered,
            format!("{second:?}"),
            "two different handles must not render identically"
        );
    }

    /// Equal handles hash equal (the `Hash`/`Eq` contract) and the hash
    /// depends on the index — otherwise every handle in a CAD-scale model
    /// collides into one bucket and map lookups degrade to a linear scan.
    #[test]
    fn ids_hash_by_index_for_map_and_set_use() {
        use std::collections::hash_map::DefaultHasher;
        use std::collections::{HashMap, HashSet};
        use std::hash::{Hash, Hasher};

        fn hash_of<T>(id: Id<T>) -> u64 {
            let mut hasher = DefaultHasher::new();
            id.hash(&mut hasher);
            hasher.finish()
        }

        let mut arena: Arena<u32> = Arena::new();
        let first = arena.alloc(1);
        let second = arena.alloc(2);

        assert_eq!(hash_of(first), hash_of(arena.id_from_index(0).unwrap()));
        assert_ne!(
            hash_of(first),
            hash_of(second),
            "the hash must depend on the index"
        );

        let mut map = HashMap::new();
        map.insert(first, "first");
        map.insert(second, "second");
        assert_eq!(map.get(&first), Some(&"first"));
        assert_eq!(map.get(&second), Some(&"second"));

        let set: HashSet<Id<u32>> = [first, second, first].into_iter().collect();
        assert_eq!(set.len(), 2);
        assert!(set.contains(&second));
    }

    #[test]
    fn with_capacity_preallocates_both_slot_vectors() {
        let mut preallocated: Arena<u32> = Arena::with_capacity(64);

        assert_eq!(preallocated.len(), 0);
        assert!(preallocated.is_empty());
        assert!(
            preallocated.items.capacity() >= 64,
            "the value vector must be pre-allocated"
        );
        assert!(
            preallocated.live.capacity() >= 64,
            "the liveness vector must be pre-allocated too"
        );

        // Otherwise it behaves exactly like a default arena.
        let mut fresh: Arena<u32> = Arena::default();
        for value in 0..4 {
            assert_eq!(preallocated.alloc(value), fresh.alloc(value));
        }
        assert_eq!(preallocated.len(), fresh.len());
        assert_eq!(preallocated.slot_len(), fresh.slot_len());
    }

    /// Every `alloc` pushes to both vectors, so a hint that only covers the
    /// value vector still reallocates the liveness vector on the next push.
    #[test]
    fn reserve_covers_the_liveness_vector_independently() {
        let mut arena: Arena<u32> = Arena::new();
        for i in 0..1_000 {
            arena.alloc(i);
        }
        arena.items.reserve_exact(2_000);
        arena.live.shrink_to_fit();

        let live_len = arena.live.len();
        assert!(
            arena.items.capacity() - arena.items.len() >= 500,
            "fixture: the value vector must already have headroom"
        );
        assert!(
            arena.live.capacity() - live_len < 500,
            "fixture: the liveness vector must be short of the request"
        );

        arena.reserve(500);

        assert!(
            arena.live.capacity() >= live_len + 500,
            "the liveness vector must be reserved too: {live_len} slots, capacity {}",
            arena.live.capacity()
        );
    }

    #[test]
    fn slot_len_counts_retired_slots_but_len_does_not() {
        let mut arena: Arena<u32> = Arena::new();
        assert_eq!(arena.slot_len(), 0);

        let first = arena.alloc(1);
        arena.alloc(2);
        arena.alloc(3);
        assert_eq!(arena.slot_len(), 3);
        assert_eq!(arena.len(), 3);

        assert!(arena.retire(first));
        assert_eq!(arena.slot_len(), 3, "a retired slot stays allocated");
        assert_eq!(arena.len(), 2);

        arena.alloc(4);
        assert_eq!(arena.slot_len(), 4);
        assert_eq!(arena.len(), 3);
    }

    #[test]
    fn iter_mut_visits_every_live_entry_once_and_writes_through() {
        let mut arena: Arena<u32> = Arena::new();
        let first = arena.alloc(1);
        let retired = arena.alloc(2);
        let last = arena.alloc(3);
        assert!(arena.retire(retired));

        let mut visited = Vec::new();
        for (id, value) in arena.iter_mut() {
            visited.push(id);
            *value *= 10;
        }

        assert_eq!(visited, vec![first, last], "retired slots are skipped");
        assert_eq!(arena.get(first).copied(), Some(10));
        assert_eq!(arena.get(last).copied(), Some(30));
        assert!(arena.get(retired).is_none());
    }

    /// An arena of `len` slots whose values name their origin, retired
    /// where bit `i` of `dead` is set.
    fn sample(tag: &str, len: usize, dead: u32) -> Arena<Vec<String>> {
        let mut arena = Arena::new();
        for index in 0..len {
            let id = arena.alloc(vec![format!("{tag}{index}"); index % 3 + 1]);
            if dead & (1 << index) != 0 {
                assert!(arena.retire(id));
            }
        }
        arena
    }

    #[test]
    fn in_place_restores_match_their_verbatim_predecessors() {
        // Every length pair up to five slots, each with a spread of
        // liveness patterns on both sides. Debug renders tombstones too, so
        // their contents must match as well as the live view.
        for current_len in 0..=5 {
            for snapshot_len in 0..=5 {
                for current_dead in [0, 0b1, 0b10110, 0b11111] {
                    for snapshot_dead in [0, 0b100, 0b1001, 0b11111] {
                        let current = sample("now", current_len, current_dead);
                        let snapshot = sample("then", snapshot_len, snapshot_dead);
                        let mut new = current.clone();
                        let mut old = current.clone();
                        new.restore_preserving_slots(&snapshot);
                        old.legacy_restore_preserving_slots(&snapshot);
                        assert_eq!(format!("{new:?}"), format!("{old:?}"));
                        let mut new = current.clone();
                        let mut old = current;
                        new.restore_for_rollback(&snapshot);
                        old.legacy_restore_for_rollback(&snapshot);
                        assert_eq!(format!("{new:?}"), format!("{old:?}"));
                    }
                }
            }
        }
    }

    #[test]
    fn restores_reuse_the_allocation_and_leave_tombstones_in_place() {
        let mut arena = sample("now", 6, 0b1);
        let snapshot = sample("then", 4, 0);
        let (items, live) = (arena.items.as_ptr(), arena.live.as_ptr());
        let tombstone = arena.items[5].as_ptr();
        arena.restore_preserving_slots(&snapshot);
        assert_eq!(arena.items.as_ptr(), items);
        assert_eq!(arena.live.as_ptr(), live);
        assert_eq!(arena.items[5].as_ptr(), tombstone, "tombstone moved");
        arena.restore_for_rollback(&snapshot);
        assert_eq!(arena.items.as_ptr(), items);
        assert_eq!(arena.items[5].as_ptr(), tombstone, "tombstone moved");
    }
}
