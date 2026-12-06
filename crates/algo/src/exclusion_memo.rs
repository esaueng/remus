//! Opt-in memo of refined cylinder-wire outlines.
//!
//! Before it keeps a cylinder face's interior sample, the builder reads the
//! face's wires as outlines in the cylinder's chart, and when the coarse
//! outlines leave the sample undecided it refines them
//! ([`crate::chart_trim`]'s `exclusion_loop`): every chord of every edge
//! split until its certified error is within a target set by the sample's
//! clearance. On an imported part whose walls are bounded by NURBS curves
//! that is thousands of rational Bernstein certificates per face, and every
//! boolean against the body reads the same unchanged faces again with the
//! same samples.
//!
//! A refined outline is a pure function of the cylinder, the error target
//! and the wire's edges in traversal order (direction, domain, end vertices
//! with their tolerances, own tolerance, curve). This memo keys on the exact
//! bits of all of them and returns a clone of what was computed, so every
//! hit is bit-identical to recomputing; a wire the refinement declines is
//! stored as declined. It holds cylinder wires only.
//!
//! The memo is a part of a [`CacheScope`] (RFC 0009) and is reached through
//! the thread's ambient scope; outside any scope, or while the scope's memo
//! is off, no key is built. Off by default; the WASM kernel turns it on in
//! its scope on construction. It is bounded by entry count and by bytes, and
//! past either bound the oldest entries go first.

use std::sync::Mutex;

use remus_math::context::CacheScope;

use crate::chart_trim::ChartLoop;
use crate::memo::BoundedMemo;

/// Default number of wires a scope's memo keeps once enabled.
pub const DEFAULT_EXCLUSION_MEMO_CAPACITY: usize = 1024;

/// Default byte budget of a scope's memo once enabled: keys and outlines
/// together. A refined wall wire of the 160-face hammer holder holds a few
/// hundred points, about 10 KB.
pub const DEFAULT_EXCLUSION_MEMO_BYTES: usize = 8 << 20;

/// Exact bits of everything a refined outline depends on.
pub(crate) type ExclusionKey = Vec<u64>;

type Store = BoundedMemo<ExclusionKey, Option<ChartLoop>>;

/// Statistics of a scope's memo.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ExclusionMemoStats {
    /// Lookups answered from the memo.
    pub hits: u64,
    /// Lookups the enabled memo could not answer (it computed and stored).
    pub misses: u64,
    /// Wires held.
    pub len: usize,
    /// Most wires held; zero when the memo is off.
    pub capacity: usize,
    /// Bytes held, keys and outlines.
    pub bytes: usize,
}

/// A scope's memo; `None` until it is enabled.
///
/// Lookups use `try_lock` and compute without the memo when the lock is held
/// elsewhere, so a nested use can neither block nor deadlock. The switches
/// (enable, limits, disable) wait for the lock, so they always take effect:
/// the lock is only ever held for a lookup, an insert or a switch, never
/// while an outline is computed.
#[derive(Default)]
struct ExclusionLeaf(Mutex<Option<Store>>);

impl ExclusionLeaf {
    fn with<R>(&self, f: impl FnOnce(&mut Option<Store>) -> R) -> Option<R> {
        let mut slot = match self.0.try_lock() {
            Ok(slot) => slot,
            Err(std::sync::TryLockError::Poisoned(poisoned)) => poisoned.into_inner(),
            Err(std::sync::TryLockError::WouldBlock) => return None,
        };
        Some(f(&mut slot))
    }

    fn with_waiting<R>(&self, f: impl FnOnce(&mut Option<Store>) -> R) -> R {
        let mut slot = self
            .0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        f(&mut slot)
    }
}

/// Enable `scope`'s memo at [`DEFAULT_EXCLUSION_MEMO_CAPACITY`] wires and
/// [`DEFAULT_EXCLUSION_MEMO_BYTES`] unless it is already enabled (then its
/// bounds, entries and counters are kept).
pub fn enable_exclusion_memo(scope: &CacheScope) {
    scope.part::<ExclusionLeaf>().with_waiting(|slot| {
        slot.get_or_insert_with(|| Store::with_budget(DEFAULT_EXCLUSION_MEMO_BYTES))
            .enable(DEFAULT_EXCLUSION_MEMO_CAPACITY);
    });
}

/// Set `scope`'s memo bounds, the oldest entries going first to fit. A zero
/// capacity turns lookups and retention off.
pub fn set_exclusion_memo_limits(scope: &CacheScope, capacity: usize, bytes: usize) {
    scope.part::<ExclusionLeaf>().with_waiting(|slot| {
        let memo = slot.get_or_insert_with(|| Store::with_budget(bytes));
        memo.set_budget(bytes);
        memo.set_capacity(capacity);
    });
}

/// Disable `scope`'s memo and release its entries and counters.
pub fn disable_exclusion_memo(scope: &CacheScope) {
    if let Some(leaf) = scope.existing::<ExclusionLeaf>() {
        leaf.with_waiting(|slot| *slot = None);
    }
}

/// Counters and bounds of `scope`'s memo, or `None` while it has none.
#[must_use]
pub fn exclusion_memo_stats(scope: &CacheScope) -> Option<ExclusionMemoStats> {
    scope
        .existing::<ExclusionLeaf>()?
        .with(|slot| {
            slot.as_ref().map(|memo| {
                let stats = memo.stats();
                ExclusionMemoStats {
                    hits: stats.hits,
                    misses: stats.misses,
                    len: stats.len,
                    capacity: stats.capacity,
                    bytes: memo.weight(),
                }
            })
        })
        .flatten()
}

/// The outline for the key `key` builds: a clone of the stored one, or
/// `compute`'s result, stored when the ambient scope's memo is on. No key is
/// built while it is off; `compute` runs outside the memo's lock.
pub(crate) fn memoized(
    key: impl FnOnce() -> Option<ExclusionKey>,
    compute: impl FnOnce() -> Option<ChartLoop>,
) -> Option<ChartLoop> {
    let Some(leaf) = CacheScope::ambient().and_then(|scope| scope.existing::<ExclusionLeaf>())
    else {
        return compute();
    };
    let on = leaf
        .with(|slot| slot.as_ref().is_some_and(|memo| memo.stats().capacity > 0))
        .unwrap_or(false);
    let Some(key) = on.then(key).flatten() else {
        return compute();
    };
    if let Some(stored) = leaf
        .with(|slot| slot.as_mut().and_then(|memo| memo.get(&key)))
        .flatten()
    {
        return stored;
    }
    let outline = compute();
    // Both copies of the key the store holds (see `insert_weighted`).
    let bytes = 2 * std::mem::size_of_val(key.as_slice())
        + outline.as_ref().map_or(0, ChartLoop::heap_bytes)
        + std::mem::size_of::<(ExclusionKey, Option<ChartLoop>)>()
        + std::mem::size_of::<(ExclusionKey, usize)>();
    leaf.with(|slot| {
        if let Some(memo) = slot {
            memo.insert_weighted(&key, &outline, bytes);
        }
    });
    outline
}
