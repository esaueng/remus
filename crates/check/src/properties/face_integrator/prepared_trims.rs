//! A face read at two Gauss orders (the volume guard's order agreement)
//! projects the same trim twice, and every trim indexes its loops and
//! certifies their smooth limits (`smooth_trim`) before its first row. Neither
//! depends on the order. Within an operation that asks for it, keep both by
//! the trim's exact loops, so the second order reuses what the first built.
//! The key is the loops' numbers bit for bit (their samples, corners and
//! lift flags, in their roles) and the trim's periodicity: no topology
//! handles, so an edit between two reads can never be served a stale index.
//!
//! Native only: the shipped browser kernel keeps its code size, and every
//! trim there builds its own index.

use super::TrimIndex;
use super::smooth_trim::TrimCurves;

/// How a trim holds its index and its certified limits: shared with the
/// memo on native builds, owned in the browser kernel.
#[cfg(not(target_arch = "wasm32"))]
pub(super) type Shared<T> = std::rc::Rc<T>;
/// How a trim holds its index and its certified limits: shared with the
/// memo on native builds, owned in the browser kernel.
#[cfg(target_arch = "wasm32")]
pub(super) type Shared<T> = T;

/// A trim's index and its limits, certified on first use.
pub(super) type Prepared = (Shared<TrimIndex>, Shared<std::cell::OnceCell<TrimCurves>>);

#[cfg(not(target_arch = "wasm32"))]
pub(super) use native::{exact_polygon, prepare, with_prepared_trims};

/// `build` the trim's index, with limits not yet certified.
#[cfg(target_arch = "wasm32")]
#[inline]
pub(super) fn prepare(
    _outer: Option<&super::UvLoop>,
    _pockets: &[super::UvLoop],
    _bands: &[super::UvLoop],
    _u_periodic: bool,
    build: impl FnOnce() -> TrimIndex,
) -> Prepared {
    (build(), std::cell::OnceCell::new())
}

#[cfg(not(target_arch = "wasm32"))]
mod native {
    use std::cell::{OnceCell, RefCell};
    use std::collections::VecDeque;
    use std::rc::Rc;

    use super::super::smooth_trim::TrimCurves;
    use super::super::sphere_iso_trim::ExactPolygon;
    use super::super::{TrimIndex, UvLoop};
    use super::Prepared;
    use crate::CheckError;

    /// A face's two orders come one after the other; a few more entries
    /// cover a caller that reads its faces' trims in another order.
    const MAX_ENTRIES: usize = 4;
    /// At most 128 KiB of loop data per kept trim.
    const MAX_KEY_WORDS: usize = 16_384;
    /// Below this many samples a trim's index costs less than its key.
    const MIN_POINTS: usize = 32;

    type Entries = VecDeque<(Vec<u64>, Rc<TrimIndex>, Rc<OnceCell<TrimCurves>>)>;

    /// Exact sphere polygons, or a face's decline, by their face's content.
    type Polygons = VecDeque<(Vec<u64>, Option<ExactPolygon>)>;

    thread_local! {
        static ENTRIES: RefCell<Option<Entries>> = const { RefCell::new(None) };
        static POLYGONS: RefCell<Option<Polygons>> = const { RefCell::new(None) };
    }

    struct Scope;

    impl Drop for Scope {
        fn drop(&mut self) {
            ENTRIES.with_borrow_mut(|entries| *entries = None);
            POLYGONS.with_borrow_mut(|polygons| *polygons = None);
        }
    }

    /// Share trim indexes and certified limits during an operation.
    ///
    /// A trim of the same loops is indexed and certified once for every
    /// order; each kept index and certificate is bit for bit the one the trim
    /// would build again. Nested calls share the outer scope.
    pub fn with_prepared_trims<T>(run: impl FnOnce() -> T) -> T {
        if ENTRIES.with_borrow(Option::is_some) {
            return run();
        }
        ENTRIES.with_borrow_mut(|entries| *entries = Some(Entries::new()));
        POLYGONS.with_borrow_mut(|polygons| *polygons = Some(Polygons::new()));
        let _scope = Scope;
        run()
    }

    /// A sphere face's exact polygon: kept from an earlier read of a face of
    /// the same `key` within the active scope, or `build` (and kept when it
    /// succeeds). An error is never kept, and no key is read outside a scope.
    pub(in super::super) fn exact_polygon(
        key: impl FnOnce() -> Option<Vec<u64>>,
        build: impl FnOnce() -> Result<Option<ExactPolygon>, CheckError>,
    ) -> Result<Option<ExactPolygon>, CheckError> {
        if !POLYGONS.with_borrow(Option::is_some) {
            return build();
        }
        let Some(key) = key() else {
            return build();
        };
        let hit = POLYGONS.with_borrow_mut(|slot| {
            let polygons = slot.as_mut()?;
            let index = polygons.iter().position(|(stored, _)| stored == &key)?;
            let entry = polygons.remove(index)?;
            let polygon = entry.1.clone();
            polygons.push_back(entry);
            Some(polygon)
        });
        if let Some(polygon) = hit {
            return Ok(polygon);
        }
        let polygon = build()?;
        POLYGONS.with_borrow_mut(|slot| {
            if let Some(polygons) = slot {
                if polygons.len() == MAX_ENTRIES {
                    polygons.pop_front();
                }
                polygons.push_back((key, polygon.clone()));
            }
        });
        Ok(polygon)
    }

    fn push_loop(key: &mut Vec<u64>, loop_: &UvLoop) {
        key.extend([
            loop_.points.len() as u64,
            loop_.u_center.to_bits(),
            u64::from(loop_.lifted),
            loop_.corners.len() as u64,
        ]);
        for p in &loop_.points {
            key.extend([p.x().to_bits(), p.y().to_bits()]);
        }
        // The corner flags, 64 to a word.
        for chunk in loop_.corners.chunks(64) {
            key.push(
                chunk
                    .iter()
                    .enumerate()
                    .fold(0u64, |word, (i, &corner)| word | (u64::from(corner) << i)),
            );
        }
    }

    /// Everything the index and the certificate read: each loop in its role
    /// (outer, pockets, bands) and whether `u` is periodic. `None` for a trim
    /// too small to be worth keeping or too large to keep.
    fn key(
        outer: Option<&UvLoop>,
        pockets: &[UvLoop],
        bands: &[UvLoop],
        u_periodic: bool,
    ) -> Option<Vec<u64>> {
        let loops = || outer.into_iter().chain(pockets).chain(bands);
        let points = loops().fold(0usize, |n, l| n.saturating_add(l.points.len()));
        let corners = loops().fold(0usize, |n, l| n.saturating_add(l.corners.len()));
        let words = points
            .checked_mul(2)?
            .checked_add(corners / 64)?
            .checked_add(5usize.checked_mul(pockets.len() + bands.len() + 1)?)?
            .checked_add(8)?;
        if points < MIN_POINTS || words > MAX_KEY_WORDS {
            return None;
        }
        let mut key = Vec::with_capacity(words);
        key.extend([
            u64::from(u_periodic),
            u64::from(outer.is_some()),
            pockets.len() as u64,
            bands.len() as u64,
        ]);
        for l in loops() {
            push_loop(&mut key, l);
        }
        Some(key)
    }

    /// A trim's own index, with limits not yet certified.
    fn fresh(index: TrimIndex) -> Prepared {
        (Rc::new(index), Rc::new(OnceCell::new()))
    }

    /// The trim's index and limits: kept from an earlier trim of the same
    /// loops within the active scope, or `build` (and kept).
    pub(in super::super) fn prepare(
        outer: Option<&UvLoop>,
        pockets: &[UvLoop],
        bands: &[UvLoop],
        u_periodic: bool,
        build: impl FnOnce() -> TrimIndex,
    ) -> Prepared {
        if !ENTRIES.with_borrow(Option::is_some) {
            return fresh(build());
        }
        let Some(key) = key(outer, pockets, bands, u_periodic) else {
            return fresh(build());
        };
        let hit = ENTRIES.with_borrow_mut(|slot| {
            let entries = slot.as_mut()?;
            let index = entries.iter().position(|(stored, ..)| stored == &key)?;
            let entry = entries.remove(index)?;
            let prepared = (Rc::clone(&entry.1), Rc::clone(&entry.2));
            entries.push_back(entry);
            Some(prepared)
        });
        if let Some(prepared) = hit {
            return prepared;
        }
        let prepared = fresh(build());
        ENTRIES.with_borrow_mut(|slot| {
            if let Some(entries) = slot {
                if entries.len() == MAX_ENTRIES {
                    entries.pop_front();
                }
                entries.push_back((key, Rc::clone(&prepared.0), Rc::clone(&prepared.1)));
            }
        });
        prepared
    }

    #[cfg(test)]
    pub(in super::super) fn kept() -> Option<usize> {
        ENTRIES.with_borrow(|entries| entries.as_ref().map(VecDeque::len))
    }

    #[cfg(test)]
    pub(in super::super) fn kept_polygons() -> Option<usize> {
        POLYGONS.with_borrow(|polygons| polygons.as_ref().map(VecDeque::len))
    }
}

#[cfg(all(test, not(target_arch = "wasm32")))]
pub(super) use native::{kept, kept_polygons};
