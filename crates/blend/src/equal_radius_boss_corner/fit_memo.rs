//! Content-keyed memo of equal-radius boss corner fits.
//!
//! The fit ([`super::smooth_patch::fit`]) samples the closed form over every
//! span it tries, which makes it the largest cost of the fillet that closes
//! such a corner. It is a pure function of the corner's frame, the boss and
//! ball radii and the boss seam's station, and an edit replayed frame by
//! frame (a drag of a block face the corner does not touch) asks for the
//! same corner every time. A lookup that finds the same inputs, bit for bit,
//! returns the patch a fresh fit would build, so no result depends on
//! whether it hit and nothing needs invalidating. Refusals are not kept.

use std::cell::RefCell;
use std::collections::VecDeque;

use super::CornerFrame;
use super::smooth_patch::SmoothPatch;
use crate::BlendError;

/// Patches kept per thread, the least recently used dropped first: a few
/// parts' corners, each a few tens of kilobytes.
const CAPACITY: usize = 8;

/// The bits of everything a fit reads.
#[derive(Clone, PartialEq, Eq)]
pub(super) struct Key {
    words: [u64; 14],
    seam: Option<u64>,
}

impl Key {
    pub fn new(frame: CornerFrame, boss_radius: f64, radius: f64, seam: Option<f64>) -> Self {
        let CornerFrame { origin, x, y, z } = frame;
        Self {
            words: [
                origin.x(),
                origin.y(),
                origin.z(),
                x.x(),
                x.y(),
                x.z(),
                y.x(),
                y.y(),
                y.z(),
                z.x(),
                z.y(),
                z.z(),
                boss_radius,
                radius,
            ]
            .map(f64::to_bits),
            seam: seam.map(f64::to_bits),
        }
    }
}

thread_local! {
    /// Most recently used last.
    static PATCHES: RefCell<VecDeque<(Key, SmoothPatch)>> = const { RefCell::new(VecDeque::new()) };
}

/// The patch kept for `key`, or the one `fit` builds, kept for next time.
///
/// # Errors
/// Whatever `fit` refuses with; the refusal is not kept.
pub(super) fn patch(
    key: Key,
    fit: impl FnOnce() -> Result<SmoothPatch, BlendError>,
) -> Result<SmoothPatch, BlendError> {
    let kept = PATCHES.with_borrow_mut(|patches| {
        let index = patches.iter().position(|(kept, _)| *kept == key)?;
        let entry = patches.remove(index)?;
        let patch = entry.1.clone();
        patches.push_back(entry);
        Some(patch)
    });
    if let Some(patch) = kept {
        return Ok(patch);
    }
    let patch = fit()?;
    PATCHES.with_borrow_mut(|patches| {
        if patches.len() == CAPACITY {
            patches.pop_front();
        }
        patches.push_back((key, patch.clone()));
    });
    Ok(patch)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::cell::Cell;

    use remus_math::frame::Frame3;
    use remus_math::vec::{Point3, Vec3};

    use super::super::{fitted_patch, recorded_patch};
    use super::*;

    fn frame(x: f64) -> CornerFrame {
        Frame3::from_normal(Point3::new(x, -7.0, 2.0), Vec3::new(1.0, 2.0, 3.0))
            .unwrap()
            .into()
    }

    /// Every number of a patch, as bits.
    fn bits(patch: &SmoothPatch) -> Vec<u64> {
        let surface = &patch.surface;
        let poles = surface.control_points().iter().flatten();
        poles
            .flat_map(|p| [p.x(), p.y(), p.z()])
            .chain(surface.weights().iter().flatten().copied())
            .chain(surface.knots_u().iter().copied())
            .chain(surface.knots_v().iter().copied())
            .chain(patch.stations.iter().copied())
            .chain([patch.deviation, patch.contact_deviation, patch.target])
            .map(f64::to_bits)
            .collect()
    }

    #[test]
    fn a_repeated_corner_is_the_fresh_fit_bit_for_bit() {
        for seam in [None, Some(0.371_234_5)] {
            let fresh = fitted_patch(frame(3.0), 6.0, 5.0, seam).unwrap();
            for _ in 0..2 {
                let kept = recorded_patch(frame(3.0), 6.0, 5.0, seam).unwrap();
                assert_eq!(bits(&kept), bits(&fresh));
                assert_eq!(kept.surface.generator(), fresh.surface.generator());
            }
        }
    }

    #[test]
    fn only_the_same_inputs_share_a_fit() {
        let fits = Cell::new(0);
        let ask = |frame, boss: f64, radius: f64, seam| {
            patch(Key::new(frame, boss, radius, seam), || {
                fits.set(fits.get() + 1);
                fitted_patch(frame, boss, radius, seam)
            })
            .unwrap()
        };
        let mut turned = frame(3.0);
        turned.x = Vec3::new(turned.x.x().next_up(), turned.x.y(), turned.x.z());
        let asks = [
            (frame(3.0), 12.0, 1.0, None),
            (frame(3.0_f64.next_up()), 12.0, 1.0, None),
            (turned, 12.0, 1.0, None),
            (frame(3.0), 12.0_f64.next_up(), 1.0, None),
            (frame(3.0), 12.0, 1.0_f64.next_up(), None),
            (frame(3.0), 12.0, 1.0, Some(0.25)),
            (frame(3.0), 12.0, 1.0, Some(0.25_f64.next_up())),
        ];
        for round in 0..2 {
            for (frame, boss, radius, seam) in asks {
                ask(frame, boss, radius, seam);
            }
            assert_eq!(fits.get(), asks.len(), "round {round}");
        }
        // Past the capacity the least recently used goes, and is fitted again.
        for i in 0..CAPACITY {
            #[allow(clippy::cast_precision_loss)]
            ask(frame(100.0 + i as f64), 12.0, 1.0, None);
        }
        let before = fits.get();
        ask(frame(3.0), 12.0, 1.0, None);
        assert_eq!(fits.get(), before + 1);
        PATCHES.with_borrow(|patches| assert_eq!(patches.len(), CAPACITY));
    }

    #[test]
    fn a_refusal_is_not_kept() {
        let key = Key::new(frame(5.0), 0.05, 1.0, None);
        for _ in 0..2 {
            assert!(recorded_patch(frame(5.0), 0.05, 1.0, None).is_err());
            PATCHES.with_borrow(|patches| assert!(patches.iter().all(|(kept, _)| *kept != key)));
        }
    }
}
