//! A torus band whose rims fold back over the angle they wrap.
//!
//! [`integrate_torus_tube_band`](super::integrate_torus_tube_band) sweeps,
//! at every abscissa of the angle its two rims wrap, from one rim to the
//! other, so it reads only rims that are single-valued graphs over that
//! angle. A rim made of several sections need not be one: where a box's
//! corner edge passes through the tube, the rim runs along one face's section
//! and back along the next, and a slice of the wrapped angle crosses it three
//! times. Such a band was left to the general trimmed reading, which drops a
//! rim that winds a period and integrated the face's other rim as an open
//! outline: a box's intersection with a torus measured `18.31` where it is
//! `28.19`, with no error.
//!
//! Here every slice is read on its own: each stretch of either rim that
//! crosses the slice gives a point of the slice, entering the material or
//! leaving it by the way the rim runs there (the material lies left of each
//! rim in the right-handed `(u, v)` chart), and the material on the slice is
//! the arcs from each entering point to the next point round it, which must
//! be a leaving one. A slice whose points do not alternate so is not a band
//! this reads, and the face is refused rather than read some other way.

use std::f64::consts::{PI, TAU};

use remus_math::compact_sort::CompactSort;

/// `angle` brought into `[-π, π)`.
fn wrap_pi(angle: f64) -> f64 {
    (angle + PI).rem_euclid(TAU) - PI
}

/// One chord of a rim's sampled outline, in `(wrapped, other)` angles.
struct Stretch {
    /// Wrapped angle at the stretch's start, in `[0, 2π)`, and its signed
    /// change along the stretch (never zero).
    start: f64,
    delta: f64,
    /// The other angle at the start and its (wrapped) change.
    other: f64,
    other_delta: f64,
    /// Greatest lifted endpoint of any stretch in this node's subtree.
    high: f64,
}

impl Stretch {
    fn bounds(&self) -> (f64, f64) {
        let end = self.start + self.delta;
        (self.start.min(end), self.start.max(end))
    }

    /// In-place interval tree over the stretches sorted by lower endpoint.
    /// Each sub-slice's median stores its maximum upper endpoint. Even if
    /// many long folds overlap, storage stays linear in the trim budget.
    fn index(stretches: &mut [Self]) -> f64 {
        if stretches.is_empty() {
            return f64::NEG_INFINITY;
        }
        let (left, rest) = stretches.split_at_mut(stretches.len() / 2);
        let (node, right) = rest.split_at_mut(1);
        let high = node[0]
            .bounds()
            .1
            .max(Self::index(left))
            .max(Self::index(right));
        node[0].high = high;
        high
    }

    /// Visit only intervals near the lifted query. The extra width covers
    /// rounding the lift, its endpoint and the modular subtraction in
    /// `crossing` (operands at most two turns). Only `crossing` admits a hit.
    fn visit(stretches: &[Self], x: f64, f: &mut impl FnMut(&Self)) {
        if stretches.is_empty() {
            return;
        }
        let mid = stretches.len() / 2;
        let node = &stretches[mid];
        let pad = 8.0 * f64::EPSILON * TAU;
        if x < stretches[0].bounds().0 - pad || x > node.high + pad {
            return;
        }
        let (lo, hi) = node.bounds();
        if x >= lo - pad && x <= hi + pad {
            f(node);
        }
        Self::visit(&stretches[..mid], x, f);
        Self::visit(&stretches[mid + 1..], x, f);
    }

    /// The other angle where the stretch reaches wrapped angle `key`
    /// (in `[0, 2π)`), if it reaches it strictly inside.
    fn crossing(&self, key: f64) -> Option<f64> {
        let along = if self.delta > 0.0 {
            (key - self.start).rem_euclid(TAU)
        } else {
            (self.start - key).rem_euclid(TAU)
        };
        let fraction = along / self.delta.abs();
        (along > 0.0 && fraction < 1.0).then(|| self.other_delta.mul_add(fraction, self.other))
    }
}

/// The two rims of a band, read slice by slice.
pub(super) struct FoldedBand {
    stretches: Vec<Stretch>,
    /// Whether a stretch running down the wrapped angle enters the material
    /// (the material lies toward increasing other angle from it).
    entering_down: bool,
    /// The wrapped angles of every rim sample, with `0` and `2π`, sorted:
    /// between two of them the slices' points move linearly and never pass
    /// one another's ends.
    pub(super) breaks: Vec<f64>,
}

/// Why a slice could not be read.
#[derive(Debug)]
pub(super) struct Unresolved;

impl FoldedBand {
    /// The band bounded by the sampled rims `wires` (`(u, v)` per sample,
    /// each wire's samples in the order the wire runs), wrapping the tube
    /// angle `v` (`wraps_tube`) or the major angle `u`. `None` unless each
    /// rim winds the wrapped angle once, the two opposite ways, and neither
    /// winds the other angle.
    pub(super) fn new(wires: &[Vec<(f64, f64)>], wraps_tube: bool) -> Option<Self> {
        let [first, second] = wires else {
            return None;
        };
        let key = |&(u, v): &(f64, f64)| if wraps_tube { (v, u) } else { (u, v) };
        let mut stretches = Vec::new();
        let mut windings = [0.0_f64; 2];
        let mut breaks = vec![0.0, TAU];
        for (rim, uv) in [first, second].into_iter().enumerate() {
            if uv.len() < 3 {
                return None;
            }
            let mut other_turn = 0.0;
            for (i, point) in uv.iter().enumerate() {
                let (w0, o0) = key(point);
                let (w1, o1) = key(&uv[(i + 1) % uv.len()]);
                if !(w0.is_finite() && o0.is_finite() && w1.is_finite() && o1.is_finite()) {
                    return None;
                }
                let delta = wrap_pi(w1 - w0);
                let other_delta = wrap_pi(o1 - o0);
                windings[rim] += delta;
                other_turn += other_delta;
                breaks.push(w0.rem_euclid(TAU));
                if delta != 0.0 {
                    stretches.push(Stretch {
                        start: w0.rem_euclid(TAU),
                        delta,
                        other: o0,
                        other_delta,
                        high: 0.0,
                    });
                }
            }
            if (windings[rim].abs() - TAU).abs() > 1e-6 || other_turn.abs() > 1e-6 {
                return None;
            }
        }
        if windings[0] * windings[1] >= 0.0 {
            return None;
        }
        stretches.compact_sort_by(|a, b| a.bounds().0.total_cmp(&b.bounds().0));
        Stretch::index(&mut stretches);
        breaks.compact_sort_by(f64::total_cmp);
        breaks.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
        Some(Self {
            stretches,
            // Left of a rim running up `v` lies toward decreasing `u`; left
            // of one running up `u` lies toward increasing `v`.
            entering_down: wraps_tube,
            breaks,
        })
    }

    /// The material on the slice at wrapped angle `key`: `(start, span)` of
    /// each arc of the other angle, `span` in `(0, 2π)`.
    pub(super) fn slice(&self, key: f64) -> Result<Vec<(f64, f64)>, Unresolved> {
        let key = key.rem_euclid(TAU);
        // Starts lie in [0, 2π] and a stretch spans at most π. At most
        // one of these three lifts can reach any given stretch.
        let mut points = Vec::new();
        for x in [key - TAU, key, key + TAU] {
            Stretch::visit(&self.stretches, x, &mut |stretch| {
                if let Some(other) = stretch.crossing(key) {
                    let entering = (stretch.delta < 0.0) == self.entering_down;
                    points.push((other.rem_euclid(TAU), entering));
                }
            });
        }
        if points.is_empty() || !points.len().is_multiple_of(2) {
            return Err(Unresolved);
        }
        points.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
        let n = points.len();
        let mut arcs = Vec::with_capacity(n / 2);
        for (i, &(at, entering)) in points.iter().enumerate() {
            let (next, next_entering) = points[(i + 1) % n];
            if entering == next_entering {
                return Err(Unresolved);
            }
            if entering {
                let span = (next - at).rem_euclid(TAU);
                if !(span > 0.0 && span < TAU) {
                    return Err(Unresolved);
                }
                arcs.push((at, span));
            }
        }
        Ok(arcs)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::FoldedBand;
    use std::f64::consts::{PI, TAU};

    /// A rim at `u = c(v)` sampled up or down `v`.
    fn rim(c: impl Fn(f64) -> f64, up: bool, n: usize) -> Vec<(f64, f64)> {
        (0..n)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let t = TAU * i as f64 / n as f64;
                let v = if up { t } else { -t };
                (c(v), v)
            })
            .collect()
    }

    /// Two straight meridian rims: one arc between them on every slice, on
    /// the side the rims' directions give.
    #[test]
    fn straight_rims_bound_one_arc() {
        let band =
            FoldedBand::new(&[rim(|_| 1.0, false, 16), rim(|_| 2.0, true, 16)], true).unwrap();
        for key in [0.1, 1.0, 3.0, 6.0] {
            let arcs = band.slice(key).unwrap();
            assert_eq!(arcs.len(), 1);
            assert!((arcs[0].0 - 1.0).abs() < 1e-12 && (arcs[0].1 - 1.0).abs() < 1e-12);
        }
        // The complementary band: the same rims run the other ways.
        let band =
            FoldedBand::new(&[rim(|_| 1.0, true, 16), rim(|_| 2.0, false, 16)], true).unwrap();
        let arcs = band.slice(0.5).unwrap();
        assert!((arcs[0].0 - 2.0).abs() < 1e-12 && (arcs[0].1 - (TAU - 1.0)).abs() < 1e-12);
    }

    /// A rim that folds back over `v`: a slice through the fold crosses it
    /// three times and the material splits into two arcs.
    #[test]
    fn a_folded_rim_splits_the_slice() {
        // Down `v` at `u = 1` except for a tongue reaching to `u = 1.6` and
        // back between `v = 0.9` and `v = 1.1` the long way up: the rim runs
        // down to `v = 0.9`, up to `v = 1.2` at `u = 1.3`, then down again.
        let mut first: Vec<(f64, f64)> = Vec::new();
        for i in 0..40 {
            let v = TAU - f64::from(i) * (TAU - 1.2) / 40.0;
            first.push((1.0, v));
        }
        first.push((1.0, 1.2));
        first.push((1.3, 0.9));
        first.push((1.6, 1.2));
        first.push((1.6, 0.9));
        for i in 0..20 {
            first.push((1.6, 0.9 - f64::from(i) * 0.9 / 20.0));
        }
        // Closes back up to `(1.0, 2π)` from `(1.6, 0.045)`.
        let band = FoldedBand::new(&[first, rim(|_| 2.5, true, 32)], true);
        let band = band.unwrap();
        let arcs = band.slice(1.0).unwrap();
        assert_eq!(arcs.len(), 2, "{arcs:?}");
        let clear = band.slice(3.0).unwrap();
        assert_eq!(clear.len(), 1);
        assert!((clear[0].0 - 1.0).abs() < 1e-12 && (clear[0].1 - 1.5).abs() < 1e-12);
    }

    /// Rims winding the same way bound no band, and one winding the other
    /// angle too is not read.
    #[test]
    fn rims_that_bound_no_band_are_not_read() {
        assert!(FoldedBand::new(&[rim(|_| 1.0, true, 16), rim(|_| 2.0, true, 16)], true).is_none());
        assert!(FoldedBand::new(&[rim(|v| v, true, 64), rim(|_| PI, false, 16)], true).is_none());
    }

    #[test]
    fn folded_sampling_respects_the_total_trim_budget() {
        use super::super::{MAX_TRIM_POINTS, TRIM_SAMPLES, folded_rim_samples};

        for edges in 2..=MAX_TRIM_POINTS / TRIM_SAMPLES {
            let samples = folded_rim_samples(edges);
            assert!(edges * samples <= MAX_TRIM_POINTS);
            assert!([1, 2, 4].contains(&(samples / TRIM_SAMPLES)));
            assert!(samples == 4 * TRIM_SAMPLES || 2 * edges * samples > MAX_TRIM_POINTS);
        }
    }

    /// Compare actual hits to a full scan at the seams, beside every
    /// endpoint and inside each window. Both walks double back through
    /// the seam, so chords on both neighbouring lifts must be visible.
    #[test]
    fn indexed_crossings_match_a_full_periodic_scan() {
        use super::Stretch;
        let mut wires = [
            rim(|v| 0.5 + v.sin(), true, 128),
            rim(|v| 3.0 + v.cos(), false, 128),
        ];
        for uv in wires.iter_mut().flatten() {
            uv.1 -= 1.25 * uv.1.sin();
        }
        let band = FoldedBand::new(&wires, true).unwrap();
        for pair in band.breaks.windows(2) {
            for key in [
                pair[0],
                pair[0].next_up(),
                pair[1].next_down(),
                f64::midpoint(pair[0], pair[1]),
            ] {
                let hit = |s: &Stretch| {
                    s.crossing(key)
                        .map(|v| (s.delta.is_sign_positive(), v.to_bits()))
                };
                let mut expected: Vec<_> = band.stretches.iter().filter_map(hit).collect();
                let mut found = Vec::new();
                for x in [key - TAU, key, key + TAU] {
                    Stretch::visit(&band.stretches, x, &mut |s| found.extend(hit(s)));
                }
                expected.sort_unstable();
                found.sort_unstable();
                assert_eq!(expected, found, "at {key}");
            }
        }
    }
}
