//! Differential oracle for the clearance certificate's sweep: [`conflicts`]
//! against comparing every pair of segments at every period shift.
#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::f64::consts::TAU;

use remus_math::vec::Point2;

use super::{LoopCurves, UvLoop, certificate_segments, conflicts, pair_conflicts};

/// Deterministic uniform numbers in `[0, 1)` (SplitMix64).
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^= z >> 31;
        #[allow(clippy::cast_precision_loss)]
        let x = (z >> 11) as f64 / (1_u64 << 53) as f64;
        x
    }

    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        (hi - lo).mul_add(self.next(), lo)
    }
}

/// A sampled loop whose first sample is its only corner.
fn marked(points: Vec<Point2>) -> UvLoop {
    let mut l = UvLoop::new(points, false, false);
    l.corners = (0..l.points.len()).map(|i| i == 0).collect();
    l
}

/// A wobbly circle about `(cu, cv)`.
fn blob(rng: &mut Rng, cu: f64, cv: f64, r: f64, n: u32) -> UvLoop {
    let wobble = rng.range(0.0, 0.3);
    let lobes = f64::from(1 + (rng.next() * 5.0) as u32);
    let phase = rng.range(0.0, TAU);
    marked(
        (0..n)
            .map(|k| {
                let t = TAU * f64::from(k) / f64::from(n);
                let rr = r * wobble.mul_add((lobes * t + phase).sin(), 1.0);
                Point2::new(rr.mul_add(t.cos(), cu), rr.mul_add(t.sin(), cv))
            })
            .collect(),
    )
}

/// A band round the period at height `v` with a wave of amplitude `a`.
fn band(rng: &mut Rng, v: f64, a: f64, n: u32) -> UvLoop {
    let waves = f64::from(1 + (rng.next() * 4.0) as u32);
    let phase = rng.range(0.0, TAU);
    let u0 = rng.range(-0.5, 0.5);
    marked(
        (0..n)
            .map(|k| {
                let u = TAU.mul_add(f64::from(k) / f64::from(n), u0);
                Point2::new(u, a.mul_add(waves.mul_add(u, phase).sin(), v))
            })
            .collect(),
    )
}

/// Every pair of segments compared at every pair of period shifts that can
/// meet, as the certificate states it.
fn all_pairs(
    loops: &[(&UvLoop, bool)],
    slopes: &[Vec<Option<(f64, f64)>>],
    u_periodic: bool,
) -> Vec<(usize, usize)> {
    let (segments, margin, reach) = certificate_segments(loops, slopes, u_periodic);
    let shifts: &[f64] = if u_periodic {
        &[0.0, TAU, -TAU]
    } else {
        &[0.0]
    };
    let mut failed = vec![false; segments.len()];
    for (k, p) in segments.iter().enumerate() {
        for (q, q_seg) in segments.iter().enumerate() {
            if q == k {
                continue;
            }
            for &shift in shifts {
                for &q_shift in shifts {
                    if (q_shift - shift).abs() > TAU * 1.5 {
                        continue;
                    }
                    let (p, q_seg) = (p.shifted(shift), q_seg.shifted(q_shift));
                    let same_shift = q_shift.to_bits() == shift.to_bits();
                    if pair_conflicts(loops, &p, &q_seg, same_shift, reach, margin) {
                        failed[k] = true;
                        failed[q] = true;
                    }
                }
            }
        }
    }
    segments
        .iter()
        .zip(failed)
        .filter_map(|(segment, failed)| failed.then_some(segment.owner))
        .collect()
}

fn sorted(mut owners: Vec<(usize, usize)>) -> Vec<(usize, usize)> {
    owners.sort_unstable();
    owners
}

/// One random trim: blobs close enough that some curves conflict, placed
/// across the seam (spanning more than a period) or inside one period, and
/// on a periodic axis sometimes a band.
fn trim(rng: &mut Rng, u_periodic: bool, across_seam: bool) -> Vec<(UvLoop, bool)> {
    let mut loops = Vec::new();
    let count = 2 + (rng.next() * 4.0) as usize;
    for i in 0..count {
        let cu = if across_seam && i % 2 == 0 {
            rng.range(-0.3, 0.3)
        } else if across_seam {
            rng.range(TAU - 0.3, TAU + 0.3)
        } else {
            rng.range(1.0, 2.0)
        };
        let n = 6 + (rng.next() * 40.0) as u32;
        let (cv, r) = (rng.range(0.0, 1.0), rng.range(0.05, 0.4));
        loops.push((blob(rng, cu, cv, r, n), false));
    }
    if u_periodic && rng.next() < 0.5 {
        let n = 8 + (rng.next() * 60.0) as u32;
        let (v, a) = (rng.range(-0.5, 1.5), rng.range(0.0, 0.3));
        loops.push((band(rng, v, a, n), true));
    }
    loops
}

#[test]
fn sweep_finds_the_conflicts_every_pair_finds() {
    let mut rng = Rng(0x2253);
    let (mut cases, mut with_conflicts, mut clear) = (0, 0, 0);
    for case in 0..600 {
        let u_periodic = case % 3 != 0;
        let across_seam = case % 2 == 0;
        let owned = trim(&mut rng, u_periodic, across_seam);
        let loops: Vec<(&UvLoop, bool)> = owned.iter().map(|(l, w)| (l, *w)).collect();
        let slopes: Vec<Vec<Option<(f64, f64)>>> = loops
            .iter()
            .map(|&(l, wraps)| {
                (0..l.points.len())
                    .map(|i| l.hermite_slopes(i, wraps))
                    .collect()
            })
            .collect();
        let swept = sorted(conflicts(&loops, &slopes, u_periodic));
        let every = sorted(all_pairs(&loops, &slopes, u_periodic));
        assert_eq!(swept, every, "case {case}");
        cases += 1;
        if every.is_empty() {
            clear += 1;
        } else {
            with_conflicts += 1;
        }
    }
    // Neither outcome is vacuous.
    assert!(with_conflicts > cases / 10, "{with_conflicts} of {cases}");
    assert!(clear > cases / 10, "{clear} of {cases}");
}

/// The re-check's witness: a band and a hole whose segments, `ulp(2π)`
/// long, both sit near `u = 0`. The band reads a row there through its
/// window starting at `-3`, so at `u = 0.81 e` it reads `1 e`, where its
/// cubic stands above the hole's chord although its chord stands below.
/// The certificate must keep both on their chords, so the limits read at
/// that row keep the chords' order.
#[test]
fn loops_read_through_different_windows_keep_their_order() {
    let e = TAU.next_up() - TAU;
    let points = |p: &[(f64, f64)]| {
        p.iter()
            .map(|&(u, v)| Point2::new(u, v))
            .collect::<Vec<_>>()
    };
    let mut band = UvLoop::new(
        points(&[
            (-3.0, -1.0),
            (-2.0, -1.0),
            (-1.0, -1.0),
            (-16.0 * e, -1.0),
            (0.49 * e, 0.0),
            (2.49 * e, 1.0),
            (4.49 * e, 1.5),
            (1.0, -1.0),
            (2.0, -1.0),
            (3.0, -1.0),
        ]),
        false,
        false,
    );
    band.corners = (0..band.points.len()).map(|i| i != 5).collect();
    let hole = UvLoop::new(
        points(&[
            (0.51 * e, 0.1),
            (2.4 * e, 1.1),
            (2.4 * e, 1.6),
            (0.51 * e, 0.6),
        ]),
        false,
        false,
    );
    let loops = [(&hole, false), (&band, true)];
    let mut slopes: Vec<Vec<Option<(f64, f64)>>> = loops
        .iter()
        .map(|&(l, wraps)| {
            (0..l.points.len())
                .map(|i| l.hermite_slopes(i, wraps))
                .collect()
        })
        .collect();
    assert!(slopes[1][4].is_some() && slopes[1][5].is_some());
    let failed = conflicts(&loops, &slopes, true);
    assert!(failed.contains(&(1, 4)), "{failed:?}");
    assert_eq!(
        sorted(failed.clone()),
        sorted(all_pairs(&loops, &slopes, true))
    );
    for (l, i) in failed {
        slopes[l][i] = None;
    }
    let read = |k: usize| {
        let (l, wraps) = loops[k];
        let curves = LoopCurves {
            slopes: slopes[k].clone(),
        };
        let mut cuts = Vec::new();
        l.for_each_curved_crossing(None, &curves, 0.81 * e, true, wraps, |chord, limit| {
            cuts.push((chord, limit));
        });
        cuts
    };
    let (hole_cuts, band_cuts) = (read(0), read(1));
    let band_low = band_cuts
        .iter()
        .copied()
        .find(|c| c.0 < 0.5)
        .expect("the band crosses the row");
    let hole_low = hole_cuts
        .iter()
        .copied()
        .find(|c| c.0 < 0.5)
        .expect("the hole crosses the row");
    assert!(band_low.0 < hole_low.0, "{band_low:?} {hole_low:?}");
    assert!(band_low.1 < hole_low.1, "{band_low:?} {hole_low:?}");
}
