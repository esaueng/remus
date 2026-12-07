//! Smooth span limits and reduced `u` breaks for the error-controlled
//! knot-aligned rule (RFC 0011 §3.1–3.2).
//!
//! The fixed rule breaks `u` at every vertex of a trim's sampled polygon and
//! reads each span limit on the polygon's chords, so the row integral
//! `F(u) = ∫ f(u, v) dv` is smooth between breaks. Here `u` breaks only where
//! `F` can lose smoothness: at the trim's corners (edge junctions from the
//! sampler, and samples that turn sharply), at its `u` extrema, at the ends of
//! segments that must stay on their chords, and where a limit crosses a `v`
//! knot. Between corners each limit is read on a monotone C¹ cubic Hermite
//! interpolant of the samples, so `F` stays smooth across the samples that are
//! no longer breaks.
//!
//! Membership and the order of the cuts stay the polygon's: every cut carries
//! its chord value and its curved value, the cuts are classified on the
//! chords exactly as the fixed rule classifies them, and the accepted spans
//! end at the curved values. The clearance certificate ([`TrimCurves`]) keeps
//! a segment on its curve only where no other segment comes within both
//! curves' deviation of it, so the curved order equals the chord order at
//! every `u`, not only at the abscissae read.
//!
//! A loop built without sampler provenance has every point a corner and every
//! segment on its chord, so it reads exactly as the fixed rule reads it.

// Negated comparisons send a NaN to the conservative branch: a corner, a
// chord, a conflict.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::f64::consts::TAU;

use remus_math::compact_sort::CompactSort;
use remus_math::fma::FusedMulAdd;
use remus_math::vec::Point2;

use super::loop_index::IntervalIndex;
use super::{FaceUv, UvLoop, UvTrim};

#[cfg(test)]
mod certificate_tests;

/// A sample whose polygon turns by more than this many radians, in the face's
/// `(u, v)` normalized to its bounding box, is a corner even when the sampler
/// reports no junction there: a second line of defence for a junction the
/// sampler cannot report.
const CORNER_TURN: f64 = 0.15;

/// Bisection steps that find where a curved limit crosses a `v` knot: the
/// interval in the segment's own parameter halves to rounding.
const KNOT_CROSSING_BISECTIONS: usize = 64;

/// The cubic Hermite basis at `t`: `(h₀₀, h₁₀, h₀₁, h₁₁)`.
fn hermite_basis(t: f64) -> (f64, f64, f64, f64) {
    let (t2, t3) = (t * t, t * t * t);
    (
        2.0 * t3 - 3.0 * t2 + 1.0,
        t3 - 2.0 * t2 + t,
        -2.0 * t3 + 3.0 * t2,
        t3 - t2,
    )
}

/// The slope at vertex `mid` of the monotone interpolant through `prev`,
/// `mid` and `next`, or `None` at a `u` extremum (the vertex then takes each
/// segment's own secant).
///
/// The nonuniform three-point slope, exact for quadratics, limited as
/// Steffen's method limits it: `sign(s₀) · min(2|s₀|, 2|s₁|, |p|)`, and 0 where
/// the adjacent secants change sign. Each cubic is then monotone between its
/// end values.
fn steffen_slope(prev: Point2, mid: Point2, next: Point2) -> Option<f64> {
    let (dx0, dx1) = (mid.x() - prev.x(), next.x() - mid.x());
    if !(dx0 * dx1 > 0.0) {
        return None;
    }
    let (s0, s1) = ((mid.y() - prev.y()) / dx0, (next.y() - mid.y()) / dx1);
    if !(s0 * s1 > 0.0) {
        return Some(0.0);
    }
    let three_point = (s0 * dx1 + s1 * dx0) / (dx0 + dx1);
    Some(s0.signum() * (2.0 * s0.abs()).min(2.0 * s1.abs()).min(three_point.abs()))
}

impl UvLoop {
    /// Record the sampler's edge junctions (indices into `points`) as the
    /// loop's corners. Without them (`junctions` empty) the loop stays
    /// unmarked: every point is a corner.
    pub(super) fn mark_junctions(&mut self, junctions: &[usize]) {
        if junctions.is_empty() || self.points.is_empty() {
            return;
        }
        let mut corners = vec![false; self.points.len()];
        for &j in junctions {
            if let Some(corner) = corners.get_mut(j) {
                *corner = true;
            }
        }
        self.corners = corners;
    }

    /// Whether point `j` (modulo the point count) is a corner.
    fn is_corner(&self, j: usize) -> bool {
        let n = self.points.len();
        n == 0 || self.corners.get(j % n).is_none_or(|corner| *corner)
    }

    /// The points before and after vertex `j` along the loop; a wrapping
    /// loop's last point leads one period on to its first.
    fn neighbours(&self, j: usize, wraps: bool) -> (Point2, Point2) {
        let n = self.points.len();
        let shift = |p: Point2, by: f64| Point2::new(p.x() + by, p.y());
        let prev = if j == 0 {
            let p = self.points[n - 1];
            if wraps { shift(p, -TAU) } else { p }
        } else {
            self.points[j - 1]
        };
        let next = if j + 1 == n {
            let p = self.points[0];
            if wraps { shift(p, TAU) } else { p }
        } else {
            self.points[j + 1]
        };
        (prev, next)
    }

    /// Whether `u` turns back at vertex `j`: a span appears or vanishes there.
    fn is_u_extremum(&self, j: usize, wraps: bool) -> bool {
        let p = self.points[j];
        let (prev, next) = self.neighbours(j, wraps);
        !((p.x() - prev.x()) * (next.x() - p.x()) > 0.0)
    }

    /// The end slopes `dv/du` of segment `i`'s monotone cubic, or `None` when
    /// the segment is a chord by construction: both ends are corners, it is
    /// vertical in `(u, v)`, it is one of a wrapping loop's end segments (the
    /// period shift there is not interpolated), or the loop has fewer than
    /// four points. A corner or a `u` extremum takes the segment's own secant.
    fn hermite_slopes(&self, i: usize, wraps: bool) -> Option<(f64, f64)> {
        let n = self.points.len();
        if self.corners.is_empty() || n < 4 || (wraps && (i == 0 || i + 2 >= n)) {
            return None;
        }
        if self.is_corner(i) && self.is_corner(i + 1) {
            return None;
        }
        let (a, b) = self.crossing_segment(i, wraps);
        let h = b.x() - a.x();
        let secant = (b.y() - a.y()) / h;
        if h == 0.0 || !secant.is_finite() {
            return None;
        }
        let point = |j: usize| self.points[j % n];
        let at_a = if self.is_corner(i) {
            secant
        } else {
            steffen_slope(point(i + n - 1), a, b).unwrap_or(secant)
        };
        let at_b = if self.is_corner(i + 1) {
            secant
        } else {
            steffen_slope(a, b, point(i + 2)).unwrap_or(secant)
        };
        (at_a.is_finite() && at_b.is_finite()).then_some((at_a, at_b))
    }

    /// [`Self::for_each_v_crossing_with`] reporting each crossing as
    /// `(chord, limit)`: the `v` where the vertical line at `u` crosses the
    /// segment's chord, and where it crosses the limit read for it (its
    /// monotone cubic when `curves` keeps one, else the chord again).
    fn for_each_curved_crossing(
        &self,
        index: Option<&IntervalIndex>,
        curves: &LoopCurves,
        u: f64,
        u_periodic: bool,
        wraps: bool,
        mut f: impl FnMut(f64, f64),
    ) {
        let n = self.points.len();
        if n < 2 {
            return;
        }
        let uq = if wraps {
            let u0 = self.points[0].x();
            let d = u - u0;
            u0 + d - TAU * (d / TAU).floor()
        } else {
            self.wrap_u(u, u_periodic)
        };
        let mut visit = |i: usize| {
            let (a, b) = self.crossing_segment(i, wraps);
            let (lo, hi) = if a.x() <= b.x() {
                (a.x(), b.x())
            } else {
                (b.x(), a.x())
            };
            if uq >= lo && uq < hi {
                let t = (uq - a.x()) / (b.x() - a.x());
                let chord = (b.y() - a.y()).fma(t, a.y());
                f(chord, curves.limit(i, a, b, t).unwrap_or(chord));
            }
        };
        match index {
            Some(index) => index.candidates(uq).iter().copied().for_each(&mut visit),
            None => (0..n).for_each(&mut visit),
        }
    }
}

/// Mark as corners the samples of `uv`'s marked loops that turn by more than
/// [`CORNER_TURN`] in the face's `(u, v)`, normalized to the box of all its
/// loops. Unmarked loops are corners throughout already.
pub(super) fn mark_turns(uv: &mut FaceUv) {
    let mut lo = (f64::INFINITY, f64::INFINITY);
    let mut hi = (f64::NEG_INFINITY, f64::NEG_INFINITY);
    let all = std::iter::once(&uv.boundary)
        .chain(&uv.pockets)
        .chain(&uv.bands);
    for p in all.flat_map(|l| &l.points) {
        lo = (lo.0.min(p.x()), lo.1.min(p.y()));
        hi = (hi.0.max(p.x()), hi.1.max(p.y()));
    }
    let extent = |a: f64, b: f64| {
        let e = b - a;
        if e.is_finite() && e > 0.0 { e } else { 1.0 }
    };
    let scale = (extent(lo.0, hi.0), extent(lo.1, hi.1));
    let mark = |l: &mut UvLoop, wraps: bool| {
        if l.corners.is_empty() {
            return;
        }
        for j in 0..l.points.len() {
            let (prev, next) = l.neighbours(j, wraps);
            let p = l.points[j];
            let (d0x, d0y) = ((p.x() - prev.x()) / scale.0, (p.y() - prev.y()) / scale.1);
            let (d1x, d1y) = ((next.x() - p.x()) / scale.0, (next.y() - p.y()) / scale.1);
            let turn = (d0x * d1y - d0y * d1x).atan2(d0x * d1x + d0y * d1y).abs();
            if !(turn <= CORNER_TURN) {
                l.corners[j] = true;
            }
        }
    };
    mark(&mut uv.boundary, false);
    for l in &mut uv.pockets {
        mark(l, false);
    }
    for l in &mut uv.bands {
        mark(l, true);
    }
}

/// One loop's limits: for each segment, the end slopes of its monotone cubic
/// when the clearance certificate keeps it curved, `None` when it is read on
/// its chord.
#[derive(Debug, Default)]
pub(super) struct LoopCurves {
    slopes: Vec<Option<(f64, f64)>>,
}

impl LoopCurves {
    /// The limit of segment `i` (from `a` to `b`) at `t`, or `None` when it
    /// is read on its chord.
    pub(super) fn limit(&self, i: usize, a: Point2, b: Point2, t: f64) -> Option<f64> {
        let (ma, mb) = (*self.slopes.get(i)?)?;
        let h = b.x() - a.x();
        let (h00, h10, h01, h11) = hermite_basis(t);
        Some(h00 * a.y() + h10 * h * ma + h01 * b.y() + h11 * h * mb)
    }

    /// Whether segment `i` (modulo the count) is read on its chord.
    pub(super) fn is_chord(&self, i: usize) -> bool {
        let n = self.slopes.len();
        n == 0 || self.slopes[i % n].is_none()
    }
}

/// One segment as the clearance certificate sees it.
#[derive(Debug, Clone, Copy)]
struct Segment {
    /// `(loop, index)` into the trim's loops in [`TrimCurves::loops`] order.
    owner: (usize, usize),
    a: Point2,
    b: Point2,
    /// The chord's slope `dv/du`.
    secant: f64,
    /// The larger of the cubic's end-slope departures from `secant`.
    departure: f64,
    /// How far the cubic can stand off its chord: `|h| · departure / 4`.
    deviation: f64,
}

impl Segment {
    /// The chord's `v` at `u`.
    fn chord_at(&self, u: f64) -> f64 {
        self.a.y() + (self.b.y() - self.a.y()) * (u - self.a.x()) / (self.b.x() - self.a.x())
    }

    fn shifted(mut self, by: f64) -> Self {
        self.a = Point2::new(self.a.x() + by, self.a.y());
        self.b = Point2::new(self.b.x() + by, self.b.y());
        self
    }

    fn u_extent(&self) -> (f64, f64) {
        (self.a.x().min(self.b.x()), self.a.x().max(self.b.x()))
    }
}

/// A trim's limits, loop for loop: which segments are read on their monotone
/// cubics, proven to keep the chords' order everywhere, and which on their
/// chords.
#[derive(Debug, Default)]
pub(super) struct TrimCurves {
    pub(super) outer: LoopCurves,
    pub(super) pockets: Vec<LoopCurves>,
    pub(super) bands: Vec<LoopCurves>,
}

impl TrimCurves {
    /// The certified limits of `trim`'s loops.
    ///
    /// A curved segment of `u` length `h` stays within `d = |h| · M / 4` of
    /// its chord, `M` the larger of its end slopes' departures from the
    /// secant: the cubic's departure is
    /// `h · (t(1 − t)² (m₀ − s) − t²(1 − t)(m₁ − s))`, whose weights sum to
    /// `t(1 − t) ≤ 1/4`. A segment keeps its cubic only if, over every `u`
    /// interval it shares with another segment (of any loop, at every period
    /// shift), the two chords keep one sign apart and their least gap exceeds
    /// both deviations plus `64 ε` times the largest `|v|`. Two segments that
    /// share a vertex and overlap in `u` (a `u` extremum) compare instead the
    /// difference of their secants with the sum of their departures, since
    /// both the gap and each deviation grow linearly from the shared vertex.
    /// A segment that fails either test is read on its chord; its ends then
    /// become breaks ([`UvTrim::smooth_u_breaks`]).
    ///
    /// A trim holding a non-finite point keeps every segment on its chord.
    pub(super) fn certify(trim: &UvTrim<'_>) -> Self {
        let loops = trim.loops();
        let finite = loops
            .iter()
            .flat_map(|(l, _)| &l.points)
            .all(|p| p.x().is_finite() && p.y().is_finite());
        let mut slopes: Vec<Vec<Option<(f64, f64)>>> = loops
            .iter()
            .map(|&(l, wraps)| {
                (0..l.points.len())
                    .map(|i| {
                        if finite {
                            l.hermite_slopes(i, wraps)
                        } else {
                            None
                        }
                    })
                    .collect()
            })
            .collect();
        if finite {
            let failed = conflicts(&loops, &slopes, trim.u_periodic);
            for (owner_loop, index) in failed {
                slopes[owner_loop][index] = None;
            }
        }
        let mut slopes = slopes.into_iter().map(|slopes| LoopCurves { slopes });
        let outer = if trim.outer.is_some() {
            slopes.next().unwrap_or_default()
        } else {
            LoopCurves::default()
        };
        let pockets = slopes.by_ref().take(trim.pockets.len()).collect();
        let bands = slopes.collect();
        Self {
            outer,
            pockets,
            bands,
        }
    }
}

/// The segments that fail the clearance certificate, as `(loop, index)`.
///
/// A sweep over the segments' `u` extents (with copies a period either side
/// on a periodic axis), so the work is `O(n log n + k)` for `k` overlapping
/// pairs.
fn conflicts(
    loops: &[(&UvLoop, bool)],
    slopes: &[Vec<Option<(f64, f64)>>],
    u_periodic: bool,
) -> Vec<(usize, usize)> {
    let (segments, margin, reach) = certificate_segments(loops, slopes, u_periodic);
    // A copy a period away meets an unshifted segment only when the
    // segments span more than a period: otherwise every copy starts past
    // every unshifted end (or ends before every start), rounding included,
    // since the copies' ends are those same sums. Copies of one shift only
    // repeat the unshifted pairs.
    let (u_lo, u_hi) = segments
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), s| {
            let (a, b) = s.u_extent();
            (lo.min(a), hi.max(b))
        });
    let gap = 4.0 * reach;
    let shifts: &[f64] = if u_periodic && !(u_lo + TAU >= u_hi + gap && u_hi - TAU <= u_lo - gap) {
        &[0.0, TAU, -TAU]
    } else {
        &[0.0]
    };
    let entries = entries_by_start(&segments, shifts);
    let mut failed = vec![false; segments.len()];
    let mut active: Vec<(usize, f64)> = Vec::new();
    for &(k, shift) in &entries {
        let p = segments[k].shifted(shift);
        let lo = p.u_extent().0;
        active.retain(|&(q, q_shift)| segments[q].u_extent().1 + q_shift + gap > lo);
        for &(q, q_shift) in &active {
            // Copies two periods apart, and a segment against its own copy,
            // never meet.
            if q == k || (q_shift - shift).abs() > TAU * 1.5 {
                continue;
            }
            let q_seg = segments[q].shifted(q_shift);
            let same_shift = q_shift.to_bits() == shift.to_bits();
            if pair_conflicts(loops, &p, &q_seg, same_shift, reach, margin) {
                failed[k] = true;
                failed[q] = true;
            }
        }
        active.push((k, shift));
    }
    segments
        .iter()
        .zip(failed)
        .filter_map(|(segment, failed)| failed.then_some(segment.owner))
        .collect()
}

/// Every segment the certificate compares (each crossed in `u`), with the
/// margin it allows for rounding in `v` and the reach in `u` (see
/// [`pair_conflicts`]).
fn certificate_segments(
    loops: &[(&UvLoop, bool)],
    slopes: &[Vec<Option<(f64, f64)>>],
    u_periodic: bool,
) -> (Vec<Segment>, f64, f64) {
    let mut segments = Vec::new();
    let mut v_max = 0.0_f64;
    let mut u_max = 0.0_f64;
    // A loop reads a row's `u` through its own period window: a band from
    // its first sample, any other loop from half a period below its centre.
    // Two windows whose starts lie periods apart read one row periods apart
    // too, so each loop's segments move by the whole periods that bring its
    // window within half a period of the first loop's: any two loops then
    // read one row at most a period apart, as the copies compare.
    let window = |l: &UvLoop, wraps: bool| {
        if wraps {
            l.points[0].x()
        } else {
            l.u_center - std::f64::consts::PI
        }
    };
    let anchor = loops
        .iter()
        .find(|(l, _)| l.points.len() >= 2)
        .map(|&(l, wraps)| window(l, wraps));
    for (li, &(l, wraps)) in loops.iter().enumerate() {
        if l.points.len() < 2 {
            continue;
        }
        let periods = match anchor {
            Some(anchor) if u_periodic => ((window(l, wraps) - anchor) / TAU).round(),
            _ => 0.0,
        };
        for i in 0..l.points.len() {
            let (a, b) = l.crossing_segment(i, wraps);
            u_max = u_max.max(a.x().abs()).max(b.x().abs());
            v_max = v_max.max(a.y().abs()).max(b.y().abs());
            // The segment's shape, read where the loop reads it.
            let h = b.x() - a.x();
            if h == 0.0 {
                // Never crossed (each segment is half-open in `u`).
                continue;
            }
            let secant = (b.y() - a.y()) / h;
            let departure =
                slopes[li][i].map_or(0.0, |(ma, mb)| (ma - secant).abs().max((mb - secant).abs()));
            // Moved by whole periods, a segment shorter than the rounding
            // there collapses to one `u`: its chord then reads `NaN`, which
            // [`conflict`] takes as a conflict with any segment it meets.
            let (a, b) = if periods == 0.0 {
                (a, b)
            } else {
                (
                    Point2::new(TAU.fma(-periods, a.x()), a.y()),
                    Point2::new(TAU.fma(-periods, b.x()), b.y()),
                )
            };
            segments.push(Segment {
                owner: (li, i),
                a,
                b,
                secant,
                departure,
                deviation: h.abs() * departure / 4.0,
            });
        }
    }
    // Each loop brings a row's `u` into its own period window, rounding
    // a few times at the magnitude of the window's centre, the row's `u`
    // and a period, and its segments moved by whole periods round once at
    // their own magnitude: two loops may read one row up to this far apart.
    let u_max = segments
        .iter()
        .fold(u_max, |m, s| m.max(s.a.x().abs()).max(s.b.x().abs()));
    let reach = if u_periodic {
        16.0 * f64::EPSILON * (2.0 * u_max + 2.0 * TAU)
    } else {
        0.0
    };
    (segments, 64.0 * f64::EPSILON * v_max.max(1.0), reach)
}

/// Every `(segment, shift)` copy ordered by the start of its `u` extent.
///
/// The segments are sorted once by start, and the copies merged: adding one
/// shift to every start keeps their order (rounding is monotone), so each
/// copy is already sorted. Copies with equal starts may come in any order;
/// [`conflicts`] compares every overlapping pair whatever the order.
fn entries_by_start(segments: &[Segment], shifts: &[f64]) -> Vec<(usize, f64)> {
    let mut base: Vec<(f64, usize)> = segments
        .iter()
        .enumerate()
        .map(|(k, segment)| (segment.u_extent().0, k))
        .collect();
    // hot: once per sampled trim read, over every segment; the comparator
    // sort was most of a helical gear's certification. Keys are distinct
    // (the index breaks ties), so the unstable sort's order is determined.
    #[allow(clippy::disallowed_methods)]
    base.sort_unstable_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
    let mut entries = Vec::with_capacity(base.len() * shifts.len());
    let mut cursors = vec![0_usize; shifts.len()];
    loop {
        let mut best: Option<(usize, f64)> = None;
        for (j, &shift) in shifts.iter().enumerate() {
            if let Some(&(start, _)) = base.get(cursors[j]) {
                let key = start + shift;
                if best.is_none_or(|(_, b)| key.total_cmp(&b).is_lt()) {
                    best = Some((j, key));
                }
            }
        }
        let Some((j, _)) = best else {
            break;
        };
        entries.push((base[cursors[j]].1, shifts[j]));
        cursors[j] += 1;
    }
    entries
}

/// Whether two segment copies could swap order once each is read on its
/// cubic.
///
/// A loop reads a row's `u` through its own period window, so segments of
/// two loops may be read up to `reach` apart in `u` (a band reads a row
/// near `0` at `-3 + (u + 3)`, a pocket there at `u` itself): their
/// extents reach that much further, and their gap must also clear what
/// their chords move over it. Segments of one loop are read at one `u`.
fn pair_conflicts(
    loops: &[(&UvLoop, bool)],
    p: &Segment,
    q: &Segment,
    same_shift: bool,
    reach: f64,
    margin: f64,
) -> bool {
    if p.deviation == 0.0 && q.deviation == 0.0 {
        return false;
    }
    let ((p_lo, p_hi), (q_lo, q_hi)) = (p.u_extent(), q.u_extent());
    // A segment moved by whole periods onto one `u` (see
    // `certificate_segments`) is compared over the reach too, as one of
    // another loop is.
    let collapsed = !(p_hi > p_lo && q_hi > q_lo);
    let (overlap, margin) = if (p.owner.0 == q.owner.0 && !collapsed) || reach == 0.0 {
        ((p_lo.max(q_lo), p_hi.min(q_hi)), margin)
    } else {
        let drift = reach * (p.secant.abs() + q.secant.abs());
        (
            (p_lo.max(q_lo) - reach, p_hi.min(q_hi) + reach),
            margin + drift,
        )
    };
    if overlap.1 <= overlap.0 {
        return false;
    }
    conflict(loops, p, q, same_shift, overlap, margin)
}

/// Whether two segments overlapping in `u` over `overlap` could swap order
/// once each is read on its cubic.
fn conflict(
    loops: &[(&UvLoop, bool)],
    p: &Segment,
    q: &Segment,
    unshifted: bool,
    overlap: (f64, f64),
    margin: f64,
) -> bool {
    let ((lp, ip), (lq, iq)) = (p.owner, q.owner);
    let n = loops[lp].0.points.len();
    let adjacent = unshifted && lp == lq && ((ip + 1) % n == iq || (iq + 1) % n == ip);
    if adjacent {
        let slack = (64.0 * f64::EPSILON * (p.secant.abs() + q.secant.abs())).max(1e-12);
        return !((p.secant - q.secant).abs() > p.departure + q.departure + slack);
    }
    let d0 = p.chord_at(overlap.0) - q.chord_at(overlap.0);
    let d1 = p.chord_at(overlap.1) - q.chord_at(overlap.1);
    !(d0 * d1 > 0.0 && d0.abs().min(d1.abs()) > p.deviation + q.deviation + margin)
}

impl UvTrim<'_> {
    /// Every loop of the trim, with whether it wraps the period: the outer
    /// boundary, the pockets, then the bands.
    fn loops(&self) -> Vec<(&UvLoop, bool)> {
        self.outer
            .into_iter()
            .chain(self.pockets)
            .map(|l| (l, false))
            .chain(self.bands.iter().map(|l| (l, true)))
            .collect()
    }

    /// The trim's limits, certified on first use.
    pub(super) fn curves(&self) -> &TrimCurves {
        self.curves.get_or_init(|| TrimCurves::certify(self))
    }

    /// The spans every reading of a sampled trim integrates: those of
    /// [`Self::v_spans_curved_into`], so faces on both sides of a sampled
    /// edge read it on the same limit. A face reading its edge on its limit
    /// while its neighbour reads the chord leaves the neighbour's chord error
    /// in a solid's volume, which both chords used to cancel (a throated worm
    /// wheel read 2.9e-6 off with only the error-controlled rule curved).
    /// Unmarked loops read their chords bit for bit. `pairs` is scratch.
    pub(super) fn v_spans_limits_into(
        &self,
        u: f64,
        v_range: (f64, f64),
        pairs: &mut Vec<(f64, f64)>,
        spans: &mut Vec<(f64, f64)>,
    ) {
        #[cfg(test)]
        if super::CHORD_LIMITS_ONLY.get() {
            self.v_spans_into(u, v_range, &mut Vec::new(), spans);
            return;
        }
        self.v_spans_curved_into(u, v_range, pairs, spans);
    }

    /// [`Self::v_spans_into`] with each span ending at the limits the trim
    /// reads (RFC 0011 §3.2): the cuts are sorted and classified on their
    /// chord values exactly as the fixed rule classifies them, and each
    /// accepted span runs between its cuts' curved values. `pairs` is
    /// scratch.
    pub(super) fn v_spans_curved_into(
        &self,
        u: f64,
        v_range: (f64, f64),
        pairs: &mut Vec<(f64, f64)>,
        spans: &mut Vec<(f64, f64)>,
    ) {
        let (v0, v1) = if v_range.0 <= v_range.1 {
            v_range
        } else {
            (v_range.1, v_range.0)
        };
        let curves = self.curves();
        pairs.clear();
        pairs.extend([(v0, v0), (v1, v1)]);
        if let Some(outer) = self.outer {
            outer.for_each_curved_crossing(
                self.index.outer.crossing_u.as_ref(),
                &curves.outer,
                u,
                self.u_periodic,
                false,
                |c, k| pairs.push((c, k)),
            );
        }
        for ((hole, index), hole_curves) in self
            .pockets
            .iter()
            .zip(&self.index.pockets)
            .zip(&curves.pockets)
        {
            hole.for_each_curved_crossing(
                index.crossing_u.as_ref(),
                hole_curves,
                u,
                self.u_periodic,
                false,
                |c, k| pairs.push((c, k)),
            );
        }
        for ((band, index), band_curves) in
            self.bands.iter().zip(&self.index.bands).zip(&curves.bands)
        {
            band.for_each_curved_crossing(
                index.crossing_u.as_ref(),
                band_curves,
                u,
                self.u_periodic,
                true,
                |c, k| pairs.push((c, k)),
            );
        }
        pairs.retain(|c| c.0.is_finite() && c.0 >= v0 && c.0 <= v1);
        for c in pairs.iter_mut() {
            c.1 = c.1.clamp(v0, v1);
        }
        // hot: every row of every sampled trim's reading (the chord path's
        // `v_spans_into` sort, as hot); `compact_sort_by` took a fifth of a
        // helical gear's cylinder face reading. The std stable sort orders
        // exactly as `compact_sort_by` does.
        #[allow(clippy::disallowed_methods)]
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));

        // The fixed rule's merge width, on the chord values that decide
        // membership.
        let eps = (v1 - v0).abs() * 1e-12;
        spans.clear();
        // The chord where the last accepted span ends: spans join where the
        // fixed rule would join them.
        let mut chord_end = f64::NAN;
        for w in pairs.windows(2) {
            let ((a, limit_a), (b, limit_b)) = (w[0], w[1]);
            if b - a <= eps || !self.accepts(u, f64::midpoint(a, b)) {
                continue;
            }
            match spans.last_mut() {
                Some(last) if (a - chord_end).abs() <= eps => last.1 = limit_b,
                _ => spans.push((limit_a, limit_b)),
            }
            chord_end = b;
        }
    }

    /// The `u` breaks of the error-controlled rule inside `u_range`, sorted
    /// and distinct, ends included, or `None` once there would be more than
    /// `limit` of them (RFC 0011 §3.1):
    ///
    /// - the interior `u` knots;
    /// - every trim vertex that is a corner, ends a segment read on its
    ///   chord, or is a `u` extremum of its loop;
    /// - every `u` where a limit crosses an interior `v` knot, read on the
    ///   limit integrated. A crossing at a segment's end counts: a vertex
    ///   that is no break may lie exactly on a knot.
    pub(super) fn smooth_u_breaks(
        &self,
        u_range: (f64, f64),
        knots_u: &[f64],
        v_knots: &[f64],
        limit: usize,
    ) -> Option<Vec<f64>> {
        let (lo, hi) = u_range;
        let shifts: &[f64] = if self.u_periodic {
            &[0.0, TAU, -TAU]
        } else {
            &[0.0]
        };
        let mut breaks = vec![lo, hi];
        breaks.extend_from_slice(knots_u);
        let push = |breaks: &mut Vec<f64>, u: f64| -> Option<()> {
            for &shift in shifts {
                if u + shift > lo && u + shift < hi {
                    if breaks.len() >= limit {
                        return None;
                    }
                    breaks.push(u + shift);
                }
            }
            Some(())
        };
        let curves = self.curves();
        let loop_curves = std::iter::once(&curves.outer)
            .filter(|_| self.outer.is_some())
            .chain(&curves.pockets)
            .chain(&curves.bands);
        for ((l, wraps), lc) in self.loops().into_iter().zip(loop_curves) {
            let n = l.points.len();
            for j in 0..n {
                let is_break = l.is_corner(j)
                    || lc.is_chord(j)
                    || lc.is_chord(j + n - 1)
                    || l.is_u_extremum(j, wraps);
                if is_break {
                    push(&mut breaks, l.points[j].x())?;
                }
            }
            if n < 2 {
                continue;
            }
            for i in 0..n {
                let (a, b) = l.crossing_segment(i, wraps);
                // A horizontal segment crosses no knot it does not lie on,
                // and one it lies on is no kink.
                #[allow(clippy::float_cmp)]
                if b.y() == a.y() {
                    continue;
                }
                let (v_lo, v_hi) = (a.y().min(b.y()), a.y().max(b.y()));
                let first = v_knots.partition_point(|&k| k < v_lo);
                let last = v_knots.partition_point(|&k| k <= v_hi);
                for &k in v_knots.get(first..last).unwrap_or(&[]) {
                    // A knot at a segment's end is crossed at that vertex,
                    // exactly.
                    #[allow(clippy::float_cmp)]
                    if k == a.y() || k == b.y() {
                        push(&mut breaks, if k == a.y() { a.x() } else { b.x() })?;
                        continue;
                    }
                    let t = if lc.is_chord(i) {
                        (k - a.y()) / (b.y() - a.y())
                    } else {
                        // The cubic is monotone between its end values, so
                        // it crosses `k` once, where the chord does not.
                        let rising = b.y() > a.y();
                        let (mut t0, mut t1) = (0.0_f64, 1.0_f64);
                        for _ in 0..KNOT_CROSSING_BISECTIONS {
                            let tm = 0.5 * (t0 + t1);
                            let vm = lc.limit(i, a, b, tm).unwrap_or(k);
                            if (vm < k) == rising {
                                t0 = tm;
                            } else {
                                t1 = tm;
                            }
                        }
                        0.5 * (t0 + t1)
                    };
                    push(&mut breaks, (b.x() - a.x()).fma(t, a.x()))?;
                }
            }
        }
        breaks.compact_sort_by(f64::total_cmp);
        breaks.dedup();
        Some(breaks)
    }
}
