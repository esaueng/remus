//! Deterministic work counters for the point-classification hot path (PERF-Q01)
//! and for face integration.
//!
//! These count the *preparation work* of ray-cast point classification — the
//! per-ray face-bound collection, BVH construction, and per-face trim-polygon
//! builds that [`crate::classify::PreparedSolid`] performs once per solid
//! instead of once per ray. A test can therefore assert the preparation
//! reduction deterministically: classifying `n` points through the one-shot
//! path bumps `bvh_builds` once per ray (two to three per point, plus
//! perturbed recovery rays), while the prepared path bumps it exactly once.
//!
//! The counters are gated behind the `perf-counters` feature. With the feature
//! off (every normal and release build) the `bump_*` calls are empty `#[inline]`
//! functions that compile to nothing, so the instrumented paths pay zero cost.
//! The reuse guard enables the feature only for its own test build.
//!
//! Classification runs synchronously within one caller thread. Thread-local
//! counters keep the feature deterministic when the Rust test harness runs
//! unrelated classification tests concurrently with the reuse guard.

#[cfg(feature = "perf-counters")]
use std::cell::Cell;

#[cfg(feature = "perf-counters")]
std::thread_local! {
    static CLASSIFY_BVH_BUILDS: Cell<u64> = const { Cell::new(0) };
    static CLASSIFY_FACE_AABB_EVALS: Cell<u64> = const { Cell::new(0) };
    static CLASSIFY_TRIM_BUILDS: Cell<u64> = const { Cell::new(0) };
}

#[cfg(feature = "perf-counters")]
fn increment(counter: &'static std::thread::LocalKey<Cell<u64>>) {
    counter.with(|value| value.set(value.get().saturating_add(1)));
}

/// Count one BVH construction over the solid's face bounds, whether built
/// per-ray by the one-shot path or once per solid by the prepared path.
/// Crate-internal: only `reset`/`snapshot` cross the crate boundary (for the
/// reuse guard).
#[inline]
pub(crate) fn bump_classify_bvh_build() {
    #[cfg(feature = "perf-counters")]
    increment(&CLASSIFY_BVH_BUILDS);
}

/// Count one face-bound evaluation feeding a classification BVH (one face's
/// `face_aabb`, including faces whose bounds fail and are pruned, exactly as
/// the one-shot filter sees them). Crate-internal, like
/// `bump_classify_bvh_build`.
#[inline]
pub(crate) fn bump_classify_face_aabb_eval() {
    #[cfg(feature = "perf-counters")]
    increment(&CLASSIFY_FACE_AABB_EVALS);
}

/// Count one per-face trim-polygon build (outer wire plus inner wires) backing
/// the boundary and crossing containment tests. The one-shot path builds one
/// per candidate face per ray; the prepared path builds one per face per
/// solid. Crate-internal, like `bump_classify_bvh_build`.
#[inline]
pub(crate) fn bump_classify_trim_build() {
    #[cfg(feature = "perf-counters")]
    increment(&CLASSIFY_TRIM_BUILDS);
}

#[cfg(feature = "perf-counters")]
std::thread_local! {
    static PLANAR_FACE_INTEGRATIONS: Cell<u64> = const { Cell::new(0) };
    static KNOT_ALIGNED_PREFLIGHTS: Cell<u64> = const { Cell::new(0) };
    static KNOT_ALIGNED_LINES: Cell<u64> = const { Cell::new(0) };
    static ERROR_CONTROLLED_FACES: Cell<u64> = const { Cell::new(0) };
    static ERROR_CONTROLLED_FALLBACKS: Cell<u64> = const { Cell::new(0) };
    static ERROR_CONTROLLED_SPLITS: Cell<u64> = const { Cell::new(0) };
}

/// Count one planar face integration (the exact boundary integral or its
/// polygon fallback), whatever Gauss order the request named.
#[inline]
pub(crate) fn bump_planar_face_integration() {
    #[cfg(feature = "perf-counters")]
    increment(&PLANAR_FACE_INTEGRATIONS);
}

/// Count one counting-only pass of the knot-aligned NURBS rule: the walk
/// over every abscissa's trim spans that only decides its work refusal.
#[inline]
pub(crate) fn bump_knot_aligned_preflight() {
    #[cfg(feature = "perf-counters")]
    increment(&KNOT_ALIGNED_PREFLIGHTS);
}

/// Count the Gauss lines (one `v` cell at one `u` abscissa) one knot-aligned
/// integration evaluated.
#[inline]
pub(crate) fn add_knot_aligned_lines(lines: usize) {
    #[cfg(feature = "perf-counters")]
    KNOT_ALIGNED_LINES.with(|value| value.set(value.get().saturating_add(lines as u64)));
    #[cfg(not(feature = "perf-counters"))]
    let _ = lines;
}

/// Count one face read by the error-controlled knot-aligned rule (RFC 0011),
/// whether it converged or fell back, and the cell bisections it took.
#[inline]
pub(crate) fn add_error_controlled_face(fell_back: bool, splits: usize) {
    #[cfg(feature = "perf-counters")]
    {
        increment(&ERROR_CONTROLLED_FACES);
        if fell_back {
            increment(&ERROR_CONTROLLED_FALLBACKS);
        }
        ERROR_CONTROLLED_SPLITS.with(|value| value.set(value.get().saturating_add(splits as u64)));
    }
    #[cfg(not(feature = "perf-counters"))]
    let _ = (fell_back, splits);
}

/// Face-integration work since the last [`reset_integration`]. Only
/// available with `perf-counters`.
#[cfg(feature = "perf-counters")]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct IntegrationSnapshot {
    /// Planar face integrations.
    pub planar_faces: u64,
    /// Counting-only passes of the knot-aligned NURBS rule.
    pub knot_aligned_preflights: u64,
    /// Gauss lines the knot-aligned NURBS rule evaluated, the
    /// error-controlled attempt's and any fallback's together.
    pub knot_aligned_lines: u64,
    /// Faces the error-controlled knot-aligned rule attempted.
    pub error_controlled_faces: u64,
    /// Of those, faces that reached a cap and were read by the fixed rule.
    pub error_controlled_fallbacks: u64,
    /// Cell bisections the error-controlled rule took.
    pub error_controlled_splits: u64,
}

/// Reset the face-integration counters. Only available with `perf-counters`.
#[cfg(feature = "perf-counters")]
pub fn reset_integration() {
    PLANAR_FACE_INTEGRATIONS.set(0);
    KNOT_ALIGNED_PREFLIGHTS.set(0);
    KNOT_ALIGNED_LINES.set(0);
    ERROR_CONTROLLED_FACES.set(0);
    ERROR_CONTROLLED_FALLBACKS.set(0);
    ERROR_CONTROLLED_SPLITS.set(0);
}

/// Every face-integration counter since the last [`reset_integration`]. Only
/// available with `perf-counters`.
#[cfg(feature = "perf-counters")]
#[must_use]
pub fn integration_snapshot() -> IntegrationSnapshot {
    IntegrationSnapshot {
        planar_faces: PLANAR_FACE_INTEGRATIONS.get(),
        knot_aligned_preflights: KNOT_ALIGNED_PREFLIGHTS.get(),
        knot_aligned_lines: KNOT_ALIGNED_LINES.get(),
        error_controlled_faces: ERROR_CONTROLLED_FACES.get(),
        error_controlled_fallbacks: ERROR_CONTROLLED_FALLBACKS.get(),
        error_controlled_splits: ERROR_CONTROLLED_SPLITS.get(),
    }
}

/// A snapshot of every classification work counter since the last [`reset`].
/// Only available with `perf-counters`.
#[cfg(feature = "perf-counters")]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PerfSnapshot {
    /// BVH constructions over the solid's face bounds.
    pub bvh_builds: u64,
    /// Face-bound evaluations feeding those BVHs.
    pub face_aabb_evals: u64,
    /// Per-face trim-polygon builds.
    pub trim_builds: u64,
}

/// Reset all counters to zero. Only available with `perf-counters`.
#[cfg(feature = "perf-counters")]
pub fn reset() {
    CLASSIFY_BVH_BUILDS.set(0);
    CLASSIFY_FACE_AABB_EVALS.set(0);
    CLASSIFY_TRIM_BUILDS.set(0);
}

/// Every classification work counter since the last [`reset`]. Only available
/// with `perf-counters`.
#[cfg(feature = "perf-counters")]
#[must_use]
pub fn snapshot() -> PerfSnapshot {
    PerfSnapshot {
        bvh_builds: CLASSIFY_BVH_BUILDS.get(),
        face_aabb_evals: CLASSIFY_FACE_AABB_EVALS.get(),
        trim_builds: CLASSIFY_TRIM_BUILDS.get(),
    }
}

#[cfg(all(test, feature = "perf-counters"))]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;

    #[test]
    fn counters_are_isolated_between_test_threads() {
        reset();
        bump_classify_bvh_build();

        let worker = std::thread::spawn(|| {
            reset();
            bump_classify_bvh_build();
            bump_classify_bvh_build();
            snapshot().bvh_builds
        });

        assert_eq!(worker.join().expect("worker counter test panicked"), 2);
        assert_eq!(snapshot().bvh_builds, 1);
    }
}

#[cfg(feature = "perf-counters")]
std::thread_local! {
    static NURBS_TRIM_PROJECTIONS: Cell<u64> = const { Cell::new(0) };
}

/// Count one boundary-sample projection onto a NURBS carrier by the trimmed
/// rule's projector, whether the rule or the seam certificate
/// (`nurbs_trim_steps_across_period`) asked for it.
#[inline]
pub(crate) fn bump_nurbs_trim_projection() {
    #[cfg(feature = "perf-counters")]
    increment(&NURBS_TRIM_PROJECTIONS);
}

/// The NURBS trim projections since the last call, resetting the count.
/// Only available with `perf-counters`.
#[cfg(feature = "perf-counters")]
#[must_use]
pub fn take_nurbs_trim_projections() -> u64 {
    NURBS_TRIM_PROJECTIONS.replace(0)
}

#[cfg(feature = "perf-counters")]
std::thread_local! {
    static SHELL_SIDE_STEPS: Cell<u64> = const { Cell::new(0) };
}

/// Count the faces and edge uses read to tell which side of its loops a face
/// lies on ([`crate::classify::shell_winds_left_in`]), lookups made ready for
/// later faces included.
#[inline]
pub(crate) fn add_shell_side_steps(steps: usize) {
    #[cfg(feature = "perf-counters")]
    SHELL_SIDE_STEPS.with(|value| value.set(value.get().saturating_add(steps as u64)));
    #[cfg(not(feature = "perf-counters"))]
    let _ = steps;
}

/// The steps taken to tell faces' sides since the last call, resetting the
/// count. Only available with `perf-counters`.
#[cfg(feature = "perf-counters")]
#[must_use]
pub fn take_shell_side_steps() -> u64 {
    SHELL_SIDE_STEPS.replace(0)
}
