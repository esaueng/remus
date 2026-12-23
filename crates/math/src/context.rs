//! Operation context: explicit tolerance and resource budgets for modeling
//! operations.
//!
//! [`OperationContext`] is the carrier for policy that algorithms previously
//! hard-coded: comparison tolerances and work budgets. Passing it explicitly
//! makes numeric and resource behavior a caller-visible contract instead of a
//! scattering of module-local constants, and gives every budget one place to
//! be observed and tuned.
//!
//! The context is introduced incrementally (see
//! `docs/design/rfc-0001-operation-context.md`). The default context
//! reproduces the exact constants the integrated algorithms used before it
//! existed, so `*_with_context` entry points called with
//! [`OperationContext::new`] behave identically to their legacy counterparts.
//!
//! Both structs are `#[non_exhaustive]`: construct them with
//! [`OperationContext::new`] and adjust fields through the `with_*` builders,
//! so future policy fields (fallback policy, cancellation, diagnostics) can
//! be added without breaking callers.

use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};

mod cache;

pub use cache::CacheScope;

use crate::MathError;
use crate::tolerance::Tolerance;

/// A cooperative cancellation signal shared between an operation and its
/// caller.
///
/// Cancellation is monotonic: once requested, every clone observes it. Long
/// running algorithms poll the token only at documented safe points, so a
/// cancellation never exposes partially-mutated topology.
#[derive(Clone, Debug)]
pub struct CancellationToken {
    cancelled: Arc<AtomicBool>,
}

impl CancellationToken {
    /// Creates an uncancelled token.
    #[must_use]
    pub fn new() -> Self {
        Self {
            cancelled: Arc::new(AtomicBool::new(false)),
        }
    }

    /// Requests cancellation. The request cannot be reset.
    pub fn cancel(&self) {
        self.cancelled.store(true, Ordering::Release);
    }

    /// Whether cancellation has been requested.
    #[must_use]
    pub fn is_cancelled(&self) -> bool {
        self.cancelled.load(Ordering::Acquire)
    }
}

impl Default for CancellationToken {
    fn default() -> Self {
        Self::new()
    }
}

impl PartialEq for CancellationToken {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.cancelled, &other.cancelled)
    }
}

impl Eq for CancellationToken {}

/// The historical mesh-fallback deflection, used as the default
/// approximation budget so the default context reproduces legacy behavior.
pub const DEFAULT_APPROXIMATION_BUDGET: f64 = 0.1;

/// What an operation may do when its exact pipeline cannot produce the
/// result (kernel operation contract; RFC 0001 migration queue item 5).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FallbackPolicy {
    /// Any representation-degrading path fails with a typed error instead
    /// of running. Nothing approximate is ever returned.
    ExactOnly,
    /// Approximation is permitted within the given error budget (model
    /// units; for the mesh boolean this is the tessellation deflection).
    /// The result must disclose that a fallback ran.
    AllowApproximate {
        /// Maximum permitted approximation error, in model units.
        budget: f64,
    },
    /// Skip exact attempts and go straight to the approximate path (bulk
    /// and preview use). Results are still validated and still disclose
    /// their quality.
    ApproximateOnly {
        /// Maximum permitted approximation error, in model units.
        budget: f64,
    },
}

impl FallbackPolicy {
    /// The approximation budget, when the policy permits approximation.
    #[must_use]
    pub const fn budget(self) -> Option<f64> {
        match self {
            Self::ExactOnly => None,
            Self::AllowApproximate { budget } | Self::ApproximateOnly { budget } => Some(budget),
        }
    }
}

/// Hard work budgets for iterative and exploratory algorithms.
///
/// Every field is an upper bound the algorithm must respect; exhausting a
/// budget terminates the work bounded, it never loops on. Defaults reproduce
/// the constants used by the surface-surface intersection path before
/// budgets were threaded through it, plus a bounded vertex-pair search.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct WorkBudgets {
    /// Maximum candidate vertex-vertex comparisons across all overlapping source
    /// pairs in one GFA pave-filling pass or one global maximum-distance query.
    /// Default: 1,000,000.
    pub vertex_pairs: usize,
    /// Maximum marching steps per traced direction of one intersection
    /// curve.
    pub march_steps: usize,
    /// Maximum pending seeds in the branch-aware marcher's work queue.
    pub queue_size: usize,
    /// Maximum traced curve segments before branch exploration stops.
    pub segments: usize,
    /// Maximum branch points detected per march direction.
    pub branches_per_direction: usize,
    /// Maximum coupled Newton iterations for one NURBS surface-surface
    /// intersection refinement.
    pub newton_iterations: usize,
    /// Maximum recursive subdivision depth while finding NURBS
    /// surface-surface intersection seeds.
    pub subdivision_depth: usize,
    /// Maximum walker step attempts across every engine attempt of one
    /// blend operation (fillet or chamfer cascade). Default: unbounded, the
    /// behavior before blends answered to a context.
    pub blend_walk_steps: usize,
}

impl WorkBudgets {
    /// Default budgets; the SSI fields retain their pre-context constants.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            vertex_pairs: 1_000_000,
            march_steps: 200,
            queue_size: 100,
            segments: 50,
            branches_per_direction: 10,
            newton_iterations: 20,
            subdivision_depth: 6,
            blend_walk_steps: usize::MAX,
        }
    }

    /// Returns budgets with the given total vertex-pair comparison cap.
    #[must_use]
    pub const fn with_vertex_pairs(mut self, value: usize) -> Self {
        self.vertex_pairs = value;
        self
    }

    /// Returns budgets with the given marching-step cap.
    #[must_use]
    pub const fn with_march_steps(mut self, value: usize) -> Self {
        self.march_steps = value;
        self
    }

    /// Returns budgets with the given work-queue cap.
    #[must_use]
    pub const fn with_queue_size(mut self, value: usize) -> Self {
        self.queue_size = value;
        self
    }

    /// Returns budgets with the given traced-segment cap.
    #[must_use]
    pub const fn with_segments(mut self, value: usize) -> Self {
        self.segments = value;
        self
    }

    /// Returns budgets with the given per-direction branch cap.
    #[must_use]
    pub const fn with_branches_per_direction(mut self, value: usize) -> Self {
        self.branches_per_direction = value;
        self
    }

    /// Returns budgets with the given coupled-Newton iteration cap.
    #[must_use]
    pub const fn with_newton_iterations(mut self, value: usize) -> Self {
        self.newton_iterations = value;
        self
    }

    /// Returns budgets with the given blend walker step cap.
    #[must_use]
    pub const fn with_blend_walk_steps(mut self, value: usize) -> Self {
        self.blend_walk_steps = value;
        self
    }

    /// Returns budgets with the given SSI seed-subdivision depth cap.
    #[must_use]
    pub const fn with_subdivision_depth(mut self, value: usize) -> Self {
        self.subdivision_depth = value;
        self
    }
}

impl Default for WorkBudgets {
    fn default() -> Self {
        Self::new()
    }
}

/// The default per-entity tolerance raise cap (RFC 0004, Stage 1): one
/// thousand times the default linear tolerance.
///
/// Mirrors the widest acceptance band the boolean currently uses (the
/// section-endpoint weld band in the GFA's face-face phase), so a raise
/// beyond it is by definition outside every band the engine acts within
/// today. Operations may raise an entity tolerance up to this cap; a raise
/// beyond it is a typed error, never a clamp.
pub const DEFAULT_MAX_ENTITY_TOLERANCE: f64 = 1000.0 * Tolerance::new().linear;

/// Explicit per-operation policy: tolerances and work budgets.
///
/// The default context ([`OperationContext::new`]) reproduces legacy
/// behavior exactly; `*_with_context` entry points called with it return the
/// same results as their context-free counterparts.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct OperationContext {
    /// Geometric comparison tolerances.
    pub tolerance: Tolerance,
    /// Hard work budgets for iterative algorithms.
    pub budgets: WorkBudgets,
    /// What the operation may do when its exact pipeline cannot produce
    /// the result. The default reproduces legacy behavior:
    /// [`FallbackPolicy::AllowApproximate`] with
    /// [`DEFAULT_APPROXIMATION_BUDGET`].
    pub fallback: FallbackPolicy,
    /// Optional cooperative cancellation signal. `None` preserves the legacy
    /// non-cancellable behavior without allocating a token per operation.
    pub cancellation: Option<CancellationToken>,
    /// Upper bound on any single entity-tolerance raise an operation may
    /// assign (RFC 0004, "growth discipline"): a raise above the cap is a
    /// typed error, not a clamp. Defaults to
    /// [`DEFAULT_MAX_ENTITY_TOLERANCE`]. Consumed by the raise paths as the
    /// tolerant-modeling stages land.
    pub max_entity_tolerance: f64,
    /// Whether a boolean may return a result whose material touches itself
    /// or another lump with zero thickness: lumps sharing an edge or a
    /// vertex, a cavity shell touching the outer shell, a wall of zero
    /// thickness along a tangent line or at a tangent point. Off by default,
    /// when such results are refused as before. On, they are built where the
    /// kernel can still represent them soundly (every lump and cavity a
    /// closed manifold shell of its own, touching the others only along
    /// shared vertices or coincident edges) and refused otherwise. A result
    /// built only because this is on must pass full validation, or the
    /// boolean refuses it as exact-only unattainable, whatever the fallback
    /// policy.
    pub allow_touching_results: bool,
}

impl OperationContext {
    /// The default context: default [`Tolerance`], default
    /// [`WorkBudgets`], and the default entity-tolerance cap.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            tolerance: Tolerance::new(),
            budgets: WorkBudgets::new(),
            fallback: FallbackPolicy::AllowApproximate {
                budget: DEFAULT_APPROXIMATION_BUDGET,
            },
            cancellation: None,
            max_entity_tolerance: DEFAULT_MAX_ENTITY_TOLERANCE,
            allow_touching_results: false,
        }
    }

    /// Returns the context with the given tolerance.
    #[must_use]
    pub const fn with_tolerance(mut self, tolerance: Tolerance) -> Self {
        self.tolerance = tolerance;
        self
    }

    /// Returns the context with the given work budgets.
    #[must_use]
    pub const fn with_budgets(mut self, budgets: WorkBudgets) -> Self {
        self.budgets = budgets;
        self
    }

    /// Returns the context with the given fallback policy.
    #[must_use]
    pub const fn with_fallback(mut self, fallback: FallbackPolicy) -> Self {
        self.fallback = fallback;
        self
    }

    /// Returns the context with a shared cooperative cancellation token.
    #[must_use]
    pub fn with_cancellation(mut self, cancellation: CancellationToken) -> Self {
        self.cancellation = Some(cancellation);
        self
    }

    /// Returns the context with the given entity-tolerance raise cap.
    #[must_use]
    pub const fn with_max_entity_tolerance(mut self, cap: f64) -> Self {
        self.max_entity_tolerance = cap;
        self
    }

    /// Returns the context with touching results allowed or refused (see
    /// [`OperationContext::allow_touching_results`]).
    #[must_use]
    pub const fn with_touching_results(mut self, allow: bool) -> Self {
        self.allow_touching_results = allow;
        self
    }

    /// Fails with the kernel-wide typed cancellation result when requested.
    ///
    /// Algorithms call this only at points where abandoning work is safe; the
    /// public operation transaction then restores all staged topology.
    ///
    /// # Errors
    ///
    /// Returns [`MathError::Cancelled`] after the attached token is cancelled.
    pub fn check_cancelled(&self) -> Result<(), MathError> {
        if self
            .cancellation
            .as_ref()
            .is_some_and(CancellationToken::is_cancelled)
        {
            Err(MathError::Cancelled)
        } else {
            Ok(())
        }
    }
}

impl Default for OperationContext {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::float_cmp)]

    use super::*;

    #[test]
    fn default_budgets_match_legacy_constants() {
        let b = WorkBudgets::new();
        assert_eq!(b.vertex_pairs, 1_000_000);
        assert_eq!(b.march_steps, 200);
        assert_eq!(b.queue_size, 100);
        assert_eq!(b.segments, 50);
        assert_eq!(b.branches_per_direction, 10);
        assert_eq!(b.newton_iterations, 20);
        assert_eq!(b.subdivision_depth, 6);
        assert_eq!(
            b.blend_walk_steps,
            usize::MAX,
            "blends are unbounded by default"
        );
    }

    #[test]
    fn default_context_uses_default_tolerance() {
        let ctx = OperationContext::new();
        assert_eq!(ctx.tolerance, Tolerance::new());
        assert_eq!(ctx.budgets, WorkBudgets::new());
        assert_eq!(OperationContext::default(), ctx);
    }

    #[test]
    fn builders_replace_only_their_field() {
        let ctx = OperationContext::new()
            .with_tolerance(Tolerance::loose())
            .with_budgets(WorkBudgets::new().with_march_steps(7));
        assert_eq!(ctx.tolerance, Tolerance::loose());
        assert_eq!(ctx.budgets.march_steps, 7);
        assert_eq!(ctx.budgets.queue_size, 100);
        assert_eq!(ctx.budgets.subdivision_depth, 6);
    }

    #[test]
    fn default_entity_tolerance_cap_mirrors_the_boolean_weld_band_scale() {
        let ctx = OperationContext::new();
        assert_eq!(ctx.max_entity_tolerance, DEFAULT_MAX_ENTITY_TOLERANCE);
        assert_eq!(
            ctx.max_entity_tolerance,
            1000.0 * Tolerance::new().linear,
            "the default cap is 1000× the global linear tolerance (RFC 0004)"
        );

        let raised = OperationContext::new().with_max_entity_tolerance(2.5e-3);
        assert_eq!(raised.max_entity_tolerance, 2.5e-3);
        assert_eq!(
            raised.tolerance,
            Tolerance::new(),
            "the cap builder replaces only the cap field"
        );
    }

    #[test]
    fn touching_results_are_off_by_default_and_opt_in() {
        let ctx = OperationContext::new();
        assert!(!ctx.allow_touching_results);
        let on = OperationContext::new().with_touching_results(true);
        assert!(on.allow_touching_results);
        assert_eq!(on.tolerance, ctx.tolerance);
        assert_eq!(on.fallback, ctx.fallback);
        assert_eq!(on.with_touching_results(false), ctx);
    }

    #[test]
    fn cancellation_is_shared_and_monotonic() {
        let token = CancellationToken::new();
        let context = OperationContext::new().with_cancellation(token.clone());
        assert!(context.check_cancelled().is_ok());

        token.cancel();
        assert!(token.is_cancelled());
        assert!(matches!(
            context.check_cancelled(),
            Err(MathError::Cancelled)
        ));
    }
}
