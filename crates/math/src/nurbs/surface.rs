// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! NURBS surface evaluation via tensor-product De Boor.

use crate::MathError;
use crate::aabb::Aabb3;
use crate::nurbs::PlainCache;
use crate::nurbs::basis;
use crate::nurbs::evaluator::SurfaceEvaluator;
use crate::nurbs::generator::SurfaceGenerator;
use crate::nurbs::projection::SurfaceSeedGrid;
use crate::vec::{Point3, Vec3};

/// A Non-Uniform Rational B-Spline (NURBS) surface in 3D space.
///
/// The surface is defined by degrees in the u and v directions, two knot
/// vectors, a 2D grid of control points, and matching weights.
#[derive(Debug)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct NurbsSurface {
    /// Polynomial degree in the u direction.
    degree_u: usize,
    /// Polynomial degree in the v direction.
    degree_v: usize,
    /// Knot vector in the u direction.
    knots_u: std::sync::Arc<Vec<f64>>,
    /// Knot vector in the v direction.
    knots_v: std::sync::Arc<Vec<f64>>,
    /// Control point grid indexed as `control_points[row_u][col_v]`.
    control_points: std::sync::Arc<Vec<Vec<Point3>>>,
    /// Weight grid matching `control_points` dimensions.
    weights: std::sync::Arc<Vec<Vec<f64>>>,
    /// Largest weight, cached: `derivatives` divides every weight by it so a
    /// common factor (e.g. 1e-300) cannot destabilize the perspective divide.
    /// The struct is immutable after construction, so the cache never goes
    /// stale; it is filled in `new` and lazily after deserialization.
    /// Never dropped: it owns no memory (see [`PlainCache`]).
    #[cfg_attr(feature = "serde", serde(skip))]
    max_weight: PlainCache<f64>,
    /// Whether every weight carries the same bits, cached like `max_weight`.
    /// Then each normalized weight `w / max_weight` is exactly `1.0`, so the
    /// first-order solve may skip the per-term weight division and product
    /// without changing a bit (see [`Self::point_and_partials_with_spans`]).
    #[cfg_attr(feature = "serde", serde(skip))]
    #[cfg_attr(feature = "simd", allow(dead_code))]
    uniform_weights: PlainCache<bool>,
    /// Projection seed grids and the periodicity flags, built individually
    /// on first use and shared by clones (see [`Self::seed_grid`],
    /// [`Self::span_seed_grid`] and [`Self::is_periodic_u`]).
    #[cfg_attr(feature = "serde", serde(skip))]
    seed_grid: SeedGridCache,
    /// The closed-form surface this one is exactly, when the engine that
    /// built it proved so (see [`Self::with_exact_form`]). `None` from
    /// [`Self::new`] and every other constructor, so a fitted, sampled or
    /// edited net never inherits it; clones keep it, being the same surface.
    /// Provenance, not geometry: it takes no part in equality and is not
    /// serialized, so a deserialized surface reads `None`.
    #[cfg_attr(feature = "serde", serde(skip))]
    exact_form: Option<ExactForm>,
    /// The closed form a fitted surface approximates, as the engine that
    /// fitted it recorded it (see [`Self::with_generator`]). `None` from
    /// every constructor, so an edited, refitted or imported net never
    /// inherits it; clones keep it. Provenance, not geometry: it takes no
    /// part in equality, and the derived serialization skips it (the arena
    /// and snapshot codecs store it themselves).
    #[cfg_attr(feature = "serde", serde(skip))]
    generator: Option<std::sync::Arc<SurfaceGenerator>>,
}

/// A closed-form surface that a rational [`NurbsSurface`] represents exactly.
///
/// Recorded by the engine that constructs the net, never inferred from the
/// net afterwards. A surface carries one only where its construction proves
/// that the rational surface is the closed form (up to the rounding of its
/// control net), and a test samples the surface against the closed form.
/// Consumers that disclose approximation, such as the detailed blend
/// results, treat a NURBS face that carries one as exact.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ExactForm {
    /// A quadric cone with elliptic sections: the lines joining the points
    /// of two similar ellipses at the same angle about a common axis. Each
    /// row of the net is an affine image of a rational circular arc and the
    /// other direction is linear with equal weights, so the surface between
    /// the rows is the ruled surface those lines sweep.
    EllipticCone,
    /// A variable-radius rolling-ball blend between two planes along a
    /// straight spine: every section across the spine is the rational
    /// circular arc of the ball of radius `r(t)` tangent to both planes, and
    /// every row along the spine is the radius law itself in cubic Hermite
    /// form (one Bézier piece per law segment), so the net is the envelope
    /// of that family of circles exactly.
    VariableRollingBall,
}

/// Lazily built [`SurfaceSeedGrid`]s and periodicity flags of one surface.
///
/// Each is a pure function of the immutable surface, so it never goes
/// stale. Clones share them. It takes no part in equality or serialization, and
/// `Debug` prints a constant so a read-only projection never changes a
/// formatted snapshot of the topology. Like the other lazily filled caches
/// here it is not counted by memory estimates (about 3.3 KB for the coarse
/// grid, at most 2.6 MB for the optional span grid, and under a hundred
/// bytes for a surface that was only asked whether it is periodic).
///
/// The cell is emptied by its own `Drop` and never dropped itself, for the
/// reason [`PlainCache`] gives: the surface's drop glue then has one shape
/// in every crate.
#[derive(Default)]
struct SeedGridCache(std::mem::ManuallyDrop<std::sync::OnceLock<std::sync::Arc<ProjectionGrids>>>);

impl Drop for SeedGridCache {
    // One out-of-line copy for every crate that drops a surface.
    #[inline(never)]
    fn drop(&mut self) {
        // Releases the shared grids; the emptied cell owns nothing more.
        drop(self.0.take());
    }
}

#[derive(Default)]
struct ProjectionGrids {
    coarse: std::sync::OnceLock<SurfaceSeedGrid>,
    spans: std::sync::OnceLock<SurfaceSeedGrid>,
    /// `(is_periodic_u, is_periodic_v)`: each compares a whole control row
    /// or column, and per-point callers (a projection, a tessellation grid
    /// sample) ask on every call.
    periodic: std::sync::OnceLock<(bool, bool)>,
}

impl Clone for SeedGridCache {
    fn clone(&self) -> Self {
        Self(self.0.clone())
    }
}

impl std::fmt::Debug for SeedGridCache {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("SeedGridCache")
    }
}

impl Clone for NurbsSurface {
    // Avoid duplicating reference-count and cache-copy code in modeling paths.
    #[inline(never)]
    fn clone(&self) -> Self {
        Self {
            degree_u: self.degree_u,
            degree_v: self.degree_v,
            knots_u: self.knots_u.clone(),
            knots_v: self.knots_v.clone(),
            control_points: self.control_points.clone(),
            weights: self.weights.clone(),
            max_weight: self.max_weight.clone(),
            uniform_weights: self.uniform_weights.clone(),
            seed_grid: self.seed_grid.clone(),
            exact_form: self.exact_form,
            generator: self.generator.clone(),
        }
    }
}

impl PartialEq for NurbsSurface {
    fn eq(&self, other: &Self) -> bool {
        self.degree_u == other.degree_u
            && self.degree_v == other.degree_v
            && self.knots_u == other.knots_u
            && self.knots_v == other.knots_v
            && self.control_points == other.control_points
            && self.weights == other.weights
    }
}

/// Spans and first-order bases `[N; N']` of one parameter axis of a
/// [`NurbsSurface`] at a list of parameters.
///
/// A tensor-product sampler (fixed-rule quadrature) reuses each axis's
/// parameters across many samples; solving their bases once and reading them
/// through [`NurbsSurface::first_order_at`] skips the per-sample span lookup
/// and basis solve while computing exactly what the per-sample scratch solve
/// computes: the same clamp, the same [`basis::find_span`] result and the same
/// [`basis::ders_basis_funs_first_into`] values. Built by
/// [`NurbsSurface::first_order_axis_u`] or [`NurbsSurface::first_order_axis_v`]
/// and tied to that surface's knot vector by its lifetime.
#[derive(Debug, Clone)]
pub struct FirstOrderAxis<'a> {
    knots: &'a [f64],
    degree: usize,
    /// Number of control points along the axis.
    count: usize,
    spans: Vec<usize>,
    /// Row-major `[N; N']` per parameter, stride `2 * (degree + 1)`.
    ders: Vec<f64>,
}

impl FirstOrderAxis<'_> {
    /// Replace the parameters, keeping the buffers.
    pub fn refill(&mut self, params: &[f64]) {
        let (degree, count) = (self.degree, self.count);
        let stride = 2 * (degree + 1);
        self.spans.clear();
        // Every entry is overwritten below; resizing in place only
        // initializes growth.
        self.ders.resize(params.len() * stride, 0.0);
        let mut hint = usize::MAX;
        for (&t, ders) in params.iter().zip(self.ders.chunks_exact_mut(stride)) {
            let t = t.clamp(self.knots[degree], self.knots[count]);
            // Abscissae mostly ascend within a span: try the previous span
            // first, accepted only on `find_span`'s own postcondition.
            let span = NurbsSurface::verify_span_hint(self.knots, count, degree, t, hint)
                .unwrap_or_else(|| basis::find_span(count, degree, t, self.knots));
            hint = span;
            basis::ders_basis_funs_first_into(span, t, degree, self.knots, ders);
            self.spans.push(span);
        }
    }

    /// Number of parameters held.
    #[must_use]
    pub fn len(&self) -> usize {
        self.spans.len()
    }

    /// Whether no parameter is held.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.spans.is_empty()
    }

    /// The span and `[N; N']` rows of parameter `index`.
    fn entry(&self, index: usize) -> Option<(usize, &[f64])> {
        let stride = 2 * (self.degree + 1);
        let span = *self.spans.get(index)?;
        let ders = self.ders.get(index * stride..(index + 1) * stride)?;
        Some((span, ders))
    }
}

/// Reusable scratch storage for [`NurbsSurface::derivatives_into`].
///
/// Holds the basis-derivative buffers and the homogeneous quotient table so a
/// hot loop (e.g. one Gauss abscissa after another) pays their allocation at
/// most once, when the buffer first grows to the requested size. All state is
/// overwritten on every call; nothing is read before it is written.
///
/// Re-exported for quadrature callers in other crates; see
/// [`NurbsSurface::derivatives_into`].
#[derive(Debug, Default)]
pub struct DerivativeScratch {
    basis: Vec<f64>,
    sk: Vec<Vec3>,
    point_and_partials_out: Vec<Vec<Vec3>>,
    /// Last knot spans the derivative solve ran in, if any.
    ///
    /// [`Self::span_hinted_point_and_partials_from`] consults the hinted
    /// spans first and falls back to the binary search on a miss, so
    /// quadrature callers must not read these fields directly — only through
    /// that method, which verifies before trusting.
    last_span_u: Option<usize>,
    last_span_v: Option<usize>,
    /// Bits of the last `u` an analytic surface's scratch evaluation took
    /// `sin_cos` of, and that value. Quadrature walks a whole row of `v`
    /// abscissae at one `u`, so the row pays for the trig once.
    last_sin_cos_u: Option<(u64, (f64, f64))>,
    /// The u-direction basis of the last first-order solve, reused while the
    /// abscissa repeats (see [`UBasisMemo`]).
    u_memo: UBasisMemo,
}

/// Highest u degree whose first-order basis [`UBasisMemo`] retains.
const MEMO_MAX_DEGREE: usize = basis::MAX_STACK_OUTPUT;

/// The first-order u-direction basis of the previous solve, with everything
/// it was computed from.
///
/// Tensor-product quadrature walks every `v` abscissa at one `u` before it
/// moves on, and the first-order basis (`ders_basis_funs_first_into`, the
/// `n_derivs = 1` case of `ders_basis_funs_into`) is a pure function of the
/// clamped `u`, the span, the degree and the `2p` knots
/// `knots[span + 1 - p..=span + p]`. The memo stores exactly those inputs
/// (bit patterns, not tolerances) and is reused only when all of them match,
/// so a hit returns the very values a fresh call would and the solve stays
/// bit-identical — including when one scratch is handed a different surface,
/// whose knots then fail the comparison.
///
/// The `simd` feature keeps the general 4-lane solve, which never consults it.
#[derive(Debug, Clone)]
#[cfg_attr(feature = "simd", allow(dead_code))]
struct UBasisMemo {
    valid: bool,
    u_bits: u64,
    span: usize,
    degree: usize,
    knots: [u64; 2 * MEMO_MAX_DEGREE],
    ders: [f64; 2 * (MEMO_MAX_DEGREE + 1)],
}

impl Default for UBasisMemo {
    fn default() -> Self {
        Self {
            valid: false,
            u_bits: 0,
            span: 0,
            degree: 0,
            knots: [0; 2 * MEMO_MAX_DEGREE],
            ders: [0.0; 2 * (MEMO_MAX_DEGREE + 1)],
        }
    }
}

impl UBasisMemo {
    /// The memoized `[N; N']` rows (stride `degree + 1`) for these inputs,
    /// computing and storing them on a miss. `None` when the degree is above
    /// [`MEMO_MAX_DEGREE`]; the caller then solves without the memo.
    #[cfg_attr(feature = "simd", allow(dead_code))]
    fn ders(&mut self, span: usize, u: f64, degree: usize, knots: &[f64]) -> Option<&[f64]> {
        if degree > MEMO_MAX_DEGREE {
            return None;
        }
        let local = &knots[span + 1 - degree..=span + degree];
        let hit = self.valid
            && self.u_bits == u.to_bits()
            && self.span == span
            && self.degree == degree
            && local
                .iter()
                .zip(&self.knots)
                .all(|(k, stored)| k.to_bits() == *stored);
        let len = 2 * (degree + 1);
        if !hit {
            basis::ders_basis_funs_first_into(span, u, degree, knots, &mut self.ders[..len]);
            for (stored, k) in self.knots.iter_mut().zip(local) {
                *stored = k.to_bits();
            }
            self.u_bits = u.to_bits();
            self.span = span;
            self.degree = degree;
            self.valid = true;
        }
        Some(&self.ders[..len])
    }
}

impl DerivativeScratch {
    /// Empty scratch; buffers grow on first use.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// `u.sin_cos()`, remembered for the last `u` (compared by bits, so the
    /// value returned is always exactly `u.sin_cos()`).
    #[inline]
    pub fn sin_cos_u(&mut self, u: f64) -> (f64, f64) {
        let bits = u.to_bits();
        match self.last_sin_cos_u {
            Some((seen, value)) if seen == bits => value,
            _ => {
                let value = u.sin_cos();
                self.last_sin_cos_u = Some((bits, value));
                value
            }
        }
    }

    fn ensure_basis(&mut self, len: usize) {
        if self.basis.len() < len {
            self.basis.resize(len, 0.0);
        }
    }

    fn ensure_sk(&mut self, len: usize) {
        if self.sk.len() < len {
            self.sk.resize(len, Vec3::new(0.0, 0.0, 0.0));
        }
    }

    /// Size the basis buffer for a `derivatives_into` call at order `d`.
    fn ensure_basis_for(&mut self, surface: &NurbsSurface, d: usize) {
        let du = d.min(surface.degree_u);
        let dv = d.min(surface.degree_v);
        self.ensure_basis((du + 1) * (surface.degree_u + 1) + (dv + 1) * (surface.degree_v + 1));
    }

    /// Size the quotient table for a `derivatives_into` call at order `d`.
    fn ensure_sk_for(&mut self, d: usize) {
        self.ensure_sk((d + 1) * (d + 1));
    }

    /// Grow the reusable 2x2 `derivatives_into` output table.
    #[doc(hidden)]
    pub fn ensure_point_and_partials_out(&mut self) {
        if self.point_and_partials_out.len() < 2 || self.point_and_partials_out[0].len() < 2 {
            self.point_and_partials_out = vec![vec![Vec3::new(0.0, 0.0, 0.0); 2]; 2];
        }
    }

    /// Run one fused position-and-partials solve into the reusable buffers.
    ///
    /// Equivalent to `point_and_partials` on this surface, without any
    /// per-call allocation once the buffers have grown. Callers must not
    /// share one scratch across threads.
    #[doc(hidden)]
    pub fn point_and_partials_from(
        &mut self,
        surface: &NurbsSurface,
        u: f64,
        v: f64,
    ) -> (Vec3, Vec3, Vec3) {
        let (p, du, dv, _, _) = self.span_hinted_point_and_partials_from(surface, u, v);
        (p, du, dv)
    }

    /// [`Self::point_and_partials_from`], reusing the previous call's knot
    /// spans when the parameters still lie in them.
    ///
    /// Gauss abscissae arrive in ascending `u` (and usually ascending `v`
    /// within one patch), so the solve usually stays in the same span; a
    /// verified hint then replaces each axis's `find_span` binary search.
    /// Verification is `knots[span] <= t < knots[span + 1]` — the exact
    /// postcondition [`basis::find_span`] establishes, including at repeated
    /// knots and the clamped domain ends — so a hit runs bit-identically to
    /// the search (the same indices feed the same basis solve), and a miss
    /// takes the search, which also refreshes the hint. The returned `bool`s
    /// report whether each axis hit, for census only; results do not depend
    /// on them. Callers must use one scratch per surface: spans are knot
    /// indices, meaningless on any other knot vector. Callers must not share
    /// one scratch across threads.
    #[doc(hidden)]
    pub fn span_hinted_point_and_partials_from(
        &mut self,
        surface: &NurbsSurface,
        u: f64,
        v: f64,
    ) -> (Vec3, Vec3, Vec3, bool, bool) {
        self.ensure_point_and_partials_out();
        self.ensure_basis_for(surface, 1);
        self.ensure_sk_for(1);
        // Split the borrows: the output table, the scratch buffers, and the
        // span hints live in disjoint fields, so all can be borrowed at once.
        let Self {
            basis,
            sk,
            point_and_partials_out: out,
            last_span_u,
            last_span_v,
            last_sin_cos_u: _,
            u_memo,
        } = self;
        let (span_u, hit_u) = surface.find_span_hinted_u(u, last_span_u.unwrap_or(usize::MAX));
        let (span_v, hit_v) = surface.find_span_hinted_v(v, last_span_v.unwrap_or(usize::MAX));
        *last_span_u = Some(span_u);
        *last_span_v = Some(span_v);
        surface.first_order_into(u, v, span_u, span_v, basis, sk, u_memo, out);
        (out[0][0], out[1][0], out[0][1], hit_u, hit_v)
    }

    /// The reusable 2x2 `derivatives_into` output table.
    ///
    /// Valid only after [`Self::ensure_point_and_partials_out`]; callers must
    /// not retain the borrow across calls.
    #[doc(hidden)]
    #[must_use]
    pub fn point_and_partials_out_mut(&mut self) -> &mut [Vec<Vec3>] {
        &mut self.point_and_partials_out
    }

    /// One fused partials solve into the reusable buffers: returns
    /// `(∂S/∂u, ∂S/∂v)` at `(u, v)`.
    ///
    /// Bit-identical to `(surface.partial_u(u, v), surface.partial_v(u, v))`:
    /// each separate call runs the same `derivatives(u, v, 1)` solve and reads
    /// entries `[1][0]`/`[0][1]`; this runs that solve once. Callers must use
    /// one scratch per surface (span hints are knot indices) and must not
    /// share one scratch across threads.
    #[doc(hidden)]
    pub fn partials_from(&mut self, surface: &NurbsSurface, u: f64, v: f64) -> (Vec3, Vec3) {
        self.ensure_point_and_partials_out();
        self.ensure_basis_for(surface, 1);
        self.ensure_sk_for(1);
        let Self {
            basis,
            sk,
            point_and_partials_out: out,
            last_span_u,
            last_span_v,
            last_sin_cos_u: _,
            u_memo,
        } = self;
        let (span_u, _) = surface.find_span_hinted_u(u, last_span_u.unwrap_or(usize::MAX));
        let (span_v, _) = surface.find_span_hinted_v(v, last_span_v.unwrap_or(usize::MAX));
        *last_span_u = Some(span_u);
        *last_span_v = Some(span_v);
        surface.first_order_into(u, v, span_u, span_v, basis, sk, u_memo, out);
        (out[1][0], out[0][1])
    }

    /// [`NurbsSurface::evaluate`] and [`Self::partials_from`] at one
    /// `(u, v)` from one span lookup and one first-order basis per axis:
    /// returns `(S, ∂S/∂u, ∂S/∂v)`.
    ///
    /// The position is bit-identical to `surface.evaluate(u, v)`: the same
    /// clamp and span, row 0 of the first-order basis (bit-identical to
    /// [`basis::basis_funs_into`]), and `evaluate`'s own scaled contraction
    /// and perspective divide — not the derivative solve's position, which
    /// rounds differently. The partials are bit-identical to
    /// [`Self::partials_from`]. Above the u memo bound, and under the `simd`
    /// feature, this runs the two separate solves. Callers must use one
    /// scratch per surface and must not share one across threads.
    #[doc(hidden)]
    pub fn evaluate_and_partials_from(
        &mut self,
        surface: &NurbsSurface,
        u: f64,
        v: f64,
    ) -> (Point3, Vec3, Vec3) {
        #[cfg(not(feature = "simd"))]
        if surface.degree_u <= MEMO_MAX_DEGREE {
            let (pu, pv) = (surface.degree_u, surface.degree_v);
            let (span_u, _) = surface.find_span_hinted_u(u, self.last_span_u.unwrap_or(usize::MAX));
            let (span_v, _) = surface.find_span_hinted_v(v, self.last_span_v.unwrap_or(usize::MAX));
            self.last_span_u = Some(span_u);
            self.last_span_v = Some(span_v);
            // The u basis is solved directly rather than through the u memo:
            // a Newton walk rarely repeats `u`, and the memo holds exactly
            // this routine's output for these inputs, so either way gives
            // the same bits.
            // Two rows per axis whatever the degree; `ensure_basis_for`
            // would size a degree-0 axis for one.
            self.ensure_basis(2 * (pu + 1) + 2 * (pv + 1));
            let (ders_u, rest) = self.basis.split_at_mut(2 * (pu + 1));
            let ders_v = &mut rest[..2 * (pv + 1)];
            let n_rows = surface.control_points.len();
            let n_cols = surface.control_points[0].len();
            let u = u.clamp(surface.knots_u[pu], surface.knots_u[n_rows]);
            let v = v.clamp(surface.knots_v[pv], surface.knots_v[n_cols]);
            basis::ders_basis_funs_first_into(span_u, u, pu, &surface.knots_u, ders_u);
            basis::ders_basis_funs_first_into(span_v, v, pv, &surface.knots_v, ders_v);
            let point = surface.contract_position(span_u, span_v, ders_u, ders_v);
            let (_, du, dv) = surface.contract_first_order(span_u, span_v, ders_u, ders_v);
            return (point, du, dv);
        }
        let (du, dv) = self.partials_from(surface, u, v);
        (surface.evaluate(u, v), du, dv)
    }

    /// [`NurbsSurface::normal`] plus both first partials in one base solve:
    /// returns `(normal, ∂S/∂u, ∂S/∂v)` at `(u, v)`.
    ///
    /// The normal is bit-identical to `NurbsSurface::normal(u, v)`, including
    /// its L'Hôpital-style degenerate-point fallback; the partials are
    /// bit-identical to `partial_u`/`partial_v` at the base parameters (the
    /// fallback's perturbed re-solves feed the normal only, matching what the
    /// separate calls would return). Callers must use one scratch per surface
    /// and must not share one across threads.
    ///
    /// # Errors
    ///
    /// Returns the same [`MathError::ZeroVector`] as
    /// [`NurbsSurface::normal`] when the surface is degenerate at this point
    /// and all fallback perturbations also fail.
    #[doc(hidden)]
    pub fn normal_partials_from(
        &mut self,
        surface: &NurbsSurface,
        u: f64,
        v: f64,
    ) -> (Result<Vec3, crate::MathError>, Vec3, Vec3) {
        let (du, dv) = self.partials_from(surface, u, v);
        let normal = Self::normal_from_partials(self, surface, u, v, du, dv);
        (normal, du, dv)
    }

    /// [`NurbsSurface::normal`]-equivalent using the reusable buffers.
    ///
    /// Bit-identical to `NurbsSurface::normal(u, v)`, including the
    /// degenerate-point fallback. Callers must use one scratch per surface
    /// and must not share one across threads.
    ///
    /// # Errors
    ///
    /// Returns the same [`MathError::ZeroVector`] as
    /// [`NurbsSurface::normal`] when every fallback also fails.
    #[doc(hidden)]
    pub fn normal_from(
        &mut self,
        surface: &NurbsSurface,
        u: f64,
        v: f64,
    ) -> Result<Vec3, crate::MathError> {
        let (du, dv) = self.partials_from(surface, u, v);
        Self::normal_from_partials(self, surface, u, v, du, dv)
    }

    /// Degenerate-aware normal from one base solve's partials, re-solving at
    /// the same perturbations `NurbsSurface::normal` uses when the cross
    /// product vanishes.
    fn normal_from_partials(
        &mut self,
        surface: &NurbsSurface,
        u: f64,
        v: f64,
        du: Vec3,
        dv: Vec3,
    ) -> Result<Vec3, crate::MathError> {
        normal_from_partials_with(surface, u, v, du, dv, &mut |pu, pv| {
            self.partials_from(surface, pu, pv)
        })
    }

    /// One `NurbsSurface::derivatives`-equivalent solve into a caller-owned
    /// reusable table: zero-fills the first `d + 1` rows of `out` to
    /// `d + 1` entries, then solves into them.
    ///
    /// Bit-identical to `NurbsSurface::derivatives(u, v, d)`, including the
    /// zeroed entries a degree clamp leaves untouched (the heap path
    /// zero-initializes its fresh table; this re-zeroes the reused one).
    /// Callers must use one scratch per surface and must not share one
    /// across threads.
    #[doc(hidden)]
    pub fn derivative_table_from(
        &mut self,
        surface: &NurbsSurface,
        u: f64,
        v: f64,
        d: usize,
        out: &mut Vec<Vec<Vec3>>,
    ) {
        let zero = Vec3::new(0.0, 0.0, 0.0);
        if out.len() < d + 1 {
            out.resize(d + 1, Vec::new());
        }
        for row in out.iter_mut().take(d + 1) {
            row.clear();
            row.resize(d + 1, zero);
        }
        surface.derivatives_into(u, v, d, self, out);
    }
}

impl NurbsSurface {
    /// The largest control-point weight (cached; computed once per surface).
    #[must_use]
    pub fn max_weight(&self) -> f64 {
        *self.max_weight.get_or_init(|| {
            self.weights
                .iter()
                .flatten()
                .copied()
                .fold(0.0_f64, f64::max)
        })
    }

    /// Whether every weight is one finite, positive value with the same bit
    /// pattern (cached once). Then `w / max_weight` is exactly `1.0` for
    /// every weight: IEEE division of a finite non-zero value by itself is
    /// exact.
    #[cfg_attr(feature = "simd", allow(dead_code))]
    fn has_uniform_weights(&self) -> bool {
        *self.uniform_weights.get_or_init(|| {
            let mut weights = self.weights.iter().flatten();
            weights.next().is_some_and(|first| {
                let bits = first.to_bits();
                first.is_finite() && *first > 0.0 && weights.all(|w| w.to_bits() == bits)
            })
        })
    }

    /// Construct a new NURBS surface with validation.
    ///
    /// # Errors
    ///
    /// Returns [`MathError::InvalidControlPointGrid`] if the control point
    /// rows have inconsistent lengths.
    ///
    /// Returns [`MathError::InvalidKnotVector`] if either knot vector has the
    /// wrong length for the given degree and control point count, or
    /// [`MathError::InvalidKnotValue`] if a knot is non-finite or a vector is
    /// not non-decreasing.
    ///
    /// Returns [`MathError::InvalidWeights`] if the weights grid dimensions
    /// do not match the control point grid, or
    /// [`MathError::InvalidWeightValue`] if a weight is non-finite or
    /// non-positive.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        degree_u: usize,
        degree_v: usize,
        knots_u: Vec<f64>,
        knots_v: Vec<f64>,
        control_points: Vec<Vec<Point3>>,
        weights: Vec<Vec<f64>>,
    ) -> Result<Self, MathError> {
        validate_data(
            degree_u,
            degree_v,
            &knots_u,
            &knots_v,
            &control_points,
            &weights,
        )?;
        let surface = Self {
            degree_u,
            degree_v,
            knots_u: knots_u.into(),
            knots_v: knots_v.into(),
            control_points: control_points.into(),
            weights: weights.into(),
            max_weight: PlainCache::default(),
            uniform_weights: PlainCache::default(),
            seed_grid: SeedGridCache::default(),
            exact_form: None,
            generator: None,
        };
        let _ = surface.max_weight();
        Ok(surface)
    }

    /// A surface with this one's degrees, knots and weights over another
    /// control net of the same shape: what [`Self::new`] builds from copies
    /// of them, sharing their storage instead. A net moved into a local
    /// frame built this way is recognized as sharing this surface's bases
    /// (see [`Self::point_and_normal_with`]) without comparing knot vectors.
    ///
    /// # Errors
    ///
    /// The errors of [`Self::new`] for a control grid whose shape does not
    /// match the knots and weights.
    pub fn with_control_points(&self, control_points: Vec<Vec<Point3>>) -> Result<Self, MathError> {
        validate_data(
            self.degree_u,
            self.degree_v,
            &self.knots_u,
            &self.knots_v,
            &control_points,
            &self.weights,
        )?;
        let surface = Self {
            degree_u: self.degree_u,
            degree_v: self.degree_v,
            knots_u: self.knots_u.clone(),
            knots_v: self.knots_v.clone(),
            control_points: control_points.into(),
            weights: self.weights.clone(),
            max_weight: PlainCache::default(),
            uniform_weights: PlainCache::default(),
            seed_grid: SeedGridCache::default(),
            // A new net is a new surface, whatever this one was.
            exact_form: None,
            generator: None,
        };
        let _ = surface.max_weight();
        Ok(surface)
    }

    /// The coarse grid [`crate::nurbs::projection::project_point_to_surface`]
    /// seeds Newton from, evaluated on first use and kept with the surface.
    pub(crate) fn seed_grid(&self) -> &SurfaceSeedGrid {
        self.seed_grid
            .0
            .get_or_init(|| std::sync::Arc::new(ProjectionGrids::default()))
            .coarse
            .get_or_init(|| SurfaceSeedGrid::build(self))
    }

    /// The span-aware projection grid, evaluated only after a caller needs
    /// it and then shared by subsequent projections and surface clones.
    pub(crate) fn span_seed_grid(&self) -> &SurfaceSeedGrid {
        self.seed_grid
            .0
            .get_or_init(|| std::sync::Arc::new(ProjectionGrids::default()))
            .spans
            .get_or_init(|| SurfaceSeedGrid::build_spans(self))
    }

    /// This surface, recorded as an exact representation of `form`.
    ///
    /// For the engine that builds the net, and only where its construction
    /// proves that the rational surface is that closed form, as an affine
    /// image of exact rational arcs is. Never for a fit, a loft through
    /// sampled sections or a refined approximation, however close. Every
    /// call site carries a test that samples the surface against the closed
    /// form.
    #[must_use]
    pub const fn with_exact_form(mut self, form: ExactForm) -> Self {
        self.exact_form = Some(form);
        self
    }

    /// The closed-form surface this one exactly represents, as recorded by
    /// the engine that built it (see [`Self::with_exact_form`]), or `None`
    /// when no construction proved one.
    #[must_use]
    pub const fn exact_form(&self) -> Option<ExactForm> {
        self.exact_form
    }

    /// This surface, recorded as generated by `generator`.
    ///
    /// For the engine that fits the net, with the parameters it fitted it
    /// to, and for the codecs that restore a stored record; never for a
    /// net built otherwise.
    #[must_use]
    pub fn with_generator(mut self, generator: SurfaceGenerator) -> Self {
        self.generator = Some(std::sync::Arc::new(generator));
        self
    }

    /// The closed form this fitted surface approximates, as recorded by
    /// the engine that fitted it (see [`Self::with_generator`]).
    #[must_use]
    pub fn generator(&self) -> Option<&SurfaceGenerator> {
        self.generator.as_deref()
    }

    /// Polynomial degree in the u direction.
    #[must_use]
    pub const fn degree_u(&self) -> usize {
        self.degree_u
    }

    /// Polynomial degree in the v direction.
    #[must_use]
    pub const fn degree_v(&self) -> usize {
        self.degree_v
    }

    /// Whether the surface is rational (any weight differs from 1.0).
    #[must_use]
    pub fn is_rational(&self) -> bool {
        self.weights
            .iter()
            .flatten()
            .any(|&weight| weight.to_bits() != 1.0f64.to_bits())
    }

    /// Return the valid parameter domain in u: `[u_min, u_max]`.
    #[must_use]
    pub fn domain_u(&self) -> (f64, f64) {
        let u_min = self.knots_u[self.degree_u];
        let u_max = self.knots_u[self.knots_u.len() - self.degree_u - 1];
        (u_min, u_max)
    }

    /// Return the valid parameter domain in v: `[v_min, v_max]`.
    #[must_use]
    pub fn domain_v(&self) -> (f64, f64) {
        let v_min = self.knots_v[self.degree_v];
        let v_max = self.knots_v[self.knots_v.len() - self.degree_v - 1];
        (v_min, v_max)
    }

    /// Whether the surface is periodic (closed) in u.
    ///
    /// A NURBS surface is considered periodic in u if the first and last
    /// control point rows coincide within a tight tolerance. This is true
    /// for surfaces converted from analytic periodic types (cylinder, cone,
    /// sphere, torus).
    #[must_use]
    pub fn is_periodic_u(&self) -> bool {
        self.periodic().0
    }

    /// Both periodicity flags, compared once per surface.
    fn periodic(&self) -> (bool, bool) {
        *self
            .seed_grid
            .0
            .get_or_init(|| std::sync::Arc::new(ProjectionGrids::default()))
            .periodic
            .get_or_init(|| {
                #[cfg(test)]
                shared_storage_tests::record_periodic_compare();
                (self.compare_periodic_u(), self.compare_periodic_v())
            })
    }

    fn compare_periodic_u(&self) -> bool {
        let n = self.control_points.len();
        if n < 2 {
            return false;
        }
        let first = &self.control_points[0];
        let last = &self.control_points[n - 1];
        if first.len() != last.len() {
            return false;
        }
        // (1e-7)^2 matching Tolerance::default().linear
        first.iter().zip(last.iter()).all(|(a, b)| {
            let d = *a - *b;
            d.x() * d.x() + d.y() * d.y() + d.z() * d.z() < 1e-14
        })
    }

    /// Whether the surface is periodic (closed) in v.
    ///
    /// A NURBS surface is considered periodic in v if the first and last
    /// control point columns coincide within a tight tolerance.
    #[must_use]
    pub fn is_periodic_v(&self) -> bool {
        self.periodic().1
    }

    fn compare_periodic_v(&self) -> bool {
        if self.control_points.is_empty() {
            return false;
        }
        // (1e-7)^2 matching Tolerance::default().linear
        self.control_points.iter().all(|row| {
            if row.len() < 2 {
                return false;
            }
            let d = row[0] - row[row.len() - 1];
            d.x() * d.x() + d.y() * d.y() + d.z() * d.z() < 1e-14
        })
    }

    /// Knot vector in the u direction.
    #[must_use]
    pub fn knots_u(&self) -> &[f64] {
        &self.knots_u
    }

    /// Knot vector in the v direction.
    #[must_use]
    pub fn knots_v(&self) -> &[f64] {
        &self.knots_v
    }

    /// Reference to the control point grid.
    #[must_use]
    pub fn control_points(&self) -> &[Vec<Point3>] {
        &self.control_points
    }

    /// Reference to the weights grid.
    #[must_use]
    pub fn weights(&self) -> &[Vec<f64>] {
        &self.weights
    }

    /// Visit immutable shared allocations for process-local memory accounting.
    /// Includes row capacities; identities never enter serialized geometry.
    pub fn visit_shared_storage(&self, mut visit: impl FnMut(usize, usize)) {
        for knots in [&self.knots_u, &self.knots_v] {
            visit(
                std::sync::Arc::as_ptr(knots) as usize,
                std::mem::size_of::<Vec<f64>>() + knots.capacity() * std::mem::size_of::<f64>(),
            );
        }
        visit(
            std::sync::Arc::as_ptr(&self.control_points) as usize,
            std::mem::size_of::<Vec<Vec<Point3>>>()
                + self.control_points.capacity() * std::mem::size_of::<Vec<Point3>>()
                + self
                    .control_points
                    .iter()
                    .map(|row| row.capacity() * std::mem::size_of::<Point3>())
                    .sum::<usize>(),
        );
        visit(
            std::sync::Arc::as_ptr(&self.weights) as usize,
            std::mem::size_of::<Vec<Vec<f64>>>()
                + self.weights.capacity() * std::mem::size_of::<Vec<f64>>()
                + self
                    .weights
                    .iter()
                    .map(|row| row.capacity() * std::mem::size_of::<f64>())
                    .sum::<usize>(),
        );
    }

    /// Validate the stored rational weights after construction or
    /// deserialization.
    ///
    /// # Errors
    ///
    /// Returns [`MathError::InvalidWeightValue`] for a non-finite or
    /// non-positive weight.
    pub fn validate_weights(&self) -> Result<(), MathError> {
        validate_weight_values(&self.weights)
    }

    /// Validate all structural invariants normally enforced by [`Self::new`].
    ///
    /// This is intended for serialization formats that populate the private
    /// fields directly in order to preserve their exact floating-point values.
    ///
    /// # Errors
    ///
    /// Returns the same validation errors as [`Self::new`].
    pub fn validate(&self) -> Result<(), MathError> {
        validate_data(
            self.degree_u,
            self.degree_v,
            &self.knots_u,
            &self.knots_v,
            &self.control_points,
            &self.weights,
        )
    }

    /// Evaluate the surface at parameters `(u, v)`.
    ///
    /// Uses tensor-product basis function evaluation (NURBS Book A3.5).
    #[must_use]
    pub fn evaluate(&self, u: f64, v: f64) -> Point3 {
        let pu = self.degree_u;
        let pv = self.degree_v;
        let n_rows = self.control_points.len();
        let n_cols = self.control_points[0].len();
        let u = u.clamp(self.knots_u[pu], self.knots_u[n_rows]);
        let v = v.clamp(self.knots_v[pv], self.knots_v[n_cols]);

        let span_u = basis::find_span(n_rows, pu, u, &self.knots_u);
        let span_v = basis::find_span(n_cols, pv, v, &self.knots_v);
        // Sized to `basis_funs_into`'s own stack bound: a degree it serves
        // without allocating must not pay for a heap buffer here.
        let mut nu_stack = [0.0f64; basis::MAX_STACK_DEGREE + 1];
        let mut nu_heap;
        let nu: &mut [f64] = if pu <= basis::MAX_STACK_DEGREE {
            &mut nu_stack[..=pu]
        } else {
            nu_heap = vec![0.0; pu + 1];
            &mut nu_heap
        };
        basis::basis_funs_into(span_u, u, pu, &self.knots_u, nu);
        let mut nv_stack = [0.0f64; basis::MAX_STACK_DEGREE + 1];
        let mut nv_heap;
        let nv: &mut [f64] = if pv <= basis::MAX_STACK_DEGREE {
            &mut nv_stack[..=pv]
        } else {
            nv_heap = vec![0.0; pv + 1];
            &mut nv_heap
        };
        basis::basis_funs_into(span_v, v, pv, &self.knots_v, nv);
        self.contract_position(span_u, span_v, nu, nv)
    }

    /// [`Self::evaluate`]'s contraction of the control net against the basis
    /// values `nu[..=degree_u]` and `nv[..=degree_v]` of the spans
    /// `span_u`/`span_v`: the scale `max |N_i N_j w_ij|`, then each u-row's
    /// v-sum of `(N_j w / scale) * [x, y, z, 1]`, then the u-sum of
    /// `N_i * row`, then the perspective divide.
    ///
    /// Every product, quotient and sum is the one `evaluate` has always
    /// computed, in the same order: the scale fold visits the terms
    /// `i`-major, `j`-minor as the iterator chain did, and the fourth lane
    /// multiplies by an exact `1.0` (`x * 1.0 == x` in IEEE arithmetic), so
    /// it carries the old weight sum unchanged. Callers holding the
    /// first-order basis pass its row 0, which is bit-identical to
    /// [`basis::basis_funs_into`].
    #[inline]
    fn contract_position(&self, span_u: usize, span_v: usize, nu: &[f64], nv: &[f64]) -> Point3 {
        let pu = self.degree_u;
        let pv = self.degree_v;
        let nu = &nu[..=pu];
        let nv = &nv[..=pv];
        let rows = &self.control_points[span_u - pu..=span_u];
        let weight_rows = &self.weights[span_u - pu..=span_u];
        let cols = span_v - pv..=span_v;

        let mut scale = 0.0_f64;
        let mut needs_scaling = false;
        let mut tiny_terms = false;
        for (&nu_i, weight_row) in nu.iter().zip(weight_rows) {
            for (&nv_j, &w) in nv.iter().zip(&weight_row[cols.clone()]) {
                let term = (nu_i * nv_j * w).abs();
                scale = scale.max(term);
                needs_scaling |= nu_i != 0.0 && nv_j != 0.0 && w.is_subnormal();
                tiny_terms |= nu_i != 0.0 && nv_j != 0.0 && term < f64::MIN_POSITIVE;
            }
        }
        let compensated = tiny_terms
            && super::evaluator::has_compensated_coordinate((pu + 1) * (pv + 1), |index| {
                let (i, j) = (index / (pv + 1), index % (pv + 1));
                let w = weight_rows[i][cols.start() + j];
                (
                    nu[i] * nv[j] * w,
                    [nu[i], nv[j], w],
                    rows[i][cols.start() + j],
                )
            });
        let stable_position = || {
            if !nu.iter().chain(nv).all(|value| value.is_finite())
                || !rows.iter().all(|row| {
                    row[cols.clone()]
                        .iter()
                        .all(|point| point.0.iter().all(|value| value.is_finite()))
                })
            {
                return None;
            }
            Some(super::evaluator::scaled_rational_position(
                (pu + 1) * (pv + 1),
                |index| {
                    let (i, j) = (index / (pv + 1), index % (pv + 1));
                    (
                        [nu[i], nv[j], weight_rows[i][cols.start() + j]],
                        rows[i][cols.start() + j],
                    )
                },
            ))
        };
        if (needs_scaling || scale < f64::MIN_POSITIVE)
            && let Some(point) = stable_position()
        {
            return point.0;
        }

        let mut acc = [0.0f64; 4];
        for ((&nu_i, row), weight_row) in nu.iter().zip(rows).zip(weight_rows) {
            // Evaluate the v-direction for this row.
            let mut row_acc = [0.0f64; 4];
            for ((&nv_j, pt), &w) in nv
                .iter()
                .zip(&row[cols.clone()])
                .zip(&weight_row[cols.clone()])
            {
                let bw = nv_j * w / scale;
                let lanes = [pt.x(), pt.y(), pt.z(), 1.0];
                for (sum, coord) in row_acc.iter_mut().zip(lanes) {
                    *sum += bw * coord;
                }
            }
            for (sum, row_sum) in acc.iter_mut().zip(row_acc) {
                *sum += nu_i * row_sum;
            }
        }

        let [wx, wy, wz, ww] = acc;
        if acc
            .iter()
            .any(|value| !value.is_finite() || value.abs() > f64::MAX / 4.0)
            && let Some(point) = stable_position()
        {
            return point.0;
        }
        debug_assert!(scale.is_finite() && scale > 0.0);
        debug_assert!(ww.is_finite() && ww > 0.0);
        let point = Point3::new(wx / ww, wy / ww, wz / ww);
        if compensated
            && let Some(candidate) = stable_position()
            && super::evaluator::exceeds_position_roundoff(point, candidate, (pu + 1) * (pv + 1))
        {
            return candidate.0;
        }
        point
    }

    /// Compute surface derivatives up to order `d` at parameters `(u, v)`.
    ///
    /// Returns a 2D vector `ders[k][l]` representing the mixed partial
    /// derivative `∂^(k+l)S / ∂u^k ∂v^l` as a `Vec3`.
    ///
    /// Uses NURBS Book A3.6 + A4.4 (rational quotient rule).
    ///
    /// The returned table costs one heap allocation per row plus the outer
    /// vector. Hot loops that call this per quadrature abscissa should use
    /// [`Self::derivatives_into`] with a reused scratch buffer instead.
    #[must_use]
    #[allow(clippy::many_single_char_names, clippy::cast_precision_loss)]
    pub fn derivatives(&self, u: f64, v: f64, d: usize) -> Vec<Vec<Vec3>> {
        let mut scratch = DerivativeScratch::new();
        let mut out = Vec::new();
        scratch.derivative_table_from(self, u, v, d, &mut out);
        out
    }

    /// Compute surface derivatives up to order `d`, writing into caller-owned
    /// storage: `out[k][l]` receives `∂^(k+l)S / ∂u^k ∂v^l`.
    ///
    /// `out` must have at least `d + 1` rows of at least `d + 1` entries; only
    /// entries with `k + l <= d` are written. Rational derivatives can be
    /// nonzero above either polynomial degree.
    /// `scratch` carries the reusable basis/homogeneous buffers so repeated
    /// calls (e.g. per quadrature abscissa) perform no allocation for the
    /// orders every hot path uses; larger orders take a heap path sized by the
    /// request. Results are bit-identical to [`Self::derivatives`]: same
    /// spans, same basis values, same contraction and quotient order.
    #[allow(clippy::many_single_char_names, clippy::cast_precision_loss)]
    pub fn derivatives_into(
        &self,
        u: f64,
        v: f64,
        d: usize,
        scratch: &mut DerivativeScratch,
        out: &mut [Vec<Vec3>],
    ) {
        scratch.ensure_basis_for(self, d);
        scratch.ensure_sk_for(d);
        self.derivatives_into_with_buffers(u, v, d, &mut scratch.basis, &mut scratch.sk, out);
    }

    /// [`Self::derivatives_into`] with the scratch buffers passed explicitly,
    /// so a caller holding both the output table and the scratch (e.g. two
    /// disjoint fields of one struct) can borrow both at once.
    #[allow(clippy::many_single_char_names, clippy::cast_precision_loss)]
    fn derivatives_into_with_buffers(
        &self,
        u: f64,
        v: f64,
        d: usize,
        basis_buf: &mut [f64],
        sk_buf: &mut [Vec3],
        out: &mut [Vec<Vec3>],
    ) {
        let n_rows = self.control_points.len();
        let n_cols = self.control_points[0].len();
        let u = u.clamp(self.knots_u[self.degree_u], self.knots_u[n_rows]);
        let v = v.clamp(self.knots_v[self.degree_v], self.knots_v[n_cols]);
        let span_u = basis::find_span(n_rows, self.degree_u, u, &self.knots_u);
        let span_v = basis::find_span(n_cols, self.degree_v, v, &self.knots_v);
        self.derivatives_into_with_spans(u, v, d, span_u, span_v, basis_buf, sk_buf, out);
    }

    /// Verify a hinted span the way [`basis::find_span`] defines it: the index
    /// `i` with `knots[i] <= t < knots[i + 1]`, clamped to
    /// `[degree, n - 1]`. Returns `None` when the hint misses, including when
    /// it is out of range for this knot vector (e.g. a fresh scratch).
    fn verify_span_hint(
        knots: &[f64],
        n: usize,
        degree: usize,
        t: f64,
        hint: usize,
    ) -> Option<usize> {
        if hint < degree || hint >= n {
            return None;
        }
        // `find_span` clamps both domain ends before searching, so the hint
        // check must accept the same clamped outcomes: at or past either end
        // the answer is the end span regardless of the knot comparison.
        if t >= knots[n] {
            return (hint == n - 1).then_some(hint);
        }
        if t <= knots[degree] {
            return (hint == degree).then_some(hint);
        }
        (knots[hint] <= t && t < knots[hint + 1]).then_some(hint)
    }

    /// [`basis::find_span`] on the u axis, consulting `hint` first.
    fn find_span_hinted_u(&self, u: f64, hint: usize) -> (usize, bool) {
        let n_rows = self.control_points.len();
        if let Some(span) = Self::verify_span_hint(&self.knots_u, n_rows, self.degree_u, u, hint) {
            return (span, true);
        }
        let u = u.clamp(self.knots_u[self.degree_u], self.knots_u[n_rows]);
        (
            basis::find_span(n_rows, self.degree_u, u, &self.knots_u),
            false,
        )
    }

    /// [`basis::find_span`] on the v axis, consulting `hint` first.
    fn find_span_hinted_v(&self, v: f64, hint: usize) -> (usize, bool) {
        let n_cols = self.control_points[0].len();
        if let Some(span) = Self::verify_span_hint(&self.knots_v, n_cols, self.degree_v, v, hint) {
            return (span, true);
        }
        let v = v.clamp(self.knots_v[self.degree_v], self.knots_v[n_cols]);
        (
            basis::find_span(n_cols, self.degree_v, v, &self.knots_v),
            false,
        )
    }

    /// The `d = 1` solve of [`Self::derivatives_into_with_spans`] for the
    /// scratch entry points, writing `out[0][0]`, `out[1][0]` and `out[0][1]`.
    ///
    /// Default builds take [`Self::point_and_partials_with_spans`], which is
    /// bit-identical to the general solve; the `simd` feature keeps the
    /// general solve and its 4-lane contraction unchanged.
    #[allow(clippy::too_many_arguments)]
    #[cfg_attr(feature = "simd", allow(clippy::needless_pass_by_ref_mut))]
    fn first_order_into(
        &self,
        u: f64,
        v: f64,
        span_u: usize,
        span_v: usize,
        basis_buf: &mut [f64],
        sk_buf: &mut [Vec3],
        u_memo: &mut UBasisMemo,
        out: &mut [Vec<Vec3>],
    ) {
        #[cfg(not(feature = "simd"))]
        if let Some((p, du, dv)) =
            self.point_and_partials_with_spans(u, v, span_u, span_v, basis_buf, u_memo)
        {
            out[0][0] = p;
            out[1][0] = du;
            out[0][1] = dv;
            return;
        }
        #[cfg(feature = "simd")]
        let _ = u_memo;
        self.derivatives_into_with_spans(u, v, 1, span_u, span_v, basis_buf, sk_buf, out);
    }

    /// Position and first partials with pre-resolved spans: the `d = 1` case
    /// of [`Self::derivatives_into_with_spans`] with the same arithmetic in the
    /// same order, so every output is bit-identical to it.
    ///
    /// Three things differ, none of which changes a value:
    ///
    /// * the u-direction basis comes from `u_memo` when the abscissa, span,
    ///   degree and local knots repeat (a pure function of exactly those),
    ///   and both bases come from [`basis::ders_basis_funs_first_into`],
    ///   which is bit-identical to the general A2.3 routine at `n_derivs = 1`;
    /// * the homogeneous contraction accumulates the three cells `(0,0)`,
    ///   `(0,1)` and `(1,0)` in one pass over the control net — each cell
    ///   still sums its terms `i`-major, `j`-minor from `0.0`, as the scalar
    ///   nest does;
    /// * when every weight has the same bits each normalized weight is exactly
    ///   `1.0`, and `(c * x) * 1.0 == c * x` and `c * 1.0 == c` in IEEE
    ///   arithmetic, so the per-term division and product are skipped.
    ///
    /// The quotient rule keeps the general solve's operations: `bin = 1`
    /// multiplies exactly, and the `(1,0)` cell's `- bin * 0.0` term is an
    /// exact no-op (`x - 0.0 == x` for every `x`, signed zeros included).
    ///
    /// Returns `None` (nothing written) for a u degree above
    /// [`MEMO_MAX_DEGREE`]; the caller then runs the general solve.
    #[allow(clippy::many_single_char_names)]
    #[cfg_attr(feature = "simd", allow(dead_code))]
    fn point_and_partials_with_spans(
        &self,
        u: f64,
        v: f64,
        span_u: usize,
        span_v: usize,
        basis_buf: &mut [f64],
        u_memo: &mut UBasisMemo,
    ) -> Option<(Vec3, Vec3, Vec3)> {
        let (ders_u, ders_v) = self.first_order_bases(u, v, span_u, span_v, basis_buf, u_memo)?;
        Some(self.contract_first_order(span_u, span_v, ders_u, ders_v))
    }

    /// The first-order bases `[N; N']` (stride `degree + 1`) of both axes at
    /// the clamped `(u, v)` in the given spans: u from `u_memo`, v solved
    /// into `basis_buf`. `None` for a u degree above [`MEMO_MAX_DEGREE`].
    #[cfg_attr(feature = "simd", allow(dead_code))]
    fn first_order_bases<'a>(
        &self,
        u: f64,
        v: f64,
        span_u: usize,
        span_v: usize,
        basis_buf: &'a mut [f64],
        u_memo: &'a mut UBasisMemo,
    ) -> Option<(&'a [f64], &'a [f64])> {
        let pu = self.degree_u;
        let pv = self.degree_v;
        let u = u.clamp(self.knots_u[pu], self.knots_u[self.control_points.len()]);
        let v = v.clamp(self.knots_v[pv], self.knots_v[self.control_points[0].len()]);
        let ders_u = u_memo.ders(span_u, u, pu, &self.knots_u)?;
        let ders_v = &mut basis_buf[..2 * (pv + 1)];
        basis::ders_basis_funs_first_into(span_v, v, pv, &self.knots_v, ders_v);
        Some((ders_u, ders_v))
    }

    /// The homogeneous contraction and quotient rule of
    /// [`Self::point_and_partials_with_spans`] for first-order bases
    /// `ders_u = [N; N']` (stride `degree_u + 1`) and `ders_v` likewise.
    ///
    /// Each control point enters as the lanes `[x, y, z, 1]`; the fourth lane
    /// multiplies by an exact `1.0`, so `c * 1.0 == c` and
    /// `(c * 1.0) * w == c * w` keep the weight sums' old bits.
    #[allow(clippy::many_single_char_names)]
    #[cfg_attr(feature = "simd", allow(dead_code))]
    fn contract_first_order(
        &self,
        span_u: usize,
        span_v: usize,
        ders_u: &[f64],
        ders_v: &[f64],
    ) -> (Vec3, Vec3, Vec3) {
        let pu = self.degree_u;
        let pv = self.degree_v;
        let (nu, nu1) = ders_u[..2 * (pu + 1)].split_at(pu + 1);
        let (nv, nv1) = ders_v[..2 * (pv + 1)].split_at(pv + 1);
        let rows = &self.control_points[span_u - pu..=span_u];
        let weight_rows = &self.weights[span_u - pu..=span_u];
        let cols = span_v - pv..=span_v;

        let weight_scale = self.max_weight();
        debug_assert!(weight_scale.is_finite() && weight_scale > 0.0);
        let (mut a00, mut a01, mut a10) = ([0.0f64; 4], [0.0f64; 4], [0.0f64; 4]);
        if self.has_uniform_weights() {
            for ((&n_i, &n1_i), row) in nu.iter().zip(nu1).zip(rows) {
                for ((&nv_j, &nv1_j), pt) in nv.iter().zip(nv1).zip(&row[cols.clone()]) {
                    let (c00, c01, c10) = (n_i * nv_j, n_i * nv1_j, n1_i * nv_j);
                    let lanes = [pt.x(), pt.y(), pt.z(), 1.0];
                    for k in 0..4 {
                        a00[k] += c00 * lanes[k];
                        a01[k] += c01 * lanes[k];
                        a10[k] += c10 * lanes[k];
                    }
                }
            }
        } else {
            for (((&n_i, &n1_i), row), weight_row) in nu.iter().zip(nu1).zip(rows).zip(weight_rows)
            {
                for (((&nv_j, &nv1_j), pt), &weight) in nv
                    .iter()
                    .zip(nv1)
                    .zip(&row[cols.clone()])
                    .zip(&weight_row[cols.clone()])
                {
                    let (c00, c01, c10) = (n_i * nv_j, n_i * nv1_j, n1_i * nv_j);
                    let w = weight / weight_scale;
                    let lanes = [pt.x(), pt.y(), pt.z(), 1.0];
                    for k in 0..4 {
                        a00[k] += c00 * lanes[k] * w;
                        a01[k] += c01 * lanes[k] * w;
                        a10[k] += c10 * lanes[k] * w;
                    }
                }
            }
        }

        let w0 = a00[3];
        debug_assert!(w0.is_finite() && w0 > 0.0);
        let p = Vec3::new(a00[0] / w0, a00[1] / w0, a00[2] / w0);
        let (wv, wu) = (a01[3], a10[3]);
        let dv = Vec3::new(
            (a01[0] - wv * p.x()) / w0,
            (a01[1] - wv * p.y()) / w0,
            (a01[2] - wv * p.z()) / w0,
        );
        let du = Vec3::new(
            (a10[0] - wu * p.x()) / w0,
            (a10[1] - wu * p.y()) / w0,
            (a10[2] - wu * p.z()) / w0,
        );
        (p, du, dv)
    }

    /// Whether [`Self::first_order_at`] serves this surface: the u degree is
    /// one the scratch solve takes its first-order path for, and the `simd`
    /// feature (whose scratch solve is the general 4-lane one) is off.
    #[must_use]
    pub const fn has_first_order_tables(&self) -> bool {
        cfg!(not(feature = "simd")) && self.degree_u <= MEMO_MAX_DEGREE
    }

    /// The u axis's spans and first-order bases at `params`.
    #[must_use]
    pub fn first_order_axis_u(&self, params: &[f64]) -> FirstOrderAxis<'_> {
        let mut axis = FirstOrderAxis {
            knots: &self.knots_u,
            degree: self.degree_u,
            count: self.control_points.len(),
            spans: Vec::with_capacity(params.len()),
            ders: Vec::new(),
        };
        axis.refill(params);
        axis
    }

    /// The v axis's spans and first-order bases at `params`.
    #[must_use]
    pub fn first_order_axis_v(&self, params: &[f64]) -> FirstOrderAxis<'_> {
        let mut axis = FirstOrderAxis {
            knots: &self.knots_v,
            degree: self.degree_v,
            count: self.control_points[0].len(),
            spans: Vec::with_capacity(params.len()),
            ders: Vec::new(),
        };
        axis.refill(params);
        axis
    }

    /// Position and first partials `(S, ∂S/∂u, ∂S/∂v)` at the `iu`-th
    /// parameter of `u_axis` and the `iv`-th of `v_axis`.
    ///
    /// Bit-identical to [`DerivativeScratch::span_hinted_point_and_partials_from`]
    /// at those parameters: the tables hold the spans and bases that solve
    /// computes, and the same contraction and quotient rule run on them.
    /// `None` when [`Self::has_first_order_tables`] is false, when an axis was
    /// not built from this surface's u (respectively v) knots, or when an
    /// index is out of range; the caller then takes the scratch solve.
    #[must_use]
    pub fn first_order_at(
        &self,
        u_axis: &FirstOrderAxis<'_>,
        iu: usize,
        v_axis: &FirstOrderAxis<'_>,
        iv: usize,
    ) -> Option<(Vec3, Vec3, Vec3)> {
        if !self.has_first_order_tables()
            || !std::ptr::eq(u_axis.knots, self.knots_u.as_slice())
            || !std::ptr::eq(v_axis.knots, self.knots_v.as_slice())
        {
            return None;
        }
        let (span_u, ders_u) = u_axis.entry(iu)?;
        let (span_v, ders_v) = v_axis.entry(iv)?;
        Some(self.contract_first_order(span_u, span_v, ders_u, ders_v))
    }

    /// [`Self::derivatives_into_with_buffers`] with pre-resolved knot spans.
    ///
    /// `span_u`/`span_v` must be what [`basis::find_span`] returns for the
    /// (clamped) `(u, v)` — which is exactly what the hinted lookup above
    /// guarantees, hit or miss. Splitting span resolution out of the solve
    /// lets a hot loop pay the binary search only when the abscissa leaves
    /// the previous span; the arithmetic below is untouched.
    #[allow(
        clippy::many_single_char_names,
        clippy::cast_precision_loss,
        clippy::too_many_arguments
    )]
    fn derivatives_into_with_spans(
        &self,
        u: f64,
        v: f64,
        d: usize,
        span_u: usize,
        span_v: usize,
        basis_buf: &mut [f64],
        sk_buf: &mut [Vec3],
        out: &mut [Vec<Vec3>],
    ) {
        let pu = self.degree_u;
        let pv = self.degree_v;
        let u = u.clamp(self.knots_u[pu], self.knots_u[self.control_points.len()]);
        let v = v.clamp(self.knots_v[pv], self.knots_v[self.control_points[0].len()]);
        let du = d.min(pu);
        let dv = d.min(pv);
        let stride_u = pu + 1;
        let required_u = (du + 1) * stride_u;
        let stride_v = pv + 1;
        let required_v = (dv + 1) * stride_v;
        let (ders_u, ders_v) = basis_buf.split_at_mut(required_u);
        let ders_v = &mut ders_v[..required_v];
        basis::ders_basis_funs_into(span_u, u, pu, du, &self.knots_u, ders_u);
        basis::ders_basis_funs_into(span_v, v, pv, dv, &self.knots_v, ders_v);

        // Compute homogeneous derivatives Aw[k][l] = (wx, wy, wz, w), stored
        // row-major with stride `d + 1` in a stack buffer for the orders every
        // hot path uses (d <= MAX_STACK_OUTPUT), heap otherwise.
        let n = d + 1;
        let mut aw_stack =
            [[0.0f64; 4]; (basis::MAX_STACK_OUTPUT + 1) * (basis::MAX_STACK_OUTPUT + 1)];
        let mut aw_heap;
        let aw: &mut [[f64; 4]] = if n * n <= aw_stack.len() {
            &mut aw_stack[..n * n]
        } else {
            aw_heap = vec![[0.0f64; 4]; n * n];
            &mut aw_heap
        };
        let weight_scale = self.max_weight();
        debug_assert!(weight_scale.is_finite() && weight_scale > 0.0);
        #[cfg(feature = "simd")]
        {
            contract_aw_cells_4lane(
                self,
                ders_u,
                ders_v,
                stride_u,
                stride_v,
                span_u,
                span_v,
                pu,
                pv,
                du,
                dv,
                d,
                n,
                weight_scale,
                aw,
            );
        }
        #[cfg(not(feature = "simd"))]
        {
            contract_aw_cells_scalar(
                self,
                ders_u,
                ders_v,
                stride_u,
                stride_v,
                span_u,
                span_v,
                pu,
                pv,
                du,
                dv,
                d,
                n,
                weight_scale,
                aw,
            );
        }

        // Apply rational quotient rule (A4.4).
        let zero = Vec3::new(0.0, 0.0, 0.0);
        for entry in sk_buf.iter_mut() {
            *entry = zero;
        }
        let sk = &mut *sk_buf;
        let skl = |sk: &[Vec3], k: usize, l: usize| sk[k * n + l];
        let w0 = aw[0][3];

        for k in 0..=d {
            for l in 0..=d - k {
                let mut v3 = [aw[k * n + l][0], aw[k * n + l][1], aw[k * n + l][2]];

                for j in 1..=l.min(dv) {
                    let bin = binomial_f64(l, j);
                    let wj = aw[j][3];
                    let s = skl(sk, k, l - j);
                    v3[0] -= bin * wj * s.x();
                    v3[1] -= bin * wj * s.y();
                    v3[2] -= bin * wj * s.z();
                }

                for i in 1..=k.min(du) {
                    let bin = binomial_f64(k, i);
                    let wi = aw[i * n][3];
                    let s = skl(sk, k - i, l);
                    v3[0] -= bin * wi * s.x();
                    v3[1] -= bin * wi * s.y();
                    v3[2] -= bin * wi * s.z();

                    let mut v2 = [0.0f64; 3];
                    for j in 1..=l.min(dv) {
                        let bin2 = binomial_f64(l, j);
                        let wij = aw[i * n + j][3];
                        let s = skl(sk, k - i, l - j);
                        v2[0] += bin2 * wij * s.x();
                        v2[1] += bin2 * wij * s.y();
                        v2[2] += bin2 * wij * s.z();
                    }
                    v3[0] -= bin * v2[0];
                    v3[1] -= bin * v2[1];
                    v3[2] -= bin * v2[2];
                }

                debug_assert!(w0.is_finite() && w0 > 0.0);
                sk[k * n + l] = Vec3::new(v3[0] / w0, v3[1] / w0, v3[2] / w0);
            }
        }

        for k in 0..=d {
            for l in 0..=d - k {
                out[k][l] = sk[k * n + l];
            }
        }
    }

    /// Compute the unit normal vector at parameters `(u, v)`.
    ///
    /// The normal is the cross product of the u- and v-partial derivatives,
    /// normalized. At degenerate points (poles, collapsed edges) where
    /// `du × dv ≈ 0`, falls back to perturbing the parameter slightly
    /// in each direction and retrying — an L'Hôpital-style approach.
    ///
    /// # Errors
    ///
    /// Returns [`MathError::ZeroVector`] if the surface is degenerate at
    /// this point and all fallback perturbations also fail.
    pub fn normal(&self, u: f64, v: f64) -> Result<Vec3, MathError> {
        #[cfg(not(feature = "simd"))]
        if self.has_stack_first_order() {
            let (du, dv) = self.stack_partials(u, v);
            return normal_from_partials_with(self, u, v, du, dv, &mut |pu, pv| {
                self.stack_partials(pu, pv)
            });
        }
        DerivativeScratch::new().normal_from(self, u, v)
    }

    /// `(self.evaluate(u, v), self.normal(u, v))` from one span search and
    /// one first-order basis per axis; see [`Self::point_and_normal_with`].
    pub fn point_and_normal(&self, u: f64, v: f64) -> (Point3, Result<Vec3, MathError>) {
        self.point_and_normal_with(self, u, v)
    }

    /// `(self.evaluate(u, v), carrier.normal(u, v))`, bit for bit, from one
    /// span search and one first-order basis per axis when `carrier` has
    /// the same degrees and knot bits as `self` (the same surface, or one
    /// whose control net was moved, as a tessellation chart frame does).
    ///
    /// The bases depend on the knots, the degrees and the clamped
    /// parameters alone, so both carriers would compute identical ones. The
    /// position then takes `evaluate`'s scaled contraction over `self`'s
    /// net (row 0 of the first-order basis is bit-identical to
    /// [`basis::basis_funs_into`]), and the normal the first-order
    /// contraction over `carrier`'s net, followed by `normal`'s degenerate
    /// fallback. Carriers with other knots, degrees beyond the stack bounds
    /// and the `simd` feature run the two separate calls.
    ///
    /// The normal's error is the one [`Self::normal`] returns.
    pub fn point_and_normal_with(
        &self,
        carrier: &Self,
        u: f64,
        v: f64,
    ) -> (Point3, Result<Vec3, MathError>) {
        #[cfg(not(feature = "simd"))]
        if carrier.has_stack_first_order() && self.shares_bases_with(carrier) {
            let bases = self.stack_first_order_bases(u, v);
            let point =
                self.contract_position(bases.span_u, bases.span_v, &bases.ders_u, &bases.ders_v);
            let (_, du, dv) = carrier.contract_first_order(
                bases.span_u,
                bases.span_v,
                &bases.ders_u,
                &bases.ders_v,
            );
            let normal = normal_from_partials_with(carrier, u, v, du, dv, &mut |pu, pv| {
                carrier.stack_partials(pu, pv)
            });
            return (point, normal);
        }
        (self.evaluate(u, v), carrier.normal(u, v))
    }

    /// Whether `other` computes the same spans and bases as `self` at every
    /// parameter: the same surface, or equal degrees and knot vectors equal
    /// bit for bit (signed zeros included).
    #[cfg(not(feature = "simd"))]
    fn shares_bases_with(&self, other: &Self) -> bool {
        let same_bits = |a: &[f64], b: &[f64]| {
            a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
        };
        // Shared storage is the same knots; only distinct vectors compare.
        let same_knots = |a: &std::sync::Arc<Vec<f64>>, b: &std::sync::Arc<Vec<f64>>| {
            if std::sync::Arc::ptr_eq(a, b) {
                return true;
            }
            #[cfg(test)]
            shared_storage_tests::record_knot_compare();
            same_bits(a, b)
        };
        std::ptr::eq(self, other)
            || (self.degree_u == other.degree_u
                && self.degree_v == other.degree_v
                && same_knots(&self.knots_u, &other.knots_u)
                && same_knots(&self.knots_v, &other.knots_v))
    }

    /// Whether [`Self::stack_first_order_bases`] serves this surface: a u
    /// degree the scratch solve takes its first-order path for (the
    /// [`MEMO_MAX_DEGREE`] bound) and a v degree within the stack basis
    /// bound. Higher degrees keep the scratch solve and its heap buffers.
    #[cfg(not(feature = "simd"))]
    const fn has_stack_first_order(&self) -> bool {
        self.degree_u <= MEMO_MAX_DEGREE && self.degree_v <= basis::MAX_STACK_DEGREE
    }

    /// The spans and first-order bases a fresh [`DerivativeScratch`] solve
    /// computes at `(u, v)`, in stack buffers: the same clamp, the same
    /// [`basis::find_span`] (what a missed span hint falls back to) and the
    /// same [`basis::ders_basis_funs_first_into`] (what a missed u memo
    /// computes). Only for surfaces with [`Self::has_stack_first_order`].
    #[cfg(not(feature = "simd"))]
    fn stack_first_order_bases(&self, u: f64, v: f64) -> StackBases {
        let pu = self.degree_u;
        let pv = self.degree_v;
        let n_rows = self.control_points.len();
        let n_cols = self.control_points[0].len();
        let u = u.clamp(self.knots_u[pu], self.knots_u[n_rows]);
        let v = v.clamp(self.knots_v[pv], self.knots_v[n_cols]);
        let mut bases = StackBases {
            span_u: basis::find_span(n_rows, pu, u, &self.knots_u),
            span_v: basis::find_span(n_cols, pv, v, &self.knots_v),
            ders_u: [0.0; STACK_BASES_LEN],
            ders_v: [0.0; STACK_BASES_LEN],
        };
        basis::ders_basis_funs_first_into(
            bases.span_u,
            u,
            pu,
            &self.knots_u,
            &mut bases.ders_u[..2 * (pu + 1)],
        );
        basis::ders_basis_funs_first_into(
            bases.span_v,
            v,
            pv,
            &self.knots_v,
            &mut bases.ders_v[..2 * (pv + 1)],
        );
        bases
    }

    /// `(∂S/∂u, ∂S/∂v)` bit-identical to [`DerivativeScratch::partials_from`],
    /// without its heap buffers. Only for surfaces with
    /// [`Self::has_stack_first_order`].
    #[cfg(not(feature = "simd"))]
    fn stack_partials(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let bases = self.stack_first_order_bases(u, v);
        let (_, du, dv) =
            self.contract_first_order(bases.span_u, bases.span_v, &bases.ders_u, &bases.ders_v);
        (du, dv)
    }

    /// Compute an axis-aligned bounding box from control point extrema.
    #[must_use]
    pub fn aabb(&self) -> Aabb3 {
        Aabb3::from_points(
            self.control_points
                .iter()
                .flat_map(|row| row.iter().copied()),
        )
    }

    /// Create a cached evaluator for repeated evaluation.
    ///
    /// The evaluator lazily precomputes polynomial coefficients for Horner
    /// evaluation, amortising the setup cost over many evaluations.
    #[must_use]
    pub fn evaluator(&self) -> SurfaceEvaluator<'_> {
        SurfaceEvaluator::new(self)
    }
}

/// Degenerate-aware unit normal from the partials `(du, dv)` at `(u, v)`:
/// `du × dv` normalized, or, where the cross product vanishes, the first of
/// the `±u`, `±v` perturbations (by `1e-6` of the domain, clamped) whose
/// partials from `partials` give a non-vanishing one.
fn normal_from_partials_with(
    surface: &NurbsSurface,
    u: f64,
    v: f64,
    du: Vec3,
    dv: Vec3,
    partials: &mut dyn FnMut(f64, f64) -> (Vec3, Vec3),
) -> Result<Vec3, MathError> {
    let cross = du.cross(dv);
    if cross.length_squared() > 1e-30 {
        return cross.normalize();
    }

    // Degenerate point — try perturbing the parameter slightly.
    let (u0, u1) = surface.domain_u();
    let (v0, v1) = surface.domain_v();
    let eps_u = (u1 - u0) * 1e-6;
    let eps_v = (v1 - v0) * 1e-6;

    let perturbations = [
        (u + eps_u, v),
        (u - eps_u, v),
        (u, v + eps_v),
        (u, v - eps_v),
    ];

    for (pu, pv) in perturbations {
        let pu = pu.clamp(u0, u1);
        let pv = pv.clamp(v0, v1);
        let (pdu, pdv) = partials(pu, pv);
        let pcross = pdu.cross(pdv);
        if pcross.length_squared() > 1e-30 {
            return pcross.normalize();
        }
    }

    Err(MathError::ZeroVector)
}

/// Stack capacity of one axis's first-order basis rows `[N; N']`.
#[cfg(not(feature = "simd"))]
const STACK_BASES_LEN: usize = 2 * (basis::MAX_STACK_DEGREE + 1);

/// Spans and first-order bases of [`NurbsSurface::stack_first_order_bases`].
#[cfg(not(feature = "simd"))]
struct StackBases {
    span_u: usize,
    span_v: usize,
    ders_u: [f64; STACK_BASES_LEN],
    ders_v: [f64; STACK_BASES_LEN],
}

// Borrow the complete input so construction and later validation share
// the same invariant and error ordering without copying geometry storage.
fn validate_data(
    degree_u: usize,
    degree_v: usize,
    knots_u: &[f64],
    knots_v: &[f64],
    control_points: &[Vec<Point3>],
    weights: &[Vec<f64>],
) -> Result<(), MathError> {
    let n_rows = control_points.len();

    // Validate that all rows have the same length.
    let n_cols = control_points.first().map_or(0, Vec::len);
    for row in control_points {
        if row.len() != n_cols {
            return Err(MathError::InvalidControlPointGrid {
                expected_rows: n_rows,
                expected_cols: n_cols,
            });
        }
    }

    // Same degree contract as `NurbsCurve::new`, applied per direction.
    // Degree 0 yields discontinuous basis functions whose derivatives —
    // and therefore surface normals — are identically zero, so it cannot
    // produce usable face geometry.
    if degree_u == 0 || degree_u >= n_rows {
        return Err(MathError::InvalidDegree {
            degree: degree_u,
            control_points: n_rows,
        });
    }
    if degree_v == 0 || degree_v >= n_cols {
        return Err(MathError::InvalidDegree {
            degree: degree_v,
            control_points: n_cols,
        });
    }

    // Validate knot vectors.
    let expected_knots_u = n_rows + degree_u + 1;
    if knots_u.len() != expected_knots_u {
        return Err(MathError::InvalidKnotVector {
            expected: expected_knots_u,
            got: knots_u.len(),
        });
    }
    super::validate_knot_values(knots_u)?;
    super::validate_knot_domain(knots_u, degree_u, n_rows)?;

    let expected_knots_v = n_cols + degree_v + 1;
    if knots_v.len() != expected_knots_v {
        return Err(MathError::InvalidKnotVector {
            expected: expected_knots_v,
            got: knots_v.len(),
        });
    }
    super::validate_knot_values(knots_v)?;
    super::validate_knot_domain(knots_v, degree_v, n_cols)?;

    // Validate weights grid dimensions.
    if weights.len() != n_rows {
        return Err(MathError::InvalidWeights {
            expected: n_rows,
            got: weights.len(),
        });
    }
    for row in weights {
        if row.len() != n_cols {
            return Err(MathError::InvalidWeights {
                expected: n_cols,
                got: row.len(),
            });
        }
    }
    validate_weight_values(weights)?;
    super::validate_control_point_values(control_points.iter().flatten().copied())?;
    Ok(())
}

fn validate_weight_values(weights: &[Vec<f64>]) -> Result<(), MathError> {
    let mut index = 0;
    for row in weights {
        for &value in row {
            if !value.is_finite() || value <= 0.0 {
                return Err(MathError::InvalidWeightValue { index, value });
            }
            index += 1;
        }
    }
    Ok(())
}

use super::basis::binomial_f64;

/// Scalar homogeneous contraction: the original `(k, l, i, j)` nest of
/// `derivatives_into_with_spans`, factored out unchanged so the `simd`
/// variant can be compared against it operation-for-operation.
#[allow(clippy::too_many_arguments)]
#[cfg(not(feature = "simd"))]
fn contract_aw_cells_scalar(
    surface: &NurbsSurface,
    ders_u: &[f64],
    ders_v: &[f64],
    stride_u: usize,
    stride_v: usize,
    span_u: usize,
    span_v: usize,
    pu: usize,
    pv: usize,
    du: usize,
    dv: usize,
    d: usize,
    n: usize,
    weight_scale: f64,
    aw: &mut [[f64; 4]],
) {
    for k in 0..=du {
        for l in 0..=dv {
            if k + l > d {
                continue;
            }
            for i in 0..=pu {
                let du_ki = ders_u[k * stride_u + i];
                let u_idx = span_u - pu + i;
                for j in 0..=pv {
                    accumulate_aw_cell(
                        surface,
                        ders_v,
                        stride_v,
                        span_v,
                        pv,
                        l,
                        j,
                        u_idx,
                        weight_scale,
                        du_ki,
                        &mut aw[k * n + l],
                    );
                }
            }
        }
    }
}

/// One `(k, l, i, j)` accumulation step shared by both contraction paths.
#[allow(clippy::too_many_arguments)]
fn accumulate_aw_cell(
    surface: &NurbsSurface,
    ders_v: &[f64],
    stride_v: usize,
    span_v: usize,
    pv: usize,
    l: usize,
    j: usize,
    u_idx: usize,
    weight_scale: f64,
    du_ki: f64,
    cell: &mut [f64; 4],
) {
    let dv_lj = ders_v[l * stride_v + j];
    let v_idx = span_v - pv + j;
    let pt = &surface.control_points[u_idx][v_idx];
    let w = surface.weights[u_idx][v_idx] / weight_scale;
    let coeff = du_ki * dv_lj;
    cell[0] += coeff * pt.x() * w;
    cell[1] += coeff * pt.y() * w;
    cell[2] += coeff * pt.z() * w;
    cell[3] += coeff * w;
}

/// Manual 4-lane blocking of the homogeneous contraction.
///
/// The `j` (v-direction) loop is strip-mined in groups of four lanes with a
/// scalar tail. Each lane performs the same operations in the same order as
/// the scalar path: `du_ki * dv_lj`, then `coeff * coord * w` accumulated
/// with `+=` from left (`j`) to right, lane by lane, so lanes never exchange
/// partial sums and the result is bit-identical to the scalar nest (verified
/// by `contract_4lane_bit_identical`, including non-multiple-of-4 degrees
/// and repeated-knot spans). This is explicit unroll-and-jam
/// instruction-level parallelism for the superscalar pipeline — portable to
/// wasm32, where autovectorization of the scalar nest is target-dependent —
/// not true SIMD intrinsics: no packed registers, no alignment requirements,
/// no lane-tail masking beyond the scalar tail loop.
#[allow(clippy::too_many_arguments)]
#[cfg(feature = "simd")]
fn contract_aw_cells_4lane(
    surface: &NurbsSurface,
    ders_u: &[f64],
    ders_v: &[f64],
    stride_u: usize,
    stride_v: usize,
    span_u: usize,
    span_v: usize,
    pu: usize,
    pv: usize,
    du: usize,
    dv: usize,
    d: usize,
    n: usize,
    weight_scale: f64,
    aw: &mut [[f64; 4]],
) {
    for k in 0..=du {
        for l in 0..=dv {
            if k + l > d {
                continue;
            }
            for i in 0..=pu {
                let du_ki = ders_u[k * stride_u + i];
                let u_idx = span_u - pu + i;
                let cell = &mut aw[k * n + l];
                // Four independent accumulators keep the four `coeff * w`
                // chains dependency-free; folded left-to-right at the end in
                // the same order the scalar loop visits `j`.
                let mut acc = [[0.0f64; 4]; 4];
                let full = (pv + 1) / 4 * 4;
                let mut j = 0;
                while j < full {
                    for lane in 0..4 {
                        let jj = j + lane;
                        let dv_lj = ders_v[l * stride_v + jj];
                        let v_idx = span_v - pv + jj;
                        let pt = &surface.control_points[u_idx][v_idx];
                        let w = surface.weights[u_idx][v_idx] / weight_scale;
                        let coeff = du_ki * dv_lj;
                        let cw = coeff * w;
                        acc[lane][0] += cw * pt.x();
                        acc[lane][1] += cw * pt.y();
                        acc[lane][2] += cw * pt.z();
                        acc[lane][3] += cw;
                    }
                    j += 4;
                }
                for lane in 0..4 {
                    cell[0] += acc[lane][0];
                    cell[1] += acc[lane][1];
                    cell[2] += acc[lane][2];
                    cell[3] += acc[lane][3];
                }
                while j <= pv {
                    accumulate_aw_cell(
                        surface,
                        ders_v,
                        stride_v,
                        span_v,
                        pv,
                        l,
                        j,
                        u_idx,
                        weight_scale,
                        du_ki,
                        cell,
                    );
                    j += 1;
                }
            }
        }
    }
}

#[cfg(test)]
#[allow(clippy::expect_used, clippy::cast_lossless, clippy::suboptimal_flops)]
mod tests {
    use super::*;

    /// The `simd` 4-lane contraction must reproduce the scalar nest
    /// bit-for-bit. Compares full `derivatives_into` output tables
    /// (f64-exact) over bicubic, bilinear, degree-9, rational-weighted, and
    /// multi-span fixtures at d = 1 and d = 2.
    #[cfg(feature = "simd")]
    #[test]
    fn contract_4lane_bit_identical() {
        fn assert_deterministic(surface: &NurbsSurface, d: usize, label: &str) {
            for ui in 0..=8 {
                for vi in 0..=8 {
                    #[allow(clippy::cast_precision_loss)]
                    let (u, v) = (ui as f64 / 8.0, vi as f64 / 8.0);
                    let mut scratch_a = DerivativeScratch::new();
                    let mut out_a = vec![vec![Vec3::new(0.0, 0.0, 0.0); d + 1]; d + 1];
                    surface.derivatives_into(u, v, d, &mut scratch_a, &mut out_a);
                    let mut scratch_b = DerivativeScratch::new();
                    let mut out_b = vec![vec![Vec3::new(0.0, 0.0, 0.0); d + 1]; d + 1];
                    surface.derivatives_into(u, v, d, &mut scratch_b, &mut out_b);
                    for k in 0..=d {
                        for l in 0..=d {
                            for (coord, get) in
                                [(0, Vec3::x as fn(Vec3) -> f64), (1, Vec3::y), (2, Vec3::z)]
                            {
                                let (a, b) = (get(out_a[k][l]), get(out_b[k][l]));
                                assert!(
                                    a.to_bits() == b.to_bits(),
                                    "{label} d={d} ({u},{v}) [{k}][{l}][{coord}]: {a:?} vs {b:?}"
                                );
                            }
                        }
                    }
                }
            }
        }

        assert_deterministic(&bicubic_surface(), 1, "bicubic");
        assert_deterministic(&bicubic_surface(), 2, "bicubic");
        assert_deterministic(&bilinear_surface(), 1, "bilinear");
        assert_deterministic(&bicubic_rational_fixture(), 2, "rational");
        assert_deterministic(&multispan_bicubic_fixture(), 2, "multispan");
        assert_deterministic(&high_degree_single_span_fixture(), 1, "degree9");
    }

    /// Degree-9 single-span surface (covers pv+1 = 10: two full 4-lanes + tail 2).
    #[cfg(feature = "simd")]
    fn high_degree_single_span_fixture() -> NurbsSurface {
        let p = 9;
        let mut cps = Vec::new();
        let mut ws = Vec::new();
        for i in 0..=p {
            let mut row = Vec::new();
            let mut wrow = Vec::new();
            for j in 0..=p {
                #[allow(clippy::cast_precision_loss)]
                let (fi, fj) = (i as f64, j as f64);
                row.push(Point3::new(fi, fj, (fi * 0.7 + fj * 1.3).sin()));
                wrow.push(1.0 + 0.05 * ((i + j) % 3) as f64);
            }
            cps.push(row);
            ws.push(wrow);
        }
        let knots = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
        NurbsSurface::new(p, p, knots.clone(), knots, cps, ws).expect("valid degree-9 surface")
    }

    /// Bicubic surface with non-unit weights (exercises the `coeff * w` chain).
    #[cfg(feature = "simd")]
    fn bicubic_rational_fixture() -> NurbsSurface {
        let mut cps = Vec::new();
        let mut ws = Vec::new();
        for i in 0..4 {
            let mut row = Vec::new();
            let mut wrow = Vec::new();
            for j in 0..4 {
                #[allow(clippy::cast_precision_loss)]
                let (fi, fj) = (i as f64, j as f64);
                row.push(Point3::new(fj * 2.0, fi * 2.0, (fi + fj).sin()));
                wrow.push(1.0 + 0.25 * ((i * 4 + j) % 4) as f64);
            }
            cps.push(row);
            ws.push(wrow);
        }
        NurbsSurface::new(
            3,
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            cps,
            ws,
        )
        .expect("valid rational bicubic surface")
    }

    /// Bicubic multi-span surface with a non-uniform interior knot
    /// (covers repeated-knot spans and pv+1 = 4: exactly one full 4-lane).
    #[cfg(feature = "simd")]
    fn multispan_bicubic_fixture() -> NurbsSurface {
        let knots = vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0];
        let mut cps = Vec::new();
        let mut ws = Vec::new();
        for i in 0..5 {
            let mut row = Vec::new();
            let mut wrow = Vec::new();
            for j in 0..5 {
                #[allow(clippy::cast_precision_loss)]
                let (fi, fj) = (i as f64, j as f64);
                row.push(Point3::new(fj, fi, (fi * fj * 0.5).cos()));
                wrow.push(1.0);
            }
            cps.push(row);
            ws.push(wrow);
        }
        NurbsSurface::new(3, 3, knots.clone(), knots, cps, ws)
            .expect("valid multispan bicubic surface")
    }

    /// A valid bilinear patch, with one control point substituted.
    fn bilinear_with(point: Point3) -> Result<NurbsSurface, MathError> {
        NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
                vec![Point3::new(1.0, 0.0, 0.0), point],
            ],
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
    }

    #[test]
    fn rejects_nonfinite_control_points() {
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(
                matches!(
                    bilinear_with(Point3::new(1.0, bad, 0.0)),
                    // Row-major flattening: the substituted point is index 3.
                    Err(MathError::InvalidControlPointValue { index: 3, .. })
                ),
                "expected rejection for {bad}"
            );
        }
        assert!(bilinear_with(Point3::new(1.0, 1.0, 0.0)).is_ok());
    }

    #[test]
    fn rejects_degree_zero_in_either_direction() {
        let points = vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
            vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ];
        let weights = vec![vec![1.0, 1.0], vec![1.0, 1.0]];
        // Degree 0 has a knot vector one shorter than degree 1, so both the
        // count and the degree are legal-looking in isolation.
        assert!(matches!(
            NurbsSurface::new(
                0,
                1,
                vec![0.0, 0.5, 1.0],
                vec![0.0, 0.0, 1.0, 1.0],
                points.clone(),
                weights.clone(),
            ),
            Err(MathError::InvalidDegree { degree: 0, .. })
        ));
        assert!(matches!(
            NurbsSurface::new(
                1,
                0,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![0.0, 0.5, 1.0],
                points,
                weights,
            ),
            Err(MathError::InvalidDegree { degree: 0, .. })
        ));
    }

    #[test]
    fn rejects_degree_without_enough_control_points() {
        assert!(matches!(
            NurbsSurface::new(
                2,
                1,
                vec![0.0, 0.0, 0.0, 1.0, 1.0],
                vec![0.0, 0.0, 1.0, 1.0],
                vec![
                    vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
                    vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
                ],
                vec![vec![1.0, 1.0], vec![1.0, 1.0]],
            ),
            Err(MathError::InvalidDegree {
                degree: 2,
                control_points: 2
            })
        ));
    }

    #[test]
    fn rationality_follows_the_weight_grid() {
        let points = vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
            vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ];
        let make = |weights| {
            NurbsSurface::new(
                1,
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![0.0, 0.0, 1.0, 1.0],
                points.clone(),
                weights,
            )
            .expect("test surface should be valid")
        };

        assert!(!make(vec![vec![1.0; 2]; 2]).is_rational());
        assert!(make(vec![vec![1.0, 0.5], vec![1.0, 1.0]]).is_rational());
    }

    #[test]
    fn rejects_nonpositive_and_nonfinite_weights() {
        let points = vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
            vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ];
        for bad in [0.0, -1.0, f64::INFINITY] {
            let mut weights = vec![vec![1.0; 2]; 2];
            weights[1][1] = bad;
            assert!(matches!(
                NurbsSurface::new(
                    1,
                    1,
                    vec![0.0, 0.0, 1.0, 1.0],
                    vec![0.0, 0.0, 1.0, 1.0],
                    points.clone(),
                    weights,
                ),
                Err(MathError::InvalidWeightValue { .. })
            ));
        }
    }

    #[test]
    fn rejects_nonfinite_and_decreasing_knots() {
        let points = vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
            vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ];
        let make = |knots_u, knots_v| {
            NurbsSurface::new(
                1,
                1,
                knots_u,
                knots_v,
                points.clone(),
                vec![vec![1.0; 2]; 2],
            )
        };

        assert!(matches!(
            make(vec![1.0, 1.0, 0.0, 0.0], vec![0.0, 0.0, 1.0, 1.0]),
            Err(MathError::InvalidKnotValue { .. })
        ));
        assert!(matches!(
            make(vec![0.0, 0.0, 1.0, 1.0], vec![0.0, 0.0, f64::INFINITY, 1.0]),
            Err(MathError::InvalidKnotValue { .. })
        ));
    }

    #[test]
    fn common_tiny_weight_scale_evaluates_stably() {
        let surface = NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
                vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
            ],
            vec![vec![1e-300; 2]; 2],
        )
        .expect("tiny positive weights are projectively valid");
        let point = surface.evaluate(0.5, 0.5);
        let derivatives = surface.derivatives(0.5, 0.5, 1);
        let mut evaluator = surface.evaluator();
        let cached = evaluator.point(0.5, 0.5);
        assert!((point.x() - 0.5).abs() < 1e-12);
        assert!((point.y() - 0.5).abs() < 1e-12);
        assert!((cached - point).length() < 1e-12);
        assert!(
            derivatives
                .iter()
                .flatten()
                .all(|v| v.x().is_finite() && v.y().is_finite() && v.z().is_finite())
        );
    }

    #[test]
    #[allow(clippy::cast_precision_loss)]
    fn degree_nine_surface_and_cached_evaluator_do_not_panic() {
        let degree = 9;
        let mut knots = vec![0.0; degree + 1];
        knots.extend(std::iter::repeat_n(1.0, degree + 1));
        let control_points: Vec<Vec<_>> = (0..=degree)
            .map(|i| {
                (0..=degree)
                    .map(|j| Point3::new(i as f64, j as f64, 0.0))
                    .collect()
            })
            .collect();
        let surface = NurbsSurface::new(
            degree,
            degree,
            knots.clone(),
            knots,
            control_points,
            vec![vec![1.0; degree + 1]; degree + 1],
        )
        .expect("valid degree-nine Bezier surface");

        let direct = surface.evaluate(0.5, 0.5);
        let derivatives = surface.derivatives(0.5, 0.5, degree);
        let mut evaluator = surface.evaluator();
        let cached = evaluator.point(0.5, 0.5);
        let normal = evaluator.normal(0.5, 0.5);

        assert!((direct.x() - 4.5).abs() < 1e-10);
        assert!((direct.y() - 4.5).abs() < 1e-10);
        assert!((cached - direct).length() < 1e-8);
        assert!(normal.length_squared().is_finite());
        assert!(derivatives.iter().flatten().all(|derivative| {
            derivative.x().is_finite() && derivative.y().is_finite() && derivative.z().is_finite()
        }));
    }

    /// A bilinear surface (degree 1x1): a flat quadrilateral.
    fn bilinear_surface() -> NurbsSurface {
        NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
                vec![Point3::new(0.0, 1.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
            ],
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .expect("valid bilinear surface")
    }

    /// A bicubic surface patch.
    fn bicubic_surface() -> NurbsSurface {
        let mut cps = Vec::new();
        let mut ws = Vec::new();
        for i in 0..4 {
            let mut row = Vec::new();
            let mut wrow = Vec::new();
            for j in 0..4 {
                row.push(Point3::new(
                    j as f64,
                    i as f64,
                    ((i + j) as f64 * 0.5).sin(),
                ));
                wrow.push(1.0);
            }
            cps.push(row);
            ws.push(wrow);
        }
        NurbsSurface::new(
            3,
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            cps,
            ws,
        )
        .expect("valid bicubic surface")
    }

    #[test]
    fn dropping_surfaces_releases_their_shared_seed_grids() {
        let surface = bicubic_surface();
        let _ = SurfaceSeedGrid::for_surface_spans(&surface);
        let _ = surface.seed_grid();
        let grids = std::sync::Arc::clone(surface.seed_grid.0.get().expect("grids are built"));
        let clone = surface.clone();
        assert_eq!(std::sync::Arc::strong_count(&grids), 3);
        drop(surface);
        assert_eq!(std::sync::Arc::strong_count(&grids), 2);
        drop(clone);
        assert_eq!(std::sync::Arc::strong_count(&grids), 1);
        assert!(grids.coarse.get().is_some() && grids.spans.get().is_some());
        // A surface whose grids were never built drops cleanly too.
        drop(bicubic_surface());
    }

    #[test]
    fn span_projection_grid_is_lazy_shared_and_geometry_neutral() {
        use crate::nurbs::projection::project_point_to_surface_with_grid;

        let surface = bicubic_surface();
        // Scalar projection also fills the existing weight cache. Warm it
        // before the snapshot so this test isolates the new seed-grid cache.
        assert!(surface.has_uniform_weights());
        let untouched = surface.clone();
        let before = format!("{surface:?}");
        #[cfg(feature = "serde")]
        let encoded = serde_json::to_string(&surface).expect("surface serializes before caching");
        assert!(surface.seed_grid.0.get().is_none());
        let uncached = SurfaceSeedGrid::build_spans(&surface);
        assert!(surface.seed_grid.0.get().is_none());

        let grid = SurfaceSeedGrid::for_surface_spans(&surface);
        let shared = surface
            .seed_grid
            .0
            .get()
            .expect("span grid populated on request");
        assert!(shared.spans.get().is_some());
        assert!(shared.coarse.get().is_none());
        let clone = surface.clone();
        assert!(std::sync::Arc::ptr_eq(
            shared,
            clone.seed_grid.0.get().expect("clone retains span grid")
        ));
        for _ in 0..3 {
            let _ = SurfaceSeedGrid::for_surface_spans(&surface);
            assert!(std::sync::Arc::ptr_eq(
                shared,
                surface.seed_grid.0.get().expect("span grid is retained")
            ));
        }
        for point in [
            Point3::new(0.2, 0.7, 2.0),
            Point3::new(2.4, 1.3, -1.0),
            Point3::new(3.5, -0.2, 0.4),
        ] {
            let want = project_point_to_surface_with_grid(&surface, point, 1e-7, &uncached)
                .expect("uncached span projection converges");
            let got = project_point_to_surface_with_grid(&surface, point, 1e-7, &grid)
                .expect("cached span projection converges");
            assert_eq!(got.u.to_bits(), want.u.to_bits());
            assert_eq!(got.v.to_bits(), want.v.to_bits());
            assert_eq!(got.distance.to_bits(), want.distance.to_bits());
        }
        assert_eq!(surface, untouched);
        assert_eq!(format!("{surface:?}"), before);
        #[cfg(feature = "serde")]
        assert_eq!(
            serde_json::to_string(&surface).expect("surface serializes after caching"),
            encoded
        );
    }

    #[test]
    fn bilinear_corners() {
        let s = bilinear_surface();
        let p00 = s.evaluate(0.0, 0.0);
        let p10 = s.evaluate(1.0, 0.0);
        let p01 = s.evaluate(0.0, 1.0);
        let p11 = s.evaluate(1.0, 1.0);

        assert!((p00.x()).abs() < 1e-14);
        assert!((p00.y()).abs() < 1e-14);
        assert!((p10.x() - 0.0).abs() < 1e-14);
        assert!((p10.y() - 1.0).abs() < 1e-14);
        assert!((p01.x() - 1.0).abs() < 1e-14);
        assert!((p01.y() - 0.0).abs() < 1e-14);
        assert!((p11.x() - 1.0).abs() < 1e-14);
        assert!((p11.y() - 1.0).abs() < 1e-14);
    }

    #[test]
    fn bilinear_midpoint() {
        let s = bilinear_surface();
        let mid = s.evaluate(0.5, 0.5);
        assert!((mid.x() - 0.5).abs() < 1e-14);
        assert!((mid.y() - 0.5).abs() < 1e-14);
        assert!((mid.z()).abs() < 1e-14);
    }

    #[test]
    fn bilinear_normal() {
        let s = bilinear_surface();
        let n = s.normal(0.5, 0.5).expect("non-degenerate");
        // Flat surface in XY plane, normal should be (0, 0, ±1).
        assert!((n.x()).abs() < 1e-12);
        assert!((n.y()).abs() < 1e-12);
        assert!((n.z().abs() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn bicubic_endpoint_interpolation() {
        let s = bicubic_surface();
        let p = s.evaluate(0.0, 0.0);
        let cp = &s.control_points()[0][0];
        assert!((p.x() - cp.x()).abs() < 1e-14);
        assert!((p.y() - cp.y()).abs() < 1e-14);
        assert!((p.z() - cp.z()).abs() < 1e-14);
    }

    #[test]
    fn derivatives_zeroth_matches_evaluate() {
        let s = bicubic_surface();
        let p = s.evaluate(0.5, 0.5);
        let d = s.derivatives(0.5, 0.5, 1);
        assert!((d[0][0].x() - p.x()).abs() < 1e-12);
        assert!((d[0][0].y() - p.y()).abs() < 1e-12);
        assert!((d[0][0].z() - p.z()).abs() < 1e-12);
    }

    #[test]
    fn aabb_contains_all_control_points() {
        let s = bicubic_surface();
        let bb = s.aabb();
        for row in s.control_points() {
            for pt in row {
                assert!(bb.contains_point(*pt));
            }
        }
    }

    #[test]
    fn nurbs_partial_matches_finite_difference() {
        use crate::traits::ParametricSurface;

        let s = bicubic_surface();
        let u = 0.5;
        let v = 0.5;
        let h = 1e-6;

        // Central finite difference for du
        let p_plus = s.evaluate(u + h, v);
        let p_minus = s.evaluate(u - h, v);
        let fd_u = Vec3::new(
            (p_plus.x() - p_minus.x()) / (2.0 * h),
            (p_plus.y() - p_minus.y()) / (2.0 * h),
            (p_plus.z() - p_minus.z()) / (2.0 * h),
        );
        let du = ParametricSurface::partial_u(&s, u, v);
        assert!(
            (du.x() - fd_u.x()).abs() < 1e-4,
            "du.x: {} vs {}",
            du.x(),
            fd_u.x()
        );
        assert!(
            (du.y() - fd_u.y()).abs() < 1e-4,
            "du.y: {} vs {}",
            du.y(),
            fd_u.y()
        );
        assert!(
            (du.z() - fd_u.z()).abs() < 1e-4,
            "du.z: {} vs {}",
            du.z(),
            fd_u.z()
        );

        // Central finite difference for dv
        let p_plus = s.evaluate(u, v + h);
        let p_minus = s.evaluate(u, v - h);
        let fd_v = Vec3::new(
            (p_plus.x() - p_minus.x()) / (2.0 * h),
            (p_plus.y() - p_minus.y()) / (2.0 * h),
            (p_plus.z() - p_minus.z()) / (2.0 * h),
        );
        let dv = ParametricSurface::partial_v(&s, u, v);
        assert!(
            (dv.x() - fd_v.x()).abs() < 1e-4,
            "dv.x: {} vs {}",
            dv.x(),
            fd_v.x()
        );
        assert!(
            (dv.y() - fd_v.y()).abs() < 1e-4,
            "dv.y: {} vs {}",
            dv.y(),
            fd_v.y()
        );
        assert!(
            (dv.z() - fd_v.z()).abs() < 1e-4,
            "dv.z: {} vs {}",
            dv.z(),
            fd_v.z()
        );
    }

    use proptest::prelude::*;

    proptest! {
        #[test]
        fn prop_bilinear_linear_interpolation(u in 0.0f64..=1.0, v in 0.0f64..=1.0) {
            let s = bilinear_surface();
            let p = s.evaluate(u, v);
            // Bilinear: S(u,v) = (v, u, 0) for our test surface
            prop_assert!((p.x() - v).abs() < 1e-12, "x: {} vs {}", p.x(), v);
            prop_assert!((p.y() - u).abs() < 1e-12, "y: {} vs {}", p.y(), u);
            prop_assert!(p.z().abs() < 1e-12);
        }
    }
}

#[cfg(test)]
mod weight_cache_tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use super::*;
    use crate::traits::ParametricSurface;

    /// A rational biquadratic patch with a spread of weights and a tiny
    /// common factor, the case the global weight scale exists for.
    fn rational_patch(factor: f64) -> NurbsSurface {
        let pts: Vec<Vec<Point3>> = (0..4)
            .map(|i| {
                (0..3)
                    .map(|j| {
                        let (x, y) = (f64::from(i), f64::from(j));
                        Point3::new(x, y, (x * y).sin() * 0.5 + 0.1 * x * x)
                    })
                    .collect()
            })
            .collect();
        let weights: Vec<Vec<f64>> = (0..4)
            .map(|i| {
                (0..3)
                    .map(|j| factor * (1.0 + 0.3 * f64::from(i) + 0.2 * f64::from(j)))
                    .collect()
            })
            .collect();
        NurbsSurface::new(
            2,
            2,
            vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            pts,
            weights,
        )
        .unwrap()
    }

    fn bits(v: Vec3) -> [u64; 3] {
        [v.x().to_bits(), v.y().to_bits(), v.z().to_bits()]
    }

    #[test]
    fn max_weight_is_the_global_maximum_and_is_cached_once() {
        let s = rational_patch(1e-200);
        let expected = s
            .weights()
            .iter()
            .flatten()
            .copied()
            .fold(0.0_f64, f64::max);
        assert_eq!(s.max_weight().to_bits(), expected.to_bits());
        // Evaluations must not recompute the scale: the cell is filled by `new`
        // and stays the same object afterwards.
        let before = s.max_weight.get().copied();
        for k in 0..25 {
            let t = f64::from(k) / 24.0;
            let _ = s.derivatives(t, 1.0 - t, 2);
        }
        assert_eq!(s.max_weight.get().copied(), before);
        assert!(before.is_some());
    }

    #[test]
    fn partials_are_bitwise_the_separate_partials() {
        let s = rational_patch(1.0);
        for k in 0..30 {
            let (u, v) = (f64::from(k) / 29.0, (f64::from(k) * 0.37) % 1.0);
            let (du, dv) = ParametricSurface::partials(&s, u, v);
            assert_eq!(bits(du), bits(ParametricSurface::partial_u(&s, u, v)));
            assert_eq!(bits(dv), bits(ParametricSurface::partial_v(&s, u, v)));
        }
    }

    #[test]
    fn point_and_partials_matches_separate_evaluations_to_rounding() {
        // The position takes a different summation path than `evaluate`
        // (homogeneous quotient vs. scaled perspective divide), so it agrees
        // to rounding, not bit-identically; the partials are the same table
        // entries either way.
        let s = rational_patch(1.0);
        for k in 0..30 {
            let (u, v) = (f64::from(k) / 29.0, (f64::from(k) * 0.37) % 1.0);
            let (p, du, dv) = ParametricSurface::point_and_partials(&s, u, v);
            let q = ParametricSurface::evaluate(&s, u, v);
            let drift = (p.x() - q.x()).hypot(p.y() - q.y()).hypot(p.z() - q.z());
            assert!(
                drift < 1e-12,
                "position drift {drift:.3e} at ({u}, {v}) exceeds rounding"
            );
            assert_eq!(bits(du), bits(ParametricSurface::partial_u(&s, u, v)));
            assert_eq!(bits(dv), bits(ParametricSurface::partial_v(&s, u, v)));
        }
    }

    #[test]
    fn stack_and_heap_derivative_paths_agree_bitwise() {
        // d beyond the stack budget takes the heap buffer; the shared entries
        // must match the stack path exactly.
        let s = rational_patch(1e-120);
        let (u, v) = (0.31, 0.77);
        let low = s.derivatives(u, v, 2);
        let high = s.derivatives(u, v, basis::MAX_STACK_OUTPUT + 1);
        for k in 0..=2 {
            for l in 0..=2 {
                if k + l <= 2 {
                    assert_eq!(bits(low[k][l]), bits(high[k][l]), "S^({k},{l})");
                }
            }
        }
    }

    #[test]
    fn derivatives_into_matches_derivatives_bitwise() {
        use crate::vec::Vec3;
        // Scratch-buffer path must reproduce the allocating path exactly:
        // same spans, basis values, contraction and quotient order. Cover
        // d = 0..3 (including the degree-clamped d > pu/pv arms) and an order
        // that forces the heap `aw` path.
        let s = rational_patch(1.0);
        let mut scratch = DerivativeScratch::new();
        for d in 0..=3 {
            for k in 0..30 {
                let (u, v) = (f64::from(k) / 29.0, (f64::from(k) * 0.37) % 1.0);
                let mut out = vec![vec![Vec3::new(0.0, 0.0, 0.0); d + 1]; d + 1];
                s.derivatives_into(u, v, d, &mut scratch, &mut out);
                let expected = s.derivatives(u, v, d);
                for a in 0..=d {
                    for b in 0..=d {
                        // Entries outside the written triangle keep whatever
                        // the caller put there; only compare written cells.
                        if a + b > d || a > s.degree_u().min(d) || b > s.degree_v().min(d) {
                            continue;
                        }
                        assert_eq!(bits(out[a][b]), bits(expected[a][b]), "S^({a},{b}) d={d}");
                    }
                }
            }
        }
        // Heap `aw` path (d = MAX_STACK_OUTPUT + 1) agrees too.
        let (u, v) = (0.31, 0.77);
        let d = basis::MAX_STACK_OUTPUT + 1;
        let mut out = vec![vec![Vec3::new(0.0, 0.0, 0.0); d + 1]; d + 1];
        s.derivatives_into(u, v, d, &mut scratch, &mut out);
        let expected = s.derivatives(u, v, d);
        for a in 0..=2 {
            for b in 0..=2 {
                if a + b <= 2 {
                    assert_eq!(bits(out[a][b]), bits(expected[a][b]), "S^({a},{b}) heap");
                }
            }
        }
        // Reusing one scratch across many calls stays exact (no stale state).
        let mut out2 = vec![vec![Vec3::new(0.0, 0.0, 0.0); 2]; 2];
        for k in 0..50 {
            let (u, v) = (f64::from(k) / 49.0, 1.0 - f64::from(k) / 49.0);
            s.derivatives_into(u, v, 1, &mut scratch, &mut out2);
            let expected = s.derivatives(u, v, 1);
            assert_eq!(bits(out2[0][0]), bits(expected[0][0]));
            assert_eq!(bits(out2[1][0]), bits(expected[1][0]));
            assert_eq!(bits(out2[0][1]), bits(expected[0][1]));
        }
    }

    #[test]
    fn trait_scratch_method_populates_and_reuses_buffers() {
        use crate::traits::ParametricSurface;

        let surface = rational_patch(1.0);
        let mut scratch = DerivativeScratch::new();
        surface.point_and_partials_with_scratch(0.2, 0.3, &mut scratch);
        assert!(
            !scratch.basis.is_empty(),
            "NURBS must use the supplied scratch"
        );
        let buffers = (
            scratch.basis.as_ptr(),
            scratch.sk.as_ptr(),
            scratch.point_and_partials_out.as_ptr(),
        );
        for (u, v) in [(0.25, 0.4), (0.75, 0.9), (1.0, 1.0)] {
            let (p, du, dv) = surface.point_and_partials_with_scratch(u, v, &mut scratch);
            let (expected, expected_du, expected_dv) = surface.point_and_partials(u, v);
            assert_eq!(
                bits(Vec3::new(p.x(), p.y(), p.z())),
                bits(Vec3::new(expected.x(), expected.y(), expected.z()))
            );
            assert_eq!(bits(du), bits(expected_du));
            assert_eq!(bits(dv), bits(expected_dv));
            assert_eq!(
                buffers,
                (
                    scratch.basis.as_ptr(),
                    scratch.sk.as_ptr(),
                    scratch.point_and_partials_out.as_ptr()
                )
            );
        }
    }

    #[test]
    fn span_hinted_solve_matches_unhinted_bitwise() {
        use crate::traits::ParametricSurface;
        // Ascending walks (the quadrature order), span crossings, domain ends,
        // repeated knots, and out-of-domain clamping must all reproduce the
        // unhinted solve bit for bit — a hit feeds the same indices, a miss
        // takes the search. The bicubic single-span case covers the hint that
        // never misses; the rational two-span case covers crossings.
        let single = NurbsSurface::new(
            3,
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            (0..4)
                .map(|i| {
                    (0..4)
                        .map(|j| {
                            Point3::new(f64::from(j), f64::from(i), (f64::from(i + j) * 0.5).sin())
                        })
                        .collect()
                })
                .collect(),
            vec![vec![1.0; 4]; 4],
        )
        .unwrap();
        let two_span = rational_patch(1.0);
        for s in [&single, &two_span] {
            // Dense ascending grid plus exact knots, ends, and out-of-domain.
            let (u0, u1) = s.domain_u();
            let (v0, v1) = s.domain_v();
            let mut params = Vec::new();
            for k in 0..200 {
                params.push((
                    u0 + (u1 - u0) * f64::from(k) / 199.0,
                    v0 + (v1 - v0) * (f64::from(k) * 0.618_033_988_7 % 1.0),
                ));
            }
            params.extend(
                s.knots_u()
                    .iter()
                    .flat_map(|&u| s.knots_v().iter().map(move |&v| (u, v))),
            );
            params.extend([
                (u0, v0),
                (u1, v1),
                (u0 - 0.25, v0 - 0.25),
                (u1 + 0.25, v1 + 0.25),
                (f64::midpoint(u0, u1), v1 + 1.0),
            ]);
            // One shared scratch per surface, walked twice: ascending (high
            // hit rate) then shuffled (miss-heavy). Both must match.
            for order in [false, true] {
                let mut scratch = DerivativeScratch::new();
                let mut seq = params.clone();
                if order {
                    seq.reverse();
                }
                for &(u, v) in &seq {
                    let (p, du, dv, _, _) =
                        ParametricSurface::span_hinted_point_and_partials_with_scratch(
                            s,
                            u,
                            v,
                            &mut scratch,
                        );
                    let (ep, edu, edv) = ParametricSurface::point_and_partials(s, u, v);
                    assert_eq!(
                        bits(p - ep),
                        bits(Vec3::new(0.0, 0.0, 0.0)),
                        "p at ({u}, {v})"
                    );
                    assert_eq!(bits(du), bits(edu), "du at ({u}, {v})");
                    assert_eq!(bits(dv), bits(edv), "dv at ({u}, {v})");
                }
            }
        }
    }

    #[test]
    fn span_hint_reports_hits_on_quadrature_like_walks() {
        use crate::traits::ParametricSurface;
        // Guard against a vacuous hint: on an ascending walk inside one span
        // nearly every abscissa must hit. A single-span bicubic patch walked
        // at 200 ascending points hits 199/200 per axis (the first call has
        // no hint yet).
        let s = NurbsSurface::new(
            3,
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            (0..4)
                .map(|i| {
                    (0..4)
                        .map(|j| {
                            Point3::new(f64::from(j), f64::from(i), (f64::from(i + j) * 0.5).sin())
                        })
                        .collect()
                })
                .collect(),
            vec![vec![1.0; 4]; 4],
        )
        .unwrap();
        let mut scratch = DerivativeScratch::new();
        let (mut hit_u, mut hit_v) = (0usize, 0usize);
        for k in 0..200 {
            let t = f64::from(k) / 199.0;
            let (_, _, _, hu, hv) = ParametricSurface::span_hinted_point_and_partials_with_scratch(
                &s,
                t,
                t,
                &mut scratch,
            );
            hit_u += usize::from(hu);
            hit_v += usize::from(hv);
        }
        assert_eq!((hit_u, hit_v), (199, 199));
    }

    #[test]
    fn ssi_scratch_entry_points_match_the_separate_calls_bitwise() {
        // The partials/normal scratch entry points must reproduce the
        // allocating call paths exactly: same spans, same basis values, same
        // contraction and quotient order, including the degenerate-point
        // fallback outcome. Cover both weight scales and 30 sample params.
        for factor in [1.0, 1e-120] {
            let s = rational_patch(factor);
            let mut scratch = DerivativeScratch::new();
            for k in 0..30 {
                let (u, v) = (f64::from(k) / 29.0, (f64::from(k) * 0.37) % 1.0);

                let (du, dv) = scratch.partials_from(&s, u, v);
                assert_eq!(bits(du), bits(ParametricSurface::partial_u(&s, u, v)));
                assert_eq!(bits(dv), bits(ParametricSurface::partial_v(&s, u, v)));

                let (n_fused, du_fused, dv_fused) = scratch.normal_partials_from(&s, u, v);
                assert_eq!(bits(du_fused), bits(ParametricSurface::partial_u(&s, u, v)));
                assert_eq!(bits(dv_fused), bits(ParametricSurface::partial_v(&s, u, v)));
                match (n_fused, s.normal(u, v)) {
                    (Ok(n), Ok(expected)) => assert_eq!(bits(n), bits(expected)),
                    (Err(e), Err(expected)) => assert_eq!(e.to_string(), expected.to_string()),
                    (n, expected) => panic!("normal mismatch at ({u}, {v}): {n:?} vs {expected:?}"),
                }

                let n_alone = scratch.normal_from(&s, u, v);
                match (n_alone, s.normal(u, v)) {
                    (Ok(n), Ok(expected)) => assert_eq!(bits(n), bits(expected)),
                    (Err(e), Err(expected)) => assert_eq!(e.to_string(), expected.to_string()),
                    (n, expected) => panic!("normal mismatch at ({u}, {v}): {n:?} vs {expected:?}"),
                }
            }
        }
        // Reusing one scratch across many calls stays exact (no stale state).
        let s = rational_patch(1.0);
        let mut scratch = DerivativeScratch::new();
        for k in 0..50 {
            let (u, v) = (f64::from(k) / 49.0, 1.0 - f64::from(k) / 49.0);
            let (n, du, dv) = scratch.normal_partials_from(&s, u, v);
            let expected = s.normal(u, v);
            assert_eq!(bits(du), bits(ParametricSurface::partial_u(&s, u, v)));
            assert_eq!(bits(dv), bits(ParametricSurface::partial_v(&s, u, v)));
            match (n, expected) {
                (Ok(n), Ok(expected)) => assert_eq!(bits(n), bits(expected)),
                (Err(e), Err(expected)) => assert_eq!(e.to_string(), expected.to_string()),
                (n, expected) => {
                    panic!("reused-scratch normal mismatch at ({u}, {v}): {n:?} vs {expected:?}")
                }
            }
        }
    }

    #[test]
    fn ssi_scratch_degenerate_normal_fallback_matches_the_allocating_path() {
        // A patch whose rows are all identical has a zero u-partial at every
        // point, so the cross product vanishes everywhere: the
        // degenerate-point fallback re-solves at perturbed params and must
        // fail with the same error the allocating `normal` returns.
        let pts: Vec<Vec<Point3>> = (0..4)
            .map(|_| {
                (0..3)
                    .map(|j| Point3::new(f64::from(j), 0.0, 0.0))
                    .collect()
            })
            .collect();
        let degenerate = NurbsSurface::new(
            2,
            2,
            vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            pts,
            vec![vec![1.0; 3]; 4],
        )
        .unwrap();
        let mut scratch = DerivativeScratch::new();
        for (u, v) in [(0.2, 0.3), (0.7, 0.5), (0.5, 0.5)] {
            let n = scratch.normal_from(&degenerate, u, v);
            assert!(matches!(n, Err(crate::MathError::ZeroVector)));
            let (n_fused, _, _) = scratch.normal_partials_from(&degenerate, u, v);
            assert!(matches!(n_fused, Err(crate::MathError::ZeroVector)));
            assert!(s_std_normal_is_zero_vector(&degenerate, u, v));
        }
    }

    #[test]
    fn ssi_scratch_table_matches_derivatives_bitwise() {
        // The caller-owned table path must reproduce the allocating
        // `derivatives` exactly, including zeroed entries a degree clamp
        // leaves untouched, across orders and both weight factors.
        for factor in [1.0, 1e-120] {
            let s = rational_patch(factor);
            let mut scratch = DerivativeScratch::new();
            for d in 0..=3 {
                for k in 0..30 {
                    let (u, v) = (f64::from(k) / 29.0, (f64::from(k) * 0.37) % 1.0);
                    let mut table = Vec::new();
                    scratch.derivative_table_from(&s, u, v, d, &mut table);
                    let expected = s.derivatives(u, v, d);
                    assert_eq!(table.len(), expected.len(), "row count d={d}");
                    for (row, expected_row) in table.iter().zip(&expected) {
                        assert_eq!(row.len(), expected_row.len(), "row len d={d}");
                        for (cell, expected_cell) in row.iter().zip(expected_row) {
                            assert_eq!(bits(*cell), bits(*expected_cell), "S^(d={d}) cell");
                        }
                    }
                }
            }
        }
        // Reusing one table across many calls stays exact.
        let s = rational_patch(1.0);
        let mut scratch = DerivativeScratch::new();
        let mut table = Vec::new();
        for k in 0..50 {
            let (u, v) = (f64::from(k) / 49.0, 1.0 - f64::from(k) / 49.0);
            scratch.derivative_table_from(&s, u, v, 2, &mut table);
            let expected = s.derivatives(u, v, 2);
            for a in 0..=2 {
                for b in 0..=2 {
                    assert_eq!(
                        bits(table[a][b]),
                        bits(expected[a][b]),
                        "S^({a},{b}) reused table"
                    );
                }
            }
        }
    }

    #[test]
    fn ssi_scratch_solves_track_finite_differences() {
        // The scratch-backed partials and normal agree with central finite
        // differences of the surface evaluation: the same derivative
        // information the SSI marching loops consume, verified against an
        // independent estimate of the same quantity.
        let s = rational_patch(1.0);
        let h = 1e-4;
        let mut scratch = DerivativeScratch::new();
        for k in 0..20 {
            // Stay inside one knot span: this biquadratic patch has a knot at
            // u = 0.5 with a second-derivative jump, and a central difference
            // straddling it measures the average of the one-sided derivatives,
            // not the derivative at the point.
            let u = 0.1 + f64::from(k) * 0.015;
            let v = 0.05 + (f64::from(k) * 0.173) % 0.85;
            let (du, dv) = scratch.partials_from(&s, u, v);

            let p_up = s.evaluate(u + h, v);
            let p_dn = s.evaluate(u - h, v);
            let p_ur = s.evaluate(u, v + h);
            let p_dr = s.evaluate(u, v - h);
            let fd_u = Vec3::new(
                (p_up.x() - p_dn.x()) / (2.0 * h),
                (p_up.y() - p_dn.y()) / (2.0 * h),
                (p_up.z() - p_dn.z()) / (2.0 * h),
            );
            let fd_v = Vec3::new(
                (p_ur.x() - p_dr.x()) / (2.0 * h),
                (p_ur.y() - p_dr.y()) / (2.0 * h),
                (p_ur.z() - p_dr.z()) / (2.0 * h),
            );
            for (name, analytic, fd) in [("du", du, fd_u), ("dv", dv, fd_v)] {
                let scale = fd.x().abs().max(fd.y().abs()).max(fd.z().abs()).max(1e-12);
                let drift = (analytic.x() - fd.x())
                    .abs()
                    .max((analytic.y() - fd.y()).abs())
                    .max((analytic.z() - fd.z()).abs());
                assert!(
                    drift < 1e-5 * scale,
                    "{name} at ({u}, {v}): drift {drift:.3e} (scale {scale:.3e})"
                );
            }

            // The scratch normal must agree with a finite-differenced normal
            // built from independently finite-differenced partials.
            let (n, _, _) = scratch.normal_partials_from(&s, u, v);
            let n = n.expect("analytic normal is nonzero on this patch");
            let n_fd = fd_u
                .cross(fd_v)
                .normalize()
                .expect("finite-difference normal is nonzero on this patch");
            let alignment = n
                .normalize()
                .expect("analytic normal is nonzero here")
                .dot(n_fd);
            assert!(
                (alignment - 1.0).abs() < 1e-6,
                "normal at ({u}, {v}): alignment {alignment:.9}"
            );
        }
    }

    fn s_std_normal_is_zero_vector(s: &NurbsSurface, u: f64, v: f64) -> bool {
        matches!(s.normal(u, v), Err(crate::MathError::ZeroVector))
    }

    #[test]
    fn equality_ignores_the_cache_cell() {
        let a = rational_patch(0.5);
        let mut b = a.clone();
        b.max_weight = PlainCache::default();
        assert!(b.max_weight.get().is_none());
        assert_eq!(a, b);
        assert_eq!(a.max_weight().to_bits(), b.max_weight().to_bits());
        let c = rational_patch(0.25);
        assert_ne!(a, c);
    }
}

/// Semantic normal tests closing the `normal_from_partials` survivor family.
///
/// Every assertion is tied to public geometric behavior with an independent
/// oracle (analytic plane/cylinder/sphere formulas or central finite
/// differences of `evaluate`), never to a second call of the same normal
/// implementation. The inventory this module closes:
///
/// * `surface.rs:266` / `288` threshold `>`: `==` and `<` mutants force the
///   non-degenerate fast path into the fallback (then `Err`); every
///   non-degenerate test below asserts `Ok`, killing them. `>=` is
///   equivalent (only differs when `|cross|² == 1e-30` exactly).
/// * `surface.rs:273-274` epsilon scale: `*1e-6` -> `+1e-6`/`/1e-6` makes the
///   pole fallback jump to a far edge (wrong normal or `Err`); the four
///   single-direction pole tests use tight direction assertions to kill
///   them. `-` -> `/` on `(u1-u0)` divides by the domain minimum (0 for the
///   standard knots) giving `inf` and the same far-edge failure. `-` -> `+`
///   is equivalent when the domain minimum is 0 (`u1+u0 == u1-u0`); the
///   shifted-domain test pins the fallback correct for non-zero minima.
/// * `surface.rs:277-280` perturbation signs: each of the four directions is
///   the unique success for one fixture (collapsed-u0 needs `+u`,
///   collapsed-u1 needs `-u`, south pole needs `+v`, north pole needs `-v`),
///   so flipping or scaling that direction to a degenerate/clamped site
///   turns `Ok` into `Err`.
/// * `surface.rs:228/250/265/945` `Ok(Default::default())` mutants are
///   unviable (`Vec3` has no `Default` impl).
#[cfg(test)]
mod normal_semantic_tests {
    #![allow(
        clippy::unwrap_used,
        clippy::expect_used,
        clippy::panic,
        clippy::too_many_lines,
        clippy::many_single_char_names,
        clippy::cast_precision_loss
    )]

    use super::*;
    use crate::surfaces::CylindricalSurface;
    use crate::vec::{Point3, Vec3};

    fn fd_tangents(s: &NurbsSurface, u: f64, v: f64, h: f64) -> (Vec3, Vec3) {
        let (u0, u1) = s.domain_u();
        let (v0, v1) = s.domain_v();
        // Central differences wherever the stencil fits; one-sided at the
        // domain walls (used only for interior assertions below).
        let (pu_plus, pu_minus) = ((u + h).min(u1), (u - h).max(u0));
        let (pv_plus, pv_minus) = ((v + h).min(v1), (v - h).max(v0));
        let p_up = s.evaluate(pu_plus, v);
        let p_dn = s.evaluate(pu_minus, v);
        let p_ur = s.evaluate(u, pv_plus);
        let p_dr = s.evaluate(u, pv_minus);
        let hu = pu_plus - pu_minus;
        let hv = pv_plus - pv_minus;
        let du = Vec3::new(
            (p_up.x() - p_dn.x()) / hu,
            (p_up.y() - p_dn.y()) / hu,
            (p_up.z() - p_dn.z()) / hu,
        );
        let dv = Vec3::new(
            (p_ur.x() - p_dr.x()) / hv,
            (p_ur.y() - p_dr.y()) / hv,
            (p_ur.z() - p_dr.z()) / hv,
        );
        (du, dv)
    }

    fn assert_unit(n: Vec3, label: &str) {
        let len = n.length();
        assert!(
            (len - 1.0).abs() < 1e-12,
            "{label}: normal not unit: len={len:.6e} n=({:.6e},{:.6e},{:.6e})",
            n.x(),
            n.y(),
            n.z()
        );
    }

    fn assert_direction(n: Vec3, expected: Vec3, tol: f64, label: &str) {
        let diff = Vec3::new(
            n.x() - expected.x(),
            n.y() - expected.y(),
            n.z() - expected.z(),
        );
        let drift = diff.length();
        let dot = n.dot(expected);
        assert!(
            drift < tol && dot > 1.0 - tol,
            "{label}: direction drift {drift:.3e} dot {dot:.12} n=({:.6e},{:.6e},{:.6e}) expected=({:.6e},{:.6e},{:.6e})",
            n.x(),
            n.y(),
            n.z(),
            expected.x(),
            expected.y(),
            expected.z()
        );
    }

    fn assert_orthogonal_to_fd(n: Vec3, s: &NurbsSurface, u: f64, v: f64, tol: f64, label: &str) {
        let (fdu, fdv) = fd_tangents(s, u, v, 1e-6);
        for (name, t) in [("du", fdu), ("dv", fdv)] {
            let denom = t.length().max(1e-18);
            let sine = (n.dot(t) / denom).abs();
            assert!(
                sine < tol,
                "{label}: normal not orthogonal to FD {name} at ({u},{v}): |n.t|/|t|={sine:.3e}"
            );
        }
    }

    fn assert_normal_matches_oracle(s: &NurbsSurface, u: f64, v: f64, expected: Vec3, label: &str) {
        let tol = 1e-9;
        let n = s.normal(u, v).expect("non-degenerate normal must succeed");
        assert_unit(n, label);
        assert_direction(n, expected, 1e-9, label);
        assert_orthogonal_to_fd(n, s, u, v, 1e-6, label);
        // The scratch entry points must agree geometrically too (not just
        // bitwise with the allocating path): both are checked against the
        // same independent oracle.
        let mut scratch = DerivativeScratch::new();
        let n_scratch = scratch
            .normal_from(s, u, v)
            .expect("scratch normal must succeed");
        assert_unit(n_scratch, &format!("{label} [scratch]"));
        assert_direction(n_scratch, expected, tol, &format!("{label} [scratch]"));
        let (n_fused, _, _) = scratch.normal_partials_from(s, u, v);
        let n_fused = n_fused.expect("fused normal must succeed");
        assert_direction(n_fused, expected, tol, &format!("{label} [fused]"));
        // A reused scratch across calls must stay correct (no stale state).
        let n_reused = scratch
            .normal_from(s, u, v)
            .expect("reused scratch must succeed");
        assert_direction(n_reused, expected, tol, &format!("{label} [reused]"));
        // The cached evaluator path is a third implementation: check it
        // against the oracle, not against the allocating normal.
        let mut eval = s.evaluator();
        let n_eval = eval.normal(u, v);
        assert_direction(n_eval, expected, 1e-8, &format!("{label} [evaluator]"));
    }

    /// Flat XY plane with the test-suite winding: S(u,v) = (v,u,0), so
    /// du x dv = (0,0,-1). The sign is the point: the old `bilinear_normal`
    /// test accepted either sign via `abs`, letting an orientation flip
    /// survive.
    fn xy_plane() -> NurbsSurface {
        NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
                vec![Point3::new(0.0, 1.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
            ],
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .expect("valid plane")
    }

    /// Same plane with opposite winding (swap the u rows): normal (0,0,+1).
    fn xy_plane_reversed() -> NurbsSurface {
        NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![Point3::new(0.0, 1.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
            ],
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .expect("valid reversed plane")
    }

    /// Transposed plane (swap u/v control net): S(u,v) = (u,v,0), normal
    /// (0,0,+1). Covers the supported u/v reversal: transposition flips the
    /// cross-product order.
    fn xy_plane_transposed() -> NurbsSurface {
        NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
                vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
            ],
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .expect("valid transposed plane")
    }

    fn exact_cylinder() -> NurbsSurface {
        let cyl =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 2.0)
                .expect("valid cylinder");
        cyl.to_nurbs(0.0, 5.0).expect("exact cylinder NURBS")
    }

    /// Geometrically exact rational sphere (Piegl-Tiller 9x5 form), copied
    /// here so the math-layer test does not depend on the heal crate. The
    /// oracle is the radial direction, independent of the derivative code.
    fn exact_sphere(center: Point3, radius: f64) -> NurbsSurface {
        use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, TAU};
        let dirs_u = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ];
        let w_u = [
            1.0,
            FRAC_1_SQRT_2,
            1.0,
            FRAC_1_SQRT_2,
            1.0,
            FRAC_1_SQRT_2,
            1.0,
            FRAC_1_SQRT_2,
            1.0,
        ];
        let merid = [
            (0.0, -radius),
            (radius, -radius),
            (radius, 0.0),
            (radius, radius),
            (0.0, radius),
        ];
        let w_v = [1.0, FRAC_1_SQRT_2, 1.0, FRAC_1_SQRT_2, 1.0];
        let mut cps = Vec::with_capacity(9);
        let mut ws = Vec::with_capacity(9);
        for (i, &(dx, dy)) in dirs_u.iter().enumerate() {
            let mut row = Vec::with_capacity(5);
            let mut wrow = Vec::with_capacity(5);
            for (j, &(rm, zm)) in merid.iter().enumerate() {
                row.push(Point3::new(
                    center.x() + dx * rm,
                    center.y() + dy * rm,
                    center.z() + zm,
                ));
                wrow.push(w_u[i] * w_v[j]);
            }
            cps.push(row);
            ws.push(wrow);
        }
        let knots_u = vec![
            0.0,
            0.0,
            0.0,
            TAU * 0.25,
            TAU * 0.25,
            TAU * 0.5,
            TAU * 0.5,
            TAU * 0.75,
            TAU * 0.75,
            TAU,
            TAU,
            TAU,
        ];
        let knots_v = vec![
            -FRAC_PI_2, -FRAC_PI_2, -FRAC_PI_2, 0.0, 0.0, FRAC_PI_2, FRAC_PI_2, FRAC_PI_2,
        ];
        NurbsSurface::new(2, 2, knots_u, knots_v, cps, ws).expect("exact sphere NURBS")
    }

    fn radial_cylinder_expected(s: &NurbsSurface, u: f64, v: f64) -> Vec3 {
        let p = s.evaluate(u, v);
        let r = Vec3::new(p.x(), p.y(), 0.0);
        r.normalize().expect("cylinder point off-axis")
    }

    fn radial_sphere_expected(s: &NurbsSurface, center: Point3, u: f64, v: f64) -> Vec3 {
        let p = s.evaluate(u, v);
        let r = Vec3::new(p.x() - center.x(), p.y() - center.y(), p.z() - center.z());
        r.normalize().expect("sphere point off-center")
    }

    #[test]
    fn plane_normal_has_signed_orientation() {
        let s = xy_plane();
        // Interior plus all four corners and edge midpoints: the fast path
        // (no fallback) must report the signed -Z everywhere.
        let expected = Vec3::new(0.0, 0.0, -1.0);
        for (u, v) in [
            (0.5, 0.5),
            (0.0, 0.0),
            (1.0, 0.0),
            (0.0, 1.0),
            (1.0, 1.0),
            (0.5, 0.0),
            (0.5, 1.0),
            (0.0, 0.5),
            (1.0, 0.5),
        ] {
            assert_normal_matches_oracle(&s, u, v, expected, &format!("plane at ({u},{v})"));
        }
    }

    #[test]
    fn reversed_and_transposed_planes_flip_normal() {
        // Opposite winding and u/v transposition both flip du x dv.
        let expected_pos = Vec3::new(0.0, 0.0, 1.0);
        for (label, s) in [
            ("reversed", xy_plane_reversed()),
            ("transposed", xy_plane_transposed()),
        ] {
            for (u, v) in [(0.5, 0.5), (0.0, 0.0), (1.0, 1.0), (0.25, 0.75)] {
                assert_normal_matches_oracle(
                    &s,
                    u,
                    v,
                    expected_pos,
                    &format!("{label} at ({u},{v})"),
                );
            }
        }
        // The two orientations must be opposite, not just unit.
        let n_fwd = xy_plane().normal(0.5, 0.5).expect("fwd");
        let n_rev = xy_plane_reversed().normal(0.5, 0.5).expect("rev");
        assert!(
            (n_fwd.dot(n_rev) + 1.0).abs() < 1e-12,
            "reversal must negate: dot={:.6e}",
            n_fwd.dot(n_rev)
        );
    }

    #[test]
    fn cylinder_patch_normal_is_radial_outward() {
        let s = exact_cylinder();
        // Mid-span angles plus axial boundaries: the oracle is the radial
        // direction from the evaluated point itself, independent of the
        // derivative tables and of the analytic parameter mapping.
        for (u, v) in [
            (0.0625, 0.5),
            (0.1875, 0.5),
            (0.3125, 0.2),
            (0.4375, 0.8),
            (0.5625, 0.0),
            (0.6875, 1.0),
            (0.8125, 0.3),
            (0.9375, 0.7),
        ] {
            let expected = radial_cylinder_expected(&s, u, v);
            // Outwardness: radial component must be +1, not just unit.
            assert!(
                expected.length() > 0.99,
                "test oracle degenerate at ({u},{v})"
            );
            assert_normal_matches_oracle(&s, u, v, expected, &format!("cylinder at ({u},{v})"));
            let n = s.normal(u, v).expect("cylinder normal");
            assert!(
                n.dot(expected) > 1.0 - 1e-9,
                "cylinder normal must point outward at ({u},{v}): dot={:.12}",
                n.dot(expected)
            );
        }
    }

    #[test]
    fn sphere_patch_normal_is_radial_with_pole_fallback() {
        let center = Point3::new(0.0, 0.0, 0.0);
        let s = exact_sphere(center, 3.0);
        // Non-polar latitudes: full oracle (unit + radial + FD orthogonality).
        for (u, v) in [(0.4, -0.7), (1.7, -0.2), (3.0, 0.0), (4.4, 0.5), (5.8, 1.0)] {
            let expected = radial_sphere_expected(&s, center, u, v);
            assert_normal_matches_oracle(&s, u, v, expected, &format!("sphere at ({u},{v})"));
        }
        // Poles are degenerate (du = 0 along the collapsed row): the
        // L'Hopital fallback must recover the pole axis. Only the v-away
        // perturbation succeeds, so these pin the v+/v- perturbation arms.
        // Tolerance is 1e-5: the fallback steps one epsilon (pi*1e-6) off the
        // pole, whose exact normal already tilts ~3e-6 rad from the axis; a
        // broken epsilon jumping to a far edge misses by ~1 rad.
        let (u0, u1) = s.domain_u();
        let (v0, v1) = s.domain_v();
        let umid = 0.5 * (u0 + u1);
        let south = s
            .normal(umid, v0)
            .expect("south pole fallback must succeed");
        assert_unit(south, "south pole");
        assert_direction(south, Vec3::new(0.0, 0.0, -1.0), 1e-5, "south pole");
        let north = s
            .normal(umid, v1)
            .expect("north pole fallback must succeed");
        assert_unit(north, "north pole");
        assert_direction(north, Vec3::new(0.0, 0.0, 1.0), 1e-5, "north pole");
        // Scratch paths must agree at the poles too.
        let mut scratch = DerivativeScratch::new();
        let south_scratch = scratch.normal_from(&s, umid, v0).expect("south scratch");
        assert_direction(
            south_scratch,
            Vec3::new(0.0, 0.0, -1.0),
            1e-5,
            "south scratch",
        );
        let north_scratch = scratch.normal_from(&s, umid, v1).expect("north scratch");
        assert_direction(
            north_scratch,
            Vec3::new(0.0, 0.0, 1.0),
            1e-5,
            "north scratch",
        );
    }

    /// First u-row collapsed to a point: at (u0, v) only the +u perturbation
    /// leaves the degenerate edge. Pins the `(u + eps)` arm.
    fn collapsed_u0_surface() -> NurbsSurface {
        NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 0.0, 0.0)],
                vec![Point3::new(0.0, 1.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
            ],
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .expect("collapsed-u0")
    }

    /// Last u-row collapsed: at (u1, v) only the -u perturbation succeeds.
    /// Pins the `(u - eps)` arm.
    fn collapsed_u1_surface() -> NurbsSurface {
        NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
                vec![Point3::new(0.0, 1.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
            ],
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .expect("collapsed-u1")
    }

    /// Interior pinch with curved fallback: S(u,v) = ((u-0.5)^2, v,
    /// (u-0.5)*v) as an exact degree (2,1) Bezier. At (0.5, 0) the base
    /// cross vanishes; the +u perturbation recovers (0,0,+1) while a far-u
    /// jump lands on a tilted facet (~26 degrees off). Pins the u-epsilon
    /// scale arms (`*1e-6` -> `+1e-6`/`/1e-6` and the `u1/u0` division) which
    /// planar collapsed edges cannot distinguish (constant normal).
    fn curved_pinch_surface() -> NurbsSurface {
        NurbsSurface::new(
            2,
            1,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![Point3::new(0.25, 0.0, 0.0), Point3::new(0.25, 1.0, -0.5)],
                vec![Point3::new(-0.25, 0.0, 0.0), Point3::new(-0.25, 1.0, 0.0)],
                vec![Point3::new(0.25, 0.0, 0.0), Point3::new(0.25, 1.0, 0.5)],
            ],
            vec![vec![1.0, 1.0], vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .expect("curved pinch")
    }

    #[test]
    fn curved_pinch_recovers_via_plus_u_with_tight_direction() {
        let s = curved_pinch_surface();
        // Sanity: the base point is genuinely degenerate.
        let d = s.derivatives(0.5, 0.0, 1);
        assert!(
            d[1][0].cross(d[0][1]).length_squared() < 1e-30,
            "pinch base must be degenerate"
        );
        // The ordered fallback tries +u first: small step gives (0,0,+1).
        // Tolerance is 1e-5: the epsilon step tilts ~1e-6 rad off the axis,
        // while a far-edge jump misses by ~0.46 rad (dot 0.894).
        let expected = Vec3::new(0.0, 0.0, 1.0);
        let n = s.normal(0.5, 0.0).expect("pinch must recover via +u");
        assert_unit(n, "curved pinch");
        assert_direction(n, expected, 1e-5, "curved pinch");
        // A far-u jump (broken epsilon) lands ~26 degrees off: document the
        // discrimination the tight assertion provides.
        let far = s.normal(1.0, 0.0).expect("far facet");
        assert!(
            far.dot(expected) < 1.0 - 1e-3,
            "far facet must differ: dot={:.6}",
            far.dot(expected)
        );
        let mut scratch = DerivativeScratch::new();
        let n_scratch = scratch.normal_from(&s, 0.5, 0.0).expect("pinch scratch");
        assert_direction(n_scratch, expected, 1e-5, "curved pinch scratch");
    }

    #[test]
    fn collapsed_u_edges_recover_via_single_u_direction() {
        // Interior of a collapsed edge is genuinely degenerate (cross = 0);
        // the fallback must step off the edge. Each edge needs a different
        // sign, pinning both u-perturbation arms with tight direction checks
        // (a far-edge jump from a broken epsilon would miss by ~90 degrees).
        let expected = Vec3::new(0.0, 0.0, -1.0);
        let s0 = collapsed_u0_surface();
        let (u0, _) = s0.domain_u();
        let n0 = s0.normal(u0, 0.5).expect("u0 edge must recover via +u");
        assert_unit(n0, "collapsed u0");
        assert_direction(n0, expected, 1e-9, "collapsed u0");
        let mut scratch = DerivativeScratch::new();
        let n0_scratch = scratch.normal_from(&s0, u0, 0.5).expect("u0 scratch");
        assert_direction(n0_scratch, expected, 1e-9, "collapsed u0 scratch");

        let s1 = collapsed_u1_surface();
        let (_, u1) = s1.domain_u();
        let n1 = s1.normal(u1, 0.5).expect("u1 edge must recover via -u");
        assert_unit(n1, "collapsed u1");
        assert_direction(n1, expected, 1e-9, "collapsed u1");
        let n1_scratch = scratch.normal_from(&s1, u1, 0.5).expect("u1 scratch");
        assert_direction(n1_scratch, expected, 1e-9, "collapsed u1 scratch");
    }

    #[test]
    fn fully_degenerate_surfaces_refuse_with_zero_vector() {
        // All control points coincident: every perturbation stays degenerate.
        // This is the genuinely-undefined case and must stay a typed refusal,
        // not a fallback normal. Guards the `Err(ZeroVector)` tail against
        // mutants that would return a default/zero normal as Ok.
        let flat = vec![vec![Point3::new(1.0, 2.0, 3.0); 2]; 2];
        let s = NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            flat,
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .expect("degenerate point surface constructs");
        for (u, v) in [(0.5, 0.5), (0.0, 0.0), (1.0, 1.0)] {
            assert!(
                matches!(s.normal(u, v), Err(crate::MathError::ZeroVector)),
                "point-degenerate must refuse at ({u},{v})"
            );
            let mut scratch = DerivativeScratch::new();
            assert!(matches!(
                scratch.normal_from(&s, u, v),
                Err(crate::MathError::ZeroVector)
            ));
        }
        // Collinear wire (zero area but non-zero extent) is equally undefined.
        let line_pts: Vec<Vec<Point3>> = (0..2)
            .map(|_| vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)])
            .collect();
        let line = NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            line_pts,
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .expect("collinear surface constructs");
        assert!(matches!(
            line.normal(0.5, 0.5),
            Err(crate::MathError::ZeroVector)
        ));
    }

    #[test]
    fn scale_and_rigid_placement_preserve_normal_geometry() {
        // Uniform scale + translation must not change the unit normal; a
        // rigid rotation must rotate it the same way. Uses independent
        // expected vectors, not a second normal call.
        let s = xy_plane();
        let expected = Vec3::new(0.0, 0.0, -1.0);
        // Scale by 2.5 about the origin and translate: plane stays z = tz.
        let scaled_pts: Vec<Vec<Point3>> = s
            .control_points()
            .iter()
            .map(|row| {
                row.iter()
                    .map(|p| Point3::new(p.x() * 2.5 + 10.0, p.y() * 2.5 - 3.0, p.z() * 2.5 + 5.0))
                    .collect()
            })
            .collect();
        let scaled = NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            scaled_pts,
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .expect("scaled plane");
        for (u, v) in [(0.5, 0.5), (0.0, 0.0), (1.0, 1.0)] {
            assert_normal_matches_oracle(&scaled, u, v, expected, &format!("scaled at ({u},{v})"));
        }
        // Millimeter scale (1e-3) and kilometer scale (1e3): the 1e-30
        // area threshold must not flip the outcome on either side.
        for scale in [1e-3, 1e3] {
            let pts: Vec<Vec<Point3>> = s
                .control_points()
                .iter()
                .map(|row| {
                    row.iter()
                        .map(|p| Point3::new(p.x() * scale, p.y() * scale, p.z() * scale))
                        .collect()
                })
                .collect();
            let tiny = NurbsSurface::new(
                1,
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![0.0, 0.0, 1.0, 1.0],
                pts,
                vec![vec![1.0, 1.0], vec![1.0, 1.0]],
            )
            .expect("scaled plane");
            let n = tiny.normal(0.5, 0.5).expect("scaled normal");
            assert_direction(n, expected, 1e-9, &format!("scale {scale}"));
        }
        // 90-degree rotation about X: (x,y,z) -> (x,-z,y); -Z becomes +Y.
        let rotated_pts: Vec<Vec<Point3>> = s
            .control_points()
            .iter()
            .map(|row| {
                row.iter()
                    .map(|p| Point3::new(p.x(), -p.z(), p.y()))
                    .collect()
            })
            .collect();
        let rotated = NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            rotated_pts,
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .expect("rotated plane");
        assert_normal_matches_oracle(
            &rotated,
            0.5,
            0.5,
            Vec3::new(0.0, 1.0, 0.0),
            "rotated plane",
        );
    }

    #[test]
    fn shifted_domain_fallback_uses_domain_scale() {
        // Non-zero domain minimum distinguishes `(u1-u0)` from `(u1+u0)`;
        // the fallback epsilon must scale with the width either way and the
        // recovered normal must still be exact. This documents the `-`->`+`
        // epsilon mutants as equivalent for smooth fallbacks (both epsilons
        // are O(width*1e-6) and land on the same facet).
        let s = NurbsSurface::new(
            1,
            1,
            vec![2.0, 2.0, 5.0, 5.0],
            vec![3.0, 3.0, 7.0, 7.0],
            vec![
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 0.0, 0.0)],
                vec![Point3::new(0.0, 1.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
            ],
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .expect("shifted collapsed edge");
        let (u0, _) = s.domain_u();
        let n = s.normal(u0, 5.0).expect("shifted fallback");
        assert_direction(n, Vec3::new(0.0, 0.0, -1.0), 1e-9, "shifted collapsed");
    }

    #[test]
    fn one_scratch_across_degrees_and_surfaces_stays_correct() {
        // Repeated scratch reuse plus transitions between surface degrees:
        // one scratch walks a bilinear plane, a (2,1) cylinder, a (2,2)
        // rational patch, a (3,3) bicubic, and the exact sphere. Every stop
        // is checked against its independent oracle, so a stale-buffer
        // regression cannot hide behind allocating-vs-scratch agreement.
        let plane = xy_plane();
        let cylinder = exact_cylinder();
        let sphere = exact_sphere(Point3::new(0.0, 0.0, 0.0), 2.0);
        let bicubic = NurbsSurface::new(
            3,
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            (0..4)
                .map(|i| {
                    (0..4)
                        .map(|j| {
                            Point3::new(f64::from(j), f64::from(i), (f64::from(i + j) * 0.5).sin())
                        })
                        .collect()
                })
                .collect(),
            vec![vec![1.0; 4]; 4],
        )
        .expect("bicubic");
        let mut scratch = DerivativeScratch::new();
        // Plane (1,1).
        let n = scratch.normal_from(&plane, 0.5, 0.5).expect("plane");
        assert_direction(n, Vec3::new(0.0, 0.0, -1.0), 1e-12, "reuse plane");
        // Cylinder (2,1) at a mid-span angle.
        let (cu, cv) = (0.3125, 0.4);
        let n = scratch.normal_from(&cylinder, cu, cv).expect("cylinder");
        assert_direction(
            n,
            radial_cylinder_expected(&cylinder, cu, cv),
            1e-9,
            "reuse cylinder",
        );
        // Rational biquadratic (2,2) checked against finite differences.
        let rational = NurbsSurface::new(
            2,
            2,
            vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            (0..4)
                .map(|i| {
                    (0..3)
                        .map(|j| {
                            let (x, y) = (f64::from(i), f64::from(j));
                            Point3::new(x, y, (x * y).sin() * 0.5)
                        })
                        .collect()
                })
                .collect(),
            vec![vec![1.0; 3]; 4],
        )
        .expect("rational");
        let (ru, rv) = (0.3, 0.6);
        let (n, _, _) = scratch.normal_partials_from(&rational, ru, rv);
        let n = n.expect("rational");
        let (fdu, fdv) = fd_tangents(&rational, ru, rv, 1e-6);
        let n_fd = fdu.cross(fdv).normalize().expect("fd normal");
        assert!(
            (n.dot(n_fd) - 1.0).abs() < 1e-6,
            "reuse rational alignment {:.9}",
            n.dot(n_fd)
        );
        // Bicubic (3,3) against finite differences.
        let (bu, bv) = (0.4, 0.6);
        let n = scratch.normal_from(&bicubic, bu, bv).expect("bicubic");
        let (fdu, fdv) = fd_tangents(&bicubic, bu, bv, 1e-6);
        let n_fd = fdu.cross(fdv).normalize().expect("fd bicubic");
        assert!(
            (n.dot(n_fd) - 1.0).abs() < 1e-6,
            "reuse bicubic alignment {:.9}",
            n.dot(n_fd)
        );
        // Sphere (2,2) 9x5 grid: radial oracle after the degree jumps.
        let (su, sv) = (2.2, 0.3);
        let n = scratch.normal_from(&sphere, su, sv).expect("sphere");
        assert_direction(
            n,
            radial_sphere_expected(&sphere, Point3::new(0.0, 0.0, 0.0), su, sv),
            1e-9,
            "reuse sphere",
        );
    }
}

/// The first-order scratch solve (`point_and_partials_with_spans`: memoized
/// u basis, fused three-cell contraction, uniform-weight shortcut) against
/// the general `derivatives(u, v, 1)` solve, bit for bit.
#[cfg(test)]
#[allow(
    clippy::expect_used,
    clippy::cast_precision_loss,
    clippy::suboptimal_flops
)]
mod first_order_fast_path_tests {
    use super::*;

    fn bits(v: Vec3) -> [u64; 3] {
        [v.x().to_bits(), v.y().to_bits(), v.z().to_bits()]
    }

    fn clamped(degree: usize, interior: &[f64]) -> Vec<f64> {
        [
            vec![0.0; degree + 1],
            interior.to_vec(),
            vec![1.0; degree + 1],
        ]
        .concat()
    }

    fn surface(
        degree_u: usize,
        degree_v: usize,
        interior_u: &[f64],
        interior_v: &[f64],
        weight: impl Fn(usize, usize) -> f64,
    ) -> NurbsSurface {
        let rows = degree_u + 1 + interior_u.len();
        let cols = degree_v + 1 + interior_v.len();
        let cps = (0..rows)
            .map(|i| {
                (0..cols)
                    .map(|j| {
                        let (x, y) = (i as f64, j as f64);
                        Point3::new(x * 1.7 - 3.0, y * 0.9 + 0.25 * x, (0.6 * x + 1.1 * y).sin())
                    })
                    .collect()
            })
            .collect();
        let weights = (0..rows)
            .map(|i| (0..cols).map(|j| weight(i, j)).collect())
            .collect();
        NurbsSurface::new(
            degree_u,
            degree_v,
            clamped(degree_u, interior_u),
            clamped(degree_v, interior_v),
            cps,
            weights,
        )
        .expect("valid fixture surface")
    }

    fn fixtures() -> Vec<(&'static str, NurbsSurface)> {
        let interior = [0.25, 0.5, 0.5, 0.8];
        vec![
            (
                "bicubic multi-span, unit weights",
                surface(3, 3, &interior, &[0.3, 0.7], |_, _| 1.0),
            ),
            (
                "bicubic, uniform non-unit weights",
                surface(3, 3, &interior, &[0.4], |_, _| 2.5),
            ),
            (
                "uniform tiny weights",
                surface(3, 2, &[0.5], &[0.5], |_, _| 1e-300),
            ),
            (
                "rational",
                surface(3, 3, &interior, &[0.6], |i, j| {
                    1.0 + 0.3 * ((i * 7 + j * 3) % 5) as f64
                }),
            ),
            (
                "one weight one ulp off",
                surface(3, 3, &[0.5], &[0.5], |i, j| {
                    if (i, j) == (2, 3) {
                        f64::from_bits(1.0f64.to_bits() + 1)
                    } else {
                        1.0
                    }
                }),
            ),
            ("ruled 3 x 1", surface(3, 1, &interior, &[], |_, _| 1.0)),
            ("bilinear", surface(1, 1, &[0.5], &[], |_, _| 1.0)),
            (
                "degree 9 (above the memo bound)",
                surface(9, 2, &[], &[0.5], |i, j| 1.0 + 0.01 * (i + j) as f64),
            ),
        ]
    }

    /// Quadrature-like walks (one `u`, many `v`: memo hits), the same walk
    /// reversed and interleaved (memo misses), knots, domain ends and
    /// out-of-domain parameters, through every first-order entry point.
    #[test]
    fn first_order_scratch_solve_matches_general_solve_bitwise() {
        for (label, s) in fixtures() {
            let mut us: Vec<f64> = (0..23).map(|k| k as f64 / 22.0).collect();
            us.extend(s.knots_u().iter().copied());
            us.extend([-0.25, 1.25, 0.5 - 1e-17, 0.5 + 1e-16]);
            let vs: Vec<f64> = (0..17)
                .map(|k| (k as f64 * 0.618_033_988_7) % 1.0)
                .chain(s.knots_v().iter().copied())
                .chain([-0.5, 1.5])
                .collect();
            let mut walk: Vec<(f64, f64)> = us
                .iter()
                .flat_map(|&u| vs.iter().map(move |&v| (u, v)))
                .collect();
            let reversed: Vec<(f64, f64)> = walk.iter().rev().copied().collect();
            let interleaved: Vec<(f64, f64)> = walk
                .iter()
                .zip(&reversed)
                .flat_map(|(&a, &b)| [a, b])
                .collect();
            walk.extend(reversed);
            walk.extend(interleaved);
            let mut hinted = DerivativeScratch::new();
            let mut plain = DerivativeScratch::new();
            let mut partials = DerivativeScratch::new();
            for &(u, v) in &walk {
                let general = s.derivatives(u, v, 1);
                let (p, du, dv, _, _) = hinted.span_hinted_point_and_partials_from(&s, u, v);
                assert_eq!(bits(p), bits(general[0][0]), "{label}: p at ({u}, {v})");
                assert_eq!(bits(du), bits(general[1][0]), "{label}: du at ({u}, {v})");
                assert_eq!(bits(dv), bits(general[0][1]), "{label}: dv at ({u}, {v})");
                let (p2, du2, dv2) = plain.point_and_partials_from(&s, u, v);
                assert_eq!(
                    [bits(p2), bits(du2), bits(dv2)],
                    [bits(p), bits(du), bits(dv)],
                    "{label}: point_and_partials_from at ({u}, {v})"
                );
                let (du3, dv3) = partials.partials_from(&s, u, v);
                assert_eq!(
                    [bits(du3), bits(dv3)],
                    [bits(du), bits(dv)],
                    "{label}: partials_from at ({u}, {v})"
                );
            }
        }
    }

    /// One scratch handed a second surface whose u knots differ only in
    /// value — same degree, same span index, same `u` bits — must not reuse
    /// the first surface's basis.
    #[test]
    fn u_memo_rejects_another_surfaces_knots() {
        let a = surface(3, 3, &[0.5], &[0.5], |_, _| 1.0);
        let b = surface(3, 3, &[0.6], &[0.5], |_, _| 1.0);
        let (u, v) = (0.3, 0.4);
        let mut scratch = DerivativeScratch::new();
        let from_a = scratch.span_hinted_point_and_partials_from(&a, u, v);
        let from_b = scratch.span_hinted_point_and_partials_from(&b, u, v);
        let general_a = a.derivatives(u, v, 1);
        let general_b = b.derivatives(u, v, 1);
        assert_ne!(
            bits(general_a[1][0]),
            bits(general_b[1][0]),
            "the fixture must tell the two bases apart"
        );
        assert_eq!(bits(from_a.1), bits(general_a[1][0]));
        assert_eq!(bits(from_b.0), bits(general_b[0][0]));
        assert_eq!(bits(from_b.1), bits(general_b[1][0]));
        assert_eq!(bits(from_b.2), bits(general_b[0][1]));
    }

    /// The weight shortcut is taken only when every weight carries the same
    /// finite, positive bits, which is exactly when each normalized weight is
    /// exactly one.
    #[test]
    fn uniform_weight_flag_requires_identical_bits() {
        let cases = [
            ("unit", surface(2, 2, &[], &[], |_, _| 1.0), true),
            ("uniform 2.5", surface(2, 2, &[], &[], |_, _| 2.5), true),
            (
                "one ulp off",
                surface(2, 2, &[], &[], |i, j| {
                    if (i, j) == (1, 1) {
                        f64::from_bits(2.5f64.to_bits() + 1)
                    } else {
                        2.5
                    }
                }),
                false,
            ),
        ];
        for (label, s, uniform) in cases {
            assert_eq!(s.has_uniform_weights(), uniform, "{label}");
            if uniform {
                for w in s.weights().iter().flatten() {
                    assert_eq!((w / s.max_weight()).to_bits(), 1.0f64.to_bits(), "{label}");
                }
            }
        }
    }
}

#[cfg(test)]
mod eval_stack_oracle_tests;

#[cfg(test)]
mod contraction_oracle_tests;

#[cfg(test)]
mod shared_storage_tests;

/// `exact_form` is provenance: only the constructing call sets it, clones
/// keep it, and every other construction (a new net, a moved net,
/// deserialization) starts without it. It never changes equality.
#[cfg(test)]
mod exact_form_tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    fn quarter_cylinder() -> NurbsSurface {
        let h = std::f64::consts::FRAC_1_SQRT_2;
        let row = |z: f64| {
            vec![
                Point3::new(1.0, 0.0, z),
                Point3::new(1.0, 1.0, z),
                Point3::new(0.0, 1.0, z),
            ]
        };
        NurbsSurface::new(
            1,
            2,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![row(0.0), row(1.0)],
            vec![vec![1.0, h, 1.0]; 2],
        )
        .unwrap()
    }

    #[test]
    fn only_the_constructing_call_records_an_exact_form() {
        let plain = quarter_cylinder();
        assert_eq!(plain.exact_form(), None, "new records nothing");
        let exact = plain.clone().with_exact_form(ExactForm::EllipticCone);
        assert_eq!(exact.exact_form(), Some(ExactForm::EllipticCone));
        assert_eq!(exact, plain, "provenance is not geometry");
        // The clone outlives its source, so it carries the record itself.
        let copy = exact.clone();
        drop(exact);
        assert_eq!(
            copy.exact_form(),
            Some(ExactForm::EllipticCone),
            "a clone is the same surface"
        );
        let net = copy.control_points().to_vec();
        assert_eq!(
            copy.with_control_points(net).unwrap().exact_form(),
            None,
            "a new net is a new surface"
        );
    }

    /// The generating record is provenance like the exact form: clones
    /// keep it, a new net drops it, equality ignores it.
    #[test]
    fn only_the_fitting_engine_records_a_generator() {
        use crate::nurbs::generator::BossCornerBall;
        let plain = quarter_cylinder();
        assert!(plain.generator().is_none(), "new records nothing");
        let record = SurfaceGenerator::BossCornerBall(BossCornerBall {
            origin: Point3::new(0.0, 0.0, 0.0),
            x: Vec3::new(1.0, 0.0, 0.0),
            y: Vec3::new(0.0, 1.0, 0.0),
            z: Vec3::new(0.0, 0.0, 1.0),
            boss_radius: 12.0,
            radius: 1.0,
            target: 1e-7,
            stations: vec![0.0, 1.0],
        });
        let fitted = plain.clone().with_generator(record.clone());
        assert_eq!(fitted.generator(), Some(&record));
        assert_eq!(fitted, plain, "provenance is not geometry");
        let copy = fitted.clone();
        drop(fitted);
        assert_eq!(
            copy.generator(),
            Some(&record),
            "a clone is the same surface"
        );
        let net = copy.control_points().to_vec();
        assert!(
            copy.with_control_points(net).unwrap().generator().is_none(),
            "a new net is a new surface"
        );
        #[cfg(feature = "serde")]
        {
            let json = serde_json::to_string(&copy).unwrap();
            let back: NurbsSurface = serde_json::from_str(&json).unwrap();
            assert!(back.generator().is_none(), "the derived form skips it");
        }
    }

    #[cfg(feature = "serde")]
    #[test]
    fn a_deserialized_surface_records_nothing() {
        let exact = quarter_cylinder().with_exact_form(ExactForm::EllipticCone);
        let json = serde_json::to_string(&exact).unwrap();
        let back: NurbsSurface = serde_json::from_str(&json).unwrap();
        assert_eq!(back, exact);
        assert_eq!(back.exact_form(), None);
    }
}

#[cfg(test)]
mod borrowed_validation_tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]
    use super::*;
    use std::sync::Arc;

    fn raw() -> NurbsSurface {
        NurbsSurface {
            degree_u: 1,
            degree_v: 1,
            knots_u: Arc::new(vec![0., 0., 1., 1.]),
            knots_v: Arc::new(vec![0., 0., 1., 1.]),
            control_points: Arc::new(vec![vec![Point3::new(0., 0., 0.); 2]; 2]),
            weights: Arc::new(vec![vec![1.; 2]; 2]),
            max_weight: PlainCache::default(),
            uniform_weights: PlainCache::default(),
            seed_grid: SeedGridCache::default(),
            exact_form: None,
            generator: None,
        }
    }

    fn assert_error(surface: &NurbsSurface, expected: impl Fn(&MathError) -> bool) {
        let borrowed = surface.validate().expect_err("malformed borrowed surface");
        let owned = NurbsSurface::new(
            surface.degree_u,
            surface.degree_v,
            surface.knots_u.as_ref().clone(),
            surface.knots_v.as_ref().clone(),
            surface.control_points.as_ref().clone(),
            surface.weights.as_ref().clone(),
        )
        .expect_err("malformed constructor input");
        assert!(expected(&borrowed), "{borrowed:?}");
        assert!(expected(&owned), "{owned:?}");
    }

    #[test]
    fn malformed_surface_errors_keep_constructor_precedence_and_payloads() {
        let mut surface = raw();
        Arc::make_mut(&mut surface.control_points)[1].truncate(1);
        surface.degree_u = 2;
        surface.degree_v = 0;
        surface.knots_u = Arc::new(vec![]);
        surface.knots_v = Arc::new(vec![]);
        surface.weights = Arc::new(vec![]);
        assert_error(&surface, |e| {
            matches!(
                e,
                MathError::InvalidControlPointGrid {
                    expected_rows: 2,
                    expected_cols: 2
                }
            )
        });
        Arc::make_mut(&mut surface.control_points)[1].push(Point3::new(f64::NAN, 0., 0.));
        assert_error(&surface, |e| {
            matches!(
                e,
                MathError::InvalidDegree {
                    degree: 2,
                    control_points: 2
                }
            )
        });
        surface.degree_u = 1;
        assert_error(&surface, |e| {
            matches!(
                e,
                MathError::InvalidDegree {
                    degree: 0,
                    control_points: 2
                }
            )
        });
        surface.degree_v = 1;
        assert_error(&surface, |e| {
            matches!(
                e,
                MathError::InvalidKnotVector {
                    expected: 4,
                    got: 0
                }
            )
        });
        surface.knots_u = Arc::new(vec![0., 0., f64::NAN, 1.]);
        assert_error(
            &surface,
            |e| matches!(e, MathError::InvalidKnotValue { index: 2, value } if value.is_nan()),
        );
        surface.knots_u = Arc::new(vec![0.; 4]);
        assert_error(
            &surface,
            |e| matches!(e, MathError::InvalidKnotValue { index: 2, value } if value.to_bits() == 0.0_f64.to_bits()),
        );
        surface.knots_u = Arc::new(vec![0., 0., 1., 1.]);
        assert_error(&surface, |e| {
            matches!(
                e,
                MathError::InvalidKnotVector {
                    expected: 4,
                    got: 0
                }
            )
        });
        surface.knots_v = Arc::new(vec![0., 0., f64::INFINITY, 1.]);
        assert_error(
            &surface,
            |e| matches!(e, MathError::InvalidKnotValue { index: 2, value } if value.to_bits() == f64::INFINITY.to_bits()),
        );
        surface.knots_v = Arc::new(vec![0., 0., 1., 0.5]);
        assert_error(
            &surface,
            |e| matches!(e, MathError::InvalidKnotValue { index: 3, value } if value.to_bits() == 0.5_f64.to_bits()),
        );
        surface.knots_v = Arc::new(vec![0., 0., 1., 1.]);
        assert_error(&surface, |e| {
            matches!(
                e,
                MathError::InvalidWeights {
                    expected: 2,
                    got: 0
                }
            )
        });
        surface.weights = Arc::new(vec![vec![1.; 2], vec![1.]]);
        assert_error(&surface, |e| {
            matches!(
                e,
                MathError::InvalidWeights {
                    expected: 2,
                    got: 1
                }
            )
        });
        for value in [
            0.,
            -0.,
            -1.,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::from_bits(0x7ff8_0000_0000_0042),
        ] {
            surface.weights = Arc::new(vec![vec![1.; 2], vec![1., value]]);
            assert_error(
                &surface,
                |e| matches!(e, MathError::InvalidWeightValue { index: 3, value: bad } if bad.to_bits() == value.to_bits()),
            );
        }
        surface.weights = Arc::new(vec![vec![1.; 2]; 2]);
        assert_error(
            &surface,
            |e| matches!(e, MathError::InvalidControlPointValue { index: 3, x, .. } if x.is_nan()),
        );
        surface.control_points = Arc::new(vec![]);
        assert_error(&surface, |e| {
            matches!(
                e,
                MathError::InvalidDegree {
                    degree: 1,
                    control_points: 0
                }
            )
        });
    }

    #[test]
    fn borrowed_surface_validation_keeps_storage_caches_and_extreme_values() {
        let mut surface = raw();
        Arc::make_mut(&mut surface.control_points)[1][1] = Point3::new(f64::MAX, -f64::MAX, -0.);
        surface.weights = Arc::new(vec![vec![f64::from_bits(1); 2]; 2]);
        let points = Arc::clone(&surface.control_points);
        let weights = Arc::clone(&surface.weights);
        let ku = Arc::clone(&surface.knots_u);
        let kv = Arc::clone(&surface.knots_v);
        surface
            .validate()
            .expect("finite extreme input remains valid");
        assert!(Arc::ptr_eq(&points, &surface.control_points));
        assert!(Arc::ptr_eq(&weights, &surface.weights));
        assert!(Arc::ptr_eq(&ku, &surface.knots_u));
        assert!(Arc::ptr_eq(&kv, &surface.knots_v));
        assert!(surface.max_weight.get().is_none());
        assert!(surface.uniform_weights.get().is_none());
        assert!(surface.seed_grid.0.get().is_none());
        assert_eq!(
            surface.control_points[1][1].z().to_bits(),
            (-0.0_f64).to_bits()
        );
        let owned = NurbsSurface::new(
            surface.degree_u,
            surface.degree_v,
            ku.as_ref().clone(),
            kv.as_ref().clone(),
            points.as_ref().clone(),
            weights.as_ref().clone(),
        )
        .unwrap();
        assert_eq!(owned.max_weight.get().copied(), Some(f64::from_bits(1)));
    }

    #[cfg(feature = "serde")]
    #[test]
    fn deserialized_surface_validation_keeps_roundtrip_and_cache_behavior() {
        let encoded = serde_json::to_string(&raw()).unwrap();
        let surface: NurbsSurface = serde_json::from_str(&encoded).unwrap();
        surface.validate().unwrap();
        assert!(surface.max_weight.get().is_none());
        assert!(surface.uniform_weights.get().is_none());
        assert!(surface.seed_grid.0.get().is_none());
        assert_eq!(serde_json::to_string(&surface).unwrap(), encoded);
        let mut malformed: serde_json::Value = serde_json::from_str(&encoded).unwrap();
        malformed["degree_v"] = 0.into();
        let surface: NurbsSurface = serde_json::from_value(malformed).unwrap();
        assert_error(&surface, |e| {
            matches!(
                e,
                MathError::InvalidDegree {
                    degree: 0,
                    control_points: 2
                }
            )
        });
    }
}
