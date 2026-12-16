// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Point projection onto NURBS curves and surfaces.
//!
//! Finds the closest point on a curve or surface to a given point in space.
//! Used for Boolean classification, snapping, distance queries, and
//! tessellation refinement.
//!
//! Algorithms follow NURBS Book A6.1–A6.6: subdivision for initial guess
//! followed by Newton–Raphson refinement.

use crate::MathError;
use crate::compact_sort::CompactSort;
use crate::fma::FusedMulAdd;
use crate::nurbs::curve::NurbsCurve;
use crate::nurbs::surface::{DerivativeScratch, NurbsSurface};
use crate::vec::Point3;
use std::sync::Arc;

/// Maximum Newton iterations before declaring convergence failure.
const MAX_ITERATIONS: usize = 50;

/// Newton iterations allowed when the caller supplied the starting point.
///
/// Failing early is what lets a caller treat a seeded call as a cheap attempt
/// it can walk away from: the point of a cap is that a seed outside the
/// answer's basin costs less than the grid search it was trying to skip. That
/// search is `(SURFACE_GRID_SIZE + 1)²` = 81 surface evaluations, against
/// roughly two or three per Newton step, so the break-even is somewhere near
/// thirty steps and this leaves clear headroom.
///
/// It must not be tighter than a legitimate solve needs, though, and that is
/// what sets the floor. A seed already on the surface converges on the
/// point-coincidence test within a couple of steps, but one projecting a point
/// that sits *off* the surface has to reach the perpendicular foot instead,
/// which takes longer — cutting those short turns a working seed into a
/// rejection that pays for both paths. Measured over trimmed NURBS faces,
/// eight was tight enough to do exactly that; twelve costs the same as thirty.
const SEEDED_MAX_ITERATIONS: usize = 12;

/// Number of grid subdivisions per direction for surface coarse search.
const SURFACE_GRID_SIZE: usize = 8;

/// Seed intervals per knot span on each axis of
/// [`SurfaceSeedGrid::for_surface_spans`].
const SPAN_SEED_SAMPLES: usize = 4;

/// Most nodes on one axis of [`SurfaceSeedGrid::for_surface_spans`], so a
/// surface of very many spans costs at most `MAX_SPAN_SEED_AXIS²` evaluations.
const MAX_SPAN_SEED_AXIS: usize = 257;

// ---------------------------------------------------------------------------
// Public result types
// ---------------------------------------------------------------------------

/// Result of projecting a point onto a curve.
#[derive(Debug, Clone, Copy)]
pub struct CurveProjection {
    /// Parameter value at the closest point.
    pub parameter: f64,
    /// The closest point on the curve.
    pub point: Point3,
    /// Distance from the input point to the closest point.
    pub distance: f64,
}

/// Result of projecting a point onto a surface.
#[derive(Debug, Clone, Copy)]
pub struct SurfaceProjection {
    /// Parameter value u at the closest point.
    pub u: f64,
    /// Parameter value v at the closest point.
    pub v: f64,
    /// The closest point on the surface.
    pub point: Point3,
    /// Distance from the input point to the closest point.
    pub distance: f64,
}

// ---------------------------------------------------------------------------
// Curve projection
// ---------------------------------------------------------------------------

/// Find the closest point on a NURBS curve to the given point.
///
/// Samples each knot span for initial guesses, then uses Newton–Raphson
/// refinement (NURBS Book A6.1 + A6.3–A6.4).
///
/// # Errors
///
/// Returns an error if the curve has no non-empty knot span.
pub fn project_point_to_curve(
    curve: &NurbsCurve,
    point: Point3,
    tolerance: f64,
) -> Result<CurveProjection, MathError> {
    let knots = curve.knots();
    let p = curve.degree();
    let u_min = knots[p];
    let u_max = knots[knots.len() - p - 1];

    let candidates = curve_coarse_search(curve, point)?;

    // Run Newton from each candidate and keep the globally closest result.
    let mut best_u = u_min;
    let mut best_pt = curve.evaluate(u_min);
    let mut best_dist = (best_pt - point).length();

    for u_guess in candidates {
        let (u_refined, pt_refined) =
            curve_newton_refine(curve, point, u_guess, u_min, u_max, tolerance);
        let dist = (pt_refined - point).length();
        if dist < best_dist {
            best_dist = dist;
            best_u = u_refined;
            best_pt = pt_refined;
        }
    }

    Ok(CurveProjection {
        parameter: best_u,
        point: best_pt,
        distance: best_dist,
    })
}

/// Coarse search: sample each non-empty knot span to find multiple candidate
/// parameter values for Newton refinement.
///
/// Sampling the original curve is equivalent to sampling a Bezier
/// decomposition at the same parameters, but avoids repeatedly inserting
/// knots and copying attacker-sized control-point and knot vectors.  Keeping
/// this pass linear in the number of knot spans is important because point
/// projection is also used while inspecting imported edge endpoints.
///
/// Returns a sorted list of candidate parameters (best first) to use as
/// Newton seeds. Using multiple seeds avoids converging to a local minimum.
///
/// The public coarse-seed helper exposes the same sweep (all span samples,
/// best first) so import adapters can re-seed refinement deterministically
/// without reimplementing the sampling.
#[allow(clippy::cast_precision_loss)]
fn curve_coarse_search(curve: &NurbsCurve, point: Point3) -> Result<Vec<f64>, MathError> {
    let (u_min, u_max) = curve.domain();
    // Collect all (distance_sq, parameter) samples.
    let mut samples: Vec<(f64, f64)> = Vec::new();
    let knots = curve.knots();
    let degree = curve.degree();
    let n_samples = (degree + 1).max(5) * 2;

    for span in degree..knots.len().saturating_sub(degree + 1) {
        let u_start = knots[span];
        let u_end = knots[span + 1];
        if u_end <= u_start {
            continue;
        }

        // Sample points along the non-empty knot span. Shared span endpoints
        // may be sampled twice, matching the old decomposed-curve search.
        for i in 0..=n_samples {
            let t = i as f64 / n_samples as f64;
            let u = t.fma(u_end - u_start, u_start);
            let pt = curve.evaluate(u);
            let d_sq = (pt - point).length_squared();
            samples.push((d_sq, u));
        }
    }

    if samples.is_empty() {
        return Err(MathError::EmptyInput);
    }

    // Sort by distance and return the best candidates.
    // hot: n up to 308, ~33k n*log2(n) work in one criterion --test + native perf pass.
    #[allow(clippy::disallowed_methods)]
    samples.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));

    // Take the top few unique candidates (spatially separated).
    let mut candidates = Vec::new();
    let max_candidates = 5;
    for &(_, u) in &samples {
        if candidates.len() >= max_candidates {
            break;
        }
        // Skip candidates too close to one we already have.
        let dominated = candidates
            .iter()
            .any(|&c: &f64| ((c - u) / (u_max - u_min)).abs() < 1e-10);
        if !dominated {
            candidates.push(u);
        }
    }

    Ok(candidates)
}

/// Full coarse sweep behind the private coarse search: every non-empty-span
/// sample, ordered best first, without the five-candidate truncation.
///
/// Import adapters ruling out an ambiguous second foot need the whole sweep,
/// not just the winner's neighbourhood: a bitangent carrier's losing branch
/// can sit far from every top-five seed. The samples — and therefore the
/// verdict — are a pure function of the carrier and the query point.
#[allow(clippy::cast_precision_loss)]
pub fn curve_coarse_seeds_public(curve: &NurbsCurve, point: Point3) -> Vec<f64> {
    let knots = curve.knots();
    let degree = curve.degree();
    let n_samples = (degree + 1).max(5) * 2;

    let mut samples: Vec<(f64, f64)> = Vec::new();
    for span in degree..knots.len().saturating_sub(degree + 1) {
        let u_start = knots[span];
        let u_end = knots[span + 1];
        if u_end <= u_start {
            continue;
        }
        for i in 0..=n_samples {
            let t = i as f64 / n_samples as f64;
            let u = t.fma(u_end - u_start, u_start);
            let pt = curve.evaluate(u);
            let d_sq = (pt - point).length_squared();
            samples.push((d_sq, u));
        }
    }
    samples.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    samples.into_iter().map(|(_, u)| u).collect()
}

/// Newton–Raphson refinement for curve point projection.
///
/// Finds parameter u that minimizes ||C(u) - P|| starting from `u_init`.
/// Always returns a result — falls back to the best iterate if formal
/// convergence criteria are not met within the maximum iteration budget.
///
/// This is the public entry point to the same refinement
/// [`project_point_to_curve`] runs per coarse-search seed. Import adapters
/// that must rule out a second ambiguous foot re-sweep the carrier with
/// their own seeds and need the identical iteration here, not a copy.
#[allow(clippy::suspicious_operation_groupings)]
pub fn curve_newton_refine_public(
    curve: &NurbsCurve,
    point: Point3,
    u_init: f64,
    u_min: f64,
    u_max: f64,
    tolerance: f64,
) -> (f64, Point3) {
    curve_newton_refine(curve, point, u_init, u_min, u_max, tolerance)
}

#[allow(clippy::suspicious_operation_groupings)]
fn curve_newton_refine(
    curve: &NurbsCurve,
    point: Point3,
    u_init: f64,
    u_min: f64,
    u_max: f64,
    tolerance: f64,
) -> (f64, Point3) {
    let tol_sq = tolerance * tolerance;
    // Work with derivatives in a unit parameter interval. Knot units and
    // offsets must not change Newton conditioning or geometric termination.
    let parameter_scale = u_max - u_min;
    let mut u = u_init;
    let mut best_u = u;
    let mut best_dist_sq = f64::INFINITY;

    for _ in 0..MAX_ITERATIONS {
        let ders = curve.derivatives2(u);
        let c_pt = Point3::new(ders[0].x(), ders[0].y(), ders[0].z());
        let c_prime = ders[1] * parameter_scale;
        let c_double_prime = (ders[2] * parameter_scale) * parameter_scale;
        let diff = c_pt - point; // C(u) - P

        let dist_sq = diff.length_squared();

        if dist_sq < best_dist_sq {
            best_dist_sq = dist_sq;
            best_u = u;
        }

        // Convergence check 1: point coincidence.
        if dist_sq < tol_sq {
            return (u, c_pt);
        }

        // f(u) = C'(u) · (C(u) - P)
        let f_val = c_prime.dot(diff);

        // Convergence check 2: zero cosine (perpendicularity).
        // cos²(angle) = (C'·diff)² / (|C'|² · |diff|²) < tol²
        let c_prime_len_sq = c_prime.length_squared();
        if c_prime_len_sq > 1e-30 && dist_sq > tol_sq {
            let cos_sq = (f_val * f_val) / (c_prime_len_sq * dist_sq);
            if cos_sq < tol_sq {
                return (u, c_pt);
            }
        }

        // f'(u) = C''(u) · (C(u) - P) + |C'(u)|²
        let f_prime = c_double_prime.dot(diff) + c_prime_len_sq;

        // Guard against zero denominator.
        if f_prime.abs() < 1e-30 {
            return (u, c_pt);
        }

        let delta = f_val / f_prime;
        let u_new = (-delta).fma(parameter_scale, u).clamp(u_min, u_max);

        // Guard NaN.
        if u_new.is_nan() {
            break;
        }

        // Convergence check 3: geometric step negligible, including a
        // constrained endpoint. A small step in knot units alone proves none
        // of this when the knot domain is very small or translated.
        let pt = curve.evaluate(u_new);
        // Exact equality detects a rounded fixed point or a clamped endpoint.
        #[allow(clippy::float_cmp)]
        let stationary_parameter = u_new == u;
        if (pt - c_pt).length_squared() < tol_sq || stationary_parameter {
            return if (pt - point).length_squared() <= best_dist_sq {
                (u_new, pt)
            } else {
                (best_u, curve.evaluate(best_u))
            };
        }

        u = u_new;
    }

    // Return the best point found during iteration.
    let pt = curve.evaluate(best_u);
    (best_u, pt)
}

// ---------------------------------------------------------------------------
// Surface projection
// ---------------------------------------------------------------------------

/// Find the closest point on a NURBS surface to the given point.
///
/// Uses grid evaluation for initial guess, then 2D Newton–Raphson
/// refinement (NURBS Book A6.2 + A6.5–A6.6).
///
/// # Errors
///
/// Returns [`MathError::ConvergenceFailure`] if Newton iteration does not
/// converge within the maximum number of iterations.
pub fn project_point_to_surface(
    surface: &NurbsSurface,
    point: Point3,
    tolerance: f64,
) -> Result<SurfaceProjection, MathError> {
    let seed = surface.seed_grid().nearest(point);
    refine_or_descend_from(surface, point, tolerance, seed)
}

/// The coarse grid [`project_point_to_surface`] searches to find a Newton
/// start, evaluated once and reusable across many points.
///
/// The grid is a property of the surface alone — the query point only picks
/// the nearest node — yet [`project_point_to_surface`] rebuilds all
/// `(SURFACE_GRID_SIZE + 1)²` = 81 surface evaluations on every call. A caller
/// projecting many points onto one surface can build this once and hand it to
/// [`project_point_to_surface_with_grid`], which then costs 81 distance
/// comparisons instead of 81 surface evaluations — the same answer, bit for
/// bit, because it is the same grid and so the same seed.
///
/// Unlike a seed supplied by the caller, this changes nothing about where
/// Newton starts, so it carries none of the judgement
/// [`project_point_to_surface_seeded`] asks for.
#[derive(Debug, Clone)]
pub struct SurfaceSeedGrid {
    /// `(u, v, S(u, v))` in the order the grid is scanned, so nearest-node
    /// ties resolve the same way on every call. Shared, so a copy of the
    /// grid a surface keeps costs no node copies.
    nodes: Arc<[(f64, f64, Point3)]>,
    /// Bounding boxes of rectangular blocks of nodes, present when the grid
    /// is large enough for them to pay and every node is finite.
    tiles: Option<Arc<SeedTiles>>,
    /// `(u_min, v_min)`: the seed when no node compares closer (a NaN point
    /// or surface), as the uncached scan always answered.
    origin: (f64, f64),
}

/// Grids with fewer nodes than this are scanned whole: the coarse grid's 81
/// nodes cost less to scan than to bound.
const MIN_TILED_NODES: usize = 256;

/// Rows and columns of grid nodes per tile.
const TILE_SIDE: usize = 8;

/// A tile is skipped only when `lower · (1 − TILE_PRUNE_SLACK) −
/// TILE_PRUNE_FLOOR` still exceeds the best squared distance. The rounded box
/// bound overstates the exact one by at most a few units in the last place
/// (plus subnormal rounding), and a node's rounded squared distance
/// understates its exact one by as little, so a skipped tile holds no node
/// that rounds to the best distance or below it.
const TILE_PRUNE_SLACK: f64 = 1e-12;
/// See [`TILE_PRUNE_SLACK`]: far above the subnormal rounding of three
/// squares and two sums.
const TILE_PRUNE_FLOOR: f64 = 1e-300;

/// One rectangular block of grid nodes and the box holding their points.
#[derive(Debug)]
struct SeedTile {
    rows: std::ops::Range<usize>,
    columns: std::ops::Range<usize>,
    lo: [f64; 3],
    hi: [f64; 3],
}

impl SeedTile {
    /// Squared distance from `point` to the box, rounded. `point` is finite.
    fn lower_bound(&self, point: Point3) -> f64 {
        let p = [point.x(), point.y(), point.z()];
        let mut sum = 0.0;
        for k in 0..3 {
            let gap = if p[k] < self.lo[k] {
                self.lo[k] - p[k]
            } else if p[k] > self.hi[k] {
                p[k] - self.hi[k]
            } else {
                0.0
            };
            sum += gap * gap;
        }
        sum
    }
}

/// The tiles of a grid of `columns` nodes per row.
#[derive(Debug)]
struct SeedTiles {
    columns: usize,
    tiles: Vec<SeedTile>,
}

impl SeedTiles {
    /// Tiles for `nodes` laid out in rows of `columns`, or `None` when the
    /// grid is small, not rectangular, or holds a non-finite point (the plain
    /// scan keeps its NaN and infinity handling there).
    fn build(nodes: &[(f64, f64, Point3)], columns: usize) -> Option<Self> {
        if nodes.len() < MIN_TILED_NODES || columns == 0 || !nodes.len().is_multiple_of(columns) {
            return None;
        }
        let finite = |p: Point3| p.x().is_finite() && p.y().is_finite() && p.z().is_finite();
        if !nodes.iter().all(|&(_, _, p)| finite(p)) {
            return None;
        }
        let rows = nodes.len() / columns;
        let mut tiles = Vec::new();
        for r0 in (0..rows).step_by(TILE_SIDE) {
            let r1 = (r0 + TILE_SIDE).min(rows);
            for c0 in (0..columns).step_by(TILE_SIDE) {
                let c1 = (c0 + TILE_SIDE).min(columns);
                let mut lo = [f64::INFINITY; 3];
                let mut hi = [f64::NEG_INFINITY; 3];
                for r in r0..r1 {
                    for &(_, _, p) in &nodes[r * columns + c0..r * columns + c1] {
                        for (k, x) in [p.x(), p.y(), p.z()].into_iter().enumerate() {
                            lo[k] = lo[k].min(x);
                            hi[k] = hi[k].max(x);
                        }
                    }
                }
                tiles.push(SeedTile {
                    rows: r0..r1,
                    columns: c0..c1,
                    lo,
                    hi,
                });
            }
        }
        Some(Self { columns, tiles })
    }

    /// [`SurfaceSeedGrid::scan`]'s answer for a finite `point`, visiting only
    /// tiles that can hold it: the tile nearest by its box first, then every
    /// other tile whose box is not provably farther than the best node so far.
    /// Ties keep the lowest index, the node the in-order scan meets first.
    fn nearest(&self, nodes: &[(f64, f64, Point3)], point: Point3) -> Option<(usize, f64)> {
        self.search(nodes, point, &mut 0)
    }

    /// The nodes [`Self::nearest`] examines for `point` (a work count).
    #[cfg(test)]
    fn examined(&self, nodes: &[(f64, f64, Point3)], point: Point3) -> usize {
        let mut examined = 0;
        self.search(nodes, point, &mut examined);
        examined
    }

    /// [`Self::nearest`], adding the number of nodes examined to `examined`.
    fn search(
        &self,
        nodes: &[(f64, f64, Point3)],
        point: Point3,
        examined: &mut usize,
    ) -> Option<(usize, f64)> {
        let mut first = 0;
        let mut first_bound = f64::INFINITY;
        for (index, tile) in self.tiles.iter().enumerate() {
            let bound = tile.lower_bound(point);
            if bound < first_bound {
                first_bound = bound;
                first = index;
            }
        }
        let mut best: Option<(usize, f64)> = None;
        let mut best_dist_sq = f64::INFINITY;
        let mut visit =
            |tile: &SeedTile, best: &mut Option<(usize, f64)>, best_dist_sq: &mut f64| {
                *examined += tile.rows.len() * tile.columns.len();
                for row in tile.rows.clone() {
                    let base = row * self.columns;
                    for index in base + tile.columns.start..base + tile.columns.end {
                        let delta = nodes[index].2 - point;
                        // Partial sums never exceed the full sum, so a partial
                        // strictly above the best cannot win or tie.
                        let d_sq = delta.x() * delta.x();
                        if d_sq > *best_dist_sq {
                            continue;
                        }
                        let d_sq = delta.y().fma(delta.y(), d_sq);
                        if d_sq > *best_dist_sq {
                            continue;
                        }
                        let d_sq = delta.z().fma(delta.z(), d_sq);
                        // An exact tie goes to the lower index, as in the scan.
                        #[allow(clippy::float_cmp)]
                        let wins = d_sq < *best_dist_sq
                            || best.is_some_and(|(held, _)| d_sq == *best_dist_sq && index < held);
                        if wins {
                            *best_dist_sq = d_sq;
                            *best = Some((index, d_sq));
                        }
                    }
                }
            };
        visit(&self.tiles[first], &mut best, &mut best_dist_sq);
        for (index, tile) in self.tiles.iter().enumerate() {
            if index == first {
                continue;
            }
            let bound = tile.lower_bound(point);
            if bound.is_finite()
                && bound * (1.0 - TILE_PRUNE_SLACK) - TILE_PRUNE_FLOOR > best_dist_sq
            {
                continue;
            }
            visit(tile, &mut best, &mut best_dist_sq);
        }
        best
    }
}

impl SurfaceSeedGrid {
    /// The coarse grid for `surface`.
    ///
    /// The grid is evaluated once per surface and kept with it, so this
    /// shares its 81 nodes rather than evaluating them again.
    #[must_use]
    pub fn for_surface(surface: &NurbsSurface) -> Self {
        surface.seed_grid().clone()
    }

    /// A seed grid with nodes in every knot span of `surface`.
    ///
    /// The coarse grid has nine nodes per axis whatever the knot vector, so
    /// on an axis of many spans a node can lie a span or more from the
    /// answer, and Newton from there settles on another stationary point of
    /// the distance: a cubic flank of 28 spans read an edge lying on it as
    /// 6.7e-3 off. Each axis here takes every distinct knot and four
    /// intervals per span, never fewer nodes than the coarse grid, and at
    /// most 257 nodes (uniform past that).
    /// It is evaluated on first use and kept with the immutable surface, so
    /// repeated calls share the nodes rather than reevaluating them. Request
    /// it only where the coarse seed has been seen to miss.
    #[must_use]
    pub fn for_surface_spans(surface: &NurbsSurface) -> Self {
        surface.span_seed_grid().clone()
    }

    /// A grid over `nodes` laid out in rows of `columns`.
    fn from_rows(nodes: Vec<(f64, f64, Point3)>, columns: usize, origin: (f64, f64)) -> Self {
        let tiles = SeedTiles::build(&nodes, columns).map(Arc::new);
        Self {
            nodes: nodes.into(),
            tiles,
            origin,
        }
    }

    /// Evaluate the span-aware grid for `surface`.
    pub(crate) fn build_spans(surface: &NurbsSurface) -> Self {
        let (u_min, u_max, v_min, v_max) = surface_domain(surface);
        let us = span_seed_axis(surface.knots_u(), (u_min, u_max));
        let vs = span_seed_axis(surface.knots_v(), (v_min, v_max));
        let mut nodes = Vec::with_capacity(us.len() * vs.len());
        for &u in &us {
            for &v in &vs {
                nodes.push((u, v, surface.evaluate(u, v)));
            }
        }
        Self::from_rows(nodes, vs.len(), (u_min, v_min))
    }

    /// Evaluate the coarse grid for `surface`.
    pub(crate) fn build(surface: &NurbsSurface) -> Self {
        let (u_min, u_max, v_min, v_max) = surface_domain(surface);
        let n = SURFACE_GRID_SIZE;
        let mut nodes = Vec::with_capacity((n + 1) * (n + 1));
        for i in 0..=n {
            #[allow(clippy::cast_precision_loss)]
            let u = (i as f64 / n as f64).fma(u_max - u_min, u_min);
            for j in 0..=n {
                #[allow(clippy::cast_precision_loss)]
                let v = (j as f64 / n as f64).fma(v_max - v_min, v_min);
                nodes.push((u, v, surface.evaluate(u, v)));
            }
        }
        Self::from_rows(nodes, n + 1, (u_min, v_min))
    }

    /// The grid node nearest `point`: the first node in scan order with the
    /// smallest squared distance (strict `<` tie-break).
    fn nearest(&self, point: Point3) -> (f64, f64) {
        self.nearest_sample(point)
            .map_or(self.origin, |(index, _)| {
                let (u, v, _) = self.nodes[index];
                (u, v)
            })
    }

    /// The first node in scan order with the smallest squared distance and
    /// that distance, `None` when no distance compares below infinity. A
    /// tiled grid answers a finite point from the tiles that can hold the
    /// node, with the same index and the same bits as [`Self::scan`].
    fn nearest_sample(&self, point: Point3) -> Option<(usize, f64)> {
        let finite = point.x().is_finite() && point.y().is_finite() && point.z().is_finite();
        match &self.tiles {
            Some(tiles) if finite => tiles.nearest(&self.nodes, point),
            _ => self.scan(point),
        }
    }

    /// Retain the exact full-fold distance of the selected node. Appending a
    /// square cannot decrease a nonnegative rounded partial sum, so a partial
    /// already `>= best` cannot win the strict comparison. NaN comparisons do
    /// not prune. Every surviving term keeps `length_squared`'s FMA order.
    fn scan(&self, point: Point3) -> Option<(usize, f64)> {
        let mut best = None;
        let mut best_dist_sq = f64::INFINITY;
        for (index, &(_, _, pt)) in self.nodes.iter().enumerate() {
            let delta = pt - point;
            let d_sq = delta.x() * delta.x();
            if d_sq >= best_dist_sq {
                continue;
            }
            let d_sq = delta.y().fma(delta.y(), d_sq);
            if d_sq >= best_dist_sq {
                continue;
            }
            let d_sq = delta.z().fma(delta.z(), d_sq);
            if d_sq < best_dist_sq {
                best_dist_sq = d_sq;
                best = Some((index, d_sq));
            }
        }
        best
    }
}

/// [`project_point_to_surface`] with the coarse grid supplied rather than
/// rebuilt.
///
/// Returns exactly what [`project_point_to_surface`] would, provided `grid`
/// was built from `surface`: same nodes, same scan order, same nearest node,
/// so the same Newton start and the same result. Passing a grid built from a
/// *different* surface is not unsafe but is meaningless — the seed would be a
/// point of some other surface.
///
/// # Errors
///
/// Returns [`MathError::ConvergenceFailure`] if Newton iteration does not
/// converge within the maximum number of iterations.
pub fn project_point_to_surface_with_grid(
    surface: &NurbsSurface,
    point: Point3,
    tolerance: f64,
    grid: &SurfaceSeedGrid,
) -> Result<SurfaceProjection, MathError> {
    refine_or_descend_from(surface, point, tolerance, grid.nearest(point))
}

/// Find the closest point on a NURBS surface to `point`, starting Newton from
/// `seed` rather than from a fresh coarse search.
///
/// [`project_point_to_surface`] spends a `(SURFACE_GRID_SIZE + 1)²` = 81-point
/// grid evaluation on every call purely to find somewhere to start. A caller
/// projecting many points onto one surface — successive samples along a trim
/// curve, a walk across a patch — already knows roughly where each one lands
/// and can say so, which is the bulk of the cost gone.
///
/// The seed is clamped into the knot domain, and a non-finite one is refused.
/// The refiner takes its starting iterate unclamped and has no NaN guard, and
/// several of its exits can hand that iterate straight back, so an unchecked
/// seed could surface as a result whose `(u, v)` lies outside the domain while
/// `distance` describes the clamped evaluation somewhere else entirely.
///
/// # `Ok` is not a result here — check the residual
///
/// Newton solves for perpendicularity, not for the nearest point, and takes no
/// descent test. From a seed outside the answer's basin it settles on whatever
/// stationary point of the distance it does reach: a second normal footpoint
/// across a concave patch, or the far side of a surface that closes on itself.
/// Two of the refiner's exits — a negligible step, a singular Jacobian — also
/// return successfully without having converged at all.
///
/// So treat this as an attempt, and judge it by
/// [`SurfaceProjection::distance`] against the residual the call ought to have
/// produced, falling back to [`project_point_to_surface`] when it disappoints.
/// That test is sound: `distance` is measured from the surface evaluated at
/// the returned parameters, so it reports where the iteration truly landed on
/// every one of those exits.
///
/// The one thing it cannot report is a degenerate row — a pole, a collapsed
/// edge — where every parameter along the row maps to the same point, so the
/// residual stays small whichever one comes back. [`project_point_to_surface`]
/// is no better there: its grid picks arbitrarily among the same equivalent
/// answers.
///
/// # Errors
///
/// Returns [`MathError::ParameterOutOfRange`] if either seed coordinate is not
/// finite, or [`MathError::ConvergenceFailure`] if Newton has not converged
/// within the seeded iteration budget — deliberately shorter than
/// [`project_point_to_surface`]'s, so that walking away from a poor seed costs
/// less than the grid search it was trying to skip.
pub fn project_point_to_surface_seeded(
    surface: &NurbsSurface,
    point: Point3,
    tolerance: f64,
    seed: (f64, f64),
) -> Result<SurfaceProjection, MathError> {
    if !seed.0.is_finite() || !seed.1.is_finite() {
        return Err(MathError::ParameterOutOfRange {
            value: if seed.0.is_finite() { seed.1 } else { seed.0 },
            min: f64::MIN,
            max: f64::MAX,
        });
    }
    refine_from(surface, point, tolerance, seed, SEEDED_MAX_ITERATIONS)
}

/// [`refine_from`] with the full iteration budget, and where plain Newton
/// fails to converge, [`descend_from`] from the same seed.
///
/// Only the failure path changes: a projection plain Newton settles keeps its
/// result bit for bit. Where the descent does not reach the point either, the
/// call fails with plain Newton's own error, so every caller's fallback for a
/// failed projection (a span-aligned reseed, a mesh reading) still runs.
fn refine_or_descend_from(
    surface: &NurbsSurface,
    point: Point3,
    tolerance: f64,
    seed: (f64, f64),
) -> Result<SurfaceProjection, MathError> {
    match refine_from(surface, point, tolerance, seed, MAX_ITERATIONS) {
        Err(error @ MathError::ConvergenceFailure { .. }) => {
            descend_from(surface, point, tolerance, seed, MAX_ITERATIONS).ok_or(error)
        }
        settled => settled,
    }
}

/// Projected Gauss–Newton from `seed` with a backtracking line search, for
/// projections plain Newton fails to converge on. Succeeds only on reaching
/// the point itself — [`NurbsSurface::evaluate`] within `tolerance` of it at
/// the final parameters — and is `None` otherwise. Trial steps where the
/// rational denominator may not resolve ([`weights_resolve`]) are halved
/// again rather than evaluated.
///
/// The undamped iteration of [`surface_newton_refine`] linearises the surface
/// at its current iterate and takes the whole step. Where the parameter speed
/// jumps between knot spans — a walked blend band is degree one along its
/// rail, its stations unevenly spaced — that step, sized by one span's
/// partial, lands spans past the foot, and the next one lands as far back: a
/// point lying on the band's rail was read as a cycle of three iterates
/// 5e-3 to 0.12 away, never converging.
///
/// Here a step is halved until the surface comes no farther from `point`,
/// to within the evaluation's rounding at its coordinates. A parameter on a
/// clamped domain edge whose step would leave the domain is held there and
/// the other solved alone, so clamping never turns the step away from
/// descent.
///
/// Why coincidence and nothing weaker: a descent from a seed in the wrong
/// basin settles on a least distance that is not the foot — perpendicular,
/// or held by a domain edge — and reporting it would replace the failure a
/// caller reseeds on with a wrong answer. On a strip swept many turns, 184
/// of 2005 points lying on it did exactly that. A point within `tolerance`
/// of the surface is its own foot, whatever basin the walk came through.
#[allow(clippy::many_single_char_names)]
fn descend_from(
    surface: &NurbsSurface,
    point: Point3,
    tolerance: f64,
    seed: (f64, f64),
    max_iterations: usize,
) -> Option<SurfaceProjection> {
    /// Halvings of a step before it counts as unable to descend.
    const MAX_HALVINGS: usize = 40;
    let (u_min, u_max, v_min, v_max) = surface_domain(surface);
    let closed = (surface.is_periodic_u(), surface.is_periodic_v());
    let mut u = seed.0.clamp(u_min, u_max);
    let mut v = seed.1.clamp(v_min, v_max);
    let mut scratch = DerivativeScratch::new();
    // The last pass only reads the final iterate.
    for pass in 0..=max_iterations {
        // Success is read on the public evaluator every caller measures with:
        // the derivative solve rounds differently, and far from the origin
        // its point can land on the query while `evaluate` does not.
        let reached = surface.evaluate(u, v);
        let reached_distance = (reached - point).length();
        if reached_distance < tolerance {
            return Some(SurfaceProjection {
                u,
                v,
                point: reached,
                distance: reached_distance,
            });
        }
        if pass == max_iterations {
            break;
        }
        let (position, deriv_u, deriv_v) = scratch.point_and_partials_from(surface, u, v);
        let r = Point3::new(position.x(), position.y(), position.z()) - point;
        let dist = r.length();
        let (g_u, g_v) = (deriv_u.dot(r), deriv_v.dot(r));
        let j00 = deriv_u.dot(deriv_u);
        let j01 = deriv_u.dot(deriv_v);
        let j11 = deriv_v.dot(deriv_v);
        // The undamped iteration's regularised normal equations.
        let lambda = if j00.fma(j11, -(j01 * j01)).abs() < (j00 + j11).max(1e-30) * 1e-12 {
            (j00 + j11).max(1e-10) * 1e-4
        } else {
            0.0
        };
        let (a, c) = (j00 + lambda, j11 + lambda);
        let det = a.fma(c, -(j01 * j01));
        if det.is_nan() || det.abs() < 1e-30 {
            return None;
        }
        let mut delta_u = (-g_u).fma(c, g_v * j01) / det;
        let mut delta_v = a.fma(-g_v, j01 * g_u) / det;
        // Hold a parameter on its clamped edge when the step would leave the
        // domain there, and solve for the other alone.
        let leaves = |t: f64, delta: f64, lo: f64, hi: f64, closed: bool| {
            !closed && ((t <= lo && delta < 0.0) || (t >= hi && delta > 0.0))
        };
        match (
            leaves(u, delta_u, u_min, u_max, closed.0),
            leaves(v, delta_v, v_min, v_max, closed.1),
        ) {
            (true, true) => return None,
            (true, false) if c > 0.0 => (delta_u, delta_v) = (0.0, -g_v / c),
            (false, true) if a > 0.0 => (delta_u, delta_v) = (-g_u / a, 0.0),
            (true, false) | (false, true) => return None,
            (false, false) => {}
        }
        // Distances within the evaluation's rounding of each other are a
        // tie: near the point a step moves the distance by less than the
        // surface's evaluation error at these coordinates, and refusing a tie
        // would stop the walk short of it. Candidates are read on the same
        // evaluator as `dist`.
        let magnitude = point.x().abs().max(point.y().abs()).max(point.z().abs()) + dist;
        let ceiling = (64.0 * f64::EPSILON).mul_add(magnitude, dist);
        let mut scale = 1.0;
        let mut accepted = None;
        for _ in 0..MAX_HALVINGS {
            let u_new = advance_parameter(u, delta_u * scale, u_min, u_max, closed.0);
            let v_new = advance_parameter(v, delta_v * scale, v_min, v_max, closed.1);
            // A trial where the rational denominator can vanish is rejected
            // before any evaluator reads it.
            if !weights_resolve(surface, u_new, v_new) {
                scale *= 0.5;
                continue;
            }
            let (candidate, _, _) = scratch.point_and_partials_from(surface, u_new, v_new);
            let candidate = Point3::new(candidate.x(), candidate.y(), candidate.z());
            if (candidate - point).length() <= ceiling {
                accepted = Some((u_new, v_new));
                break;
            }
            scale *= 0.5;
        }
        (u, v) = accepted?;
    }
    None
}

/// Smallest weighted basis term at which [`weights_resolve`] trusts a
/// rational denominator.
const RESOLVED_WEIGHT_TERM: f64 = 1e-200;

/// Whether every evaluator of `surface` reads a finite, positive rational
/// denominator at `(u, v)`.
///
/// Each evaluator sums terms `N_i(u) · N_j(v) · w_ij / max_weight` over the
/// active control points, multiplying and dividing in its own order. Every
/// factor lies in `[0, 1]` once divided by the largest weight, so whatever
/// the order, every intermediate of a term is at least the term itself: a
/// term of at least [`RESOLVED_WEIGHT_TERM`] reaches the sum unrounded to
/// zero, and the sum of at most a few hundred terms no larger than one is
/// finite. Where every term is smaller, weights spanning hundreds of decades
/// can underflow to a zero denominator that the evaluators assert against.
fn weights_resolve(surface: &NurbsSurface, u: f64, v: f64) -> bool {
    let scale = surface.max_weight();
    if !(scale.is_finite() && scale > 0.0) {
        return false;
    }
    let (pu, pv) = (surface.degree_u(), surface.degree_v());
    let weights = surface.weights();
    let (rows, cols) = (weights.len(), weights[0].len());
    let (knots_u, knots_v) = (surface.knots_u(), surface.knots_v());
    let u = u.clamp(knots_u[pu], knots_u[rows]);
    let v = v.clamp(knots_v[pv], knots_v[cols]);
    let span_u = crate::nurbs::basis::find_span(rows, pu, u, knots_u);
    let span_v = crate::nurbs::basis::find_span(cols, pv, v, knots_v);
    let nu = crate::nurbs::basis::basis_funs(span_u, u, pu, knots_u);
    let nv = crate::nurbs::basis::basis_funs(span_v, v, pv, knots_v);
    // A non-finite basis value (knot spans near the f64 range) would read as
    // zero through `max(0.0)` below and leave the evaluators' denominators NaN.
    if !nu.iter().chain(nv.iter()).all(|value| value.is_finite()) {
        return false;
    }
    let mut largest = 0.0_f64;
    for (i, &n_i) in nu.iter().enumerate() {
        for (j, &n_j) in nv.iter().enumerate() {
            let w = weights[span_u - pu + i][span_v - pv + j] / scale;
            largest = largest.max(n_i.max(0.0) * n_j.max(0.0) * w);
        }
    }
    largest >= RESOLVED_WEIGHT_TERM
}

/// Newton-refine from `seed` — clamped into the knot domain — and package the
/// result. Shared by the seeded and coarse-searched entry points, so the two
/// differ only in where the starting iterate comes from and how long they are
/// willing to chase it.
fn refine_from(
    surface: &NurbsSurface,
    point: Point3,
    tolerance: f64,
    seed: (f64, f64),
    max_iterations: usize,
) -> Result<SurfaceProjection, MathError> {
    let (u_min, u_max, v_min, v_max) = surface_domain(surface);
    let (u_final, v_final, pt_final) = surface_newton_refine(
        surface,
        point,
        seed.0.clamp(u_min, u_max),
        seed.1.clamp(v_min, v_max),
        u_min,
        u_max,
        v_min,
        v_max,
        surface.is_periodic_u(),
        surface.is_periodic_v(),
        tolerance,
        max_iterations,
    )?;

    Ok(SurfaceProjection {
        u: u_final,
        v: v_final,
        point: pt_final,
        distance: (pt_final - point).length(),
    })
}

/// The surface's usable parameter domain `(u_min, u_max, v_min, v_max)`, read
/// off the knot vectors at the degree offsets.
fn surface_domain(surface: &NurbsSurface) -> (f64, f64, f64, f64) {
    let knots_u = surface.knots_u();
    let knots_v = surface.knots_v();
    let pu = surface.degree_u();
    let pv = surface.degree_v();
    (
        knots_u[pu],
        knots_u[knots_u.len() - pu - 1],
        knots_v[pv],
        knots_v[knots_v.len() - pv - 1],
    )
}

/// The node parameters of one axis of [`SurfaceSeedGrid::for_surface_spans`]:
/// every distinct knot inside `domain`, its ends, and evenly spaced nodes
/// within each span; uniform when that would exceed [`MAX_SPAN_SEED_AXIS`].
#[allow(clippy::cast_precision_loss)]
fn span_seed_axis(knots: &[f64], domain: (f64, f64)) -> Vec<f64> {
    let (lo, hi) = domain;
    let mut breaks = vec![lo];
    breaks.extend(knots.iter().copied().filter(|&k| k > lo && k < hi));
    breaks.push(hi);
    breaks.dedup();
    let spans = breaks.len() - 1;
    // Never coarser than the grid the plain search already scans.
    let per_span = SPAN_SEED_SAMPLES.max(SURFACE_GRID_SIZE.div_ceil(spans.max(1)));
    if spans * per_span + 1 > MAX_SPAN_SEED_AXIS {
        let n = MAX_SPAN_SEED_AXIS - 1;
        return (0..=n)
            .map(|i| (i as f64 / n as f64).fma(hi - lo, lo))
            .collect();
    }
    let mut nodes = Vec::with_capacity(spans * per_span + 1);
    for pair in breaks.windows(2) {
        for j in 0..per_span {
            nodes.push((j as f64 / per_span as f64).fma(pair[1] - pair[0], pair[0]));
        }
    }
    nodes.push(hi);
    nodes
}

/// Coarse search: evaluate surface on a uniform grid and find the closest
/// grid point.
#[allow(clippy::cast_precision_loss)]
/// The uncached grid scan, kept as the oracle the cached seed grid must match.
#[cfg(test)]
fn surface_coarse_search(surface: &NurbsSurface, point: Point3) -> (f64, f64) {
    let (u_min, u_max, v_min, v_max) = surface_domain(surface);

    let mut best_u = u_min;
    let mut best_v = v_min;
    let mut best_dist_sq = f64::INFINITY;

    let n = SURFACE_GRID_SIZE;
    for i in 0..=n {
        let u = (i as f64 / n as f64).fma(u_max - u_min, u_min);
        for j in 0..=n {
            let v = (j as f64 / n as f64).fma(v_max - v_min, v_min);
            let pt = surface.evaluate(u, v);
            let d_sq = (pt - point).length_squared();
            if d_sq < best_dist_sq {
                best_dist_sq = d_sq;
                best_u = u;
                best_v = v;
            }
        }
    }

    (best_u, best_v)
}

/// 2D Newton–Raphson refinement for surface point projection.
///
/// Solves the 2×2 system at each step to find the (u, v) that minimizes
/// ||S(u,v) - P||.
#[allow(clippy::too_many_arguments, clippy::similar_names)]
#[allow(clippy::suspicious_operation_groupings)]
fn surface_newton_refine(
    surface: &NurbsSurface,
    point: Point3,
    u_init: f64,
    v_init: f64,
    u_min: f64,
    u_max: f64,
    v_min: f64,
    v_max: f64,
    closed_u: bool,
    closed_v: bool,
    tolerance: f64,
    max_iterations: usize,
) -> Result<(f64, f64, Point3), MathError> {
    let advance = advance_parameter;
    let mut u = u_init;
    let mut v = v_init;
    let mut scratch = DerivativeScratch::new();

    for _ in 0..max_iterations {
        // The scratch solve reads exactly the three entries of the old
        // derivatives(u, v, 1) table, with the same arithmetic and quotient
        // order. Keep the evaluate call on the negligible-step exit below:
        // that exit historically reads position from a different evaluator.
        let (position, deriv_u, deriv_v) = scratch.point_and_partials_from(surface, u, v);
        let s_pt = Point3::new(position.x(), position.y(), position.z());
        let r = s_pt - point; // S(u,v) - P

        // Convergence check 1: point coincidence.
        let dist = r.length();
        if dist < tolerance {
            return Ok((u, v, s_pt));
        }

        // Convergence check 2: zero cosine in both directions.
        let du_len = deriv_u.length();
        let dv_len = deriv_v.length();
        let dot_du_r = deriv_u.dot(r);
        let dot_dv_r = deriv_v.dot(r);
        if du_len > 0.0 && dv_len > 0.0 {
            let cos_u = dot_du_r.abs() / (du_len * dist);
            let cos_v = dot_dv_r.abs() / (dv_len * dist);
            if cos_u < tolerance && cos_v < tolerance {
                return Ok((u, v, s_pt));
            }
        }

        // Build the 2×2 Jacobian and right-hand side.
        // J = [S_u · S_u,  S_u · S_v]
        //     [S_v · S_u,  S_v · S_v]
        let j00 = deriv_u.dot(deriv_u);
        let j01 = deriv_u.dot(deriv_v);
        let j11 = deriv_v.dot(deriv_v);
        // rhs = [-S_u · r, -S_v · r]
        let rhs0 = -dot_du_r;
        let rhs1 = -dot_dv_r;

        // Solve 2×2 system via Cramer's rule: det = j00*j11 - j01²
        // Use a relative threshold so the singularity test stays meaningful
        // near surface poles / cone apex where both derivatives shrink to zero.
        let det = j00.fma(j11, -(j01 * j01));
        let (delta_u, delta_v) = if det.abs() < (j00 + j11).max(1e-30) * 1e-12 {
            // Near-singular: apply Tikhonov (Levenberg–Marquardt) regularisation
            // by adding λI to the normal equations.  This yields a step biased
            // toward zero rather than blowing up, preserving convergence near
            // poles and cone apices.
            let lambda = (j00 + j11).max(1e-10) * 1e-4;
            let j00r = j00 + lambda;
            let j11r = j11 + lambda;
            let det_r = j00r.fma(j11r, -(j01 * j01));
            if det_r.abs() < 1e-30 {
                // Still singular even after regularisation — fall back to a 1-D
                // search along whichever parameter axis has more gradient.
                if j00 > j11 {
                    (rhs0 / j00.max(1e-30), 0.0)
                } else if j11 > 1e-30 {
                    (0.0, rhs1 / j11.max(1e-30))
                } else {
                    return Ok((u, v, s_pt));
                }
            } else {
                (
                    rhs0.fma(j11r, -(rhs1 * j01)) / det_r,
                    j00r.fma(rhs1, -(j01 * rhs0)) / det_r,
                )
            }
        } else {
            (
                rhs0.fma(j11, -(rhs1 * j01)) / det,
                j00.fma(rhs1, -(j01 * rhs0)) / det,
            )
        };

        let u_new = advance(u, delta_u, u_min, u_max, closed_u);
        let v_new = advance(v, delta_v, v_min, v_max, closed_v);

        // Convergence check 3: parameter step negligible. A seam wrap makes
        // (u_new - u) span nearly the whole period, which reads as a large
        // step — never a spurious convergence, so the check stays sound.
        let step = (deriv_u * (u_new - u) + deriv_v * (v_new - v)).length();
        if step < tolerance {
            // A vanishing partial leaves Gauss–Newton blind along that
            // parameter: with S_v = 0 the v-row of the system is zero, so
            // the step is negligible without the point being a foot. A curve
            // that starts with zero speed does this — an involute leaving
            // its base circle, carried into a fitted gear flank, projected
            // points near the flank's root onto the root corner 7e-3 away.
            // Step on the second derivative instead: |S − P|² ≈ |r|² +
            // (S_vv·r)·dv² + ¼|S_vv|²·dv⁴ near such a point, which descends
            // wherever S_vv·r < 0 and is least at dv² = −2·S_vv·r / |S_vv|².
            if let Some((u_next, v_next, pt_next)) = second_order_step(
                surface,
                point,
                (u, v),
                (du_len, dv_len),
                dist,
                (u_min, u_max, v_min, v_max),
                (closed_u, closed_v),
                &advance,
            ) {
                u = u_next;
                v = v_next;
                if (pt_next - point).length() < tolerance {
                    return Ok((u, v, pt_next));
                }
                continue;
            }
            let pt = surface.evaluate(u_new, v_new);
            return Ok((u_new, v_new, pt));
        }

        u = u_new;
        v = v_new;
    }

    Err(MathError::ConvergenceFailure {
        iterations: max_iterations,
    })
}

/// `t` moved by `delta` within `[lo, hi]`.
///
/// On a closed (periodic) direction the domain bound is a seam, not a
/// boundary: clamping there pins Newton on the wrong side of the seam and
/// the small-step exit then returns the clamped point as a silent wrong
/// answer (a near-seam query projects up to half a period off). Wrap the
/// parameter across the seam instead so the walk reaches the true foot.
fn advance_parameter(t: f64, delta: f64, lo: f64, hi: f64, closed: bool) -> f64 {
    let t_new = t + delta;
    if closed && hi > lo {
        lo + (t_new - lo).rem_euclid(hi - lo)
    } else {
        t_new.clamp(lo, hi)
    }
}

/// Largest `|S_t| / |S_s|` at which the partial along `t` counts as
/// vanished: far below any regular parameterization's speed ratio. The
/// second-order step is tried only where Newton's own step was negligible,
/// so it replaces a stalled answer and nothing else.
const VANISHED_PARTIAL: f64 = 1e-9;

/// The second-order step of [`surface_newton_refine`] along a parameter
/// whose partial has vanished, or `None` when neither partial has, when the
/// second derivative does not descend, or when neither side of the step
/// brings the surface within half of `dist`. Returns the new `(u, v)` and the
/// surface point there.
#[allow(clippy::too_many_arguments)]
fn second_order_step(
    surface: &NurbsSurface,
    point: Point3,
    (u, v): (f64, f64),
    (du_len, dv_len): (f64, f64),
    dist: f64,
    (u_min, u_max, v_min, v_max): (f64, f64, f64, f64),
    (closed_u, closed_v): (bool, bool),
    advance: &impl Fn(f64, f64, f64, f64, bool) -> f64,
) -> Option<(f64, f64, Point3)> {
    let along_v = dv_len <= VANISHED_PARTIAL * du_len;
    let along_u = du_len <= VANISHED_PARTIAL * dv_len;
    if along_u == along_v {
        // Neither has vanished, or both (a collapsed point): Newton's own
        // regularised step handles those.
        return None;
    }
    let ders = surface.derivatives(u, v, 2);
    let position = ders[0][0];
    let r = Point3::new(position.x(), position.y(), position.z()) - point;
    let second = if along_v { ders[0][2] } else { ders[2][0] };
    let curvature = second.dot(r);
    let second_sq = second.dot(second);
    if !(curvature < 0.0 && second_sq > 0.0) {
        return None;
    }
    let step = (-2.0 * curvature / second_sq).sqrt();
    let candidate = |sign: f64| {
        let (u_new, v_new) = if along_v {
            (u, advance(v, sign * step, v_min, v_max, closed_v))
        } else {
            (advance(u, sign * step, u_min, u_max, closed_u), v)
        };
        let pt = surface.evaluate(u_new, v_new);
        (u_new, v_new, pt, (pt - point).length())
    };
    let (forward, backward) = (candidate(1.0), candidate(-1.0));
    let best = if forward.3 <= backward.3 {
        forward
    } else {
        backward
    };
    // A stall leaves the point far from its foot, so the step must at least
    // halve the distance. A point already within a hair of the surface at a
    // vanished partial (an imported patch's flat row) gains next to nothing
    // from a long parameter jump along a nearly flat direction, and keeps
    // Newton's answer.
    (best.3 <= 0.5 * dist).then_some((best.0, best.1, best.2))
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
#[allow(clippy::expect_used)]
mod tests {
    use super::*;
    use crate::vec::Vec3;

    const TOL: f64 = 1e-8;

    /// A bicubic wave of 12 × 14 spans.
    fn many_span_wave() -> NurbsSurface {
        let (nu, nv) = (15, 17);
        let knots = |n: usize| {
            let spans = n - 3;
            let mut k = vec![0.0; 4];
            for i in 1..spans {
                #[allow(clippy::cast_precision_loss)]
                k.push(i as f64 / spans as f64);
            }
            k.extend([1.0; 4]);
            k
        };
        #[allow(clippy::cast_precision_loss)]
        let control_points = (0..nu)
            .map(|i| {
                (0..nv)
                    .map(|j| {
                        let (x, y) = (i as f64, j as f64);
                        Point3::new(x, y, (0.9 * x).sin() * (0.7 * y).cos() * 2.0)
                    })
                    .collect()
            })
            .collect();
        NurbsSurface::new(
            3,
            3,
            knots(nu),
            knots(nv),
            control_points,
            vec![vec![1.0; nv]; nu],
        )
        .expect("valid many-span wave")
    }

    /// A simple line from (0,0,0) to (10,0,0) as a degree-1 NURBS.
    fn line_curve() -> NurbsCurve {
        NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(10.0, 0.0, 0.0)],
            vec![1.0, 1.0],
        )
        .expect("valid line")
    }

    /// Quarter circle arc as a rational NURBS (degree 2).
    fn quarter_circle() -> NurbsCurve {
        let w = std::f64::consts::FRAC_1_SQRT_2;
        NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            ],
            vec![1.0, w, 1.0],
        )
        .expect("valid quarter circle")
    }

    /// Cubic Bezier curve.
    fn cubic_bezier() -> NurbsCurve {
        NurbsCurve::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 2.0, 0.0),
                Point3::new(3.0, 2.0, 0.0),
                Point3::new(4.0, 0.0, 0.0),
            ],
            vec![1.0, 1.0, 1.0, 1.0],
        )
        .expect("valid cubic")
    }

    /// Bilinear flat patch (z=0 plane, from (0,0) to (1,1)).
    fn flat_patch() -> NurbsSurface {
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
        .expect("valid flat patch")
    }

    // -- Curve tests -------------------------------------------------------

    /// This degree-one carrier is exactly C(u)=(u,0,0), including the
    /// repeated internal knot. The complete public sweep must retain both
    /// nonempty spans, their shared endpoint twice, and seeds far outside the
    /// closest five. Its distance ordering has a Cartesian closed form.
    #[test]
    fn coarse_seeds_cover_nonuniform_repeated_spans_and_rank_cartesian_distance() {
        let expected = [
            -4.0, -3.9, -3.8, -3.7, -3.6, -3.5, -3.4, -3.3, -3.2, -3.1, -3.0, -3.0, -2.6, -2.2,
            -1.8, -1.4, -1.0, -0.6, -0.2, 0.2, 0.6, 1.0,
        ];
        for scale in [1.0 / 1024.0, 1.0, 1024.0] {
            for placed in [false, true] {
                // A signed axis permutation plus translation is a rigid
                // placement; powers-of-two scaling keeps the oracle simple.
                let transform = |x: f64, y: f64, z: f64| {
                    if placed {
                        Point3::new((11.0 - z) * scale, (x - 7.0) * scale, (y + 5.0) * scale)
                    } else {
                        Point3::new(x * scale, y * scale, z * scale)
                    }
                };
                let curve = NurbsCurve::new(
                    1,
                    vec![-4.0, -4.0, -3.0, -3.0, 1.0, 1.0],
                    [-4.0, -3.0, -3.0, 1.0]
                        .into_iter()
                        .map(|u| transform(u, 0.0, 0.0))
                        .collect(),
                    vec![1.0; 4],
                )
                .expect("valid nonuniform line");
                let seeds = curve_coarse_seeds_public(&curve, transform(0.125, 3.0, 0.5));
                assert_eq!(
                    seeds.len(),
                    expected.len(),
                    "complete sweep, not top-five seeds"
                );
                assert!(seeds.iter().all(|u| (-4.0..=1.0).contains(u)));
                let distance_sq = |u: f64| (u - 0.125).powi(2) + 9.25;
                for pair in seeds.windows(2) {
                    assert!(
                        distance_sq(pair[0]) <= distance_sq(pair[1]) + 64.0 * f64::EPSILON,
                        "scale={scale} placed={placed}: wrongly ordered seeds {pair:?}"
                    );
                }
                let mut by_parameter = seeds;
                by_parameter.sort_by(f64::total_cmp);
                for (actual, expected) in by_parameter.into_iter().zip(expected) {
                    assert!(
                        (actual - expected).abs() <= 8.0 * f64::EPSILON,
                        "scale={scale} placed={placed}: {actual} vs {expected}"
                    );
                }
            }
        }
    }

    /// On the exact rational quarter circle, the squared distance to (2,-1)
    /// is 6-4x+2y, strictly increasing along the arc. Mirroring the query to
    /// (-1,2) reverses the ranking without changing the complete seed set.
    #[test]
    fn coarse_seeds_rank_a_rational_arc_by_independent_circle_geometry() {
        let curve = quarter_circle();
        for (query, increasing) in [
            (Point3::new(2.0, -1.0, 0.0), true),
            (Point3::new(-1.0, 2.0, 0.0), false),
        ] {
            let seeds = curve_coarse_seeds_public(&curve, query);
            assert_eq!(
                seeds.len(),
                11,
                "the far end of the arc must remain available"
            );
            let (first, last) = if increasing { (0.0, 1.0) } else { (1.0, 0.0) };
            assert_eq!(seeds.first().copied(), Some(first));
            assert_eq!(seeds.last().copied(), Some(last));
            for pair in seeds.windows(2) {
                assert!(
                    if increasing {
                        pair[0] < pair[1]
                    } else {
                        pair[0] > pair[1]
                    },
                    "query={query:?}: circle-distance order is wrong: {pair:?}"
                );
            }
            let mut by_parameter = seeds;
            by_parameter.sort_by(f64::total_cmp);
            for (actual, expected) in by_parameter
                .into_iter()
                .zip([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
            {
                assert!((actual - expected).abs() <= f64::EPSILON);
            }
        }
    }

    #[test]
    fn project_to_line() {
        let c = line_curve();
        // Point (5, 3, 0) — closest point should be (5, 0, 0) at u=0.5.
        let res =
            project_point_to_curve(&c, Point3::new(5.0, 3.0, 0.0), TOL).expect("should converge");
        assert!((res.parameter - 0.5).abs() < TOL, "u={}", res.parameter);
        assert!((res.point.x() - 5.0).abs() < TOL);
        assert!((res.point.y()).abs() < TOL);
        assert!((res.distance - 3.0).abs() < TOL, "dist={}", res.distance);
    }

    #[test]
    #[allow(clippy::suboptimal_flops)]
    fn project_to_circle() {
        let c = quarter_circle();
        // Point (2, 2, 0) — closest point should be on the unit circle at 45°.
        let res =
            project_point_to_curve(&c, Point3::new(2.0, 2.0, 0.0), TOL).expect("should converge");
        let expected = std::f64::consts::FRAC_1_SQRT_2;
        assert!(
            (res.point.x() - expected).abs() < 1e-6,
            "x={} expected={}",
            res.point.x(),
            expected
        );
        assert!(
            (res.point.y() - expected).abs() < 1e-6,
            "y={} expected={}",
            res.point.y(),
            expected
        );
        // Distance from (2,2) to unit circle at 45° = sqrt(8) - 1.
        let expected_dist = 2.0_f64.hypot(2.0) - 1.0;
        assert!(
            (res.distance - expected_dist).abs() < 1e-6,
            "dist={} expected={}",
            res.distance,
            expected_dist
        );
    }

    #[test]
    fn project_endpoint() {
        let c = cubic_bezier();
        // Project a point very close to the start endpoint.
        let res =
            project_point_to_curve(&c, Point3::new(0.0, 0.01, 0.0), TOL).expect("should converge");
        assert!(res.distance < 0.02, "dist={}", res.distance);
        assert!(res.parameter < 0.1, "u={}", res.parameter);
    }

    #[test]
    fn project_far_point() {
        let c = cubic_bezier();
        // A point far away should still converge.
        let res =
            project_point_to_curve(&c, Point3::new(2.0, 100.0, 0.0), TOL).expect("should converge");
        // The closest point should be roughly at the top of the curve (y ≈ 1.5).
        assert!(res.point.y() > 0.0);
        assert!(res.distance < 100.0);
    }

    #[test]
    fn project_on_curve() {
        let c = cubic_bezier();
        // Evaluate a point on the curve, then project it back.
        let u_orig = 0.3;
        let pt_on = c.evaluate(u_orig);
        let res = project_point_to_curve(&c, pt_on, TOL).expect("should converge");
        assert!(res.distance < TOL, "dist={}", res.distance);
        assert!(
            (res.parameter - u_orig).abs() < 1e-4,
            "u={} expected={}",
            res.parameter,
            u_orig
        );
    }

    // -- Surface tests -----------------------------------------------------

    #[test]
    fn project_to_flat_quad() {
        let s = flat_patch();
        // Point (0.5, 0.5, 3.0) — should project to (0.5, 0.5, 0.0).
        let res =
            project_point_to_surface(&s, Point3::new(0.5, 0.5, 3.0), TOL).expect("should converge");
        assert!((res.point.x() - 0.5).abs() < TOL, "x={}", res.point.x());
        assert!((res.point.y() - 0.5).abs() < TOL, "y={}", res.point.y());
        assert!((res.point.z()).abs() < TOL, "z={}", res.point.z());
        assert!((res.distance - 3.0).abs() < TOL, "dist={}", res.distance);
    }

    #[test]
    fn project_on_surface() {
        let s = flat_patch();
        // Point directly on the surface.
        let res =
            project_point_to_surface(&s, Point3::new(0.3, 0.7, 0.0), TOL).expect("should converge");
        assert!(res.distance < TOL, "dist={}", res.distance);
    }

    #[test]
    fn project_above_surface() {
        let s = flat_patch();
        // Point at height 1 above the center.
        let res =
            project_point_to_surface(&s, Point3::new(0.5, 0.5, 1.0), TOL).expect("should converge");
        assert!(
            (res.distance - 1.0).abs() < TOL,
            "dist={} expected=1.0",
            res.distance
        );
        assert!((res.u - 0.5).abs() < TOL, "u={}", res.u);
        assert!((res.v - 0.5).abs() < TOL, "v={}", res.v);
    }

    // -- Seeded surface projection ----------------------------------------

    /// A bi-quadratic dome over x,y in [0,1] peaking above the centre. Curved
    /// in both directions, so where Newton starts genuinely decides where it
    /// finishes.
    fn dome_patch() -> NurbsSurface {
        let row = |x: f64, mid_z: f64| {
            vec![
                Point3::new(x, 0.0, 0.0),
                Point3::new(x, 0.5, mid_z),
                Point3::new(x, 1.0, 0.0),
            ]
        };
        NurbsSurface::new(
            2,
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![row(0.0, 0.0), row(0.5, 2.0), row(1.0, 0.0)],
            vec![vec![1.0; 3]; 3],
        )
        .expect("valid dome patch")
    }

    #[test]
    fn a_supplied_grid_gives_bit_identical_results() {
        // The whole basis for using this on the boolean path: it is a speed
        // change, not a behaviour one. Same grid, same nearest node, same
        // Newton start — so every field must match exactly, not approximately.
        let s = dome_patch();
        let grid = SurfaceSeedGrid::for_surface(&s);
        for i in 0..=6 {
            for j in 0..=6 {
                for h in [-2.0, 0.0, 0.7, 40.0] {
                    let p = Point3::new(f64::from(i) / 3.0 - 0.5, f64::from(j) / 3.0 - 0.5, h);
                    let want = project_point_to_surface(&s, p, TOL);
                    let got = project_point_to_surface_with_grid(&s, p, TOL, &grid);
                    assert_eq!(
                        want.is_ok(),
                        got.is_ok(),
                        "one path converged and the other did not at {p:?}"
                    );
                    if let (Ok(w), Ok(g)) = (want, got) {
                        assert_eq!(w.u.to_bits(), g.u.to_bits(), "u at {p:?}");
                        assert_eq!(w.v.to_bits(), g.v.to_bits(), "v at {p:?}");
                        assert_eq!(
                            w.distance.to_bits(),
                            g.distance.to_bits(),
                            "distance at {p:?}"
                        );
                    }
                }
            }
        }
    }

    /// A degree-1 × cubic ruled strip of 28 v spans whose cross-section is
    /// a hairpin: out along x, then back 1.0 above itself at another pace.
    /// A point on one leg lies 1.0 from the other but up to a coarse node
    /// spacing (several units) from any node on its own leg, so the
    /// nine-node grid seeds it on the wrong leg, where Newton settles on the
    /// foot across the gap.
    fn hairpin_strip() -> NurbsSurface {
        let n: u32 = 31;
        let mut knots_v = vec![0.0; 4];
        knots_v.extend((1..n - 3).map(|i| f64::from(i) / f64::from(n - 3)));
        knots_v.extend([1.0; 4]);
        let row = |y: f64| -> Vec<Point3> {
            (0..n)
                .map(|j| {
                    if j < 16 {
                        Point3::new(2.0 * f64::from(j), y, 0.0)
                    } else {
                        Point3::new(30.0 - 1.3 * f64::from(j - 15), y, 1.0)
                    }
                })
                .collect()
        };
        NurbsSurface::new(
            1,
            3,
            vec![0.0, 0.0, 1.0, 1.0],
            knots_v,
            vec![row(0.0), row(5.0)],
            vec![vec![1.0; 31]; 2],
        )
        .expect("valid hairpin strip")
    }

    #[test]
    fn a_span_grid_finds_points_the_coarse_grid_seeds_away_from() {
        let s = hairpin_strip();
        let coarse = SurfaceSeedGrid::for_surface(&s);
        let spans = SurfaceSeedGrid::for_surface_spans(&s);
        let mut coarse_misses = 0;
        for k in 0..=280 {
            let v = f64::from(k) / 280.0;
            let p = s.evaluate(0.37, v);
            let seeded = project_point_to_surface_with_grid(&s, p, 1e-9, &coarse);
            if seeded.map_or(true, |projection| projection.distance > 1e-6) {
                coarse_misses += 1;
            }
            let found = project_point_to_surface_with_grid(&s, p, 1e-9, &spans)
                .expect("the span grid seeds inside the answer's span");
            assert!(found.distance < 1e-9, "v = {v}: {}", found.distance);
        }
        // The regression the span grid exists for: points lying on the
        // surface that the coarse seed reads as off it.
        assert!(coarse_misses > 0);
    }

    #[test]
    fn span_grid_axes_hold_every_knot_and_cap_their_size() {
        let s = hairpin_strip();
        let v_nodes = span_seed_axis(s.knots_v(), (0.0, 1.0));
        assert_eq!(v_nodes.len(), 28 * SPAN_SEED_SAMPLES + 1);
        for &k in s.knots_v() {
            assert!(v_nodes.iter().any(|&x| (x - k).abs() < 1e-15), "knot {k}");
        }
        // One span still gets at least the coarse grid's nine nodes.
        assert_eq!(
            span_seed_axis(s.knots_u(), (0.0, 1.0)).len(),
            SURFACE_GRID_SIZE + 1
        );
        // A thousand spans fall back to the uniform cap.
        let many: Vec<f64> = (0..=1000).map(|i| f64::from(i) / 1000.0).collect();
        let capped = span_seed_axis(&many, (0.0, 1.0));
        assert_eq!(capped.len(), MAX_SPAN_SEED_AXIS);
        assert_eq!((capped[0], capped[MAX_SPAN_SEED_AXIS - 1]), (0.0, 1.0));
    }

    #[test]
    fn the_cached_grid_seeds_exactly_like_the_uncached_scan() {
        // The surface keeps its grid after the first projection, so the seed
        // must be the uncached scan's, bit for bit, including the fallback
        // when no node compares closer (a NaN query).
        let rational = NurbsSurface::new(
            2,
            3,
            vec![0.0, 0.0, 0.0, 0.3, 1.0, 1.0, 1.0],
            vec![-2.0, -2.0, -2.0, -2.0, 5.0, 5.0, 5.0, 5.0],
            (0..4)
                .map(|i| {
                    (0..4)
                        .map(|j| {
                            let (x, y) = (f64::from(i), f64::from(j));
                            Point3::new(x, y, (x * 0.7 - y * 0.4).sin())
                        })
                        .collect()
                })
                .collect(),
            (0..4)
                .map(|i| {
                    (0..4)
                        .map(|j| 1.0 + 0.25 * f64::from((i + j) % 3))
                        .collect()
                })
                .collect(),
        )
        .expect("valid rational patch");
        for s in [dome_patch(), rational] {
            let grid = s.seed_grid();
            for i in -2..=8 {
                for j in -2..=8 {
                    for h in [-3.0, 0.0, 0.4, 25.0] {
                        let p = Point3::new(f64::from(i) * 0.45, f64::from(j) * 0.4, h);
                        let (want, got) = (surface_coarse_search(&s, p), grid.nearest(p));
                        assert_eq!(want.0.to_bits(), got.0.to_bits(), "u seed at {p:?}");
                        assert_eq!(want.1.to_bits(), got.1.to_bits(), "v seed at {p:?}");
                    }
                }
            }
            let nan = Point3::new(f64::NAN, 0.0, 0.0);
            let (want, got) = (surface_coarse_search(&s, nan), grid.nearest(nan));
            assert_eq!(
                (want.0.to_bits(), want.1.to_bits()),
                (got.0.to_bits(), got.1.to_bits())
            );
            // Clones share the grid rather than rebuilding it.
            assert!(std::ptr::eq(s.clone().seed_grid(), grid));
        }
    }

    #[test]
    fn a_grid_holds_every_node_of_the_coarse_search() {
        // Same node count and the same scan order as `surface_coarse_search`,
        // which is what makes the nearest-node tie-break identical.
        let s = dome_patch();
        let grid = SurfaceSeedGrid::for_surface(&s);
        assert_eq!(grid.nodes.len(), (SURFACE_GRID_SIZE + 1).pow(2));
        for (idx, &(u, v, pt)) in grid.nodes.iter().enumerate() {
            let (i, j) = (idx / (SURFACE_GRID_SIZE + 1), idx % (SURFACE_GRID_SIZE + 1));
            #[allow(clippy::cast_precision_loss)]
            let (want_u, want_v) = (
                i as f64 / SURFACE_GRID_SIZE as f64,
                j as f64 / SURFACE_GRID_SIZE as f64,
            );
            assert!((u - want_u).abs() < 1e-15 && (v - want_v).abs() < 1e-15);
            assert_eq!(pt.x().to_bits(), s.evaluate(u, v).x().to_bits());
        }
    }

    /// The untouched full-distance scan, including its strict first-node tie
    /// rule and fallback when every comparison is unordered or infinite.
    fn full_seed_scan(grid: &SurfaceSeedGrid, point: Point3) -> Option<(usize, f64)> {
        let mut seed = None;
        let mut closest = f64::INFINITY;
        for (index, &(_, _, sample)) in grid.nodes.iter().enumerate() {
            let distance = (sample - point).length_squared();
            if distance < closest {
                seed = Some((index, distance));
                closest = distance;
            }
        }
        seed
    }

    fn assert_same_seed(grid: &SurfaceSeedGrid, point: Point3) {
        let expected = full_seed_scan(grid, point);
        let actual = grid.nearest_sample(point);
        assert_eq!(
            actual.map(|(index, distance)| (index, distance.to_bits())),
            expected.map(|(index, distance)| (index, distance.to_bits())),
            "nearest index and squared distance for {point:?}"
        );
        let expected = expected.map_or(grid.origin, |(index, _)| {
            let (u, v, _) = grid.nodes[index];
            (u, v)
        });
        let actual = grid.nearest(point);
        assert_eq!(
            (actual.0.to_bits(), actual.1.to_bits()),
            (expected.0.to_bits(), expected.1.to_bits()),
            "nearest seed for {point:?}"
        );
    }

    #[test]
    fn seed_scan_preserves_ties_nonfinite_and_extreme_distances() {
        let values = [
            -f64::MAX,
            -1.0,
            -f64::MIN_POSITIVE,
            -f64::from_bits(1),
            -0.0,
            0.0,
            f64::from_bits(1),
            f64::MIN_POSITIVE,
            1.0,
            f64::MAX,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NAN,
        ];
        let nodes: Vec<_> = values
            .iter()
            .enumerate()
            .map(|(i, &x)| {
                #[allow(clippy::cast_precision_loss)]
                (i as f64, -(i as f64), Point3::new(x, x, x))
            })
            .collect();
        let grid = SurfaceSeedGrid::from_rows(nodes, values.len(), (-1.0, -1.0));
        for &x in &values {
            for &y in &values {
                for &z in &values {
                    assert_same_seed(&grid, Point3::new(x, y, z));
                }
            }
        }
        // Two equidistant candidates must retain the first identity, including
        // signed-zero coordinates and a zero distance formed by underflow.
        for epsilon in [0.0, f64::from_bits(1), f64::MIN_POSITIVE, 1.0] {
            let tied = SurfaceSeedGrid::from_rows(
                vec![
                    (0.25, 0.5, Point3::new(-epsilon, -0.0, 0.0)),
                    (0.75, 0.5, Point3::new(epsilon, 0.0, -0.0)),
                ],
                2,
                (-1.0, -1.0),
            );
            assert_same_seed(&tied, Point3::new(0.0, 0.0, 0.0));
            assert_eq!(tied.nearest(Point3::new(0.0, 0.0, 0.0)), (0.25, 0.5));
        }
    }

    #[test]
    fn seed_scan_matches_full_scan_on_holder_boundary_queries() {
        let fixtures: [&[u8]; 2] = [
            include_bytes!("../../../../scripts/perf/parameter-rebuild/fixtures/base.arena.json"),
            include_bytes!("../../../../scripts/perf/parameter-rebuild/fixtures/text.arena.json"),
        ];
        let mut surfaces = 0;
        let mut tiled = 0;
        let mut queries = 0;
        let numbers = |value: &serde_json::Value| -> Vec<f64> {
            value
                .as_array()
                .expect("numeric array")
                .iter()
                .map(|v| v.as_f64().expect("finite fixture coordinate"))
                .collect()
        };
        for bytes in fixtures {
            let doc: serde_json::Value =
                serde_json::from_slice(bytes).expect("public holder arena");
            for face in doc["faces"].as_array().expect("faces") {
                let Some(surface) = face["surface"].get("Nurbs") else {
                    continue;
                };
                let control_points = surface["control_points"]
                    .as_array()
                    .expect("control rows")
                    .iter()
                    .map(|row| {
                        row.as_array()
                            .expect("control row")
                            .iter()
                            .map(|point| {
                                let p = numbers(point);
                                Point3::new(p[0], p[1], p[2])
                            })
                            .collect()
                    })
                    .collect();
                let weights = surface["weights"]
                    .as_array()
                    .expect("weight rows")
                    .iter()
                    .map(&numbers)
                    .collect();
                let surface = NurbsSurface::new(
                    usize::try_from(surface["degree_u"].as_u64().expect("u degree"))
                        .expect("degree fits"),
                    usize::try_from(surface["degree_v"].as_u64().expect("v degree"))
                        .expect("degree fits"),
                    numbers(&surface["knots_u"]),
                    numbers(&surface["knots_v"]),
                    control_points,
                    weights,
                )
                .expect("canonical NURBS carrier");
                let grid = surface.seed_grid();
                let spans = surface.span_seed_grid();
                tiled += usize::from(spans.tiles.is_some());
                surfaces += 1;
                for wire in std::iter::once(&face["outer_wire"])
                    .chain(face["inner_wires"].as_array().expect("inner wires"))
                {
                    let wire = wire.as_u64().expect("wire index") as usize;
                    for edge in doc["wires"][wire]["edges"].as_array().expect("wire edges") {
                        let index = edge["edge"].as_u64().expect("edge index") as usize;
                        for endpoint in ["start", "end"] {
                            let vertex = doc["edges"][index][endpoint]
                                .as_u64()
                                .expect("vertex index")
                                as usize;
                            let p = numbers(&doc["vertices"][vertex]["point"]);
                            let p = Point3::new(p[0], p[1], p[2]);
                            assert_same_seed(grid, p);
                            // The span grid answers the same points, and
                            // points standing off the boundary, from its
                            // tiles.
                            for offset in [0.0, 0.37, -2.5, 40.0] {
                                assert_same_seed(
                                    spans,
                                    p + Vec3::new(offset, -offset, 0.5 * offset),
                                );
                            }
                            queries += 1;
                        }
                    }
                }
            }
        }
        assert_eq!(surfaces, 42, "all canonical holder and text NURBS carriers");
        assert_eq!(queries, 336, "actual stored boundary endpoint uses");
        assert!(
            tiled >= 8,
            "the many-span carriers' span grids are tiled: {tiled}"
        );
    }

    /// A tiled grid of `rows × columns` nodes at `point(row, column)`.
    fn tiled_grid(
        rows: usize,
        columns: usize,
        point: impl Fn(usize, usize) -> Point3,
    ) -> SurfaceSeedGrid {
        let mut nodes = Vec::with_capacity(rows * columns);
        for r in 0..rows {
            for c in 0..columns {
                #[allow(clippy::cast_precision_loss)]
                nodes.push((r as f64, c as f64, point(r, c)));
            }
        }
        let grid = SurfaceSeedGrid::from_rows(nodes, columns, (-1.0, -1.0));
        assert!(grid.tiles.is_some(), "{rows}×{columns} grid is tiled");
        grid
    }

    #[test]
    fn tiled_seed_search_keeps_ties_on_lattices_and_collapsed_rows() {
        // An integer lattice makes many nodes equidistant from lattice points
        // and cell centres, and a collapsed row (a pole) repeats one point
        // along a whole row of the grid: the first node in scan order must
        // still win, from whichever tile the search reaches it.
        #[allow(clippy::cast_precision_loss)]
        let lattice = |r: usize, c: usize| Point3::new(c as f64, r as f64, 0.0);
        #[allow(clippy::cast_precision_loss)]
        let pole = |r: usize, c: usize| {
            if r == 0 || r == 36 {
                Point3::new(0.0, 0.0, if r == 0 { -1.0 } else { 1.0 })
            } else {
                let (a, z) = (c as f64 * 0.2, r as f64 / 18.0 - 1.0);
                let rho = (1.0 - z * z).sqrt();
                Point3::new(rho * a.cos(), rho * a.sin(), z)
            }
        };
        #[allow(clippy::cast_precision_loss)]
        let lattice_and_pole = [
            tiled_grid(23, 41, lattice),
            tiled_grid(37, 32, pole),
            // Every node one point: every query ties everywhere.
            tiled_grid(17, 17, |_, _| Point3::new(1.5, -2.0, 0.25)),
        ];
        for grid in &lattice_and_pole {
            for i in -4..50 {
                for j in -4..30 {
                    let (x, y) = (f64::from(i) * 0.5, f64::from(j) * 0.5);
                    assert_same_seed(grid, Point3::new(x, y, 0.0));
                    assert_same_seed(grid, Point3::new(x * 0.05, y * 0.05, 1.5));
                    assert_same_seed(grid, Point3::new(y, -x, -0.75));
                }
            }
            assert_same_seed(grid, Point3::new(0.0, 0.0, 1.0));
            assert_same_seed(grid, Point3::new(0.0, 0.0, -1.0));
        }
    }

    #[test]
    fn tiled_seed_search_matches_the_scan_at_extreme_scales() {
        // Squares that underflow to subnormals or zero, squares that overflow
        // to infinity, and a grid far from its query, across scales.
        let mut state = 0x9E37_79B9_7F4A_7C15_u64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            #[allow(clippy::cast_precision_loss)]
            let unit = (state >> 11) as f64 / (1_u64 << 53) as f64;
            unit - 0.5
        };
        for scale in [1e-170, 1e-155, 1e-3, 1.0, 1e6, 1e150, 1e160, 1e300] {
            let mut offsets = Vec::new();
            for _ in 0..(29 * 31) {
                offsets.push(Vec3::new(next(), next(), next()));
            }
            #[allow(clippy::cast_precision_loss)]
            let grid = tiled_grid(29, 31, |r, c| {
                let o = offsets[r * 31 + c];
                Point3::new(
                    (c as f64 + o.x()) * scale,
                    (r as f64 + o.y()) * scale,
                    o.z() * scale,
                )
            });
            for _ in 0..400 {
                let q = Point3::new(next() * 80.0 * scale, next() * 80.0 * scale, next() * scale);
                assert_same_seed(&grid, q);
            }
            for &(x, y) in &[(f64::MAX, 0.0), (-f64::MAX, f64::MAX), (1e300, -1e300)] {
                assert_same_seed(&grid, Point3::new(x, y, 0.0));
            }
        }
    }

    #[test]
    fn tiled_seed_search_keeps_a_tile_whose_bound_rounds_above_a_tie() {
        // From (0.1, 0.1, 0.4) the origin's fused squared distance is
        // 0x1.70a3d70a3d70bp-3, but its box (the origin alone) rounds to one
        // unit in the last place more. Tile 1, visited first because its box
        // reaches the query's height, ties at index 8. Without the prune
        // slack the search would drop tile 0 and answer 8; the scan answers 0.
        let q = Point3::new(0.1, 0.1, 0.4);
        let grid = tiled_grid(16, 16, |r, c| match (r < 8, c < 8) {
            (true, true) => Point3::new(0.0, 0.0, 0.0),
            (true, false) if (r, c) == (0, 8) => Point3::new(0.2, 0.2, 0.0),
            (true, false) => Point3::new(0.2, 0.2, 0.8),
            _ => Point3::new(100.0, 100.0, 100.0),
        });
        let tiles = grid.tiles.as_ref().expect("tiled");
        let (index, best) = grid.scan(q).expect("finite grid");
        assert_eq!(index, 0);
        assert!(tiles.tiles[1].lower_bound(q) < tiles.tiles[0].lower_bound(q));
        assert!(
            tiles.tiles[0].lower_bound(q) > best,
            "the case needs tile 0's rounded bound above the tied distance"
        );
        assert_eq!(
            grid.nearest_sample(q).map(|(i, d)| (i, d.to_bits())),
            Some((0, best.to_bits()))
        );
    }

    #[test]
    fn tiled_seed_search_falls_back_to_the_scan_for_nonfinite_input() {
        let mut grid_nodes = Vec::new();
        for r in 0..20 {
            for c in 0..20 {
                let x = if r == 7 && c == 3 {
                    f64::NAN
                } else {
                    f64::from(c)
                };
                grid_nodes.push((
                    f64::from(r),
                    f64::from(c),
                    Point3::new(x, f64::from(r), 0.0),
                ));
            }
        }
        let grid = SurfaceSeedGrid::from_rows(grid_nodes, 20, (-1.0, -1.0));
        assert!(grid.tiles.is_none(), "a NaN node keeps the whole scan");
        assert_same_seed(&grid, Point3::new(3.2, 7.1, 0.0));
        let grid = tiled_grid(20, 20, |r, c| {
            Point3::new(f64::from(c as u32), f64::from(r as u32), 0.0)
        });
        for q in [
            Point3::new(f64::NAN, 0.0, 0.0),
            Point3::new(f64::INFINITY, 1.0, 0.0),
            Point3::new(0.0, f64::NEG_INFINITY, f64::NAN),
        ] {
            assert_same_seed(&grid, q);
        }
    }

    #[test]
    fn tiled_seed_search_examines_a_fraction_of_a_span_grid() {
        // Work guard: the many-span grid's searches examine far fewer nodes
        // than the scan's one per node.
        let s = many_span_wave();
        let grid = SurfaceSeedGrid::for_surface_spans(&s);
        let tiles = grid.tiles.as_ref().expect("span grid is tiled");
        let mut examined = 0;
        let mut queries = 0;
        for i in 0..=40 {
            for j in 0..=40 {
                let (u, v) = (f64::from(i) / 40.0, f64::from(j) / 40.0);
                let q = s.evaluate(u, v) + Vec3::new(0.01, -0.02, 0.03);
                assert_same_seed(&grid, q);
                examined += tiles.examined(&grid.nodes, q);
                queries += 1;
            }
        }
        let per_query = examined / queries;
        assert!(
            per_query * 10 < grid.nodes.len(),
            "{per_query} nodes per query of {}",
            grid.nodes.len()
        );
    }

    #[test]
    fn seeded_agrees_with_the_grid_search_from_a_good_seed() {
        let s = dome_patch();
        for &(u, v) in &[(0.2, 0.3), (0.5, 0.5), (0.85, 0.15)] {
            let on_surface = s.evaluate(u, v);
            let want = project_point_to_surface(&s, on_surface, TOL).expect("should converge");
            // Seeded from a neighbour, as a caller walking a curve would.
            let got = project_point_to_surface_seeded(&s, on_surface, TOL, (u - 0.05, v + 0.05))
                .expect("should converge");
            assert!((got.u - want.u).abs() < 1e-6, "u={} want={}", got.u, want.u);
            assert!((got.v - want.v).abs() < 1e-6, "v={} want={}", got.v, want.v);
        }
    }

    #[test]
    fn seeded_recovers_the_parameters_of_a_point_on_the_surface() {
        // The property a chaining caller leans on: a point taken off the
        // surface comes back with a residual at rounding level, and with the
        // parameters it was taken from.
        let s = dome_patch();
        let res = project_point_to_surface_seeded(&s, s.evaluate(0.42, 0.61), TOL, (0.40, 0.60))
            .expect("should converge");
        assert!(res.distance < TOL, "dist={}", res.distance);
        assert!((res.u - 0.42).abs() < 1e-5, "u={}", res.u);
        assert!((res.v - 0.61).abs() < 1e-5, "v={}", res.v);
    }

    #[test]
    fn seeded_clamps_a_seed_from_outside_the_domain() {
        // The refiner takes its starting iterate unclamped and several exits
        // return it verbatim, so an out-of-domain seed must not reach it: the
        // reported (u, v) would sit outside the domain while `distance`
        // described the clamped evaluation somewhere else.
        let s = dome_patch();
        let p = Point3::new(0.5, 0.5, 5.0);
        let res =
            project_point_to_surface_seeded(&s, p, TOL, (-7.0, 9.0)).expect("should converge");
        assert!(
            (0.0..=1.0).contains(&res.u),
            "u={} escaped the domain",
            res.u
        );
        assert!(
            (0.0..=1.0).contains(&res.v),
            "v={} escaped the domain",
            res.v
        );
        let reported = (s.evaluate(res.u, res.v) - p).length();
        assert!(
            (reported - res.distance).abs() < TOL,
            "distance {} disagrees with the surface at the returned parameters ({reported})",
            res.distance
        );
    }

    #[test]
    fn seeded_refuses_a_non_finite_seed() {
        // Unlike the curve refiner, the surface one has no NaN guard.
        let s = dome_patch();
        let p = Point3::new(0.5, 0.5, 5.0);
        for seed in [(f64::NAN, 0.5), (0.5, f64::INFINITY), (f64::NAN, f64::NAN)] {
            assert!(
                matches!(
                    project_point_to_surface_seeded(&s, p, TOL, seed),
                    Err(MathError::ParameterOutOfRange { .. })
                ),
                "seed {seed:?} must be refused"
            );
        }
    }

    #[test]
    fn distance_always_describes_the_returned_parameters() {
        // What makes the residual a sound accept test for callers: however
        // the refiner exited, `distance` is the surface at (u, v) against the
        // query point. Swept across seeds so the odd exits get hit too.
        let s = dome_patch();
        let p = Point3::new(0.3, 0.8, 1.5);
        for i in 0..=4 {
            for j in 0..=4 {
                let seed = (f64::from(i) / 4.0, f64::from(j) / 4.0);
                if let Ok(res) = project_point_to_surface_seeded(&s, p, TOL, seed) {
                    let reported = (s.evaluate(res.u, res.v) - p).length();
                    assert!(
                        (reported - res.distance).abs() < 1e-12,
                        "seed {seed:?}: distance {} but surface at ({}, {}) is {reported} away",
                        res.distance,
                        res.u,
                        res.v
                    );
                }
            }
        }
    }

    #[test]
    fn a_rejected_seed_costs_only_the_seeded_budget() {
        // A seed that never converges must not burn the full iteration count
        // before saying so — the caller is about to run the grid search too.
        let s = apex_patch();
        let p = Point3::new(80.0, 60.0, -40.0);
        match project_point_to_surface_seeded(&s, p, 1e-15, (0.5, 0.0)) {
            Err(e) => assert!(
                matches!(
                    e,
                    MathError::ConvergenceFailure { iterations }
                        if iterations == SEEDED_MAX_ITERATIONS
                ),
                "expected to give up after the seeded budget, got {e:?}"
            ),
            // Converging is fine too; what must not happen is a silent
            // disagreement between the parameters and the residual.
            Ok(res) => {
                let reported = (s.evaluate(res.u, res.v) - p).length();
                assert!(
                    (reported - res.distance).abs() < 1e-9,
                    "dist={}",
                    res.distance
                );
            }
        }
    }

    #[test]
    fn the_grid_search_path_is_unchanged_by_the_refactor() {
        // project_point_to_surface now delegates through the seeded plumbing.
        // Its seed is a grid point — always finite, always in domain — so the
        // clamp and the finite check are no-ops and the solve is the one that
        // was there before. Callers elsewhere read `distance` as a correctness
        // oracle, so this must stay true.
        let s = dome_patch();
        for &(x, y, z) in &[(0.5, 0.5, 3.0), (0.1, 0.9, -2.0), (1.4, -0.3, 0.7)] {
            let p = Point3::new(x, y, z);
            let res = project_point_to_surface(&s, p, TOL).expect("should converge");
            let reported = (s.evaluate(res.u, res.v) - p).length();
            assert!(
                (reported - res.distance).abs() < 1e-12,
                "dist={}",
                res.distance
            );
            assert!((0.0..=1.0).contains(&res.u) && (0.0..=1.0).contains(&res.v));
        }
    }

    /// Bilinear degenerate "cone apex" patch.
    ///
    /// Control grid:
    ///   v=0 row: apex=(0,0,0)  apex=(0,0,0)   ← S_u = 0 everywhere on this row
    ///   v=1 row: (-1,0,1)      (1,0,1)
    ///
    /// Parametric formula: S(u,v) = (v·(2u-1), 0, v)
    ///
    /// The Jacobian is rank-1 at v=0 (both S_u and S_v are degenerate there),
    /// which triggers the LM-regularisation branch in `project_point_to_surface`.
    fn apex_patch() -> NurbsSurface {
        NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 0.0, 0.0)], // v=0: apex
                vec![Point3::new(-1.0, 0.0, 1.0), Point3::new(1.0, 0.0, 1.0)], // v=1: base
            ],
            vec![vec![1.0, 1.0], vec![1.0, 1.0]],
        )
        .expect("valid apex patch")
    }

    /// Project a point whose nearest surface location is the degenerate apex.
    ///
    /// The surface S(u,v)=(v(2u−1), 0, v) lies in the xz-plane.  The query
    /// point (0, 1, 0) is displaced only in y, so its nearest surface point is
    /// the apex (0,0,0) — the only point that minimises the xz-distance.
    /// Without LM regularisation the Newton step blows up at v→0; with it the
    /// solver should converge and return (u≈0.5, v≈0, dist≈1).
    #[test]
    fn project_to_apex_singularity() {
        let s = apex_patch();
        let res = project_point_to_surface(&s, Point3::new(0.0, 1.0, 0.0), 1e-6)
            .expect("should converge at cone apex singularity");
        // Nearest point must be the apex.
        assert!(
            res.point.x().abs() < 1e-6 && res.point.y().abs() < 1e-6 && res.point.z().abs() < 1e-6,
            "nearest point should be apex, got ({:.4},{:.4},{:.4})",
            res.point.x(),
            res.point.y(),
            res.point.z()
        );
        assert!(
            (res.distance - 1.0).abs() < 1e-6,
            "distance to apex should be 1.0, got {:.8}",
            res.distance
        );
    }

    /// Project a point off-axis but close to the apex.  The solver must still
    /// converge despite starting near the singularity.
    #[test]
    fn project_near_apex_off_axis() {
        let s = apex_patch();
        // S(0.7, 0.05) = (0.05*(2*0.7-1), 0, 0.05) = (0.05*0.4, 0, 0.05) = (0.02, 0, 0.05)
        // Query close to that surface point but displaced in y.
        let res = project_point_to_surface(&s, Point3::new(0.02, 0.3, 0.05), 1e-6)
            .expect("should converge near apex");
        assert!(
            (res.distance - 0.3).abs() < 0.02,
            "expected distance ≈ 0.3, got {:.6}",
            res.distance
        );
        // Nearest surface point should be close to S(0.7, 0.05) = (0.02, 0, 0.05).
        assert!(
            (res.point.z() - 0.05).abs() < 0.02,
            "nearest point z should be ≈ 0.05, got z={:.4}",
            res.point.z()
        );
    }

    /// A ruled patch whose v-direction cubic repeats its first control point,
    /// so `S_v = 0` along the `v = 0` edge: the involute flank of a gear,
    /// which leaves its base circle with zero speed.
    fn zero_speed_patch() -> NurbsSurface {
        let row = |z: f64| {
            vec![
                Point3::new(0.0, 0.0, z),
                Point3::new(0.0, 0.0, z),
                Point3::new(1.0, 2.0, z),
                Point3::new(3.0, 3.0, z),
            ]
        };
        NurbsSurface::new(
            1,
            3,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![row(0.0), row(10.0)],
            vec![vec![1.0; 4]; 2],
        )
        .expect("valid zero-speed patch")
    }

    /// Points on the surface just past the zero-speed edge project onto
    /// themselves. Gauss-Newton alone has no v-step there and returned the
    /// edge's corner, 2.6e-2 away for `v = 1/16`.
    #[test]
    fn project_past_a_zero_speed_edge() {
        let s = zero_speed_patch();
        let grid = SurfaceSeedGrid::for_surface(&s);
        for (u, v) in [
            (0.0, 1.0 / 16.0),
            (0.0, 1.0 / 32.0),
            (1.0, 1.0 / 16.0),
            (0.5, 0.1),
        ] {
            let on = s.evaluate(u, v);
            for res in [
                project_point_to_surface(&s, on, 1e-9).expect("coarse projection"),
                project_point_to_surface_with_grid(&s, on, 1e-9, &grid).expect("seeded"),
            ] {
                assert!(
                    res.distance < 1e-9,
                    "S({u}, {v}) projected {:.3e} away to ({}, {})",
                    res.distance,
                    res.u,
                    res.v
                );
            }
        }
    }

    /// The step only moves when the second derivative descends: a point
    /// beyond the zero-speed corner still projects onto the corner.
    #[test]
    fn zero_speed_corner_stays_the_foot_for_points_behind_it() {
        let s = zero_speed_patch();
        let behind = Point3::new(-1.0, -2.0, 4.0);
        let res = project_point_to_surface(&s, behind, 1e-9).expect("projection");
        assert!(res.v.abs() < 1e-12, "v = {}", res.v);
        assert!((res.point - Point3::new(0.0, 0.0, 4.0)).length() < 1e-9);
    }
}

/// The allocating Newton path before scratch reuse, kept verbatim as an
/// independent bit-identity oracle (including its position-evaluator exits).
#[cfg(test)]
#[allow(
    clippy::cast_precision_loss,
    clippy::expect_used,
    clippy::similar_names,
    clippy::suspicious_operation_groupings,
    clippy::too_many_arguments
)]
mod surface_newton_scratch_oracle_tests {
    use super::*;
    use crate::vec::Vec3;

    fn allocating_surface_newton_refine(
        surface: &NurbsSurface,
        point: Point3,
        u_init: f64,
        v_init: f64,
        u_min: f64,
        u_max: f64,
        v_min: f64,
        v_max: f64,
        closed_u: bool,
        closed_v: bool,
        tolerance: f64,
        max_iterations: usize,
    ) -> Result<(f64, f64, Point3), MathError> {
        // On a closed (periodic) direction the domain bound is a seam, not a
        // boundary: clamping there pins Newton on the wrong side of the seam and
        // the small-step exit then returns the clamped point as a silent wrong
        // answer (a near-seam query projects up to half a period off). Wrap the
        // parameter across the seam instead so the walk reaches the true foot.
        let advance = |t: f64, delta: f64, lo: f64, hi: f64, closed: bool| {
            let t_new = t + delta;
            if closed && hi > lo {
                lo + (t_new - lo).rem_euclid(hi - lo)
            } else {
                t_new.clamp(lo, hi)
            }
        };
        let mut u = u_init;
        let mut v = v_init;

        for _ in 0..max_iterations {
            let ders = surface.derivatives(u, v, 1);
            let s_pt = Point3::new(ders[0][0].x(), ders[0][0].y(), ders[0][0].z());
            let deriv_u = ders[1][0]; // ∂S/∂u
            let deriv_v = ders[0][1]; // ∂S/∂v
            let r = s_pt - point; // S(u,v) - P

            // Convergence check 1: point coincidence.
            let dist = r.length();
            if dist < tolerance {
                return Ok((u, v, s_pt));
            }

            // Convergence check 2: zero cosine in both directions.
            let du_len = deriv_u.length();
            let dv_len = deriv_v.length();
            let dot_du_r = deriv_u.dot(r);
            let dot_dv_r = deriv_v.dot(r);
            if du_len > 0.0 && dv_len > 0.0 {
                let cos_u = dot_du_r.abs() / (du_len * dist);
                let cos_v = dot_dv_r.abs() / (dv_len * dist);
                if cos_u < tolerance && cos_v < tolerance {
                    return Ok((u, v, s_pt));
                }
            }

            // Build the 2×2 Jacobian and right-hand side.
            // J = [S_u · S_u,  S_u · S_v]
            //     [S_v · S_u,  S_v · S_v]
            let j00 = deriv_u.dot(deriv_u);
            let j01 = deriv_u.dot(deriv_v);
            let j11 = deriv_v.dot(deriv_v);
            // rhs = [-S_u · r, -S_v · r]
            let rhs0 = -dot_du_r;
            let rhs1 = -dot_dv_r;

            // Solve 2×2 system via Cramer's rule: det = j00*j11 - j01²
            // Use a relative threshold so the singularity test stays meaningful
            // near surface poles / cone apex where both derivatives shrink to zero.
            let det = j00.fma(j11, -(j01 * j01));
            let (delta_u, delta_v) = if det.abs() < (j00 + j11).max(1e-30) * 1e-12 {
                // Near-singular: apply Tikhonov (Levenberg–Marquardt) regularisation
                // by adding λI to the normal equations.  This yields a step biased
                // toward zero rather than blowing up, preserving convergence near
                // poles and cone apices.
                let lambda = (j00 + j11).max(1e-10) * 1e-4;
                let j00r = j00 + lambda;
                let j11r = j11 + lambda;
                let det_r = j00r.fma(j11r, -(j01 * j01));
                if det_r.abs() < 1e-30 {
                    // Still singular even after regularisation — fall back to a 1-D
                    // search along whichever parameter axis has more gradient.
                    if j00 > j11 {
                        (rhs0 / j00.max(1e-30), 0.0)
                    } else if j11 > 1e-30 {
                        (0.0, rhs1 / j11.max(1e-30))
                    } else {
                        return Ok((u, v, s_pt));
                    }
                } else {
                    (
                        rhs0.fma(j11r, -(rhs1 * j01)) / det_r,
                        j00r.fma(rhs1, -(j01 * rhs0)) / det_r,
                    )
                }
            } else {
                (
                    rhs0.fma(j11, -(rhs1 * j01)) / det,
                    j00.fma(rhs1, -(j01 * rhs0)) / det,
                )
            };

            let u_new = advance(u, delta_u, u_min, u_max, closed_u);
            let v_new = advance(v, delta_v, v_min, v_max, closed_v);

            // Convergence check 3: parameter step negligible. A seam wrap makes
            // (u_new - u) span nearly the whole period, which reads as a large
            // step — never a spurious convergence, so the check stays sound.
            let step = (deriv_u * (u_new - u) + deriv_v * (v_new - v)).length();
            if step < tolerance {
                let pt = surface.evaluate(u_new, v_new);
                return Ok((u_new, v_new, pt));
            }

            u = u_new;
            v = v_new;
        }

        Err(MathError::ConvergenceFailure {
            iterations: max_iterations,
        })
    }

    fn knots(degree: usize, interior: &[f64], lo: f64, hi: f64) -> Vec<f64> {
        [
            vec![lo; degree + 1],
            interior.iter().map(|&k| (hi - lo).mul_add(k, lo)).collect(),
            vec![hi; degree + 1],
        ]
        .concat()
    }

    fn patch(degree: usize, scale: f64, rational: bool, shifted: bool) -> NurbsSurface {
        let interior = [0.2, 0.5, 0.5, 0.85];
        let count = degree + 1 + interior.len();
        let control_points = (0..count)
            .map(|i| {
                (0..count)
                    .map(|j| {
                        let (x, y) = (i as f64, j as f64);
                        Point3::new(x - 2.0, y * 0.75, (x * 0.7 + y * 0.4).sin())
                    })
                    .collect()
            })
            .collect();
        let weights = (0..count)
            .map(|i| {
                (0..count)
                    .map(|j| {
                        scale
                            * if rational {
                                1.0 + ((i + 3 * j) % 5) as f64 * 0.125
                            } else {
                                1.0
                            }
                    })
                    .collect()
            })
            .collect();
        let (lo, hi) = if shifted { (-3.0, 7.0) } else { (0.0, 1.0) };
        NurbsSurface::new(
            degree,
            degree,
            knots(degree, &interior, lo, hi),
            knots(degree, &interior, lo, hi),
            control_points,
            weights,
        )
        .expect("valid oracle patch")
    }

    fn assert_result_bits(
        expected: Result<(f64, f64, Point3), MathError>,
        got: Result<(f64, f64, Point3), MathError>,
    ) {
        match (expected, got) {
            (Ok((eu, ev, ep)), Ok((u, v, p))) => assert_eq!(
                [
                    eu.to_bits(),
                    ev.to_bits(),
                    ep.x().to_bits(),
                    ep.y().to_bits(),
                    ep.z().to_bits()
                ],
                [
                    u.to_bits(),
                    v.to_bits(),
                    p.x().to_bits(),
                    p.y().to_bits(),
                    p.z().to_bits()
                ],
            ),
            (Err(e), Err(g)) => assert_eq!(format!("{e:?}"), format!("{g:?}")),
            (e, g) => assert_eq!(
                e.is_ok(),
                g.is_ok(),
                "Newton result changed: expected {e:?}, got {g:?}",
            ),
        }
    }

    fn compare(surface: &NurbsSurface) {
        let (u0, u1, v0, v1) = surface_domain(surface);
        // Coarse-grid seeds, out-of-domain supplied seeds (clamped exactly
        // as refine_from does), domain ends, and points on/off the carrier.
        for &(un, vn) in &[
            (0.0, 0.0),
            (0.00001, 0.99999),
            (0.2, 0.5),
            (0.5, 0.85),
            (0.81, 0.3),
            (1.0, 1.0),
        ] {
            let point = surface.evaluate((u1 - u0).mul_add(un, u0), (v1 - v0).mul_add(vn, v0));
            for offset in [Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.17, -0.3, 0.7)] {
                let query = point + offset;
                let grid_seed = surface_coarse_search(surface, query);
                for seed in [
                    grid_seed,
                    (u0, v0),
                    (u1, v1),
                    (u0 - (u1 - u0), v1 + (v1 - v0)),
                ] {
                    for iterations in [0, 1, 3, SEEDED_MAX_ITERATIONS, MAX_ITERATIONS] {
                        let args = (
                            seed.0.clamp(u0, u1),
                            seed.1.clamp(v0, v1),
                            surface.is_periodic_u(),
                            surface.is_periodic_v(),
                        );
                        let old = allocating_surface_newton_refine(
                            surface, query, args.0, args.1, u0, u1, v0, v1, args.2, args.3, 1e-8,
                            iterations,
                        );
                        let new = surface_newton_refine(
                            surface, query, args.0, args.1, u0, u1, v0, v1, args.2, args.3, 1e-8,
                            iterations,
                        );
                        assert_result_bits(old, new);
                    }
                }
            }
        }
    }

    #[test]
    fn projection_scratch_is_bit_identical_to_allocating_newton() {
        for degree in [2, 3, 9, 12] {
            for scale in [1.0, 1e-300] {
                for rational in [false, true] {
                    for shifted in [false, true] {
                        compare(&patch(degree, scale, rational, shifted));
                    }
                }
            }
        }
        let cylinder = crate::surfaces::CylindricalSurface::new(
            Point3::new(2.0, -3.0, 4.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
        )
        .expect("valid cylinder");
        compare(
            &cylinder
                .to_nurbs(-2.0, 3.0)
                .expect("exact periodic cylinder"),
        );
        let collapsed = NurbsSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            vec![vec![Point3::new(1.0, 2.0, 3.0); 2]; 2],
            vec![vec![1.0; 2]; 2],
        )
        .expect("valid degenerate patch");
        compare(&collapsed);
    }
}

#[cfg(test)]
mod descent_tests;
