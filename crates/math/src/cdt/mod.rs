// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Constrained Delaunay Triangulation (CDT).
//!
//! Implements an incremental CDT using a triangle-adjacency data structure.
//! Uses exact geometric predicates ([`orient2d`] and [`in_circle`]) for
//! robustness.
//!
//! # Algorithm
//!
//! - **Point insertion**: Bowyer-Watson incremental insertion with edge
//!   legalization.
//! - **Constraint insertion**: Sloan-style edge recovery by flipping
//!   intersecting edges.
//! - **Exterior removal**: Flood-fill from super-triangle, stopping at
//!   constrained edges.

#![allow(
    clippy::many_single_char_names,
    clippy::similar_names,
    clippy::needless_range_loop,
    clippy::suboptimal_flops,
    clippy::manual_slice_fill,
    clippy::option_if_let_else,
    clippy::let_and_return,
    clippy::unnecessary_wraps,
    clippy::doc_markdown,
    clippy::cast_precision_loss,
    clippy::missing_const_for_fn,
    clippy::manual_let_else
)]

mod adjacency;
mod collinear;
mod constraints;
mod incircle;
mod insert;
mod locate;
#[cfg(test)]
mod tests;

use crate::det_hash::{DetHashSet, DetLookupHashMap};

use crate::MathError;
use crate::predicates::{in_circle, orient2d};
use crate::vec::Point2;

/// Fast floating-point in-circle test with error bound.
///
/// Computes the in-circle determinant using standard f64 arithmetic.
/// If the magnitude exceeds the error bound, returns the result directly.
/// Otherwise, falls back to the exact `in_circle` predicate.
///
/// The error bound is derived from Shewchuk's analysis: the maximum
/// rounding error of the 4×4 determinant is bounded by
/// `εB * |det|` where εB depends on the matrix entries.
#[inline]
fn fast_in_circle(a: Point2, b: Point2, c: Point2, d: Point2) -> f64 {
    let adx = a.x() - d.x();
    let ady = a.y() - d.y();
    let bdx = b.x() - d.x();
    let bdy = b.y() - d.y();
    let cdx = c.x() - d.x();
    let cdy = c.y() - d.y();

    let abdet = adx * bdy - bdx * ady;
    let bcdet = bdx * cdy - cdx * bdy;
    let cadet = cdx * ady - adx * cdy;
    let alift = adx * adx + ady * ady;
    let blift = bdx * bdx + bdy * bdy;
    let clift = cdx * cdx + cdy * cdy;

    let det = alift * bcdet + blift * cadet + clift * abdet;

    // Error bound (conservative): if |det| >> sum of absolute products,
    // the sign is reliable. Use Shewchuk's iccerrboundA ≈ 10ε where
    // ε ≈ 2^-53. For our tolerance, 1e-10 * permanent works well.
    let permanent = alift * ((bdx * cdy).abs() + (cdx * bdy).abs())
        + blift * ((cdx * ady).abs() + (adx * cdy).abs())
        + clift * ((adx * bdy).abs() + (bdx * ady).abs());

    // Error bound coefficient: 10 * 2^-53 ≈ 1.11e-15
    let errbound = 1.11e-15 * permanent;

    if det > errbound || det < -errbound {
        det
    } else {
        // Near zero — use an exact predicate. Callers read only the sign,
        // and both evaluations below return the exact sign (see
        // `incircle`'s module docs); the integer one is far cheaper on the
        // cocircular corners every rectangular face produces.
        #[cfg(test)]
        if work::legacy_predicates() {
            work::bump(&work::ROBUST_IN_CIRCLE);
            return in_circle(a, b, c, d);
        }
        incircle::exact_in_circle_sign(a, b, c, d).unwrap_or_else(|| {
            #[cfg(test)]
            work::bump(&work::ROBUST_IN_CIRCLE);
            in_circle(a, b, c, d)
        })
    }
}

// ---------------------------------------------------------------------------
// Data structures
// ---------------------------------------------------------------------------

/// A triangle in the CDT.
#[derive(Clone)]
struct CdtTriangle {
    /// Vertex indices in counter-clockwise order.
    v: [usize; 3],
    /// Adjacent triangle across the edge opposite vertex `v[i]`.
    /// Edge opposite `v[i]` is `(v[(i+1)%3], v[(i+2)%3])`.
    adj: [Option<usize>; 3],
    /// Whether this triangle has been removed (exterior or deleted).
    removed: bool,
}

/// Half-edge based Constrained Delaunay Triangulation.
pub struct Cdt {
    vertices: Vec<Point2>,
    triangles: Vec<CdtTriangle>,
    /// Set of constrained edges stored as sorted `(min, max)` vertex pairs.
    constraints: DetHashSet<(usize, usize)>,
    /// Number of super-triangle vertices at the start of the vertex list.
    super_count: usize,
    /// Duplicate point detection: a scan while the CDT is small, then a
    /// spatial hash (see [`DupIndex`]).
    dup_index: DupIndex,
    /// Last successfully located triangle — used as starting point for the
    /// walking search to exploit spatial coherence in insertion order.
    last_located: usize,
    /// Vertex → one incident triangle index for O(1) edge lookups.
    /// Updated on triangle creation/removal.
    vertex_tri: Vec<usize>,
    /// Coordinate index for [`Cdt::insert_constraint`]'s collinear-vertex
    /// query, built lazily.
    collinear_index: collinear::CollinearIndex,
    /// Scratch stack reused by every [`Cdt::legalize`] call.
    legalize_stack: Vec<(usize, usize, usize)>,
}

/// Duplicate point detection for [`Cdt::insert_point`].
///
/// The grid answers a query by visiting the 3×3 cells around the query's
/// cell in `(dx, dy)` order, each cell's vertices in insertion order, and
/// returning the first vertex within [`DUP_TOL`]. Every inserted vertex is
/// filed under its cell as it is created, so insertion order is index order.
/// Below [`DUP_SCAN_MAX`] vertices the CDT answers the same query by scanning
/// every vertex instead: it applies the same distance test, keeps only
/// vertices filed in one of those nine cells, and returns the one the grid
/// would reach first, the smallest `(dx, dy)` and then the smallest index.
/// The answer is therefore the grid's, without hashing nine cells per point
/// for the polygons of a handful of vertices most faces are. Crossing the
/// threshold files every existing vertex in index order, which is the grid
/// the CDT would have built incrementally. Both offset computations wrap,
/// so the two agree even at saturated cell indices.
#[derive(Clone)]
enum DupIndex {
    /// No grid yet; queries scan the vertices.
    Scan,
    /// Spatial hash from cell to the vertices filed under it.
    Grid(DetLookupHashMap<(i64, i64), Vec<usize>>),
}

impl DupIndex {
    /// The index a new CDT starts with.
    fn initial() -> Self {
        #[cfg(test)]
        if work::legacy_predicates() {
            return Self::Grid(DetLookupHashMap::default());
        }
        Self::Scan
    }
}

/// Boundary length above which [`Cdt::remove_exterior`] hashes the boundary
/// edges instead of scanning them.
const BOUNDARY_SCAN_MAX: usize = 16;

/// Non-super vertex count from which duplicate detection uses the grid.
const DUP_SCAN_MAX: usize = 32;

/// Duplicate point detection tolerance.
///
/// Aligned with the snap tolerance (1e-8) to avoid near-coincident points
/// that pass the duplicate check but create degenerate triangles.
const DUP_TOL: f64 = 1e-8;

// ---------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------

impl Cdt {
    /// Create a new CDT with a super-triangle that contains the given bounds.
    ///
    /// The bounds `(min, max)` define an axis-aligned rectangle. The
    /// super-triangle is constructed large enough to enclose this rectangle
    /// with margin.
    #[must_use]
    pub fn new(bounds: (Point2, Point2)) -> Self {
        Self::with_capacity(bounds, 0)
    }

    /// Create a new CDT with pre-allocated capacity for `n` points.
    ///
    /// Pre-allocates vertex and triangle storage to avoid reallocations
    /// during bulk insertion. Each point insertion creates ~2 triangles,
    /// so `2*n + 1` triangle slots are allocated.
    #[must_use]
    pub fn with_capacity(bounds: (Point2, Point2), n: usize) -> Self {
        let (min, max) = bounds;
        let dx = max.x() - min.x();
        let dy = max.y() - min.y();
        let margin = (dx.max(dy)).mul_add(10.0, 1.0);
        let cx = 0.5 * (min.x() + max.x());
        let cy = 0.5 * (min.y() + max.y());

        // Super-triangle vertices (large enough to contain everything).
        let s0 = Point2::new(cx - margin * 2.0, cy - margin);
        let s1 = Point2::new(cx + margin * 2.0, cy - margin);
        let s2 = Point2::new(cx, cy + margin * 2.0);

        let mut vertices = Vec::with_capacity(n + 3);
        vertices.push(s0);
        vertices.push(s1);
        vertices.push(s2);

        let mut triangles = Vec::with_capacity(2 * n + 1);
        triangles.push(CdtTriangle {
            v: [0, 1, 2],
            adj: [None, None, None],
            removed: false,
        });

        let mut vertex_tri = Vec::with_capacity(n + 3);
        vertex_tri.extend([0, 0, 0]); // all 3 super-verts → tri 0

        Self {
            vertices,
            triangles,
            constraints: DetHashSet::default(),
            super_count: 3,
            dup_index: DupIndex::initial(),
            last_located: 0,
            vertex_tri,
            collinear_index: collinear::CollinearIndex::default(),
            legalize_stack: Vec::new(),
        }
    }

    /// Insert a point into the triangulation.
    ///
    /// Returns the vertex index of the inserted point. If the point is a
    /// duplicate of an existing vertex (within tolerance), the existing
    /// vertex index is returned.
    ///
    /// # Errors
    ///
    /// Returns [`MathError::ConvergenceFailure`] if the point cannot be
    /// located in any triangle (should not happen for valid inputs).
    pub fn insert_point(&mut self, p: Point2) -> Result<usize, MathError> {
        let cell = dup_grid_cell(p);
        if let Some(i) = self.find_duplicate(p, cell) {
            return Ok(i);
        }

        let vi = self.vertices.len();
        self.vertices.push(p);
        self.vertex_tri.push(0); // will be updated by split_triangle/split_edge
        self.file_vertex(vi, cell);

        let (tri_idx, location) = self.locate_point(p)?;
        self.last_located = tri_idx;

        match location {
            locate::PointLocation::Inside => {
                self.split_triangle(tri_idx, vi);
            }
            locate::PointLocation::OnEdge(local_edge) => {
                self.split_edge(tri_idx, local_edge, vi);
            }
        }

        Ok(vi)
    }

    /// The existing vertex within [`DUP_TOL`] of `p` that the duplicate
    /// grid returns, if any (see [`DupIndex`]).
    fn find_duplicate(&self, p: Point2, cell: (i64, i64)) -> Option<usize> {
        match &self.dup_index {
            DupIndex::Grid(grid) => {
                // Check the cell and its 8 neighbors to handle points near
                // cell boundaries. Wrapping: a coordinate past ~9.2e13
                // saturates its cell index, where `+ 1` would overflow.
                for dx in -1..=1_i64 {
                    for dy in -1..=1_i64 {
                        let neighbor = (cell.0.wrapping_add(dx), cell.1.wrapping_add(dy));
                        if let Some(indices) = grid.get(&neighbor) {
                            for &i in indices {
                                let d = p - self.vertices[i];
                                if d.length_squared() < DUP_TOL * DUP_TOL {
                                    return Some(i);
                                }
                            }
                        }
                    }
                }
                None
            }
            DupIndex::Scan => {
                let mut first: Option<((i64, i64), usize)> = None;
                for (i, &v) in self.vertices.iter().enumerate().skip(self.super_count) {
                    let d = p - v;
                    if d.length_squared() < DUP_TOL * DUP_TOL {
                        // The grid reaches `v` at offset `(dx, dy)` when `v`
                        // is filed under `cell + (dx, dy)`.
                        let filed = dup_grid_cell(v);
                        let offset = (filed.0.wrapping_sub(cell.0), filed.1.wrapping_sub(cell.1));
                        let reached = (-1..=1).contains(&offset.0) && (-1..=1).contains(&offset.1);
                        if reached && first.is_none_or(|(best, _)| offset < best) {
                            first = Some((offset, i));
                        }
                    }
                }
                first.map(|(_, i)| i)
            }
        }
    }

    /// File the new vertex `vi` under `cell`, switching from the scan to the
    /// grid once the CDT has [`DUP_SCAN_MAX`] non-super vertices.
    fn file_vertex(&mut self, vi: usize, cell: (i64, i64)) {
        match &mut self.dup_index {
            DupIndex::Grid(grid) => grid.entry(cell).or_default().push(vi),
            DupIndex::Scan => {
                if self.vertices.len() - self.super_count >= DUP_SCAN_MAX {
                    let mut grid: DetLookupHashMap<(i64, i64), Vec<usize>> =
                        DetLookupHashMap::default();
                    for (i, &v) in self.vertices.iter().enumerate().skip(self.super_count) {
                        grid.entry(dup_grid_cell(v)).or_default().push(i);
                    }
                    self.dup_index = DupIndex::Grid(grid);
                }
            }
        }
    }

    /// Bulk-insert points sorted by Hilbert curve for O(1) amortized locate.
    ///
    /// Returns a `Vec` where `result[original_index]` is the CDT vertex index.
    /// Points near the Hilbert curve walk path are inserted together, so each
    /// `locate_point` call starts close to the target triangle.
    ///
    /// # Errors
    ///
    /// Returns [`MathError::ConvergenceFailure`] if any point cannot be located.
    pub fn insert_points_hilbert(&mut self, points: &[Point2]) -> Result<Vec<usize>, MathError> {
        if points.is_empty() {
            return Ok(Vec::new());
        }

        let mut min_x = f64::INFINITY;
        let mut max_x = f64::NEG_INFINITY;
        let mut min_y = f64::INFINITY;
        let mut max_y = f64::NEG_INFINITY;
        for p in points {
            min_x = min_x.min(p.x());
            max_x = max_x.max(p.x());
            min_y = min_y.min(p.y());
            max_y = max_y.max(p.y());
        }

        let range = (max_x - min_x).max(max_y - min_y).max(1e-10);
        let n = 1u32 << 16; // 65536 grid resolution
        let scale = f64::from(n - 1) / range;

        // Sort by Hilbert index for spatial locality.
        let mut order: Vec<(u64, usize)> = points
            .iter()
            .enumerate()
            .map(|(i, p)| {
                let gx = ((p.x() - min_x) * scale) as u32;
                let gy = ((p.y() - min_y) * scale) as u32;
                (hilbert_xy_to_d(n, gx.min(n - 1), gy.min(n - 1)), i)
            })
            .collect();
        // ties: points sharing a Hilbert cell tie, and their insertion order shapes the triangulation.
        #[allow(clippy::disallowed_methods)]
        order.sort_unstable_by_key(|&(h, _)| h);

        // Insert in Hilbert order, storing results in original order.
        let mut result = vec![0usize; points.len()];
        for &(_, orig_idx) in &order {
            let cdt_idx = self.insert_point(points[orig_idx])?;
            result[orig_idx] = cdt_idx;
        }

        Ok(result)
    }

    /// Insert a constraint edge between two existing vertices.
    ///
    /// The edge is recovered by flipping intersecting unconstrained edges
    /// until the constraint edge appears in the triangulation.
    ///
    /// # Errors
    ///
    /// Returns [`MathError::ConvergenceFailure`] if the constraint cannot
    /// be recovered after the maximum number of iterations.
    pub fn insert_constraint(&mut self, v0: usize, v1: usize) -> Result<(), MathError> {
        if v0 == v1 {
            return Ok(());
        }
        let key = sorted_pair(v0, v1);
        if self.constraints.contains(&key) {
            return Ok(());
        }

        let p0 = self.vertices[v0];
        let p1 = self.vertices[v1];
        let dx = p1.x() - p0.x();
        let dy = p1.y() - p0.y();
        let seg_len_sq = dx * dx + dy * dy;
        if !seg_len_sq.is_finite() || seg_len_sq == 0.0 {
            return Err(MathError::ConvergenceFailure { iterations: 0 });
        }

        // Query exactly once, even on seams. A point near AB can have A
        // near its own segment to B. Re-projecting onto those shorter
        // chords used to alternate between AB and CB forever.
        let interior = self.collinear_vertices(v0, v1, seg_len_sq);
        self.recover_constraint(v0, v1, interior)
    }

    /// Get the triangles as index triples (vertex indices).
    ///
    /// Only returns non-removed triangles that do not reference
    /// super-triangle vertices.
    #[must_use]
    pub fn triangles(&self) -> Vec<(usize, usize, usize)> {
        let sc = self.super_count;
        self.triangles
            .iter()
            .filter(|t| !t.removed)
            .filter(|t| t.v[0] >= sc && t.v[1] >= sc && t.v[2] >= sc)
            .map(|t| (t.v[0], t.v[1], t.v[2]))
            .collect()
    }

    /// Get the vertices.
    #[must_use]
    pub fn vertices(&self) -> &[Point2] {
        &self.vertices
    }

    /// The triangles of the region left of every segment of `boundary`, whose
    /// segments are edges of the triangulation given by their vertex ids, in
    /// the order and with the corners of [`Self::triangles`].
    ///
    /// Flood-fills from the triangles on the segments' left, stopping at the
    /// boundary and at every constraint of the triangulation, given in
    /// `boundary` or not, as [`Self::remove_exterior`] does: what lies past a
    /// constraint is not reached unless a segment has it on its left. One pass
    /// over the triangles however many loops the boundary has. Empty when the
    /// region is not closed off.
    #[must_use]
    pub fn triangles_left_of(&self, boundary: &[(usize, usize)]) -> Vec<[usize; 3]> {
        let directed: DetHashSet<(usize, usize)> = boundary.iter().copied().collect();
        // Only an edge between two such vertices can stop the flood, so most
        // are never looked up.
        let mut constrained = vec![false; self.vertices.len()];
        for &(a, b) in boundary.iter().chain(&self.constraints) {
            constrained[a] = true;
            constrained[b] = true;
        }
        let mut inside = vec![false; self.triangles.len()];
        let mut stack: Vec<usize> = Vec::new();
        for (i, tri) in self.triangles.iter().enumerate() {
            let left = !tri.removed
                && (0..3).any(|local| {
                    let (a, b) = (tri.v[(local + 1) % 3], tri.v[(local + 2) % 3]);
                    constrained[a] && constrained[b] && directed.contains(&(a, b))
                });
            if left {
                inside[i] = true;
                stack.push(i);
            }
        }
        while let Some(i) = stack.pop() {
            let tri = &self.triangles[i];
            if tri.v.iter().any(|&v| v < self.super_count) {
                return Vec::new();
            }
            for local in 0..3 {
                let (a, b) = (tri.v[(local + 1) % 3], tri.v[(local + 2) % 3]);
                if constrained[a]
                    && constrained[b]
                    && (directed.contains(&(a, b))
                        || directed.contains(&(b, a))
                        || self.constraints.contains(&sorted_pair(a, b)))
                {
                    continue;
                }
                if let Some(next) = tri.adj[local]
                    && !self.triangles[next].removed
                    && !inside[next]
                {
                    inside[next] = true;
                    stack.push(next);
                }
            }
        }
        self.triangles
            .iter()
            .zip(inside)
            .filter(|&(_, inside)| inside)
            .map(|(tri, _)| tri.v)
            .collect()
    }

    /// Remove triangles outside the boundary defined by constraint edges.
    ///
    /// Flood-fills from super-triangle-adjacent triangles, stopping at
    /// constraint edges. Also removes any triangle that references a
    /// super-triangle vertex.
    pub fn remove_exterior(&mut self, boundary: &[(usize, usize)]) {
        // The flood-fill barrier is every boundary edge plus every existing
        // constraint. Testing membership in either is testing membership in
        // their union, without building it. A short boundary is scanned
        // rather than hashed.
        let boundary_set: Option<DetHashSet<(usize, usize)>> = (boundary.len() > BOUNDARY_SCAN_MAX)
            .then(|| boundary.iter().map(|&(a, b)| sorted_pair(a, b)).collect());
        let on_boundary = |key: (usize, usize)| match &boundary_set {
            Some(set) => set.contains(&key),
            None => boundary.iter().any(|&(a, b)| sorted_pair(a, b) == key),
        };

        // Start flood-fill from triangles touching super-triangle vertices.
        let mut stack: Vec<usize> = Vec::new();
        let sc = self.super_count;

        for (i, tri) in self.triangles.iter().enumerate() {
            if tri.removed {
                continue;
            }
            if tri.v[0] < sc || tri.v[1] < sc || tri.v[2] < sc {
                stack.push(i);
            }
        }

        // Flood-fill, marking triangles as removed.
        while let Some(ti) = stack.pop() {
            if self.triangles[ti].removed {
                continue;
            }
            self.triangles[ti].removed = true;

            // Check each edge — if not a constraint boundary, propagate.
            for local in 0..3 {
                let va = self.triangles[ti].v[(local + 1) % 3];
                let vb = self.triangles[ti].v[(local + 2) % 3];
                let edge_key = sorted_pair(va, vb);

                if on_boundary(edge_key) || self.constraints.contains(&edge_key) {
                    continue; // Don't cross constraint edges.
                }

                if let Some(adj) = self.triangles[ti].adj[local]
                    && !self.triangles[adj].removed
                {
                    stack.push(adj);
                }
            }
        }

        // Note: remove_hole_interiors is only needed when there are inner loops
        // (holes within the boundary). For simple polygons, the exterior
        // flood-fill is sufficient.
    }

    /// Remove all non-removed triangles reachable from the triangle containing
    /// `seed`, stopping at constraint edges.
    ///
    /// This is the standard CDT hole-removal approach: given a point known to
    /// be inside a hole, find its containing triangle and flood-fill remove.
    ///
    /// Returns `true` if the seed triangle was found and removal occurred,
    /// `false` if no triangle contains the seed point (e.g. concave hole
    /// centroid falling outside the polygon).
    pub fn flood_remove_from_point(
        &mut self,
        seed: Point2,
        constraints: &DetHashSet<(usize, usize)>,
    ) -> bool {
        let Some(start) = self.locate_seed(seed) else {
            return false;
        };
        self.flood_from(start, constraints);
        true
    }

    /// [`Cdt::flood_remove_from_point`] for each seed in turn, returning
    /// each seed's result.
    ///
    /// The result is the same as those one-seed calls; only the lookups are
    /// faster. Every seed is first located, before anything is flooded, by a
    /// walk that accepts only a live triangle strictly containing the seed.
    /// The one-seed lookup instead runs after the earlier floods, and its
    /// walk can enter a flooded hole, reset, and retrace its path until its
    /// step budget runs out and it scans every triangle.
    ///
    /// Why the start triangles match: live triangles are counter-clockwise
    /// with positive area and do not overlap. That invariant comes from the
    /// triangulation as a whole, not from convexity checks on every flip:
    /// legalize flips on `fast_in_circle` without one, and that filter's
    /// error bound is marginally below Shewchuk's proven bound. So a seed
    /// strictly inside a live triangle `T` lies in the closure of no other
    /// live triangle. Every way the one-seed lookup can succeed returns a
    /// live triangle whose closure holds the seed, which must be `T`. Floods
    /// only mark triangles removed, so `T` is unchanged until it is flooded.
    /// A seed whose triangle an earlier flood removed, or that sits on an
    /// edge or vertex, takes the one-seed lookup on the same state.
    pub fn flood_remove_from_points(
        &mut self,
        seeds: &[Point2],
        constraints: &DetHashSet<(usize, usize)>,
    ) -> Vec<bool> {
        // A single seed has no earlier floods to walk into.
        if seeds.len() < 2 {
            return seeds
                .iter()
                .map(|&seed| self.flood_remove_from_point(seed, constraints))
                .collect();
        }
        let located = self.locate_seeds_strictly_inside(seeds);
        let mut flooded = Vec::with_capacity(seeds.len());
        for (&seed, hit) in seeds.iter().zip(located) {
            let start = match hit {
                Some(ti) if !self.triangles[ti].removed => Some(ti),
                _ => self.locate_seed(seed),
            };
            if let Some(start) = start {
                self.flood_from(start, constraints);
            }
            flooded.push(start.is_some());
        }
        flooded
    }

    /// The triangle [`Cdt::flood_remove_from_point`] floods from: the one
    /// `locate_point` finds, else the first live triangle whose closure holds
    /// `seed`.
    fn locate_seed(&self, seed: Point2) -> Option<usize> {
        #[cfg(test)]
        work::bump(&work::SEED_LOOKUPS);
        // Use the walking point-location search (O(sqrt(n))) instead of
        // linear scan (O(n)) to find the seed triangle.
        self.locate_point(seed).ok().map(|(i, _)| i).or_else(|| {
            // Fallback: linear scan for removed/degenerate cases.
            self.triangles
                .iter()
                .enumerate()
                .filter(|(_, t)| !t.removed)
                .find(|(_, t)| {
                    let p0 = self.vertices[t.v[0]];
                    let p1 = self.vertices[t.v[1]];
                    let p2 = self.vertices[t.v[2]];
                    let d0 = orient2d(p0, p1, seed);
                    let d1 = orient2d(p1, p2, seed);
                    let d2 = orient2d(p2, p0, seed);
                    (d0 >= 0.0 && d1 >= 0.0 && d2 >= 0.0) || (d0 <= 0.0 && d1 <= 0.0 && d2 <= 0.0)
                })
                .map(|(i, _)| i)
        })
    }

    /// Mark removed every live triangle reachable from `start` without
    /// crossing a constraint edge.
    fn flood_from(&mut self, start: usize, constraints: &DetHashSet<(usize, usize)>) {
        let mut stack = vec![start];
        while let Some(ti) = stack.pop() {
            if self.triangles[ti].removed {
                continue;
            }
            self.triangles[ti].removed = true;

            for local in 0..3 {
                let va = self.triangles[ti].v[(local + 1) % 3];
                let vb = self.triangles[ti].v[(local + 2) % 3];
                let edge_key = sorted_pair(va, vb);
                // The flood must also respect the CDT's OWN constraints: edge
                // recovery may have split a caller-known constraint into
                // sub-pairs (Steiner points), and the caller's set only
                // carries the original endpoints. Testing both sets is
                // testing their union, without building it per seed.
                if constraints.contains(&edge_key) || self.constraints.contains(&edge_key) {
                    continue;
                }
                if let Some(adj) = self.triangles[ti].adj[local]
                    && !self.triangles[adj].removed
                {
                    stack.push(adj);
                }
            }
        }
    }

    /// Partition remaining (non-removed) interior triangles into connected
    /// regions separated by the given separator edges.
    ///
    /// After calling [`Cdt::remove_exterior`], this method groups interior
    /// triangles into connected components. Two adjacent triangles belong
    /// to the same region unless the shared edge is in `separators`.
    ///
    /// Returns a list of polygonal boundaries, one per connected region,
    /// ordered as closed loops in parameter space. Each polygon is the
    /// boundary of the union of triangles in that region.
    ///
    /// # Arguments
    ///
    /// * `separators` — edges that act as region boundaries (typically the
    ///   pcurve constraint edges inserted during NURBS boolean splitting).
    ///   Stored as sorted `(min, max)` pairs.
    #[must_use]
    pub fn extract_regions(&self, separators: &[(usize, usize)]) -> Vec<Vec<Point2>> {
        let sep_set: DetHashSet<(usize, usize)> =
            separators.iter().map(|&(a, b)| sorted_pair(a, b)).collect();

        let sc = self.super_count;

        let live_tris: Vec<usize> = self
            .triangles
            .iter()
            .enumerate()
            .filter(|(_, t)| !t.removed)
            .filter(|(_, t)| t.v[0] >= sc && t.v[1] >= sc && t.v[2] >= sc)
            .map(|(i, _)| i)
            .collect();

        if live_tris.is_empty() {
            return Vec::new();
        }

        // Map from triangle index → position in live_tris (for visited tracking).
        let mut tri_to_idx: std::collections::HashMap<usize, usize> =
            std::collections::HashMap::with_capacity(live_tris.len());
        for (idx, &ti) in live_tris.iter().enumerate() {
            tri_to_idx.insert(ti, idx);
        }

        let mut visited = vec![false; live_tris.len()];
        let mut regions: Vec<Vec<usize>> = Vec::new();

        // Flood-fill to find connected components.
        for start_idx in 0..live_tris.len() {
            if visited[start_idx] {
                continue;
            }

            let mut component: Vec<usize> = Vec::new();
            let mut stack: Vec<usize> = vec![live_tris[start_idx]];

            while let Some(ti) = stack.pop() {
                let Some(&idx) = tri_to_idx.get(&ti) else {
                    continue;
                };
                if visited[idx] {
                    continue;
                }
                visited[idx] = true;
                component.push(ti);

                // Traverse to adjacent triangles, stopping at separator edges.
                let tri = &self.triangles[ti];
                for local in 0..3 {
                    let va = tri.v[(local + 1) % 3];
                    let vb = tri.v[(local + 2) % 3];
                    let edge_key = sorted_pair(va, vb);

                    // Don't cross separator edges.
                    if sep_set.contains(&edge_key) {
                        continue;
                    }

                    if let Some(adj) = tri.adj[local]
                        && let Some(&adj_idx) = tri_to_idx.get(&adj)
                        && !visited[adj_idx]
                    {
                        stack.push(adj);
                    }
                }
            }

            if !component.is_empty() {
                regions.push(component);
            }
        }

        // Extract boundary polygon for each region.
        regions
            .iter()
            .filter_map(|component| {
                let polygon = walk_region_boundary(component, &self.triangles, &self.vertices, sc);
                if polygon.len() >= 3 {
                    Some(polygon)
                } else {
                    None
                }
            })
            .collect()
    }

    /// Get the set of constraint edges (sorted pairs).
    ///
    /// Useful for distinguishing boundary constraints from interior
    /// (separator) constraints in callers like NURBS boolean splitting.
    #[must_use]
    pub fn constraint_edges(&self) -> &DetHashSet<(usize, usize)> {
        &self.constraints
    }
}

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

/// Walk the boundary edges of a set of triangles, producing an ordered polygon.
///
/// Given a set of triangle indices and the full triangle list + vertices,
/// finds edges that appear exactly once in the set (boundary edges) and
/// orders them into a polygon loop.
fn walk_region_boundary(
    region_tris: &[usize],
    triangles: &[CdtTriangle],
    vertices: &[Point2],
    super_count: usize,
) -> Vec<Point2> {
    use crate::det_hash::DetHashMap;

    // Count how many times each edge appears in the region.
    // An edge appearing once is a boundary edge.
    let mut edge_count: DetHashMap<(usize, usize), Vec<(usize, usize)>> = DetHashMap::default();
    for &ti in region_tris {
        let tri = &triangles[ti];
        for local in 0..3 {
            let va = tri.v[(local + 1) % 3];
            let vb = tri.v[(local + 2) % 3];
            let key = sorted_pair(va, vb);
            // Store the directed edge (va, vb) — CCW winding of the triangle.
            edge_count.entry(key).or_default().push((va, vb));
        }
    }

    // Boundary edges: appear exactly once. Keep them directed (CCW winding).
    let mut next_map: DetHashMap<usize, usize> = DetHashMap::default();
    for directed_edges in edge_count.values() {
        if directed_edges.len() == 1 {
            let (va, vb) = directed_edges[0];
            // Skip super-triangle vertices.
            if va < super_count || vb < super_count {
                continue;
            }
            next_map.insert(va, vb);
        }
    }

    if next_map.is_empty() {
        return Vec::new();
    }

    // Walk the boundary loop starting from any vertex.
    let &start = next_map.keys().next().unwrap_or(&0);
    let mut polygon = Vec::with_capacity(next_map.len());
    let mut current = start;
    let max_steps = next_map.len() + 1;
    for _ in 0..max_steps {
        polygon.push(vertices[current]);
        match next_map.get(&current) {
            Some(&next) => {
                if next == start {
                    break;
                }
                current = next;
            }
            None => break,
        }
    }

    polygon
}

/// Return a sorted pair `(min, max)`.
fn sorted_pair(a: usize, b: usize) -> (usize, usize) {
    if a <= b { (a, b) } else { (b, a) }
}

/// Compute the intersection point of two line segments, if they cross.
fn segment_intersection_point(a0: Point2, a1: Point2, b0: Point2, b1: Point2) -> Option<Point2> {
    let dx_a = a1.x() - a0.x();
    let dy_a = a1.y() - a0.y();
    let dx_b = b1.x() - b0.x();
    let dy_b = b1.y() - b0.y();
    let denom = dx_a * dy_b - dy_a * dx_b;
    if denom.abs() < 1e-15 {
        return None;
    }
    let dx_ab = b0.x() - a0.x();
    let dy_ab = b0.y() - a0.y();
    let t = (dx_ab * dy_b - dy_ab * dx_b) / denom;
    let u = (dx_ab * dy_a - dy_ab * dx_a) / denom;
    if t > 0.0 && t < 1.0 && u > 0.0 && u < 1.0 {
        Some(Point2::new(
            dx_a.mul_add(t, a0.x()),
            dy_a.mul_add(t, a0.y()),
        ))
    } else {
        None
    }
}

/// Test if two line segments properly intersect (crossing, not just touching).
fn segments_properly_intersect(a0: Point2, a1: Point2, b0: Point2, b1: Point2) -> bool {
    let d1 = orient2d(a0, a1, b0);
    let d2 = orient2d(a0, a1, b1);
    let d3 = orient2d(b0, b1, a0);
    let d4 = orient2d(b0, b1, a1);

    // Segments cross if endpoints of each are on opposite sides of the other.
    if d1 * d2 < 0.0 && d3 * d4 < 0.0 {
        return true;
    }
    false
}

/// Map a 2D point to a grid cell for duplicate detection.
/// Cell size is much larger than `DUP_TOL` so neighbors cover the tolerance radius.
#[allow(clippy::cast_possible_truncation)]
fn dup_grid_cell(p: Point2) -> (i64, i64) {
    // Cell size ~1e-5: 1000× DUP_TOL to keep neighbor checks cheap while
    // ensuring points within DUP_TOL always land in the same or adjacent cells.
    const CELL_INV: f64 = 1e5;
    (
        (p.x() * CELL_INV).floor() as i64,
        (p.y() * CELL_INV).floor() as i64,
    )
}

/// Map (x, y) in [0, n) × [0, n) to a Hilbert curve index (n must be power of 2).
fn hilbert_xy_to_d(n: u32, mut x: u32, mut y: u32) -> u64 {
    let mut d: u64 = 0;
    let mut s = n / 2;
    while s > 0 {
        let rx = u32::from(x & s > 0);
        let ry = u32::from(y & s > 0);
        d += u64::from(s) * u64::from(s) * u64::from((3 * rx) ^ ry);
        // Rotate quadrant.
        if ry == 0 {
            if rx == 1 {
                x = 2u32.wrapping_mul(s).wrapping_sub(1).wrapping_sub(x);
                y = 2u32.wrapping_mul(s).wrapping_sub(1).wrapping_sub(y);
            }
            std::mem::swap(&mut x, &mut y);
        }
        s /= 2;
    }
    d
}

/// Test-only work counters, per thread, for the complexity guards in
/// `tests/`, and a switch that forces the collinear index on or off.
#[cfg(test)]
mod work {
    use std::cell::Cell;
    use std::thread::LocalKey;

    thread_local! {
        /// Vertices the collinear-vertex query visits.
        pub(super) static COLLINEAR_VISITS: Cell<usize> = const { Cell::new(0) };
        /// Vertices given the collinear-vertex test itself.
        pub(super) static COLLINEAR_TESTS: Cell<usize> = const { Cell::new(0) };
        /// `Some(true)` builds the collinear index at the first query,
        /// `Some(false)` never builds it.
        pub(super) static INDEX_POLICY: Cell<Option<bool>> = const { Cell::new(None) };
        /// Steps taken by the batch flood's strict seed walks.
        pub(super) static SEED_WALK_STEPS: Cell<usize> = const { Cell::new(0) };
        /// One-seed flood lookups (`locate_point`, then a linear scan).
        pub(super) static SEED_LOOKUPS: Cell<usize> = const { Cell::new(0) };
        /// `true` makes new CDTs take the pre-scan duplicate grid and
        /// `robust::incircle` for every filtered in-circle test, the
        /// reference the differential tests compare against.
        pub(super) static LEGACY_PREDICATES: Cell<bool> = const { Cell::new(false) };
        /// In-circle tests the float filter left to `robust::incircle`.
        pub(super) static ROBUST_IN_CIRCLE: Cell<usize> = const { Cell::new(0) };
        /// `true` makes constraint recovery look for crossing edges as it
        /// did before the walks were taken first: `edge_exists` before every
        /// crossing lookup, and a scan of every triangle for the queue. The
        /// reference the recovery differential tests compare against.
        pub(super) static LEGACY_RECOVERY: Cell<bool> = const { Cell::new(false) };
        /// Triangles visited by the fan walks of `edge_exists`.
        pub(super) static FAN_STEPS: Cell<usize> = const { Cell::new(0) };
        /// Steps taken by the directed walks toward a constraint's far end.
        pub(super) static WALK_STEPS: Cell<usize> = const { Cell::new(0) };
        /// Whole-triangulation scans for the queue's crossing edges.
        pub(super) static CROSSING_SCANS: Cell<usize> = const { Cell::new(0) };
    }

    /// Whether [`LEGACY_RECOVERY`] is set on this thread.
    pub(super) fn legacy_recovery() -> bool {
        LEGACY_RECOVERY.with(Cell::get)
    }

    /// Whether [`LEGACY_PREDICATES`] is set on this thread.
    pub(super) fn legacy_predicates() -> bool {
        LEGACY_PREDICATES.with(Cell::get)
    }

    pub(super) fn bump(counter: &'static LocalKey<Cell<usize>>) {
        counter.with(|c| c.set(c.get() + 1));
    }

    pub(super) fn take(counter: &'static LocalKey<Cell<usize>>) -> usize {
        counter.with(|c| c.replace(0))
    }
}
