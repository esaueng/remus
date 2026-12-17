// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Planar and simple analytic face tessellation.

use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::surfaces::{ConicalSurface, CylindricalSurface, SphericalSurface, ToroidalSurface};
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;

use super::PointMergeMap;
use super::edge_sampling::{
    circle_param_range, enforce_edge_sample_limit, measure_max_chord_deviation,
    sample_wire_positions, segments_for_chord_deviation_a,
};
use super::{AnalyticKind, MERGE_GRID, TriangleMesh, TriangleMeshUV, point_merge_key};

type CylinderUv = (f64, f64);
type CylinderSample = (Point3, CylinderUv);
type CylinderLoop = (Vec<Point3>, Vec<CylinderUv>);

/// Maximum number of interior samples added by the hole-aware cylinder grid.
///
/// This grid is only a quality aid for the CDT; bounding it prevents extreme
/// radius-to-height ratios from turning a compact face into unbounded work.
const MAX_CYLINDER_GRID_POINTS: usize = 1_000_000;

/// Maximum number of segment references stored by a cylindrical constraint
/// index. The bucket count is reduced as needed so long axial constraints
/// cannot amplify a valid boundary into an unbounded allocation.
const MAX_CONSTRAINT_INDEX_ENTRIES: usize = 1_000_000;

/// Maximum point-in-triangle tests in one ear-clipping budget.
pub const MAX_EAR_CLIP_POINT_TESTS: usize = 10_000_000;

fn cylinder_grid_rows(
    physical_u_step: f64,
    v_span: f64,
    u_columns: usize,
) -> Result<usize, crate::OperationsError> {
    let rows = (v_span / physical_u_step.max(f64::EPSILON)).ceil().max(2.0);
    let max_rows = MAX_CYLINDER_GRID_POINTS
        .checked_div(u_columns)
        .unwrap_or(0)
        .saturating_add(1);
    #[allow(clippy::cast_precision_loss)]
    if !rows.is_finite() || rows > max_rows as f64 {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!(
                "cylindrical face tessellation grid exceeds the {MAX_CYLINDER_GRID_POINTS}-point work limit"
            ),
        });
    }
    Ok(rows as usize)
}

/// Tessellate a cylindrical face using its actual boundary polygon (CDT-based).
///
/// Used for faces with non-rectangular boundaries (e.g., boolean sub-faces
/// bounded by intersection curves). Projects the boundary POLYLINES to UV,
/// CDT-triangulates, then evaluates each vertex on the cylinder surface.
///
/// The boundary is the wire's tessellated polyline, not its corner vertices.
/// Reading one vertex per edge (what this did before) is only equivalent when
/// every boundary edge is straight, and the faces routed here are precisely the
/// ones whose edges are NOT: the caller sends a cylinder this way when its outer
/// wire carries a NURBS edge — a boolean intersection curve. A bore wall cut
/// clean through a shaft is bounded by ONE closed such curve, which collapsed to
/// a single point, fell under the three-point floor, and returned an EMPTY mesh:
/// the drilled hole rendered as nothing at all. (In `tessellate_solid` that only
/// showed at deflections coarse enough for `tessellate_nonplanar_cdt` to decline
/// the face first; the single-face `tessellate` path had no cover and drew
/// nothing at any deflection.)
///
/// Only the outer wire is read. Cylindrical faces with inner wires use the
/// dedicated hole-aware path below.
pub(super) fn tessellate_analytic_with_boundary(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    cyl: &remus_math::surfaces::CylindricalSurface,
    deflection: f64,
    angular_tol: f64,
) -> Result<TriangleMeshUV, crate::OperationsError> {
    // NOTE: Do NOT handle is_reversed here -- `tessellate_with_uvs` applies
    // a common reversal pass for all face types after this function returns.
    let wire = topo.wire(face_data.outer_wire())?;

    let mut uv_pts: Vec<(f64, f64)> = Vec::new();
    let mut positions_3d: Vec<Point3> = Vec::new();

    // Joint tolerance: the polylines of two consecutive edges repeat the vertex
    // between them, and a closed edge repeats its seam vertex at both ends.
    let tol_dup = remus_math::tolerance::Tolerance::default().linear;

    for oe in wire.edges() {
        let edge = topo.edge(oe.edge())?;
        let pts = super::edge_sampling::sample_edge(topo, edge, deflection, angular_tol, false)?;
        let ordered: Vec<Point3> = if oe.is_forward() {
            pts
        } else {
            pts.into_iter().rev().collect()
        };
        for pos in ordered {
            if let Some(&last) = positions_3d.last()
                && (last - pos).length() < tol_dup
            {
                continue;
            }
            let (mut u, v) = cyl.project_point(pos);

            // Unwrap u to be continuous with the previous sample.
            if let Some(&(prev_u, _)) = uv_pts.last() {
                let diff = u - prev_u;
                let shifts = (diff / std::f64::consts::TAU + 0.5).floor();
                u -= shifts * std::f64::consts::TAU;
            }

            uv_pts.push((u, v));
            positions_3d.push(pos);
        }
    }

    // Drop the closing repeat of the first point, if the walk came back to it.
    if positions_3d.len() > 2
        && let (Some(&first), Some(&last)) = (positions_3d.first(), positions_3d.last())
        && (first - last).length() < tol_dup
    {
        positions_3d.pop();
        uv_pts.pop();
    }

    if uv_pts.len() < 3 {
        return Ok(TriangleMeshUV::default());
    }

    // Ensure CCW winding in UV (positive signed area).
    // For non-reversed cylinder faces, CCW UV -> outward normal.
    // If the polygon is CW (negative area), reverse to get CCW.
    {
        let mut signed_area = 0.0;
        for i in 0..uv_pts.len() {
            let j = (i + 1) % uv_pts.len();
            signed_area += uv_pts[i].0 * uv_pts[j].1 - uv_pts[j].0 * uv_pts[i].1;
        }
        if signed_area < 0.0 {
            uv_pts.reverse();
            positions_3d.reverse();
        }
    }

    let uv_p2: Vec<remus_math::vec::Point2> = uv_pts
        .iter()
        .map(|&(u, v)| remus_math::vec::Point2::new(u, v))
        .collect();
    let u_min = uv_pts.iter().map(|p| p.0).fold(f64::INFINITY, f64::min) - 1.0;
    let u_max = uv_pts.iter().map(|p| p.0).fold(f64::NEG_INFINITY, f64::max) + 1.0;
    let v_min = uv_pts.iter().map(|p| p.1).fold(f64::INFINITY, f64::min) - 1.0;
    let v_max = uv_pts.iter().map(|p| p.1).fold(f64::NEG_INFINITY, f64::max) + 1.0;
    let mut cdt = remus_math::cdt::Cdt::with_capacity(
        (
            remus_math::vec::Point2::new(u_min, v_min),
            remus_math::vec::Point2::new(u_max, v_max),
        ),
        uv_p2.len() + 4,
    );

    let n_verts = uv_p2.len();
    let cdt_ids: Vec<usize> = match cdt.insert_points_hilbert(&uv_p2) {
        Ok(ids) => ids,
        Err(_) => return Ok(TriangleMeshUV::default()),
    };

    // Insert boundary constraints -- only record successfully inserted ones
    // so remove_exterior doesn't rely on non-existent barriers.
    let mut boundary_segs = Vec::with_capacity(n_verts);
    for i in 0..n_verts {
        let j = (i + 1) % n_verts;
        if cdt.insert_constraint(cdt_ids[i], cdt_ids[j]).is_ok() {
            boundary_segs.push((cdt_ids[i], cdt_ids[j]));
        }
    }

    cdt.remove_exterior(&boundary_segs);

    let tris = cdt.triangles();
    let cdt_verts = cdt.vertices();

    let mut positions = Vec::with_capacity(cdt_verts.len());
    let mut normals_out = Vec::with_capacity(cdt_verts.len());
    let mut uvs = Vec::with_capacity(cdt_verts.len());
    for pt in cdt_verts {
        let u = pt.x();
        let v = pt.y();
        positions.push(cyl.evaluate(u, v));
        let nm = cyl.normal(u, 0.0);
        normals_out.push(nm);
        uvs.push([u, v]);
    }

    // Override boundary vertices with exact 3D positions from topology.
    for (i, &cdt_id) in cdt_ids.iter().enumerate() {
        if cdt_id < positions.len() {
            positions[cdt_id] = positions_3d[i];
        }
    }

    // Build index buffer (standard CCW winding -- reversal handled by caller).
    let mut indices = Vec::with_capacity(tris.len() * 3);
    #[allow(clippy::cast_possible_truncation)]
    for &(a, b, c) in &tris {
        indices.push(a as u32);
        indices.push(b as u32);
        indices.push(c as u32);
    }

    Ok(TriangleMeshUV {
        mesh: TriangleMesh {
            positions,
            normals: normals_out,
            indices,
        },
        uvs,
    })
}

/// Constraint segments of one cylindrical chart, bucketed along `v` so that a
/// point-on-constraint query touches only the segments spanning its row.
struct ConstraintIndex {
    segments: Vec<(remus_math::vec::Point2, remus_math::vec::Point2)>,
    buckets: Vec<Vec<usize>>,
    v_min: f64,
    inv_bucket: f64,
    tol: f64,
}

impl ConstraintIndex {
    fn new(
        segments: Vec<(remus_math::vec::Point2, remus_math::vec::Point2)>,
        v_range: (f64, f64),
        tol: f64,
    ) -> Result<Self, crate::OperationsError> {
        if segments.len() > MAX_CONSTRAINT_INDEX_ENTRIES {
            return Err(crate::OperationsError::InvalidInput {
                reason: format!(
                    "cylindrical face constraint index exceeds the {MAX_CONSTRAINT_INDEX_ENTRIES}-entry work limit"
                ),
            });
        }
        let max_buckets = MAX_CONSTRAINT_INDEX_ENTRIES
            .checked_div(segments.len().max(1))
            .unwrap_or(1)
            .max(1);
        let bucket_count = segments.len().clamp(1, 4096).min(max_buckets);
        let span = (v_range.1 - v_range.0).max(f64::EPSILON);
        #[allow(clippy::cast_precision_loss)]
        let inv_bucket = bucket_count as f64 / span;
        let mut buckets = vec![Vec::new(); bucket_count];
        let last = bucket_count - 1;
        let bucket_of = |v: f64| -> usize {
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let b = ((v - v_range.0) * inv_bucket).floor().max(0.0) as usize;
            b.min(last)
        };
        for (i, &(a, b)) in segments.iter().enumerate() {
            let lo = bucket_of(a.y().min(b.y()) - tol);
            let hi = bucket_of(a.y().max(b.y()) + tol);
            for bucket in &mut buckets[lo..=hi] {
                bucket.push(i);
            }
        }
        Ok(Self {
            segments,
            buckets,
            v_min: v_range.0,
            inv_bucket,
            tol,
        })
    }

    /// Whether `pt` lies within the index tolerance of any segment.
    fn contains(&self, pt: remus_math::vec::Point2) -> bool {
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let b = ((pt.y() - self.v_min) * self.inv_bucket).floor().max(0.0) as usize;
        let Some(bucket) = self.buckets.get(b.min(self.buckets.len() - 1)) else {
            return false;
        };
        let tol = self.tol;
        bucket.iter().any(|&i| {
            let (a, b) = self.segments[i];
            let lo_x = a.x().min(b.x()) - tol;
            let hi_x = a.x().max(b.x()) + tol;
            let lo_y = a.y().min(b.y()) - tol;
            let hi_y = a.y().max(b.y()) + tol;
            if pt.x() < lo_x || pt.x() > hi_x || pt.y() < lo_y || pt.y() > hi_y {
                return false;
            }
            let d = b - a;
            let w = pt - a;
            let len2 = d.dot(d);
            let t = if len2 > 0.0 {
                (w.dot(d) / len2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let closest = a + d * t;
            (pt - closest).length() <= tol
        })
    }
}

/// One pocket outline of a cylindrical chart, its edges bucketed along `v` so
/// that a containment query reads only the edges spanning the point's row.
///
/// [`remus_math::predicates::point_in_polygon`] counts an edge only when its
/// two ends lie on either side of the point's `v`, and every such edge is in
/// the point's bucket: the query sums the same exact `orient2d` signs over
/// the same edges, so it returns the same answer as the scan of the whole
/// outline, which a tall trimmed wall otherwise repeats for every triangle.
struct PocketIndex<'a> {
    polygon: &'a [remus_math::vec::Point2],
    /// Edge `i` runs from vertex `i` to vertex `i + 1` (cyclically). Empty
    /// when the outline is scanned whole.
    buckets: Vec<Vec<usize>>,
    v_min: f64,
    v_max: f64,
    inv_bucket: f64,
}

impl<'a> PocketIndex<'a> {
    fn new(polygon: &'a [remus_math::vec::Point2]) -> Self {
        let scanned = |v_min, v_max| Self {
            polygon,
            buckets: Vec::new(),
            v_min,
            v_max,
            inv_bucket: 0.0,
        };
        let n = polygon.len();
        let (v_min, v_max) = polygon
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                (lo.min(p.y()), hi.max(p.y()))
            });
        if n < 3 || !polygon.iter().all(|p| p.y().is_finite()) {
            return scanned(v_min, v_max);
        }
        // Halve the bucket count until the stored references fit the budget:
        // edges running far along `v` would otherwise be repeated in every
        // bucket they cross.
        let mut bucket_count = n.min(4096);
        loop {
            #[allow(clippy::cast_precision_loss)]
            let inv_bucket = bucket_count as f64 / (v_max - v_min);
            if bucket_count == 1 || !inv_bucket.is_finite() {
                return scanned(v_min, v_max);
            }
            let last = bucket_count - 1;
            let bucket_of = |v: f64| -> usize {
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let b = ((v - v_min) * inv_bucket).floor() as usize;
                b.min(last)
            };
            let span = |i: usize| {
                let (a, b) = (polygon[i].y(), polygon[(i + 1) % n].y());
                (bucket_of(a.min(b)), bucket_of(a.max(b)))
            };
            let entries: usize = (0..n)
                .map(|i| {
                    let (lo, hi) = span(i);
                    hi - lo + 1
                })
                .sum();
            if entries > MAX_CONSTRAINT_INDEX_ENTRIES {
                bucket_count /= 2;
                continue;
            }
            let mut buckets = vec![Vec::new(); bucket_count];
            for i in 0..n {
                let (lo, hi) = span(i);
                for bucket in &mut buckets[lo..=hi] {
                    bucket.push(i);
                }
            }
            return Self {
                polygon,
                buckets,
                v_min,
                v_max,
                inv_bucket,
            };
        }
    }

    /// [`remus_math::predicates::point_in_polygon`] of `point` in the outline.
    fn contains(&self, point: remus_math::vec::Point2) -> bool {
        use remus_math::predicates::orient2d;

        if self.buckets.is_empty() {
            return remus_math::predicates::point_in_polygon(point, self.polygon);
        }
        // No edge has its ends on either side of a row outside the outline's.
        if !(point.y() >= self.v_min && point.y() <= self.v_max) {
            return false;
        }
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let bucket = (((point.y() - self.v_min) * self.inv_bucket).floor() as usize)
            .min(self.buckets.len() - 1);
        let n = self.polygon.len();
        let mut winding = 0_i32;
        for &i in &self.buckets[bucket] {
            let (vi, vj) = (self.polygon[i], self.polygon[(i + 1) % n]);
            if vi.y() <= point.y() {
                if vj.y() > point.y() && orient2d(vi, vj, point) > 0.0 {
                    winding += 1;
                }
            } else if vj.y() <= point.y() && orient2d(vi, vj, point) < 0.0 {
                winding -= 1;
            }
        }
        winding != 0
    }
}

/// Sample one cylindrical face wire into exact 3D boundary positions and a
/// continuous UV loop.
fn sample_cylinder_wire(
    topo: &Topology,
    wire: &remus_topology::wire::Wire,
    cyl: &dyn remus_math::traits::ParametricSurface,
    deflection: f64,
    angular_tol: f64,
    edge_points: Option<&DetHashMap<usize, Vec<Point3>>>,
) -> Result<CylinderLoop, crate::OperationsError> {
    let tol_dup = remus_math::tolerance::Tolerance::default().linear;
    let mut positions = Vec::new();
    let mut uvs: Vec<CylinderUv> = Vec::new();

    for oe in wire.edges() {
        let edge = topo.edge(oe.edge())?;
        let pts = if let Some(points) = edge_points.and_then(|pool| pool.get(&oe.edge().index())) {
            points.clone()
        } else {
            super::edge_sampling::sample_edge(topo, edge, deflection, angular_tol, false)?
        };
        let ordered: Vec<Point3> = if oe.is_forward() {
            pts
        } else {
            pts.into_iter().rev().collect()
        };
        for pos in ordered {
            if positions
                .last()
                .is_some_and(|last: &Point3| (*last - pos).length() < tol_dup)
            {
                continue;
            }
            let (mut u, v) = cyl.project_point(pos);
            if let Some(&(prev_u, _)) = uvs.last() {
                let shifts = ((u - prev_u) / std::f64::consts::TAU + 0.5).floor();
                u -= shifts * std::f64::consts::TAU;
            }
            positions.push(pos);
            uvs.push((u, v));
        }
    }

    if positions.len() > 2
        && let (Some(&first), Some(&last)) = (positions.first(), positions.last())
        && (first - last).length() < tol_dup
    {
        positions.pop();
        uvs.pop();
    }

    Ok((positions, uvs))
}

/// Clip a cylindrical UV polygon to one side of a vertical chart boundary.
/// Intersections are evaluated on the analytic surface so both periodic copies
/// of a seam crossing retain the same exact 3D position.
fn clip_cylinder_pocket(
    samples: &[CylinderSample],
    boundary_u: f64,
    keep_greater: bool,
    cyl: &dyn remus_math::traits::ParametricSurface,
) -> Vec<CylinderSample> {
    let Some(&last) = samples.last() else {
        return Vec::new();
    };
    let mut previous = last;
    let mut previous_inside = if keep_greater {
        previous.1.0 >= boundary_u
    } else {
        previous.1.0 <= boundary_u
    };
    let mut clipped = Vec::new();

    for &current in samples {
        let current_inside = if keep_greater {
            current.1.0 >= boundary_u
        } else {
            current.1.0 <= boundary_u
        };
        if current_inside != previous_inside {
            let t = (boundary_u - previous.1.0) / (current.1.0 - previous.1.0);
            let v = (current.1.1 - previous.1.1).mul_add(t, previous.1.1);
            clipped.push((cyl.evaluate(boundary_u, v), (boundary_u, v)));
        }
        if current_inside {
            clipped.push(current);
        }
        previous = current;
        previous_inside = current_inside;
    }

    let tol_dup = remus_math::tolerance::Tolerance::default().linear;
    clipped.dedup_by(|a, b| {
        if (a.0 - b.0).length() >= tol_dup {
            return false;
        }
        // Keep the chart intersection when a fitted boundary sample is within
        // tolerance: retaining its off-seam UV leaves a slit in the pocket.
        if (a.1.0 - boundary_u).abs() < (b.1.0 - boundary_u).abs() {
            *b = *a;
        }
        true
    });
    if clipped.len() > 2
        && let (Some(first), Some(last)) = (clipped.first(), clipped.last())
        && (first.0 - last.0).length() < tol_dup
    {
        if (last.1.0 - boundary_u).abs() < (first.1.0 - boundary_u).abs() {
            clipped[0] = *last;
        }
        clipped.pop();
    }
    clipped
}

/// Copy a contractible inner loop into the outer cylinder chart. If it crosses
/// the periodic seam, clipping two adjacent copies produces the two pocket
/// polygons that meet at that seam instead of one polygon outside the chart.
fn cylinder_pocket_pieces(
    positions: &[Point3],
    uvs: &[CylinderUv],
    outer_u: (f64, f64),
    cyl: &dyn remus_math::traits::ParametricSurface,
) -> Vec<CylinderLoop> {
    if uvs.len() < 3 {
        return Vec::new();
    }
    let (inner_min, inner_max) = uvs
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &(u, _)| {
            (lo.min(u), hi.max(u))
        });
    let outer_mid = 0.5 * (outer_u.0 + outer_u.1);
    let inner_mid = 0.5 * (inner_min + inner_max);
    let base_turn = ((outer_mid - inner_mid) / std::f64::consts::TAU).round();
    let mut pieces = Vec::new();

    for turn in [base_turn - 1.0, base_turn, base_turn + 1.0] {
        let shift = turn * std::f64::consts::TAU;
        if inner_max + shift < outer_u.0 || inner_min + shift > outer_u.1 {
            continue;
        }
        let shifted: Vec<CylinderSample> = positions
            .iter()
            .copied()
            .zip(uvs.iter().copied())
            .map(|(position, (u, v))| (position, (u + shift, v)))
            .collect();
        let clipped = clip_cylinder_pocket(&shifted, outer_u.0, true, cyl);
        let clipped = clip_cylinder_pocket(&clipped, outer_u.1, false, cyl);
        if clipped.len() < 3 {
            continue;
        }
        let signed_area = (0..clipped.len())
            .map(|i| {
                let a = clipped[i].1;
                let b = clipped[(i + 1) % clipped.len()].1;
                a.0 * b.1 - b.0 * a.1
            })
            .sum::<f64>();
        if signed_area.abs() <= f64::EPSILON {
            continue;
        }
        pieces.push(clipped.into_iter().unzip());
    }
    pieces
}

/// Signed shortest-step winding around the cylinder's periodic coordinate.
fn cylinder_loop_winding(uvs: &[CylinderUv]) -> f64 {
    let tau = std::f64::consts::TAU;
    (0..uvs.len())
        .map(|i| {
            let delta = uvs[(i + 1) % uvs.len()].0 - uvs[i].0;
            delta - tau * ((delta + std::f64::consts::PI) / tau).floor()
        })
        .sum()
}

/// Return the `v` crossings of a positive-u, period-wrapping constraint at
/// `u`, including its periodic closing segment.
fn cylinder_band_crossings(uvs: &[CylinderUv], range: (usize, usize), u: f64) -> Vec<f64> {
    let points = &uvs[range.0..range.1];
    let Some(&(u0, _)) = points.first() else {
        return Vec::new();
    };
    let tau = std::f64::consts::TAU;
    let uq = u0 + (u - u0).rem_euclid(tau);

    let mut crossings = Vec::new();
    for i in 0..points.len() {
        let a = points[i];
        let b = if i + 1 < points.len() {
            points[i + 1]
        } else {
            (points[0].0 + tau, points[0].1)
        };
        if uq < a.0 || uq >= b.0 || b.0 <= a.0 {
            continue;
        }
        let t = (uq - a.0) / (b.0 - a.0);
        crossings.push((b.1 - a.1).mul_add(t, a.1));
    }
    crossings
}

/// Count crossings of a period-wrapping constraint above a UV point. An odd
/// total across all wrapping loops identifies a removed band.
fn cylinder_band_strands_above(uvs: &[CylinderUv], range: (usize, usize), u: f64, v: f64) -> usize {
    cylinder_band_crossings(uvs, range, u)
        .into_iter()
        .filter(|&crossing_v| crossing_v > v)
        .count()
}

/// Certify the complete native rim before replacing a doubled apex seam.
/// Sampled endpoint coverage cannot distinguish a full rim from backtracking
/// arcs, and a compatibility wire's closed flag does not prove connectivity.
fn is_closed_full_turn_circle_rim(
    topo: &Topology,
    uses: &[remus_topology::wire::OrientedEdge],
) -> Result<bool, crate::OperationsError> {
    use remus_topology::edge::EdgeCurve;
    let Some(first) = uses.first() else {
        return Ok(false);
    };
    let EdgeCurve::Circle(reference) = topo.edge(first.edge())?.curve() else {
        return Ok(false);
    };
    let mut turn = 0.0_f64;
    let mut direction = 0.0_f64;
    let tol = remus_math::tolerance::Tolerance::default().linear;
    for (i, oriented) in uses.iter().enumerate() {
        let edge = topo.edge(oriented.edge())?;
        let next = uses[(i + 1) % uses.len()];
        if oriented.oriented_end(edge) != next.oriented_start(topo.edge(next.edge())?) {
            return Ok(false);
        }
        let EdgeCurve::Circle(circle) = edge.curve() else {
            return Ok(false);
        };
        // Split native rims share their carrier, up to the rounding a boolean
        // that rebuilds an arc can leave in its centre and radius (B275: an
        // r2 rim split by a box carried arcs of radius 2.0000000000000004,
        // which kept the doubled seam in the chart and opened the mesh).
        // Other parameter frames keep the established path rather than
        // inferring a phase from samples.
        if (circle.center() - reference.center()).length() > tol
            || (circle.radius() - reference.radius()).abs() > tol
            || circle.u_axis() != reference.u_axis()
            || circle.v_axis() != reference.v_axis()
        {
            return Ok(false);
        }
        let Ok((a, b)) = edge.strict_domain() else {
            return Ok(false);
        };
        for (parameter, vertex) in [(a, edge.start()), (b, edge.end())] {
            let residual = (circle.evaluate(parameter) - topo.vertex(vertex)?.point()).length();
            if !residual.is_finite() || residual > tol {
                return Ok(false);
            }
        }
        let delta = (b - a) * if oriented.is_forward() { 1.0 } else { -1.0 };
        if !delta.is_finite() || delta == 0.0 || direction * delta < 0.0 {
            return Ok(false);
        }
        direction = delta;
        turn += delta;
    }
    Ok((turn.abs() - std::f64::consts::TAU).abs() <= 1e-10)
}

/// Collect support points only for the part of the chart that will be meshed.
/// An unconstrained diagonal cannot cross a wire, so its midpoint determines
/// which side it lies on even when an endpoint is on the saddle itself.
fn saddle_support(
    cdt: &remus_math::cdt::Cdt,
    saddle: &[bool],
    constraints: &ConstraintIndex,
    max_arc: f64,
    remaining: usize,
    retained: impl Fn(remus_math::vec::Point2) -> bool,
) -> Result<Vec<remus_math::vec::Point2>, crate::OperationsError> {
    use remus_math::vec::Point2;
    let mut support = Vec::new();
    // One bounded pass. Each interior edge occurs in both directions.
    for (a, b, c) in cdt.triangles() {
        for (i, j) in [(a, b), (b, c), (c, a)] {
            if i >= j || !(saddle[i] || saddle[j]) {
                continue;
            }
            let (p, q) = (cdt.vertices()[i], cdt.vertices()[j]);
            if (p.x() - q.x()).abs() > max_arc && !cdt.constraint_edges().contains(&(i, j)) {
                let mid = Point2::new(p.x().midpoint(q.x()), p.y().midpoint(q.y()));
                if !constraints.contains(mid) && retained(mid) {
                    if support.len() == remaining {
                        return Err(crate::OperationsError::InvalidInput {
                            reason: format!(
                                "cylindrical face tessellation grid exceeds the {MAX_CYLINDER_GRID_POINTS}-point work limit"
                            ),
                        });
                    }
                    support.push(mid);
                }
            }
        }
    }
    Ok(support)
}

/// Tessellate a cylindrical or conical face with inner wires in its unwrapped
/// UV chart. All wire polylines become CDT constraints; inner-loop cells are
/// then removed before the vertices are mapped back to the analytic surface.
///
/// `apex` names a cone's singular point `(v_apex, point)`. A pointed cone
/// whose outer wire is one closed rim and nothing else (no seam line, no
/// second rim) projects to a zero-area line at constant `v`, which bounds
/// nothing; with `apex` given, the chart's missing boundary (seam down to
/// the apex, the apex row, seam back up) is synthesized so the CDT has a
/// domain, and the apex row is collapsed to one vertex afterwards. Both
/// seam sides evaluate to identical 3D points, so they weld by position.
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
pub(super) fn tessellate_revolved_with_holes(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    cyl: &dyn remus_math::traits::ParametricSurface,
    radius: f64,
    deflection: f64,
    angular_tol: f64,
    edge_points: Option<&DetHashMap<usize, Vec<Point3>>>,
    apex: Option<(f64, Point3)>,
) -> Result<TriangleMeshUV, crate::OperationsError> {
    use remus_math::cdt::Cdt;
    use remus_math::vec::Point2;

    let full_outer_wire = topo.wire(face_data.outer_wire())?;
    // Only a doubled use of the same edge is a removable chart seam. Two
    // distinct generator edges can bound a partial cone and must remain.
    let rim_only;
    let outer_wire = if let Some((_, apex_point)) = apex {
        let tol = remus_math::tolerance::Tolerance::default().linear;
        let boundary = full_outer_wire.edges();
        let mut use_counts = DetHashMap::default();
        for oriented in boundary {
            *use_counts.entry(oriented.edge()).or_insert(0_usize) += 1;
        }
        let mut omit = vec![false; boundary.len()];
        for (i, &outgoing) in boundary.iter().enumerate() {
            let j = (i + 1) % boundary.len();
            let incoming = boundary[j];
            if outgoing.edge() != incoming.edge()
                || outgoing.is_forward() == incoming.is_forward()
                || use_counts.get(&outgoing.edge()) != Some(&2)
            {
                continue;
            }
            let edge = topo.edge(outgoing.edge())?;
            if matches!(edge.curve(), remus_topology::edge::EdgeCurve::Line)
                && (topo.vertex(outgoing.oriented_end(edge))?.point() - apex_point).length() <= tol
            {
                omit[i] = true;
                omit[j] = true;
            }
        }
        let kept: Vec<_> = boundary
            .iter()
            .zip(omit)
            .filter_map(|(&oriented, omit)| (!omit).then_some(oriented))
            .collect();
        if kept.len() == boundary.len() || !is_closed_full_turn_circle_rim(topo, &kept)? {
            full_outer_wire
        } else {
            rim_only = remus_topology::wire::Wire::new(kept, true)?;
            &rim_only
        }
    } else {
        full_outer_wire
    };
    let (mut all_positions, mut outer_uvs) =
        sample_cylinder_wire(topo, outer_wire, cyl, deflection, angular_tol, edge_points)?;
    if outer_uvs.len() < 3 {
        return Ok(TriangleMeshUV::default());
    }

    // A single-rim outer wire (all samples at one `v`) only bounds a chart
    // when the face closes on a cone apex; synthesize that boundary.
    let v_span = |uvs: &[CylinderUv]| {
        uvs.iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &(_, v)| {
                (lo.min(v), hi.max(v))
            })
    };
    let is_single_rim = |(lo, hi): (f64, f64)| hi - lo <= 1e-9 * (hi.abs() + lo.abs() + 1.0);
    let mut rim_v = v_span(&outer_uvs);
    if !std::ptr::eq(outer_wire, full_outer_wire) && !is_single_rim(rim_v) {
        // The rim check accepts arcs whose carriers agree within the linear
        // tolerance; one that sits off the others along the axis can still
        // spread the rim over more `v` than the apex synthesis below admits.
        // Without the synthesized apex the dropped seam leaves the chart
        // unbounded towards the tip, so keep the face's own outer wire.
        (all_positions, outer_uvs) = sample_cylinder_wire(
            topo,
            full_outer_wire,
            cyl,
            deflection,
            angular_tol,
            edge_points,
        )?;
        if outer_uvs.len() < 3 {
            return Ok(TriangleMeshUV::default());
        }
        rim_v = v_span(&outer_uvs);
    }
    let single_rim = is_single_rim(rim_v);
    let mut collapse_apex_v: Option<f64> = None;
    let mut outer_u = outer_uvs
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &(u, _)| {
            (lo.min(u), hi.max(u))
        });
    if single_rim {
        let Some((v_apex, apex_point)) = apex else {
            return Ok(TriangleMeshUV::default());
        };
        let v_rim = f64::midpoint(rim_v.0, rim_v.1);
        if (v_rim - v_apex).abs() <= 1e-9 * (v_rim.abs() + 1.0) {
            return Ok(TriangleMeshUV::default());
        }
        let u_first = outer_uvs[0].0;
        let dir: f64 = if outer_uvs[outer_uvs.len() - 1].0 >= u_first {
            1.0
        } else {
            -1.0
        };
        let seam_u = dir.mul_add(std::f64::consts::TAU, u_first);
        outer_u = (u_first.min(seam_u), u_first.max(seam_u));
        let nu = segments_for_chord_deviation_a(
            radius,
            std::f64::consts::TAU,
            deflection,
            angular_tol,
            false,
        )
        .saturating_add(1);
        let physical_u_step = radius * std::f64::consts::TAU / nu as f64;
        let nv = cylinder_grid_rows(
            physical_u_step,
            (v_rim - v_apex).abs(),
            nu.saturating_sub(1),
        )?;
        let push = |u: f64, v: f64, all_positions: &mut Vec<Point3>, uvs: &mut Vec<CylinderUv>| {
            all_positions.push(cyl.evaluate(u, v));
            uvs.push((u, v));
        };
        // Close the rim's full turn on the far seam, walk that seam down to
        // the apex, cross the apex row back to the first sample's column, and
        // climb the near seam to the rim again (the polygon closes on
        // `outer_uvs[0]` itself).
        push(seam_u, v_rim, &mut all_positions, &mut outer_uvs);
        for k in (1..nv).rev() {
            #[allow(clippy::cast_precision_loss)]
            let v = (v_rim - v_apex).mul_add(k as f64 / nv as f64, v_apex);
            push(seam_u, v, &mut all_positions, &mut outer_uvs);
        }
        for j in 0..=nu {
            #[allow(clippy::cast_precision_loss)]
            let u = (u_first - seam_u).mul_add(j as f64 / nu as f64, seam_u);
            all_positions.push(apex_point);
            outer_uvs.push((u, v_apex));
        }
        for k in 1..nv {
            #[allow(clippy::cast_precision_loss)]
            let v = (v_rim - v_apex).mul_add(k as f64 / nv as f64, v_apex);
            push(u_first, v, &mut all_positions, &mut outer_uvs);
        }
        collapse_apex_v = Some(v_apex);
    }

    let outer_count = outer_uvs.len();
    let mut all_uvs = outer_uvs;
    let mut pocket_ranges = Vec::new();
    let mut section_pockets = Vec::new();
    let mut band_ranges = Vec::new();

    for &wire_id in face_data.inner_wires() {
        let wire = topo.wire(wire_id)?;
        let (mut positions, mut uvs) =
            sample_cylinder_wire(topo, wire, cyl, deflection, angular_tol, edge_points)?;
        let winding = cylinder_loop_winding(&uvs);
        let wraps = winding.abs() >= std::f64::consts::TAU - 1e-6;
        if wraps {
            if winding < 0.0 {
                positions.reverse();
                uvs.reverse();
            }
            let mut samples: Vec<CylinderSample> = positions
                .into_iter()
                .zip(uvs)
                .map(|(position, (u, v))| {
                    let u = outer_u.0 + (u - outer_u.0).rem_euclid(std::f64::consts::TAU);
                    (position, (u, v))
                })
                .collect();
            samples.compact_sort_by(|a, b| a.1.0.total_cmp(&b.1.0));
            (positions, uvs) = samples.into_iter().unzip();
            if let (Some(&(first_u, first_v)), Some(&(last_u, last_v))) = (uvs.first(), uvs.last())
            {
                let period = std::f64::consts::TAU;
                let gap = first_u + period - last_u;
                if gap > 1e-12 {
                    let t = (outer_u.1 - last_u) / gap;
                    let seam_v = (first_v - last_v).mul_add(t, last_v);
                    let seam_position = cyl.evaluate(outer_u.0, seam_v);
                    positions.insert(0, seam_position);
                    uvs.insert(0, (outer_u.0, seam_v));
                    positions.push(seam_position);
                    uvs.push((outer_u.1, seam_v));
                }
            }
            let start = all_uvs.len();
            all_positions.extend(positions);
            all_uvs.extend(uvs);
            band_ranges.push((start, all_uvs.len()));
        } else {
            let section = matches!(
                face_data.surface(),
                remus_topology::face::FaceSurface::Cylinder(_)
            ) && wire.edges().iter().any(|oe| {
                topo.edge(oe.edge()).is_ok_and(|edge| {
                    matches!(
                        edge.curve(),
                        remus_topology::edge::EdgeCurve::PerpendicularCylinderSection(_)
                    )
                })
            });
            for (positions, uvs) in cylinder_pocket_pieces(&positions, &uvs, outer_u, cyl) {
                let start = all_uvs.len();
                all_positions.extend(positions);
                all_uvs.extend(uvs);
                pocket_ranges.push((start, all_uvs.len()));
                if section {
                    section_pockets.push(start..all_uvs.len());
                }
            }
        }
    }

    let outer_v = all_uvs[..outer_count]
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &(_, v)| {
            (lo.min(v), hi.max(v))
        });
    let nu = segments_for_chord_deviation_a(
        radius,
        outer_u.1 - outer_u.0,
        deflection,
        angular_tol,
        false,
    )
    // A drilled wall mixes positive shaft faces with subtractive bore faces.
    // One extra angular column keeps the aggregate signed-volume error below
    // the error of the limiting inscribed polygon without changing the caller's
    // deflection or angular tolerance.
    .saturating_add(1);
    // Interior seeds and grid points are collected first and admitted below
    // only when they stay clear of every wire constraint.
    let mut interior_uvs: Vec<CylinderUv> = Vec::new();
    for iu in 0..=nu {
        #[allow(clippy::cast_precision_loss)]
        let u = (outer_u.1 - outer_u.0).mul_add(iu as f64 / nu as f64, outer_u.0);
        let mut crossings = vec![outer_v.0, outer_v.1];
        for &range in &band_ranges {
            crossings.extend(cylinder_band_crossings(&all_uvs, range, u));
        }
        crossings.compact_sort_by(f64::total_cmp);
        crossings.dedup_by(|a, b| (*a - *b).abs() < 1e-10);
        for limits in crossings.windows(2) {
            let v = f64::midpoint(limits[0], limits[1]);
            let kept = band_ranges
                .iter()
                .map(|&range| cylinder_band_strands_above(&all_uvs, range, u, v))
                .sum::<usize>()
                .is_multiple_of(2);
            if kept {
                interior_uvs.push((u, v));
            }
        }
    }

    // The crossing midpoints above guarantee that every retained vertical
    // strip has a CDT seed, but they do not control triangle width in `u`.
    // On a tall drilled cylinder, Delaunay can otherwise connect a hole rim to
    // a midpoint several angular columns away. Those long chords still form a
    // closed, consistently oriented shell, but flatten the analytic wall far
    // beyond the requested deflection and materially understate mesh/STL
    // volume. Add a regular developed-surface grid whose cells are roughly
    // square in physical units (`radius * du` by `dv`). Points inside removed
    // pockets or bands are harmless: the pocket-parity and band predicates
    // below remove their triangles.
    let physical_u_step = radius * (outer_u.1 - outer_u.0) / nu as f64;
    let nv = cylinder_grid_rows(physical_u_step, outer_v.1 - outer_v.0, nu.saturating_sub(1))?;
    for iu in 1..nu {
        #[allow(clippy::cast_precision_loss)]
        let u = (outer_u.1 - outer_u.0).mul_add(iu as f64 / nu as f64, outer_u.0);
        for iv in 1..nv {
            #[allow(clippy::cast_precision_loss)]
            let v = (outer_v.1 - outer_v.0).mul_add(iv as f64 / nv as f64, outer_v.0);
            interior_uvs.push((u, v));
        }
    }

    // An interior point that lands ON a wire constraint is not harmless: the
    // CDT recovers the constraint through it, so the rim polyline gains a
    // vertex the shared edge pool never sampled and the neighbouring face
    // cannot close against it (B47: a box pocket straddling the wall's
    // mid-height puts the column seeds exactly on its bottom arc). Drop such
    // points; the surrounding rows and columns still seed every strip.
    let constraint_segments = {
        let mut segments: Vec<(Point2, Point2)> = Vec::new();
        let chart = |&(u, v): &CylinderUv| Point2::new(radius * u, v);
        let mut push_loop = |start: usize, end: usize| {
            let count = end - start;
            for i in 0..count {
                let a = chart(&all_uvs[start + i]);
                let b = chart(&all_uvs[start + (i + 1) % count]);
                segments.push((a, b));
            }
        };
        push_loop(0, outer_count);
        for &(start, end) in &pocket_ranges {
            push_loop(start, end);
        }
        for &(start, end) in &band_ranges {
            for i in start..end.saturating_sub(1) {
                segments.push((chart(&all_uvs[i]), chart(&all_uvs[i + 1])));
            }
        }
        segments
    };
    let on_tol = 1e-9 * radius.mul_add(std::f64::consts::TAU, outer_v.1 - outer_v.0);
    let constraints = ConstraintIndex::new(constraint_segments, outer_v, on_tol)?;
    for (u, v) in interior_uvs {
        if constraints.contains(Point2::new(radius * u, v)) {
            continue;
        }
        all_positions.push(cyl.evaluate(u, v));
        all_uvs.push((u, v));
    }

    let pts2d: Vec<Point2> = all_uvs
        .iter()
        .map(|&(u, v)| Point2::new(radius * u, v))
        .collect();
    let mut cdt = Cdt::with_capacity(compute_cdt_bounds(&pts2d), pts2d.len());
    let cdt_indices = cdt
        .insert_points_hilbert(&pts2d)
        .map_err(crate::OperationsError::Math)?;

    let mut add_loop_constraints = |start: usize, end: usize| {
        let count = end - start;
        for i in 0..count {
            let a = cdt_indices[start + i];
            let b = cdt_indices[start + (i + 1) % count];
            if a != b {
                cdt.insert_constraint(a, b)
                    .map_err(crate::OperationsError::Math)?;
            }
        }
        Ok::<(), crate::OperationsError>(())
    };
    add_loop_constraints(0, outer_count)?;
    for &(start, end) in &pocket_ranges {
        add_loop_constraints(start, end)?;
    }
    for &(start, end) in &band_ranges {
        for i in start..end.saturating_sub(1) {
            let a = cdt_indices[i];
            let b = cdt_indices[i + 1];
            if a != b {
                cdt.insert_constraint(a, b)
                    .map_err(crate::OperationsError::Math)?;
            }
        }
    }
    let pockets: Vec<PocketIndex> = pocket_ranges
        .iter()
        .map(|&(start, end)| PocketIndex::new(&pts2d[start..end]))
        .collect();
    let retained = |u: f64, v: f64| {
        let centroid = Point2::new(radius * u, v);
        let pocket_depth = pockets
            .iter()
            .filter(|pocket| pocket.contains(centroid))
            .count();
        pocket_depth.is_multiple_of(2)
            && band_ranges
                .iter()
                .map(|&range| cylinder_band_strands_above(&all_uvs, range, u, v))
                .sum::<usize>()
                .is_multiple_of(2)
    };
    // A saddle sample between grid rows can connect diagonally to a
    // column more than one chord away. Split only overlong, unconstrained
    // edges incident to the pocket, in the developed chart. Keep the
    // shared wire untouched, including constraints split during recovery.
    if !section_pockets.is_empty() {
        let mut saddle = vec![false; cdt.vertices().len()];
        for range in section_pockets {
            for &id in &cdt_indices[range] {
                saddle[id] = true;
            }
        }
        // Chart x is arc length. Invert sag = 2r sin²(arc / 4r)
        // without subtracting two nearly equal lengths at fine tolerances.
        let max_arc = 4.0 * radius * (0.5 * deflection / radius).min(0.5).sqrt().asin();
        let remaining = MAX_CYLINDER_GRID_POINTS.saturating_sub((nu - 1) * (nv - 1));
        let support = saddle_support(&cdt, &saddle, &constraints, max_arc, remaining, |mid| {
            retained(mid.x() / radius, mid.y())
        })?;
        cdt.insert_points_hilbert(&support)
            .map_err(crate::OperationsError::Math)?;
    }
    let outer_constraints: Vec<(usize, usize)> = (0..outer_count)
        .filter_map(|i| {
            let a = cdt_indices[i];
            let b = cdt_indices[(i + 1) % outer_count];
            (a != b).then_some((a, b))
        })
        .collect();
    cdt.remove_exterior(&outer_constraints);

    let triangles: Vec<(usize, usize, usize)> = cdt
        .triangles()
        .into_iter()
        .filter(|&(a, b, c)| {
            let pa = cdt.vertices()[a];
            let pb = cdt.vertices()[b];
            let pc = cdt.vertices()[c];
            let u = (pa.x() + pb.x() + pc.x()) / (3.0 * radius);
            let v = (pa.y() + pb.y() + pc.y()) / 3.0;
            retained(u, v)
        })
        .collect();
    let cdt_vertices = cdt.vertices();
    let mut positions = Vec::with_capacity(cdt_vertices.len());
    let mut normals = Vec::with_capacity(cdt_vertices.len());
    let mut uvs = Vec::with_capacity(cdt_vertices.len());
    for uv in cdt_vertices {
        let u = uv.x() / radius;
        positions.push(cyl.evaluate(u, uv.y()));
        normals.push(cyl.normal(u, uv.y()));
        uvs.push([u, uv.y()]);
    }
    for (i, &cdt_id) in cdt_indices.iter().enumerate() {
        positions[cdt_id] = all_positions[i];
    }

    let mut indices = Vec::with_capacity(triangles.len() * 3);
    #[allow(clippy::cast_possible_truncation)]
    for (a, b, c) in triangles {
        indices.extend_from_slice(&[a as u32, b as u32, c as u32]);
    }

    if let Some(v_apex) = collapse_apex_v {
        // Every chart vertex on the apex row is the same 3D point. Fold them
        // onto one vertex, drop the triangles that spanned the row (they
        // collapse to zero area), and compact the arrays.
        let v_tol = 1e-9 * (v_apex.abs() + (rim_v.1 - v_apex).abs() + 1.0);
        let apex_rep = cdt_vertices
            .iter()
            .position(|uv| (uv.y() - v_apex).abs() <= v_tol);
        if let Some(rep) = apex_rep {
            let mut remap: Vec<u32> = (0..positions.len() as u32).collect();
            for (i, uv) in cdt_vertices.iter().enumerate() {
                if (uv.y() - v_apex).abs() <= v_tol {
                    remap[i] = rep as u32;
                }
            }
            let mut kept: Vec<u32> = Vec::with_capacity(indices.len());
            for tri in indices.chunks_exact(3) {
                let (a, b, c) = (
                    remap[tri[0] as usize],
                    remap[tri[1] as usize],
                    remap[tri[2] as usize],
                );
                if a != b && b != c && a != c {
                    kept.extend_from_slice(&[a, b, c]);
                }
            }
            let mut used = vec![u32::MAX; positions.len()];
            let mut new_positions = Vec::new();
            let mut new_normals = Vec::new();
            let mut new_uvs = Vec::new();
            for idx in &mut kept {
                let old = *idx as usize;
                if used[old] == u32::MAX {
                    used[old] = new_positions.len() as u32;
                    new_positions.push(positions[old]);
                    new_normals.push(normals[old]);
                    new_uvs.push(uvs[old]);
                }
                *idx = used[old];
            }
            positions = new_positions;
            normals = new_normals;
            uvs = new_uvs;
            indices = kept;
        }
    }

    Ok(TriangleMeshUV {
        mesh: TriangleMesh {
            positions,
            normals,
            indices,
        },
        uvs,
    })
}

/// An analytic surface that [`tessellate_analytic`] samples from per-column
/// `u.sin_cos()` and per-row `v.sin_cos()` tables.
pub(super) trait AnalyticGridSurface {
    /// `(evaluate(u, v), normal(u, v))` from `trig_u = u.sin_cos()` and
    /// `trig_v = v.sin_cos()`, bit-identical to the two per-point calls.
    /// Surfaces whose formulas use `v` linearly ignore `trig_v`.
    fn grid_point_normal(&self, trig_u: (f64, f64), v: f64, trig_v: (f64, f64)) -> (Point3, Vec3);
}

impl AnalyticGridSurface for CylindricalSurface {
    #[inline]
    fn grid_point_normal(
        &self,
        (sin_u, cos_u): (f64, f64),
        v: f64,
        _trig_v: (f64, f64),
    ) -> (Point3, Vec3) {
        self.point_and_normal_trig(sin_u, cos_u, v)
    }
}

impl AnalyticGridSurface for ConicalSurface {
    #[inline]
    fn grid_point_normal(
        &self,
        (sin_u, cos_u): (f64, f64),
        v: f64,
        _trig_v: (f64, f64),
    ) -> (Point3, Vec3) {
        self.point_and_normal_trig(sin_u, cos_u, v)
    }
}

impl AnalyticGridSurface for SphericalSurface {
    #[inline]
    fn grid_point_normal(
        &self,
        (sin_u, cos_u): (f64, f64),
        _v: f64,
        (sin_v, cos_v): (f64, f64),
    ) -> (Point3, Vec3) {
        self.point_and_normal_trig(sin_u, cos_u, sin_v, cos_v)
    }
}

impl AnalyticGridSurface for ToroidalSurface {
    #[inline]
    fn grid_point_normal(
        &self,
        (sin_u, cos_u): (f64, f64),
        _v: f64,
        (sin_v, cos_v): (f64, f64),
    ) -> (Point3, Vec3) {
        self.point_and_normal_trig(sin_u, cos_u, sin_v, cos_v)
    }
}

thread_local! {
    /// The triangles a face's mesh may still take on this thread, while a
    /// caller holds an allowance ([`with_triangle_allowance`]), and whether a
    /// mesh was declined for it.
    static TRIANGLE_ALLOWANCE: std::cell::Cell<Option<(usize, bool)>> =
        const { std::cell::Cell::new(None) };
}

/// Restores the allowance held before [`with_triangle_allowance`] on any exit.
struct TriangleAllowanceScope(Option<(usize, bool)>);

impl Drop for TriangleAllowanceScope {
    fn drop(&mut self) {
        TRIANGLE_ALLOWANCE.set(self.0);
    }
}

/// Run `mesh` holding `allowance` triangles for the meshes it makes whose size
/// is known before they are made: the analytic grids every cylinder, cone,
/// sphere and torus band is meshed into ([`tessellate_analytic`]), exactly,
/// and the triangulations of planar faces ([`tessellate_planar`]), as many as
/// a simple outline of their samples (and simple holes in it) takes. One that
/// would take them past it is declined, with an error, before it is made, and
/// the second value says one was. A planar outline that is not simple, which
/// the triangulation may cut with vertices of its own, is charged what it took
/// once made, and declined then if that passes the allowance. Meshes made
/// otherwise (NURBS patches, chart triangulations of curved faces) are not held
/// to it: their size is known only once they are made. Outside a scope nothing
/// is held, and every mesh is made as without one.
pub fn with_triangle_allowance<T>(allowance: usize, mesh: impl FnOnce() -> T) -> (T, bool) {
    let scope = TriangleAllowanceScope(TRIANGLE_ALLOWANCE.replace(Some((allowance, false))));
    let result = mesh();
    let declined = TRIANGLE_ALLOWANCE
        .get()
        .is_some_and(|(_, declined)| declined);
    drop(scope);
    (result, declined)
}

/// Take `triangles` from the allowance held on this thread, if any: `false`
/// (and the allowance marked declined) when they do not fit.
fn take_triangle_allowance(triangles: usize) -> bool {
    match TRIANGLE_ALLOWANCE.get() {
        None => true,
        Some((left, declined)) if triangles <= left => {
            TRIANGLE_ALLOWANCE.set(Some((left - triangles, declined)));
            true
        }
        Some((left, _)) => {
            TRIANGLE_ALLOWANCE.set(Some((left, true)));
            false
        }
    }
}

/// Settle a reservation of `reserved` triangles once `made` are: return what
/// was not taken, or take the excess (`false` when it does not fit).
fn settle_triangle_allowance(reserved: usize, made: usize) -> bool {
    if made <= reserved {
        if let Some((left, declined)) = TRIANGLE_ALLOWANCE.get() {
            TRIANGLE_ALLOWANCE.set(Some((left + (reserved - made), declined)));
        }
        true
    } else {
        take_triangle_allowance(made - reserved)
    }
}

/// The error a mesh past the caller's triangle allowance is declined with.
fn past_triangle_allowance(what: &str, triangles: usize) -> crate::OperationsError {
    crate::OperationsError::InvalidInput {
        reason: format!("{what} of {triangles} triangles exceeds the caller's triangle allowance"),
    }
}

/// Mesh the `(nu + 1) × (nv + 1)` iso-parametric grid of an analytic surface
/// over `u_range × v_range`.
///
/// Every column shares one `u` and every row one `v`, so their sines and
/// cosines are computed once per column and once per row rather than twice
/// per vertex (once each in `evaluate` and `normal`). A column's `u` is the
/// same expression of its index in every row, so each vertex receives
/// exactly the values the per-vertex calls computed, and
/// [`AnalyticGridSurface::grid_point_normal`] runs their arithmetic: the mesh
/// is bit-identical to sampling `evaluate`/`normal` per vertex.
#[allow(
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::too_many_lines
)]
pub(super) fn tessellate_analytic(
    surface: &impl AnalyticGridSurface,
    u_range: (f64, f64),
    v_range: (f64, f64),
    nu: usize,
    nv: usize,
    kind: AnalyticKind,
) -> Result<TriangleMeshUV, crate::OperationsError> {
    let nu = nu.max(4);
    let nv = nv.max(1);

    // Every analytic face type funnels through here, and `nu`/`nv` arrive
    // straight from the chord-deviation helper with nothing between them and a
    // caller-supplied deflection — so a small enough deflection asks for an
    // arbitrarily large grid and the allocations below never return. The CDT
    // interior path has carried this budget for a while; the analytic grid it
    // sits beside had none, which is the larger hole of the two since it covers
    // cylinder, cone, sphere and torus alike.
    super::nonplanar::validate_interior_grid_size(nu + 1, nv + 1)?;

    let v_min_degenerate = matches!(kind, AnalyticKind::SpherePole | AnalyticKind::ConeApex);
    let v_max_degenerate = matches!(kind, AnalyticKind::SpherePole | AnalyticKind::VMaxPole);
    // The triangles emitted below: a fan of `nu` on a degenerate row, two per
    // quad on every other.
    let fans = if nv == 1 {
        usize::from(v_min_degenerate || v_max_degenerate)
    } else {
        usize::from(v_min_degenerate) + usize::from(v_max_degenerate)
    };
    let triangles = nu * (2 * nv - fans);
    if !take_triangle_allowance(triangles) {
        return Err(past_triangle_allowance(
            "analytic face tessellation grid",
            triangles,
        ));
    }

    let num_verts = (nu + 1) * (nv + 1);
    let num_indices = nu * nv * 6;
    let mut positions = Vec::with_capacity(num_verts);
    let mut normals = Vec::with_capacity(num_verts);
    let mut uvs = Vec::with_capacity(num_verts);
    let mut indices = Vec::with_capacity(num_indices);

    // Only wrap u when the range spans a full period (approx 2pi).
    // For partial arcs (e.g. quarter-cylinder), the last grid column is a
    // distinct point that must NOT wrap back to the first column.
    let u_periodic = (u_range.1 - u_range.0 - std::f64::consts::TAU).abs()
        < remus_math::tolerance::Tolerance::new().linear;

    // Each column's `u` and `u.sin_cos()`, shared by every row.
    let columns: Vec<(f64, (f64, f64))> = (0..=nu)
        .map(|iu| {
            let u = u_range.0 + (u_range.1 - u_range.0) * (iu as f64) / (nu as f64);
            (u, u.sin_cos())
        })
        .collect();
    for iv in 0..=nv {
        let v = v_range.0 + (v_range.1 - v_range.0) * (iv as f64) / (nv as f64);
        let trig_v = v.sin_cos();
        for &(u, trig_u) in &columns {
            let (point, normal) = surface.grid_point_normal(trig_u, v, trig_v);
            positions.push(point);
            normals.push(normal);
            uvs.push([u, v]);
        }
    }

    // Vertices are pushed row by row, so `(iu, iv)` sits at
    // `iv * (nu + 1) + iu`. Wrap u only for periodic seams (full circles):
    // the quad's left column `iu < nu` never wraps, its right column `iu + 1`
    // wraps to 0 on the closing quad of a full turn.
    let stride = nu + 1;
    for iv in 0..nv {
        let is_bottom = iv == 0;
        let is_top = iv == nv - 1;
        let row0 = iv * stride;
        let row1 = row0 + stride;

        for iu in 0..nu {
            let iu1 = if u_periodic && iu + 1 >= nu {
                0
            } else {
                iu + 1
            };
            let i00 = (row0 + iu) as u32;
            let i10 = (row0 + iu1) as u32;
            let i01 = (row1 + iu) as u32;
            let i11 = (row1 + iu1) as u32;

            if is_bottom && v_min_degenerate {
                // Bottom pole/apex: triangle fan from the degenerate row.
                indices.extend_from_slice(&[i00, i11, i01]);
            } else if is_top && v_max_degenerate {
                // Top pole: triangle fan from the degenerate row.
                indices.extend_from_slice(&[i00, i10, i01]);
            } else {
                // Standard two-triangle quad.
                indices.extend_from_slice(&[i00, i10, i11, i00, i11, i01]);
            }
        }
    }

    Ok(TriangleMeshUV {
        mesh: TriangleMesh {
            positions,
            normals,
            indices,
        },
        uvs,
    })
}

/// Tessellate a planar face using CDT (Constrained Delaunay Triangulation).
///
/// Works for both convex and non-convex (simple) polygons by
/// projecting to 2D and using CDT with fan-triangulation fallback for degenerate cases.
pub(super) fn tessellate_planar(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    normal: Vec3,
    deflection: f64,
    angular_tol: f64,
) -> Result<TriangleMesh, crate::OperationsError> {
    use remus_topology::edge::EdgeCurve;

    let wire = topo.wire(face_data.outer_wire())?;
    let mut positions = Vec::new();
    let tol = 1e-10;

    // Sample a parametric curve into `positions`, skipping consecutive duplicates.
    // `t_for_index(i)` maps a sample index to a parameter value, with `0` the
    // curve's natural start and `n_samples` its natural end.
    //
    // Half-open in TRAVERSAL order: emit the vertex the wire arrives at, stop
    // one step short of the vertex it leaves at (the next edge supplies that).
    // A forward edge therefore walks `0..n`; a REVERSED one walks `n..=1` —
    // `(0..n).rev()` starts one step INSIDE the arc and drops the vertex the
    // wire arrives at, leaving a chord from the previous edge's last sample
    // straight into the arc's interior.
    let sample_curve = |evaluate_fn: &dyn Fn(f64) -> Point3,
                        t_for_index: &dyn Fn(usize) -> f64,
                        n_samples: usize,
                        forward: bool,
                        positions: &mut Vec<Point3>| {
        let indices: Box<dyn Iterator<Item = usize>> = if forward {
            Box::new(0..n_samples)
        } else {
            // Reversed traversal walks t_end -> t_start; the [traversal
            // start, traversal end) convention therefore needs indices
            // n..=1, not (0..n).rev(): excluding t_end here dropped the
            // junction vertex with the PREVIOUS edge (nobody else supplies
            // it), and the CDT outline then shortcut the polygon corner
            // with a chord whose area bite scales with the neighbour
            // edge's length. t_start is excluded instead - the next edge
            // supplies it, same as the forward case.
            Box::new((1..=n_samples).rev())
        };
        for i in indices {
            #[allow(clippy::cast_precision_loss)]
            let t = t_for_index(i);
            let pt = evaluate_fn(t);
            if positions
                .last()
                .is_none_or(|p: &Point3| (*p - pt).length() > tol)
            {
                positions.push(pt);
            }
        }
    };

    for oe in wire.edges() {
        let edge = topo.edge(oe.edge())?;
        match edge.curve() {
            EdgeCurve::Circle(circle) => {
                let (t_start, t_end) = circle_param_range(edge)?;
                let arc_range = (t_end - t_start).abs();
                let n_samples = segments_for_chord_deviation_a(
                    circle.radius(),
                    arc_range,
                    deflection,
                    angular_tol,
                    false,
                );
                enforce_edge_sample_limit(n_samples)?;
                #[allow(clippy::cast_precision_loss)]
                sample_curve(
                    &|t| circle.evaluate(t),
                    &|i| t_start + (t_end - t_start) * (i as f64) / (n_samples as f64),
                    n_samples,
                    oe.is_forward(),
                    &mut positions,
                );
            }
            EdgeCurve::Ellipse(ellipse) => {
                let (t_start, t_end) =
                    crate::authoritative_edge_domain(edge, "planar ellipse tessellation")?;
                let arc_range = t_end - t_start;
                // Largest radius of curvature (a^2/b) governs uniform-parameter
                // sampling density; matches the wall edge sampling so the cap
                // boundary stays watertight against the side faces.
                let max_curv_radius =
                    ellipse.semi_major() * ellipse.semi_major() / ellipse.semi_minor();
                let n_samples = segments_for_chord_deviation_a(
                    max_curv_radius,
                    arc_range,
                    deflection,
                    angular_tol,
                    true,
                );
                enforce_edge_sample_limit(n_samples)?;
                #[allow(clippy::cast_precision_loss)]
                sample_curve(
                    &|t| ellipse.evaluate(t),
                    &|i| t_start + (t_end - t_start) * (i as f64) / (n_samples as f64),
                    n_samples,
                    oe.is_forward(),
                    &mut positions,
                );
            }
            // The edge's shared adaptive sequence (see `section_params`).
            EdgeCurve::PerpendicularCylinderSection(s) => {
                let params = super::edge_sampling::section_params(
                    edge,
                    s,
                    deflection,
                    angular_tol,
                    "planar section tessellation",
                )?;
                sample_curve(
                    &|t| remus_math::traits::ParametricCurve::evaluate(s.as_ref(), t),
                    &|i| params[i],
                    params.len() - 1,
                    oe.is_forward(),
                    &mut positions,
                );
            }
            // Unbounded branches: `project` inverts the parameterization
            // exactly, so the arc is the straight parameter interval between
            // the two vertices. Density comes from the tightest osculating
            // circle on that span (see `open_conic_segments`), never a chord.
            EdgeCurve::Hyperbola(h) => {
                let (t0, t1) =
                    crate::authoritative_edge_domain(edge, "planar hyperbola tessellation")?;
                let n_samples = super::edge_sampling::open_conic_segments(
                    h.min_curvature_radius(t0, t1),
                    h.arc_length(t0, t1),
                    deflection,
                    angular_tol,
                );
                enforce_edge_sample_limit(n_samples)?;
                #[allow(clippy::cast_precision_loss)]
                sample_curve(
                    &|t| h.evaluate(t),
                    &|i| t0 + (t1 - t0) * (i as f64) / (n_samples as f64),
                    n_samples,
                    oe.is_forward(),
                    &mut positions,
                );
            }
            EdgeCurve::Parabola(p) => {
                let (t0, t1) =
                    crate::authoritative_edge_domain(edge, "planar parabola tessellation")?;
                let n_samples = super::edge_sampling::open_conic_segments(
                    p.min_curvature_radius(t0, t1),
                    p.arc_length(t0, t1),
                    deflection,
                    angular_tol,
                );
                enforce_edge_sample_limit(n_samples)?;
                #[allow(clippy::cast_precision_loss)]
                sample_curve(
                    &|t| p.evaluate(t),
                    &|i| t0 + (t1 - t0) * (i as f64) / (n_samples as f64),
                    n_samples,
                    oe.is_forward(),
                    &mut positions,
                );
            }
            EdgeCurve::NurbsCurve(nurbs) => {
                let (u0, u1) = crate::authoritative_edge_domain(edge, "planar NURBS tessellation")?;
                let n_spans = nurbs
                    .control_points()
                    .len()
                    .saturating_sub(nurbs.degree())
                    .max(1);
                let coarse_n = (n_spans * 4).clamp(8, 128);
                let max_dev = measure_max_chord_deviation(nurbs, u0, u1, coarse_n);
                #[allow(clippy::cast_sign_loss)]
                let n_samples = if max_dev <= deflection {
                    coarse_n
                } else {
                    ((coarse_n as f64) * (max_dev / deflection).sqrt()).ceil() as usize
                }
                .clamp(8, 4096);
                let forward = oe.is_forward()
                    != super::edge_sampling::nurbs_runs_end_to_start(topo, edge, nurbs)?;
                #[allow(clippy::cast_precision_loss)]
                sample_curve(
                    &|t| nurbs.evaluate(t),
                    &|i| u0 + (u1 - u0) * (i as f64) / (n_samples as f64),
                    n_samples,
                    forward,
                    &mut positions,
                );
            }
            EdgeCurve::Line => {
                let vid = if oe.is_forward() {
                    edge.start()
                } else {
                    edge.end()
                };
                let pt = topo.vertex(vid)?.point();
                if positions
                    .last()
                    .is_none_or(|p: &Point3| (*p - pt).length() > tol)
                {
                    positions.push(pt);
                }
            }
        }
    }

    // Remove last point if it duplicates the first (closed wire).
    if positions.len() > 2
        && let (Some(first), Some(last)) = (positions.first(), positions.last())
        && (*last - *first).length() < tol
    {
        positions.pop();
    }

    let n = positions.len();
    if n < 3 {
        // Degenerate face (e.g. sliver from boolean) -- return empty mesh
        // rather than failing the entire solid tessellation.
        return Ok(TriangleMesh::default());
    }

    if face_data.inner_wires().is_empty() {
        // A simple outline of `n` samples triangulates into `n - 2` triangles,
        // with no vertex of its own (the ear-clipping and fan fallbacks alike).
        let reserved = n - 2;
        if !take_triangle_allowance(reserved) {
            return Err(past_triangle_allowance(
                "planar face triangulation",
                reserved,
            ));
        }
        let normals_out = vec![normal; n];
        let mut indices = cdt_triangulate_simple(&positions, normal);
        if !settle_triangle_allowance(reserved, indices.len() / 3) {
            return Err(past_triangle_allowance(
                "planar face triangulation",
                indices.len() / 3,
            ));
        }

        // Ensure triangle winding matches the face normal.
        // cdt_triangulate_simple forces CCW in 2D projection, which may
        // disagree with the face normal for faces whose normal opposes
        // the projection direction.
        let triangles = indices.chunks_exact(3).map(|t| {
            (
                positions[t[0] as usize],
                positions[t[1] as usize],
                positions[t[2] as usize],
            )
        });
        if winding_opposes_normal(triangles, normal) {
            for t in 0..indices.len() / 3 {
                indices.swap(t * 3 + 1, t * 3 + 2);
            }
        }

        Ok(TriangleMesh {
            positions,
            normals: normals_out,
            indices,
        })
    } else {
        tessellate_planar_with_holes(topo, face_data, &positions, normal, deflection, angular_tol)
    }
}

/// Whether a planar face's triangulation runs against `normal`.
///
/// Every triangle of one 2D triangulation has the same winding in the
/// projection, so the face's triangles all agree. This decides on the sum of
/// their area vectors along `normal`, never on one triangle: the first
/// triangle can be a sliver between nearly collinear boundary samples whose
/// 3D winding, read at coordinates far from the origin, is rounding noise,
/// and reading that one sign wound a whole face backwards (#2091, a thin
/// planar face 1e3 out). A face whose total vanishes keeps its winding, as
/// an empty triangulation does.
pub(super) fn winding_opposes_normal(
    triangles: impl IntoIterator<Item = (Point3, Point3, Point3)>,
    normal: Vec3,
) -> bool {
    let along: f64 = triangles
        .into_iter()
        .map(|(p0, p1, p2)| (p1 - p0).cross(p2 - p0).dot(normal))
        .sum();
    along < 0.0
}

/// Project a 3D point to 2D by dropping the dominant normal axis.
pub(super) fn project_by_normal(p: Point3, normal: Vec3) -> remus_math::vec::Point2 {
    let ax = normal.x().abs();
    let ay = normal.y().abs();
    let az = normal.z().abs();
    if az >= ax && az >= ay {
        remus_math::vec::Point2::new(p.x(), p.y())
    } else if ay >= ax {
        remus_math::vec::Point2::new(p.x(), p.z())
    } else {
        remus_math::vec::Point2::new(p.y(), p.z())
    }
}

/// Compute an axis-aligned bounding box with margin for a set of 2D points.
pub(super) fn compute_cdt_bounds(
    pts2d: &[remus_math::vec::Point2],
) -> (remus_math::vec::Point2, remus_math::vec::Point2) {
    use remus_math::vec::Point2;

    let mut min_x = f64::MAX;
    let mut min_y = f64::MAX;
    let mut max_x = f64::MIN;
    let mut max_y = f64::MIN;
    for &p in pts2d {
        min_x = min_x.min(p.x());
        min_y = min_y.min(p.y());
        max_x = max_x.max(p.x());
        max_y = max_y.max(p.y());
    }
    let margin = ((max_x - min_x).max(max_y - min_y)) * 0.1 + 1e-6;
    (
        Point2::new(min_x - margin, min_y - margin),
        Point2::new(max_x + margin, max_y + margin),
    )
}

/// Tessellate a planar face with inner wires (holes) using CDT.
#[allow(clippy::too_many_lines)]
fn tessellate_planar_with_holes(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    outer_positions: &[Point3],
    normal: Vec3,
    deflection: f64,
    angular_tol: f64,
) -> Result<TriangleMesh, crate::OperationsError> {
    use remus_math::cdt::Cdt;
    use remus_math::vec::Point2;

    let mut all_positions: Vec<Point3> = outer_positions.to_vec();
    let outer_count = all_positions.len();
    let mut inner_wire_ranges: Vec<(usize, usize)> = Vec::new();

    let tol = 1e-10;
    for &iw_id in face_data.inner_wires() {
        let iw = topo.wire(iw_id)?;
        let inner_pts = sample_wire_positions(topo, iw, tol, deflection, angular_tol)?;
        let start = all_positions.len();
        all_positions.extend_from_slice(&inner_pts);
        let end = all_positions.len();
        inner_wire_ranges.push((start, end));
    }

    // A simple outline with `h` simple holes in it, `v` samples in all,
    // triangulates into `v + 2h - 2` triangles with no vertex of its own.
    let reserved = (all_positions.len() + 2 * inner_wire_ranges.len()).saturating_sub(2);
    if !take_triangle_allowance(reserved) {
        return Err(past_triangle_allowance(
            "holed planar face triangulation",
            reserved,
        ));
    }

    let pts2d: Vec<Point2> = all_positions
        .iter()
        .map(|&p| project_by_normal(p, normal))
        .collect();
    let bounds = compute_cdt_bounds(&pts2d);

    let mut cdt = Cdt::with_capacity(bounds, pts2d.len());

    // Insert all points (Hilbert-ordered for O(1) amortized locate).
    let cdt_indices = cdt
        .insert_points_hilbert(&pts2d)
        .map_err(crate::OperationsError::Math)?;

    let mut all_constraints: Vec<(usize, usize)> = Vec::new();
    for i in 0..outer_count {
        let j = (i + 1) % outer_count;
        let ci = cdt_indices[i];
        let cj = cdt_indices[j];
        if ci != cj {
            cdt.insert_constraint(ci, cj)
                .map_err(crate::OperationsError::Math)?;
            all_constraints.push((ci, cj));
        }
    }

    for &(start, end) in &inner_wire_ranges {
        let count = end - start;
        for i in 0..count {
            let j = (i + 1) % count;
            let ci = cdt_indices[start + i];
            let cj = cdt_indices[start + j];
            if ci != cj {
                cdt.insert_constraint(ci, cj)
                    .map_err(crate::OperationsError::Math)?;
                all_constraints.push((ci, cj));
            }
        }
    }

    let outer_constraints: Vec<(usize, usize)> = (0..outer_count)
        .filter_map(|i| {
            let j = (i + 1) % outer_count;
            let ci = cdt_indices[i];
            let cj = cdt_indices[j];
            (ci != cj).then_some((ci, cj))
        })
        .collect();
    cdt.remove_exterior(&outer_constraints);

    // Constraint edges drive the flood-fill stop condition below.
    let constraint_set: DetHashSet<(usize, usize)> = all_constraints
        .iter()
        .flat_map(|&(a, b)| {
            let (lo, hi) = if a < b { (a, b) } else { (b, a) };
            [(lo, hi), (hi, lo)]
        })
        .collect();

    let seeds = hole_removal_seeds(&pts2d, &inner_wire_ranges)?;
    let _removed = cdt.flood_remove_from_points(&seeds, &constraint_set);

    let cdt_triangles = cdt.triangles();
    let cdt_verts = cdt.vertices();
    let num_tris = cdt_triangles.len();
    if !settle_triangle_allowance(reserved, num_tris) {
        return Err(past_triangle_allowance(
            "holed planar face triangulation",
            num_tris,
        ));
    }
    let mut positions_out = Vec::with_capacity(cdt_verts.len());
    let mut normals_out = Vec::with_capacity(cdt_verts.len());
    let mut indices_out = Vec::with_capacity(num_tris * 3);

    // Build O(1) reverse map: CDT vertex index -> original position index.
    let mut vi_to_orig: DetHashMap<usize, usize> = DetHashMap::default();
    for (orig_idx, &cdt_vi) in cdt_indices.iter().enumerate() {
        vi_to_orig.entry(cdt_vi).or_insert(orig_idx);
    }

    let mut cdt_to_mesh: DetHashMap<usize, u32> = DetHashMap::default();
    for &(v0, v1, v2) in &cdt_triangles {
        for &vi in &[v0, v1, v2] {
            if let std::collections::hash_map::Entry::Vacant(e) = cdt_to_mesh.entry(vi) {
                #[allow(clippy::cast_possible_truncation)]
                let mesh_idx = positions_out.len() as u32;
                if let Some(&orig_idx) = vi_to_orig.get(&vi) {
                    positions_out.push(all_positions[orig_idx]);
                } else {
                    // Steiner point inserted by CDT -- reconstruct 3D from 2D.
                    let p2d = cdt_verts[vi];
                    let p3d = unproject_point(p2d, normal, &all_positions[0]);
                    positions_out.push(p3d);
                }
                normals_out.push(normal);
                e.insert(mesh_idx);
            }
        }
    }

    for &(v0, v1, v2) in &cdt_triangles {
        let i0 = cdt_to_mesh[&v0];
        let i1 = cdt_to_mesh[&v1];
        let i2 = cdt_to_mesh[&v2];
        indices_out.push(i0);
        indices_out.push(i1);
        indices_out.push(i2);
    }

    // Ensure winding matches face normal.
    let triangles = indices_out.chunks_exact(3).map(|t| {
        (
            positions_out[t[0] as usize],
            positions_out[t[1] as usize],
            positions_out[t[2] as usize],
        )
    });
    if winding_opposes_normal(triangles, normal) {
        for t in 0..indices_out.len() / 3 {
            indices_out.swap(t * 3 + 1, t * 3 + 2);
        }
    }

    Ok(TriangleMesh {
        positions: positions_out,
        normals: normals_out,
        indices: indices_out,
    })
}

/// Find a point guaranteed to be inside a simple polygon in 2D.
fn find_interior_seed(polygon: &[remus_math::vec::Point2]) -> remus_math::vec::Point2 {
    use remus_math::predicates::point_in_polygon;
    use remus_math::vec::Point2;

    let n = polygon.len();
    if n == 0 {
        return Point2::new(0.0, 0.0);
    }
    if n < 3 {
        return polygon[0];
    }

    for i in 0..n {
        let prev = polygon[(i + n - 1) % n];
        let curr = polygon[i];
        let next = polygon[(i + 1) % n];

        let e_prev = Point2::new(prev.x() - curr.x(), prev.y() - curr.y());
        let e_next = Point2::new(next.x() - curr.x(), next.y() - curr.y());

        let len_prev = (e_prev.x() * e_prev.x() + e_prev.y() * e_prev.y()).sqrt();
        let len_next = (e_next.x() * e_next.x() + e_next.y() * e_next.y()).sqrt();
        if len_prev < 1e-30 || len_next < 1e-30 {
            continue;
        }

        let u_prev = Point2::new(e_prev.x() / len_prev, e_prev.y() / len_prev);
        let u_next = Point2::new(e_next.x() / len_next, e_next.y() / len_next);
        let bisector = Point2::new(u_prev.x() + u_next.x(), u_prev.y() + u_next.y());
        let bis_len = (bisector.x() * bisector.x() + bisector.y() * bisector.y()).sqrt();
        if bis_len < 1e-30 {
            continue;
        }

        let step = 1e-4 * len_prev.min(len_next);
        let candidate = Point2::new(
            curr.x() + step * bisector.x() / bis_len,
            curr.y() + step * bisector.y() / bis_len,
        );

        if point_in_polygon(candidate, polygon) {
            return candidate;
        }

        let candidate_flip = Point2::new(
            curr.x() - step * bisector.x() / bis_len,
            curr.y() - step * bisector.y() / bis_len,
        );

        if point_in_polygon(candidate_flip, polygon) {
            return candidate_flip;
        }
    }

    let mut cx = 0.0;
    let mut cy = 0.0;
    for p in polygon {
        cx += p.x();
        cy += p.y();
    }
    cx /= n as f64;
    cy /= n as f64;
    Point2::new(cx, cy)
}

/// Seeds for the cells that must be flood-removed from a CDT of a face with
/// inner wires, one per wire that actually bounds a hole.
///
/// Inner wires can nest: an O-shaped bin's top face carries the cavity opening,
/// the island band around the central hole, and that hole itself. Nesting
/// alternates material and void, so only odd-depth wires bound a hole — taking
/// every inner wire as a hole erases the islands. Stored winding cannot be used
/// to tell them apart; a boolean can emit a hole wound like its outer.
///
/// Each seed sits just inside its own wire (never at its centroid, which
/// concentric wires share) so the flood starts in that wire's own cell.
pub(super) fn hole_removal_seeds(
    pts2d: &[remus_math::vec::Point2],
    inner_wire_ranges: &[(usize, usize)],
) -> Result<Vec<remus_math::vec::Point2>, crate::OperationsError> {
    use remus_math::predicates::point_in_polygon;
    use remus_math::vec::Point2;

    const PARENT_SEARCH_BUDGET_PER_WIRE: usize = 64;

    let polys: Vec<Vec<Point2>> = inner_wire_ranges
        .iter()
        .map(|&(start, end)| (start..end).map(|i| pts2d[i]).collect())
        .collect();
    let seeds: Vec<Option<Point2>> = polys
        .iter()
        .map(|p| (p.len() >= 3).then(|| find_interior_seed(p)))
        .collect();

    // One wire cannot nest, so skip the containment scan entirely — the common
    // case, and it keeps this off the hot path for ordinary single-hole faces.
    if polys.len() < 2 {
        return Ok(seeds.into_iter().flatten().collect());
    }

    // Bounds gate the winding-number tests: honeycomb faces carry dozens of
    // disjoint holes whose boxes never overlap, so the scan stays near-linear.
    let boxes: Vec<Option<(f64, f64, f64, f64)>> = polys
        .iter()
        .map(|p| {
            (p.len() >= 3).then(|| {
                p.iter().fold(
                    (f64::MAX, f64::MAX, f64::MIN, f64::MIN),
                    |(x0, y0, x1, y1), q| {
                        (x0.min(q.x()), y0.min(q.y()), x1.max(q.x()), y1.max(q.y()))
                    },
                )
            })
        })
        .collect();

    // Process smaller boxes first.  For valid, non-intersecting face wires the
    // first larger polygon containing a wire is its immediate parent.  This
    // turns concentric inputs from an all-pairs containment pass into one test
    // per wire.
    let mut order: Vec<usize> = (0..polys.len()).collect();
    order.compact_sort_by(|&a, &b| {
        let area = |bbox: Option<(f64, f64, f64, f64)>| {
            bbox.map_or(f64::INFINITY, |(x0, y0, x1, y1)| (x1 - x0) * (y1 - y0))
        };
        area(boxes[a]).total_cmp(&area(boxes[b]))
    });

    // Bounding boxes can overlap without their wires nesting.  Bound those
    // rejected candidates as well, so a face made from many interlocking thin
    // boxes cannot restore quadratic CPU work.  Ordinary wires find their
    // parent immediately (or have disjoint bounds), leaving ample headroom.
    let mut search_budget = polys.len().saturating_mul(PARENT_SEARCH_BUDGET_PER_WIRE);
    let mut parents = vec![None; polys.len()];
    let mut unconditional = vec![false; polys.len()];
    for (position, &i) in order.iter().enumerate() {
        let Some(seed) = seeds[i] else { continue };
        // `find_interior_seed` falls back to the centroid when no vertex
        // bisector candidate lands inside, and that fallback can sit outside a
        // sufficiently degenerate wire. Depth measured from a point that is not
        // in its own wire is meaningless, so drop back to the pre-nesting
        // behaviour — flood from it unconditionally — rather than guess.
        if !point_in_polygon(seed, &polys[i]) {
            unconditional[i] = true;
            continue;
        }
        for &j in &order[position + 1..] {
            let Some((x0, y0, x1, y1)) = boxes[j] else {
                continue;
            };
            if seed.x() < x0 || seed.x() > x1 || seed.y() < y0 || seed.y() > y1 {
                continue;
            }
            if search_budget == 0 {
                return Err(crate::OperationsError::InvalidInput {
                    reason: "hole nesting exceeds the bounded containment budget".into(),
                });
            }
            search_budget -= 1;
            if point_in_polygon(seed, &polys[j]) {
                parents[i] = Some(j);
                break;
            }
        }
    }

    // Parents always have larger boxes, so reverse order computes each parent
    // depth before its children without another containment query.
    let mut depths = vec![1usize; polys.len()];
    let mut out = Vec::new();
    for &i in order.iter().rev() {
        if let Some(parent) = parents[i] {
            depths[i] = depths[parent] + 1;
        }
        if let Some(seed) = seeds[i]
            && (unconditional[i] || depths[i] % 2 == 1)
        {
            out.push(seed);
        }
    }
    Ok(out)
}

/// Reconstruct a 3D point from a 2D projection, using the face plane.
pub(super) fn unproject_point(
    p2d: remus_math::vec::Point2,
    normal: Vec3,
    reference: &Point3,
) -> Point3 {
    let ax = normal.x().abs();
    let ay = normal.y().abs();
    let az = normal.z().abs();

    let d = normal.x() * reference.x() + normal.y() * reference.y() + normal.z() * reference.z();
    if az >= ax && az >= ay {
        let z = (d - normal.x() * p2d.x() - normal.y() * p2d.y()) / normal.z();
        Point3::new(p2d.x(), p2d.y(), z)
    } else if ay >= ax {
        let y = (d - normal.x() * p2d.x() - normal.z() * p2d.y()) / normal.y();
        Point3::new(p2d.x(), y, p2d.y())
    } else {
        let x = (d - normal.y() * p2d.x() - normal.z() * p2d.y()) / normal.x();
        Point3::new(x, p2d.x(), p2d.y())
    }
}

/// Triangulate a simple polygon (no holes) in 3D using CDT.
///
/// CDT can insert Steiner vertices while recovering constraints. This helper's
/// index-only contract cannot publish those vertices, so it falls back to ear
/// clipping over the original boundary. A vertex-0 fan overlaps the notches
/// of a concave polygon while still looking manifold to an edge-count closure
/// check, so it is retained only when ear clipping cannot preserve the legacy
/// behavior for an already-malformed boundary.
pub(super) fn cdt_triangulate_simple(positions: &[Point3], normal: Vec3) -> Vec<u32> {
    use remus_math::cdt::Cdt;
    use remus_math::vec::Point2;

    let n = positions.len();
    if n < 3 {
        return vec![];
    }
    if n == 3 {
        return vec![0, 1, 2];
    }

    let pts2d: Vec<Point2> = positions
        .iter()
        .map(|&p| project_by_normal(p, normal))
        .collect();

    let bounds = compute_cdt_bounds(&pts2d);
    let mut cdt = Cdt::with_capacity(bounds, n);

    let cdt_indices = match cdt.insert_points_hilbert(&pts2d) {
        Ok(indices) => indices,
        Err(_) => return ear_clip_or_fan(&pts2d),
    };

    let mut constraints = Vec::with_capacity(n);
    for i in 0..n {
        let j = (i + 1) % n;
        let ci = cdt_indices[i];
        let cj = cdt_indices[j];
        if ci != cj {
            if cdt.insert_constraint(ci, cj).is_err() {
                return ear_clip_or_fan(&pts2d);
            }
            constraints.push((ci, cj));
        }
    }

    cdt.remove_exterior(&constraints);

    let cdt_triangles = cdt.triangles();

    // CDT vertex -> first input vertex inserted as it. CDT indices are dense
    // (`0..cdt.vertices().len()`), so a table replaces a hash map.
    let mut cdt_to_input: Vec<Option<usize>> = vec![None; cdt.vertices().len()];
    for (input_idx, &cdt_idx) in cdt_indices.iter().enumerate() {
        if let Some(slot) = cdt_to_input.get_mut(cdt_idx) {
            slot.get_or_insert(input_idx);
        }
    }
    let input_of = |cdt_idx: usize| cdt_to_input.get(cdt_idx).copied().flatten();

    let mut indices = Vec::with_capacity(cdt_triangles.len() * 3);
    let mut mapped = 0usize;
    for &(v0, v1, v2) in &cdt_triangles {
        if let (Some(i0), Some(i1), Some(i2)) = (input_of(v0), input_of(v1), input_of(v2)) {
            mapped += 1;
            #[allow(clippy::cast_possible_truncation)]
            {
                indices.push(i0 as u32);
                indices.push(i1 as u32);
                indices.push(i2 as u32);
            }
        }
    }

    // A boundary constraint can only cross another constraint when the polygon
    // self-intersects (booleans occasionally emit a planar face whose outer
    // wire pinches through zero width — two boundary arcs that overlap by a few
    // hundred microns). CDT recovers crossing constraints by inserting a Steiner
    // vertex at the crossing; triangles touching it have no input-vertex mapping
    // and would be dropped here, leaving a hole. The Steiner vertex also splits
    // the shared boundary edges, which cracks against the neighbouring faces.
    // Ear clipping uses only the original boundary vertices and therefore
    // preserves the shared-edge pool without crossing concave notches.
    if mapped < cdt_triangles.len() {
        // A Steiner vertex proves that the boundary constraints cross. Ear
        // clipping handles an ordinary concave boundary without Steiner
        // points. Preserve the legacy fan only when the boundary is genuinely
        // self-intersecting: existing pinched boolean faces rely on its closed
        // edge graph until their invalid topology is repaired upstream.
        return ear_clip_or_fan(&pts2d);
    }
    if indices.is_empty() {
        return ear_clip_or_fan(&pts2d);
    }

    if triangulation_covers_polygon(&pts2d, &indices) {
        indices
    } else {
        ear_clip_or_fan(&pts2d)
    }
}

fn ear_clip_or_fan(points: &[remus_math::vec::Point2]) -> Vec<u32> {
    ear_clip_triangulate(points).unwrap_or_else(|| fan_triangulate(points.len()))
}

fn fan_triangulate(n: usize) -> Vec<u32> {
    let mut indices = Vec::with_capacity(n.saturating_sub(2) * 3);
    for index in 1..n - 1 {
        #[allow(clippy::cast_possible_truncation)]
        indices.extend_from_slice(&[0, index as u32, (index + 1) as u32]);
    }
    indices
}

/// Triangulate a simple polygon in its own plane, preserving corner indices and
/// winding. Returns `None` for a degenerate outline or exhausted ear-clipping budget.
#[must_use]
pub fn triangulate_polygon(points: &[Point3], remaining_tests: &mut usize) -> Option<Vec<u32>> {
    use remus_math::vec::Point2;
    let origin = *points.first()?;
    if points.len() < 3 || u32::try_from(points.len()).is_err() {
        return None;
    }
    // Work relative to one corner so a common large translation does not
    // erase the area. Drop the dominant normal axis for a stable chart.
    let mut area = Vec3::new(0., 0., 0.);
    for pair in points[1..].windows(2) {
        area += (pair[0] - origin).cross(pair[1] - origin);
    }
    let projected: Vec<_> = points
        .iter()
        .map(|&p| {
            let q = p - origin;
            if area.x().abs() >= area.y().abs().max(area.z().abs()) {
                Point2::new(q.y(), q.z())
            } else if area.y().abs() >= area.z().abs() {
                Point2::new(q.z(), q.x())
            } else {
                Point2::new(q.x(), q.y())
            }
        })
        .collect();
    // Retain existing triangle order whenever the fan covers the polygon.
    let fan = fan_triangulate(points.len());
    if triangulation_covers_polygon(&projected, &fan) {
        Some(fan)
    } else {
        ear_clip_with_budget(&projected, remaining_tests)
    }
}

pub(super) fn ear_clip_triangulate(points: &[remus_math::vec::Point2]) -> Option<Vec<u32>> {
    let mut budget = MAX_EAR_CLIP_POINT_TESTS;
    ear_clip_with_budget(points, &mut budget)
}

fn ear_clip_with_budget(
    points: &[remus_math::vec::Point2],
    remaining_tests: &mut usize,
) -> Option<Vec<u32>> {
    use remus_math::predicates::orient2d;

    let signed_area_twice = points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .take(points.len())
        .map(|(a, b)| a.x().mul_add(b.y(), -b.x() * a.y()))
        .sum::<f64>();
    if !signed_area_twice.is_finite() || signed_area_twice == 0.0 {
        return None;
    }
    let ccw = signed_area_twice > 0.0;
    let mut remaining: Vec<usize> = (0..points.len()).collect();
    let mut indices = Vec::with_capacity(points.len().saturating_sub(2) * 3);

    while remaining.len() > 3 {
        let mut clipped = false;
        for at in 0..remaining.len() {
            let previous = remaining[(at + remaining.len() - 1) % remaining.len()];
            let current = remaining[at];
            let next = remaining[(at + 1) % remaining.len()];
            let turn = orient2d(points[previous], points[current], points[next]);
            if (ccw && turn <= 0.0) || (!ccw && turn >= 0.0) {
                continue;
            }

            let mut contains_vertex = false;
            for candidate in remaining.iter().copied() {
                if candidate == previous || candidate == current || candidate == next {
                    continue;
                }
                *remaining_tests = remaining_tests.checked_sub(1)?;
                let point = points[candidate];
                // An outline can pass through one vertex twice (a hole's rim
                // touching the face boundary at a point). The other visit
                // sits exactly on a corner of the ear: it is that corner,
                // not a vertex inside the triangle. Counting it blocked every
                // ear at the vertex, and the fan fallback then covered the
                // hole with triangles whose signed areas cancel (#1739).
                if point == points[previous] || point == points[current] || point == points[next] {
                    continue;
                }
                let a = orient2d(points[previous], points[current], point);
                let b = orient2d(points[current], points[next], point);
                let c = orient2d(points[next], points[previous], point);
                let inside = if ccw {
                    a >= 0.0 && b >= 0.0 && c >= 0.0
                } else {
                    a <= 0.0 && b <= 0.0 && c <= 0.0
                };
                if inside {
                    contains_vertex = true;
                    break;
                }
            }
            if contains_vertex {
                continue;
            }

            #[allow(clippy::cast_possible_truncation)]
            indices.extend_from_slice(&[previous as u32, current as u32, next as u32]);
            remaining.remove(at);
            clipped = true;
            break;
        }
        if !clipped {
            return None;
        }
    }
    #[allow(clippy::cast_possible_truncation)]
    indices.extend(remaining.iter().map(|&index| index as u32));
    triangulation_covers_polygon(points, &indices).then_some(indices)
}

fn triangulation_covers_polygon(points: &[remus_math::vec::Point2], indices: &[u32]) -> bool {
    use remus_math::predicates::orient2d;

    if !indices.len().is_multiple_of(3)
        || indices.iter().any(|&index| index as usize >= points.len())
    {
        return false;
    }
    let polygon_area_twice = points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .take(points.len())
        .map(|(a, b)| a.x().mul_add(b.y(), -b.x() * a.y()))
        .sum::<f64>()
        .abs();
    let mut triangle_area_twice = 0.0;
    let mut winding = 0.0_f64;
    for triangle in indices.chunks_exact(3) {
        let area = orient2d(
            points[triangle[0] as usize],
            points[triangle[1] as usize],
            points[triangle[2] as usize],
        );
        if area == 0.0 || (winding != 0.0 && area.signum() != winding.signum()) {
            return false;
        }
        winding = area;
        triangle_area_twice += area.abs();
    }
    let tolerance = polygon_area_twice.max(1.0) * 1e-10;
    (triangle_area_twice - polygon_area_twice).abs() <= tolerance
}

/// Collect global vertex IDs from a wire, deduplicating consecutive vertices.
pub(super) fn collect_wire_global_vertices(
    wire: &remus_topology::wire::Wire,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    positions: &[Point3],
    tol: f64,
) -> (Vec<Point3>, Vec<Option<u32>>) {
    let mut out_positions: Vec<Point3> = Vec::new();
    let mut out_global_ids: Vec<Option<u32>> = Vec::new();

    for oe in wire.edges() {
        let edge_idx = oe.edge().index();
        if let Some(global_ids) = edge_global_indices.get(&edge_idx) {
            let is_fwd = oe.is_forward();
            let len = global_ids.len();
            for j in 0..len {
                let gid = if is_fwd {
                    global_ids[j]
                } else {
                    global_ids[len - 1 - j]
                };
                if j == 0 && !out_global_ids.is_empty() {
                    let last_gid = out_global_ids.last().and_then(|g| *g).unwrap_or(u32::MAX);
                    if last_gid == gid {
                        continue;
                    }
                    if (last_gid as usize) < positions.len()
                        && (gid as usize) < positions.len()
                        && (positions[last_gid as usize] - positions[gid as usize]).length() < tol
                    {
                        continue;
                    }
                }
                out_positions.push(positions[gid as usize]);
                out_global_ids.push(Some(gid));
            }
        }
    }

    (out_positions, out_global_ids)
}

/// Remove the last element from parallel position/ID vectors if it duplicates
/// the first (closed wire loop-back).
pub(super) fn remove_closing_duplicate_global(
    positions: &mut Vec<Point3>,
    global_ids: &mut Vec<Option<u32>>,
    all_positions: &[Point3],
    tol: f64,
) {
    if global_ids.len() > 2
        && let (Some(&Some(first)), Some(&Some(last))) = (global_ids.first(), global_ids.last())
        && (first == last
            || ((first as usize) < all_positions.len()
                && (last as usize) < all_positions.len()
                && (all_positions[first as usize] - all_positions[last as usize]).length() < tol))
    {
        positions.pop();
        global_ids.pop();
    }
}

/// Remove the last element from a global ID list if it duplicates the first.
pub(super) fn remove_closing_duplicate_ids(ids: &mut Vec<u32>, positions: &[Point3], tol: f64) {
    if ids.len() > 2
        && let (Some(&first), Some(&last)) = (ids.first(), ids.last())
        && (first == last
            || ((first as usize) < positions.len()
                && (last as usize) < positions.len()
                && (positions[first as usize] - positions[last as usize]).length() < tol))
    {
        ids.pop();
    }
}

/// CDT tessellation for a planar face with inner wires, writing into a shared mesh.
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
pub(super) fn tessellate_planar_shared_with_holes(
    topo: &Topology,
    face_data: &remus_topology::face::Face,
    boundary_global_ids: &[u32],
    outer_positions: &[Point3],
    normal: Vec3,
    edge_global_indices: &DetHashMap<usize, Vec<u32>>,
    merged: &mut TriangleMesh,
    point_to_global: &mut PointMergeMap,
) -> Result<(), crate::OperationsError> {
    use remus_math::cdt::Cdt;
    use remus_math::vec::Point2;

    let mut all_positions: Vec<Point3> = outer_positions.to_vec();
    let mut all_global_ids: Vec<Option<u32>> =
        boundary_global_ids.iter().map(|&g| Some(g)).collect();
    let outer_count = all_positions.len();
    let mut inner_wire_ranges: Vec<(usize, usize)> = Vec::new();

    let tol = 1e-10;
    for &iw_id in face_data.inner_wires() {
        let iw = topo.wire(iw_id)?;
        let start = all_positions.len();
        let (inner_pos, inner_gids) =
            collect_wire_global_vertices(iw, edge_global_indices, &merged.positions, tol);
        let mut inner_flat_ids: Vec<u32> = Vec::with_capacity(inner_gids.len());
        for (pos, gid_opt) in inner_pos.into_iter().zip(inner_gids) {
            if let Some(gid) = gid_opt {
                inner_flat_ids.push(gid);
                all_positions.push(pos);
                all_global_ids.push(Some(gid));
            } else {
                let key = point_merge_key(pos, MERGE_GRID);
                let gid = *point_to_global.entry(key).or_insert_with(|| {
                    #[allow(clippy::cast_possible_truncation)]
                    let idx = merged.positions.len() as u32;
                    merged.positions.push(pos);
                    merged.normals.push(normal);
                    idx
                });
                inner_flat_ids.push(gid);
                all_positions.push(pos);
                all_global_ids.push(Some(gid));
            }
        }
        if inner_flat_ids.len() > 2 {
            remove_closing_duplicate_ids(&mut inner_flat_ids, &merged.positions, tol);
            let expected_end = start + inner_flat_ids.len();
            all_positions.truncate(expected_end);
            all_global_ids.truncate(expected_end);
        }
        let end = all_positions.len();
        inner_wire_ranges.push((start, end));
    }

    let pts2d: Vec<Point2> = all_positions
        .iter()
        .map(|&p| project_by_normal(p, normal))
        .collect();
    let bounds = compute_cdt_bounds(&pts2d);

    let mut cdt = Cdt::with_capacity(bounds, pts2d.len());
    let cdt_indices = cdt
        .insert_points_hilbert(&pts2d)
        .map_err(crate::OperationsError::Math)?;

    let mut all_constraints: Vec<(usize, usize)> = Vec::new();
    for i in 0..outer_count {
        let j = (i + 1) % outer_count;
        let ci = cdt_indices[i];
        let cj = cdt_indices[j];
        if ci != cj {
            cdt.insert_constraint(ci, cj)
                .map_err(crate::OperationsError::Math)?;
            all_constraints.push((ci, cj));
        }
    }

    for &(start, end) in &inner_wire_ranges {
        let count = end - start;
        for i in 0..count {
            let j = (i + 1) % count;
            let ci = cdt_indices[start + i];
            let cj = cdt_indices[start + j];
            if ci != cj {
                cdt.insert_constraint(ci, cj)
                    .map_err(crate::OperationsError::Math)?;
                all_constraints.push((ci, cj));
            }
        }
    }

    let outer_constraints: Vec<(usize, usize)> = (0..outer_count)
        .filter_map(|i| {
            let j = (i + 1) % outer_count;
            let ci = cdt_indices[i];
            let cj = cdt_indices[j];
            (ci != cj).then_some((ci, cj))
        })
        .collect();
    cdt.remove_exterior(&outer_constraints);

    let constraint_set: DetHashSet<(usize, usize)> = all_constraints
        .iter()
        .flat_map(|&(a, b)| {
            let (lo, hi) = if a < b { (a, b) } else { (b, a) };
            [(lo, hi), (hi, lo)]
        })
        .collect();

    let seeds = hole_removal_seeds(&pts2d, &inner_wire_ranges)?;
    let _removed = cdt.flood_remove_from_points(&seeds, &constraint_set);

    let cdt_triangles = cdt.triangles();

    let mut cdt_to_global: DetHashMap<usize, u32> = DetHashMap::default();
    for (local_idx, &cdt_idx) in cdt_indices.iter().enumerate() {
        if let Some(gid) = all_global_ids[local_idx] {
            cdt_to_global.insert(cdt_idx, gid);
        }
    }

    for &(v0, v1, v2) in &cdt_triangles {
        for &vi in &[v0, v1, v2] {
            if let std::collections::hash_map::Entry::Vacant(e) = cdt_to_global.entry(vi) {
                let p2d = cdt.vertices()[vi];
                let p3d = unproject_point(p2d, normal, &all_positions[0]);
                #[allow(clippy::cast_possible_truncation)]
                let gid = merged.positions.len() as u32;
                merged.positions.push(p3d);
                merged.normals.push(normal);
                e.insert(gid);
            }
        }
    }

    let needs_flip = winding_opposes_normal(
        cdt_triangles.iter().map(|&(v0, v1, v2)| {
            (
                merged.positions[cdt_to_global[&v0] as usize],
                merged.positions[cdt_to_global[&v1] as usize],
                merged.positions[cdt_to_global[&v2] as usize],
            )
        }),
        normal,
    );

    for &(v0, v1, v2) in &cdt_triangles {
        let g0 = cdt_to_global[&v0];
        let g1 = cdt_to_global[&v1];
        let g2 = cdt_to_global[&v2];
        if needs_flip {
            merged.indices.push(g0);
            merged.indices.push(g2);
            merged.indices.push(g1);
        } else {
            merged.indices.push(g0);
            merged.indices.push(g1);
            merged.indices.push(g2);
        }
    }

    Ok(())
}

/// Pure CDT computation for parallel execution across faces.
#[allow(clippy::too_many_lines)]
/// Triangles (indices into the input points, then into the Steiner list)
/// plus the Steiner points constraint recovery inserted.
pub(super) type PlanarCdtOutput = (Vec<(usize, usize, usize)>, Vec<remus_math::vec::Point2>);

pub(super) fn run_planar_cdt(
    pts2d: &[remus_math::vec::Point2],
    outer_count: usize,
    inner_wire_ranges: &[(usize, usize)],
) -> Result<PlanarCdtOutput, crate::OperationsError> {
    use remus_math::cdt::Cdt;

    let bounds = compute_cdt_bounds(pts2d);

    let mut cdt = Cdt::with_capacity(bounds, pts2d.len());
    let cdt_indices = cdt
        .insert_points_hilbert(pts2d)
        .map_err(crate::OperationsError::Math)?;

    let mut all_constraints: Vec<(usize, usize)> = Vec::new();
    for i in 0..outer_count {
        let j = (i + 1) % outer_count;
        let ci = cdt_indices[i];
        let cj = cdt_indices[j];
        if ci != cj {
            cdt.insert_constraint(ci, cj)
                .map_err(crate::OperationsError::Math)?;
            all_constraints.push((ci, cj));
        }
    }

    for &(start, end) in inner_wire_ranges {
        let count = end - start;
        for i in 0..count {
            let j = (i + 1) % count;
            let ci = cdt_indices[start + i];
            let cj = cdt_indices[start + j];
            if ci != cj {
                cdt.insert_constraint(ci, cj)
                    .map_err(crate::OperationsError::Math)?;
                all_constraints.push((ci, cj));
            }
        }
    }

    let outer_constraints: Vec<(usize, usize)> = (0..outer_count)
        .filter_map(|i| {
            let j = (i + 1) % outer_count;
            let ci = cdt_indices[i];
            let cj = cdt_indices[j];
            (ci != cj).then_some((ci, cj))
        })
        .collect();
    cdt.remove_exterior(&outer_constraints);

    let constraint_set: DetHashSet<(usize, usize)> = all_constraints
        .iter()
        .flat_map(|&(a, b)| {
            let (lo, hi) = if a < b { (a, b) } else { (b, a) };
            [(lo, hi), (hi, lo)]
        })
        .collect();

    let seeds = hole_removal_seeds(pts2d, inner_wire_ranges)?;
    let _removed = cdt.flood_remove_from_points(&seeds, &constraint_set);

    let cdt_triangles = cdt.triangles();

    let mut cdt_to_input: DetHashMap<usize, usize> = DetHashMap::default();
    for (input_idx, &cdt_idx) in cdt_indices.iter().enumerate() {
        cdt_to_input.entry(cdt_idx).or_insert(input_idx);
    }

    // Constraint recovery may have inserted Steiner points (midpoint splits
    // of a constraint whose flip recovery stalled). Triangles touching them
    // must NOT be dropped — that leaves a fan-shaped hole in the face — so
    // Steiner vertices are appended after the input points and returned to
    // the caller for 3D lifting.
    let mut steiner: Vec<remus_math::vec::Point2> = Vec::new();
    let mut result = Vec::with_capacity(cdt_triangles.len());
    for &(v0, v1, v2) in &cdt_triangles {
        let mut ids = [0usize; 3];
        for (slot, &cv) in ids.iter_mut().zip([v0, v1, v2].iter()) {
            *slot = if let Some(&input_idx) = cdt_to_input.get(&cv) {
                input_idx
            } else {
                let idx = pts2d.len() + steiner.len();
                steiner.push(cdt.vertices()[cv]);
                cdt_to_input.insert(cv, idx);
                idx
            };
        }
        result.push((ids[0], ids[1], ids[2]));
    }

    Ok((result, steiner))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::{MAX_CONSTRAINT_INDEX_ENTRIES, MAX_CYLINDER_GRID_POINTS, cylinder_grid_rows};

    /// #2375 review (round 6): an analytic grid held to a triangle allowance
    /// knows its triangles before it makes them. For every row kind (quads,
    /// a fan at either or both ends) and one to three rows, the grid meshes
    /// bit for bit as without an allowance given exactly its triangles, and
    /// one fewer declines it before anything is made; outside a scope it is
    /// held to nothing, and two grids in one scope share it.
    #[test]
    fn analytic_grid_allowance_is_exact_and_taken_before_the_mesh() {
        use super::{AnalyticKind, tessellate_analytic, with_triangle_allowance};
        type Kind = fn() -> AnalyticKind;
        use remus_math::surfaces::SphericalSurface;
        use remus_math::vec::Point3;
        let sphere = SphericalSurface::new(Point3::new(1.0, -2.0, 0.5), 3.0).unwrap();
        let (u, v) = ((0.0, 5.0), (-1.2, 1.4));
        let kinds: [(&str, Kind); 4] = [
            ("quads", || AnalyticKind::General),
            ("apex", || AnalyticKind::ConeApex),
            ("top pole", || AnalyticKind::VMaxPole),
            ("poles", || AnalyticKind::SpherePole),
        ];
        for (name, kind) in kinds {
            for nv in 1..=3 {
                let free = tessellate_analytic(&sphere, u, v, 7, nv, kind()).unwrap();
                let triangles = free.mesh.indices.len() / 3;
                let (held, declined) = with_triangle_allowance(triangles, || {
                    tessellate_analytic(&sphere, u, v, 7, nv, kind())
                });
                let held = held.unwrap();
                assert!(!declined, "{name}, {nv} rows");
                assert_eq!(held.mesh.indices, free.mesh.indices);
                assert_eq!(held.mesh.positions, free.mesh.positions);
                let (short, declined) = with_triangle_allowance(triangles - 1, || {
                    tessellate_analytic(&sphere, u, v, 7, nv, kind())
                });
                assert!(short.is_err() && declined, "{name}, {nv} rows");
                let (twice, declined) = with_triangle_allowance(2 * triangles - 1, || {
                    tessellate_analytic(&sphere, u, v, 7, nv, kind())?;
                    tessellate_analytic(&sphere, u, v, 7, nv, kind())
                });
                assert!(twice.is_err() && declined, "{name}, {nv} rows");
            }
        }
        assert!(tessellate_analytic(&sphere, u, v, 7, 2, AnalyticKind::General).is_ok());
        // A scope restores the one around it, also once it declined.
        let (inner, outer_declined) = with_triangle_allowance(100, || {
            let (_, declined) = with_triangle_allowance(0, || {
                tessellate_analytic(&sphere, u, v, 7, 2, AnalyticKind::General)
            });
            assert!(declined);
            tessellate_analytic(&sphere, u, v, 7, 2, AnalyticKind::General)
        });
        assert!(inner.is_ok() && !outer_declined);
    }

    /// #2375 review (round 6): a planar face held to a triangle allowance takes
    /// its outline's samples less two (and two more for each hole) before it
    /// is triangulated. A cylinder's cap and a block's top bored through by a
    /// cylinder, at two deflections: given exactly the triangles each meshes
    /// into they mesh bit for bit as without an allowance, and one fewer
    /// declines them before they are triangulated.
    #[test]
    fn planar_triangle_allowance_is_exact_and_taken_before_the_mesh() {
        #![allow(clippy::unwrap_used)]
        use super::with_triangle_allowance;
        use remus_math::mat::Mat4;
        use remus_topology::Topology;
        use remus_topology::face::FaceSurface;
        let mut topo = Topology::new();
        let rod = crate::primitives::make_cylinder(&mut topo, 2.0, 5.0).unwrap();
        let block = crate::primitives::make_box(&mut topo, 10.0, 10.0, 4.0).unwrap();
        let bore = crate::primitives::make_cylinder(&mut topo, 1.5, 6.0).unwrap();
        crate::transform::transform_solid(&mut topo, bore, &Mat4::translation(5.0, 5.0, -1.0))
            .unwrap();
        let bored = crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, block, bore)
            .unwrap();
        let mut planes = Vec::new();
        for solid in [rod, bored] {
            for face in remus_topology::explorer::solid_faces(&topo, solid).unwrap() {
                if matches!(
                    topo.face(face).unwrap().surface(),
                    FaceSurface::Plane { .. }
                ) {
                    planes.push(face);
                }
            }
        }
        let holed = planes
            .iter()
            .filter(|&&f| !topo.face(f).unwrap().inner_wires().is_empty())
            .count();
        assert!(planes.len() >= 4 && holed >= 2, "{planes:?}");
        for &face in &planes {
            for deflection in [0.1, 0.01] {
                let mesh = || crate::tessellate::tessellate_with_uvs(&topo, face, deflection);
                let free = mesh().unwrap();
                let triangles = free.mesh.indices.len() / 3;
                let (held, declined) = with_triangle_allowance(triangles, mesh);
                let held = held.unwrap();
                assert!(!declined, "{face:?} at {deflection}");
                assert_eq!(held.mesh.indices, free.mesh.indices);
                assert_eq!(held.mesh.positions, free.mesh.positions);
                let (short, declined) = with_triangle_allowance(triangles - 1, mesh);
                assert!(short.is_err() && declined, "{face:?} at {deflection}");
            }
        }
    }

    #[test]
    fn native_apex_rim_requires_one_connected_non_backtracking_full_turn() {
        use remus_math::curves::Circle3D;
        use remus_math::vec::{Point3, Vec3};
        use remus_topology::Topology;
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::OrientedEdge;
        use std::f64::consts::{FRAC_PI_2, PI, TAU};

        let mut topo = Topology::new();
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        let a = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let b = topo.add_vertex(Vertex::new(circle.evaluate(1.5 * PI), 1e-7));
        let mut major = Edge::new(a, b, EdgeCurve::Circle(circle.clone()));
        major.set_trim(Some((0.0, 1.5 * PI)));
        let major = topo.add_edge(major);
        let mut minor = Edge::new(b, a, EdgeCurve::Circle(circle.clone()));
        minor.set_trim(Some((1.5 * PI, TAU)));
        let minor = topo.add_edge(minor);
        let full = [
            OrientedEdge::new(major, true),
            OrientedEdge::new(minor, true),
        ];
        assert!(super::is_closed_full_turn_circle_rim(&topo, &full).unwrap());
        let reverse = [
            OrientedEdge::new(minor, false),
            OrientedEdge::new(major, false),
        ];
        assert!(super::is_closed_full_turn_circle_rim(&topo, &reverse).unwrap());

        let mut back = Edge::new(b, a, EdgeCurve::Circle(circle.clone()));
        back.set_trim(Some((1.5 * PI, 0.0)));
        let back = topo.add_edge(back);
        let backtracking = [
            OrientedEdge::new(major, true),
            OrientedEdge::new(back, true),
        ];
        assert!(!super::is_closed_full_turn_circle_rim(&topo, &backtracking).unwrap());
        // A closed endpoint and compatibility flag do not certify a full trim.
        for trim in [None, Some((0.0, FRAC_PI_2))] {
            let mut forged = Edge::new(a, a, EdgeCurve::Circle(circle.clone()));
            forged.set_trim(trim);
            let forged = topo.add_edge(forged);
            assert!(
                !super::is_closed_full_turn_circle_rim(&topo, &[OrientedEdge::new(forged, true)])
                    .unwrap()
            );
        }
        let disconnected = [
            OrientedEdge::new(major, true),
            OrientedEdge::new(minor, false),
        ];
        assert!(!super::is_closed_full_turn_circle_rim(&topo, &disconnected).unwrap());
    }

    /// B275: a boolean that splits a native rim can rebuild some arcs on a
    /// carrier whose radius is an ulp off (2.0000000000000004 for r2). The
    /// pieces still trace one circle, so the rim stays a full turn; a carrier
    /// off by more than the linear tolerance does not.
    #[test]
    fn native_apex_rim_accepts_split_carriers_within_linear_tolerance() {
        use remus_math::curves::Circle3D;
        use remus_math::vec::{Point3, Vec3};
        use remus_topology::Topology;
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::OrientedEdge;
        use std::f64::consts::{PI, TAU};

        let centre = Point3::new(0.0, 0.0, 0.0);
        let axis = Vec3::new(0.0, 0.0, 1.0);
        let rim = |minor_radius: f64| {
            let mut topo = Topology::new();
            let circle = Circle3D::new(centre, axis, 2.0).unwrap();
            let rebuilt = Circle3D::new(centre, axis, minor_radius).unwrap();
            let a = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
            let b = topo.add_vertex(Vertex::new(circle.evaluate(PI), 1e-7));
            let mut major = Edge::new(a, b, EdgeCurve::Circle(circle));
            major.set_trim(Some((0.0, PI)));
            let major = topo.add_edge(major);
            let mut minor = Edge::new(b, a, EdgeCurve::Circle(rebuilt));
            minor.set_trim(Some((PI, TAU)));
            let minor = topo.add_edge(minor);
            let uses = [
                OrientedEdge::new(major, true),
                OrientedEdge::new(minor, true),
            ];
            super::is_closed_full_turn_circle_rim(&topo, &uses).unwrap()
        };
        assert!(rim(2.0));
        assert!(rim(2.0_f64.next_up()));
        assert!(!rim(2.0 + 1e-5));
    }

    /// A split rim whose arcs agree within the linear tolerance but not in
    /// height (one arc's carrier 6e-8 up the axis, its radius shrunk to stay
    /// on the cone) passes the rim check, yet spreads the rim over more `v`
    /// than the apex synthesis admits. Dropping the seam then would leave the
    /// chart without its tip; the mesher keeps the face's own outer wire and
    /// still meshes up to the apex.
    #[test]
    fn apex_chart_keeps_the_seam_when_a_tolerant_rim_spreads_in_height() {
        use crate::boolean::{BooleanOp, boolean_with_context};
        use crate::primitives::{make_box, make_cone, make_cylinder};
        use crate::transform::transform_solid;
        use remus_math::context::{FallbackPolicy, OperationContext};
        use remus_math::curves::Circle3D;
        use remus_math::mat::Mat4;
        use remus_math::vec::Vec3;
        use remus_topology::Topology;
        use remus_topology::edge::EdgeCurve;
        use remus_topology::face::FaceSurface;

        let exact = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
        let mut topo = Topology::new();
        let cone = make_cone(&mut topo, 2.0, 0.0, 4.0).unwrap();
        let block = make_box(&mut topo, 6.0, 1.0, 1.0).unwrap();
        transform_solid(&mut topo, block, &Mat4::translation(-3.0, -0.5, -1.0)).unwrap();
        let base = boolean_with_context(&mut topo, BooleanOp::Fuse, cone, block, &exact)
            .unwrap()
            .solid;
        let rod = make_cylinder(&mut topo, 0.3, 3.0).unwrap();
        let placement = Mat4::translation(0.0, 0.0, 1.5)
            * Mat4::rotation_z(1.0)
            * Mat4::rotation_y(std::f64::consts::FRAC_PI_2);
        transform_solid(&mut topo, rod, &placement).unwrap();
        let solid = boolean_with_context(&mut topo, BooleanOp::Fuse, base, rod, &exact)
            .unwrap()
            .solid;
        let wall = remus_topology::explorer::solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Cone(_)))
            .unwrap();
        let face = topo.face(wall).unwrap().clone();
        let FaceSurface::Cone(carrier) = face.surface().clone() else {
            unreachable!()
        };
        let apex = carrier.apex();
        let mesh = |topo: &Topology| {
            super::tessellate_revolved_with_holes(
                topo,
                &face,
                &carrier,
                super::super::nurbs::cone_chart_radius(topo, &face, &carrier),
                0.05,
                remus_math::chord::DEFAULT_ANGULAR_TOL,
                None,
                Some((0.0, apex)),
            )
            .unwrap()
            .mesh
        };
        let reaches_apex = |mesh: &crate::tessellate::TriangleMesh| {
            mesh.positions.iter().any(|p| (*p - apex).length() < 1e-9)
        };
        assert!(
            reaches_apex(&mesh(&topo)),
            "the unperturbed wall meshes to its tip"
        );

        // Lift the arc after the first one (an interior arc of the split rim).
        let arc = topo.wire(face.outer_wire()).unwrap().edges()[1].edge();
        let EdgeCurve::Circle(circle) = topo.edge(arc).unwrap().curve().clone() else {
            unreachable!("the rim is split into circle arcs");
        };
        let lifted = Circle3D::with_axes(
            circle.center() + Vec3::new(0.0, 0.0, 6e-8),
            circle.normal(),
            circle.radius() - 3e-8,
            circle.u_axis(),
            circle.v_axis(),
        )
        .unwrap();
        let trim = topo.edge(arc).unwrap().trim();
        let edge = topo.edge_mut(arc).unwrap();
        edge.set_curve(EdgeCurve::Circle(lifted));
        edge.set_trim(trim);
        let uses: Vec<_> = topo
            .wire(face.outer_wire())
            .unwrap()
            .edges()
            .iter()
            .copied()
            .filter(|oe| matches!(topo.edge(oe.edge()).unwrap().curve(), EdgeCurve::Circle(_)))
            .collect();
        assert!(
            super::is_closed_full_turn_circle_rim(&topo, &uses).unwrap(),
            "the lifted arc stays within the rim check's tolerance"
        );
        assert!(
            reaches_apex(&mesh(&topo)),
            "the lifted rim keeps the wall's tip"
        );
    }

    #[test]
    fn saddle_diagonal_inside_a_removed_pocket_needs_no_grid_budget() {
        use remus_math::cdt::Cdt;
        use remus_math::vec::Point2;

        // Only the diagonal spans more than one allowed arc without being
        // constrained. Both triangles lie inside the rectangular cutout.
        let rim = [
            Point2::new(0.0, 0.0),
            Point2::new(2.0, 0.0),
            Point2::new(2.0, 1.0),
            Point2::new(0.0, 1.0),
        ];
        let mut cdt = Cdt::with_capacity(super::compute_cdt_bounds(&rim), rim.len());
        let ids = cdt.insert_points_hilbert(&rim).unwrap();
        let mut segments = Vec::new();
        for i in 0..rim.len() {
            let j = (i + 1) % rim.len();
            cdt.insert_constraint(ids[i], ids[j]).unwrap();
            segments.push((rim[i], rim[j]));
        }
        let constraints = super::ConstraintIndex::new(segments, (0.0, 1.0), 1e-9).unwrap();
        let saddle = vec![true; cdt.vertices().len()];
        let pocket = super::PocketIndex::new(&rim);
        let refine = |budget, remove| {
            super::saddle_support(&cdt, &saddle, &constraints, 1.5, budget, |mid| {
                !(remove && pocket.contains(mid))
            })
        };
        assert!(refine(0, true).unwrap().is_empty());
        assert!(matches!(
            refine(0, false),
            Err(crate::OperationsError::InvalidInput { .. })
        ));
        assert_eq!(refine(1, false).unwrap(), vec![Point2::new(1.0, 0.5)]);
    }

    #[test]
    fn cylinder_grid_rows_accepts_bounded_grid() {
        assert_eq!(cylinder_grid_rows(0.5, 10.0, 18).unwrap(), 20);
    }

    #[test]
    fn interior_point_on_constraint_is_detected() {
        use remus_math::vec::Point2;
        let segments = vec![
            (Point2::new(0.0, 0.0), Point2::new(2.0, 0.0)),
            (Point2::new(2.0, 0.0), Point2::new(2.0, 1.0)),
        ];
        let index = super::ConstraintIndex::new(segments, (-1.0, 2.0), 1e-9).unwrap();
        assert!(index.contains(Point2::new(1.0, 0.0)));
        assert!(index.contains(Point2::new(2.0, 0.5)));
        assert!(index.contains(Point2::new(2.0, 1.0)));
        assert!(!index.contains(Point2::new(1.0, 1e-6)));
        assert!(!index.contains(Point2::new(3.0, 0.0)));
        assert!(!index.contains(Point2::new(1.0, 1.5)));
    }

    #[test]
    fn constraint_index_bounds_long_segment_amplification() {
        use remus_math::vec::Point2;

        let segments = vec![(Point2::new(0.0, 0.0), Point2::new(1.0, 1.0)); 20_000];
        let index = super::ConstraintIndex::new(segments, (0.0, 1.0), 1e-9).unwrap();
        let entries: usize = index.buckets.iter().map(Vec::len).sum();

        assert!(entries <= MAX_CONSTRAINT_INDEX_ENTRIES);
        assert!(index.contains(Point2::new(0.5, 0.5)));
    }

    /// A deterministic stream of values in `[0, 1)`.
    fn unit_stream(mut state: u64) -> impl FnMut() -> f64 {
        move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            #[allow(clippy::cast_precision_loss)]
            let unit = (state >> 11) as f64 / (1_u64 << 53) as f64;
            unit
        }
    }

    /// The bucketed pocket query against the scan of the whole outline it
    /// replaces, on outlines of every shape the wall chart can hold (round,
    /// folded back on themselves, with level and repeated edges), at points
    /// in general position, on the rows of the outline's own vertices, on
    /// the vertices themselves and outside the outline's rows.
    #[test]
    fn pocket_index_answers_like_the_whole_outline_scan() {
        use remus_math::predicates::point_in_polygon;
        use remus_math::vec::Point2;

        let mut next = unit_stream(0x9E37_79B9_7F4A_7C15);
        let mut indexed = 0_usize;
        let mut inside = 0_usize;
        for case in 0..60 {
            let n = 3 + (next() * 400.0) as usize;
            let (cx, cy) = (next() * 20.0 - 10.0, next() * 2000.0 - 1000.0);
            let (rx, ry) = (0.1 + next() * 6.0, 0.1 + next() * 500.0);
            let mut polygon: Vec<Point2> = (0..n)
                .map(|i| {
                    #[allow(clippy::cast_precision_loss)]
                    let angle = std::f64::consts::TAU * i as f64 / n as f64;
                    // Every third outline is star-shaped, the next folds
                    // over itself, the last is a plain ellipse.
                    let radius = match case % 3 {
                        0 => 0.3 + 0.7 * next(),
                        1 => 1.0 + 0.5 * (7.0 * angle).sin(),
                        _ => 1.0,
                    };
                    let turn = if case % 3 == 1 { 2.0 * angle } else { angle };
                    Point2::new(
                        (rx * radius).mul_add(turn.cos(), cx),
                        (ry * radius).mul_add(turn.sin(), cy),
                    )
                })
                .collect();
            if case % 4 == 0 {
                // A level edge and a repeated vertex.
                let level = polygon[1].y();
                polygon[2] = Point2::new(polygon[2].x(), level);
                polygon.push(polygon[n - 1]);
            }
            let index = super::PocketIndex::new(&polygon);
            indexed += usize::from(!index.buckets.is_empty());
            let mut probes: Vec<Point2> = (0..400)
                .map(|_| {
                    Point2::new(
                        (3.0 * rx).mul_add(next() - 0.5, cx),
                        (3.0 * ry).mul_add(next() - 0.5, cy),
                    )
                })
                .collect();
            for &vertex in &polygon {
                probes.push(vertex);
                probes.push(Point2::new(cx, vertex.y()));
                probes.push(Point2::new(vertex.x() + 1e-9, vertex.y()));
            }
            for probe in probes {
                let expected = point_in_polygon(probe, &polygon);
                assert_eq!(
                    index.contains(probe),
                    expected,
                    "case {case} ({n} vertices) at {probe:?}"
                );
                inside += usize::from(expected);
            }
        }
        // The comparison is of the bucketed path, on both verdicts.
        assert_eq!(indexed, 60);
        assert!(inside > 5_000, "{inside} probes inside");
    }

    /// Edges that each run the outline's whole height would be repeated in
    /// every bucket: the index shrinks to fit its budget and still answers
    /// like the scan. Degenerate outlines are scanned whole.
    #[test]
    fn pocket_index_bounds_long_edge_amplification() {
        use remus_math::predicates::point_in_polygon;
        use remus_math::vec::Point2;

        let zigzag: Vec<Point2> = (0..20_000)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let x = i as f64;
                Point2::new(x, if i % 2 == 0 { 0.0 } else { 1.0 })
            })
            .collect();
        let index = super::PocketIndex::new(&zigzag);
        let entries: usize = index.buckets.iter().map(Vec::len).sum();
        assert!(entries <= MAX_CONSTRAINT_INDEX_ENTRIES);
        assert!(!index.buckets.is_empty());
        let mut next = unit_stream(0x2545_F491_4F6C_DD1D);
        for _ in 0..200 {
            let probe = Point2::new(next() * 20_000.0, next() * 1.2 - 0.1);
            assert_eq!(index.contains(probe), point_in_polygon(probe, &zigzag));
        }

        let level = [
            Point2::new(0.0, 2.0),
            Point2::new(1.0, 2.0),
            Point2::new(2.0, 2.0),
        ];
        let not_finite = [
            Point2::new(0.0, 0.0),
            Point2::new(1.0, f64::NAN),
            Point2::new(2.0, 1.0),
        ];
        for outline in [&level[..], &not_finite[..], &level[..2]] {
            let index = super::PocketIndex::new(outline);
            assert!(index.buckets.is_empty());
            for probe in [Point2::new(0.5, 2.0), Point2::new(1.0, 0.5)] {
                assert_eq!(index.contains(probe), point_in_polygon(probe, outline));
            }
        }
    }

    #[test]
    fn cylinder_grid_rows_rejects_excessive_work() {
        let error = cylinder_grid_rows(1.0e-9, 1.0, 18).unwrap_err();
        assert!(
            error
                .to_string()
                .contains(&format!("{MAX_CYLINDER_GRID_POINTS}-point work limit"))
        );
    }
}

#[cfg(test)]
mod hole_seed_tests {
    use super::hole_removal_seeds;
    use remus_math::vec::Point2;

    #[test]
    fn concentric_wires_keep_even_odd_parity_at_scale() {
        let wire_count = 1_000;
        let mut points = Vec::with_capacity(wire_count * 3);
        let mut ranges = Vec::with_capacity(wire_count);
        for i in 0..wire_count {
            let radius = (wire_count - i) as f64;
            let start = points.len();
            points.extend([
                Point2::new(0.0, radius),
                Point2::new(-radius, -radius),
                Point2::new(radius, -radius),
            ]);
            ranges.push((start, points.len()));
        }

        let seeds = hole_removal_seeds(&points, &ranges).unwrap_or_default();

        assert_eq!(seeds.len(), wire_count / 2);
    }
}

/// B19 mutation oracles for the 2D helpers. Every oracle is computed here,
/// independently of the code under test: shoelace area, per-triangle
/// orientation, and a crossing-number point-in-polygon for the centroids.
#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod polygon_oracle_tests {
    use remus_math::vec::Point2;

    use super::{
        ConstraintIndex, MAX_EAR_CLIP_POINT_TESTS, ear_clip_triangulate,
        triangulation_covers_polygon,
    };

    fn shoelace_twice(points: &[Point2]) -> f64 {
        let n = points.len();
        (0..n)
            .map(|i| {
                let (a, b) = (points[i], points[(i + 1) % n]);
                a.x() * b.y() - b.x() * a.y()
            })
            .sum()
    }

    fn tri_twice(a: Point2, b: Point2, c: Point2) -> f64 {
        (b.x() - a.x()) * (c.y() - a.y()) - (c.x() - a.x()) * (b.y() - a.y())
    }

    fn inside(polygon: &[Point2], p: Point2) -> bool {
        let n = polygon.len();
        let mut odd = false;
        for i in 0..n {
            let (a, b) = (polygon[i], polygon[(i + 1) % n]);
            if (a.y() > p.y()) != (b.y() > p.y()) {
                let x = a.x() + (p.y() - a.y()) / (b.y() - a.y()) * (b.x() - a.x());
                if p.x() < x {
                    odd = !odd;
                }
            }
        }
        odd
    }

    /// A simple polygon's triangulation tiles it: n - 2 triangles, all wound
    /// like the polygon, areas summing to its area, centroids inside it.
    fn assert_tiles(polygon: &[Point2], indices: &[u32]) {
        assert_eq!(indices.len(), 3 * (polygon.len() - 2));
        let area = shoelace_twice(polygon);
        let mut sum = 0.0;
        for t in indices.chunks_exact(3) {
            let [a, b, c] = [0, 1, 2].map(|k| polygon[t[k] as usize]);
            let twice = tri_twice(a, b, c);
            assert!(
                twice * area > 0.0,
                "triangle {t:?} is wound against the polygon"
            );
            sum += twice;
            let centroid =
                Point2::new((a.x() + b.x() + c.x()) / 3.0, (a.y() + b.y() + c.y()) / 3.0);
            assert!(
                inside(polygon, centroid),
                "triangle {t:?} lies outside the polygon"
            );
        }
        assert!(
            (sum - area).abs() <= 1e-12 * area.abs(),
            "triangles cover {sum}, polygon {area}"
        );
    }

    /// An arrow whose first vertex is reflex, then a comb: both have ears
    /// that contain other vertices, which the ear test must refuse.
    fn concave_ccw_polygons() -> Vec<Vec<Point2>> {
        let arrow = vec![
            Point2::new(2.0, 1.0),
            Point2::new(0.0, 0.0),
            Point2::new(4.0, 0.0),
            Point2::new(4.0, 4.0),
            Point2::new(0.0, 4.0),
            Point2::new(2.0, 3.0),
            Point2::new(1.0, 2.0),
        ];
        let mut comb = vec![Point2::new(0.0, 0.0), Point2::new(9.0, 0.0)];
        for k in (0..4).rev() {
            let x = 2.0 * f64::from(k) + 1.0;
            comb.extend([
                Point2::new(x + 1.0, 5.0),
                Point2::new(x + 0.5, 5.0),
                Point2::new(x + 0.5, 1.0),
                Point2::new(x, 1.0),
            ]);
        }
        comb.push(Point2::new(0.0, 5.0));
        vec![arrow, comb]
    }

    #[test]
    fn ear_clipping_tiles_concave_polygons_in_both_windings() {
        for ccw in concave_ccw_polygons() {
            assert!(shoelace_twice(&ccw) > 0.0);
            let indices = ear_clip_triangulate(&ccw).expect("simple CCW polygon must clip");
            assert_tiles(&ccw, &indices);

            let cw: Vec<Point2> = ccw.iter().rev().copied().collect();
            let indices = ear_clip_triangulate(&cw).expect("simple CW polygon must clip");
            assert_tiles(&cw, &indices);
        }
    }

    /// Past the documented point-test budget the clipper hands back to the
    /// constant-work fallback instead of running on: a convex n-gon costs
    /// about n²/2 containment tests.
    #[test]
    fn ear_clipping_declines_past_its_work_budget() {
        let n = 4_600_usize;
        assert!(n * n / 2 > MAX_EAR_CLIP_POINT_TESTS);
        #[allow(clippy::cast_precision_loss)]
        let polygon: Vec<Point2> = (0..n)
            .map(|i| {
                let t = std::f64::consts::TAU * i as f64 / n as f64;
                Point2::new(t.cos(), t.sin())
            })
            .collect();
        assert!(ear_clip_triangulate(&polygon).is_none());
        // Well inside the budget the same shape clips.
        let small: Vec<Point2> = polygon.iter().step_by(100).copied().collect();
        assert_tiles(&small, &ear_clip_triangulate(&small).unwrap());
    }

    #[test]
    fn coverage_check_rejects_malformed_and_partial_triangulations() {
        let square = [
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(1.0, 1.0),
            Point2::new(0.0, 1.0),
        ];
        assert!(triangulation_covers_polygon(&square, &[0, 1, 2, 0, 2, 3]));
        // Half the square: consistent winding, half the area.
        assert!(!triangulation_covers_polygon(&square, &[0, 1, 2]));
        // An index past the polygon, in a well-formed triple.
        assert!(!triangulation_covers_polygon(&square, &[0, 1, 2, 0, 2, 4]));
        // A dangling index.
        assert!(!triangulation_covers_polygon(
            &square,
            &[0, 1, 2, 0, 2, 3, 1]
        ));
    }

    /// A polygon that crosses itself has no tiling; the clipper must say so
    /// rather than hand back triangles that overlap or leave its lobes.
    #[test]
    fn ear_clipping_refuses_a_self_crossing_polygon() {
        // A bow tie with unequal lobes, so its signed area is not zero.
        let bow = [
            Point2::new(0.0, 0.0),
            Point2::new(4.0, 3.0),
            Point2::new(4.0, 0.0),
            Point2::new(0.0, 2.0),
        ];
        if let Some(indices) = ear_clip_triangulate(&bow) {
            let area = shoelace_twice(&bow);
            let sum: f64 = indices
                .chunks_exact(3)
                .map(|t| {
                    tri_twice(bow[t[0] as usize], bow[t[1] as usize], bow[t[2] as usize]).abs()
                })
                .sum();
            panic!(
                "self-crossing polygon clipped: |triangles| {sum} vs |shoelace| {}",
                area.abs()
            );
        }
    }

    /// Points exactly one tolerance from a segment, on each side, and on a
    /// zero-length segment, are on the constraint (`<=` in the distance
    /// test). Offsets are dyadic so every coordinate is exact.
    #[test]
    fn constraint_index_counts_points_at_exactly_the_tolerance() {
        let tol = 0.25;
        let vertical = (Point2::new(1.0, 2.0), Point2::new(1.0, 3.0));
        let horizontal = (Point2::new(4.0, 6.0), Point2::new(5.0, 6.0));
        let degenerate = (Point2::new(7.0, 5.0), Point2::new(7.0, 5.0));
        let index =
            ConstraintIndex::new(vec![vertical, horizontal, degenerate], (2.0, 6.0), tol).unwrap();
        for p in [
            Point2::new(0.75, 2.5),
            Point2::new(1.25, 2.5),
            Point2::new(4.5, 5.75),
            Point2::new(4.5, 6.25),
            Point2::new(7.0, 5.0),
            Point2::new(7.25, 5.0),
        ] {
            assert!(index.contains(p), "{p:?} is within {tol} of a constraint");
        }
        for p in [
            Point2::new(0.5, 2.5),
            Point2::new(4.5, 5.5),
            Point2::new(7.5, 5.0),
        ] {
            assert!(
                !index.contains(p),
                "{p:?} is farther than {tol} from every constraint"
            );
        }
    }

    /// Bucketing is an acceleration only: the answer must not change when
    /// the whole configuration moves in `v`, including a point on the top
    /// rim of the range, which falls exactly on the last bucket's far edge.
    #[test]
    fn constraint_index_answer_is_translation_invariant_in_v() {
        for shift in [0.0, 10.0, -37.5] {
            let segments: Vec<_> = (0..64)
                .map(|k| {
                    let v = f64::from(k) + shift;
                    (Point2::new(0.0, v), Point2::new(1.0, v))
                })
                .collect();
            let index = ConstraintIndex::new(segments, (shift, 63.0 + shift), 1e-9).unwrap();
            for k in [0, 17, 40, 63] {
                let v = f64::from(k) + shift;
                assert!(
                    index.contains(Point2::new(0.5, v)),
                    "shift {shift}: row {k}"
                );
                assert!(
                    !index.contains(Point2::new(0.5, v + 0.5)),
                    "shift {shift}: gap above {k}"
                );
            }
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod winding_tests {
    use super::{cdt_triangulate_simple, winding_opposes_normal};
    use remus_math::vec::{Point3, Vec3};

    /// A face of a mesh-fallback fuse (#2091): a 0.24 × 1.46 rectangle
    /// 2e3 from the origin, its long sides sampled at seven collinear
    /// points each, and its stored plane normal. The outline runs with the
    /// normal (positive Newell area along it).
    // Coordinates as the fallback wrote them, bit for bit.
    #[allow(clippy::inconsistent_digit_grouping)]
    fn thin_far_rectangle() -> (Vec<Point3>, Vec3) {
        let p = |x, y, z| Point3::new(x, y, z);
        let outline = vec![
            p(
                1001.150_572_995_979_6,
                -2002.342_846_668_141_9,
                500.668_975_447_733_94,
            ),
            p(
                1001.150_572_995_979_4,
                -2002.554_587_595_665,
                500.978_476_303_325_07,
            ),
            p(
                1001.150_572_995_979_6,
                -2002.766_328_523_188_1,
                501.287_977_158_916_25,
            ),
            p(
                1000.961_910_313_256_9,
                -2002.928_629_520_771,
                501.176_941_072_439_43,
            ),
            p(
                1000.961_910_313_256_8,
                -2002.716_888_593_247_9,
                500.867_440_216_848_3,
            ),
            p(
                1000.961_910_313_256_9,
                -2002.505_147_665_725,
                500.557_939_361_257_2,
            ),
            p(
                1000.961_910_313_256_8,
                -2002.293_406_738_201_4,
                500.248_438_505_665_94,
            ),
            p(
                1000.961_910_313_256_9,
                -2002.081_665_810_678_7,
                499.938_937_650_074_9,
            ),
            p(
                1000.961_910_313_256_8,
                -2001.869_924_883_155_1,
                499.629_436_794_483_7,
            ),
            p(
                1000.961_910_313_256_9,
                -2001.658_183_955_631_8,
                499.319_935_938_892_5,
            ),
            p(
                1001.150_572_995_979_8,
                -2001.495_882_958_049_6,
                499.430_972_025_369_44,
            ),
            p(
                1001.150_572_995_979_4,
                -2001.707_623_885_572_5,
                499.740_472_880_960_57,
            ),
            p(
                1001.150_572_995_979_6,
                -2001.919_364_813_095_6,
                500.049_973_736_551_75,
            ),
            p(
                1001.150_572_995_979_5,
                -2002.131_105_740_618_5,
                500.359_474_592_142_7,
            ),
        ];
        let normal = Vec3::new(
            0.721_607_020_161_612_6,
            -0.571_382_241_526_379,
            -0.390_903_623_060_427_86,
        );
        (outline, normal)
    }

    fn along(points: &[Point3], indices: &[u32], normal: Vec3) -> f64 {
        indices
            .chunks_exact(3)
            .map(|t| {
                let (a, b, c) = (
                    points[t[0] as usize],
                    points[t[1] as usize],
                    points[t[2] as usize],
                );
                (b - a).cross(c - a).dot(normal)
            })
            .sum()
    }

    #[test]
    fn a_thin_far_face_is_wound_by_its_whole_triangulation() {
        let (outline, normal) = thin_far_rectangle();
        let indices = cdt_triangulate_simple(&outline, normal);
        assert_eq!(indices.len(), 3 * (outline.len() - 2));
        let total = along(&outline, &indices, normal);
        // The triangulation runs with the normal, as the outline does: its
        // whole area says so (twice 0.613).
        assert!(total > 1.0, "total {total}");
        assert!(!winding_opposes_normal(
            indices.chunks_exact(3).map(|t| (
                outline[t[0] as usize],
                outline[t[1] as usize],
                outline[t[2] as usize]
            )),
            normal
        ));
        // Read alone, the first triangle (a sliver between collinear
        // samples) says the opposite: the reading that wound the face
        // backwards.
        let first = along(&outline, &indices[..3], normal);
        assert!(first < 0.0, "first triangle {first}");
    }

    #[test]
    fn an_empty_triangulation_keeps_its_winding() {
        assert!(!winding_opposes_normal(
            std::iter::empty(),
            Vec3::new(0.0, 0.0, 1.0)
        ));
    }
}
