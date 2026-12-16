// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Phase EE: Edge-edge intersection detection.
//!
//! Finds intersection points and overlapping segments between edges
//! from the two solids. Creates new vertices at crossing points and
//! adds extra paves to both edges.

use crate::ds::{GfaArena, Interference, Pave};
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;

use super::helpers::{add_pave_to_edge, find_nearby_pave_vertex};
use crate::error::AlgoError;

/// Detect edge-edge intersections between the two solids.
///
/// For each `(ea, eb)` pair where `ea` belongs to `solid_a` and `eb` to
/// `solid_b`, find intersection points. When a crossing coincides with
/// an existing vertex, add paves to both edges. When no existing vertex
/// is near, record the interference for the later `MakeSplitEdges` phase.
///
/// # Errors
///
/// Returns [`AlgoError`] if any topology lookup fails.
#[allow(clippy::too_many_lines)]
pub fn perform(
    topo: &mut Topology,
    solid_a: SolidId,
    solid_b: SolidId,
    tol: Tolerance,
    arena: &mut GfaArena,
) -> Result<(), AlgoError> {
    let _phase = crate::perf::phase(crate::perf::PhaseKind::Ee);
    let edges_a = remus_topology::explorer::solid_edges(topo, solid_a)?;
    let edges_b = remus_topology::explorer::solid_edges(topo, solid_b)?;

    // Collect edge data up front to avoid repeated lookups
    let data_a = collect_edge_data(topo, &edges_a, tol.linear)?;
    let data_b = collect_edge_data(topo, &edges_b, tol.linear)?;

    for (idx_a, (&ea_id, ea_data)) in edges_a.iter().zip(data_a.iter()).enumerate() {
        for (idx_b, (&eb_id, eb_data)) in edges_b.iter().zip(data_b.iter()).enumerate() {
            crate::perf::bump_ee_pair_visited();
            // Avoid duplicates when both edges are in both solids
            if ea_id == eb_id {
                continue;
            }

            let acceptance = super::helpers::tolerance_band(
                tol.linear,
                [ea_data.tolerance_excess, eb_data.tolerance_excess],
            )?;

            if !aabbs_overlap(
                &ea_data.bbox_min,
                &ea_data.bbox_max,
                &eb_data.bbox_min,
                &eb_data.bbox_max,
                acceptance,
            ) {
                continue;
            }

            crate::perf::bump_ee_pair_surviving();
            let crossings =
                find_edge_edge_crossings(topo, ea_id, ea_data, eb_id, eb_data, tol, acceptance)?;

            for (t_a, t_b, point) in crossings {
                let existing = find_nearby_pave_vertex(topo, arena, point, tol);

                let vertex_id = if let Some(vid) = existing {
                    vid
                } else {
                    topo.add_vertex(Vertex::new(point, tol.linear))
                };

                add_pave_to_edge(arena, ea_id, Pave::new(vertex_id, t_a));
                add_pave_to_edge(arena, eb_id, Pave::new(vertex_id, t_b));

                arena.interference.ee.push(Interference::EE {
                    e1: ea_id,
                    e2: eb_id,
                    new_vertex: Some(vertex_id),
                    common_pave_block: None,
                });

                log::debug!(
                    "EE: edges {ea_id:?}[{idx_a}] and {eb_id:?}[{idx_b}] cross at \
                     t_a={t_a:.6}, t_b={t_b:.6}",
                );
            }
        }
    }

    Ok(())
}

/// Pre-computed edge data for fast intersection checks.
struct EdgeData {
    /// Start vertex position.
    start_pos: Point3,
    /// End vertex position.
    end_pos: Point3,
    /// Start of parameter domain.
    t0: f64,
    /// End of parameter domain.
    t1: f64,
    /// Axis-aligned bounding box minimum corner.
    bbox_min: Point3,
    /// Axis-aligned bounding box maximum corner.
    bbox_max: Point3,
    /// Edge-tube contribution above the operation's global floor.
    tolerance_excess: f64,
}

/// Collect pre-computed data for a set of edges.
fn collect_edge_data(
    topo: &Topology,
    edges: &[EdgeId],
    tolerance_floor: f64,
) -> Result<Vec<EdgeData>, AlgoError> {
    let mut data = Vec::with_capacity(edges.len());
    for &eid in edges {
        let edge = topo.edge(eid)?;
        let start_pos = topo.vertex(edge.start())?.point();
        let end_pos = topo.vertex(edge.end())?.point();
        let (t0, t1) =
            super::helpers::authoritative_edge_domain(edge, eid, "edge-edge data collection")?;

        let n: usize = 16;
        let mut min = start_pos;
        let mut max = start_pos;
        for i in 0..=n {
            let t = t0 + (t1 - t0) * (i as f64 / n as f64);
            let pt = edge.curve().evaluate_with_endpoints(t, start_pos, end_pos);
            min = Point3::new(
                min.x().min(pt.x()),
                min.y().min(pt.y()),
                min.z().min(pt.z()),
            );
            max = Point3::new(
                max.x().max(pt.x()),
                max.y().max(pt.y()),
                max.z().max(pt.z()),
            );
        }

        data.push(EdgeData {
            start_pos,
            end_pos,
            t0,
            t1,
            bbox_min: min,
            bbox_max: max,
            tolerance_excess: super::helpers::edge_tolerance_excess(topo, eid, tolerance_floor)?,
        });
    }
    Ok(data)
}

/// Check if two AABBs overlap with tolerance padding.
fn aabbs_overlap(min_a: &Point3, max_a: &Point3, min_b: &Point3, max_b: &Point3, tol: f64) -> bool {
    min_a.x() <= max_b.x() + tol
        && max_a.x() >= min_b.x() - tol
        && min_a.y() <= max_b.y() + tol
        && max_a.y() >= min_b.y() - tol
        && min_a.z() <= max_b.z() + tol
        && max_a.z() >= min_b.z() - tol
}

/// Find crossing points between two edges.
///
/// Uses algebraic line-line intersection when both edges are lines,
/// and segment-pair sampling otherwise.
#[allow(clippy::too_many_lines)]
fn find_edge_edge_crossings(
    topo: &Topology,
    ea_id: EdgeId,
    ea: &EdgeData,
    eb_id: EdgeId,
    eb: &EdgeData,
    tol: Tolerance,
    acceptance: f64,
) -> Result<Vec<(f64, f64, Point3)>, AlgoError> {
    let edge_a = topo.edge(ea_id)?;
    let edge_b = topo.edge(eb_id)?;

    if matches!(edge_a.curve(), EdgeCurve::Line) && matches!(edge_b.curve(), EdgeCurve::Line) {
        return Ok(line_line_intersection(ea, eb, tol, acceptance));
    }

    // Coincident circles (same center/axis/radius): the arcs overlap along
    // a shared curve, not at isolated points. Like collinear parallel lines
    // (which return no crossings above), the overlap is handled by VE paves
    // at arc endpoints plus ForceInterfEE common blocks — sampling here
    // would emit a spurious crossing at every sample pair along the arc.
    if let (EdgeCurve::Circle(ca), EdgeCurve::Circle(cb)) = (edge_a.curve(), edge_b.curve())
        && (ca.radius() - cb.radius()).abs() < tol.linear
        && (ca.center() - cb.center()).length() < tol.linear
        && ca.normal().dot(cb.normal()).abs() > 1.0 - tol.angular
    {
        return Ok(Vec::new());
    }

    // Exact line-vs-circle: a line edge crossing an arc edge is extremely
    // common (every analytic corner arc of a body vs every straight tool
    // edge). The closed-form segment-circle solve replaces the 32×32 = 1024
    // segment-pair samples below with at most two candidate roots, which is
    // the dominant EE cost on solids with many cylindrical-corner arcs.
    if let EdgeCurve::Circle(circle) = edge_b.curve()
        && matches!(edge_a.curve(), EdgeCurve::Line)
    {
        return Ok(line_circle_intersection(
            ea, eb, circle, tol, acceptance, false,
        ));
    }
    if let EdgeCurve::Circle(circle) = edge_a.curve()
        && matches!(edge_b.curve(), EdgeCurve::Line)
    {
        return Ok(line_circle_intersection(
            eb, ea, circle, tol, acceptance, true,
        ));
    }

    let n: usize = 32;
    let mut crossings = Vec::new();

    let pts_a: Vec<SegmentEndpoint> = (0..=n)
        .map(|i| {
            let t = ea.t0 + (ea.t1 - ea.t0) * (i as f64 / n as f64);
            let pos = edge_a
                .curve()
                .evaluate_with_endpoints(t, ea.start_pos, ea.end_pos);
            SegmentEndpoint { t, pos }
        })
        .collect();

    let pts_b: Vec<SegmentEndpoint> = (0..=n)
        .map(|i| {
            let t = eb.t0 + (eb.t1 - eb.t0) * (i as f64 / n as f64);
            let pos = edge_b
                .curve()
                .evaluate_with_endpoints(t, eb.start_pos, eb.end_pos);
            SegmentEndpoint { t, pos }
        })
        .collect();

    let domain_a = (ea.t0.min(ea.t1) - tol.linear)..=(ea.t0.max(ea.t1) + tol.linear);
    let domain_b = (eb.t0.min(eb.t1) - tol.linear)..=(eb.t0.max(eb.t1) + tol.linear);

    for i in 0..n {
        for j in 0..n {
            // Quick distance check: if minimum endpoint distance exceeds
            // the sum of segment lengths + tolerance, skip.
            let min_dist = (pts_a[i].pos - pts_b[j].pos)
                .length()
                .min((pts_a[i].pos - pts_b[j + 1].pos).length())
                .min((pts_a[i + 1].pos - pts_b[j].pos).length())
                .min((pts_a[i + 1].pos - pts_b[j + 1].pos).length());

            let seg_len_a = (pts_a[i + 1].pos - pts_a[i].pos).length();
            let seg_len_b = (pts_b[j + 1].pos - pts_b[j].pos).length();

            if min_dist > seg_len_a + seg_len_b + acceptance {
                continue;
            }

            if let Some((t_a, t_b, _)) = closest_segment_pair(
                [&pts_a[i], &pts_a[i + 1]],
                [&pts_b[j], &pts_b[j + 1]],
                acceptance,
            ) && let Some((t_a, t_b, pt)) =
                refine_on_curves(edge_a.curve(), ea, edge_b.curve(), eb, t_a, t_b, acceptance)
                && domain_a.contains(&t_a)
                && domain_b.contains(&t_b)
            {
                // Deduplicate: skip if too close to existing crossing
                let is_dup = crossings
                    .iter()
                    .any(|&(ct_a, ct_b, _): &(f64, f64, Point3)| {
                        (t_a - ct_a).abs() < 1e-6 && (t_b - ct_b).abs() < 1e-6
                    });
                if !is_dup {
                    crossings.push((t_a, t_b, pt));
                }
            }
        }
    }

    Ok(crossings)
}

/// Settle a polyline crossing onto the true curves and keep it only where
/// they meet within `acceptance`.
///
/// The 32-sample polylines cut inside curved edges by their sagitta (0.06
/// on an r 12 rim), so a curve running up to a rim crosses the rim's polygon
/// short of the rim itself: a gear flank ending on its tip circle "crossed"
/// it 0.03 inside, minting a phantom vertex on both edges. Gauss-Newton on
/// both parameters, clamped to the edge domains, finds the true closest pair.
#[allow(clippy::many_single_char_names)]
fn refine_on_curves(
    curve_a: &EdgeCurve,
    ea: &EdgeData,
    curve_b: &EdgeCurve,
    eb: &EdgeData,
    mut t_a: f64,
    mut t_b: f64,
    acceptance: f64,
) -> Option<(f64, f64, Point3)> {
    let at_a = |t: f64| curve_a.evaluate_with_endpoints(t, ea.start_pos, ea.end_pos);
    let at_b = |t: f64| curve_b.evaluate_with_endpoints(t, eb.start_pos, eb.end_pos);
    let (lo_a, hi_a) = (ea.t0.min(ea.t1), ea.t0.max(ea.t1));
    let (lo_b, hi_b) = (eb.t0.min(eb.t1), eb.t0.max(eb.t1));
    let (h_a, h_b) = ((hi_a - lo_a) * 1e-7, (hi_b - lo_b) * 1e-7);
    if h_a <= 0.0 || h_b <= 0.0 {
        return None;
    }
    for _ in 0..30 {
        let r = at_a(t_a) - at_b(t_b);
        let da = (at_a((t_a + h_a).min(hi_a)) - at_a((t_a - h_a).max(lo_a)))
            * ((t_a + h_a).min(hi_a) - (t_a - h_a).max(lo_a)).recip();
        let db = (at_b((t_b + h_b).min(hi_b)) - at_b((t_b - h_b).max(lo_b)))
            * ((t_b + h_b).min(hi_b) - (t_b - h_b).max(lo_b)).recip();
        // Normal equations of min |A(t_a) - B(t_b)|² in (t_a, t_b).
        let (aa, ab, bb) = (da.dot(da), -da.dot(db), db.dot(db));
        let (ga, gb) = (da.dot(r), -db.dot(r));
        let det = aa.mul_add(bb, -(ab * ab));
        if det.abs() <= 1e-24 * aa * bb {
            break; // Parallel contact: keep the current pair.
        }
        let step_a = (ab * gb - bb * ga) / det;
        let step_b = (ab * ga - aa * gb) / det;
        let (next_a, next_b) = (
            (t_a + step_a).clamp(lo_a, hi_a),
            (t_b + step_b).clamp(lo_b, hi_b),
        );
        let moved = (next_a - t_a).abs() / (hi_a - lo_a) + (next_b - t_b).abs() / (hi_b - lo_b);
        t_a = next_a;
        t_b = next_b;
        if moved < 1e-15 {
            break;
        }
    }
    let (p_a, p_b) = (at_a(t_a), at_b(t_b));
    ((p_a - p_b).length() <= acceptance).then(|| {
        (
            t_a,
            t_b,
            Point3::new(
                f64::midpoint(p_a.x(), p_b.x()),
                f64::midpoint(p_a.y(), p_b.y()),
                f64::midpoint(p_a.z(), p_b.z()),
            ),
        )
    })
}

/// Exact line-segment vs circular-arc intersection.
///
/// `line` is the straight edge, `arc` the circle edge's data, `circle` its
/// geometry. Returns `(t_a, t_b, point)` triples in the original edge order:
/// when `circle_is_a` the arc is edge A, otherwise the line is edge A.
fn line_circle_intersection(
    line: &EdgeData,
    arc: &EdgeData,
    circle: &remus_math::curves::Circle3D,
    tol: Tolerance,
    acceptance: f64,
    circle_is_a: bool,
) -> Vec<(f64, f64, Point3)> {
    let mut out = Vec::new();
    for (pt, angle) in circle.intersect_segment(line.start_pos, line.end_pos, acceptance) {
        // Validate the hit lies within the arc's angular domain. The arc
        // parameter runs t0..t1 (radians); the solver returns [0, TAU). Test
        // the angle and its ±TAU shifts so a hit near the seam still matches.
        let lo = arc.t0.min(arc.t1) - tol.linear;
        let hi = arc.t0.max(arc.t1) + tol.linear;
        let in_arc = [
            angle,
            angle + std::f64::consts::TAU,
            angle - std::f64::consts::TAU,
        ]
        .iter()
        .find(|&&a| a >= lo && a <= hi)
        .copied();
        let Some(t_arc) = in_arc else {
            continue;
        };

        // Line parameter from the foot of the point on the segment.
        let dir = line.end_pos - line.start_pos;
        let len_sq = dir.length_squared();
        if len_sq < tol.linear * tol.linear {
            continue;
        }
        let s = ((pt - line.start_pos).dot(dir) / len_sq).clamp(0.0, 1.0);
        let t_line = s.mul_add(line.t1 - line.t0, line.t0);

        let triple = if circle_is_a {
            (t_arc, t_line, pt)
        } else {
            (t_line, t_arc, pt)
        };
        let is_dup = out.iter().any(|&(ca, cb, _): &(f64, f64, Point3)| {
            (triple.0 - ca).abs() < 1e-6 && (triple.1 - cb).abs() < 1e-6
        });
        if !is_dup {
            out.push(triple);
        }
    }
    out
}

/// Algebraic line-line intersection.
///
/// Computes the closest approach between two line segments. If the
/// segments are within tolerance at that point, returns the crossing.
fn line_line_intersection(
    ea: &EdgeData,
    eb: &EdgeData,
    tol: Tolerance,
    acceptance: f64,
) -> Vec<(f64, f64, Point3)> {
    let da = ea.end_pos - ea.start_pos;
    let db = eb.end_pos - eb.start_pos;
    let w = ea.start_pos - eb.start_pos;

    let a = da.dot(da);
    let b = da.dot(db);
    let c = db.dot(db);
    let d = da.dot(w);
    let e = db.dot(w);

    let denom = a.mul_add(c, -(b * b));

    // Parallel lines — 1e-20 checks for mathematical degeneracy
    // (near-zero determinant), not geometric tolerance.
    if denom.abs() < 1e-20 {
        return Vec::new();
    }

    let s = b.mul_add(e, -(c * d)) / denom;
    let t = a.mul_add(e, -(b * d)) / denom;

    // Check if within edge domains [0, 1] for lines
    let range = -tol.linear..=1.0 + tol.linear;
    if !range.contains(&s) || !range.contains(&t) {
        return Vec::new();
    }

    let pt_a = ea.start_pos + da * s;
    let pt_b = eb.start_pos + db * t;
    let dist = (pt_a - pt_b).length();

    if dist <= acceptance {
        let midpoint = Point3::new(
            f64::midpoint(pt_a.x(), pt_b.x()),
            f64::midpoint(pt_a.y(), pt_b.y()),
            f64::midpoint(pt_a.z(), pt_b.z()),
        );
        // Map s,t from [0,1] to actual edge parameter domains
        let param_a = s.mul_add(ea.t1 - ea.t0, ea.t0);
        let param_b = t.mul_add(eb.t1 - eb.t0, eb.t0);
        vec![(param_a, param_b, midpoint)]
    } else {
        Vec::new()
    }
}

/// A parameterized sample point on an edge segment.
struct SegmentEndpoint {
    /// Parameter value on the edge curve.
    t: f64,
    /// 3D position at this parameter.
    pos: Point3,
}

/// Find closest approach between two line segments.
///
/// Returns `(param_a, param_b, midpoint)` if distance is within tolerance.
#[allow(clippy::similar_names)]
fn closest_segment_pair(
    seg_a: [&SegmentEndpoint; 2],
    seg_b: [&SegmentEndpoint; 2],
    tol: f64,
) -> Option<(f64, f64, Point3)> {
    let da = seg_a[1].pos - seg_a[0].pos;
    let db = seg_b[1].pos - seg_b[0].pos;
    let w = seg_a[0].pos - seg_b[0].pos;

    let a = da.dot(da);
    let b = da.dot(db);
    let c = db.dot(db);
    let d = da.dot(w);
    let e = db.dot(w);

    let denom = a.mul_add(c, -(b * b));

    // 1e-20 checks for mathematical degeneracy (near-zero determinant),
    // not geometric tolerance.
    let (s, t) = if denom.abs() < 1e-20 {
        // Parallel segments — use midpoints
        (0.5, 0.5)
    } else {
        let s = (b.mul_add(e, -(c * d)) / denom).clamp(0.0, 1.0);
        let t = (a.mul_add(e, -(b * d)) / denom).clamp(0.0, 1.0);
        (s, t)
    };

    let pt_a = seg_a[0].pos + da * s;
    let pt_b = seg_b[0].pos + db * t;
    let dist = (pt_a - pt_b).length();

    if dist <= tol {
        let param_a = s.mul_add(seg_a[1].t - seg_a[0].t, seg_a[0].t);
        let param_b = t.mul_add(seg_b[1].t - seg_b[0].t, seg_b[0].t);
        let midpoint = Point3::new(
            f64::midpoint(pt_a.x(), pt_b.x()),
            f64::midpoint(pt_a.y(), pt_b.y()),
            f64::midpoint(pt_a.z(), pt_b.z()),
        );
        Some((param_a, param_b, midpoint))
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use remus_math::curves::Circle3D;
    use remus_math::vec::Vec3;
    use remus_topology::edge::Edge;

    fn line_data(start: Point3, end: Point3) -> EdgeData {
        EdgeData {
            start_pos: start,
            end_pos: end,
            t0: 0.0,
            t1: 1.0,
            bbox_min: start,
            bbox_max: end,
            tolerance_excess: 0.0,
        }
    }

    fn arc_data(t0: f64, t1: f64) -> EdgeData {
        // Positions/bbox are unused by line_circle_intersection (only t0/t1 are).
        EdgeData {
            start_pos: Point3::new(0.0, 0.0, 0.0),
            end_pos: Point3::new(0.0, 0.0, 0.0),
            t0,
            t1,
            bbox_min: Point3::new(0.0, 0.0, 0.0),
            bbox_max: Point3::new(0.0, 0.0, 0.0),
            tolerance_excess: 0.0,
        }
    }

    #[test]
    fn line_crosses_full_circle_at_two_points() {
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let line = line_data(Point3::new(-2.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0));
        let arc = arc_data(0.0, std::f64::consts::TAU);
        let tol = Tolerance::default();

        let mut hits = line_circle_intersection(&line, &arc, &circle, tol, tol.linear, false);
        hits.sort_by(|a, b| a.2.x().partial_cmp(&b.2.x()).unwrap());
        assert_eq!(hits.len(), 2, "line should cross full circle at 2 points");
        assert!((hits[0].2.x() - (-1.0)).abs() < 1e-6, "left hit at x=-1");
        assert!((hits[1].2.x() - 1.0).abs() < 1e-6, "right hit at x=1");
    }

    #[test]
    fn arc_domain_excludes_out_of_range_hit() {
        // Quarter arc [0, π/2] only contains the +X crossing (angle 0), not the
        // -X crossing (angle π).
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let line = line_data(Point3::new(-2.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0));
        let arc = arc_data(0.0, std::f64::consts::FRAC_PI_2);
        let tol = Tolerance::default();

        let hits = line_circle_intersection(&line, &arc, &circle, tol, tol.linear, false);
        assert_eq!(hits.len(), 1, "only the in-domain crossing should survive");
        assert!((hits[0].2.x() - 1.0).abs() < 1e-6, "surviving hit at x=1");
    }

    #[test]
    fn order_is_preserved_when_circle_is_edge_a() {
        // When the circle is edge A, the triple must be (t_arc, t_line, point).
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let line = line_data(Point3::new(1.0, -2.0, 0.0), Point3::new(1.0, 2.0, 0.0));
        let arc = arc_data(0.0, std::f64::consts::TAU);
        let tol = Tolerance::default();

        // Line x=1 is tangent to the circle at (1,0,0), angle 0.
        let hits = line_circle_intersection(&line, &arc, &circle, tol, tol.linear, true);
        assert!(!hits.is_empty(), "tangent line should touch the circle");
        // t_arc (first slot) ≈ 0 (angle at (1,0,0)); t_line (second slot) ≈ 0.5
        // (midpoint of the y-segment).
        assert!(hits[0].0.abs() < 1e-4, "t_arc should be the angle ~0");
        assert!(
            (hits[0].1 - 0.5).abs() < 1e-4,
            "t_line should be ~0.5 (segment midpoint)"
        );
    }

    #[test]
    fn line_misses_circle() {
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        // Line well outside the circle radius.
        let line = line_data(Point3::new(-2.0, 5.0, 0.0), Point3::new(2.0, 5.0, 0.0));
        let arc = arc_data(0.0, std::f64::consts::TAU);
        let tol = Tolerance::default();

        let hits = line_circle_intersection(&line, &arc, &circle, tol, tol.linear, false);
        assert!(hits.is_empty(), "line far from circle should not intersect");
    }

    /// RFC 0004 Stage 2: declared edge tubes widen the crossing band by only
    /// their excess above the operation floor.
    #[test]
    fn crossing_band_includes_declared_edge_tolerances() {
        let mut topo = Topology::new();
        let v0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let v1 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let v2 = topo.add_vertex(Vertex::new(Point3::new(0.5, -0.5, 5e-7), 1e-7));
        let v3 = topo.add_vertex(Vertex::new(Point3::new(0.5, 0.5, 5e-7), 1e-7));
        let ea = topo.add_edge(Edge::with_tolerance(v0, v1, EdgeCurve::Line, Some(1e-4)));
        let eb = topo.add_edge(Edge::with_tolerance(v2, v3, EdgeCurve::Line, Some(1e-4)));

        let mut ea_data = line_data(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
        let mut eb_data = line_data(Point3::new(0.5, -0.5, 5e-7), Point3::new(0.5, 0.5, 5e-7));
        let tol = Tolerance::default();
        ea_data.tolerance_excess =
            crate::pave_filler::helpers::edge_tolerance_excess(&topo, ea, tol.linear).unwrap();
        eb_data.tolerance_excess =
            crate::pave_filler::helpers::edge_tolerance_excess(&topo, eb, tol.linear).unwrap();
        let acceptance = tol.linear + ea_data.tolerance_excess + eb_data.tolerance_excess;

        let crossings =
            find_edge_edge_crossings(&topo, ea, &ea_data, eb, &eb_data, tol, acceptance).unwrap();
        assert_eq!(
            crossings.len(),
            1,
            "the declared tubes contain the 5×-global closest approach"
        );
    }

    #[test]
    fn crossing_band_does_not_widen_without_declared_excess() {
        let mut topo = Topology::new();
        let v0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let v1 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let v2 = topo.add_vertex(Vertex::new(Point3::new(0.5, -0.5, 5e-7), 1e-7));
        let v3 = topo.add_vertex(Vertex::new(Point3::new(0.5, 0.5, 5e-7), 1e-7));
        let ea = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
        let eb = topo.add_edge(Edge::new(v2, v3, EdgeCurve::Line));
        let ea_data = line_data(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
        let eb_data = line_data(Point3::new(0.5, -0.5, 5e-7), Point3::new(0.5, 0.5, 5e-7));
        let tol = Tolerance::default();

        let crossings =
            find_edge_edge_crossings(&topo, ea, &ea_data, eb, &eb_data, tol, tol.linear).unwrap();
        assert!(crossings.is_empty());
    }

    #[test]
    fn crossing_band_catches_approaches_inside_the_global_band() {
        // The other side of the pin: a closest approach *below* the global
        // tolerance is accepted.
        let mut topo = Topology::new();
        let v0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let v1 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let v2 = topo.add_vertex(Vertex::new(Point3::new(0.5, -0.5, 5e-8), 1e-7));
        let v3 = topo.add_vertex(Vertex::new(Point3::new(0.5, 0.5, 5e-8), 1e-7));
        let ea = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
        let eb = topo.add_edge(Edge::new(v2, v3, EdgeCurve::Line));

        let ea_data = line_data(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
        let eb_data = line_data(Point3::new(0.5, -0.5, 5e-8), Point3::new(0.5, 0.5, 5e-8));
        let tol = Tolerance::default();

        let crossings =
            find_edge_edge_crossings(&topo, ea, &ea_data, eb, &eb_data, tol, tol.linear).unwrap();
        assert_eq!(
            crossings.len(),
            1,
            "5e-8 closest approach is inside the band"
        );
    }

    /// A closed circle r 12 and a closed ellipse, both about the z axis, on
    /// the generic sampled path.
    fn circle_and_ellipse(semi_major: f64) -> (Topology, EdgeId, EdgeId) {
        use remus_math::curves::Ellipse3D;
        let z = Vec3::new(0.0, 0.0, 1.0);
        let origin = Point3::new(0.0, 0.0, 0.0);
        let circle = Circle3D::new_with_ref(origin, z, 12.0, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        // Its tip faces the middle of a 32-sample chord of the circle, where
        // the circle's polygon undercuts it by its full 0.058 sagitta.
        let (sin, cos) = (std::f64::consts::PI / 32.0).sin_cos();
        let ellipse =
            Ellipse3D::new_with_ref(origin, z, semi_major, 5.0, Vec3::new(cos, sin, 0.0)).unwrap();
        let mut topo = Topology::new();
        let vc = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let ve = topo.add_vertex(Vertex::new(ellipse.evaluate(0.0), 1e-7));
        let mut ec = Edge::new(vc, vc, EdgeCurve::Circle(circle));
        ec.set_trim(Some((0.0, std::f64::consts::TAU)));
        let mut ee = Edge::new(ve, ve, EdgeCurve::Ellipse(ellipse));
        ee.set_trim(Some((0.0, std::f64::consts::TAU)));
        let (ec, ee) = (topo.add_edge(ec), topo.add_edge(ee));
        (topo, ec, ee)
    }

    #[test]
    fn a_crossing_only_between_the_sampled_polygons_is_not_a_crossing() {
        // The ellipse stays 0.03 inside the circle but crosses its polygon.
        let (topo, ec, ee) = circle_and_ellipse(11.97);
        let tol = Tolerance::default();
        let data = collect_edge_data(&topo, &[ec, ee], tol.linear).unwrap();
        let crossings =
            find_edge_edge_crossings(&topo, ec, &data[0], ee, &data[1], tol, tol.linear).unwrap();
        assert!(crossings.is_empty(), "{crossings:?}");
    }

    #[test]
    fn sampled_crossings_land_on_both_curves() {
        let (topo, ec, ee) = circle_and_ellipse(12.5);
        let tol = Tolerance::default();
        let data = collect_edge_data(&topo, &[ec, ee], tol.linear).unwrap();
        let crossings =
            find_edge_edge_crossings(&topo, ec, &data[0], ee, &data[1], tol, tol.linear).unwrap();
        assert_eq!(crossings.len(), 4, "{crossings:?}");
        let (edge_c, edge_e) = (topo.edge(ec).unwrap(), topo.edge(ee).unwrap());
        for (t_c, t_e, point) in crossings {
            let on_c =
                edge_c
                    .curve()
                    .evaluate_with_endpoints(t_c, data[0].start_pos, data[0].end_pos);
            let on_e =
                edge_e
                    .curve()
                    .evaluate_with_endpoints(t_e, data[1].start_pos, data[1].end_pos);
            assert!((on_c - point).length() < 1e-9 && (on_e - point).length() < 1e-9);
        }
    }
}
