// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Face splitting via 2D wire construction.
//!
//! For each face, collects boundary edges and section edges, converts
//! them to [`OrientedPCurveEdge`]s in the face's parameter space, calls
//! the wire builder, and produces [`SplitSubFace`]s.

// Isolated qualification core; production dispatch migrates in O2.3c/d.
#[allow(dead_code)]
mod arrangement;
// Production adapter onto the core (O2.3c): qualified planar faces with
// provenance-preserving uses, dispatched from `split_face_2d_impl`.
mod arrangement_prod;
// Production cylinder adapter (O2.3b/c/d): finite cylindrical laterals with
// exact latitude circles and axial rulings, dispatched from
// `split_face_2d_impl` ahead of the band/sector emitters. Declines on default
// budgets (preserving legacy) and on out-of-domain inputs; the established
// band/sector paths remain as fallbacks. No emitter deleted in this slice.
mod arrangement_cyl;
mod chart_arrangement;
mod chart_certificate;
#[cfg(test)]
mod closed_form_split_tests;
#[cfg(test)]
mod closed_loops_separation_tests;
#[cfg(test)]
mod cone_apex_cap_tests;
mod cone_rulings;
mod containment;
mod conversion;
mod edge_splitting;
#[cfg(test)]
mod hole_split_tests;
#[cfg(test)]
mod left_out_tests;
mod outline_touch;
mod periodic_face_chart;
mod plane_chart;
#[cfg(test)]
mod rim_chain_oracle_tests;
mod sampling;
#[cfg(test)]
mod section_clearance_tests;
mod sphere_band;
#[cfg(test)]
mod sphere_loops_separation_tests;
// Shadow differential of the legacy emitters against the arrangement
// adapters (O2.3d step 0). Measures only; absent from normal builds.
#[cfg(any(test, feature = "perf-counters"))]
mod shadow;
mod special_cases;
mod trimmed_cylinder_chart;
pub(in crate::builder) use special_cases::cylinder_cone_remainder_interior;

pub use conversion::collect_wire_points;

use remus_math::compact_sort::{CollectBTreeSet, CompactSort};
use remus_math::context::OperationContext;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};

use super::classify_2d::{sample_interior_point, signed_area_2d};
use super::pcurve_compute::{
    compute_pcurve_on_surface_in_domain, evaluate_edge_at_t, project_point_on_surface,
};
use super::plane_frame::PlaneFrame;
use super::split_types::{OrientedPCurveEdge, SectionEdge, SplitSubFace, SurfaceInfo};
use super::wire_builder::{
    WireMetric, build_wire_loops, build_wire_loops_dcel, build_wire_loops_with_winding,
};

thread_local! {
    /// Set while [`split_face_2d`] retries a planar face whose established
    /// partition failed: the DCEL trace may then replace a greedy result
    /// with a spur or slit for any number of sections, not only one.
    static DCEL_ON_SPURS: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Quantized 3D endpoint pair key for loop-geometry equality tests.
type QKey3 = ((i64, i64, i64), (i64, i64, i64));
type IntegratedHoleEdges = (Vec<OrientedPCurveEdge>, Vec<usize>);
use crate::ds::Rank;
use crate::error::AlgoError;

use containment::{find_point_outside_holes, is_inside_any_hole};
use conversion::{
    boundary_edges_to_pcurve, extract_plane_normal, is_point_on_boundary_uv,
    uv_endpoints_from_pcurve,
};
use edge_splitting::{
    find_splits_on_line, find_splits_on_nurbs_section, find_splits_on_section_arc,
    find_splits_on_section_ellipse, split_boundary_edges_at_3d_points, split_hole_edges_at_anchors,
};
use sampling::{sample_wire_loop_uv, sample_wire_loop_uv_periodic, sample_wire_loop_uv_via_frame};
use special_cases::{
    split_closed_torus_into_bands, split_converted_wall_into_bands, split_face_with_internal_loops,
    split_noseam_face_direct, split_periodic_face_into_bands, split_periodic_face_into_sectors,
    split_torus_band_by_arrangement, split_torus_meridian_bands, try_split_crossing_plane_face,
    try_split_disk_by_chords,
};

/// Number of probe points (plus one for the closing sample) walked along a
/// section edge when testing whether it lies entirely inside an existing hole.
const HOLE_PROBE_SAMPLES: usize = 8;

/// Number of samples (plus one) walked along an arrangement arc input when
/// deciding whether a chord-crossing break point actually lies on the arc.
const ARR_ARC_SAMPLES: usize = 32;

/// Preserve the historical fit allowance until it can consume a local feature.
///
/// The one definition is [`crate::section_tolerance::split_weld`], which
/// phase FF reads too: it puts no two section vertices on a planar face
/// closer than the largest value this can take.
fn local_weld_band(linear: f64, extent: f64) -> f64 {
    crate::section_tolerance::split_weld(linear, extent)
}

fn boundary_weld_band(edges: &[OrientedPCurveEdge], linear: f64) -> f64 {
    // Endpoints bound a polygon; they do not bound a curved or closed carrier.
    if edges
        .iter()
        .any(|edge| !matches!(edge.curve_3d, EdgeCurve::Line))
    {
        return linear * 100.0;
    }
    let extent = remus_math::aabb::Aabb3::try_from_points(
        edges.iter().flat_map(|edge| [edge.start_3d, edge.end_3d]),
    )
    .map_or(0.0, |bounds| (bounds.max - bounds.min).length());
    local_weld_band(linear, extent)
}

/// A chord anchored at a rim corner must retain its other exact split
/// on the arc. Use the input endpoints: snapping the first of two near
/// misses must not turn it into evidence for keeping the second.
fn anchored_rim_split(
    boundary: &[OrientedPCurveEdge],
    sections: &[SectionEdge],
    start: bool,
) -> bool {
    let [chord] = sections else {
        return false;
    };
    if !matches!(chord.curve_3d, EdgeCurve::Line) {
        return false;
    }
    let corner = if start { chord.end } else { chord.start };
    let incident = |e: &OrientedPCurveEdge, x: Point3| {
        (x - e.start_3d).length() <= 1e-12 || (x - e.end_3d).length() <= 1e-12
    };
    boundary
        .iter()
        .any(|e| matches!(e.curve_3d, EdgeCurve::Line) && incident(e, corner))
        && [chord.start, chord.end].iter().all(|&x| {
            boundary
                .iter()
                .any(|e| matches!(e.curve_3d, EdgeCurve::Circle(_)) && incident(e, x))
        })
}

/// Parameter `t` in `(0,1)` along segment `a0->a1` where it crosses segment
/// `b0->b1` in 2D, for a crossing strictly interior to `a` and within (or at
/// the ends of) `b`. `None` if parallel or out of range.
fn seg_cross_param(a0: Point2, a1: Point2, b0: Point2, b1: Point2) -> Option<f64> {
    let (rx, ry) = (a1.x() - a0.x(), a1.y() - a0.y());
    let (sx, sy) = (b1.x() - b0.x(), b1.y() - b0.y());
    let denom = rx.mul_add(sy, -(ry * sx));
    // `denom = |r x s| = |r||s| sin(theta)`; test it relative to the segment
    // lengths so near-parallel rejection is independent of model scale.
    let scale = (rx.hypot(ry) * sx.hypot(sy)).max(f64::MIN_POSITIVE);
    if denom.abs() <= 1e-9 * scale {
        return None;
    }
    let (qx, qy) = (b0.x() - a0.x(), b0.y() - a0.y());
    let t = qx.mul_add(sy, -(qy * sx)) / denom;
    let u = qx.mul_add(ry, -(qy * rx)) / denom;
    // `t`/`u` are normalized [0,1] parameters, so these epsilons are already
    // scale-invariant fractions of each segment.
    (t > 1e-6 && t < 1.0 - 1e-6 && u > -1e-6 && u < 1.0 + 1e-6).then_some(t)
}

/// Split section edges at interior T-junctions with other sections.
///
/// `all_edges[section_start..]` holds the section edges as consecutive
/// forward/reverse pairs (both carrying the same `source_edge_idx`). When one
/// section's 3D endpoint lands strictly inside another section's span, the
/// crossed section is split there so both meet at a shared vertex — without
/// this the dangling end is pruned as a pendant and the face never splits at
/// that junction. Boundary edges (`..section_start`) are left untouched.
///
/// This covers the analytic (cylinder/cone) faces that
/// `try_split_crossing_plane_face` (plane-only) does not reach — e.g. a
/// rounded notch corner whose perpendicular-cut arc meets the axis-parallel
/// wall-top line on a corner cylinder. Each split piece gets a fresh unique
/// `source_edge_idx` (forward/reverse of a piece share it) so
/// `build_topology_face` still shares one topology edge per piece.
fn split_sections_at_t_junctions(
    all_edges: &mut Vec<OrientedPCurveEdge>,
    section_start: usize,
    surface: &FaceSurface,
    frame: Option<&PlaneFrame>,
    wire_pts: &[Point3],
    tol: f64,
    mut split_registry: Option<&mut remus_math::det_hash::DetHashMap<usize, Vec<Point3>>>,
) -> Result<(), AlgoError> {
    // Every distinct section endpoint (3D) is a candidate split point. Dedup
    // with a fine grid (cell = tol), then index the unique points in a COARSE
    // grid (cell = mean section length) so the per-section search below probes
    // only nearby candidates — near-linear instead of O(sections²) on a
    // perforated cap's many disjoint hole edges. The coarse query reproduces the
    // former all-endpoints scan: an endpoint on a section lies within `tol` of
    // it, hence in a coarse cell its bounding box (expanded by `tol`) overlaps.
    let fine = tol.max(f64::MIN_POSITIVE);
    let fine_inv = 1.0 / fine;
    let fine_cell = |p: Point3| -> (i64, i64, i64) {
        #[allow(clippy::cast_possible_truncation)]
        (
            (p.x() * fine_inv).floor() as i64,
            (p.y() * fine_inv).floor() as i64,
            (p.z() * fine_inv).floor() as i64,
        )
    };
    let mut endpoints: Vec<Point3> = Vec::new();
    let mut fine_grid: DetHashMap<(i64, i64, i64), Vec<Point3>> = DetHashMap::default();
    let mut len_sum = 0.0_f64;
    let mut len_cnt = 0.0_f64;
    for e in &all_edges[section_start..] {
        len_sum += (e.end_3d - e.start_3d).length();
        len_cnt += 1.0;
        for p in [e.start_3d, e.end_3d] {
            let (cx, cy, cz) = fine_cell(p);
            let dup = (-1..=1).any(|dx| {
                (-1..=1).any(|dy| {
                    (-1..=1).any(|dz| {
                        fine_grid
                            .get(&(
                                cx.saturating_add(dx),
                                cy.saturating_add(dy),
                                cz.saturating_add(dz),
                            ))
                            .is_some_and(|pts| pts.iter().any(|q| (*q - p).length() < tol))
                    })
                })
            });
            if !dup {
                endpoints.push(p);
                fine_grid.entry((cx, cy, cz)).or_default().push(p);
            }
        }
    }
    // The generic NURBS chart has no plane-arrangement rescue. Interior
    // crossings of straight carriers must join the endpoint split set too.
    if matches!(surface, FaceSurface::Nurbs(_)) {
        let straight: Vec<_> = all_edges[section_start..]
            .iter()
            .filter(|e| e.forward && edge_curve_is_straight(&e.curve_3d))
            .collect();
        for (i, a) in straight.iter().enumerate() {
            for b in &straight[i + 1..] {
                let da = a.end_3d - a.start_3d;
                let db = b.end_3d - b.start_3d;
                let normal = da.cross(db);
                let denom = normal.dot(normal);
                if !denom.is_finite() || denom <= f64::MIN_POSITIVE {
                    continue;
                }
                let delta = b.start_3d - a.start_3d;
                let ta = delta.cross(db).dot(normal) / denom;
                let tb = delta.cross(da).dot(normal) / denom;
                if !(0.0..=1.0).contains(&ta) || !(0.0..=1.0).contains(&tb) {
                    continue;
                }
                let pa = a.start_3d + da * ta;
                let pb = b.start_3d + db * tb;
                if (pa - pb).length() <= tol {
                    endpoints.push(pa + (pb - pa) * 0.5);
                }
            }
        }
    }
    // Coarse query grid: cell sized to the mean section length so a section
    // spans O(1) cells. Each endpoint is stored once.
    let coarse = if len_cnt > 0.0 {
        (len_sum / len_cnt).max(fine)
    } else {
        fine
    };
    let coarse_inv = 1.0 / coarse;
    let coarse_cell = |x: f64, y: f64, z: f64| -> (i64, i64, i64) {
        #[allow(clippy::cast_possible_truncation)]
        (
            (x * coarse_inv).floor() as i64,
            (y * coarse_inv).floor() as i64,
            (z * coarse_inv).floor() as i64,
        )
    };
    let mut coarse_grid: DetHashMap<(i64, i64, i64), Vec<Point3>> = DetHashMap::default();
    for &p in &endpoints {
        coarse_grid
            .entry(coarse_cell(p.x(), p.y(), p.z()))
            .or_default()
            .push(p);
    }
    // Candidate endpoints near a section edge's bounding box (expanded by tol).
    // A box spanning more cells than there are endpoints can't gain from the
    // grid, so fall back to the full set there (keeps the result identical).
    let candidates_near = |s3: Point3, e3: Point3| -> Vec<Point3> {
        let lo = coarse_cell(
            s3.x().min(e3.x()) - tol,
            s3.y().min(e3.y()) - tol,
            s3.z().min(e3.z()) - tol,
        );
        let hi = coarse_cell(
            s3.x().max(e3.x()) + tol,
            s3.y().max(e3.y()) + tol,
            s3.z().max(e3.z()) + tol,
        );
        let span = (hi.0 - lo.0 + 1)
            .saturating_mul(hi.1 - lo.1 + 1)
            .saturating_mul(hi.2 - lo.2 + 1);
        if span < 0 || span as usize > endpoints.len() {
            return endpoints.clone();
        }
        let mut out = Vec::new();
        for cx in lo.0..=hi.0 {
            for cy in lo.1..=hi.1 {
                for cz in lo.2..=hi.2 {
                    if let Some(pts) = coarse_grid.get(&(cx, cy, cz)) {
                        out.extend_from_slice(pts);
                    }
                }
            }
        }
        out
    };

    let boundary: Vec<OrientedPCurveEdge> = all_edges[..section_start].to_vec();
    let sections: Vec<OrientedPCurveEdge> = all_edges[section_start..].to_vec();

    // A unique source id per geometric piece, kept stable across the
    // forward/reverse pair so the topology builder shares one edge per piece.
    // Start above every existing source id (sections already use ids ≥
    // section_start) so a fresh piece never collides with an unsplit edge.
    let mut next_src = all_edges
        .iter()
        .filter_map(|e| e.source_edge_idx)
        .max()
        .map_or(section_start, |m| m + 1);
    let mut piece_src: DetHashMap<(i64, i64, i64, i64, i64, i64), usize> = DetHashMap::default();
    let key = |a: Point3, b: Point3| -> (i64, i64, i64, i64, i64, i64) {
        let q = |x: f64| (x / tol).round() as i64;
        let ka = (q(a.x()), q(a.y()), q(a.z()));
        let kb = (q(b.x()), q(b.y()), q(b.z()));
        // Order-independent so forward and reverse halves map to one id.
        if ka <= kb {
            (ka.0, ka.1, ka.2, kb.0, kb.1, kb.2)
        } else {
            (kb.0, kb.1, kb.2, ka.0, ka.1, ka.2)
        }
    };

    let mut new_sections: Vec<OrientedPCurveEdge> = Vec::with_capacity(sections.len());
    for edge in sections {
        let splits = match &edge.curve_3d {
            // Arc sections bulge beyond their chord, so an endpoint can lie on
            // the arc yet outside the chord's bounding box — the grid filter
            // (keyed on chord extent) would miss it. Arcs are rare (rounded
            // corners), so scan the full endpoint set for them; the
            // O(sections²) pressure comes from the many Line sections, which the
            // grid prunes. `find_splits_on_*` exclude the edge's own endpoints.
            // Circle AND ellipse sections use the shorter-arc
            // parameterization: each is pushed as a forward/reverse PAIR, and
            // the CCW-domain convention returns the long complement span for
            // the reverse twin (phantom interior splits from points outside
            // the arc — see `find_splits_on_section_arc` /
            // `find_splits_on_section_ellipse`). The shorter-arc convention
            // matches `evaluate_edge_at_t`, which both twins share.
            EdgeCurve::Circle(_) => find_splits_on_section_arc(&edge, &endpoints, tol),
            EdgeCurve::Ellipse(_) => find_splits_on_section_ellipse(&edge, &endpoints, tol),
            // A marched-NURBS section (a plane×cone conic) bulges past its
            // chord like an arc — a junction endpoint mid-curve is invisible
            // to the chord-based search, so use sampled point-to-curve
            // projection over the full endpoint set (conics are rare).
            EdgeCurve::NurbsCurve(_) => find_splits_on_nurbs_section(&edge, &endpoints, tol),
            // Only endpoints near a line section's bounding box can land on it;
            // the grid query returns exactly that subset, preserving the former
            // full scan's result.
            EdgeCurve::Line => {
                find_splits_on_line(&edge, &candidates_near(edge.start_3d, edge.end_3d), tol)
            }
            // Unreachable: `gfa::reject_unsupported_curves` refuses these
            // curve types before the pipeline starts.
            EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => Vec::new(),
        };
        if splits.is_empty() {
            // Keep the original source id so an unsplit pair stays paired.
            new_sections.push(edge);
            continue;
        }

        // The face's section edges already carry UV unwrapped into the face's
        // continuous parameter window (the partial-band u-unwrap runs earlier),
        // but a fresh surface projection of a split point returns the raw
        // parameter (e.g. u in [0, 2pi)). Snap it to the period nearest the
        // running anchor so the split vertex stays in the same window.
        let (u_period, v_period) = super::pcurve_compute::surface_periods(surface);
        let project = |p: Point3, near: Point2| -> Result<Point2, AlgoError> {
            let raw = project_point_on_surface(p, surface, wire_pts, frame)?;
            if frame.is_some() {
                return Ok(raw);
            }
            let snap = |val: f64, anchor: f64, period: Option<f64>| -> f64 {
                match period {
                    Some(p) if p > 1e-12 => val + ((anchor - val) / p).round() * p,
                    _ => val,
                }
            };
            Ok(Point2::new(
                snap(raw.x(), near.x(), u_period),
                snap(raw.y(), near.y(), v_period),
            ))
        };

        let mut prev_3d = edge.start_3d;
        let mut prev_uv = edge.start_uv;
        let mut prev_t = 0.0;
        let mut push_piece = |s3: Point3,
                              e3: Point3,
                              s_uv: Point2,
                              e_uv: Point2,
                              from: f64,
                              to: f64|
         -> Result<(), AlgoError> {
            let src = *piece_src.entry(key(s3, e3)).or_insert_with(|| {
                let v = next_src;
                next_src += 1;
                v
            });
            let pcurve = compute_pcurve_on_surface_in_domain(
                &edge.curve_3d,
                s3,
                e3,
                edge.sub_traversal_domain_fraction(from, to),
                surface,
                wire_pts,
                frame,
            )?;
            new_sections.push(OrientedPCurveEdge {
                curve_3d: edge.curve_3d.clone(),
                trim: edge.sub_trim_fraction(from, to),
                pcurve,
                start_uv: s_uv,
                end_uv: e_uv,
                start_3d: s3,
                end_3d: e3,
                forward: edge.forward,
                source_edge_idx: Some(src),
                // A split piece is a sub-segment of the original section, so
                // it must not inherit the parent's pave_block_id — vertex
                // resolution would snap both halves to the PaveBlock's
                // (un-split) endpoints. Resolve by position instead;
                // cross-face sharing is recovered by merge_duplicate_edges.
                pave_block_id: None,
                source_topo_edge: edge.source_topo_edge,
            });
            Ok(())
        };
        if let Some(reg) = split_registry.as_deref_mut()
            && let Some(pb_id) = edge.pave_block_id
        {
            for &(t, _) in &splits {
                let s3 = evaluate_edge_at_t(
                    &edge.curve_3d,
                    edge.start_3d,
                    edge.end_3d,
                    edge.traversal_domain(),
                    t,
                );
                reg.entry(pb_id).or_default().push(s3);
            }
        }
        for &(t, _) in &splits {
            let s3 = evaluate_edge_at_t(
                &edge.curve_3d,
                edge.start_3d,
                edge.end_3d,
                edge.traversal_domain(),
                t,
            );
            let s_uv = project(s3, prev_uv)?;
            push_piece(prev_3d, s3, prev_uv, s_uv, prev_t, t)?;
            prev_3d = s3;
            prev_uv = s_uv;
            prev_t = t;
        }
        push_piece(prev_3d, edge.end_3d, prev_uv, edge.end_uv, prev_t, 1.0)?;
    }

    all_edges.truncate(0);
    all_edges.extend(boundary);
    all_edges.extend(new_sections);
    Ok(())
}

/// Split a plane face's boundary arc/line edges at 3D points that land on their
/// interior. Used to attach a section whose endpoint lands mid-arc on a convex
/// rounded corner (the notch-straddle case).
///
/// Unlike [`split_boundary_edges_at_3d_points`], the arc split parameter is
/// computed with the SHORTER-arc convention that `evaluate_edge_at_t` uses, so
/// a corner arc traversed clockwise in its circle frame (as plane-face boundary
/// arcs are) is split at the geometrically-correct location rather than being
/// missed because the `domain_with_endpoints` CCW span excludes it.
fn split_plane_boundary_arcs_at_points(
    edges: Vec<OrientedPCurveEdge>,
    split_pts_3d: &[Point3],
    surface: &FaceSurface,
    frame: &PlaneFrame,
    tol: f64,
) -> Result<Vec<OrientedPCurveEdge>, AlgoError> {
    // Shorter-arc parameter t in (0,1) of `p` on the arc edge from `start` to
    // `end`, or None if `p` is not on the arc interior.
    let arc_param = |curve: &EdgeCurve, start: Point3, end: Point3, p: Point3| -> Option<f64> {
        let (circle_proj, on_curve): (f64, Point3) = match curve {
            EdgeCurve::Circle(c) => (c.project(p), c.evaluate(c.project(p))),
            EdgeCurve::Ellipse(e) => (e.project(p), e.evaluate(e.project(p))),
            // Only arc edges have a circle/ellipse parameter; a line or NURBS
            // edge is never split by this arc-only path.
            // Hyperbola and parabola are unreachable:
            // `gfa::reject_unsupported_curves` refuses them at the entry point.
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return None,
        };
        if (p - on_curve).length() > tol {
            return None;
        }
        let (a0, a_end) = match curve {
            EdgeCurve::Circle(c) => (c.project(start), c.project(end)),
            EdgeCurve::Ellipse(e) => (e.project(start), e.project(end)),
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return None,
        };
        let span = super::pcurve_compute::shorter_arc_delta(a_end - a0);
        if span.abs() < 1e-12 {
            return None;
        }
        let d = super::pcurve_compute::shorter_arc_delta(circle_proj - a0);
        let t = d / span;
        (t > tol && t < 1.0 - tol).then_some(t)
    };

    let mut result = Vec::with_capacity(edges.len());
    for edge in edges {
        let mut splits: Vec<f64> = match &edge.curve_3d {
            EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) => split_pts_3d
                .iter()
                .filter_map(|&p| arc_param(&edge.curve_3d, edge.start_3d, edge.end_3d, p))
                .collect(),
            EdgeCurve::Line => {
                let dir = edge.end_3d - edge.start_3d;
                let len_sq = dir.dot(dir);
                if len_sq < tol * tol {
                    Vec::new()
                } else {
                    split_pts_3d
                        .iter()
                        .filter_map(|&p| {
                            let t = (p - edge.start_3d).dot(dir) / len_sq;
                            let closest = edge.start_3d + dir * t;
                            ((p - closest).length() < tol && t > tol && t < 1.0 - tol).then_some(t)
                        })
                        .collect()
                }
            }
            // Hyperbola and parabola are unreachable:
            // `gfa::reject_unsupported_curves` refuses them at the entry point.
            EdgeCurve::NurbsCurve(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                Vec::new()
            }
        };
        splits.compact_sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        splits.dedup_by(|a, b| (*a - *b).abs() < tol);
        if splits.is_empty() {
            result.push(edge);
            continue;
        }

        let mut prev_3d = edge.start_3d;
        let mut prev_uv = edge.start_uv;
        let mut prev_t = 0.0;
        let mut push_piece = |s3: Point3,
                              e3: Point3,
                              s_uv: Point2,
                              e_uv: Point2,
                              from: f64,
                              to: f64|
         -> Result<(), AlgoError> {
            let pcurve = compute_pcurve_on_surface_in_domain(
                &edge.curve_3d,
                s3,
                e3,
                edge.sub_traversal_domain_fraction(from, to),
                surface,
                &[],
                Some(frame),
            )?;
            result.push(OrientedPCurveEdge {
                curve_3d: edge.curve_3d.clone(),
                trim: edge.sub_trim_fraction(from, to),
                pcurve,
                start_uv: s_uv,
                end_uv: e_uv,
                start_3d: s3,
                end_3d: e3,
                forward: edge.forward,
                source_edge_idx: None,
                pave_block_id: None,
                source_topo_edge: edge.source_topo_edge,
            });
            Ok(())
        };
        for &t in &splits {
            let s3 = evaluate_edge_at_t(
                &edge.curve_3d,
                edge.start_3d,
                edge.end_3d,
                edge.traversal_domain(),
                t,
            );
            let s_uv = frame.project(s3);
            push_piece(prev_3d, s3, prev_uv, s_uv, prev_t, t)?;
            prev_3d = s3;
            prev_uv = s_uv;
            prev_t = t;
        }
        push_piece(prev_3d, edge.end_3d, prev_uv, edge.end_uv, prev_t, 1.0)?;
    }
    Ok(result)
}

/// Whether an edge curve is geometrically a straight segment, independent of
/// its nominal type. A planar-NURBS extrusion wall's rim is a `NurbsCurve`
/// that is exactly straight (the tilted-divider cavity). Straightness is
/// decided from the control polygon — a NURBS whose control points are
/// collinear is straight everywhere, for any trim of the edge — so a trimmed
/// span of a genuinely curved carrier is never misjudged by sampling only part
/// of it. The collinearity band is the kernel's default linear tolerance
/// (1e-7); a control polygon that tight is straight for any splitting purpose.
fn edge_curve_is_straight(curve: &EdgeCurve) -> bool {
    match curve {
        EdgeCurve::Line => true,
        EdgeCurve::NurbsCurve(n) => {
            let pts = n.control_points();
            let (Some(first), Some(last)) = (pts.first(), pts.last()) else {
                return false;
            };
            let chord = *last - *first;
            let len = chord.length();
            if len < 1e-12 {
                return false;
            }
            pts.iter().all(|p| {
                let v = *p - *first;
                // Subtracting squared lengths loses the tiny perpendicular
                // residual on long collinear control polygons.
                v.cross(chord).length() / len < 1e-7
            })
        }
        // An unbounded conic is never a straight segment. (Also unreachable
        // inside the GFA: `gfa::reject_unsupported_curves` refuses these
        // curve types at the entry point.)
        EdgeCurve::Circle(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => false,
    }
}

/// Weave hole boundaries into the section arrangement of a planar face.
///
/// When a holed planar face is cut by sections (e.g. a shelled box top with a
/// cavity opening, fused with a lip whose walls cross that opening), the
/// section runs partly through the cavity. Splitting only the outer boundary
/// leaves the hole un-split, so a sub-face ends up as a square carrying the
/// whole over-sized cavity hole instead of the true L-shaped rim. Trim each
/// section at the points where it crosses a hole edge — dropping the
/// sub-segment that lies inside the hole — and split the hole edges at those
/// crossings. The wire builder then traces the real material region.
///
/// Returns `(woven_edges, passthrough_hole_indices)` to append to the boundary,
/// or `None` to fall back to the attach-whole-hole path (curved holes/sections,
/// or no crossing — nothing to integrate). `passthrough_hole_indices` are the
/// holes that DON'T interact with any section: they are left out of the woven
/// arrangement (so their exact — possibly arc-bounded — geometry is not
/// chord-fragmented into spurious sliver regions) and must be attached whole by
/// the caller. Only holes a section actually crosses (or that cross a section)
/// need weaving; a baseplate top cut at one corner has 15 untouched cell
/// openings that must stay intact.
/// `source_edge_idx` base for weave/promotion section pieces: values at or
/// above this mark an edge as a synthetic hole-weave section rather than an
/// index into the caller's real section array (which is always far smaller).
const WEAVE_SECTION_SRC_BASE: usize = 1_000_000;

fn integrate_holes_plane(
    sections: &[SectionEdge],
    inner_wires: &[Vec<OrientedPCurveEdge>],
    frame: &PlaneFrame,
    surface: &FaceSurface,
    wire_pts: &[Point3],
    base_src: usize,
) -> Result<Option<IntegratedHoleEdges>, AlgoError> {
    // Line sections are split at hole crossings (the in-hole sub-segment is air,
    // dropped). Arc sections cannot be chord-trimmed here, so they are carried
    // through whole — valid only when an arc lies clear of every hole (a corner
    // arc on the OUTER boundary ring, well outside the inset cavity openings, in
    // the divider-lip fuse). If an arc would cross a hole's straight wall its
    // true geometry cannot be reproduced as one sub-edge, so the whole pass
    // bails to None and the caller's other paths handle the face.
    let (line_sections, arc_sections): (Vec<&SectionEdge>, Vec<&SectionEdge>) = sections
        .iter()
        .partition(|s| matches!(s.curve_3d, EdgeCurve::Line));

    // Identify holes that actually interact with a section: a section endpoint
    // lies inside the hole, OR a section segment crosses one of the hole's
    // edges. Non-interacting holes are left whole (returned as passthrough) so
    // their exact arc geometry is preserved instead of being chord-fragmented
    // by the arrangement subdivision.
    let sec_uv_all: Vec<(Point2, Point2)> = sections
        .iter()
        .map(|s| (frame.project(s.start), frame.project(s.end)))
        .collect();
    let interacts = |hole: &[OrientedPCurveEdge]| -> bool {
        let poly: Vec<Point2> = hole.iter().map(|e| frame.project(e.start_3d)).collect();
        if poly.len() >= 3 {
            for (a, b) in &sec_uv_all {
                if super::classify_2d::point_in_polygon_2d(*a, &poly)
                    || super::classify_2d::point_in_polygon_2d(*b, &poly)
                {
                    return true;
                }
            }
        }
        for e in hole {
            let h0 = frame.project(e.start_3d);
            let h1 = frame.project(e.end_3d);
            for (a, b) in &sec_uv_all {
                if seg_cross_param(h0, h1, *a, *b).is_some() {
                    return true;
                }
            }
        }
        false
    };
    let mut passthrough: Vec<usize> = Vec::new();
    let woven_inner_wires: Vec<Vec<OrientedPCurveEdge>> = inner_wires
        .iter()
        .enumerate()
        .filter_map(|(i, h)| {
            if interacts(h) {
                Some(h.clone())
            } else {
                passthrough.push(i);
                None
            }
        })
        .collect();
    let inner_wires: &[Vec<OrientedPCurveEdge>] = &woven_inner_wires;

    // Chord polygon per hole (arc edges contribute their start endpoint, which
    // is the right fidelity for the "is this section sub-segment inside the
    // cavity" point test — the test points are on the straight walls, far from
    // the corner arcs).
    let hole_polys: Vec<Vec<Point2>> = inner_wires
        .iter()
        .map(|w| w.iter().map(|e| frame.project(e.start_3d)).collect())
        .collect();
    // Straight hole edges only feed the section-split crossing set (a section
    // entering the cavity crosses a straight wall). Arc edges are carried
    // through separately below. "Straight" is geometric, not nominal: a
    // planar-NURBS extrusion wall's rim is a NurbsCurve edge that is exactly
    // straight (the tilted-divider cavity), and leaving it to the arc branch
    // makes the whole pass bail on the section that crosses it — the divider
    // cap is then never extracted and its top ring stays open.
    let hole_segs: Vec<(Point2, Point2, Point3, Point3)> = inner_wires
        .iter()
        .flatten()
        .filter(|e| edge_curve_is_straight(&e.curve_3d))
        .map(|e| {
            (
                frame.project(e.start_3d),
                frame.project(e.end_3d),
                e.start_3d,
                e.end_3d,
            )
        })
        .collect();

    let mk_line =
        |s_uv: Point2, e_uv: Point2, s3: Point3, e3: Point3, fwd: bool, src: Option<usize>| {
            use remus_math::curves2d::{Curve2D, Line2D};
            use remus_math::vec::Vec2;
            let d = Vec2::new(e_uv.x() - s_uv.x(), e_uv.y() - s_uv.y());
            let len = (d.x() * d.x() + d.y() * d.y()).sqrt();
            let dir = if len > 1e-12 {
                Vec2::new(d.x() / len, d.y() / len)
            } else {
                Vec2::new(1.0, 0.0)
            };
            let pcurve = Curve2D::Line(
                Line2D::new(s_uv, dir)
                    .or_else(|_| Line2D::new(s_uv, Vec2::new(1.0, 0.0)))
                    .ok()?,
            );
            Some(OrientedPCurveEdge {
                curve_3d: EdgeCurve::Line,
                trim: None,
                pcurve,
                start_uv: s_uv,
                end_uv: e_uv,
                start_3d: s3,
                end_3d: e3,
                forward: fwd,
                source_edge_idx: src,
                pave_block_id: None,
                source_topo_edge: None,
            })
        };

    let mut out: Vec<OrientedPCurveEdge> = Vec::new();
    let mut any_crossing = false;
    let mut next_src = base_src;

    // Line sections: split at hole crossings, drop the in-hole sub-segments.
    for s in &line_sections {
        let s0 = frame.project(s.start);
        let s1 = frame.project(s.end);
        let mut ts: Vec<f64> = vec![0.0, 1.0];
        for (b0, b1, _, _) in &hole_segs {
            if let Some(t) = seg_cross_param(s0, s1, *b0, *b1) {
                ts.push(t);
                any_crossing = true;
            }
        }
        ts.compact_sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        ts.dedup_by(|a, b| (*a - *b).abs() < 1e-6);
        for w in ts.windows(2) {
            let (ta, tb) = (w[0], w[1]);
            let tm = 0.5 * (ta + tb);
            let mid = Point2::new(
                s0.x() + (s1.x() - s0.x()) * tm,
                s0.y() + (s1.y() - s0.y()) * tm,
            );
            if hole_polys
                .iter()
                .any(|poly| super::classify_2d::point_in_polygon_2d(mid, poly))
            {
                continue; // sub-segment runs through the cavity — not material
            }
            let lerp2 = |t: f64| {
                Point2::new(
                    s0.x() + (s1.x() - s0.x()) * t,
                    s0.y() + (s1.y() - s0.y()) * t,
                )
            };
            let lerp3 = |t: f64| {
                Point3::new(
                    s.start.x() + (s.end.x() - s.start.x()) * t,
                    s.start.y() + (s.end.y() - s.start.y()) * t,
                    s.start.z() + (s.end.z() - s.start.z()) * t,
                )
            };
            let src = next_src;
            next_src += 1;
            let (ua, ub, pa, pb) = (lerp2(ta), lerp2(tb), lerp3(ta), lerp3(tb));
            let Some(forward) = mk_line(ua, ub, pa, pb, true, Some(src)) else {
                return Ok(None);
            };
            let Some(reverse) = mk_line(ub, ua, pb, pa, false, Some(src)) else {
                return Ok(None);
            };
            out.push(forward);
            out.push(reverse);
        }
    }

    // Hole edges: split at section crossings, keep their stored orientation.
    // Only Line sections split hole edges; arc sections are carried through
    // whole and (per the bail below) never cross a hole.
    let sec_uv: Vec<(Point2, Point2)> = line_sections
        .iter()
        .map(|s| (frame.project(s.start), frame.project(s.end)))
        .collect();
    for (h0, h1, p0, p1) in &hole_segs {
        let mut ts: Vec<f64> = vec![0.0, 1.0];
        for (a0, a1) in &sec_uv {
            if let Some(t) = seg_cross_param(*h0, *h1, *a0, *a1) {
                ts.push(t);
                any_crossing = true;
            }
        }
        ts.compact_sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        ts.dedup_by(|a, b| (*a - *b).abs() < 1e-6);
        for w in ts.windows(2) {
            let (ta, tb) = (w[0], w[1]);
            let lerp2 = |t: f64| {
                Point2::new(
                    h0.x() + (h1.x() - h0.x()) * t,
                    h0.y() + (h1.y() - h0.y()) * t,
                )
            };
            let lerp3 = |t: f64| {
                Point3::new(
                    p0.x() + (p1.x() - p0.x()) * t,
                    p0.y() + (p1.y() - p0.y()) * t,
                    p0.z() + (p1.z() - p0.z()) * t,
                )
            };
            let Some(line) = mk_line(lerp2(ta), lerp2(tb), lerp3(ta), lerp3(tb), true, None) else {
                return Ok(None);
            };
            out.push(line);
        }
    }

    // Arc hole edges: preserve unchanged. Bail if any section crosses an arc's
    // chord (we don't split arcs here, and emitting the arc whole alongside a
    // section that cuts it would leave a dangling crossing).
    for arc in inner_wires
        .iter()
        .flatten()
        .filter(|e| !edge_curve_is_straight(&e.curve_3d))
    {
        let a0 = frame.project(arc.start_3d);
        let a1 = frame.project(arc.end_3d);
        for (s0, s1) in &sec_uv {
            if seg_cross_param(a0, a1, *s0, *s1).is_some() {
                return Ok(None);
            }
        }
        out.push(arc.clone());
    }

    // Arc sections: carried through whole as a forward/reverse pair (one shared
    // source id so `build_topology_face` welds the two sub-face uses to one
    // edge). An arc section that crosses a hole's straight wall (chord test)
    // cannot be reproduced as one sub-edge, so bail — the divider-lip case has
    // its corner arcs on the OUTER ring, clear of the inset cavity openings.
    for s in &arc_sections {
        let s0 = frame.project(s.start);
        let s1 = frame.project(s.end);
        for (b0, b1, _, _) in &hole_segs {
            if seg_cross_param(s0, s1, *b0, *b1).is_some() {
                return Ok(None);
            }
        }
        // An arc whose geometric midpoint (its bulge — not just the chord
        // midpoint) lies inside a hole is entirely over the cavity (air) — drop
        // it. Sampling the arc itself catches an arc that bows into a hole while
        // its endpoints and chord sit clear of it.
        let (ad0, ad1) = s.domain();
        let mid = frame.project(s.curve_3d.evaluate_with_endpoints(
            ad0 + 0.5 * (ad1 - ad0),
            s.start,
            s.end,
        ));
        if hole_polys
            .iter()
            .any(|poly| super::classify_2d::point_in_polygon_2d(mid, poly))
        {
            continue;
        }
        // Recompute the arc's pcurve in THIS face's frame (a plane face: project
        // the 3D arc into `frame`). The stored `pcurve_a` may have been fitted in
        // a different plane frame or on the opposing face, which would disconnect
        // the arc in this UV space — mirror the main section path's plane refit.
        let arc_pcurve = super::pcurve_compute::compute_pcurve_on_surface_in_domain(
            &s.curve_3d,
            s.start,
            s.end,
            s.domain(),
            surface,
            wire_pts,
            Some(frame),
        )?;
        let pcurve_uv = |p: Point3| frame.project(p);
        let src = next_src;
        next_src += 1;
        let su = pcurve_uv(s.start);
        let eu = pcurve_uv(s.end);
        out.push(OrientedPCurveEdge {
            curve_3d: s.curve_3d.clone(),
            trim: s.trim,
            pcurve: arc_pcurve.clone(),
            start_uv: su,
            end_uv: eu,
            start_3d: s.start,
            end_3d: s.end,
            forward: true,
            source_edge_idx: Some(src),
            pave_block_id: s.pave_block_id,
            source_topo_edge: None,
        });
        out.push(OrientedPCurveEdge {
            curve_3d: s.curve_3d.clone(),
            trim: s.trim,
            pcurve: arc_pcurve,
            start_uv: eu,
            end_uv: su,
            start_3d: s.end,
            end_3d: s.start,
            forward: false,
            source_edge_idx: Some(src),
            pave_block_id: s.pave_block_id,
            source_topo_edge: None,
        });
    }

    Ok(any_crossing.then_some((out, passthrough)))
}

/// A plane-face hole with its edges split where sections end strictly
/// inside them, or `None` when no section ends on the hole that way.
///
/// The hole-side counterpart of splitting the outer boundary at every
/// section end ([`split_boundary_edges_at_3d_points`]): a section that
/// leaves the face through a hole ends on one of its edges, and the
/// arrangement needs a vertex there to close the regions either side of it.
/// Only section ends inside the hole's own bounding box are offered, so a
/// face carrying many openings pays for the ones a section reaches and
/// leaves the others whole.
///
/// The hole is split exactly at the section ends that lie on it
/// ([`split_hole_edges_at_anchors`]): those are the vertices phase FF
/// certified there, and the partner face of each section carries the same
/// ones.
///
/// # Errors
///
/// [`AlgoError::FaceSplitFailed`] when two of those vertices are closer
/// than the weld the arrangement applies next: see
/// [`split_hole_edges_at_anchors`].
fn split_hole_at_section_ends(
    hole: &[OrientedPCurveEdge],
    sections: &[SectionEdge],
    frame: &PlaneFrame,
    surface: &FaceSurface,
    linear: f64,
) -> Result<Option<Vec<OrientedPCurveEdge>>, AlgoError> {
    // Every point of an edge lies in the box of its endpoints widened by the
    // edge's own reach: nothing for a line, the radius for a circle, the
    // larger semi-axis for an ellipse, the control net for a spline.
    let mut corners: Vec<Point3> = Vec::with_capacity(hole.len() * 4);
    for edge in hole {
        corners.extend([edge.start_3d, edge.end_3d]);
        let (center, reach) = match &edge.curve_3d {
            EdgeCurve::Line => continue,
            EdgeCurve::Circle(c) => (c.center(), c.radius()),
            EdgeCurve::Ellipse(e) => (e.center(), e.semi_major()),
            EdgeCurve::NurbsCurve(n) => {
                corners.extend(n.control_points().iter().copied());
                continue;
            }
            // Unreachable inside the GFA (`gfa::reject_unsupported_curves`);
            // an unbounded conic has no box, so the hole stays whole.
            EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => return Ok(None),
        };
        let reach = Vec3::new(reach, reach, reach);
        corners.extend([center + reach, center + (-reach)]);
    }
    let Some(bounds) = remus_math::aabb::Aabb3::try_from_points(corners.iter().copied()) else {
        return Ok(None);
    };
    let weld = linear * 100.0;
    let near = |p: Point3| {
        p.x() >= bounds.min.x() - weld
            && p.x() <= bounds.max.x() + weld
            && p.y() >= bounds.min.y() - weld
            && p.y() <= bounds.max.y() + weld
            && p.z() >= bounds.min.z() - weld
            && p.z() <= bounds.max.z() + weld
    };
    let ends: Vec<Point3> = sections
        .iter()
        .filter(|section| (section.start - section.end).length() > linear)
        .flat_map(|section| [section.start, section.end])
        .filter(|&p| near(p))
        .collect();
    if ends.is_empty() {
        return Ok(None);
    }
    let split = split_hole_edges_at_anchors(hole.to_vec(), &ends, frame, surface, linear)?;
    Ok((split.len() > hole.len()).then_some(split))
}

/// A section as the forward and reverse edges a planar arrangement takes, its
/// pcurve fitted in this face's frame.
fn woven_section_pair(
    section: &SectionEdge,
    source: usize,
    frame: &PlaneFrame,
    surface: &FaceSurface,
    wire_pts: &[Point3],
) -> Result<[OrientedPCurveEdge; 2], AlgoError> {
    let pcurve = super::pcurve_compute::compute_pcurve_on_surface_in_domain(
        &section.curve_3d,
        section.start,
        section.end,
        section.domain(),
        surface,
        wire_pts,
        Some(frame),
    )?;
    let (su, eu) = (frame.project(section.start), frame.project(section.end));
    let forward = OrientedPCurveEdge {
        curve_3d: section.curve_3d.clone(),
        trim: section.trim,
        pcurve,
        start_uv: su,
        end_uv: eu,
        start_3d: section.start,
        end_3d: section.end,
        forward: true,
        source_edge_idx: Some(source),
        pave_block_id: section.pave_block_id,
        source_topo_edge: None,
    };
    let reverse = OrientedPCurveEdge {
        start_uv: eu,
        end_uv: su,
        start_3d: section.end,
        end_3d: section.start,
        forward: false,
        ..forward.clone()
    };
    Ok([forward, reverse])
}

/// How a loop sits relative to an outer loop's sampled polygon. Exact for
/// loops from a planar subdivision (loops never cross an outer, so boundary
/// containment of every sampled point decides region containment):
/// - `Nested`: every point inside or on the outer, at least one strictly
///   interior — a genuine hole candidate.
/// - `BoundaryCoincident`: every point ON the outer within its scale-aware
///   boundary tolerance — a re-trace of that outline (the shelled-cup lip
///   fuse weaves these from kept whole-edge duplicate sections).
/// - `Outside`: at least one point strictly outside — not contained.
#[derive(PartialEq, Eq, Clone, Copy)]
enum LoopContainment {
    Nested,
    BoundaryCoincident,
    Outside,
}

fn loop_containment(loop_pts: &[Point2], outer: &[Point2]) -> LoopContainment {
    if outer.len() < 3 {
        return LoopContainment::Outside;
    }
    let eps = super::classify_2d::boundary_eps(outer);
    let mut any_strict = false;
    for &p in loop_pts {
        let on_boundary = super::classify_2d::distance_to_polygon_boundary(p, outer) <= eps;
        if !on_boundary {
            if !super::classify_2d::point_in_polygon_2d(p, outer) {
                return LoopContainment::Outside;
            }
            any_strict = true;
        }
    }
    if any_strict {
        LoopContainment::Nested
    } else {
        LoopContainment::BoundaryCoincident
    }
}

/// Exact distance from `p` to a boundary edge that is a line segment or a
/// circular arc; `None` for other curves, whose distance is left to the
/// sampled polygon.
fn distance_to_boundary_edge(p: Point3, edge: &OrientedPCurveEdge) -> Option<f64> {
    use std::f64::consts::TAU;
    if matches!(edge.curve_3d, EdgeCurve::Line) {
        let d = edge.end_3d - edge.start_3d;
        let len_sq = d.length_squared();
        let s = if len_sq > 0.0 {
            ((p - edge.start_3d).dot(d) / len_sq).clamp(0.0, 1.0)
        } else {
            0.0
        };
        return Some((p - (edge.start_3d + d * s)).length());
    }
    let EdgeCurve::Circle(circle) = &edge.curve_3d else {
        return None;
    };
    let ends = (p - edge.start_3d).length().min((p - edge.end_3d).length());
    let (lo, hi) = edge.trim?;
    let (lo, hi) = (lo.min(hi), lo.max(hi));
    let angle = circle.project(p);
    let on_arc = (-2..=2).any(|k| {
        let a = TAU.mul_add(f64::from(k), angle);
        (lo..=hi).contains(&a)
    });
    Some(if on_arc {
        (circle.evaluate(angle) - p).length().min(ends)
    } else {
        ends
    })
}

/// Whether two loop edges are one curve within `tol`, either way round: their
/// ends agree and so do their quarter, mid and three-quarter points.
fn loop_edges_coincide(a: &OrientedPCurveEdge, b: &OrientedPCurveEdge, tol: f64) -> bool {
    let at = |e: &OrientedPCurveEdge, t: f64| {
        evaluate_edge_at_t(&e.curve_3d, e.start_3d, e.end_3d, e.traversal_domain(), t)
    };
    let along = |flip: bool| {
        [0.25, 0.5, 0.75].iter().all(|&t| {
            let tb = if flip { 1.0 - t } else { t };
            (at(a, t) - at(b, tb)).length() <= tol
        })
    };
    ((a.start_3d - b.start_3d).length() <= tol
        && (a.end_3d - b.end_3d).length() <= tol
        && along(false))
        || ((a.start_3d - b.end_3d).length() <= tol
            && (a.end_3d - b.start_3d).length() <= tol
            && along(true))
}

/// Whether `hole` shares at least one edge with `outer` but not all of them:
/// the region beside an outline, not a re-trace of it.
fn shares_part_of_outline(
    hole: &[OrientedPCurveEdge],
    outer: &[OrientedPCurveEdge],
    tol: f64,
) -> bool {
    let shared = hole
        .iter()
        .filter(|h| outer.iter().any(|o| loop_edges_coincide(h, o, tol)))
        .count();
    shared > 0 && shared < hole.len()
}

/// Whether every edge of a loop runs back over another edge of it within
/// `tol`: a loop that encloses nothing, however its sampled area reads.
fn loop_retraces_itself(wire_loop: &[OrientedPCurveEdge], tol: f64) -> bool {
    wire_loop.iter().enumerate().all(|(i, a)| {
        wire_loop
            .iter()
            .enumerate()
            .any(|(j, b)| i != j && loop_edges_coincide(a, b, tol))
    })
}

/// Attach each whole hole to the sub-face that geometrically contains it.
///
/// A hole is assigned to the INNERMOST containing sub-face (the one whose own
/// interior point lies inside the most other containing sub-faces) so a hole
/// nested inside an annular region lands in the inner ring, not the outer disk.
/// Falls back to the largest sub-face when no sub-face contains the hole's
/// interior probe (degenerate sample or a hole straddling sub-face boundaries),
/// so the hole geometry is never silently dropped.
fn attach_whole_holes(sub_faces: &mut [SplitSubFace], holes: &[Vec<OrientedPCurveEdge>]) {
    if sub_faces.is_empty() || holes.is_empty() {
        return;
    }
    let sub_outer_uv: Vec<Vec<Point2>> = sub_faces
        .iter()
        .map(|sf| sample_wire_loop_uv(&sf.outer_wire))
        .collect();
    let sub_interior: Vec<Point2> = sub_outer_uv
        .iter()
        .map(|pts| super::classify_2d::sample_interior_point(pts))
        .collect();
    let largest_idx = || -> Option<usize> {
        sub_outer_uv
            .iter()
            .enumerate()
            .max_by(|(_, a), (_, b)| {
                super::classify_2d::signed_area_2d(a)
                    .abs()
                    .partial_cmp(&super::classify_2d::signed_area_2d(b).abs())
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .map(|(i, _)| i)
    };
    for hole in holes {
        let hole_pts = sample_wire_loop_uv(hole);
        if hole_pts.len() >= 3 {
            let probe = super::classify_2d::sample_interior_point(&hole_pts);
            let containing: Vec<usize> = (0..sub_faces.len())
                .filter(|&i| super::classify_2d::point_in_polygon_2d(probe, &sub_outer_uv[i]))
                .collect();
            let best = containing.iter().copied().max_by_key(|&i| {
                containing
                    .iter()
                    .filter(|&&j| {
                        j != i
                            && super::classify_2d::point_in_polygon_2d(
                                sub_interior[i],
                                &sub_outer_uv[j],
                            )
                    })
                    .count()
            });
            if let Some(i) = best {
                sub_faces[i].inner_wires.push(hole.clone());
                continue;
            }
        }
        if let Some(idx) = largest_idx() {
            sub_faces[idx].inner_wires.push(hole.clone());
        }
    }
}

/// Conservative proof that straight sections miss each complete circular hole.
/// Unsupported hole/section shapes keep the existing splitting path.
fn line_sections_clear_of_round_holes(
    sections: &[SectionEdge],
    holes: &[Vec<OrientedPCurveEdge>],
    tol: f64,
) -> bool {
    !holes.is_empty()
        && !sections.is_empty()
        && holes.iter().all(|hole| {
            let [edge] = hole.as_slice() else {
                return false;
            };
            let EdgeCurve::Circle(circle) = &edge.curve_3d else {
                return false;
            };
            let (a, b) = edge.traversal_domain();
            if (edge.start_3d - edge.end_3d).length() > tol
                || ((b - a).abs() - std::f64::consts::TAU).abs() * circle.radius() > tol
            {
                return false;
            }
            sections.iter().all(|section| {
                if !matches!(section.curve_3d, EdgeCurve::Line) {
                    return false;
                }
                let direction = section.end - section.start;
                let length2 = direction.length_squared();
                if length2 <= 0.0 {
                    return false;
                }
                let t =
                    ((circle.center() - section.start).dot(direction) / length2).clamp(0.0, 1.0);
                (circle.center() - (section.start + direction * t)).length() > circle.radius() + tol
            })
        })
}

/// True when any traced loop's sampled UV polygon is area-degenerate — the
/// classifier's sliver guard would silently drop it, so the loops path
/// under-represents the face even though the loop COUNT looks fine. The
/// canonical case: a completed 4-way socket-junction circle traced as a
/// 2-arc closed loop whose pcurve-sampled polygon folds to ~zero area while
/// the true disc is πr² (the blind-recess cap the result must keep).
fn wire_loops_have_degenerate_area(loops: &[Vec<OrientedPCurveEdge>], tol: f64) -> bool {
    loops.iter().any(|wl| {
        let pts = sample_wire_loop_uv(wl);
        if pts.len() < 3 {
            return true;
        }
        let area = signed_area_2d(&pts);
        let mut perimeter: f64 = pts.windows(2).map(|w| (w[1] - w[0]).length()).sum();
        if let (Some(first), Some(last)) = (pts.first(), pts.last()) {
            perimeter += (*last - *first).length();
        }
        area.abs() <= perimeter * tol
    })
}

/// Split a wire loop at UV vertices it visits more than once (a "pinch"): a
/// grand-tour trace that absorbed a sub-region as an excursion is separated
/// into the sub-cycle and the rest, recursively. Pure out-and-back excursions
/// separate into zero-area remnants, which are dropped (their edges' other
/// orientation still lives in the sibling region's loop). Comparison is on
/// the raw (unwrapped) UV, so a full-period band's two seam copies — one
/// period apart — never read as a pinch.
fn split_loop_at_pinch_vertices(
    wire: &[OrientedPCurveEdge],
    tol: f64,
) -> Vec<Vec<OrientedPCurveEdge>> {
    let qscale = 1.0 / tol.max(1e-12);
    #[allow(clippy::cast_possible_truncation)]
    let qkey = |p: remus_math::vec::Point2| -> (i64, i64) {
        (
            (p.x() * qscale).round() as i64,
            (p.y() * qscale).round() as i64,
        )
    };
    let mut pending = vec![wire.to_vec()];
    let mut out = Vec::new();
    while let Some(lp) = pending.pop() {
        if lp.len() < 4 {
            out.push(lp);
            continue;
        }
        let mut seen: DetHashMap<(i64, i64), usize> = DetHashMap::default();
        let mut pinch: Option<(usize, usize)> = None;
        for (i, edge) in lp.iter().enumerate() {
            if let Some(&j) = seen.get(&qkey(edge.start_uv)) {
                pinch = Some((j, i));
                break;
            }
            seen.insert(qkey(edge.start_uv), i);
        }
        let Some((j, i)) = pinch else {
            out.push(lp);
            continue;
        };
        let sub = lp[j..i].to_vec();
        let mut rest = lp[..j].to_vec();
        rest.extend_from_slice(&lp[i..]);
        for candidate in [rest, sub] {
            if candidate.is_empty() {
                continue;
            }
            let pts = sample_wire_loop_uv(&candidate);
            let mut perimeter: f64 = pts.windows(2).map(|w| (w[1] - w[0]).length()).sum();
            if let (Some(first), Some(last)) = (pts.first(), pts.last()) {
                perimeter += (*last - *first).length();
            }
            if signed_area_2d(&pts).abs() > perimeter * tol {
                pending.push(candidate);
            }
        }
    }
    out
}

/// True when any wire loop revisits a UV vertex — the signature of a
/// self-crossing trace from the angular wire builder, which the arrangement
/// decomposition can replace with simple (non-self-intersecting) regions even
/// when it produces FEWER loops. A simple closed loop visits each vertex once;
/// a figure-eight or out-and-back revisits one.
///
/// Detection is vertex-topological: it tests only the edges' endpoints
/// (`start_uv`). That is exactly the failure mode this gate targets — the
/// angular builder over-splits by walking out-and-back through a shared UV
/// vertex (see `remove_pendant_sections`), so the bad trace always reuses a
/// vertex. It deliberately does NOT detect a self-crossing that occurs only
/// along an edge's interior (e.g. an arc whose curved path crosses another
/// edge's chord in UV between their endpoints, with no shared vertex). No
/// wire-builder trace produces such a crossing here, so testing arc interiors
/// would add cost without changing any outcome.
fn wire_loops_self_cross(loops: &[Vec<OrientedPCurveEdge>], tol: f64) -> bool {
    let qscale = 1.0 / tol.max(1e-12);
    let qkey = |p: remus_math::vec::Point2| -> (i64, i64) {
        (
            (p.x() * qscale).round() as i64,
            (p.y() * qscale).round() as i64,
        )
    };
    for wire in loops {
        if wire.len() < 3 {
            continue;
        }
        let mut seen: DetHashSet<(i64, i64)> = DetHashSet::default();
        for e in wire {
            if !seen.insert(qkey(e.start_uv)) {
                return true;
            }
        }
    }
    false
}

/// Break co-endpoint circle-arc collisions inside adopted loops by splitting
/// every colliding arc at its angular midpoint — the sanctioned splitter-side
/// pattern for [`merge_duplicate_edges`]'s endpoint-pair key. Two
/// complementary half-rims share both endpoints; left whole, the merge
/// collapses them into one edge used out-and-back, the spur excision then
/// removes that pair, and the freed seam pair becomes wrap-adjacent and is
/// excised too — the cone∪box inscribed-rim fuse lost its entire base rim
/// and base disc this way. Splitting at midpoints gives every piece a unique
/// endpoint pair; `split_arc_edges_at_collinear_vertices` propagates the same
/// cuts to the neighbouring face's coincident rim so both partitions match.
///
/// Only groups whose members have DISTINCT arc midpoints are split: identical
/// twins (the same rim arc appearing once per adjacent band) must stay whole
/// so the merge can weld them, and complementary halves are exactly the
/// distinct-midpoint case. Line pairs are never touched — a cut-annulus band
/// legitimately traverses its seam edge twice, and that pair merging into one
/// edge used forward+reverse is correct topology.
fn split_coendpoint_loop_arcs(loops: &mut [Vec<OrientedPCurveEdge>], surface: &FaceSurface) {
    use std::f64::consts::TAU;

    type QP = (i64, i64, i64);
    const QSCALE: f64 = 1e7;
    let q3 = |p: Point3| -> (i64, i64, i64) {
        (
            (p.x() * QSCALE).round() as i64,
            (p.y() * QSCALE).round() as i64,
            (p.z() * QSCALE).round() as i64,
        )
    };
    let arc_mid = |e: &OrientedPCurveEdge| -> Option<Point3> {
        let EdgeCurve::Circle(ref c) = e.curve_3d else {
            return None;
        };
        let (ns, ne) = if e.forward {
            (e.start_3d, e.end_3d)
        } else {
            (e.end_3d, e.start_3d)
        };
        let s_ang = c.project(ns);
        let span = (c.project(ne) - s_ang).rem_euclid(TAU);
        if span < 1e-9 {
            return None; // closed or degenerate arc
        }
        Some(c.evaluate(s_ang + 0.5 * span))
    };

    let mut pair_mids: DetHashMap<(QP, QP), Vec<QP>> = DetHashMap::default();
    for lp in loops.iter() {
        for e in lp {
            let Some(mid) = arc_mid(e) else { continue };
            let (a, b) = (q3(e.start_3d), q3(e.end_3d));
            let key = if a <= b { (a, b) } else { (b, a) };
            pair_mids.entry(key).or_default().push(q3(mid));
        }
    }
    let colliding: DetHashSet<(QP, QP)> = pair_mids
        .into_iter()
        .filter(|(_, mids)| mids.iter().any(|m| *m != mids[0]))
        .map(|(k, _)| k)
        .collect();
    if colliding.is_empty() {
        return;
    }

    for lp in loops.iter_mut() {
        let mut rebuilt: Vec<OrientedPCurveEdge> = Vec::with_capacity(lp.len() + 2);
        for e in lp.drain(..) {
            let (a, b) = (q3(e.start_3d), q3(e.end_3d));
            let key = if a <= b { (a, b) } else { (b, a) };
            let mid = if colliding.contains(&key) {
                arc_mid(&e)
            } else {
                None
            };
            let Some(mid_3d) = mid else {
                rebuilt.push(e);
                continue;
            };
            let Some((mu_raw, mv)) = surface.project_point(mid_3d) else {
                rebuilt.push(e);
                continue;
            };
            // Each piece takes the period copy of the projected mid-u nearest
            // its OWN retained endpoint. A seam-wrapping arc (stored e.g.
            // 4.71→1.57 through 2π) has its true midpoint at the wrap; the
            // endpoints' average sits half a period away and would fold the
            // piece across the middle of the domain. The two pieces may
            // legitimately land on different copies — that is exactly the
            // unwrapped representation of a seam-crossing split.
            let nearest_copy = |anchor: f64| -> f64 {
                anchor + (mu_raw - anchor + TAU / 2.0).rem_euclid(TAU) - TAU / 2.0
            };
            let mid_uv_first = Point2::new(nearest_copy(e.start_uv.x()), mv);
            let mid_uv_second = Point2::new(nearest_copy(e.end_uv.x()), mv);
            // A cross-section rim arc's UV image is a straight constant-v
            // segment, so the pieces get an exact Line pcurve. Keeping the
            // parent's curved pcurve would make period-aware samplers walk
            // the WHOLE parent curve per piece (they sample non-Line pcurves
            // over their full range), folding the loop polygon to zero area.
            let piece_pcurve = |a: Point2, b: Point2| -> Option<remus_math::curves2d::Curve2D> {
                if (a.y() - b.y()).abs() > 1e-9 {
                    return None;
                }
                let d = b - a;
                if d.length() < 1e-12 {
                    return None;
                }
                remus_math::curves2d::Line2D::new(a, d)
                    .ok()
                    .map(remus_math::curves2d::Curve2D::Line)
            };
            // Pieces drop the parent's pave block id, matching
            // `presplit_sections_at_registry`: the id keys a cross-face
            // edge-sharing cache, so two distinct sub-spans carrying the
            // parent's id could alias; the position-based merge welds the
            // shared pieces instead.
            let mut first = e.clone();
            first.trim = e.sub_trim(e.start_3d, mid_3d);
            first.end_3d = mid_3d;
            first.end_uv = mid_uv_first;
            first.source_edge_idx = None;
            first.pave_block_id = None;
            if let Some(pc) = piece_pcurve(first.start_uv, first.end_uv) {
                first.pcurve = pc;
            }
            let mut second = e;
            second.trim = second.sub_trim(mid_3d, second.end_3d);
            second.start_3d = mid_3d;
            second.start_uv = mid_uv_second;
            second.source_edge_idx = None;
            second.pave_block_id = None;
            if let Some(pc) = piece_pcurve(second.start_uv, second.end_uv) {
                second.pcurve = pc;
            }
            rebuilt.push(first);
            rebuilt.push(second);
        }
        *lp = rebuilt;
    }
}

/// The seam meridian's `u` from a face's boundary edges: the (unique)
/// non-degenerate boundary Line whose endpoints project to one `u` is the
/// generator the periodic face was cut open along.
fn boundary_seam_u(
    boundary_edges: &[OrientedPCurveEdge],
    surface: &FaceSurface,
    tol: f64,
) -> Option<f64> {
    use std::f64::consts::TAU;
    for e in boundary_edges {
        if !matches!(e.curve_3d, EdgeCurve::Line) || (e.start_3d - e.end_3d).length() <= tol {
            continue;
        }
        let (Some((u0, _)), Some((u1, _))) = (
            surface.project_point(e.start_3d),
            surface.project_point(e.end_3d),
        ) else {
            continue;
        };
        let d = (u1 - u0).rem_euclid(TAU);
        if d.min(TAU - d) < 1e-4 {
            return Some(u0);
        }
    }
    None
}

/// Split every section piece that crosses the seam meridian at the crossing
/// point (bisected on the piece's own curve). NURBS pieces are sampled to
/// bracket crossings even when their endpoints coincide. Other chain pieces
/// are u-monotone and subtend less than a half-turn; those already ending on
/// the seam, or not straddling it, pass through unchanged. Split halves clear their UV hints and pave block id, matching
/// `presplit_sections_at_registry`.
fn split_sections_at_seam_meridian(
    sections: &[SectionEdge],
    surface: &FaceSurface,
    seam_u: f64,
    tol: f64,
) -> Vec<SectionEdge> {
    use std::f64::consts::{PI, TAU};
    let wrap = |d: f64| -> f64 { (d + PI).rem_euclid(TAU) - PI };
    let delta_u =
        |p: Point3| -> Option<f64> { surface.project_point(p).map(|(u, _)| wrap(u - seam_u)) };
    let mut out = Vec::with_capacity(sections.len() + 2);
    for s in sections {
        if matches!(s.curve_3d, EdgeCurve::NurbsCurve(_)) {
            let (t0, t1) = s.domain();
            let mut cuts = vec![t0];
            for k in 0..32 {
                let a = (t1 - t0).mul_add(f64::from(k) / 32.0, t0);
                let b = (t1 - t0).mul_add(f64::from(k + 1) / 32.0, t0);
                let eval = |t| s.curve_3d.evaluate_with_endpoints(t, s.start, s.end);
                let (Some(fa), Some(fb)) = (delta_u(eval(a)), delta_u(eval(b))) else {
                    continue;
                };
                if fa * fb >= 0.0 || (fa - fb).abs() >= PI {
                    continue;
                }
                let (mut lo, mut hi) = (a, b);
                for _ in 0..60 {
                    let mid = f64::midpoint(lo, hi);
                    let Some(fm) = delta_u(eval(mid)) else {
                        break;
                    };
                    if (fm > 0.0) == (fa > 0.0) {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                let t = f64::midpoint(lo, hi);
                let p = eval(t);
                if (p - s.start).length() > tol * 10.0 && (p - s.end).length() > tol * 10.0 {
                    cuts.push(t);
                }
            }
            cuts.push(t1);
            for interval in cuts.windows(2) {
                let mut piece = s.clone();
                piece.trim = Some((interval[0], interval[1]));
                piece.start = s
                    .curve_3d
                    .evaluate_with_endpoints(interval[0], s.start, s.end);
                piece.end = s
                    .curve_3d
                    .evaluate_with_endpoints(interval[1], s.start, s.end);
                piece.start_uv_a = None;
                piece.end_uv_a = None;
                piece.start_uv_b = None;
                piece.end_uv_b = None;
                piece.pave_block_id = None;
                out.push(piece);
            }
            continue;
        }
        let (Some(d0), Some(d1)) = (delta_u(s.start), delta_u(s.end)) else {
            out.push(s.clone());
            continue;
        };
        let straddles = d0 * d1 < 0.0 && (d0 - d1).abs() < PI && d0.abs() > 1e-9 && d1.abs() > 1e-9;
        if !straddles {
            out.push(s.clone());
            continue;
        }
        let (t0, t1) = s.domain();
        let (mut lo, mut hi, f_lo) = (t0, t1, d0);
        for _ in 0..60 {
            let tm = 0.5 * (lo + hi);
            let Some(fm) = delta_u(s.curve_3d.evaluate_with_endpoints(tm, s.start, s.end)) else {
                break;
            };
            if (fm > 0.0) == (f_lo > 0.0) {
                lo = tm;
            } else {
                hi = tm;
            }
        }
        let p = s
            .curve_3d
            .evaluate_with_endpoints(0.5 * (lo + hi), s.start, s.end);
        if (p - s.start).length() <= tol * 10.0 || (p - s.end).length() <= tol * 10.0 {
            out.push(s.clone());
            continue;
        }
        let mut first = s.clone();
        let split_t = 0.5 * (lo + hi);
        first.trim = s.trim.map(|(start, _)| (start, split_t));
        first.end = p;
        let mut second = s.clone();
        second.trim = s.trim.map(|(_, end)| (split_t, end));
        second.start = p;
        for piece in [&mut first, &mut second] {
            piece.start_uv_a = None;
            piece.end_uv_a = None;
            piece.start_uv_b = None;
            piece.end_uv_b = None;
            piece.pave_block_id = None;
        }
        out.push(first);
        out.push(second);
    }
    out
}

/// Each boundary seam Line's axial span `[lo, hi]` and construction source.
///
/// A band emitter rebuilds the seam between its levels, and each rebuilt
/// piece lies on one of these Lines, so it carries that edge's source
/// (lineage and tolerance) like any other split boundary piece. A span that
/// does not project is left out: it can only withhold a source, never change
/// whether an emitter applies.
fn seam_spans(
    surface: &FaceSurface,
    seam_edges: &[&OrientedPCurveEdge],
) -> Vec<(f64, f64, Option<usize>)> {
    seam_edges
        .iter()
        .filter_map(|e| {
            let (_, va) = surface.project_point(e.start_3d)?;
            let (_, vb) = surface.project_point(e.end_3d)?;
            Some((va.min(vb), va.max(vb), e.source_topo_edge))
        })
        .collect()
}

/// The construction source of a seam piece spanning `[lo, hi]`: the
/// `source_topo_edge` shared by every [`seam_spans`] entry that covers it.
/// `None` when no span covers the piece, a covering span has no source, or
/// covering spans disagree, so an unsourced piece stays honestly unresolved
/// rather than borrowing a neighbour's edge.
fn seam_source(spans: &[(f64, f64, Option<usize>)], lo: f64, hi: f64, tol: f64) -> Option<usize> {
    let mut covering = spans
        .iter()
        .filter(|&&(s_lo, s_hi, _)| s_lo <= lo + tol && hi <= s_hi + tol)
        .map(|&(_, _, source)| source);
    let first = covering.next()??;
    covering
        .all(|source| source == Some(first))
        .then_some(first)
}

/// Split a u-periodic cylinder/cone lateral into STACKED BANDS along every
/// section chain that winds the periodic direction — the chain generalization
/// of [`split_periodic_face_into_bands`], whose separators must be closed
/// circles at constant `v`. Mirrors its structure: same boundary
/// preconditions (two closed rim circles + seam lines), same per-band wire
/// shape (lower separator, seam up, upper separator, seam down), same
/// precomputed interior points.
///
/// `N` separators give `N + 1` bands and the caller's classification keeps
/// whichever are material. ONE separator is the circle-outside cone∪box fuse's
/// wavy band. TWO is a lateral drilled clean THROUGH: on a cross-drilled
/// shaft's bore tube the entry rim and the exit rim each wind the bore's
/// period once, and the tube the drill leaves inside the shaft is the middle
/// band. Reading those rims as contractible holes instead — what the
/// internal-loops path does with them — builds a disc off each rim and drops
/// the whole tube between them.
///
/// Returns `None` (caller falls through) unless: the boundary is exactly two
/// closed rims + seam edges; EVERY section belongs to a winding chain; each
/// chain has a vertex on the seam meridian (the seam-anchoring pre-step
/// guarantees this for winding chains); every chain sample stays strictly
/// between the rims; and the chains are strictly ordered in `v` at every `u`.
///
/// That last condition is what keeps the EQUAL-radius cross-drill out. There
/// the two breakout rims meet at the saddle points, so there is no band
/// between them — and they do not wind either (the quadratic's ±√ branches are
/// the upper and lower envelopes, each doubling back over half the tube), so
/// they never reach here in the first place. Both readings agree, and that
/// case keeps the disc-per-loop treatment that measures it correctly.
#[allow(clippy::too_many_lines, clippy::items_after_statements)]
fn split_periodic_face_by_winding_chain(
    surface: &FaceSurface,
    boundary_edges: &[OrientedPCurveEdge],
    sections: &[SectionEdge],
    rank: Rank,
    reversed: bool,
    face_id: FaceId,
    tol: f64,
) -> Option<Vec<SplitSubFace>> {
    use std::f64::consts::{PI, TAU};

    if !matches!(surface, FaceSurface::Cylinder(_) | FaceSurface::Cone(_)) {
        return None;
    }
    let close_tol = tol * 100.0;

    // Every section must belong to a winding chain: a leftover piece would be
    // silently dropped by the band assembly below.
    let chains = winding_section_chains(sections, surface, tol)?;

    // Boundary: exactly two closed rim circles plus seam Line edges.
    let mut boundary_circles: Vec<&OrientedPCurveEdge> = Vec::new();
    let mut seam_edges: Vec<&OrientedPCurveEdge> = Vec::new();
    for e in boundary_edges {
        let is_closed = (e.start_3d - e.end_3d).length() < close_tol;
        match (&e.curve_3d, is_closed) {
            (EdgeCurve::Circle(_), true) => boundary_circles.push(e),
            (EdgeCurve::Ellipse(ellipse), true)
                if (ellipse.semi_major() - ellipse.semi_minor()).abs() < tol =>
            {
                boundary_circles.push(e);
            }
            (EdgeCurve::Line, false) => seam_edges.push(e),
            _ => return None,
        }
    }
    if boundary_circles.len() != 2 || seam_edges.is_empty() {
        return None;
    }
    let (seam_u, _) = surface.project_point(seam_edges[0].start_3d)?;
    let wrap_pi = |d: f64| -> f64 { (d + PI).rem_euclid(TAU) - PI };

    let circle_v = |e: &OrientedPCurveEdge| -> Option<f64> {
        let (_, v) = surface.project_point(e.start_3d)?;
        let on_seam = surface.evaluate(seam_u, v)?;
        ((on_seam - e.start_3d).length() < close_tol).then_some(v)
    };
    let v0 = circle_v(boundary_circles[0])?;
    let v1 = circle_v(boundary_circles[1])?;
    let (v_bot, bot_edge, v_top, top_edge) = if v0 < v1 {
        (v0, boundary_circles[0], v1, boundary_circles[1])
    } else {
        (v1, boundary_circles[1], v0, boundary_circles[0])
    };
    if v_top - v_bot < close_tol {
        return None;
    }

    // Reference traversal tangent: how the bottom rim runs at the seam. A
    // chain aligned with it plays the LOWER role as listed, else it is
    // flipped (the circle-band rule).
    let ref_tan = {
        let t = match &bot_edge.curve_3d {
            EdgeCurve::Circle(c) => c.tangent(c.project(bot_edge.start_3d)),
            EdgeCurve::Ellipse(c) => c.tangent(c.project(bot_edge.start_3d)),
            _ => return None,
        };
        if bot_edge.forward { t } else { -t }
    };

    let traversal_start = |&(idx, fwd): &(usize, bool)| -> Point3 {
        let s = &sections[idx];
        if fwd { s.start } else { s.end }
    };

    // One separator per winding chain: seam-anchored, sampled, and
    // materialized in both traversal roles.
    struct Separator {
        /// `v` where the separator meets the seam meridian.
        v_seam: f64,
        /// The separator's own 3D vertex on the seam. Re-evaluating the
        /// surface there instead would land up to the section curve's FIT
        /// error away, and a shallow breakout rim (a narrow cross-drill) misses
        /// by more than the vertex quantum — the seam segment then gets its own
        /// duplicate vertices and the band's wire does not close.
        seam_3d: Point3,
        /// `(u, v)` samples along the separator, for ordering and interiors.
        samples: Vec<(f64, f64)>,
        lower: Vec<OrientedPCurveEdge>,
        upper: Vec<OrientedPCurveEdge>,
    }
    let mut separators: Vec<Separator> = Vec::with_capacity(chains.len());

    for chain in chains {
        // Rotate the chain to start at its seam-anchored vertex.
        let seam_pos = chain.iter().position(|entry| {
            surface
                .project_point(traversal_start(entry))
                .is_some_and(|(u, _)| wrap_pi(u - seam_u).abs() < 1e-6)
        })?;
        let mut chain: Vec<(usize, bool)> = chain;
        chain.rotate_left(seam_pos);
        let (_, v_seam) = surface.project_point(traversal_start(&chain[0]))?;

        // Every chain sample must sit strictly between the rims, and the
        // chain's v profile is recorded per sample for the ordering test and
        // the interior-point lookup below.
        let mut samples: Vec<(f64, f64)> = Vec::new();
        for &(idx, _) in &chain {
            let s = &sections[idx];
            for k in 0..=8 {
                let (d0, d1) = s.domain();
                let t = d0 + (d1 - d0) * (f64::from(k) / 8.0);
                let p = s.curve_3d.evaluate_with_endpoints(t, s.start, s.end);
                let (u, v) = surface.project_point(p)?;
                if v < v_bot + close_tol || v > v_top - close_tol {
                    return None;
                }
                samples.push((u, v));
            }
        }

        let chain_tan = {
            let (idx, fwd) = chain[0];
            let s = &sections[idx];
            let (d0, d1) = s.domain();
            let t_at = if fwd { d0 } else { d1 };
            let tan = s.curve_3d.tangent_with_endpoints(t_at, s.start, s.end);
            if fwd { tan } else { -tan }
        };
        // Aligned with the bottom rim's traversal ⇒ the chain plays the LOWER
        // role as listed (the circle-band rule). A REVERSED face takes the
        // opposite winding: its normal is flipped, so a wire wound like the
        // un-reversed face's would traverse every shared edge the same way its
        // neighbour does instead of the opposite way, and the shell reads as
        // inconsistently oriented. Tool faces in a Cut are exactly that — a
        // cross-drill's bore tube is the tool's lateral, reversed to face into
        // the void.
        let chain_is_lower_role = (chain_tan.dot(ref_tan) > 0.0) != reversed;

        // Materialize the chain as pcurve edges in a given traversal
        // direction, walking UV u with nearest-copy continuity from the seam.
        let build_chain = |as_ordered: bool| -> Option<Vec<OrientedPCurveEdge>> {
            let entries: Vec<(usize, bool)> = if as_ordered {
                chain.clone()
            } else {
                chain.iter().rev().map(|&(i, f)| (i, !f)).collect()
            };
            let mut out = Vec::with_capacity(entries.len());
            let mut u_prev = seam_u;
            for (idx, fwd) in entries {
                let s = &sections[idx];
                let (from, to) = if fwd {
                    (s.start, s.end)
                } else {
                    (s.end, s.start)
                };
                let (u_raw0, v0) = surface.project_point(from)?;
                let (u_raw1, v1) = surface.project_point(to)?;
                let u0 = u_prev + wrap_pi(u_raw0 - u_prev);
                let u1 = u0 + wrap_pi(u_raw1 - u_raw0);
                u_prev = u1;
                let pcurve = match rank {
                    Rank::A => s.pcurve_a.clone(),
                    Rank::B => s.pcurve_b.clone(),
                };
                out.push(OrientedPCurveEdge {
                    curve_3d: s.curve_3d.clone(),
                    trim: s.trim,
                    pcurve,
                    start_uv: Point2::new(u0, v0),
                    end_uv: Point2::new(u1, v1),
                    start_3d: from,
                    end_3d: to,
                    forward: fwd,
                    source_edge_idx: None,
                    pave_block_id: s.pave_block_id,
                    source_topo_edge: None,
                });
            }
            Some(out)
        };
        separators.push(Separator {
            v_seam,
            seam_3d: traversal_start(&chain[0]),
            samples,
            lower: build_chain(chain_is_lower_role)?,
            upper: build_chain(!chain_is_lower_role)?,
        });
    }

    separators.compact_sort_by(|a, b| {
        a.v_seam
            .partial_cmp(&b.v_seam)
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    // The separators must be strictly ordered in v at EVERY u, not merely
    // where they cross the seam: two that touch or cross bound no band, and
    // stacking them anyway would emit overlapping sub-faces. Compared sample
    // by sample against the neighbour's v at the nearest u.
    let v_at = |sep: &Separator, u: f64| -> Option<f64> {
        sep.samples
            .iter()
            .min_by(|a, b| {
                wrap_pi(a.0 - u)
                    .abs()
                    .partial_cmp(&wrap_pi(b.0 - u).abs())
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .map(|&(_, v)| v)
    };
    for w in separators.windows(2) {
        for &(u, v_lo) in &w[0].samples {
            if v_at(&w[1], u)? - v_lo < close_tol {
                return None;
            }
        }
        for &(u, v_hi) in &w[1].samples {
            if v_hi - v_at(&w[0], u)? < close_tol {
                return None;
            }
        }
    }

    let seam_spans = seam_spans(surface, &seam_edges);
    let mk_seam = |va: f64, vb: f64, pa: Point3, pb: Point3| -> Option<OrientedPCurveEdge> {
        let dir = remus_math::vec::Vec2::new(0.0, if vb > va { 1.0 } else { -1.0 });
        let pcurve = remus_math::curves2d::Curve2D::Line(
            remus_math::curves2d::Line2D::new(Point2::new(seam_u, va), dir).ok()?,
        );
        Some(OrientedPCurveEdge {
            curve_3d: EdgeCurve::Line,
            trim: None,
            pcurve,
            start_uv: Point2::new(seam_u, va),
            end_uv: Point2::new(seam_u, vb),
            start_3d: pa,
            end_3d: pb,
            forward: true,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: seam_source(&seam_spans, va.min(vb), va.max(vb), close_tol),
        })
    };

    // Levels bottom-to-top: the bottom rim, each separator, the top rim. A
    // rim plays both roles unchanged and holds one v everywhere; a separator
    // carries its two traversals and its v at the antipodal meridian, where
    // the band interiors are sampled.
    let u_q = (seam_u + PI).rem_euclid(TAU);
    /// One boundary of a band: a rim or a separator, in both traversal roles.
    struct Level {
        /// `v` where it meets the seam meridian.
        v_seam: f64,
        /// `v` at the antipodal meridian, where band interiors are sampled.
        v_antipodal: f64,
        /// Its 3D vertex on the seam.
        seam_3d: Point3,
        lower: Vec<OrientedPCurveEdge>,
        upper: Vec<OrientedPCurveEdge>,
    }
    let rim_level = |edge: &OrientedPCurveEdge, v: f64| Level {
        v_seam: v,
        v_antipodal: v,
        seam_3d: edge.start_3d,
        lower: vec![edge.clone()],
        upper: vec![edge.clone()],
    };
    let mut levels: Vec<Level> = Vec::with_capacity(separators.len() + 2);
    levels.push(rim_level(bot_edge, v_bot));
    for sep in separators {
        levels.push(Level {
            v_seam: sep.v_seam,
            v_antipodal: v_at(&sep, u_q)?,
            seam_3d: sep.seam_3d,
            lower: sep.lower,
            upper: sep.upper,
        });
    }
    levels.push(rim_level(top_edge, v_top));

    // Each band: its lower level in the lower role, seam up, its upper level
    // in the upper role, seam back down.
    let mut bands = Vec::with_capacity(levels.len() - 1);
    for w in levels.windows(2) {
        let (a, b) = (&w[0], &w[1]);
        let mut wire = a.lower.clone();
        wire.push(mk_seam(a.v_seam, b.v_seam, a.seam_3d, b.seam_3d)?);
        wire.extend(b.upper.iter().cloned());
        wire.push(mk_seam(b.v_seam, a.v_seam, b.seam_3d, a.seam_3d)?);
        bands.push(SplitSubFace {
            surface: surface.clone(),
            outer_wire: wire,
            inner_wires: Vec::new(),
            reversed,
            parent: face_id,
            rank,
            precomputed_interior: Some(
                surface.evaluate(u_q, f64::midpoint(a.v_antipodal, b.v_antipodal))?,
            ),
        });
    }
    Some(bands)
}

/// Split a u-periodic cylinder/cone lateral cut by MARCHED section chains
/// that run between its rims (B39's torus–cone cells: a torus tube biting a
/// frustum wall). Two configurations, both beyond the greedy walker:
///
/// - **Notch** — one chain leaves a rim and re-enters the SAME rim. The
///   remainder is still an annulus, so its wire needs the seam both ways, and
///   under periodic vertex keys the walker closes on its first return to the
///   start vertex (up the seam, round the notched rim, back down the same
///   seam) and drops the far rim.
/// - **Sectors** — two chains, each from one rim to the other, cut the
///   lateral into two sectors. The rims' pcurves are anchored at the seam
///   and unwrap in opposite senses, so the sector clear of the seam, traced
///   from a rim piece, closes 2π away from where it started; the walker reads
///   that as a seam false-closure and discards it. The seam-side sector
///   survives, which is all a fuse keeps — a cut or common needs the other.
///
/// Both are assembled directly in the band-wire convention of
/// [`split_periodic_face_by_winding_chain`] (lower rim, seam up, upper rim,
/// seam down; rims in their stored traversal from the seam vertex): each
/// touched rim is split at the chain ends, the rim span between them bounds
/// the region clear of the seam, and the chains are spliced in its place.
///
/// Returns `None` (caller falls through) unless: the boundary is two closed
/// rim circles or one circle and a cone apex, plus seam lines; every section
/// is a NURBS piece (including rational conics)
/// (lines, rings and conics keep the calibrated ruling/rectilinear paths); the
/// sections chain into one same-rim chain or two rim-to-rim chains; every
/// chain stays strictly between the rims away from its ends, spans less than
/// half a period and keeps off the seam meridian; and the rim spans pair up
/// with the chains without crossing.
#[allow(clippy::too_many_lines)]
fn split_periodic_face_by_rim_chains(
    surface: &FaceSurface,
    boundary_edges: &[OrientedPCurveEdge],
    sections: &[SectionEdge],
    rank: Rank,
    reversed: bool,
    face_id: FaceId,
    tol: f64,
) -> Result<Option<Vec<SplitSubFace>>, AlgoError> {
    use std::f64::consts::{PI, TAU};

    /// One open section chain with its rim ends and unwrapped `(u, v)` samples.
    struct Chain {
        entries: Vec<(usize, bool)>,
        start: Point3,
        end: Point3,
        start_bot: bool,
        end_bot: bool,
        samples: Vec<(f64, f64)>,
    }

    if !matches!(surface, FaceSurface::Cylinder(_) | FaceSurface::Cone(_)) || sections.is_empty() {
        return Ok(None);
    }
    let close_tol = tol * 100.0;
    if sections.iter().any(|s| {
        !matches!(s.curve_3d, EdgeCurve::NurbsCurve(_)) || (s.start - s.end).length() < close_tol
    }) {
        return Ok(None);
    }

    // Two rim circles, or one rim and a pointed cone apex. The latter
    // has no lower rim edge; the kept band closes along its doubled seam.
    let mut rims: Vec<&OrientedPCurveEdge> = Vec::new();
    let mut seam_edges: Vec<&OrientedPCurveEdge> = Vec::new();
    for e in boundary_edges {
        let is_closed = (e.start_3d - e.end_3d).length() < close_tol;
        match (&e.curve_3d, is_closed) {
            (EdgeCurve::Circle(_), true) => rims.push(e),
            (EdgeCurve::Line, false) => seam_edges.push(e),
            // B24: exhaustive over `EdgeCurve` — only closed rim circles and
            // open seam lines bound the lateral here; anything else declines.
            (EdgeCurve::Circle(_), false)
            | (EdgeCurve::Line, true)
            | (
                EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_),
                _,
            ) => return Ok(None),
        }
    }
    let apex = if let FaceSurface::Cone(cone) = surface {
        Some(cone.apex())
    } else {
        None
    };
    let pointed = rims.len() == 1
        && apex.is_some_and(|apex| {
            seam_edges
                .iter()
                .any(|e| (e.start_3d - apex).length() <= tol || (e.end_3d - apex).length() <= tol)
        });
    if !(rims.len() == 2 || pointed) || seam_edges.is_empty() {
        return Ok(None);
    }
    let Some((seam_u, _)) = surface.project_point(rims[0].start_3d) else {
        return Ok(None);
    };
    let wrap_pi = |d: f64| -> f64 { (d + PI).rem_euclid(TAU) - PI };
    let rim_v = |e: &OrientedPCurveEdge| -> Option<f64> {
        let (_, v) = surface.project_point(e.start_3d)?;
        let on_seam = surface.evaluate(seam_u, v)?;
        ((on_seam - e.start_3d).length() < close_tol).then_some(v)
    };
    let Some(v0) = rim_v(rims[0]) else {
        return Ok(None);
    };
    let (v_bot, bot_edge, v_top, top_edge) = if pointed {
        (0.0, None, v0, rims[0])
    } else {
        let Some(v1) = rim_v(rims[1]) else {
            return Ok(None);
        };
        if v0 < v1 {
            (v0, Some(rims[0]), v1, rims[1])
        } else {
            (v1, Some(rims[1]), v0, rims[0])
        }
    };
    if v_top - v_bot < close_tol {
        return Ok(None);
    }
    // Which rim a chain end sits on: `Some(true)` bottom, `Some(false)` top.
    let rim_of = |p: Point3| -> Option<bool> {
        let (_, v) = surface.project_point(p)?;
        if (v - v_bot).abs() < close_tol {
            Some(true)
        } else if (v - v_top).abs() < close_tol {
            Some(false)
        } else {
            None
        }
    };

    // Chain the sections into open chains by shared 3D endpoints.
    let start_of = |&(i, fwd): &(usize, bool)| {
        if fwd {
            sections[i].start
        } else {
            sections[i].end
        }
    };
    let end_of = |&(i, fwd): &(usize, bool)| {
        if fwd {
            sections[i].end
        } else {
            sections[i].start
        }
    };
    let mut used = vec![false; sections.len()];
    let mut chains: Vec<Vec<(usize, bool)>> = Vec::new();
    while let Some(seed) = used.iter().position(|u| !u) {
        used[seed] = true;
        let mut chain = vec![(seed, true)];
        loop {
            let (Some(tail), Some(head)) = (chain.last().map(end_of), chain.first().map(start_of))
            else {
                return Ok(None);
            };
            let next = sections.iter().enumerate().find_map(|(i, s)| {
                if used[i] {
                    None
                } else if (s.start - tail).length() < close_tol {
                    Some((i, true, true))
                } else if (s.end - tail).length() < close_tol {
                    Some((i, false, true))
                } else if (s.end - head).length() < close_tol {
                    Some((i, true, false))
                } else if (s.start - head).length() < close_tol {
                    Some((i, false, false))
                } else {
                    None
                }
            });
            let Some((i, fwd, at_tail)) = next else {
                break;
            };
            used[i] = true;
            if at_tail {
                chain.push((i, fwd));
            } else {
                chain.insert(0, (i, fwd));
            }
        }
        chains.push(chain);
    }
    if chains.is_empty() || chains.len() > 2 {
        return Ok(None);
    }

    // Per chain: its ends' rims and (u, v) samples with u unwrapped along the
    // chain. Interior samples must sit strictly between the rims; the u span
    // must stay under half a period and clear of the seam meridian.
    let mut infos: Vec<Chain> = Vec::with_capacity(chains.len());
    for entries in chains {
        let (Some(start), Some(end)) = (entries.first().map(start_of), entries.last().map(end_of))
        else {
            return Ok(None);
        };
        if (start - end).length() < close_tol {
            return Ok(None); // closed: an internal loop, not a rim chain
        }
        let (Some(start_bot), Some(end_bot)) = (rim_of(start), rim_of(end)) else {
            return Ok(None);
        };
        let mut samples: Vec<(f64, f64)> = Vec::new();
        for &(i, fwd) in &entries {
            let s = &sections[i];
            let (d0, d1) = s.domain();
            for k in 0..=16 {
                let f = f64::from(k) / 16.0;
                let f = if fwd { f } else { 1.0 - f };
                let p =
                    s.curve_3d
                        .evaluate_with_endpoints((d1 - d0).mul_add(f, d0), s.start, s.end);
                let Some((u, v)) = surface.project_point(p) else {
                    return Ok(None);
                };
                let u = samples
                    .last()
                    .map_or(u, |&(u_prev, _)| u_prev + wrap_pi(u - u_prev));
                samples.push((u, v));
            }
        }
        if samples.len() < 3
            || !samples[1..samples.len() - 1]
                .iter()
                .all(|&(_, v)| v > v_bot + close_tol && v < v_top - close_tol)
        {
            return Ok(None);
        }
        let u_min = samples.iter().map(|s| s.0).fold(f64::INFINITY, f64::min);
        let u_max = samples
            .iter()
            .map(|s| s.0)
            .fold(f64::NEG_INFINITY, f64::max);
        if u_max - u_min > PI {
            return Ok(None);
        }
        let seam_off = (seam_u - u_min).rem_euclid(TAU);
        if seam_off <= u_max - u_min + close_tol || seam_off >= TAU - close_tol {
            return Ok(None);
        }
        infos.push(Chain {
            entries,
            start,
            end,
            start_bot,
            end_bot,
            samples,
        });
    }
    let notch = infos.len() == 1 && infos[0].start_bot == infos[0].end_bot;
    let sectors = !pointed && infos.len() == 2 && infos.iter().all(|c| c.start_bot != c.end_bot);
    if !notch && !sectors {
        return Ok(None);
    }

    // Split a rim at two chain ends. Pieces run in the rim's own traversal
    // from its seam vertex (the splitter also halves any piece past half a
    // turn), so the span between the ends is the one clear of the seam.
    // Returns the pieces and the indices of the pieces ending at the first
    // and second end met along the traversal.
    let split_rim = |rim: &OrientedPCurveEdge,
                     p: Point3,
                     q: Point3|
     -> Result<Option<(Vec<OrientedPCurveEdge>, usize, usize)>, AlgoError> {
        let pieces =
            split_boundary_edges_at_3d_points(vec![rim.clone()], &[p, q], None, surface, tol)?;
        let ends_at = |x: Point3| {
            pieces
                .iter()
                .position(|e| (e.end_3d - x).length() < close_tol)
        };
        let (Some(ip), Some(iq)) = (ends_at(p), ends_at(q)) else {
            return Ok(None);
        };
        let (ix, iy) = if ip < iq { (ip, iq) } else { (iq, ip) };
        if ix == iy || iy + 1 >= pieces.len() {
            return Ok(None);
        }
        Ok(Some((pieces, ix, iy)))
    };

    // A chain materialized as pcurve edges from `from` to its other end,
    // walking u with nearest-copy continuity from `u_start`.
    let build_chain = |c: &Chain, from: Point3, u_start: f64| -> Option<Vec<OrientedPCurveEdge>> {
        let entries: Vec<(usize, bool)> = if (c.start - from).length() < close_tol {
            c.entries.clone()
        } else {
            c.entries.iter().rev().map(|&(i, f)| (i, !f)).collect()
        };
        let mut out = Vec::with_capacity(entries.len());
        let mut u_prev = u_start;
        for (idx, fwd) in entries {
            let s = &sections[idx];
            let (a, b) = if fwd {
                (s.start, s.end)
            } else {
                (s.end, s.start)
            };
            let (u_raw0, va) = surface.project_point(a)?;
            let (u_raw1, vb) = surface.project_point(b)?;
            let u0 = u_prev + wrap_pi(u_raw0 - u_prev);
            let u1 = u0 + wrap_pi(u_raw1 - u_raw0);
            u_prev = u1;
            out.push(OrientedPCurveEdge {
                curve_3d: s.curve_3d.clone(),
                trim: s.trim,
                pcurve: match rank {
                    Rank::A => s.pcurve_a.clone(),
                    Rank::B => s.pcurve_b.clone(),
                },
                start_uv: Point2::new(u0, va),
                end_uv: Point2::new(u1, vb),
                start_3d: a,
                end_3d: b,
                forward: fwd,
                source_edge_idx: None,
                pave_block_id: s.pave_block_id,
                source_topo_edge: None,
            });
        }
        Some(out)
    };
    let seam_spans = seam_spans(surface, &seam_edges);
    let mk_seam = |va: f64, vb: f64, pa: Point3, pb: Point3| -> Option<OrientedPCurveEdge> {
        let dir = remus_math::vec::Vec2::new(0.0, if vb > va { 1.0 } else { -1.0 });
        let pcurve = remus_math::curves2d::Curve2D::Line(
            remus_math::curves2d::Line2D::new(Point2::new(seam_u, va), dir).ok()?,
        );
        Some(OrientedPCurveEdge {
            curve_3d: EdgeCurve::Line,
            trim: None,
            pcurve,
            start_uv: Point2::new(seam_u, va),
            end_uv: Point2::new(seam_u, vb),
            start_3d: pa,
            end_3d: pb,
            forward: true,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: seam_source(&seam_spans, va.min(vb), va.max(vb), close_tol),
        })
    };
    // `(u, v)` of a rim span's middle piece midpoint.
    let span_mid = |span: &[OrientedPCurveEdge]| -> Option<(f64, f64)> {
        let e = span.get(span.len() / 2)?;
        let (d0, d1) = e.traversal_domain();
        let p = e
            .curve_3d
            .evaluate_with_endpoints(f64::midpoint(d0, d1), e.start_3d, e.end_3d);
        surface.project_point(p)
    };
    // Interior point of a region on the meridian through a rim point: from
    // that rim toward `v_to`, halfway to the first chain crossing (or `v_to`).
    // Also reports whether a chain was met.
    let interior_toward = |(u0, v_from): (f64, f64), v_to: f64| -> Option<(Point3, bool)> {
        let mut reach = v_to;
        let mut met = false;
        for c in &infos {
            for w in c.samples.windows(2) {
                let (d0, d1) = (wrap_pi(w[0].0 - u0), wrap_pi(w[1].0 - u0));
                if d0 * d1 > 0.0 || (d1 - d0).abs() > PI || (d1 - d0).abs() < f64::EPSILON {
                    continue;
                }
                let v = w[0].1 + (w[1].1 - w[0].1) * (d0 / (d0 - d1));
                if (v - v_from) * (reach - v) > 0.0 {
                    reach = v;
                    met = true;
                }
            }
        }
        Some((surface.evaluate(u0, f64::midpoint(v_from, reach))?, met))
    };
    let region = |wire: Vec<OrientedPCurveEdge>, interior: Point3| SplitSubFace {
        surface: surface.clone(),
        outer_wire: wire,
        inner_wires: Vec::new(),
        reversed,
        parent: face_id,
        rank,
        precomputed_interior: Some(interior),
    };
    let bot_point = if let Some(edge) = bot_edge {
        edge.start_3d
    } else if let Some(apex) = apex {
        apex
    } else {
        return Ok(None);
    };
    let (Some(seam_up), Some(seam_down)) = (
        mk_seam(v_bot, v_top, bot_point, top_edge.start_3d),
        mk_seam(v_top, v_bot, top_edge.start_3d, bot_point),
    ) else {
        return Ok(None);
    };

    if notch {
        let c = &infos[0];
        let (notched, v_rim, far, v_far) = if c.start_bot {
            let Some(bot_edge) = bot_edge else {
                return Ok(None);
            };
            (bot_edge, v_bot, Some(top_edge), v_top)
        } else {
            (top_edge, v_top, bot_edge, v_bot)
        };
        let Some((pieces, ix, iy)) = split_rim(notched, c.start, c.end)? else {
            return Ok(None);
        };
        let floor = &pieces[ix + 1..=iy];
        let (x, y) = (pieces[ix].end_3d, pieces[iy].end_3d);
        let (Some(chain_xy), Some(chain_yx), Some(floor_uv), Some(far_uv)) = (
            build_chain(c, x, pieces[ix].end_uv.x()),
            build_chain(c, y, pieces[iy].end_uv.x()),
            span_mid(floor),
            far.map_or_else(
                || span_mid(floor).map(|(u, _)| (u, v_far)),
                |far| span_mid(std::slice::from_ref(far)),
            ),
        ) else {
            return Ok(None);
        };
        // The floor span must lie under the chain: the meridian through its
        // midpoint meets the chain before the far rim.
        let (Some((lens_interior, floor_covered)), Some((band_interior, _))) = (
            interior_toward(floor_uv, v_far),
            interior_toward(far_uv, v_rim),
        ) else {
            return Ok(None);
        };
        if !floor_covered {
            return Ok(None);
        }
        let notched_rim: Vec<OrientedPCurveEdge> = pieces[..=ix]
            .iter()
            .cloned()
            .chain(chain_xy)
            .chain(pieces[iy + 1..].iter().cloned())
            .collect();
        let (bot_wire, top_wire) = if c.start_bot {
            (notched_rim, vec![top_edge.clone()])
        } else {
            (bot_edge.into_iter().cloned().collect(), notched_rim)
        };
        let mut band = bot_wire;
        band.push(seam_up);
        band.extend(top_wire);
        band.push(seam_down);
        let mut lens: Vec<OrientedPCurveEdge> = floor.to_vec();
        lens.extend(chain_yx);
        return Ok(Some(vec![
            region(band, band_interior),
            region(lens, lens_interior),
        ]));
    }

    // Sectors: split both rims at the chain ends.
    let Some(bot_edge) = bot_edge else {
        return Ok(None);
    };
    let bot_end = |c: &Chain| if c.start_bot { c.start } else { c.end };
    let top_end = |c: &Chain| if c.start_bot { c.end } else { c.start };
    let (Some((bp, bx, by)), Some((tp, tx, ty))) = (
        split_rim(bot_edge, bot_end(&infos[0]), bot_end(&infos[1]))?,
        split_rim(top_edge, top_end(&infos[0]), top_end(&infos[1]))?,
    ) else {
        return Ok(None);
    };
    let (xb, yb, xt, yt) = (bp[bx].end_3d, bp[by].end_3d, tp[tx].end_3d, tp[ty].end_3d);
    let chain_at = |p: Point3| {
        infos
            .iter()
            .position(|c| (bot_end(c) - p).length() < close_tol)
    };
    let (Some(c_yb), Some(c_xb)) = (chain_at(yb), chain_at(xb)) else {
        return Ok(None);
    };
    // The sector clear of the seam is bounded by both middle spans: the chain
    // leaving the bottom span's far end must land on the top span's near end
    // (and vice versa), else the chains cross or the pairing wraps the seam.
    if (top_end(&infos[c_yb]) - xt).length() >= close_tol
        || (top_end(&infos[c_xb]) - yt).length() >= close_tol
    {
        return Ok(None);
    }
    let (Some(up_yb), Some(down_yt), Some(down_xt), Some(up_xb)) = (
        build_chain(&infos[c_yb], yb, bp[by].end_uv.x()),
        build_chain(&infos[c_xb], yt, tp[ty].end_uv.x()),
        build_chain(&infos[c_yb], xt, tp[tx].end_uv.x()),
        build_chain(&infos[c_xb], xb, bp[bx].end_uv.x()),
    ) else {
        return Ok(None);
    };
    let (Some(clear_mid), Some(seam_mid)) = (span_mid(&bp[bx + 1..=by]), span_mid(&bp[..=bx]))
    else {
        return Ok(None);
    };
    let (Some((clear_interior, _)), Some((seam_interior, _))) = (
        interior_toward(clear_mid, v_top),
        interior_toward(seam_mid, v_top),
    ) else {
        return Ok(None);
    };
    // Clear sector: bottom span, chain up, top span, chain down.
    let mut clear: Vec<OrientedPCurveEdge> = bp[bx + 1..=by].to_vec();
    clear.extend(up_yb);
    clear.extend(tp[tx + 1..=ty].iter().cloned());
    clear.extend(down_yt);
    // Seam sector: the band wire with both middle spans bypassed.
    let mut seam_side = vec![seam_up];
    seam_side.extend(tp[..=tx].iter().cloned());
    seam_side.extend(down_xt);
    seam_side.extend(bp[by + 1..].iter().cloned());
    seam_side.extend(bp[..=bx].iter().cloned());
    seam_side.extend(up_xb);
    seam_side.extend(tp[ty + 1..].iter().cloned());
    seam_side.push(seam_down);
    Ok(Some(vec![
        region(seam_side, seam_interior),
        region(clear, clear_interior),
    ]))
}

/// Every disjoint section chain that closes and WINDS the surface's periodic
/// `u`, as `(piece index, traversed start→end)` entries. Returns `None` unless
/// EVERY section belongs to one of them — a leftover piece would be silently
/// dropped by the band assembly that consumes this.
///
/// [`winding_section_chain`] stops at the first winding chain because its
/// callers only ask whether one exists. A lateral drilled clean THROUGH
/// carries two, and both are band separators.
fn winding_section_chains(
    sections: &[SectionEdge],
    surface: &FaceSurface,
    tol: f64,
) -> Option<Vec<Vec<(usize, bool)>>> {
    use std::f64::consts::{PI, TAU};

    let (Some(_), _) = super::pcurve_compute::surface_periods(surface) else {
        return None;
    };
    if sections.is_empty() {
        return None;
    }
    let proj_u = |p: Point3| -> Option<f64> { surface.project_point(p).map(|(u, _)| u) };
    let qscale = 1.0 / tol.max(1e-12);
    let q3 = |p: Point3| -> (i64, i64, i64) {
        (
            (p.x() * qscale).round() as i64,
            (p.y() * qscale).round() as i64,
            (p.z() * qscale).round() as i64,
        )
    };
    let wrap_pi = |d: f64| -> f64 { (d + PI).rem_euclid(TAU) - PI };

    // Endpoint-keyed adjacency: (piece index, leaves-from-start).
    let mut adj: DetHashMap<(i64, i64, i64), Vec<(usize, bool)>> = DetHashMap::default();
    for (i, s) in sections.iter().enumerate() {
        adj.entry(q3(s.start)).or_default().push((i, true));
        adj.entry(q3(s.end)).or_default().push((i, false));
    }

    let mut used = vec![false; sections.len()];
    let mut chains = Vec::new();
    for start in 0..sections.len() {
        if used[start] {
            continue;
        }
        let mut winding = 0.0_f64;
        let mut cur = start;
        let mut forward = true;
        let origin = q3(sections[start].start);
        let mut closed = false;
        let mut chain: Vec<(usize, bool)> = Vec::new();
        for _ in 0..sections.len() {
            used[cur] = true;
            chain.push((cur, forward));
            let s = &sections[cur];
            let (from, to) = if forward {
                (s.start, s.end)
            } else {
                (s.end, s.start)
            };
            let mut previous = proj_u(from)?;
            let (lo, hi) = s.domain();
            for k in 1..=32 {
                let fraction = f64::from(k) / 32.0;
                let fraction = if forward { fraction } else { 1.0 - fraction };
                let point = s.curve_3d.evaluate_with_endpoints(
                    (hi - lo).mul_add(fraction, lo),
                    s.start,
                    s.end,
                );
                let next = proj_u(point)?;
                winding += wrap_pi(next - previous);
                previous = next;
            }
            let to_key = q3(to);
            if to_key == origin {
                closed = true;
                break;
            }
            let Some(next) = adj
                .get(&to_key)
                .and_then(|c| c.iter().find(|(j, _)| !used[*j]))
            else {
                break;
            };
            forward = next.1;
            cur = next.0;
        }
        // A chain that fails to close, or closes without winding, is not a
        // band separator — and since it consumed sections, no partition of
        // this face into bands exists.
        if !closed || winding.abs() <= PI {
            return None;
        }
        chains.push(chain);
    }
    (!chains.is_empty()).then_some(chains)
}

/// The closed chains the sections form among themselves (see
/// [`sections_form_closed_chains`]): the connected groups of sections that
/// share endpoints, as section indices. `None` when they do not all close,
/// and when an end lies where its key at `tol` is not exact: past `2⁵⁰`
/// tolerances from the origin a coordinate's quotient loses its units, and
/// past `i64::MAX` the cast saturates, so two ends 4 apart near x = 1e12
/// share a key at a tolerance of 1e-7 (re-check of remus#2322).
fn closed_section_chains(sections: &[SectionEdge], tol: f64) -> Option<Vec<Vec<usize>>> {
    // Union-find over the sections, joined through their shared endpoints.
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let limit = tol.max(1e-12) * 2.0_f64.powi(50);
    if !sections.iter().all(|s| {
        [s.start, s.end]
            .into_iter()
            .all(|p| p.x().abs() < limit && p.y().abs() < limit && p.z().abs() < limit)
    }) {
        return None;
    }
    if !sections_form_closed_chains(sections, tol) {
        return None;
    }
    let qscale = 1.0 / tol.max(1e-12);
    let q3 = |p: Point3| -> (i64, i64, i64) {
        (
            (p.x() * qscale).round() as i64,
            (p.y() * qscale).round() as i64,
            (p.z() * qscale).round() as i64,
        )
    };
    let mut parent: Vec<usize> = (0..sections.len()).collect();
    let mut owner: DetHashMap<(i64, i64, i64), usize> = DetHashMap::default();
    for (i, s) in sections.iter().enumerate() {
        for key in [q3(s.start), q3(s.end)] {
            if let Some(&j) = owner.get(&key) {
                let (a, b) = (root(&mut parent, i), root(&mut parent, j));
                parent[a] = b;
            } else {
                owner.insert(key, i);
            }
        }
    }
    let mut groups: Vec<(usize, Vec<usize>)> = Vec::new();
    for i in 0..sections.len() {
        let r = root(&mut parent, i);
        match groups.iter_mut().find(|(root, _)| *root == r) {
            Some((_, members)) => members.push(i),
            None => groups.push((r, vec![i])),
        }
    }
    Some(groups.into_iter().map(|(_, members)| members).collect())
}

/// Whether the closed loops `loops` (section indices) on a sphere face lie in
/// pairwise disjoint caps, each under a quarter turn across, so that each
/// bounds a cap of its own and none lies inside another.
///
/// Conservative and exact for circle arcs: a loop's cap is centred on the
/// mean direction of its arc ends and reaches the farthest of its arc ends
/// and, on each arc, the arc's farthest point from that direction (where
/// `(p − o) · a` is least: `t = atan2(v·a, u·a) + π` for `p(t) = c + ρ(u cos
/// t + v sin t)`), if the arc holds it. A loop whose arcs all lie on one
/// circle reaches at least that rim's own angular radius. Angles are read as
/// `atan2(|a × b|, a · b)`: `acos` of a dot product near 1 resolves nothing
/// under about 1.5e-8, so two coaxial rims 0.003 and 0.005 across on a
/// sphere of radius 1e6 read as caps of no reach 1.5e-8 apart (re-check of
/// remus#2322). Each cap is also charged a bound on the rounding of the
/// directions it is read from, which grows with the coordinates' size over
/// the radius, and two caps must stand apart by their reaches and both
/// bounds. Any other section kind, a cap a quarter turn across or more, or
/// two caps nearer than that, answer `false`. Two loops one inside the
/// other (the two rims of a tube through the sphere, review of remus#2322)
/// must not take the disc-per-loop split: it would carve both discs and put
/// both holes on the remainder.
fn sphere_loops_separate(
    surface: &FaceSurface,
    sections: &[SectionEdge],
    loops: &[Vec<usize>],
) -> bool {
    use std::f64::consts::{FRAC_PI_2, PI, TAU};
    let FaceSurface::Sphere(sphere) = surface else {
        return false;
    };
    let origin = sphere.center();
    let radius = sphere.radius();
    let eps = f64::EPSILON;
    let angle = |a: Vec3, b: Vec3| a.cross(b).length().atan2(a.dot(b));
    let magnitude = |p: Point3| p.x().abs().max(p.y().abs()).max(p.z().abs());
    let origin_size = magnitude(origin);
    let mut caps: Vec<(Vec3, f64, f64)> = Vec::with_capacity(loops.len());
    for members in loops {
        let mut sum = Vec3::new(0.0, 0.0, 0.0);
        for &i in members {
            for p in [sections[i].start, sections[i].end] {
                let Ok(d) = (p - origin).normalize() else {
                    return false;
                };
                sum += d;
            }
        }
        let Ok(axis) = sum.normalize() else {
            return false;
        };
        let mut reach = 0.0_f64;
        // The largest coordinate an arc point is computed from.
        let mut size = origin_size + radius;
        let mut one_circle: Option<&remus_math::curves::Circle3D> = None;
        let mut same_circle = true;
        for &i in members {
            let EdgeCurve::Circle(circle) = &sections[i].curve_3d else {
                return false;
            };
            match one_circle {
                None => one_circle = Some(circle),
                Some(first) => {
                    same_circle &= first.center() == circle.center()
                        && first.normal() == circle.normal()
                        && first.radius().to_bits() == circle.radius().to_bits();
                }
            }
            let (t0, t1) = sections[i].domain();
            let (lo, hi) = (t0.min(t1), t0.max(t1));
            let span = hi - lo;
            if !lo.is_finite() || !hi.is_finite() || span > TAU + 1e-12 {
                return false;
            }
            size = size.max(magnitude(circle.center()) + circle.radius() * (1.0 + hi.abs()));
            let farthest = circle.v_axis().dot(axis).atan2(circle.u_axis().dot(axis)) + PI;
            let mut points = vec![circle.evaluate(lo), circle.evaluate(hi)];
            if (farthest - lo).rem_euclid(TAU) <= span {
                points.push(circle.evaluate(farthest));
            }
            for p in points {
                let Ok(d) = (p - origin).normalize() else {
                    return false;
                };
                reach = reach.max(angle(d, axis));
            }
        }
        if same_circle && let Some(rim) = one_circle {
            // The rim's own angular radius about its axis: no cap holding
            // the whole rim reaches less.
            reach = reach.max(rim.radius().atan2((rim.center() - origin).length()));
        }
        // A computed point is off by a few roundings of its largest
        // coordinate, and its direction by that over the radius; the axis
        // and the angles add a few more.
        let rounding = 64.0 * eps * (size + origin_size) / radius + 64.0 * eps;
        if reach.is_nan() || reach + rounding >= FRAC_PI_2 - 1e-6 {
            return false;
        }
        caps.push((axis, reach, rounding));
    }
    caps.iter().enumerate().all(|(i, &(a, ra, ea))| {
        caps[i + 1..]
            .iter()
            .all(|&(b, rb, eb)| angle(a, b) > ra + rb + ea + eb)
    })
}

/// Whether `split_face_with_internal_loops`, which chains section ends
/// within `100 · tol` of each other, can only trace the chains
/// [`closed_section_chains`] certified at `tol`: every two section ends
/// within twice that chaining reach of each other are one end, by distance
/// (two tolerances) as well as by key, which never decides alone. A rim with
/// an arc whose ends stand 5e-6 apart, at `tol` 1e-7, closes that arc on its
/// own in the emitter and splits the rim into two wires the gate never saw
/// (re-check of remus#2322).
fn emitter_chains_agree(sections: &[SectionEdge], tol: f64) -> bool {
    let reach = 2.0 * 100.0 * tol;
    let qscale = 1.0 / tol.max(1e-12);
    let q3 = |p: Point3| -> (i64, i64, i64) {
        (
            (p.x() * qscale).round() as i64,
            (p.y() * qscale).round() as i64,
            (p.z() * qscale).round() as i64,
        )
    };
    let ends: Vec<Point3> = sections.iter().flat_map(|s| [s.start, s.end]).collect();
    ends.iter().enumerate().all(|(i, &p)| {
        ends[i + 1..].iter().all(|&q| {
            let gap = (p - q).length();
            gap > reach || (gap <= 2.0 * tol && q3(p) == q3(q))
        })
    })
}

/// Whether every section endpoint is shared by exactly two sections — the
/// sections form closed chains among themselves and reach nothing else.
fn sections_form_closed_chains(sections: &[SectionEdge], tol: f64) -> bool {
    if sections.is_empty() {
        return false;
    }
    let qscale = 1.0 / tol.max(1e-12);
    let q3 = |p: Point3| -> (i64, i64, i64) {
        (
            (p.x() * qscale).round() as i64,
            (p.y() * qscale).round() as i64,
            (p.z() * qscale).round() as i64,
        )
    };
    let mut degree: DetHashMap<(i64, i64, i64), usize> = DetHashMap::default();
    for s in sections {
        // A closed single-section loop meets itself at one point, which counts
        // as both of that point's two incidences.
        *degree.entry(q3(s.start)).or_insert(0) += 1;
        *degree.entry(q3(s.end)).or_insert(0) += 1;
    }
    degree.values().all(|&d| d == 2)
}

/// Whether the sections chain into a loop that WINDS the surface's periodic
/// u direction. See [`winding_section_chain`].
fn sections_form_winding_chain(sections: &[SectionEdge], surface: &FaceSurface, tol: f64) -> bool {
    // A longitude-wrapping sphere loop still bounds a disc through its pole.
    if matches!(surface, FaceSurface::Sphere(_)) {
        return false;
    }
    winding_section_chain(sections, surface, tol).is_some()
}

/// Whether a section on a recognized exact-rational cylinder wall is a
/// transverse ring winding the wall's chart.
///
/// The wall's chart period is 1.0 (`surface_periods`), which the TAU-based
/// `winding_section_chain` cannot read — yet a transverse section ring still
/// separates the wall into bands rather than bounding a disc, and routing it
/// to the internal-loops path attaches it as a hole on the UNSPLIT wall
/// (losing the kept band). Detect it directly: exactly one section, a closed
/// loop (endpoints coincident), on a recognized wall, whose exact chart-u
/// samples (via the recovered cylinder — no Newton projection) span the
/// whole chart period. A partial-arc section (which does not separate bands)
/// spans less and keeps the existing route.
fn is_wall_transverse_section_ring(sections: &[SectionEdge], surface: &FaceSurface) -> bool {
    let [s] = sections else {
        return false;
    };
    let FaceSurface::Nurbs(nurbs) = surface else {
        return false;
    };
    let Some(wall) = crate::pave_filler::helpers::rational_cylinder_wall(
        nurbs,
        remus_math::tolerance::Tolerance::new(),
    ) else {
        return false;
    };
    if (s.start - s.end).length() > 1e-7 {
        return false;
    }
    // BK_WALLRING=1 dumps the chart-u span evidence for this decision.
    let trace_ring = std::env::var("BK_WALLRING").is_ok();
    let (u_period, _) = super::pcurve_compute::surface_periods(surface);
    let period = u_period.unwrap_or(1.0);
    if !period.is_finite() || period <= 0.0 {
        return false;
    }
    // Exact chart-u samples along the section curve.
    let (t0, t1) = s.domain();
    let mut us = Vec::with_capacity(33);
    for k in 0..=32 {
        #[allow(clippy::cast_precision_loss)]
        let t = t0 + (t1 - t0) * (f64::from(k) / 32.0);
        let p = s.curve_3d.evaluate_with_endpoints(t, s.start, s.end);
        let (u_ang, _) = wall.project_point(p);
        us.push(u_ang.rem_euclid(std::f64::consts::TAU) / std::f64::consts::TAU * period);
    }
    // Covered span = period minus the largest gap between sorted samples. A
    // transverse ring covers the whole period (span ≈ period); a partial arc
    // leaves a large gap.
    us.compact_sort_by(f64::total_cmp);
    let mut max_gap = 0.0_f64;
    for w in us.windows(2) {
        max_gap = max_gap.max(w[1] - w[0]);
    }
    if let (Some(first), Some(last)) = (us.first(), us.last()) {
        max_gap = max_gap.max((first + period) - last);
    }
    let winds = period - max_gap > 0.9 * period;
    if trace_ring {
        log::debug!(
            "WALLRING trim={:?} domain=({t0:.4},{t1:.4}) period={period} span={:.4} winds={winds}",
            s.trim,
            period - max_gap
        );
    }
    winds
}

/// The ordered section chain forming a loop that WINDS the surface's
/// periodic u direction (|net signed u-progress| > π after chaining by
/// endpoint position), as `(piece index, traversed start→end)` entries, with
/// the signed winding. Non-periodic surfaces never wind. Chains that fail to
/// close are conservatively reported as non-winding — the internal-loops
/// path has its own closure requirements.
fn winding_section_chain(
    sections: &[SectionEdge],
    surface: &FaceSurface,
    tol: f64,
) -> Option<(Vec<(usize, bool)>, f64)> {
    use std::f64::consts::{PI, TAU};

    let (Some(_), _) = super::pcurve_compute::surface_periods(surface) else {
        return None;
    };
    if sections.is_empty() {
        return None;
    }
    let proj_u = |p: Point3| -> Option<f64> { surface.project_point(p).map(|(u, _)| u) };
    let qscale = 1.0 / tol.max(1e-12);
    let q3 = |p: Point3| -> (i64, i64, i64) {
        (
            (p.x() * qscale).round() as i64,
            (p.y() * qscale).round() as i64,
            (p.z() * qscale).round() as i64,
        )
    };
    let wrap_pi = |d: f64| -> f64 { (d + PI).rem_euclid(TAU) - PI };

    // Endpoint-keyed adjacency: (piece index, leaves-from-start).
    let mut adj: DetHashMap<(i64, i64, i64), Vec<(usize, bool)>> = DetHashMap::default();
    for (i, s) in sections.iter().enumerate() {
        adj.entry(q3(s.start)).or_default().push((i, true));
        adj.entry(q3(s.end)).or_default().push((i, false));
    }

    let mut used = vec![false; sections.len()];
    for start in 0..sections.len() {
        if used[start] {
            continue;
        }
        let mut winding = 0.0_f64;
        let mut cur = start;
        let mut forward = true;
        let origin = q3(sections[start].start);
        let mut closed = false;
        let mut chain: Vec<(usize, bool)> = Vec::new();
        for _ in 0..sections.len() {
            used[cur] = true;
            chain.push((cur, forward));
            let s = &sections[cur];
            let (from, to) = if forward {
                (s.start, s.end)
            } else {
                (s.end, s.start)
            };
            let mut previous = proj_u(from)?;
            let (lo, hi) = s.domain();
            for k in 1..=32 {
                let fraction = f64::from(k) / 32.0;
                let fraction = if forward { fraction } else { 1.0 - fraction };
                let point = s.curve_3d.evaluate_with_endpoints(
                    (hi - lo).mul_add(fraction, lo),
                    s.start,
                    s.end,
                );
                let next = proj_u(point)?;
                winding += wrap_pi(next - previous);
                previous = next;
            }
            let to_key = q3(to);
            if to_key == origin {
                closed = true;
                break;
            }
            let Some(next) = adj
                .get(&to_key)
                .and_then(|c| c.iter().find(|(j, _)| !used[*j]))
            else {
                break;
            };
            forward = next.1;
            cur = next.0;
        }
        if closed && winding.abs() > PI {
            return Some((chain, winding));
        }
    }
    None
}

/// [`wire_loops_have_degenerate_area`] with period-aware sampling: a valid
/// full-period band loop's raw UV polygon folds to ~zero area at the seam
/// crossing, so the absolute check misjudges it. Downstream classification
/// measures periodic loops with the same period-aware sampler, so this is the
/// faithful degeneracy judgment for a periodic face.
fn wire_loops_have_degenerate_area_periodic(
    loops: &[Vec<OrientedPCurveEdge>],
    tol: f64,
    u_period: Option<f64>,
    v_period: Option<f64>,
) -> bool {
    loops.iter().any(|wl| {
        let pts = sample_wire_loop_uv_periodic(wl, u_period, v_period);
        if pts.len() < 3 {
            return true;
        }
        let area = signed_area_2d(&pts);
        let mut perimeter: f64 = pts.windows(2).map(|w| (w[1] - w[0]).length()).sum();
        if let (Some(first), Some(last)) = (pts.first(), pts.last()) {
            perimeter += (*last - *first).length();
        }
        area.abs() <= perimeter * tol
    })
}

/// Whether one loop's edges are entirely duplicated by another loop — the
/// signature of a full ring section whose twin copies closed as a bare circle
/// while a band tour consumed the same arcs (a box tangent to a cone/cylinder
/// on all four walls: the section circle splits into four arcs, the greedy
/// spends them on an out-and-back seam tour, and the twins close as a
/// duplicate ring that later nests as an inner wire equal to the outer's own
/// rim while the true far rim is dropped from every loop).
///
/// Edge identity is the unordered pair of quantized UV endpoints plus the 3D
/// curve kind, so a chord and its co-endpoint arc never alias.
///
/// Also detects the WITHIN-loop form: the same geometric circle arc traversed
/// twice inside one loop (the 2-tangency grand tour, where the greedy hands
/// back a single loop that rides the section ring out and back instead of
/// splitting). Within-loop identity additionally includes the arc's 3D
/// midpoint: the two half-rims of one full circle share both endpoints inside
/// a perfectly valid band loop, and only a repeat of the SAME arc is broken.
fn wire_loops_duplicate_cover(loops: &[Vec<OrientedPCurveEdge>], tol: f64) -> bool {
    let qscale = 1.0 / tol.max(1e-12);
    let qkey = |p: Point2| -> (i64, i64) {
        (
            (p.x() * qscale).round() as i64,
            (p.y() * qscale).round() as i64,
        )
    };
    let ekey = |e: &OrientedPCurveEdge| -> ((i64, i64), (i64, i64), u8) {
        let (a, b) = (qkey(e.start_uv), qkey(e.end_uv));
        let kind = match e.curve_3d {
            EdgeCurve::Line => 0u8,
            EdgeCurve::Circle(_) => 1,
            EdgeCurve::Ellipse(_) => 2,
            EdgeCurve::NurbsCurve(_) => 3,
            EdgeCurve::Hyperbola(_) => 4,
            EdgeCurve::Parabola(_) => 5,
        };
        if a <= b { (a, b, kind) } else { (b, a, kind) }
    };
    let q3 = |p: Point3| -> (i64, i64, i64) {
        (
            (p.x() * qscale).round() as i64,
            (p.y() * qscale).round() as i64,
            (p.z() * qscale).round() as i64,
        )
    };
    let arc_mid_key = |e: &OrientedPCurveEdge| -> Option<(i64, i64, i64)> {
        let EdgeCurve::Circle(ref c) = e.curve_3d else {
            return None;
        };
        let (ns, ne) = if e.forward {
            (e.start_3d, e.end_3d)
        } else {
            (e.end_3d, e.start_3d)
        };
        let s_ang = c.project(ns);
        let span = (c.project(ne) - s_ang).rem_euclid(std::f64::consts::TAU);
        if span < 1e-9 {
            return None;
        }
        Some(q3(c.evaluate(s_ang + 0.5 * span)))
    };
    for lp in loops {
        let mut seen: DetHashSet<_> = DetHashSet::default();
        for e in lp {
            let Some(mid) = arc_mid_key(e) else { continue };
            if !seen.insert((ekey(e), mid)) {
                return true;
            }
        }
    }
    for (i, small) in loops.iter().enumerate() {
        if small.is_empty() {
            continue;
        }
        for (j, big) in loops.iter().enumerate() {
            if i == j || big.len() < small.len() {
                continue;
            }
            let keys: DetHashSet<_> = big.iter().map(&ekey).collect();
            if small.iter().all(|e| keys.contains(&ekey(e))) {
                return true;
            }
        }
    }
    false
}

/// Whether some face-boundary edge lies in no loop: the partition silently
/// dropped part of the face's own rim.
///
/// Every boundary edge borders exactly one region of a correct subdivision, so
/// an orphaned rim edge is lost material, never a legitimate outcome. The
/// greedy walker produces it on a u-periodic lateral whose section chain
/// notches ONE rim away from the seam: the seam's two uses carry the same
/// stored `u` copy, so the tour "seam up → notched rim → seam down" returns to
/// its start key with zero raw `Δu` even though it wound a full period. The
/// closure test accepts it, and the far rim's arcs are discarded as an
/// incomplete loop (the box–cone sibling fuse, B32).
///
/// Identity is direction-agnostic and period-copy-free: the unordered pair of
/// quantized 3D endpoints plus the curve kind, and for circle arcs the 3D
/// midpoint of the arc's native span, so the two co-endpoint halves of one
/// rim never alias. Loop edges are clones (or DCEL twin swaps) of the boundary
/// entries, so the keys agree bit-for-bit. Zero-extent boundary edges carry
/// no region and are skipped.
fn loops_orphan_boundary_edges(
    loops: &[Vec<OrientedPCurveEdge>],
    boundary: &[OrientedPCurveEdge],
    tol: f64,
) -> bool {
    type Key3 = (i64, i64, i64);
    let qscale = 1.0 / tol.max(1e-12);
    let q3 = |p: Point3| -> Key3 {
        (
            (p.x() * qscale).round() as i64,
            (p.y() * qscale).round() as i64,
            (p.z() * qscale).round() as i64,
        )
    };
    let key = |e: &OrientedPCurveEdge| -> Option<(Key3, Key3, u8, Option<Key3>)> {
        let (kind, mid) = match &e.curve_3d {
            EdgeCurve::Line => (0u8, None),
            EdgeCurve::Circle(c) => {
                let (ns, ne) = if e.forward {
                    (e.start_3d, e.end_3d)
                } else {
                    (e.end_3d, e.start_3d)
                };
                let s_ang = c.project(ns);
                let span = (c.project(ne) - s_ang).rem_euclid(std::f64::consts::TAU);
                if span * c.radius() <= tol {
                    return None;
                }
                (1, Some(q3(c.evaluate(s_ang + 0.5 * span))))
            }
            EdgeCurve::Ellipse(_) => (2, None),
            EdgeCurve::NurbsCurve(_) => (3, None),
            EdgeCurve::Hyperbola(_) => (4, None),
            EdgeCurve::Parabola(_) => (5, None),
        };
        if mid.is_none() && (e.start_3d - e.end_3d).length() <= tol {
            return None;
        }
        let (a, b) = (q3(e.start_3d), q3(e.end_3d));
        Some(if a <= b {
            (a, b, kind, mid)
        } else {
            (b, a, kind, mid)
        })
    };
    let covered: std::collections::BTreeSet<_> =
        loops.iter().flatten().filter_map(&key).collect_btree_set();
    boundary
        .iter()
        .filter_map(&key)
        .any(|k| !covered.contains(&k))
}

/// Whether the greedy wire loops form an INVALID (overlapping) partition: one
/// OUTER (positive-area) loop's material directly covers another outer loop,
/// with no hole region between them.
///
/// The angular wire builder partitions a plane face into loops, but when the
/// dividing sections form an incomplete interior boundary (e.g. an open inner
/// wall ring on a tool cap whose minuend cavity vents through wall cutouts) it
/// can hand back a partition that is not edge-disjoint: one outer loop traces
/// the whole face perimeter while sibling outer loops trace sub-regions sitting
/// in its MATERIAL. Those sub-faces double-cover that area and the assembled
/// shell goes non-manifold / inverted. The planar-arrangement decomposition is
/// edge-disjoint by construction, so it should be preferred in that case.
///
/// The check must NOT fire for a legitimate material ISLAND — an outer loop that
/// sits inside a HOLE of a larger outer ring (a washer with a central post: the
/// outer ring's polygon contains the post, but a hole separates them, so they do
/// not overlap). The distinguishing test is therefore: an outer loop B is
/// contained by a larger outer loop A AND there is NO hole (negative) loop H of
/// the same partition with B ⊆ H ⊆ A. With an intervening hole the configuration
/// is a valid island; without one, A's material overlaps B.
///
/// `cw_loops` flips the area sign for clockwise-wound boundaries so "outer"
/// (positive effective area) and "hole" (negative) are identified consistently
/// with the caller.
fn greedy_outer_loops_nested(loops: &[Vec<OrientedPCurveEdge>], cw_loops: bool) -> bool {
    // Sampled UV polygon + |effective area| for each loop, split by sign.
    let mut outers: Vec<(Vec<Point2>, f64)> = Vec::new();
    let mut holes: Vec<Vec<Point2>> = Vec::new();
    for wl in loops {
        let pts = sample_wire_loop_uv(wl);
        if pts.len() < 3 {
            continue;
        }
        let raw = signed_area_2d(&pts);
        let eff = if cw_loops { -raw } else { raw };
        if eff > 0.0 {
            outers.push((pts, eff));
        } else if eff < 0.0 {
            holes.push(pts);
        }
    }
    // `outer`'s polygon contains every sampled vertex of `inner` (within the
    // boundary tolerance).
    let poly_contains = |outer: &[Point2], inner: &[Point2]| -> bool {
        let eps = super::classify_2d::boundary_eps(outer);
        let inside = |p: Point2| {
            super::classify_2d::point_in_polygon_2d(p, outer)
                || super::classify_2d::distance_to_polygon_boundary(p, outer) <= eps
        };
        // Test each vertex AND each edge midpoint. For a concave `outer`, an
        // `inner` edge can exit and re-enter with both endpoints inside, so
        // vertex-only sampling would spuriously report containment.
        (0..inner.len()).all(|k| {
            let v = inner[k];
            let next = inner[(k + 1) % inner.len()];
            let mid = Point2::new(0.5 * (v.x() + next.x()), 0.5 * (v.y() + next.y()));
            inside(v) && inside(mid)
        })
    };
    for i in 0..outers.len() {
        for j in 0..outers.len() {
            // Strict containment: A (i) strictly larger AND geometrically holds
            // B (j). The area guard makes the relation asymmetric so two
            // coincident traces do not each "contain" the other.
            if i == j || outers[i].1 <= outers[j].1 {
                continue;
            }
            if !poly_contains(&outers[i].0, &outers[j].0) {
                continue;
            }
            // Valid island: some hole H sits between A and B (B ⊆ H ⊆ A). Then
            // A and B do not overlap and this is a legitimate post-in-washer.
            let separated_by_hole = holes
                .iter()
                .any(|h| poly_contains(h, &outers[j].0) && poly_contains(&outers[i].0, h));
            if !separated_by_hole {
                return true;
            }
        }
    }
    false
}

/// Quantized UV vertex key in the planar arrangement.
type UvKey = (i64, i64);

/// An undirected arrangement sub-segment: its two vertex keys, the source input
/// index, and whether it spans that whole input (so a whole arc can be emitted
/// with its true geometry).
type ArrSubEdge = (UvKey, UvKey, usize, bool);

/// A directed half-edge in the planar arrangement traced by
/// [`split_plane_face_by_arrangement`]. `seg_id` is the undirected sub-segment
/// index, shared by both directions so adjacent regions weld.
struct ArrHalfEdge {
    from: (i64, i64),
    to: (i64, i64),
    seg_id: usize,
    /// Direction angle at `from`.
    angle: f64,
}

/// One input edge to the arrangement (a boundary edge or a section), carrying
/// the true edge geometry (line or arc) plus its UV chord for the topological
/// subdivision. Arcs are represented by their chord while building the
/// arrangement (intersection, vertex merging, half-edge tracing all run on the
/// chord), then emitted as the true arc when the sub-edge spans the whole input.
struct ArrInput {
    /// UV chord start.
    a: Point2,
    /// UV chord end.
    b: Point2,
    /// True edge geometry to emit (3D curve, pcurve, endpoints, pave block).
    edge: OrientedPCurveEdge,
    /// Whether this input is an arc (non-Line). Arcs are emitted exactly only
    /// when un-split; if an arc would be split at an interior crossing the
    /// arrangement bails so the existing curved paths handle it.
    is_arc: bool,
    /// Whether this input came from the SECTION set (vs the face boundary).
    /// True line×arc crossings and exact-break sub-arc emission apply only to
    /// section arcs: boundary bay arcs arrive pre-split by the calibrated
    /// boundary-crossing machinery and must keep the historical chord path.
    is_section: bool,
}

/// Split co-endpoint SECTION arc pairs in an arrangement's input list at
/// their geometric midpoints (see the call site in
/// [`split_plane_face_by_arrangement`]). Only section arcs with a colliding
/// unordered chord-endpoint pair AND distinct midpoints are split. Straight
/// inputs participate in collision detection so a section arc stays distinct
/// from its chord; only section arcs are split, leaving boundaries unchanged.
fn split_coendpoint_section_arc_inputs(inputs: &mut Vec<ArrInput>, frame: &PlaneFrame, tol: f64) {
    type Q2 = (i64, i64);
    let qscale = 1.0 / tol.max(1e-12);
    let q2 = |p: Point2| -> Q2 {
        (
            (p.x() * qscale).round() as i64,
            (p.y() * qscale).round() as i64,
        )
    };
    let arc_mid = |e: &OrientedPCurveEdge| -> Option<Point3> {
        let EdgeCurve::Circle(ref c) = e.curve_3d else {
            return None;
        };
        let (ns, ne) = if e.forward {
            (e.start_3d, e.end_3d)
        } else {
            (e.end_3d, e.start_3d)
        };
        let s_ang = c.project(ns);
        let span = (c.project(ne) - s_ang).rem_euclid(std::f64::consts::TAU);
        if span < 1e-9 {
            return None;
        }
        Some(c.evaluate(s_ang + 0.5 * span))
    };
    let mut pair_mids: DetHashMap<(Q2, Q2), Vec<Q2>> = DetHashMap::default();
    for inp in inputs.iter() {
        let mid = if inp.is_section && inp.is_arc {
            arc_mid(&inp.edge)
        } else if matches!(inp.edge.curve_3d, EdgeCurve::Line) {
            Some(inp.edge.start_3d + (inp.edge.end_3d - inp.edge.start_3d) * 0.5)
        } else {
            None
        };
        let Some(mid) = mid else { continue };
        let (a, b) = (q2(inp.a), q2(inp.b));
        let key = if a <= b { (a, b) } else { (b, a) };
        pair_mids
            .entry(key)
            .or_default()
            .push(q2(frame.project(mid)));
    }
    let colliding: DetHashSet<(Q2, Q2)> = pair_mids
        .into_iter()
        .filter(|(_, mids)| mids.iter().any(|m| *m != mids[0]))
        .map(|(k, _)| k)
        .collect();
    if colliding.is_empty() {
        return;
    }
    let mut rebuilt: Vec<ArrInput> = Vec::with_capacity(inputs.len() + 2);
    for inp in inputs.drain(..) {
        let (a, b) = (q2(inp.a), q2(inp.b));
        let key = if a <= b { (a, b) } else { (b, a) };
        let mid3 = if inp.is_section && inp.is_arc && colliding.contains(&key) {
            arc_mid(&inp.edge)
        } else {
            None
        };
        let Some(mid_3d) = mid3 else {
            rebuilt.push(inp);
            continue;
        };
        let mid_uv = frame.project(mid_3d);
        let mut first_edge = inp.edge.clone();
        first_edge.trim = inp.edge.sub_trim(inp.edge.start_3d, mid_3d);
        first_edge.end_3d = mid_3d;
        first_edge.end_uv = mid_uv;
        first_edge.source_edge_idx = None;
        first_edge.pave_block_id = None;
        let mut second_edge = inp.edge;
        second_edge.trim = second_edge.sub_trim(mid_3d, second_edge.end_3d);
        second_edge.start_3d = mid_3d;
        second_edge.start_uv = mid_uv;
        second_edge.source_edge_idx = None;
        second_edge.pave_block_id = None;
        rebuilt.push(ArrInput {
            a: inp.a,
            b: mid_uv,
            edge: first_edge,
            is_arc: true,
            is_section: true,
        });
        rebuilt.push(ArrInput {
            a: mid_uv,
            b: inp.b,
            edge: second_edge,
            is_arc: true,
            is_section: true,
        });
    }
    *inputs = rebuilt;
}

/// Decompose a planar face into its minimal interior regions via a 2D
/// arrangement of its boundary and section edges.
///
/// The angular wire builder ([`build_wire_loops`]) and the single-crossing
/// helper ([`try_split_crossing_plane_face`]) mis-partition a plane face cut by
/// three or more sections that form a partial grid (e.g. a notch side wall on a
/// SHELLED body, or an outer wall carved by a U-notch with rounded corners that
/// opens at the rim) — they hand back one self-crossing wire, which makes the
/// shared section edge non-manifold and forces a mesh fallback.
///
/// This builds the full planar subdivision instead: every boundary and section
/// edge (lines exactly, arcs via their chord) is split at all mutual
/// intersections, directed half-edges are traced into minimal faces by the
/// leftmost-turn rule, and the unbounded outer face is dropped. Each interior
/// region becomes a [`SplitSubFace`]. Straight sub-edges get 3D from the plane
/// frame (UV↔3D is an exact bijection on a plane); whole arc inputs are emitted
/// with their true `Circle`/`Ellipse` geometry so corner roundings are preserved
/// exactly.
///
/// Conservative on arcs: if an arc input would be split at an interior crossing
/// (so its true geometry cannot be reproduced as one edge), the function returns
/// `None` and the existing curved paths take over. Returns `None` when the
/// arrangement could not be traced or yields no interior region.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn split_plane_face_by_arrangement(
    surface: &FaceSurface,
    boundary_edges: &[OrientedPCurveEdge],
    sections: &[SectionEdge],
    rank: Rank,
    reversed: bool,
    face_id: FaceId,
    frame: &PlaneFrame,
    tol: f64,
    split_registry: Option<&mut remus_math::det_hash::DetHashMap<usize, Vec<Point3>>>,
) -> Result<Option<Vec<SplitSubFace>>, AlgoError> {
    // Collect input edges (boundary + sections) with their true geometry. Each
    // arc keeps its source curve; the arrangement subdivision uses the chord.
    let mut inputs: Vec<ArrInput> = Vec::new();
    for e in boundary_edges {
        let is_arc = !matches!(e.curve_3d, EdgeCurve::Line);
        inputs.push(ArrInput {
            a: e.start_uv,
            b: e.end_uv,
            edge: e.clone(),
            is_arc,
            is_section: false,
        });
    }
    for s in sections {
        let is_arc = !matches!(s.curve_3d, EdgeCurve::Line);
        // UV endpoints for this face (rank A/B), falling back to projection.
        let (su, eu) = match rank {
            Rank::A => (s.start_uv_a, s.end_uv_a),
            Rank::B => (s.start_uv_b, s.end_uv_b),
        };
        let su = su.unwrap_or_else(|| frame.project(s.start));
        let eu = eu.unwrap_or_else(|| frame.project(s.end));
        // pcurve on this face: prefer the section's stored pcurve for the rank.
        let pcurve = match rank {
            Rank::A => s.pcurve_a.clone(),
            Rank::B => s.pcurve_b.clone(),
        };
        inputs.push(ArrInput {
            a: su,
            b: eu,
            edge: OrientedPCurveEdge {
                curve_3d: s.curve_3d.clone(),
                trim: s.trim,
                pcurve,
                start_uv: su,
                end_uv: eu,
                start_3d: s.start,
                end_3d: s.end,
                forward: true,
                source_edge_idx: None,
                pave_block_id: s.pave_block_id,
                source_topo_edge: None,
            },
            is_arc,
            is_section: true,
        });
    }
    // Two SECTION arcs sharing both endpoints (a 2-tangency section circle's
    // half-rims) have the SAME CHORD, so the chord-based subdivision would
    // collapse them into one segment and lose the region between them (the
    // box∪cylinder 2-tangency bottom face lost its far half this way). Split
    // each such arc at its geometric midpoint: the quarter chords are
    // distinct, the subdivision sees the ring, and each piece is still a
    // whole arc input emitted with true geometry. Identical duplicates (same
    // midpoint) stay whole — their chord collapse is the intended dedup.
    split_coendpoint_section_arc_inputs(&mut inputs, frame, tol);

    // Section-only entry point: keep the historical max-area drop + flat
    // emission (these faces have no integrated holes).
    arrangement_regions_from_inputs(
        surface,
        inputs,
        rank,
        reversed,
        face_id,
        frame,
        tol,
        false,
        &[],
        split_registry,
    )
}

/// Holed-plane variant of [`split_plane_face_by_arrangement`]. The caller has
/// already woven the hole boundaries into a single combined edge list (via
/// [`integrate_holes_plane`]: sections trimmed at hole crossings, hole edges
/// split at section crossings), so the full planar subdivision is just that
/// list. Treat every edge as an arrangement input and decompose into minimal
/// regions. Unlike the section-based entry point, this path produces sub-faces
/// whose holes are already integral to the trace (no separate inner-wire
/// distribution), so it correctly partitions a holed cap whose cut also crosses
/// the holes — the divider-lip fuse onto a compartmented body, where the
/// stacking lip's footprint edge cuts each divider arm between the compartment
/// openings. The angular wire builder mis-traces that arrangement into one
/// region; this returns the true under-lip ring + exposed divider-cross regions.
///
/// Inputs may contain both orientations of a shared edge (the integrate output
/// emits forward/reverse pairs); the arrangement's undirected sub-edge dedup
/// collapses them. Returns `None` on the same conditions as the section path.
#[allow(clippy::too_many_arguments)]
fn arrangement_regions_from_combined(
    surface: &FaceSurface,
    combined_edges: &[OrientedPCurveEdge],
    inner_wires: &[Vec<OrientedPCurveEdge>],
    rank: Rank,
    reversed: bool,
    face_id: FaceId,
    frame: &PlaneFrame,
    tol: f64,
) -> Result<Option<Vec<SplitSubFace>>, AlgoError> {
    // The even-odd nesting pass resolves the nested overlapping faces (a holed
    // cap whose holes/sections form a component separate from the outer
    // boundary) and drops the air regions that fill the original holes.
    let inputs: Vec<ArrInput> = combined_edges
        .iter()
        .map(|e| ArrInput {
            a: e.start_uv,
            b: e.end_uv,
            edge: e.clone(),
            is_arc: !matches!(e.curve_3d, EdgeCurve::Line),
            is_section: false,
        })
        .collect();
    arrangement_regions_from_inputs(
        surface,
        inputs,
        rank,
        reversed,
        face_id,
        frame,
        tol,
        true,
        inner_wires,
        None,
    )
}

/// Decompose a planar arrangement (already-collected [`ArrInput`] edges) into
/// its minimal interior regions. Shared by [`split_plane_face_by_arrangement`]
/// (boundary + sections) and [`arrangement_regions_from_combined`] (a holed
/// face's pre-woven edge list).
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn arrangement_regions_from_inputs(
    surface: &FaceSurface,
    mut inputs: Vec<ArrInput>,
    rank: Rank,
    reversed: bool,
    face_id: FaceId,
    frame: &PlaneFrame,
    tol: f64,
    // When true, resolve overlapping nested minimal faces (a holed cap whose
    // holes/sections form a component separate from the outer-boundary loop)
    // via even-odd containment nesting: depth-even faces are solid regions
    // emitted with their direct-child faces as holes, depth-odd faces are holes,
    // and solid regions filling an `original_holes` opening are dropped (air).
    // False keeps the historical "drop only the max-area face, emit each as a
    // flat outer wire" behaviour for the section-only entry point.
    even_odd_nesting: bool,
    // The face's ORIGINAL holes (compartment openings) in this face's frame.
    // Used by the even-odd path to drop solid regions that fill an opening.
    // Empty for the section-only entry point.
    original_holes: &[Vec<OrientedPCurveEdge>],
    // When present, section-input interior break points are recorded per pave
    // block (exact UV → 3D via the frame) so curved faces sharing the same
    // section curve pre-split at identical points.
    mut split_registry: Option<&mut remus_math::det_hash::DetHashMap<usize, Vec<Point3>>>,
) -> Result<Option<Vec<SplitSubFace>>, AlgoError> {
    use remus_math::curves2d::{Curve2D, Line2D};
    use remus_math::vec::Vec2;

    // Drop degenerate (zero-length) inputs.
    inputs.retain(|i| (i.a - i.b).length() > tol);
    if inputs.len() < 3 {
        return Ok(None);
    }

    // Every arc must actually LIE in this face's plane. A straddle arc (a corner
    // cylinder crossing the cap plane, whose endpoints/midpoint sit off the
    // plane) projects to a meaningless chord — its true geometry cannot be a
    // sub-edge of this planar arrangement. Bail so the existing curved paths
    // handle those faces. Test via the frame round-trip: an in-plane point maps
    // project→evaluate back to itself; an off-plane point does not. The band is
    // the weld scale (100·tol), not the vertex tolerance: a marched plane×cone
    // conic lies in the plane only to its curve-fit error (~1e-6), while a
    // genuine straddle arc leaves the plane by orders of magnitude more.
    let on_plane = |p: Point3| -> bool {
        let uv = frame.project(p);
        (frame.evaluate(uv.x(), uv.y()) - p).length() <= tol * 100.0
    };
    for inp in &inputs {
        if inp.is_arc {
            let mid =
                inp.edge
                    .curve_3d
                    .evaluate_with_endpoints(0.5, inp.edge.start_3d, inp.edge.end_3d);
            if !on_plane(inp.edge.start_3d) || !on_plane(inp.edge.end_3d) || !on_plane(mid) {
                return Ok(None);
            }
        }
    }

    // Quantize UV points so coincident vertices merge. The grid cell is the
    // linear tolerance: a point maps to `round(p / tol)`, so two points within
    // `tol` collapse to one key (UV on a plane is metric).
    let qscale = 1.0 / tol.max(1e-12);
    let qkey = |p: Point2| -> (i64, i64) {
        (
            (p.x() * qscale).round() as i64,
            (p.y() * qscale).round() as i64,
        )
    };

    // Split each chord at every intersection with every other chord, plus at
    // any other chord's endpoint that lands on its interior. Collect the
    // resulting break parameters, then emit sub-segments between consecutive
    // breaks.
    //
    // A computed break must UNIFY with the vertex set, not merely quantize: a
    // proper crossing is re-derived independently from each input's chord
    // fraction, and for nearly-parallel inputs (adjacent facet chains) the
    // two derivations scatter by crossing-noise/sin(angle) — far above the
    // quantization cell — leaving two degree-2 vertices where one degree-4
    // vertex belongs. Worse, a break landing near an input ENDPOINT splits
    // the chord at the scattered point while the neighbouring face keeps the
    // exact operand vertex, minting a near-copy boundary edge that never
    // welds. So: input endpoints register FIRST (ground truth), and every
    // later point within the snap band adopts the earliest registered vertex
    // via a coarse hash (first-wins).
    let extent = if inputs.iter().all(|input| !input.is_arc) {
        remus_math::aabb::Aabb3::try_from_points(
            inputs
                .iter()
                .flat_map(|input| [input.edge.start_3d, input.edge.end_3d]),
        )
        .map_or(0.0, |bounds| (bounds.max - bounds.min).length())
    } else {
        f64::INFINITY
    };
    let endpoint_band = local_weld_band(tol, extent);
    let snap_band = (tol * 1000.0).min(extent * 0.01).max(tol);
    let ckey = |p: Point2| -> (i64, i64) {
        (
            (p.x() / snap_band).round() as i64,
            (p.y() / snap_band).round() as i64,
        )
    };
    let mut vert_pos: DetHashMap<(i64, i64), Point2> = DetHashMap::default();
    let mut coarse: DetHashMap<(i64, i64), Vec<Point2>> = DetHashMap::default();
    let mut endpoint_keys: DetHashSet<(i64, i64)> = DetHashSet::default();
    let mut register = |p: Point2,
                        map: &mut DetHashMap<(i64, i64), Point2>,
                        endpoints: &DetHashSet<(i64, i64)>,
                        allow_computed_weld: bool,
                        wide_endpoint_targets: &[(i64, i64)]|
     -> (i64, i64) {
        let (cx, cy) = ckey(p);
        let mut adopted: Option<(f64, Point2)> = None;
        for dx in -1..=1_i64 {
            for dy in -1..=1_i64 {
                for &q in coarse.get(&(cx + dx, cy + dy)).into_iter().flatten() {
                    let d = (q - p).length();
                    // Operand/section endpoints are exact modeling
                    // features and only weld in the narrow endpoint band.
                    // The wider band is reserved for independently
                    // computed crossing copies, whose conditioning error
                    // can exceed the vertex tolerance.
                    let target_key = qkey(q);
                    let band = if allow_computed_weld
                        && (!endpoints.contains(&target_key)
                            || wide_endpoint_targets.contains(&target_key))
                    {
                        snap_band
                    } else {
                        endpoint_band
                    };
                    if d <= band && adopted.is_none_or(|(bd, _)| d < bd) {
                        adopted = Some((d, q));
                    }
                }
            }
        }
        let p = adopted.map_or(p, |(_, q)| q);
        let k = qkey(p);
        map.entry(k).or_insert(p);
        let cell = coarse.entry(ckey(p)).or_default();
        if cell.iter().all(|&q| (q - p).length() > tol) {
            cell.push(p);
        }
        k
    };
    // Exact 3D per registered input-endpoint vertex. The generic emission
    // reconstructs 3D as frame.evaluate(uv), which PROJECTS the point onto
    // the stored plane — but an operand's facet-chain vertex can sit ~1e-5
    // OFF that plane, and collapsing it moves the sub-face boundary off the
    // neighbouring faces' copy of the same vertex, minting a twin edge that
    // never welds. Boundary inputs register first, so their exact positions
    // win over section endpoints at the same vertex.
    let mut exact3d: DetHashMap<(i64, i64), Point3> = DetHashMap::default();
    let mut input_endpoint_keys = Vec::with_capacity(inputs.len());
    for inp in &inputs {
        let ka = register(inp.a, &mut vert_pos, &endpoint_keys, false, &[]);
        endpoint_keys.insert(ka);
        exact3d.entry(ka).or_insert(inp.edge.start_3d);
        let kb = register(inp.b, &mut vert_pos, &endpoint_keys, false, &[]);
        endpoint_keys.insert(kb);
        exact3d.entry(kb).or_insert(inp.edge.end_3d);
        input_endpoint_keys.push([ka, kb]);
    }

    // True when a UV point lies on input `idx`'s actual arc geometry (within
    // `tol`). A break parameter is computed against an arc's straight CHORD, so
    // a section that crosses the chord can still miss the real arc — most
    // commonly a section in the face interior crossing a convex BOUNDARY corner
    // arc's chord while passing well clear of the outward-bulging arc itself
    // (gridfinity scoop bases vs. the rounded-rect floor corners). Registering
    // that phantom break would subdivide an uncrossed arc and trip the
    // `is_arc && ts.len() > 2` bail, collapsing the whole arrangement back to
    // the self-crossing angular trace. Sampling the arc and rejecting breaks
    // farther than `tol` from it keeps the arc a single sub-edge.
    let chord_break_on_arc = |idx: usize, uv: Point2| -> bool {
        let e = &inputs[idx].edge;
        // `evaluate_with_endpoints` takes the curve's NATIVE parameter (radians
        // for Circle/Ellipse, knot value for NURBS), not a normalised [0,1].
        // Sample across the trimmed domain so the probe points lie on the real arc.
        let (d0, d1) = e.domain();
        (0..=ARR_ARC_SAMPLES)
            .map(|k| {
                #[allow(clippy::cast_precision_loss)]
                let f = k as f64 / ARR_ARC_SAMPLES as f64;
                let p3 =
                    e.curve_3d
                        .evaluate_with_endpoints(d0 + (d1 - d0) * f, e.start_3d, e.end_3d);
                (frame.project(p3) - uv).length()
            })
            .fold(f64::MAX, f64::min)
            <= tol * 100.0
    };

    // Per-input chord bounding box (expanded by `tol`) for broad-phase pruning
    // of the pairwise subdivision below. Two chords whose boxes are disjoint can
    // neither cross nor host the other's endpoint on their interior, so the
    // O(inputs²) inner scan skips them — near-linear on an arrangement of many
    // disjoint loops (a perforated cap's hole edges). `ts` is sorted+deduped
    // after collection, so pruning never changes the emitted sub-segments.
    let chord_boxes: Vec<(f64, f64, f64, f64)> = inputs
        .iter()
        .map(|inp| {
            (
                inp.a.x().min(inp.b.x()) - tol,
                inp.a.y().min(inp.b.y()) - tol,
                inp.a.x().max(inp.b.x()) + tol,
                inp.a.y().max(inp.b.y()) + tol,
            )
        })
        .collect();

    // Undirected sub-segments keyed by endpoint vertex pair, each tagged with
    // its source input index and whether it spans that whole input.
    // UV polylines (with native curve parameters) for every arc input,
    // sampled once. Used for TRUE line×arc crossings: the chord×chord
    // crossing point can sit several 1e-4 from the real arc (the sagitta),
    // and registering it splits the LINE at a phantom vertex while the arc's
    // side rejects the break — a mismatched half-edge graph whose dangling
    // edges the face tracer walks out-and-back, emitting slit regions.
    let arc_polys: Vec<Option<Vec<(f64, Point2)>>> = inputs
        .iter()
        .map(|inp| {
            inp.is_arc.then(|| {
                let e = &inp.edge;
                let (d0, d1) = e.domain();
                (0..=ARR_ARC_SAMPLES)
                    .map(|k| {
                        #[allow(clippy::cast_precision_loss)]
                        let f = k as f64 / ARR_ARC_SAMPLES as f64;
                        let t = d0 + (d1 - d0) * f;
                        let p3 = e.curve_3d.evaluate_with_endpoints(t, e.start_3d, e.end_3d);
                        (t, frame.project(p3))
                    })
                    .collect()
            })
        })
        .collect();
    for i in 0..inputs.len() {
        let Some(poly_i) = &arc_polys[i] else {
            continue;
        };
        for (j, poly_j) in arc_polys.iter().enumerate().skip(i + 1) {
            let Some(poly_j) = poly_j else {
                continue;
            };
            let same_circle_locus = match (&inputs[i].edge.curve_3d, &inputs[j].edge.curve_3d) {
                (EdgeCurve::Circle(a), EdgeCurve::Circle(b)) => {
                    (a.center() - b.center()).length() <= tol
                        && (a.radius() - b.radius()).abs() <= tol
                        && a.normal().cross(b.normal()).length() <= 1e-9
                }
                _ => false,
            };
            if same_circle_locus {
                // Distinct trims of one analytic circle can overlap or meet,
                // but they cannot cross transversely. The arrangement already
                // resolves coincident-carrier pieces; this preflight is only
                // for a true curved-carrier crossing that chord subdivision
                // cannot represent safely.
                continue;
            }
            if poly_i.iter().zip(poly_i.iter().skip(1)).any(|(a, b)| {
                poly_j.iter().zip(poly_j.iter().skip(1)).any(|(c, d)| {
                    seg_cross_param(a.1, b.1, c.1, d.1).is_some()
                        || seg_cross_param(c.1, d.1, a.1, b.1).is_some()
                })
            }) {
                return Ok(None);
            }
        }
    }
    // True crossings of the segment (la, lb) with arc input `ai`, refined by
    // bisection on the arc's native parameter against the segment's line.
    // Returns the exact crossing UVs.
    // Max deviation of an arc's sampled polyline from its chord — the bound
    // within which a chord-derived crossing and the true crossing of the same
    // transversal can differ.
    let arc_sagitta = |ai: usize| -> f64 {
        let Some(poly) = arc_polys[ai].as_ref() else {
            return 0.0;
        };
        let a = inputs[ai].a;
        let b = inputs[ai].b;
        let d = b - a;
        let len = d.length().max(f64::MIN_POSITIVE);
        poly.iter()
            .map(|(_, p)| (d.x().mul_add(p.y() - a.y(), -(d.y() * (p.x() - a.x()))) / len).abs())
            .fold(0.0, f64::max)
    };
    // Distance from a UV point to the TRUE arc of input `ai`: the nearest
    // sampled vertex locates the span, a ternary refine on the native
    // parameter over its two neighbouring spans certifies the distance.
    let arc_point_distance = |ai: usize, uv: Point2| -> Option<f64> {
        let poly = arc_polys[ai].as_ref()?;
        let e = &inputs[ai].edge;
        let dist_at = |t: f64| -> f64 {
            (frame.project(e.curve_3d.evaluate_with_endpoints(t, e.start_3d, e.end_3d)) - uv)
                .length()
        };
        let best_k = poly
            .iter()
            .enumerate()
            .map(|(k, (_, p))| (k, (*p - uv).length()))
            .fold(
                (0usize, f64::MAX),
                |acc, x| if x.1 < acc.1 { x } else { acc },
            )
            .0;
        let mut lo = poly[best_k.saturating_sub(1)].0;
        let mut hi = poly[(best_k + 1).min(poly.len() - 1)].0;
        for _ in 0..60 {
            let m1 = lo + (hi - lo) / 3.0;
            let m2 = hi - (hi - lo) / 3.0;
            if dist_at(m1) < dist_at(m2) {
                hi = m2;
            } else {
                lo = m1;
            }
        }
        Some(dist_at(0.5 * (lo + hi)))
    };
    let line_arc_crossings = |la: Point2, lb: Point2, ai: usize| -> Vec<Point2> {
        let Some(poly) = arc_polys[ai].as_ref() else {
            return Vec::new();
        };
        let e = &inputs[ai].edge;
        // An arc endpoint lying ON the line is an endpoint T-junction, owned
        // by the endpoint-break pass; fit-error sign flips near it fabricate
        // a phantom interior crossing that over-splits the arc.
        let guard = tol * 100.0;
        let near_end = |p: Point2| -> bool {
            (p - inputs[ai].a).length() <= guard
                || (p - inputs[ai].b).length() <= guard
                || (p - la).length() <= guard
                || (p - lb).length() <= guard
        };
        let ld = lb - la;
        let side =
            |p: Point2| -> f64 { ld.x().mul_add(p.y() - la.y(), -(ld.y() * (p.x() - la.x()))) };
        let mut out = Vec::new();
        for w in poly.windows(2) {
            let ((t0, p0), (t1, p1)) = (w[0], w[1]);
            if seg_cross_param(la, lb, p0, p1).is_none() {
                continue;
            }
            let (mut lo, mut hi) = (t0, t1);
            let mut s_lo = side(p0);
            for _ in 0..48 {
                let mid = 0.5 * (lo + hi);
                let pm = frame.project(
                    e.curve_3d
                        .evaluate_with_endpoints(mid, e.start_3d, e.end_3d),
                );
                let s_mid = side(pm);
                if (s_mid > 0.0) == (s_lo > 0.0) {
                    lo = mid;
                    s_lo = s_mid;
                } else {
                    hi = mid;
                }
            }
            let tm = 0.5 * (lo + hi);
            let uv = frame.project(e.curve_3d.evaluate_with_endpoints(tm, e.start_3d, e.end_3d));
            // A genuine crossing converges ONTO the line; a phantom from
            // fit-error sign noise (an arc endpoint sitting on the line makes
            // the initial side() pure noise) converges anywhere in the sample
            // window and lands well off it.
            let ld_len = ld.length().max(f64::MIN_POSITIVE);
            let dist_line = side(uv).abs() / ld_len;
            if dist_line <= guard && !near_end(uv) {
                out.push(uv);
            }
        }
        out
    };

    let mut sub_edges: Vec<ArrSubEdge> = Vec::new();
    for i in 0..inputs.len() {
        let (a0, a1) = (inputs[i].a, inputs[i].b);
        let d = a1 - a0;
        let len = d.length();
        if len < tol {
            continue;
        }
        let i_is_arc = inputs[i].is_arc;
        let (ilx, ily, ihx, ihy) = chord_boxes[i];
        // Break parameters along this chord (t in [0,1]), each optionally
        // carrying the EXACT break UV (true line×arc crossings; endpoint
        // T-junctions use the endpoint itself) so both sides of a junction
        // register the identical vertex.
        let mut ts: Vec<(f64, Option<Point2>)> = vec![(0.0, None), (1.0, None)];
        let mut inexact_arc_break = false;
        for (j, other) in inputs.iter().enumerate() {
            if i == j {
                continue;
            }
            // Box pruning is exact only when neither edge bulges past its
            // chord — i.e. both are lines. An arc can cross or be T-junctioned
            // outside its chord's box, so never prune a pair involving one
            // (arcs are rare: rounded corners). The honeycomb cap is all lines,
            // so this keeps the near-linear win where it matters.
            if !i_is_arc && !other.is_arc {
                let (jlx, jly, jhx, jhy) = chord_boxes[j];
                if ilx > jhx || jlx > ihx || ily > jhy || jly > ihy {
                    continue; // chord boxes disjoint → no crossing, no T-junction
                }
            }
            // A pair that survives the broad-phase does the real crossing /
            // T-junction work below — the cost the bbox prune keeps near-linear.
            crate::perf::bump_face_split_probe();
            let (b0, b1) = (other.a, other.b);
            // Proper interior crossings. Line×arc pairs use the TRUE crossing
            // (refined against the real arc) registered with the exact UV on
            // BOTH inputs; the chord-derived point can be a sagitta away and
            // splitting only one side desynchronizes the half-edge graph.
            match (i_is_arc, other.is_arc) {
                (false, false) => {
                    if let Some(t) = seg_cross_param(a0, a1, b0, b1) {
                        ts.push((t, None));
                    }
                }
                (false, true) => {
                    // True crossings replace the chord-derived point when one
                    // is found within the arc's sagitta of it; a chord
                    // crossing with NO nearby true
                    // crossing keeps the historical chord break (the sampled
                    // arc span can be unreliable for reversed arcs, and
                    // dropping calibrated breaks under-splits).
                    let cover = arc_sagitta(j) + tol * 100.0;
                    let truex = line_arc_crossings(a0, a1, j);
                    let mut covered_chord = false;
                    // A chord crossing within the weld band of the ARC's
                    // endpoints is the endpoint T-junction seen through the
                    // chord (a fit-error offset endpoint dips across the
                    // line); the endpoint-break pass owns it.
                    let chord_t = seg_cross_param(a0, a1, b0, b1).filter(|&t| {
                        let p = a0 + d * t;
                        (p - other.a).length() > tol * 100.0 && (p - other.b).length() > tol * 100.0
                    });
                    for uv in &truex {
                        let t = (*uv - a0).dot(d) / (len * len);
                        if t > 1e-6 && t < 1.0 - 1e-6 {
                            ts.push((t, Some(*uv)));
                            if let Some(ct) = chord_t
                                && (t - ct).abs() * len <= cover
                            {
                                covered_chord = true;
                            }
                        }
                    }
                    if let Some(ct) = chord_t
                        && !covered_chord
                    {
                        ts.push((ct, None));
                    }
                }
                (true, false) => {
                    let cover = arc_sagitta(i) + tol * 100.0;
                    let truex = line_arc_crossings(b0, b1, i);
                    let mut covered_chord = false;
                    let chord_t = seg_cross_param(a0, a1, b0, b1)
                        .filter(|&t| chord_break_on_arc(i, a0 + d * t))
                        .filter(|&t| t * len > tol * 100.0 && (1.0 - t) * len > tol * 100.0);
                    for uv in &truex {
                        let t = (*uv - a0).dot(d) / (len * len);
                        if t > 1e-6 && t < 1.0 - 1e-6 {
                            ts.push((t, Some(*uv)));
                            if let Some(ct) = chord_t
                                && (t - ct).abs() * len <= cover
                            {
                                covered_chord = true;
                            }
                        }
                    }
                    if let Some(ct) = chord_t
                        && !covered_chord
                    {
                        ts.push((ct, None));
                        inexact_arc_break = true;
                    }
                }
                _ => {
                    if let Some(t) = seg_cross_param(a0, a1, b0, b1)
                        && (!i_is_arc || chord_break_on_arc(i, a0 + d * t))
                    {
                        ts.push((t, None));
                        if i_is_arc {
                            inexact_arc_break = true;
                        }
                    }
                }
            }
            // Other chord's endpoints landing on this chord's interior
            // (T-junctions where a section merely touches another). The break
            // registers with the ENDPOINT itself as the exact vertex UV —
            // Fitted NURBS endpoints retain their historical fit-error band.
            // Exact analytic inputs must use the vertex tolerance: a nearby
            // arc midpoint is not a T-junction on its straight chord.
            //
            // A SECTION arc is measured against its true curve, not its
            // chord: a line section clipped to its opposing face's real
            // extent ends ON the plane×cone conic (the deepened notch's
            // wall-floor line meets the countersink arc at the old floor-bite
            // corner), a sagitta away from the chord. Missing that T leaves
            // the line dangling, the tracer prunes it, and the wall below the
            // old floor is never split off. Boundary arcs keep the chord test:
            // they arrive pre-split by the boundary-crossing machinery.
            for bp in [b0, b1] {
                let w = (bp - a0).dot(d) / (len * len);
                if w > 1e-6 && w < 1.0 - 1e-6 {
                    let on = a0 + d * w;
                    let endpoint_tolerance =
                        if matches!(inputs[i].edge.curve_3d, EdgeCurve::NurbsCurve(_))
                            || matches!(inputs[j].edge.curve_3d, EdgeCurve::NurbsCurve(_))
                        {
                            tol * 100.0
                        } else {
                            tol
                        };
                    let lands = if i_is_arc && inputs[i].is_section {
                        (bp - a0).length() > tol * 100.0
                            && (bp - a1).length() > tol * 100.0
                            && arc_point_distance(i, bp)
                                .is_some_and(|dist| dist < endpoint_tolerance)
                    } else {
                        (on - bp).length() < endpoint_tolerance
                            && (!i_is_arc || chord_break_on_arc(i, bp))
                    };
                    if lands {
                        ts.push((w, Some(bp)));
                    }
                }
            }
        }
        // hot: 16,384+ calls in one criterion --test + native perf pass.
        #[allow(clippy::disallowed_methods)]
        ts.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap_or(std::cmp::Ordering::Equal));
        ts.dedup_by(|x, y| (x.0 - y.0).abs() < 1e-6);
        // An arc split at a chord-derived (inexact) break cannot be emitted
        // faithfully; bail and let the existing curved paths handle it. Exact
        // true-crossing and endpoint-T breaks emit trimmed sub-arcs below.
        if inputs[i].is_arc && ts.len() > 2 && (inexact_arc_break || !inputs[i].is_section) {
            return Ok(None);
        }
        let n_breaks = ts.len();
        if n_breaks > 2
            && inputs[i].is_section
            && let Some(reg) = split_registry.as_deref_mut()
            && let Some(pb_id) = inputs[i].edge.pave_block_id
        {
            for brk in &ts[1..n_breaks - 1] {
                let uv = brk.1.unwrap_or(a0 + d * brk.0);
                reg.entry(pb_id)
                    .or_default()
                    .push(frame.evaluate(uv.x(), uv.y()));
            }
        }
        for (wi, w) in ts.windows(2).enumerate() {
            let (ta, tb) = (w[0].0, w[1].0);
            if tb - ta < 1e-6 {
                continue;
            }
            let pa = w[0].1.unwrap_or(a0 + d * ta);
            let pb = w[1].1.unwrap_or(a0 + d * tb);
            let ka = register(
                pa,
                &mut vert_pos,
                &endpoint_keys,
                true,
                &input_endpoint_keys[i],
            );
            let kb = register(
                pb,
                &mut vert_pos,
                &endpoint_keys,
                true,
                &input_endpoint_keys[i],
            );
            // Whole = this is the only sub-segment of the input (no interior
            // breaks): exactly one window spanning [0,1].
            let whole = n_breaks == 2 && wi == 0;
            if ka != kb {
                sub_edges.push((ka, kb, i, whole));
            }
        }
    }

    // Deduplicate undirected sub-edges (the same physical edge can arise from
    // two overlapping input chords). Keep one record per vertex pair, preferring
    // a whole-arc source so the true arc geometry is emitted.
    // hot: 1,824+ calls, n up to 480 in one criterion --test + native perf pass.
    #[allow(clippy::disallowed_methods)]
    sub_edges.sort_by(|l, r| {
        let lk = if l.0 <= l.1 { (l.0, l.1) } else { (l.1, l.0) };
        let rk = if r.0 <= r.1 { (r.0, r.1) } else { (r.1, r.0) };
        lk.cmp(&rk)
            // Prefer arc-whole inputs first within a vertex-pair group.
            .then_with(|| {
                let la = inputs[l.2].is_arc && l.3;
                let ra = inputs[r.2].is_arc && r.3;
                ra.cmp(&la)
            })
    });
    sub_edges.dedup_by(|a, b| {
        let ak = if a.0 <= a.1 { (a.0, a.1) } else { (a.1, a.0) };
        let bk = if b.0 <= b.1 { (b.0, b.1) } else { (b.1, b.0) };
        ak == bk
    });
    if sub_edges.is_empty() {
        return Ok(None);
    }
    // Drop the per-edge source/whole tags into a parallel lookup keyed by seg_id
    // so the half-edge trace (which only needs vertex pairs) stays unchanged.
    let sub_edge_src: Vec<(usize, bool)> = sub_edges.iter().map(|&(_, _, i, w)| (i, w)).collect();
    let sub_edges: Vec<(UvKey, UvKey)> = sub_edges.iter().map(|&(a, b, _, _)| (a, b)).collect();

    // Build the directed half-edge adjacency. Each undirected sub-edge id maps
    // to two directed half-edges; both carry that id so adjacent regions share
    // one topology edge. Half-edge index 2*k = forward (va->vb), 2*k+1 = reverse.
    let mut halfs: Vec<ArrHalfEdge> = Vec::with_capacity(sub_edges.len() * 2);
    for (seg_id, &(ka, kb)) in sub_edges.iter().enumerate() {
        let pa = vert_pos[&ka];
        let pb = vert_pos[&kb];
        let fwd = pb - pa;
        let rev = pa - pb;
        halfs.push(ArrHalfEdge {
            from: ka,
            to: kb,
            seg_id,
            angle: fwd.y().atan2(fwd.x()),
        });
        halfs.push(ArrHalfEdge {
            from: kb,
            to: ka,
            seg_id,
            angle: rev.y().atan2(rev.x()),
        });
    }

    // Outgoing half-edges per vertex.
    let mut out_at: DetHashMap<(i64, i64), Vec<usize>> = DetHashMap::default();
    for (hi, h) in halfs.iter().enumerate() {
        out_at.entry(h.from).or_default().push(hi);
    }

    // Trace minimal faces. From each unused half-edge, at every arrival vertex
    // pick the next outgoing half-edge that turns most clockwise from the
    // arriving direction (the "next edge in face" rule for a CCW-bounded face),
    // i.e. minimize the CCW angle from the reverse-of-arrival to the candidate.
    let mut used = vec![false; halfs.len()];
    let mut faces: Vec<Vec<usize>> = Vec::new();
    for start in 0..halfs.len() {
        if used[start] {
            continue;
        }
        let mut face: Vec<usize> = Vec::new();
        let mut cur = start;
        let mut ok = true;
        loop {
            if used[cur] {
                // Returned to an already-used half-edge that is not the start —
                // this trace is degenerate; abandon it.
                ok = cur == start && !face.is_empty();
                break;
            }
            used[cur] = true;
            face.push(cur);
            let arrive_to = halfs[cur].to;
            if arrive_to == halfs[start].from && !face.is_empty() {
                // Closed the loop back to the start vertex.
                break;
            }
            // Incoming direction reversed = the direction we'd leave back along.
            let back_angle =
                (halfs[cur].angle + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU);
            let twin = cur ^ 1; // the reverse half-edge of `cur`
            let Some(cands) = out_at.get(&arrive_to) else {
                ok = false;
                break;
            };
            // Pick the candidate minimizing the CCW turn from `back_angle`,
            // excluding the immediate twin (which would U-turn). The smallest
            // positive CCW offset hugs the boundary on the left = minimal face.
            let mut best: Option<usize> = None;
            let mut best_off = f64::MAX;
            for &c in cands {
                if used[c] || c == twin {
                    continue;
                }
                let off = (halfs[c].angle - back_angle).rem_euclid(std::f64::consts::TAU);
                if off < best_off {
                    best_off = off;
                    best = Some(c);
                }
            }
            // If the only continuation is the twin (dangling edge), allow it so
            // the trace can retreat; otherwise abandon.
            let next = best.or_else(|| cands.iter().copied().find(|&c| !used[c] && c == twin));
            let Some(next) = next else {
                ok = false;
                break;
            };
            if next == start {
                break;
            }
            cur = next;
            if face.len() > halfs.len() {
                ok = false;
                break;
            }
        }
        if ok && face.len() >= 3 {
            faces.push(face);
        }
    }
    if faces.is_empty() {
        return Ok(None);
    }

    // Every simple arrangement that tiles a bounded region produces exactly one
    // unbounded "outer" face whose boundary trace re-walks the region perimeter;
    // its |area| equals the sum of all interior face |areas| and is therefore
    // strictly the largest single magnitude. Drop that one face and keep the
    // rest as interior regions — this is independent of the boundary winding
    // (which can be CW for a cavity wall, CCW for an outer wall).
    let face_area = |face: &[usize]| -> f64 {
        let pts: Vec<Point2> = face.iter().map(|&h| vert_pos[&halfs[h].from]).collect();
        signed_area_2d(&pts)
    };
    if faces.len() < 2 {
        return Ok(None);
    }
    let Some(outer_idx) = (0..faces.len()).max_by(|&a, &b| {
        face_area(&faces[a])
            .abs()
            .partial_cmp(&face_area(&faces[b]).abs())
            .unwrap_or(std::cmp::Ordering::Equal)
    }) else {
        return Ok(None);
    };

    let interior: Vec<&Vec<usize>> = faces
        .iter()
        .enumerate()
        .filter(|(i, f)| *i != outer_idx && face_area(f).abs() > tol * tol)
        .map(|(_, f)| f)
        .collect();
    if interior.is_empty() {
        return Ok(None);
    }
    if even_odd_nesting && (inputs.len() > 512 || interior.len() > 512) {
        return Ok(None);
    }

    // Build sub-faces. Map each half-edge to an OrientedPCurveEdge line in UV
    // with 3D from the plane frame. A whole arc input is emitted with its true
    // curve geometry (oriented to match the requested direction).
    let mk_edge = |from: (i64, i64),
                   to: (i64, i64),
                   seg_id: usize|
     -> Result<Option<OrientedPCurveEdge>, AlgoError> {
        let su = vert_pos[&from];
        let eu = vert_pos[&to];
        // Reconstruct a whole arc input exactly.
        if let Some(&(input_idx, whole)) = sub_edge_src.get(seg_id) {
            let inp = &inputs[input_idx];
            if !whole && inp.is_arc {
                // Trimmed sub-arc: the same true curve with narrower endpoints
                // (the endpoint-trimmed convention every consumer follows via
                // `evaluate_with_endpoints`/`domain_with_endpoints`). Vertices
                // came from exact true-crossing/T registration, so the 3D from
                // the frame matches the neighbouring pieces.
                let s3 = exact3d
                    .get(&from)
                    .copied()
                    .unwrap_or_else(|| frame.evaluate(su.x(), su.y()));
                let e3 = exact3d
                    .get(&to)
                    .copied()
                    .unwrap_or_else(|| frame.evaluate(eu.x(), eu.y()));
                let cd = inp.b - inp.a;
                let cl2 = cd.dot(cd).max(1e-24);
                let same_dir = (su - inp.a).dot(cd) / cl2 <= (eu - inp.a).dot(cd) / cl2;
                // `sub_trim` accepts child endpoints in the input edge's wire
                // traversal order.  Arrangement half-edges can request the
                // opposite direction; derive the native child interval from
                // the input order, then express traversal solely through the
                // oriented-use flag below.
                let trim = if same_dir {
                    inp.edge.sub_trim(s3, e3)
                } else {
                    inp.edge.sub_trim(e3, s3)
                };
                let forward = if same_dir {
                    inp.edge.forward
                } else {
                    !inp.edge.forward
                };
                let domain = match (&inp.edge.curve_3d, trim) {
                    (EdgeCurve::Line, _) => (0.0, 1.0),
                    (_, Some((t0, t1))) if forward => (t0, t1),
                    (_, Some((t0, t1))) => (t1, t0),
                    _ => return Ok(None),
                };
                let pcurve = super::pcurve_compute::compute_pcurve_on_surface_in_domain(
                    &inp.edge.curve_3d,
                    s3,
                    e3,
                    domain,
                    surface,
                    &[],
                    Some(frame),
                )?;
                return Ok(Some(OrientedPCurveEdge {
                    curve_3d: inp.edge.curve_3d.clone(),
                    trim,
                    pcurve,
                    start_uv: su,
                    end_uv: eu,
                    start_3d: s3,
                    end_3d: e3,
                    forward,
                    source_edge_idx: None,
                    // A sub-span of the section must not inherit the parent's
                    // pave_block_id — vertex resolution would snap both halves
                    // to the un-split PaveBlock endpoints.
                    pave_block_id: None,
                    source_topo_edge: inp.edge.source_topo_edge,
                }));
            }
            if whole && inp.is_arc {
                // Does the requested from->to match the input's a->b chord?
                let forward = (inp.a - su).length() < (inp.b - su).length();
                let base = &inp.edge;
                return Ok(Some(if forward {
                    base.clone()
                } else {
                    OrientedPCurveEdge {
                        curve_3d: base.curve_3d.clone(),
                        trim: base.trim,
                        pcurve: base.pcurve.clone(),
                        start_uv: base.end_uv,
                        end_uv: base.start_uv,
                        start_3d: base.end_3d,
                        end_3d: base.start_3d,
                        forward: !base.forward,
                        // `None` (carried from `base`, where every input edge is
                        // built with `source_edge_idx: None`): these arrangement
                        // sub-faces are written straight to topology by
                        // `build_topology_face`, which does NOT weld via
                        // `source_edge_idx` (its `_shared_edge_cache` is unused).
                        // Each sub-face creates its own edges; the two directed
                        // uses of a shared interior edge carry identical 3D
                        // endpoints, so `merge_duplicate_edges` (position-keyed,
                        // post-build) unifies them. `source_edge_idx` is read only
                        // by the angular wire builder, which this path bypasses.
                        source_edge_idx: None,
                        pave_block_id: base.pave_block_id,
                        source_topo_edge: base.source_topo_edge,
                    }
                }));
            }
        }
        let dir = eu - su;
        let len = dir.length();
        let direction = if len > 1e-12 {
            Vec2::new(dir.x() / len, dir.y() / len)
        } else {
            Vec2::new(1.0, 0.0)
        };
        let Ok(line) = Line2D::new(su, direction).or_else(|_| Line2D::new(su, Vec2::new(1.0, 0.0)))
        else {
            return Ok(None);
        };
        let pcurve = Curve2D::Line(line);
        Ok(Some(OrientedPCurveEdge {
            curve_3d: EdgeCurve::Line,
            trim: None,
            pcurve,
            start_uv: su,
            end_uv: eu,
            start_3d: exact3d
                .get(&from)
                .copied()
                .unwrap_or_else(|| frame.evaluate(su.x(), su.y())),
            end_3d: exact3d
                .get(&to)
                .copied()
                .unwrap_or_else(|| frame.evaluate(eu.x(), eu.y())),
            forward: true,
            source_edge_idx: Some(seg_id),
            pave_block_id: None,
            source_topo_edge: None,
        }))
    };

    // Build a CCW wire (valid outer-wire winding) from a traced face.
    let build_ccw_wire = |face: &[usize]| -> Result<Option<Vec<OrientedPCurveEdge>>, AlgoError> {
        let reverse_each = face_area(face) < 0.0;
        let ccw: Vec<usize> = if reverse_each {
            face.iter().rev().copied().collect()
        } else {
            face.to_vec()
        };
        let mut wire = Vec::with_capacity(ccw.len());
        for &h in &ccw {
            let he = &halfs[h];
            let (from, to) = if reverse_each {
                (he.to, he.from)
            } else {
                (he.from, he.to)
            };
            let Some(edge) = mk_edge(from, to, he.seg_id)? else {
                return Ok(None);
            };
            wire.push(edge);
        }
        Ok(Some(wire))
    };
    // UV polygon of a traced face, for containment/probe tests. Whole-arc
    // sub-edges are densified by sampling their true 3D curve through the
    // frame (orientation-unambiguous): on a thin arc-bounded region (the
    // groove-mouth corner sliver, two lines + one r=4 arc) the chord polygon
    // misplaces the interior probe across the arc, misclassifying the region.
    let face_poly = |face: &[usize]| -> Vec<Point2> {
        let mut pts: Vec<Point2> = Vec::with_capacity(face.len() * 2);
        for &h in face {
            let he = &halfs[h];
            let su = vert_pos[&he.from];
            pts.push(su);
            let Some(&(input_idx, whole)) = sub_edge_src.get(he.seg_id) else {
                continue;
            };
            let inp = &inputs[input_idx];
            if !(whole && inp.is_arc) {
                continue;
            }
            let e = &inp.edge;
            let (a3, b3) = if e.forward {
                (e.start_3d, e.end_3d)
            } else {
                (e.end_3d, e.start_3d)
            };
            let (d0, d1) = e.native_domain();
            let fwd_uv = frame.project(a3);
            let rev_uv = frame.project(b3);
            let from_matches_fwd = (fwd_uv - su).length() <= (rev_uv - su).length();
            for k in 1..8 {
                let f = f64::from(k) / 8.0;
                let f = if from_matches_fwd { f } else { 1.0 - f };
                let p3 = e
                    .curve_3d
                    .evaluate_with_endpoints(d0 + (d1 - d0) * f, a3, b3);
                pts.push(frame.project(p3));
            }
        }
        pts
    };

    if even_odd_nesting {
        // Even-odd nesting (holed-cap path). Minimal-face tracing of a
        // disconnected arrangement (a holed cap whose holes/sections form an
        // inner component separate from the outer boundary loop) yields nested
        // faces that OVERLAP: the outer-boundary disk covers the whole face, an
        // inner-component disk covers its sub-region, and the true regions sit
        // inside those. Resolve by containment depth: depth-even faces are solid
        // regions, depth-odd faces are holes in their container. Emit each solid
        // face with its DIRECT-child (depth+1) faces as inner wires, so a solid
        // disk that contains an inner disk becomes the correct annulus (e.g. the
        // ±41.75 cap perimeter ring around the ±40.55 inner-wall opening). Drop
        // any solid region whose interior lies in an original hole (air).
        let polys: Vec<Vec<Point2>> = interior.iter().map(|f| face_poly(f)).collect();
        let probes: Vec<Point2> = polys.iter().map(|p| sample_interior_point(p)).collect();
        let areas: Vec<f64> = polys.iter().map(|p| signed_area_2d(p).abs()).collect();
        // A CLEAN tiling — the interior faces' areas sum to the outer face's
        // area — is a proper subdivision: every region is simply connected and
        // nesting never applies. Without this cut-off, an arrangement whose
        // hole rings connect to the outer boundary (a groove mouth crossing
        // two pocket openings) has every region adjacent to the big material
        // region judged "contained" through the on-boundary tolerance below,
        // so ring cycles already present in the material outer wire get
        // re-attached as holes (double cover) and the mouth sliver is
        // swallowed instead of being emitted for classification. A trace with
        // OVERLAPPING faces (disconnected or bridge-connected components — a
        // holed cap's twin loops, the divider-lip weave) sums to MORE than the
        // outer area, and keeps the containment-depth nesting that resolves
        // it.
        let outer_area = face_area(&faces[outer_idx]).abs();
        let interior_area_sum: f64 = areas.iter().sum();
        let clean_tiling =
            (interior_area_sum - outer_area).abs() <= outer_area.mul_add(1e-6, tol * tol);
        // `outer` contains `inner` when EVERY one of inner's polygon vertices
        // lies inside (or on) outer's polygon AND outer is strictly larger.
        // A probe-only test is symmetric for the concentric disks that
        // disconnected components produce (both the ±41.75 and ±40.55 disks hold
        // the centre), so it can't order their nesting; the all-vertices +
        // larger-area test is asymmetric and orders them correctly.
        let contains = |outer: usize, inner: usize| -> bool {
            if clean_tiling || outer == inner || areas[outer] <= areas[inner] {
                return false;
            }
            let op = &polys[outer];
            let eps = super::classify_2d::boundary_eps(op);
            polys[inner].iter().all(|&v| {
                super::classify_2d::point_in_polygon_2d(v, op)
                    || super::classify_2d::distance_to_polygon_boundary(v, op) <= eps
            })
        };
        let depth: Vec<usize> = (0..interior.len())
            .map(|i| (0..interior.len()).filter(|&j| contains(j, i)).count())
            .collect();
        // Direct parent = the deepest container (max depth among containers).
        let direct_parent = |i: usize| -> Option<usize> {
            (0..interior.len())
                .filter(|&j| contains(j, i))
                .max_by_key(|&j| depth[j])
        };
        let hole_polys: Vec<Vec<Point2>> = original_holes
            .iter()
            .map(|w| sample_wire_loop_uv(w))
            .filter(|p| p.len() >= 3)
            .collect();

        let mut result = Vec::new();
        for i in 0..interior.len() {
            if !depth[i].is_multiple_of(2) {
                continue; // odd depth = hole in its container, not a solid region
            }
            // Direct children (depth+1, parented to i) become inner wires (the
            // holes of this solid region). A child that is itself an original
            // hole still bounds this region, so include it regardless.
            let mut inner = Vec::new();
            for j in 0..interior.len() {
                if depth[j] == depth[i] + 1 && direct_parent(j) == Some(i) {
                    // Inner wires must wind opposite the outer (CW); build_ccw
                    // gives CCW, so reverse.
                    if let Some(mut w) = build_ccw_wire(interior[j])? {
                        w.reverse();
                        for e in &mut w {
                            std::mem::swap(&mut e.start_uv, &mut e.end_uv);
                            std::mem::swap(&mut e.start_3d, &mut e.end_3d);
                            e.forward = !e.forward;
                        }
                        inner.push(w);
                    }
                }
            }
            // The region can be annular/non-convex; the classifier seed must lie
            // in the material, i.e. inside the outer polygon but OUTSIDE every
            // inner-wire (child) hole. `sample_interior_point` on the outer alone
            // can land in a child hole (e.g. a perimeter ring's centre sits in
            // its inner-wall opening), which would misclassify the region.
            let seed_uv = if inner.is_empty() {
                probes[i]
            } else {
                find_point_outside_holes(&polys[i], &inner, Some(frame))
            };
            // Drop a solid region that fills an original hole (air, not material).
            // Probe at the MATERIAL seed (outside this region's own inner-wire
            // holes), not the raw outer-polygon centroid: a large holed cap (a
            // 16-cell baseplate top) has a centroid that can land inside one of
            // its own cell openings, which would wrongly discard the entire cap.
            if hole_polys
                .iter()
                .any(|poly| super::classify_2d::point_in_polygon_2d(seed_uv, poly))
            {
                continue;
            }
            let Some(outer_wire) = build_ccw_wire(interior[i])? else {
                continue;
            };
            result.push(SplitSubFace {
                surface: surface.clone(),
                outer_wire,
                inner_wires: inner,
                reversed,
                parent: face_id,
                rank,
                precomputed_interior: Some(frame.evaluate(seed_uv.x(), seed_uv.y())),
            });
        }
        return Ok((!result.is_empty()).then_some(result));
    }

    // A disconnected component of the arrangement — a closed section loop
    // touching neither the face boundary nor any other section — is traced
    // TWICE, once per orientation, because both directed cycles bound a
    // region of the trace graph. Flat emission would then duplicate the
    // loop's region AND leave the region that geometrically contains the
    // loop without a hole for it, so the container overlaps the duplicates
    // (the halfSockets socket fuse: four interior cell outlines emitted as
    // twin discs under a hole-less web face, collapsing the whole z=5
    // interface into one same-domain group that dropped every piece).
    // Resolve each twin pair: emit one cycle as the solid region and attach
    // the reversed twin as an inner wire of its direct container.
    let face_key = |f: &[usize], twin: bool| -> Vec<usize> {
        let mut k: Vec<usize> = f.iter().map(|&h| if twin { h ^ 1 } else { h }).collect();
        // hot: 17,408+ calls, ~139,000 n*log2(n) work in one criterion --test + native perf pass.
        #[allow(clippy::disallowed_methods)]
        k.sort_unstable();
        k
    };
    let mut by_key: DetHashMap<Vec<usize>, usize> = DetHashMap::default();
    for (i, f) in interior.iter().enumerate() {
        by_key.insert(face_key(f, false), i);
    }
    // Pass 1: collect twin pairs — two traced faces whose half-edge sets are
    // exact twins (h ↔ h^1) with opposite winding. The lower-indexed member
    // stays a candidate solid region; the other becomes the hole cycle.
    // Whether the trace winds solid regions CCW or CW depends on the face's
    // boundary winding in the frame (a cavity wall winds CW), so no sign is
    // assumed — emission normalizes windings anyway.
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    let mut is_hole_cycle = vec![false; interior.len()];
    for i in 0..interior.len() {
        if is_hole_cycle[i] {
            continue;
        }
        let Some(&j) = by_key.get(&face_key(interior[i], true)) else {
            continue;
        };
        if j <= i || is_hole_cycle[j] {
            continue;
        }
        if (face_area(interior[i]) > 0.0) == (face_area(interior[j]) > 0.0) {
            continue;
        }
        is_hole_cycle[j] = true;
        pairs.push((i, j));
    }
    // Pass 2: attach each pair's hole cycle to its direct container — the
    // smallest-|area| non-hole face that contains the whole loop. As in the
    // even-odd nesting pass, containment is the asymmetric all-vertices +
    // strictly-larger-area test: a single interior probe would tie for
    // nested loops (the outer loop's probe can land inside the inner loop's
    // kept disc, parenting the hole to the wrong face) and rejects
    // boundary-touching containers without a tolerance band. A kept twin (a
    // nested loop's disc) is a legitimate container.
    let mut hole_twin: Vec<Option<usize>> = vec![None; interior.len()];
    for &(keep, hole) in &pairs {
        let loop_poly = face_poly(interior[keep]);
        let loop_area = face_area(interior[keep]).abs();
        let parent = (0..interior.len())
            .filter(|&k| {
                if k == keep || is_hole_cycle[k] || face_area(interior[k]).abs() <= loop_area {
                    return false;
                }
                let poly = face_poly(interior[k]);
                let eps = super::classify_2d::boundary_eps(&poly);
                loop_poly.iter().all(|&v| {
                    super::classify_2d::point_in_polygon_2d(v, &poly)
                        || super::classify_2d::distance_to_polygon_boundary(v, &poly) <= eps
                })
            })
            .min_by(|&a, &b| {
                face_area(interior[a])
                    .abs()
                    .partial_cmp(&face_area(interior[b]).abs())
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
        if let Some(parent) = parent {
            hole_twin[hole] = Some(parent);
        } else {
            // No container found (pathological: chord-sampled candidate
            // polygons under-covering a curved boundary). The loop's region
            // is still emitted once via `keep`; only the container's hole is
            // lost. Emitting the twin instead would recreate the duplicate
            // overlapping region this pass exists to prevent.
            log::debug!(
                "arrangement twin loop found no containing region for face {face_id:?}; \
                 hole not attached"
            );
        }
    }

    let mut inner_wires_of: Vec<Vec<Vec<OrientedPCurveEdge>>> = vec![Vec::new(); interior.len()];
    for (i, parent) in hole_twin.iter().enumerate() {
        let Some(parent) = *parent else { continue };
        // Inner wires must wind opposite the outer (CW); build_ccw gives
        // CCW, so reverse.
        if let Some(mut w) = build_ccw_wire(interior[i])? {
            w.reverse();
            for e in &mut w {
                std::mem::swap(&mut e.start_uv, &mut e.end_uv);
                std::mem::swap(&mut e.start_3d, &mut e.end_3d);
                e.forward = !e.forward;
            }
            inner_wires_of[parent].push(w);
        }
    }

    let mut result = Vec::new();
    for (i, face) in interior.iter().enumerate() {
        if is_hole_cycle[i] {
            continue;
        }
        let Some(wire) = build_ccw_wire(face)? else {
            continue;
        };
        let inner = std::mem::take(&mut inner_wires_of[i]);
        // With holes attached, the generic interior sampler can land inside
        // one; pin a seed that avoids every hole. Hole-less regions keep
        // None: a region can be non-convex (an L), so the centroid is
        // unsafe, and `interior_point_3d` derives a robust interior sample.
        let precomputed_interior = if inner.is_empty() {
            None
        } else {
            let seed = find_point_outside_holes(&face_poly(face), &inner, Some(frame));
            Some(frame.evaluate(seed.x(), seed.y()))
        };
        result.push(SplitSubFace {
            surface: surface.clone(),
            outer_wire: wire,
            inner_wires: inner,
            reversed,
            parent: face_id,
            rank,
            precomputed_interior,
        });
    }
    if result.is_empty() {
        return Ok(None);
    }
    Ok(Some(result))
}

/// Rectilinear-arrangement rescue for a u-periodic cylinder band whose greedy
/// wire trace self-crosses (a box cut notching the wall at partial overlap).
///
/// On a cylinder every edge is axis-aligned in UV: cross-section rings
/// (`EdgeCurve::Circle`) are horizontal (`v` const, `u` varies) and the seam and
/// side generators (`EdgeCurve::Line`) are vertical (`u` const, `v` varies). The
/// periodic `u` is cut open at the face seam (a boundary vertical generator) into
/// a planar strip `[u_s, u_s + 2π]`, with the seam duplicated to both strip edges
/// so a region wrapping the seam is bounded. The stored pcurve UV is unreliable
/// (a rim endpoint at the seam carries `u` wrapped by an extra 2π; the GFA's ring
/// FRAGMENTS disagree between 2D and 3D and over-cover kept arcs), so all
/// coordinates come from the exact 3D projection and the removed rectangles are
/// reconstructed from the reliable side generators: sorted by `u`, they pair
/// `(0,1),(2,3),...` into removed sectors by kept/removed alternation from the
/// (kept) seam. The planar subdivision of the full rims + seam + removed
/// rectangles is traced into minimal faces (leftmost-turn rule), the unbounded
/// outer face dropped, and each interior region emitted as a [`SplitSubFace`]
/// partition piece -- downstream classification decides material in/out.
///
/// Returns `None` (defer to the greedy path) on any geometry that is not a clean
/// rectilinear box notch: a non-axis-aligned line or circle, an ellipse/NURBS
/// section, a closed full-ring section, a missing seam, an odd number of side
/// generators, a generator pair that does not bound a rectangle, or a trace that
/// fails to yield a simple partition. The gate above ensures this fires only when
/// the greedy trace is already broken, so faces the greedy handles are untouched.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn split_cylinder_band_by_arrangement(
    surface: &FaceSurface,
    all_edges: &[OrientedPCurveEdge],
    n_boundary_edges: usize,
    rank: Rank,
    reversed: bool,
    face_id: FaceId,
    tol: f64,
) -> Option<Vec<SplitSubFace>> {
    use std::f64::consts::TAU;

    use remus_math::curves::Circle3D;
    use remus_math::curves2d::{Curve2D, Line2D};
    use remus_math::vec::Vec2;

    // A vertical generator has |Δu| below this; a horizontal ring |Δv| below.
    // Generators have Δu exactly 0 and rings Δv exactly 0, so a straight line
    // that is NOT axis-parallel (helix chord) or a "circle" that is not a
    // cross-section is rejected -- the function only handles rectilinear cuts.
    const EPS_U: f64 = 1e-4;
    const EPS_V: f64 = 1e-4;
    // Snap band around the seam (u = 0 and u = 2π): the nearest real generator
    // sits ~0.7 rad away, so points within this band are the seam itself (both
    // copies must weld to a single 3D meridian).
    const SEAM_BAND: f64 = 1e-3;

    let FaceSurface::Cylinder(cyl) = surface else {
        return None;
    };

    let u_weld = tol.max(1e-9);
    let v_weld = tol.max(1e-9);

    // Cylinder (u, v): u angular in [0, 2π), v axial. All coordinates come from
    // the exact 3D projection, not the stored pcurve UV.
    let proj = |p: Point3| -> (f64, f64) { cyl.project_point(p) };

    // Seam anchor: the u of a boundary vertical generator (the meridian the
    // periodic face is cut along). All horizontal edges fit in one period
    // [u_s, u_s + 2π] without crossing it, so anchoring here avoids seam-crossing
    // rings; the seam generator becomes both strip edges.
    let mut seam_u: Option<f64> = None;
    for e in all_edges.iter().take(n_boundary_edges) {
        if !matches!(e.curve_3d, EdgeCurve::Line) || (e.start_3d - e.end_3d).length() <= tol {
            continue;
        }
        let (u0, _) = proj(e.start_3d);
        let (u1, _) = proj(e.end_3d);
        let d = (u1 - u0).rem_euclid(TAU);
        if d.min(TAU - d) >= EPS_U {
            continue; // boundary line is not axis-parallel -- not a generator
        }
        match seam_u {
            None => seam_u = Some(u0),
            Some(prev) => {
                let dd = (u0 - prev).rem_euclid(TAU);
                if dd.min(TAU - dd) > EPS_U {
                    return None; // conflicting boundary generators -- not one seam
                }
            }
        }
    }
    let u_s = seam_u?;

    let snap_u = |u: f64| -> f64 {
        if u.abs() < SEAM_BAND {
            0.0
        } else if (u - TAU).abs() < SEAM_BAND {
            TAU
        } else {
            u
        }
    };

    // Vertex registry: quantized (u_shift, v) key -> (u_shift, v, exact 3D).
    // Prefer the exact input endpoint 3D (a shared pave vertex) over a recomputed
    // point so reconstructed sub-edges match the adjacent faces' edges exactly.
    let mut verts: DetHashMap<(i64, i64), (f64, f64, Point3)> = DetHashMap::default();
    let register = |u: f64,
                    v: f64,
                    p3: Point3,
                    verts: &mut DetHashMap<(i64, i64), (f64, f64, Point3)>|
     -> (i64, i64) {
        let k = ((u / u_weld).round() as i64, (v / v_weld).round() as i64);
        verts.entry(k).or_insert((u, v, p3));
        k
    };

    // Phase A: register every input endpoint (exact 3D) and collect the reliable
    // structure -- section generator pieces (u_shift, v_lo, v_hi). The messy ring
    // FRAGMENTS (which over-cover kept arcs and disagree between 2D and 3D) are
    // used only to confirm the cut is rectilinear; the removed rectangles are
    // reconstructed from the generators, whose u/v are exact projections.
    let mut sec_pieces: Vec<(f64, f64, f64)> = Vec::new(); // (u_shift, v_lo, v_hi)
    // Ring-arc midpoints as (v, u_shift). The ring at a notch's floor/ceiling
    // covers the sector the notch actually removes, so its midpoint says which
    // side of the generator pair the removed rectangle is on — the one fact the
    // generators alone cannot supply once the seam falls inside the removal.
    let mut ring_mids: Vec<(f64, f64)> = Vec::new();
    for (i, e) in all_edges.iter().enumerate() {
        match &e.curve_3d {
            EdgeCurve::Line => {
                if (e.start_3d - e.end_3d).length() <= tol {
                    continue; // degenerate zero-length line
                }
                let (u0, v0p) = proj(e.start_3d);
                let (u1, v1p) = proj(e.end_3d);
                let du = (u1 - u0).rem_euclid(TAU);
                if du.min(TAU - du) >= EPS_U {
                    return None; // non-vertical line (helix chord) -- defer
                }
                let u = snap_u((u0 - u_s).rem_euclid(TAU));
                let (v0, v1, v0_3d, v1_3d) = if v0p <= v1p {
                    (v0p, v1p, e.start_3d, e.end_3d)
                } else {
                    (v1p, v0p, e.end_3d, e.start_3d)
                };
                register(u, v0, v0_3d, &mut verts);
                register(u, v1, v1_3d, &mut verts);
                if v1 - v0 <= tol {
                    continue;
                }
                // A non-seam generator (a tool side wall). Boundary verticals at
                // the seam are the meridian, not a cut.
                if i >= n_boundary_edges && u > SEAM_BAND && (TAU - u) > SEAM_BAND {
                    sec_pieces.push((u, v0, v1));
                }
            }
            EdgeCurve::Circle(_) => {
                if (e.start_3d - e.end_3d).length() <= tol * 100.0 {
                    return None; // closed full-ring section -- defer to greedy
                }
                let (u0, v0p) = proj(e.start_3d);
                let (u1, v1p) = proj(e.end_3d);
                if (v0p - v1p).abs() >= EPS_V {
                    return None; // non-horizontal circle (tilted section) -- defer
                }
                register(
                    snap_u((u0 - u_s).rem_euclid(TAU)),
                    v0p,
                    e.start_3d,
                    &mut verts,
                );
                register(
                    snap_u((u1 - u_s).rem_euclid(TAU)),
                    v1p,
                    e.end_3d,
                    &mut verts,
                );
                if i >= n_boundary_edges {
                    let (t0, t1) = e.domain();
                    let mid =
                        e.curve_3d
                            .evaluate_with_endpoints(0.5 * (t0 + t1), e.start_3d, e.end_3d);
                    let (um, _) = proj(mid);
                    ring_mids.push((v0p, snap_u((um - u_s).rem_euclid(TAU))));
                }
            }
            // Hyperbola and parabola are unreachable:
            // `gfa::reject_unsupported_curves` refuses them at the entry point.
            EdgeCurve::Ellipse(_)
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return None,
        }
    }
    if sec_pieces.is_empty() {
        return None;
    }

    // Band v-extent (bottom rim to top rim) from every registered endpoint.
    let (mut v_bottom, mut v_top) = (f64::INFINITY, f64::NEG_INFINITY);
    for &(_, v, _) in verts.values() {
        v_bottom = v_bottom.min(v);
        v_top = v_top.max(v);
    }
    if v_top - v_bottom <= tol {
        return None;
    }

    // Merge generator pieces sharing a u (fwd/rev and pave splits) into one span.
    let mut gens: Vec<(f64, f64, f64)> = Vec::new();
    for &(u, v0, v1) in &sec_pieces {
        if let Some(g) = gens
            .iter_mut()
            .find(|(gu, _, _)| (u - *gu).abs() <= u_weld * 4.0)
        {
            g.1 = g.1.min(v0);
            g.2 = g.2.max(v1);
        } else {
            gens.push((u, v0, v1));
        }
    }
    gens.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    // Each removed sector is bounded by a generator pair. Going around from the
    // seam (kept material -- it is an original boundary edge), the arcs alternate
    // kept / removed, so consecutive sorted generators pair (0,1),(2,3),... into
    // removed rectangles. An odd count or a pair with mismatched v-spans is not a
    // clean box notch -- defer.
    if !gens.len().is_multiple_of(2) {
        return None;
    }

    let mut verticals: Vec<(f64, f64, f64)> = Vec::new(); // (u_shift, v_lo, v_hi)
    let mut horizontals: Vec<(f64, f64, f64)> = Vec::new(); // (v, u_lo, u_hi)

    // Band frame: full rims and the seam on both strip edges.
    horizontals.push((v_bottom, 0.0, TAU));
    horizontals.push((v_top, 0.0, TAU));
    verticals.push((0.0, v_bottom, v_top));
    verticals.push((TAU, v_bottom, v_top));

    // Where a generator pair's floor/ceiling ring actually runs. The sorted
    // pair (ua, ub) brackets the sector that does NOT contain the seam, and the
    // historic reading cuts the band there — true only while the seam sits on
    // kept material. A boss whose seam meridian is buried inside the other
    // operand (a cylinder crossing a wall: the far side of the boss is
    // interior, the sliver poking through is not) has its rim on the
    // COMPLEMENTARY sector, and cutting on the wrong side of the pair leaves
    // the buried strip in the result — a watertight solid carrying interior
    // surface, 3 % heavy on a plate-and-boss fuse.
    //
    // The ring arcs say where the cut belongs, because they ARE the cut: each
    // arc's midpoint is inside the pair or outside it. Arcs on both sides mean
    // the whole cross-section is present and the ring severs the band outright
    // (a boss overhanging by more than its centre reaches both ways), so the
    // full period is the honest span.
    let ring_side = |v: f64, ua: f64, ub: f64| -> (bool, bool) {
        let mut inner = false;
        let mut outer = false;
        for &(rv, um) in &ring_mids {
            if (rv - v).abs() > EPS_V {
                continue;
            }
            if um > ua && um < ub {
                inner = true;
            } else {
                outer = true;
            }
        }
        (inner, outer)
    };
    let push_ring = |horizontals: &mut Vec<(f64, f64, f64)>, v: f64, ua: f64, ub: f64| {
        match ring_side(v, ua, ub) {
            (true, true) => horizontals.push((v, 0.0, TAU)),
            // "Outside the pair" is only unambiguous for a single pair; a
            // multi-notch band keeps the historic inner reading.
            (false, true) if gens.len() == 2 => {
                horizontals.push((v, ub, TAU));
                horizontals.push((v, 0.0, ua));
            }
            _ => horizontals.push((v, ua, ub)),
        }
    };

    for pair in gens.chunks_exact(2) {
        let (ua, va0, va1) = pair[0];
        let (ub, vb0, vb1) = pair[1];
        if (va0 - vb0).abs() > tol * 100.0 || (va1 - vb1).abs() > tol * 100.0 {
            return None; // pair does not bound a single rectangle
        }
        let (v_lo, v_hi) = (va0.min(vb0), va1.max(vb1));
        verticals.push((ua, v_lo, v_hi));
        verticals.push((ub, v_lo, v_hi));
        if v_hi < v_top - tol {
            push_ring(&mut horizontals, v_hi, ua, ub);
        }
        if v_lo > v_bottom + tol {
            push_ring(&mut horizontals, v_lo, ua, ub);
        }
    }

    // Rectilinear split: cut each vertical at every horizontal ring's v that its
    // span brackets (and whose u-range covers the generator), and each horizontal
    // at every vertical generator's u interior to its span (whose v-range reaches
    // the ring). Emit undirected sub-segments; dedup collapses duplicates.
    let cov = 1e-6;
    let mut sub: Vec<((i64, i64), (i64, i64))> = Vec::new();

    for &(u, v0, v1) in &verticals {
        let mut breaks: Vec<f64> = vec![v0, v1];
        for &(hv, hu0, hu1) in &horizontals {
            if hv > v0 + tol && hv < v1 - tol && u >= hu0 - cov && u <= hu1 + cov {
                breaks.push(hv);
            }
        }
        breaks.compact_sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        breaks.dedup_by(|a, b| (*a - *b).abs() <= tol);
        for w in breaks.windows(2) {
            let (va, vb) = (w[0], w[1]);
            if vb - va <= tol {
                continue;
            }
            let ka = register(u, va, cyl.evaluate(u_s + u, va), &mut verts);
            let kb = register(u, vb, cyl.evaluate(u_s + u, vb), &mut verts);
            if ka != kb {
                sub.push((ka, kb));
            }
        }
    }

    for &(v, u0, u1) in &horizontals {
        let mut breaks: Vec<f64> = vec![u0, u1];
        for &(vu, vv0, vv1) in &verticals {
            if vu > u0 + cov && vu < u1 - cov && v >= vv0 - tol && v <= vv1 + tol {
                breaks.push(vu);
            }
        }
        breaks.compact_sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        breaks.dedup_by(|a, b| (*a - *b).abs() <= cov);
        // Keep every ring piece under a half turn. An open circle edge is
        // read downstream as the SHORTER arc between its endpoints (the
        // same convention the closed-section splitter honours), so a piece
        // reconstructed the long way round — the ring severing a band
        // outside a notch that straddles the seam spans 5.3 rad — flipped
        // to its complement in exact integration and in tessellation: a
        // closed, valid shell 35 % light (exact mass 28 550 against a
        // 44 365 tessellation for a boss standing on the base with its axis
        // in the seam plane).
        // Boundary arcs also need distinct endpoint pairs from their straight
        // chords. The global arc refinement propagates these vertices to the
        // adjacent cap before endpoint-keyed edge merging.
        let mut refined: Vec<f64> = Vec::with_capacity(breaks.len() * 2);
        for w in breaks.windows(2) {
            refined.push(w[0]);
            let span = w[1] - w[0];
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let n = (span / (std::f64::consts::PI * 0.999)).ceil().max(2.0) as usize;
            for k in 1..n {
                #[allow(clippy::cast_precision_loss)]
                refined.push(w[0] + span * k as f64 / n as f64);
            }
        }
        if let Some(&last) = breaks.last() {
            refined.push(last);
        }
        let breaks = refined;
        for w in breaks.windows(2) {
            let (ua, ub) = (w[0], w[1]);
            if ub - ua <= cov {
                continue;
            }
            let ka = register(ua, v, cyl.evaluate(u_s + ua, v), &mut verts);
            let kb = register(ub, v, cyl.evaluate(u_s + ub, v), &mut verts);
            if ka != kb {
                sub.push((ka, kb));
            }
        }
    }

    // Dedup undirected sub-edges by their vertex-key pair.
    sub.compact_sort_by(|l, r| {
        let lk = if l.0 <= l.1 { (l.0, l.1) } else { (l.1, l.0) };
        let rk = if r.0 <= r.1 { (r.0, r.1) } else { (r.1, r.0) };
        lk.cmp(&rk)
    });
    sub.dedup_by(|a, b| {
        let ak = if a.0 <= a.1 { (a.0, a.1) } else { (a.1, a.0) };
        let bk = if b.0 <= b.1 { (b.0, b.1) } else { (b.1, b.0) };
        ak == bk
    });
    if sub.len() < 3 {
        return None;
    }

    // Shifted-uv position per vertex, for angles / areas / interior sampling.
    let pos: DetHashMap<(i64, i64), Point2> = verts
        .iter()
        .map(|(&k, &(u, v, _))| (k, Point2::new(u, v)))
        .collect();

    // Directed half-edges: index 2k = forward, 2k+1 = reverse.
    let mut halfs: Vec<ArrHalfEdge> = Vec::with_capacity(sub.len() * 2);
    for (seg_id, &(ka, kb)) in sub.iter().enumerate() {
        let pa = *pos.get(&ka)?;
        let pb = *pos.get(&kb)?;
        let fwd = pb - pa;
        let rev = pa - pb;
        halfs.push(ArrHalfEdge {
            from: ka,
            to: kb,
            seg_id,
            angle: fwd.y().atan2(fwd.x()),
        });
        halfs.push(ArrHalfEdge {
            from: kb,
            to: ka,
            seg_id,
            angle: rev.y().atan2(rev.x()),
        });
    }

    let mut out_at: DetHashMap<(i64, i64), Vec<usize>> = DetHashMap::default();
    for (hi, h) in halfs.iter().enumerate() {
        out_at.entry(h.from).or_default().push(hi);
    }

    // Trace minimal faces: at each arrival vertex pick the outgoing half-edge with
    // the smallest CCW turn from the reverse-of-arrival direction (leftmost turn),
    // excluding the immediate twin. Same rule as the plane arrangement tracer.
    let mut used = vec![false; halfs.len()];
    let mut faces: Vec<Vec<usize>> = Vec::new();
    for start in 0..halfs.len() {
        if used[start] {
            continue;
        }
        let mut face: Vec<usize> = Vec::new();
        let mut cur = start;
        let mut ok = true;
        loop {
            if used[cur] {
                ok = cur == start && !face.is_empty();
                break;
            }
            used[cur] = true;
            face.push(cur);
            let arrive_to = halfs[cur].to;
            if arrive_to == halfs[start].from && !face.is_empty() {
                break;
            }
            let back_angle = (halfs[cur].angle + std::f64::consts::PI).rem_euclid(TAU);
            let twin = cur ^ 1;
            let Some(cands) = out_at.get(&arrive_to) else {
                ok = false;
                break;
            };
            let mut best: Option<usize> = None;
            let mut best_off = f64::MAX;
            for &c in cands {
                if used[c] || c == twin {
                    continue;
                }
                let off = (halfs[c].angle - back_angle).rem_euclid(TAU);
                if off < best_off {
                    best_off = off;
                    best = Some(c);
                }
            }
            let next = best.or_else(|| cands.iter().copied().find(|&c| !used[c] && c == twin));
            let Some(next) = next else {
                ok = false;
                break;
            };
            if next == start {
                break;
            }
            cur = next;
            if face.len() > halfs.len() {
                ok = false;
                break;
            }
        }
        if ok && face.len() >= 3 {
            faces.push(face);
        }
    }
    if faces.len() < 2 {
        return None;
    }

    let face_area = |face: &[usize]| -> f64 {
        let pts: Vec<Point2> = face
            .iter()
            .filter_map(|&h| pos.get(&halfs[h].from).copied())
            .collect();
        signed_area_2d(&pts)
    };
    // The unbounded outer face re-walks the whole strip perimeter, so its |area|
    // equals the sum of every interior region and is the single largest. Drop it.
    let outer_idx = (0..faces.len()).max_by(|&a, &b| {
        face_area(&faces[a])
            .abs()
            .partial_cmp(&face_area(&faces[b]).abs())
            .unwrap_or(std::cmp::Ordering::Equal)
    })?;
    let interior: Vec<&Vec<usize>> = faces
        .iter()
        .enumerate()
        .filter(|(i, f)| *i != outer_idx && face_area(f).abs() > tol * tol)
        .map(|(_, f)| f)
        .collect();
    if interior.is_empty() {
        return None;
    }

    // Disconnected interior loop (traced twice as exact half-edge twins) would
    // need hole nesting this rectilinear path does not do -- defer to the greedy
    // path rather than emit a double-covered region.
    let mut face_keys: Vec<Vec<usize>> = interior
        .iter()
        .map(|f| {
            let mut segs: Vec<usize> = f.iter().map(|&h| halfs[h].seg_id).collect();
            segs.compact_sort_unstable();
            segs
        })
        .collect();
    face_keys.compact_sort_unstable();
    if face_keys.windows(2).any(|w| w[0] == w[1]) {
        return None;
    }

    // Reconstruct a directed sub-edge (from -> to) as an exact cylinder edge:
    // a vertical generator is a Line, a horizontal ring a cross-section Circle.
    let mk_edge = |from: (i64, i64), to: (i64, i64)| -> Option<OrientedPCurveEdge> {
        let &(fu, fv, f3d) = verts.get(&from)?;
        let &(tu, tv, t3d) = verts.get(&to)?;
        let s_uv = Point2::new(u_s + fu, fv);
        let e_uv = Point2::new(u_s + tu, tv);
        let dir = e_uv - s_uv;
        let len = dir.length();
        let direction = if len > 1e-12 {
            Vec2::new(dir.x() / len, dir.y() / len)
        } else {
            Vec2::new(1.0, 0.0)
        };
        let pcurve = Curve2D::Line(
            Line2D::new(s_uv, direction)
                .or_else(|_| Line2D::new(s_uv, Vec2::new(1.0, 0.0)))
                .ok()?,
        );
        if (fu - tu).abs() < EPS_U {
            Some(OrientedPCurveEdge {
                curve_3d: EdgeCurve::Line,
                trim: None,
                pcurve,
                start_uv: s_uv,
                end_uv: e_uv,
                start_3d: f3d,
                end_3d: t3d,
                forward: true,
                source_edge_idx: None,
                pave_block_id: None,
                source_topo_edge: None,
            })
        } else {
            // Cross-section circle at height v = fv, sharing the cylinder's frame
            // so its parameterization matches (an open arc spans the CCW range
            // from start to end; forward flips it when the wire runs decreasing-u).
            let center = cyl.origin() + cyl.axis() * fv;
            let circle =
                Circle3D::with_axes(center, cyl.axis(), cyl.radius(), cyl.x_axis(), cyl.y_axis())
                    .ok()?;
            let curve = EdgeCurve::Circle(circle);
            let forward = tu > fu;
            let trim = if forward {
                (s_uv.x(), e_uv.x())
            } else {
                (e_uv.x(), s_uv.x())
            };
            Some(OrientedPCurveEdge {
                trim: Some(trim),
                curve_3d: curve,
                pcurve,
                start_uv: s_uv,
                end_uv: e_uv,
                start_3d: f3d,
                end_3d: t3d,
                forward,
                source_edge_idx: None,
                pave_block_id: None,
                source_topo_edge: None,
            })
        }
    };

    // Build a CCW-wound outer wire (positive shifted-uv area) from a traced face.
    let build_ccw_wire = |face: &[usize]| -> Option<Vec<OrientedPCurveEdge>> {
        let reverse_each = face_area(face) < 0.0;
        let ordered: Vec<usize> = if reverse_each {
            face.iter().rev().copied().collect()
        } else {
            face.to_vec()
        };
        let mut wire = Vec::with_capacity(ordered.len());
        for &h in &ordered {
            let (from, to) = if reverse_each {
                (halfs[h].to, halfs[h].from)
            } else {
                (halfs[h].from, halfs[h].to)
            };
            wire.push(mk_edge(from, to)?);
        }
        Some(wire)
    };

    let mut result = Vec::new();
    for face in interior {
        let poly: Vec<Point2> = face
            .iter()
            .filter_map(|&h| pos.get(&halfs[h].from).copied())
            .collect();
        if poly.len() < 3 {
            continue;
        }
        let Some(outer_wire) = build_ccw_wire(face) else {
            continue;
        };
        let seed = sample_interior_point(&poly);
        result.push(SplitSubFace {
            surface: surface.clone(),
            outer_wire,
            inner_wires: Vec::new(),
            reversed,
            parent: face_id,
            rank,
            precomputed_interior: Some(cyl.evaluate(u_s + seed.x(), seed.y())),
        });
    }
    (!result.is_empty()).then_some(result)
}

/// Drop sections that run OFF-FACE through a concavity of the OUTER wire
/// (a cylinder/cone wall whose boundary carries an earlier cut's bite).
///
/// The inner-wire air filter above `split_face_2d`'s arrangement only tests
/// holes; a deepening cut's sections can overhang the face through the outer
/// boundary instead (the snapClip deepened notch: the new box cutter's rim
/// arc lies entirely inside the old notch bite, and the wall-section tails
/// hug the old boundary edge 1e-4 off it — marched fits of the same exact
/// intersection disagree at fit-error scale, far above weld). Keeping them
/// makes the weave emit the WHOLE face plus disconnected bite fragments.
///
/// Verdict per section, sampled against the outer polygon in unwrapped UV:
/// any sample clearly inside → keep; else any sample clearly outside → drop
/// (fully off-face); else (every sample within the fit band of the boundary)
/// it re-traces a boundary SUB-SPAN → drop, unless it duplicates a WHOLE
/// boundary edge (kept, mirroring the plane-path re-trace discipline).
fn clip_sections_to_outer_region(
    sections: Vec<SectionEdge>,
    boundary_edges: &[OrientedPCurveEdge],
    surface: &FaceSurface,
    wire_pts: &[Point3],
) -> Result<(Vec<SectionEdge>, Vec<Point3>), AlgoError> {
    use std::f64::consts::{PI, TAU};
    // Marched-fit mutual-disagreement tier: two independent fits of the same
    // exact intersection land ~1e-4 apart (vertex 1e-7 < weld 1e-5 < fit).
    const FIT_BAND: f64 = 1e-3;
    // v-disagreement gate for stale parent pcurves (weld scale in UV).
    const WELD_UV: f64 = 1e-4;
    const CURVE_SAMPLES: usize = 12;
    const SEC_SAMPLES: usize = 32;

    // Outer polygon in a continuous (unwrapped-u) UV window, sampled from the
    // 3D curves in native orientation (pcurve conventions are ambiguous).
    let mut poly: Vec<Point2> = Vec::new();
    let mut prev: Option<Point2> = None;
    for e in boundary_edges {
        // Endpoint order follows the traversal flag — for circle/ellipse
        // edges `domain_with_endpoints` takes the CCW span from its first
        // argument, so swapped endpoints would select the COMPLEMENTARY arc.
        // The resulting samples are then oriented to wire order EMPIRICALLY
        // (first sample nearest start_3d): a whole-edge NURBS returns the
        // full forward domain for either traversal orientation, so its trace
        // direction is the curve's own and the flag alone is not reliable.
        let (s3, e3) = if e.forward {
            (e.start_3d, e.end_3d)
        } else {
            (e.end_3d, e.start_3d)
        };
        let (t0, t1) = e.native_domain();
        #[allow(clippy::cast_precision_loss)]
        let mut pts3: Vec<Point3> = (0..=CURVE_SAMPLES)
            .map(|k| {
                let t = (t1 - t0).mul_add(k as f64 / CURVE_SAMPLES as f64, t0);
                e.curve_3d.evaluate_with_endpoints(t, s3, e3)
            })
            .collect();
        if let (Some(first), Some(last)) = (pts3.first(), pts3.last())
            && (*first - e.start_3d).length() > (*last - e.start_3d).length()
        {
            pts3.reverse();
        }
        let samples: Vec<Point2> = pts3
            .into_iter()
            .filter_map(|p| surface.project_point(p).map(|(u, v)| Point2::new(u, v)))
            .collect();
        for s in samples {
            let unwrapped = match prev {
                Some(pv) => {
                    let du = ((s.x() - pv.x() + PI).rem_euclid(TAU)) - PI;
                    Point2::new(pv.x() + du, s.y())
                }
                None => s,
            };
            prev = Some(unwrapped);
            poly.push(unwrapped);
        }
    }
    if poly.len() < 3 {
        return Ok((sections, Vec::new()));
    }
    // The outer-overhang class requires an EARLIER cut's bite in the outer
    // wire — a marched NURBS boundary edge — and a partial-band face. A
    // primitive full-revolution lateral (plain bore cuts) has neither, and
    // its seam-doubled polygon would produce garbage verdicts.
    if !boundary_edges
        .iter()
        .any(|e| matches!(e.curve_3d, EdgeCurve::NurbsCurve(_)))
    {
        return Ok((sections, Vec::new()));
    }
    let (u_lo, u_hi) = poly.iter().fold((f64::MAX, f64::MIN), |(a, b), p| {
        (a.min(p.x()), b.max(p.x()))
    });
    if u_hi - u_lo > TAU - 0.1 {
        return Ok((sections, Vec::new()));
    }
    let band = FIT_BAND.max(super::classify_2d::boundary_eps(&poly));
    let to_win = |p: Point3| -> Option<Point2> {
        let (u, v) = surface.project_point(p)?;
        // Test the 2-pi translates and keep the one nearest the polygon.
        let best = [-1.0f64, 0.0, 1.0]
            .iter()
            .map(|k| Point2::new(k.mul_add(TAU, u), v))
            .min_by(|a, b| {
                super::classify_2d::distance_to_polygon_boundary(*a, &poly)
                    .partial_cmp(&super::classify_2d::distance_to_polygon_boundary(*b, &poly))
                    .unwrap_or(std::cmp::Ordering::Equal)
            })?;
        Some(best)
    };

    // Project a 3D point onto the nearest boundary edge's curve (sampled +
    // ternary-refined). Returns the on-curve foot when within the fit band.
    let snap_to_boundary = |p: Point3| -> Option<Point3> {
        let mut best: Option<(f64, Point3)> = None;
        for e in boundary_edges {
            let (t0, t1) = e.domain();
            let eval = |t: f64| e.curve_3d.evaluate_with_endpoints(t, e.start_3d, e.end_3d);
            let n = 32usize;
            let (mut bi, mut bd) = (0usize, f64::MAX);
            for k in 0..=n {
                #[allow(clippy::cast_precision_loss)]
                let t = (t1 - t0).mul_add(k as f64 / n as f64, t0);
                let d = (eval(t) - p).length();
                if d < bd {
                    bd = d;
                    bi = k;
                }
            }
            if bd > FIT_BAND * 4.0 {
                continue;
            }
            #[allow(clippy::cast_precision_loss)]
            let (mut lo, mut hi) = (
                (t1 - t0).mul_add(bi.saturating_sub(1) as f64 / n as f64, t0),
                (t1 - t0).mul_add(((bi + 1).min(n)) as f64 / n as f64, t0),
            );
            for _ in 0..48 {
                let m1 = lo + (hi - lo) / 3.0;
                let m2 = hi - (hi - lo) / 3.0;
                if (eval(m1) - p).length() < (eval(m2) - p).length() {
                    hi = m2;
                } else {
                    lo = m1;
                }
            }
            let t = f64::midpoint(lo, hi);
            let foot = eval(t);
            let d = (foot - p).length();
            if best.is_none_or(|(bd2, _)| d < bd2) {
                best = Some((d, foot));
            }
        }
        best.and_then(|(d, foot)| (d <= FIT_BAND).then_some(foot))
    };

    let inside_at = |p: Point3| -> Option<(bool, f64)> {
        let uv = to_win(p)?;
        Some((
            super::classify_2d::point_in_polygon_2d(uv, &poly),
            super::classify_2d::distance_to_polygon_boundary(uv, &poly),
        ))
    };

    let mut kept: Vec<SectionEdge> = Vec::new();
    let mut anchors: Vec<Point3> = Vec::new();
    for s in sections {
        // Sample the in/out profile.
        let mut states: Vec<Option<(bool, f64)>> = Vec::with_capacity(SEC_SAMPLES + 1);
        for i in 0..=SEC_SAMPLES {
            #[allow(clippy::cast_precision_loss)]
            let t = i as f64 / SEC_SAMPLES as f64;
            states.push(inside_at(evaluate_edge_at_t(
                &s.curve_3d,
                s.start,
                s.end,
                s.domain(),
                t,
            )));
        }
        if states.iter().any(Option::is_none) {
            kept.push(s);
            continue;
        }
        let clear_in = |st: &Option<(bool, f64)>| st.is_some_and(|(i, d)| i && d > band);
        let clear_out = |st: &Option<(bool, f64)>| st.is_some_and(|(i, d)| !i && d > band);
        let any_in = states.iter().any(clear_in);
        let any_out = states.iter().any(clear_out);
        if any_in && !any_out {
            kept.push(s);
            continue;
        }
        if !any_in {
            // No clearly-interior portion: fully off-face, or a band-hugging
            // boundary re-trace. Keep only a WHOLE-edge duplicate.
            let whole_dup = !any_out
                && boundary_edges.iter().any(|e| {
                    ((s.start - e.start_3d).length() < FIT_BAND
                        && (s.end - e.end_3d).length() < FIT_BAND)
                        || ((s.start - e.end_3d).length() < FIT_BAND
                            && (s.end - e.start_3d).length() < FIT_BAND)
                });
            if whole_dup {
                kept.push(s);
            }
            continue;
        }
        // Mixed: split at each clear in↔out transition, bisection-refined,
        // junction snapped onto the boundary curve so both the boundary
        // splitter (exact on-curve gate) and the piece share one vertex.
        let raw_inside = |st: &Option<(bool, f64)>| st.is_some_and(|(i, _)| i);
        let mut cuts: Vec<(f64, Point3)> = Vec::new();
        for w in 0..SEC_SAMPLES {
            let (a, b) = (&states[w], &states[w + 1]);
            let flip = (clear_in(a) && !raw_inside(b)) || (!raw_inside(a) && clear_in(b));
            if !flip {
                continue;
            }
            #[allow(clippy::cast_precision_loss)]
            let (mut lo, mut hi) = (
                w as f64 / SEC_SAMPLES as f64,
                (w + 1) as f64 / SEC_SAMPLES as f64,
            );
            let lo_in = raw_inside(a);
            for _ in 0..48 {
                let m = f64::midpoint(lo, hi);
                let p = evaluate_edge_at_t(&s.curve_3d, s.start, s.end, s.domain(), m);
                let m_in = inside_at(p).is_some_and(|(i, _)| i);
                if m_in == lo_in {
                    lo = m;
                } else {
                    hi = m;
                }
            }
            let tc = f64::midpoint(lo, hi);
            let pc = evaluate_edge_at_t(&s.curve_3d, s.start, s.end, s.domain(), tc);
            let j = snap_to_boundary(pc).unwrap_or(pc);
            cuts.push((tc, j));
        }
        if cuts.is_empty() {
            kept.push(s);
            continue;
        }
        cuts.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        let mut piece_bounds: Vec<(f64, Point3)> = Vec::with_capacity(cuts.len() + 2);
        piece_bounds.push((0.0, s.start));
        piece_bounds.extend(cuts.iter().copied());
        piece_bounds.push((1.0, s.end));
        for w in piece_bounds.windows(2) {
            let (t_a, p_a) = &w[0];
            let (t_b, p_b) = &w[1];
            if (*p_b - *p_a).length() < FIT_BAND {
                continue;
            }
            let tm = f64::midpoint(*t_a, *t_b);
            let pm = evaluate_edge_at_t(&s.curve_3d, s.start, s.end, s.domain(), tm);
            let keep_piece = inside_at(pm).is_some_and(|(i, d)| i && d > band);
            if !keep_piece {
                continue;
            }
            let mut piece = s.clone();
            piece.trim = s
                .trim
                .map(|(d0, d1)| ((d1 - d0).mul_add(*t_a, d0), (d1 - d0).mul_add(*t_b, d0)));
            piece.start = *p_a;
            piece.end = *p_b;
            // The stored pcurves span the WHOLE original section; a piece
            // keeping them would evaluate (and UV-anchor) the full span.
            // Refit on this face over the piece's own endpoints. Both slots
            // are overwritten — this `sections` vec is face-local.
            let pc = super::pcurve_compute::compute_pcurve_on_surface_in_domain(
                &piece.curve_3d,
                piece.start,
                piece.end,
                piece.domain(),
                surface,
                wire_pts,
                None,
            )?;
            piece.pcurve_a = pc.clone();
            piece.pcurve_b = pc;
            piece.start_uv_a = None;
            piece.end_uv_a = None;
            piece.start_uv_b = None;
            piece.end_uv_b = None;
            kept.push(piece);
        }
        for (_, j) in &cuts {
            anchors.push(*j);
        }
    }
    // A registry-presplit piece keeps its PARENT's pcurve, whose endpoint UVs
    // are the parent's (the deepened-notch sec pieces evaluated their B/A ends
    // at the parent's B'/A' rim UVs, disconnecting them from the boundary in
    // UV). Detect by v-disagreement — v is non-periodic, so a real mismatch is
    // unambiguous where a u shift could be a legitimate 2π translate — and
    // refit on this face.
    for s in &mut kept {
        let v_bad = |p: Point3, uv_stored: Option<Point2>| -> Result<bool, AlgoError> {
            let Some(uv) = uv_stored else {
                return Ok(false);
            };
            let projected = project_point_on_surface(p, surface, wire_pts, None)?;
            Ok((uv.y() - projected.y()).abs() > WELD_UV)
        };
        let (su, eu) = uv_endpoints_from_pcurve(&s.pcurve_a, s.start, s.end, surface, wire_pts)?;
        if v_bad(s.start, Some(su))? || v_bad(s.end, Some(eu))? {
            let pc = super::pcurve_compute::compute_pcurve_on_surface_in_domain(
                &s.curve_3d,
                s.start,
                s.end,
                s.domain(),
                surface,
                wire_pts,
                None,
            )?;
            s.pcurve_a = pc.clone();
            s.pcurve_b = pc;
            s.start_uv_a = None;
            s.end_uv_a = None;
            s.start_uv_b = None;
            s.end_uv_b = None;
        }
    }

    Ok((kept, anchors))
}

/// Whether any greedy loop contains an out-and-back spur: an edge immediately
/// followed (cyclically) by its exact UV reverse. The angular walker emits
/// this signature only when it has woven twin section edges into one loop
/// instead of closing a region between them; a clean partition never does.
///
/// Loops of two edges are exempt: consecutive edges always share a vertex, so
/// for `n == 2` closure alone forces the reverse pattern and every lens region
/// (an arc plus its co-endpoint chord) matches. Only at three or more edges
/// does the pattern actually mean the walker doubled back — at two it fired on
/// the honeycomb cap arrangement's legitimate lens and cost `pcut3` its zero
/// free-edge pin.
fn loops_have_out_and_back(loops: &[Vec<OrientedPCurveEdge>], tol: f64) -> bool {
    for lp in loops {
        let n = lp.len();
        if n < 3 {
            continue;
        }
        for i in 0..n {
            let a = &lp[i];
            let b = &lp[(i + 1) % n];
            if (a.start_uv - a.end_uv).length() > tol
                && (a.start_uv - b.end_uv).length() < tol
                && (a.end_uv - b.start_uv).length() < tol
            {
                return true;
            }
        }
    }
    false
}

/// Whether a loop of three or more edges runs one edge both ways: two of its
/// edges are one curve traversed in opposite directions. A region of a
/// subdivision runs each edge once, on one side; the angular walker emits
/// both twins of a section in one loop when it has woven past a junction.
#[cfg(not(target_arch = "wasm32"))]
fn loops_run_both_twins(loops: &[Vec<OrientedPCurveEdge>], tol: f64) -> bool {
    loops.iter().filter(|lp| lp.len() >= 3).any(|lp| {
        lp.iter().enumerate().any(|(i, a)| {
            (a.start_3d - a.end_3d).length() > tol
                && lp[i + 1..].iter().any(|b| {
                    (a.start_3d - b.end_3d).length() <= tol
                        && (a.end_3d - b.start_3d).length() <= tol
                        && loop_edges_coincide(a, b, tol)
                })
        })
    })
}

/// Whether a loop is a straight section run out and back on itself and
/// nothing else: two line pcurves, each the other reversed. It encloses no
/// area; [`loops_have_out_and_back`] reads only loops of three or more
/// edges, and the walker leaves this one when the section continues a
/// boundary edge straight on at both ends, where its turn rule ranks a
/// straight continuation last (a chord across a planar face joining two
/// corners of its outline, each where a straight boundary edge meets an arc).
fn loops_have_line_slit(loops: &[Vec<OrientedPCurveEdge>], tol: f64) -> bool {
    loops.iter().any(|lp| {
        let [a, b] = lp.as_slice() else {
            return false;
        };
        matches!(a.pcurve, remus_math::curves2d::Curve2D::Line(_))
            && matches!(b.pcurve, remus_math::curves2d::Curve2D::Line(_))
            && (a.start_uv - a.end_uv).length() > tol
            && (a.start_uv - b.end_uv).length() < tol
            && (a.end_uv - b.start_uv).length() < tol
    })
}

/// Split a face by its section edges, producing sub-faces.
///
/// If there are no section edges, returns a single sub-face covering
/// the entire face (pass-through).
///
/// Wraps [`split_face_2d_impl`] to salvage closed-circle *cap* sections on
/// plane faces (the drilled-socket → bin-body fuse: the socket's screw-hole
/// rims land as closed circle sections on the body's coincident bottom plane).
/// The impl drops closed circles in both its arrangement path
/// ([`arrangement_regions_from_inputs`] discards any input whose UV chord is
/// zero-length, and a closed circle has `start == end`) and its wire-builder
/// fallback, leaving the drilled cylinder rims as free edges; the only impl
/// path that carves a closed circle is the single-closed fast path (exactly
/// one section, closed), which never fires when the circle is mixed with open
/// sections or when there are two or more circles. Peel the cap circles off,
/// split the plane by the remaining sections, then carve each cap circle into
/// the sub-face that contains it ([`distribute_cap_circles`]).
///
/// # Arguments
/// - `topo` -- the topology arena (immutable read)
/// - `face_id` -- the face to split
/// - `sections` -- intersection curves that cut this face (already trimmed)
/// - `rank` -- which solid this face belongs to (A or B)
/// - `tol` -- tolerance (`.linear` for 3D matching, UV tol derived internally)
/// - `frame` -- cached `PlaneFrame` for this face (avoids origin mismatch)
/// - `info` -- cached `SurfaceInfo` for periodicity flags
#[allow(clippy::too_many_arguments)]
pub fn split_face_2d(
    topo: &Topology,
    face_id: FaceId,
    sections: &[SectionEdge],
    rank: Rank,
    tol: &remus_math::tolerance::Tolerance,
    frame: Option<&PlaneFrame>,
    info: Option<&SurfaceInfo>,
    edge_images: &DetHashMap<remus_topology::edge::EdgeId, Vec<remus_topology::edge::EdgeId>>,
    context: &OperationContext,
    mut split_registry: Option<&mut remus_math::det_hash::DetHashMap<usize, Vec<Point3>>>,
) -> Result<Vec<SplitSubFace>, AlgoError> {
    // Kept to retry a planar face whose established partition fails (see
    // [`retry_planar_partition`]): the split registry as it stood before.
    let registry_before = if !sections.is_empty()
        && topo
            .face(face_id)
            .is_ok_and(|face| matches!(face.surface(), FaceSurface::Plane { .. }))
    {
        split_registry.as_deref().cloned()
    } else {
        None
    };
    let discarded_before = super::wire_builder::discarded_loops();
    let mut parts = split_face_2d_established(
        topo,
        face_id,
        sections,
        rank,
        tol,
        frame,
        info,
        edge_images,
        context,
        split_registry.as_deref_mut(),
    )?;
    let discarded_loops = super::wire_builder::discarded_loops() > discarded_before;
    // A rim touching its face's outline is part of that outline, whichever
    // emitter wrote it as a hole.
    outline_touch::join_touching_rims(topo, face_id, &mut parts, sections, tol.linear);
    // A result that runs a section out and back, leaves one out, or does not
    // tile the face is not a partition of it (the holed-cap weave turns
    // sections bridging the outer wire and a hole into spurs; a wall section
    // crossing the lateral's seam twice can be closed along the wrong rim
    // arc). Re-partition such a planar face or cylinder or cone lateral as
    // a certified arrangement; keep the established result when that
    // declines.
    if sections.is_empty() {
        return Ok(parts);
    }
    let Ok(face) = topo.face(face_id) else {
        return Ok(parts);
    };
    let surface = face.surface().clone();
    // A bicubic roof can lose a spline section across a corner,
    // even if another section split the face. No chart can rescue this
    // partition. A grid cannot exclude the missing piece: a crossing
    // arbitrarily near the corner can lie between all its probes.
    if matches!(&surface, FaceSurface::Nurbs(n) if n.degree_u() == 3 && n.degree_v() == 3) {
        if bicubic_sections_left_out(sections, &parts, tol.linear, || {
            split_face_2d_impl(
                topo,
                face_id,
                &[],
                rank,
                tol,
                frame,
                info,
                edge_images,
                context,
                None,
            )
        })? {
            crate::gfa::note_unrescued_partition();
        }
        return Ok(parts);
    }
    if !matches!(
        surface,
        FaceSurface::Plane { .. } | FaceSurface::Cylinder(_) | FaceSurface::Cone(_)
    ) {
        return Ok(parts);
    }
    // A periodic lateral legitimately runs its seam up and back; only a
    // planar face has no edge it may traverse both ways.
    let spur = matches!(surface, FaceSurface::Plane { .. })
        && subfaces_have_out_and_back(&parts, tol.linear);
    // A section certified to stay clear of the face (its whole control hull
    // separated from the face's closed region, up to the boundary's
    // tolerance band), or to lie on one of the face's own boundary edges
    // (the same exact carrier, within that edge's span), divides nothing, so
    // the established partition rightly omits it; only the remaining
    // sections can be left out.
    let dividing: Vec<&SectionEdge> = sections
        .iter()
        .filter(|s| {
            !section_clear_of_face(topo, face_id, s, tol.linear)
                && !section_on_face_boundary(topo, face_id, s, tol.linear)
        })
        .collect();
    // Nothing divides the face: the established splitter's empty result
    // keeps it whole (the caller rebuilds it on its edge images), which is
    // exactly its partition.
    if !spur && dividing.is_empty() && parts.is_empty() {
        return Ok(parts);
    }
    let left_out = !spur && sections_left_out(dividing.iter().copied(), &parts, tol.linear);
    if !spur && !left_out && partition_tiles_face(topo, face_id, &parts) {
        return Ok(parts);
    }
    log::debug!(
        "split_face_2d: face {face_id:?} established partition fails (spur={spur}, left_out={left_out})"
    );
    if matches!(surface, FaceSurface::Plane { .. })
        && let Some(retry) = retry_planar_partition(
            topo,
            face_id,
            sections,
            registry_before,
            rank,
            tol,
            frame,
            info,
            edge_images,
            context,
            split_registry,
        )
    {
        return Ok(retry);
    }
    // A section lying along one of the face's own boundary edges, or clear
    // of the face, divides nothing (see `dividing`), and the chart rescues
    // must not read it either: it coincides with that edge over its whole
    // length, so no refinement of the two curves' enclosures ever separates
    // them, and the certificate bisects them until it runs out of spans
    // (most of a second on a boss wall a block side runs along). The
    // dividing sections end on the boundary, where the chart places them.
    let rescue_sections: Vec<SectionEdge> = dividing.iter().map(|&s| s.clone()).collect();
    let sections = rescue_sections.as_slice();
    let rescued = if let FaceSurface::Plane { .. } = &surface {
        plane_chart::split_plane_face_by_chart(topo, face_id, sections, rank, tol.linear)
    } else {
        let wire_pts = collect_wire_points(topo, face.outer_wire());
        let Ok(boundary) =
            boundary_edges_to_pcurve(topo, face.outer_wire(), &surface, &wire_pts, None)
        else {
            return Ok(parts);
        };
        let rectangle = periodic_face_chart::split_periodic_face_by_chart(
            &surface,
            &boundary,
            !face.inner_wires().is_empty(),
            sections,
            rank,
            face.is_reversed(),
            face_id,
            tol.linear,
        );
        if matches!(rectangle, chart_arrangement::ChartSplit::Unsupported) {
            // Not a chart rectangle: a wall with holes, or with a bay in its
            // outer wire, has its own chart partition.
            let mut holes = Vec::with_capacity(face.inner_wires().len());
            for &wire in face.inner_wires() {
                let hole_pts = collect_wire_points(topo, wire);
                let Ok(hole) = boundary_edges_to_pcurve(topo, wire, &surface, &hole_pts, None)
                else {
                    return Ok(parts);
                };
                holes.push(hole);
            }
            trimmed_cylinder_chart::split_trimmed_cylinder_by_chart(
                &surface,
                &boundary,
                &holes,
                sections,
                rank,
                face.is_reversed(),
                face_id,
                tol.linear,
            )
        } else {
            rectangle
        }
    };
    if let chart_arrangement::ChartSplit::Certified(rescued) = &rescued {
        log::debug!(
            "split_face_2d: face {face_id:?} re-partitioned as a certified arrangement ({} regions)",
            rescued.len()
        );
        return Ok(rescued.clone());
    }
    // The established result failed its checks. Outside the chart family it
    // stays the established paths' answer; an admitted face whose
    // certificate failed is reported to the operation's gate. A cone lateral
    // is the exception: its partition was never measured before the cone
    // chart existed (B270), and its established result is kept unreported,
    // as it was then, so the rescue only ever adds certified partitions. At
    // scale 1e-3 a mirrored equal-frustum fuse keeps an inside piece whose
    // wire does not close in the chart (it is not selected, and the fuse is
    // exact) while the rescue cannot place an interior point
    // (`regress_opseq_equal_frustum_fuse.rs`).
    if matches!(rescued, chart_arrangement::ChartSplit::Uncertified)
        && !matches!(surface, FaceSurface::Cone(_))
    {
        log::debug!("split_face_2d: face {face_id:?} rescue admitted but not certified");
        crate::gfa::note_uncertified_rescue();
    }
    // A plane can lose a spline even when other sections made a split.
    // Assembly can then discard an open fragment and close back onto the
    // plane. A tangent can also look like a missed section, so wait for
    // evidence from assembly before reporting an incomplete partition.
    if left_out
        && matches!(surface, FaceSurface::Plane { .. })
        && matches!(rescued, chart_arrangement::ChartSplit::Unsupported)
    {
        // Only mixed partitions need a second pass over the sub-face edges.
        let splines = sections
            .iter()
            .filter(|s| matches!(s.curve_3d, EdgeCurve::NurbsCurve(_)));
        let count = splines.clone().count();
        if count > 0 && (count == sections.len() || sections_left_out(splines, &parts, tol.linear))
        {
            log::debug!("split_face_2d: plane {face_id:?} partition leaves out a spline section");
            crate::gfa::note_omitted_plane_spline();
        }
    }
    // A cylinder lateral no chart admits keeps the established result. The
    // checks above are estimates, and a section left out is often a sliver
    // welded away by design (`regress_parallel_cylinder_thin_lens.rs`). But
    // when the sub-faces fail to tile the face and the wire builder also
    // discarded a loop while splitting it, a region of the face is gone from
    // the partition. Assembly can then close the shell by dropping the open
    // fragment the lost region leaves and return a valid solid with the
    // wrong material (remus#2035: a groove across a turned blind bore lost
    // the bore's upper hole on the groove wall and refilled the bore).
    // Report it to the operation's gate.
    if !spur
        && !left_out
        && discarded_loops
        && matches!(rescued, chart_arrangement::ChartSplit::Unsupported)
        && matches!(surface, FaceSurface::Cylinder(_))
    {
        log::debug!("split_face_2d: face {face_id:?} failed partition has no chart rescue");
        crate::gfa::note_unrescued_partition();
    }
    // A cone lateral the established splitter returned nothing for, while a
    // section not proved clear of it divides it and the wire builder threw a
    // loop away, has no partition at all: the caller would keep the whole
    // lateral and classify it by one point. A tilted plane cutting a closed
    // ellipse round a pointed cone's apex lost both regions this way, and
    // an intersection with a box holding all but the tip came back as the
    // whole cone. Report it to the operation's gate. (The established
    // result a cone keeps unreported above is a partition with pieces.)
    // Only a section across the cone's parallels counts: a circle about the
    // axis (a ball resting in the cone, touching it along a parallel) is the
    // contact the whole lateral is rightly kept for.
    if !spur
        && parts.is_empty()
        && discarded_loops
        && !matches!(rescued, chart_arrangement::ChartSplit::Certified(_))
        && let FaceSurface::Cone(cone) = &surface
        && sections
            .iter()
            .any(|section| !is_cone_parallel(cone, &section.curve_3d, tol.linear))
    {
        log::debug!("split_face_2d: cone face {face_id:?} has no partition for its sections");
        crate::gfa::note_unrescued_partition();
    }
    // A cone lateral whose parts leave out a section across its parallels
    // has lost the region that section bounds just the same: a box whose
    // side plane splits the lateral, while its tilted top cuts a closed
    // ellipse round the apex, kept the tip in the intersection and was
    // accepted as exact. Report it too. A section along a parallel divides
    // nothing, as above, and does not count.
    if !spur
        && left_out
        && !parts.is_empty()
        && let FaceSurface::Cone(cone) = &surface
        && dividing.iter().any(|&section| {
            !is_cone_parallel(cone, &section.curve_3d, tol.linear)
                && sections_left_out(std::iter::once(section), &parts, tol.linear)
        })
    {
        log::debug!("split_face_2d: cone face {face_id:?} partition leaves out a section");
        crate::gfa::note_unrescued_partition();
    }
    Ok(parts)
}

/// An empty split means the caller keeps the original face. Compare
/// against its actual wires too: a section retracing a spline trim is
/// already carried, even when no new part was emitted.
fn bicubic_sections_left_out(
    sections: &[SectionEdge],
    parts: &[SplitSubFace],
    tol: f64,
    unsplit: impl FnOnce() -> Result<Vec<SplitSubFace>, AlgoError>,
) -> Result<bool, AlgoError> {
    let whole;
    let checked = if parts.is_empty() {
        whole = unsplit()?;
        &whole[..]
    } else {
        parts
    };
    Ok(sections
        .iter()
        .any(|s| bicubic_section_left_out(s, checked, tol)))
}

/// A corner section can leave a face and return between any two samples.
/// Compare the stored carrier and its full interval instead. A retained
/// spline may have been split into multiple trims in either direction.
/// For a line, the tolerance tube around the finite segment is convex:
/// it contains the entire positive-weight spline if it contains its net.
/// Decline different curve representations for which neither proof holds.
fn bicubic_section_left_out(section: &SectionEdge, parts: &[SplitSubFace], tol: f64) -> bool {
    let EdgeCurve::NurbsCurve(curve) = &section.curve_3d else {
        return false;
    };
    // Never reconstruct a short or closed spline's interval from
    // endpoints: they need not distinguish its parameter branches.
    let Some((a, b)) = section.trim else {
        return true;
    };
    let (lo, hi) = (a.min(b), a.max(b));
    if lo >= hi || !lo.is_finite() || !hi.is_finite() {
        return true;
    }
    let mut spans = Vec::new();
    let mut lines = Vec::new();
    for part in parts {
        for wire in std::iter::once(&part.outer_wire).chain(&part.inner_wires) {
            for edge in wire {
                if let EdgeCurve::NurbsCurve(retained) = &edge.curve_3d {
                    if retained == curve
                        && let Some((u, v)) = edge.trim
                        && u.is_finite()
                        && v.is_finite()
                    {
                        spans.push((u.min(v), u.max(v)));
                    }
                } else if matches!(edge.curve_3d, EdgeCurve::Line) {
                    lines.push((edge.start_3d, edge.end_3d));
                }
            }
        }
    }
    !interval_covered(&mut spans, lo, hi) && !spline_on_lines(curve, lo, hi, &lines, tol)
}

/// No parameter slack: a gap of even one ulp may hide a whole knot span.
fn interval_covered(spans: &mut [(f64, f64)], mut end: f64, goal: f64) -> bool {
    spans.compact_sort_by(|x, y| x.0.total_cmp(&y.0));
    for &(start, stop) in spans.iter() {
        if start > end {
            break;
        }
        end = end.max(stop);
    }
    end >= goal
}

/// Trim before reading the hull: a remote span can leave the rim. A
/// knot split can snap to a nearby knot. A larger hull still bounds
/// the entire requested trim, but a shorter one could omit a bow.
fn spline_on_lines(
    curve: &remus_math::nurbs::NurbsCurve,
    lo: f64,
    hi: f64,
    lines: &[(Point3, Point3)],
    tol: f64,
) -> bool {
    use remus_math::nurbs::knot_ops::curve_split;
    if lines.is_empty() || curve.validate_weights().is_err() {
        return false;
    }
    let mut span = curve.clone();
    if hi < span.domain().1 {
        let Ok((left, _)) = curve_split(&span, hi) else {
            return false;
        };
        span = left;
    }
    if lo > span.domain().0 {
        let Ok((_, right)) = curve_split(&span, lo) else {
            return false;
        };
        span = right;
    }
    let (start, stop) = span.domain();
    if !(start <= lo && hi <= stop) {
        return false;
    }
    let net = span.control_points();
    if lines
        .iter()
        .any(|&(a, b)| net.iter().all(|&p| segment_distance_3d(p, a, b) <= tol))
    {
        return true;
    }
    // A split rim must cover the entire hull along one world coordinate
    // without gaps. At the same coordinate each control and each line
    // endpoint must stay within half a tolerance of the chord's line;
    // convexity then bounds their separation by one tolerance.
    let origin = net[0];
    let d = net[net.len() - 1] - origin;
    let k = (0..3)
        .max_by(|&i, &j| d.0[i].abs().total_cmp(&d.0[j].abs()))
        .unwrap_or(0);
    if d.0[k] == 0.0 {
        return false;
    }
    let near = |p: Point3| {
        let v = p - origin;
        (v - d * (v.0[k] / d.0[k])).length() <= 0.5 * tol
    };
    let (mut min, mut max) = (origin.0[k], origin.0[k]);
    for &p in net {
        if !near(p) {
            return false;
        }
        min = min.min(p.0[k]);
        max = max.max(p.0[k]);
    }
    let mut spans = Vec::new();
    for &(a, b) in lines {
        if near(a) && near(b) {
            spans.push((a.0[k].min(b.0[k]), a.0[k].max(b.0[k])));
        }
    }
    interval_covered(&mut spans, min, max)
}

/// Traversal samples of one sub-face wire edge.
fn wire_edge_samples(e: &OrientedPCurveEdge, n: usize) -> Vec<Point3> {
    if matches!(e.curve_3d, EdgeCurve::Line) {
        return vec![e.start_3d, e.end_3d];
    }
    let (ns, ne) = if e.forward {
        (e.start_3d, e.end_3d)
    } else {
        (e.end_3d, e.start_3d)
    };
    let (a, b) = e
        .trim
        .unwrap_or_else(|| e.curve_3d.reconstruct_domain_from_endpoints(ns, ne));
    let (from, to) = if e.forward { (a, b) } else { (b, a) };
    (0..=n)
        .map(|k| {
            #[allow(clippy::cast_precision_loss)]
            let f = k as f64 / n as f64;
            e.curve_3d
                .evaluate_with_endpoints(from + (to - from) * f, ns, ne)
        })
        .collect()
}

/// An interior point of a cone sub-face that surrounds its carrier's apex:
/// the only boundary edges reaching the apex are one ruling, run out to the
/// apex and back (the seam of a pointed cone cut off by a loop that winds
/// round the axis). The face then covers a whole punctured neighbourhood of
/// the apex, out to its nearest other boundary point, so the carrier point
/// halfway there (on any ruling) is inside it.
///
/// The chart polygon cannot say this: the apex is a whole line `v = 0` of the
/// `(u, v)` chart but one point of the wire, so the lifted loop closes across
/// the far end of the seam instead of along the apex, and its interior is
/// the band on the other side of the loop.
///
/// Only a cap whose rim is not wholly parallels (circles square to the axis,
/// centred on it) is read here: an oblique plane's conic or a marched
/// section. A cap rimmed by a parallel, the cut of an ordinary pointed cone
/// square to its axis, keeps the established chart reading.
///
/// `None` for any other sub-face.
fn cone_apex_cap_interior(sub_face: &SplitSubFace) -> Option<Point3> {
    /// Samples per curved boundary edge for the nearest boundary point.
    const SAMPLES: usize = 64;
    let FaceSurface::Cone(cone) = &sub_face.surface else {
        return None;
    };
    let apex = cone.apex();
    let reach = sub_face
        .outer_wire
        .iter()
        .flat_map(|e| [e.start_3d, e.end_3d])
        .map(|p| (p - apex).length())
        .fold(0.0_f64, f64::max);
    // The linear tolerance, the rounding of a large cone's size, or the
    // rounding of the apex's own coordinates where the part lies far out.
    let placement = (apex - Point3::new(0.0, 0.0, 0.0)).length();
    let near = 1e-7_f64
        .max(1e-9 * reach)
        .max(64.0 * f64::EPSILON * placement);
    let at_apex = |p: Point3| (p - apex).length() <= near;
    let axis = cone.axis();
    let off_axis = |p: Point3| {
        let d = p - apex;
        (d - axis * d.dot(axis)).length()
    };
    let parallel = |e: &OrientedPCurveEdge| match &e.curve_3d {
        EdgeCurve::Circle(circle) => {
            off_axis(circle.center()) <= near
                && circle.normal().cross(axis).length() * circle.radius() <= near
        }
        EdgeCurve::Line
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => false,
    };
    // The edges meeting the apex: exactly one ruling, out and back.
    let touching: Vec<&OrientedPCurveEdge> = sub_face
        .outer_wire
        .iter()
        .chain(sub_face.inner_wires.iter().flatten())
        .filter(|e| at_apex(e.start_3d) || at_apex(e.end_3d))
        .collect();
    let [out, back] = touching.as_slice() else {
        return None;
    };
    let foot = |e: &OrientedPCurveEdge| {
        if at_apex(e.start_3d) {
            e.end_3d
        } else {
            e.start_3d
        }
    };
    let (foot_out, foot_back) = (foot(out), foot(back));
    // One runs into the apex and the other out of it, from one foot.
    if !matches!(out.curve_3d, EdgeCurve::Line)
        || !matches!(back.curve_3d, EdgeCurve::Line)
        || at_apex(out.end_3d) == at_apex(back.end_3d)
        || at_apex(foot_out)
        || (foot_out - foot_back).length() > near
    {
        return None;
    }
    let rim = || {
        sub_face
            .outer_wire
            .iter()
            .chain(sub_face.inner_wires.iter().flatten())
            .filter(|e| !std::ptr::eq(*e, *out) && !std::ptr::eq(*e, *back))
    };
    if rim().all(parallel) {
        return None;
    }
    // Nearest boundary point other than the apex, as a parameter along the
    // rulings: every boundary sample's `v` has the seam foot's sign.
    let (u_seam, v_foot) = cone.project_point(foot_out);
    let mut v_near = v_foot.abs();
    for e in rim() {
        for p in wire_edge_samples(e, SAMPLES) {
            let (_, v) = cone.project_point(p);
            if v * v_foot <= 0.0 {
                return None;
            }
            v_near = v_near.min(v.abs());
        }
    }
    // A quarter turn off the seam: `evaluate` places a negative `v` half a
    // turn round, which stays off the seam too.
    Some(cone.evaluate(
        u_seam + std::f64::consts::FRAC_PI_2,
        0.5 * v_near * v_foot.signum(),
    ))
}

/// Retry the established split of a planar face whose first result failed
/// [`established_partition_holds`], with the DCEL trace allowed to replace a
/// greedy result that left a spur or a line slit whatever the number of
/// sections (the established path admits it for one section only). The retry
/// starts from the split registry as it stood before the first attempt
/// (`before`), and its result is kept only when it is a partition. When it is
/// not, the registry is left as the first attempt left it and `None` is
/// returned, so the caller goes on exactly as before.
#[allow(clippy::too_many_arguments)]
fn retry_planar_partition(
    topo: &Topology,
    face_id: FaceId,
    sections: &[SectionEdge],
    before: Option<DetHashMap<usize, Vec<Point3>>>,
    rank: Rank,
    tol: &remus_math::tolerance::Tolerance,
    frame: Option<&PlaneFrame>,
    info: Option<&SurfaceInfo>,
    edge_images: &DetHashMap<remus_topology::edge::EdgeId, Vec<remus_topology::edge::EdgeId>>,
    context: &OperationContext,
    mut split_registry: Option<&mut DetHashMap<usize, Vec<Point3>>>,
) -> Option<Vec<SplitSubFace>> {
    let after = split_registry.as_deref().cloned();
    if let (Some(registry), Some(before)) = (split_registry.as_deref_mut(), before) {
        *registry = before;
    }
    DCEL_ON_SPURS.set(true);
    let parts = split_face_2d_established(
        topo,
        face_id,
        sections,
        rank,
        tol,
        frame,
        info,
        edge_images,
        context,
        split_registry.as_deref_mut(),
    );
    DCEL_ON_SPURS.set(false);
    // A retry that errs is a retry that failed: the caller's first result
    // stands, as it did before the retry existed.
    if let Ok(mut parts) = parts {
        outline_touch::join_touching_rims(topo, face_id, &mut parts, sections, tol.linear);
        if established_partition_holds(topo, face_id, sections, &parts, tol.linear) {
            log::debug!("split_face_2d: face {face_id:?} partitioned by the DCEL trace on retry");
            return Some(parts);
        }
    }
    if let (Some(registry), Some(after)) = (split_registry, after) {
        *registry = after;
    }
    None
}

/// Whether `parts`, an established split of the planar face `face_id` by
/// `sections`, is a partition of it: no out-and-back spur, no dividing
/// section left out, and the parts tile the face (the checks
/// [`split_face_2d`] puts its first result to).
fn established_partition_holds(
    topo: &Topology,
    face_id: FaceId,
    sections: &[SectionEdge],
    parts: &[SplitSubFace],
    tol: f64,
) -> bool {
    if subfaces_have_out_and_back(parts, tol) {
        return false;
    }
    let dividing: Vec<&SectionEdge> = sections
        .iter()
        .filter(|s| {
            !section_clear_of_face(topo, face_id, s, tol)
                && !section_on_face_boundary(topo, face_id, s, tol)
        })
        .collect();
    if dividing.is_empty() {
        return parts.is_empty();
    }
    !parts.is_empty()
        && !sections_left_out(dividing.iter().copied(), parts, tol)
        && partition_tiles_face(topo, face_id, parts)
}

/// Some sub-face traverses one edge both ways, within one wire or across
/// its wires.
///
/// Across wires it is an edge of the outline run back in a hole: the
/// sub-face's material lies on both sides of it, so the edge divides
/// nothing. The greedy walker leaves this when a section leaves a junction
/// on both sides of the travel: a pin circle split into halves where it
/// meets a straight section through its centre traced each half into the
/// other half's region, and the disc between them became a hole running
/// one half back (a pin whose axis lies in a slot's side plane, cut
/// through a block's bottom face).
fn subfaces_have_out_and_back(parts: &[SplitSubFace], tol: f64) -> bool {
    let q = 1.0 / tol.max(1e-9);
    #[allow(clippy::cast_possible_truncation)]
    let key = |p: Point3| {
        (
            (p.x() * q).round() as i64,
            (p.y() * q).round() as i64,
            (p.z() * q).round() as i64,
        )
    };
    let mid = |e: &OrientedPCurveEdge| {
        let s = wire_edge_samples(e, 2);
        if s.len() == 3 {
            s[1]
        } else {
            Point3::new(
                0.5 * (s[0].x() + s[1].x()),
                0.5 * (s[0].y() + s[1].y()),
                0.5 * (s[0].z() + s[1].z()),
            )
        }
    };
    parts.iter().any(|part| {
        let wires = || std::iter::once(&part.outer_wire).chain(part.inner_wires.iter());
        let seen: DetHashSet<_> = wires()
            .flatten()
            .map(|e| (key(e.start_3d), key(e.end_3d), key(mid(e))))
            .collect();
        wires().flatten().any(|e| {
            (e.start_3d - e.end_3d).length() > tol
                && seen.contains(&(key(e.end_3d), key(e.start_3d), key(mid(e))))
        })
    })
}

/// Some section is not followed by the partition's edges: the section was
/// left out of it.
///
/// A section is followed when each of its [`FOLLOW_SAMPLES`] interior
/// samples lies within `band` of a sub-face edge, plus that chord's own
/// sagitta for a curve (twice its midpoint's deviation from the chord). A
/// sample near a point of some edge proves nothing about the section: a
/// dropped closed section of a tilted cylinder crosses its lateral's seam,
/// and with the seam turned beside the sections' midpoints the midpoint
/// alone read the seam as the section (B265). So a sample that only a seam
/// (a line its wire runs up and back) follows counts only when the seam
/// follows every sample: the section is that seam.
///
/// Nor does a sample near some edge each time: eight holes along a dropped
/// dividing segment can each hold one of its samples within the band. So
/// the edges that carry the section must follow it as a chain: each pair of
/// consecutive points (its two ends and the samples between) is carried by
/// one edge, or by two edges that share a vertex. The single-midpoint test
/// the check began with (every chord a tenth of its length of slack) stays
/// a necessary condition.
///
/// Straight edges other than seams keep the slack of a tenth of their
/// length that the single-midpoint check was calibrated with, which lets a
/// section running beside a long edge read as carried
/// (`left_out_tests.rs`, ignored): holding them to the band sends the
/// established partition of a trimmed fillet in the hammer opening replay,
/// which omits a ruling section, to a re-partition that cannot certify it,
/// and refuses a result that passes that replay's checks.
fn sections_left_out<'s>(
    sections: impl IntoIterator<Item = &'s SectionEdge>,
    parts: &[SplitSubFace],
    tol: f64,
) -> bool {
    let band = (tol * 1e3).max(1e-5);
    let q = 1.0 / tol.max(1e-9);
    #[allow(clippy::cast_possible_truncation)]
    let key = |p: Point3| {
        (
            (p.x() * q).round() as i64,
            (p.y() * q).round() as i64,
            (p.z() * q).round() as i64,
        )
    };
    let mut edges: Vec<FollowEdge> = Vec::new();
    // Every edge's 64-sample polyline, for the single-midpoint test.
    let mut midpoint_polylines: Vec<Vec<Point3>> = Vec::new();
    for wire in parts
        .iter()
        .flat_map(|part| std::iter::once(&part.outer_wire).chain(part.inner_wires.iter()))
    {
        let lines: DetHashSet<_> = wire
            .iter()
            .filter(|e| matches!(e.curve_3d, EdgeCurve::Line))
            .map(|e| (key(e.start_3d), key(e.end_3d)))
            .collect();
        for e in wire {
            edges.push(if matches!(e.curve_3d, EdgeCurve::Line) {
                let seam = (e.start_3d - e.end_3d).length() > tol
                    && lines.contains(&(key(e.end_3d), key(e.start_3d)));
                let slack = if seam {
                    0.0
                } else {
                    0.1 * (e.end_3d - e.start_3d).length()
                };
                FollowEdge {
                    chords: vec![(e.start_3d, e.end_3d, slack)],
                    seam,
                    ends: [key(e.start_3d), key(e.end_3d)],
                }
            } else {
                let pts = wire_edge_samples(e, 128);
                let chords = (0..pts.len().saturating_sub(2))
                    .step_by(2)
                    .map(|k| {
                        let (a, m, b) = (pts[k], pts[k + 1], pts[k + 2]);
                        let mid = Point3::new(
                            0.5 * (a.x() + b.x()),
                            0.5 * (a.y() + b.y()),
                            0.5 * (a.z() + b.z()),
                        );
                        (a, b, 2.0 * (m - mid).length())
                    })
                    .collect();
                FollowEdge {
                    chords,
                    seam: false,
                    ends: [key(e.start_3d), key(e.end_3d)],
                }
            });
            midpoint_polylines.push(wire_edge_samples(e, 64));
        }
    }
    sections.into_iter().any(|s| {
        let (t0, t1) = s.domain();
        let at = |t: f64| s.curve_3d.evaluate_with_endpoints(t, s.start, s.end);
        // The single-midpoint test, as the check first read it.
        let mid = at(0.5 * (t0 + t1));
        if !midpoint_polylines.iter().any(|poly| {
            poly.windows(2).any(|w| {
                segment_distance_3d(mid, w[0], w[1]) <= band + (w[1] - w[0]).length() * 0.1
            })
        }) {
            return true;
        }
        let mut seam_only = false;
        let mut on_seam_everywhere = true;
        let mut previous: Option<Vec<usize>> = None;
        for k in 0..=FOLLOW_SAMPLES + 1 {
            #[allow(clippy::cast_precision_loss)]
            let f = k as f64 / (FOLLOW_SAMPLES + 1) as f64;
            let p = if k == 0 {
                s.start
            } else if k == FOLLOW_SAMPLES + 1 {
                s.end
            } else {
                at(t0 + (t1 - t0) * f)
            };
            let carriers: Vec<usize> = edges
                .iter()
                .enumerate()
                .filter(|(_, e)| {
                    e.chords
                        .iter()
                        .any(|&(a, b, slack)| segment_distance_3d(p, a, b) <= band + slack)
                })
                .map(|(i, _)| i)
                .collect();
            if carriers.is_empty() {
                return true;
            }
            if let Some(before) = &previous {
                let linked = before.iter().any(|&i| {
                    carriers.iter().any(|&j| {
                        i == j || edges[i].ends.iter().any(|end| edges[j].ends.contains(end))
                    })
                });
                if !linked {
                    return true;
                }
            }
            if k != 0 && k != FOLLOW_SAMPLES + 1 {
                let by_other = carriers.iter().any(|&i| !edges[i].seam);
                let by_seam = carriers.iter().any(|&i| edges[i].seam);
                seam_only |= !by_other;
                on_seam_everywhere &= by_seam;
            }
            previous = Some(carriers);
        }
        seam_only && !on_seam_everywhere
    })
}

/// Interior samples of a section that [`sections_left_out`] reads.
const FOLLOW_SAMPLES: usize = 8;

/// A sub-face edge as [`sections_left_out`] reads it: chords with the slack
/// each is allowed, and whether it is a seam.
struct FollowEdge {
    chords: Vec<(Point3, Point3, f64)>,
    seam: bool,
    /// Its two end vertices, quantized at the tolerance.
    ends: [(i64, i64, i64); 2],
}

/// Distance from `p` to the segment `ab`.
fn segment_distance_3d(p: Point3, a: Point3, b: Point3) -> f64 {
    let d = b - a;
    let len2 = d.length_squared();
    let t = if len2 > 0.0 {
        ((p - a).dot(d) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (a + d * t - p).length()
}

/// Conservative upper bound of `u · p` over a boundary edge's carrier: the
/// full circle for a circular arc (`c · u + r |u - n (n · u)|`), the end
/// points of a line, the control net of a positive-weight NURBS (whose curve
/// lies in the net's convex hull). `None` for any other curve, or a
/// non-finite bound.
fn edge_support(topo: &Topology, edge: remus_topology::edge::EdgeId, u: Vec3) -> Option<f64> {
    let edge = topo.edge(edge).ok()?;
    let dot = |p: Point3| u.dot(Vec3::new(p.x(), p.y(), p.z()));
    let bound = match edge.curve() {
        EdgeCurve::Line => {
            let a = topo.vertex(edge.start()).ok()?.point();
            let b = topo.vertex(edge.end()).ok()?.point();
            dot(a).max(dot(b))
        }
        EdgeCurve::Circle(c) => {
            let n = c.normal().normalize().ok()?;
            dot(c.center()) + c.radius().abs() * (u - n * n.dot(u)).length()
        }
        EdgeCurve::NurbsCurve(curve) => {
            curve.validate_weights().ok()?;
            curve
                .control_points()
                .iter()
                .map(|&p| dot(p))
                .fold(f64::NEG_INFINITY, f64::max)
        }
        EdgeCurve::Ellipse(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => return None,
    };
    bound.is_finite().then_some(bound)
}

/// Upper bound of `u · p` over every boundary edge of the face.
fn face_boundary_support(
    topo: &Topology,
    face: &remus_topology::face::Face,
    u: Vec3,
) -> Option<f64> {
    let mut sup = f64::NEG_INFINITY;
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oe in topo.wire(wire).ok()?.edges() {
            sup = sup.max(edge_support(topo, oe.edge(), u)?);
        }
    }
    sup.is_finite().then_some(sup)
}

/// Whether `section` lies on one of `face`'s own boundary edges, proven by
/// carrier identity and span containment, never by samples: a straight
/// section with both ends on a straight boundary edge (the segment is
/// convex), or a circular section on the same circle (center, axis and
/// radius within `tol`) whose whole arc lies within the boundary arc. Such a
/// section retraces the boundary and divides nothing. Other carriers never
/// qualify.
fn section_on_face_boundary(
    topo: &Topology,
    face_id: FaceId,
    section: &SectionEdge,
    tol: f64,
) -> bool {
    let Ok(face) = topo.face(face_id) else {
        return false;
    };
    std::iter::once(face.outer_wire())
        .chain(face.inner_wires().iter().copied())
        .filter_map(|wire| topo.wire(wire).ok())
        .flat_map(|wire| {
            wire.edges()
                .iter()
                .map(remus_topology::wire::OrientedEdge::edge)
                .collect::<Vec<_>>()
        })
        .any(|edge_id| {
            let Ok(edge) = topo.edge(edge_id) else {
                return false;
            };
            let (Ok(a), Ok(b)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                return false;
            };
            let (a, b) = (a.point(), b.point());
            match &section.curve_3d {
                EdgeCurve::Line => match edge.curve() {
                    EdgeCurve::Line => {
                        let d = b - a;
                        let len = d.length();
                        len > tol
                            && [section.start, section.end].iter().all(|&p| {
                                let s = (p - a).dot(d) / (len * len);
                                let slack = tol / len;
                                (-slack..=1.0 + slack).contains(&s)
                                    && (a + d * s - p).length() <= tol
                            })
                    }
                    EdgeCurve::Circle(_)
                    | EdgeCurve::Ellipse(_)
                    | EdgeCurve::NurbsCurve(_)
                    | EdgeCurve::Hyperbola(_)
                    | EdgeCurve::Parabola(_) => false,
                },
                EdgeCurve::Circle(on) => match edge.curve() {
                    EdgeCurve::Circle(rim) => {
                        circle_arc_within(on, section, rim, edge.strict_domain().ok(), tol)
                    }
                    EdgeCurve::Line
                    | EdgeCurve::Ellipse(_)
                    | EdgeCurve::NurbsCurve(_)
                    | EdgeCurve::Hyperbola(_)
                    | EdgeCurve::Parabola(_) => false,
                },
                // No exact identity proof for these carriers.
                EdgeCurve::Ellipse(_)
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => false,
            }
        })
}

/// Whether the arc `section` of circle `on` lies within the arc `domain` of
/// circle `rim`, which must be the same circle within `tol`.
fn circle_arc_within(
    on: &remus_math::curves::Circle3D,
    section: &SectionEdge,
    rim: &remus_math::curves::Circle3D,
    domain: Option<(f64, f64)>,
    tol: f64,
) -> bool {
    use std::f64::consts::TAU;
    let Some((d0, d1)) = domain else {
        return false;
    };
    let r = rim.radius();
    let (Ok(n_on), Ok(n_rim)) = (on.normal().normalize(), rim.normal().normalize()) else {
        return false;
    };
    let same = (on.center() - rim.center()).length() <= tol
        && (on.radius() - r).abs() <= tol
        && n_on.cross(n_rim).length() * r <= tol
        && [section.start, section.end]
            .iter()
            .all(|&p| ((p - rim.center()).length() - r).abs() <= tol);
    if !same || r <= tol {
        return false;
    }
    let (t0, t1) = section.domain();
    let sweep = (t1 - t0) * n_on.dot(n_rim).signum();
    if !sweep.is_finite() || sweep.abs() > TAU {
        return false;
    }
    let (lo, hi) = (d0.min(d1), d0.max(d1));
    let eps = tol / r;
    let start = lo + (rim.project(section.start) - lo).rem_euclid(TAU);
    // The start may also be named one period below (an arc ending at `lo`).
    [start, start - TAU].iter().any(|&a| {
        let (x, y) = (a.min(a + sweep), a.max(a + sweep));
        x >= lo - eps && y <= hi + eps
    })
}

/// Whether a section is certified to meet the face's closed region at most
/// within the tolerance band of its boundary, so it can divide no part of
/// it. Only a positive-weight NURBS section qualifies: its curve, over any
/// trim, lies in the convex hull of its control net, so a linear bound or a
/// convex containment shown for every control point holds for the curve.
///
/// Two certificates, both exact consequences of the hull property:
///
/// - Separation by a linear height `u · p` that has no critical point on
///   the carrier (any in-plane `u` on a plane, `±axis` on a cylinder or a
///   cone, whose only singular point, the apex, is a boundary vertex of any
///   face holding it): over the compact face its maximum is attained on the
///   boundary edges, so a
///   hull whose least height reaches the boundary's greatest height (less
///   the tolerance band) meets the face only within that band. The boundary
///   height is bounded above per edge ([`edge_support`]); seam lines only
///   enlarge the bound.
/// - On a plane, a hull inside the closed disc of a hole wire that is one
///   whole coplanar circle (less the band): the open hole holds no material.
///
/// Every other face, carrier or section declines (`false`), which keeps the
/// section in the left-out check.
fn section_clear_of_face(
    topo: &Topology,
    face_id: FaceId,
    section: &SectionEdge,
    tol: f64,
) -> bool {
    let EdgeCurve::NurbsCurve(curve) = &section.curve_3d else {
        return false;
    };
    if curve.validate_weights().is_err() {
        return false;
    }
    let net = curve.control_points();
    if net.is_empty()
        || !net
            .iter()
            .all(|p| p.x().is_finite() && p.y().is_finite() && p.z().is_finite())
    {
        return false;
    }
    let Ok(face) = topo.face(face_id) else {
        return false;
    };
    let band = tol.max(0.0);
    let separated = |u: Vec3| {
        let least = net
            .iter()
            .map(|&p| u.dot(Vec3::new(p.x(), p.y(), p.z())))
            .fold(f64::INFINITY, f64::min);
        face_boundary_support(topo, face, u).is_some_and(|sup| least >= sup - band)
    };
    match face.surface() {
        FaceSurface::Cylinder(cylinder) => {
            let Ok(axis) = cylinder.axis().normalize() else {
                return false;
            };
            separated(axis) || separated(-axis)
        }
        FaceSurface::Cone(cone) => {
            let Ok(axis) = cone.axis().normalize() else {
                return false;
            };
            separated(axis) || separated(-axis)
        }
        FaceSurface::Plane { normal, .. } => {
            let Ok(n) = normal.normalize() else {
                return false;
            };
            #[allow(clippy::cast_precision_loss)]
            let count = net.len() as f64;
            let centroid = net.iter().fold(Vec3::new(0.0, 0.0, 0.0), |acc, p| {
                acc + Vec3::new(p.x(), p.y(), p.z()) * count.recip()
            });
            // Hole discs: one whole circle, coplanar with the face.
            let in_hole = face.inner_wires().iter().any(|&wire| {
                let Ok(wire) = topo.wire(wire) else {
                    return false;
                };
                let [oe] = wire.edges() else {
                    return false;
                };
                let Ok(edge) = topo.edge(oe.edge()) else {
                    return false;
                };
                let EdgeCurve::Circle(circle) = edge.curve() else {
                    return false;
                };
                let Ok(cn) = circle.normal().normalize() else {
                    return false;
                };
                if edge.start() != edge.end()
                    || edge.strict_domain().is_err()
                    || n.cross(cn).length() > 1e-12
                {
                    return false;
                }
                let c = circle.center();
                net.iter().all(|&p| {
                    let r = p - c;
                    (r - n * n.dot(r)).length() <= circle.radius() + band
                })
            });
            if in_hole {
                return true;
            }
            // Separating height: from the outer wire's centre towards the
            // net, in the plane.
            let Ok(outer) = topo.wire(face.outer_wire()) else {
                return false;
            };
            let mut anchor = Vec3::new(0.0, 0.0, 0.0);
            let mut points = 0.0_f64;
            for oe in outer.edges() {
                let Ok(edge) = topo.edge(oe.edge()) else {
                    return false;
                };
                let p = match edge.curve() {
                    EdgeCurve::Circle(c) => c.center(),
                    EdgeCurve::Line
                    | EdgeCurve::NurbsCurve(_)
                    | EdgeCurve::Ellipse(_)
                    | EdgeCurve::Hyperbola(_)
                    | EdgeCurve::Parabola(_) => match topo.vertex(edge.start()) {
                        Ok(v) => v.point(),
                        Err(_) => return false,
                    },
                };
                anchor += Vec3::new(p.x(), p.y(), p.z());
                points += 1.0;
            }
            if points == 0.0 {
                return false;
            }
            let d = centroid - anchor * points.recip();
            let Ok(u) = (d - n * n.dot(d)).normalize() else {
                return false;
            };
            // Normal-dominated helper nets can leave only projection
            // roundoff: that direction cannot bound an in-plane distance
            // with the declared linear tolerance. Genuine planar sections
            // have in-plane nets and a tangent direction of unit length.
            let in_plane = (u - n * n.dot(u)).length();
            if !in_plane.is_finite() || in_plane < 0.5 {
                return false;
            }
            separated(u)
        }
        FaceSurface::Nurbs(_) | FaceSurface::Sphere(_) | FaceSurface::Torus(_) => false,
    }
}

/// Whether the sub-faces' chart areas add up to the face's, and no sub-face
/// boundary crosses itself: a partition closed along the wrong arc, missing
/// a piece, or run across a seam it was not cut at fails. Planar faces are
/// measured in their frame, cylinder and cone laterals in the lifted
/// `(u, v)` chart; other faces are not measured (`true`).
///
/// Every wire is sampled as chords with their midpoints, and the comparison
/// allows each chord an area slack of two thirds of its length times its
/// midpoint's deviation ([`chord_bulge_area_estimate`]), so faces dominated
/// by curved rims (a thin annulus) compare as tightly as straight ones.
///
/// This is an estimate, not a bound: it is exact for a parabolic bulge (a
/// circle arc to leading order), but a skewed bulge holds more area than its
/// midpoint shows (`h·s³(1 − s)` over a unit chord encloses `h/20` against
/// an estimate of `h/24`), and nothing between samples is seen at all. The
/// check only decides whether to try the certified re-partition: a false
/// mismatch costs a rescue attempt, which either certifies or keeps this
/// result and reports it (`SectionDropScope::uncertified_rescues`); a passing
/// check certifies nothing about the established result.
#[allow(clippy::too_many_lines)]
fn partition_tiles_face(topo: &Topology, face_id: FaceId, parts: &[SplitSubFace]) -> bool {
    /// Chords per curved edge.
    const CHORDS: usize = 64;
    let Ok(face) = topo.face(face_id) else {
        return true;
    };
    let surface = face.surface().clone();
    let carrier = match &surface {
        FaceSurface::Cylinder(_) | FaceSurface::Cone(_) => {
            crate::periodic_chart::ChartCarrier::of(&surface)
        }
        FaceSurface::Plane { .. } => None,
        FaceSurface::Nurbs(_) | FaceSurface::Sphere(_) | FaceSurface::Torus(_) => return true,
    };
    let frame = match &surface {
        FaceSurface::Plane { normal, d } => Some(PlaneFrame::from_normal_and_point(
            *normal,
            Point3::new(normal.x() * d, normal.y() * d, normal.z() * d),
        )),
        FaceSurface::Nurbs(_)
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => None,
    };
    // A closed wire given as dense traversal samples (chord ends at even
    // indices, chord midpoints at odd ones), lifted into the chart; `None`
    // when its lift does not close.
    let lift = |pts: &[Point3]| -> Option<Vec<Point2>> {
        let poly: Vec<Point2> = if let Some(frame) = &frame {
            pts.iter().map(|&p| frame.project(p)).collect()
        } else {
            let carrier = carrier.as_ref()?;
            let (u, v) = carrier.project(*pts.first()?);
            crate::periodic_chart::lift_continuous(carrier, pts, Point2::new(u, v))
        };
        let (first, last) = (poly.first()?, poly.last()?);
        ((*first - *last).length() <= 1e-6).then_some(poly)
    };
    // Chord polygon, its signed area and the bound on its area error.
    let measure = |dense: &[Point2]| -> (Vec<Point2>, f64, f64) {
        let chords: Vec<Point2> = dense.iter().step_by(2).copied().collect();
        let mut slack = 0.0;
        for k in (0..dense.len().saturating_sub(2)).step_by(2) {
            slack += chord_bulge_area_estimate(dense[k], dense[k + 1], dense[k + 2]);
        }
        let area = signed_area_2d(&chords);
        (chords, area, slack)
    };
    // Dense samples of a sub-face wire: each curved edge as `CHORDS` chords
    // with midpoints; a line as one chord.
    let dense_wire = |wire: &[OrientedPCurveEdge]| -> Vec<Point3> {
        let mut pts = Vec::new();
        for e in wire {
            let n = if matches!(e.curve_3d, EdgeCurve::Line) {
                2
            } else {
                2 * CHORDS
            };
            let s = wire_edge_samples(e, n);
            let s = if s.len() == 2 {
                vec![
                    s[0],
                    Point3::new(
                        0.5 * (s[0].x() + s[1].x()),
                        0.5 * (s[0].y() + s[1].y()),
                        0.5 * (s[0].z() + s[1].z()),
                    ),
                    s[1],
                ]
            } else {
                s
            };
            pts.extend_from_slice(&s[..s.len() - 1]);
        }
        if let Some(first) = pts.first().copied() {
            pts.push(first);
        }
        pts
    };
    // Outer minus holes, by magnitude: established planar sub-faces are
    // oriented later (`orient_planar_outer_wire`), so only their sizes are
    // compared.
    let mut parent = 0.0;
    let mut slack = 0.0;
    for (wi, wid) in std::iter::once(face.outer_wire())
        .chain(face.inner_wires().iter().copied())
        .enumerate()
    {
        let Ok(wire) = topo.wire(wid) else {
            return true;
        };
        let mut pts = Vec::new();
        for oe in wire.edges() {
            let Ok(edge) = topo.edge(oe.edge()) else {
                return true;
            };
            let (Ok(sv), Ok(ev)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                return true;
            };
            let (ns, ne) = (sv.point(), ev.point());
            let (d0, d1) = if matches!(edge.curve(), EdgeCurve::Line) {
                (0.0, 1.0)
            } else {
                match edge.strict_domain() {
                    Ok(d) => d,
                    Err(_) => return true,
                }
            };
            let (a, b) = if oe.is_forward() { (d0, d1) } else { (d1, d0) };
            let n = if matches!(edge.curve(), EdgeCurve::Line) {
                2
            } else {
                2 * CHORDS
            };
            for k in 0..n {
                #[allow(clippy::cast_precision_loss)]
                let f = k as f64 / n as f64;
                pts.push(
                    edge.curve()
                        .evaluate_with_endpoints(a + (b - a) * f, ns, ne),
                );
            }
        }
        if let Some(first) = pts.first().copied() {
            pts.push(first);
        }
        let Some(dense) = lift(&pts) else {
            return true;
        };
        let (_, a, e) = measure(&dense);
        parent += if wi == 0 { a.abs() } else { -a.abs() };
        slack += e;
    }
    let mut total = 0.0;
    for part in parts {
        for (wi, wire) in std::iter::once(&part.outer_wire)
            .chain(part.inner_wires.iter())
            .enumerate()
        {
            let Some(dense) = lift(&dense_wire(wire)) else {
                log::trace!(
                    "partition_tiles_face: face {face_id:?} sub-face wire {wi} lift does not close"
                );
                return false;
            };
            let (chords, a, e) = measure(&dense);
            // A sub-face boundary loop that crosses itself in the chart (a
            // section running across the lateral's seam edge it was not cut
            // at) bounds no region, whatever its signed area adds up to.
            // Loops are lifted independently, so only each loop against
            // itself is read: a closed hole loop may legitimately straddle
            // the seam.
            if loops_cross(std::slice::from_ref(&chords)) {
                log::trace!(
                    "partition_tiles_face: face {face_id:?} sub-face boundary crosses itself"
                );
                return false;
            }
            total += if wi == 0 { a.abs() } else { -a.abs() };
            slack += e;
        }
    }
    log::trace!("partition_tiles_face: face {face_id:?} parts {total} face {parent} slack {slack}");
    (total - parent).abs() <= slack + 1e-9 * parent.abs().max(1.0)
}

/// The area between a chord `ab` and the curve through its midpoint sample
/// `m`, estimated as for a parabola: two thirds of the chord times the
/// midpoint's deviation. Exact for a parabolic bulge; an underestimate for a
/// skewed one (see [`partition_tiles_face`]), so never a bound.
fn chord_bulge_area_estimate(a: Point2, m: Point2, b: Point2) -> f64 {
    let chord = b - a;
    let deviation = (m - (a + chord * 0.5)).length();
    2.0 / 3.0 * chord.length() * deviation
}

#[cfg(test)]
mod chord_bulge_tests {
    use super::*;

    /// Area between the unit chord and `y = f(x)`, by fine quadrature.
    fn area(f: impl Fn(f64) -> f64) -> f64 {
        let n = 100_000;
        (0..n)
            .map(|k| f((f64::from(k) + 0.5) / f64::from(n)) / f64::from(n))
            .sum()
    }

    #[test]
    fn the_bulge_estimate_is_exact_for_a_parabola_and_low_for_a_skew_bulge() {
        let est = |f: &dyn Fn(f64) -> f64| {
            chord_bulge_area_estimate(
                Point2::new(0.0, 0.0),
                Point2::new(0.5, f(0.5)),
                Point2::new(1.0, 0.0),
            )
        };
        let h = 1e-2;
        let parabola = |x: f64| 4.0 * h * x * (1.0 - x);
        assert!((est(&parabola) - area(parabola)).abs() < 1e-9);
        // h·s³(1 − s): the true area h/20 exceeds the estimate h/24, so the
        // slack is not an upper bound (the documented contract).
        let skew = |x: f64| h * x.powi(3) * (1.0 - x);
        assert!((area(skew) - h / 20.0).abs() < 1e-9);
        assert!((est(&skew) - h / 24.0).abs() < 1e-12);
        assert!(est(&skew) < area(skew));
    }
}

/// Whether closed chart polylines cross each other or themselves away from
/// shared vertices (a proper crossing of two non-adjacent segments).
///
/// Sort-and-sweep along `x`: each segment is tested only against the
/// segments whose `x` range overlaps its own.
fn loops_cross(loops: &[Vec<Point2>]) -> bool {
    let orient = |p: Point2, q: Point2, r: Point2| {
        (q.x() - p.x()) * (r.y() - p.y()) - (q.y() - p.y()) * (r.x() - p.x())
    };
    // (x_min, x_max, loop, segment, a, b)
    let mut segs: Vec<(f64, f64, usize, usize, Point2, Point2)> = loops
        .iter()
        .enumerate()
        .flat_map(|(li, poly)| {
            poly.windows(2).enumerate().map(move |(si, w)| {
                (
                    w[0].x().min(w[1].x()),
                    w[0].x().max(w[1].x()),
                    li,
                    si,
                    w[0],
                    w[1],
                )
            })
        })
        .collect();
    segs.compact_sort_by(|p, q| p.0.total_cmp(&q.0));
    let n_of = |li: usize| loops[li].len().saturating_sub(1);
    for i in 0..segs.len() {
        let (_, x_hi, li, si, a, b) = segs[i];
        let (ay0, ay1) = (a.y().min(b.y()), a.y().max(b.y()));
        for &(x_lo_j, _, lj, sj, c, d) in &segs[i + 1..] {
            if x_lo_j > x_hi {
                break;
            }
            if li == lj {
                let n = n_of(li);
                if si.abs_diff(sj) <= 1 || si.abs_diff(sj) + 1 == n {
                    continue;
                }
            }
            if c.y().max(d.y()) < ay0 || c.y().min(d.y()) > ay1 {
                continue;
            }
            let (o1, o2) = (orient(a, b, c), orient(a, b, d));
            let (o3, o4) = (orient(c, d, a), orient(c, d, b));
            if o1 * o2 < 0.0 && o3 * o4 < 0.0 {
                return true;
            }
        }
    }
    false
}

/// Whether `curve` runs along one of `cone`'s parallels: a circle centred
/// on the axis in a plane square to it, or a positive-weight NURBS whose
/// control points (and so, by the hull property, the whole curve) lie
/// within `linear` of one height along the axis.
fn is_cone_parallel(
    cone: &remus_math::surfaces::ConicalSurface,
    curve: &EdgeCurve,
    linear: f64,
) -> bool {
    let axis = cone.axis();
    match curve {
        EdgeCurve::Circle(circle) => {
            let offset = circle.center() - cone.apex();
            let off_axis = offset - axis * offset.dot(axis);
            let tilt = circle.normal().cross(axis).length() * circle.radius();
            off_axis.length() <= linear && tilt <= linear
        }
        EdgeCurve::NurbsCurve(nurbs) => {
            if !nurbs.weights().iter().all(|w| w.is_finite() && *w > 0.0) {
                return false;
            }
            let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
            for point in nurbs.control_points() {
                let height = (*point - cone.apex()).dot(axis);
                low = low.min(height);
                high = high.max(height);
            }
            high - low <= linear
        }
        EdgeCurve::Line
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => false,
    }
}

#[allow(clippy::too_many_arguments)]
fn split_face_2d_established(
    topo: &Topology,
    face_id: FaceId,
    sections: &[SectionEdge],
    rank: Rank,
    tol: &remus_math::tolerance::Tolerance,
    frame: Option<&PlaneFrame>,
    info: Option<&SurfaceInfo>,
    edge_images: &DetHashMap<remus_topology::edge::EdgeId, Vec<remus_topology::edge::EdgeId>>,
    context: &OperationContext,
    split_registry: Option<&mut remus_math::det_hash::DetHashMap<usize, Vec<Point3>>>,
) -> Result<Vec<SplitSubFace>, AlgoError> {
    let run_impl = move |secs: &[SectionEdge]| {
        split_face_2d_impl(
            topo,
            face_id,
            secs,
            rank,
            tol,
            frame,
            info,
            edge_images,
            context,
            split_registry,
        )
    };

    // Cheap gate for the common case: no closed-circle section, nothing to
    // salvage — skip all frame and polygon work below.
    let any_closed_circle = sections.iter().any(|s| {
        (s.start - s.end).length() < tol.linear && matches!(s.curve_3d, EdgeCurve::Circle(_))
    });
    if !any_closed_circle {
        return run_impl(sections);
    }

    // Salvage applies only to plane faces (curved faces route closed circles
    // through their own band/internal-loop paths).
    let Ok(face) = topo.face(face_id) else {
        return run_impl(sections);
    };
    let surface = face.surface().clone();
    if !matches!(surface, FaceSurface::Plane { .. }) {
        return run_impl(sections);
    }

    // Build the face's outer polygon in UV so a *genuine* cap circle (a full
    // closed circle strictly interior to the face — a drilled hole rim) can be
    // told apart from the zero-span arc remnants that the FF/pave machinery
    // leaves at faceted-corner junctions (those sit ON the boundary, share a
    // point with an open arc section, and their "circle" is the corner cylinder
    // tangent to the face outline). Only genuine caps are peeled off; everything
    // else stays in `sections` and reaches the impl unchanged.
    // The frame must be built from the same points the impl uses, so the
    // sub-face UVs and the projected circle centres agree; the containment
    // polygon must follow wire traversal order (see
    // [`collect_wire_points_oriented`]).
    let frame_pts = collect_wire_points(topo, face.outer_wire());
    let owned_frame;
    let cap_frame = if let Some(f) = frame {
        f
    } else {
        let normal = extract_plane_normal(&surface);
        owned_frame = PlaneFrame::from_plane_face(normal, &frame_pts);
        &owned_frame
    };
    let outer_poly: Vec<Point2> = collect_wire_points_oriented(topo, face.outer_wire())
        .iter()
        .map(|&p| cap_frame.project(p))
        .collect();

    let mut cap_sections: Vec<SectionEdge> = Vec::new();
    let mut cap_centers: Vec<Point3> = Vec::new();
    let mut rest_sections: Vec<SectionEdge> = Vec::new();
    for s in sections {
        let cap_center = if (s.start - s.end).length() < tol.linear
            && outer_poly.len() >= 3
            && let EdgeCurve::Circle(circle) = &s.curve_3d
        {
            let center_uv = cap_frame.project(circle.center());
            (super::classify_2d::point_in_polygon_2d(center_uv, &outer_poly)
                && super::classify_2d::distance_to_polygon_boundary(center_uv, &outer_poly)
                    > circle.radius() * CAP_INTERIORITY_MARGIN)
                .then(|| circle.center())
        } else {
            None
        };
        match cap_center {
            Some(c) => {
                cap_sections.push(s.clone());
                cap_centers.push(c);
            }
            None => rest_sections.push(s.clone()),
        }
    }

    // Engage only where the impl would silently drop cap circles: at least one
    // genuine cap circle AND not the single-closed fast path (exactly one
    // section, that one circle) which the impl already handles correctly.
    if cap_sections.is_empty() || (cap_sections.len() == 1 && sections.len() == 1) {
        return run_impl(sections);
    }

    // The impl ignores closed circles on plane faces outside its single-closed
    // fast path, so withholding the caps does not change how the remaining
    // sections split.
    let base = run_impl(&rest_sections)?;

    distribute_cap_circles(
        topo,
        face_id,
        base,
        &cap_sections,
        &cap_centers,
        rank,
        frame,
        tol.linear,
    )
}

/// Slack on the cap-circle interiority test. A genuine drilled hole's centre
/// clears the face outline by more than its radius, while a corner cylinder's
/// section circle is exactly tangent (centre exactly one radius out); the 5%
/// margin keeps float noise on such a tangent circle from reading as interior.
const CAP_INTERIORITY_MARGIN: f64 = 1.05;

/// Wire points in TRAVERSAL order, honouring each oriented edge's direction.
///
/// [`collect_wire_points`] pushes every edge's stored `start()` and ignores the
/// orientation flag, so a wire carrying reversed edges comes back scrambled.
/// Containment tests need the traversal-ordered outline, so they use this.
fn collect_wire_points_oriented(
    topo: &Topology,
    wire_id: remus_topology::wire::WireId,
) -> Vec<Point3> {
    let Ok(wire) = topo.wire(wire_id) else {
        return Vec::new();
    };
    let mut pts = Vec::new();
    for oe in wire.edges() {
        if let Ok(edge) = topo.edge(oe.edge()) {
            let vid = if oe.is_forward() {
                edge.start()
            } else {
                edge.end()
            };
            if let Ok(v) = topo.vertex(vid) {
                pts.push(v.point());
            }
        }
    }
    pts
}

/// Carve closed cap circles (see [`split_face_2d`]) into the base sub-faces.
///
/// Each cap circle is assigned to the first base sub-face whose outer boundary
/// contains the circle's centre in UV, then that sub-face is re-split via
/// [`split_face_with_internal_loops`] (disc cap + holed remainder). A circle
/// whose centre lies inside a sub-face hole is air — the rim of a drill
/// emerging inside an existing opening — and a circle contained by no sub-face
/// has no home; both are dropped, exactly as the impl's air filter and
/// arrangement paths drop them.
#[allow(clippy::too_many_arguments)]
fn distribute_cap_circles(
    topo: &Topology,
    face_id: FaceId,
    base: Vec<SplitSubFace>,
    cap_sections: &[SectionEdge],
    cap_centers: &[Point3],
    rank: Rank,
    frame: Option<&PlaneFrame>,
    tolerance: f64,
) -> Result<Vec<SplitSubFace>, AlgoError> {
    let Ok(face) = topo.face(face_id) else {
        return Ok(base);
    };
    let surface = face.surface().clone();
    if !matches!(surface, FaceSurface::Plane { .. }) {
        return Ok(base);
    }
    // Same frame convention as the impl (see [`split_face_2d`]).
    let wire_pts = collect_wire_points(topo, face.outer_wire());
    let owned_frame;
    let frame = if let Some(f) = frame {
        f
    } else {
        let normal = extract_plane_normal(&surface);
        owned_frame = PlaneFrame::from_plane_face(normal, &wire_pts);
        &owned_frame
    };

    let centers_uv: Vec<Point2> = cap_centers.iter().map(|&c| frame.project(c)).collect();

    let mut assigned = vec![false; cap_sections.len()];
    let mut result: Vec<SplitSubFace> = Vec::with_capacity(base.len() + cap_sections.len());
    for sf in base {
        // The frame-based sampler is orientation-unambiguous; the stored-pcurve
        // sampler can fold a loop carrying reversed arc sections into a
        // self-crossing polygon (see [`sample_wire_loop_uv_via_frame`]).
        let poly = sample_wire_loop_uv_via_frame(&sf.outer_wire, frame);
        let contained: Vec<SectionEdge> = if poly.len() < 3 {
            Vec::new()
        } else {
            cap_sections
                .iter()
                .enumerate()
                .filter_map(|(i, cs)| {
                    if assigned[i]
                        || !super::classify_2d::point_in_polygon_2d(centers_uv[i], &poly)
                        || is_inside_any_hole(&centers_uv[i], &sf.inner_wires)
                    {
                        return None;
                    }
                    assigned[i] = true;
                    Some(cs.clone())
                })
                .collect()
        };
        if contained.is_empty() {
            result.push(sf);
        } else {
            let sub_wire_pts: Vec<Point3> = sf
                .outer_wire
                .iter()
                .flat_map(|e| [e.start_3d, e.end_3d])
                .collect();
            let carved = split_face_with_internal_loops(
                &sf.surface,
                &sf.outer_wire,
                &sf.inner_wires,
                &contained,
                rank,
                sf.reversed,
                face_id,
                &sub_wire_pts,
                tolerance,
            )?;
            result.extend(carved);
        }
    }
    Ok(result)
}

/// Which splitter partitions an adapter family's faces (Open Kernel O2.3d).
///
/// Each production call site of a UV-arrangement adapter in
/// [`split_face_2d_impl`] serves one face family, and whether the adapter
/// runs there is a constant per family, never a property of the caller's
/// [`OperationContext`]. The adapters used to decline silently only while
/// the work budgets equalled `WorkBudgets::new()`, so any budget change,
/// even an unrelated `newton_iterations`, rerouted faces and turned exact
/// booleans into mesh fallbacks or `ExactOnly` errors. An adapter now
/// reports exhaustion as a typed refusal wherever it runs.
///
/// The crossing-plane and disc-by-chords emitters have no production
/// adapter site (their adapter runs only in the cfg'd shadow differential),
/// so they need no route until a migration gives them one.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ArrangementRoute {
    /// The established emitters partition the face; the adapter does not run.
    Legacy,
    /// The adapter claims the face at its site, ahead of the legacy emitters.
    #[allow(dead_code)] // No family is routed to the arrangement yet.
    Arrangement,
}

/// Finite cylinder laterals cut by latitude circles and/or axial rulings,
/// the faces `split_periodic_face_into_bands` and
/// `split_periodic_face_into_sectors` partition; `arrangement_cyl` claims
/// them at the early cylinder site. Legacy until the adapter has a work
/// budget of its own and its refusals are triaged.
const CYLINDER_LATERAL_ROUTE: ArrangementRoute = ArrangementRoute::Legacy;

/// Planar faces with two or more sections that every established plane path
/// left to the greedy walk; `arrangement_prod` claims them at the last-resort
/// planar site. Legacy until the adapter has a work budget of its own.
const PLANAR_LAST_RESORT_ROUTE: ArrangementRoute = ArrangementRoute::Legacy;

#[allow(clippy::too_many_lines)]
#[allow(clippy::too_many_arguments)]
fn split_face_2d_impl(
    topo: &Topology,
    face_id: FaceId,
    sections: &[SectionEdge],
    rank: Rank,
    tol: &remus_math::tolerance::Tolerance,
    frame: Option<&PlaneFrame>,
    info: Option<&SurfaceInfo>,
    edge_images: &DetHashMap<remus_topology::edge::EdgeId, Vec<remus_topology::edge::EdgeId>>,
    context: &OperationContext,
    mut split_registry: Option<&mut remus_math::det_hash::DetHashMap<usize, Vec<Point3>>>,
) -> Result<Vec<SplitSubFace>, AlgoError> {
    let face = match topo.face(face_id) {
        Ok(f) => f,
        Err(_) => return Ok(Vec::new()),
    };
    let trace_split =
        std::env::var("BK_SPLIT_TRACE").is_ok_and(|v| v == format!("{}", face_id.index()));
    let surface = face.surface().clone();
    let reversed = face.is_reversed();
    let is_plane = matches!(surface, FaceSurface::Plane { .. });
    if trace_split {
        log::debug!(
            "STRACE face={face_id:?} plane={is_plane} sections={}",
            sections.len()
        );
    }

    // Use provided frame or build one from wire points (plane faces only).
    let wire_pts = collect_wire_points(topo, face.outer_wire());
    let owned_frame;
    let frame = if let Some(f) = frame {
        f
    } else if is_plane {
        let normal = extract_plane_normal(&surface);
        owned_frame = PlaneFrame::from_plane_face(normal, &wire_pts);
        &owned_frame
    } else {
        // For non-plane faces, PlaneFrame is not used -- set a dummy.
        // All UV projection goes through surface.project_point().
        owned_frame = PlaneFrame::from_plane_face(Vec3::new(0.0, 0.0, 1.0), &[]);
        &owned_frame
    };

    // Extract periodicity from SurfaceInfo.
    // Periodic quantization is needed for boundary wire connectivity (circle
    // end at u=2pi connects to seam start at u=0). Keep it enabled.
    let (u_periodic, v_periodic) = info.map_or((false, false), SurfaceInfo::periodicity);

    // Outer-wire image expansion is gated to HOLE-FREE PLANAR faces: a
    // periodic lateral's seam is a Line edge too, and expanding it hands
    // the calibrated seam machinery multiple seam pieces where it expects
    // one (the perpendicular-cylinder fuse loses both mutually-trimmed
    // walls); a holed cap's integrate-holes weave is likewise calibrated
    // against the unexpanded boundary (the divider-lip fuse de-analytics
    // with expansion applied).
    let section_anchor_pts: Vec<Point3> = sections
        .iter()
        .flat_map(|sct| [sct.start, sct.end])
        .collect();
    // Line expansion stays planar-only (the periodic seam machinery expects
    // one seam piece); NURBS expansion also serves non-planar hole-free
    // faces, whose boundary arcs never split in their own machinery either
    // (the coaxial wedge's cylinder patches refused their axial sections
    // for the same reason its z-planes did).
    let mut boundary_edges = if face.inner_wires().is_empty() {
        super::face_splitter::conversion::boundary_edges_to_pcurve_with_images(
            topo,
            face.outer_wire(),
            &surface,
            &wire_pts,
            if is_plane { Some(frame) } else { None },
            edge_images,
            &section_anchor_pts,
            tol.linear,
        )?
    } else {
        boundary_edges_to_pcurve(topo, face.outer_wire(), &surface, &wire_pts, None)?
    };

    // Convert original inner wires (holes) to OrientedPCurveEdge.
    let mut original_inner_wires: Vec<Vec<OrientedPCurveEdge>> = Vec::new();
    for &iw_id in face.inner_wires() {
        let iw_pts = collect_wire_points(topo, iw_id);
        let edges = if is_plane {
            boundary_edges_to_pcurve(topo, iw_id, &surface, &iw_pts, Some(frame))?
        } else {
            boundary_edges_to_pcurve(topo, iw_id, &surface, &iw_pts, None)?
        };
        // Curved holes can enclose area with fewer than three vertices:
        // one closed circle or two complementary NURBS branches. Only
        // all-line loops require three distinct points.
        let has_curved_boundary = edges.iter().any(|e| !matches!(e.curve_3d, EdgeCurve::Line));
        if !edges.is_empty() && (iw_pts.len() >= 3 || has_curved_boundary) {
            original_inner_wires.push(edges);
        }
    }

    // Expand plane-face hole wires through the pave-level edge splits so the
    // PROMOTION pass below can match hole vertices against the exact pave
    // vertices the boundary machinery minted. Kept SEPARATE from
    // `original_inner_wires`: the hole weave (`integrate_holes_plane`) is
    // calibrated on unsplit hole edges — its whole-edge-duplicate re-trace
    // discriminant misfires on pave-split pieces (the honeycomb pcut3 cap).
    let mut expanded_inner_wires: Vec<Option<Vec<OrientedPCurveEdge>>> = if is_plane {
        let iw_ids = face.inner_wires().to_vec();
        original_inner_wires
            .iter()
            .enumerate()
            .map(
                |(hi, _)| -> Result<Option<Vec<OrientedPCurveEdge>>, AlgoError> {
                    let Some(&iw_id) = iw_ids.get(hi) else {
                        return Ok(None);
                    };
                    let Ok(wire) = topo.wire(iw_id) else {
                        return Ok(None);
                    };
                    let needs = wire.edges().iter().any(|oe| {
                        edge_images
                            .get(&oe.edge())
                            .is_some_and(|imgs| imgs.len() > 1)
                    });
                    if !needs {
                        return Ok(None);
                    }
                    let mut out: Vec<OrientedPCurveEdge> = Vec::new();
                    for oe in wire.edges() {
                        let pieces: Vec<remus_topology::edge::EdgeId> =
                            match edge_images.get(&oe.edge()) {
                                Some(imgs) if imgs.len() > 1 => {
                                    let mut v = imgs.clone();
                                    if !oe.is_forward() {
                                        v.reverse();
                                    }
                                    v
                                }
                                _ => vec![oe.edge()],
                            };
                        for pid in pieces {
                            let Ok(e) = topo.edge(pid) else { continue };
                            let (Ok(vs), Ok(ve)) = (topo.vertex(e.start()), topo.vertex(e.end()))
                            else {
                                continue;
                            };
                            let (s3, e3) = if oe.is_forward() {
                                (vs.point(), ve.point())
                            } else {
                                (ve.point(), vs.point())
                            };
                            if (s3 - e3).length() < tol.linear {
                                continue;
                            }
                            let Ok(native_domain) = e.strict_domain() else {
                                continue;
                            };
                            let traversal_domain = if oe.is_forward() {
                                native_domain
                            } else {
                                (native_domain.1, native_domain.0)
                            };
                            let pcurve =
                                super::pcurve_compute::compute_pcurve_on_surface_in_domain(
                                    e.curve(),
                                    s3,
                                    e3,
                                    traversal_domain,
                                    &surface,
                                    &wire_pts,
                                    Some(frame),
                                )?;
                            out.push(OrientedPCurveEdge {
                                curve_3d: e.curve().clone(),
                                trim: e.trim(),
                                pcurve,
                                start_uv: frame.project(s3),
                                end_uv: frame.project(e3),
                                start_3d: s3,
                                end_3d: e3,
                                forward: oe.is_forward(),
                                source_edge_idx: None,
                                pave_block_id: None,
                                source_topo_edge: None,
                            });
                        }
                    }
                    Ok((out.len() >= 3).then_some(out))
                },
            )
            .collect::<Result<_, _>>()?
    } else {
        vec![None; original_inner_wires.len()]
    };

    // Normalize hole winding: an inner wire must wind OPPOSITE the outer wire
    // in the projected UV frame for every consumer that trusts stored
    // orientation — `integrate_holes_plane` weaves hole pieces as-is, and a
    // same-winding hole makes the angular wire builder trace the material
    // region wound CW plus a spurious loop spanning the opening wound CCW
    // (the halfSockets lip fuse shipped that loop as a membrane across the
    // bin throat while the real ledge region vanished with the face it was
    // hole-matched onto). Upstream operations can emit same-winding holes
    // (the halfSockets body's cavity cut), so fix the winding here where the
    // wires enter the splitter.
    let original_inner_wires: Vec<Vec<OrientedPCurveEdge>> = if is_plane {
        let outer_sign = signed_area_2d(&sample_wire_loop_uv(&boundary_edges)) >= 0.0;
        let flip_wire = |hole: &mut Vec<OrientedPCurveEdge>| {
            hole.reverse();
            for edge in hole.iter_mut() {
                std::mem::swap(&mut edge.start_uv, &mut edge.end_uv);
                std::mem::swap(&mut edge.start_3d, &mut edge.end_3d);
                edge.forward = !edge.forward;
            }
        };
        original_inner_wires
            .into_iter()
            .enumerate()
            .map(|(hi, mut hole)| {
                let pts = sample_wire_loop_uv(&hole);
                if pts.len() < 3 {
                    return hole;
                }
                let area = signed_area_2d(&pts);
                // A sliver hole encloses less area than a tol-wide band along
                // its own perimeter; its winding sign is numeric noise, so
                // leave it untouched rather than flip on noise.
                let mut perimeter: f64 = pts.windows(2).map(|w| (w[1] - w[0]).length()).sum();
                if let (Some(first), Some(last)) = (pts.first(), pts.last()) {
                    perimeter += (*last - *first).length();
                }
                if area.abs() > perimeter * tol.linear && (area >= 0.0) == outer_sign {
                    flip_wire(&mut hole);
                    // The expanded twin must stay orientation-consistent with
                    // the wire it stands in for.
                    if let Some(Some(exp)) = expanded_inner_wires.get_mut(hi) {
                        flip_wire(exp);
                    }
                }
                hole
            })
            .collect()
    } else {
        original_inner_wires
    };

    // A section edge lying entirely inside an existing hole runs through
    // air, not face material (a tool passing through a cavity opening still
    // intersects the face's surface plane inside the hole). Keeping it would
    // stamp a spurious nested loop onto the face, leaving free edges.
    let mut filtered_sections: Vec<SectionEdge>;
    let sections = if original_inner_wires.is_empty() {
        sections
    } else {
        let to_uv =
            |p: Point3| project_point_on_surface(p, &surface, &wire_pts, is_plane.then_some(frame));
        // Sample along the actual curve, not the start/mid/end chord: a
        // strongly curved section edge can bow outside the hole while its
        // endpoints and chord midpoint all sit inside it. Walking the curve
        // via `evaluate_edge_at_t` also covers closed-circle sections
        // (start == end), where chord sampling collapses to a single point.
        //
        // Uniform samples alone are NOT sufficient: a Line section bridging
        // between two cavities can cross a sliver of material (the 1.2 mm
        // divider cap between the openings, on a 200+ mm span) that every
        // uniform probe misses, so the section reads as pure air and the
        // divider cap is never split out (tilted-divider lip fuse). Probe the
        // midpoints between consecutive hole-boundary crossings as well —
        // the same sub-segment structure the hole weave itself uses — so any
        // material sub-segment, however thin, keeps the section alive.
        let crossing_midpoint_probes = |s: &SectionEdge| -> Result<Vec<Point2>, AlgoError> {
            if !matches!(s.curve_3d, EdgeCurve::Line) {
                return Ok(Vec::new());
            }
            let (s0, s1) = (to_uv(s.start)?, to_uv(s.end)?);
            let mut ts: Vec<f64> = vec![0.0, 1.0];
            for hole in &original_inner_wires {
                // Only straight hole edges: for those the endpoint chord IS the
                // edge, so the crossing parameters are exact. A curved rim's
                // chord would place crossings (and thus the probe midpoints)
                // off the true geometry; those edges contribute no crossings
                // here, which errs on the side of keeping the uniform-probe
                // verdict rather than fabricating a rescue.
                for e in hole.iter().filter(|e| edge_curve_is_straight(&e.curve_3d)) {
                    let h0 = frame.project(e.start_3d);
                    let h1 = frame.project(e.end_3d);
                    if let Some(t) = seg_cross_param(s0, s1, h0, h1) {
                        ts.push(t);
                    }
                }
            }
            ts.compact_sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            ts.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
            Ok(ts
                .windows(2)
                .map(|w| {
                    let tm = f64::midpoint(w[0], w[1]);
                    Point2::new(
                        s0.x() + (s1.x() - s0.x()) * tm,
                        s0.y() + (s1.y() - s0.y()) * tm,
                    )
                })
                .collect())
        };
        let cone_trim = crate::cone_trim::ConeTrim::of_face(face_id, &surface, *tol);
        filtered_sections = Vec::with_capacity(sections.len());
        for s in sections {
            let mut uniform_in_hole = true;
            for i in 0..=HOLE_PROBE_SAMPLES {
                #[allow(clippy::cast_precision_loss)]
                let t = i as f64 / HOLE_PROBE_SAMPLES as f64;
                let p = evaluate_edge_at_t(&s.curve_3d, s.start, s.end, s.domain(), t);
                let uv = to_uv(p)?;
                // A hole across a cone's chart seam has its corners on two
                // turns of the axis, and its polygon takes in the rest of
                // the turn: a point proved on the face is in no hole.
                if !is_inside_any_hole(&uv, &original_inner_wires)
                    || cone_trim
                        .as_ref()
                        .is_some_and(|trim| trim.includes(topo, p))
                {
                    uniform_in_hole = false;
                    break;
                }
            }
            let keep = if !uniform_in_hole {
                true
            } else if is_plane {
                let probes = crossing_midpoint_probes(s)?;
                !probes
                    .iter()
                    .all(|uv| is_inside_any_hole(uv, &original_inner_wires))
            } else {
                false
            };
            if keep {
                filtered_sections.push(s.clone());
            }
        }
        &filtered_sections
    };

    // Deduplicate sections sharing endpoints: a face-face interference can be
    // recorded more than once (e.g. the same wall reached via two adjacent
    // tool faces). A duplicated dividing section makes the wire builder weave
    // a zero-area slit instead of splitting the face, which reads as a spurious
    // genus-1 handle in the assembled solid.
    let deduped_sections: Vec<SectionEdge>;
    let sections = {
        // Quantize at the kernel's linear tolerance so dedup only collapses
        // genuinely-coincident sections (a doubly-recorded interference) and
        // never distinct splitters that happen to be close on a small model.
        let scale = 1.0 / tol.linear.max(1e-12);
        let q = |p: Point3| -> (i64, i64, i64) {
            (
                (p.x() * scale).round() as i64,
                (p.y() * scale).round() as i64,
                (p.z() * scale).round() as i64,
            )
        };
        let mut seen = DetHashSet::default();
        deduped_sections = sections
            .iter()
            .filter(|s| {
                // Key on the endpoints plus a midpoint sample so two distinct
                // arcs sharing endpoints (e.g. the two halves of a split
                // circle) are not collapsed into one.
                let (a, b) = (q(s.start), q(s.end));
                let mid = q(evaluate_edge_at_t(
                    &s.curve_3d,
                    s.start,
                    s.end,
                    s.domain(),
                    0.5,
                ));
                seen.insert((if a <= b { (a, b) } else { (b, a) }, mid))
            })
            .cloned()
            .collect();
        &deduped_sections[..]
    };

    let outer_clipped_sections: Vec<SectionEdge>;
    let mut outer_clip_anchors: Vec<Point3> = Vec::new();
    let sections = if !is_plane
        && matches!(surface, FaceSurface::Cylinder(_) | FaceSurface::Cone(_))
    {
        let (clipped, anchors) =
            clip_sections_to_outer_region(sections.to_vec(), &boundary_edges, &surface, &wire_pts)?;
        outer_clipped_sections = clipped;
        outer_clip_anchors = anchors;
        &outer_clipped_sections[..]
    } else {
        sections
    };

    // A cone face cut by rulings alone (planes through its apex) falls into
    // the sectors between them.
    if original_inner_wires.is_empty()
        && let Some(sectors) = cone_rulings::split_cone_by_rulings(
            &surface,
            &boundary_edges,
            sections,
            rank,
            reversed,
            face_id,
            tol.linear,
        )?
    {
        return Ok(sectors);
    }

    // If no section edges, the face is unsplit -- return as-is with original holes.
    let relocated_cone_seam = if original_inner_wires.is_empty()
        && let Some(relocated) =
            special_cases::relocate_clear_seam(&boundary_edges, sections, &surface, tol.linear)?
    {
        boundary_edges = relocated;
        matches!(surface, FaceSurface::Cone(_))
    } else {
        false
    };

    // If no section edges, the face is unsplit -- return as-is with original holes.
    if sections.is_empty() {
        return Ok(vec![SplitSubFace {
            surface,
            outer_wire: boundary_edges,
            inner_wires: original_inner_wires,
            reversed,
            parent: face_id,
            rank,
            precomputed_interior: None,
        }]);
    }

    // A torus face cut open along its seams: an exact planar arrangement of
    // its sections in the lifted chart, ahead of the layout-specific torus
    // emitters below (see `torus_chart`).
    // An admitted face whose certificate fails still falls through to the
    // emitters below, but is counted for the operation's gate
    // (`SectionDropScope::uncertified_charts`): their result is not proven.
    if matches!(surface, FaceSurface::Torus(_)) {
        match periodic_face_chart::split_periodic_face_by_chart(
            &surface,
            &boundary_edges,
            !face.inner_wires().is_empty(),
            sections,
            rank,
            reversed,
            face_id,
            tol.linear,
        ) {
            chart_arrangement::ChartSplit::Certified(parts) => return Ok(parts),
            chart_arrangement::ChartSplit::Uncertified => {
                log::debug!(
                    "split_face_2d_impl: torus face {face_id:?} admitted to the chart partition but not certified"
                );
                crate::gfa::note_uncertified_chart();
            }
            chart_arrangement::ChartSplit::Unsupported => {}
        }
    }

    // No-seam face shortcut: faces whose boundary is entirely Line edges
    // (no seam edges) can't be split by the wire builder (it needs vertical
    // seam connections to form rectangular bands). Construct cap + band
    // sub-faces directly instead. Exact equator partitions of spherical
    // hemispheres have the same seam-free topology and use the qualified
    // adapter below; arbitrary curved boundaries retain their existing path.
    let all_boundary_line = boundary_edges.iter().all(|e| {
        matches!(e.curve_3d, EdgeCurve::Line)
            // Exclude degenerate seam edges (start approx end) -- those are periodic
            // seam connections (e.g., torus), not true line boundaries.
            && (e.start_3d - e.end_3d).length() > tol.linear
    });
    // `split_noseam_face_direct` carves cap+band from OPEN section arcs (it
    // skips full-circle sections, relying on the FF boundary-crossing split to
    // pre-open them). A hemisphere cut by a cylinder yields a CLOSED circle
    // interior to the face (no equator crossing) — there are no open arcs, so
    // that path would unsplit it. Defer those to the internal-loops path
    // below, which carves the cap disc as a hole.
    let has_open_section = sections
        .iter()
        .any(|s| (s.start - s.end).length() > tol.linear);
    let exact_sphere_equator = original_inner_wires.is_empty()
        && special_cases::is_sphere_equator_partition(&surface, &boundary_edges, tol.linear);
    // So do open arcs that close among themselves into SEVERAL loops, every
    // end clear of the equator: `split_noseam_face_direct` chains its arcs
    // into one loop or builds on their boundary crossings, and these have
    // neither. A box minus a sphere whose corner edges leave the sphere under
    // the top face cuts four three-arc triangles into the upper hemisphere
    // (remus#2305); the shortcut kept the hemisphere whole and the corner
    // slivers came back as open shells. The internal-loops path carves each
    // loop as its own cap.
    let separate_interior_loops = exact_sphere_equator
        && closed_section_chains(sections, tol.linear).is_some_and(|loops| {
            loops.len() > 1
                && sphere_loops_separate(&surface, sections, &loops)
                && emitter_chains_agree(sections, tol.linear)
        })
        && sections.iter().all(|s| {
            [s.start, s.end]
                .into_iter()
                .all(|p| !is_point_on_boundary_uv(p, &surface, &boundary_edges, 0.01))
        });
    if (all_boundary_line || exact_sphere_equator)
        && !is_plane
        && has_open_section
        && !separate_interior_loops
    {
        return split_noseam_face_direct(
            &surface,
            &boundary_edges,
            sections,
            rank,
            reversed,
            face_id,
            &wire_pts,
            tol.linear,
        );
    }

    // Torus notch band: a box (or analogous) cut removes a sector of the ring
    // whose surface boundary is two φ-wrapping loops; the kept torus is the
    // u-band between them. Contained tracer — defers (None) unless the
    // sections form exactly two φ-wrapping loops, each either a chain of open
    // arcs or one closed section. A CLOSED section that does not wrap φ (a
    // small tool poking a disc hole) fails the tracer's winding check and
    // defers to the internal-loops path, which carves it as a hole.
    if matches!(surface, FaceSurface::Torus(_))
        && original_inner_wires.is_empty()
        && !sections.is_empty()
        && let Some(band) = split_torus_band_by_arrangement(
            &surface, sections, rank, reversed, face_id, tol.linear,
        )?
    {
        return Ok(band);
    }

    // Seam-anchor a winding section chain: a chain that winds the periodic
    // direction must connect to the seam in the trace graph, or it floats as
    // an island and every wire builder mis-handles it (the closed-circle
    // band shortcut gets this via the seam-anchor pre-pass; a chain of arcs
    // and conic pieces gets it here). Splitting the crossing piece at the
    // seam meridian makes the crossing point a section ENDPOINT, so the
    // boundary-splitting below anchors the seam edge at the same 3D point
    // and the graphs share a vertex.
    let seam_anchored_sections: Vec<SectionEdge>;
    let sections: &[SectionEdge] = if !is_plane
        && super::pcurve_compute::surface_periods(&surface).0.is_some()
        && sections_form_winding_chain(sections, &surface, tol.linear)
        && let Some(seam_u) = boundary_seam_u(&boundary_edges, &surface, tol.linear)
    {
        seam_anchored_sections =
            split_sections_at_seam_meridian(sections, &surface, seam_u, tol.linear);
        &seam_anchored_sections
    } else {
        sections
    };

    // Closed-torus band shortcut: the doubly-periodic sibling of the
    // cylinder band path below. A full torus has no boundary circles to
    // bound end bands and its levels wrap cyclically, so the cylinder
    // emitter cannot express it; this one is gated to a torus whose
    // boundary is entirely degenerate seam Lines and defers otherwise.
    if !is_plane
        && original_inner_wires.is_empty()
        && let Some(bands) = split_closed_torus_into_bands(
            &surface,
            &boundary_edges,
            sections,
            rank,
            reversed,
            face_id,
            tol.linear,
        )
    {
        return Ok(bands);
    }

    // A torus band along the ring (two end meridian loops) cut across by
    // sections that wind the tube: consecutive bands, never discs.
    if !is_plane
        && let Some(bands) = split_torus_meridian_bands(
            &surface,
            &boundary_edges,
            &original_inner_wires,
            sections,
            rank,
            reversed,
            face_id,
            tol.linear,
        )
    {
        log::debug!(
            "split_face_2d: face {face_id:?} split into {} torus bands across the ring",
            bands.len()
        );
        return Ok(bands);
    }

    // Provenance-preserving cylinder arrangement (O2.3b/c/d): finite
    // cylindrical laterals with exact latitude circles and/or axial rulings.
    // Fires ahead of the band/sector emitters for qualified cylinder inputs
    // only while `CYLINDER_LATERAL_ROUTE` routes them to the arrangement
    // (today it does not, whatever the budgets); out-of-domain inputs
    // (`None`) fall through to the established paths, while claimed-domain
    // refusals (`Err`), budget exhaustion included, propagate. Cone, torus,
    // oblique traces and unsupported contacts remain on the established
    // paths. No emitter deleted in this slice; bands/sectors remain as
    // fallbacks. The work probe measures every face that qualifies for the
    // site, whatever the route, since it is the evidence for routing it.
    #[cfg(any(test, feature = "perf-counters"))]
    if u_periodic
        && !is_plane
        && original_inner_wires.is_empty()
        && !sections.is_empty()
        && matches!(&surface, FaceSurface::Cylinder(_))
    {
        shadow::work::probe(
            shadow::work::Site::EarlyCylinder,
            &shadow::work::Probe {
                topo,
                face_id,
                sections,
                rank,
                tol,
                context,
                adapter: shadow::work::Adapter::Cylinder,
            },
            "cylinder",
            None,
        );
    }
    if CYLINDER_LATERAL_ROUTE == ArrangementRoute::Arrangement
        && u_periodic
        && !is_plane
        && original_inner_wires.is_empty()
        && !sections.is_empty()
        && matches!(&surface, FaceSurface::Cylinder(_))
        && let Some(cyl_subfaces) =
            arrangement_cyl::try_split_cylinder_face_by_provenance_arrangement(
                topo,
                face_id,
                sections,
                rank,
                tol,
                context,
                split_registry.as_deref_mut(),
            )?
    {
        return Ok(cyl_subfaces);
    }

    // Band shortcut: closed section circles on a u-periodic face split it
    // into stacked bands, not discs. Requires seam-anchored circles (see
    // the seam-anchor pre-pass in fill_images_faces); falls through to the
    // generic paths when preconditions don't hold.
    if u_periodic
        && !is_plane
        && original_inner_wires.is_empty()
        && let Some(bands) = split_periodic_face_into_bands(
            &surface,
            &boundary_edges,
            sections,
            rank,
            reversed,
            face_id,
            tol.linear,
        )
    {
        #[cfg(any(test, feature = "perf-counters"))]
        shadow::cylinder(
            crate::gfa::SplitterShadowEntry::CylinderBands,
            topo,
            face_id,
            sections,
            rank,
            tol,
            context,
            &bands,
            &|| {
                let _ = split_periodic_face_into_bands(
                    &surface,
                    &boundary_edges,
                    sections,
                    rank,
                    reversed,
                    face_id,
                    tol.linear,
                );
            },
        );
        return Ok(bands);
    }

    // Chain-band shortcut: a seam-anchored section chain that WINDS the
    // periodic direction separates the lateral into two bands, exactly like
    // a closed section circle but with a wavy separator (the circle-outside
    // cone∪box fuse: 4 corner ring-arcs + 4 wall arches). The greedy and
    // DCEL both mistrace the chain's identical-tangent parallel twins, so
    // the bands are emitted directly.
    if u_periodic
        && !is_plane
        && original_inner_wires.is_empty()
        && let Some(bands) = split_periodic_face_by_winding_chain(
            &surface,
            &boundary_edges,
            sections,
            rank,
            reversed,
            face_id,
            tol.linear,
        )
    {
        return Ok(bands);
    }

    // Rim-chain shortcut: marched section chains running between the rims —
    // one notching a single rim, or two cutting the lateral into sectors (a
    // torus tube biting a frustum wall, B39). The greedy walker closes the
    // notched annulus early and discards the sector clear of the seam as a
    // false closure; emit both regions directly.
    if u_periodic
        && !is_plane
        && original_inner_wires.is_empty()
        && let Some(mut parts) = split_periodic_face_by_rim_chains(
            &surface,
            &boundary_edges,
            sections,
            rank,
            reversed,
            face_id,
            tol.linear,
        )?
    {
        if relocated_cone_seam {
            // A moved artificial seam changes the anchor of an untouched far
            // rim. Give its cap mate several exact native circle vertices:
            // global arc refinement deliberately declines a single cut of a
            // closed circle, whose two children would share both endpoints.
            for part in &mut parts {
                let mut wire = Vec::new();
                for edge in std::mem::take(&mut part.outer_wire) {
                    if let EdgeCurve::Circle(circle) = &edge.curve_3d
                        && (edge.start_3d - edge.end_3d).length() <= tol.linear
                        && let Some((a, b)) = edge.trim
                    {
                        let points: Vec<_> = (1..4)
                            .map(|k| circle.evaluate(a + (b - a) * f64::from(k) / 4.0))
                            .collect();
                        wire.extend(split_boundary_edges_at_3d_points(
                            vec![edge],
                            &points,
                            None,
                            &surface,
                            tol.linear,
                        )?);
                    } else {
                        wire.push(edge);
                    }
                }
                part.outer_wire = wire;
            }
        }
        return Ok(parts);
    }

    // Converted-wall band shortcut: a transverse section ring on a
    // recognized exact-rational cylinder wall separates bands, not a disc.
    // The wall-ring veto below routes it past the internal-loops path; this
    // emits the bands directly (the NURBS-chart sibling of the periodic
    // band path above, which only serves analytic cylinders/cones).
    // BK_WALLBAND=1 dumps the decline evidence when this returns None.
    if !is_plane
        && original_inner_wires.is_empty()
        && let Some(bands) = split_converted_wall_into_bands(
            &surface,
            &boundary_edges,
            sections,
            rank,
            reversed,
            face_id,
            tol.linear,
        )
    {
        return Ok(bands);
    }
    if std::env::var("BK_WALLBAND").is_ok()
        && !is_plane
        && original_inner_wires.is_empty()
        && let FaceSurface::Nurbs(nurbs) = &surface
        && crate::pave_filler::helpers::rational_cylinder_wall(
            nurbs,
            remus_math::tolerance::Tolerance::new(),
        )
        .is_some()
    {
        log::debug!(
            "WALLBAND face={face_id:?} declined the band path (sections={} boundary={})",
            sections.len(),
            boundary_edges.len()
        );
    }

    // Internal section edge shortcut: when section edges form closed loops
    // entirely within the face (not connecting to boundary edges), the wire
    // builder struggles with periodic UV and 4-way junctions. Instead, group
    // the section edges into closed loops and construct sub-faces directly.
    //
    // Detection: check if ALL section endpoints are far from the face
    // boundary in UV space. Project each section endpoint to UV and test
    // if it lies on any boundary edge's UV segment (within tolerance).
    // This is surface-type agnostic and handles curved boundary edges.
    let mut deduped_line_loops: Option<Vec<SectionEdge>> = None;
    let all_sections_internal = if sections.is_empty() {
        false
    } else if is_plane {
        // Plane faces: closed section curves that are pairwise separate (each
        // one bounds its own disc — a bolt circle stamps N of them onto the
        // flange's cap and bottom in a single Cut), or all-Line sections
        // forming closed loops strictly inside the boundary (nested coplanar
        // footprints).
        //
        // `split_face_with_internal_loops` already chains and emits any number
        // of loops; the old gate admitted only ONE closed section, so a
        // multi-hole cap fell through to the wire builder, which wove the
        // holes into a single sub-face and left the bore walls stranded in
        // their own open shells. Nested or overlapping loops still go to the
        // wire builder: the disc-per-loop reading is wrong when one loop
        // contains another.
        let all_closed = !sections.is_empty()
            && sections.iter().all(|s| {
                (s.start - s.end).length() < tol.linear // closed curve
            });
        if all_closed
            && (sections.len() == 1
                || plane_closed_loops_separate(
                    sections,
                    frame,
                    &boundary_edges,
                    &original_inner_wires,
                    tol.linear,
                ))
        {
            true
        } else {
            deduped_line_loops = plane_internal_line_loops(
                sections,
                frame,
                &boundary_edges,
                &original_inner_wires,
                tol.linear,
            );
            deduped_line_loops.is_some()
        }
    } else {
        // Non-plane faces: check if all section endpoints are off the
        // boundary in UV space.
        //
        // The SEAM is excluded from "the boundary" here. It is the generator a
        // periodic surface was cut open along, not an edge of the region: the
        // surface runs straight through it, and a closed section loop that
        // crosses it is still a closed loop bounding a hole. Counting it made
        // a cross-drilled shaft's wall lose this path outright — the bore's
        // seam meridian meets the shaft's own seam wherever the two seams
        // share a half-plane, so opening the bore rims put one opening point
        // exactly on the wall's seam and the whole face fell to the wire
        // builder, which wove both holes into one 26-edge wire.
        let uv_tol = 0.01; // ~0.6 deg in angular coordinates
        let internal_against = |boundary: &[OrientedPCurveEdge]| {
            sections.iter().all(|s| {
                !is_point_on_boundary_uv(s.start, &surface, boundary, uv_tol)
                    && !is_point_on_boundary_uv(s.end, &surface, boundary, uv_tol)
            })
        };
        // A section endpoint sitting on the SEAM is not a connection to the
        // face's real boundary. The seam is the generator a periodic surface
        // was cut open along; the surface runs straight through it, and a
        // closed section loop that crosses it is still a closed loop bounding
        // a hole.
        //
        // Only relaxed when the sections chain into CLOSED loops AMONG
        // THEMSELVES — then nothing reaches the boundary in the graph sense
        // and the seam crossing is incidental. Sections that genuinely end on
        // the boundary (a wall notch's arcs landing on the rims) keep the
        // strict test and their existing route.
        //
        // Without this a cross-drilled shaft's wall lost the internal-loops
        // path outright: the bore's seam meridian meets the shaft's own seam
        // wherever the two share a half-plane, so opening the bore rims put an
        // opening point exactly on the wall's seam, and the whole face fell to
        // the wire builder, which wove both holes into one 26-edge wire.
        let endpoints_internal = internal_against(&boundary_edges)
            || (u_periodic
                && sections_form_closed_chains(sections, tol.linear)
                && internal_against(
                    &boundary_edges
                        .iter()
                        .filter(|e| {
                            boundary_seam_u(std::slice::from_ref(*e), &surface, tol.linear)
                                .is_none()
                        })
                        .cloned()
                        .collect::<Vec<_>>(),
                ));
        // Winding veto: on a u-periodic lateral, a section chain that winds
        // the full period is a band separator, not a contractible hole — an
        // annulus loop with winding number 1 bounds no disc. Treating it as
        // internal attaches the chain as an inner wire on the UNSPLIT face
        // (the "circle outside" cone∪box fuse: 4 corner ring-arcs + 4 wall
        // arches chain into one winding loop, and the whole lateral was kept
        // with the loop as a hole, orphaning the top rim). Winding chains
        // fall through to the general splitter, whose band machinery handles
        // them. A genuine lens hole (a tube poking the wall) has winding 0
        // and keeps the internal path.
        //
        // A recognized exact-rational cylinder wall carried as NURBS is NOT
        // u-periodic in the `surface_periods` sense the winding test needs
        // (its chart period is 1.0, and `winding_section_chain` bails on
        // `None` periods) — yet a transverse section ring still winds its
        // chart and still separates bands rather than bounding a disc. Veto
        // the internal path for such a ring explicitly: it is a closed loop
        // whose chart-u span covers the whole period, so it cannot be a
        // contractible hole. Anything else keeps the existing route.
        let wall_ring_winds = is_wall_transverse_section_ring(sections, &surface);
        endpoints_internal
            && !sections_form_winding_chain(sections, &surface, tol.linear)
            && !wall_ring_winds
    };

    if all_sections_internal {
        let secs = deduped_line_loops.as_deref().unwrap_or(sections);
        log::debug!(
            "split_face_2d: face {face_id:?} routed to internal-loops path ({} sections)",
            secs.len()
        );
        return split_face_with_internal_loops(
            &surface,
            &boundary_edges,
            &original_inner_wires,
            secs,
            rank,
            reversed,
            face_id,
            &wire_pts,
            tol.linear,
        );
    }

    let mut split_pts_3d: Vec<Point3> = sections.iter().flat_map(|s| [s.start, s.end]).collect();
    split_pts_3d.append(&mut outer_clip_anchors);
    if !is_plane && let Some(reg) = split_registry.as_deref_mut() {
        // Only consume anchors belonging to section curves on this face.  The
        // registry spans the whole boolean; flattening it here made every
        // curved face probe every earlier anchor against every NURBS boundary.
        let pave_blocks: DetHashSet<_> = sections.iter().filter_map(|s| s.pave_block_id).collect();
        split_pts_3d.extend(
            pave_blocks
                .into_iter()
                .filter_map(|pb_id| reg.get(&pb_id))
                .flatten()
                .copied(),
        );
    }

    // The one-ruling sector rescue below reads the boundary as the periodic
    // shortcuts above do: two CLOSED rim circles plus the seam. From here on
    // the rims are halved at the seam antipode and split at every section
    // endpoint, and handed that split boundary the rescue declined on every
    // ruling off the seam (B19), leaving the greedy's under-split region.
    let unsplit_cylinder_boundary =
        (u_periodic && matches!(surface, FaceSurface::Cylinder(_)) && !sections.is_empty())
            .then(|| boundary_edges.clone());

    // For periodic faces, align closed boundary edge UV with seam edge UV.
    // The same 3D vertex projects to u=0 (from circle unwrapping) and u=seam
    // (from Line edge projection). Shift the circle UV so it starts at seam_u.
    if u_periodic {
        let seam_u_opt = boundary_edges.iter().find_map(|e| {
            if matches!(e.curve_3d, EdgeCurve::Line) {
                surface.project_point(e.start_3d).map(|(u, _)| u)
            } else {
                None
            }
        });
        if let Some(seam_u) = seam_u_opt {
            for edge in &mut boundary_edges {
                if (edge.start_3d - edge.end_3d).length() < 1e-10 {
                    // Closed edge: shift UV so start_uv.x() == seam_u.
                    let shift = seam_u - edge.start_uv.x();
                    if shift.abs() > 0.01 {
                        edge.start_uv = Point2::new(edge.start_uv.x() + shift, edge.start_uv.y());
                        edge.end_uv = Point2::new(edge.end_uv.x() + shift, edge.end_uv.y());
                    }
                }
            }
        }
    }

    // For periodic faces with section edges, split closed boundary edges
    // (full circles) at the point diametrically opposite the seam vertex
    // in the surface's UV parameterization (u = seam_u + pi).
    //
    // The seam vertex (where the boundary circle starts/ends) is shared
    // with the seam Line edge. Splitting the circle at the UV-antipodal
    // point creates half-arcs whose endpoints match the seam edge vertices,
    // enabling the wire builder to form proper rectangular bands.
    if u_periodic && !sections.is_empty() {
        // Find the seam Line edge's vertex UV to determine seam_u.
        let seam_u = {
            let mut su = 0.0_f64;
            for edge in &boundary_edges {
                if matches!(edge.curve_3d, EdgeCurve::Line)
                    && let Some((u, _)) = surface.project_point(edge.start_3d)
                {
                    su = u;
                    break;
                }
            }
            su
        };
        let anti_u = (seam_u + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU);

        for edge in &boundary_edges {
            if (edge.start_3d - edge.end_3d).length() < 1e-10 {
                // Closed edge: find the 3D point at u = seam_u + pi on the surface.
                // Project the boundary vertex to get v, then evaluate surface at (anti_u, v).
                if let Some((_, v)) = surface.project_point(edge.start_3d)
                    && let Some(anti_pt) = surface.evaluate(anti_u, v)
                {
                    split_pts_3d.push(anti_pt);
                }
            }
        }
    }

    // A LINE section can cross a boundary ARC mid-span — the groove-mouth
    // corner, where a pocket ring absorbed into the outer boundary (a bay)
    // bulges across the notch wall line. Section ENDPOINTS alone leave that
    // crossing unsplit, and the arrangement's chord-based crossing detection
    // misses the real arc by the sagitta (the arc's chord stays clear of the
    // section), so the notch region gets traced through the pocket bite to a
    // phantom corner inside air — an unpaired mouth triangle on the kept top
    // face. Collect the true circle×line crossings here; they are applied to
    // the boundary ONLY on the combined-arrangement path below (the angular
    // wire-builder paths are calibrated to the unsplit boundary — splitting
    // globally regressed the d-series lip fuses).
    let mut boundary_cross_pts: Vec<Point3> = Vec::new();
    if is_plane {
        for edge in &boundary_edges {
            let EdgeCurve::Circle(c) = &edge.curve_3d else {
                continue;
            };
            for s in sections {
                if !matches!(s.curve_3d, EdgeCurve::Line) {
                    continue;
                }
                for (p, _) in c.intersect_segment(s.start, s.end, tol.linear) {
                    boundary_cross_pts.push(p);
                }
            }
        }
    }
    let boundary_arc_crossed = !boundary_cross_pts.is_empty();

    let boundary_edges = split_boundary_edges_at_3d_points(
        boundary_edges,
        &split_pts_3d,
        if is_plane { Some(frame) } else { None },
        &surface,
        tol.linear,
    )?;

    // Reorder boundary edges: Line (seam) edges first, then curved (circle)
    // edges. This ensures the wire builder starts loops from seam edges,
    // forming rectangular bands before circle arcs can self-close.
    let boundary_edges = if u_periodic && !sections.is_empty() {
        let (mut lines, curves): (Vec<_>, Vec<_>) = boundary_edges
            .into_iter()
            .partition(|e| matches!(e.curve_3d, EdgeCurve::Line));
        lines.extend(curves);
        lines
    } else {
        boundary_edges
    };

    // Weld plane-face section endpoints to coincident boundary (and earlier
    // section) endpoints within the weld-scale band (100·tol). A marched-NURBS
    // section endpoint carries the curve-fit error (~1e-6) while its chain
    // partner's endpoint is an exact clip value; the difference exceeds the
    // 1e-7 vertex quantization used by both the wire builder and the planar
    // arrangement, so the chain junction never forms — the trace walks
    // out-and-back along the section and the face is left unsplit (the
    // snap-slot wall's socket-profile silhouette). Exact junctions are
    // untouched (zero distance ⇒ no-op). Precomputed UVs are cleared for
    // moved endpoints so consumers re-derive them from the welded 3D.
    let welded_sections: Vec<SectionEdge>;
    let sections: &[SectionEdge] = if is_plane && !sections.is_empty() {
        let weld = boundary_weld_band(&boundary_edges, tol.linear);
        let mut anchors: Vec<Point3> = boundary_edges
            .iter()
            .flat_map(|e| [e.start_3d, e.end_3d])
            .collect();
        let mut out = sections.to_vec();
        for s in &mut out {
            let mut moved = false;
            for pick_start in [true, false] {
                let p = if pick_start { s.start } else { s.end };
                if anchored_rim_split(&boundary_edges, sections, pick_start) {
                    continue;
                }
                let snapped = anchors
                    .iter()
                    .find(|a| {
                        let d = (**a - p).length();
                        d > 1e-12 && d <= weld
                    })
                    .copied();
                if let Some(a) = snapped {
                    if pick_start {
                        s.start = a;
                    } else {
                        s.end = a;
                    }
                    moved = true;
                } else {
                    anchors.push(p);
                }
            }
            if moved {
                s.start_uv_a = None;
                s.end_uv_a = None;
                s.start_uv_b = None;
                s.end_uv_b = None;
            }
        }
        // Second pass: an endpoint can also land just OFF another section's
        // INTERIOR (a T-junction, not a shared corner — e.g. a plane×cone
        // conic ending on the top-plane section where the cone rim meets it;
        // the marched endpoint carries ~1e-6 of fit error). No anchor exists
        // mid-span, so project the endpoint onto the Line sections and snap it
        // to the nearest strictly-interior foot within the weld band. With the
        // endpoint exactly ON the line, the downstream T-junction split (1e-7
        // on-curve test) fires and the crossed section divides. Only CURVED
        // (marched/fitted) sections' endpoints are candidates — Line section
        // endpoints come from exact clips, so the Line geometry referenced
        // here never moves during this pass.
        let mut lines: Vec<(usize, Point3, Point3)> = out
            .iter()
            .enumerate()
            .filter(|(_, s)| matches!(s.curve_3d, EdgeCurve::Line))
            .map(|(i, s)| (i, s.start, s.end))
            .collect();
        // BOUNDARY Line edges are projection targets too: a curved section
        // ending mid-span of the face's own boundary (a cone conic landing on
        // the box wall's bottom edge) has no anchor there either, and the
        // arrangement's T-break test needs the endpoint exactly ON the edge.
        // usize::MAX-based ids keep them distinct from every section index.
        lines.extend(
            boundary_edges
                .iter()
                .enumerate()
                .filter(|(_, e)| matches!(e.curve_3d, EdgeCurve::Line))
                .map(|(i, e)| (usize::MAX - i, e.start_3d, e.end_3d)),
        );
        for si in 0..out.len() {
            if matches!(out[si].curve_3d, EdgeCurve::Line) {
                continue;
            }
            let mut moved = false;
            for pick_start in [true, false] {
                let p = if pick_start {
                    out[si].start
                } else {
                    out[si].end
                };
                let mut best: Option<(f64, Point3)> = None;
                for &(li, a, b) in &lines {
                    if li == si {
                        continue;
                    }
                    let ab = b - a;
                    let len2 = ab.dot(ab);
                    if len2 <= 0.0 {
                        continue;
                    }
                    let len = len2.sqrt();
                    let t = (p - a).dot(ab) / len2;
                    // Strictly interior along the SEGMENT: a foot near or past
                    // either end is the anchor pass's job (and a point near
                    // the line's extension must not snap onto the span).
                    if t * len <= weld || (1.0 - t) * len <= weld {
                        continue;
                    }
                    let foot = a + ab * t;
                    let d = (p - foot).length();
                    if d > 1e-12 && d <= weld && best.is_none_or(|(bd, _)| d < bd) {
                        best = Some((d, foot));
                    }
                }
                if let Some((_, foot)) = best {
                    if pick_start {
                        out[si].start = foot;
                    } else {
                        out[si].end = foot;
                    }
                    moved = true;
                }
            }
            if moved {
                out[si].start_uv_a = None;
                out[si].end_uv_a = None;
                out[si].start_uv_b = None;
                out[si].end_uv_b = None;
            }
        }
        welded_sections = out;
        &welded_sections
    } else {
        sections
    };

    let boundary_edges_backup = if is_plane && sections.len() >= 2 {
        Some(boundary_edges.clone())
    } else {
        None
    };

    // Convert section edges to OrientedPCurveEdge (both orientations).
    let mut all_edges = boundary_edges;
    let n_boundary_edges = all_edges.len();

    // Holed planar face cut by sections: weave the hole boundaries into the
    // arrangement (trim sections at hole crossings, split hole edges) so the
    // wire builder traces the true material region. Only holes a section
    // actually interacts with are woven; non-interacting holes are returned as
    // `passthrough` indices and attached whole below (so a cap with many
    // untouched openings — a baseplate top cut at one corner — keeps the other
    // openings' exact arc geometry instead of chord-fragmenting them).
    let mut woven_hole_indices: Vec<usize> = Vec::new();
    let mut touched_hole_promoted = false;
    let mut holes_integrated = if is_plane && !original_inner_wires.is_empty() {
        if let Some((extra, passthrough)) = integrate_holes_plane(
            sections,
            &original_inner_wires,
            frame,
            &surface,
            &wire_pts,
            WEAVE_SECTION_SRC_BASE,
        )? {
            all_edges.extend(extra);
            let pass: DetHashSet<usize> = passthrough.into_iter().collect();
            woven_hole_indices = (0..original_inner_wires.len())
                .filter(|i| !pass.contains(i))
                .collect();
            true
        } else {
            false
        }
    } else {
        false
    };
    // Promote pave-split passthrough holes into the arrangement: when a hole
    // wire's (image-expanded) vertex lies exactly ON a section segment, the
    // section runs THROUGH the opening — attaching the hole whole after the
    // split leaves the notch piece overlapping the opening covered by the
    // kept face with nothing below it (the fit-offset groove-mouth sliver).
    if is_plane && !original_inner_wires.is_empty() {
        let sec_segs: Vec<(Point3, Point3)> = sections
            .iter()
            .filter(|sct| matches!(sct.curve_3d, EdgeCurve::Line))
            .map(|sct| (sct.start, sct.end))
            .collect();
        let on_seg = |p: Point3, a: Point3, b: Point3| -> bool {
            let d = b - a;
            let len2 = d.dot(d);
            if len2 < 1e-18 {
                return false;
            }
            let t = (p - a).dot(d) / len2;
            if !(1e-6..=1.0 - 1e-6).contains(&t) {
                return false;
            }
            ((a + d * t) - p).length() < tol.linear * 10.0
        };
        let woven_set: DetHashSet<usize> = woven_hole_indices.iter().copied().collect();
        for (i, orig_hole) in original_inner_wires.iter().enumerate() {
            // The pave-split expansion carries the exact minted vertices the
            // coincidence test needs; fall back to the stored wire otherwise.
            let hole = expanded_inner_wires
                .get(i)
                .and_then(Option::as_ref)
                .unwrap_or(orig_hole);
            if woven_set.contains(&i) {
                continue;
            }
            let mut coincident: Vec<Point3> = Vec::new();
            for e in hole {
                for p in [e.start_3d, e.end_3d] {
                    if sec_segs.iter().any(|&(a, b)| on_seg(p, a, b))
                        && !coincident.iter().any(|q| (*q - p).length() < tol.linear)
                    {
                        coincident.push(p);
                    }
                }
            }
            if coincident.is_empty() {
                // A section ending strictly inside one of the hole's edges
                // (a round cutter standing on the wall of a shelled box: its
                // arcs on the rim run from the outline to the cavity
                // opening). No pave vertex exists there, so the hole edge is
                // split at the section end, as the outer boundary is at
                // every section end, and the hole joins the arrangement.
                let split_hole =
                    split_hole_at_section_ends(hole, sections, frame, &surface, tol.linear)?;
                let hole = split_hole.as_ref().unwrap_or(hole);
                // A curved outline ending on the hole: internal gear teeth
                // over part of a bore, whose tip corners sit on the bore
                // circle of the collars' annular caps. The pave filler split
                // the hole there, so it joins the arrangement as it is.
                let weld = tol.linear * 10.0;
                let touched = split_hole.is_some()
                    || hole.iter().any(|e| {
                        [e.start_3d, e.end_3d].into_iter().any(|p| {
                            sections.iter().any(|sct| {
                                (sct.start - p).length() < weld || (sct.end - p).length() < weld
                            })
                        })
                    });
                if !touched {
                    continue;
                }
                if !holes_integrated {
                    holes_integrated = true;
                    for (si, sct) in sections.iter().enumerate() {
                        if (sct.start - sct.end).length() < 1e-10 {
                            continue;
                        }
                        all_edges.extend(woven_section_pair(
                            sct,
                            WEAVE_SECTION_SRC_BASE + si,
                            frame,
                            &surface,
                            &wire_pts,
                        )?);
                    }
                }
                woven_hole_indices.push(i);
                touched_hole_promoted = true;
                // A section running along the hole (a tooth tip on the bore)
                // is that hole edge, not a second copy of it.
                all_edges.retain(|e| {
                    e.source_edge_idx
                        .is_none_or(|si| si < WEAVE_SECTION_SRC_BASE)
                        || !hole.iter().any(|h| loop_edges_coincide(e, h, tol.linear))
                });
                all_edges.extend(hole.iter().cloned());
                continue;
            }
            if !holes_integrated {
                holes_integrated = true;
                for (si, sct) in sections.iter().enumerate() {
                    if !matches!(sct.curve_3d, EdgeCurve::Line) {
                        continue;
                    }
                    let s0 = frame.project(sct.start);
                    let s1 = frame.project(sct.end);
                    let mk = |su: Point2, eu: Point2, s3: Point3, e3: Point3, fwd: bool| {
                        use remus_math::curves2d::{Curve2D, Line2D};
                        use remus_math::vec::Vec2;
                        let d = Vec2::new(eu.x() - su.x(), eu.y() - su.y());
                        let len = (d.x() * d.x() + d.y() * d.y()).sqrt();
                        let dir = if len > 1e-12 {
                            Vec2::new(d.x() / len, d.y() / len)
                        } else {
                            Vec2::new(1.0, 0.0)
                        };
                        Line2D::new(su, dir).ok().map(|l| OrientedPCurveEdge {
                            curve_3d: EdgeCurve::Line,
                            trim: None,
                            pcurve: Curve2D::Line(l),
                            start_uv: su,
                            end_uv: eu,
                            start_3d: s3,
                            end_3d: e3,
                            forward: fwd,
                            source_edge_idx: Some(WEAVE_SECTION_SRC_BASE + si),
                            pave_block_id: None,
                            source_topo_edge: None,
                        })
                    };
                    if let Some(e1) = mk(s0, s1, sct.start, sct.end, true) {
                        all_edges.push(e1);
                    }
                    if let Some(e2) = mk(s1, s0, sct.end, sct.start, false) {
                        all_edges.push(e2);
                    }
                }
            }
            woven_hole_indices.push(i);
            all_edges.extend(hole.iter().cloned());
            let poly: Vec<Point2> = hole.iter().map(|e| frame.project(e.start_3d)).collect();
            let arcs: Vec<(Point2, f64, Point2, Point2)> = hole
                .iter()
                .filter_map(|e| {
                    let EdgeCurve::Circle(c3) = &e.curve_3d else {
                        return None;
                    };
                    Some((
                        frame.project(c3.center()),
                        c3.radius(),
                        frame.project(e.start_3d),
                        frame.project(e.end_3d),
                    ))
                })
                .collect();
            let side = |a: Point2, b: Point2, p: Point2| -> f64 {
                (b.x() - a.x()).mul_add(p.y() - a.y(), -((b.y() - a.y()) * (p.x() - a.x())))
            };
            let in_region = |p: Point2| -> bool {
                super::classify_2d::point_in_polygon_2d(p, &poly)
                    || arcs.iter().any(|&(c, r, u0, u1)| {
                        let d = ((p.x() - c.x()).powi(2) + (p.y() - c.y()).powi(2)).sqrt();
                        d < r && side(u0, u1, p) * side(u0, u1, c) < 0.0
                    })
            };
            let mut rebuilt: Vec<OrientedPCurveEdge> = Vec::new();
            for e in std::mem::take(&mut all_edges) {
                let is_weave_section = e
                    .source_edge_idx
                    .is_some_and(|si| si >= WEAVE_SECTION_SRC_BASE)
                    && matches!(e.curve_3d, EdgeCurve::Line);
                if !is_weave_section {
                    rebuilt.push(e);
                    continue;
                }
                let dir = e.end_3d - e.start_3d;
                let len2 = dir.dot(dir);
                let mut ts: Vec<f64> = vec![0.0, 1.0];
                for p in &coincident {
                    if len2 > 1e-18 {
                        let t = (*p - e.start_3d).dot(dir) / len2;
                        if (1e-6..=1.0 - 1e-6).contains(&t)
                            && ((e.start_3d + dir * t) - *p).length() < tol.linear * 10.0
                        {
                            ts.push(t);
                        }
                    }
                }
                if ts.len() == 2 {
                    rebuilt.push(e);
                    continue;
                }
                ts.compact_sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
                ts.dedup_by(|x, y| (*x - *y).abs() < 1e-9);
                for w in ts.windows(2) {
                    let (ta, tb) = (w[0], w[1]);
                    let pm3 = e.start_3d + dir * (0.5 * (ta + tb));
                    if in_region(frame.project(pm3)) {
                        continue;
                    }
                    let sa = e.start_3d + dir * ta;
                    let sb = e.start_3d + dir * tb;
                    let mut piece = e.clone();
                    piece.trim = e
                        .trim
                        .map(|(d0, d1)| ((d1 - d0).mul_add(ta, d0), (d1 - d0).mul_add(tb, d0)));
                    piece.start_3d = sa;
                    piece.end_3d = sb;
                    piece.start_uv = frame.project(sa);
                    piece.end_uv = frame.project(sb);
                    rebuilt.push(piece);
                }
            }
            all_edges = rebuilt;
        }
    }

    // The holes the arrangement actually consumed (woven). The passthrough holes
    // are attached whole after the split (see the `!holes_integrated` /
    // passthrough attach pass below).
    let woven_inner_wires: Vec<Vec<OrientedPCurveEdge>> = woven_hole_indices
        .iter()
        .map(|&i| original_inner_wires[i].clone())
        .collect();
    let passthrough_inner_wires: Vec<Vec<OrientedPCurveEdge>> = if holes_integrated {
        let woven: DetHashSet<usize> = woven_hole_indices.iter().copied().collect();
        (0..original_inner_wires.len())
            .filter(|i| !woven.contains(i))
            .map(|i| original_inner_wires[i].clone())
            .collect()
    } else {
        Vec::new()
    };

    for section in sections {
        if holes_integrated {
            break;
        }
        // Skip full-circle section edges on plane faces -- they have
        // start approx end in 3D and would produce degenerate UV edges.
        // The half-arc section edges handle the plane face correctly.
        let is_closed_edge = (section.start - section.end).length() < 1e-10;
        if is_closed_edge && is_plane {
            continue;
        }

        // Curved sections on plane faces must live in the same PlaneFrame
        // as the boundary edges. The pcurve from build_section_edges was
        // fitted in a frame anchored at the original (pre-split) wire, so
        // its UV space — and its NURBS parameter domain — need not match
        // `frame`; using it would disconnect the section from the boundary
        // in UV. Refit it in this face's frame.
        let owned_pcurve;
        let pcurve_on_this_face = if is_plane && !matches!(section.curve_3d, EdgeCurve::Line) {
            owned_pcurve = super::pcurve_compute::compute_pcurve_on_surface_in_domain(
                &section.curve_3d,
                section.start,
                section.end,
                section.domain(),
                &surface,
                &wire_pts,
                Some(frame),
            )?;
            &owned_pcurve
        } else {
            match rank {
                Rank::A => &section.pcurve_a,
                Rank::B => &section.pcurve_b,
            }
        };

        // Project section endpoints to UV.
        // Use pre-computed UV endpoints when available (e.g. seam-split half-arcs
        // where the unwrapped UV was computed from the arc samples). Otherwise,
        // for non-plane faces, use the pcurve's endpoint evaluations instead
        // of independent surface projection -- this ensures UV endpoints are
        // consistent with the pcurve's unwrapped parameterization (e.g. arc
        // ending at u=2pi rather than u=0 after periodic unwrapping).
        let (start_uv, end_uv) = if is_plane {
            // Plane faces: project in the boundary's frame. Precomputed UVs
            // (when present) come from build_section_edges' own frame and
            // would not connect to the boundary edges in UV.
            (frame.project(section.start), frame.project(section.end))
        } else {
            match rank {
                Rank::A => {
                    if let (Some(su), Some(eu)) = (section.start_uv_a, section.end_uv_a) {
                        (su, eu)
                    } else {
                        uv_endpoints_from_pcurve(
                            pcurve_on_this_face,
                            section.start,
                            section.end,
                            &surface,
                            &wire_pts,
                        )?
                    }
                }
                Rank::B => {
                    if let (Some(su), Some(eu)) = (section.start_uv_b, section.end_uv_b) {
                        (su, eu)
                    } else {
                        uv_endpoints_from_pcurve(
                            pcurve_on_this_face,
                            section.start,
                            section.end,
                            &surface,
                            &wire_pts,
                        )?
                    }
                }
            }
        };

        // Forward direction. Both forward and reverse share the same
        // source_edge_idx so build_topology_face creates one shared edge.
        let section_idx = all_edges.len();
        let pb_id = section.pave_block_id;
        all_edges.push(OrientedPCurveEdge {
            curve_3d: section.curve_3d.clone(),
            trim: section.trim,
            pcurve: pcurve_on_this_face.clone(),
            start_uv,
            end_uv,
            start_3d: section.start,
            end_3d: section.end,
            forward: true,
            source_edge_idx: Some(section_idx),
            pave_block_id: pb_id,
            source_topo_edge: None,
        });
        // Reverse direction (for the adjacent sub-face).
        all_edges.push(OrientedPCurveEdge {
            curve_3d: section.curve_3d.clone(),
            trim: section.trim,
            pcurve: pcurve_on_this_face.clone(),
            start_uv: end_uv,
            end_uv: start_uv,
            start_3d: section.end,
            end_3d: section.start,
            forward: false,
            source_edge_idx: Some(section_idx),
            pave_block_id: pb_id,
            source_topo_edge: None,
        });
    }

    // Partial-band u unwrap: a face whose u-window touches the period seam
    // (e.g. a rounded-rect corner cylinder spanning [3pi/2, 2pi]) carries
    // mixed u anchors — surface projection returns u in [0, 2pi), so
    // endpoints exactly on the seam come back as 0 while their neighbours
    // sit near 2pi. Partial bands are treated as non-periodic (see
    // build_surface_info), so quantized junction keys would never match.
    // Remap every endpoint u into the continuous window that starts after
    // the largest angular gap.
    if !u_periodic
        && !is_plane
        && let (Some(u_period), _) = super::pcurve_compute::surface_periods(&surface)
    {
        let mut us: Vec<f64> = all_edges
            .iter()
            .flat_map(|e| [e.start_uv.x(), e.end_uv.x()])
            .map(|u| u.rem_euclid(u_period))
            .collect();
        us.compact_sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        if us.len() >= 2 {
            let mut gap_start = us[us.len() - 1];
            let mut max_gap = u_period - (us[us.len() - 1] - us[0]);
            for w in us.windows(2) {
                if w[1] - w[0] > max_gap {
                    max_gap = w[1] - w[0];
                    gap_start = w[0];
                }
            }
            if max_gap > 0.05 {
                let lo = gap_start + max_gap;
                for e in &mut all_edges {
                    let remap = |uv: Point2| -> Point2 {
                        let mut d = (uv.x() - lo).rem_euclid(u_period);
                        if d > u_period - 1e-6 {
                            d = 0.0;
                        }
                        Point2::new(lo + d, uv.y())
                    };
                    e.start_uv = remap(e.start_uv);
                    e.end_uv = remap(e.end_uv);
                }
            }
        }
    }

    // Split section edges where another section's endpoint lands on their
    // interior (L/T junctions). Needs ≥ 2 distinct sections (one pair to cross
    // another); runs after the partial-band u-unwrap so split UVs match the
    // face's continuous window.
    if all_edges.len() > n_boundary_edges + 2 {
        split_sections_at_t_junctions(
            &mut all_edges,
            n_boundary_edges,
            &surface,
            if is_plane { Some(frame) } else { None },
            &wire_pts,
            tol.linear,
            split_registry.as_deref_mut(),
        )?;
    }

    // Split BOUNDARY arc edges where a section endpoint lands strictly on their
    // interior. A section clipped out to a convex rounded corner's TRUE arc (a
    // notch corner straddling a wall's top edge) ends MID-ARC on the boundary;
    // without splitting the arc there, the wire builder can't route through the
    // junction and the section is pruned as a pendant. Plane faces only: their
    // frame projection is periodicity-free, so the split UV is unambiguous (the
    // periodic-cylinder boundary is handled by the section-side T-junction split
    // above).
    let mut n_boundary_edges = n_boundary_edges;
    if is_plane && all_edges.len() > n_boundary_edges {
        // Dedup section endpoints with a grid (cell = tol) so a cap with many
        // hole edges costs O(sections) here, not O(sections²). Probing the 3×3×3
        // neighbourhood reproduces the former within-`tol` linear scan exactly.
        let cell = tol.linear.max(f64::MIN_POSITIVE);
        let inv = 1.0 / cell;
        let cell_of = |p: Point3| -> (i64, i64, i64) {
            #[allow(clippy::cast_possible_truncation)]
            (
                (p.x() * inv).floor() as i64,
                (p.y() * inv).floor() as i64,
                (p.z() * inv).floor() as i64,
            )
        };
        // A far placement can saturate a cell coordinate at either i64
        // limit. Saturate neighbor probes too. A repeated end bucket is
        // harmless because points must still pass the distance test.
        let mut ep_grid: DetHashMap<(i64, i64, i64), Vec<Point3>> = DetHashMap::default();
        let mut section_endpoints: Vec<Point3> = Vec::new();
        for e in &all_edges[n_boundary_edges..] {
            for p in [e.start_3d, e.end_3d] {
                let (cx, cy, cz) = cell_of(p);
                let dup = (-1..=1).any(|dx| {
                    (-1..=1).any(|dy| {
                        (-1..=1).any(|dz| {
                            ep_grid
                                .get(&(
                                    cx.saturating_add(dx),
                                    cy.saturating_add(dy),
                                    cz.saturating_add(dz),
                                ))
                                .is_some_and(|pts| {
                                    pts.iter().any(|q| (*q - p).length() < tol.linear)
                                })
                        })
                    })
                });
                if !dup {
                    section_endpoints.push(p);
                    ep_grid.entry((cx, cy, cz)).or_default().push(p);
                }
            }
        }
        let boundary: Vec<OrientedPCurveEdge> = all_edges[..n_boundary_edges].to_vec();
        let split_boundary = split_plane_boundary_arcs_at_points(
            boundary,
            &section_endpoints,
            &surface,
            frame,
            tol.linear,
        )?;
        if split_boundary.len() != n_boundary_edges {
            let sections_tail: Vec<OrientedPCurveEdge> = all_edges[n_boundary_edges..].to_vec();
            n_boundary_edges = split_boundary.len();
            all_edges.clear();
            all_edges.extend(split_boundary);
            all_edges.extend(sections_tail);
        }
    }

    // Snap section UV endpoints onto 3D-coincident boundary UV copies. The
    // wire graph keys junctions on UV quantized at the exact tolerance, but a
    // section endpoint's UV comes from its own pcurve evaluation while the
    // boundary split's UV comes from span interpolation — the same exact 3D
    // junction can carry UV copies ~1e-6 apart (the fit-error class), which
    // lands them in different graph cells and the section reads as pendant.
    // Adopting the boundary's UV copy is a sub-weld no-op in 3D.
    {
        let (bnd, secs) = all_edges.split_at_mut(n_boundary_edges);
        let mut anchors: Vec<(Point3, Point2)> = bnd
            .iter()
            .flat_map(|e| [(e.start_3d, e.start_uv), (e.end_3d, e.end_uv)])
            .collect();
        for e in secs {
            for pick_start in [true, false] {
                let (p3, uv) = if pick_start {
                    (e.start_3d, e.start_uv)
                } else {
                    (e.end_3d, e.end_uv)
                };
                let snapped = anchors
                    .iter()
                    .filter(|(a3, auv)| {
                        (*a3 - p3).length() < tol.linear && (*auv - uv).length() < 1e-2
                    })
                    .min_by(|(_, a), (_, b)| (*a - uv).length().total_cmp(&(*b - uv).length()))
                    .map(|(_, auv)| *auv);
                let final_uv = snapped.unwrap_or(uv);
                if pick_start {
                    e.start_uv = final_uv;
                } else {
                    e.end_uv = final_uv;
                }
                anchors.push((p3, final_uv));
            }
        }
    }

    // Bridge a pendant section end to a nearby boundary vertex BEFORE the
    // pendant drop. Independently built operands disagree at their shared
    // outlines by up to ~2.4e-3 (measured, kumiko z~9.9 rim): the pair-level
    // mutual-overlap clip then legitimately ends a section where the line
    // leaves the PARTNER face, a fraction short of where this face's own
    // boundary carries the exit pave (now visible in the boundary via the
    // image expansion). Bridging the pendant end to its unambiguous nearest
    // boundary vertex completes the partition with the micro-facet edge the
    // true result needs. Genuine features sit >= 1.1e-2 apart, so the band
    // cannot conflate distinct corners.
    let mut bridge_sections: Vec<super::split_types::SectionEdge> = Vec::new();
    // Bridging is gated to HOLE-FREE planar faces: on a holed cap the
    // integrate-holes weave owns chain-end reconciliation, and a bridge
    // minted next to a woven hole boundary de-analytics the divider-lip
    // fuse (its production fixture drops from >=32 curved faces to 0).
    if is_plane && original_inner_wires.is_empty() {
        use remus_math::curves2d::{Curve2D, Line2D};
        use remus_math::vec::Vec2;
        let weld = boundary_weld_band(&all_edges[..n_boundary_edges], tol.linear);
        let bridge_band = conversion::reconciliation_band(&wire_pts, weld);
        let isolation_band = conversion::reconciliation_band(&wire_pts, 0.0);
        let n_all = all_edges.len();
        let mut bridges: Vec<OrientedPCurveEdge> = Vec::new();
        let mut pendants: Vec<(Point3, Point2, Point3)> = Vec::new();
        for si in n_boundary_edges..n_all {
            for pick_start in [true, false] {
                let (p3, puv) = if pick_start {
                    (all_edges[si].start_3d, all_edges[si].start_uv)
                } else {
                    (all_edges[si].end_3d, all_edges[si].end_uv)
                };
                // Pendant: coincides with no other edge endpoint (boundary or
                // section) within the weld band. Sections arrive as
                // forward/reverse twin pairs, so an edge with the same
                // undirected endpoint set is the twin, not a continuation.
                let (s_si, e_si) = (all_edges[si].start_3d, all_edges[si].end_3d);
                let shared = all_edges.iter().enumerate().any(|(oi, oe)| {
                    if oi == si {
                        return false;
                    }
                    let twin = ((oe.start_3d - s_si).length() <= weld
                        && (oe.end_3d - e_si).length() <= weld)
                        || ((oe.start_3d - e_si).length() <= weld
                            && (oe.end_3d - s_si).length() <= weld);
                    !twin
                        && ((oe.start_3d - p3).length() <= weld
                            || (oe.end_3d - p3).length() <= weld)
                });
                if shared {
                    continue;
                }
                // The pendant edge's own other endpoint is not a bridge
                // target: bridging back onto it would duplicate the pendant
                // edge itself.
                let own_other = if pick_start {
                    all_edges[si].end_3d
                } else {
                    all_edges[si].start_3d
                };
                let mut best: Option<(f64, Point3, Point2)> = None;
                let mut second = f64::INFINITY;
                for be in &all_edges[..n_boundary_edges] {
                    for (b3, buv) in [(be.start_3d, be.start_uv), (be.end_3d, be.end_uv)] {
                        if (b3 - own_other).length() <= weld {
                            continue;
                        }
                        let d = (b3 - p3).length();
                        match &best {
                            Some((bd, bp, _)) => {
                                if d < *bd {
                                    if (*bp - b3).length() > weld {
                                        second = *bd;
                                    }
                                    best = Some((d, b3, buv));
                                } else if (*bp - b3).length() > weld {
                                    second = second.min(d);
                                }
                            }
                            None => best = Some((d, b3, buv)),
                        }
                    }
                }
                // A target vertex some SECTION already reaches is part of
                // the section network; the pendant connects to it through
                // that network and a direct bridge would over-connect the
                // corner (edge use-3 at the z=4.5 corner). Bridge only onto
                // section-free boundary vertices — the exit paves nothing
                // else reaches.
                let target_in_sections = |b3: Point3| -> bool {
                    all_edges[n_boundary_edges..].iter().any(|se| {
                        (se.start_3d - b3).length() <= weld || (se.end_3d - b3).length() <= weld
                    })
                };
                let boundary_bridge = best.is_some_and(|(d, b3, _)| {
                    d > weld
                        && d <= bridge_band
                        && second >= isolation_band
                        && !target_in_sections(b3)
                });
                if !boundary_bridge {
                    pendants.push((p3, puv, own_other));
                }
                if let Some((_d, b3, buv)) = best
                    && boundary_bridge
                    && !bridges.iter().any(|br: &OrientedPCurveEdge| {
                        ((br.start_3d - p3).length() <= weld && (br.end_3d - b3).length() <= weld)
                            || ((br.start_3d - b3).length() <= weld
                                && (br.end_3d - p3).length() <= weld)
                    })
                {
                    use remus_math::curves2d::{Curve2D, Line2D};
                    use remus_math::vec::Vec2;
                    let duv = Vec2::new(buv.x() - puv.x(), buv.y() - puv.y());
                    let len = duv.length();
                    let dir = if len > 1e-12 {
                        Vec2::new(duv.x() / len, duv.y() / len)
                    } else {
                        Vec2::new(1.0, 0.0)
                    };
                    let Ok(l2d) = Line2D::new(puv, dir) else {
                        continue;
                    };
                    bridges.push(OrientedPCurveEdge {
                        curve_3d: EdgeCurve::Line,
                        trim: None,
                        pcurve: Curve2D::Line(l2d),
                        start_uv: puv,
                        end_uv: buv,
                        start_3d: p3,
                        end_3d: b3,
                        forward: true,
                        source_edge_idx: None,
                        pave_block_id: None,
                        source_topo_edge: None,
                    });
                }
            }
        }
        // Pendant-to-pendant bridging: a chain gap between TWO section ends
        // (the triple-point wedge on the kumiko slope, where the pair
        // sections stop 2.3e-3 apart at the operands' disagreement) has no
        // boundary vertex to target — the missing connector runs between
        // the pendants themselves. Bridge mutually-nearest pendant pairs
        // within the band, with the same isolation guard against every
        // other pendant.
        // Each section arrives as a forward/reverse twin pair, so a pendant
        // endpoint is recorded once per twin — dedupe by position or the
        // zero-distance duplicate defeats the mutual-nearest pairing.
        pendants.dedup_by(|a, b| (a.0 - b.0).length() <= weld);
        for i in 0..pendants.len() {
            let (pi, uvi, own_i) = pendants[i];
            let mut best_j: Option<(f64, usize)> = None;
            let mut second = f64::INFINITY;
            for (j, &(pj, _, _)) in pendants.iter().enumerate() {
                if j == i {
                    continue;
                }
                let d = (pj - pi).length();
                match best_j {
                    Some((bd, _)) if d < bd => {
                        second = bd;
                        best_j = Some((d, j));
                    }
                    Some(_) => second = second.min(d),
                    None => best_j = Some((d, j)),
                }
            }
            let Some((d, j)) = best_j else { continue };
            let (pj, uvj, own_j) = pendants[j];
            if d <= weld || d > bridge_band || second < isolation_band {
                continue;
            }
            let mutual = pendants
                .iter()
                .enumerate()
                .filter(|&(k, _)| k != j)
                .map(|(_, &(pk, _, _))| (pk - pj).length())
                .fold(f64::INFINITY, f64::min)
                >= d - 1e-12;
            if !mutual
                || (pj - own_i).length() <= weld
                || (pi - own_j).length() <= weld
                || bridges.iter().any(|br: &OrientedPCurveEdge| {
                    ((br.start_3d - pi).length() <= weld && (br.end_3d - pj).length() <= weld)
                        || ((br.start_3d - pj).length() <= weld
                            && (br.end_3d - pi).length() <= weld)
                })
            {
                continue;
            }
            let duv = Vec2::new(uvj.x() - uvi.x(), uvj.y() - uvi.y());
            let len = duv.length();
            let dir = if len > 1e-12 {
                Vec2::new(duv.x() / len, duv.y() / len)
            } else {
                Vec2::new(1.0, 0.0)
            };
            let Ok(l2d) = Line2D::new(uvi, dir) else {
                continue;
            };
            bridges.push(OrientedPCurveEdge {
                curve_3d: EdgeCurve::Line,
                trim: None,
                pcurve: Curve2D::Line(l2d),
                start_uv: uvi,
                end_uv: uvj,
                start_3d: pi,
                end_3d: pj,
                forward: true,
                source_edge_idx: None,
                pave_block_id: None,
                source_topo_edge: None,
            });
        }
        if !bridges.is_empty() {
            bridge_sections = bridges
                .iter()
                .map(|br| super::split_types::SectionEdge {
                    curve_3d: EdgeCurve::Line,
                    trim: None,
                    pcurve_a: br.pcurve.clone(),
                    pcurve_b: br.pcurve.clone(),
                    start: br.start_3d,
                    end: br.end_3d,
                    start_uv_a: Some(br.start_uv),
                    end_uv_a: Some(br.end_uv),
                    start_uv_b: Some(br.start_uv),
                    end_uv_b: Some(br.end_uv),
                    target_face: None,
                    pave_block_id: None,
                })
                .collect();
        }
        all_edges.extend(bridges);
    }
    // The arrangement path reads `sections`, not `all_edges` — augment it so
    // a bridged partition survives arrangement adoption.
    let sections_aug: Vec<super::split_types::SectionEdge>;
    let sections: &[super::split_types::SectionEdge] = if bridge_sections.is_empty() {
        sections
    } else {
        sections_aug = sections.iter().cloned().chain(bridge_sections).collect();
        &sections_aug
    };

    // Drop pendant section edges that dangle into the face interior — left
    // in, the traversal walks out and back along them, spuriously
    // over-splitting the face (boundary edges are never removed, so the
    // boundary prefix and `n_boundary_edges` stay valid).
    let all_edges = super::wire_builder::remove_pendant_sections(
        &all_edges, tol.linear, u_periodic, v_periodic,
    );

    // Drop zero-extent section edges (a T-junction split at a section's own
    // endpoint mints them); a self-loop edge derails the angular walker into
    // degenerate single-edge sub-faces.
    let all_edges: Vec<OrientedPCurveEdge> = if is_plane {
        // Plane frames are isometric, so a sub-weld 3D chord IS a degenerate
        // piece (a self-split remnant ~fit-error long); real sliver edges
        // (corner lenses) are orders of magnitude longer.
        let n_b = n_boundary_edges;
        let weld = boundary_weld_band(&all_edges[..n_boundary_edges], tol.linear);
        all_edges
            .into_iter()
            .enumerate()
            .filter(|(i, e)| *i < n_b || (e.start_3d - e.end_3d).length() >= weld)
            .map(|(_, e)| e)
            .collect()
    } else {
        let n_b = n_boundary_edges;
        all_edges
            .into_iter()
            .enumerate()
            .filter(|(i, e)| {
                // Same scale as the boundary-proximity `uv_tol` above
                // (~0.6 deg in angular coordinates): a closed circle section
                // has a zero 3D chord but a full-period UV extent.
                const ZERO_EXTENT_UV: f64 = 0.01;
                *i < n_b
                    || (e.start_3d - e.end_3d).length() >= tol.linear
                    || (e.start_uv - e.end_uv).length() >= ZERO_EXTENT_UV
            })
            .map(|(_, e)| e)
            .collect()
    };

    // Drop boundary-collinear section edges on plane faces: a section whose
    // whole UV image lies ON the boundary polyline cannot partition the face
    // interior (its endpoints already split the boundary edges), but its twin
    // pair double-covers the boundary segment and derails the angular walker
    // (the pad bottom-cap chord riding the inset wall's bottom edge left the
    // wall unsplit at both true crossings).
    let all_edges: Vec<OrientedPCurveEdge> = if is_plane && !u_periodic && !v_periodic {
        // Via-frame sampling: stored pcurves fold on reversed boundary arcs
        // (two orientation conventions coexist), which would corrupt the
        // polygon and mis-measure every distance below.
        let boundary_poly = sample_wire_loop_uv_via_frame(&all_edges[..n_boundary_edges], frame);
        let eps = tol.linear * 10.0;
        let n_b = n_boundary_edges;
        let boundary = all_edges[..n_b].to_vec();
        all_edges
            .into_iter()
            .enumerate()
            .filter(|(i, e)| {
                if *i < n_b {
                    return true;
                }
                // Only straight (Line-pcurve) sections can be fully
                // boundary-collinear without interior evidence; arcs bulge
                // and are kept. Probe nine points along the chord — a
                // splitter across a concave region keeps interior evidence
                // at some interior fraction.
                if !matches!(e.pcurve, remus_math::curves2d::Curve2D::Line(_)) {
                    return true;
                }
                let (s, t) = (e.start_uv, e.end_uv);
                let near_polygon = (0..=8).all(|k| {
                    let f = f64::from(k) / 8.0;
                    let p = Point2::new(
                        f.mul_add(t.x() - s.x(), s.x()),
                        f.mul_add(t.y() - s.y(), s.y()),
                    );
                    super::classify_2d::distance_to_polygon_boundary(p, &boundary_poly) <= eps
                });
                // The band covers the polygon's chords of boundary arcs. A
                // chord 2e-7 inside a rim arc (a boss that far past a block
                // side) is a real cut: measured against the true lines and
                // circles it stands off by more than the tolerance.
                !(near_polygon
                    && (0..=8).all(|k| {
                        let f = f64::from(k) / 8.0;
                        let p = e.start_3d + (e.end_3d - e.start_3d) * f;
                        boundary.iter().any(|b| {
                            distance_to_boundary_edge(p, b).is_none_or(|d| d <= tol.linear)
                        })
                    }))
            })
            .map(|(_, e)| e)
            .collect()
    } else {
        all_edges
    };

    let metric = WireMetric {
        tol: tol.linear,
        cylinder_radius: if let FaceSurface::Cylinder(cyl) = &surface {
            Some(cyl.radius())
        } else {
            None
        },
    };
    // Build wire loops via angular-sorting traversal.
    let mut loops = build_wire_loops(&all_edges, metric, u_periodic, v_periodic);
    // A promoted hole's pieces bound regions on both sides of the turn rule's
    // convention: the tooth spaces between internal gear teeth meet the bore
    // circle at the tip corners, where the default rule turns back up the
    // flank it came down. A loop that runs back over its own edges encloses
    // nothing; the mirrored rule traces the spaces.
    if touched_hole_promoted
        && loops
            .iter()
            .any(|l| l.len() > 1 && loop_retraces_itself(l, tol.linear))
    {
        let mirrored =
            build_wire_loops_with_winding(&all_edges, metric, u_periodic, v_periodic, true);
        if !mirrored
            .iter()
            .any(|l| l.len() > 1 && loop_retraces_itself(l, tol.linear))
        {
            loops = mirrored;
        }
    }
    // Clockwise-boundary handling: this face's UV frame derives from the raw
    // surface normal, not the effective face orientation, so an inner-shell
    // (cavity) wall winds CW in UV while the outer wall winds CCW. Two effects
    // follow when the boundary is CW, and both must be corrected:
    //   1. Every sub-loop comes out with negated signed area, so the
    //      area-based outer/hole split below would call every band a hole.
    //      `cw_loops` flips the sign back during classification.
    //   2. The min-clockwise turn rule can also merge everything into a single
    //      loop; when that under-split happens, retry with the mirrored rule.
    // Detect the CW boundary once and set `cw_loops` regardless of whether the
    // default traversal already split correctly — otherwise a correctly-split
    // CW face (e.g. a rounded-rect cavity corner cut by a constant-z section)
    // has all its bands misclassified as holes and collapses to one sub-face.
    let mut cw_loops = false;
    if all_edges.len() > n_boundary_edges && !u_periodic && !v_periodic {
        let boundary_pts = sample_wire_loop_uv(&all_edges[..n_boundary_edges]);
        if signed_area_2d(&boundary_pts) < 0.0 {
            cw_loops = true;
            if loops.len() <= 1 {
                let retry =
                    build_wire_loops_with_winding(&all_edges, metric, u_periodic, v_periodic, true);
                if retry.len() > loops.len() {
                    loops = retry;
                }
            }
        }
    }

    // Reflex-corner spur rescue. The greedy walker takes the rightmost turn,
    // which traces the region on the left only while every junction turns
    // left. At a REFLEX corner of a hole-free plane face the boundary itself
    // turns right, so a section leaving that corner into the face loses to
    // it: the walker follows the boundary round the whole face and later runs
    // the section out and back as a zero-area spur. The face then comes back
    // unsplit (#1246: C's L-shaped x = 24 wall of a box union, cut along A's
    // top through its reflex corner, lost the piece above A and left six free
    // edges). A clean partition never carries an out-and-back spur, so the
    // trigger is the failure itself. With two or more sections the planar
    // arrangement fallbacks below already re-partition such a face; a single
    // section has no other rescue. The DCEL trace's successor is a pure
    // function of the graph and enumerates the true subdivision; adopt it only
    // when it strictly refines the greedy result, keeps every boundary edge,
    // covers no edge twice, has no spur, no degenerate area and no self-cross,
    // and winds every loop the way the boundary winds.
    if is_plane
        && !u_periodic
        && !v_periodic
        && original_inner_wires.is_empty()
        && all_edges.len() > n_boundary_edges
        && (sections.len() < 2 || DCEL_ON_SPURS.get())
        && (loops_have_out_and_back(&loops, tol.linear) || loops_have_line_slit(&loops, tol.linear))
    {
        // Loops are sampled through the plane frame: stored pcurves fold on
        // reversed boundary arcs. Only loops that enclose area are regions,
        // so a spur the walker left as a loop of its own (a line slit) does
        // not count against the trace.
        let area_of =
            |lp: &[OrientedPCurveEdge]| signed_area_2d(&sample_wire_loop_uv_via_frame(lp, frame));
        let boundary = &all_edges[..n_boundary_edges];
        let dcel = build_wire_loops_dcel(&all_edges, metric, false, false);
        let min_area = tol.linear * tol.linear;
        let regions = loops
            .iter()
            .filter(|lp| area_of(lp).abs() > min_area)
            .count();
        let boundary_area = area_of(boundary);
        let wound_like_boundary = dcel.iter().all(|lp| {
            let area = area_of(lp);
            area.abs() > min_area && (area > 0.0) == (boundary_area > 0.0)
        });
        if boundary_area.abs() > min_area
            && dcel.len() > regions
            && wound_like_boundary
            && !loops_have_out_and_back(&dcel, tol.linear)
            && !loops_have_line_slit(&dcel, tol.linear)
            && !loops_orphan_boundary_edges(&dcel, boundary, tol.linear)
            && !wire_loops_duplicate_cover(&dcel, tol.linear)
            && !wire_loops_have_degenerate_area(&dcel, tol.linear)
            && !wire_loops_self_cross(&dcel, tol.linear)
        {
            loops = dcel;
        }
    }

    // The same failure on a non-periodic NURBS face, where a section can end
    // on another inside the face: a right ruled wall's level section cut to
    // a cap ends on the ruling that crosses the cap's outline (or on a
    // ruling another plane leaves whole). When that stem turns right of the
    // walker's travel, the straight continuation it ranks last is the only
    // way round the region, so the walk takes the stem and comes back over
    // its twin, and one loop runs both twins of a section edge. The DCEL
    // trace enumerates the subdivision; adopt it under the planar rescue's
    // checks, loops read on their own pcurves.
    #[cfg(not(target_arch = "wasm32"))]
    if matches!(surface, FaceSurface::Nurbs(_))
        && !u_periodic
        && !v_periodic
        && original_inner_wires.is_empty()
        && all_edges.len() > n_boundary_edges
        && loops_run_both_twins(&loops, tol.linear)
        && crate::pave_filler::ruled_crossings::whole_right_wall(topo, face_id, tol.linear)
            .is_some()
    {
        let area_of = |lp: &[OrientedPCurveEdge]| signed_area_2d(&sample_wire_loop_uv(lp));
        let boundary = &all_edges[..n_boundary_edges];
        let dcel = build_wire_loops_dcel(&all_edges, metric, false, false);
        let min_area = tol.linear * tol.linear;
        let boundary_area = area_of(boundary);
        let areas: Vec<f64> = dcel.iter().map(|lp| area_of(lp)).collect();
        let wound_like_boundary = areas
            .iter()
            .all(|&area| area.abs() > min_area && (area > 0.0) == (boundary_area > 0.0));
        // A subdivision's regions add up to the face (each section is read
        // once each way, on its own pcurve).
        let covers_the_face =
            (areas.iter().sum::<f64>() - boundary_area).abs() <= 1e-6 * boundary_area.abs();
        if boundary_area.abs() > min_area
            && dcel.len() > loops.len()
            && wound_like_boundary
            && covers_the_face
            && !loops_run_both_twins(&dcel, tol.linear)
            && !loops_have_out_and_back(&dcel, tol.linear)
            && !loops_have_line_slit(&dcel, tol.linear)
            && !loops_orphan_boundary_edges(&dcel, boundary, tol.linear)
            && !wire_loops_duplicate_cover(&dcel, tol.linear)
            && !wire_loops_have_degenerate_area(&dcel, tol.linear)
            && !wire_loops_self_cross(&dcel, tol.linear)
        {
            loops = dcel;
        }
    }

    // Holes-integrated planar arrangement. When `integrate_holes_plane` wove the
    // hole boundaries into `all_edges`, that list is a complete planar
    // subdivision (boundary + trimmed sections + split hole edges). With TWO OR
    // MORE original holes the cut can bridge across the material between them —
    // the divider-lip fuse onto a compartmented body, where the lip footprint
    // cuts each divider arm between the compartment openings — and the angular
    // wire builder fragments that into wrong loops (the under-lip ring and the
    // exposed divider cross get wound together). The even-odd arrangement
    // decomposition resolves the nesting correctly there. A SINGLE-hole holed
    // cap (the shelled wall-cutout rim, one cavity opening) is already
    // partitioned cleanly by the wire builder and the arrangement's nesting can
    // pick a worse decomposition, so restrict this path to the multi-hole case.
    // Second entry condition: sections cross the OUTER boundary's bay arcs
    // (pocket rings absorbed into the outer wire by earlier cuts) but touch no
    // remaining inner ring — the last groove of a fit-offset export, whose two
    // mouth cells are both bays. Nothing integrates, so the multi-hole gate
    // above never fires and the angular wire builder mis-traces the bay mouths
    // (phantom-corner slivers). The pre-split boundary + sections are already a
    // complete arrangement; the untouched rings all attach whole afterward.
    // Mirrors the >=2-hole restriction of the integrated branch: a SINGLE-hole
    // cap (the d-series shelled-cup lip fuse) is partitioned correctly by the
    // calibrated wire-builder path, and the arrangement picks a worse
    // decomposition there.
    let bay_mouth_arrangement =
        !holes_integrated && boundary_arc_crossed && original_inner_wires.len() >= 2;
    // The boundary-arc×section crossings are applied HERE, not globally: the
    // arrangement needs the bay arcs pre-split at the crossings (each arc
    // piece is then uncrossed and its endpoints register as T-junctions on the
    // section lines), while the angular wire-builder paths below are
    // calibrated to the unsplit boundary.
    let arr_edges: Vec<OrientedPCurveEdge>;
    let arr_input: &[OrientedPCurveEdge] = if is_plane && boundary_arc_crossed {
        let (bnd, rest) = all_edges.split_at(n_boundary_edges.min(all_edges.len()));
        let split_bnd = split_boundary_edges_at_3d_points(
            bnd.to_vec(),
            &boundary_cross_pts,
            Some(frame),
            &surface,
            tol.linear,
        )?;
        arr_edges = split_bnd.into_iter().chain(rest.iter().cloned()).collect();
        &arr_edges
    } else {
        &all_edges
    };
    // Third entry condition: the angular walker demonstrably WOVE the greedy
    // loops — some loop contains an edge immediately followed by its exact
    // reverse (an out-and-back spur, the label-tab corner-crescent weave where
    // both twins of a salvaged corner chord ride one loop instead of closing
    // the crescent). A clean partition never produces that signature, so this
    // trigger cannot demote a correctly-split single-hole cap; it only engages
    // the arrangement where the calibrated wire-builder path has already
    // failed.
    let woven_spur = is_plane
        && holes_integrated
        && !woven_inner_wires.is_empty()
        && loops_have_out_and_back(&loops, tol.linear);
    if is_plane
        && ((holes_integrated && original_inner_wires.len() >= 2 && !woven_inner_wires.is_empty())
            || bay_mouth_arrangement
            || woven_spur)
        && let Some(mut result) = arrangement_regions_from_combined(
            &surface,
            arr_input,
            &woven_inner_wires,
            rank,
            reversed,
            face_id,
            frame,
            tol.linear,
        )?
    {
        // Attach the passthrough holes (openings no section touched) whole to
        // the sub-face that geometrically contains each — they were deliberately
        // kept out of the woven arrangement so their exact arc geometry survives.
        if bay_mouth_arrangement {
            attach_whole_holes(&mut result, &original_inner_wires);
        } else if !passthrough_inner_wires.is_empty() {
            attach_whole_holes(&mut result, &passthrough_inner_wires);
        }
        return Ok(result);
    }

    // Geometric crossing/T-junction split. The wire builder under-partitions
    // a plane face whose two sections cross (X, 4 regions) or meet in a T (one
    // section's endpoint mid-way on the other, 3 regions): it merges everything
    // into one loop, or splits on only one section. Prefer the direct geometric
    // construction whenever it yields more regions than the wire builder did.
    if sections.len() >= 2
        && is_plane
        && !holes_integrated
        && let Some(ref boundary) = boundary_edges_backup
        && let Some(result) = try_split_crossing_plane_face(
            &surface, boundary, sections, rank, reversed, face_id, frame, tol,
        )?
        && result.len() > loops.len()
    {
        #[cfg(any(test, feature = "perf-counters"))]
        shadow::plane(
            crate::gfa::SplitterShadowEntry::CrossingPlane,
            topo,
            face_id,
            sections,
            rank,
            frame,
            tol,
            context,
            &result,
            &|| {
                let _ = try_split_crossing_plane_face(
                    &surface, boundary, sections, rank, reversed, face_id, frame, tol,
                );
            },
        );
        return Ok(result);
    }

    // General planar arrangement fallback: a plane face cut by three or more
    // sections forming a partial grid (e.g. a notch side wall on a SHELLED body
    // crossed by the outer wall, the inner cavity wall and the rim, or an outer
    // wall carved by a U-notch with rounded corners opening at the rim) is not
    // covered by `try_split_crossing_plane_face` (2/4-section X/T/star only), and
    // the angular wire builder hands back a self-crossing loop. Decompose the
    // full arrangement into minimal regions when it yields more regions than the
    // wire builder, when the wire builder's loops self-cross (the arrangement
    // can replace a broken trace with simple regions even at an equal/lower
    // count), OR when the wire builder's loops OVERLAP — one outer loop's
    // material directly covers another (`greedy_outer_loops_nested`), the
    // signature of a tool cap whose minuend cavity vents through wall cutouts so
    // its inner-wall ring is incomplete and the angular builder hands back the
    // whole perimeter plus sub-regions sitting inside it. Lines are exact;
    // in-plane arcs (corner roundings) are preserved via their true geometry —
    // `split_plane_face_by_arrangement` bails on off-plane straddle arcs so those
    // faces keep the existing curved paths.
    //
    // Skip when the face has un-integrated original holes: the arrangement
    // builds purely from the OUTER boundary + sections and never sees an inner
    // wire, so on a holed face (e.g. the lip-bottom annulus of the 3×3
    // stacking-lip fuse, whose corner arcs make the LOOPS trace self-cross) it
    // would decompose the annulus into hole-less disk regions and triple-share
    // the perimeter. Those faces fall through to the LOOPS path below, which
    // carries the holes correctly. (`holes_integrated` covers the case where
    // the holes WERE folded into the section set; this covers the case where
    // they were not.)
    if sections.len() >= 2
        && is_plane
        && !holes_integrated
        && original_inner_wires.is_empty()
        && let Some(ref boundary) = boundary_edges_backup
    {
        // Disc cap (circle boundary) cut by chords: the chord-based arrangement
        // cannot represent the disc's major arc (its chord cuts across the
        // face), so the greedy trace drops the remnant. Split it natively from
        // the analytic circle + chords first; the gate inside returns None for
        // any non-disc boundary.
        if let Some(result) = try_split_disk_by_chords(
            &surface, boundary, sections, rank, reversed, face_id, frame, tol.linear,
        )? && (result.len() > loops.len()
            || wire_loops_self_cross(&loops, tol.linear)
            || greedy_outer_loops_nested(&loops, cw_loops)
            || wire_loops_have_degenerate_area(&loops, tol.linear))
        {
            #[cfg(any(test, feature = "perf-counters"))]
            shadow::plane(
                crate::gfa::SplitterShadowEntry::DiskByChords,
                topo,
                face_id,
                sections,
                rank,
                frame,
                tol,
                context,
                &result,
                &|| {
                    let _ = try_split_disk_by_chords(
                        &surface, boundary, sections, rank, reversed, face_id, frame, tol.linear,
                    );
                },
            );
            return Ok(result);
        }

        let arr = split_plane_face_by_arrangement(
            &surface,
            boundary,
            sections,
            rank,
            reversed,
            face_id,
            frame,
            tol.linear,
            split_registry.as_deref_mut(),
        )?;
        // Sections can trace bounded regions outside the source face. With an
        // exact polygon boundary, retain only regions whose interior belongs
        // to it before classifying against the opposing solid.
        let arr = if boundary
            .iter()
            .all(|e| matches!(e.curve_3d, EdgeCurve::Line))
        {
            let polygon: Vec<_> = boundary.iter().map(|e| frame.project(e.start_3d)).collect();
            arr.map(|mut faces| {
                faces.retain(|f| {
                    super::classify_2d::point_in_polygon_2d(
                        frame.project(interior_point_3d(f, Some(frame))),
                        &polygon,
                    )
                });
                faces
            })
            .filter(|faces| !faces.is_empty())
        } else {
            arr
        };
        if let Some(result) = arr
            && (result.len() > loops.len()
                || wire_loops_self_cross(&loops, tol.linear)
                || greedy_outer_loops_nested(&loops, cw_loops)
                || wire_loops_have_degenerate_area(&loops, tol.linear))
        {
            return Ok(result);
        }
    }

    // Provenance-preserving planar arrangement (O2.3c/d), last resort.
    // Qualified line/circle faces route through the exact-event core only
    // after every established plane path (crossing, disk, general
    // arrangement) declines them: those paths produce mesh-coordinated
    // outputs the downstream tessellator is calibrated on, while the
    // exact arrangement is reserved for faces no established splitter
    // can partition. Single-section faces stay on the established paths
    // (the greedy walk owns plain dividers; the internal-loops path owns
    // contractible rings). Out-of-domain inputs (`None`) keep the greedy
    // loops; geometric refusals (tangent/overlap contacts, unrefinable
    // grazing crossings) likewise decline, while any other refusal on
    // qualified input (`Err`) is an internal error
    // and propagates — it never degrades into an unsplit face or a
    // fallback. Adoption mirrors the adjacent gates: strictly more
    // regions than the wire builder, or a demonstrably broken greedy
    // trace. Runs only while `PLANAR_LAST_RESORT_ROUTE` routes these faces
    // to the arrangement (today it does not, whatever the budgets); the
    // work probe measures every face that qualifies for the site, whatever
    // the route, since it is the evidence for routing it.
    let planar_last_resort_site =
        sections.len() >= 2 && is_plane && !holes_integrated && original_inner_wires.is_empty();
    let greedy_broken_here = || {
        wire_loops_self_cross(&loops, tol.linear)
            || greedy_outer_loops_nested(&loops, cw_loops)
            || wire_loops_have_degenerate_area(&loops, tol.linear)
    };
    #[cfg(any(test, feature = "perf-counters"))]
    if planar_last_resort_site {
        shadow::work::probe(
            shadow::work::Site::LastResortPlane {
                greedy_regions: loops.len(),
                greedy_broken: greedy_broken_here(),
            },
            &shadow::work::Probe {
                topo,
                face_id,
                sections,
                rank,
                tol,
                context,
                adapter: shadow::work::Adapter::Plane(frame),
            },
            "plane",
            None,
        );
    }
    if PLANAR_LAST_RESORT_ROUTE == ArrangementRoute::Arrangement && planar_last_resort_site {
        let greedy_broken_here = greedy_broken_here();
        // Section breaks stage locally: the registry promises faces split
        // at the recorded points, so breaks commit only when this
        // arrangement is adopted. Recording a discarded arrangement would
        // hand curved neighbors splits the plane side never took.
        let mut staged_breaks = remus_math::det_hash::DetHashMap::default();
        match arrangement_prod::try_split_plane_face_by_provenance_arrangement(
            topo,
            face_id,
            sections,
            rank,
            frame,
            tol,
            context,
            Some(&mut staged_breaks),
        )? {
            Some(result) if result.len() > loops.len() || greedy_broken_here => {
                log::debug!(
                    "split_face_2d: face {face_id:?} routed to provenance arrangement ({} regions vs {})",
                    result.len(),
                    loops.len()
                );
                if let Some(reg) = split_registry.as_mut() {
                    reg.extend(staged_breaks);
                }
                return Ok(result);
            }
            Some(_) | None => {}
        }
    }

    // Rectilinear-arrangement rescue for a u-periodic cylinder band whose greedy
    // wire trace broke (self-crossing, overlapping, or degenerate loops) -- a box
    // cut notching the wall at partial overlap figure-eights the angular builder.
    // Gated exactly like the plane arrangement rescue: fires only when the greedy
    // loops are already broken, so it never changes a face the greedy handles.
    // (A face is either a plane disc or a cylinder band, so this never overlaps
    // the disc-chord / plane-arrangement paths above.)
    let greedy_broken = wire_loops_self_cross(&loops, tol.linear)
        || greedy_outer_loops_nested(&loops, cw_loops)
        || wire_loops_have_degenerate_area(&loops, tol.linear);
    // A ring section's twin copies closed as a bare duplicate of arcs another
    // loop already consumed (box tangent on all four walls). The partition
    // double-covers the ring and orphans the far rim, so it is broken even
    // though no loop self-crosses. Detected separately from `greedy_broken`
    // so the cone arm below can gate on exactly this signature.
    let ring_duplicated = wire_loops_duplicate_cover(&loops, tol.linear);
    // Sector rescue for an UNDER-split u-periodic lateral: one full-height
    // ruling plus the glued seam should sector the strip, but to the glued
    // walker an annulus cut once is a single wrapped region (the mid-wall
    // pad whose second wall crossing rides the seam). Fires only when the
    // greedy produced no split at all, so configs the greedy handles (all
    // rulings in-face) never take this path.
    if u_periodic
        && !v_periodic
        && loops.len() <= 1
        && !sections.is_empty()
        && matches!(&surface, FaceSurface::Cylinder(_))
        && original_inner_wires.is_empty()
        && let Some(boundary) = unsplit_cylinder_boundary.as_deref()
        && let Some(sectors) = split_periodic_face_into_sectors(
            &surface, boundary, sections, rank, reversed, face_id, tol.linear,
        )
    {
        #[cfg(any(test, feature = "perf-counters"))]
        shadow::cylinder(
            crate::gfa::SplitterShadowEntry::PeriodicSectors,
            topo,
            face_id,
            sections,
            rank,
            tol,
            context,
            &sectors,
            &|| {
                let _ = split_periodic_face_into_sectors(
                    &surface, boundary, sections, rank, reversed, face_id, tol.linear,
                );
            },
        );
        return Ok(sectors);
    }
    if u_periodic
        && !v_periodic
        && !sections.is_empty()
        && original_inner_wires.is_empty()
        && (matches!(&surface, FaceSurface::Cylinder(_)) && (greedy_broken || ring_duplicated)
            || matches!(&surface, FaceSurface::Cone(_)) && ring_duplicated)
    {
        if let Some(result) = split_cylinder_band_by_arrangement(
            &surface,
            &all_edges,
            n_boundary_edges,
            rank,
            reversed,
            face_id,
            tol.linear,
        ) {
            return Ok(result);
        }
        // Oblique cuts (ellipse/conic sections — e.g. a socket profile biting
        // a pad wall) are outside the rectilinear arrangement's domain. The
        // greedy walker's `used` filter makes its successor ORDER-DEPENDENT
        // (an early loop steals edges from later regions — the grand tour);
        // the DCEL trace's successor is a pure function of the graph, so try
        // it first and adopt when strictly healthier.
        //
        // On the duplicated-ring signature, split co-endpoint arc pairs in
        // the trace INPUT first: two half-rims sharing both endpoints (a
        // 2-tangency section circle, or a primitive's half-circle rims) are
        // PARALLEL edges, which make the angular successor at those nodes
        // ill-defined — the raw trace grand-tours the whole face and
        // re-emits the duplicate ring. The same split is required downstream
        // anyway (the endpoint-pair merge key), so this only moves it before
        // the trace.
        let dcel_input: Vec<OrientedPCurveEdge> = if ring_duplicated {
            let mut wrapped = vec![all_edges.clone()];
            split_coendpoint_loop_arcs(&mut wrapped, &surface);
            wrapped.swap_remove(0)
        } else {
            all_edges.clone()
        };
        let dcel = build_wire_loops_dcel(&dcel_input, metric, u_periodic, v_periodic);
        // No pinch-split on the DCEL result: this branch is u-periodic by its
        // gate, and on a full-period face the band orbit legitimately
        // revisits the glued seam node with both visits stored at the same
        // period copy — the pinch splitter would shear the band there into
        // wrong fragments (three over-shared wall sub-faces on the lite
        // diagonal-pad fuse).
        // The duplicated-ring rescue judges the DCEL's area health with
        // period-aware sampling (a full-period band folds under the raw
        // sampler); every other path keeps the original absolute veto.
        let dcel_ring_ok = ring_duplicated
            && !wire_loops_duplicate_cover(&dcel, tol.linear)
            && !wire_loops_have_degenerate_area_periodic(
                &dcel,
                tol.linear,
                Some(std::f64::consts::TAU),
                None,
            );
        // Orphaned-rim signature on a broken cylinder trace: the cylinder
        // sibling of the cone rescue further down (B32). A section chain that
        // ends ON the seam meridian (a box wall through the seam line notching
        // the top rim, B26 seed c36b6629) meets the two seam uses at one
        // node, and both store the same `u` copy, so the greedy walker turns
        // from the seam-up use onto the notch arc, closes "seam up → notch →
        // seam down" early and discards the far rim — the result then drops
        // that rim with the cap beyond it and keeps the lateral inside-out.
        // Loop count is unchanged (two either way), so the count bar above
        // cannot see it. The DCEL trace glues the seam pair as twins and
        // keeps every boundary edge; adopt it under the same health bars as
        // the cone arm (every boundary edge covered, no duplicate cover,
        // period-aware area), plus the relative bars below.
        let boundary = &all_edges[..n_boundary_edges.min(all_edges.len())];
        let dcel_rim_ok = loops_orphan_boundary_edges(&loops, boundary, tol.linear)
            && !loops_orphan_boundary_edges(&dcel, boundary, tol.linear)
            && !wire_loops_duplicate_cover(&dcel, tol.linear)
            && !wire_loops_have_degenerate_area_periodic(
                &dcel,
                tol.linear,
                Some(std::f64::consts::TAU),
                None,
            );
        let dcel_adopted = ((!wire_loops_have_degenerate_area(&dcel, tol.linear)
            && (dcel.len() > loops.len() || wire_loops_have_degenerate_area(&loops, tol.linear)))
            || dcel_ring_ok
            || dcel_rim_ok)
            && (!wire_loops_self_cross(&dcel, tol.linear)
                || wire_loops_self_cross(&loops, tol.linear))
            && (!greedy_outer_loops_nested(&dcel, cw_loops)
                || greedy_outer_loops_nested(&loops, cw_loops));
        if dcel_adopted {
            loops = dcel;
            split_coendpoint_loop_arcs(&mut loops, &surface);
        } else {
            // The mirrored turn rule as a legacy fallback: adopt the retry only
            // when it is strictly healthier — more loops and none of the broken
            // signatures.
            let retry =
                build_wire_loops_with_winding(&all_edges, metric, u_periodic, v_periodic, true);
            // Adoption bar: zero degenerate areas, NO NEW broken flags relative to
            // the greedy result, and a strict improvement — either the greedy had
            // degenerate loops (which the retry cleared) or the retry partitions
            // into more loops. `wire_loops_self_cross` is not periodic-aware — a
            // full-period band loop legitimately visits the seam vertex at both
            // unwrapped copies — so it may stay set on both sides; what matters is
            // the retry does not introduce it.
            if !wire_loops_have_degenerate_area(&retry, tol.linear)
                && (!wire_loops_self_cross(&retry, tol.linear)
                    || wire_loops_self_cross(&loops, tol.linear))
                && (!greedy_outer_loops_nested(&retry, cw_loops)
                    || greedy_outer_loops_nested(&loops, cw_loops))
                && (retry.len() > loops.len()
                    || wire_loops_have_degenerate_area(&loops, tol.linear))
            {
                loops = retry;
            }
        }
        // Pinch resolution: a grand-tour loop that revisits a UV vertex is
        // two (or more) regions traced as one — split it there, whichever
        // GREEDY-family builder produced the winning loops. Working in the
        // UNWRAPPED uv keeps the legitimate seam double-visit out (its two
        // copies differ by a period). Zero-area remnants (pure out-and-back
        // excursions) are dropped; the sliver guard below would misclassify
        // them as holes. An ADOPTED DCEL result is exempt: it is already the
        // true subdivision, and its band orbit can revisit the glued seam
        // node at the SAME stored period copy — pinch-shearing there
        // recreates the over-shared wall fragments the trace fixed.
        if !dcel_adopted && wire_loops_self_cross(&loops, tol.linear) {
            let resolved: Vec<Vec<OrientedPCurveEdge>> = loops
                .iter()
                .flat_map(|lp| split_loop_at_pinch_vertices(lp, tol.linear))
                .collect();
            // Adopt only when the split UNCOVERED a region (strictly more
            // loops) and the self-cross cleared. Equal-count adoption (shed
            // remnant only) was tried and REFUTED: an out-and-back remnant
            // can be load-bearing — dropping it on the straight-graze pad
            // wall regressed the lite_pad_graze_fuse fixture to mesh
            // fallback. Downstream reconciliation consumes those remnants.
            if resolved.len() > loops.len() && !wire_loops_self_cross(&resolved, tol.linear) {
                loops = resolved;
            }
        }
    } else if u_periodic
        && !v_periodic
        && !sections.is_empty()
        && matches!(&surface, FaceSurface::Cylinder(_))
    {
        // UNDER-split rescue: a greedy trace can merge regions that the
        // section chains fully separate WITHOUT tripping any broken-loop
        // signature (the lite pad's B-side wall folded its socket-notch strip
        // into the buried band — 2 clean-looking loops where the graph
        // carries 4 regions — and the merged piece then classified as one,
        // deleting the notch strip). The DCEL face trace enumerates the true
        // subdivision; adopt it only when it strictly refines the greedy
        // partition and is clean by every loop-health signature.
        let dcel = build_wire_loops_dcel(&all_edges, metric, u_periodic, v_periodic);
        // This branch is u-periodic by its gate: the pinch splitter is
        // unsafe on the glued seam graph (see the DCEL consult above), so
        // the trace is used as-is. The broken-loop flags are RELATIVE to the
        // greedy result, not absolute — `wire_loops_self_cross` is not
        // periodic-aware, so a valid winding band orbit revisiting the
        // quantized seam vertex would fail an absolute gate and the refined
        // partition (the separated strip) would be rejected.
        if dcel.len() > loops.len()
            && !wire_loops_have_degenerate_area(&dcel, tol.linear)
            && (!wire_loops_self_cross(&dcel, tol.linear)
                || wire_loops_self_cross(&loops, tol.linear))
            && (!greedy_outer_loops_nested(&dcel, cw_loops)
                || greedy_outer_loops_nested(&loops, cw_loops))
        {
            loops = dcel;
        }
    } else if u_periodic
        && !v_periodic
        && !sections.is_empty()
        && original_inner_wires.is_empty()
        && matches!(&surface, FaceSurface::Cone(_))
        && loops_orphan_boundary_edges(
            &loops,
            &all_edges[..n_boundary_edges.min(all_edges.len())],
            tol.linear,
        )
    {
        // Orphaned-rim rescue for a cone lateral (B32 box–cone sibling fuse).
        // A section chain notching ONE rim away from the seam leaves the
        // complement region an annulus: far rim, seam, the notched rim, seam
        // back. The greedy walker closes "seam up → notched rim → seam down"
        // early (both seam uses store the same `u` copy, so the full-period
        // tour reads as raw Δu = 0) and discards the far rim's arcs, and the
        // result then drops that rim and the cap beyond it. The cone arm of
        // the rescue above is gated to the duplicated-ring signature only, so
        // nothing else recovers it. The DCEL trace glues the seam pair as
        // twins, drops the pure-synthetic rim rings as unbounded, and emits
        // the annulus as one zero-winding orbit. Adopt it only when it covers
        // every boundary edge and is clean by the same health bars as the
        // duplicated-ring adoption (period-aware area, no duplicate cover, no
        // new self-cross or nesting); otherwise the greedy result stands.
        let dcel = build_wire_loops_dcel(&all_edges, metric, u_periodic, v_periodic);
        let boundary = &all_edges[..n_boundary_edges.min(all_edges.len())];
        if !loops_orphan_boundary_edges(&dcel, boundary, tol.linear)
            && !wire_loops_duplicate_cover(&dcel, tol.linear)
            && !wire_loops_have_degenerate_area_periodic(
                &dcel,
                tol.linear,
                Some(std::f64::consts::TAU),
                None,
            )
            && (!wire_loops_self_cross(&dcel, tol.linear)
                || wire_loops_self_cross(&loops, tol.linear))
            && (!greedy_outer_loops_nested(&dcel, cw_loops)
                || greedy_outer_loops_nested(&loops, cw_loops))
        {
            loops = dcel;
            split_coendpoint_loop_arcs(&mut loops, &surface);
        }
    }

    // A section chain can meet a concave boundary at a straight continuation.
    // The greedy turn rule follows the old outline and misses the partition.
    // On a planar face with no holes or untouched holes, recover the subdivision
    // without feeding those holes into a hole-less arrangement. The normal
    // hole distribution below retains their original analytic wires.
    if is_plane
        && !holes_integrated
        && sections.len() >= 2
        && !u_periodic
        && !v_periodic
        && (original_inner_wires.is_empty()
            || line_sections_clear_of_round_holes(sections, &original_inner_wires, tol.linear))
    {
        let dcel = build_wire_loops_dcel(&all_edges, metric, false, false);
        if dcel.len() > loops.len()
            && !wire_loops_have_degenerate_area(&dcel, tol.linear)
            && !wire_loops_self_cross(&dcel, tol.linear)
            && !greedy_outer_loops_nested(&dcel, false)
        {
            loops = dcel;
            cw_loops = false;
        }
    }

    // Sections meeting at one point of the boundary of a cylinder patch (a
    // fillet band). The greedy walker arriving there along one section turns
    // onto the other instead of back along the boundary, and tours every
    // region as one loop through that point (#1739: a hole whose wall touches
    // the fillet's spring line leaves two section arcs tangent to that edge
    // at one vertex; the unsplit fillet then classified inside the tool and
    // was dropped, leaving eight free edges). The periodic and planar arms
    // above recover such a trace; a patch that does not wrap had none. The
    // trigger is the failure itself, a loop revisiting a vertex, and the
    // replacement must be strictly healthier: the DCEL trace when it refines
    // the partition cleanly, else the tour split at its pinch vertices.
    if !is_plane
        && !u_periodic
        && !v_periodic
        && sections.len() >= 2
        && original_inner_wires.is_empty()
        && matches!(&surface, FaceSurface::Cylinder(_))
        && wire_loops_self_cross(&loops, tol.linear)
    {
        let dcel = build_wire_loops_dcel(&all_edges, metric, false, false);
        if dcel.len() > loops.len()
            && !wire_loops_have_degenerate_area(&dcel, tol.linear)
            && !wire_loops_self_cross(&dcel, tol.linear)
            && !greedy_outer_loops_nested(&dcel, cw_loops)
        {
            loops = dcel;
        } else {
            let resolved: Vec<Vec<OrientedPCurveEdge>> = loops
                .iter()
                .flat_map(|lp| split_loop_at_pinch_vertices(lp, tol.linear))
                .collect();
            if resolved.len() > loops.len()
                && !wire_loops_have_degenerate_area(&resolved, tol.linear)
                && !wire_loops_self_cross(&resolved, tol.linear)
                && !greedy_outer_loops_nested(&resolved, cw_loops)
            {
                loops = resolved;
            }
        }
    }

    // Classify each loop as outer (positive area) or hole (negative).
    // For loops with curved edges, sample intermediate UV points to get
    // an accurate area -- using only start_uv gives degenerate polygons
    // for 2-edge circles.
    let mut outers: Vec<(Vec<OrientedPCurveEdge>, f64)> = Vec::new();
    let mut holes: Vec<Vec<OrientedPCurveEdge>> = Vec::new();

    let u_per_opt = if u_periodic {
        Some(std::f64::consts::TAU)
    } else {
        None
    };
    let v_per_opt = if v_periodic {
        Some(std::f64::consts::TAU)
    } else {
        None
    };

    // For periodic faces with section edges, use structural classification
    // instead of signed area. Band loops (containing seam + section edges)
    // are outer wires. Circle-only self-loops are holes. Signed area on
    // periodic surfaces is unreliable because UV wraps around the period.
    //
    // A PARTIAL analytic band (a non-periodic cylinder/cone quarter, e.g. a
    // rounded-rect corner) split boundary-to-boundary by a section CHAIN
    // produces two complementary bands that wind OPPOSITELY in UV (they share
    // the chain with flipped orientation), so the signed-area rule calls the
    // reversed one a hole and nests it inside the other. Both are genuine
    // sub-faces. The opposite-winding signature distinguishes this from a
    // genuinely nested band/hole (which winds the SAME way as its container,
    // e.g. a single plane×corner-cylinder lip section whose two seam-bounded
    // loops are both positive): only when two seam-carrying loops have
    // OPPOSITE-sign effective areas is the negative one a flipped band rather
    // than a hole. (An arc-only interior loop — no seam Line — is always a
    // hole.) For periodic bands the existing seam-based structural rule still
    // applies unconditionally.
    let loop_eff_area = |wl: &[OrientedPCurveEdge]| -> f64 {
        let pts = sample_wire_loop_uv_periodic(wl, u_per_opt, v_per_opt);
        let raw = signed_area_2d(&pts);
        if cw_loops { -raw } else { raw }
    };
    let has_seam_and_arc = |wl: &[OrientedPCurveEdge]| -> bool {
        wl.iter().any(|e| matches!(e.curve_3d, EdgeCurve::Line))
            && wl.iter().any(|e| !matches!(e.curve_3d, EdgeCurve::Line))
    };
    let partial_band_chain_split = !is_plane
        && !u_periodic
        && matches!(surface, FaceSurface::Cylinder(_) | FaceSurface::Cone(_))
        && !sections.is_empty()
        && {
            // Require a positive AND a negative seam+arc loop (the flipped pair).
            let mut has_pos = false;
            let mut has_neg = false;
            for wl in &loops {
                if has_seam_and_arc(wl) {
                    let a = loop_eff_area(wl);
                    if a > 0.0 {
                        has_pos = true;
                    } else if a < 0.0 {
                        has_neg = true;
                    }
                }
            }
            has_pos && has_neg
        };
    let use_structural_classification =
        (u_periodic || partial_band_chain_split) && !sections.is_empty();

    // Whether a loop edge is one of the face's boundary edges (either way
    // round), for the structural classification below.
    let on_boundary = |e: &OrientedPCurveEdge| -> bool {
        let close = tol.linear * 10.0;
        all_edges[..n_boundary_edges].iter().any(|b| {
            ((b.start_3d - e.start_3d).length() < close && (b.end_3d - e.end_3d).length() < close)
                || ((b.start_3d - e.end_3d).length() < close
                    && (b.end_3d - e.start_3d).length() < close)
        })
    };
    for wire_loop in loops {
        if use_structural_classification {
            // Structural: a loop containing both Line edges (seam) and
            // non-Line edges (section arcs / circles) is a band = outer.
            let has_line = wire_loop
                .iter()
                .any(|e| matches!(e.curve_3d, EdgeCurve::Line));
            let has_nonline = wire_loop
                .iter()
                .any(|e| !matches!(e.curve_3d, EdgeCurve::Line));
            // A region loop on a periodic lateral runs along boundary rims
            // and up and down section verticals. Those verticals are
            // straight rulings on a cylinder, which the Line test reads,
            // but curved on a cone met by a cylinder (a boss flush on a
            // chamfered base): the band beyond the seam then had no Line
            // edge at all and was filed as a hole of the wedge under the
            // boss. A loop that mixes boundary edges with section edges is
            // a region either way; only a loop of sections alone encloses
            // a hole.
            let has_boundary = wire_loop.iter().any(&on_boundary);
            let has_section = wire_loop.iter().any(|e| !on_boundary(e));
            if (has_line && has_nonline) || (has_boundary && has_section) {
                outers.push((wire_loop, 1.0)); // area placeholder
            } else {
                holes.push(wire_loop);
            }
        } else {
            // Plane faces: classify on the arc-true via-frame polygon. The
            // pcurve sampler chords Circle2D arcs and can fold
            // reversed-boundary arcs, flipping the SIGN for a thin band
            // between two near-parallel arcs (the crescent between a bin
            // bottom's corner arc and a base socket outline): the correctly
            // wound band then classifies as a hole and the adjacent-region
            // promotion below inverts it — a same-sense shell defect. Same
            // rationale as the via-frame switch in the nesting test.
            let pts = if is_plane {
                sampling::sample_wire_loop_uv_via_frame(&wire_loop, frame)
            } else {
                sample_wire_loop_uv_periodic(&wire_loop, u_per_opt, v_per_opt)
            };
            let area = if cw_loops {
                -signed_area_2d(&pts)
            } else {
                signed_area_2d(&pts)
            };
            // Sliver guard: a loop enclosing less area than a tol-wide band
            // along its own perimeter is degenerate — e.g. an arc traversed
            // forward then backward when a coplanar partner's boundary
            // coincides with the face's own corner arc. Classifying it as
            // outer creates a zero-area face; as hole, a spurious inner wire.
            // A thin loop whose edges part by more than the tolerance is a
            // region, though: the lens a boss 2e-7 past a block side leaves
            // between the side's chord and the boss rim.
            let mut perimeter: f64 = pts.windows(2).map(|w| (w[1] - w[0]).length()).sum();
            if let (Some(first), Some(last)) = (pts.first(), pts.last()) {
                perimeter += (*last - *first).length();
            }
            if area.abs() <= perimeter * tol.linear
                && (!is_plane || loop_retraces_itself(&wire_loop, tol.linear))
            {
                continue;
            }
            if area > 0.0 {
                outers.push((wire_loop, area));
            } else {
                holes.push(wire_loop);
            }
        }
    }

    // Periodic structural classification normally treats an arc-only loop as
    // a hole because ordinary bands also carry their seam Lines.  A
    // Steinmetz lens is the exception: its exact ellipse arcs close a genuine
    // region wholly away from the seam.  Promote only loops that remain
    // outside every seam-carrying band under every adjacent periodic
    // translate.  A real bore outline is nested under one of those
    // translates and therefore stays a hole.
    if use_structural_classification && !outers.is_empty() && !holes.is_empty() {
        let outer_uv: Vec<Vec<Point2>> = outers
            .iter()
            .map(|(wire, _)| sample_wire_loop_uv_periodic(wire, u_per_opt, v_per_opt))
            .collect();
        let u_shifts = u_per_opt.map_or_else(|| vec![0.0], |period| vec![-period, 0.0, period]);
        let v_shifts = v_per_opt.map_or_else(|| vec![0.0], |period| vec![-period, 0.0, period]);
        let mut promoted = Vec::new();

        holes.retain(|hole| {
            if !hole
                .iter()
                .all(|edge| matches!(edge.curve_3d, EdgeCurve::Ellipse(_)))
            {
                return true;
            }
            let points = sample_wire_loop_uv_periodic(hole, u_per_opt, v_per_opt);
            if points.len() < 3 {
                return true;
            }
            let mut perimeter: f64 = points.windows(2).map(|w| (w[1] - w[0]).length()).sum();
            if let (Some(first), Some(last)) = (points.first(), points.last()) {
                perimeter += (*last - *first).length();
            }
            if signed_area_2d(&points).abs() <= perimeter * tol.linear {
                return true;
            }

            let nested_somewhere = outer_uv.iter().any(|outer| {
                u_shifts.iter().any(|&du| {
                    v_shifts.iter().any(|&dv| {
                        let shifted: Vec<Point2> = points
                            .iter()
                            .map(|point| Point2::new(point.x() + du, point.y() + dv))
                            .collect();
                        loop_containment(&shifted, outer) != LoopContainment::Outside
                    })
                })
            });
            if nested_somewhere {
                true
            } else {
                promoted.push(hole.clone());
                false
            }
        });

        for mut region in promoted {
            if loop_eff_area(&region) < 0.0 {
                region.reverse();
                for edge in &mut region {
                    std::mem::swap(&mut edge.start_uv, &mut edge.end_uv);
                    std::mem::swap(&mut edge.start_3d, &mut edge.end_3d);
                    edge.forward = !edge.forward;
                }
            }
            outers.push((region, 1.0));
        }
    }

    // If all loops are CW (negative area), the winding is reversed. Promote
    // the LARGEST-area loop as the outer — promoting whichever loop the wire
    // builder happened to trace first is order-dependent: when a down-facing
    // annulus (a lip's base ring) traces throat-first, the throat became the
    // "outer", the outline was then separately promoted by the nesting pass,
    // and the throat was never re-attached as a hole — two hole-less regions
    // whose spurious full disc capped the bin interior (the mid-cell-dividers
    // lip fuse: 3-way shared ring edge → open hole shell → mesh fallback).
    if !use_structural_classification && outers.is_empty() && !holes.is_empty() {
        for hole in &mut holes {
            hole.reverse();
            for edge in hole.iter_mut() {
                std::mem::swap(&mut edge.start_uv, &mut edge.end_uv);
                std::mem::swap(&mut edge.start_3d, &mut edge.end_3d);
                edge.forward = !edge.forward;
            }
        }
        let areas: Vec<f64> = holes
            .iter()
            .map(|h| signed_area_2d(&sample_wire_loop_uv_periodic(h, u_per_opt, v_per_opt)))
            .collect();
        let largest = areas
            .iter()
            .enumerate()
            .max_by(|a, b| {
                a.1.abs()
                    .partial_cmp(&b.1.abs())
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .map_or(0, |(i, _)| i);
        let area = areas[largest];
        outers.push((holes.remove(largest), area));
    }

    // A negative-area loop is only a true hole if it is geometrically NESTED
    // inside an outer loop. When a plane face is split by a single section line
    // into two side-by-side regions, the wire builder can hand back the second
    // region wound CW (negative area) even though it is ADJACENT, not nested
    // (e.g. the above-vs-below halves of a notch-straddle tool face split at the
    // wall-top line). Loops come from a planar subdivision, so containment is
    // decidable from the whole sampled boundary ([`loop_containment`]); a loop
    // is promoted to a region only when it has points STRICTLY outside every
    // outer. A single interior probe was tried and fails on thin regions — the
    // crescent between a bin bottom's corner arc and a base socket outline's
    // chamfer is ~0.1 mm wide, and the probe slips across the shared boundary
    // into the adjacent socket region, wrongly keeping the crescent as a hole
    // there (the socket-assembly fuse's free edges at every bin corner).
    // `BoundaryCoincident` loops (re-traces of a sibling outline, woven from
    // kept whole-edge duplicate sections) must NOT be promoted: they stay
    // holes so the matching below threads their edges through the split — the
    // shelled-cup lip fuse regresses if they become regions or are dropped.
    if !use_structural_classification && !outers.is_empty() && !holes.is_empty() {
        // Plane faces: arc-true via-frame polygons. The pcurve sampler chords
        // Circle2D arcs (and can fold reversed-boundary arcs), so a hole whose
        // corner arcs poke past the outer's chord-approximated corners read as
        // "outside" and got promoted — a lip base annulus lost its throat hole
        // and the spurious full disc capped the bin interior (the
        // mid-cell-dividers lip fuse).
        // A promoted hole runs 0.1 inside a rim stored as one closed edge (a
        // collar cap's r 21.35 rim round internal gear roots), which eight
        // samples make an octagon that the hole pokes out of.
        let closed_samples = if touched_hole_promoted { 64 } else { 8 };
        let sample_loop = |wl: &[OrientedPCurveEdge]| -> Vec<Point2> {
            if is_plane {
                sampling::sample_wire_loop_uv_via_frame_closed(wl, frame, closed_samples)
            } else {
                sample_wire_loop_uv(wl)
            }
        };
        let outer_uv: Vec<Vec<Point2>> = outers.iter().map(|(w, _)| sample_loop(w)).collect();
        let mut promoted: Vec<Vec<OrientedPCurveEdge>> = Vec::new();
        holes.retain(|hole| {
            let hole_pts = sample_loop(hole);
            if hole_pts.len() < 3 {
                return true;
            }
            let nested = outer_uv.iter().zip(&outers).any(|(o, (outer, _))| {
                match loop_containment(&hole_pts, o) {
                    LoopContainment::Outside => false,
                    LoopContainment::Nested => true,
                    // The boundary band is scale-relative (1e-6 of the
                    // outline's diagonal), so a lens 1e-6 thick cut off a
                    // disc by a chord reads as lying on the outline. A
                    // re-trace's edges are all the outline's own; a hole
                    // never shares an edge with its outer. A loop sharing
                    // some edges but not all is the region beside it.
                    LoopContainment::BoundaryCoincident => {
                        !shares_part_of_outline(hole, outer, tol.linear)
                    }
                }
            });
            if nested {
                true
            } else {
                promoted.push(hole.clone());
                false
            }
        });
        for mut region in promoted {
            region.reverse();
            for edge in &mut region {
                std::mem::swap(&mut edge.start_uv, &mut edge.end_uv);
                std::mem::swap(&mut edge.start_3d, &mut edge.end_3d);
                edge.forward = !edge.forward;
            }
            let pts: Vec<Point2> = sample_wire_loop_uv(&region);
            let area = signed_area_2d(&pts).abs();
            outers.push((region, area));
        }
    }

    let mut sub_faces = Vec::new();
    for (outer_wire, _area) in outers {
        sub_faces.push(SplitSubFace {
            surface: surface.clone(),
            outer_wire,
            inner_wires: Vec::new(),
            reversed,
            parent: face_id,
            rank,
            precomputed_interior: None,
        });
    }

    // Simple hole matching: each hole goes to the outer that contains its
    // first vertex (via 2D point-in-polygon), with a first-sub-face fallback.
    // Deliberately NOT the whole-boundary [`loop_containment`] criterion the
    // promotion pass uses: a `BoundaryCoincident` hole (the woven image of a
    // kept whole-edge re-trace section, every point ON a sibling outline)
    // must not be attached to the outline it duplicates — that pairs the
    // outline with itself as a zero-area annulus and the shelled-cup lip fuse
    // loses its lip (whole-boundary matching, strict-interior matching, and
    // dropping such holes were each tried; all three regress
    // gridfinity_d4_full_1x1_bin). The first-vertex probe lands those loops in
    // the surrounding region, threading their edges through the rebuild.
    let qscale = 1.0 / tol.linear;
    let loop_key = move |wl: &[OrientedPCurveEdge]| -> Vec<(u8, QKey3, (i64, i64, i64))> {
        let q = |p: Point3| -> (i64, i64, i64) {
            (
                (p.x() * qscale).round() as i64,
                (p.y() * qscale).round() as i64,
                (p.z() * qscale).round() as i64,
            )
        };
        let mut keys: Vec<_> = wl
            .iter()
            .map(|e| {
                let (a, b) = (q(e.start_3d), q(e.end_3d));
                let endpoints = if a <= b { (a, b) } else { (b, a) };
                let tag = match e.curve_3d {
                    EdgeCurve::Line => 0,
                    EdgeCurve::Circle(_) => 1,
                    EdgeCurve::Ellipse(_) => 2,
                    EdgeCurve::NurbsCurve(_) => 3,
                    EdgeCurve::Hyperbola(_) => 4,
                    EdgeCurve::Parabola(_) => 5,
                };
                let midpoint = q(evaluate_edge_at_t(
                    &e.curve_3d,
                    e.start_3d,
                    e.end_3d,
                    e.traversal_domain(),
                    0.5,
                ));
                (tag, endpoints, midpoint)
            })
            .collect();
        keys.compact_sort_unstable();
        keys
    };
    for hole in holes {
        if let Some(first_pt) = hole.first().map(|e| e.start_uv) {
            let hole_key = loop_key(&hole);
            let mut assigned = false;
            let mut fallback_idx: Option<usize> = None;
            for (i, sf) in sub_faces.iter_mut().enumerate() {
                // Never attach a hole to the sub-face whose outer wire IS the
                // hole's own geometry (the reversed twin of a section loop):
                // the first-vertex probe sits exactly ON that boundary and
                // float jitter in the strict ray-cast can land it "inside",
                // pairing the outline with itself as a zero-area bubble (the
                // custom-shape lip ring lost its cap this way). Skipping the
                // twin sends the hole to the true enclosing region, which is
                // the documented intent of the first-vertex probe.
                if loop_key(&sf.outer_wire) == hole_key {
                    continue;
                }
                if fallback_idx.is_none() {
                    fallback_idx = Some(i);
                }
                let outer_pts = sample_wire_loop_uv(&sf.outer_wire);
                // A promoted hole's every vertex sits on some tooth space's
                // outline, so its first vertex can land in one; it belongs to
                // the region it lies inside, not one it lies wholly outside.
                if super::classify_2d::point_in_polygon_2d(first_pt, &outer_pts)
                    && !(touched_hole_promoted
                        && loop_containment(&sample_wire_loop_uv(&hole), &outer_pts)
                            == LoopContainment::Outside)
                {
                    sf.inner_wires.push(hole.clone());
                    assigned = true;
                    break;
                }
            }
            if !assigned && let Some(i) = fallback_idx {
                sub_faces[i].inner_wires.push(hole);
            }
        }
    }

    // Distribute original inner wires (holes from the source face) to sub-faces.
    // Each hole is assigned to the sub-face whose outer wire contains its
    // interior sample point (a point inside the hole's enclosed area, not
    // its first vertex — that vertex often sits exactly on a sub-face
    // boundary when the split passes through it, and `point_in_polygon_2d`'s
    // strict ray-cast returns false for every sub-face). If no sub-face
    // claims the hole — degenerate UV sample, hole straddling multiple
    // sub-faces, etc. — fall back to the largest-area sub-face. A warning
    // fires for the fallback so the case stays visible; what we never do is
    // silently drop the hole as the earlier code did.
    if !original_inner_wires.is_empty() && !holes_integrated {
        let largest_sub_face_idx = |sub_faces: &[SplitSubFace]| -> Option<usize> {
            sub_faces
                .iter()
                .enumerate()
                .max_by(|(_, a), (_, b)| {
                    let area_a =
                        super::classify_2d::signed_area_2d(&sample_wire_loop_uv(&a.outer_wire))
                            .abs();
                    let area_b =
                        super::classify_2d::signed_area_2d(&sample_wire_loop_uv(&b.outer_wire))
                            .abs();
                    area_a
                        .partial_cmp(&area_b)
                        .unwrap_or(std::cmp::Ordering::Equal)
                })
                .map(|(i, _)| i)
        };

        // Pre-sample each sub-face's outer wire in UV once, plus a guaranteed
        // interior point. Reused below to resolve nesting between sub-faces.
        let sub_outer_uv: Vec<Vec<Point2>> = sub_faces
            .iter()
            .map(|sf| sample_wire_loop_uv(&sf.outer_wire))
            .collect();
        let sub_interior: Vec<Point2> = sub_outer_uv
            .iter()
            .map(|pts| super::classify_2d::sample_interior_point(pts))
            .collect();

        for hole in &original_inner_wires {
            let hole_pts = sample_wire_loop_uv(hole);
            let assigned = if hole_pts.len() >= 3 {
                let probe = super::classify_2d::sample_interior_point(&hole_pts);
                // Assign the hole to the INNERMOST sub-face that contains it.
                // A section can split a holed face into nested annular regions
                // (e.g. a lip-bottom ring ext 15->21 cut at ext 19 yields rings
                // 15->19 and 19->21); the original ext-15 hole lies inside both
                // the ext-21 outer wire and the ext-19 ring, but belongs to the
                // inner (ext-19) region. Pick by mutual containment rather than
                // UV area: `sample_wire_loop_uv` can under-measure a rounded
                // arc wire's area, so an outer ring's polygon area can read
                // smaller than the ring it encloses. Point-in-polygon nesting
                // is robust to that sampling error. The innermost containing
                // sub-face is the one whose own interior point lies inside the
                // most other containing sub-faces.
                let containing: Vec<usize> = (0..sub_faces.len())
                    .filter(|&i| super::classify_2d::point_in_polygon_2d(probe, &sub_outer_uv[i]))
                    .collect();
                let best = containing.iter().copied().max_by_key(|&i| {
                    containing
                        .iter()
                        .filter(|&&j| {
                            j != i
                                && super::classify_2d::point_in_polygon_2d(
                                    sub_interior[i],
                                    &sub_outer_uv[j],
                                )
                        })
                        .count()
                });
                best.map(|i| sub_faces[i].inner_wires.push(hole.clone()))
            } else {
                None
            };
            if assigned.is_some() {
                continue;
            }
            // Fallback path: degenerate sample OR no sub-face contained the
            // probe point. Attach to the largest sub-face so the geometry is
            // preserved.
            let reason = if hole_pts.len() < 3 {
                "produced a degenerate UV sample (<3 pts)"
            } else {
                "did not contain-test in any sub-face"
            };
            log::warn!(
                "face_splitter: hole with {} edges {reason}; attaching to largest sub-face \
                 as fallback",
                hole.len()
            );
            if let Some(idx) = largest_sub_face_idx(&sub_faces) {
                sub_faces[idx].inner_wires.push(hole.clone());
            }
        }
    }

    // Holes-integrated loops fallback. The arrangement happy path
    // (`arrangement_regions_from_combined`) attaches the passthrough holes
    // (openings no section touched, deliberately kept out of the woven
    // arrangement to preserve their exact arc geometry) before returning. When
    // that path is SKIPPED — the arrangement returned `None` on a degenerate
    // weave (e.g. a woven-hole arc endpoint coinciding with another woven edge
    // chord trips the arc-split bail) — execution falls through to this loops
    // path, where the `!holes_integrated`-gated distribution above does not
    // fire. Without this, the passthrough holes are silently dropped. The woven
    // holes are already carried here via `all_edges` (their edges were extended
    // in and the wire builder traces them), so only the passthrough set needs
    // re-attaching. `attach_whole_holes` never drops — it falls back to the
    // largest sub-face when no sub-face contains a hole's interior probe.
    //
    // No dedicated regression test: reaching this branch needs the woven
    // arrangement to bail to `None` (an exact arc-endpoint/chord coincidence
    // deep in `arrangement_regions_from_inputs`) WHILE passthrough holes exist,
    // a degenerate float-coincident internal state not feasibly constructible
    // from the public solid API. The reused `attach_whole_holes` never-drop
    // contract is exercised by the happy path (`dovetail_tongue_groove_cut_inmem`).
    if holes_integrated && !passthrough_inner_wires.is_empty() {
        attach_whole_holes(&mut sub_faces, &passthrough_inner_wires);
    }

    Ok(sub_faces)
}

/// Whether a face is a cylinder/cone lateral wall carrying CURVED inner-wire
/// loops — the lens-hole signature (a closed Circle/Ellipse/NURBS edge where
/// another quadric crosses the wall). For these the generic `interior_point_3d`
/// /`sample_face_interior` fallbacks are unsafe: each lens loop is a single
/// closed edge with a degenerate start/end UV, so the assembled hole polygon is
/// unusable and a generic sample can land inside the removed lens. The dedicated
/// `cylinder_cone_remainder_interior` handles them; when even its dense grid
/// finds no contained point, the analytic split must abort to mesh rather than
/// classify the wall from inside the removed region.
pub fn face_has_curved_lens_holes(topo: &Topology, face_id: FaceId) -> bool {
    use remus_topology::edge::EdgeCurve;
    let Ok(face) = topo.face(face_id) else {
        return false;
    };
    if !matches!(
        face.surface(),
        FaceSurface::Cylinder(_) | FaceSurface::Cone(_)
    ) {
        return false;
    }
    face.inner_wires().iter().any(|&wid| {
        topo.wire(wid).is_ok_and(|wire| {
            // The degenerate lens hole is a SINGLE closed curved edge (the seam
            // ellipse). A regular curved hole (e.g. a drilled bore) has multiple
            // edges and a working generic interior — don't force it to mesh.
            let [oe] = wire.edges() else {
                return false;
            };
            topo.edge(oe.edge()).is_ok_and(|e| {
                matches!(
                    e.curve(),
                    EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) | EdgeCurve::NurbsCurve(_)
                )
            })
        })
    })
}

/// A plane sub-face's interior sample read again from denser samples of its
/// curved edges when the sample from eight samples per edge does not clear
/// that polygon by twice the chords' measured deviation from their curves.
///
/// A thin region between two curved edges (the lens two nearly parallel
/// spline prisms leave on a cap between neighbouring wall crossings, a few
/// ten-thousandths wide) can be narrower than the sagitta of its chords: the
/// polygon's interior then lies partly outside the region, its sample landed
/// in the neighbouring material, and the lens was classified with it and left
/// out of the shell. Each refinement quadruples the samples on every curved
/// edge, up to 512; the first sample that clears its polygon by twice that
/// polygon's measured deviation is taken. `None` when the first sample already
/// clears it (it is kept as it was), when the wire has no curved edge, or when
/// no refinement clears it.
#[cfg(not(target_arch = "wasm32"))]
fn plane_interior_clear_of_chords(
    wire: &[OrientedPCurveEdge],
    frame: &PlaneFrame,
    sample: Point2,
) -> Option<Point2> {
    use super::classify_2d::{distance_to_polygon_boundary, point_in_polygon_2d};
    // The refinement scans the whole polygon once per candidate chord; keep
    // it to faces whose densest polygon stays small.
    const MAX_POINTS: usize = 1 << 15;
    let clears = |uv: Point2, pts: &[Point2], deviation: f64| {
        point_in_polygon_2d(uv, pts) && distance_to_polygon_boundary(uv, pts) > 2.0 * deviation
    };
    // Cap the work before evaluating any new points. Each straight
    // edge contributes one point and each curve contributes the full grid.
    let curved = wire
        .iter()
        .filter(|edge| !matches!(edge.curve_3d, EdgeCurve::Line))
        .count();
    let fits =
        |n: usize| (wire.len() - curved).saturating_add(curved.saturating_mul(n)) <= MAX_POINTS;
    if curved == 0 || !fits(8) {
        return None;
    }
    let (pts, deviation) = sampling::sample_wire_loop_uv_via_frame_measured(wire, frame, 8);
    if deviation == 0.0 || clears(sample, &pts, deviation) {
        return None;
    }
    for samples in [32, 128, 512] {
        if !fits(samples) {
            return None;
        }
        let (pts, deviation) =
            sampling::sample_wire_loop_uv_via_frame_measured(wire, frame, samples);
        let uv = sample_interior_point(&pts);
        if clears(uv, &pts, deviation) {
            return Some(uv);
        }
    }
    None
}

/// Whether a plane cell trimmed by `edge` has its interior sample read again
/// by [`plane_interior_clear_of_chords`]: a spline, or a conic other than a
/// circle (the ellipse, parabola or hyperbola a plane cuts from a cylinder or
/// cone it crosses at a slant).
///
/// A noncircular conic bows past its eight-sample chords like a spline: a
/// box face crossing an inclined frustum leaves a strip about 0.76 wide
/// between an ellipse arc and the box's edge, whose chords miss the arc by
/// 1.25e-2, and the polygon's centroid landed 4.2e-3 past the arc, in the
/// neighbouring material, so the strip was classified with it and the
/// union refused. Cells bounded only by lines and circles keep their
/// first sample. A circular rim can be a tangent contact (a boss tangent to a
/// block side) whose original material witness must stand.
#[cfg(not(target_arch = "wasm32"))]
const fn retries_plane_witness(edge: &OrientedPCurveEdge) -> bool {
    match edge.curve_3d {
        EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Parabola(_)
        | EdgeCurve::Hyperbola(_) => true,
        EdgeCurve::Line | EdgeCurve::Circle(_) => false,
    }
}

/// Get a point guaranteed inside a sub-face's outer wire (in UV space),
/// not inside any inner wire (hole), then evaluate it to 3D via the surface.
#[allow(clippy::too_many_lines)]
pub fn interior_point_3d(sub_face: &SplitSubFace, frame: Option<&PlaneFrame>) -> Point3 {
    if let Some(point) = cone_apex_cap_interior(sub_face) {
        return point;
    }
    if sub_face.inner_wires.is_empty()
        && !sub_face.outer_wire.is_empty()
        && sub_face
            .outer_wire
            .iter()
            .all(|edge| matches!(edge.curve_3d, EdgeCurve::NurbsCurve(_)))
        && let Some(point) =
            special_cases::sphere_closed_loop_interior(&sub_face.surface, &sub_face.outer_wire)
    {
        return point;
    }
    if let Some(point) = sphere_band::sphere_band_interior(sub_face) {
        return point;
    }

    // For a lateral analytic band (cylinder/cone), the section edges' pcurves
    // can evaluate to a different 2pi window than the boundary edges' stored
    // (already-unwrapped) UV — e.g. a rounded-rect corner band split by a
    // faceted ramp, whose staircase arc pcurves land near u=pi while the seam
    // Lines sit near u=3pi. The two windows differ by 2pi, so the assembled UV
    // polygon self-crosses and `point_in_polygon_2d` mislabels the interior
    // sample (it ends up on the wrong side of the section). Unwrapping the
    // sampled points to one continuous u-window first makes the polygon simple
    // again so the centroid/edge-walk interior point is geometrically valid.
    let pts_2d = if matches!(
        &sub_face.surface,
        FaceSurface::Cone(_) | FaceSurface::Cylinder(_)
    ) {
        let (u_period, v_period) = super::pcurve_compute::surface_periods(&sub_face.surface);
        sample_wire_loop_uv_periodic(&sub_face.outer_wire, u_period, v_period)
    } else if let (FaceSurface::Plane { .. }, Some(f)) = (&sub_face.surface, frame) {
        // Plane faces with a frame: sample the 3D curves, never the pcurves.
        // A wire can mix pcurve orientation conventions (reversed boundary
        // arcs vs section arcs), and a convention-blind pcurve sampler folds
        // thin regions (a socket-outline corner crescent) into self-crossing
        // polygons whose "interior" point lands in the neighboring region —
        // misclassifying the sub-face and dropping it from the result.
        sampling::sample_wire_loop_uv_via_frame(&sub_face.outer_wire, f)
    } else {
        sample_wire_loop_uv(&sub_face.outer_wire)
    };
    let mut interior_uv = sample_interior_point(&pts_2d);
    #[cfg(not(target_arch = "wasm32"))]
    if let (FaceSurface::Plane { .. }, Some(f)) = (&sub_face.surface, frame)
        && sub_face.inner_wires.is_empty()
        && sub_face.outer_wire.iter().any(retries_plane_witness)
        && let Some(uv) = plane_interior_clear_of_chords(&sub_face.outer_wire, f, interior_uv)
    {
        interior_uv = uv;
    }

    // Periodic lateral walls (cone/cylinder): the closed boundary circles
    // share a seam, and `sample_wire_loop_uv` can emit a lopsided uv polygon
    // (most samples clustered on one bounding circle, plus seam-wrapped u
    // values outside [0, 2pi)). `sample_interior_point` is then pulled onto a
    // v-extreme — i.e. onto a bounding circle. For a flush/coincident cap that
    // circle is the shared rim with the opposing solid, so the classifier
    // samples exactly on the boundary and misclassifies the wall (dropping the
    // cavity face on a Cut). Snap v to the axial midpoint, which is interior
    // between the two bounding circles at the sampled u. Mirrors the
    // sphere-cap fix above.
    // Prefer a clear local chord if the middle meets the boundary. See
    // `axial_middle_sample`.
    if matches!(
        &sub_face.surface,
        FaceSurface::Cone(_) | FaceSurface::Cylinder(_)
    ) {
        interior_uv = super::classify_2d::axial_middle_sample(interior_uv, &pts_2d);
    }

    // Sphere cap fix: sphere sub-faces with degenerate UV boundaries (thin
    // strip at constant v) need the interior UV offset toward the pole.
    // The outer wire of a sphere cap maps to a horizontal line in UV,
    // producing a near-zero-area polygon whose centroid lies on the boundary.
    if let FaceSurface::Sphere(_) = &sub_face.surface
        && !pts_2d.is_empty()
    {
        let v_min = pts_2d.iter().map(|p| p.y()).fold(f64::INFINITY, f64::min);
        let v_max = pts_2d
            .iter()
            .map(|p| p.y())
            .fold(f64::NEG_INFINITY, f64::max);
        if (v_max - v_min) < 0.1 {
            let v_boundary = (v_min + v_max) * 0.5;
            let u_center = pts_2d.iter().map(|p| p.x()).sum::<f64>() / pts_2d.len() as f64;

            // A band sub-face's outer wire sits at the equator (v ≈ 0) for
            // BOTH hemispheres, so its v-sign cannot say which hemisphere the
            // band covers. The hole (the cut tunnel rim) carries that sign:
            // aim the interior into the annular ring between the equator and
            // the hole. Without a hole the strip is a polar cap whose own
            // v-sign points at the enclosed pole.
            let hole_v: Option<f64> = {
                let vs: Vec<f64> = sub_face
                    .inner_wires
                    .iter()
                    .flatten()
                    .map(|e| 0.5 * (e.start_uv.y() + e.end_uv.y()))
                    .collect();
                vs.iter()
                    .copied()
                    .max_by(|a, b| a.abs().total_cmp(&b.abs()))
            };
            let target_v = match hole_v {
                Some(hv) if (hv - v_boundary).abs() > 1e-9 => 0.5 * (v_boundary + hv),
                _ => {
                    let v_pole = if v_boundary >= 0.0 {
                        std::f64::consts::FRAC_PI_2
                    } else {
                        -std::f64::consts::FRAC_PI_2
                    };
                    0.5 * (v_boundary + v_pole)
                }
            };
            interior_uv = Point2::new(u_center, target_v);
        }
    }

    // If the point falls inside a hole, find a point between the outer wire
    // and the nearest hole boundary. (`find_point_outside_holes` steps inward
    // in small increments so it lands in a thin ring rather than overshooting
    // back into the hole.) For a planar face with holes, a centroid sampled
    // from an under-resolved outer-wire polygon can sit on the wrong side of a
    // thin annular ring even when it is not strictly inside a hole, so always
    // re-derive the interior point from the ring between outer and holes.
    //
    // A bounding-shape proxy must NOT be used for the hole test: a circle
    // around the hole centroid wildly over-covers an elongated/rectangular
    // hole (a cavity opening), flagging a legitimate thin-rim point as
    // "inside" and then displacing it to the farthest corner — which on a
    // multi-hole frame (two adjacent cavities sharing a divider) lands inside
    // the OTHER hole and silently drops the whole frame face. The accurate
    // `is_inside_any_hole` UV point-in-polygon test avoids that.
    if matches!(&sub_face.surface, FaceSurface::Plane { .. }) && !sub_face.inner_wires.is_empty() {
        interior_uv = find_point_outside_holes(&pts_2d, &sub_face.inner_wires, frame);
    } else if is_inside_any_hole(&interior_uv, &sub_face.inner_wires) {
        interior_uv = find_point_outside_holes(&pts_2d, &sub_face.inner_wires, frame);
    }

    // Evaluate back to 3D.
    if let Some(p) = sub_face.surface.evaluate(interior_uv.x(), interior_uv.y()) {
        return p;
    }

    // For plane faces, evaluate via PlaneFrame.
    if let FaceSurface::Plane { normal, .. } = &sub_face.surface {
        if let Some(f) = frame {
            return f.evaluate(interior_uv.x(), interior_uv.y());
        }
        let wire_pts: Vec<Point3> = sub_face.outer_wire.iter().map(|e| e.start_3d).collect();
        let f = PlaneFrame::from_plane_face(*normal, &wire_pts);
        return f.evaluate(interior_uv.x(), interior_uv.y());
    }

    // Last resort: average of 3D endpoints.
    let sum: Point3 = sub_face
        .outer_wire
        .iter()
        .fold(Point3::new(0.0, 0.0, 0.0), |acc, e| {
            acc + (e.start_3d - Point3::new(0.0, 0.0, 0.0))
        });
    let n = sub_face.outer_wire.len() as f64;
    Point3::new(sum.x() / n, sum.y() / n, sum.z() / n)
}

/// Are several CLOSED section curves on a plane face pairwise separate — each
/// bounding its own disc, none straddling another?
///
/// Every section here is already known to be a closed curve, so each one is a
/// complete loop on its own and `split_face_with_internal_loops` can carve one
/// disc per loop. That reading only holds when the loops don't cross: two
/// overlapping loops (a deepened pocket) need the wire builder's arrangement
/// instead. Strict nesting is fine — a section circle wholly inside another,
/// or an inner wire wholly inside a section circle (a coaxial tube cut into
/// a ring gear's web: two rim circles around the tooth outline). The
/// internal-loops path nests those regions itself and moves an enclosed hole
/// to its innermost loop.
///
/// The test is deliberately conservative — anything it cannot prove separate
/// falls through to the generic path unchanged. A circle (a section, or an
/// inner wire made of arcs of one circle) is compared as its disc: two discs
/// are disjoint exactly when their centres lie farther apart than the sum of
/// their radii, and a disc lies inside the convex outer outline when its
/// centre is inside and farther from the outline than its radius. Every other
/// outline is compared by 2D bounding box, where disjoint boxes prove disjoint
/// discs. A single loop passes vacuously, which is the behaviour this gate
/// replaced.
///
/// Boxes alone are not enough for circles. A disc's box reaches past the disc
/// at the four diagonal corners, so two discs on a 45° diagonal of each other
/// have overlapping boxes while the discs stay well apart: a flange's bolt
/// hole at 45° beside the r24 hub opening of its rim cap (box corner at
/// 21 < 24 on both axes, disc gap 7) fell to the wire builder, which wove the
/// holes into one sub-face and failed the cut.
fn plane_closed_loops_separate(
    sections: &[SectionEdge],
    frame: &PlaneFrame,
    boundary: &[OrientedPCurveEdge],
    inner_wires: &[Vec<OrientedPCurveEdge>],
    tol: f64,
) -> bool {
    type Bounds = (f64, f64, f64, f64);

    let point_bounds = |points: &[Point3]| -> Option<Bounds> {
        let mut bounds = (
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        );
        for &point in points {
            let uv = frame.project(point);
            bounds.0 = bounds.0.min(uv.x());
            bounds.1 = bounds.1.max(uv.x());
            bounds.2 = bounds.2.min(uv.y());
            bounds.3 = bounds.3.max(uv.y());
        }
        bounds.0.is_finite().then_some(bounds)
    };
    let analytic_bounds = |curve: &EdgeCurve| -> Option<Bounds> {
        let (center, u, v, a, b) = match curve {
            EdgeCurve::Circle(circle) => (
                circle.center(),
                circle.u_axis(),
                circle.v_axis(),
                circle.radius(),
                circle.radius(),
            ),
            EdgeCurve::Ellipse(ellipse) => (
                ellipse.center(),
                ellipse.u_axis(),
                ellipse.v_axis(),
                ellipse.semi_major(),
                ellipse.semi_minor(),
            ),
            _ => return None,
        };
        let center = frame.project(center);
        let extent = |axis: Vec3| (a * u.dot(axis)).hypot(b * v.dot(axis));
        let du = extent(frame.u_axis());
        let dv = extent(frame.v_axis());
        Some((
            center.x() - du,
            center.x() + du,
            center.y() - dv,
            center.y() + dv,
        ))
    };
    let union = |a: Bounds, b: Bounds| -> Bounds {
        (a.0.min(b.0), a.1.max(b.1), a.2.min(b.2), a.3.max(b.3))
    };
    let edge_bounds = |edge: &OrientedPCurveEdge| -> Option<Bounds> {
        match &edge.curve_3d {
            EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) => analytic_bounds(&edge.curve_3d),
            EdgeCurve::NurbsCurve(curve) => point_bounds(curve.control_points()),
            EdgeCurve::Line => point_bounds(&[edge.start_3d, edge.end_3d]),
            EdgeCurve::Hyperbola(curve) => point_bounds(&[
                edge.start_3d,
                edge.end_3d,
                curve
                    .tangent_intersection(curve.project(edge.start_3d), curve.project(edge.end_3d)),
            ]),
            EdgeCurve::Parabola(curve) => point_bounds(&[
                edge.start_3d,
                edge.end_3d,
                curve
                    .tangent_intersection(curve.project(edge.start_3d), curve.project(edge.end_3d)),
            ]),
        }
    };

    // Multiple-loop shortcut is limited to sections whose projected bounds
    // are proven: closed analytic conics exactly, and positive-weight splines
    // (a plane's section of a torus through its axis) by the box of their
    // control net, which holds the whole curve. Sampled bounds are
    // insufficient to prove separation.
    let section_bounds = |curve: &EdgeCurve| -> Option<Bounds> {
        match curve {
            EdgeCurve::NurbsCurve(spline)
                if spline.weights().iter().all(|w| w.is_finite() && *w > 0.0) =>
            {
                point_bounds(spline.control_points())
            }
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => analytic_bounds(curve),
        }
    };
    let Some(boxes): Option<Vec<Bounds>> = sections
        .iter()
        .map(|section| section_bounds(&section.curve_3d))
        .collect()
    else {
        return false;
    };

    let outer = sample_wire_loop_uv(boundary);
    if outer.len() < 3 {
        return false;
    }
    let mut turn = 0.0_f64;
    for index in 0..outer.len() {
        let a = outer[(index + 1) % outer.len()] - outer[index];
        let b = outer[(index + 2) % outer.len()] - outer[(index + 1) % outer.len()];
        let cross = a.x() * b.y() - a.y() * b.x();
        if cross.abs() <= tol * tol {
            continue;
        }
        if turn * cross < 0.0 {
            return false;
        }
        turn = cross.signum();
    }
    if turn == 0.0 {
        return false;
    }

    let hole_boxes: Option<Vec<Bounds>> = inner_wires
        .iter()
        .map(|wire| {
            wire.iter()
                .filter_map(&edge_bounds)
                .reduce(union)
                .filter(|_| wire.iter().all(|edge| edge_bounds(edge).is_some()))
        })
        .collect();
    let Some(hole_boxes) = hole_boxes else {
        return false;
    };
    let section_discs: Vec<Option<Disc>> = sections
        .iter()
        .map(|section| circle_disc(&section.curve_3d, frame))
        .collect();
    let hole_discs: Vec<Option<Disc>> = inner_wires
        .iter()
        .map(|wire| wire_circle_disc(wire, frame, tol))
        .collect();
    let overlaps = |a: Bounds, b: Bounds| {
        a.1 + tol >= b.0 && b.1 + tol >= a.0 && a.3 + tol >= b.2 && b.3 + tol >= a.2
    };
    // Discs when both outlines are circles, boxes otherwise.
    let separate = |a: (Bounds, Option<Disc>), b: (Bounds, Option<Disc>)| match (a.1, b.1) {
        (Some(a), Some(b)) => discs_separate(a, b, tol),
        _ => !overlaps(a.0, b.0),
    };
    // A section circle `outer` strictly contains another circle's disc.
    let disc_in_disc = |outer: Option<Disc>, inner: Option<Disc>| match (outer, inner) {
        (Some((center, radius)), Some((c, r))) => {
            (c.x() - center.x()).hypot(c.y() - center.y()) + r < radius - tol
        }
        _ => false,
    };
    let sections_interact = |a: (Bounds, Option<Disc>), b: (Bounds, Option<Disc>)| {
        !(separate(a, b) || disc_in_disc(a.1, b.1) || disc_in_disc(b.1, a.1))
    };
    for (index, (&bounds, &disc)) in boxes.iter().zip(&section_discs).enumerate() {
        let inside_outer = disc.map_or_else(
            || {
                [
                    Point2::new(bounds.0, bounds.2),
                    Point2::new(bounds.0, bounds.3),
                    Point2::new(bounds.1, bounds.2),
                    Point2::new(bounds.1, bounds.3),
                ]
                .iter()
                .all(|&corner| point_strictly_inside_polygon(corner, 0.0, &outer, tol))
            },
            |(center, radius)| point_strictly_inside_polygon(center, radius, &outer, tol),
        );
        if !inside_outer {
            return false;
        }
        if hole_boxes
            .iter()
            .zip(&hole_discs)
            .zip(inner_wires)
            .any(|((&hole, &hole_disc), wire)| {
                !(separate((bounds, disc), (hole, hole_disc))
                    || disc.is_some_and(|d| wire_inside_disc(wire, d, frame, tol)))
            })
        {
            return false;
        }
        if boxes[index + 1..]
            .iter()
            .zip(&section_discs[index + 1..])
            .any(|(&other, &other_disc)| sections_interact((bounds, disc), (other, other_disc)))
        {
            return false;
        }
    }
    true
}

/// A closed circle's projection onto a plane face: centre and radius in the
/// face frame. A circle tilted off the face plane projects to an ellipse
/// INSIDE this disc, so the disc stays a sound outer bound either way.
type Disc = (Point2, f64);

fn circle_disc(curve: &EdgeCurve, frame: &PlaneFrame) -> Option<Disc> {
    let EdgeCurve::Circle(circle) = curve else {
        return None;
    };
    Some((frame.project(circle.center()), circle.radius()))
}

/// The disc an inner wire bounds when every one of its edges is an arc of the
/// same circle (a hole opened by one full circle, or by arcs split at seam or
/// junction vertices). `None` for any other outline.
fn wire_circle_disc(wire: &[OrientedPCurveEdge], frame: &PlaneFrame, tol: f64) -> Option<Disc> {
    let (first, rest) = wire.split_first()?;
    let EdgeCurve::Circle(reference) = &first.curve_3d else {
        return None;
    };
    rest.iter()
        .all(|edge| {
            matches!(&edge.curve_3d, EdgeCurve::Circle(circle)
                if (circle.center() - reference.center()).length() <= tol
                    && (circle.radius() - reference.radius()).abs() <= tol)
        })
        .then(|| circle_disc(&first.curve_3d, frame))
        .flatten()
}

/// Whether every edge of `wire` lies inside `disc` with more than `tol` to
/// spare. Sound per edge kind, since the disc is convex: a line by its
/// endpoints, a NURBS curve by its control polygon (the convex-hull
/// property), a circle or ellipse arc by the disc of its whole carrier.
/// Hyperbolas and parabolas are unbounded carriers and never qualify.
fn wire_inside_disc(
    wire: &[OrientedPCurveEdge],
    (center, radius): Disc,
    frame: &PlaneFrame,
    tol: f64,
) -> bool {
    let inside = |p: Point3, reach: f64| {
        let uv = frame.project(p);
        (uv.x() - center.x()).hypot(uv.y() - center.y()) + reach < radius - tol
    };
    !wire.is_empty()
        && wire.iter().all(|edge| match &edge.curve_3d {
            EdgeCurve::Line => inside(edge.start_3d, 0.0) && inside(edge.end_3d, 0.0),
            EdgeCurve::NurbsCurve(curve) => curve.control_points().iter().all(|&p| inside(p, 0.0)),
            EdgeCurve::Circle(circle) => inside(circle.center(), circle.radius()),
            EdgeCurve::Ellipse(ellipse) => inside(ellipse.center(), ellipse.semi_major()),
            EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => false,
        })
}

/// Whether two discs are disjoint with more than `tol` between them.
fn discs_separate(a: Disc, b: Disc, tol: f64) -> bool {
    let gap = (a.0.x() - b.0.x()).hypot(a.0.y() - b.0.y());
    gap > a.1 + b.1 + tol
}

/// Whether the disc of `radius` about `point` (a bare point for 0) lies
/// inside `polygon` with more than `tol` to spare. Exact for the convex
/// sampled outline the caller has already established.
fn point_strictly_inside_polygon(point: Point2, radius: f64, polygon: &[Point2], tol: f64) -> bool {
    super::classify_2d::point_in_polygon_2d(point, polygon)
        && super::classify_2d::distance_to_polygon_boundary(point, polygon) > radius + tol
}

/// Whether two planar line segments cross strictly inside both spans.
/// Only predicate signs are needed: computing an intersection point would
/// introduce a denominator cutoff that can miss small proper crossings.
fn plane_segments_cross(a0: Point2, a1: Point2, b0: Point2, b1: Point2) -> bool {
    if a0.x().max(a1.x()) < b0.x().min(b1.x())
        || b0.x().max(b1.x()) < a0.x().min(a1.x())
        || a0.y().max(a1.y()) < b0.y().min(b1.y())
        || b0.y().max(b1.y()) < a0.y().min(a1.y())
    {
        return false;
    }
    plane_points_on_opposite_sides(a0, a1, b0, b1) && plane_points_on_opposite_sides(b0, b1, a0, a1)
}

fn plane_points_on_opposite_sides(a0: Point2, a1: Point2, b0: Point2, b1: Point2) -> bool {
    use remus_math::predicates::{Orientation, orientation2d};
    matches!(
        (orientation2d(a0, a1, b0), orientation2d(a0, a1, b1)),
        (Orientation::Clockwise, Orientation::CounterClockwise)
            | (Orientation::CounterClockwise, Orientation::Clockwise)
    )
}

/// A boundary vertex crosses a segment only when its incident edges continue
/// on opposite sides. Same-side incidence is a tangency; a collinear incident
/// edge is a shared-span contact. The vertex must be inside the segment so
/// the downstream hole weave can split at least one of the two boundaries.
fn plane_segment_crosses_vertex(
    a0: Point2,
    a1: Point2,
    vertex: Point2,
    before: Point2,
    after: Point2,
) -> bool {
    use remus_math::predicates::{Orientation, orientation2d};
    vertex.x() >= a0.x().min(a1.x())
        && vertex.x() <= a0.x().max(a1.x())
        && vertex.y() >= a0.y().min(a1.y())
        && vertex.y() <= a0.y().max(a1.y())
        && ((vertex.x() > a0.x().min(a1.x()) && vertex.x() < a0.x().max(a1.x()))
            || (vertex.y() > a0.y().min(a1.y()) && vertex.y() < a0.y().max(a1.y())))
        && orientation2d(a0, a1, vertex) == Orientation::Collinear
        && plane_points_on_opposite_sides(a0, a1, before, after)
}

/// Detect section edges (lines, open arcs, and open NURBS conics) forming
/// closed loops strictly inside a plane face's boundary (nested coplanar
/// footprints, or a box wall's socket-profile silhouette), and dedup
/// repeated segments. Both the coplanar-contact pass and adjacent-face plane-plane
/// intersections can emit the same footprint segment, so identical
/// segments (by unordered quantized endpoints) collapse to one.
///
/// Returns the deduped sections when every quantized endpoint has degree
/// exactly 2 (disjoint closed loops) and every endpoint lies strictly
/// interior to the boundary polygon; `None` routes back to the generic
/// wire-builder path.
fn plane_internal_line_loops(
    sections: &[SectionEdge],
    frame: &PlaneFrame,
    boundary_edges: &[OrientedPCurveEdge],
    inner_wires: &[Vec<OrientedPCurveEdge>],
    tol_linear: f64,
) -> Option<Vec<SectionEdge>> {
    type QPt = (i64, i64, i64);

    // Accept Line and open arc (Circle/Ellipse) sections: a rounded-rect
    // tool footprint stamps a mixed line+arc loop onto a coplanar cap.
    // Closed curves (start == end) are handled by the single-closed path.
    if sections.len() < 3
        || !sections.iter().all(|s| match s.curve_3d {
            EdgeCurve::Line => true,
            // Open curved sections chain fine: the loop builder connects by
            // endpoints and `split_face_with_internal_loops` preserves the
            // stored curve geometry. Open marched-NURBS conics matter here —
            // a box wall crossing a socket-profile stack receives its
            // silhouette as hyperbola pieces chained with lines (the
            // snap-slot wall), which must carve an internal loop.
            // Hyperbola and parabola are unreachable:
            // `gfa::reject_unsupported_curves` refuses them at the entry point.
            EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => (s.start - s.end).length() > tol_linear,
        })
    {
        return None;
    }
    let polygon: Vec<Point2> = boundary_edges.iter().map(|e| e.start_uv).collect();
    if polygon.len() < 3 {
        return None;
    }

    let margin = boundary_weld_band(boundary_edges, tol_linear);
    let quant = |p: Point3| -> QPt {
        let s = 1.0 / margin;
        (
            (p.x() * s).round() as i64,
            (p.y() * s).round() as i64,
            (p.z() * s).round() as i64,
        )
    };

    let on_plane = |p: Point3| {
        let uv = frame.project(p);
        (frame.evaluate(uv.x(), uv.y()) - p).length() <= margin
    };

    let mut seen: DetHashSet<(QPt, QPt)> = DetHashSet::default();
    let mut deduped: Vec<SectionEdge> = Vec::new();
    for s in sections {
        // A section can only bound a sub-face of this plane if it lies on
        // the plane; off-plane segments (e.g. lateral edges grazing the
        // face at one endpoint) are noise for this face.
        if !on_plane(s.start) || !on_plane(s.end) {
            continue;
        }
        let a = quant(s.start);
        let b = quant(s.end);
        if a == b {
            return None;
        }
        let key = if a <= b { (a, b) } else { (b, a) };
        if seen.insert(key) {
            deduped.push(s.clone());
        }
    }
    if deduped.len() < 3 {
        return None;
    }

    // The same footprint side can arrive both whole and as sub-segments
    // split at paves. Drop any segment that another section's endpoint
    // subdivides (collinear, strictly interior) — the sub-segments carry
    // the same geometry. If the sub-segments turn out incomplete, the
    // degree check below rejects and the generic path takes over.
    //
    // A subdividing endpoint must lie ON the segment, hence inside its
    // bounding box. Index the endpoints in a coarse grid and probe only the
    // cells the segment spans, so a face with many sections (a perforated
    // panel's cap) costs O(sections) here instead of O(sections²).
    let endpoints: Vec<Point3> = deduped.iter().flat_map(|s| [s.start, s.end]).collect();
    let grid_cell = {
        let mut sum = 0.0;
        let mut cnt = 0.0;
        for s in &deduped {
            if matches!(s.curve_3d, EdgeCurve::Line) {
                sum += (s.end - s.start).length();
                cnt += 1.0;
            }
        }
        if cnt > 0.0 { sum / cnt } else { margin }
    }
    .max(margin);
    let grid_inv = 1.0 / grid_cell;
    let cell_of = |p: Point3| -> QPt {
        #[allow(clippy::cast_possible_truncation)]
        (
            (p.x() * grid_inv).floor() as i64,
            (p.y() * grid_inv).floor() as i64,
            (p.z() * grid_inv).floor() as i64,
        )
    };
    let mut ep_grid: DetHashMap<QPt, Vec<Point3>> = DetHashMap::default();
    for &p in &endpoints {
        ep_grid.entry(cell_of(p)).or_default().push(p);
    }
    deduped.retain(|s| {
        if !matches!(s.curve_3d, EdgeCurve::Line) {
            return true;
        }
        let dir = s.end - s.start;
        let len2 = dir.dot(dir);
        if len2 < margin * margin {
            return true;
        }
        let lo = cell_of(Point3::new(
            s.start.x().min(s.end.x()) - margin,
            s.start.y().min(s.end.y()) - margin,
            s.start.z().min(s.end.z()) - margin,
        ));
        let hi = cell_of(Point3::new(
            s.start.x().max(s.end.x()) + margin,
            s.start.y().max(s.end.y()) + margin,
            s.start.z().max(s.end.z()) + margin,
        ));
        let subdivided = |p: Point3| -> bool {
            if (p - s.start).length() < margin || (p - s.end).length() < margin {
                return false;
            }
            let t = (p - s.start).dot(dir) / len2;
            if !(0.0..=1.0).contains(&t) {
                return false;
            }
            let foot = s.start + dir * t;
            (p - foot).length() < margin
        };
        let span = |a: i64, b: i64| -> u128 { (i128::from(b) - i128::from(a) + 1).max(0) as u128 };
        let covered_cells = span(lo.0, hi.0)
            .saturating_mul(span(lo.1, hi.1))
            .saturating_mul(span(lo.2, hi.2));
        if covered_cells > endpoints.len().saturating_mul(8) as u128 {
            for &p in &endpoints {
                crate::perf::bump_face_split_probe();
                if subdivided(p) {
                    return false;
                }
            }
            return true;
        }
        for cx in lo.0..=hi.0 {
            for cy in lo.1..=hi.1 {
                for cz in lo.2..=hi.2 {
                    if let Some(pts) = ep_grid.get(&(cx, cy, cz)) {
                        for &p in pts {
                            crate::perf::bump_face_split_probe();
                            if subdivided(p) {
                                return false;
                            }
                        }
                    }
                }
            }
        }
        true
    });

    let mut degree: DetHashMap<QPt, u32> = DetHashMap::default();
    for s in &deduped {
        *degree.entry(quant(s.start)).or_insert(0) += 1;
        *degree.entry(quant(s.end)).or_insert(0) += 1;
        for p in [s.start, s.end] {
            let uv = frame.project(p);
            if !super::classify_2d::point_in_polygon_2d(uv, &polygon)
                || super::classify_2d::distance_to_polygon_boundary(uv, &polygon) <= margin
            {
                log::debug!(
                    "plane_internal_line_loops: endpoint {p:?} not strictly interior (dist {})",
                    super::classify_2d::distance_to_polygon_boundary(uv, &polygon)
                );
                return None;
            }
        }
    }
    if degree.values().any(|&d| d != 2) {
        let bad: Vec<_> = degree.iter().filter(|&(_, &d)| d != 2).collect();
        log::debug!(
            "plane_internal_line_loops: {} endpoints with degree != 2 (deduped {} of {}): {bad:?}",
            bad.len(),
            deduped.len(),
            degree.len()
        );
        return None;
    }
    // A loop crossing an existing hole cannot be carved as an independent
    // inner wire: the two boundaries must be partitioned together by the
    // generic wire builder. Qualify only the all-Line domain here. Project
    // the authoritative 3D endpoints; stored hole pcurves can use another
    // plane frame. Only transverse crossings take that route: the downstream
    // `integrate_holes_plane` cannot weave collinear spans or shared endpoints
    // without an interior crossing. Contact-only loops retain the established
    // internal-loop path, which can union a shared span with the existing hole.
    // Disjoint and nested outlines also retain the shortcut.
    if !inner_wires.is_empty()
        && deduped
            .iter()
            .all(|section| matches!(section.curve_3d, EdgeCurve::Line))
    {
        let section_segments: Vec<_> = deduped
            .iter()
            .map(|section| (frame.project(section.start), frame.project(section.end)))
            .collect();
        let mut incident: DetHashMap<QPt, (Point2, Vec<Point2>)> = DetHashMap::default();
        for section in &deduped {
            for (vertex, other) in [(section.start, section.end), (section.end, section.start)] {
                incident
                    .entry(quant(vertex))
                    .or_insert_with(|| (frame.project(vertex), Vec::new()))
                    .1
                    .push(frame.project(other));
            }
        }
        for wire in inner_wires.iter().filter(|wire| {
            wire.iter()
                .all(|edge| matches!(edge.curve_3d, EdgeCurve::Line))
        }) {
            for (i, edge) in wire.iter().enumerate() {
                let start = frame.project(edge.start_3d);
                let end = frame.project(edge.end_3d);
                let before = frame.project(wire[(i + wire.len() - 1) % wire.len()].start_3d);
                if section_segments.iter().any(|&(a, b)| {
                    plane_segments_cross(a, b, start, end)
                        || plane_segment_crosses_vertex(a, b, start, before, end)
                }) || incident.values().any(|(vertex, neighbors)| {
                    let [before, after] = neighbors.as_slice() else {
                        return false;
                    };
                    plane_segment_crosses_vertex(start, end, *vertex, *before, *after)
                }) {
                    return None;
                }
            }
        }
        // A hole bounded by curves (a drilled hole's circle) is crossed the
        // same way: a spoke footprint spanning a round opening runs its two
        // long sides straight across it. Carved as an inner wire, the loop
        // would bound material over the opening.
        if inner_wires.iter().any(|wire| {
            wire.iter()
                .filter(|edge| !matches!(edge.curve_3d, EdgeCurve::Line))
                .any(|edge| {
                    deduped.iter().any(|section| {
                        segment_crosses_curved_hole_edge(
                            section.start,
                            section.end,
                            edge,
                            frame,
                            tol_linear,
                        )
                    })
                })
        }) {
            return None;
        }
    }
    Some(deduped)
}

/// Whether the straight segment `start`→`end` may cross a curved hole edge
/// of a planar face transversally. Circles and ellipses are solved exactly
/// (a crossing kept only inside the edge's arc and clear of the segment's
/// ends by more than `tol_linear`, and a touch within `tol_linear` of
/// tangency no crossing); a NURBS edge is taken to cross wherever the
/// segment meets the box of its control points (which holds the curve
/// while its weights are positive), and any other curve always.
fn segment_crosses_curved_hole_edge(
    start: Point3,
    end: Point3,
    edge: &OrientedPCurveEdge,
    frame: &PlaneFrame,
    tol_linear: f64,
) -> bool {
    let (lo, hi) = edge.native_domain();
    let within_arc = |t: f64| lo + (t - lo).rem_euclid(std::f64::consts::TAU) <= hi;
    // A root lies somewhere on the conic between the parameters `a` and `b`
    // (less than half a turn apart), widened by `margin` either way: it is
    // certainly off the arc only when `a` is off it and neither of the
    // arc's ends lies between them.
    let root_may_lie_on_arc = |a: f64, b: f64, margin: f64| {
        use std::f64::consts::{PI, TAU};
        let (mut from, mut sweep) = (a, (b - a).rem_euclid(TAU));
        if sweep > PI {
            (from, sweep) = (b, TAU - sweep);
        }
        let pad = 64.0f64.mul_add(f64::EPSILON * TAU, margin);
        let swept = |t: f64| (t - from + pad).rem_euclid(TAU) <= sweep + 2.0 * pad;
        swept(lo) || swept(hi) || within_arc(from)
    };
    match &edge.curve_3d {
        EdgeCurve::Line => false,
        EdgeCurve::Circle(circle) => {
            let r = circle.radius();
            let conic = Conic {
                center: circle.center(),
                axes: (circle.u_axis(), circle.v_axis()),
                radii: (r, r),
            };
            conic_crossings(start, end, &conic, tol_linear).is_none_or(|roots| {
                roots
                    .into_iter()
                    .any(|(a, b, margin)| root_may_lie_on_arc(a, b, margin))
            })
        }
        EdgeCurve::Ellipse(ellipse) => {
            let conic = Conic {
                center: ellipse.center(),
                axes: (ellipse.u_axis(), ellipse.v_axis()),
                radii: (ellipse.semi_major(), ellipse.semi_minor()),
            };
            conic_crossings(start, end, &conic, tol_linear).is_none_or(|roots| {
                roots
                    .into_iter()
                    .any(|(a, b, margin)| root_may_lie_on_arc(a, b, margin))
            })
        }
        EdgeCurve::NurbsCurve(curve) => {
            if curve
                .weights()
                .iter()
                .any(|&w| w.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater))
            {
                return true;
            }
            let (mut min, mut max) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
            for &q in curve.control_points() {
                let q = frame.project(q);
                min = [min[0].min(q.x()), min[1].min(q.y())];
                max = [max[0].max(q.x()), max[1].max(q.y())];
            }
            let (a, b) = (frame.project(start), frame.project(end));
            segment_meets_box(
                [a.x(), a.y()],
                [b.x(), b.y()],
                [min[0] - tol_linear, min[1] - tol_linear],
                [max[0] + tol_linear, max[1] + tol_linear],
            )
        }
        EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => true,
    }
}

/// An ellipse (a circle when its radii are equal): its centre, the unit
/// axes of its plane and its radius along each.
struct Conic {
    center: Point3,
    axes: (Vec3, Vec3),
    radii: (f64, f64),
}

/// Where the straight segment `start`→`end`, in the conic's plane, crosses
/// it transversally, or `None` when rounding leaves that undecided: read in
/// the conic's frame scaled to a unit circle, with the half chord taken from
/// the line's distance `h` to the centre as `(1 − h)(1 + h)`, so a crossing
/// near tangency is not lost to the cancellation of `b² − c` on a long
/// segment. The distance and the foot carry the rounding of the scaled ends
/// (about `1e-11` of the radius on a segment 2e6 long about a unit circle,
/// enough to read a half chord of `1e-6` as a miss, and more where the
/// ends' offsets from a far centre are long beside the minor radius: a
/// `2⁵⁴` by 1 ellipse whose ends both round onto one chart point), so each
/// root is placed
/// only within an interval along the line (its half chord read from `h`
/// less and plus that bound): a root whose interval lies inside the segment
/// (clear of `tol_linear` at either end) is a crossing, one whose interval
/// lies outside it is none, and one whose interval meets either end's
/// window is undecided, as is every root when the bound reaches a quarter
/// of the radius or the chart span is within the ends' rounding. A line
/// whose largest possible half chord is within `tol_linear` (at the larger
/// radius, stretched by the frame's axes together) only touches the conic.
///
/// Each crossing is returned as the conic's own parameters (the angle about
/// its centre in the unit-circle frame of its axes, a circle's or an
/// ellipse's parameter) at the ends of its interval, read in that frame and
/// never through model coordinates, whose rounding far from the origin can
/// move them by more than the interval, with a margin: the root lies on the
/// conic between them, less than half a turn apart (the interval stays on
/// one side of the centre), widened by the margin either way.
fn conic_crossings(
    start: Point3,
    end: Point3,
    conic: &Conic,
    tol_linear: f64,
) -> Option<Vec<(f64, f64, f64)>> {
    let len = (end - start).length();
    if len <= tol_linear {
        return Some(Vec::new());
    }
    let (u, v) = conic.axes;
    let (a, b) = conic.radii;
    // The chart's coordinates `(x, y)` solve `d = a x u + b y v` for an
    // offset `d` in the conic's plane, through the inverse of the frame's
    // Gram matrix, so the conic is the unit circle and `atan2(y, x)` its own
    // parameter whatever the stored axes' lengths and angle (curves built
    // with explicit axes are not checked for an orthonormal frame). Axes
    // closer than 60° apart, sizes that are not finite and positive, or a
    // frame whose scales (`u·u`, `v·v`, the determinant and its products
    // with the radii) are not normal numbers (axes `2²⁵⁵` long overflow
    // `det a` and collapse the chart), are not read.
    let (uu, uv, vv) = (u.dot(u), u.dot(v), v.dot(v));
    let det = uu.mul_add(vv, -(uv * uv));
    let sizes_ok = a.is_finite() && b.is_finite() && a > 0.0 && b > 0.0;
    if !sizes_ok || !det.is_finite() || det <= 0.75 * uu * vv {
        return None;
    }
    let (det_a, det_b) = (det * a, det * b);
    if ![uu, vv, det, det_a, det_b].iter().all(|x| x.is_normal()) {
        return None;
    }
    // An end's chart point, and a bound on how far the rounding of its
    // offset from the centre (relative to the offset's own length, which is
    // long beside a minor radius when the centre lies far from the segment)
    // and of its dot products moves it.
    let longest = uu.max(vv).sqrt();
    let scaled = |p: Point3| {
        let d = p - conic.center;
        let (du, dv) = (d.dot(u), d.dot(v));
        // Relative to the offset's length, with an absolute floor for
        // offsets and dot products in the subnormal range.
        let offset = (8.0 * f64::EPSILON * (d.x().abs() + d.y().abs() + d.z().abs()))
            .mul_add(longest, 8.0 * f64::MIN_POSITIVE);
        let chart = (
            vv.mul_add(du, -(uv * dv)) / det_a,
            uu.mul_add(dv, -(uv * du)) / det_b,
        );
        let moved = (vv + uv.abs()).mul_add(
            offset,
            4.0 * f64::EPSILON * vv.mul_add(du.abs(), uv.abs() * dv.abs()),
        ) / det_a
            + (uu + uv.abs()).mul_add(
                offset,
                4.0 * f64::EPSILON * uu.mul_add(dv.abs(), uv.abs() * du.abs()),
            ) / det_b;
        (chart, moved)
    };
    let ((s, s_moved), (e, e_moved)) = (scaled(start), scaled(end));
    let moved = s_moved.max(e_moved);
    let (dx, dy) = (e.0 - s.0, e.1 - s.1);
    let span = dx.hypot(dy);
    // A segment longer than the tolerance whose chart span rounds away (or
    // is within the ends' rounding) is not read.
    if span.is_nan() || span <= f64::MIN_POSITIVE || span <= 2.0 * moved {
        return None;
    }
    let (ux, uy) = (dx / span, dy / span);
    // The line's distance from the centre, and the foot's place along it,
    // each within `err` of its exact value: the rounding of the chart's own
    // arithmetic, and the ends' rounding carried into the line (moving an
    // end by `moved` moves the distance by at most `3 moved reach / span`
    // and the foot by `moved (1 + 4 reach / span)`).
    let h = s.0.mul_add(uy, -(s.1 * ux)).abs();
    let reach = s.0.abs() + s.1.abs() + e.0.abs() + e.1.abs();
    let err = 32.0 * f64::EPSILON * (reach + 1.0) * (1.0 + reach / span)
        + moved * 4.0f64.mul_add(reach / span, 2.0);
    if !(reach.is_finite() && err.is_finite()) {
        return None;
    }
    if h - err >= 1.0 {
        return Some(Vec::new());
    }
    // Past a quarter of the radius the interval no longer keeps to one side
    // of the centre, and nothing is read.
    if err > 0.25 {
        return None;
    }
    let half_chord = |h: f64| {
        let h = h.clamp(0.0, 1.0);
        ((1.0 - h) * (1.0 + h)).sqrt()
    };
    let (half_lo, half_hi) = (half_chord(h + err), half_chord(h - err));
    // A chart vector `(x, y)` is `a x u + b y v` in the model, no longer
    // than `max(a, b) √(u·u + v·v)` times its own length.
    if half_hi * a.max(b) * (uu + vv).sqrt() <= tol_linear {
        return Some(Vec::new());
    }
    let along = -s.0.mul_add(ux, s.1 * uy);
    // The root lies on the unit circle within `err` of the point of the
    // read line at its place along it, which lies between the interval's
    // ends: its parameter within `asin(err) < 1.25 err` of the angles read
    // there.
    let margin = 1.25f64.mul_add(err, 64.0 * f64::EPSILON);
    // Distances from `start` in model units, and the segment's interior.
    let to_model = |at: f64| at / span * len;
    let (lo, hi) = (tol_linear, len - tol_linear);
    let mut crossings = Vec::with_capacity(2);
    for (near, far) in [
        (along - half_hi - err, along - half_lo + err),
        (along + half_lo - err, along + half_hi + err),
    ] {
        let (near, far) = (to_model(near), to_model(far));
        if far <= lo || near >= hi {
            continue;
        }
        if near <= lo || far >= hi {
            return None;
        }
        let angle = |at: f64| {
            let t = at / len;
            dy.mul_add(t, s.1).atan2(dx.mul_add(t, s.0))
        };
        crossings.push((angle(near), angle(far), margin));
    }
    Some(crossings)
}

/// Whether the 2D segment `a`→`b` meets the closed box `min`..`max`
/// (Liang–Barsky clipping).
fn segment_meets_box(a: [f64; 2], b: [f64; 2], min: [f64; 2], max: [f64; 2]) -> bool {
    let (mut t0, mut t1) = (0.0_f64, 1.0_f64);
    for k in 0..2 {
        let d = b[k] - a[k];
        if d == 0.0 {
            if a[k] < min[k] || a[k] > max[k] {
                return false;
            }
            continue;
        }
        let (mut near, mut far) = ((min[k] - a[k]) / d, (max[k] - a[k]) / d);
        if near > far {
            std::mem::swap(&mut near, &mut far);
        }
        t0 = t0.max(near);
        t1 = t1.min(far);
        if t0 > t1 {
            return false;
        }
    }
    true
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]
    use super::*;
    use remus_math::curves2d::Line2D;
    use remus_math::vec::Vec2;
    use remus_topology::test_utils::make_unit_square_face;

    #[test]
    fn concave_corner_chain_partitions_plain_and_round_hole_faces() {
        use remus_math::curves::Circle3D;
        use remus_topology::{
            edge::Edge,
            face::Face,
            vertex::Vertex,
            wire::{OrientedEdge, Wire},
        };
        for scale in [0.1, 1.0, 100.0] {
            for (reversed, with_holes) in
                [(false, false), (true, false), (false, true), (true, true)]
            {
                let mut topo = Topology::new();
                let point = |x, y| Point3::new(2.0 + x * scale, 3.0 + y * scale, 4.0);
                // The chain continues the horizontal boundary at the reflex
                // corner (3,4), then turns down to the bottom rim at (8,0).
                let polygon = [
                    (0.0, 6.0),
                    (0.0, 4.0),
                    (3.0, 4.0),
                    (3.0, 2.0),
                    (6.0, 2.0),
                    (6.0, 0.0),
                    (10.0, 0.0),
                    (10.0, 6.0),
                ];
                let vertices: Vec<_> = polygon
                    .iter()
                    .map(|&(x, y)| topo.add_vertex(Vertex::new(point(x, y), 1e-7)))
                    .collect();
                let boundary = (0..vertices.len())
                    .map(|i| {
                        OrientedEdge::new(
                            topo.add_edge(Edge::new(
                                vertices[i],
                                vertices[(i + 1) % vertices.len()],
                                EdgeCurve::Line,
                            )),
                            true,
                        )
                    })
                    .collect();
                let outer = topo.add_wire(Wire::new(boundary, true).unwrap());
                let mut holes = Vec::new();
                for x in [1.0, 7.0].into_iter().filter(|_| with_holes) {
                    let circle =
                        Circle3D::new(point(x, 5.0), Vec3::new(0.0, 0.0, 1.0), 0.25 * scale)
                            .unwrap();
                    let v = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
                    let mut edge = Edge::new(v, v, EdgeCurve::Circle(circle));
                    edge.set_trim(Some((0.0, std::f64::consts::TAU)));
                    let edge = topo.add_edge(edge);
                    holes.push(
                        topo.add_wire(
                            Wire::new(vec![OrientedEdge::new(edge, false)], true).unwrap(),
                        ),
                    );
                }
                let surface = FaceSurface::Plane {
                    normal: Vec3::new(0.0, 0.0, 1.0),
                    d: 4.0,
                };
                let mut face = Face::new(outer, holes, surface);
                face.set_reversed(reversed);
                let fid = topo.add_face(face);
                let sections = [
                    line_section(point(8.0, 0.0), point(8.0, 4.0)),
                    line_section(point(8.0, 4.0), point(3.0, 4.0)),
                ];
                let result = split_face_2d(
                    &topo,
                    fid,
                    &sections,
                    Rank::A,
                    &remus_math::tolerance::Tolerance::default(),
                    None,
                    None,
                    &DetHashMap::default(),
                    &OperationContext::new(),
                    None,
                )
                .unwrap();
                assert_eq!(result.len(), 2, "scale={scale} reversed={reversed}");
                assert_eq!(
                    result.iter().map(|f| f.inner_wires.len()).sum::<usize>(),
                    if with_holes { 2 } else { 0 }
                );
                assert!(result.iter().all(|f| f.reversed == reversed));
                let mut outer_area = 0.0;
                for sf in &result {
                    outer_area += signed_area_2d(&sample_wire_loop_uv(&sf.outer_wire)).abs();
                    for hole in &sf.inner_wires {
                        assert_eq!(hole.len(), 1, "hole was rebuilt");
                        assert!(matches!(&hole[0].curve_3d, EdgeCurve::Circle(circle)
                            if (circle.radius() - 0.25 * scale).abs() < 1e-10));
                    }
                }
                assert!(
                    (outer_area - 42.0 * scale * scale).abs() < 1e-7 * scale * scale,
                    "area={outer_area}"
                );
                if !with_holes {
                    continue;
                }
                let sf = result.iter().find(|sf| !sf.inner_wires.is_empty()).unwrap();
                assert!(line_sections_clear_of_round_holes(
                    &sections,
                    &sf.inner_wires,
                    1e-7
                ));
                for y in [5.0, 5.25] {
                    // Crossing and tangency must not qualify.
                    assert!(!line_sections_clear_of_round_holes(
                        &[line_section(point(0.0, y), point(9.0, y))],
                        &sf.inner_wires,
                        1e-7
                    ));
                }
            }
        }
    }

    #[test]
    fn straight_nurbs_crossings_split_both_traversals_without_projecting_skew_lines() {
        use remus_math::nurbs::{fitting::interpolate, surface::NurbsSurface};
        let surface = FaceSurface::Nurbs(
            NurbsSurface::new(
                1,
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![0.0, 0.0, 1.0, 1.0],
                vec![
                    vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
                    vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
                ],
                vec![vec![1.0; 2]; 2],
            )
            .unwrap(),
        );
        let crossing = Point3::new(0.6, 0.4, 0.0);
        for (z, expected) in [(0.0, 8), (0.001, 4)] {
            let mut edges = Vec::new();
            for (source, (a, b)) in [
                (Point3::new(0.1, 0.4, 0.0), Point3::new(0.9, 0.4, 0.0)),
                (Point3::new(0.6, 0.1, z), Point3::new(0.6, 0.9, z)),
            ]
            .into_iter()
            .enumerate()
            {
                let curve = interpolate(&[a, b], 1).unwrap();
                for forward in [true, false] {
                    let (start, end) = if forward { (a, b) } else { (b, a) };
                    edges.push(OrientedPCurveEdge {
                        curve_3d: EdgeCurve::NurbsCurve(curve.clone()),
                        trim: Some(curve.domain()),
                        pcurve: dummy_pcurve(),
                        start_uv: Point2::new(start.x(), start.y()),
                        end_uv: Point2::new(end.x(), end.y()),
                        start_3d: start,
                        end_3d: end,
                        forward,
                        source_edge_idx: Some(source),
                        pave_block_id: None,
                        source_topo_edge: None,
                    });
                }
            }
            split_sections_at_t_junctions(&mut edges, 0, &surface, None, &[], 1e-7, None).unwrap();
            assert_eq!(edges.len(), expected);
            for edge in &edges {
                assert!(matches!(edge.curve_3d, EdgeCurve::NurbsCurve(_)));
                let (a, b) = edge.traversal_domain();
                assert!(
                    (edge
                        .curve_3d
                        .evaluate_with_endpoints(a, edge.start_3d, edge.end_3d)
                        - edge.start_3d)
                        .length()
                        < 1e-7
                );
                assert!(
                    (edge
                        .curve_3d
                        .evaluate_with_endpoints(b, edge.start_3d, edge.end_3d)
                        - edge.end_3d)
                        .length()
                        < 1e-7
                );
                if expected == 8 {
                    assert!(
                        (edge.start_3d - crossing).length() < 1e-7
                            || (edge.end_3d - crossing).length() < 1e-7
                    );
                }
            }
        }
    }

    fn dummy_pcurve() -> remus_math::curves2d::Curve2D {
        remus_math::curves2d::Curve2D::Line(
            Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
        )
    }

    fn line_section(start: Point3, end: Point3) -> SectionEdge {
        SectionEdge {
            curve_3d: EdgeCurve::Line,
            trim: None,
            pcurve_a: dummy_pcurve(),
            pcurve_b: dummy_pcurve(),
            start,
            end,
            start_uv_a: None,
            end_uv_a: None,
            start_uv_b: None,
            end_uv_b: None,
            target_face: None,
            pave_block_id: None,
        }
    }

    /// The face-64 slit-web regression: a plane face cut by a straight
    /// section plus a marched-NURBS section whose endpoint forms a
    /// T-junction MID-SPAN of the straight one, carrying ~1e-6 of curve-fit
    /// error. The chord-based subdivision split the line at a phantom point
    /// the arc side rejected, the half-edge graph desynchronized, and the
    /// tracer's dangling-edge retreat emitted regions with SLIT (doubled)
    /// edges. With true line×arc crossings and exact-UV co-registration the
    /// arrangement yields the three real regions with every edge used once
    /// per region.
    #[test]
    fn arrangement_splits_fit_error_t_junction_web_without_slits() {
        let mut topo = Topology::new();
        let face_id = make_unit_square_face(&mut topo);
        let face = topo.face(face_id).unwrap();
        let surface = face.surface().clone();
        let wire_pts = collect_wire_points(&topo, face.outer_wire());
        let normal = extract_plane_normal(&surface);
        let frame = PlaneFrame::from_plane_face(normal, &wire_pts);
        let boundary =
            boundary_edges_to_pcurve(&topo, face.outer_wire(), &surface, &wire_pts, Some(&frame))
                .expect("square boundary pcurves");

        // Straight section spanning the square at y = 0.5.
        let s_line = line_section(Point3::new(0.0, 0.5, 0.0), Point3::new(1.0, 0.5, 0.0));

        // Marched section from a T mid-span of the line (with 1e-6 fit error
        // off it) down to the right boundary edge, bulging like a conic.
        let pts = [
            Point3::new(0.5, 0.5 + 1.0e-6, 0.0),
            Point3::new(0.63, 0.44, 0.0),
            Point3::new(0.75, 0.385, 0.0),
            Point3::new(0.87, 0.315, 0.0),
            Point3::new(1.0, 0.25, 0.0),
        ];
        let nurbs = remus_math::nurbs::fitting::interpolate(&pts, 3).unwrap();
        let s_arc = SectionEdge {
            curve_3d: EdgeCurve::NurbsCurve(nurbs),
            trim: None,
            pcurve_a: dummy_pcurve(),
            pcurve_b: dummy_pcurve(),
            start: pts[0],
            end: pts[4],
            start_uv_a: None,
            end_uv_a: None,
            start_uv_b: None,
            end_uv_b: None,
            target_face: None,
            pave_block_id: None,
        };

        let sections = vec![s_line, s_arc];
        let result = split_plane_face_by_arrangement(
            &surface,
            &boundary,
            &sections,
            Rank::A,
            false,
            face_id,
            &frame,
            1.0e-7,
            None,
        )
        .expect("arrangement projection must succeed")
        .expect("arrangement must trace the T-junction web");

        // Upper half, lower-left region, lower-right region.
        assert_eq!(result.len(), 3, "expected the three real regions");

        // No region may traverse the same undirected edge twice (a slit).
        for sub in &result {
            let mut seen = DetHashMap::default();
            for e in &sub.outer_wire {
                let q = |p: Point3| {
                    (
                        (p.x() * 1.0e6).round() as i64,
                        (p.y() * 1.0e6).round() as i64,
                        (p.z() * 1.0e6).round() as i64,
                    )
                };
                let (a, b) = (q(e.start_3d), q(e.end_3d));
                let key = if a <= b { (a, b) } else { (b, a) };
                *seen.entry(key).or_insert(0usize) += 1;
            }
            assert!(
                seen.values().all(|&c| c <= 1),
                "region wire traverses an edge twice (slit): {:?}",
                seen.iter().filter(|&(_, &c)| c > 1).collect::<Vec<_>>()
            );
        }
    }

    fn cyl_edge(curve_3d: EdgeCurve, start_3d: Point3, end_3d: Point3) -> OrientedPCurveEdge {
        // The cylinder arrangement derives every coordinate from the 3D endpoints
        // via `project_point`, so the pcurve / UV / flags are unread placeholders.
        OrientedPCurveEdge {
            curve_3d,
            trim: None,
            pcurve: dummy_pcurve(),
            start_uv: Point2::new(0.0, 0.0),
            end_uv: Point2::new(0.0, 0.0),
            start_3d,
            end_3d,
            forward: true,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        }
    }

    /// A box notch removing the `u ∈ [π/2, π]`, `v ∈ [0, 1]` corner of a unit
    /// cylinder band (`z ∈ [0, 2]`). The angular wire builder figure-eights this
    /// partial-overlap cut; the rectilinear arrangement must instead hand back the
    /// kept comb region plus the removed rectangle, each a simple (non-revisiting)
    /// wire in UV.
    #[test]
    fn cylinder_band_partial_notch_splits_into_comb_and_rectangle() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::CylindricalSurface;

        let cyl =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap();
        let surface = FaceSurface::Cylinder(cyl);
        let bottom = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
            .map(EdgeCurve::Circle)
            .unwrap();
        let top = Circle3D::new(Point3::new(0.0, 0.0, 2.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
            .map(EdgeCurve::Circle)
            .unwrap();
        let ring = Circle3D::new(Point3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
            .map(EdgeCurve::Circle)
            .unwrap();

        // Boundary (seam + rims split at the seam so no edge is a closed circle).
        let boundary = [
            cyl_edge(
                EdgeCurve::Line,
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 2.0),
            ),
            cyl_edge(
                bottom.clone(),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(-1.0, 0.0, 0.0),
            ),
            cyl_edge(
                bottom,
                Point3::new(-1.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
            ),
            cyl_edge(
                top.clone(),
                Point3::new(1.0, 0.0, 2.0),
                Point3::new(-1.0, 0.0, 2.0),
            ),
            cyl_edge(top, Point3::new(-1.0, 0.0, 2.0), Point3::new(1.0, 0.0, 2.0)),
        ];
        let n_boundary = boundary.len();
        // Section: two side generators + the notch's top ring.
        let sections = [
            cyl_edge(
                EdgeCurve::Line,
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(0.0, 1.0, 1.0),
            ),
            cyl_edge(
                EdgeCurve::Line,
                Point3::new(-1.0, 0.0, 0.0),
                Point3::new(-1.0, 0.0, 1.0),
            ),
            cyl_edge(
                ring,
                Point3::new(0.0, 1.0, 1.0),
                Point3::new(-1.0, 0.0, 1.0),
            ),
        ];
        let all_edges: Vec<OrientedPCurveEdge> = boundary.into_iter().chain(sections).collect();

        let mut topo = Topology::new();
        let face_id = make_unit_square_face(&mut topo);
        let result = split_cylinder_band_by_arrangement(
            &surface,
            &all_edges,
            n_boundary,
            Rank::A,
            false,
            face_id,
            1.0e-7,
        )
        .expect("cylinder band arrangement must trace the notch");

        assert_eq!(
            result.len(),
            2,
            "expected the kept comb + the removed rectangle"
        );

        // Neither region may revisit a UV vertex (a figure-eight): the seam sits
        // at both u = u_s and u = u_s + 2π, which are distinct UV points, so a
        // correct partition never lands two edges on the same UV vertex.
        for sub in &result {
            let mut seen = DetHashSet::default();
            for e in &sub.outer_wire {
                let key = (
                    (e.start_uv.x() * 1.0e6).round() as i64,
                    (e.start_uv.y() * 1.0e6).round() as i64,
                );
                assert!(
                    seen.insert(key),
                    "region wire revisits a UV vertex (figure-eight)"
                );
            }
            assert!(sub.outer_wire.len() >= 3, "degenerate region wire");
        }

        // The removed rectangle spans v ∈ [0, 1]; the kept comb reaches v = 2.
        let v_extent = |sub: &SplitSubFace| -> f64 {
            sub.outer_wire
                .iter()
                .map(|e| e.start_uv.y())
                .fold(f64::NEG_INFINITY, f64::max)
        };
        let mut extents: Vec<f64> = result.iter().map(v_extent).collect();
        extents.sort_by(|a, b| a.partial_cmp(b).unwrap());
        assert!(
            extents[0] <= 1.0 + 1.0e-6,
            "removed rectangle should stay at v <= 1"
        );
        assert!(
            extents[1] >= 2.0 - 1.0e-6,
            "kept comb should reach the top rim v = 2"
        );
    }

    /// A tilted (non-axis-aligned) section makes the cut non-rectilinear, so the
    /// function must defer (`None`) and let the greedy path keep the face.
    #[test]
    fn cylinder_band_arrangement_defers_on_non_rectilinear_section() {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::CylindricalSurface;

        let cyl =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap();
        let surface = FaceSurface::Cylinder(cyl);
        let bottom = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
            .map(EdgeCurve::Circle)
            .unwrap();
        let top = Circle3D::new(Point3::new(0.0, 0.0, 2.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
            .map(EdgeCurve::Circle)
            .unwrap();

        let boundary = [
            cyl_edge(
                EdgeCurve::Line,
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 2.0),
            ),
            cyl_edge(
                bottom.clone(),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(-1.0, 0.0, 0.0),
            ),
            cyl_edge(
                bottom,
                Point3::new(-1.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
            ),
            cyl_edge(
                top.clone(),
                Point3::new(1.0, 0.0, 2.0),
                Point3::new(-1.0, 0.0, 2.0),
            ),
            cyl_edge(top, Point3::new(-1.0, 0.0, 2.0), Point3::new(1.0, 0.0, 2.0)),
        ];
        let n_boundary = boundary.len();
        // A "line" whose endpoints project to different u (a helix chord).
        let sections = [cyl_edge(
            EdgeCurve::Line,
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(-1.0, 0.0, 1.0),
        )];
        let all_edges: Vec<OrientedPCurveEdge> = boundary.into_iter().chain(sections).collect();

        let mut topo = Topology::new();
        let face_id = make_unit_square_face(&mut topo);
        assert!(
            split_cylinder_band_by_arrangement(
                &surface,
                &all_edges,
                n_boundary,
                Rank::A,
                false,
                face_id,
                1.0e-7,
            )
            .is_none(),
            "a non-axis-aligned section must defer to the greedy path"
        );
    }

    /// A cap circle whose centre lies inside a sub-face hole is air (the rim
    /// of a drill emerging inside an existing opening) and must be dropped,
    /// while a genuine cap over material is carved into disc + remainder.
    #[test]
    fn distribute_cap_circles_drops_caps_inside_holes() {
        use remus_math::curves::Circle3D;
        use remus_math::curves2d::{Circle2D, Curve2D};

        let mut topo = Topology::new();
        let face_id = make_unit_square_face(&mut topo);
        let face = topo.face(face_id).unwrap();
        let surface = face.surface().clone();
        let wire_pts = collect_wire_points(&topo, face.outer_wire());
        let normal = extract_plane_normal(&surface);
        let frame = PlaneFrame::from_plane_face(normal, &wire_pts);
        let boundary =
            boundary_edges_to_pcurve(&topo, face.outer_wire(), &surface, &wire_pts, Some(&frame))
                .expect("outer boundary pcurves");

        // Square hole around (0.3, 0.3). All UVs must come from the same
        // frame projection the boundary and cap centres use.
        let hole_corners = [
            Point3::new(0.15, 0.15, 0.0),
            Point3::new(0.45, 0.15, 0.0),
            Point3::new(0.45, 0.45, 0.0),
            Point3::new(0.15, 0.45, 0.0),
        ];
        let hole: Vec<OrientedPCurveEdge> = (0..4)
            .map(|i| {
                let (a, b) = (hole_corners[i], hole_corners[(i + 1) % 4]);
                OrientedPCurveEdge {
                    curve_3d: EdgeCurve::Line,
                    trim: None,
                    pcurve: dummy_pcurve(),
                    start_uv: frame.project(a),
                    end_uv: frame.project(b),
                    start_3d: a,
                    end_3d: b,
                    forward: true,
                    source_edge_idx: None,
                    pave_block_id: None,
                    source_topo_edge: None,
                }
            })
            .collect();

        let base = SplitSubFace {
            surface,
            outer_wire: boundary,
            inner_wires: vec![hole],
            reversed: false,
            parent: face_id,
            rank: Rank::A,
            precomputed_interior: None,
        };

        let cap = |cx: f64, cy: f64| -> SectionEdge {
            let r = 0.05;
            let circle =
                Circle3D::new(Point3::new(cx, cy, 0.0), Vec3::new(0.0, 0.0, 1.0), r).unwrap();
            let rim3 = Point3::new(cx + r, cy, 0.0);
            let rim_uv = frame.project(rim3);
            let pcurve =
                Curve2D::Circle(Circle2D::new(frame.project(Point3::new(cx, cy, 0.0)), r).unwrap());
            SectionEdge {
                curve_3d: EdgeCurve::Circle(circle),
                trim: None,
                pcurve_a: pcurve.clone(),
                pcurve_b: pcurve,
                start: rim3,
                end: rim3,
                start_uv_a: Some(rim_uv),
                end_uv_a: Some(rim_uv),
                start_uv_b: Some(rim_uv),
                end_uv_b: Some(rim_uv),
                target_face: None,
                pave_block_id: None,
            }
        };
        let in_hole = cap(0.3, 0.3);
        let genuine = cap(0.7, 0.7);
        let centers = [Point3::new(0.3, 0.3, 0.0), Point3::new(0.7, 0.7, 0.0)];

        let result = distribute_cap_circles(
            &topo,
            face_id,
            vec![base],
            &[in_hole, genuine],
            &centers,
            Rank::A,
            Some(&frame),
            remus_math::tolerance::Tolerance::default().linear,
        )
        .expect("cap-circle projection must succeed");

        assert_eq!(
            result.len(),
            2,
            "genuine cap carves disc + remainder; in-hole cap must be dropped"
        );
        let discs: Vec<&SplitSubFace> = result
            .iter()
            .filter(|sf| {
                sf.outer_wire.len() == 1
                    && matches!(sf.outer_wire[0].curve_3d, EdgeCurve::Circle(_))
            })
            .collect();
        assert_eq!(discs.len(), 1, "exactly one cap disc must be carved");
        let EdgeCurve::Circle(c) = &discs[0].outer_wire[0].curve_3d else {
            unreachable!();
        };
        assert!(
            (c.center() - Point3::new(0.7, 0.7, 0.0)).length() < 1e-9,
            "the carved disc must be the genuine cap, not the in-hole one"
        );
    }

    fn uv_line_edge(a: Point2, b: Point2) -> OrientedPCurveEdge {
        OrientedPCurveEdge {
            curve_3d: EdgeCurve::Line,
            trim: None,
            pcurve: dummy_pcurve(),
            start_uv: a,
            end_uv: b,
            start_3d: Point3::new(a.x(), a.y(), 0.0),
            end_3d: Point3::new(b.x(), b.y(), 0.0),
            forward: true,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        }
    }

    #[test]
    fn b79_internal_line_loops_partition_crossing_holes_and_retain_contacts() {
        let square = [(-2.0, -2.0), (2.0, -2.0), (2.0, 2.0), (-2.0, 2.0)];
        let outer = [(-5.0, -5.0), (5.0, -5.0), (5.0, 5.0), (-5.0, 5.0)];
        let cases = [
            (
                vec![(-4.0, -0.5), (4.0, -0.5), (4.0, 0.5), (-4.0, 0.5)],
                true,
            ),
            // Subdividing a hole edge at a transverse crossing must not turn
            // that crossing into a tangency for dispatch.
            (
                vec![
                    (-4.0, -0.5),
                    (-2.0, -0.5),
                    (2.0, -0.5),
                    (4.0, -0.5),
                    (4.0, 0.5),
                    (2.0, 0.5),
                    (-2.0, 0.5),
                    (-4.0, 0.5),
                ],
                true,
            ),
            (
                vec![(2.0, -1.0), (4.0, -1.0), (4.0, 1.0), (2.0, 1.0)],
                false,
            ),
            (vec![(2.0, 2.0), (3.0, 2.0), (3.0, 3.0), (2.0, 3.0)], false),
            (vec![(2.0, 0.0), (3.0, -1.0), (3.0, 1.0)], false),
            (
                vec![(-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5)],
                false,
            ),
            (
                vec![(-3.0, -3.0), (3.0, -3.0), (3.0, 3.0), (-3.0, 3.0)],
                false,
            ),
            (
                vec![(3.0, -1.0), (4.0, -1.0), (4.0, 1.0), (3.0, 1.0)],
                false,
            ),
        ];
        for scale in [1e-3, 1.0, 1e3] {
            for origin in [Point3::new(0.0, 0.0, 0.0), Point3::new(37.0, -91.0, 13.0)] {
                let frame = PlaneFrame::from_normal_and_point(Vec3::new(0.0, 0.0, 1.0), origin);
                let wire = |points: &[(f64, f64)]| {
                    (0..points.len())
                        .map(|i| {
                            let a = Point2::new(points[i].0 * scale, points[i].1 * scale);
                            let next = points[(i + 1) % points.len()];
                            let b = Point2::new(next.0 * scale, next.1 * scale);
                            let mut edge = uv_line_edge(a, b);
                            edge.start_3d = frame.evaluate(a.x(), a.y());
                            edge.end_3d = frame.evaluate(b.x(), b.y());
                            edge
                        })
                        .collect::<Vec<_>>()
                };
                let sections = wire(&square)
                    .into_iter()
                    .map(|e| line_section(e.start_3d, e.end_3d))
                    .collect::<Vec<_>>();
                for (hole, crossing) in &cases {
                    let result = plane_internal_line_loops(
                        &sections,
                        &frame,
                        &wire(&outer),
                        &[wire(hole)],
                        1e-7 * scale,
                    );
                    assert_eq!(
                        result.is_none(),
                        *crossing,
                        "scale={scale} origin={origin:?} hole={hole:?}"
                    );
                }
                // The same crossing can instead be a section vertex inside
                // an unsplit hole edge. Its incident sections still cross.
                let split_square = [
                    (-2.0, -2.0),
                    (2.0, -2.0),
                    (2.0, -0.5),
                    (2.0, 0.5),
                    (2.0, 2.0),
                    (-2.0, 2.0),
                    (-2.0, 0.5),
                    (-2.0, -0.5),
                ];
                let split_sections = wire(&split_square)
                    .into_iter()
                    .map(|e| line_section(e.start_3d, e.end_3d))
                    .collect::<Vec<_>>();
                assert!(
                    plane_internal_line_loops(
                        &split_sections,
                        &frame,
                        &wire(&outer),
                        &[wire(&cases[0].0)],
                        1e-7 * scale,
                    )
                    .is_none(),
                    "subdivided section crossing at scale={scale} origin={origin:?}"
                );
                // The boxes overlap, but these triangles are separated by x+y.
                let triangle = [(-2.0, -2.0), (2.0, -2.0), (-2.0, 2.0)];
                let hole = [(2.0, 2.0), (2.0, 0.5), (0.5, 2.0)];
                let sections = wire(&triangle)
                    .into_iter()
                    .map(|e| line_section(e.start_3d, e.end_3d))
                    .collect::<Vec<_>>();
                assert!(
                    plane_internal_line_loops(
                        &sections,
                        &frame,
                        &wire(&outer),
                        &[wire(&hole)],
                        1e-7 * scale
                    )
                    .is_some()
                );
            }
        }
    }

    #[test]
    fn pinch_split_separates_figure_eight_into_two_squares() {
        let p = |x: f64, y: f64| Point2::new(x, y);
        let wire = vec![
            uv_line_edge(p(0.0, 0.0), p(1.0, 0.0)),
            uv_line_edge(p(1.0, 0.0), p(1.0, 1.0)),
            uv_line_edge(p(1.0, 1.0), p(2.0, 1.0)),
            uv_line_edge(p(2.0, 1.0), p(2.0, 2.0)),
            uv_line_edge(p(2.0, 2.0), p(1.0, 2.0)),
            uv_line_edge(p(1.0, 2.0), p(1.0, 1.0)),
            uv_line_edge(p(1.0, 1.0), p(0.0, 1.0)),
            uv_line_edge(p(0.0, 1.0), p(0.0, 0.0)),
        ];
        let out = split_loop_at_pinch_vertices(&wire, 1e-7);
        assert_eq!(out.len(), 2, "figure-eight must split into its two cycles");
        for lp in &out {
            assert_eq!(lp.len(), 4);
            let pts = sample_wire_loop_uv(lp);
            assert!((signed_area_2d(&pts).abs() - 1.0).abs() < 1e-9);
        }
        assert!(!wire_loops_self_cross(&out, 1e-7));
    }

    #[test]
    fn pinch_split_drops_pure_out_and_back_excursion() {
        let p = |x: f64, y: f64| Point2::new(x, y);
        let wire = vec![
            uv_line_edge(p(0.0, 0.0), p(1.0, 0.0)),
            uv_line_edge(p(1.0, 0.0), p(1.0, 1.0)),
            uv_line_edge(p(1.0, 1.0), p(2.0, 1.0)),
            uv_line_edge(p(2.0, 1.0), p(1.0, 1.0)),
            uv_line_edge(p(1.0, 1.0), p(0.0, 1.0)),
            uv_line_edge(p(0.0, 1.0), p(0.0, 0.0)),
        ];
        let out = split_loop_at_pinch_vertices(&wire, 1e-7);
        assert_eq!(out.len(), 1, "the zero-area excursion must be dropped");
        assert_eq!(out[0].len(), 4);
        let pts = sample_wire_loop_uv(&out[0]);
        assert!((signed_area_2d(&pts).abs() - 1.0).abs() < 1e-9);
    }

    #[test]
    fn pinch_split_keeps_simple_loop_whole() {
        let p = |x: f64, y: f64| Point2::new(x, y);
        let wire = vec![
            uv_line_edge(p(0.0, 0.0), p(1.0, 0.0)),
            uv_line_edge(p(1.0, 0.0), p(1.0, 1.0)),
            uv_line_edge(p(1.0, 1.0), p(0.0, 1.0)),
            uv_line_edge(p(0.0, 1.0), p(0.0, 0.0)),
        ];
        let out = split_loop_at_pinch_vertices(&wire, 1e-7);
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].len(), 4);
    }
    #[test]
    fn two_nurbs_edges_preserve_a_planar_hole() {
        use remus_math::nurbs::curve::NurbsCurve;
        use remus_topology::{
            edge::{Edge, EdgeId},
            face::Face,
            vertex::Vertex,
            wire::{OrientedEdge, Wire},
        };
        let mut topo = Topology::new();
        let outer = remus_topology::builder::make_polygon_wire(
            &mut topo,
            &[
                Point3::new(-3.0, -3.0, 0.0),
                Point3::new(3.0, -3.0, 0.0),
                Point3::new(3.0, 3.0, 0.0),
                Point3::new(-3.0, 3.0, 0.0),
            ],
            1e-7,
        )
        .unwrap();
        let a = Point3::new(-1.0, 0.0, 0.0);
        let b = Point3::new(1.0, 0.0, 0.0);
        let va = topo.add_vertex(Vertex::new(a, 1e-7));
        let vb = topo.add_vertex(Vertex::new(b, 1e-7));
        let mut edges = Vec::new();
        for y in [1.0, -1.0] {
            let curve = NurbsCurve::new(
                2,
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                vec![a, Point3::new(0.0, y, 0.0), b],
                vec![1.0; 3],
            )
            .unwrap();
            let mut edge = Edge::new(va, vb, EdgeCurve::NurbsCurve(curve));
            edge.set_trim(Some((0.0, 1.0)));
            edges.push(OrientedEdge::new(topo.add_edge(edge), y > 0.0));
        }
        let hole = topo.add_wire(Wire::new(edges, true).unwrap());
        let face = topo.add_face(Face::new(
            outer,
            vec![hole],
            FaceSurface::Plane {
                normal: remus_math::vec::Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        let images = DetHashMap::<EdgeId, Vec<EdgeId>>::default();
        let split = split_face_2d(
            &topo,
            face,
            &[],
            Rank::A,
            &remus_math::tolerance::Tolerance::default(),
            None,
            None,
            &images,
            &OperationContext::new(),
            None,
        )
        .unwrap();
        assert_eq!(split.len(), 1);
        assert_eq!(split[0].inner_wires.len(), 1);
        assert_eq!(split[0].inner_wires[0].len(), 2);
    }

    /// Frustum lateral `r(z) = 2 + z`, `z ∈ [-0.5, 0.5]` (apex `(0,0,-2)`,
    /// 45°), seam at `+x` exactly as `make_cone` builds it, notched from its
    /// TOP rim at `θ ∈ [θ1, θ2]` by ruling → parallel arc (`z = 0`) → ruling,
    /// split through `split_face_2d` with the pipeline's periodicity info.
    fn split_cone_top_rim_notch(theta1: f64, theta2: f64) -> Vec<SplitSubFace> {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::ConicalSurface;
        use remus_topology::edge::Edge;
        use remus_topology::face::Face;
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};
        use std::f64::consts::{FRAC_PI_4, TAU};

        let (z_bot, z_mid, z_top) = (-0.5, 0.0, 0.5);
        let r = |z: f64| 2.0 + z;
        let pt = |theta: f64, z: f64| Point3::new(r(z) * theta.cos(), r(z) * theta.sin(), z);
        let ring = |z: f64| Circle3D::new(Point3::new(0.0, 0.0, z), Vec3::new(0.0, 0.0, 1.0), r(z));

        let mut topo = Topology::new();
        let surface = FaceSurface::Cone(
            ConicalSurface::new(
                Point3::new(0.0, 0.0, -2.0),
                Vec3::new(0.0, 0.0, 1.0),
                FRAC_PI_4,
            )
            .unwrap(),
        );
        let v_bot = topo.add_vertex(Vertex::new(pt(0.0, z_bot), 1e-7));
        let v_top = topo.add_vertex(Vertex::new(pt(0.0, z_top), 1e-7));
        let closed_rim = |topo: &mut Topology, v, z: f64| {
            let c = ring(z).unwrap();
            let start = c.project(pt(0.0, z));
            let mut e = Edge::new(v, v, EdgeCurve::Circle(c));
            e.set_trim(Some((start, start + TAU)));
            topo.add_edge(e)
        };
        let e_bot = closed_rim(&mut topo, v_bot, z_bot);
        let e_top = closed_rim(&mut topo, v_top, z_top);
        let e_seam = topo.add_edge(Edge::new(v_bot, v_top, EdgeCurve::Line));
        let wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(e_bot, true),
                    OrientedEdge::new(e_seam, true),
                    OrientedEdge::new(e_top, false),
                    OrientedEdge::new(e_seam, false),
                ],
                true,
            )
            .unwrap(),
        );
        let fid = topo.add_face(Face::new(wire, vec![], surface.clone()));
        let wire_pts = [pt(0.0, z_bot), pt(0.0, z_top)];

        let section = |curve: EdgeCurve, start: Point3, end: Point3| {
            // Circle sections carry their exact angular trim; lines need none.
            let trim = if let EdgeCurve::Circle(c) = &curve {
                let a = c.project(start);
                Some((a, a + (c.project(end) - a).rem_euclid(TAU)))
            } else {
                None
            };
            let pcurve = crate::builder::pcurve_compute::compute_pcurve_on_surface(
                &curve, start, end, &surface, &wire_pts, None,
            )
            .unwrap();
            SectionEdge {
                curve_3d: curve,
                trim,
                pcurve_a: pcurve.clone(),
                pcurve_b: pcurve,
                start,
                end,
                start_uv_a: None,
                end_uv_a: None,
                start_uv_b: None,
                end_uv_b: None,
                target_face: None,
                pave_block_id: None,
            }
        };
        let sections = [
            section(EdgeCurve::Line, pt(theta1, z_top), pt(theta1, z_mid)),
            section(
                EdgeCurve::Circle(ring(z_mid).unwrap()),
                pt(theta1, z_mid),
                pt(theta2, z_mid),
            ),
            section(EdgeCurve::Line, pt(theta2, z_mid), pt(theta2, z_top)),
        ];
        split_face_2d(
            &topo,
            fid,
            &sections,
            Rank::A,
            &remus_math::tolerance::Tolerance::default(),
            None,
            Some(&SurfaceInfo::Parametric {
                u_periodic: true,
                v_periodic: false,
            }),
            &DetHashMap::default(),
            &OperationContext::new(),
            None,
        )
        .unwrap()
    }

    /// Total angular span of the circle-arc edges lying on the rim `z`,
    /// summed over every sub-face wire (outer and inner).
    fn rim_span(split: &[SplitSubFace], z: f64) -> f64 {
        split
            .iter()
            .flat_map(|sf| sf.outer_wire.iter().chain(sf.inner_wires.iter().flatten()))
            .filter_map(|e| {
                let EdgeCurve::Circle(c) = &e.curve_3d else {
                    return None;
                };
                if (c.center().z() - z).abs() >= 1e-9 {
                    return None;
                }
                let (ns, ne) = if e.forward {
                    (e.start_3d, e.end_3d)
                } else {
                    (e.end_3d, e.start_3d)
                };
                let a = c.project(ns);
                Some((c.project(ne) - a).rem_euclid(std::f64::consts::TAU))
            })
            .sum()
    }

    /// B32 (box–cone sibling fuse): a cone lateral notched from ONE rim, away
    /// from the seam. The complement region is an annulus (bottom rim, seam,
    /// notched top rim, seam back). Both seam uses carry the same stored `u`,
    /// so the greedy walker closed "seam up → notched rim → seam down" as if
    /// it bounded a disc and discarded the bottom rim; the GFA then dropped
    /// that rim and the cap beyond it. The split must keep every rim arc in
    /// exactly one sub-face: the bottom rim sums to a full turn, the top rim
    /// to a full turn (notch arc + complement arcs), for every seam-relative
    /// notch placement — including one straddling the antipodal rim split.
    #[test]
    fn cone_rim_notch_away_from_seam_keeps_far_rim() {
        use std::f64::consts::TAU;
        for (theta1, theta2) in [(2.2, 3.3), (0.6, 1.4), (4.0, 5.2), (2.8, 3.6)] {
            let split = split_cone_top_rim_notch(theta1, theta2);
            assert_eq!(
                split.len(),
                2,
                "notch [{theta1}, {theta2}]: notch + annulus"
            );
            let bottom = rim_span(&split, -0.5);
            let top = rim_span(&split, 0.5);
            assert!(
                (bottom - TAU).abs() < 1e-9,
                "notch [{theta1}, {theta2}]: bottom rim covers {bottom:.6} rad of a full \
                 turn (orphaned by the split)"
            );
            assert!(
                (top - TAU).abs() < 1e-9,
                "notch [{theta1}, {theta2}]: top rim covers {top:.6} rad of a full turn"
            );
            // The annulus carries the seam (both uses) and the bottom rim; the
            // notch carries neither.
            let seam_uses = |sf: &SplitSubFace| {
                sf.outer_wire
                    .iter()
                    .filter(|e| {
                        matches!(e.curve_3d, EdgeCurve::Line)
                            && (e.start_3d.y().abs() < 1e-9 && e.end_3d.y().abs() < 1e-9)
                            && e.start_3d.x() > 0.0
                    })
                    .count()
            };
            let mut uses: Vec<usize> = split.iter().map(seam_uses).collect();
            uses.sort_unstable();
            assert_eq!(
                uses,
                vec![0, 2],
                "notch [{theta1}, {theta2}]: seam pair placement"
            );
        }
    }

    /// A whole closed hole edge on `curve`, for the internal-loop guard.
    fn hole_edge(curve: EdgeCurve, domain: (f64, f64)) -> OrientedPCurveEdge {
        let seam = curve.evaluate_with_endpoints(
            domain.0,
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 0.0, 0.0),
        );
        OrientedPCurveEdge {
            curve_3d: curve,
            trim: Some(domain),
            pcurve: remus_math::curves2d::Curve2D::Line(
                Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
            ),
            start_uv: Point2::new(0.0, 0.0),
            end_uv: Point2::new(0.0, 0.0),
            start_3d: seam,
            end_3d: seam,
            forward: true,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        }
    }

    fn z_frame() -> PlaneFrame {
        PlaneFrame::from_normal_and_point(Vec3::new(0.0, 0.0, 1.0), Point3::new(0.0, 0.0, 0.0))
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn plane_retry_caps_the_grid_before_sampling() {
        let circle = remus_math::curves::Circle3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
        )
        .unwrap();
        // A point outside the circle forces a retry. The first grid fits
        // exactly at 4096 arcs. At 1025 arcs the retry is already too large.
        for (count, expected) in [(4097, 0), (4096, 8), (1025, 8)] {
            let angle = |i: i32| std::f64::consts::TAU * f64::from(i) / f64::from(count);
            let wire: Vec<_> = (0..count)
                .map(|i| {
                    let mut arc =
                        hole_edge(EdgeCurve::Circle(circle.clone()), (angle(i), angle(i + 1)));
                    arc.end_3d = circle.evaluate(angle(i + 1));
                    arc
                })
                .collect();
            sampling::LAST_MEASURED_GRID.set(0);
            let p = plane_interior_clear_of_chords(&wire, &z_frame(), Point2::new(2.0, 0.0));
            assert!(p.is_none());
            assert_eq!(sampling::LAST_MEASURED_GRID.get(), expected, "{count} arcs");
        }
    }

    /// A strip `x ∈ [arc(y), 0]`, `y ∈ [0, 6.29]` on `z = 0` whose left side
    /// is a conic arc bowing towards `x = 0` (the cell a box face keeps
    /// beside an inclined frustum): the centroid of its eight-sample
    /// polygon lies between a chord and the arc, outside the strip. The
    /// retried sample must lie in the strip, clear of the arc.
    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn a_strip_beside_a_noncircular_conic_is_witnessed_inside_it() {
        use remus_math::curves::{Ellipse3D, Hyperbola3D, Parabola3D};
        /// The conic's name, curve, native trim, traversal sense, and its
        /// implicit reading: positive in the strip, negative past the arc.
        type Case = (
            &'static str,
            EdgeCurve,
            (f64, f64),
            bool,
            Box<dyn Fn(Point3) -> f64>,
        );
        const H: f64 = 6.29;
        let (x, y, z) = (
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        // Ellipse: centre (−1.75, H/2 + 0.4), semi-axis 4 along y, 1 along x.
        let ellipse_centre = Point3::new(-1.75, 0.5 * H + 0.4, 0.0);
        let ellipse = Ellipse3D::with_axes(ellipse_centre, z, 4.0, 1.0, y, x).unwrap();
        let in_ellipse = move |p: Point3| {
            let (dx, dy) = (p.x() - ellipse_centre.x(), p.y() - ellipse_centre.y());
            dx * dx + (dy / 4.0) * (dy / 4.0) - 1.0
        };
        let e_top = ((H - ellipse_centre.y()) / 4.0).acos();
        let e_bottom = (-ellipse_centre.y() / 4.0).acos();
        // Hyperbola: vertex (−0.75, H/2 + 1.95), opening towards −x,
        // semi-axes 1.5 and 2.5.
        let hyperbola_centre = Point3::new(0.75, 0.5 * H + 1.95, 0.0);
        let hyperbola = Hyperbola3D::with_axes(hyperbola_centre, -z, -x, 1.5, 2.5).unwrap();
        let in_hyperbola = move |p: Point3| {
            let (dx, dy) = (p.x() - hyperbola_centre.x(), p.y() - hyperbola_centre.y());
            // Positive between the branch and x = 0, like the ellipse's
            // reading outside the ellipse.
            1.0 - (dx / 1.5) * (dx / 1.5) + (dy / 2.5) * (dy / 2.5)
        };
        let h_top = ((H - hyperbola_centre.y()) / 2.5).asinh();
        let h_bottom = (-hyperbola_centre.y() / 2.5).asinh();
        // Parabola x = -1.70 - (y - cy)² / 10. The centroid lies
        // just past the arc, between its two central samples.
        let cy = 0.5 * H + 0.4;
        let parabola = Parabola3D::with_axes(Point3::new(-1.70, cy, 0.0), -x, y, 2.5).unwrap();
        let cases: [Case; 3] = [
            (
                "parabola",
                EdgeCurve::Parabola(parabola),
                (-cy, H - cy),
                false,
                Box::new(move |p| p.x() + 1.70 + (p.y() - cy).powi(2) / 10.0),
            ),
            (
                "ellipse",
                EdgeCurve::Ellipse(ellipse),
                (e_top, e_bottom),
                true,
                Box::new(in_ellipse),
            ),
            (
                "hyperbola",
                EdgeCurve::Hyperbola(hyperbola),
                (h_bottom, h_top),
                false,
                Box::new(in_hyperbola),
            ),
        ];
        let frame = z_frame();
        for (name, curve, trim, forward, conic) in cases {
            let (t_top, t_bottom) = if forward { trim } else { (trim.1, trim.0) };
            let origin = Point3::new(0.0, 0.0, 0.0);
            let top = curve.evaluate_with_endpoints(t_top, origin, origin);
            let bottom = curve.evaluate_with_endpoints(t_bottom, origin, origin);
            let line = |a: Point3, b: Point3| OrientedPCurveEdge {
                curve_3d: EdgeCurve::Line,
                trim: None,
                pcurve: dummy_pcurve(),
                start_uv: frame.project(a),
                end_uv: frame.project(b),
                start_3d: a,
                end_3d: b,
                forward: true,
                source_edge_idx: None,
                pave_block_id: None,
                source_topo_edge: None,
            };
            let mut arc = line(top, bottom);
            arc.curve_3d = curve;
            arc.trim = Some(trim);
            arc.forward = forward;
            // Lower the right corner for the parabola so the centroid is
            // between sample heights instead of at the middle node.
            let right = if name == "parabola" { H - 2.2 } else { H };
            let (o, up) = (Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, right, 0.0));
            // Widen the strip so its first sample already clears the chords.
            let (a, b) = (o + x * 10.0, up + x * 10.0);
            let wide = [line(a, b), line(b, top), arc.clone(), line(bottom, a)];
            let initial =
                sample_interior_point(&sampling::sample_wire_loop_uv_via_frame(&wide, &frame));
            assert!(
                plane_interior_clear_of_chords(&wide, &frame, initial).is_none(),
                "{name}"
            );
            let wire = vec![line(o, up), line(up, top), arc, line(bottom, o)];
            // The first sample lies past the arc: the case needs the retry.
            let first =
                sample_interior_point(&sampling::sample_wire_loop_uv_via_frame(&wire, &frame));
            let first = frame.evaluate(first.x(), first.y());
            assert!(
                conic(first) < 0.0,
                "{name}: first sample {first:?} in the strip"
            );
            let sub_face = SplitSubFace {
                surface: FaceSurface::Plane { normal: z, d: 0.0 },
                outer_wire: wire,
                inner_wires: Vec::new(),
                reversed: false,
                parent: make_unit_square_face(&mut Topology::new()),
                rank: Rank::A,
                precomputed_interior: None,
            };
            let p = interior_point_3d(&sub_face, Some(&frame));
            assert!(
                conic(p) > 1e-3 && p.x() < -1e-3 && p.y() > 1e-3 && p.y() < H - 1e-3,
                "{name}: witness {p:?} outside the strip"
            );
        }
    }

    #[test]
    fn a_long_section_just_inside_a_round_hole_crosses_it() {
        // An R18 hole and a section 2e6 long, 1e-6 inside its top: the half
        // chord (6e-3) is far past the tolerance, but `b² − c` at 1e12
        // rounded it to nothing and read a graze.
        let circle = remus_math::curves::Circle3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            18.0,
        )
        .unwrap();
        let edge = hole_edge(EdgeCurve::Circle(circle), (0.0, std::f64::consts::TAU));
        let frame = z_frame();
        // A line tangent to the hole is taken to cross it: the rounding of
        // its distance allows a half chord past the tolerance, and the
        // shortcut is only ever declined by it.
        for (y, crosses) in [
            (17.999_999, true),
            (18.0, true),
            (18.001, false),
            (0.0, true),
        ] {
            for reach in [30.0, 1e6] {
                let (a, b) = (Point3::new(-reach, y, 0.0), Point3::new(reach, y, 0.0));
                assert_eq!(
                    segment_crosses_curved_hole_edge(a, b, &edge, &frame, 1e-7),
                    crosses,
                    "y {y}, reach {reach}"
                );
            }
        }
    }

    #[test]
    fn a_long_section_near_tangency_crosses_a_small_hole() {
        // The line `y = x + 1` crosses a circle of radius `1/√2 + 1e-12`
        // with a half chord of 1.19e-6; a segment 2e6 long along it rounded
        // the line's distance past the radius.
        let circle = remus_math::curves::Circle3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            0.707_106_781_187_547_4,
        )
        .unwrap();
        let edge = hole_edge(EdgeCurve::Circle(circle), (0.0, std::f64::consts::TAU));
        let crosses = |c: f64| {
            let (a, b) = (
                Point3::new(-1e6, c - 1e6, 0.0),
                Point3::new(1e6, c + 1e6, 0.0),
            );
            segment_crosses_curved_hole_edge(a, b, &edge, &z_frame(), 1e-7)
        };
        assert!(crosses(1.0));
        // Clear of the circle by 1e-3, the same line misses it.
        assert!(!crosses(1.001_414_213_563_787_3));
    }

    #[test]
    fn a_root_near_a_section_end_within_rounding_is_not_dropped() {
        // A unit circle and the line `y = 1 − 2⁻⁵⁰` from `x = 1e-8` to 2:
        // its crossing at `x ≈ 4.2e-8` lies 3.2e-8 inside the segment, past
        // the 1e-9 end window, but closer to the line's foot (`x = 0`) than
        // the rounding of the line's distance can tell. Read at the foot,
        // the crossing fell outside the segment and the hole was passed.
        let circle = remus_math::curves::Circle3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
        )
        .unwrap();
        let edge = hole_edge(EdgeCurve::Circle(circle), (0.0, std::f64::consts::TAU));
        let y = 1.0 - 2f64.powi(-50);
        let (a, b) = (Point3::new(1e-8, y, 0.0), Point3::new(2.0, y, 0.0));
        assert!(segment_crosses_curved_hole_edge(
            a,
            b,
            &edge,
            &z_frame(),
            1e-9
        ));
        assert!(segment_crosses_curved_hole_edge(
            b,
            a,
            &edge,
            &z_frame(),
            1e-9
        ));
        // A crossing well inside a segment is still found, and a segment
        // well clear of the circle still misses it.
        let inside = (Point3::new(-2.0, 0.5, 0.0), Point3::new(0.0, 0.5, 0.0));
        assert!(segment_crosses_curved_hole_edge(
            inside.0,
            inside.1,
            &edge,
            &z_frame(),
            1e-9
        ));
        let clear = (Point3::new(-2.0, 1.5, 0.0), Point3::new(2.0, 1.5, 0.0));
        assert!(!segment_crosses_curved_hole_edge(
            clear.0,
            clear.1,
            &edge,
            &z_frame(),
            1e-9
        ));
    }

    #[test]
    fn a_root_read_within_its_rounding_keeps_its_arc_and_its_diameter() {
        let circle = remus_math::curves::Circle3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
        )
        .unwrap();
        // The line `y = 1 − 2⁻⁵⁰` across the circle: its crossing at
        // `x ≈ 4.2e-8` lies on a short arc about it, which a point read
        // anywhere else in the root's rounding interval misses.
        let y = 1.0 - 2f64.powi(-50);
        let (a, b) = (Point3::new(-1.0, y, 0.0), Point3::new(1.0, y, 0.0));
        let root = circle.project(Point3::new(4.215e-8, y, 0.0));
        for (lo, hi) in [(root - 1e-8, root + 1e-8), (root - 2e-8, root - 1e-8)] {
            let edge = hole_edge(EdgeCurve::Circle(circle.clone()), (lo, hi));
            assert!(segment_crosses_curved_hole_edge(
                a,
                b,
                &edge,
                &z_frame(),
                1e-9
            ));
            assert!(segment_crosses_curved_hole_edge(
                b,
                a,
                &edge,
                &z_frame(),
                1e-9
            ));
        }
        // An arc a tenth of a radian off both roots is still passed.
        let far = hole_edge(EdgeCurve::Circle(circle.clone()), (root + 0.1, root + 0.2));
        assert!(!segment_crosses_curved_hole_edge(
            a,
            b,
            &far,
            &z_frame(),
            1e-9
        ));
        // A diameter 2e15 long: its ends' rounding exceeds the radius, so
        // the crossings at `x = ±1` are undecided, never passed.
        let whole = hole_edge(EdgeCurve::Circle(circle), (0.0, std::f64::consts::TAU));
        let (a, b) = (Point3::new(-1e15, 0.0, 0.0), Point3::new(1e15, 0.0, 0.0));
        assert!(segment_crosses_curved_hole_edge(
            a,
            b,
            &whole,
            &z_frame(),
            1e-9
        ));
    }

    #[test]
    fn a_root_far_from_the_origin_is_read_on_its_own_arc() {
        // A unit circle `2⁵²` out, where model coordinates are whole units:
        // the line `y = 0.5` crosses it at `x = 2⁵² ± √3/2`, which points
        // rebuilt in model coordinates would both round onto `x = 2⁵² + 1`.
        let far = 2f64.powi(52);
        let circle = remus_math::curves::Circle3D::new(
            Point3::new(far, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
        )
        .unwrap();
        let (a, b) = (
            Point3::new(far - 2.0, 0.5, 0.0),
            Point3::new(far + 2.0, 0.5, 0.0),
        );
        // The roots' parameters, read on offsets from the centre.
        let angle = |d: Vec3| {
            d.dot(circle.v_axis())
                .atan2(d.dot(circle.u_axis()))
                .rem_euclid(std::f64::consts::TAU)
        };
        let half = 0.75_f64.sqrt();
        let (near, far_root) = (
            angle(Vec3::new(half, 0.5, 0.0)),
            angle(Vec3::new(-half, 0.5, 0.0)),
        );
        for (trim, crosses) in [
            ((near - 0.005, near + 0.005), true),
            ((far_root - 0.005, far_root + 0.005), true),
            ((near + 0.08, near + 0.18), false),
            ((far_root + 0.08, far_root + 0.18), false),
        ] {
            let edge = hole_edge(EdgeCurve::Circle(circle.clone()), trim);
            for (s, e) in [(a, b), (b, a)] {
                assert_eq!(
                    segment_crosses_curved_hole_edge(s, e, &edge, &z_frame(), 1e-9),
                    crosses,
                    "trim {trim:?}"
                );
            }
        }
    }

    #[test]
    fn a_frame_that_is_not_orthonormal_is_read_on_its_own_parameter() {
        use remus_math::curves::{Circle3D, Ellipse3D};
        let (o, z) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let crosses = |curve: EdgeCurve, trim: (f64, f64), a: Point3, b: Point3, tol: f64| {
            let edge = hole_edge(curve, trim);
            [(a, b), (b, a)]
                .map(|(s, e)| segment_crosses_curved_hole_edge(s, e, &edge, &z_frame(), tol))
        };
        // A "circle" whose stored u axis is twice too long traces an
        // ellipse; its root at `π/6` lies at `x = √3`, not at `√3/4`.
        let long_u = Circle3D::with_axes(
            o,
            z,
            1.0,
            Vec3::new(2.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let (a, b) = (Point3::new(0.75, 0.5, 0.0), Point3::new(2.0, 0.5, 0.0));
        assert_eq!(
            crosses(EdgeCurve::Circle(long_u.clone()), (0.0, 1.0), a, b, 1e-9),
            [true; 2]
        );
        assert_eq!(
            crosses(EdgeCurve::Circle(long_u), (1.0, 2.0), a, b, 1e-9),
            [false; 2]
        );
        // Axes 5e-10 from square: the x axis crosses the circle at its
        // parameter 0, inside a trim 2e-10 wide.
        let leaning_v = Circle3D::with_axes(
            o,
            z,
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(5e-10, 1.0, 0.0),
        )
        .unwrap();
        let (a, b) = (Point3::new(0.5, 0.0, 0.0), Point3::new(1.5, 0.0, 0.0));
        assert_eq!(
            crosses(EdgeCurve::Circle(leaning_v), (-1e-10, 1e-10), a, b, 1e-9),
            [true; 2]
        );
        // A u axis 5e-10 long: the half chord along it is 1 + 5e-10, past
        // a tolerance of 1.
        let stretched = Circle3D::with_axes(
            o,
            z,
            1.0,
            Vec3::new(1.0 + 5e-10, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let (a, b) = (Point3::new(-3.0, 0.0, 0.0), Point3::new(3.0, 0.0, 0.0));
        assert_eq!(
            crosses(EdgeCurve::Circle(stretched), (-0.1, 0.1), a, b, 1.0),
            [true; 2]
        );
        // Semi-axes 1e155 and 1e-155, whose ratio overflows: the minor axis
        // crosses at `π/2`.
        let thin = Ellipse3D::with_axes(
            o,
            z,
            1e155,
            1e-155,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let (a, b) = (
            Point3::new(0.0, 0.5e-155, 0.0),
            Point3::new(0.0, 1.5e-155, 0.0),
        );
        assert_eq!(
            crosses(EdgeCurve::Ellipse(thin), (1.5, 1.6), a, b, 1e-160),
            [true; 2]
        );
        // A `2⁵⁴` by 1 ellipse about a centre `2⁵⁴` away on skew axes: both
        // ends' offsets round onto one chart point, but the segment crosses
        // at parameter 0.
        let far = 2f64.powi(54);
        let skew_far = Ellipse3D::with_axes(
            Point3::new(-far, 0.0, 0.0),
            z,
            far,
            1.0,
            Vec3::new(1.0, 1.0, 0.0),
            Vec3::new(1.0, -1.0, 0.0),
        )
        .unwrap();
        let (a, b) = (Point3::new(-0.75, far, 0.0), Point3::new(0.75, far, 0.0));
        assert_eq!(
            crosses(EdgeCurve::Ellipse(skew_far), (-0.1, 0.1), a, b, 1e-9),
            [true; 2]
        );
        // Axes 63° apart: the chart diameter along `(1, 1)` crosses at `π/4`,
        // `√(13/8) ≈ 1.275` from the centre, past a tolerance of 1.2 though
        // each axis alone stretches it by at most `√1.25 ≈ 1.118`.
        let skew = Circle3D::with_axes(
            o,
            z,
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.5, 1.0, 0.0),
        )
        .unwrap();
        let (a, b) = (Point3::new(-3.0, -2.0, 0.0), Point3::new(3.0, 2.0, 0.0));
        assert_eq!(
            crosses(EdgeCurve::Circle(skew), (0.7, 0.9), a, b, 1.2),
            [true; 2]
        );
        // Axes `2²⁵⁵` and `2²⁵⁶` long: their Gram determinant is finite, its
        // product with the radius is not. The segment crosses at
        // `acos(0.75)`.
        let huge = Ellipse3D::with_axes(
            o,
            z,
            4.0,
            1.0,
            Vec3::new(2f64.powi(255), 0.0, 0.0),
            Vec3::new(0.0, 2f64.powi(256), 0.0),
        )
        .unwrap();
        let (a, b) = (
            Point3::new(3.0 * 2f64.powi(255), 0.5 * 2f64.powi(256), 0.0),
            Point3::new(3.0 * 2f64.powi(255), 0.75 * 2f64.powi(256), 0.0),
        );
        assert_eq!(
            crosses(EdgeCurve::Ellipse(huge), (0.7, 0.8), a, b, 1e-9),
            [true; 2]
        );
    }

    #[test]
    fn a_section_between_an_ellipse_and_its_chords_crosses_it() {
        // A tilted 10 × 4 ellipse; a section 1e-4 under its highest point
        // crosses it twice, though a chord polygon of it can lie wholly below.
        let ellipse = remus_math::curves::Ellipse3D::new_with_ref(
            Point3::new(3.0, -2.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            10.0,
            4.0,
            Vec3::new(1.0, 0.7, 0.0),
        )
        .unwrap();
        let top = (0..200_000)
            .map(|k| {
                ellipse
                    .evaluate(f64::from(k) * std::f64::consts::TAU / 200_000.0)
                    .y()
            })
            .fold(f64::NEG_INFINITY, f64::max);
        let edge = hole_edge(EdgeCurve::Ellipse(ellipse), (0.0, std::f64::consts::TAU));
        let frame = z_frame();
        for (y, crosses) in [(top - 1e-4, true), (top + 1e-3, false), (-2.0, true)] {
            let (a, b) = (Point3::new(-40.0, y, 0.0), Point3::new(40.0, y, 0.0));
            assert_eq!(
                segment_crosses_curved_hole_edge(a, b, &edge, &frame, 1e-7),
                crosses,
                "y {y}"
            );
        }
        // A section ending inside the ellipse crosses it once.
        let (a, b) = (Point3::new(3.0, -2.0, 0.0), Point3::new(40.0, -2.0, 0.0));
        assert!(segment_crosses_curved_hole_edge(a, b, &edge, &frame, 1e-7));
    }

    #[test]
    fn a_nurbs_hole_edge_is_read_by_its_control_box() {
        let curve = remus_math::nurbs::curve::NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 2.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
            ],
            vec![1.0, 1.0, 1.0],
        )
        .unwrap();
        let edge = hole_edge(EdgeCurve::NurbsCurve(curve), (0.0, 1.0));
        let frame = z_frame();
        let crosses = |a: (f64, f64), b: (f64, f64)| {
            segment_crosses_curved_hole_edge(
                Point3::new(a.0, a.1, 0.0),
                Point3::new(b.0, b.1, 0.0),
                &edge,
                &frame,
                1e-7,
            )
        };
        // Through the arch, and over it inside the box (taken as crossing).
        assert!(crosses((-1.0, 0.5), (3.0, 0.5)));
        assert!(crosses((-1.0, 1.5), (3.0, 1.5)));
        // Clear of the box.
        assert!(!crosses((-1.0, 2.5), (3.0, 2.5)));
        assert!(!crosses((3.0, -1.0), (3.0, 3.0)));
    }
}
