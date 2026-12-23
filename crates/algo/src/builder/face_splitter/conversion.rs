// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Coordinate/type conversions between 3D, UV, and topology types.

use remus_math::det_hash::DetHashMap;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::FaceSurface;

use super::super::pcurve_compute::{
    compute_pcurve_on_surface_in_domain, project_point_on_surface,
    reconstruct_structural_sampling_domain, sample_edge_to_uv,
};
use super::super::plane_frame::PlaneFrame;
use super::super::split_types::OrientedPCurveEdge;

pub(super) fn reconciliation_band(points: &[Point3], minimum: f64) -> f64 {
    let (min, max) = points.iter().fold(
        (
            Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
            Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
        ),
        |(min, max), p| {
            (
                Point3::new(min.x().min(p.x()), min.y().min(p.y()), min.z().min(p.z())),
                Point3::new(max.x().max(p.x()), max.y().max(p.y()), max.z().max(p.z())),
            )
        },
    );
    minimum.max((max - min).length() * 1e-3)
}

/// Collect 3D vertex positions from a wire's edges.
pub fn collect_wire_points(topo: &Topology, wire_id: remus_topology::wire::WireId) -> Vec<Point3> {
    let wire = match topo.wire(wire_id) {
        Ok(w) => w,
        Err(_) => return Vec::new(),
    };
    let mut pts = Vec::new();
    for oe in wire.edges() {
        if let Ok(edge) = topo.edge(oe.edge())
            && let Ok(v) = topo.vertex(edge.start())
        {
            pts.push(v.point());
        }
    }
    pts
}

/// Extract the plane normal from a `FaceSurface`, defaulting to +Z.
pub(super) fn extract_plane_normal(surface: &FaceSurface) -> Vec3 {
    if let FaceSurface::Plane { normal, .. } = surface {
        *normal
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    }
}

/// Convert a wire's edges to `OrientedPCurveEdge`s on a surface.
pub(super) fn boundary_edges_to_pcurve(
    topo: &Topology,
    wire_id: remus_topology::wire::WireId,
    surface: &FaceSurface,
    wire_pts: &[Point3],
    frame: Option<&PlaneFrame>,
) -> Result<Vec<OrientedPCurveEdge>, crate::error::AlgoError> {
    boundary_edges_to_pcurve_with_images(
        topo,
        wire_id,
        surface,
        wire_pts,
        frame,
        &DetHashMap::default(),
        &[],
        0.0,
    )
}

/// [`boundary_edges_to_pcurve`] with pave-split edge images applied: a wire
/// edge the pave machinery split (an EF/EE crossing pave on the operand
/// boundary) is expanded into its image pieces, so the face splitter sees
/// the boundary VERTEX at each crossing and can end a partition there.
/// Without the expansion the outer boundary keeps the unsplit original, the
/// face cannot partition at its own exit pave, and its sub-faces mismatch
/// the neighbouring faces' image-split edges along the whole span (the
/// kumiko z~9.9 missing-face root). Expansion covers demand-gated line images
/// and circular NURBS junctions, mirroring `rebuild_face_with_edge_images`.
#[allow(clippy::too_many_arguments)]
pub(super) fn boundary_edges_to_pcurve_with_images(
    topo: &Topology,
    wire_id: remus_topology::wire::WireId,
    surface: &FaceSurface,
    wire_pts: &[Point3],
    frame: Option<&PlaneFrame>,
    edge_images: &DetHashMap<remus_topology::edge::EdgeId, Vec<remus_topology::edge::EdgeId>>,
    anchors: &[Point3],
    linear_tolerance: f64,
) -> Result<Vec<OrientedPCurveEdge>, crate::error::AlgoError> {
    // Scale the reconciliation band with this face rather than treating
    // 0.003 model units as universally negligible. This preserves the
    // measured allowance on the reference-size fixture without consuming
    // intentional clearances in geometrically smaller models.
    let anchor_band = reconciliation_band(wire_pts, linear_tolerance);
    let weld_band = linear_tolerance * 100.0;
    let wire = match topo.wire(wire_id) {
        Ok(w) => w,
        Err(_) => return Ok(Vec::new()),
    };

    let junction_near_anchor = |imgs: &[remus_topology::edge::EdgeId]| -> bool {
        for pair in imgs.windows(2) {
            let (Ok(e0), Ok(e1)) = (topo.edge(pair[0]), topo.edge(pair[1])) else {
                continue;
            };
            for vid in [e0.start(), e0.end()] {
                if (vid == e1.start() || vid == e1.end())
                    && let Ok(vertex) = topo.vertex(vid)
                {
                    let point = vertex.point();
                    if anchors.iter().any(|anchor| {
                        let distance = (*anchor - point).length();
                        distance > weld_band && distance <= anchor_band
                    }) {
                        return true;
                    }
                }
            }
        }
        false
    };

    // A NURBS boundary arc does NOT split inside the planar arrangement (its
    // arrangement representation is chord-based), so a section endpoint that
    // COINCIDES with one of its pave junctions still cannot anchor — the
    // opposite of the Line case, where coincident junctions are served by the
    // calibrated boundary-splitting machinery and expansion would perturb it.
    // Expand a NURBS edge only when a junction is weld-COINCIDENT with a
    // section endpoint (the coaxial wedge: EF paves the arcs at the exact
    // crossings and the clip lands the section endpoints on those same
    // points, agreeing to ~1e-9). Marched sections whose endpoints sit in
    // the wider anchor band but off the junction (~1e-3, the snapClip
    // deepened-notch cut) go through their calibrated un-expanded machinery;
    // expanding there broke that fixture's edge pairing.
    // Circle-likeness gate: the expansion serves analytic revolve arcs
    // serialized as NURBS. A marched free-form NURBS boundary (the snapClip
    // deepened-notch walls) has its own calibrated machinery that expansion
    // breaks, and it is never a circle: sample five points, fit the circle
    // through three, and require the rest to sit on it within 1e-6.
    let nurbs_is_circular = |eid: remus_topology::edge::EdgeId| -> bool {
        let Ok(edge) = topo.edge(eid) else {
            return false;
        };
        let (Ok(sv), Ok(ev)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
            return false;
        };
        let (sp, ep) = (sv.point(), ev.point());
        if edge.strict_domain().is_err() {
            return false;
        }
        let domain = reconstruct_structural_sampling_domain(edge.curve(), sp, ep);
        let pts: Vec<Point3> = [0.0, 0.25, 0.5, 0.75, 1.0]
            .iter()
            .map(|&f| {
                super::super::pcurve_compute::evaluate_edge_at_t(edge.curve(), sp, ep, domain, f)
            })
            .collect();
        let (a, b, c) = (pts[0], pts[2], pts[4]);
        let (u, v) = (b - a, c - a);
        let w = u.cross(v);
        let w2 = w.length_squared();
        if w2 < 1e-18 {
            return false;
        }
        let center = a
            + (v.cross(w) * u.length_squared() + w.cross(u) * v.length_squared())
                * (1.0 / (2.0 * w2));
        let r = (a - center).length();
        if r < 1e-9 {
            return false;
        }
        pts.iter()
            .all(|p| ((*p - center).length() - r).abs() <= 1e-6 * r.max(1.0))
    };

    let junction_in_band_nurbs = |imgs: &[remus_topology::edge::EdgeId]| -> bool {
        for w in imgs.windows(2) {
            let (Ok(e0), Ok(e1)) = (topo.edge(w[0]), topo.edge(w[1])) else {
                continue;
            };
            for vid in [e0.start(), e0.end()] {
                if (vid == e1.start() || vid == e1.end())
                    && let Ok(v) = topo.vertex(vid)
                {
                    let p = v.point();
                    if anchors.iter().any(|a| (*a - p).length() <= weld_band) {
                        return true;
                    }
                }
            }
        }
        false
    };

    let mut pieces: Vec<(remus_topology::edge::EdgeId, bool)> = Vec::new();
    for oe in wire.edges() {
        let curve_kind = topo.edge(oe.edge()).map(|e| e.curve().clone()).ok();
        let is_line = matches!(curve_kind, Some(remus_topology::edge::EdgeCurve::Line));
        let is_nurbs = matches!(
            curve_kind,
            Some(remus_topology::edge::EdgeCurve::NurbsCurve(_))
        );
        match edge_images.get(&oe.edge()) {
            Some(imgs)
                if imgs.len() > 1
                    && ((frame.is_some() && is_line && junction_near_anchor(imgs))
                        || (is_nurbs
                            && nurbs_is_circular(oe.edge())
                            && junction_in_band_nurbs(imgs))) =>
            {
                if oe.is_forward() {
                    pieces.extend(imgs.iter().filter_map(|&i| {
                        topo.edge(i)
                            .ok()
                            .filter(|edge| edge.start() != edge.end())
                            .map(|_| (i, true))
                    }));
                } else {
                    pieces.extend(imgs.iter().rev().filter_map(|&i| {
                        topo.edge(i)
                            .ok()
                            .filter(|edge| edge.start() != edge.end())
                            .map(|_| (i, false))
                    }));
                }
            }
            _ => pieces.push((oe.edge(), oe.is_forward())),
        }
    }

    let mut result = Vec::new();
    for (eid, forward) in pieces {
        let edge = match topo.edge(eid) {
            Ok(e) => e,
            Err(_) => continue,
        };
        let start_v = match topo.vertex(if forward { edge.start() } else { edge.end() }) {
            Ok(v) => v,
            Err(_) => continue,
        };
        let end_v = match topo.vertex(if forward { edge.end() } else { edge.start() }) {
            Ok(v) => v,
            Err(_) => continue,
        };
        let start_3d = start_v.point();
        let end_3d = end_v.point();
        if edge.strict_domain().is_err() {
            continue;
        }
        // Opposite points on a cylinder admit two semicircles. Taking
        // the shorter sweep can choose the same sign for both rims,
        // putting a reversed rim on the other half of the wall. Its
        // section endpoint then falls outside the unwrapped interval.
        let traversal_domain = if matches!(surface, FaceSurface::Cylinder(_))
            && let remus_topology::edge::EdgeCurve::Circle(c) = edge.curve()
            && let Some((a, b)) = edge.trim()
            && ((b - a).abs() - std::f64::consts::PI).abs() * c.radius() <= linear_tolerance
            // Only resolve the ambiguity at an attached corner. A
            // separate short arc may still share one angular wire node.
            && anchors.iter().any(|p| *p == start_3d || *p == end_3d)
            && (c.evaluate(if forward { a } else { b }) - start_3d).length() <= linear_tolerance
            && (c.evaluate(if forward { b } else { a }) - end_3d).length() <= linear_tolerance
        {
            if forward { (a, b) } else { (b, a) }
        } else {
            reconstruct_structural_sampling_domain(edge.curve(), start_3d, end_3d)
        };

        let pcurve = compute_pcurve_on_surface_in_domain(
            edge.curve(),
            start_3d,
            end_3d,
            traversal_domain,
            surface,
            wire_pts,
            frame,
        )?;

        // For closed edges (start_3d approx end_3d, e.g. full circle), projecting
        // start and end to UV gives the same point. Use pcurve sampling to
        // get distinct UV endpoints spanning the full curve.
        let is_closed = (start_3d - end_3d).length() < 1e-10;
        let (start_uv, end_uv) = if is_closed && !matches!(surface, FaceSurface::Plane { .. }) {
            let uv_samples =
                sample_edge_to_uv(edge.curve(), start_3d, end_3d, traversal_domain, surface)?;
            let su = uv_samples.first().copied().ok_or_else(|| {
                crate::error::AlgoError::PcurveProjectionFailed {
                    surface: surface.type_tag(),
                    stage: "boundary_start",
                }
            })?;
            let eu = uv_samples.last().copied().ok_or_else(|| {
                crate::error::AlgoError::PcurveProjectionFailed {
                    surface: surface.type_tag(),
                    stage: "boundary_end",
                }
            })?;
            (su, eu)
        } else {
            let start_uv = project_point_on_surface(start_3d, surface, wire_pts, frame)?;
            let end_uv = project_point_on_surface(end_3d, surface, wire_pts, frame)?;
            // Each end projects into [0, 2π) on its own, so an arc crossing
            // the surface's u-seam would read as its complement. The pcurve
            // follows the arc itself: keep its u sweep from the start. An end
            // ON the seam is left to `resolve_seam_endpoint_uv`, which picks
            // its image from wire continuity.
            let periodic = super::super::pcurve_compute::surface_periods(surface).0;
            let on_seam = |u: f64, period: f64| u.abs() < 1e-9 || (u - period).abs() < 1e-9;
            let end_uv = if let Some(period) = periodic
                && !matches!(edge.curve(), remus_topology::edge::EdgeCurve::Line)
                && !on_seam(start_uv.x(), period)
                && !on_seam(end_uv.x(), period)
            {
                let sweep = pcurve.evaluate(1.0).x() - pcurve.evaluate(0.0).x();
                let turns = ((start_uv.x() + sweep - end_uv.x()) / period).round();
                Point2::new(period.mul_add(turns, end_uv.x()), end_uv.y())
            } else {
                end_uv
            };
            (start_uv, end_uv)
        };

        result.push(OrientedPCurveEdge {
            curve_3d: edge.curve().clone(),
            trim: edge.trim(),
            pcurve,
            start_uv,
            end_uv,
            start_3d,
            end_3d,
            forward,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: Some(eid.index()),
        });
    }
    if frame.is_none() {
        resolve_seam_endpoint_uv(&mut result, surface);
    }
    Ok(result)
}

/// Resolve the 0-vs-2π ambiguity of boundary endpoints that sit exactly ON
/// the u-seam of a periodic surface.
///
/// `project_point_on_surface` normalizes u into [0, TAU), so a sector face
/// whose window is [3π/2, 2π] (the fourth-quadrant corner cone of a socket
/// pocket) gets its seam-side endpoints projected to u=0 — the wrapped rim
/// arcs' UV chords then cover the COMPLEMENT span [0, 3π/2], the whole UV
/// window is inconsistent, and sections projected inside the true window
/// (u≈5.5) dangle unconnected and are dropped as pendants (the face returns
/// unsplit, leaving the cut's intersection curves unpaired). Each at-seam
/// endpoint takes the seam image (0 or TAU) closest to its reference — the
/// edge's own other endpoint, or wire continuity for a start whose end is on
/// the seam too (boundary sector arcs are minor in u, so the closer image is
/// the consistent one; deriving the span from the circle's own
/// parameterization is unreliable because a stored normal opposite the
/// surface axis flips the sign).
/// Endpoints away from the seam are never touched, so consistent faces are
/// no-ops.
fn resolve_seam_endpoint_uv(edges: &mut [OrientedPCurveEdge], surface: &FaceSurface) {
    use std::f64::consts::TAU;

    if !matches!(
        surface,
        FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
    ) {
        return;
    }
    let at_seam = |u: f64| -> bool { u.abs() < 1e-9 || (u - TAU).abs() < 1e-9 };
    // Walk from an edge anchored off the seam so continuity has a reference.
    let Some(first) = edges.iter().position(|e| !at_seam(e.start_uv.x())) else {
        return;
    };
    let n = edges.len();
    let mut cur = edges[first].start_uv.x();
    for k in 0..n {
        let e = &mut edges[(first + k) % n];
        let is_closed = (e.start_3d - e.end_3d).length() < 1e-10;
        if is_closed {
            cur = e.end_uv.x();
            continue;
        }
        let pick = |u: f64, target: f64| -> f64 {
            if !at_seam(u) {
                return u;
            }
            if (target - TAU).abs() < (target - 0.0).abs() {
                TAU
            } else {
                0.0
            }
        };
        // A start on the seam takes its image from the edge's own end when
        // that end is off the seam: the edge is minor in u, so that image is
        // the one its sweep leaves from. Wire continuity is only the
        // reference when both ends sit on the seam (a meridian along it).
        // Following continuity instead, a rim arc leaving the seam the other
        // way from its predecessor — a quarter arc from u = 0 to π/2 after
        // one that arrived at u = 2π — read as its 3π/2 complement, and the
        // splitter then cut it at points that lie on the complement.
        let start_ref = if at_seam(e.end_uv.x()) {
            cur
        } else {
            e.end_uv.x()
        };
        let su = pick(e.start_uv.x(), start_ref);
        let eu = pick(e.end_uv.x(), su);
        if (su - e.start_uv.x()).abs() > 1e-12 {
            e.start_uv = Point2::new(su, e.start_uv.y());
        }
        if (eu - e.end_uv.x()).abs() > 1e-12 {
            e.end_uv = Point2::new(eu, e.end_uv.y());
        }
        cur = eu;
    }
}

/// Check if a 3D point lies on any boundary edge in UV space.
///
/// Projects the point to UV (trying periodic shifts for seam-adjacent
/// points), then checks if the projected UV is within tolerance of any
/// boundary edge's UV segment.
pub(super) fn is_point_on_boundary_uv(
    point: Point3,
    surface: &FaceSurface,
    boundary: &[OrientedPCurveEdge],
    tol: f64,
) -> bool {
    let Some((pu, pv)) = surface.project_point(point) else {
        return false;
    };

    // Circle boundary edges are tested against their true 3D arc first. A
    // boundary arc whose u-span wraps the seam has UV endpoints normalized
    // into [0, TAU), so its UV chord below covers the COMPLEMENT of the actual
    // arc — a point on the wrapped span misses the chord by up to the whole
    // period and the ±TAU candidates cannot recover it. 3D is unambiguous.
    for edge in boundary {
        let remus_topology::edge::EdgeCurve::Circle(c) = &edge.curve_3d else {
            continue;
        };
        let foot_t = c.project(point);
        if (c.evaluate(foot_t) - point).length() > c.radius() * tol {
            continue;
        }
        // `domain_with_endpoints` returns the CCW span between its arguments;
        // a reversed-traversal edge covers the CCW span END→START, so orient
        // by the flag or the complement arc is tested instead.
        let (d0, d1) = edge.native_domain();
        let span = (d1 - d0).rem_euclid(std::f64::consts::TAU);
        let span = if span < 1e-12 {
            std::f64::consts::TAU
        } else {
            span
        };
        let off = (foot_t - d0).rem_euclid(std::f64::consts::TAU);
        if off <= span + tol || off >= std::f64::consts::TAU - tol {
            return true;
        }
    }

    // For periodic surfaces, try the original u and u +/- 2pi.
    let u_period = match surface {
        FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => Some(std::f64::consts::TAU),
        _ => None,
    };
    let u_candidates: Vec<f64> = if let Some(period) = u_period {
        vec![pu, pu - period, pu + period]
    } else {
        vec![pu]
    };

    for &u in &u_candidates {
        let pt_uv = Point2::new(u, pv);
        for edge in boundary {
            let su = edge.start_uv;
            let eu = edge.end_uv;
            let dx = eu.x() - su.x();
            let dy = eu.y() - su.y();
            let seg_len_sq = dx * dx + dy * dy;

            if seg_len_sq < 1e-20 {
                // Closed edge (circle) -- check v-distance only.
                if (pv - su.y()).abs() < tol {
                    return true;
                }
            } else {
                let t = ((pt_uv.x() - su.x()) * dx + (pt_uv.y() - su.y()) * dy) / seg_len_sq;
                let t = t.clamp(0.0, 1.0);
                let cx = su.x() + t * dx;
                let cy = su.y() + t * dy;
                let dist = ((pt_uv.x() - cx).powi(2) + (pt_uv.y() - cy).powi(2)).sqrt();
                if dist < tol {
                    return true;
                }
            }
        }
    }
    false
}

/// Move a raw surface projection into the period copy the pcurve lives in.
///
/// `project_point` normalises a periodic parameter into the principal window
/// (`[0, 2pi)` for a cylinder's `u`), but the pcurve was fitted through
/// *unwrapped* samples and can start anywhere. On a section that crosses the
/// face's seam the two disagree by exactly one period, and the raw projection
/// then measures the COMPLEMENTARY arc — a section sweeping a 2.8 rad major
/// arc reads as a 3.5 rad sweep the other way round, so the face splitter cuts
/// the band along the arc the section does not lie on.
///
/// The fix keeps the projection's period-equivalence but picks the
/// representative that agrees with the fitted line's direction: the offset from
/// `origin` is reduced modulo the period and signed to match the line. It only
/// engages when the raw offset exceeds half a period — the only situation in
/// which a wrap can have occurred — so a section that stays inside one period
/// copy keeps the exact projected value, and a genuine long sweep re-derives
/// the same number it started with. Non-periodic axes are returned untouched.
fn lift_projection_into_period(
    projected: Point2,
    origin: Point2,
    direction: remus_math::vec::Vec2,
    surface: &FaceSurface,
) -> Point2 {
    let (u_period, v_period) = super::super::pcurve_compute::surface_periods(surface);
    let lift = |value: f64, base: f64, dir: f64, period: Option<f64>| -> f64 {
        let Some(period) = period else { return value };
        if dir.abs() < 1e-12 {
            return value;
        }
        let raw = value - base;
        if raw.abs() <= period * 0.5 {
            return value;
        }
        let mut delta = raw.rem_euclid(period);
        if dir < 0.0 {
            delta -= period;
        }
        base + delta
    };
    Point2::new(
        lift(projected.x(), origin.x(), direction.x(), u_period),
        lift(projected.y(), origin.y(), direction.y(), v_period),
    )
}

/// Extract UV endpoints from a pcurve's evaluation rather than independent
/// surface projection. This ensures consistency -- e.g. a pcurve that goes
/// from (pi, v) to (2pi, v) won't have its end snapped to (0, v) by the
/// surface's `project_point` which normalizes u into `[0, 2pi)`.
pub(super) fn uv_endpoints_from_pcurve(
    pcurve: &remus_math::curves2d::Curve2D,
    start_3d: Point3,
    end_3d: Point3,
    surface: &FaceSurface,
    wire_pts: &[Point3],
) -> Result<(Point2, Point2), crate::error::AlgoError> {
    use remus_math::curves2d::Curve2D;

    match pcurve {
        Curve2D::Line(line) => {
            // Line2D: start is at t=0. End is estimated by projecting the
            // 3D endpoint and computing the 2D distance along the line.
            let su = line.evaluate(0.0);
            let eu_proj = lift_projection_into_period(
                project_point_on_surface(end_3d, surface, wire_pts, None)?,
                su,
                line.tangent(0.0),
                surface,
            );
            let du = eu_proj.x() - su.x();
            let dv = eu_proj.y() - su.y();
            let len_2d = (du * du + dv * dv).sqrt();
            let eu = line.evaluate(len_2d);
            // Sanity: if the Line2D evaluation diverges from the projected
            // endpoint by more than pi (half a period), the line direction
            // is wrong -- fall back to direct projection.
            if (eu.x() - eu_proj.x()).abs() > std::f64::consts::PI
                || (eu.y() - eu_proj.y()).abs() > std::f64::consts::PI
            {
                Ok((su, eu_proj))
            } else {
                Ok((su, eu))
            }
        }
        Curve2D::Nurbs(nurbs) => {
            let knots = nurbs.knots();
            if knots.len() >= 2 {
                let t0 = knots[0];
                let tn = knots[knots.len() - 1];
                Ok((nurbs.evaluate(t0), nurbs.evaluate(tn)))
            } else {
                Ok((
                    project_point_on_surface(start_3d, surface, wire_pts, None)?,
                    project_point_on_surface(end_3d, surface, wire_pts, None)?,
                ))
            }
        }
        _ => Ok((
            project_point_on_surface(start_3d, surface, wire_pts, None)?,
            project_point_on_surface(end_3d, surface, wire_pts, None)?,
        )),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reconciliation_band_scales_with_the_face() {
        let unit = [Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)];
        let small = [Point3::new(0.0, 0.0, 0.0), Point3::new(0.01, 0.01, 0.0)];

        let unit_band = reconciliation_band(&unit, 1e-7);
        let small_band = reconciliation_band(&small, 1e-7);

        assert!(unit_band < 2.5e-3);
        assert!(small_band < unit_band / 50.0);
    }

    /// A rim arc that leaves the u-seam keeps its own sweep, whichever seam
    /// image the wire arrived at.
    ///
    /// The wall wire arrives at the seam vertex along an arc ending at
    /// u = 2π, then leaves it along a quarter arc to u = π/2 and returns
    /// along the seam meridian. Taking the leaving arc's start from wire
    /// continuity gave it u = 2π → π/2, its 3π/2 complement, and the face
    /// splitter then split it at points on the complement (a boss rim cut
    /// at its quarter stations, drilled off its axis).
    #[test]
    fn seam_start_takes_the_image_its_own_arc_leaves_from() {
        #![allow(clippy::unwrap_used)]
        use remus_math::curves::Circle3D;
        use remus_math::curves2d::{Curve2D, Line2D};
        use remus_math::surfaces::CylindricalSurface;
        use remus_math::vec::Vec2;
        use remus_topology::edge::EdgeCurve;
        use std::f64::consts::{FRAC_PI_2, TAU};

        let cyl =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 12.0)
                .unwrap();
        let surface = FaceSurface::Cylinder(cyl);
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 12.0).unwrap();
        let at = |u: f64, v: f64| surface.evaluate(u, v).unwrap();
        // Endpoints projected on their own, as the conversion does: u in [0, 2π).
        let uv = |p: Point3| {
            let (u, v) = surface.project_point(p).unwrap();
            Point2::new(u, v)
        };
        let edge = |curve: EdgeCurve, start: Point3, end: Point3| OrientedPCurveEdge {
            curve_3d: curve,
            trim: None,
            pcurve: Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap()),
            start_uv: uv(start),
            end_uv: uv(end),
            start_3d: start,
            end_3d: end,
            forward: true,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        };
        let seam_low = at(0.0, 0.0);
        let mut edges = vec![
            edge(
                EdgeCurve::Circle(circle.clone()),
                at(3.0 * FRAC_PI_2, 0.0),
                seam_low,
            ),
            edge(EdgeCurve::Circle(circle), seam_low, at(FRAC_PI_2, 0.0)),
            edge(EdgeCurve::Line, at(0.0, 5.0), seam_low),
        ];
        // The seam vertex must project onto the seam for the case to bite.
        let s = edges[1].start_uv.x();
        assert!(s.abs() < 1e-9 || (s - TAU).abs() < 1e-9, "seam u {s}");

        resolve_seam_endpoint_uv(&mut edges, &surface);

        let span = |e: &OrientedPCurveEdge| e.end_uv.x() - e.start_uv.x();
        assert!(
            (edges[0].end_uv.x() - TAU).abs() < 1e-9,
            "arriving arc ends on the 2π image: {:?}",
            edges[0].end_uv
        );
        assert!(
            (span(&edges[1]) - FRAC_PI_2).abs() < 1e-9,
            "leaving quarter arc must sweep +π/2, got {:?} -> {:?}",
            edges[1].start_uv,
            edges[1].end_uv
        );
        // Both ends of the seam meridian sit on the seam: it still follows
        // wire continuity, so it stays on one image along its length.
        assert!(span(&edges[2]).abs() < 1e-9, "seam meridian {:?}", edges[2]);
    }
}
